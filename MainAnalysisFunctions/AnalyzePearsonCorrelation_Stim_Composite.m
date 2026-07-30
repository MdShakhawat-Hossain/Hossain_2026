function PearsonCorrelationResults = AnalyzePearsonCorrelation_Stim_Composite(rootFolder, animalIDs, varargin)
% AnalyzePearsonCorrelation_Stim_Composite
%
% STIM-only Pearson correlation.
%
% Composite scatter layout:
%   Top left     = NE vs CBV, Contra
%   Top right    = NE vs CBV, Ipsi
%   Bottom left  = ACh vs CBV, Contra
%   Bottom right = ACh vs CBV, Ipsi
%
% x-axis = CBV
% y-axis = NE or ACh
%
% Creates:
%   1) Per-animal composite scatter figures
%   2) Population composite scatter figures
%   3) Group bar figures of Pearson r
%
% Default feature modes:
%   auc, peak, envelope

%% -------------------- inputs --------------------
p = inputParser;

addParameter(p,'featureModes',{'auc','peak','envelope'},@(x)iscell(x)||isstring(x)||ischar(x));
addParameter(p,'stimModes',{'contra','ipsi'},@(x)iscell(x)||isstring(x)||ischar(x));

addParameter(p,'sleepCats',{'All'},@(x)iscell(x)||isstring(x)||ischar(x));

addParameter(p,'win_NE',[3 5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'win_CBV_NE',[4 6],@(x)isnumeric(x)&&numel(x)==2);

addParameter(p,'win_ACh',[1 3],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'win_CBV_ACh',[1 3],@(x)isnumeric(x)&&numel(x)==2);

addParameter(p,'filterMode','median',@(s)ischar(s)||isstring(s));  % none | median | lowpass
addParameter(p,'filterWinSec',1,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'lowpassCutoffHz',1,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'Fs',30,@(x)isnumeric(x)&&isscalar(x)&&x>0);

addParameter(p,'minTrialsPerAnimal',3,@(x)isnumeric(x)&&isscalar(x)&&x>=1);

addParameter(p,'saveFigs',true,@islogical);
addParameter(p,'figDir','PearsonCorrelation_Stim_Composite',@(s)ischar(s)||isstring(s));
addParameter(p,'resultsFile','PearsonCorrelationResults_Stim_Composite.mat',@(s)ischar(s)||isstring(s));
addParameter(p,'verbose',true,@islogical);

parse(p,varargin{:});
opt = p.Results;

animalIDs = cellstr(string(animalIDs));
opt.featureModes = cellstr(string(opt.featureModes));
opt.stimModes = cellstr(string(opt.stimModes));
opt.sleepCats = cellstr(string(opt.sleepCats));
opt.filterMode = lower(string(opt.filterMode));
opt.figDir = char(string(opt.figDir));
opt.resultsFile = char(string(opt.resultsFile));

figRoot = fullfile(rootFolder,opt.figDir);

perAnimalFigDir = fullfile(figRoot,'PerAnimal_Composite');
populationFigDir = fullfile(figRoot,'Population_Composite');
barFigDir = fullfile(figRoot,'Group_Bars');

if opt.saveFigs
    if exist(figRoot,'dir') ~= 7, mkdir(figRoot); end
    if exist(perAnimalFigDir,'dir') ~= 7, mkdir(perAnimalFigDir); end
    if exist(populationFigDir,'dir') ~= 7, mkdir(populationFigDir); end
    if exist(barFigDir,'dir') ~= 7, mkdir(barFigDir); end
end

%% -------------------- load stim results --------------------
Stim_results = loadStimResults(rootFolder);

if isempty(fieldnames(Stim_results))
    error('Could not find Stim_results_sleep_SingleBaseline.mat or Stim_results_sleep.mat');
end

%% -------------------- initialize --------------------
PearsonCorrelationResults = struct();
PearsonCorrelationResults.meta = opt;
PearsonCorrelationResults.created = datestr(now);
PearsonCorrelationResults.rootFolder = rootFolder;
PearsonCorrelationResults.animals = animalIDs;

hemiList = {'ne','ach'};

%% -------------------- compute everything --------------------
for ff = 1:numel(opt.featureModes)

    featureMode = lower(char(opt.featureModes{ff}));
    featureKey = matlab.lang.makeValidName(featureMode);

    for cc = 1:numel(opt.sleepCats)

        catName = opt.sleepCats{cc};
        catKey = matlab.lang.makeValidName(catName);

        for ss = 1:numel(opt.stimModes)

            stimMode = lower(char(opt.stimModes{ss}));
            stimKey = matlab.lang.makeValidName(stimMode);

            for hh = 1:numel(hemiList)

                hemi = hemiList{hh};
                solName = mapStimModeToSolenoid(hemi,stimMode);

                switch hemi
                    case 'ne'
                        winG = opt.win_NE;
                        winC = opt.win_CBV_NE;
                    case 'ach'
                        winG = opt.win_ACh;
                        winC = opt.win_CBV_ACh;
                end

                groupRows = struct( ...
                    'animalID',{}, ...
                    'pearsonR',{}, ...
                    'pearsonP',{}, ...
                    'slope',{}, ...
                    'intercept',{}, ...
                    'nTrials',{} );

                for aa = 1:numel(animalIDs)

                    animalID = animalIDs{aa};

                    if ~isfield(Stim_results,animalID), continue; end
                    if ~isfield(Stim_results.(animalID),solName), continue; end
                    if ~isfield(Stim_results.(animalID).(solName),catName), continue; end

                    node = Stim_results.(animalID).(solName).(catName);

                    [gMat,cMat,tVec] = extractGfpCbvFromEventNode(node,hemi);

                    if isempty(gMat) || isempty(cMat) || isempty(tVec)
                        continue
                    end

                    [gfpFeat,cbvFeat,keepIdx] = trialsToFeatures(gMat,cMat,tVec,winG,winC,opt,featureMode,hemi);

                    if numel(gfpFeat) < opt.minTrialsPerAnimal
                        continue
                    end

                    S = summarizeAnimal(animalID,gfpFeat,cbvFeat,keepIdx,winG,winC,tVec,hemi,stimMode,catName,featureMode);

                    PearsonCorrelationResults.(featureKey).(catKey).(stimKey).(hemi).animals.(animalID) = S;

                    groupRows(end+1) = struct( ...
                        'animalID',animalID, ...
                        'pearsonR',S.pearsonR, ...
                        'pearsonP',S.pearsonP, ...
                        'slope',S.slope, ...
                        'intercept',S.intercept, ...
                        'nTrials',S.nTrials ); %#ok<AGROW>
                end

                PearsonCorrelationResults.(featureKey).(catKey).(stimKey).(hemi).group = groupRows;
                PearsonCorrelationResults.(featureKey).(catKey).(stimKey).(hemi).summary = summarizeGroup(groupRows);
            end
        end
    end
end

%% -------------------- figures --------------------
if opt.saveFigs

    for ff = 1:numel(opt.featureModes)

        featureMode = lower(char(opt.featureModes{ff}));
        featureKey = matlab.lang.makeValidName(featureMode);

        for cc = 1:numel(opt.sleepCats)

            catName = opt.sleepCats{cc};
            catKey = matlab.lang.makeValidName(catName);

            for aa = 1:numel(animalIDs)
                animalID = animalIDs{aa};

                plotAnimalCompositeFigure( ...
                    PearsonCorrelationResults, ...
                    animalID, ...
                    featureKey, ...
                    featureMode, ...
                    catKey, ...
                    catName, ...
                    perAnimalFigDir);
            end

            plotPopulationCompositeFigure( ...
                PearsonCorrelationResults, ...
                featureKey, ...
                featureMode, ...
                catKey, ...
                catName, ...
                populationFigDir);

            plotGroupBarFigure( ...
                PearsonCorrelationResults, ...
                featureKey, ...
                featureMode, ...
                catKey, ...
                catName, ...
                barFigDir);
        end
    end
end

%% -------------------- save --------------------
resultsPath = fullfile(rootFolder,opt.resultsFile);
save(resultsPath,'PearsonCorrelationResults','-v7.3');

if opt.verbose
    fprintf('Saved results to:\n%s\n',resultsPath);
    fprintf('Saved figures to:\n%s\n',figRoot);
end

end

%% ========================================================================
%                               LOADERS
% ========================================================================

function Stim_results = loadStimResults(rootFolder)

Stim_results = struct();

p1 = fullfile(rootFolder,'Stim_results_sleep_SingleBaseline.mat');
p2 = fullfile(rootFolder,'Stim_results_sleep.mat');

if exist(p1,'file') == 2
    tmp = load(p1,'Stim_results');
    if isfield(tmp,'Stim_results')
        Stim_results = tmp.Stim_results;
    end
elseif exist(p2,'file') == 2
    tmp = load(p2,'Stim_results');
    if isfield(tmp,'Stim_results')
        Stim_results = tmp.Stim_results;
    end
end

end

%% ========================================================================
%                           EXTRACTION HELPERS
% ========================================================================

function solName = mapStimModeToSolenoid(hemi,stimMode)

hemi = lower(char(hemi));
stimMode = lower(char(stimMode));

switch stimMode
    case 'contra'
        switch hemi
            case 'ne'
                solName = 'LPadSol';
            case 'ach'
                solName = 'RPadSol';
        end

    case 'ipsi'
        switch hemi
            case 'ne'
                solName = 'RPadSol';
            case 'ach'
                solName = 'LPadSol';
        end

    case 'auditory'
        solName = 'AudSol';

    otherwise
        error('Unknown stimMode: %s',stimMode);
end

end

function [gMat,cMat,tVec] = extractGfpCbvFromEventNode(node,hemi)

gMat = [];
cMat = [];
tVec = [];

if isempty(node) || ~isstruct(node)
    return
end

switch lower(hemi)
    case 'ne'
        gMat = getRawFromNode(node,{'GFP_P_NE','NE','GRAB_NE','GFP_NE'});
        cMat = getRawFromNode(node,{'CBV_P_NE','NE_CBV','CBV_NE'});
    case 'ach'
        gMat = getRawFromNode(node,{'GFP_P_ACh','ACh','GRAB_ACh','GFP_ACh'});
        cMat = getRawFromNode(node,{'CBV_P_ACh','ACh_CBV','CBV_ACh'});
end

gMat = normalizeTrialMatrix(gMat);
cMat = normalizeTrialMatrix(cMat);

if isempty(gMat) || isempty(cMat)
    return
end

nTr = min(size(gMat,1),size(cMat,1));
nSamp = min(size(gMat,2),size(cMat,2));

gMat = gMat(1:nTr,1:nSamp);
cMat = cMat(1:nTr,1:nSamp);

tVec = getTimeVectorEvent(node,nSamp);

end

function X = getRawFromNode(node,names)

X = [];

for ii = 1:numel(names)

    nm = names{ii};

    if isfield(node,nm)

        v = node.(nm);

        if isnumeric(v) && ~isempty(v)
            X = v;
            return
        end

        if isstruct(v) && isfield(v,'Raw') && isnumeric(v.Raw) && ~isempty(v.Raw)
            X = v.Raw;
            return
        end
    end
end

end

function X = normalizeTrialMatrix(X)

if isempty(X) || ~isnumeric(X)
    X = [];
    return
end

if isvector(X)
    X = X(:)';
end

end

function tVec = getTimeVectorEvent(node,nSamp)

tVec = [];

cand = {'timeVector','Time','T','t'};

for ii = 1:numel(cand)

    if isfield(node,cand{ii})

        t = node.(cand{ii});

        if isnumeric(t) && numel(t) == nSamp
            tVec = t(:)';
            return
        end
    end
end

tVec = linspace(-15,15,nSamp);

end

%% ========================================================================
%                           FEATURE EXTRACTION
% ========================================================================

function [gfpFeat,cbvFeat,keepIdx] = trialsToFeatures(gMat,cMat,tVec,winG,winC,opt,featureMode,hemi)

gfpFeat = [];
cbvFeat = [];
keepIdx = [];

nTr = min(size(gMat,1),size(cMat,1));
nSamp = min(size(gMat,2),size(cMat,2));

gMat = gMat(1:nTr,1:nSamp);
cMat = cMat(1:nTr,1:nSamp);
tVec = tVec(1:nSamp);

gMat = filterTrialMatrix(gMat,opt);
cMat = filterTrialMatrix(cMat,opt);

maskG = tVec >= winG(1) & tVec <= winG(2);
maskC = tVec >= winC(1) & tVec <= winC(2);

if ~any(maskG) || ~any(maskC)
    return
end

switch lower(char(featureMode))

    case 'mean'
        gfpFeat = mean(gMat(:,maskG),2,'omitnan');
        cbvFeat = mean(cMat(:,maskC),2,'omitnan');

    case 'auc'
        gfpFeat = trapz(tVec(maskG),gMat(:,maskG),2);
        cbvFeat = trapz(tVec(maskC),cMat(:,maskC),2);

    case 'peak'
        switch lower(hemi)
            case 'ne'
                gfpFeat = max(gMat(:,maskG),[],2,'omitnan');
                cbvFeat = min(cMat(:,maskC),[],2,'omitnan');
            case 'ach'
                gfpFeat = max(gMat(:,maskG),[],2,'omitnan');
                cbvFeat = max(cMat(:,maskC),[],2,'omitnan');
        end

    case 'envelope'
        envG = abs(hilbert(gMat')');
        envC = abs(hilbert(cMat')');

        gfpFeat = mean(envG(:,maskG),2,'omitnan');
        cbvFeat = mean(envC(:,maskC),2,'omitnan');

    otherwise
        error('Unknown featureMode: %s',char(featureMode));
end

good = isfinite(gfpFeat) & isfinite(cbvFeat);

keepIdx = find(good);
gfpFeat = gfpFeat(good);
cbvFeat = cbvFeat(good);

end

function Xf = filterTrialMatrix(X,opt)

Xf = X;

switch lower(char(opt.filterMode))

    case 'none'
        return

    case 'median'
        w = max(1,round(opt.filterWinSec*opt.Fs));
        if mod(w,2) == 0
            w = w + 1;
        end

        for ii = 1:size(X,1)
            row = X(ii,:);
            if exist('medfilt1','file') == 2
                Xf(ii,:) = medfilt1(row,w,'omitnan','truncate');
            else
                Xf(ii,:) = movmedian(row,w,2,'omitnan');
            end
        end

    case 'lowpass'
        [b,a] = butter(4,opt.lowpassCutoffHz/(opt.Fs/2),'low');

        for ii = 1:size(X,1)

            row = X(ii,:);
            good = isfinite(row);

            if nnz(good) < 5
                Xf(ii,:) = row;
                continue
            end

            row2 = row;
            row2(~good) = interp1(find(good),row(good),find(~good),'linear','extrap');

            Xf(ii,:) = filtfilt(b,a,row2);
        end

    otherwise
        error('Unknown filterMode: %s',char(opt.filterMode));
end

end

%% ========================================================================
%                           SUMMARY HELPERS
% ========================================================================

function S = summarizeAnimal(animalID,gfpFeat,cbvFeat,keepIdx,winG,winC,tVec,hemi,stimMode,catName,featureMode)

S = struct();

S.animalID = animalID;
S.hemi = hemi;
S.stimMode = stimMode;
S.sleepCat = catName;
S.featureMode = featureMode;

S.gfpWindow = winG;
S.cbvWindow = winC;
S.timeVector = tVec;
S.keepIdx = keepIdx;

S.gfpFeature = gfpFeat(:);
S.cbvFeature = cbvFeat(:);

S.nTrials = numel(gfpFeat);

if numel(gfpFeat) >= 2
    [r,p] = corr(cbvFeat(:),gfpFeat(:),'Type','Pearson','Rows','complete');
else
    r = NaN;
    p = NaN;
end

S.pearsonR = r;
S.pearsonP = p;

[S.slope,S.intercept] = linearFit(cbvFeat(:),gfpFeat(:));

end

function [slope,intercept] = linearFit(x,y)

slope = NaN;
intercept = NaN;

good = isfinite(x) & isfinite(y);
x = x(good);
y = y(good);

if numel(x) < 2
    return
end

try
    b = robustfit(x,y);
    intercept = b(1);
    slope = b(2);
catch
    pp = polyfit(x,y,1);
    slope = pp(1);
    intercept = pp(2);
end

end

function summary = summarizeGroup(groupRows)

summary = struct();

if isempty(groupRows)
    summary.meanR = NaN;
    summary.semR = NaN;
    summary.meanSlope = NaN;
    summary.semSlope = NaN;
    summary.nAnimals = 0;
    summary.nTrialsMean = NaN;
    return
end

rVals = [groupRows.pearsonR];
sVals = [groupRows.slope];
nVals = [groupRows.nTrials];

summary.meanR = mean(rVals,'omitnan');
summary.semR = std(rVals,[],'omitnan') ./ sqrt(sum(isfinite(rVals)));

summary.meanSlope = mean(sVals,'omitnan');
summary.semSlope = std(sVals,[],'omitnan') ./ sqrt(sum(isfinite(sVals)));

summary.nAnimals = sum(isfinite(rVals));
summary.nTrialsMean = mean(nVals,'omitnan');

summary.rVals = rVals;
summary.slopeVals = sVals;
summary.nTrials = nVals;

end

%% ========================================================================
%                           PER-ANIMAL FIGURES
% ========================================================================

function plotAnimalCompositeFigure(Results,animalID,featureKey,featureMode,catKey,catName,saveDir)

figH = figure;
set(figH,'Position',[100 100 1200 900]);

tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

plotOneAnimalPanel(Results,animalID,featureKey,catKey,'contra','ne', ...
    'NE vs CBV | Contra',1);

plotOneAnimalPanel(Results,animalID,featureKey,catKey,'ipsi','ne', ...
    'NE vs CBV | Ipsi',2);

plotOneAnimalPanel(Results,animalID,featureKey,catKey,'contra','ach', ...
    'ACh vs CBV | Contra',3);

plotOneAnimalPanel(Results,animalID,featureKey,catKey,'ipsi','ach', ...
    'ACh vs CBV | Ipsi',4);

sgtitle(sprintf('%s | %s | %s',animalID,featureMode,catName), ...
    'FontName','Arial','FontSize',20,'FontWeight','bold','Interpreter','none');

set(findall(figH,'-property','FontName'),'FontName','Arial');
set(findall(figH,'-property','FontSize'),'FontSize',14);

stub = sprintf('%s_%s_%s_CompositeScatter',animalID,featureMode,catName);
stub = matlab.lang.makeValidName(stub);

saveas(figH,fullfile(saveDir,[stub '.fig']));
print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');

close(figH)

end

function plotOneAnimalPanel(Results,animalID,featureKey,catKey,stimMode,hemi,panelTitle,tileNum)

nexttile(tileNum);
hold on

if ~hasAnimalResult(Results,featureKey,catKey,stimMode,hemi,animalID)
    title([panelTitle ' | missing'],'FontName','Arial','FontSize',15,'Interpreter','none');
    axis square
    box off
    return
end

S = Results.(featureKey).(catKey).(stimMode).(hemi).animals.(animalID);

x = S.cbvFeature(:);
y = S.gfpFeature(:);

scatter(x,y,45,'filled','MarkerFaceAlpha',0.75);

good = isfinite(x) & isfinite(y);

if nnz(good) >= 2 && isfinite(S.slope) && isfinite(S.intercept)
    xx = linspace(min(x(good)),max(x(good)),100);
    yy = S.intercept + S.slope*xx;
    plot(xx,yy,'k','LineWidth',2);
end

xlabel('CBV','FontName','Arial','FontSize',16,'FontWeight','bold');

switch hemi
    case 'ne'
        ylabel('NE','FontName','Arial','FontSize',16,'FontWeight','bold');
    case 'ach'
        ylabel('ACh','FontName','Arial','FontSize',16,'FontWeight','bold');
end

title(panelTitle,'FontName','Arial','FontSize',16,'FontWeight','bold','Interpreter','none');

legendText = {
    sprintf('r = %.3f',S.pearsonR)
    sprintf('p = %.3g',S.pearsonP)
    sprintf('n = %d trials',S.nTrials)
    sprintf('slope = %.3f',S.slope)
    };

lgd = legend(legendText,'Location','best');
set(lgd,'Box','off','FontName','Arial','FontSize',13);

axis square
box off
grid on

set(gca,'FontName','Arial','FontSize',14,'LineWidth',1.2);

end

%% ========================================================================
%                           POPULATION SCATTER FIGURES
% ========================================================================

function plotPopulationCompositeFigure(Results,featureKey,featureMode,catKey,catName,saveDir)

figH = figure;
set(figH,'Position',[100 100 1200 900]);

tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

plotOnePopulationPanel(Results,featureKey,catKey,'contra','ne', ...
    'NE vs CBV | Contra',1);

plotOnePopulationPanel(Results,featureKey,catKey,'ipsi','ne', ...
    'NE vs CBV | Ipsi',2);

plotOnePopulationPanel(Results,featureKey,catKey,'contra','ach', ...
    'ACh vs CBV | Contra',3);

plotOnePopulationPanel(Results,featureKey,catKey,'ipsi','ach', ...
    'ACh vs CBV | Ipsi',4);

sgtitle(sprintf('Population | %s | %s',featureMode,catName), ...
    'FontName','Arial','FontSize',20,'FontWeight','bold','Interpreter','none');

set(findall(figH,'-property','FontName'),'FontName','Arial');
set(findall(figH,'-property','FontSize'),'FontSize',14);

stub = sprintf('Population_%s_%s_CompositeScatter',featureMode,catName);
stub = matlab.lang.makeValidName(stub);

saveas(figH,fullfile(saveDir,[stub '.fig']));
print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');

close(figH)

end

function plotOnePopulationPanel(Results,featureKey,catKey,stimMode,hemi,panelTitle,tileNum)

nexttile(tileNum);
hold on

if ~isfield(Results,featureKey) || ...
   ~isfield(Results.(featureKey),catKey) || ...
   ~isfield(Results.(featureKey).(catKey),stimMode) || ...
   ~isfield(Results.(featureKey).(catKey).(stimMode),hemi) || ...
   ~isfield(Results.(featureKey).(catKey).(stimMode).(hemi),'animals')

    title([panelTitle ' | missing'],'FontName','Arial','FontSize',15,'Interpreter','none');
    axis square
    box off
    return
end

animalsStruct = Results.(featureKey).(catKey).(stimMode).(hemi).animals;
animalNames = fieldnames(animalsStruct);

allX = [];
allY = [];

for aa = 1:numel(animalNames)
    S = animalsStruct.(animalNames{aa});
    allX = [allX; S.cbvFeature(:)]; %#ok<AGROW>
    allY = [allY; S.gfpFeature(:)]; %#ok<AGROW>
end

good = isfinite(allX) & isfinite(allY);
allX = allX(good);
allY = allY(good);

if isempty(allX)
    title([panelTitle ' | no data'],'FontName','Arial','FontSize',15,'Interpreter','none');
    axis square
    box off
    return
end

scatter(allX,allY,28,'filled','MarkerFaceAlpha',0.35);

if numel(allX) >= 2
    [r,p] = corr(allX,allY,'Type','Pearson','Rows','complete');
    [slope,intercept] = linearFit(allX,allY);

    xx = linspace(min(allX),max(allX),100);
    yy = intercept + slope*xx;
    plot(xx,yy,'k','LineWidth',2);
else
    r = NaN;
    p = NaN;
    slope = NaN;
end

xlabel('CBV','FontName','Arial','FontSize',16,'FontWeight','bold');

switch hemi
    case 'ne'
        ylabel('NE','FontName','Arial','FontSize',16,'FontWeight','bold');
    case 'ach'
        ylabel('ACh','FontName','Arial','FontSize',16,'FontWeight','bold');
end

title(panelTitle,'FontName','Arial','FontSize',16,'FontWeight','bold','Interpreter','none');

legendText = {
    sprintf('pooled r = %.3f',r)
    sprintf('p = %.3g',p)
    sprintf('n trials = %d',numel(allX))
    sprintf('n animals = %d',numel(animalNames))
    sprintf('slope = %.3f',slope)
    };

lgd = legend(legendText,'Location','best');
set(lgd,'Box','off','FontName','Arial','FontSize',13);

axis square
box off
grid on

set(gca,'FontName','Arial','FontSize',14,'LineWidth',1.2);

end

%% ========================================================================
%                           GROUP BAR FIGURES
% ========================================================================

function plotGroupBarFigure(Results,featureKey,featureMode,catKey,catName,saveDir)

labels = { ...
    'NE Contra', ...
    'NE Ipsi', ...
    'ACh Contra', ...
    'ACh Ipsi'};

stimModes = {'contra','ipsi','contra','ipsi'};
hemis = {'ne','ne','ach','ach'};

meanR = nan(1,4);
semR = nan(1,4);
allR = cell(1,4);

for ii = 1:4

    stimMode = stimModes{ii};
    hemi = hemis{ii};

    if isfield(Results,featureKey) && ...
       isfield(Results.(featureKey),catKey) && ...
       isfield(Results.(featureKey).(catKey),stimMode) && ...
       isfield(Results.(featureKey).(catKey).(stimMode),hemi) && ...
       isfield(Results.(featureKey).(catKey).(stimMode).(hemi),'group')

        rows = Results.(featureKey).(catKey).(stimMode).(hemi).group;

        if ~isempty(rows)
            rVals = [rows.pearsonR];
            rVals = rVals(isfinite(rVals));
            allR{ii} = rVals;

            meanR(ii) = mean(rVals,'omitnan');
            semR(ii) = std(rVals,[],'omitnan') ./ sqrt(sum(isfinite(rVals)));
        else
            allR{ii} = [];
        end
    else
        allR{ii} = [];
    end
end

figH = figure;
set(figH,'Position',[150 150 900 650]);
hold on

bar(1:4,meanR);

errorbar(1:4,meanR,semR,'k.','LineWidth',2,'CapSize',14);

for ii = 1:4
    rVals = allR{ii};
    if isempty(rVals), continue; end

    xj = ii + 0.12*(rand(size(rVals))-0.5);
    scatter(xj,rVals,65,'k','filled','MarkerFaceAlpha',0.8);
end

yline(0,'--k','LineWidth',1.5);

set(gca,'XTick',1:4,'XTickLabel',labels);
xtickangle(25);

ylabel('Pearson r','FontName','Arial','FontSize',18,'FontWeight','bold');

title(sprintf('Group Pearson r | %s | %s',featureMode,catName), ...
    'FontName','Arial','FontSize',20,'FontWeight','bold','Interpreter','none');

legendText = {
    sprintf('NE contra n = %d',numel(allR{1}))
    sprintf('NE ipsi n = %d',numel(allR{2}))
    sprintf('ACh contra n = %d',numel(allR{3}))
    sprintf('ACh ipsi n = %d',numel(allR{4}))
    };

lgd = legend(legendText,'Location','best');
set(lgd,'Box','off','FontName','Arial','FontSize',13);

box off
grid on

set(gca,'FontName','Arial','FontSize',16,'LineWidth',1.3);

stub = sprintf('GroupBar_%s_%s',featureMode,catName);
stub = matlab.lang.makeValidName(stub);

saveas(figH,fullfile(saveDir,[stub '.fig']));
print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');

close(figH)

end

%% ========================================================================
%                           FIELD CHECK
% ========================================================================

function tf = hasAnimalResult(Results,featureKey,catKey,stimMode,hemi,animalID)

tf = false;

if ~isfield(Results,featureKey), return; end
if ~isfield(Results.(featureKey),catKey), return; end
if ~isfield(Results.(featureKey).(catKey),stimMode), return; end
if ~isfield(Results.(featureKey).(catKey).(stimMode),hemi), return; end
if ~isfield(Results.(featureKey).(catKey).(stimMode).(hemi),'animals'), return; end
if ~isfield(Results.(featureKey).(catKey).(stimMode).(hemi).animals,animalID), return; end

tf = true;

end