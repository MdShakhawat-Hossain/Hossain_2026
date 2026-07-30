function SpearmanCorrelationResults = AnalyzeSpearmanCorrelation_Stim_CaMKIIa(rootFolder, animalIDs, varargin)
% AnalyzeSpearmanCorrelation_Stim
% Stim-only trial-by-trial correlation.
% Features: mean, peak, auc.
% Correlation toggle: spearman or pearson.
% Fullscreen figures, no grid.
%
% Layout:
%   top-left     NE vs CBV contra
%   top-right    NE vs CBV ipsi
%   bottom-left  ACh vs CBV contra
%   bottom-right ACh vs CBV ipsi

%% -------------------- inputs --------------------
p = inputParser;

addParameter(p,'featureModes',{'mean','peak','auc'},@(x)iscell(x)||isstring(x)||ischar(x));
addParameter(p,'stimModes',{'contra','ipsi'},@(x)iscell(x)||isstring(x)||ischar(x));
addParameter(p,'stimCategory','All',@(s)ischar(s)||isstring(s));
addParameter(p,'corrType','spearman',@(s)ischar(s)||isstring(s)); % spearman | pearson

addParameter(p,'barHemis',{'ne'},@(x)iscell(x)||isstring(x)||ischar(x)); % {'ne'}, {'ach'}, {'ne','ach'}

addParameter(p,'win_NE',[0.4 1.4],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'win_CBV_NE',[0.9 1.9],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'win_ACh',[0.5 1.5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'win_CBV_ACh',[1 2],@(x)isnumeric(x)&&numel(x)==2);

addParameter(p,'filterMode','median',@(s)ischar(s)||isstring(s));
addParameter(p,'filterWinSec',1,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'lowpassCutoffHz',1,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'Fs',30,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'minTrialsPerAnimal',3,@(x)isnumeric(x)&&isscalar(x)&&x>=1);

addParameter(p,'saveFigs',true,@islogical);
addParameter(p,'figDir','Correlation_Stim',@(s)ischar(s)||isstring(s));
addParameter(p,'resultsFile','CorrelationResults_Stim.mat',@(s)ischar(s)||isstring(s));
addParameter(p,'verbose',true,@islogical);

parse(p,varargin{:});
opt = p.Results;

animalIDs = cellstr(string(animalIDs));
opt.featureModes = cellstr(string(opt.featureModes));
opt.stimModes = lower(cellstr(string(opt.stimModes)));
opt.stimCategory = char(string(opt.stimCategory));
opt.corrType = lower(char(string(opt.corrType)));
opt.barHemis = lower(cellstr(string(opt.barHemis)));
opt.filterMode = lower(string(opt.filterMode));
opt.figDir = char(string(opt.figDir));
opt.resultsFile = char(string(opt.resultsFile));

opt.neColor  = [0.4660 0.6740 0.1880];
opt.achColor = [0 0.4470 0.7410];

figRoot = fullfile(rootFolder,opt.figDir);
perAnimalFigDir  = fullfile(figRoot,'PerAnimal_Composite');
populationFigDir = fullfile(figRoot,'Population_Composite');
barFigDir        = fullfile(figRoot,'Group_Bars');

if opt.saveFigs
    dirs = {figRoot,perAnimalFigDir,populationFigDir,barFigDir};
    for d = 1:numel(dirs)
        if exist(dirs{d},'dir') ~= 7, mkdir(dirs{d}); end
    end
end

%% -------------------- load --------------------
Stim_results = loadStimResults(rootFolder);
if isempty(fieldnames(Stim_results))
    error('Could not find Stim_results_sleep_SingleBaseline.mat or Stim_results_sleep.mat');
end

%% -------------------- initialize --------------------
SpearmanCorrelationResults = struct();
SpearmanCorrelationResults.meta = opt;
SpearmanCorrelationResults.created = datestr(now);
SpearmanCorrelationResults.rootFolder = rootFolder;
SpearmanCorrelationResults.animals = animalIDs;

hemiList = {'ne','ach'};

%% -------------------- compute --------------------
for ff = 1:numel(opt.featureModes)
    featureMode = lower(char(opt.featureModes{ff}));
    featureKey = matlab.lang.makeValidName(featureMode);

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

            groupRows = struct('animalID',{},'corrValue',{},'corrP',{},'slope',{},'intercept',{},'nTrials',{});

            for aa = 1:numel(animalIDs)
                animalID = animalIDs{aa};

                if ~isfield(Stim_results,animalID), continue; end
                if ~isfield(Stim_results.(animalID),solName), continue; end
                if ~isfield(Stim_results.(animalID).(solName),opt.stimCategory), continue; end

                node = Stim_results.(animalID).(solName).(opt.stimCategory);
                [gMat,cMat,tVec] = extractGfpCbvFromEventNode(node,hemi);

                if isempty(gMat) || isempty(cMat) || isempty(tVec), continue; end

                [gfpFeat,cbvFeat,keepIdx] = trialsToFeatures(gMat,cMat,tVec,winG,winC,opt,featureMode,hemi);

                if numel(gfpFeat) < opt.minTrialsPerAnimal, continue; end

                S = summarizeAnimal(animalID,gfpFeat,cbvFeat,keepIdx,winG,winC,tVec,hemi,stimMode,opt.stimCategory,featureMode,opt.corrType);

                SpearmanCorrelationResults.(featureKey).(stimKey).(hemi).animals.(animalID) = S;

                groupRows(end+1) = struct( ...
                    'animalID',animalID, ...
                    'corrValue',S.corrValue, ...
                    'corrP',S.corrP, ...
                    'slope',S.slope, ...
                    'intercept',S.intercept, ...
                    'nTrials',S.nTrials); %#ok<AGROW>
            end

            SpearmanCorrelationResults.(featureKey).(stimKey).(hemi).group = groupRows;
            SpearmanCorrelationResults.(featureKey).(stimKey).(hemi).summary = summarizeGroup(groupRows);
        end
    end
end

%% -------------------- figures --------------------
if opt.saveFigs
    for ff = 1:numel(opt.featureModes)
        featureMode = lower(char(opt.featureModes{ff}));
        featureKey = matlab.lang.makeValidName(featureMode);

        for aa = 1:numel(animalIDs)
            plotAnimalCompositeFigure(SpearmanCorrelationResults,animalIDs{aa},featureKey,featureMode,perAnimalFigDir,opt);
        end

        plotPopulationCompositeFigure(SpearmanCorrelationResults,featureKey,featureMode,populationFigDir,opt);
        plotGroupBarFigure(SpearmanCorrelationResults,featureKey,featureMode,barFigDir,opt);
    end
end

%% -------------------- save --------------------
resultsPath = fullfile(rootFolder,opt.resultsFile);
save(resultsPath,'SpearmanCorrelationResults','-v7.3');

if opt.verbose
    fprintf('Saved results to:\n%s\n',resultsPath);
    fprintf('Saved figures to:\n%s\n',figRoot);
end

end

%% ============================ loaders ============================

function Stim_results = loadStimResults(rootFolder)
Stim_results = struct();
p1 = fullfile(rootFolder,'Stim_results_sleep_SingleBaseline.mat');
p2 = fullfile(rootFolder,'Stim_results_sleep.mat');

if exist(p1,'file') == 2
    tmp = load(p1,'Stim_results');
    if isfield(tmp,'Stim_results'), Stim_results = tmp.Stim_results; end
elseif exist(p2,'file') == 2
    tmp = load(p2,'Stim_results');
    if isfield(tmp,'Stim_results'), Stim_results = tmp.Stim_results; end
end
end

%% ============================ extraction ============================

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
gMat = []; cMat = []; tVec = [];

if isempty(node) || ~isstruct(node), return; end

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

if isempty(gMat) || isempty(cMat), return; end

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
            X = v; return
        end
        if isstruct(v) && isfield(v,'Raw') && isnumeric(v.Raw) && ~isempty(v.Raw)
            X = v.Raw; return
        end
    end
end
end

function X = normalizeTrialMatrix(X)
if isempty(X) || ~isnumeric(X)
    X = []; return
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
            tVec = t(:)'; return
        end
    end
end
tVec = linspace(-15,15,nSamp);
end

%% ============================ features ============================

function [gfpFeat,cbvFeat,keepIdx] = trialsToFeatures(gMat,cMat,tVec,winG,winC,opt,featureMode,hemi)
gfpFeat = []; cbvFeat = []; keepIdx = [];

nTr = min(size(gMat,1),size(cMat,1));
nSamp = min(size(gMat,2),size(cMat,2));

gMat = gMat(1:nTr,1:nSamp);
cMat = cMat(1:nTr,1:nSamp);
tVec = tVec(1:nSamp);

gMat = filterTrialMatrix(gMat,opt);
cMat = filterTrialMatrix(cMat,opt);

maskG = tVec >= winG(1) & tVec <= winG(2);
maskC = tVec >= winC(1) & tVec <= winC(2);

if ~any(maskG) || ~any(maskC), return; end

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
                cbvFeat = max(cMat(:,maskC),[],2,'omitnan');
            case 'ach'
                gfpFeat = max(gMat(:,maskG),[],2,'omitnan');
                cbvFeat = max(cMat(:,maskC),[],2,'omitnan');
        end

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
        if mod(w,2) == 0, w = w + 1; end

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
                Xf(ii,:) = row; continue
            end
            row2 = row;
            row2(~good) = interp1(find(good),row(good),find(~good),'linear','extrap');
            Xf(ii,:) = filtfilt(b,a,row2);
        end

    otherwise
        error('Unknown filterMode: %s',char(opt.filterMode));
end
end

%% ============================ summaries ============================

function S = summarizeAnimal(animalID,gfpFeat,cbvFeat,keepIdx,winG,winC,tVec,hemi,stimMode,stimCategory,featureMode,corrType)
S = struct();

S.animalID = animalID;
S.hemi = hemi;
S.stimMode = stimMode;
S.stimCategory = stimCategory;
S.featureMode = featureMode;
S.corrType = corrType;
S.gfpWindow = winG;
S.cbvWindow = winC;
S.timeVector = tVec;
S.keepIdx = keepIdx;
S.gfpFeature = gfpFeat(:);
S.cbvFeature = cbvFeat(:);
S.nTrials = numel(gfpFeat);

if numel(gfpFeat) >= 2
    switch lower(corrType)
        case 'spearman'
            [r,p] = corr(cbvFeat(:),gfpFeat(:),'Type','Spearman','Rows','complete');
        case 'pearson'
            [r,p] = corr(cbvFeat(:),gfpFeat(:),'Type','Pearson','Rows','complete');
        otherwise
            error('Unknown corrType: %s',corrType);
    end
else
    r = NaN; p = NaN;
end

S.corrValue = r;
S.corrP = p;
[S.slope,S.intercept] = linearFit(cbvFeat(:),gfpFeat(:));
end

function [slope,intercept] = linearFit(x,y)
slope = NaN; intercept = NaN;
good = isfinite(x) & isfinite(y);
x = x(good); y = y(good);
if numel(x) < 2, return; end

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

rVals = [groupRows.corrValue];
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

%% ============================ figures ============================

function plotAnimalCompositeFigure(Results,animalID,featureKey,featureMode,saveDir,opt)
figH = makeFullScreenFigure();
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

plotOneAnimalPanel(Results,animalID,featureKey,'contra','ne','NE vs CBV | Contra',1,opt.neColor,opt);
plotOneAnimalPanel(Results,animalID,featureKey,'ipsi','ne','NE vs CBV | Ipsi',2,opt.neColor,opt);
plotOneAnimalPanel(Results,animalID,featureKey,'contra','ach','ACh vs CBV | Contra',3,opt.achColor,opt);
plotOneAnimalPanel(Results,animalID,featureKey,'ipsi','ach','ACh vs CBV | Ipsi',4,opt.achColor,opt);

sgtitle(sprintf('%s | %s | Stim %s',animalID,upper(featureMode),opt.stimCategory), ...
    'FontName','Arial','FontSize',22,'FontWeight','bold','Interpreter','none');

set(findall(figH,'-property','FontName'),'FontName','Arial');

stub = matlab.lang.makeValidName(sprintf('%s_%s_%s_CompositeScatter',animalID,featureMode,opt.stimCategory));
saveFigureAll(figH,saveDir,stub);
close(figH)
end

function plotOneAnimalPanel(Results,animalID,featureKey,stimMode,hemi,panelTitle,tileNum,colorVal,opt)
nexttile(tileNum); hold on

if ~hasAnimalResult(Results,featureKey,stimMode,hemi,animalID)
    title([panelTitle ' | missing'],'FontName','Arial','FontSize',16,'Interpreter','none');
    axis square; box off
    return
end

S = Results.(featureKey).(stimMode).(hemi).animals.(animalID);
x = S.cbvFeature(:);
y = S.gfpFeature(:);

scatter(x,y,50,'filled','MarkerFaceColor',colorVal,'MarkerEdgeColor','none','MarkerFaceAlpha',0.75);

good = isfinite(x) & isfinite(y);
if nnz(good) >= 2 && isfinite(S.slope) && isfinite(S.intercept)
    xx = linspace(min(x(good)),max(x(good)),100);
    yy = S.intercept + S.slope*xx;
    plot(xx,yy,'k','LineWidth',2);
end

xlabel('CBV','FontName','Arial','FontSize',17,'FontWeight','bold');
ylabel(upperLabel(hemi),'FontName','Arial','FontSize',17,'FontWeight','bold');
title(panelTitle,'FontName','Arial','FontSize',17,'FontWeight','bold','Interpreter','none');

statsText = {
    sprintf('%s r = %.3f',upper(opt.corrType),S.corrValue)
    sprintf('p = %.3g',S.corrP)
    sprintf('n trials = %d',S.nTrials)
    sprintf('slope = %.3f',S.slope)
    };
addStatsText(gca,statsText);

axis square
box off
set(gca,'FontName','Arial','FontSize',15,'LineWidth',1.3);
end

function plotPopulationCompositeFigure(Results,featureKey,featureMode,saveDir,opt)
figH = makeFullScreenFigure();
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

plotOnePopulationPanel(Results,featureKey,'contra','ne','NE vs CBV | Contra',1,opt.neColor,opt);
plotOnePopulationPanel(Results,featureKey,'ipsi','ne','NE vs CBV | Ipsi',2,opt.neColor,opt);
plotOnePopulationPanel(Results,featureKey,'contra','ach','ACh vs CBV | Contra',3,opt.achColor,opt);
plotOnePopulationPanel(Results,featureKey,'ipsi','ach','ACh vs CBV | Ipsi',4,opt.achColor,opt);

sgtitle(sprintf('Population | %s | Stim %s',upper(featureMode),opt.stimCategory), ...
    'FontName','Arial','FontSize',22,'FontWeight','bold','Interpreter','none');

set(findall(figH,'-property','FontName'),'FontName','Arial');

stub = matlab.lang.makeValidName(sprintf('Population_%s_%s_CompositeScatter',featureMode,opt.stimCategory));
saveFigureAll(figH,saveDir,stub);
close(figH)
end

function plotOnePopulationPanel(Results,featureKey,stimMode,hemi,panelTitle,tileNum,colorVal,opt)
nexttile(tileNum); hold on

if ~isfield(Results,featureKey) || ~isfield(Results.(featureKey),stimMode) || ...
   ~isfield(Results.(featureKey).(stimMode),hemi) || ...
   ~isfield(Results.(featureKey).(stimMode).(hemi),'animals')

    title([panelTitle ' | missing'],'FontName','Arial','FontSize',16,'Interpreter','none');
    axis square; box off
    return
end

animalsStruct = Results.(featureKey).(stimMode).(hemi).animals;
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
    title([panelTitle ' | no data'],'FontName','Arial','FontSize',16,'Interpreter','none');
    axis square; box off
    return
end

scatter(allX,allY,32,'filled','MarkerFaceColor',colorVal,'MarkerEdgeColor','none','MarkerFaceAlpha',0.35);

if numel(allX) >= 2
    switch lower(opt.corrType)
        case 'spearman'
            [r,p] = corr(allX,allY,'Type','Spearman','Rows','complete');
        case 'pearson'
            [r,p] = corr(allX,allY,'Type','Pearson','Rows','complete');
    end
    [slope,intercept] = linearFit(allX,allY);
    xx = linspace(min(allX),max(allX),100);
    yy = intercept + slope*xx;
    plot(xx,yy,'k','LineWidth',2);
else
    r = NaN; p = NaN; slope = NaN;
end

xlabel('CBV','FontName','Arial','FontSize',17,'FontWeight','bold');
ylabel(upperLabel(hemi),'FontName','Arial','FontSize',17,'FontWeight','bold');
title(panelTitle,'FontName','Arial','FontSize',17,'FontWeight','bold','Interpreter','none');

statsText = {
    sprintf('%s r = %.3f',upper(opt.corrType),r)
    sprintf('p = %.3g',p)
    sprintf('n trials = %d',numel(allX))
    sprintf('n animals = %d',numel(animalNames))
    sprintf('slope = %.3f',slope)
    };
addStatsText(gca,statsText);

axis square
box off
set(gca,'FontName','Arial','FontSize',15,'LineWidth',1.3);
end

function plotGroupBarFigure(Results,featureKey,featureMode,saveDir,opt)
stimModes = {};
hemis = {};
labels = {};
barColors = [];

if any(strcmp(opt.barHemis,'ne'))
    stimModes = [stimModes {'contra','ipsi'}];
    hemis = [hemis {'ne','ne'}];
    labels = [labels {'NE Contra','NE Ipsi'}];
    barColors = [barColors; opt.neColor; opt.neColor];
end

if any(strcmp(opt.barHemis,'ach'))
    stimModes = [stimModes {'contra','ipsi'}];
    hemis = [hemis {'ach','ach'}];
    labels = [labels {'ACh Contra','ACh Ipsi'}];
    barColors = [barColors; opt.achColor; opt.achColor];
end

meanR = nan(1,numel(labels));
semR = nan(1,numel(labels));
allR = cell(1,numel(labels));

for ii = 1:numel(labels)
    stimMode = stimModes{ii};
    hemi = hemis{ii};

    if isfield(Results,featureKey) && isfield(Results.(featureKey),stimMode) && ...
       isfield(Results.(featureKey).(stimMode),hemi) && ...
       isfield(Results.(featureKey).(stimMode).(hemi),'group')

        rows = Results.(featureKey).(stimMode).(hemi).group;
        if ~isempty(rows)
            rVals = [rows.corrValue];
            rVals = rVals(isfinite(rVals));
        else
            rVals = [];
        end
    else
        rVals = [];
    end

    allR{ii} = rVals;

    if ~isempty(rVals)
        meanR(ii) = mean(rVals,'omitnan');
        semR(ii) = std(rVals,[],'omitnan') ./ sqrt(sum(isfinite(rVals)));
    end
end

figH = makeFullScreenFigure();
hold on

b = bar(1:numel(meanR),meanR,'FaceColor','flat');
for ii = 1:numel(meanR)
    b.CData(ii,:) = barColors(ii,:);
end

errorbar(1:numel(meanR),meanR,semR,'k.','LineWidth',2,'CapSize',14);

for ii = 1:numel(allR)
    rVals = allR{ii};
    if isempty(rVals), continue; end
    xj = ii + 0.12*(rand(size(rVals))-0.5);
    scatter(xj,rVals,70,'k','filled','MarkerFaceAlpha',0.85);
end

yline(0,'--k','LineWidth',1.5);
set(gca,'XTick',1:numel(labels),'XTickLabel',labels);
xtickangle(25);

ylabel(sprintf('%s correlation',upper(opt.corrType)),'FontName','Arial','FontSize',19,'FontWeight','bold');
title(sprintf('Group %s correlation | %s | Stim %s',upper(opt.corrType),upper(featureMode),opt.stimCategory), ...
    'FontName','Arial','FontSize',21,'FontWeight','bold','Interpreter','none');

box off
set(gca,'FontName','Arial','FontSize',17,'LineWidth',1.4);

stub = matlab.lang.makeValidName(sprintf('GroupBar_%s_%s',featureMode,opt.stimCategory));
saveFigureAll(figH,saveDir,stub);
close(figH)
end

%% ============================ utilities ============================

function addStatsText(ax,statsText)
xlim0 = xlim(ax);
ylim0 = ylim(ax);

xPos = xlim0(1) + 0.04*range(xlim0);
yPos = ylim0(2) - 0.05*range(ylim0);

text(ax,xPos,yPos,statsText, ...
    'VerticalAlignment','top', ...
    'HorizontalAlignment','left', ...
    'FontName','Arial', ...
    'FontSize',13, ...
    'BackgroundColor','none', ...
    'EdgeColor','none', ...
    'Interpreter','tex');
end

function figH = makeFullScreenFigure()
figH = figure;
try
    set(figH,'WindowState','maximized');
catch
    set(figH,'Units','normalized','OuterPosition',[0 0 1 1]);
end
end

function saveFigureAll(figH,saveDir,stub)
saveas(figH,fullfile(saveDir,[stub '.fig']));
print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
end

function lbl = upperLabel(hemi)
switch lower(hemi)
    case 'ne'
        lbl = 'NE';
    case 'ach'
        lbl = 'ACh';
end
end

function tf = hasAnimalResult(Results,featureKey,stimMode,hemi,animalID)
tf = false;
if ~isfield(Results,featureKey), return; end
if ~isfield(Results.(featureKey),stimMode), return; end
if ~isfield(Results.(featureKey).(stimMode),hemi), return; end
if ~isfield(Results.(featureKey).(stimMode).(hemi),'animals'), return; end
if ~isfield(Results.(featureKey).(stimMode).(hemi).animals,animalID), return; end
tf = true;
end