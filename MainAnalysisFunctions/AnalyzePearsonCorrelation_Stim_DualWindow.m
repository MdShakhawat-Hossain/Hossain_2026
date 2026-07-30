function PearsonCorrelationResults = AnalyzePearsonCorrelation_Stim_DualWindow(rootFolder, animalIDs, varargin)
% STIM-only trial-by-trial Pearson correlation.
% Based on your previous Pearson function structure. 
%
% NE:
%   GFP P_NE window = 3-5 s
%   CBV P_NE window = 4-6 s
%
% ACh:
%   GFP P_ACh window = 1-3 s
%   CBV P_ACh window = 1-3 s
%
% Feature modes:
%   mean | auc | peak | envelope

%% -------------------- inputs --------------------
p = inputParser;

addParameter(p,'hemiMode','both',@(s)ischar(s)||isstring(s));      % ne | ach | both
addParameter(p,'stimMode','contra',@(s)ischar(s)||isstring(s));    % contra | ipsi | auditory
addParameter(p,'featureMode','mean',@(s)ischar(s)||isstring(s));   % mean | auc | peak | envelope

addParameter(p,'win_NE',[3 5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'win_CBV_NE',[4 6],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'win_ACh',[1 3],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'win_CBV_ACh',[1 3],@(x)isnumeric(x)&&numel(x)==2);

addParameter(p,'sleepCats',{'All','Awake','NREM','REM','NREM_nW','REM_nW','NREM_W','REM_W'},@(x)iscell(x)||isstring(x));

addParameter(p,'filterMode','median',@(s)ischar(s)||isstring(s));  % none | median | lowpass
addParameter(p,'filterWinSec',1,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'lowpassCutoffHz',1,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'Fs',30,@(x)isnumeric(x)&&isscalar(x)&&x>0);

addParameter(p,'minTrialsPerAnimal',3,@(x)isnumeric(x)&&isscalar(x)&&x>=1);

addParameter(p,'saveFigs',true,@islogical);
addParameter(p,'figDir','PearsonCorrelation_Stim_DualWindow',@(s)ischar(s)||isstring(s));
addParameter(p,'resultsFile','PearsonCorrelationResults_Stim_DualWindow.mat',@(s)ischar(s)||isstring(s));
addParameter(p,'verbose',true,@islogical);

parse(p,varargin{:});
opt = p.Results;

animalIDs = cellstr(string(animalIDs));
opt.hemiMode = lower(string(opt.hemiMode));
opt.stimMode = lower(string(opt.stimMode));
opt.featureMode = lower(string(opt.featureMode));
opt.filterMode = lower(string(opt.filterMode));
opt.sleepCats = cellstr(string(opt.sleepCats));
opt.figDir = char(string(opt.figDir));
opt.resultsFile = char(string(opt.resultsFile));

figRoot = fullfile(rootFolder,opt.figDir);
if opt.saveFigs && exist(figRoot,'dir') ~= 7
    mkdir(figRoot);
end

animalFigDir = fullfile(figRoot,'PerAnimalScatter');
groupFigDir  = fullfile(figRoot,'GroupSummary');

if opt.saveFigs
    if exist(animalFigDir,'dir') ~= 7, mkdir(animalFigDir); end
    if exist(groupFigDir,'dir') ~= 7, mkdir(groupFigDir); end
end

%% -------------------- load stim file --------------------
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

hemiList = resolveHemiList(opt.hemiMode);

%% -------------------- main loop --------------------
for hh = 1:numel(hemiList)

    hemi = hemiList{hh};
    solName = mapStimModeToSolenoid(hemi,opt.stimMode);

    switch hemi
        case 'ne'
            winG = opt.win_NE;
            winC = opt.win_CBV_NE;
        case 'ach'
            winG = opt.win_ACh;
            winC = opt.win_CBV_ACh;
    end

    for cc = 1:numel(opt.sleepCats)

        catName = opt.sleepCats{cc};

        label = sprintf('stim_%s_%s_%s', ...
            char(opt.stimMode), catName, char(opt.featureMode));

        PearsonCorrelationResults.(hemi).(label).animals = struct();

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

            [x,y,keepIdx] = trialsToXY_dual(gMat,cMat,tVec,winG,winC,opt,hemi);

            if numel(x) < opt.minTrialsPerAnimal
                continue
            end

            S = summarizeAnimalXY(animalID,x,y,keepIdx,winG,winC,tVec,hemi,opt);

            PearsonCorrelationResults.(hemi).(label).animals.(animalID) = S;

            groupRows(end+1) = struct( ...
                'animalID',animalID, ...
                'pearsonR',S.pearsonR, ...
                'pearsonP',S.pearsonP, ...
                'slope',S.slope, ...
                'intercept',S.intercept, ...
                'nTrials',S.nTrials ); %#ok<AGROW>

            if opt.saveFigs
                plotAnimalScatter(S,animalFigDir,label);
            end
        end

        PearsonCorrelationResults.(hemi).(label).group = groupRows;
        PearsonCorrelationResults.(hemi).(label).summary = summarizeGroup(groupRows);

        if opt.saveFigs && ~isempty(groupRows)
            plotGroupSummary(groupRows,groupFigDir,hemi,label);
        end
    end
end

%% -------------------- save results --------------------
resultsPath = fullfile(rootFolder,opt.resultsFile);
save(resultsPath,'PearsonCorrelationResults','-v7.3');

if opt.verbose
    fprintf('Saved results to:\n%s\n',resultsPath);
end

end

%% ========================================================================
%                               HELPERS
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

function hemiList = resolveHemiList(hemiMode)

switch lower(char(hemiMode))
    case 'ne'
        hemiList = {'ne'};
    case 'ach'
        hemiList = {'ach'};
    case 'both'
        hemiList = {'ne','ach'};
    otherwise
        error('Unknown hemiMode: %s',char(hemiMode));
end

end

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

function [x,y,keepIdx] = trialsToXY_dual(gMat,cMat,tVec,winG,winC,opt,hemi)

x = [];
y = [];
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

switch lower(char(opt.featureMode))

    case 'mean'
        x = mean(gMat(:,maskG),2,'omitnan');
        y = mean(cMat(:,maskC),2,'omitnan');

    case 'auc'
        x = trapz(tVec(maskG),gMat(:,maskG),2);
        y = trapz(tVec(maskC),cMat(:,maskC),2);

    case 'peak'
        switch lower(hemi)
            case 'ne'
                x = max(gMat(:,maskG),[],2,'omitnan');
                y = min(cMat(:,maskC),[],2,'omitnan');
            case 'ach'
                x = max(gMat(:,maskG),[],2,'omitnan');
                y = max(cMat(:,maskC),[],2,'omitnan');
        end

    case 'envelope'
        envG = abs(hilbert(gMat')');
        envC = abs(hilbert(cMat')');

        x = mean(envG(:,maskG),2,'omitnan');
        y = mean(envC(:,maskC),2,'omitnan');

    otherwise
        error('Unknown featureMode: %s',char(opt.featureMode));
end

good = isfinite(x) & isfinite(y);

keepIdx = find(good);
x = x(good);
y = y(good);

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

function S = summarizeAnimalXY(animalID,x,y,keepIdx,winG,winC,tVec,hemi,opt)

S = struct();

S.animalID = animalID;
S.hemi = hemi;
S.featureMode = char(opt.featureMode);
S.gfpWindow = winG;
S.cbvWindow = winC;
S.timeVector = tVec;
S.keepIdx = keepIdx;

S.gfpFeature = x(:);
S.cbvFeature = y(:);
S.nTrials = numel(x);

if numel(x) >= 2
    [r,p] = corr(x(:),y(:),'Type','Pearson','Rows','complete');
else
    r = NaN;
    p = NaN;
end

S.pearsonR = r;
S.pearsonP = p;

[S.slope,S.intercept] = linearFit(x(:),y(:));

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

function plotAnimalScatter(S,saveDir,label)

figH = figure;
hold on

x = S.gfpFeature(:);
y = S.cbvFeature(:);

scatter(x,y,40,'filled','MarkerFaceAlpha',0.7);

good = isfinite(x) & isfinite(y);

if nnz(good) >= 2 && isfinite(S.slope) && isfinite(S.intercept)
    xx = linspace(min(x(good)),max(x(good)),100);
    yy = S.intercept + S.slope*xx;
    plot(xx,yy,'k','LineWidth',2);
end

xlabel(sprintf('%s GFP feature',upper(S.hemi)));
ylabel(sprintf('%s CBV feature',upper(S.hemi)));

title(sprintf('%s | %s | %s',S.animalID,S.hemi,label),'Interpreter','none');

txt = {
    sprintf('n = %d trials',S.nTrials)
    sprintf('r = %.3f',S.pearsonR)
    sprintf('p = %.3g',S.pearsonP)
    sprintf('slope = %.3f',S.slope)
    };

xl = xlim;
yl = ylim;

text(xl(1)+0.03*range(xl),yl(2)-0.05*range(yl),txt, ...
    'VerticalAlignment','top', ...
    'BackgroundColor','w');

box off
grid on

stub = sprintf('%s_%s_%s_scatter',S.animalID,S.hemi,label);
stub = matlab.lang.makeValidName(stub);

saveas(figH,fullfile(saveDir,[stub '.fig']));
print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');

close(figH)

end

function plotGroupSummary(groupRows,saveDir,hemi,label)

rVals = [groupRows.pearsonR];
rVals = rVals(isfinite(rVals));

if isempty(rVals)
    return
end

mu = mean(rVals,'omitnan');
sem = std(rVals,[],'omitnan') ./ sqrt(sum(isfinite(rVals)));

figH = figure;
hold on

bar(1,mu);
errorbar(1,mu,sem,'k.','LineWidth',2,'CapSize',14);

xj = 1 + 0.08*(rand(size(rVals))-0.5);
scatter(xj,rVals,55,'k','filled');

yline(0,'--k');

xlim([0.5 1.5]);
set(gca,'XTick',1,'XTickLabel',{'Group'});

ylabel('Pearson r');
title(sprintf('%s | %s',hemi,label),'Interpreter','none');

txt = {
    sprintf('n animals = %d',numel(rVals))
    sprintf('mean r = %.3f',mu)
    sprintf('SEM = %.3f',sem)
    };

xl = xlim;
yl = ylim;

text(xl(1)+0.03*range(xl),yl(2)-0.05*range(yl),txt, ...
    'VerticalAlignment','top', ...
    'BackgroundColor','w');

box off
grid on

stub = sprintf('Group_%s_%s',hemi,label);
stub = matlab.lang.makeValidName(stub);

saveas(figH,fullfile(saveDir,[stub '.fig']));
print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');

close(figH)

end