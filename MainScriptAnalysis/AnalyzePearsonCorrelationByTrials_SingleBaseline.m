function PearsonCorrelationResults = AnalyzePearsonCorrelationByTrials_SingleBaseline(rootFolder, animalIDs, varargin)
% AnalyzePearsonCorrelationByTrials_SingleBaseline
% -------------------------------------------------------------------------
% Trial-by-trial Pearson correlation between GFP and CBV within hemisphere.
%
% Uses outputs from your SINGLE-BASELINE pipeline:
%   - Stim/Whisk/Movement/Opto: *_results_sleep_SingleBaseline.mat
%     (falls back to legacy *_results_sleep.mat if needed)
%   - Sleep transitions: AnalysisResults.mat produced by
%     AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline
%
% Saves separate results file:
%   PearsonCorrelationResults.mat
%
% MAIN FEATURES
%   - hemisphere matched only:
%       'ne'  -> GFP.P_NE vs CBV.P_NE
%       'ach' -> GFP.P_ACh vs CBV.P_ACh
%       'both' -> run both separately
%   - event selection flags:
%       stim / optoStim / whisk / movement / sleepTransitions
%   - stim mode:
%       contra / ipsi / auditory
%   - opto mode:
%       all / awake / nrem
%   - whisk / movement:
%       existing duration bins
%   - sleep:
%       transition-based pre/post only
%   - optional filter before mean calculation:
%       none / median / lowpass
%   - robust straight-line fit
%   - per-animal scatter + robust line
%   - group bar plot of Pearson r
%
% EXAMPLE
% PearsonCorrelationResults = AnalyzePearsonCorrelationByTrials_SingleBaseline( ...
%     pwd, mouseIDs, ...
%     'runTypes', {'stim','whisk','movement','optoStim','sleepTransitions'}, ...
%     'hemiMode', 'both', ...
%     'stimMode', 'contra', ...
%     'optoMode', 'awake', ...
%     'filterMode', 'median', ...
%     'filterWinSec', 1, ...
%     'saveFigs', true);
% -------------------------------------------------------------------------

%% -------------------- parse inputs --------------------
p = inputParser;

addParameter(p,'runTypes',{'all'},@(x) ischar(x) || isstring(x) || iscellstr(x) || iscell(x));
addParameter(p,'hemiMode','ne',@(s)ischar(s)||isstring(s));              % 'ne'|'ach'|'both'
addParameter(p,'stimMode','contra',@(s)ischar(s)||isstring(s));          % 'contra'|'ipsi'|'auditory'
addParameter(p,'optoMode','all',@(s)ischar(s)||isstring(s));             % 'all'|'awake'|'nrem'
addParameter(p,'whiskBins',{'all'},@(x) ischar(x) || isstring(x) || iscellstr(x) || iscell(x));
addParameter(p,'movementBins',{'all'},@(x) ischar(x) || isstring(x) || iscellstr(x) || iscell(x));

addParameter(p,'stimWindow',[0 3],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'optoWindow',[2 7],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'whiskWindow',[0 5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'movementWindow',[0 5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'sleepPreWindow',[-15 -5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'sleepPostWindow',[5 15],@(x)isnumeric(x)&&numel(x)==2);

addParameter(p,'sleepTransitions',{'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'},@(x)iscell(x)||ischar(x)||isstring(x));
addParameter(p,'filterMode','median',@(s)ischar(s)||isstring(s));        % 'none'|'median'|'lowpass'
addParameter(p,'filterWinSec',1,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'lowpassCutoffHz',1,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'Fs',30,@(x)isnumeric(x)&&isscalar(x)&&x>0);

addParameter(p,'minTrialsPerAnimal',3,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'saveFigs',true,@islogical);
addParameter(p,'figDir','PearsonCorrelationFigures',@(s)ischar(s)||isstring(s));
addParameter(p,'resultsFile','PearsonCorrelationResults.mat',@(s)ischar(s)||isstring(s));
addParameter(p,'overwrite',true,@islogical);
addParameter(p,'verbose',true,@islogical);

parse(p,varargin{:});
opt = p.Results;

animalIDs = cellstr(string(animalIDs));
opt.runTypes          = lower(string(cellstr(string(opt.runTypes))));
opt.hemiMode          = lower(string(opt.hemiMode));
opt.stimMode          = lower(string(opt.stimMode));
opt.optoMode          = lower(string(opt.optoMode));
opt.filterMode        = lower(string(opt.filterMode));
opt.whiskBins         = cellstr(string(opt.whiskBins));
opt.movementBins      = cellstr(string(opt.movementBins));
opt.sleepTransitions  = cellstr(string(opt.sleepTransitions));
opt.figDir            = char(string(opt.figDir));
opt.resultsFile       = char(string(opt.resultsFile));

if any(strcmpi(opt.runTypes,'all'))
    opt.runTypes = ["stim","optostim","whisk","movement","sleeptransitions"];
end

if ~exist(rootFolder,'dir')
    error('Root folder not found: %s', rootFolder);
end

figRoot = fullfile(rootFolder, opt.figDir);
if opt.saveFigs && exist(figRoot,'dir') ~= 7
    mkdir(figRoot);
end

resultsPath = fullfile(rootFolder, opt.resultsFile);

%% -------------------- load source files --------------------
Stim_results     = loadNamedResult(rootFolder, 'Stim_results_sleep_SingleBaseline.mat',     'Stim_results_sleep.mat',     'Stim_results');
OptoStim_results = loadNamedResult(rootFolder, 'OptoStim_results_sleep_SingleBaseline.mat', 'OptoStim_results_sleep.mat', 'OptoStim_results');
Whisk_results    = loadNamedResult(rootFolder, 'Whisk_results_sleep_SingleBaseline.mat',    'Whisk_results_sleep.mat',    'Whisk_results');
Movement_results = loadNamedResult(rootFolder, 'Movement_results_sleep_SingleBaseline.mat', 'Movement_results_sleep.mat', 'Movement_results');

AnalysisResults = struct();
ARpath = fullfile(rootFolder, 'AnalysisResults.mat');
if exist(ARpath,'file') == 2
    tmp = load(ARpath,'AnalysisResults');
    if isfield(tmp,'AnalysisResults')
        AnalysisResults = tmp.AnalysisResults;
    end
end

%% -------------------- initialize result struct --------------------
PearsonCorrelationResults = struct();
PearsonCorrelationResults.meta = opt;
PearsonCorrelationResults.created = datestr(now);
PearsonCorrelationResults.rootFolder = rootFolder;
PearsonCorrelationResults.animals = animalIDs;

hemiList = resolveHemiList(opt.hemiMode);

%% -------------------- run analyses --------------------
for hh = 1:numel(hemiList)
    hemi = hemiList{hh};

    if any(strcmpi(opt.runTypes,'stim'))
        PearsonCorrelationResults = runStimAnalysis(PearsonCorrelationResults, Stim_results, rootFolder, animalIDs, hemi, opt, figRoot);
    end

    if any(strcmpi(opt.runTypes,'optostim'))
        PearsonCorrelationResults = runOptoAnalysis(PearsonCorrelationResults, OptoStim_results, rootFolder, animalIDs, hemi, opt, figRoot);
    end

    if any(strcmpi(opt.runTypes,'whisk'))
        PearsonCorrelationResults = runWhiskMoveAnalysis(PearsonCorrelationResults, Whisk_results, rootFolder, animalIDs, hemi, opt, figRoot, 'whisk');
    end

    if any(strcmpi(opt.runTypes,'movement'))
        PearsonCorrelationResults = runWhiskMoveAnalysis(PearsonCorrelationResults, Movement_results, rootFolder, animalIDs, hemi, opt, figRoot, 'movement');
    end

    if any(strcmpi(opt.runTypes,'sleeptransitions'))
        PearsonCorrelationResults = runSleepTransitionAnalysis(PearsonCorrelationResults, AnalysisResults, rootFolder, animalIDs, hemi, opt, figRoot);
    end
end

%% -------------------- save --------------------
save(resultsPath,'PearsonCorrelationResults','-v7.3');

if opt.verbose
    fprintf('Saved Pearson correlation results to:\n%s\n', resultsPath);
end

end

%% =========================================================================
%                           EVENT ANALYSES
% =========================================================================
function Results = runStimAnalysis(Results, Stim_results, rootFolder, animalIDs, hemi, opt, figRoot)
if isempty(fieldnames(Stim_results))
    warning('Stim results not found. Skipping stim analysis.');
    return
end

solName = mapStimModeToSolenoid(hemi, opt.stimMode);
sleepCats = {'All','Awake','NREM','REM','NREM_nW','REM_nW','NREM_W','REM_W'};

for cc = 1:numel(sleepCats)
    catName = sleepCats{cc};
    label = sprintf('stim_%s_%s', opt.stimMode, catName);
    [Results, groupRows] = initGroupBucket(Results, hemi, label);

    for a = 1:numel(animalIDs)
        animalID = animalIDs{a};
        if ~isfield(Stim_results, animalID), continue; end
        if ~isfield(Stim_results.(animalID), solName), continue; end
        if ~isfield(Stim_results.(animalID).(solName), catName), continue; end

        node = Stim_results.(animalID).(solName).(catName);
        [gMat, cMat, tVec] = extractGfpCbvFromEventNode(node, hemi);
        if isempty(gMat) || isempty(cMat), continue; end

        [x, y, keepIdx] = trialsToXY(gMat, cMat, tVec, opt.stimWindow, opt);
        if numel(x) < opt.minTrialsPerAnimal, continue; end

        S = summarizeAnimalXY(animalID, x, y, keepIdx, opt.stimWindow, tVec, 'stim', hemi, opt);
        Results = storeAnimalResult(Results, hemi, label, animalID, S);

        if opt.saveFigs
            saveAnimalScatterFig(S, figRoot, hemi, label, animalID, rootFolder);
        end

        groupRows(end+1) = buildGroupRow(animalID, S); %#ok<AGROW>
    end

    Results = finalizeGroupBucket(Results, hemi, label, groupRows, figRoot, rootFolder, opt, true);
end
end

function Results = runOptoAnalysis(Results, OptoStim_results, rootFolder, animalIDs, hemi, opt, figRoot)
if isempty(fieldnames(OptoStim_results))
    warning('OptoStim results not found. Skipping opto analysis.');
    return
end

switch lower(char(opt.optoMode))
    case 'all'
        cats = {'All'};
    case 'awake'
        cats = {'Awake'};
    case 'nrem'
        cats = {'NREM'};
    otherwise
        error('Unknown optoMode: %s', char(opt.optoMode));
end

for cc = 1:numel(cats)
    catName = cats{cc};
    label = sprintf('opto_%s', lower(catName));
    [Results, groupRows] = initGroupBucket(Results, hemi, label);

    for a = 1:numel(animalIDs)
        animalID = animalIDs{a};
        if ~isfield(OptoStim_results, animalID), continue; end
        if ~isfield(OptoStim_results.(animalID), catName), continue; end

        node = OptoStim_results.(animalID).(catName);
        [gMat, cMat, tVec] = extractGfpCbvFromEventNode(node, hemi);
        if isempty(gMat) || isempty(cMat), continue; end

        [x, y, keepIdx] = trialsToXY(gMat, cMat, tVec, opt.optoWindow, opt);
        if numel(x) < opt.minTrialsPerAnimal, continue; end

        S = summarizeAnimalXY(animalID, x, y, keepIdx, opt.optoWindow, tVec, 'opto', hemi, opt);
        Results = storeAnimalResult(Results, hemi, label, animalID, S);

        if opt.saveFigs
            saveAnimalScatterFig(S, figRoot, hemi, label, animalID, rootFolder);
        end

        groupRows(end+1) = buildGroupRow(animalID, S); %#ok<AGROW>
    end

    Results = finalizeGroupBucket(Results, hemi, label, groupRows, figRoot, rootFolder, opt, true);
end
end

function Results = runWhiskMoveAnalysis(Results, R, rootFolder, animalIDs, hemi, opt, figRoot, whichType)
if isempty(fieldnames(R))
    warning('%s results not found. Skipping.', whichType);
    return
end

if strcmpi(whichType,'whisk')
    binNames = resolveBins(opt.whiskBins, 'whisk');
    anaWin   = opt.whiskWindow;
else
    binNames = resolveBins(opt.movementBins, 'movement');
    anaWin   = opt.movementWindow;
end

sleepCats = {'All','Awake','NREM','REM','NREM_nW','REM_nW','NREM_W','REM_W'};

for bb = 1:numel(binNames)
    binName = binNames{bb};
    for cc = 1:numel(sleepCats)
        catName = sleepCats{cc};
        label = sprintf('%s_%s_%s', lower(whichType), binName, catName);
        [Results, groupRows] = initGroupBucket(Results, hemi, label);

        for a = 1:numel(animalIDs)
            animalID = animalIDs{a};
            if ~isfield(R, animalID), continue; end
            if ~isfield(R.(animalID), binName), continue; end
            if ~isfield(R.(animalID).(binName), catName), continue; end

            node = R.(animalID).(binName).(catName);
            [gMat, cMat, tVec] = extractGfpCbvFromEventNode(node, hemi);
            if isempty(gMat) || isempty(cMat), continue; end

            [x, y, keepIdx] = trialsToXY(gMat, cMat, tVec, anaWin, opt);
            if numel(x) < opt.minTrialsPerAnimal, continue; end

            S = summarizeAnimalXY(animalID, x, y, keepIdx, anaWin, tVec, whichType, hemi, opt);
            Results = storeAnimalResult(Results, hemi, label, animalID, S);

            if opt.saveFigs
                saveAnimalScatterFig(S, figRoot, hemi, label, animalID, rootFolder);
            end

            groupRows(end+1) = buildGroupRow(animalID, S); %#ok<AGROW>
        end

        Results = finalizeGroupBucket(Results, hemi, label, groupRows, figRoot, rootFolder, opt, true);
    end
end
end

%% =========================================================================
%                        SLEEP TRANSITION ANALYSIS
% =========================================================================
function Results = runSleepTransitionAnalysis(Results, AnalysisResults, rootFolder, animalIDs, hemi, opt, figRoot)
if isempty(fieldnames(AnalysisResults))
    warning('AnalysisResults.mat not found or empty. Skipping sleep transition analysis.');
    return
end

for tt = 1:numel(opt.sleepTransitions)
    tr = char(opt.sleepTransitions{tt});

    % pre
    labelPre = sprintf('%s_pre', tr);
    [Results, groupRowsPre] = initGroupBucket(Results, hemi, labelPre);

    % post
    labelPost = sprintf('%s_post', tr);
    [Results, groupRowsPost] = initGroupBucket(Results, hemi, labelPost);

    for a = 1:numel(animalIDs)
        animalID = animalIDs{a};
        if ~isfield(AnalysisResults, animalID), continue; end
        if ~isfield(AnalysisResults.(animalID),'Transitions'), continue; end
        if ~isfield(AnalysisResults.(animalID).Transitions, tr), continue; end

        T = AnalysisResults.(animalID).Transitions.(tr);
        [gMat, cMat] = extractGfpCbvFromTransitionNode(T, hemi);
        if isempty(gMat) || isempty(cMat), continue; end

        tVec = inferTransitionTimeVector(size(gMat,2), opt.Fs);

        [xPre, yPre, keepPre] = trialsToXY(gMat, cMat, tVec, opt.sleepPreWindow, opt);
        if numel(xPre) >= opt.minTrialsPerAnimal
            Spre = summarizeAnimalXY(animalID, xPre, yPre, keepPre, opt.sleepPreWindow, tVec, 'sleepTransitionPre', hemi, opt);
            Results = storeAnimalResult(Results, hemi, labelPre, animalID, Spre);
            if opt.saveFigs
                saveAnimalScatterFig(Spre, figRoot, hemi, labelPre, animalID, rootFolder);
            end
            groupRowsPre(end+1) = buildGroupRow(animalID, Spre); %#ok<AGROW>
        end

        [xPost, yPost, keepPost] = trialsToXY(gMat, cMat, tVec, opt.sleepPostWindow, opt);
        if numel(xPost) >= opt.minTrialsPerAnimal
            Spost = summarizeAnimalXY(animalID, xPost, yPost, keepPost, opt.sleepPostWindow, tVec, 'sleepTransitionPost', hemi, opt);
            Results = storeAnimalResult(Results, hemi, labelPost, animalID, Spost);
            if opt.saveFigs
                saveAnimalScatterFig(Spost, figRoot, hemi, labelPost, animalID, rootFolder);
            end
            groupRowsPost(end+1) = buildGroupRow(animalID, Spost); %#ok<AGROW>
        end
    end

    Results = finalizeGroupBucket(Results, hemi, labelPre, groupRowsPre, figRoot, rootFolder, opt, false);
    Results = finalizeGroupBucket(Results, hemi, labelPost, groupRowsPost, figRoot, rootFolder, opt, false);
end

% after all 8 categories are populated, make ONE combined figure
if opt.saveFigs
    Results = makeCombinedSleepTransitionBarFigure(Results, hemi, figRoot, rootFolder, opt);
end
end

%% =========================================================================
%                            EXTRACTION HELPERS
% =========================================================================
function [gMat, cMat, tVec] = extractGfpCbvFromEventNode(node, hemi)
gMat = [];
cMat = [];
tVec = [];

if isempty(node) || ~isstruct(node), return; end

switch lower(hemi)
    case 'ne'
        gMat = getRawFromNode(node, {'GFP_P_NE','NE','GRAB_NE','GFP_NE'});
        cMat = getRawFromNode(node, {'CBV_P_NE','NE_CBV','CBV_NE'});
    case 'ach'
        gMat = getRawFromNode(node, {'GFP_P_ACh','ACh','GRAB_ACh','GFP_ACh'});
        cMat = getRawFromNode(node, {'CBV_P_ACh','ACh_CBV','CBV_ACh'});
end

gMat = normalizeTrialMatrix(gMat);
cMat = normalizeTrialMatrix(cMat);

if ~isempty(gMat) && ~isempty(cMat)
    n = min(size(gMat,1), size(cMat,1));
    gMat = gMat(1:n,:);
    cMat = cMat(1:n,:);
end

tVec = [];
if isfield(node,'timeVector') && isnumeric(node.timeVector) && ~isempty(node.timeVector)
    tVec = node.timeVector(:).';
elseif ~isempty(gMat)
    tVec = linspace(-15, 15, size(gMat,2));
end
end


function X = getRawFromNode(node, names)
X = [];

for i = 1:numel(names)
    nm = names{i};
    if isfield(node, nm)
        v = node.(nm);

        % Case 1: directly numeric
        if isnumeric(v) && ~isempty(v)
            X = v;
            return
        end

        % Case 2: struct with .Raw
        if isstruct(v) && isfield(v,'Raw') && isnumeric(v.Raw) && ~isempty(v.Raw)
            X = v.Raw;
            return
        end
    end
end
end
function [gMat, cMat] = extractGfpCbvFromTransitionNode(T, hemi)
gMat = [];
cMat = [];

switch lower(hemi)
    case 'ne'
        gMat = getFieldFirst(T, {'NEGFPRaw','GRAB_NE'});
        cMat = getFieldFirst(T, {'NECBVRaw','NE_CBV'});
    case 'ach'
        gMat = getFieldFirst(T, {'AChGFPRaw','GRAB_ACh'});
        cMat = getFieldFirst(T, {'AChCBVRaw','ACh_CBV'});
end

gMat = normalizeTrialMatrix(gMat);
cMat = normalizeTrialMatrix(cMat);

if ~isempty(gMat) && ~isempty(cMat)
    n = min(size(gMat,1), size(cMat,1));
    gMat = gMat(1:n,:);
    cMat = cMat(1:n,:);
end
end

function X = normalizeTrialMatrix(X)
if isempty(X) || ~isnumeric(X), X = []; return; end
if isvector(X), X = X(:)'; end
if size(X,1) == 1 && size(X,2) > 1
    X = X; % one trial
end
end

function tVec = getTimeVectorEvent(node, nSamp)
tVec = [];

if isempty(node) || ~isstruct(node) || nSamp < 1
    return
end

cand = {'timeVector','Time','T','t'};
for i = 1:numel(cand)
    if isfield(node, cand{i}) && isnumeric(node.(cand{i})) && ~isempty(node.(cand{i}))
        t = node.(cand{i});
        t = t(:).';
        if numel(t) == nSamp
            tVec = t;
            return
        end
    end
end

% fallback: assume event epochs are -15..+15 s
tVec = linspace(-15, 15, nSamp);
end

function tVec = inferTransitionTimeVector(nSamp, Fs)
if nargin < 2 || isempty(Fs), Fs = 30; end
if nSamp <= 0
    tVec = [];
else
    tVec = ((0:(nSamp-1))/Fs) - 30;
end
end

function val = getFieldFirst(S, names)
val = [];
if isempty(S) || ~isstruct(S), return; end
for i = 1:numel(names)
    if isfield(S, names{i})
        v = S.(names{i});
        if isnumeric(v) && ~isempty(v)
            val = v;
            return
        end
    end
end
end

%% =========================================================================
%                         XY / FILTER / SUMMARY
% =========================================================================

function [x, y, keepIdx] = trialsToXY(gMat, cMat, tVec, winSec, opt)
x = [];
y = [];
keepIdx = [];

if isempty(gMat) || isempty(cMat) || isempty(tVec)
    return
end

nTr = min(size(gMat,1), size(cMat,1));
gMat = gMat(1:nTr,:);
cMat = cMat(1:nTr,:);

gMat = filterTrialMatrix(gMat, opt);
cMat = filterTrialMatrix(cMat, opt);

winMask = (tVec >= min(winSec)) & (tVec <= max(winSec));
if ~any(winMask)
    return
end

x = mean(gMat(:,winMask), 2, 'omitnan');
y = mean(cMat(:,winMask), 2, 'omitnan');

good = isfinite(x) & isfinite(y);
x = x(good);
y = y(good);
keepIdx = find(good);
end


function Xf = filterTrialMatrix(X, opt)
Xf = X;
if isempty(X), return; end

switch lower(char(opt.filterMode))
    case 'none'
        return

    case 'median'
        w = max(1, round(opt.filterWinSec * opt.Fs));
        if mod(w,2) == 0, w = w + 1; end
        for i = 1:size(X,1)
            row = X(i,:);
            if exist('medfilt1','file') == 2
                Xf(i,:) = medfilt1(row, w, 'omitnan', 'truncate');
            else
                Xf(i,:) = movmedian(row, w, 2, 'omitnan');
            end
        end

    case 'lowpass'
        [b,a] = butter(4, opt.lowpassCutoffHz/(opt.Fs/2), 'low');
        for i = 1:size(X,1)
            row = X(i,:);
            if all(~isfinite(row))
                Xf(i,:) = row;
                continue
            end
            good = isfinite(row);
            if nnz(good) < 5
                Xf(i,:) = row;
                continue
            end
            rr = row;
            rr(~good) = interp1(find(good), row(good), find(~good), 'linear', 'extrap');
            Xf(i,:) = filtfilt(b,a,rr);
        end

    otherwise
        error('Unknown filterMode: %s', char(opt.filterMode));
end
end

function S = summarizeAnimalXY(animalID, x, y, keepIdx, winSec, tVec, sourceType, hemi, opt)
S = struct();
S.animalID = animalID;
S.hemi = hemi;
S.sourceType = sourceType;
S.windowSec = winSec;
S.timeVector = tVec;
S.keepIdx = keepIdx;
S.gfpMeans = x(:);
S.cbvMeans = y(:);
S.nTrials = numel(x);

% Pearson
if numel(x) >= 2
    [r,p] = corr(x(:), y(:), 'Type','Pearson', 'Rows','complete');
else
    r = NaN; p = NaN;
end
S.pearsonR = r;
S.pearsonP = p;

% robust fit
[slope, intercept, yHat] = robustLineFit(x(:), y(:));
S.slope = slope;
S.intercept = intercept;
S.yHat = yHat;
end

function [slope, intercept, yHat] = robustLineFit(x, y)
slope = NaN; intercept = NaN; yHat = nan(size(y));
if numel(x) < 2 || numel(y) < 2, return; end

good = isfinite(x) & isfinite(y);
x = x(good);
y = y(good);
if numel(x) < 2, return; end

try
    b = robustfit(x, y);
    intercept = b(1);
    slope = b(2);
    yHatLocal = intercept + slope*x;
    yHat = nan(sum(good),1);
    yHat(:) = yHatLocal;
catch
    pp = polyfit(x, y, 1);
    slope = pp(1);
    intercept = pp(2);
    yHatLocal = polyval(pp, x);
    yHat = nan(sum(good),1);
    yHat(:) = yHatLocal;
end
end

%% =========================================================================
%                         GROUP STORAGE / FIGURES
% =========================================================================
function [Results, groupRows] = initGroupBucket(Results, hemi, label)
if ~isfield(Results, hemi), Results.(hemi) = struct(); end
if ~isfield(Results.(hemi), label), Results.(hemi).(label) = struct(); end
if ~isfield(Results.(hemi).(label), 'animals')
    Results.(hemi).(label).animals = struct();
end
groupRows = struct('animalID',{},'pearsonR',{},'pearsonP',{},'slope',{},'intercept',{},'nTrials',{});
end

function Results = storeAnimalResult(Results, hemi, label, animalID, S)
Results.(hemi).(label).animals.(animalID) = S;
end

function row = buildGroupRow(animalID, S)
row = struct();
row.animalID = animalID;
row.pearsonR = S.pearsonR;
row.pearsonP = S.pearsonP;
row.slope = S.slope;
row.intercept = S.intercept;
row.nTrials = S.nTrials;
end

function Results = finalizeGroupBucket(Results, hemi, label, groupRows, figRoot, rootFolder, opt, makeFig)
if nargin < 8
    makeFig = true;
end
Results.(hemi).(label).group = groupRows;

if isempty(groupRows)
    return
end

rVals = [groupRows.pearsonR];
pVals = [groupRows.pearsonP];
slVals = [groupRows.slope];
nVals = [groupRows.nTrials];

Results.(hemi).(label).summary.meanR = mean(rVals,'omitnan');
Results.(hemi).(label).summary.semR  = std(rVals,[],'omitnan') ./ sqrt(sum(isfinite(rVals)));
Results.(hemi).(label).summary.meanSlope = mean(slVals,'omitnan');
Results.(hemi).(label).summary.semSlope  = std(slVals,[],'omitnan') ./ sqrt(sum(isfinite(slVals)));
Results.(hemi).(label).summary.nAnimals = numel(rVals);
Results.(hemi).(label).summary.nTrialsMean = mean(nVals,'omitnan');
Results.(hemi).(label).summary.pVals = pVals;

if opt.saveFigs && makeFig
    saveGroupBarFig(groupRows, hemi, label, figRoot, rootFolder);
end
end

function saveAnimalScatterFig(S, figRoot, hemi, label, animalID, rootFolder)
fig = figure('Color','w','Position',[100 100 560 500]);
ax = axes(fig); hold(ax,'on');

x = S.gfpMeans(:);
y = S.cbvMeans(:);
scatter(ax, x, y, 32, 'filled', 'MarkerFaceAlpha',0.7);

good = isfinite(x) & isfinite(y);
if nnz(good) >= 2 && isfinite(S.slope) && isfinite(S.intercept)
    xx = linspace(min(x(good)), max(x(good)), 100);
    yy = S.intercept + S.slope*xx;
    plot(ax, xx, yy, 'k-', 'LineWidth', 1.8);
end

xlabel(ax, sprintf('GFP mean (%s)', upper(hemi)));
ylabel(ax, sprintf('CBV mean (%s)', upper(hemi)));
title(ax, sprintf('%s | %s | %s', animalID, hemi, strrep(label,'_',' ')), 'Interpreter','none');
grid(ax,'on'); box(ax,'off');

txt = {
    sprintf('n = %d trials', S.nTrials)
    sprintf('Pearson r = %.3f', S.pearsonR)
    sprintf('p = %.3g', S.pearsonP)
    sprintf('slope = %.3f', S.slope)
    };
xlim0 = xlim(ax); ylim0 = ylim(ax);
text(ax, xlim0(1)+0.03*range(xlim0), ylim0(2)-0.05*range(ylim0), txt, ...
    'VerticalAlignment','top','FontSize',10,'BackgroundColor','w');

outDir = fullfile(figRoot, 'PerAnimalScatter');
if exist(outDir,'dir') ~= 7, mkdir(outDir); end
base = sprintf('%s_%s_%s', animalID, hemi, label);
saveas(fig, fullfile(outDir, [base '.fig']));
saveas(fig, fullfile(outDir, [base '.png']));
exportgraphics(fig, fullfile(outDir, [base '.pdf']), 'ContentType','vector');
close(fig);
end

function saveGroupBarFig(groupRows, hemi, label, figRoot, rootFolder)

fig = figure('Color','w','Position',[100 100 420 500]);
ax = axes(fig); hold(ax,'on');

rVals = [groupRows.pearsonR];
rVals = rVals(isfinite(rVals));

if isempty(rVals)
    close(fig);
    return
end

mu  = mean(rVals,'omitnan');
sem = std(rVals,[],'omitnan') / sqrt(sum(isfinite(rVals)));

% single group bar
bar(ax, 1, mu, 'FaceAlpha', 0.7);
errorbar(ax, 1, mu, sem, 'k.', 'LineWidth', 1.5, 'CapSize', 12);

% overlay per-animal dots
xj = 1 + 0.08*(rand(size(rVals)) - 0.5);   % small horizontal jitter
scatter(ax, xj, rVals, 45, 'k', 'filled', ...
    'MarkerFaceAlpha', 0.8, 'MarkerEdgeAlpha', 0.8);

plot(ax, [0.5 1.5], [0 0], 'k--');

set(ax, 'XTick', 1, 'XTickLabel', {'Group'});
xlim(ax, [0.5 1.5]);
ylabel(ax, 'Pearson r');
title(ax, sprintf('Group Pearson r | %s | %s', hemi, strrep(label,'_',' ')), ...
    'Interpreter','none');
box(ax,'off');
grid(ax,'on');

txt = {
    sprintf('n animals = %d', numel(rVals))
    sprintf('mean = %.3f', mu)
    sprintf('SEM = %.3f', sem)
    };
text(ax, 0.02, 0.98, txt, ...
    'Units','normalized', ...
    'VerticalAlignment','top', ...
    'FontSize',10, ...
    'BackgroundColor','w');

outDir = fullfile(figRoot, 'GroupBars');
if exist(outDir,'dir') ~= 7
    mkdir(outDir);
end

base = sprintf('GroupPearsonR_%s_%s', hemi, label);
saveas(fig, fullfile(outDir, [base '.fig']));
saveas(fig, fullfile(outDir, [base '.png']));
exportgraphics(fig, fullfile(outDir, [base '.pdf']), 'ContentType','vector');
close(fig);
end

%% =========================================================================
%                                MISC
% =========================================================================
function hemiList = resolveHemiList(hemiMode)
switch lower(char(hemiMode))
    case 'ne'
        hemiList = {'ne'};
    case 'ach'
        hemiList = {'ach'};
    case 'both'
        hemiList = {'ne','ach'};
    otherwise
        error('Unknown hemiMode: %s', char(hemiMode));
end
end

function solName = mapStimModeToSolenoid(hemi, stimMode)
hemi = lower(char(hemi));
stimMode = lower(char(stimMode));

switch stimMode
    case 'contra'
        switch hemi
            case 'ne'
                solName = 'LPadSol';
            case 'ach'
                solName = 'RPadSol';
            otherwise
                error('Unknown hemisphere: %s', hemi);
        end
    case 'ipsi'
        switch hemi
            case 'ne'
                solName = 'RPadSol';
            case 'ach'
                solName = 'LPadSol';
            otherwise
                error('Unknown hemisphere: %s', hemi);
        end
    case 'auditory'
        solName = 'AudSol';
    otherwise
        error('Unknown stimMode: %s', stimMode);
end
end

function bins = resolveBins(inBins, whichType)
if ischar(inBins) || isstring(inBins)
    inBins = cellstr(string(inBins));
end
if any(strcmpi(inBins,'all'))
    switch lower(whichType)
        case 'whisk'
            bins = {'Whisk_0p5_to_2','Whisk_2_to_5','Whisk_5_to_Inf'};
        case 'movement'
            bins = {'Move_2p5_to_5','Move_5_to_10','Move_10_to_Inf'};
        otherwise
            bins = {};
    end
else
    bins = inBins;
end
end

function S = loadNamedResult(rootFolder, primaryName, fallbackName, varName)
S = struct();
p1 = fullfile(rootFolder, primaryName);
p2 = fullfile(rootFolder, fallbackName);

if exist(p1,'file') == 2
    tmp = load(p1, varName);
    if isfield(tmp, varName), S = tmp.(varName); end
elseif exist(p2,'file') == 2
    tmp = load(p2, varName);
    if isfield(tmp, varName), S = tmp.(varName); end
end
end

function Results = makeCombinedSleepTransitionBarFigure(Results, hemi, figRoot, rootFolder, opt)

labels = { ...
    'AWAKEtoNREM_pre', ...
    'AWAKEtoNREM_post', ...
    'NREMtoAWAKE_pre', ...
    'NREMtoAWAKE_post', ...
    'NREMtoREM_pre', ...
    'NREMtoREM_post', ...
    'REMtoAWAKE_pre', ...
    'REMtoAWAKE_post'};

meanR = nan(1,numel(labels));
semR  = nan(1,numel(labels));
allRVals = cell(1,numel(labels));

for i = 1:numel(labels)
    lab = labels{i};
    if isfield(Results, hemi) && isfield(Results.(hemi), lab) && ...
       isfield(Results.(hemi).(lab), 'group') && ~isempty(Results.(hemi).(lab).group)

        rows = Results.(hemi).(lab).group;
        rVals = [rows.pearsonR];
        rVals = rVals(isfinite(rVals));

        allRVals{i} = rVals;
        meanR(i) = mean(rVals,'omitnan');
        semR(i)  = std(rVals,[],'omitnan') / sqrt(sum(isfinite(rVals)));
    else
        allRVals{i} = [];
    end
end

fig = figure('Color','w','Position',[100 100 1100 420]);
ax = axes(fig); hold(ax,'on');

bar(ax, 1:numel(labels), meanR, 'FaceAlpha', 0.7);
errorbar(ax, 1:numel(labels), meanR, semR, 'k.', 'LineWidth', 1.2, 'CapSize', 10);

% overlay per-animal dots for each category
for i = 1:numel(labels)
    rVals = allRVals{i};
    if isempty(rVals)
        continue
    end
    xj = i + 0.12*(rand(size(rVals)) - 0.5);
    scatter(ax, xj, rVals, 35, 'k', 'filled', ...
        'MarkerFaceAlpha', 0.8, 'MarkerEdgeAlpha', 0.8);
end

plot(ax, xlim(ax), [0 0], 'k--');

set(ax, 'XTick', 1:numel(labels), ...
        'XTickLabel', labels, ...
        'XTickLabelRotation', 45);

ylabel(ax, 'Pearson r');
title(ax, sprintf('Sleep transition Pearson r | %s', hemi), 'Interpreter','none');
box(ax,'off');
grid(ax,'on');

outDir = fullfile(figRoot, 'GroupBars');
if exist(outDir,'dir') ~= 7
    mkdir(outDir);
end

base = sprintf('GroupPearsonR_%s_sleepTransitions_combined', hemi);
saveas(fig, fullfile(outDir, [base '.fig']));
saveas(fig, fullfile(outDir, [base '.png']));
exportgraphics(fig, fullfile(outDir, [base '.pdf']), 'ContentType','vector');
close(fig);
end