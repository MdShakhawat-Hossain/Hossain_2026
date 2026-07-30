function StatsOut = Plot_PharmOpto_WaterVsPrazosin_HourSelect_original_figure(varargin)
% Plot_PharmOpto_WaterVsPrazosin_HourSelect_original_figure
%
% Runs from:
%   H:\CaMKIIa_Pharmacology
%
% Expects:
%   H:\CaMKIIa_Pharmacology\Water\OptoStim_results_sleep_SingleBaseline.mat
%   H:\CaMKIIa_Pharmacology\Prazosin\OptoStim_results_sleep_SingleBaseline.mat
%   or the non-SingleBaseline sleep versions if needed
%
% Makes:
%   1) CBV trace figure
%   2) CaMKIIa trace figure
%   3) Pupil trace figure
%   4) Combined summary stats figure
%
% NEW:
%   - Water is displayed as Vehicle
%   - per-trial feature extraction followed by mouse-level averaging
%   - paired Vehicle vs Prazosin t-tests on mouse-matched means
%   - BH-FDR correction across all requested comparisons
%   - CBV negative peak value/time searched from 0 to 6 s
%   - CaMKIIa negative peak value/time searched from 0 to 7 s
%   - Pupil positive peak value/time and value at 9 s
%
% Example:
%   StatsOut = Plot_PharmOpto_WaterVsPrazosin_HourSelect( ...
%       'hrsToPlot',1, ...
%       'statsCats',{'Awake','NREM_W','NREM_nW'}, ...
%       'saveFigs','y');

%% -------------------- inputs --------------------
p = inputParser;
addParameter(p,'saveFigs','y',@(x)ischar(x)||isstring(x));
addParameter(p,'useMedianFilterCBV',true,@islogical);
addParameter(p,'useMedianFilterGFP',true,@islogical);
addParameter(p,'useMedianFilterPupil',false,@islogical);
addParameter(p,'medFiltWin',15,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'xLim',[-5 15],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'optoYLims',struct('left',[-0.5 0.5],'right',[-4 2]),@isstruct);
addParameter(p,'pupilYLims',[-1 2],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'hrsToPlot',[],@(x)isnumeric(x) && isvector(x));


addParameter(p,'animalIDs',[],@(x)ischar(x)||iscell(x)||isstring(x)||isempty(x));

% new stats options
addParameter(p,'statsCats',{'Awake','NREM_W','NREM_nW'},@(x)iscell(x)||isstring(x));
addParameter(p,'statsAlpha',0.05,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<1);
addParameter(p,'summarySEM',true,@islogical);   % bars are mean±SEM if true, else mean±SD
addParameter(p,'dotJitter',0.06,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p,'cbvNegativePeakWin',[0 5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'gfpNegativePeakWin',[0 5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'pupilPositivePeakWin',[0 10],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'pupilValueTime',9,@(x)isnumeric(x)&&isscalar(x));
parse(p,varargin{:});

saveFigs             = char(p.Results.saveFigs);
useMedianFilterCBV   = p.Results.useMedianFilterCBV;
useMedianFilterGFP   = p.Results.useMedianFilterGFP;
useMedianFilterPupil = p.Results.useMedianFilterPupil;
medFiltWin           = round(p.Results.medFiltWin);
xLim                 = p.Results.xLim;
optoYLims            = p.Results.optoYLims;
pupilYLims           = p.Results.pupilYLims;
hrsToPlot            = unique(p.Results.hrsToPlot(:)');
statsCats            = cellstr(p.Results.statsCats);
statsAlpha           = p.Results.statsAlpha;
summarySEM           = p.Results.summarySEM;
dotJitter            = p.Results.dotJitter;
cbvNegativePeakWin   = p.Results.cbvNegativePeakWin;
gfpNegativePeakWin   = p.Results.gfpNegativePeakWin;
pupilPositivePeakWin = p.Results.pupilPositivePeakWin;
pupilValueTime       = p.Results.pupilValueTime;

if isempty(p.Results.animalIDs)
    animalIDs = {};
else
    animalIDs = cellstr(p.Results.animalIDs);
end

if mod(medFiltWin,2)==0
    medFiltWin = medFiltWin + 1;
end

rootFolder     = pwd;
waterFolder    = fullfile(rootFolder,'Water');
prazosinFolder = fullfile(rootFolder,'Prazosin');

if ~exist(waterFolder,'dir')
    error('Water folder not found: %s', waterFolder);
end
if ~exist(prazosinFolder,'dir')
    error('Prazosin folder not found: %s', prazosinFolder);
end

%% -------------------- colors --------------------
% traces
colWaterCBV      = [0.85 0.10 0.10];
colPrazosinCBV   = [0.45 0.00 0.00];

colWaterGFP      = [0.00 0.35 0.85];
colPrazosinGFP   = [0.00 0.60 0.20];

colWaterPupil    = [0.20 0.20 0.20];
colPrazosinPupil = [0.90 0.60 0.00];

% summary plots
colWaterFill     = [0.80 0.80 0.80];
colPrazosinFill  = [0.95 0.75 0.35];
colWaterEdge     = [0.15 0.15 0.15];
colPrazosinEdge  = [0.65 0.35 0.00];

% stimulation bar
colRect   = [0.35 0.35 0.35];
alphaRect = 0.20;

%% -------------------- categories --------------------
catsTrace     = {'All','Awake','NREM_W','NREM_nW'};
catNamesTrace = {'All','Awake','NREM W','NREM nW'};

statsCatNames = prettyCatNames(statsCats);

%% -------------------- load group data --------------------
W = loadOptoResults(waterFolder, animalIDs);
P = loadOptoResults(prazosinFolder, animalIDs);

hrTag = buildHourTag(hrsToPlot);

%% =========================================================
%                        FIGURE 1: CBV
% ==========================================================
f1 = figure('Color','w','Position',[100 100 1100 850]);
tlo1 = tiledlayout(f1,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo1, sprintf('CBV: Vehicle vs Prazosin%s', hrTag));

for i = 1:numel(catsTrace)
    ax = nexttile(tlo1); hold(ax,'on');

    catName = catsTrace{i};

    W_cbv = collectOptoSleepCategory_oneSignal(W.R, W.mice, catName, 'CBV', 'P_NE', hrsToPlot);
    P_cbv = collectOptoSleepCategory_oneSignal(P.R, P.mice, catName, 'CBV', 'P_NE', hrsToPlot);

    W_cbv = maybeMedFilt_eventsBySamples(W_cbv, useMedianFilterCBV, medFiltWin);
    P_cbv = maybeMedFilt_eventsBySamples(P_cbv, useMedianFilterCBV, medFiltWin);

    t = buildTimeVec30(W_cbv, P_cbv);

    [WmCBV, WciCBV] = meanCI(W_cbv);
    [PmCBV, PciCBV] = meanCI(P_cbv);

    h = gobjects(0);
    labs = {};

    if ~isempty(WmCBV)
        ciPatch(ax, t, WciCBV, colWaterCBV, 0.10);
        h(end+1) = plot(ax, t, WmCBV, '-', 'Color', colWaterCBV, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Vehicle CBV'; %#ok<AGROW>
    end
    if ~isempty(PmCBV)
        ciPatch(ax, t, PciCBV, colPrazosinCBV, 0.10);
        h(end+1) = plot(ax, t, PmCBV, '-', 'Color', colPrazosinCBV, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Prazosin CBV'; %#ok<AGROW>
    end

    ylabel(ax,'\DeltaF/F (%) CBV');
    ylim(ax, optoYLims.left);

    hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, 'OptoStim');

    title(ax, catNamesTrace{i});
    xlabel(ax,'Time (s)');
    xlim(ax, xLim);
    axis(ax,'square');
    box(ax,'off');

    if i == 1
        L = legend(ax, [h hRect], [labs {'OptoStim'}], 'Location','southwest');
        set(L,'Box','off');
        try, L.ItemTokenSize = [10 10]; catch, end
    end
end

if strcmpi(saveFigs,'y')
    saveFigure3(f1, rootFolder, sprintf('CBV_Vehicle_vs_Prazosin_4panel%s', hrTagFile(hrsToPlot)));
end

%% =========================================================
%                        FIGURE 2: CaMKIIa
% ==========================================================
f2 = figure('Color','w','Position',[120 120 1100 850]);
tlo2 = tiledlayout(f2,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo2, sprintf('CaMKIIa: Vehicle vs Prazosin%s', hrTag));

for i = 1:numel(catsTrace)
    ax = nexttile(tlo2); hold(ax,'on');

    catName = catsTrace{i};

    W_gfp = collectOptoSleepCategory_oneSignal(W.R, W.mice, catName, 'GFP', 'P_NE', hrsToPlot);
    P_gfp = collectOptoSleepCategory_oneSignal(P.R, P.mice, catName, 'GFP', 'P_NE', hrsToPlot);

    W_gfp = maybeMedFilt_eventsBySamples(W_gfp, useMedianFilterGFP, medFiltWin);
    P_gfp = maybeMedFilt_eventsBySamples(P_gfp, useMedianFilterGFP, medFiltWin);

    t = buildTimeVec30(W_gfp, P_gfp);

    [WmGFP, WciGFP] = meanCI(W_gfp);
    [PmGFP, PciGFP] = meanCI(P_gfp);

    h = gobjects(0);
    labs = {};

    if ~isempty(WmGFP)
        ciPatch(ax, t, WciGFP, colWaterGFP, 0.08);
        h(end+1) = plot(ax, t, WmGFP, '-', 'Color', colWaterGFP, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Vehicle CaMKIIa'; %#ok<AGROW>
    end
    if ~isempty(PmGFP)
        ciPatch(ax, t, PciGFP, colPrazosinGFP, 0.08);
        h(end+1) = plot(ax, t, PmGFP, '-', 'Color', colPrazosinGFP, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Prazosin CaMKIIa'; %#ok<AGROW>
    end

    ylabel(ax,'\DeltaF/F (%) CaMKIIa');
    ylim(ax, optoYLims.right);

    hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, 'OptoStim');

    title(ax, catNamesTrace{i});
    xlabel(ax,'Time (s)');
    xlim(ax, xLim);
    axis(ax,'square');
    box(ax,'off');

    if i == 1
        L = legend(ax, [h hRect], [labs {'OptoStim'}], 'Location','southwest');
        set(L,'Box','off');
        try, L.ItemTokenSize = [10 10]; catch, end
    end
end

if strcmpi(saveFigs,'y')
    saveFigure3(f2, rootFolder, sprintf('CaMKIIa_Vehicle_vs_Prazosin_4panel%s', hrTagFile(hrsToPlot)));
end

%% =========================================================
%                        FIGURE 3: OPTO PUPIL
% ==========================================================
f3 = figure('Color','w','Position',[150 120 1100 850]);
tlo3 = tiledlayout(f3,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo3, sprintf('OptoPupil: Vehicle vs Prazosin%s', hrTag));

for i = 1:numel(catsTrace)
    ax = nexttile(tlo3); hold(ax,'on');

    catName = catsTrace{i};

    W_pupil = collectPupilSleepCategory(W.R, W.mice, catName, hrsToPlot);
    P_pupil = collectPupilSleepCategory(P.R, P.mice, catName, hrsToPlot);

    W_pupil = maybeMedFilt_eventsBySamples(W_pupil, useMedianFilterPupil, medFiltWin);
    P_pupil = maybeMedFilt_eventsBySamples(P_pupil, useMedianFilterPupil, medFiltWin);

    t = buildTimeVec30(W_pupil, P_pupil);

    [WmP, WciP] = meanCI(W_pupil);
    [PmP, PciP] = meanCI(P_pupil);

    h = gobjects(0);
    labs = {};

    if ~isempty(WmP)
        ciPatch(ax, t, WciP, colWaterPupil, 0.10);
        h(end+1) = plot(ax, t, WmP, '-', 'Color', colWaterPupil, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Vehicle Pupil'; %#ok<AGROW>
    end
    if ~isempty(PmP)
        ciPatch(ax, t, PciP, colPrazosinPupil, 0.10);
        h(end+1) = plot(ax, t, PmP, '-', 'Color', colPrazosinPupil, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Prazosin Pupil'; %#ok<AGROW>
    end

    ylabel(ax,'Pupil (zD)');
    ylim(ax, pupilYLims);

    hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, 'OptoStim');

    title(ax, catNamesTrace{i});
    xlabel(ax,'Time (s)');
    xlim(ax, xLim);
    axis(ax,'square');
    box(ax,'off');

    if i == 1
        L = legend(ax, [h hRect], [labs {'OptoStim'}], 'Location','southeast');
        set(L,'Box','off');
        try, L.ItemTokenSize = [10 10]; catch, end
    end
end

if strcmpi(saveFigs,'y')
    saveFigure3(f3, rootFolder, sprintf('OptoPupil_Vehicle_vs_Prazosin_4panel%s', hrTagFile(hrsToPlot)));
end

%% =========================================================
%                  FEATURE EXTRACTION + PAIRED STATS
% ==========================================================
StatsOut = struct();
StatsOut.meta.hrsToPlot    = hrsToPlot;
StatsOut.meta.statsCats    = statsCats;
StatsOut.meta.statsAlpha   = statsAlpha;
StatsOut.meta.summarySEM   = summarySEM;
StatsOut.meta.rootFolder   = rootFolder;
StatsOut.meta.vehicleFile  = W.file;
StatsOut.meta.prazosinFile = P.file;
StatsOut.meta.animalIDs    = animalIDs;
StatsOut.meta.cbvNegativePeakWin   = cbvNegativePeakWin;
StatsOut.meta.gfpNegativePeakWin   = gfpNegativePeakWin;
StatsOut.meta.pupilPositivePeakWin = pupilPositivePeakWin;
StatsOut.meta.pupilValueTime       = pupilValueTime;

signalList = {'CBV','GFP','Pupil'};
metricNames.CBV   = {'TimeToTrough','TroughValue'};
metricNames.GFP   = {'TimeToTrough','TroughValue'};
metricNames.Pupil = {'TimeToPeak','PeakValue','ValueAt9s'};

for sIdx = 1:numel(signalList)
    sigName = signalList{sIdx};
    StatsOut.(sigName) = struct();

    for c = 1:numel(statsCats)
        catName = statsCats{c};

        W_mouse = extractMouseLevelFeatures_group(W.R, W.mice, catName, sigName, hrsToPlot, ...
            useMedianFilterCBV, useMedianFilterGFP, useMedianFilterPupil, medFiltWin, ...
            cbvNegativePeakWin, gfpNegativePeakWin, pupilPositivePeakWin, pupilValueTime);

        P_mouse = extractMouseLevelFeatures_group(P.R, P.mice, catName, sigName, hrsToPlot, ...
            useMedianFilterCBV, useMedianFilterGFP, useMedianFilterPupil, medFiltWin, ...
            cbvNegativePeakWin, gfpNegativePeakWin, pupilPositivePeakWin, pupilValueTime);

        StatsOut.(sigName).(catName).Vehicle  = W_mouse;
        StatsOut.(sigName).(catName).Prazosin = P_mouse;

        curMetricList = metricNames.(sigName);
        for m = 1:numel(curMetricList)
            met = curMetricList{m};
            StatsOut.(sigName).(catName).stats.(met) = runPairedTTestFromMouseStruct(W_mouse, P_mouse, met, statsAlpha);
        end
    end
end

StatsOut = applyBH_FDR_to_StatsOut(StatsOut, signalList, metricNames, statsCats, statsAlpha);

%% =========================================================
%                 COMBINED SUMMARY STATS FIGURE
% ==========================================================
f4 = plotCombinedStatsFigure(StatsOut, statsCats, statsCatNames, signalList, metricNames, ...
    colWaterCBV, colPrazosinCBV, colWaterGFP, colPrazosinGFP, colWaterPupil, colPrazosinPupil, ...
    dotJitter, summarySEM, hrTag);

if strcmpi(saveFigs,'y')
    saveFigure3(f4, rootFolder, sprintf('Combined_FeatureStats_Vehicle_vs_Prazosin%s', hrTagFile(hrsToPlot)));
    save(fullfile(rootFolder, sprintf('OptoStim_FeatureStats_Vehicle_vs_Prazosin%s.mat', hrTagFile(hrsToPlot))), 'StatsOut');
end

end

%% =====================================================================
%                           LOAD RESULTS
% ======================================================================
function S = loadOptoResults(groupFolder, animalIDs)

sleepSingle = fullfile(groupFolder,'OptoStim_results_sleep_SingleBaseline.mat');
sleepStd    = fullfile(groupFolder,'OptoStim_results_sleep_SingleBaseline.mat');

if exist(sleepSingle,'file') == 2
    fileToLoad = sleepSingle;
elseif exist(sleepStd,'file') == 2
    fileToLoad = sleepStd;
else
    error('Could not find opto sleep result file in %s', groupFolder);
end

tmp = load(fileToLoad);

if isfield(tmp,'OptoStim_results')
    R = tmp.OptoStim_results;
else
    fns = fieldnames(tmp);
    found = false;
    for i = 1:numel(fns)
        if isstruct(tmp.(fns{i}))
            R = tmp.(fns{i});
            found = true;
            break
        end
    end
    if ~found
        error('No struct results variable found in %s', fileToLoad);
    end
end

S.R = R;
S.file = fileToLoad;
allMice = fieldnames(R);

if isempty(animalIDs)
    S.mice = allMice;
else
    % keep only requested animals that actually exist
    S.mice = intersect(allMice, animalIDs, 'stable');
    
    if isempty(S.mice)
        error('None of the requested animalIDs were found in %s', fileToLoad);
    end
end

end

%% =====================================================================
%                       COLLECT OPTO SLEEP CATEGORY
% ======================================================================
function M = collectOptoSleepCategory_oneSignal(R, mice, catName, blockName, hemiTag, hrsToPlot)
M = [];

for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id), continue; end

    X = collectFromNodeByCatAndHours(R.(id), catName, blockName, hemiTag, hrsToPlot);
    if ~isempty(X)
        M = [M; X]; %#ok<AGROW>
    end
end
end

%% =====================================================================
%                       COLLECT PUPIL CATEGORY
% ======================================================================
function M = collectPupilSleepCategory(R, mice, catName, hrsToPlot)
M = [];

for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id), continue; end

    X = collectPupilFromNodeByCatAndHours(R.(id), catName, hrsToPlot);
    if ~isempty(X)
        M = [M; X]; %#ok<AGROW>
    end
end
end

%% =====================================================================
%                    COLLECT SINGLE MOUSE DATA
% ======================================================================
function X = collectSingleMouseSignal(Rmouse, catName, sigName, hrsToPlot)
X = [];

switch lower(sigName)
    case 'cbv'
        X = collectFromNodeByCatAndHours(Rmouse, catName, 'CBV', 'P_NE', hrsToPlot);
    case 'gfp'
        X = collectFromNodeByCatAndHours(Rmouse, catName, 'GFP', 'P_NE', hrsToPlot);
    case 'pupil'
        X = collectPupilFromNodeByCatAndHours(Rmouse, catName, hrsToPlot);
    otherwise
        error('Unknown signal: %s', sigName);
end
end

%% =====================================================================
%                   RECURSIVE CATEGORY + HOUR SEARCH
% ======================================================================
function M = collectFromNodeByCatAndHours(node, catName, blockName, hemiTag, hrsToPlot)
M = [];

if ~isstruct(node), return; end

hourNodes = {};
if isempty(hrsToPlot)
    hourNodes = {node};
else
    hourNodes = findRequestedHourNodes(node, hrsToPlot);
    if isempty(hourNodes)
        hourNodes = {node};
    end
end

for h = 1:numel(hourNodes)
    cur = hourNodes{h};

    if isfield(cur, catName) && isstruct(cur.(catName))
        SS = cur.(catName);
        if strcmpi(blockName,'CBV')
            X = getMatrixAnyCBV(SS, hemiTag);
        else
            X = getMatrixAnyGFP(SS, hemiTag);
        end
        if ~isempty(X)
            M = [M; X]; %#ok<AGROW>
        end
    end

    fns = fieldnames(cur);
    for k = 1:numel(fns)
        val = cur.(fns{k});
        if ~isstruct(val), continue; end
        if isfield(val, catName) && isstruct(val.(catName))
            SS = val.(catName);
            if strcmpi(blockName,'CBV')
                X = getMatrixAnyCBV(SS, hemiTag);
            else
                X = getMatrixAnyGFP(SS, hemiTag);
            end
            if ~isempty(X)
                M = [M; X]; %#ok<AGROW>
            end
        end
    end
end
end

function M = collectPupilFromNodeByCatAndHours(node, catName, hrsToPlot)
M = [];

if ~isstruct(node), return; end

hourNodes = {};
if isempty(hrsToPlot)
    hourNodes = {node};
else
    hourNodes = findRequestedHourNodes(node, hrsToPlot);
    if isempty(hourNodes)
        hourNodes = {node};
    end
end

for h = 1:numel(hourNodes)
    cur = hourNodes{h};

    if isfield(cur, catName) && isstruct(cur.(catName))
        X = getMatrixAnyPupil(cur.(catName));
        if ~isempty(X)
            M = [M; X]; %#ok<AGROW>
        end
    end

    fns = fieldnames(cur);
    for k = 1:numel(fns)
        val = cur.(fns{k});
        if ~isstruct(val), continue; end
        if isfield(val, catName) && isstruct(val.(catName))
            X = getMatrixAnyPupil(val.(catName));
            if ~isempty(X)
                M = [M; X]; %#ok<AGROW>
            end
        end
    end
end
end

function hourNodes = findRequestedHourNodes(node, hrsToPlot)
hourNodes = {};
if ~isstruct(node), return; end

fns = fieldnames(node);

for i = 1:numel(fns)
    fn = fns{i};
    val = node.(fn);
    if ~isstruct(val), continue; end

    hrNum = parseHourFieldName(fn);
    if ~isempty(hrNum) && any(hrNum == hrsToPlot)
        hourNodes{end+1} = val; %#ok<AGROW>
    end
end
end

function hrNum = parseHourFieldName(fn)
hrNum = [];

s = lower(fn);

patterns = {
    'hour1', 1
    'hour2', 2
    'hour3', 3
    'hr1',   1
    'hr2',   2
    'hr3',   3
    'firsthr', 1
    'secondhr',2
    'thirdhr', 3
    '1sthr', 1
    '2ndhr', 2
    '3rdhr', 3
    'hour_1',1
    'hour_2',2
    'hour_3',3
    'hr_1',1
    'hr_2',2
    'hr_3',3
};

for i = 1:size(patterns,1)
    if contains(s, patterns{i,1})
        hrNum = patterns{i,2};
        return
    end
end
end

%% =====================================================================
%                         ROBUST LEAF GETTERS
% ======================================================================
function M = getMatrixAnyCBV(S, hemiTag)
M = [];
M = tryLeaves(getfield_safe(S, {'CBV', hemiTag})); if ~isempty(M), return; end
flatName = ['CBV_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName)); if ~isempty(M), return; end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'CBV', hemiTag})); if ~isempty(M), return; end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName)); if ~isempty(M), return; end
        end
    end
end
end

function M = getMatrixAnyGFP(S, hemiTag)
M = [];
M = tryLeaves(getfield_safe(S, {'GFP', hemiTag})); if ~isempty(M), return; end
flatName = ['GFP_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName)); if ~isempty(M), return; end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'GFP', hemiTag})); if ~isempty(M), return; end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName)); if ~isempty(M), return; end
        end
    end
end
end

function M = getMatrixAnyPupil(S)
M = [];
if ~isstruct(S), return; end

M = tryLeaves(getfield_safe(S, {'Pupil','zDiameter'})); if ~isempty(M), return; end
M = tryLeaves(getfield_safe(S, {'Pupil','Diameter'}));  if ~isempty(M), return; end

if isfield(S, 'Pupil_zDiameter')
    M = tryLeaves(S.Pupil_zDiameter); if ~isempty(M), return; end
end
if isfield(S, 'Pupil_Diameter')
    M = tryLeaves(S.Pupil_Diameter); if ~isempty(M), return; end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if ~isstruct(val), continue; end

    M = tryLeaves(getfield_safe(val, {'Pupil','zDiameter'})); if ~isempty(M), return; end
    M = tryLeaves(getfield_safe(val, {'Pupil','Diameter'}));  if ~isempty(M), return; end

    if isfield(val, 'Pupil_zDiameter')
        M = tryLeaves(val.Pupil_zDiameter); if ~isempty(M), return; end
    end
    if isfield(val, 'Pupil_Diameter')
        M = tryLeaves(val.Pupil_Diameter); if ~isempty(M), return; end
    end
end
end

function M = tryLeaves(node)
M = [];
if isempty(node) || ~isstruct(node), return; end

order = {'Raw','Mean','Std','StD','NormData','data','normData','raw'};
for k = 1:numel(order)
    fn = order{k};
    if isfield(node, fn) && ~isempty(node.(fn))
        X = node.(fn);
        if isvector(X)
            M = X(:).';
        else
            M = orientEventsBySamples(X);
        end
        return
    end
end
end

function node = getfield_safe(S, path)
node = [];
if ~isstruct(S), return; end
node = S;
for i = 1:numel(path)
    p = path{i};
    if ~isfield(node, p)
        node = [];
        return
    end
    node = node.(p);
end
end

%% =====================================================================
%                         ORIENTATION / FILTER
% ======================================================================
function Xev = orientEventsBySamples(X)
[s1,s2] = size(X);
isSample1 = abs(s1 - 900) <= 6 || abs(s1 - 901) <= 6 || abs(s1 - 899) <= 6;
isSample2 = abs(s2 - 900) <= 6 || abs(s2 - 901) <= 6 || abs(s2 - 899) <= 6;

if isSample1 && ~isSample2
    Xev = X.';
elseif ~isSample1 && isSample2
    Xev = X;
else
    if s1 > s2
        Xev = X.';
    else
        Xev = X;
    end
end
end

function X = maybeMedFilt_eventsBySamples(X, doFilt, win)
if ~doFilt || isempty(X)
    return
end
X = medfilt1(X, win, [], 2, 'truncate');
end

%% =====================================================================
%                         TIME / STATS / PATCH
% ======================================================================
function t = buildTimeVec30(varargin)
Fs = 30;
N = 0;
for k = 1:numel(varargin)
    M = varargin{k};
    if ~isempty(M)
        N = size(M,2);
        break
    end
end

if N == 0
    t = [];
else
    t = (0:(N-1))/Fs - 15;
end
end

function [mu, yCI] = meanCI(X)
if isempty(X)
    mu = [];
    yCI = [];
    return
end

if isvector(X)
    X = X(:).';
end

Neff = sum(~isnan(X),1);
mu   = mean(X,1,'omitnan');
sem  = std(X,0,1,'omitnan') ./ sqrt(max(Neff,1));

tcrit = tinv(0.975, max(Neff - 1, 1));
tcrit(Neff < 2) = NaN;

yCI = [mu - tcrit .* sem; mu + tcrit .* sem];
end

function ciPatch(ax, t, yCI, colorRGB, alphaVal)
if isempty(t) || isempty(yCI)
    return
end

patch('Parent',ax, ...
    'XData',[t fliplr(t)], ...
    'YData',[yCI(1,:) fliplr(yCI(2,:))], ...
    'FaceColor',colorRGB, ...
    'FaceAlpha',alphaVal, ...
    'EdgeColor','none', ...
    'HitTest','off', ...
    'PickableParts','none', ...
    'Clipping','on');
end

%% =====================================================================
%                         RECT HELPERS
% ======================================================================
function hRect = addRect_singleAxis_freezeY(ax, x0, x1, faceRGB, alphaVal, dispName)
drawnow;
yl = ylim(ax);

hRect = patch('Parent',ax, ...
    'XData',[x0 x1 x1 x0], ...
    'YData',[yl(1) yl(1) yl(2) yl(2)], ...
    'FaceColor',faceRGB, ...
    'FaceAlpha',alphaVal, ...
    'EdgeColor','none', ...
    'HitTest','off', ...
    'PickableParts','none', ...
    'Clipping','on', ...
    'DisplayName',dispName);

try, uistack(hRect,'bottom'); catch, end
ylim(ax, yl);
ax.YLimMode = 'manual';
end

%% =====================================================================
%                         FEATURE EXTRACTION
% ======================================================================
function MouseOut = extractMouseLevelFeatures_group(R, mice, catName, sigName, hrsToPlot, ...
    useMedianFilterCBV, useMedianFilterGFP, useMedianFilterPupil, medFiltWin, ...
    cbvNegativePeakWin, gfpNegativePeakWin, pupilPositivePeakWin, pupilValueTime)

MouseOut = struct();

for i = 1:numel(mice)
    mouseID = mice{i};
    if ~isfield(R, mouseID)
        continue
    end

    X = collectSingleMouseSignal(R.(mouseID), catName, sigName, hrsToPlot);

    switch lower(sigName)
        case 'cbv'
            X = maybeMedFilt_eventsBySamples(X, useMedianFilterCBV, medFiltWin);
        case 'gfp'
            X = maybeMedFilt_eventsBySamples(X, useMedianFilterGFP, medFiltWin);
        case 'pupil'
            X = maybeMedFilt_eventsBySamples(X, useMedianFilterPupil, medFiltWin);
    end

    if isempty(X)
        MouseOut.(mouseID) = makeEmptyMouseFeatureStruct(sigName);
        continue
    end

    t = buildTimeVec30(X);
    perTrial = extractPerTrialFeatures(X, t, sigName, cbvNegativePeakWin, gfpNegativePeakWin, pupilPositivePeakWin, pupilValueTime);
    perMouse = collapseTrialFeaturesToMouse(perTrial, sigName);

    MouseOut.(mouseID) = perMouse;
    MouseOut.(mouseID).nTrials = size(X,1);
    MouseOut.(mouseID).trialFeatures = perTrial;
end
end

function perTrial = extractPerTrialFeatures(X, t, sigName, cbvNegativePeakWin, gfpNegativePeakWin, pupilPositivePeakWin, pupilValueTime)
nTrials = size(X,1);

switch lower(sigName)
    case 'pupil'
        perTrial.TimeToPeak = nan(nTrials,1);
        perTrial.PeakValue  = nan(nTrials,1);
        perTrial.ValueAt9s  = nan(nTrials,1);

        for tr = 1:nTrials
            y = X(tr,:);
            F = extractPupilFeaturesOneTrial(t, y, pupilPositivePeakWin, pupilValueTime);
            perTrial.TimeToPeak(tr) = F.TimeToPeak;
            perTrial.PeakValue(tr)  = F.PeakValue;
            perTrial.ValueAt9s(tr)  = F.ValueAt9s;
        end

    case 'gfp'
        perTrial.TimeToTrough = nan(nTrials,1);
        perTrial.TroughValue  = nan(nTrials,1);

        for tr = 1:nTrials
            y = X(tr,:);
            F = extractNegativeSignalFeaturesOneTrial(t, y, gfpNegativePeakWin);
            perTrial.TimeToTrough(tr) = F.TimeToTrough;
            perTrial.TroughValue(tr)  = F.TroughValue;
        end

    case 'cbv'
        perTrial.TimeToTrough = nan(nTrials,1);
        perTrial.TroughValue  = nan(nTrials,1);

        for tr = 1:nTrials
            y = X(tr,:);
            F = extractNegativeSignalFeaturesOneTrial(t, y, cbvNegativePeakWin);
            perTrial.TimeToTrough(tr) = F.TimeToTrough;
            perTrial.TroughValue(tr)  = F.TroughValue;
        end

    otherwise
        error('Unknown sigName: %s', sigName);
end
end

function F = extractPupilFeaturesOneTrial(t, y, peakWin, valueTime)
F.TimeToPeak = NaN;
F.PeakValue  = NaN;
F.ValueAt9s  = NaN;

if isempty(t) || isempty(y) || all(isnan(y))
    return
end

idxPeak = t >= peakWin(1) & t <= peakWin(2) & ~isnan(y);
if any(idxPeak)
    tpk = t(idxPeak);
    ypk = y(idxPeak);
    [peakVal, loc] = max(ypk);
    F.PeakValue  = peakVal;
    F.TimeToPeak = tpk(loc);
end

idxVal = findClosestIndex(t, valueTime);
if ~isempty(idxVal) && idxVal >= 1 && idxVal <= numel(y)
    F.ValueAt9s = y(idxVal);
end
end

function F = extractNegativeSignalFeaturesOneTrial(t, y, peakWin)
F.TimeToTrough = NaN;
F.TroughValue  = NaN;

if isempty(t) || isempty(y) || all(isnan(y))
    return
end

idx = t >= peakWin(1) & t <= peakWin(2) & ~isnan(y);
if ~any(idx)
    return
end

tt = t(idx);
yy = y(idx);

[troughVal, loc] = min(yy);
F.TroughValue  = troughVal;
F.TimeToTrough = tt(loc);
end


function aucVal = signedAUCBetweenZeroCrossingsAroundTrough(t, y, troughTime)
aucVal = NaN;

if isempty(t) || isempty(y) || isnan(troughTime)
    return
end

% force column vectors
t = t(:);
y = y(:);

idxT = findClosestIndex(t, troughTime);
if isempty(idxT) || isnan(y(idxT))
    return
end

% -------- find zero crossing before trough --------
tLeft = NaN;
for i = idxT-1:-1:1
    if any(isnan([y(i), y(i+1)]))
        continue
    end

    if y(i) == 0
        tLeft = t(i);
        break
    elseif y(i+1) == 0
        tLeft = t(i+1);
        break
    elseif y(i)*y(i+1) < 0
        tLeft = interpZero(t(i), y(i), t(i+1), y(i+1));
        break
    end
end

% -------- find zero crossing after trough --------
tRight = NaN;
for i = idxT:(numel(t)-1)
    if any(isnan([y(i), y(i+1)]))
        continue
    end

    if y(i) == 0
        tRight = t(i);
        break
    elseif y(i+1) == 0
        tRight = t(i+1);
        break
    elseif y(i)*y(i+1) < 0
        tRight = interpZero(t(i), y(i), t(i+1), y(i+1));
        break
    end
end

if isnan(tLeft) || isnan(tRight) || tRight <= tLeft
    return
end

% interior points between the 2 zero crossings
mask = (t > tLeft) & (t < tRight) & ~isnan(y);

ts = [tLeft; t(mask); tRight];
ys = [0;     y(mask); 0];

if numel(ts) < 2
    return
end

aucVal = trapz(ts, ys);
end

function tCross = firstZeroCrossingInWindow(t, y, tStart, tEnd)
tCross = NaN;

if isempty(t) || isempty(y)
    return
end

idx = find(t >= tStart & t <= tEnd);
if numel(idx) < 2
    return
end

for k = 1:numel(idx)-1
    i1 = idx(k);
    i2 = idx(k+1);

    if any(isnan([y(i1), y(i2)]))
        continue
    end

    if y(i1) == 0
        tCross = t(i1);
        return
    elseif y(i2) == 0
        tCross = t(i2);
        return
    elseif y(i1)*y(i2) < 0
        tCross = interpZero(t(i1), y(i1), t(i2), y(i2));
        return
    end
end
end

function tz = interpZero(t1, y1, t2, y2)
if y2 == y1
    tz = mean([t1 t2]);
else
    tz = t1 - y1*(t2 - t1)/(y2 - y1);
end
end

function idx = findClosestIndex(t, t0)
[~, idx] = min(abs(t - t0));
if isempty(idx) || isnan(idx)
    idx = [];
end
end

function out = collapseTrialFeaturesToMouse(perTrial, sigName)
out = makeEmptyMouseFeatureStruct(sigName);

fns = fieldnames(perTrial);
for i = 1:numel(fns)
    fn = fns{i};
    out.(fn) = mean(perTrial.(fn), 'omitnan');
end
end

function out = makeEmptyMouseFeatureStruct(sigName)
switch lower(sigName)
    case 'pupil'
        out = struct( ...
            'TimeToPeak',NaN, ...
            'PeakValue',NaN, ...
            'ValueAt9s',NaN, ...
            'nTrials',0, ...
            'trialFeatures',struct());
    case {'gfp','cbv'}
        out = struct( ...
            'TimeToTrough',NaN, ...
            'TroughValue',NaN, ...
            'nTrials',0, ...
            'trialFeatures',struct());
    otherwise
        error('Unknown sigName: %s', sigName);
end
end


%% =====================================================================
%                         STATS HELPERS
% ======================================================================
function vals = getMetricVectorFromMouseStruct(S, metricName)
vals = [];
if isempty(S) || ~isstruct(S)
    return
end

mice = fieldnames(S);
tmp = nan(numel(mice),1);
for i = 1:numel(mice)
    if isfield(S.(mice{i}), metricName)
        tmp(i) = S.(mice{i}).(metricName);
    end
end
vals = tmp(~isnan(tmp));
end

function [mouseIDs, vehicleVals, prazosinVals] = getPairedMetricVectorsFromMouseStruct(VehS, PrazS, metricName)
mouseIDs = {};
vehicleVals = [];
prazosinVals = [];

if isempty(VehS) || isempty(PrazS) || ~isstruct(VehS) || ~isstruct(PrazS)
    return
end

vehMice = fieldnames(VehS);
prazMice = fieldnames(PrazS);
commonMice = intersect(vehMice, prazMice, 'stable');

for i = 1:numel(commonMice)
    mouseID = commonMice{i};
    if ~isfield(VehS.(mouseID), metricName) || ~isfield(PrazS.(mouseID), metricName)
        continue
    end
    v = VehS.(mouseID).(metricName);
    p = PrazS.(mouseID).(metricName);
    if ~isnan(v) && ~isnan(p)
        mouseIDs{end+1,1} = mouseID; %#ok<AGROW>
        vehicleVals(end+1,1) = v; %#ok<AGROW>
        prazosinVals(end+1,1) = p; %#ok<AGROW>
    end
end
end

function statsRes = runPairedTTestFromMouseStruct(VehS, PrazS, metricName, alphaVal)
[pairedMice, vehicleVals, prazosinVals] = getPairedMetricVectorsFromMouseStruct(VehS, PrazS, metricName);

statsRes = struct();
statsRes.test              = 'paired t-test';
statsRes.metric            = metricName;
statsRes.alpha             = alphaVal;
statsRes.pairedMice        = pairedMice;
statsRes.nPairs            = numel(vehicleVals);
statsRes.meanVehicle       = mean(vehicleVals,'omitnan');
statsRes.meanPrazosin      = mean(prazosinVals,'omitnan');
statsRes.semVehicle        = sem_local(vehicleVals);
statsRes.semPrazosin       = sem_local(prazosinVals);
statsRes.sdVehicle         = std(vehicleVals,0,'omitnan');
statsRes.sdPrazosin        = std(prazosinVals,0,'omitnan');
statsRes.meanDifference    = mean(prazosinVals - vehicleVals,'omitnan');
statsRes.h_uncorrected     = NaN;
statsRes.p_uncorrected     = NaN;
statsRes.p_fdr             = NaN;
statsRes.h_fdr             = NaN;
statsRes.ci                = [NaN NaN];
statsRes.tstat             = NaN;
statsRes.df                = NaN;
statsRes.vehicleVals       = vehicleVals;
statsRes.prazosinVals      = prazosinVals;

if numel(vehicleVals) >= 2
    [h,p,ci,st] = ttest(vehicleVals, prazosinVals, 'Alpha', alphaVal);
    statsRes.h_uncorrected = h;
    statsRes.p_uncorrected = p;
    statsRes.ci = ci;
    if isstruct(st)
        if isfield(st,'tstat'), statsRes.tstat = st.tstat; end
        if isfield(st,'df'),    statsRes.df    = st.df; end
    end
end
end

function StatsOut = applyBH_FDR_to_StatsOut(StatsOut, signalList, metricNames, statsCats, alphaVal)
pVals = [];
idxMap = {};

for sIdx = 1:numel(signalList)
    sigName = signalList{sIdx};
    mets = metricNames.(sigName);
    for c = 1:numel(statsCats)
        catName = statsCats{c};
        for m = 1:numel(mets)
            met = mets{m};
            curP = StatsOut.(sigName).(catName).stats.(met).p_uncorrected;
            if ~isnan(curP)
                pVals(end+1,1) = curP; %#ok<AGROW>
                idxMap(end+1,:) = {sigName, catName, met}; %#ok<AGROW>
            end
        end
    end
end

[qVals, hVals] = bh_fdr_local(pVals, alphaVal);

for i = 1:numel(pVals)
    sigName = idxMap{i,1};
    catName = idxMap{i,2};
    met     = idxMap{i,3};
    StatsOut.(sigName).(catName).stats.(met).p_fdr = qVals(i);
    StatsOut.(sigName).(catName).stats.(met).h_fdr = hVals(i);
end

StatsOut.meta.fdr.method = 'Benjamini-Hochberg across all non-NaN paired tests in this run';
StatsOut.meta.fdr.alpha  = alphaVal;
StatsOut.meta.fdr.nTests = numel(pVals);
end

function [qVals, hVals] = bh_fdr_local(pVals, alphaVal)
qVals = nan(size(pVals));
hVals = false(size(pVals));
valid = ~isnan(pVals);
p = pVals(valid);
M = numel(p);
if M == 0
    return
end
[pSort, order] = sort(p(:), 'ascend');
qSort = pSort .* M ./ (1:M)';
for i = M-1:-1:1
    qSort(i) = min(qSort(i), qSort(i+1));
end
qSort = min(qSort, 1);
q = nan(M,1);
q(order) = qSort;
qVals(valid) = q;
hVals(valid) = q <= alphaVal;
end

function s = sem_local(x)
x = x(~isnan(x));
if isempty(x)
    s = NaN;
else
    s = std(x,0) / sqrt(numel(x));
end
end


%% =====================================================================
%                         SUMMARY PLOTTING
% ======================================================================
function fig = plotCombinedStatsFigure(StatsOut, statsCats, statsCatNames, signalList, metricNames, ...
    colVehicleCBV, colPrazosinCBV, colVehicleGFP, colPrazosinGFP, colVehiclePupil, colPrazosinPupil, ...
    dotJitter, summarySEM, hrTag)

fig = figure('Color','w','Position',[160 80 1450 900]);
tlo = tiledlayout(fig,3,3,'Padding','compact','TileSpacing','compact');
sgtitle(tlo, sprintf('Vehicle vs Prazosin paired feature statistics%s', hrTag));

plotList = { ...
    'CBV',   'TimeToTrough'; ...
    'CBV',   'TroughValue'; ...
    'GFP',   'TimeToTrough'; ...
    'GFP',   'TroughValue'; ...
    'Pupil', 'TimeToPeak'; ...
    'Pupil', 'PeakValue'; ...
    'Pupil', 'ValueAt9s'};

for pIdx = 1:size(plotList,1)
    sigName = plotList{pIdx,1};
    met     = plotList{pIdx,2};
    ax = nexttile(tlo,pIdx); hold(ax,'on');
    axis(ax,'square');

    [colV, colP] = getStatsColorsForSignal(sigName, colVehicleCBV, colPrazosinCBV, colVehicleGFP, colPrazosinGFP, colVehiclePupil, colPrazosinPupil);
    [ttl, ylab] = getMetricTitleAndYLabel(sigName, met, StatsOut.meta);

    xCenters = 1:numel(statsCats);
    xV = xCenters - 0.16;
    xP = xCenters + 0.16;
    barWidth = 0.26;
    yAll = [];

    for c = 1:numel(statsCats)
        catName = statsCats{c};
        if ~isfield(StatsOut.(sigName), catName) || ~isfield(StatsOut.(sigName).(catName).stats, met)
            continue
        end

        stat = StatsOut.(sigName).(catName).stats.(met);
        v = stat.vehicleVals(:);
        p = stat.prazosinVals(:);
        nPairs = numel(v);

        if isempty(v) || isempty(p)
            continue
        end

        if summarySEM
            errV = sem_local(v);
            errP = sem_local(p);
        else
            errV = std(v,0,'omitnan');
            errP = std(p,0,'omitnan');
        end

        muV = mean(v,'omitnan');
        muP = mean(p,'omitnan');

        b1 = bar(ax, xV(c), muV, barWidth, 'FaceColor', colV, 'EdgeColor', max(colV*0.65,0), 'LineWidth', 1.2);
        b1.ShowBaseLine = 'off';
        b2 = bar(ax, xP(c), muP, barWidth, 'FaceColor', colP, 'EdgeColor', max(colP*0.65,0), 'LineWidth', 1.2);
        b2.ShowBaseLine = 'off';

        errorbar(ax, xV(c), muV, errV, 'Color', max(colV*0.45,0), 'LineStyle','none', 'LineWidth',1.2, 'CapSize',8);
        errorbar(ax, xP(c), muP, errP, 'Color', max(colP*0.45,0), 'LineStyle','none', 'LineWidth',1.2, 'CapSize',8);

        for i = 1:nPairs
            x1 = xV(c) + dotJitter*(rand(1) - 0.5);
            x2 = xP(c) + dotJitter*(rand(1) - 0.5);
            plot(ax, [x1 x2], [v(i) p(i)], '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.8);
            scatter(ax, x1, v(i), 40, 'o', 'MarkerFaceColor', colV, 'MarkerEdgeColor','w', 'LineWidth',0.8);
            scatter(ax, x2, p(i), 40, 'o', 'MarkerFaceColor', colP, 'MarkerEdgeColor','w', 'LineWidth',0.8);
        end

        yAll = [yAll; v(:); p(:)]; %#ok<AGROW>
    end

    set(ax,'XTick',xCenters,'XTickLabel',statsCatNames);
    xtickangle(ax,0);
    xlim(ax,[0.5 numel(statsCats)+0.5]);
    ylabel(ax, ylab);
    title(ax, ttl);
    box(ax,'off');

    if ~isempty(yAll) && any(~isnan(yAll))
        yBot = min(yAll, [], 'omitnan');
        yTop = max(yAll, [], 'omitnan');
        yrng = yTop - yBot;
        if yrng == 0, yrng = max(abs(yTop),1); end
        ylim(ax, [yBot - 0.12*yrng, yTop + 0.45*yrng]);

        yl = ylim(ax);
        yTextBase = yTop + 0.13*yrng;
        yStep = 0.09*yrng;
        for c = 1:numel(statsCats)
            catName = statsCats{c};
            if ~isfield(StatsOut.(sigName), catName) || ~isfield(StatsOut.(sigName).(catName).stats, met)
                continue
            end
            stat = StatsOut.(sigName).(catName).stats.(met);
            if isempty(stat.vehicleVals) || isempty(stat.prazosinVals)
                continue
            end
            yLine = min(yTextBase + yStep*(c-1)/max(numel(statsCats),1), yl(2)-0.06*(yl(2)-yl(1)));
            plot(ax, [xV(c) xP(c)], [yLine yLine], '-', 'Color', [0.15 0.15 0.15], 'LineWidth',1.0);
            text(mean([xV(c) xP(c)]), yLine + 0.02*yrng, pAndQToStr(stat.p_uncorrected, stat.p_fdr), ...
                'HorizontalAlignment','center', 'VerticalAlignment','bottom', 'FontSize',8);
        end
    end

    if pIdx == 1
        h1 = plot(ax, nan, nan, 's', 'MarkerFaceColor', colV, 'MarkerEdgeColor', max(colV*0.65,0), 'LineStyle','none', 'MarkerSize',8);
        h2 = plot(ax, nan, nan, 's', 'MarkerFaceColor', colP, 'MarkerEdgeColor', max(colP*0.65,0), 'LineStyle','none', 'MarkerSize',8);
        L = legend(ax,[h1 h2],{'Vehicle','Prazosin'},'Location','best');
        set(L,'Box','off');
    end
end

axInfo = nexttile(tlo,8); axis(axInfo,'off');
text(axInfo,0,0.85,sprintf('Stats: paired t-test on mouse-matched means'), 'FontSize',12, 'FontWeight','bold');
text(axInfo,0,0.65,sprintf('FDR: Benjamini-Hochberg across %d tests', StatsOut.meta.fdr.nTests), 'FontSize',11);
text(axInfo,0,0.48,sprintf('CBV negative peak window: %.1f-%.1f s', StatsOut.meta.cbvNegativePeakWin(1), StatsOut.meta.cbvNegativePeakWin(2)), 'FontSize',10);
text(axInfo,0,0.34,sprintf('CaMKIIa negative peak window: %.1f-%.1f s', StatsOut.meta.gfpNegativePeakWin(1), StatsOut.meta.gfpNegativePeakWin(2)), 'FontSize',10);
text(axInfo,0,0.20,sprintf('Pupil positive peak window: %.1f-%.1f s; value at %.1f s', StatsOut.meta.pupilPositivePeakWin(1), StatsOut.meta.pupilPositivePeakWin(2), StatsOut.meta.pupilValueTime), 'FontSize',10);

axEmpty = nexttile(tlo,9); axis(axEmpty,'off');
end

function [colV, colP] = getStatsColorsForSignal(sigName, colVehicleCBV, colPrazosinCBV, colVehicleGFP, colPrazosinGFP, colVehiclePupil, colPrazosinPupil)
switch lower(sigName)
    case 'cbv'
        colV = colVehicleCBV;
        colP = colPrazosinCBV;
    case 'gfp'
        colV = colVehicleGFP;
        colP = colPrazosinGFP;
    case 'pupil'
        colV = colVehiclePupil;
        colP = colPrazosinPupil;
    otherwise
        colV = [0.4 0.4 0.4];
        colP = [0.8 0.4 0.1];
end
end

function [ttl, ylab] = getMetricTitleAndYLabel(sigName, met, meta)
switch lower(sigName)
    case 'cbv'
        switch met
            case 'TimeToTrough'
                ttl = sprintf('CBV negative peak time (%.0f-%.0f s)', meta.cbvNegativePeakWin(1), meta.cbvNegativePeakWin(2));
                ylab = 'Time (s)';
            case 'TroughValue'
                ttl = sprintf('CBV negative peak value (%.0f-%.0f s)', meta.cbvNegativePeakWin(1), meta.cbvNegativePeakWin(2));
                ylab = '\DeltaF/F (%)';
            otherwise
                ttl = met; ylab = '';
        end
    case 'gfp'
        switch met
            case 'TimeToTrough'
                ttl = sprintf('CaMKIIa negative peak time (%.0f-%.0f s)', meta.gfpNegativePeakWin(1), meta.gfpNegativePeakWin(2));
                ylab = 'Time (s)';
            case 'TroughValue'
                ttl = sprintf('CaMKIIa negative peak value (%.0f-%.0f s)', meta.gfpNegativePeakWin(1), meta.gfpNegativePeakWin(2));
                ylab = '\DeltaF/F (%)';
            otherwise
                ttl = met; ylab = '';
        end
    case 'pupil'
        switch met
            case 'TimeToPeak'
                ttl = sprintf('Pupil positive peak time (%.0f-%.0f s)', meta.pupilPositivePeakWin(1), meta.pupilPositivePeakWin(2));
                ylab = 'Time (s)';
            case 'PeakValue'
                ttl = sprintf('Pupil positive peak value (%.0f-%.0f s)', meta.pupilPositivePeakWin(1), meta.pupilPositivePeakWin(2));
                ylab = 'Pupil (zD)';
            case 'ValueAt9s'
                ttl = sprintf('Pupil value at %.1f s', meta.pupilValueTime);
                ylab = 'Pupil (zD)';
            otherwise
                ttl = met; ylab = '';
        end
    otherwise
        ttl = met; ylab = '';
end
end

function s = pAndQToStr(p, q)
if isnan(p)
    s = 'p = NaN';
elseif isnan(q)
    s = sprintf('p = %.3g', p);
else
    s = sprintf('p = %.3g, q = %.3g', p, q);
end
end

function s = pToStr(p)
if isnan(p)
    s = 'p = NaN';
elseif p < 1e-3
    s = 'p < 0.001';
else
    s = sprintf('p = %.3f', p);
end
end

function namesOut = prettyCatNames(statsCats)
namesOut = statsCats;
for i = 1:numel(namesOut)
    switch upper(strrep(namesOut{i},' ',''))
        case 'NREM_W'
            namesOut{i} = 'NREM W';
        case 'NREM_NW'
            namesOut{i} = 'NREM nW';
        otherwise
            % leave as is
    end
end
end


%% =====================================================================
%                         SAVE
% ======================================================================
function saveFigure3(f, outDir, baseName)
savefig(f, fullfile(outDir, [baseName '.fig']));
set(f,'Renderer','opengl');
print(f, fullfile(outDir, [baseName '.png']), '-dpng', '-r300');
set(f,'Renderer','painters');
print(f, fullfile(outDir, [baseName '.pdf']), '-dpdf', '-bestfit');
end

%% =====================================================================
%                         HOUR LABEL HELPERS
% ======================================================================
function tag = buildHourTag(hrsToPlot)
if isempty(hrsToPlot)
    tag = '';
else
    tag = sprintf(' | Hr %s', num2str(hrsToPlot));
end
end

function tag = hrTagFile(hrsToPlot)
if isempty(hrsToPlot)
    tag = '';
else
    s = sprintf('_Hr%s', strjoin(string(hrsToPlot), '_'));
    tag = char(s);
end
end