function StatsOut = Plot_PharmWhiskMovement_WaterVsPrazosin(varargin)
% Plot_PharmWhiskMovement_WaterVsPrazosin
%
% Runs from:
%   H:\CaMKIIa_Pharmacology
%
% Expects folders:
%   H:\CaMKIIa_Pharmacology\Water
%   H:\CaMKIIa_Pharmacology\Prazosin
%
% Expects files in each folder:
%   Whisk_results_sleep_SingleBaseline.mat   (or Whisk_results_sleep.mat)
%   Movement_results_sleep_SingleBaseline.mat (or Movement_results_sleep.mat)
%
% Compares:
%   1) Whisk 2 to 5 s   : Water vs Prazosin
%   2) Movement 2.5 to 5 s : Water vs Prazosin
%
% Makes:
%   1) Whisk CBV trace figure
%   2) Whisk GFP trace figure
%   3) Movement CBV trace figure
%   4) Movement GFP trace figure
%
% Optional:
%   Saves StatsOut with mouse-level metrics for Water vs Prazosin for each event type.
%
% Example:
% StatsOut = Plot_PharmWhiskMovement_WaterVsPrazosin( ...
%     'saveFigs','y', ...
%     'useMedianFilterCBV',true, ...
%     'useMedianFilterGFP',true, ...
%     'medFiltWin',15, ...
%     'xLim',[-5 15], ...
%     'statsCats',{'All','Awake','NREM_W','NREM_nW'}, ...
%     'statsAlpha',0.05, ...
%     'summarySEM',true, ...
%     'dotJitter',0.06);

%% -------------------- inputs --------------------
p = inputParser;
addParameter(p,'saveFigs','y',@(x)ischar(x)||isstring(x));
addParameter(p,'useMedianFilterCBV',true,@islogical);
addParameter(p,'useMedianFilterGFP',true,@islogical);
addParameter(p,'medFiltWin',15,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'xLim',[-5 15],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'ylims',struct('CBV',[-0.5 0.5],'GFP',[-1.5 4]),@isstruct);

addParameter(p,'animalIDs',[],@(x)ischar(x)||iscell(x)||isstring(x)||isempty(x));

addParameter(p,'statsCats',{'All','Awake','NREM_W','NREM_nW'},@(x)iscell(x)||isstring(x));
addParameter(p,'statsAlpha',0.05,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<1);
addParameter(p,'summarySEM',true,@islogical);
addParameter(p,'dotJitter',0.06,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
parse(p,varargin{:});

saveFigs           = char(p.Results.saveFigs);
useMedianFilterCBV = p.Results.useMedianFilterCBV;
useMedianFilterGFP = p.Results.useMedianFilterGFP;
medFiltWin         = round(p.Results.medFiltWin);
xLim               = p.Results.xLim;
ylims              = p.Results.ylims;
statsCats          = cellstr(p.Results.statsCats);
statsAlpha         = p.Results.statsAlpha;
summarySEM         = p.Results.summarySEM;
dotJitter          = p.Results.dotJitter;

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
colWaterCBV    = [0.85 0.10 0.10];
colPrazCBV     = [0.45 0.00 0.00];

colWaterGFP    = [0.00 0.35 0.85];
colPrazGFP     = [0.00 0.60 0.20];

colWaterFill   = [0.80 0.80 0.80];
colPrazFill    = [0.95 0.75 0.35];
colWaterEdge   = [0.15 0.15 0.15];
colPrazEdge    = [0.65 0.35 0.00];

colRect        = [0.35 0.35 0.35];
alphaRect      = 0.20;

%% -------------------- categories --------------------
catsTrace     = {'All','Awake','NREM_W','NREM_nW'};
catNamesTrace = {'All','Awake','NREM W','NREM nW'};

%% -------------------- load group data --------------------
W_whisk = loadEventResults(waterFolder, 'Whisk', animalIDs);
P_whisk = loadEventResults(prazosinFolder, 'Whisk', animalIDs);

W_move  = loadEventResults(waterFolder, 'Movement', animalIDs);
P_move  = loadEventResults(prazosinFolder, 'Movement', animalIDs);

%% -------------------- subgroup names --------------------
W_whisk.subgroup = findBestSubgroup(W_whisk.subgroups, ...
    ["2_to_5","2to5","2_5"], ...
    ["0p5_to_2","5_to_Inf"]);

P_whisk.subgroup = findBestSubgroup(P_whisk.subgroups, ...
    ["2_to_5","2to5","2_5"], ...
    ["0p5_to_2","5_to_Inf"]);

W_move.subgroup = findBestSubgroup(W_move.subgroups, ...
    ["2p5_to_5","2.5_to_5","2p5","2_5"], ...
    ["5_to_10","10_to_Inf"]);

P_move.subgroup = findBestSubgroup(P_move.subgroups, ...
    ["2p5_to_5","2.5_to_5","2p5","2_5"], ...
    ["5_to_10","10_to_Inf"]);

if isempty(W_whisk.subgroup) || isempty(P_whisk.subgroup)
    error('Could not find whisk 2 to 5 subgroup in one or both groups.');
end
if isempty(W_move.subgroup) || isempty(P_move.subgroup)
    error('Could not find movement 2.5 to 5 subgroup in one or both groups.');
end

%% =========================================================
%                    FIGURE 1: WHISK CBV
% ==========================================================
f1 = figure('Color','w','Position',[100 100 1100 850]);
tlo1 = tiledlayout(f1,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo1,'Whisk 2 to 5 s CBV: Water vs Prazosin');

for i = 1:numel(catsTrace)
    ax = nexttile(tlo1); hold(ax,'on');
    catName = catsTrace{i};

    W_cbv = collectEventCategoryOneSignal(W_whisk.R, W_whisk.mice, W_whisk.subgroup, catName, 'CBV', 'P_NE');
    P_cbv = collectEventCategoryOneSignal(P_whisk.R, P_whisk.mice, P_whisk.subgroup, catName, 'CBV', 'P_NE');

    W_cbv = maybeMedFilt_eventsBySamples(W_cbv, useMedianFilterCBV, medFiltWin);
    P_cbv = maybeMedFilt_eventsBySamples(P_cbv, useMedianFilterCBV, medFiltWin);

    t = buildTimeVec30(W_cbv, P_cbv);
    [Wm, Wci] = meanCI(W_cbv);
    [Pm, Pci] = meanCI(P_cbv);

    h = gobjects(0); labs = {};
    if ~isempty(Wm)
        ciPatch(ax, t, Wci, colWaterCBV, 0.10);
        h(end+1) = plot(ax, t, Wm, '-', 'Color', colWaterCBV, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Water CBV'; %#ok<AGROW>
    end
    if ~isempty(Pm)
        ciPatch(ax, t, Pci, colPrazCBV, 0.10);
        h(end+1) = plot(ax, t, Pm, '-', 'Color', colPrazCBV, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Prazosin CBV'; %#ok<AGROW>
    end

    ylabel(ax,'\DeltaF/F (%) CBV');
    if isfield(ylims,'CBV') && ~isempty(ylims.CBV), ylim(ax, ylims.CBV); end
    hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, 'Whisk');

    title(ax, catNamesTrace{i});
    xlabel(ax,'Time (s)');
    xlim(ax, xLim);
    axis(ax,'square'); box(ax,'off');

    if i == 1
        L = legend(ax, [h hRect], [labs {'Whisk'}], 'Location','southwest');
        set(L,'Box','off');
        try, L.ItemTokenSize = [10 10]; catch, end
    end
end

if strcmpi(saveFigs,'y')
    saveFigure3(f1, rootFolder, 'Whisk2to5_CBV_Water_vs_Prazosin');
end

%% =========================================================
%                    FIGURE 2: WHISK GFP
% ==========================================================
f2 = figure('Color','w','Position',[120 120 1100 850]);
tlo2 = tiledlayout(f2,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo2,'Whisk 2 to 5 s GFP: Water vs Prazosin');

for i = 1:numel(catsTrace)
    ax = nexttile(tlo2); hold(ax,'on');
    catName = catsTrace{i};

    W_gfp = collectEventCategoryOneSignal(W_whisk.R, W_whisk.mice, W_whisk.subgroup, catName, 'GFP', 'P_NE');
    P_gfp = collectEventCategoryOneSignal(P_whisk.R, P_whisk.mice, P_whisk.subgroup, catName, 'GFP', 'P_NE');

    W_gfp = maybeMedFilt_eventsBySamples(W_gfp, useMedianFilterGFP, medFiltWin);
    P_gfp = maybeMedFilt_eventsBySamples(P_gfp, useMedianFilterGFP, medFiltWin);

    t = buildTimeVec30(W_gfp, P_gfp);
    [Wm, Wci] = meanCI(W_gfp);
    [Pm, Pci] = meanCI(P_gfp);

    h = gobjects(0); labs = {};
    if ~isempty(Wm)
        ciPatch(ax, t, Wci, colWaterGFP, 0.08);
        h(end+1) = plot(ax, t, Wm, '-', 'Color', colWaterGFP, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Water GFP'; %#ok<AGROW>
    end
    if ~isempty(Pm)
        ciPatch(ax, t, Pci, colPrazGFP, 0.08);
        h(end+1) = plot(ax, t, Pm, '-', 'Color', colPrazGFP, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Prazosin GFP'; %#ok<AGROW>
    end

    ylabel(ax,'\DeltaF/F (%) GFP');
    if isfield(ylims,'GFP') && ~isempty(ylims.GFP), ylim(ax, ylims.GFP); end
    hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, 'Whisk');

    title(ax, catNamesTrace{i});
    xlabel(ax,'Time (s)');
    xlim(ax, xLim);
    axis(ax,'square'); box(ax,'off');

    if i == 1
        L = legend(ax, [h hRect], [labs {'Whisk'}], 'Location','southwest');
        set(L,'Box','off');
        try, L.ItemTokenSize = [10 10]; catch, end
    end
end

if strcmpi(saveFigs,'y')
    saveFigure3(f2, rootFolder, 'Whisk2to5_GFP_Water_vs_Prazosin');
end

%% =========================================================
%                  FIGURE 3: MOVEMENT CBV
% ==========================================================
f3 = figure('Color','w','Position',[140 120 1100 850]);
tlo3 = tiledlayout(f3,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo3,'Movement 2.5 to 5 s CBV: Water vs Prazosin');

for i = 1:numel(catsTrace)
    ax = nexttile(tlo3); hold(ax,'on');
    catName = catsTrace{i};

    W_cbv = collectEventCategoryOneSignal(W_move.R, W_move.mice, W_move.subgroup, catName, 'CBV', 'P_NE');
    P_cbv = collectEventCategoryOneSignal(P_move.R, P_move.mice, P_move.subgroup, catName, 'CBV', 'P_NE');

    W_cbv = maybeMedFilt_eventsBySamples(W_cbv, useMedianFilterCBV, medFiltWin);
    P_cbv = maybeMedFilt_eventsBySamples(P_cbv, useMedianFilterCBV, medFiltWin);

    t = buildTimeVec30(W_cbv, P_cbv);
    [Wm, Wci] = meanCI(W_cbv);
    [Pm, Pci] = meanCI(P_cbv);

    h = gobjects(0); labs = {};
    if ~isempty(Wm)
        ciPatch(ax, t, Wci, colWaterCBV, 0.10);
        h(end+1) = plot(ax, t, Wm, '-', 'Color', colWaterCBV, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Water CBV'; %#ok<AGROW>
    end
    if ~isempty(Pm)
        ciPatch(ax, t, Pci, colPrazCBV, 0.10);
        h(end+1) = plot(ax, t, Pm, '-', 'Color', colPrazCBV, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Prazosin CBV'; %#ok<AGROW>
    end

    ylabel(ax,'\DeltaF/F (%) CBV');
    if isfield(ylims,'CBV') && ~isempty(ylims.CBV), ylim(ax, ylims.CBV); end
    hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, 'Movement');

    title(ax, catNamesTrace{i});
    xlabel(ax,'Time (s)');
    xlim(ax, xLim);
    axis(ax,'square'); box(ax,'off');

    if i == 1
        L = legend(ax, [h hRect], [labs {'Movement'}], 'Location','southwest');
        set(L,'Box','off');
        try, L.ItemTokenSize = [10 10]; catch, end
    end
end

if strcmpi(saveFigs,'y')
    saveFigure3(f3, rootFolder, 'Movement2p5to5_CBV_Water_vs_Prazosin');
end

%% =========================================================
%                  FIGURE 4: MOVEMENT GFP
% ==========================================================
f4 = figure('Color','w','Position',[160 120 1100 850]);
tlo4 = tiledlayout(f4,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo4,'Movement 2.5 to 5 s GFP: Water vs Prazosin');

for i = 1:numel(catsTrace)
    ax = nexttile(tlo4); hold(ax,'on');
    catName = catsTrace{i};

    W_gfp = collectEventCategoryOneSignal(W_move.R, W_move.mice, W_move.subgroup, catName, 'GFP', 'P_NE');
    P_gfp = collectEventCategoryOneSignal(P_move.R, P_move.mice, P_move.subgroup, catName, 'GFP', 'P_NE');

    W_gfp = maybeMedFilt_eventsBySamples(W_gfp, useMedianFilterGFP, medFiltWin);
    P_gfp = maybeMedFilt_eventsBySamples(P_gfp, useMedianFilterGFP, medFiltWin);

    t = buildTimeVec30(W_gfp, P_gfp);
    [Wm, Wci] = meanCI(W_gfp);
    [Pm, Pci] = meanCI(P_gfp);

    h = gobjects(0); labs = {};
    if ~isempty(Wm)
        ciPatch(ax, t, Wci, colWaterGFP, 0.08);
        h(end+1) = plot(ax, t, Wm, '-', 'Color', colWaterGFP, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Water GFP'; %#ok<AGROW>
    end
    if ~isempty(Pm)
        ciPatch(ax, t, Pci, colPrazGFP, 0.08);
        h(end+1) = plot(ax, t, Pm, '-', 'Color', colPrazGFP, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Prazosin GFP'; %#ok<AGROW>
    end

    ylabel(ax,'\DeltaF/F (%) GFP');
    if isfield(ylims,'GFP') && ~isempty(ylims.GFP), ylim(ax, ylims.GFP); end
    hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, 'Movement');

    title(ax, catNamesTrace{i});
    xlabel(ax,'Time (s)');
    xlim(ax, xLim);
    axis(ax,'square'); box(ax,'off');

    if i == 1
        L = legend(ax, [h hRect], [labs {'Movement'}], 'Location','southwest');
        set(L,'Box','off');
        try, L.ItemTokenSize = [10 10]; catch, end
    end
end

if strcmpi(saveFigs,'y')
    saveFigure3(f4, rootFolder, 'Movement2p5to5_GFP_Water_vs_Prazosin');
end

%% -------------------- optional stats output --------------------
StatsOut = struct();
StatsOut.meta.rootFolder = rootFolder;
StatsOut.meta.whiskSubgroup = W_whisk.subgroup;
StatsOut.meta.movementSubgroup = W_move.subgroup;
StatsOut.meta.statsCats = statsCats;
StatsOut.meta.statsAlpha = statsAlpha;
StatsOut.meta.summarySEM = summarySEM;
StatsOut.meta.animalIDs = animalIDs;

eventTypes = {'Whisk','Movement'};
signalTypes = {'CBV','GFP'};

for e = 1:numel(eventTypes)
    ev = eventTypes{e};

    switch lower(ev)
        case 'whisk'
            WG = W_whisk;
            PG = P_whisk;
            subgroupName = W_whisk.subgroup;
        case 'movement'
            WG = W_move;
            PG = P_move;
            subgroupName = W_move.subgroup;
    end

    StatsOut.(ev) = struct();

    for c = 1:numel(statsCats)
        catName = statsCats{c};

        for s = 1:numel(signalTypes)
            sig = signalTypes{s};

            W_mouse = extractMouseLevelFeatures_group_event(WG.R, WG.mice, subgroupName, catName, sig, ...
                useMedianFilterCBV, useMedianFilterGFP, medFiltWin);
            P_mouse = extractMouseLevelFeatures_group_event(PG.R, PG.mice, subgroupName, catName, sig, ...
                useMedianFilterCBV, useMedianFilterGFP, medFiltWin);

            StatsOut.(ev).(sig).(catName).Water = W_mouse;
            StatsOut.(ev).(sig).(catName).Prazosin = P_mouse;

            metricList = {'TimeToTrough','TroughValue','AUC_0to10','ReturnToBaseline'};
            for m = 1:numel(metricList)
                met = metricList{m};
                wv = getMetricVectorFromMouseStruct(W_mouse, met);
                pv = getMetricVectorFromMouseStruct(P_mouse, met);
                StatsOut.(ev).(sig).(catName).stats.(met) = runTTest2(wv, pv, statsAlpha);
            end
        end
    end
end

if strcmpi(saveFigs,'y')
    save(fullfile(rootFolder,'WhiskMovement_Water_vs_Prazosin_Stats.mat'),'StatsOut');
end

end

%% =====================================================================
%                           LOAD RESULTS
% ======================================================================
function S = loadEventResults(groupFolder, eventName, animalIDs)

switch lower(eventName)
    case 'whisk'
        sleepSingle = fullfile(groupFolder,'Whisk_results_sleep_SingleBaseline.mat');
        sleepStd    = fullfile(groupFolder,'Whisk_results_sleep.mat');
        resultVar   = 'Whisk_results';
    case 'movement'
        sleepSingle = fullfile(groupFolder,'Movement_results_sleep_SingleBaseline.mat');
        sleepStd    = fullfile(groupFolder,'Movement_results_sleep.mat');
        resultVar   = 'Movement_results';
    otherwise
        error('Unknown eventName: %s', eventName);
end

if exist(sleepSingle,'file') == 2
    fileToLoad = sleepSingle;
elseif exist(sleepStd,'file') == 2
    fileToLoad = sleepStd;
else
    error('Could not find %s sleep result file in %s', eventName, groupFolder);
end

tmp = load(fileToLoad);

if isfield(tmp,resultVar)
    R = tmp.(resultVar);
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
S.subgroups = listSubgroupsPresent(R, fieldnames(R));

allMice = fieldnames(R);
if isempty(animalIDs)
    S.mice = allMice;
else
    S.mice = intersect(allMice, animalIDs, 'stable');
    if isempty(S.mice)
        error('None of the requested animalIDs were found in %s', fileToLoad);
    end
end
end

%% =====================================================================
%                        COLLECT ONE SIGNAL
% ======================================================================
function M = collectEventCategoryOneSignal(R, mice, subgroupName, catName, blockName, hemiTag)
M = [];

for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id), continue; end
    if ~isfield(R.(id), subgroupName), continue; end

    node = R.(id).(subgroupName);

    if isfield(node, catName) && isstruct(node.(catName))
        S = node.(catName);
    else
        continue
    end

    if strcmpi(blockName,'CBV')
        X = getMatrixAnyCBV(S, hemiTag);
    else
        X = getMatrixAnyGFP(S, hemiTag);
    end

    if ~isempty(X)
        M = [M; X]; %#ok<AGROW>
    end
end
end

%% =====================================================================
%                       SUBGROUP HELPERS
% ======================================================================
function subgroups = listSubgroupsPresent(R, mice)
subgroups = {};
seen = containers.Map('KeyType','char','ValueType','logical');

for i = 1:numel(mice)
    m = mice{i};
    if ~isfield(R,m), continue; end
    fns = fieldnames(R.(m));
    for k = 1:numel(fns)
        fn = fns{k};
        if ~seen.isKey(fn) && isstruct(R.(m).(fn))
            seen(fn) = true;
            subgroups{end+1} = fn; %#ok<AGROW>
        end
    end
end
end

function sg = findBestSubgroup(subgroups, includePatterns, excludePatterns)
sg = '';
subsLower = lower(string(subgroups));

for i = 1:numel(includePatterns)
    inc = lower(string(includePatterns(i)));
    idx = contains(subsLower, inc);
    if any(idx)
        cand = string(subgroups{find(idx,1,'first')});
        bad = false;
        for j = 1:numel(excludePatterns)
            if contains(lower(cand), lower(string(excludePatterns(j))))
                bad = true;
                break
            end
        end
        if ~bad
            sg = char(cand);
            return
        end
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
function MouseOut = extractMouseLevelFeatures_group_event(R, mice, subgroupName, catName, sigName, ...
    useMedianFilterCBV, useMedianFilterGFP, medFiltWin)

MouseOut = struct();

for i = 1:numel(mice)
    mouseID = mice{i};
    if ~isfield(R, mouseID) || ~isfield(R.(mouseID), subgroupName)
        continue
    end

    node = R.(mouseID).(subgroupName);
    if ~isfield(node, catName) || ~isstruct(node.(catName))
        MouseOut.(mouseID) = makeEmptyMouseFeatureStruct(sigName);
        continue
    end

    S = node.(catName);

    switch lower(sigName)
        case 'cbv'
            X = getMatrixAnyCBV(S, 'P_NE');
            X = maybeMedFilt_eventsBySamples(X, useMedianFilterCBV, medFiltWin);
        case 'gfp'
            X = getMatrixAnyGFP(S, 'P_NE');
            X = maybeMedFilt_eventsBySamples(X, useMedianFilterGFP, medFiltWin);
        otherwise
            error('Unknown sigName: %s', sigName);
    end

    if isempty(X)
        MouseOut.(mouseID) = makeEmptyMouseFeatureStruct(sigName);
        continue
    end

    t = buildTimeVec30(X);
    perTrial = extractPerTrialFeatures(X, t, sigName);
    perMouse = collapseTrialFeaturesToMouse(perTrial, sigName);

    MouseOut.(mouseID) = perMouse;
    MouseOut.(mouseID).nTrials = size(X,1);
    MouseOut.(mouseID).trialFeatures = perTrial;
end
end

function saveFigure3(figHandle, saveDir, baseName)
% saveFigure3
% Saves figure as .fig, .png, and .pdf

if nargin < 1 || isempty(figHandle) || ~ishandle(figHandle)
    error('saveFigure3:InvalidFigure', 'figHandle must be a valid figure handle.');
end
if nargin < 2 || isempty(saveDir)
    saveDir = pwd;
end
if nargin < 3 || isempty(baseName)
    baseName = 'Figure';
end

if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

figFile = fullfile(saveDir, [baseName '.fig']);
pngFile = fullfile(saveDir, [baseName '.png']);
pdfFile = fullfile(saveDir, [baseName '.pdf']);

savefig(figHandle, figFile);

try
    set(figHandle, 'Renderer', 'painters');
catch
end

print(figHandle, pngFile, '-dpng', '-r300');
print(figHandle, pdfFile, '-dpdf', '-painters');
end


function S = makeEmptyMouseFeatureStruct(sigName)
S = struct();
S.nTrials = 0;
S.trialFeatures = struct();

switch lower(sigName)
    case {'cbv','gfp'}
        S.TimeToTrough    = NaN;
        S.TroughValue     = NaN;
        S.AUC_0to10       = NaN;
        S.ReturnToBaseline = NaN;
    otherwise
        error('Unknown sigName: %s', sigName);
end
end

function perTrial = extractPerTrialFeatures(X, t, sigName)
nTrials = size(X,1);

switch lower(sigName)
    case 'gfp'
        perTrial.TimeToTrough     = nan(nTrials,1);
        perTrial.TroughValue      = nan(nTrials,1);
        perTrial.AUC_0to10        = nan(nTrials,1);
        perTrial.ReturnToBaseline = nan(nTrials,1);

        for tr = 1:nTrials
            y = X(tr,:);
            F = extractNegativeSignalFeaturesOneTrial(t, y);
            perTrial.TimeToTrough(tr)     = F.TimeToTrough;
            perTrial.TroughValue(tr)      = F.TroughValue;
            perTrial.AUC_0to10(tr)        = F.AUC_0to10;
            perTrial.ReturnToBaseline(tr) = F.ReturnToBaseline;
        end

    case 'cbv'
        perTrial.TimeToTrough     = nan(nTrials,1);
        perTrial.TroughValue      = nan(nTrials,1);
        perTrial.AUC_0to10        = nan(nTrials,1);
        perTrial.ReturnToBaseline = nan(nTrials,1);

        for tr = 1:nTrials
            y = X(tr,:);
            F = extractNegativeSignalFeaturesOneTrial(t, y);
            perTrial.TimeToTrough(tr)     = F.TimeToTrough;
            perTrial.TroughValue(tr)      = F.TroughValue;
            perTrial.AUC_0to10(tr)        = F.AUC_0to10;
            perTrial.ReturnToBaseline(tr) = F.ReturnToBaseline;
        end

    otherwise
        error('Unknown sigName: %s', sigName);
end
end

function F = extractNegativeSignalFeaturesOneTrial(t, y)
F.TimeToTrough     = NaN;
F.TroughValue      = NaN;
F.AUC_0to10        = NaN;
F.ReturnToBaseline = NaN;

if isempty(t) || isempty(y) || all(isnan(y))
    return
end

% trough from 0 to 10 s
idx = t >= 0 & t <= 10 & ~isnan(y);
if ~any(idx)
    return
end

tt = t(idx);
yy = y(idx);

[troughVal, loc] = min(yy);
troughTime = tt(loc);

F.TroughValue  = troughVal;
F.TimeToTrough = troughTime;

% signed AUC from 0 to 10 s
F.AUC_0to10 = trapz(tt, yy);

% first zero crossing after 5 s up to 15 s
F.ReturnToBaseline = firstZeroCrossingInWindow_local(t, y, 5, 15);
end

function tCross = firstZeroCrossingInWindow_local(t, y, tStart, tEnd)
tCross = NaN;

if isempty(t) || isempty(y) || numel(t) ~= numel(y)
    return
end

idx = find(t >= tStart & t <= tEnd & ~isnan(y));
if numel(idx) < 2
    return
end

tt = t(idx);
yy = y(idx);

for k = 1:(numel(tt)-1)
    y1 = yy(k);
    y2 = yy(k+1);

    if y1 == 0
        tCross = tt(k);
        return
    end

    if y1 * y2 < 0
        % linear interpolation
        frac = abs(y1) / (abs(y1) + abs(y2));
        tCross = tt(k) + frac * (tt(k+1) - tt(k));
        return
    end
end
end

function perMouse = collapseTrialFeaturesToMouse(perTrial, sigName)
perMouse = struct();

switch lower(sigName)
    case {'cbv','gfp'}
        fns = {'TimeToTrough','TroughValue','AUC_0to10','ReturnToBaseline'};
    otherwise
        error('Unknown sigName: %s', sigName);
end

for i = 1:numel(fns)
    fn = fns{i};
    if isfield(perTrial, fn)
        perMouse.(fn) = mean(perTrial.(fn), 'omitnan');
    else
        perMouse.(fn) = NaN;
    end
end
end

function v = getMetricVectorFromMouseStruct(MouseStruct, metricName)
v = [];

if isempty(MouseStruct) || ~isstruct(MouseStruct)
    return
end

mouseIDs = fieldnames(MouseStruct);
for i = 1:numel(mouseIDs)
    id = mouseIDs{i};
    S = MouseStruct.(id);
    if isstruct(S) && isfield(S, metricName)
        val = S.(metricName);
        if isnumeric(val) && isscalar(val) && ~isnan(val)
            v(end+1,1) = val; %#ok<AGROW>
        end
    end
end
end

function statsRes = runTTest2(x, y, alphaVal)
if nargin < 3 || isempty(alphaVal)
    alphaVal = 0.05;
end

x = x(:);
y = y(:);

x = x(~isnan(x));
y = y(~isnan(y));

statsRes = struct();
statsRes.alpha = alphaVal;
statsRes.n1 = numel(x);
statsRes.n2 = numel(y);
statsRes.mean1 = mean(x,'omitnan');
statsRes.mean2 = mean(y,'omitnan');
statsRes.sd1 = std(x,0,'omitnan');
statsRes.sd2 = std(y,0,'omitnan');
statsRes.sem1 = statsRes.sd1 / max(sqrt(statsRes.n1),1);
statsRes.sem2 = statsRes.sd2 / max(sqrt(statsRes.n2),1);

if numel(x) < 2 || numel(y) < 2
    statsRes.h = NaN;
    statsRes.p = NaN;
    statsRes.ci = [NaN NaN];
    statsRes.tstat = NaN;
    statsRes.df = NaN;
    return
end

[statsRes.h, statsRes.p, statsRes.ci, STATS] = ttest2(x, y, 'Alpha', alphaVal);

if isstruct(STATS)
    if isfield(STATS,'tstat')
        statsRes.tstat = STATS.tstat;
    else
        statsRes.tstat = NaN;
    end
    if isfield(STATS,'df')
        statsRes.df = STATS.df;
    else
        statsRes.df = NaN;
    end
else
    statsRes.tstat = NaN;
    statsRes.df = NaN;
end
end