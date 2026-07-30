function DiagOut = Inspect_PupilFilter_Diagnostics(varargin)

clc;

%% -------------------- inputs --------------------
p = inputParser;
addParameter(p,'useMedianFilterCBV',true);
addParameter(p,'useMedianFilterGFP',true);
addParameter(p,'useMedianFilterPupil',false);
addParameter(p,'medFiltWin',15);

addParameter(p,'hrsToPlot',[]);
addParameter(p,'animalIDs',[]);
addParameter(p,'statsCats',{'Awake','NREM_W','NREM_nW'});
addParameter(p,'saveFigs','y');

% filter definition
addParameter(p,'filterMode','slope'); % 'slope' | 'peak' | 'auc'
addParameter(p,'candidateThresholds',[-0.02 -0.01 0 0.01 0.02 0.03]);

% pupil filter windows
addParameter(p,'slopeWindow',[2 4]);     % for filterMode = slope
addParameter(p,'peakWindow',[3 7]);      % for filterMode = peak
addParameter(p,'aucWindow',[5 10]);      % for filterMode = auc

% which threshold to use for before/after trace figure
addParameter(p,'displayThreshold',[]);

parse(p,varargin{:});

useMedianFilterCBV   = p.Results.useMedianFilterCBV;
useMedianFilterGFP   = p.Results.useMedianFilterGFP;
useMedianFilterPupil = p.Results.useMedianFilterPupil;
medFiltWin = p.Results.medFiltWin;
hrsToPlot = p.Results.hrsToPlot;
statsCats = p.Results.statsCats;
saveFigs = char(p.Results.saveFigs);

filterMode = lower(string(p.Results.filterMode));
candidateThresholds = p.Results.candidateThresholds(:).';
slopeWindow = p.Results.slopeWindow;
peakWindow = p.Results.peakWindow;
aucWindow = p.Results.aucWindow;
displayThreshold = p.Results.displayThreshold;

if isempty(displayThreshold)
    displayThreshold = candidateThresholds(end);
end

if isempty(p.Results.animalIDs)
    animalIDs = {};
else
    animalIDs = cellstr(p.Results.animalIDs);
end

if mod(medFiltWin,2)==0
    medFiltWin = medFiltWin + 1;
end

rootFolder = pwd;
waterFolder = fullfile(rootFolder,'Water');
prazosinFolder = fullfile(rootFolder,'Prazosin');

%% -------------------- load --------------------
W = loadOptoResults(waterFolder, animalIDs);
P = loadOptoResults(prazosinFolder, animalIDs);

DiagOut = struct();
DiagOut.settings.filterMode = char(filterMode);
DiagOut.settings.candidateThresholds = candidateThresholds;
DiagOut.settings.displayThreshold = displayThreshold;
DiagOut.settings.slopeWindow = slopeWindow;
DiagOut.settings.peakWindow = peakWindow;
DiagOut.settings.aucWindow = aucWindow;
DiagOut.settings.statsCats = statsCats;
DiagOut.settings.hrsToPlot = hrsToPlot;

groupNames = {'Water','Prazosin'};
groupData = {W,P};

%% =========================================================
% collect trial-level filter values + all signals
%% =========================================================
for g = 1:numel(groupNames)
    gName = groupNames{g};
    G = groupData{g};

    allRows = table();
    SignalStore = struct();

    for c = 1:numel(statsCats)
        catName = statsCats{c};

        for i = 1:numel(G.mice)
            mouseID = G.mice{i};

            if ~isfield(G.R, mouseID)
                continue
            end

            % collect signals
            Xp = collectSingleMouseSignal(G.R.(mouseID), catName, 'Pupil', hrsToPlot);
            Xg = collectSingleMouseSignal(G.R.(mouseID), catName, 'GFP', hrsToPlot);
            Xc = collectSingleMouseSignal(G.R.(mouseID), catName, 'CBV', hrsToPlot);

            Xp = maybeMedFilt_eventsBySamples(Xp, useMedianFilterPupil, medFiltWin);
            Xg = maybeMedFilt_eventsBySamples(Xg, useMedianFilterGFP, medFiltWin);
            Xc = maybeMedFilt_eventsBySamples(Xc, useMedianFilterCBV, medFiltWin);

            % require pupil to exist, since it is the filter source
            if isempty(Xp)
                continue
            end

            nTrials = size(Xp,1);
            t = buildTimeVec30(Xp);

            % trim all signals to same number of trials if needed
            if ~isempty(Xg)
                nTrials = min(nTrials, size(Xg,1));
                Xg = Xg(1:nTrials,:);
            else
                Xg = nan(nTrials, size(Xp,2));
            end

            if ~isempty(Xc)
                nTrials = min(nTrials, size(Xc,1));
                Xc = Xc(1:nTrials,:);
            else
                Xc = nan(nTrials, size(Xp,2));
            end

            Xp = Xp(1:nTrials,:);
            if size(Xg,1) > nTrials, Xg = Xg(1:nTrials,:); end
            if size(Xc,1) > nTrials, Xc = Xc(1:nTrials,:); end

            filterVals = nan(nTrials,1);
            pupilPeak = nan(nTrials,1);
            pupilAUC = nan(nTrials,1);

            for tr = 1:nTrials
                yp = Xp(tr,:);

                switch filterMode
                    case "slope"
                        filterVals(tr) = localSlopeInWindow(t, yp, slopeWindow(1), slopeWindow(2));
                    case "peak"
                        filterVals(tr) = localPeakInWindow(t, yp, peakWindow(1), peakWindow(2));
                    case "auc"
                        filterVals(tr) = signedAUCInWindow(t, yp, aucWindow(1), aucWindow(2));
                    otherwise
                        error('Unknown filterMode: %s', filterMode);
                end

                pupilPeak(tr) = localPeakInWindow(t, yp, peakWindow(1), peakWindow(2));
                pupilAUC(tr) = signedAUCInWindow(t, yp, aucWindow(1), aucWindow(2));
            end

            T = table();
            T.Group = repmat(string(gName), nTrials, 1);
            T.Category = repmat(string(catName), nTrials, 1);
            T.Mouse = repmat(string(mouseID), nTrials, 1);
            T.Trial = (1:nTrials).';
            T.FilterValue = filterVals;
            T.PupilPeak = pupilPeak;
            T.PupilAUC = pupilAUC;

            allRows = [allRows; T]; %#ok<AGROW>

            SignalStore.(catName).(mouseID).t = t;
            SignalStore.(catName).(mouseID).Pupil = Xp;
            SignalStore.(catName).(mouseID).GFP = Xg;
            SignalStore.(catName).(mouseID).CBV = Xc;
            SignalStore.(catName).(mouseID).FilterValue = filterVals;
        end
    end

    DiagOut.(gName).TrialTable = allRows;
    DiagOut.(gName).SignalStore = SignalStore;
end

%% =========================================================
% threshold summary
%% =========================================================
summaryRows = table();

for g = 1:numel(groupNames)
    gName = groupNames{g};
    T = DiagOut.(gName).TrialTable;

    if isempty(T)
        continue
    end

    for c = 1:numel(statsCats)
        catName = statsCats{c};
        Tc = T(T.Category == string(catName), :);

        if isempty(Tc)
            continue
        end

        mice = unique(Tc.Mouse);

        for th = 1:numel(candidateThresholds)
            thr = candidateThresholds(th);

            switch filterMode
                case {"slope","peak","auc"}
                    keep = Tc.FilterValue > thr;
                    if filterMode == "slope"
                        % for slope, positive slope usually means stronger pupil rise
                        keep = Tc.FilterValue > thr;
                    end
            end
            keep = keep & ~isnan(Tc.FilterValue);

            nTot = height(Tc);
            nKeep = sum(keep);
            fracKeep = nKeep / max(nTot,1);

            keepPerMouse = nan(numel(mice),1);
            totPerMouse = nan(numel(mice),1);

            for m = 1:numel(mice)
                Tm = Tc(Tc.Mouse == mice(m), :);
                totPerMouse(m) = height(Tm);
                km = Tm.FilterValue > thr & ~isnan(Tm.FilterValue);
                keepPerMouse(m) = sum(km);
            end

            S = table();
            S.Group = string(gName);
            S.Category = string(catName);
            S.Threshold = thr;
            S.nTrialsTotal = nTot;
            S.nTrialsKept = nKeep;
            S.fracTrialsKept = fracKeep;
            S.meanTrialsKeptPerMouse = mean(keepPerMouse, 'omitnan');
            S.meanFracKeptPerMouse = mean(keepPerMouse ./ max(totPerMouse,1), 'omitnan');
            S.minTrialsKeptAnyMouse = min(keepPerMouse, [], 'omitnan');
            S.maxTrialsKeptAnyMouse = max(keepPerMouse, [], 'omitnan');

            summaryRows = [summaryRows; S]; %#ok<AGROW>
        end
    end
end

DiagOut.ThresholdSummary = summaryRows;

%% =========================================================
% FIGURE 1: histogram of pupil filter values
%% =========================================================
f1 = figure('Color','w','Position',[100 100 1450 900]);
tlo1 = tiledlayout(f1,2,3,'Padding','compact','TileSpacing','compact');

for idx = 1:6
    ax = nexttile(tlo1, idx); hold(ax,'on'); box(ax,'off'); axis(ax,'square');

    if idx <= 3
        gName = 'Water';
        catName = statsCats{idx};
    else
        gName = 'Prazosin';
        catName = statsCats{idx-3};
    end

    T = DiagOut.(gName).TrialTable;
    T = T(T.Category == string(catName), :);

    if ~isempty(T)
        histogram(ax, T.FilterValue, 40);
        yl = ylim(ax);
        for th = 1:numel(candidateThresholds)
            xline(ax, candidateThresholds(th), '--', 'LineWidth', 1.0);
        end
        ylim(ax, yl);
    end

    title(ax, sprintf('%s | %s', gName, catName), 'Interpreter', 'none');
    xlabel(ax, getFilterLabel(filterMode, slopeWindow, peakWindow, aucWindow));
    ylabel(ax, 'Trial count');
end
sgtitle(f1, sprintf('Pupil filter-value distributions (%s)%s', char(filterMode), buildHourTag(hrsToPlot)));

%% =========================================================
% FIGURE 2: retention vs threshold
%% =========================================================
f2 = figure('Color','w','Position',[120 110 1450 900]);
tlo2 = tiledlayout(f2,2,3,'Padding','compact','TileSpacing','compact');

for idx = 1:6
    ax = nexttile(tlo2, idx); hold(ax,'on'); box(ax,'off'); axis(ax,'square');

    if idx <= 3
        gName = 'Water';
        catName = statsCats{idx};
    else
        gName = 'Prazosin';
        catName = statsCats{idx-3};
    end

    S = summaryRows(summaryRows.Group == string(gName) & summaryRows.Category == string(catName), :);

    if ~isempty(S)
        plot(ax, S.Threshold, S.fracTrialsKept, '-o', 'LineWidth', 1.5, 'MarkerSize', 6);
        plot(ax, S.Threshold, S.meanFracKeptPerMouse, '-s', 'LineWidth', 1.5, 'MarkerSize', 6);
        legend(ax, {'All trials kept fraction','Mean mouse kept fraction'}, 'Location', 'best', 'Box', 'off');
    end

    title(ax, sprintf('%s | %s', gName, catName), 'Interpreter', 'none');
    xlabel(ax, 'Threshold');
    ylabel(ax, 'Fraction kept');
    ylim(ax, [0 1]);
end
sgtitle(f2, sprintf('Retention across pupil thresholds (%s)%s', char(filterMode), buildHourTag(hrsToPlot)));

%% =========================================================
% FIGURE 3: mean traces before/after filtering for Pupil
%% =========================================================
f3 = plotBeforeAfterFigure(DiagOut, statsCats, 'Pupil', displayThreshold, filterMode, hrsToPlot);

%% =========================================================
% FIGURE 4: mean traces before/after filtering for GFP
%% =========================================================
f4 = plotBeforeAfterFigure(DiagOut, statsCats, 'GFP', displayThreshold, filterMode, hrsToPlot);

%% =========================================================
% FIGURE 5: mean traces before/after filtering for CBV
%% =========================================================
f5 = plotBeforeAfterFigure(DiagOut, statsCats, 'CBV', displayThreshold, filterMode, hrsToPlot);

%% save
if strcmpi(saveFigs,'y')
    tag = sprintf('_PupilFilter_%s%s', char(filterMode), hrTagFile(hrsToPlot));
    saveFigure3(f1, rootFolder, ['PupilFilter_Histograms' tag]);
    saveFigure3(f2, rootFolder, ['PupilFilter_Retention' tag]);
    saveFigure3(f3, rootFolder, ['PupilFilter_BeforeAfter_Pupil' tag]);
    saveFigure3(f4, rootFolder, ['PupilFilter_BeforeAfter_GFP' tag]);
    saveFigure3(f5, rootFolder, ['PupilFilter_BeforeAfter_CBV' tag]);
    save(fullfile(rootFolder, ['PupilFilter_Diagnostics' tag '.mat']), 'DiagOut');
end

disp('Done. Check DiagOut.ThresholdSummary first.');
end

%% =====================================================================
% plotting helper
%% =====================================================================

function fig = plotBeforeAfterFigure(DiagOut, statsCats, signalName, thrShow, filterMode, hrsToPlot)

fig = figure('Color','w','Position',[140 120 1450 900]);
tlo = tiledlayout(fig,2,3,'Padding','compact','TileSpacing','compact');

for idx = 1:6
    ax = nexttile(tlo, idx); hold(ax,'on'); box(ax,'off'); axis(ax,'square');

    if idx <= 3
        gName = 'Water';
        catName = statsCats{idx};
    else
        gName = 'Prazosin';
        catName = statsCats{idx-3};
    end

    S = DiagOut.(gName).SignalStore;
    if ~isfield(S, catName)
        continue
    end

    mice = fieldnames(S.(catName));
    meanBefore = [];
    meanAfter = [];
    tRef = [];

    for i = 1:numel(mice)
        D = S.(catName).(mice{i});
        tRef = D.t(:).';

        X = D.(signalName);
        if isempty(X)
            continue
        end

        yBefore = mean(X, 1, 'omitnan');

        keep = D.FilterValue > thrShow & ~isnan(D.FilterValue);
        if any(keep)
            yAfter = mean(X(keep,:), 1, 'omitnan');
        else
            yAfter = nan(1, size(X,2));
        end

        meanBefore = [meanBefore; yBefore]; %#ok<AGROW>
        meanAfter = [meanAfter; yAfter]; %#ok<AGROW>
    end

    if ~isempty(meanBefore)
        plot(ax, tRef, mean(meanBefore,1,'omitnan'), 'LineWidth', 1.8);
    end
    if ~isempty(meanAfter)
        plot(ax, tRef, mean(meanAfter,1,'omitnan'), 'LineWidth', 1.8);
    end

    xline(ax, 0, 'k:');
    title(ax, sprintf('%s | %s | thr > %.3f', gName, catName, thrShow), 'Interpreter', 'none');
    xlabel(ax, 'Time (s)');
    ylabel(ax, getSignalYLabel(signalName));
    legend(ax, {'Before filter','After filter'}, 'Location', 'best', 'Box', 'off');
end

sgtitle(fig, sprintf('%s before/after pupil filtering (%s)%s', signalName, char(filterMode), buildHourTag(hrsToPlot)));
end

function lbl = getSignalYLabel(signalName)
switch lower(signalName)
    case 'pupil'
        lbl = '\Delta zD';
    otherwise
        lbl = '\DeltaF/F';
end
end

function lbl = getFilterLabel(filterMode, slopeWindow, peakWindow, aucWindow)
switch filterMode
    case "slope"
        lbl = sprintf('Pupil slope (%.1f-%.1f s)', slopeWindow(1), slopeWindow(2));
    case "peak"
        lbl = sprintf('Pupil peak (%.1f-%.1f s)', peakWindow(1), peakWindow(2));
    case "auc"
        lbl = sprintf('Pupil AUC (%.1f-%.1f s)', aucWindow(1), aucWindow(2));
    otherwise
        lbl = 'Filter value';
end
end

%% =====================================================================
% data access helpers
%% =====================================================================

function S = loadOptoResults(groupFolder, animalIDs)

sleepSingle = fullfile(groupFolder,'OptoStim_results_sleep_SingleBaseline.mat');
sleepStd = fullfile(groupFolder,'OptoStim_results_sleep.mat');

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
    S.mice = intersect(allMice, animalIDs, 'stable');
    if isempty(S.mice)
        error('None of the requested animalIDs were found in %s', fileToLoad);
    end
end

end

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

function M = collectFromNodeByCatAndHours(node, catName, blockName, hemiTag, hrsToPlot)

M = [];

if ~isstruct(node)
    return
end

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
            M = [M; X];
        end
    end

    fns = fieldnames(cur);
    for k = 1:numel(fns)
        val = cur.(fns{k});
        if ~isstruct(val)
            continue
        end
        if isfield(val, catName) && isstruct(val.(catName))
            SS = val.(catName);
            if strcmpi(blockName,'CBV')
                X = getMatrixAnyCBV(SS, hemiTag);
            else
                X = getMatrixAnyGFP(SS, hemiTag);
            end
            if ~isempty(X)
                M = [M; X];
            end
        end
    end
end

end

function M = collectPupilFromNodeByCatAndHours(node, catName, hrsToPlot)

M = [];

if ~isstruct(node)
    return
end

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
            M = [M; X];
        end
    end

    fns = fieldnames(cur);
    for k = 1:numel(fns)
        val = cur.(fns{k});
        if ~isstruct(val)
            continue
        end
        if isfield(val, catName) && isstruct(val.(catName))
            X = getMatrixAnyPupil(val.(catName));
            if ~isempty(X)
                M = [M; X];
            end
        end
    end
end

end

function hourNodes = findRequestedHourNodes(node, hrsToPlot)

hourNodes = {};
if ~isstruct(node)
    return
end

fns = fieldnames(node);

for i = 1:numel(fns)
    fn = fns{i};
    val = node.(fn);
    if ~isstruct(val)
        continue
    end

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
    'hour1',1
    'hour2',2
    'hour3',3
    'hr1',1
    'hr2',2
    'hr3',3
    'firsthr',1
    'secondhr',2
    'thirdhr',3
    '1sthr',1
    '2ndhr',2
    '3rdhr',3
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

function M = getMatrixAnyCBV(S, hemiTag)

M = [];

M = tryLeaves(getfield_safe(S, {'CBV', hemiTag}));
if ~isempty(M)
    return
end

flatName = ['CBV_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName));
    if ~isempty(M)
        return
    end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'CBV', hemiTag}));
        if ~isempty(M)
            return
        end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName));
            if ~isempty(M)
                return
            end
        end
    end
end

end

function M = getMatrixAnyGFP(S, hemiTag)

M = [];

M = tryLeaves(getfield_safe(S, {'GFP', hemiTag}));
if ~isempty(M)
    return
end

flatName = ['GFP_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName));
    if ~isempty(M)
        return
    end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'GFP', hemiTag}));
        if ~isempty(M)
            return
        end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName));
            if ~isempty(M)
                return
            end
        end
    end
end

end

function M = getMatrixAnyPupil(S)

M = [];

if ~isstruct(S)
    return
end

M = tryLeaves(getfield_safe(S, {'Pupil','zDiameter'}));
if ~isempty(M)
    return
end

M = tryLeaves(getfield_safe(S, {'Pupil','Diameter'}));
if ~isempty(M)
    return
end

if isfield(S, 'Pupil_zDiameter')
    M = tryLeaves(S.Pupil_zDiameter);
    if ~isempty(M)
        return
    end
end

if isfield(S, 'Pupil_Diameter')
    M = tryLeaves(S.Pupil_Diameter);
    if ~isempty(M)
        return
    end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if ~isstruct(val)
        continue
    end

    M = tryLeaves(getfield_safe(val, {'Pupil','zDiameter'}));
    if ~isempty(M)
        return
    end

    M = tryLeaves(getfield_safe(val, {'Pupil','Diameter'}));
    if ~isempty(M)
        return
    end

    if isfield(val, 'Pupil_zDiameter')
        M = tryLeaves(val.Pupil_zDiameter);
        if ~isempty(M)
            return
        end
    end

    if isfield(val, 'Pupil_Diameter')
        M = tryLeaves(val.Pupil_Diameter);
        if ~isempty(M)
            return
        end
    end
end

end

function M = tryLeaves(node)

M = [];
if isempty(node) || ~isstruct(node)
    return
end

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
if ~isstruct(S)
    return
end

node = S;
for i = 1:numel(path)
    pth = path{i};
    if ~isfield(node, pth)
        node = [];
        return
    end
    node = node.(pth);
end

end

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

%% =====================================================================
% feature helpers
%% =====================================================================

function slopeVal = localSlopeInWindow(t, y, tStart, tEnd)

slopeVal = NaN;
if isempty(t) || isempty(y) || all(isnan(y))
    return
end

t = t(:);
y = y(:);

idx = t >= tStart & t <= tEnd & ~isnan(y);
tt = t(idx);
yy = y(idx);

if numel(tt) < 2
    return
end

pp = polyfit(tt, yy, 1);
slopeVal = pp(1);

end

function peakVal = localPeakInWindow(t, y, tStart, tEnd)

peakVal = NaN;

idx = t >= tStart & t <= tEnd & ~isnan(y);
if ~any(idx)
    return
end

yy = y(idx);
peakVal = max(yy);

end

function aucVal = signedAUCInWindow(t, y, tStart, tEnd)

aucVal = NaN;

idx = t >= tStart & t <= tEnd & ~isnan(y);
if nnz(idx) < 2
    return
end

tt = t(idx);
yy = y(idx);
aucVal = trapz(tt, yy);

end

%% =====================================================================
% misc
%% =====================================================================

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

function saveFigure3(f, outDir, baseName)
savefig(f, fullfile(outDir, [baseName '.fig']));
set(f,'Renderer','opengl');
print(f, fullfile(outDir, [baseName '.png']), '-dpng', '-r300');
set(f,'Renderer','painters');
print(f, fullfile(outDir, [baseName '.pdf']), '-dpdf', '-bestfit');
end