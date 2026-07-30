function [figCBV, figPupil, PopulationSummary, PeakTable, StatsSummary, StatFigs] = PlotCrossCorrelationPopulation_ChunkedSingleBaseline_OptoStim(rootFolder, FP_animalIDs, CrossCorrResults, varargin)
% PlotCrossCorrelationPopulation_ChunkedSingleBaseline_OptoStim
% -------------------------------------------------------------------------
% Population cross-correlation plots + per-animal peak summary statistics
% for OptoStim files only.
%
% UPDATED:
%   1) State traces are split across two figure groups:
%        - WakeSleepOverview: {'Asleep','Alert','All'}
%        - StateSpecificSleep: {'Rest','NREM','REM'} (or {'NREM','REM'})
%   2) Legends are removed from data subplots and shown only in the last
%      tile of each figure.
%
% FIGURES
%   figCBV   -> array of figures (one per state group)
%   figPupil -> array of figures (one per state group)
%
% SUMMARY METRICS (per animal, state, pair)
%   - PeakCorr: maximum absolute cross-correlation value, reported with sign
%   - PeakLag: lag (s) at PeakCorr, reported with sign
% -------------------------------------------------------------------------

p = inputParser;
addParameter(p, 'includeRest', false, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'saveFigs', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'fontName', 'Arial', @(s)ischar(s) || isstring(s));
addParameter(p, 'fontSize', 14, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'lineWidth', 2.0, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'dotJitter', 0.01, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'barFaceAlpha', 0.85, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'useCaMKIIaLabels', false, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'showError', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'errorType', 'ci95', @(s)ischar(s) || isstring(s));
addParameter(p,'splitStates',true,@(x)islogical(x)||isnumeric(x));
parse(p, varargin{:});
opt = p.Results;

pairDefs = get_pair_definitions_plot();

stateNames = {'Asleep','Alert','All','NREM','REM'};
if logical(opt.includeRest)
    stateNames = [stateNames, {'Rest'}];
end

stateGroups = struct();
stateGroups(1).name = 'WakeSleepOverview';
stateGroups(1).states = {'Asleep','Alert','All'};

stateGroups(2).name = 'StateSpecificSleep';
if logical(opt.includeRest)
    stateGroups(2).states = {'REM','NREM','Rest'};
else
    stateGroups(2).states = {'REM','NREM'};
end

if logical(opt.splitStates)
    activeGroups = stateGroups;
else
    activeGroups = struct('name', 'AllStatesOverlay','states', {stateNames});
end


cbvPairs   = {'NE_vs_CBV','ACh_vs_CBV','Pupil_vs_CBV'};
pupilPairs = {'NE_vs_Pupil','ACh_vs_Pupil'};

PopulationSummary = struct();
PopulationSummary.states = stateNames;
PopulationSummary.pairs = {pairDefs.key};

saveDir = fullfile(rootFolder, 'CrossCorrelation_ChunkedSingleBaseline_OptoStim');
if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

%% ---------------- colors ----------------
stateColor = struct();
stateColor.Alert  = [30 240 30]/255;
stateColor.NREM   = [0 174 239]/255;
stateColor.REM    = [190 30 45]/255;
stateColor.Asleep = [0.05 0.20 0.55];
stateColor.All    = [0.45 0.45 0.45];
if logical(opt.includeRest)
    stateColor.Rest = [0.10 0.10 0.10];
end

pairColor = struct();
pairColor.NE_vs_CBV    = [0.80 0.15 0.15];
pairColor.ACh_vs_CBV   = [0.10 0.55 0.85];
pairColor.Pupil_vs_CBV = [0.25 0.25 0.25];
pairColor.NE_vs_Pupil  = [0.20 0.60 0.20];
pairColor.ACh_vs_Pupil = [0.60 0.25 0.75];

%% ---------------- aggregate across animals ----------------
peakRows = {};

for pp = 1:numel(pairDefs)
    pairKey = pairDefs(pp).key;
    for ss = 1:numel(stateNames)
        stateName = stateNames{ss};

        allLagCell = {};
        allXcCell = {};
        animalList = {};

        for aa = 1:numel(FP_animalIDs)
            animalID = FP_animalIDs{aa};

            if ~isfield(CrossCorrResults, animalID); continue; end
            if ~isfield(CrossCorrResults.(animalID), 'states'); continue; end
            if ~isfield(CrossCorrResults.(animalID).states, stateName); continue; end
            if ~isfield(CrossCorrResults.(animalID).states.(stateName), 'pairs'); continue; end
            if ~isfield(CrossCorrResults.(animalID).states.(stateName).pairs, pairKey); continue; end

            S = CrossCorrResults.(animalID).states.(stateName).pairs.(pairKey);
            if isempty(S.lagsSec) || isempty(S.xcVals)
                continue
            end

            allLagCell{end+1,1} = S.lagsSec(:)'; %#ok<AGROW>
            allXcCell{end+1,1}  = S.xcVals(:)';  %#ok<AGROW>
            animalList{end+1,1} = animalID;      %#ok<AGROW>

            [peakCorr, peakLag] = extract_peak_metrics(S.lagsSec(:), S.xcVals(:));
            peakRows(end+1,:) = {animalID, stateName, pairKey, peakCorr, peakLag}; %#ok<AGROW>
        end

        if isempty(allLagCell)
            PopulationSummary.(stateName).(pairKey).lagsSec = [];
            PopulationSummary.(stateName).(pairKey).mean = [];
            PopulationSummary.(stateName).(pairKey).sem = [];
            PopulationSummary.(stateName).(pairKey).ci95 = [];
            PopulationSummary.(stateName).(pairKey).nAnimals = 0;
            PopulationSummary.(stateName).(pairKey).animalIDs = {};
            continue
        end

        refLag = allLagCell{1};

        for kk = 2:numel(allLagCell)
            if numel(allLagCell{kk}) ~= numel(refLag) || any(abs(allLagCell{kk} - refLag) > 1e-9)
                error('Lag vectors do not match across animals for pair %s, state %s.', pairKey, stateName);
            end
        end

        lagsSec = refLag;
        M = cell2mat(cellfun(@(x) x(:)', allXcCell, 'UniformOutput', false));

        PopulationSummary.(stateName).(pairKey).lagsSec = lagsSec;
        PopulationSummary.(stateName).(pairKey).mean = mean(M, 1, 'omitnan');

        nAnimals = size(M,1);
        PopulationSummary.(stateName).(pairKey).nAnimals = nAnimals;

        if nAnimals > 1
            sem = std(M, 0, 1, 'omitnan') ./ sqrt(nAnimals);
            tcrit = tinv(0.975, nAnimals - 1);
            ci95 = tcrit .* sem;

            PopulationSummary.(stateName).(pairKey).sem = sem;
            PopulationSummary.(stateName).(pairKey).ci95 = ci95;
        else
            PopulationSummary.(stateName).(pairKey).sem = nan(size(lagsSec));
            PopulationSummary.(stateName).(pairKey).ci95 = nan(size(lagsSec));
        end

        PopulationSummary.(stateName).(pairKey).animalIDs = animalList;
    end
end

PeakTable = cell2table(peakRows, ...
    'VariableNames', {'Mouse','State','Pair','PeakCorr','PeakLag'});

%% ---------------- figure 1: CBV-related split by state group ----------------
figCBV = gobjects(numel(activeGroups),1);

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    figCBV(gg) = figure( ...
        'Name', ['Population_CrossCorrelation_CBVRelated_OptoStim_' groupName], ...
        'NumberTitle', 'off', 'Color', 'w');
    tlo1 = tiledlayout(figCBV(gg), 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

    legendHandles = gobjects(0);
    legendText = {};

    for pp = 1:numel(cbvPairs)
        pairKey = cbvPairs{pp};
        ax = nexttile(tlo1, pp);
        hold(ax, 'on');
        axis(ax, 'square');

        yAll = [];

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};
            S = PopulationSummary.(stateName).(pairKey);

            if isempty(S.lagsSec) || isempty(S.mean)
                continue
            end

            x = S.lagsSec(:);
            y = S.mean(:);

            if opt.showError
                switch lower(char(opt.errorType))
                    case 'sem'
                        e = S.sem(:);
                    otherwise
                        e = S.ci95(:);
                end

                if ~isempty(e) && any(isfinite(e))
                    fill(ax, [x; flipud(x)], [y - e; flipud(y + e)], ...
                        stateColor.(stateName), ...
                        'FaceAlpha', 0.12, ...
                        'EdgeColor', 'none', ...
                        'HandleVisibility', 'off');

                    yAll = [yAll; (y - e); (y + e)]; %#ok<AGROW>
                else
                    yAll = [yAll; y]; %#ok<AGROW>
                end
            else
                yAll = [yAll; y]; %#ok<AGROW>
            end

            h = plot(ax, x, y, '-', ...
                'Color', stateColor.(stateName), ...
                'LineWidth', opt.lineWidth);

            if pp == 1
                legendHandles(end+1) = h; %#ok<AGROW>
                legendText{end+1} = stateName; %#ok<AGROW>
            end
        end

        xline(ax, 0, ':', 'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');
        yline(ax, 0, ':', 'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');

        xlabel(ax, 'Lag (s)', 'FontName', opt.fontName, 'FontSize', opt.fontSize);
        ylabel(ax, 'Cross-correlation', 'FontName', opt.fontName, 'FontSize', opt.fontSize);
        title(ax, get_pair_display_name(pairKey, opt.useCaMKIIaLabels), ...
            'FontName', opt.fontName, 'FontSize', opt.fontSize, 'Interpreter', 'none');

        set(ax, 'FontName', opt.fontName, 'FontSize', opt.fontSize, ...
            'LineWidth', 1.2, 'Box', 'off', 'TickDir', 'out', ...
            'XColor', [0 0 0], 'YColor', [0 0 0]);

        xlim(ax, [-30 30]);

        yAll = yAll(isfinite(yAll));
        if ~isempty(yAll)
            yMin = min(yAll);
            yMax = max(yAll);
            yMin = min(yMin, 0);
            yMax = max(yMax, 0);
            ylim(ax, expand_limits([yMin, yMax], 0.15));
        end
    end

    axLeg = nexttile(tlo1, 4);
    axis(axLeg, 'off');
    if ~isempty(legendHandles)
        legend(axLeg, legendHandles, legendText, ...
            'Location', 'northwest', 'Box', 'off', ...
            'FontName', opt.fontName, 'FontSize', opt.fontSize);
    end
end

%% ---------------- figure 2: pupil-related split by state group ----------------
figPupil = gobjects(numel(activeGroups),1);

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    figPupil(gg) = figure( ...
        'Name', ['Population_CrossCorrelation_PupilRelated_OptoStim_' groupName], ...
        'NumberTitle', 'off', 'Color', 'w');
    tlo2 = tiledlayout(figPupil(gg), 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

    legendHandles = gobjects(0);
    legendText = {};

    for pp = 1:numel(pupilPairs)
        pairKey = pupilPairs{pp};
        ax = nexttile(tlo2, pp);
        hold(ax, 'on');
        axis(ax, 'square');

        yAll = [];

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};
            S = PopulationSummary.(stateName).(pairKey);

            if isempty(S.lagsSec) || isempty(S.mean)
                continue
            end

            x = S.lagsSec(:);
            y = S.mean(:);

            if opt.showError
                switch lower(char(opt.errorType))
                    case 'sem'
                        e = S.sem(:);
                    otherwise
                        e = S.ci95(:);
                end

                if ~isempty(e) && any(isfinite(e))
                    fill(ax, [x; flipud(x)], [y - e; flipud(y + e)], ...
                        stateColor.(stateName), ...
                        'FaceAlpha', 0.12, ...
                        'EdgeColor', 'none', ...
                        'HandleVisibility', 'off');

                    yAll = [yAll; (y - e); (y + e)]; %#ok<AGROW>
                else
                    yAll = [yAll; y]; %#ok<AGROW>
                end
            else
                yAll = [yAll; y]; %#ok<AGROW>
            end

            h = plot(ax, x, y, '-', ...
                'Color', stateColor.(stateName), ...
                'LineWidth', opt.lineWidth);

            if pp == 1
                legendHandles(end+1) = h; %#ok<AGROW>
                legendText{end+1} = stateName; %#ok<AGROW>
            end
        end

        xline(ax, 0, ':', 'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');
        yline(ax, 0, ':', 'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');

        xlabel(ax, 'Lag (s)', 'FontName', opt.fontName, 'FontSize', opt.fontSize);
        ylabel(ax, 'Cross-correlation', 'FontName', opt.fontName, 'FontSize', opt.fontSize);
        title(ax, get_pair_display_name(pairKey, opt.useCaMKIIaLabels), ...
            'FontName', opt.fontName, 'FontSize', opt.fontSize, 'Interpreter', 'none');

        set(ax, 'FontName', opt.fontName, 'FontSize', opt.fontSize, ...
            'LineWidth', 1.2, 'Box', 'off', 'TickDir', 'out', ...
            'XColor', [0 0 0], 'YColor', [0 0 0]);

        xlim(ax, [-30 30]);

        yAll = yAll(isfinite(yAll));
        if ~isempty(yAll)
            yMin = min(yAll);
            yMax = max(yAll);
            yMin = min(yMin, 0);
            yMax = max(yMax, 0);
            ylim(ax, expand_limits([yMin, yMax], 0.15));
        end
    end

    axEmpty = nexttile(tlo2, 3); %#ok<NASGU>
    axis off

    axLeg = nexttile(tlo2, 4);
    axis(axLeg, 'off');
    if ~isempty(legendHandles)
        legend(axLeg, legendHandles, legendText, ...
            'Location', 'northwest', 'Box', 'off', ...
            'FontName', opt.fontName, 'FontSize', opt.fontSize);
    end
end

%% ---------------- stats ----------------
StatsSummary = struct();

StatsSummary.CBV.PeakCorr.byState = compare_pairs_within_each_state(PeakTable, stateNames, cbvPairs, 'PeakCorr');
StatsSummary.CBV.PeakCorr.byPair  = compare_states_within_each_pair(PeakTable, stateNames, cbvPairs, 'PeakCorr');
StatsSummary.CBV.PeakLag.byState  = compare_pairs_within_each_state(PeakTable, stateNames, cbvPairs, 'PeakLag');
StatsSummary.CBV.PeakLag.byPair   = compare_states_within_each_pair(PeakTable, stateNames, cbvPairs, 'PeakLag');

StatsSummary.Pupil.PeakCorr.byState = compare_pairs_within_each_state(PeakTable, stateNames, pupilPairs, 'PeakCorr');
StatsSummary.Pupil.PeakCorr.byPair  = compare_states_within_each_pair(PeakTable, stateNames, pupilPairs, 'PeakCorr');
StatsSummary.Pupil.PeakLag.byState  = compare_pairs_within_each_state(PeakTable, stateNames, pupilPairs, 'PeakLag');
StatsSummary.Pupil.PeakLag.byPair   = compare_states_within_each_pair(PeakTable, stateNames, pupilPairs, 'PeakLag');

%% ---------------- bar/dot plots ----------------
StatFigs = struct();
StatFigs.CBV_PeakCorr = plot_grouped_bar_with_dots( ...
    PeakTable, stateNames, cbvPairs, 'PeakCorr', pairColor, ...
    'CBV family: max cross-correlation', 'Max cross-correlation', opt);

StatFigs.CBV_PeakLag = plot_grouped_bar_with_dots( ...
    PeakTable, stateNames, cbvPairs, 'PeakLag', pairColor, ...
    'CBV family: delay at max correlation', 'Lag at max correlation (s)', opt);

StatFigs.Pupil_PeakCorr = plot_grouped_bar_with_dots( ...
    PeakTable, stateNames, pupilPairs, 'PeakCorr', pairColor, ...
    'Pupil family: max cross-correlation', 'Max cross-correlation', opt);

StatFigs.Pupil_PeakLag = plot_grouped_bar_with_dots( ...
    PeakTable, stateNames, pupilPairs, 'PeakLag', pairColor, ...
    'Pupil family: delay at max correlation', 'Lag at max correlation (s)', opt);

%% ---------------- save figures ----------------
if logical(opt.saveFigs)
    figList = {};

    for gg = 1:numel(activeGroups)
        figList(end+1,:) = {figCBV(gg),   ['Population_CrossCorrelation_CBV_OptoStim_' activeGroups(gg).name]}; %#ok<AGROW>
        figList(end+1,:) = {figPupil(gg), ['Population_CrossCorrelation_Pupil_OptoStim_' activeGroups(gg).name]}; %#ok<AGROW>
    end

    figList(end+1,:) = {StatFigs.CBV_PeakCorr,  'Population_CrossCorrelation_CBV_PeakCorr_Bars_OptoStim'}; %#ok<AGROW>
    figList(end+1,:) = {StatFigs.CBV_PeakLag,   'Population_CrossCorrelation_CBV_PeakLag_Bars_OptoStim'}; %#ok<AGROW>
    figList(end+1,:) = {StatFigs.Pupil_PeakCorr,'Population_CrossCorrelation_Pupil_PeakCorr_Bars_OptoStim'}; %#ok<AGROW>
    figList(end+1,:) = {StatFigs.Pupil_PeakLag, 'Population_CrossCorrelation_Pupil_PeakLag_Bars_OptoStim'}; %#ok<AGROW>

    for ii = 1:size(figList,1)
        figH = figList{ii,1};
        stub = figList{ii,2};

        if isempty(figH) || ~ishandle(figH)
            continue
        end

        set(figH, 'PaperPositionMode', 'auto');
        curPos = get(figH, 'Position');
        if curPos(3) > curPos(4)
            set(figH, 'PaperOrientation', 'landscape');
        else
            set(figH, 'PaperOrientation', 'portrait');
        end

        drawnow;
        print(figH, fullfile(saveDir, [stub '.pdf']), '-dpdf', '-vector', '-bestfit');
        print(figH, fullfile(saveDir, [stub '.png']), '-dpng', '-r600');
        savefig(figH, fullfile(saveDir, [stub '.fig']));
    end

    save(fullfile(saveDir, 'Population_CrossCorrelation_PeakStats_OptoStim.mat'), ...
        'PopulationSummary', 'PeakTable', 'StatsSummary', '-v7.3');
end
end

%% =========================================================================
% Helpers
%% =========================================================================
function pairDefs = get_pair_definitions_plot()
pairDefs = struct([]);
pairDefs(1).key = 'NE_vs_CBV';
pairDefs(1).displayName = 'NE vs CBV';
pairDefs(2).key = 'ACh_vs_CBV';
pairDefs(2).displayName = 'ACh vs CBV';
pairDefs(3).key = 'Pupil_vs_CBV';
pairDefs(3).displayName = 'Pupil vs CBV';
pairDefs(4).key = 'NE_vs_Pupil';
pairDefs(4).displayName = 'NE vs Pupil';
pairDefs(5).key = 'ACh_vs_Pupil';
pairDefs(5).displayName = 'ACh vs Pupil';
end

function name = get_pair_display_name(pairKey, useCaMKIIa)
if nargin < 2
    useCaMKIIa = false;
end

if useCaMKIIa
    NElabel  = 'CaMKIIa RH';
    AChlabel = 'CaMKIIa LH';
else
    NElabel  = 'NE';
    AChlabel = 'ACh';
end

switch pairKey
    case 'NE_vs_CBV'
        name = [NElabel ' vs CBV'];
    case 'ACh_vs_CBV'
        name = [AChlabel ' vs CBV'];
    case 'Pupil_vs_CBV'
        name = 'Pupil vs CBV';
    case 'NE_vs_Pupil'
        name = [NElabel ' vs Pupil'];
    case 'ACh_vs_Pupil'
        name = [AChlabel ' vs Pupil'];
    otherwise
        name = pairKey;
end
end

function lims = expand_limits(limsIn, frac)
if nargin < 2
    frac = 0.08;
end

if isempty(limsIn) || any(~isfinite(limsIn))
    lims = [-1 1];
    return
end

lo = limsIn(1);
hi = limsIn(2);

if lo == hi
    pad = max(1e-6, abs(lo)*0.1);
else
    pad = (hi - lo)*frac;
end

lims = [lo - pad, hi + pad];
end

function [peakCorr, peakLag] = extract_peak_metrics(lagsSec, xcVals)
maxLagSearchSec = 5;
peakCorr = NaN;
peakLag = NaN;

if isempty(lagsSec) || isempty(xcVals)
    return
end

lagsSec = lagsSec(:);
xcVals = xcVals(:);

valid = isfinite(lagsSec) & isfinite(xcVals) & abs(lagsSec) <= maxLagSearchSec;
if ~any(valid)
    return
end

lagsUse = lagsSec(valid);
xcUse = xcVals(valid);

absVals = abs(xcUse);
mx = max(absVals);
idxAll = find(absVals == mx);

if numel(idxAll) > 1
    [~, kk] = min(abs(lagsUse(idxAll)));
    idx = idxAll(kk);
else
    idx = idxAll;
end

peakCorr = xcUse(idx);
peakLag  = lagsUse(idx);
end

function out = compare_pairs_within_each_state(T, stateNames, pairList, metricName)
out = struct();
for ss = 1:numel(stateNames)
    stateName = stateNames{ss};
    pairCombs = nchoosek(1:numel(pairList), 2);
    rows = {};
    rawP = nan(size(pairCombs,1),1);

    for cc = 1:size(pairCombs,1)
        p1 = pairList{pairCombs(cc,1)};
        p2 = pairList{pairCombs(cc,2)};
        [x1, x2, miceUsed] = get_paired_values_same_state(T, stateName, p1, p2, metricName);

        if numel(x1) >= 2
            [~, p, ~, stats] = ttest(x1, x2);
            mean1 = mean(x1, 'omitnan');
            mean2 = mean(x2, 'omitnan');
            delta = x1 - x2;

            rows(end+1,:) = {stateName, p1, p2, numel(x1), mean1, mean2, mean(delta,'omitnan'), ...
                             stats.tstat, stats.df, p, strjoin(miceUsed, ', ')}; %#ok<AGROW>
            rawP(cc) = p;
        else
            rows(end+1,:) = {stateName, p1, p2, numel(x1), nan, nan, nan, nan, nan, nan, ''}; %#ok<AGROW>
        end
    end

    q = bh_fdr(rawP);
    stateTable = cell2table(rows, 'VariableNames', ...
        {'State','Pair1','Pair2','N','Mean1','Mean2','MeanDiff_1minus2','tStat','df','pRaw','MatchedMice'});
    stateTable.pFDR = q;
    out.(stateName) = stateTable;
end
end

function out = compare_states_within_each_pair(T, stateNames, pairList, metricName)
out = struct();
for pp = 1:numel(pairList)
    pairName = pairList{pp};
    stateCombs = nchoosek(1:numel(stateNames), 2);
    rows = {};
    rawP = nan(size(stateCombs,1),1);

    for cc = 1:size(stateCombs,1)
        s1 = stateNames{stateCombs(cc,1)};
        s2 = stateNames{stateCombs(cc,2)};
        [x1, x2, miceUsed] = get_paired_values_same_pair(T, pairName, s1, s2, metricName);

        if numel(x1) >= 2
            [~, p, ~, stats] = ttest(x1, x2);
            mean1 = mean(x1, 'omitnan');
            mean2 = mean(x2, 'omitnan');
            delta = x1 - x2;

            rows(end+1,:) = {pairName, s1, s2, numel(x1), mean1, mean2, mean(delta,'omitnan'), ...
                             stats.tstat, stats.df, p, strjoin(miceUsed, ', ')}; %#ok<AGROW>
            rawP(cc) = p;
        else
            rows(end+1,:) = {pairName, s1, s2, numel(x1), nan, nan, nan, nan, nan, nan, ''}; %#ok<AGROW>
        end
    end

    q = bh_fdr(rawP);
    pairTable = cell2table(rows, 'VariableNames', ...
        {'Pair','State1','State2','N','Mean1','Mean2','MeanDiff_1minus2','tStat','df','pRaw','MatchedMice'});
    pairTable.pFDR = q;

    validField = matlab.lang.makeValidName(pairName);
    out.(validField) = pairTable;
end
end

function [x1, x2, miceUsed] = get_paired_values_same_state(T, stateName, pair1, pair2, metricName)
idx1 = strcmp(T.State, stateName) & strcmp(T.Pair, pair1);
idx2 = strcmp(T.State, stateName) & strcmp(T.Pair, pair2);

A = T(idx1, {'Mouse', metricName});
B = T(idx2, {'Mouse', metricName});

[commonMice, ia, ib] = intersect(A.Mouse, B.Mouse, 'stable');
x1 = A.(metricName)(ia);
x2 = B.(metricName)(ib);

valid = isfinite(x1) & isfinite(x2);
x1 = x1(valid);
x2 = x2(valid);
miceUsed = commonMice(valid);
end

function [x1, x2, miceUsed] = get_paired_values_same_pair(T, pairName, state1, state2, metricName)
idx1 = strcmp(T.Pair, pairName) & strcmp(T.State, state1);
idx2 = strcmp(T.Pair, pairName) & strcmp(T.State, state2);

A = T(idx1, {'Mouse', metricName});
B = T(idx2, {'Mouse', metricName});

[commonMice, ia, ib] = intersect(A.Mouse, B.Mouse, 'stable');
x1 = A.(metricName)(ia);
x2 = B.(metricName)(ib);

valid = isfinite(x1) & isfinite(x2);
x1 = x1(valid);
x2 = x2(valid);
miceUsed = commonMice(valid);
end

function q = bh_fdr(p)
q = nan(size(p));
valid = find(isfinite(p));
if isempty(valid)
    return
end

pv = p(valid);
[ps, order] = sort(pv(:));
m = numel(ps);
qs = ps .* m ./ (1:m)';
qs = flipud(cummin(flipud(qs)));
qs(qs > 1) = 1;

tmp = nan(size(ps));
tmp(order) = qs;
q(valid) = tmp;
end

function figH = plot_grouped_bar_with_dots(T, stateNames, pairList, metricName, pairColor, figTitleStr, ylabStr, opt)
nStates = numel(stateNames);
nPairs  = numel(pairList);

meanMat = nan(nStates, nPairs);
semMat  = nan(nStates, nPairs);
allVals = cell(nStates, nPairs);

for ss = 1:nStates
    for pp = 1:nPairs
        idx = strcmp(T.State, stateNames{ss}) & strcmp(T.Pair, pairList{pp});
        valsRaw = T.(metricName)(idx);
        vals = valsRaw(isfinite(valsRaw));
        allVals{ss,pp} = vals;

        if ~isempty(vals)
            meanMat(ss,pp) = mean(vals, 'omitnan');
            if numel(vals) > 1
                semMat(ss,pp) = std(vals, 0, 'omitnan') / sqrt(numel(vals));
            else
                semMat(ss,pp) = nan;
            end
        end
    end
end

figH = figure('Color', 'w', 'Name', figTitleStr, 'NumberTitle', 'off');
ax = axes(figH);
hold(ax, 'on');
box(ax, 'off');

set(ax, 'TickDir', 'out', 'LineWidth', 1.2, ...
    'FontName', opt.fontName, 'FontSize', opt.fontSize);

bh = bar(ax, meanMat, 'grouped', 'LineWidth', 1.0);
for pp = 1:nPairs
    bh(pp).FaceColor = pairColor.(pairList{pp});
    bh(pp).FaceAlpha = opt.barFaceAlpha;
end

for pp = 1:nPairs
    xBar = bh(pp).XEndPoints;
    errorbar(ax, xBar, meanMat(:,pp), semMat(:,pp), 'k', ...
        'LineStyle', 'none', 'LineWidth', 1.2, 'CapSize', 10);
end

for pp = 1:nPairs
    xBar = bh(pp).XEndPoints;
    for ss = 1:nStates
        vals = allVals{ss,pp};
        if isempty(vals)
            continue
        end
        xj = xBar(ss) + (rand(size(vals)) - 0.5) * 2 * opt.dotJitter;
        scatter(ax, xj, vals, 36, 'k', 'filled', ...
            'MarkerFaceAlpha', 0.65, 'MarkerEdgeAlpha', 0.65);
    end
end

ax.XTick = 1:nStates;
ax.XTickLabel = stateNames;
xtickangle(ax, 30);

ylabel(ax, ylabStr, 'FontName', opt.fontName, 'FontSize', opt.fontSize);
title(ax, figTitleStr, 'FontName', opt.fontName, 'FontSize', opt.fontSize);

legNames = cellfun(@(x) get_pair_display_name(x, opt.useCaMKIIaLabels), ...
    pairList, 'UniformOutput', false);
leg = legend(ax, legNames, 'Location', 'best', 'Box', 'off');
set(leg, 'FontName', opt.fontName, 'FontSize', opt.fontSize);

yAll = [];
for pp = 1:nPairs
    yAll = [yAll; meanMat(:,pp) + semMat(:,pp)]; %#ok<AGROW>
    yAll = [yAll; meanMat(:,pp) - semMat(:,pp)]; %#ok<AGROW>
end
yAll = yAll(isfinite(yAll));

if ~isempty(yAll)
    ylim(ax, expand_limits([min(yAll), max(yAll)], 0.12));
end
end