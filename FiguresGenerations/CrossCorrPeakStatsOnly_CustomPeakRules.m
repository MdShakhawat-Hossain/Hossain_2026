function [PeakTable, StatsTables, StatFigs, PairGroups] = CrossCorrPeakStatsOnly_CustomPeakRules(rootFolder, FP_animalIDs, CrossCorrResults, varargin)
% CrossCorrPeakStatsOnly_CustomPeakRules
% -------------------------------------------------------------------------
% Stats-only function for cross-correlation peak metrics.
%
% This function:
%   1) Re-extracts per-animal peak correlation and peak lag from CrossCorrResults
%   2) Uses custom peak rules:
%        - NE_vs_CBV    : most negative peak within search window
%        - NE_vs_Pupil  : maximum absolute peak within search window
%        - ACh pairs    : maximum absolute peak within search window
%        - Pupil pairs  : maximum absolute peak within search window
%   3) Builds a new PeakTable
%   4) Tests PeakCorr against zero across animals for each State x Pair
%   5) Tests PeakLag  against zero across animals for each State x Pair
%   6) Makes grouped stats figures with mean +/- SEM and individual mouse dots
%   7) Saves grouped stats tables and figures
%
% INPUTS:
%   rootFolder       : parent folder for saving outputs
%   FP_animalIDs     : cell array of animal IDs
%   CrossCorrResults : structure containing cross-correlation results
%
% Expected CrossCorrResults format:
%   CrossCorrResults.(animalID).states.(stateName).pairs.(pairKey).lagsSec
%   CrossCorrResults.(animalID).states.(stateName).pairs.(pairKey).xcVals
%
% signalMode options:
%   'both'
%       Group 1: NE_vs_CBV, ACh_vs_CBV
%       Group 2: Pupil_vs_CBV, NE_vs_Pupil, ACh_vs_Pupil
%
%   'NE'
%       One group: NE_vs_CBV, Pupil_vs_CBV, NE_vs_Pupil
%
%   'ACh'
%       One group: ACh_vs_CBV, Pupil_vs_CBV, ACh_vs_Pupil
%
% OUTPUTS:
%   PeakTable   : per-animal peak metric table
%   StatsTables : grouped stats tables
%   StatFigs    : grouped stats figure handles
%   PairGroups  : pair group definitions used for tables and figures
%
% Each dot in the figure = one animal.
% Bar = mean across animals.
% Error bar = SEM.
% Stats = one-sample test against zero.
% -------------------------------------------------------------------------

%% ---------------- input parser ----------------
p = inputParser;

addParameter(p, 'signalMode', 'both', @(s)ischar(s) || isstring(s));
% Options:
%   'both'
%   'NE'
%   'ACh'

addParameter(p, 'saveFigs', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'saveTables', true, @(x)islogical(x) || isnumeric(x));

addParameter(p, 'testType', 'ttest', @(s)ischar(s) || isstring(s));
% Options:
%   'ttest'
%   'signrank'

addParameter(p, 'doFDR', true, @(x)islogical(x) || isnumeric(x));

addParameter(p, 'peakSearchWindowSec', [-5 5], @(x)isnumeric(x) && numel(x)==2);

addParameter(p, 'smoothPeakDetection', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'smoothPeakWindowSec', 1.0, @(x)isnumeric(x) && isscalar(x));

addParameter(p, 'fontName', 'Arial', @(s)ischar(s) || isstring(s));
addParameter(p, 'fontSize', 14, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'dotJitter', 0.08, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'barFaceAlpha', 0.85, @(x)isnumeric(x) && isscalar(x));

addParameter(p, 'useCaMKIIaLabels', false, @(x)islogical(x) || isnumeric(x));

addParameter(p, 'stateNames', {}, @(x)iscell(x) || isstring(x));

parse(p, varargin{:});
opt = p.Results;

opt.signalMode = char(opt.signalMode);

if isstring(opt.stateNames)
    opt.stateNames = cellstr(opt.stateNames);
end

%% ---------------- pair groups based on signalMode ----------------
PairGroups = make_pair_groups(opt.signalMode);

allPairs = {};
for gg = 1:numel(PairGroups)
    allPairs = [allPairs, PairGroups(gg).pairs]; %#ok<AGROW>
end
allPairs = unique(allPairs, 'stable');

%% ---------------- default state names ----------------
if isempty(opt.stateNames)
    stateNames = {'Asleep','Stim','All','Alert','REM','NREM','Rest'};
else
    stateNames = opt.stateNames;
end

%% ---------------- save directory ----------------
saveDir = fullfile(rootFolder, ['CrossCorrelation_StatsOnly_' opt.signalMode]);

if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

%% ---------------- colors ----------------
pairColor = struct();

pairColor.NE_vs_CBV    = [0.4660 0.6740 0.1880]; %[0.53 0.30 0.62];
pairColor.ACh_vs_CBV   = [0 0.4470 0.7410];

pairColor.Pupil_vs_CBV = [0.6350 0.0780 0.1840];

pairColor.NE_vs_Pupil  = [0.4660 0.6740 0.1880]; %[0.53 0.30 0.62];
pairColor.ACh_vs_Pupil = [0 0.4470 0.7410];

if opt.signalMode == "ne"
    pairColor.NE_vs_CBV    = [0.53 0.30 0.62];    
    pairColor.Pupil_vs_CBV = [0.6350 0.0780 0.1840];   
    pairColor.NE_vs_Pupil  = [0.15 0.15 0.15];
end
if opt.signalMode == "ach"
    pairColor.ACh_vs_CBV   = [0.53 0.30 0.62];    
    pairColor.Pupil_vs_CBV = [0.6350 0.0780 0.1840];   
    pairColor.ACh_vs_Pupil = [0.15 0.15 0.15];
end

%% =========================================================================
% Build PeakTable from CrossCorrResults using custom peak rules
%% =========================================================================
peakRows = {};

for aa = 1:numel(FP_animalIDs)

    animalID = FP_animalIDs{aa};

    if ~isfield(CrossCorrResults, animalID)
        continue
    end

    if ~isfield(CrossCorrResults.(animalID), 'states')
        continue
    end

    for ss = 1:numel(stateNames)

        stateName = stateNames{ss};

        if ~isfield(CrossCorrResults.(animalID).states, stateName)
            continue
        end

        if ~isfield(CrossCorrResults.(animalID).states.(stateName), 'pairs')
            continue
        end

        for pp = 1:numel(allPairs)

            pairKey = allPairs{pp};

            if ~isfield(CrossCorrResults.(animalID).states.(stateName).pairs, pairKey)
                continue
            end

            S = CrossCorrResults.(animalID).states.(stateName).pairs.(pairKey);

            if ~isfield(S, 'lagsSec') || ~isfield(S, 'xcVals')
                continue
            end

            if isempty(S.lagsSec) || isempty(S.xcVals)
                continue
            end

            [peakCorr, peakLag, peakRule] = extract_peak_custom_rules( ...
                S.lagsSec(:), ...
                S.xcVals(:), ...
                pairKey, ...
                opt.peakSearchWindowSec, ...
                opt.smoothPeakDetection, ...
                opt.smoothPeakWindowSec);

            peakRows(end+1,:) = { ...
                animalID, stateName, pairKey, peakCorr, peakLag, peakRule, ...
                opt.peakSearchWindowSec(1), opt.peakSearchWindowSec(2)}; %#ok<AGROW>
        end
    end
end

PeakTable = cell2table(peakRows, 'VariableNames', ...
    {'Mouse','State','Pair','PeakCorr','PeakLag','PeakRule','SearchWinStartSec','SearchWinEndSec'});

%% If PeakTable is empty, stop cleanly
if isempty(PeakTable)
    warning('PeakTable is empty. No stats or figures were generated.');
    StatsTables = struct();
    StatFigs = struct();
    return
end

%% Remove states that were not found
presentStates = unique(PeakTable.State, 'stable');

stateNamesFound = {};
for ss = 1:numel(stateNames)
    if any(strcmp(presentStates, stateNames{ss}))
        stateNamesFound{end+1} = stateNames{ss}; %#ok<AGROW>
    end
end

stateNames = stateNamesFound;

%% =========================================================================
% Stats tables
% =========================================================================
StatsTables = struct();

% One full table for all selected pairs
StatsTables.PeakCorr_vsZero_AllSelectedPairs = make_vs_zero_stats_table( ...
    PeakTable, stateNames, allPairs, 'PeakCorr', opt.testType, opt.doFDR);

StatsTables.PeakLag_vsZero_AllSelectedPairs = make_vs_zero_stats_table( ...
    PeakTable, stateNames, allPairs, 'PeakLag', opt.testType, opt.doFDR);

% Group-specific tables matching the figures
for gg = 1:numel(PairGroups)

    groupName = PairGroups(gg).name;
    groupPairs = PairGroups(gg).pairs;

    peakCorrField = matlab.lang.makeValidName([groupName '_PeakCorr_vsZero']);
    peakLagField  = matlab.lang.makeValidName([groupName '_PeakLag_vsZero']);

    StatsTables.(peakCorrField) = make_vs_zero_stats_table( ...
        PeakTable, stateNames, groupPairs, 'PeakCorr', opt.testType, opt.doFDR);

    StatsTables.(peakLagField) = make_vs_zero_stats_table( ...
        PeakTable, stateNames, groupPairs, 'PeakLag', opt.testType, opt.doFDR);
end

%% =========================================================================
% Figures
% =========================================================================
StatFigs = struct();

for gg = 1:numel(PairGroups)

    groupName = PairGroups(gg).name;
    groupPairs = PairGroups(gg).pairs;
    groupTitle = PairGroups(gg).title;

    peakCorrStatsField = matlab.lang.makeValidName([groupName '_PeakCorr_vsZero']);
    peakLagStatsField  = matlab.lang.makeValidName([groupName '_PeakLag_vsZero']);

    peakCorrFigField = matlab.lang.makeValidName([groupName '_PeakCorr_vsZero_Figure']);
    peakLagFigField  = matlab.lang.makeValidName([groupName '_PeakLag_vsZero_Figure']);

    StatFigs.(peakCorrFigField) = plot_stats_bars_vs_zero( ...
        PeakTable, StatsTables.(peakCorrStatsField), ...
        stateNames, groupPairs, 'PeakCorr', pairColor, ...
        [groupTitle ': detected peak cross-correlation vs zero'], ...
        'Detected peak cross-correlation', opt);

    StatFigs.(peakLagFigField) = plot_stats_bars_vs_zero( ...
        PeakTable, StatsTables.(peakLagStatsField), ...
        stateNames, groupPairs, 'PeakLag', pairColor, ...
        [groupTitle ': detected peak lag vs zero'], ...
        'Lag at detected peak (s)', opt);
end

%% =========================================================================
% Save tables
% =========================================================================
if logical(opt.saveTables)

    save(fullfile(saveDir, 'CrossCorr_StatsOnly_CustomPeakRules.mat'), ...
        'PeakTable', 'StatsTables', 'PairGroups', 'stateNames', ...
        'allPairs', 'opt', '-v7.3');

    writetable(PeakTable, fullfile(saveDir, 'CrossCorr_CustomPeakRules_PeakTable.csv'));

    xlsxFile = fullfile(saveDir, 'CrossCorr_CustomPeakRules_StatsTables.xlsx');

    writetable(PeakTable, xlsxFile, 'Sheet', 'PeakTable');

    tableNames = fieldnames(StatsTables);

    usedSheetNames = {};

    for ii = 1:numel(tableNames)

        thisName = tableNames{ii};
        T = StatsTables.(thisName);

        sheetName = make_excel_sheet_name(thisName, usedSheetNames);
        usedSheetNames{end+1} = sheetName; %#ok<AGROW>

        writetable(T, xlsxFile, 'Sheet', sheetName);

        csvFile = fullfile(saveDir, [thisName '.csv']);
        writetable(T, csvFile);
    end
end

%% =========================================================================
% Save figures
% =========================================================================
if logical(opt.saveFigs)

    figNames = fieldnames(StatFigs);

    for ii = 1:numel(figNames)

        figName = figNames{ii};
        figH = StatFigs.(figName);

        if isempty(figH) || ~ishandle(figH)
            continue
        end

        set(figH, 'PaperPositionMode', 'auto');
        drawnow;

        print(figH, fullfile(saveDir, [figName '.pdf']), '-dpdf', '-vector', '-bestfit');
        print(figH, fullfile(saveDir, [figName '.png']), '-dpng', '-r600');
        savefig(figH, fullfile(saveDir, [figName '.fig']));
    end
end

fprintf('\nSaved custom peak-rule cross-correlation stats to:\n%s\n', saveDir);

end

%% =========================================================================
% Helper: make pair groups
%% =========================================================================
function PairGroups = make_pair_groups(signalMode)

signalMode = lower(char(signalMode));

switch signalMode

    case 'both'

        PairGroups = struct([]);

        PairGroups(1).name = 'NE_ACh_CBV';
        PairGroups(1).title = 'NE-CBV and ACh-CBV';
        PairGroups(1).pairs = {'NE_vs_CBV','ACh_vs_CBV'};

        PairGroups(2).name = 'PupilRelated';
        PairGroups(2).title = 'Pupil-related comparisons';
        PairGroups(2).pairs = {'Pupil_vs_CBV','NE_vs_Pupil','ACh_vs_Pupil'};

    case 'ne'

        PairGroups = struct([]);

        PairGroups(1).name = 'NE_SelectedPairs';
        PairGroups(1).title = 'NE-selected comparisons';
        PairGroups(1).pairs = {'NE_vs_CBV','Pupil_vs_CBV','NE_vs_Pupil'};

    case 'ach'

        PairGroups = struct([]);

        PairGroups(1).name = 'ACh_SelectedPairs';
        PairGroups(1).title = 'ACh-selected comparisons';
        PairGroups(1).pairs = {'ACh_vs_CBV','Pupil_vs_CBV','ACh_vs_Pupil'};

    otherwise

        error('Unknown signalMode: %s. Use ''both'', ''NE'', or ''ACh''.', signalMode);
end

end

%% =========================================================================
% Helper: custom peak extraction
%% =========================================================================
function [peakCorr, peakLag, peakRule] = extract_peak_custom_rules( ...
    lagsSec, xcVals, pairKey, searchWindowSec, doSmooth, smoothWindowSec)

peakCorr = NaN;
peakLag  = NaN;
peakRule = '';

if isempty(lagsSec) || isempty(xcVals)
    return
end

lagsSec = lagsSec(:);
xcVals  = xcVals(:);

valid = isfinite(lagsSec) & isfinite(xcVals) & ...
        lagsSec >= searchWindowSec(1) & ...
        lagsSec <= searchWindowSec(2);

if ~any(valid)
    return
end

lagsUse = lagsSec(valid);
xcRaw   = xcVals(valid);

xcForPeak = xcRaw;

%% Smooth only for peak detection
if logical(doSmooth) && numel(xcRaw) > 3

    dLag = median(diff(lagsUse), 'omitnan');

    if isfinite(dLag) && dLag > 0

        smoothPts = max(3, round(smoothWindowSec / dLag));

        if mod(smoothPts, 2) == 0
            smoothPts = smoothPts + 1;
        end

        smoothPts = min(smoothPts, numel(xcRaw));

        if smoothPts >= 3
            xcForPeak = smoothdata(xcRaw, 'movmean', smoothPts, 'omitnan');
        end
    end
end

%% Custom peak rule
if strcmp(pairKey, 'NE_vs_CBV')

    % NE vs CBV: use most negative peak
    peakRule = 'negative';

    targetVal = min(xcForPeak, [], 'omitnan');
    idxAll = find(xcForPeak == targetVal);

elseif strcmp(pairKey, 'NE_vs_Pupil')

    % NE vs Pupil: use maximum absolute peak
    peakRule = 'max_absolute';

    absVals = abs(xcForPeak);
    targetVal = max(absVals, [], 'omitnan');
    idxAll = find(absVals == targetVal);

elseif startsWith(pairKey, 'ACh_') || contains(pairKey, 'ACh_vs')

    % ACh pairs: use maximum absolute peak
    peakRule = 'max_absolute';

    absVals = abs(xcForPeak);
    targetVal = max(absVals, [], 'omitnan');
    idxAll = find(absVals == targetVal);

elseif startsWith(pairKey, 'Pupil_') || contains(pairKey, 'Pupil_vs')

    % Pupil pairs: use maximum absolute peak
    peakRule = 'max_absolute';

    absVals = abs(xcForPeak);
    targetVal = max(absVals, [], 'omitnan');
    idxAll = find(absVals == targetVal);

else

    % Fallback: use maximum absolute peak
    peakRule = 'max_absolute';

    absVals = abs(xcForPeak);
    targetVal = max(absVals, [], 'omitnan');
    idxAll = find(absVals == targetVal);
end

if isempty(idxAll)
    return
end

%% If tie, choose closest to zero lag
if numel(idxAll) > 1
    [~, kk] = min(abs(lagsUse(idxAll)));
    idx = idxAll(kk);
else
    idx = idxAll;
end

% Report raw cross-correlation at the lag selected from smoothed trace
peakCorr = xcRaw(idx);
peakLag  = lagsUse(idx);

end

%% =========================================================================
% Helper: one-sample stats against zero
%% =========================================================================
function StatsTable = make_vs_zero_stats_table(T, stateNames, pairList, metricName, testType, doFDR)

rows = {};
rawP = [];

for ss = 1:numel(stateNames)

    stateName = stateNames{ss};

    for pp = 1:numel(pairList)

        pairName = pairList{pp};

        idx = strcmp(T.State, stateName) & strcmp(T.Pair, pairName);

        vals = T.(metricName)(idx);
        mice = T.Mouse(idx);

        valid = isfinite(vals);
        vals = vals(valid);
        mice = mice(valid);

        n = numel(vals);

        meanVal = nan;
        medianVal = nan;
        stdVal = nan;
        semVal = nan;
        ciLow = nan;
        ciHigh = nan;
        tStat = nan;
        zVal = nan;
        df = nan;
        pRaw = nan;
        testUsed = char(testType);

        if n >= 2

            meanVal = mean(vals, 'omitnan');
            medianVal = median(vals, 'omitnan');
            stdVal = std(vals, 0, 'omitnan');
            semVal = stdVal ./ sqrt(n);

            switch lower(char(testType))

                case 'ttest'

                    [~, pRaw, ci, stats] = ttest(vals, 0);

                    ciLow = ci(1);
                    ciHigh = ci(2);
                    tStat = stats.tstat;
                    df = stats.df;
                    testUsed = 'one-sample t-test vs 0';

                case 'signrank'

                    [pRaw, ~, stats] = signrank(vals, 0);

                    if isfield(stats, 'zval')
                        zVal = stats.zval;
                    end

                    testUsed = 'Wilcoxon signed-rank vs 0';

                otherwise

                    error('Unknown testType: %s. Use ''ttest'' or ''signrank''.', testType);
            end
        end

        rawP(end+1,1) = pRaw; %#ok<AGROW>

        rows(end+1,:) = { ...
            stateName, pairName, metricName, n, ...
            meanVal, medianVal, stdVal, semVal, ciLow, ciHigh, ...
            tStat, zVal, df, pRaw, testUsed, strjoin(mice, ', ')}; %#ok<AGROW>
    end
end

if logical(doFDR)
    pFDR = bh_fdr(rawP);
else
    pFDR = nan(size(rawP));
end

StatsTable = cell2table(rows, 'VariableNames', ...
    {'State','Pair','Metric','N','Mean','Median','STD','SEM', ...
     'CI95_low','CI95_high','tStat','zVal','df','pRaw','Test','Mice'});

StatsTable.pFDR = pFDR;
StatsTable.SignificanceRaw = p_to_stars(StatsTable.pRaw);
StatsTable.SignificanceFDR = p_to_stars(StatsTable.pFDR);

end

%% =========================================================================
% Helper: plot bars, dots, and stats against zero
%% =========================================================================
function figH = plot_stats_bars_vs_zero(T, StatsTable, stateNames, pairList, metricName, pairColor, figTitleStr, ylabStr, opt)

nStates = numel(stateNames);
nPairs  = numel(pairList);

meanMat = nan(nStates, nPairs);
semMat  = nan(nStates, nPairs);
pMat    = nan(nStates, nPairs);
qMat    = nan(nStates, nPairs);

allVals = cell(nStates, nPairs);

for ss = 1:nStates

    for pp = 1:nPairs

        stateName = stateNames{ss};
        pairName = pairList{pp};

        idx = strcmp(T.State, stateName) & strcmp(T.Pair, pairName);

        vals = T.(metricName)(idx);
        vals = vals(isfinite(vals));

        allVals{ss,pp} = vals;

        if ~isempty(vals)

            meanMat(ss,pp) = mean(vals, 'omitnan');

            if numel(vals) > 1
                semMat(ss,pp) = std(vals, 0, 'omitnan') ./ sqrt(numel(vals));
            end
        end

        idxStats = strcmp(StatsTable.State, stateName) & ...
                   strcmp(StatsTable.Pair, pairName) & ...
                   strcmp(StatsTable.Metric, metricName);

        if any(idxStats)

            firstIdx = find(idxStats, 1, 'first');

            pMat(ss,pp) = StatsTable.pRaw(firstIdx);

            if ismember('pFDR', StatsTable.Properties.VariableNames)
                qMat(ss,pp) = StatsTable.pFDR(firstIdx);
            end
        end
    end
end

figH = figure('Color', 'w', 'Name', figTitleStr, 'NumberTitle', 'off');

ax = axes(figH);
hold(ax, 'on');
box(ax, 'off');

set(ax, ...
    'TickDir', 'out', ...
    'LineWidth', 1.2, ...
    'FontName', opt.fontName, ...
    'FontSize', opt.fontSize);

%% zero line
yline(ax, 0, ':', ...
    'Color', [0.25 0.25 0.25], ...
    'LineWidth', 1.2, ...
    'HandleVisibility', 'off');

%% grouped bars
bh = bar(ax, meanMat, 'grouped', 'LineWidth', 1.0);

for pp = 1:nPairs

    pairName = pairList{pp};

    if isfield(pairColor, pairName)
        bh(pp).FaceColor = pairColor.(pairName);
    else
        bh(pp).FaceColor = [0.5 0.5 0.5];
    end

    bh(pp).FaceAlpha = opt.barFaceAlpha;
end

%% error bars
for pp = 1:nPairs

    xBar = bh(pp).XEndPoints;

    errorbar(ax, xBar, meanMat(:,pp), semMat(:,pp), ...
        'k', ...
        'LineStyle', 'none', ...
        'LineWidth', 1.2, ...
        'CapSize', 10, ...
        'HandleVisibility', 'off');
end

%% individual mouse dots
for pp = 1:nPairs

    xBar = bh(pp).XEndPoints;

    for ss = 1:nStates

        vals = allVals{ss,pp};

        if isempty(vals)
            continue
        end

        xj = xBar(ss) + (rand(size(vals)) - 0.5) * 2 * opt.dotJitter;

        scatter(ax, xj, vals, 38, ...
            'k', 'filled', ...
            'MarkerFaceAlpha', 0.65, ...
            'MarkerEdgeAlpha', 0.65, ...
            'HandleVisibility', 'off');
    end
end

%% labels
ax.XTick = 1:nStates;
ax.XTickLabel = stateNames;

xtickangle(ax, 30);

ylabel(ax, ylabStr, ...
    'FontName', opt.fontName, ...
    'FontSize', opt.fontSize);

title(ax, figTitleStr, ...
    'FontName', opt.fontName, ...
    'FontSize', opt.fontSize, ...
    'Interpreter', 'none');

legNames = cellfun(@(x) get_pair_display_name(x, opt.useCaMKIIaLabels), ...
    pairList, 'UniformOutput', false);

leg = legend(ax, legNames, ...
    'Location', 'best', ...
    'Box', 'off');

set(leg, 'FontName', opt.fontName, 'FontSize', opt.fontSize);

%% y limits
yAll = [];

for pp = 1:nPairs

    yAll = [yAll; meanMat(:,pp) + semMat(:,pp)]; %#ok<AGROW>
    yAll = [yAll; meanMat(:,pp) - semMat(:,pp)]; %#ok<AGROW>

    for ss = 1:nStates
        yAll = [yAll; allVals{ss,pp}(:)]; %#ok<AGROW>
    end
end

yAll = yAll(isfinite(yAll));

if isempty(yAll)
    ylim(ax, [-1 1]);
else
    lo = min([yAll; 0]);
    hi = max([yAll; 0]);
    ylim(ax, expand_limits([lo hi], 0.25));
end

%% significance stars
yl = ylim(ax);
yrange = yl(2) - yl(1);

for pp = 1:nPairs

    xBar = bh(pp).XEndPoints;

    for ss = 1:nStates

        q = qMat(ss,pp);
        p = pMat(ss,pp);

        % Use FDR-corrected p-value if available
        if isfinite(q)
            starText = p_to_star_single(q);
        else
            starText = p_to_star_single(p);
        end

        if strcmp(starText, 'n.s.') || isempty(starText)
            continue
        end

        vals = allVals{ss,pp};

        if isempty(vals)
            continue
        end

        thisY = max([vals(:); meanMat(ss,pp) + semMat(ss,pp)], [], 'omitnan');

        if thisY >= 0
            yStar = thisY + 0.05 * yrange;
        else
            yStar = 0 + 0.05 * yrange;
        end

        text(ax, xBar(ss), yStar, starText, ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', ...
            'FontName', opt.fontName, ...
            'FontSize', opt.fontSize, ...
            'FontWeight', 'bold', ...
            'Color', 'k');
    end
end

end

%% =========================================================================
% Helper: BH-FDR
%% =========================================================================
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

%% =========================================================================
% Helper: p to stars, vector
%% =========================================================================
function stars = p_to_stars(p)

stars = strings(size(p));

for ii = 1:numel(p)
    stars(ii) = string(p_to_star_single(p(ii)));
end

stars = cellstr(stars);

end

%% =========================================================================
% Helper: p to star, single
%% =========================================================================
function s = p_to_star_single(p)

if ~isfinite(p)
    s = '';
elseif p < 0.001
    s = '***';
elseif p < 0.01
    s = '**';
elseif p < 0.05
    s = '*';
else
    s = 'n.s.';
end

end

%% =========================================================================
% Helper: display names
%% =========================================================================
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

%% =========================================================================
% Helper: expand limits
%% =========================================================================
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
    pad = max(1e-6, abs(lo) * 0.1);
else
    pad = (hi - lo) * frac;
end

lims = [lo - pad, hi + pad];

end

%% =========================================================================
% Helper: Excel sheet name
%% =========================================================================
function sheetName = make_excel_sheet_name(baseName, usedSheetNames)

% Excel sheet names must be <= 31 characters and cannot contain:
% : \ / ? * [ ]

sheetName = char(baseName);

badChars = {':','\','/','?','*','[',']'};
for ii = 1:numel(badChars)
    sheetName = strrep(sheetName, badChars{ii}, '_');
end

if numel(sheetName) > 31
    sheetName = sheetName(1:31);
end

originalName = sheetName;
counter = 1;

while any(strcmp(usedSheetNames, sheetName))

    suffix = ['_' num2str(counter)];
    maxBaseLen = 31 - numel(suffix);

    if numel(originalName) > maxBaseLen
        sheetName = [originalName(1:maxBaseLen) suffix];
    else
        sheetName = [originalName suffix];
    end

    counter = counter + 1;
end

end