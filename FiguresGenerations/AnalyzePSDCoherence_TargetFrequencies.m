function [FreqSummaryTable, StateStatsTable, FreqBandStatsTable, figPSD, figCoh, figFreqPSD, figFreqCoh] = AnalyzePSDCoherence_TargetFrequencies( ...
    rootFolder, FP_animalIDs, SpectralResults, varargin)
% AnalyzePSDCoherence_TargetFrequencies
% -------------------------------------------------------------------------
% Extracts PSD power and coherence at selected frequency bands from
% SpectralResults, makes summary plots, and runs paired statistics.
%
% This function uses the same SpectralResults structure as:
% PlotPSDCoherence_ChunkedSingleBaseline_MultiPair
%
% DEFAULT FREQUENCY BANDS:
%   0.02 Hz band: 0.01 - 0.03 Hz
%   0.10 Hz band: 0.08 - 0.12 Hz
%   0.35 Hz band: 0.30 - 0.40 Hz
%
% DEFAULT PSD SIGNALS:
%   NE, ACh, Pupil, CBV_NE
%
% DEFAULT COHERENCE PAIRS:
%   NE_CBV_vs_NE_GFP
%   ACh_CBV_vs_ACh_GFP
%   NE_CBV_vs_Pupil
%   NE_GFP_vs_Pupil
%   ACh_GFP_vs_Pupil
%
% STATE COMPARISONS:
%   NREM   vs Rest
%   REM    vs Rest
%   NREM   vs REM
%   All    vs Alert
%   Stim   vs Alert
%   Asleep vs Alert
%
% FREQUENCY-BAND COMPARISONS WITHIN EACH STATE:
%   0.01-0.03 Hz vs 0.08-0.12 Hz
%   0.01-0.03 Hz vs 0.30-0.40 Hz
%   0.08-0.12 Hz vs 0.30-0.40 Hz
%
% STATS:
%   PSD stats are run on log10(PSD).
%   Coherence stats are run on raw coherence.
%   Plots show raw PSD/coherence values.
%
% FDR:
%   State-comparison FDR:
%       separately within Metric + SignalOrPair
%
%   Frequency-band-comparison FDR:
%       separately within Metric + SignalOrPair + State
%
% OUTPUTS:
%   FreqSummaryTable     : animal-level extracted values
%   StateStatsTable      : paired state-comparison stats
%   FreqBandStatsTable   : paired frequency-band-comparison stats
%   figPSD               : state-comparison PSD summary figure
%   figCoh               : state-comparison coherence summary figure
%   figFreqPSD           : within-state frequency-comparison PSD figure
%   figFreqCoh           : within-state frequency-comparison coherence figure
%
% Example:
% [FreqSummaryTable, StateStatsTable, FreqBandStatsTable, figPSD, figCoh, figFreqPSD, figFreqCoh] = ...
%     AnalyzePSDCoherence_TargetFrequencies(rootFolder, FP_animalIDs, SpectralResults, ...
%     'includeRest', true, ...
%     'saveFigs', true);
% -------------------------------------------------------------------------

%% Options
p = inputParser;

addParameter(p,'includeRest',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'saveFigs',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'fontName','Arial',@(s)ischar(s)||isstring(s));
addParameter(p,'fontSize',14,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'lineWidth',1.5,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'dotSize',45,@(x)isnumeric(x)&&isscalar(x));

% Frequency bands
addParameter(p,'targetBands',[0.015 0.025; 0.09 0.11; 0.33 0.37], ...
    @(x)isnumeric(x)&&size(x,2)==2);
addParameter(p,'freqLabels',{'0.01-0.03 Hz','0.08-0.12 Hz','0.30-0.40 Hz'}, ...
    @(x)iscell(x)||isstring(x));

% Extraction modes
addParameter(p,'psdExtractMode','bandmean',@(s)ischar(s)||isstring(s));
addParameter(p,'cohExtractMode','bandmean',@(s)ischar(s)||isstring(s));

% Plot selection
addParameter(p,'psdSignalsToPlot',{'NE','ACh','Pupil','CBV_NE'}, ...
    @(x)iscell(x)||isstring(x)||ischar(x));
addParameter(p,'cohPairsToPlot','all', ...
    @(x)iscell(x)||isstring(x)||ischar(x));

% States and comparisons
addParameter(p,'statesToPlot',{'Alert','All','Stim','Asleep','Rest','NREM','REM'}, ...
    @(x)iscell(x)||isstring(x));

defaultStateComparisons = {
    'NREM',   'Rest'
    'REM',    'Rest'
    'NREM',   'REM'
    'All',    'Alert'
    'Stim',   'Alert'
    'Asleep', 'Alert'
    };
addParameter(p,'stateComparisons',defaultStateComparisons,@(x)iscell(x)&&size(x,2)==2);

% Frequency-band comparisons
addParameter(p,'runFrequencyBandComparisons',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'statesForFrequencyBandComparisons',{'Rest','NREM','REM','Alert','All','Stim','Asleep'}, ...
    @(x)iscell(x)||isstring(x));

% Leave empty to auto-generate all pairwise frequency comparisons.
addParameter(p,'freqBandComparisons',{},@(x)iscell(x));

% Stats
addParameter(p,'runSignrank',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'applyFDR',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'minAnimalsForStats',3,@(x)isnumeric(x)&&isscalar(x));

% Figure stats stars
addParameter(p,'showStatsStars',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'stateStarPColumn','p_ttest_FDR',@(s)ischar(s)||isstring(s));
addParameter(p,'freqStarPColumn','p_ttest_FDR',@(s)ischar(s)||isstring(s));
addParameter(p,'hideNS',true,@(x)islogical(x)||isnumeric(x));

% Appearance
addParameter(p,'showIndividualDots',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'showMeanBars',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'showSEM',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'useCaMKIIaNames',false,@(x)islogical(x)||isnumeric(x));

parse(p,varargin{:});
opt = p.Results;

opt.freqLabels = cellstr(opt.freqLabels);
opt.psdExtractMode = lower(char(opt.psdExtractMode));
opt.cohExtractMode = lower(char(opt.cohExtractMode));
opt.statesToPlot = cellstr(opt.statesToPlot);
opt.statesForFrequencyBandComparisons = cellstr(opt.statesForFrequencyBandComparisons);
opt.stateStarPColumn = char(opt.stateStarPColumn);
opt.freqStarPColumn = char(opt.freqStarPColumn);

if ischar(opt.psdSignalsToPlot) || isstring(opt.psdSignalsToPlot)
    opt.psdSignalsToPlot = cellstr(opt.psdSignalsToPlot);
else
    opt.psdSignalsToPlot = cellstr(opt.psdSignalsToPlot);
end

if size(opt.targetBands,1) ~= numel(opt.freqLabels)
    error('Number of frequency bands must match number of frequency labels.');
end

pairMap = getPairMap();
allPairKeys = fieldnames(pairMap);

if ischar(opt.cohPairsToPlot) || isstring(opt.cohPairsToPlot)
    if strcmpi(char(opt.cohPairsToPlot),'all')
        opt.cohPairsToPlot = allPairKeys;
    else
        opt.cohPairsToPlot = cellstr(opt.cohPairsToPlot);
    end
else
    opt.cohPairsToPlot = cellstr(opt.cohPairsToPlot);
end

if isempty(opt.freqBandComparisons)
    opt.freqBandComparisons = makeDefaultFreqBandComparisons(opt.freqLabels);
end

signalDefs = getSignalPSDDefs();

saveDir = fullfile(rootFolder,'PSD_Coherence_TargetFrequencies');
if ~exist(saveDir,'dir')
    mkdir(saveDir);
end

stateColor = getStateColors(opt.includeRest);
freqColor = getFrequencyColors(numel(opt.freqLabels));

%% Warnings
comparisonStates = unique(opt.stateComparisons(:));
if any(strcmpi(comparisonStates,'Rest')) && ~logical(opt.includeRest)
    warning('includeRest is false, but Rest is included in stateComparisons.');
end

if any(strcmpi(comparisonStates,'Rest')) && ~any(strcmp(opt.statesToPlot,'Rest'))
    warning('Rest is included in stateComparisons but not statesToPlot. Stats may run, but Rest will not appear in figure.');
end

%% ------------------------------------------------------------------------
% Build animal-level frequency summary table
% -------------------------------------------------------------------------
rows = {};

% PSD rows
for aa = 1:numel(FP_animalIDs)
    animalID = FP_animalIDs{aa};

    for ss = 1:numel(opt.statesToPlot)
        stateName = opt.statesToPlot{ss};

        for sigIdx = 1:numel(opt.psdSignalsToPlot)
            sigName = opt.psdSignalsToPlot{sigIdx};

            if ~isfield(signalDefs,sigName)
                warning('PSD signal %s is not defined. Skipping.', sigName);
                continue
            end

            def = signalDefs.(sigName);

            [f, y] = getAnimalPSD(SpectralResults, animalID, def.pairKey, def.whichPSD, stateName);

            if isempty(f) || isempty(y)
                continue
            end

            for ff = 1:size(opt.targetBands,1)
                fLow = opt.targetBands(ff,1);
                fHigh = opt.targetBands(ff,2);
                freqLabel = opt.freqLabels{ff};

                valRaw = extractFrequencyValue(f, y, fLow, fHigh, opt.psdExtractMode);

                % PSD stats on log10(PSD)
                if isfinite(valRaw) && valRaw > 0
                    valStats = log10(valRaw);
                else
                    valStats = nan;
                end

                rows(end+1,:) = { ...
                    'PSD', sigName, animalID, stateName, freqLabel, ...
                    fLow, fHigh, valRaw, valStats}; %#ok<AGROW>
            end
        end
    end
end

% Coherence rows
for aa = 1:numel(FP_animalIDs)
    animalID = FP_animalIDs{aa};

    for ss = 1:numel(opt.statesToPlot)
        stateName = opt.statesToPlot{ss};

        for pairIdx = 1:numel(opt.cohPairsToPlot)
            pairKey = opt.cohPairsToPlot{pairIdx};

            if ~isfield(pairMap,pairKey)
                warning('Coherence pair %s is not defined. Skipping.', pairKey);
                continue
            end

            [f, c] = getAnimalCoherence(SpectralResults, animalID, pairKey, stateName);

            if isempty(f) || isempty(c)
                continue
            end

            for ff = 1:size(opt.targetBands,1)
                fLow = opt.targetBands(ff,1);
                fHigh = opt.targetBands(ff,2);
                freqLabel = opt.freqLabels{ff};

                valRaw = extractFrequencyValue(f, c, fLow, fHigh, opt.cohExtractMode);

                % Coherence stats on raw coherence
                if isfinite(valRaw)
                    valStats = valRaw;
                else
                    valStats = nan;
                end

                rows(end+1,:) = { ...
                    'Coherence', pairKey, animalID, stateName, freqLabel, ...
                    fLow, fHigh, valRaw, valStats}; %#ok<AGROW>
            end
        end
    end
end

if isempty(rows)
    warning('No PSD or coherence values were extracted. Check SpectralResults, animal IDs, and state names.');

    FreqSummaryTable = table();
    StateStatsTable = table();
    FreqBandStatsTable = table();
    figPSD = gobjects(0);
    figCoh = gobjects(0);
    figFreqPSD = gobjects(0);
    figFreqCoh = gobjects(0);
    return
end

FreqSummaryTable = cell2table(rows, ...
    'VariableNames', { ...
    'Metric','SignalOrPair','AnimalID','State','FrequencyLabel', ...
    'FreqLow','FreqHigh','ValueRaw','ValueForStats'});

%% ------------------------------------------------------------------------
% State-comparison statistics
% -------------------------------------------------------------------------
StateStatsTable = runPairedStateStats(FreqSummaryTable, opt.stateComparisons, ...
    opt.minAnimalsForStats, opt.runSignrank);

if logical(opt.applyFDR) && ~isempty(StateStatsTable)
    StateStatsTable = addFDRColumns_StateComparisons(StateStatsTable);
end

%% ------------------------------------------------------------------------
% Frequency-band-comparison statistics
% -------------------------------------------------------------------------
if logical(opt.runFrequencyBandComparisons)
    FreqBandStatsTable = runPairedFrequencyBandStats(FreqSummaryTable, ...
        opt.statesForFrequencyBandComparisons, opt.freqBandComparisons, ...
        opt.minAnimalsForStats, opt.runSignrank);

    if logical(opt.applyFDR) && ~isempty(FreqBandStatsTable)
        FreqBandStatsTable = addFDRColumns_FrequencyBandComparisons(FreqBandStatsTable);
    end
else
    FreqBandStatsTable = table();
end

%% ------------------------------------------------------------------------
% State-comparison plots
% -------------------------------------------------------------------------
figPSD = makeStateSummaryFigure( ...
    FreqSummaryTable, ...
    StateStatsTable, ...
    'PSD', ...
    opt.psdSignalsToPlot, ...
    opt.statesToPlot, ...
    opt.freqLabels, ...
    stateColor, ...
    opt, ...
    'PSD');

figCoh = makeStateSummaryFigure( ...
    FreqSummaryTable, ...
    StateStatsTable, ...
    'Coherence', ...
    opt.cohPairsToPlot, ...
    opt.statesToPlot, ...
    opt.freqLabels, ...
    stateColor, ...
    opt, ...
    'Coherence');

%% ------------------------------------------------------------------------
% Frequency-band-comparison plots
% -------------------------------------------------------------------------
if logical(opt.runFrequencyBandComparisons)
    figFreqPSD = makeFrequencyBandComparisonFigure( ...
        FreqSummaryTable, ...
        FreqBandStatsTable, ...
        'PSD', ...
        opt.psdSignalsToPlot, ...
        opt.statesForFrequencyBandComparisons, ...
        opt.freqLabels, ...
        freqColor, ...
        opt, ...
        'PSD');

    figFreqCoh = makeFrequencyBandComparisonFigure( ...
        FreqSummaryTable, ...
        FreqBandStatsTable, ...
        'Coherence', ...
        opt.cohPairsToPlot, ...
        opt.statesForFrequencyBandComparisons, ...
        opt.freqLabels, ...
        freqColor, ...
        opt, ...
        'Coherence');
else
    figFreqPSD = gobjects(0);
    figFreqCoh = gobjects(0);
end

%% ------------------------------------------------------------------------
% Save
% -------------------------------------------------------------------------
if logical(opt.saveFigs)
    save(fullfile(saveDir,'PSD_Coherence_TargetFrequency_Summary.mat'), ...
        'FreqSummaryTable','StateStatsTable','FreqBandStatsTable','opt','-v7.3');

    writetable(FreqSummaryTable,   fullfile(saveDir,'PSD_Coherence_TargetFrequency_AnimalValues.csv'));
    writetable(StateStatsTable,    fullfile(saveDir,'PSD_Coherence_TargetFrequency_StateStats.csv'));
    writetable(FreqBandStatsTable, fullfile(saveDir,'PSD_Coherence_TargetFrequency_FreqBandStats.csv'));

    saveFigureSet(figPSD,     saveDir, 'TargetFrequency_StateComparison_PSD');
    saveFigureSet(figCoh,     saveDir, 'TargetFrequency_StateComparison_Coherence');
    saveFigureSet(figFreqPSD, saveDir, 'TargetFrequency_WithinStateFreqComparison_PSD');
    saveFigureSet(figFreqCoh, saveDir, 'TargetFrequency_WithinStateFreqComparison_Coherence');
end

end

%% =========================================================================
% STATE-COMPARISON STATS
% =========================================================================

function StateStatsTable = runPairedStateStats(FreqSummaryTable, stateComparisons, minAnimalsForStats, runSignrank)

if isempty(FreqSummaryTable)
    StateStatsTable = table();
    return
end

metrics = unique(FreqSummaryTable.Metric,'stable');
items = unique(FreqSummaryTable.SignalOrPair,'stable');
freqLabels = unique(FreqSummaryTable.FrequencyLabel,'stable');

statRows = {};

for mm = 1:numel(metrics)
    metricName = metrics{mm};

    for ii = 1:numel(items)
        itemName = items{ii};

        hasItemMetric = any(strcmp(FreqSummaryTable.Metric,metricName) & ...
                            strcmp(FreqSummaryTable.SignalOrPair,itemName));
        if ~hasItemMetric
            continue
        end

        for ff = 1:numel(freqLabels)
            freqLabel = freqLabels{ff};

            for cc = 1:size(stateComparisons,1)
                state1 = stateComparisons{cc,1};
                state2 = stateComparisons{cc,2};

                T1 = FreqSummaryTable( ...
                    strcmp(FreqSummaryTable.Metric,metricName) & ...
                    strcmp(FreqSummaryTable.SignalOrPair,itemName) & ...
                    strcmp(FreqSummaryTable.FrequencyLabel,freqLabel) & ...
                    strcmp(FreqSummaryTable.State,state1), :);

                T2 = FreqSummaryTable( ...
                    strcmp(FreqSummaryTable.Metric,metricName) & ...
                    strcmp(FreqSummaryTable.SignalOrPair,itemName) & ...
                    strcmp(FreqSummaryTable.FrequencyLabel,freqLabel) & ...
                    strcmp(FreqSummaryTable.State,state2), :);

                if isempty(T1) || isempty(T2)
                    continue
                end

                [x1raw, x2raw, x1stats, x2stats, commonAnimals] = pairAnimalValues(T1,T2);

                n = numel(x1stats);

                [p_ttest, p_signrank, h_ttest, meanDiffStats, semDiffStats, cohenDz] = ...
                    pairedStatsCore(x1stats, x2stats, minAnimalsForStats, runSignrank);

                dRaw = x1raw - x2raw;
                mean1Raw = mean(x1raw,'omitnan');
                mean2Raw = mean(x2raw,'omitnan');
                meanDiffRaw = mean(dRaw,'omitnan');

                if isfinite(mean2Raw) && mean2Raw ~= 0
                    percentChangeRaw = 100 * (mean1Raw - mean2Raw) ./ mean2Raw;
                else
                    percentChangeRaw = nan;
                end

                statRows(end+1,:) = { ...
                    metricName, itemName, freqLabel, ...
                    state1, state2, n, ...
                    mean1Raw, semVector(x1raw), ...
                    mean2Raw, semVector(x2raw), ...
                    meanDiffRaw, semVector(dRaw), ...
                    percentChangeRaw, ...
                    meanDiffStats, semDiffStats, cohenDz, ...
                    p_ttest, p_signrank, h_ttest, ...
                    strjoin(commonAnimals,',')}; %#ok<AGROW>
            end
        end
    end
end

if isempty(statRows)
    StateStatsTable = table();
    return
end

StateStatsTable = cell2table(statRows, ...
    'VariableNames', { ...
    'Metric','SignalOrPair','FrequencyLabel', ...
    'State1','State2','N', ...
    'Mean1_Raw','SEM1_Raw', ...
    'Mean2_Raw','SEM2_Raw', ...
    'MeanDiff_Raw','SEMDiff_Raw', ...
    'PercentChange_Raw', ...
    'MeanDiff_ForStats','SEMDiff_ForStats','CohenDz_ForStats', ...
    'p_ttest','p_signrank','h_ttest', ...
    'AnimalIDs'});
end

function StateStatsTable = addFDRColumns_StateComparisons(StateStatsTable)

StateStatsTable.p_ttest_FDR = nan(height(StateStatsTable),1);
StateStatsTable.p_signrank_FDR = nan(height(StateStatsTable),1);

if isempty(StateStatsTable)
    return
end

% FDR separately within Metric + SignalOrPair.
metrics = unique(StateStatsTable.Metric,'stable');

for mm = 1:numel(metrics)
    metricName = metrics{mm};

    idxMetric = strcmp(StateStatsTable.Metric,metricName);
    items = unique(StateStatsTable.SignalOrPair(idxMetric),'stable');

    for ii = 1:numel(items)
        itemName = items{ii};

        idxFamily = strcmp(StateStatsTable.Metric,metricName) & ...
                    strcmp(StateStatsTable.SignalOrPair,itemName);

        p1 = StateStatsTable.p_ttest(idxFamily);
        StateStatsTable.p_ttest_FDR(idxFamily) = fdr_bh_vector(p1);

        p2 = StateStatsTable.p_signrank(idxFamily);
        StateStatsTable.p_signrank_FDR(idxFamily) = fdr_bh_vector(p2);
    end
end

end

%% =========================================================================
% FREQUENCY-BAND-COMPARISON STATS
% =========================================================================

function FreqBandStatsTable = runPairedFrequencyBandStats(FreqSummaryTable, statesForComparison, freqBandComparisons, minAnimalsForStats, runSignrank)

if isempty(FreqSummaryTable)
    FreqBandStatsTable = table();
    return
end

metrics = unique(FreqSummaryTable.Metric,'stable');
items = unique(FreqSummaryTable.SignalOrPair,'stable');

statRows = {};

for mm = 1:numel(metrics)
    metricName = metrics{mm};

    for ii = 1:numel(items)
        itemName = items{ii};

        hasItemMetric = any(strcmp(FreqSummaryTable.Metric,metricName) & ...
                            strcmp(FreqSummaryTable.SignalOrPair,itemName));
        if ~hasItemMetric
            continue
        end

        for ss = 1:numel(statesForComparison)
            stateName = statesForComparison{ss};

            for cc = 1:size(freqBandComparisons,1)
                freq1 = freqBandComparisons{cc,1};
                freq2 = freqBandComparisons{cc,2};

                T1 = FreqSummaryTable( ...
                    strcmp(FreqSummaryTable.Metric,metricName) & ...
                    strcmp(FreqSummaryTable.SignalOrPair,itemName) & ...
                    strcmp(FreqSummaryTable.State,stateName) & ...
                    strcmp(FreqSummaryTable.FrequencyLabel,freq1), :);

                T2 = FreqSummaryTable( ...
                    strcmp(FreqSummaryTable.Metric,metricName) & ...
                    strcmp(FreqSummaryTable.SignalOrPair,itemName) & ...
                    strcmp(FreqSummaryTable.State,stateName) & ...
                    strcmp(FreqSummaryTable.FrequencyLabel,freq2), :);

                if isempty(T1) || isempty(T2)
                    continue
                end

                [x1raw, x2raw, x1stats, x2stats, commonAnimals] = pairAnimalValues(T1,T2);

                n = numel(x1stats);

                [p_ttest, p_signrank, h_ttest, meanDiffStats, semDiffStats, cohenDz] = ...
                    pairedStatsCore(x1stats, x2stats, minAnimalsForStats, runSignrank);

                dRaw = x1raw - x2raw;
                mean1Raw = mean(x1raw,'omitnan');
                mean2Raw = mean(x2raw,'omitnan');
                meanDiffRaw = mean(dRaw,'omitnan');

                if isfinite(mean2Raw) && mean2Raw ~= 0
                    percentChangeRaw = 100 * (mean1Raw - mean2Raw) ./ mean2Raw;
                else
                    percentChangeRaw = nan;
                end

                statRows(end+1,:) = { ...
                    metricName, itemName, stateName, ...
                    freq1, freq2, n, ...
                    mean1Raw, semVector(x1raw), ...
                    mean2Raw, semVector(x2raw), ...
                    meanDiffRaw, semVector(dRaw), ...
                    percentChangeRaw, ...
                    meanDiffStats, semDiffStats, cohenDz, ...
                    p_ttest, p_signrank, h_ttest, ...
                    strjoin(commonAnimals,',')}; %#ok<AGROW>
            end
        end
    end
end

if isempty(statRows)
    FreqBandStatsTable = table();
    return
end

FreqBandStatsTable = cell2table(statRows, ...
    'VariableNames', { ...
    'Metric','SignalOrPair','State', ...
    'Frequency1','Frequency2','N', ...
    'Mean1_Raw','SEM1_Raw', ...
    'Mean2_Raw','SEM2_Raw', ...
    'MeanDiff_Raw','SEMDiff_Raw', ...
    'PercentChange_Raw', ...
    'MeanDiff_ForStats','SEMDiff_ForStats','CohenDz_ForStats', ...
    'p_ttest','p_signrank','h_ttest', ...
    'AnimalIDs'});
end

function FreqBandStatsTable = addFDRColumns_FrequencyBandComparisons(FreqBandStatsTable)

FreqBandStatsTable.p_ttest_FDR = nan(height(FreqBandStatsTable),1);
FreqBandStatsTable.p_signrank_FDR = nan(height(FreqBandStatsTable),1);

if isempty(FreqBandStatsTable)
    return
end

% FDR separately within Metric + SignalOrPair + State.
metrics = unique(FreqBandStatsTable.Metric,'stable');

for mm = 1:numel(metrics)
    metricName = metrics{mm};

    idxMetric = strcmp(FreqBandStatsTable.Metric,metricName);
    items = unique(FreqBandStatsTable.SignalOrPair(idxMetric),'stable');

    for ii = 1:numel(items)
        itemName = items{ii};

        idxItem = strcmp(FreqBandStatsTable.Metric,metricName) & ...
                  strcmp(FreqBandStatsTable.SignalOrPair,itemName);

        states = unique(FreqBandStatsTable.State(idxItem),'stable');

        for ss = 1:numel(states)
            stateName = states{ss};

            idxFamily = strcmp(FreqBandStatsTable.Metric,metricName) & ...
                        strcmp(FreqBandStatsTable.SignalOrPair,itemName) & ...
                        strcmp(FreqBandStatsTable.State,stateName);

            p1 = FreqBandStatsTable.p_ttest(idxFamily);
            FreqBandStatsTable.p_ttest_FDR(idxFamily) = fdr_bh_vector(p1);

            p2 = FreqBandStatsTable.p_signrank(idxFamily);
            FreqBandStatsTable.p_signrank_FDR(idxFamily) = fdr_bh_vector(p2);
        end
    end
end

end

%% =========================================================================
% SHARED STATS HELPERS
% =========================================================================

function [x1raw, x2raw, x1stats, x2stats, commonAnimals] = pairAnimalValues(T1,T2)

animals1 = T1.AnimalID;
animals2 = T2.AnimalID;
commonAnimals = intersect(animals1, animals2, 'stable');

x1raw = nan(numel(commonAnimals),1);
x2raw = nan(numel(commonAnimals),1);
x1stats = nan(numel(commonAnimals),1);
x2stats = nan(numel(commonAnimals),1);

for aa = 1:numel(commonAnimals)
    animalID = commonAnimals{aa};

    idx1 = find(strcmp(T1.AnimalID,animalID),1,'first');
    idx2 = find(strcmp(T2.AnimalID,animalID),1,'first');

    x1raw(aa) = T1.ValueRaw(idx1);
    x2raw(aa) = T2.ValueRaw(idx2);

    x1stats(aa) = T1.ValueForStats(idx1);
    x2stats(aa) = T2.ValueForStats(idx2);
end

valid = isfinite(x1stats) & isfinite(x2stats);

x1raw = x1raw(valid);
x2raw = x2raw(valid);
x1stats = x1stats(valid);
x2stats = x2stats(valid);
commonAnimals = commonAnimals(valid);

end

function [p_ttest, p_signrank, h_ttest, meanDiffStats, semDiffStats, cohenDz] = pairedStatsCore(x1stats, x2stats, minAnimalsForStats, runSignrank)

p_ttest = nan;
p_signrank = nan;
h_ttest = nan;
meanDiffStats = nan;
semDiffStats = nan;
cohenDz = nan;

n = numel(x1stats);

if n < minAnimalsForStats
    return
end

try
    [h_ttest,p_ttest] = ttest(x1stats, x2stats);
catch
    h_ttest = nan;
    p_ttest = nan;
end

if logical(runSignrank)
    try
        p_signrank = signrank(x1stats, x2stats);
    catch
        p_signrank = nan;
    end
end

dStats = x1stats - x2stats;
meanDiffStats = mean(dStats,'omitnan');
semDiffStats = semVector(dStats);

sdDiff = std(dStats,0,'omitnan');
if isfinite(sdDiff) && sdDiff > 0
    cohenDz = meanDiffStats ./ sdDiff;
end

end

function q = fdr_bh_vector(p)
% Benjamini-Hochberg FDR adjusted p-values.

q = nan(size(p));
valid = isfinite(p);

pv = p(valid);
m = numel(pv);

if m == 0
    return
end

[ps, sortIdx] = sort(pv(:), 'ascend');

qs = ps .* m ./ (1:m)';
qs = flipud(cummin(flipud(qs)));
qs(qs > 1) = 1;

qValid = nan(size(pv(:)));
qValid(sortIdx) = qs;

q(valid) = qValid;
end

%% =========================================================================
% STATE-COMPARISON PLOTS
% =========================================================================

function figH = makeStateSummaryFigure( ...
    FreqSummaryTable, StateStatsTable, metricName, itemList, stateList, freqLabels, ...
    stateColor, opt, figLabel)

if isempty(FreqSummaryTable)
    figH = gobjects(0);
    return
end

nItems = numel(itemList);
nCols = 2;
nRows = ceil(nItems/nCols);

figH = figure('Name',['TargetFrequency_StateComparison_' figLabel], ...
    'NumberTitle','off','Color','w');

tlo = tiledlayout(figH,nRows,nCols, ...
    'Padding','compact','TileSpacing','compact');

for ii = 1:nItems
    itemName = itemList{ii};

    ax = nexttile(tlo,ii);
    hold(ax,'on');

    plotOneStateItem(ax, FreqSummaryTable, StateStatsTable, metricName, itemName, ...
        stateList, freqLabels, stateColor, opt);

    if strcmpi(metricName,'PSD')
        titleText = [getSignalLabel(itemName,opt.useCaMKIIaNames) ' PSD'];
        ylabelText = 'PSD';
        set(ax,'YScale','log');
        setPSDLogLimits(ax, FreqSummaryTable, metricName, itemName);
    else
        titleText = getPairTitle(itemName,opt.useCaMKIIaNames);
        ylabelText = 'Coherence';
        ylim(ax,[0 1.15]);
    end

    title(ax,titleText,'Interpreter','none', ...
        'FontName',opt.fontName,'FontSize',opt.fontSize);

    ylabel(ax,ylabelText, ...
        'FontName',opt.fontName,'FontSize',opt.fontSize);

    set(ax,'FontName',opt.fontName,'FontSize',opt.fontSize, ...
        'LineWidth',1.2,'Box','off','TickDir','out');

    axis(ax,'square');
end

for jj = nItems+1:(nRows*nCols)
    ax = nexttile(tlo,jj);
    axis(ax,'off');
end

end

function plotOneStateItem(ax, T, StateStatsTable, metricName, itemName, stateList, freqLabels, stateColor, opt)

T = T(strcmp(T.Metric,metricName) & strcmp(T.SignalOrPair,itemName), :);

if isempty(T)
    text(ax,0.5,0.5,'No data','HorizontalAlignment','center');
    axis(ax,'off');
    return
end

nFreq = numel(freqLabels);
nStates = numel(stateList);

groupGap = 1.2;
barWidth = 0.75;

xTickPos = nan(nFreq,1);
barX = containers.Map();

for ff = 1:nFreq
    freqLabel = freqLabels{ff};

    baseX = (ff-1) * (nStates + groupGap);
    xTickPos(ff) = baseX + (nStates+1)/2;

    for ss = 1:nStates
        stateName = stateList{ss};
        x = baseX + ss;

        key = makeBarKey(freqLabel,stateName);
        barX(key) = x;

        vals = T.ValueRaw( ...
            strcmp(T.FrequencyLabel,freqLabel) & ...
            strcmp(T.State,stateName));

        vals = vals(isfinite(vals));

        if isempty(vals)
            continue
        end

        m = mean(vals,'omitnan');
        se = semVector(vals);

        if isfield(stateColor,stateName)
            col = stateColor.(stateName);
        else
            col = [0.5 0.5 0.5];
        end

        if logical(opt.showMeanBars)
            bar(ax,x,m,barWidth, ...
                'FaceColor',col, ...
                'EdgeColor','none', ...
                'FaceAlpha',0.75);
        end

        if logical(opt.showSEM) && isfinite(se)
            errorbar(ax,x,m,se, ...
                'k', ...
                'LineStyle','none', ...
                'LineWidth',1.2, ...
                'CapSize',8);
        end

        if logical(opt.showIndividualDots)
            rng(ff*100 + ss);
            jitter = (rand(size(vals)) - 0.5) * 0.35;

            scatter(ax, x + jitter, vals, opt.dotSize, ...
                'MarkerFaceColor',col, ...
                'MarkerEdgeColor','k', ...
                'MarkerFaceAlpha',0.85, ...
                'LineWidth',0.75);
        end
    end
end

set(ax,'XTick',xTickPos, ...
    'XTickLabel',freqLabels, ...
    'TickLabelInterpreter','none');

xlabel(ax,'Frequency band', ...
    'FontName',opt.fontName,'FontSize',opt.fontSize);

if logical(opt.showStatsStars)
    addStateStatsStarsToAxis(ax, StateStatsTable, metricName, itemName, freqLabels, barX, opt);
end

addStateLegend(ax,T,stateList,stateColor,opt);

end

function addStateStatsStarsToAxis(ax, StateStatsTable, metricName, itemName, freqLabels, barX, opt)

if isempty(StateStatsTable) || height(StateStatsTable) == 0
    return
end

pCol = opt.stateStarPColumn;

if ~ismember(pCol, StateStatsTable.Properties.VariableNames)
    if ismember('p_ttest_FDR', StateStatsTable.Properties.VariableNames)
        pCol = 'p_ttest_FDR';
    else
        pCol = 'p_ttest';
    end
end

for ff = 1:numel(freqLabels)
    freqLabel = freqLabels{ff};

    S = StateStatsTable( ...
        strcmp(StateStatsTable.Metric,metricName) & ...
        strcmp(StateStatsTable.SignalOrPair,itemName) & ...
        strcmp(StateStatsTable.FrequencyLabel,freqLabel), :);

    if isempty(S)
        continue
    end

    validRows = false(height(S),1);
    for rr = 1:height(S)
        key1 = makeBarKey(freqLabel,S.State1{rr});
        key2 = makeBarKey(freqLabel,S.State2{rr});
        validRows(rr) = isKey(barX,key1) && isKey(barX,key2);
    end

    S = S(validRows,:);

    if isempty(S)
        continue
    end

    nRows = height(S);

    for rr = 1:nRows
        key1 = makeBarKey(freqLabel,S.State1{rr});
        key2 = makeBarKey(freqLabel,S.State2{rr});

        x1 = barX(key1);
        x2 = barX(key2);

        pval = S.(pCol)(rr);
        starText = pToStars(pval);

        if logical(opt.hideNS) && strcmp(starText,'n.s.')
            continue
        end

        [yBase, yText, bracketHeight] = getBracketY(ax,nRows,rr);
        drawComparisonBracket(ax,x1,x2,yBase,bracketHeight,starText,yText,opt);
    end
end

end

%% =========================================================================
% FREQUENCY-BAND-COMPARISON PLOTS
% =========================================================================

function figH = makeFrequencyBandComparisonFigure( ...
    FreqSummaryTable, FreqBandStatsTable, metricName, itemList, stateList, freqLabels, ...
    freqColor, opt, figLabel)

if isempty(FreqSummaryTable)
    figH = gobjects(0);
    return
end

nItems = numel(itemList);
nCols = 2;
nRows = ceil(nItems/nCols);

figH = figure('Name',['TargetFrequency_WithinStateFreqComparison_' figLabel], ...
    'NumberTitle','off','Color','w');

tlo = tiledlayout(figH,nRows,nCols, ...
    'Padding','compact','TileSpacing','compact');

for ii = 1:nItems
    itemName = itemList{ii};

    ax = nexttile(tlo,ii);
    hold(ax,'on');

    plotOneFrequencyBandItem(ax, FreqSummaryTable, FreqBandStatsTable, metricName, itemName, ...
        stateList, freqLabels, freqColor, opt);

    if strcmpi(metricName,'PSD')
        titleText = [getSignalLabel(itemName,opt.useCaMKIIaNames) ' PSD'];
        ylabelText = 'PSD';
        set(ax,'YScale','log');
        setPSDLogLimits(ax, FreqSummaryTable, metricName, itemName);
    else
        titleText = getPairTitle(itemName,opt.useCaMKIIaNames);
        ylabelText = 'Coherence';
        ylim(ax,[0 1.15]);
    end

    title(ax,titleText,'Interpreter','none', ...
        'FontName',opt.fontName,'FontSize',opt.fontSize);

    ylabel(ax,ylabelText, ...
        'FontName',opt.fontName,'FontSize',opt.fontSize);

    set(ax,'FontName',opt.fontName,'FontSize',opt.fontSize, ...
        'LineWidth',1.2,'Box','off','TickDir','out');

    axis(ax,'square');
end

for jj = nItems+1:(nRows*nCols)
    ax = nexttile(tlo,jj);
    axis(ax,'off');
end

end

function plotOneFrequencyBandItem(ax, T, FreqBandStatsTable, metricName, itemName, stateList, freqLabels, freqColor, opt)

T = T(strcmp(T.Metric,metricName) & strcmp(T.SignalOrPair,itemName), :);

if isempty(T)
    text(ax,0.5,0.5,'No data','HorizontalAlignment','center');
    axis(ax,'off');
    return
end

nStates = numel(stateList);
nFreq = numel(freqLabels);

groupGap = 1.2;
barWidth = 0.75;

xTickPos = nan(nStates,1);
barX = containers.Map();

for ss = 1:nStates
    stateName = stateList{ss};

    baseX = (ss-1) * (nFreq + groupGap);
    xTickPos(ss) = baseX + (nFreq+1)/2;

    for ff = 1:nFreq
        freqLabel = freqLabels{ff};
        x = baseX + ff;

        key = makeStateFreqKey(stateName,freqLabel);
        barX(key) = x;

        vals = T.ValueRaw( ...
            strcmp(T.State,stateName) & ...
            strcmp(T.FrequencyLabel,freqLabel));

        vals = vals(isfinite(vals));

        if isempty(vals)
            continue
        end

        m = mean(vals,'omitnan');
        se = semVector(vals);

        col = freqColor(ff,:);

        if logical(opt.showMeanBars)
            bar(ax,x,m,barWidth, ...
                'FaceColor',col, ...
                'EdgeColor','none', ...
                'FaceAlpha',0.75);
        end

        if logical(opt.showSEM) && isfinite(se)
            errorbar(ax,x,m,se, ...
                'k', ...
                'LineStyle','none', ...
                'LineWidth',1.2, ...
                'CapSize',8);
        end

        if logical(opt.showIndividualDots)
            rng(ss*100 + ff);
            jitter = (rand(size(vals)) - 0.5) * 0.35;

            scatter(ax, x + jitter, vals, opt.dotSize, ...
                'MarkerFaceColor',col, ...
                'MarkerEdgeColor','k', ...
                'MarkerFaceAlpha',0.85, ...
                'LineWidth',0.75);
        end
    end
end

set(ax,'XTick',xTickPos, ...
    'XTickLabel',stateList, ...
    'TickLabelInterpreter','none');

xlabel(ax,'State', ...
    'FontName',opt.fontName,'FontSize',opt.fontSize);

if logical(opt.showStatsStars)
    addFreqBandStatsStarsToAxis(ax, FreqBandStatsTable, metricName, itemName, stateList, barX, opt);
end

addFrequencyLegend(ax,freqLabels,freqColor,opt);

end

function addFreqBandStatsStarsToAxis(ax, FreqBandStatsTable, metricName, itemName, stateList, barX, opt)

if isempty(FreqBandStatsTable) || height(FreqBandStatsTable) == 0
    return
end

pCol = opt.freqStarPColumn;

if ~ismember(pCol, FreqBandStatsTable.Properties.VariableNames)
    if ismember('p_ttest_FDR', FreqBandStatsTable.Properties.VariableNames)
        pCol = 'p_ttest_FDR';
    else
        pCol = 'p_ttest';
    end
end

for ss = 1:numel(stateList)
    stateName = stateList{ss};

    S = FreqBandStatsTable( ...
        strcmp(FreqBandStatsTable.Metric,metricName) & ...
        strcmp(FreqBandStatsTable.SignalOrPair,itemName) & ...
        strcmp(FreqBandStatsTable.State,stateName), :);

    if isempty(S)
        continue
    end

    validRows = false(height(S),1);
    for rr = 1:height(S)
        key1 = makeStateFreqKey(stateName,S.Frequency1{rr});
        key2 = makeStateFreqKey(stateName,S.Frequency2{rr});
        validRows(rr) = isKey(barX,key1) && isKey(barX,key2);
    end

    S = S(validRows,:);

    if isempty(S)
        continue
    end

    nRows = height(S);

    for rr = 1:nRows
        key1 = makeStateFreqKey(stateName,S.Frequency1{rr});
        key2 = makeStateFreqKey(stateName,S.Frequency2{rr});

        x1 = barX(key1);
        x2 = barX(key2);

        pval = S.(pCol)(rr);
        starText = pToStars(pval);

        if logical(opt.hideNS) && strcmp(starText,'n.s.')
            continue
        end

        [yBase, yText, bracketHeight] = getBracketY(ax,nRows,rr);
        drawComparisonBracket(ax,x1,x2,yBase,bracketHeight,starText,yText,opt);
    end
end

end

%% =========================================================================
% PLOT HELPERS
% =========================================================================

function [yBase, yText, bracketHeight] = getBracketY(ax,nRows,rr)

isLogY = strcmpi(ax.YScale,'log');

if isLogY
    yl = ylim(ax);
    if yl(1) <= 0
        yl(1) = min(ylim(ax));
    end

    yBase = yl(2) / (1.28^(nRows - rr + 1));
    yText = yBase * 1.07;
    bracketHeight = yBase * 0.04;
else
    yl = ylim(ax);
    yRange = yl(2) - yl(1);

    yBase = yl(2) - yRange * (0.10 + 0.08*(rr-1));
    yText = yBase + yRange * 0.025;
    bracketHeight = yRange * 0.015;
end

end

function drawComparisonBracket(ax,x1,x2,y,bracketHeight,starText,yText,opt)

if x1 > x2
    tmp = x1;
    x1 = x2;
    x2 = tmp;
end

plot(ax,[x1 x1 x2 x2], ...
    [y y+bracketHeight y+bracketHeight y], ...
    '-k', ...
    'LineWidth',1.1, ...
    'HandleVisibility','off');

text(ax,mean([x1 x2]),yText,starText, ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', ...
    'FontName',opt.fontName, ...
    'FontSize',opt.fontSize, ...
    'FontWeight','bold', ...
    'Color','k', ...
    'HandleVisibility','off');

end

function s = pToStars(p)

if ~isfinite(p)
    s = 'n.s.';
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

function addStateLegend(ax,T,stateList,stateColor,opt)

legendHandles = gobjects(0);
legendText = {};

for ss = 1:numel(stateList)
    stateName = stateList{ss};

    hasState = any(strcmp(T.State,stateName));
    if ~hasState
        continue
    end

    if isfield(stateColor,stateName)
        col = stateColor.(stateName);
    else
        col = [0.5 0.5 0.5];
    end

    h = scatter(ax,nan,nan,opt.dotSize, ...
        'MarkerFaceColor',col, ...
        'MarkerEdgeColor','k');

    legendHandles(end+1) = h; %#ok<AGROW>
    legendText{end+1} = stateName; %#ok<AGROW>
end

if ~isempty(legendHandles)
    legend(ax,legendHandles,legendText, ...
        'Location','best','Box','off', ...
        'FontName',opt.fontName,'FontSize',opt.fontSize-1);
end

end

function addFrequencyLegend(ax,freqLabels,freqColor,opt)

legendHandles = gobjects(0);
legendText = {};

for ff = 1:numel(freqLabels)
    h = scatter(ax,nan,nan,opt.dotSize, ...
        'MarkerFaceColor',freqColor(ff,:), ...
        'MarkerEdgeColor','k');

    legendHandles(end+1) = h; %#ok<AGROW>
    legendText{end+1} = freqLabels{ff}; %#ok<AGROW>
end

if ~isempty(legendHandles)
    legend(ax,legendHandles,legendText, ...
        'Location','best','Box','off', ...
        'FontName',opt.fontName,'FontSize',opt.fontSize-1);
end

end

function setPSDLogLimits(ax, FreqSummaryTable, metricName, itemName)

vals = FreqSummaryTable.ValueRaw( ...
    strcmp(FreqSummaryTable.Metric,metricName) & ...
    strcmp(FreqSummaryTable.SignalOrPair,itemName));

vals = vals(isfinite(vals) & vals > 0);

if isempty(vals)
    return
end

yMin = min(vals);
yMax = max(vals);

if yMin == yMax
    yMin = yMin / 2;
    yMax = yMax * 2;
else
    yMin = yMin / 1.8;
    yMax = yMax * 5;
end

ylim(ax,[yMin yMax]);

end

function key = makeBarKey(freqLabel,stateName)

key = [char(freqLabel) '___' char(stateName)];

end

function key = makeStateFreqKey(stateName,freqLabel)

key = [char(stateName) '___' char(freqLabel)];

end

%% =========================================================================
% DATA EXTRACTION HELPERS
% =========================================================================

function [f, y] = getAnimalPSD(SpectralResults, animalID, pairKey, whichPSD, stateName)

f = [];
y = [];

if ~isfield(SpectralResults,animalID)
    return
end

if ~isfield(SpectralResults.(animalID),'pairs')
    return
end

if ~isfield(SpectralResults.(animalID).pairs,pairKey)
    return
end

P = SpectralResults.(animalID).pairs.(pairKey);

if ~isfield(P,'states') || ~isfield(P.states,stateName)
    return
end

S = P.states.(stateName);

if ~isfield(S,'f') || isempty(S.f)
    return
end

f = S.f(:);

switch lower(whichPSD)
    case 's1'
        if isfield(S,'S1_mean') && ~isempty(S.S1_mean)
            y = S.S1_mean(:);
        end

    case 's2'
        if isfield(S,'S2_mean') && ~isempty(S.S2_mean)
            y = S.S2_mean(:);
        end

    otherwise
        error('whichPSD must be S1 or S2.');
end

if isempty(y) || numel(y) ~= numel(f)
    f = [];
    y = [];
end

end

function [f, c] = getAnimalCoherence(SpectralResults, animalID, pairKey, stateName)

f = [];
c = [];

if ~isfield(SpectralResults,animalID)
    return
end

if ~isfield(SpectralResults.(animalID),'pairs')
    return
end

if ~isfield(SpectralResults.(animalID).pairs,pairKey)
    return
end

P = SpectralResults.(animalID).pairs.(pairKey);

if ~isfield(P,'states') || ~isfield(P.states,stateName)
    return
end

S = P.states.(stateName);

if ~isfield(S,'f') || isempty(S.f)
    return
end

if ~isfield(S,'C_mean') || isempty(S.C_mean)
    return
end

f = S.f(:);
c = S.C_mean(:);

if numel(c) ~= numel(f)
    f = [];
    c = [];
end

end

function val = extractFrequencyValue(f, y, fLow, fHigh, modeName)

val = nan;

if isempty(f) || isempty(y)
    return
end

f = f(:);
y = y(:);

valid = isfinite(f) & isfinite(y);
f = f(valid);
y = y(valid);

if isempty(f)
    return
end

switch lower(modeName)
    case 'bandmean'
        use = f >= fLow & f <= fHigh;
        if any(use)
            val = mean(y(use),'omitnan');
        else
            % Fallback to nearest bin to the band center
            fCenter = mean([fLow fHigh]);
            [~,idx] = min(abs(f - fCenter));
            val = y(idx);
        end

    case 'nearest'
        fCenter = mean([fLow fHigh]);
        [~,idx] = min(abs(f - fCenter));
        val = y(idx);

    otherwise
        error('Unknown extraction mode: %s. Use bandmean or nearest.', modeName);
end

end

%% =========================================================================
% DEFINITIONS
% =========================================================================

function defs = getSignalPSDDefs()
defs = struct();

% PSD definitions:
% S1 = first signal in pair.
% S2 = second signal in pair.
%
% Only CBV_NE is included for CBV PSD.
% CBV_ACh is intentionally excluded.

defs.NE.pairKey   = 'NE_CBV_vs_NE_GFP';
defs.NE.whichPSD  = 'S2';

defs.ACh.pairKey  = 'ACh_CBV_vs_ACh_GFP';
defs.ACh.whichPSD = 'S2';

defs.Pupil.pairKey  = 'NE_GFP_vs_Pupil';
defs.Pupil.whichPSD = 'S2';

defs.CBV_NE.pairKey  = 'NE_CBV_vs_NE_GFP';
defs.CBV_NE.whichPSD = 'S1';

end

function pairMap = getPairMap()
pairMap = struct();

pairMap.NE_CBV_vs_NE_GFP.display = 'NE vs CBV';
pairMap.NE_CBV_vs_NE_GFP.sig1Label = 'CBV';
pairMap.NE_CBV_vs_NE_GFP.sig2Label = 'NE';

pairMap.ACh_CBV_vs_ACh_GFP.display = 'ACh vs CBV';
pairMap.ACh_CBV_vs_ACh_GFP.sig1Label = 'CBV';
pairMap.ACh_CBV_vs_ACh_GFP.sig2Label = 'ACh';

pairMap.NE_CBV_vs_Pupil.display = 'Pupil vs CBV';
pairMap.NE_CBV_vs_Pupil.sig1Label = 'CBV';
pairMap.NE_CBV_vs_Pupil.sig2Label = 'Pupil';

pairMap.NE_GFP_vs_Pupil.display = 'NE vs Pupil';
pairMap.NE_GFP_vs_Pupil.sig1Label = 'NE';
pairMap.NE_GFP_vs_Pupil.sig2Label = 'Pupil';

pairMap.ACh_GFP_vs_Pupil.display = 'ACh vs Pupil';
pairMap.ACh_GFP_vs_Pupil.sig1Label = 'ACh';
pairMap.ACh_GFP_vs_Pupil.sig2Label = 'Pupil';
end

function comparisons = makeDefaultFreqBandComparisons(freqLabels)

nFreq = numel(freqLabels);
pairs = nchoosek(1:nFreq,2);

comparisons = cell(size(pairs,1),2);

for ii = 1:size(pairs,1)
    comparisons{ii,1} = freqLabels{pairs(ii,1)};
    comparisons{ii,2} = freqLabels{pairs(ii,2)};
end

end

function lbl = getSignalLabel(sigName, useCaMKIIaNames)

if ~useCaMKIIaNames
    switch sigName
        case 'NE'
            lbl = 'NE';
        case 'ACh'
            lbl = 'ACh';
        case 'Pupil'
            lbl = 'Pupil';
        case 'CBV_NE'
            lbl = 'CBV';
        otherwise
            lbl = sigName;
    end
else
    switch sigName
        case 'NE'
            lbl = 'CaMKIIa RH';
        case 'ACh'
            lbl = 'CaMKIIa LH';
        case 'Pupil'
            lbl = 'Pupil';
        case 'CBV_NE'
            lbl = 'CBV';
        otherwise
            lbl = sigName;
    end
end

end

function titleText = getPairTitle(pairKey, useCaMKIIaNames)

pairMap = getPairMap();

if ~isfield(pairMap,pairKey)
    titleText = pairKey;
    return
end

sig1 = pairMap.(pairKey).sig1Label;
sig2 = pairMap.(pairKey).sig2Label;

sig1 = mapPairLabel(sig1,useCaMKIIaNames);
sig2 = mapPairLabel(sig2,useCaMKIIaNames);

titleText = [sig2 ' vs ' sig1];

end

function lbl = mapPairLabel(sig, useCaMKIIaNames)

if ~useCaMKIIaNames
    lbl = sig;
    return
end

switch sig
    case 'NE'
        lbl = 'CaMKIIa RH';
    case 'ACh'
        lbl = 'CaMKIIa LH';
    case 'CBV'
        lbl = 'CBV';
    case 'Pupil'
        lbl = 'Pupil';
    otherwise
        lbl = sig;
end

end

function c = getStateColors(includeRest)
c.Alert  = [30 240 30]/255;
c.NREM   = [0 174 239]/255;
c.REM    = [190 30 45]/255;
c.Asleep = [0.05 0.20 0.55];
c.All    = [0.45 0.45 0.45];
c.Stim   = [0.85 0.55 0.10];

if includeRest
    c.Rest = [0.10 0.10 0.10];
end
end

function c = getFrequencyColors(nFreq)

base = [
    0.20 0.20 0.20
    0.00 0.45 0.74
    0.85 0.33 0.10
    0.47 0.67 0.19
    0.49 0.18 0.56
    ];

if nFreq <= size(base,1)
    c = base(1:nFreq,:);
else
    c = lines(nFreq);
end

end

%% =========================================================================
% GENERAL HELPERS
% =========================================================================

function se = semVector(x)

x = x(isfinite(x));

if numel(x) > 1
    se = std(x,0,'omitnan') ./ sqrt(numel(x));
else
    se = nan;
end

end

function saveFigureSet(figH, saveDir, stub)

if isempty(figH) || ~ishandle(figH)
    return
end

set(figH,'PaperPositionMode','auto');

curPos = get(figH,'Position');
if curPos(3) > curPos(4)
    set(figH,'PaperOrientation','landscape');
else
    set(figH,'PaperOrientation','portrait');
end

drawnow;

print(figH, fullfile(saveDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
print(figH, fullfile(saveDir,[stub '.png']), '-dpng', '-r600');
savefig(figH, fullfile(saveDir,[stub '.fig']));

end