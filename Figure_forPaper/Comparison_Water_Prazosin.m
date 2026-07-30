%% Compare_Water_Prazosin_Sleep_StimWhisk.m
% -------------------------------------------------------------------------
% Run this from the parent pharmacology folder:
%
%   K:\...\pharmacology
%
% Expected folder structure:
%
%   pharmacology\
%       Water\
%           Stim_results_sleep_SingleBaseline.mat
%           Whisk_results_sleep_SingleBaseline.mat
%
%       Prazosin\
%           Stim_results_sleep_SingleBaseline.mat
%           Whisk_results_sleep_SingleBaseline.mat
%
% This compares SAME animals across Water and Prazosin.
%
% It works on the SLEEP VERSION of the data.
%
% It runs:
%   STIM  : Ipsi, Contra, Auditory
%   WHISK : 0.5-2 s, 2-5 s, >5 s
%
% For each sleep category, it makes Water vs Prazosin plots and runs paired
% animal-level t-tests for peak and trough values.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ===================== USER SETTINGS =====================

rootFolder = pwd;

conditionNames = {'Water','Prazosin'};

% EDIT THIS LIST
animalIDs = {'NEACh077','NEACh079','NEACh078','NEACh081','NEACh084'}; %'NEACh083',
% Event types to run
eventTypes = {'stim','whisk'};
% eventTypes = {'stim'};
% eventTypes = {'whisk'};

% Sleep categories to compare
% You can use:
%   {'All','Awake','NREM','REM'}
% or the more specific categories:
%   {'All','Awake','NREM_nW','NREM_W','REM_nW','REM_W'}
sleepCatsToRun = {'Awake'};

cfg = struct();

cfg.Fs = 30;

% Original event time vector in your plotting function used:
%   t = (0:N-1)/30 - 15
cfg.preTimeSec = 15;

cfg.plotXLim = [-5 15];

% Peak/trough window in seconds
cfg.metricWindowSec = [0 10];

% Filtering
cfg.useMedianFilter = true;
cfg.medFiltWin = 15;

cfg.useLPF = true;
cfg.lpCutoffHz = 1;
cfg.lpOrder = 3;

% Plot individual animal mean traces behind the population mean
cfg.plotAnimalTraces = true;

% Error band:
%   'sem'  = mean +/- SEM
%   'ci95' = mean +/- 95% CI
cfg.errorMode = 'ci95';

% Save outputs
cfg.saveOutput = true;
cfg.outDir = fullfile(rootFolder, 'Sleep_DrugComparison_Water_vs_Prazosin');

if cfg.saveOutput && exist(cfg.outDir, 'dir') ~= 7
    mkdir(cfg.outDir);
end

% Colors
cfg.col.Water    = [0.00 0.45 0.74];
cfg.col.Prazosin = [0.85 0.33 0.10];
cfg.col.EventPatch = [0.85 0.85 0.85];

% Internal signal names
cfg.signalFields = {'CBV_ACh','CBV_NE','ACh','NE'};
cfg.signalLabels = {'CBV LH','CBV RH','CaMKIIa LH','CaMKIIa RH'};

%% ===================== RUN =====================

AllStats = table();

for ee = 1:numel(eventTypes)

    eventType = lower(eventTypes{ee});

    fprintf('\n============================================================\n');
    fprintf('Running event type: %s\n', upper(eventType));
    fprintf('============================================================\n');

    [Rwater, waterPath] = loadSleepEventResults(rootFolder, conditionNames{1}, eventType);
    [Rpraz,  prazPath]  = loadSleepEventResults(rootFolder, conditionNames{2}, eventType);

    if isempty(fieldnames(Rwater)) || isempty(fieldnames(Rpraz))
        warning('Skipping %s because Water or Prazosin sleep data could not be loaded.', eventType);
        continue
    end

    fprintf('Loaded Water:    %s\n', waterPath);
    fprintf('Loaded Prazosin: %s\n', prazPath);

    pairedAnimals = getPairedAnimals(animalIDs, Rwater, Rpraz);

    if isempty(pairedAnimals)
        warning('No paired animals found in both Water and Prazosin for %s.', eventType);
        continue
    end

    fprintf('Paired animals used:\n');
    disp(pairedAnimals(:));

    panels = getPanelsForEvent(eventType, Rwater, Rpraz, pairedAnimals);

    for ss = 1:numel(sleepCatsToRun)

        sleepCat = sleepCatsToRun{ss};

        fprintf('\n------------------------------------------------------------\n');
        fprintf('Sleep category: %s\n', sleepCat);
        fprintf('------------------------------------------------------------\n');

        for pp = 1:numel(panels)

            panelInfo = panels(pp);

            fprintf('Processing %s | %s | %s\n', upper(eventType), sleepCat, panelInfo.title);

            Data = buildPanelComparisonDataSleep(Rwater, Rpraz, pairedAnimals, eventType, panelInfo, sleepCat, cfg);

            if ~hasAnyPanelData(Data, conditionNames, cfg.signalFields)
                warning('No data for %s | %s | %s. Skipping.', eventType, sleepCat, panelInfo.title);
                continue
            end

            figH = plotPanelComparisonSleep(Data, conditionNames, eventType, panelInfo, sleepCat, cfg);

            Tstats = runPeakTroughStatsSleep(Data, conditionNames, eventType, panelInfo, sleepCat, cfg);
            AllStats = [AllStats; Tstats]; %#ok<AGROW>

            if cfg.saveOutput
                figBase = matlab.lang.makeValidName(sprintf('%s_%s_%s_Water_vs_Prazosin', ...
                    eventType, sleepCat, panelInfo.name));

                savefig(figH, fullfile(cfg.outDir, [figBase '.fig']));

                try
                    exportgraphics(figH, fullfile(cfg.outDir, [figBase '.png']), 'Resolution', 300);
                    exportgraphics(figH, fullfile(cfg.outDir, [figBase '.pdf']), 'ContentType', 'vector');
                catch
                    print(figH, fullfile(cfg.outDir, [figBase '.png']), '-dpng', '-r300');
                    print(figH, fullfile(cfg.outDir, [figBase '.pdf']), '-dpdf', '-bestfit');
                end
            end
        end
    end
end

%% ===================== SAVE STATS =====================

if isempty(AllStats)
    warning('No statistics were generated.');
else
    disp(AllStats);

    if cfg.saveOutput
        save(fullfile(cfg.outDir, 'Sleep_Water_vs_Prazosin_Stats.mat'), ...
            'AllStats', 'cfg', 'animalIDs', 'sleepCatsToRun');

        writetable(AllStats, fullfile(cfg.outDir, 'Sleep_Water_vs_Prazosin_Stats.csv'));
    end
end

fprintf('\nDone.\n');

%% =====================================================================
%                         LOAD SLEEP RESULTS
% =====================================================================

function [R, resPath] = loadSleepEventResults(rootFolder, conditionName, eventType)

R = struct();
resPath = '';

switch lower(eventType)

    case 'stim'
        resVar = 'Stim_results';
        candidates = { ...
            'Stim_results_sleep_SingleBaseline.mat', ...
            'Stim_results_sleep.mat'};

    case 'whisk'
        resVar = 'Whisk_results';
        candidates = { ...
            'Whisk_results_sleep_SingleBaseline.mat', ...
            'Whisk_results_sleep.mat'};

    otherwise
        error('eventType must be stim or whisk.');
end

condFolder = fullfile(rootFolder, conditionName);

for ii = 1:numel(candidates)
    p = fullfile(condFolder, candidates{ii});
    if exist(p, 'file') == 2
        resPath = p;
        break
    end
end

if isempty(resPath)
    warning('Could not find sleep %s result file in %s.', eventType, condFolder);
    return
end

S = load(resPath);

if isfield(S, resVar)
    R = S.(resVar);
    return
end

% fallback: first struct variable
fns = fieldnames(S);
for ii = 1:numel(fns)
    if isstruct(S.(fns{ii}))
        R = S.(fns{ii});
        warning('Expected variable %s was not found. Using %s instead.', resVar, fns{ii});
        return
    end
end

warning('No struct variable found in %s.', resPath);

end

%% =====================================================================
%                         EVENT PANELS
% =====================================================================

function panels = getPanelsForEvent(eventType, Rwater, Rpraz, pairedAnimals)

switch lower(eventType)

    case 'stim'

        panels = struct([]);

        panels(1).name = 'Ipsi';
        panels(1).title = 'Ipsilateral Stimulation';
        panels(1).eventDurationSec = 1;
        panels(1).subgroup.Water = '';
        panels(1).subgroup.Prazosin = '';

        panels(2).name = 'Contra';
        panels(2).title = 'Contralateral Stimulation';
        panels(2).eventDurationSec = 1;
        panels(2).subgroup.Water = '';
        panels(2).subgroup.Prazosin = '';

        panels(3).name = 'Auditory';
        panels(3).title = 'Auditory Control Stimulation';
        panels(3).eventDurationSec = 1;
        panels(3).subgroup.Water = '';
        panels(3).subgroup.Prazosin = '';

    case 'whisk'

        subW = listSubgroupsPresent(Rwater, pairedAnimals);
        subP = listSubgroupsPresent(Rpraz, pairedAnimals);

        sgW_0to2 = findBestSubgroup(subW, ...
            ["0p5_to_2","0.5_to_2","0p5","0_5_to_2","0to2","0_2"], ...
            ["2_to_5","5_to_Inf","gt5"]);

        sgW_2to5 = findBestSubgroup(subW, ...
            ["2_to_5","2to5","2_5"], ...
            ["0p5_to_2","5_to_Inf","gt5"]);

        sgW_gt5 = findBestSubgroup(subW, ...
            ["5_to_Inf","gt5","over5","5_to_inf"], ...
            ["0p5_to_2","2_to_5"]);

        sgP_0to2 = findBestSubgroup(subP, ...
            ["0p5_to_2","0.5_to_2","0p5","0_5_to_2","0to2","0_2"], ...
            ["2_to_5","5_to_Inf","gt5"]);

        sgP_2to5 = findBestSubgroup(subP, ...
            ["2_to_5","2to5","2_5"], ...
            ["0p5_to_2","5_to_Inf","gt5"]);

        sgP_gt5 = findBestSubgroup(subP, ...
            ["5_to_Inf","gt5","over5","5_to_inf"], ...
            ["0p5_to_2","2_to_5"]);

        panels = struct([]);

        panels(1).name = 'Whisk_0p5_to_2';
        panels(1).title = '0.5 to 2 s Whisk';
        panels(1).eventDurationSec = 2;
        panels(1).subgroup.Water = char(sgW_0to2);
        panels(1).subgroup.Prazosin = char(sgP_0to2);

        panels(2).name = 'Whisk_2_to_5';
        panels(2).title = '2 to 5 s Whisk';
        panels(2).eventDurationSec = 5;
        panels(2).subgroup.Water = char(sgW_2to5);
        panels(2).subgroup.Prazosin = char(sgP_2to5);

        panels(3).name = 'Whisk_gt5';
        panels(3).title = 'Whisking Longer Than 5 s';
        panels(3).eventDurationSec = 5;
        panels(3).subgroup.Water = char(sgW_gt5);
        panels(3).subgroup.Prazosin = char(sgP_gt5);

        fprintf('\nWhisk subgroup mapping:\n');
        fprintf('  Water    0.5-2: %s | 2-5: %s | >5: %s\n', ...
            panels(1).subgroup.Water, panels(2).subgroup.Water, panels(3).subgroup.Water);

        fprintf('  Prazosin 0.5-2: %s | 2-5: %s | >5: %s\n', ...
            panels(1).subgroup.Prazosin, panels(2).subgroup.Prazosin, panels(3).subgroup.Prazosin);

    otherwise
        error('eventType must be stim or whisk.');
end

end

%% =====================================================================
%                         BUILD DATA
% =====================================================================

function Data = buildPanelComparisonDataSleep(Rwater, Rpraz, pairedAnimals, eventType, panelInfo, sleepCat, cfg)

conditionNames = {'Water','Prazosin'};

Rstruct.Water = Rwater;
Rstruct.Prazosin = Rpraz;

Data = struct();
Data.animals = pairedAnimals;
Data.time = [];

traceCells = struct();
nEvents = struct();

for cc = 1:numel(conditionNames)

    cond = conditionNames{cc};
    R = Rstruct.(cond);

    for sigIdx = 1:numel(cfg.signalFields)
        sig = cfg.signalFields{sigIdx};
        traceCells.(cond).(sig) = cell(numel(pairedAnimals), 1);
        nEvents.(cond).(sig) = NaN(numel(pairedAnimals), 1);
    end

    for aa = 1:numel(pairedAnimals)

        animalID = pairedAnimals{aa};

        P = extractAnimalPanelDataSleep(R, animalID, eventType, panelInfo, cond, sleepCat);

        for sigIdx = 1:numel(cfg.signalFields)

            sig = cfg.signalFields{sigIdx};

            if isfield(P, sig)
                X = P.(sig);
            else
                X = [];
            end

            X = preprocessEvents(X, cfg);

            if isempty(X)
                traceCells.(cond).(sig){aa} = [];
                nEvents.(cond).(sig)(aa) = 0;
            else
                traceCells.(cond).(sig){aa} = mean(X, 1, 'omitnan');
                nEvents.(cond).(sig)(aa) = size(X, 1);
            end
        end
    end
end

maxN = 0;

for cc = 1:numel(conditionNames)
    cond = conditionNames{cc};

    for sigIdx = 1:numel(cfg.signalFields)
        sig = cfg.signalFields{sigIdx};
        maxN = max(maxN, maxCellTraceLength(traceCells.(cond).(sig)));
    end
end

if maxN > 0
    Data.time = buildTimeVec(maxN, cfg);
end

for cc = 1:numel(conditionNames)

    cond = conditionNames{cc};

    for sigIdx = 1:numel(cfg.signalFields)

        sig = cfg.signalFields{sigIdx};

        Data.(cond).(sig).animalMeanTrace = cellRowsToMatrix(traceCells.(cond).(sig), maxN);
        Data.(cond).(sig).nEvents = nEvents.(cond).(sig);
    end
end

end

function P = extractAnimalPanelDataSleep(R, animalID, eventType, panelInfo, conditionName, sleepCat)

P = emptyPanelStruct();

if ~isfield(R, animalID)
    return
end

Sanimal = R.(animalID);

switch lower(eventType)

    case 'stim'

        switch lower(panelInfo.name)

            case 'ipsi'
                % From original logic:
                % ACh-side/LH comes from LPadSol
                % NE-side/RH comes from RPadSol

                if isfield(Sanimal, 'LPadSol')
                    [CBV_ACh, ~, ~, AChraw] = pullSolSleepCategory(Sanimal.LPadSol, sleepCat);
                    P.CBV_ACh = CBV_ACh;
                    P.ACh = AChraw;
                end

                if isfield(Sanimal, 'RPadSol')
                    [~, CBV_NE, NEraw, ~] = pullSolSleepCategory(Sanimal.RPadSol, sleepCat);
                    P.CBV_NE = CBV_NE;
                    P.NE = NEraw;
                end

            case 'contra'
                % Reverse side

                if isfield(Sanimal, 'RPadSol')
                    [CBV_ACh, ~, ~, AChraw] = pullSolSleepCategory(Sanimal.RPadSol, sleepCat);
                    P.CBV_ACh = CBV_ACh;
                    P.ACh = AChraw;
                end

                if isfield(Sanimal, 'LPadSol')
                    [~, CBV_NE, NEraw, ~] = pullSolSleepCategory(Sanimal.LPadSol, sleepCat);
                    P.CBV_NE = CBV_NE;
                    P.NE = NEraw;
                end

            case 'auditory'

                if isfield(Sanimal, 'AudSol')
                    [CBV_ACh, CBV_NE, NEraw, AChraw] = pullSolSleepCategory(Sanimal.AudSol, sleepCat);
                    P.CBV_ACh = CBV_ACh;
                    P.CBV_NE = CBV_NE;
                    P.NE = NEraw;
                    P.ACh = AChraw;
                end
        end

    case 'whisk'

        subgroup = panelInfo.subgroup.(conditionName);

        if isempty(subgroup) || ~isfield(Sanimal, subgroup)
            return
        end

        node = Sanimal.(subgroup);

        P.CBV_ACh = collectSignalAcrossSleepCategories(node, sleepCat, 'CBV', 'P_ACh');
        P.CBV_NE  = collectSignalAcrossSleepCategories(node, sleepCat, 'CBV', 'P_NE');
        P.NE      = collectSignalAcrossSleepCategories(node, sleepCat, 'GFP', 'P_NE');
        P.ACh     = collectSignalAcrossSleepCategories(node, sleepCat, 'GFP', 'P_ACh');

    otherwise
        error('eventType must be stim or whisk.');
end

end

function P = emptyPanelStruct()

P = struct();
P.CBV_ACh = [];
P.CBV_NE  = [];
P.NE      = [];
P.ACh     = [];

end

%% =====================================================================
%                         SLEEP CATEGORY EXTRACTION
% =====================================================================

function [CBV_ACh, CBV_NE, NEraw, AChraw] = pullSolSleepCategory(Ssol, sleepCat)

CBV_ACh = [];
CBV_NE  = [];
NEraw   = [];
AChraw  = [];

if ~isstruct(Ssol)
    return
end

CBV_ACh = collectSignalAcrossSleepCategories(Ssol, sleepCat, 'CBV', 'P_ACh');
CBV_NE  = collectSignalAcrossSleepCategories(Ssol, sleepCat, 'CBV', 'P_NE');
NEraw   = collectSignalAcrossSleepCategories(Ssol, sleepCat, 'GFP', 'P_NE');
AChraw  = collectSignalAcrossSleepCategories(Ssol, sleepCat, 'GFP', 'P_ACh');

end

function Xout = collectSignalAcrossSleepCategories(node, sleepCat, signalType, hemiTag)

Xout = [];

catNodes = getSleepCategoryNodes(node, sleepCat);

for ii = 1:numel(catNodes)

    SS = catNodes{ii};

    switch upper(signalType)
        case 'CBV'
            X = getMatrixAnyCBV(SS, hemiTag);

        case 'GFP'
            X = getMatrixAnyGFP(SS, hemiTag);

        otherwise
            error('signalType must be CBV or GFP.');
    end

    Xout = stackRowsPad(Xout, X);
end

end

function catNodes = getSleepCategoryNodes(node, sleepCat)

catNodes = {};

if ~isstruct(node)
    return
end

sleepCat = char(string(sleepCat));

% Exact field first. This avoids double-counting if a combined NREM or REM
% field already exists.
if isfield(node, sleepCat) && isstruct(node.(sleepCat))
    catNodes{end+1} = node.(sleepCat);
    return
end

switch lower(sleepCat)

    case 'nrem'
        candidates = {'NREM_nW','NREM_W'};

    case 'rem'
        candidates = {'REM_nW','REM_W'};

    case 'all'
        candidates = {'All'};

    case 'awake'
        candidates = {'Awake'};

    otherwise
        candidates = {sleepCat};
end

for ii = 1:numel(candidates)
    c = candidates{ii};

    if isfield(node, c) && isstruct(node.(c))
        catNodes{end+1} = node.(c); %#ok<AGROW>
    end
end

end

%% =====================================================================
%                         PLOTTING
% =====================================================================

function figH = plotPanelComparisonSleep(Data, conditionNames, eventType, panelInfo, sleepCat, cfg)

figH = figure('Color', 'w', 'Position', [100 100 1000 850]);

tlo = tiledlayout(figH, 2, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

sgtitle(tlo, sprintf('%s | %s | %s | Water vs Prazosin', ...
    upper(eventType), sleepCat, panelInfo.title), ...
    'Interpreter', 'none', ...
    'FontName', 'Arial', ...
    'FontSize', 18);

for sigIdx = 1:numel(cfg.signalFields)

    sig = cfg.signalFields{sigIdx};
    sigLabel = cfg.signalLabels{sigIdx};

    ax = nexttile(tlo);
    hold(ax, 'on');

    t = Data.time;

    if isempty(t)
        axis(ax, 'off');
        title(ax, [sigLabel ' no data']);
        continue
    end

    if cfg.plotAnimalTraces
        for cc = 1:numel(conditionNames)

            cond = conditionNames{cc};
            X = Data.(cond).(sig).animalMeanTrace;
            col = cfg.col.(cond);
            lightCol = col + 0.72 * (1 - col);

            if ~isempty(X)
                plot(ax, t, X', '-', ...
                    'Color', lightCol, ...
                    'LineWidth', 0.5, ...
                    'HandleVisibility', 'off');
            end
        end
    end

    hMean = gobjects(1, numel(conditionNames));

    for cc = 1:numel(conditionNames)

        cond = conditionNames{cc};
        X = Data.(cond).(sig).animalMeanTrace;
        col = cfg.col.(cond);

        if isempty(X) || all(isnan(X(:)))
            continue
        end

        [mu, lo, hi] = meanErrorBand(X, cfg.errorMode);

        patch(ax, ...
            [t fliplr(t)], ...
            [lo fliplr(hi)], ...
            col, ...
            'FaceAlpha', 0.18, ...
            'EdgeColor', 'none', ...
            'HandleVisibility', 'off');

        hMean(cc) = plot(ax, t, mu, '-', ...
            'Color', col, ...
            'LineWidth', 2, ...
            'DisplayName', cond);
    end

    xlim(ax, cfg.plotXLim);

    xlabel(ax, 'Time (s)');
    ylabel(ax, '\DeltaF/F (%)');

    title(ax, sigLabel, 'Interpreter', 'none');

    yline(ax, 0, 'k:', 'HandleVisibility', 'off');
    xline(ax, 0, 'k-', 'HandleVisibility', 'off');

    addEventPatch(ax, 0, panelInfo.eventDurationSec, cfg.col.EventPatch);

    box(ax, 'off');
    axis(ax, 'square');

    set(ax, ...
        'FontName', 'Arial', ...
        'FontSize', 13, ...
        'LineWidth', 1, ...
        'TickDir', 'in');

    validH = hMean(isgraphics(hMean));

    if ~isempty(validH)
        L = legend(ax, validH, 'Location', 'best');
        set(L, 'Box', 'off');
    end
end

end

function addEventPatch(ax, x0, x1, colorVal)

yl = ylim(ax);

h = patch(ax, ...
    [x0 x1 x1 x0], ...
    [yl(1) yl(1) yl(2) yl(2)], ...
    colorVal, ...
    'FaceAlpha', 0.25, ...
    'EdgeColor', 'none', ...
    'HandleVisibility', 'off');

try
    uistack(h, 'bottom');
catch
end

ylim(ax, yl);

end

%% =====================================================================
%                         STATS
% =====================================================================

function T = runPeakTroughStatsSleep(Data, conditionNames, eventType, panelInfo, sleepCat, cfg)

rows = {};

t = Data.time;

if isempty(t)
    T = table();
    return
end

for sigIdx = 1:numel(cfg.signalFields)

    sig = cfg.signalFields{sigIdx};
    sigLabel = cfg.signalLabels{sigIdx};

    Xwater = Data.(conditionNames{1}).(sig).animalMeanTrace;
    Xpraz  = Data.(conditionNames{2}).(sig).animalMeanTrace;

    if isempty(Xwater) || isempty(Xpraz)
        continue
    end

    waterPeak = rowMetricInWindow(Xwater, t, cfg.metricWindowSec, 'peak');
    prazPeak  = rowMetricInWindow(Xpraz,  t, cfg.metricWindowSec, 'peak');

    waterTrough = rowMetricInWindow(Xwater, t, cfg.metricWindowSec, 'trough');
    prazTrough  = rowMetricInWindow(Xpraz,  t, cfg.metricWindowSec, 'trough');

    [pPeak, tPeak, dfPeak, nPeak] = pairedTTestSimple(waterPeak, prazPeak);
    [pTrough, tTrough, dfTrough, nTrough] = pairedTTestSimple(waterTrough, prazTrough);

    rows(end+1, :) = { ...
        char(eventType), ...
        char(sleepCat), ...
        panelInfo.title, ...
        sigLabel, ...
        nPeak, ...
        mean(waterPeak, 'omitnan'), ...
        mean(prazPeak, 'omitnan'), ...
        mean(prazPeak - waterPeak, 'omitnan'), ...
        pPeak, ...
        tPeak, ...
        dfPeak, ...
        nTrough, ...
        mean(waterTrough, 'omitnan'), ...
        mean(prazTrough, 'omitnan'), ...
        mean(prazTrough - waterTrough, 'omitnan'), ...
        pTrough, ...
        tTrough, ...
        dfTrough}; %#ok<AGROW>
end

if isempty(rows)
    T = table();
else
    T = cell2table(rows, ...
        'VariableNames', { ...
        'EventType', ...
        'SleepCat', ...
        'Panel', ...
        'Signal', ...
        'N_Peak', ...
        'Water_Peak_Mean', ...
        'Prazosin_Peak_Mean', ...
        'Peak_Diff_PrazosinMinusWater', ...
        'Peak_pValue', ...
        'Peak_tStat', ...
        'Peak_df', ...
        'N_Trough', ...
        'Water_Trough_Mean', ...
        'Prazosin_Trough_Mean', ...
        'Trough_Diff_PrazosinMinusWater', ...
        'Trough_pValue', ...
        'Trough_tStat', ...
        'Trough_df'});
end

end

function [p, tstat, df, n] = pairedTTestSimple(xWater, xPrazosin)

xWater = xWater(:);
xPrazosin = xPrazosin(:);

good = isfinite(xWater) & isfinite(xPrazosin);

xWater = xWater(good);
xPrazosin = xPrazosin(good);

n = numel(xWater);

p = NaN;
tstat = NaN;
df = NaN;

if n < 2
    return
end

try
    [~, p, ~, stats] = ttest(xPrazosin, xWater);
    tstat = stats.tstat;
    df = stats.df;
catch
    d = xPrazosin - xWater;
    d = d(isfinite(d));

    n = numel(d);

    if n < 2
        return
    end

    md = mean(d);
    sd = std(d, 0);

    if sd == 0
        return
    end

    tstat = md / (sd / sqrt(n));
    df = n - 1;

    try
        p = 2 * (1 - tcdf(abs(tstat), df));
    catch
        p = NaN;
    end
end

end

function vals = rowMetricInWindow(X, t, winSec, modeName)

vals = NaN(size(X, 1), 1);

if isempty(X) || isempty(t)
    return
end

N = min(size(X, 2), numel(t));

X = X(:, 1:N);
t = t(1:N);

idx = t >= winSec(1) & t <= winSec(2);

if ~any(idx)
    return
end

for rr = 1:size(X, 1)

    xr = X(rr, idx);
    xr = xr(isfinite(xr));

    if isempty(xr)
        continue
    end

    switch lower(modeName)
        case 'peak'
            vals(rr) = max(xr);

        case 'trough'
            vals(rr) = min(xr);

        otherwise
            error('modeName must be peak or trough.');
    end
end

end

%% =====================================================================
%                         PREPROCESSING
% =====================================================================

function X = preprocessEvents(X, cfg)

if isempty(X)
    return
end

X = double(orientEventsBySamples(X));

if cfg.useMedianFilter

    winN = round(cfg.medFiltWin);

    if mod(winN, 2) == 0
        winN = winN + 1;
    end

    for rr = 1:size(X, 1)

        xr = X(rr, :);

        if all(isnan(xr))
            continue
        end

        try
            X(rr, :) = medfilt1(xr, winN, 'omitnan', 'truncate');
        catch
            try
                X(rr, :) = medfilt1(xr, winN);
            catch
            end
        end
    end
end

if cfg.useLPF

    try
        [b, a] = butter(cfg.lpOrder, cfg.lpCutoffHz / (cfg.Fs / 2), 'low');

        for rr = 1:size(X, 1)

            xr = X(rr, :);

            if sum(isfinite(xr)) < max(10, 3 * max(numel(a), numel(b)))
                continue
            end

            X(rr, :) = filtfiltFiniteSegments(xr, b, a);
        end
    catch
    end
end

end

function y = filtfiltFiniteSegments(x, b, a)

y = x;
good = isfinite(x);

if ~any(good)
    return
end

d = diff([false good false]);
starts = find(d == 1);
ends = find(d == -1) - 1;

minLen = 3 * max(numel(a), numel(b));

for kk = 1:numel(starts)

    idx = starts(kk):ends(kk);

    if numel(idx) < minLen
        continue
    end

    try
        y(idx) = filtfilt(b, a, x(idx));
    catch
    end
end

end

%% =====================================================================
%                         MEAN / ERROR
% =====================================================================

function [mu, lo, hi] = meanErrorBand(X, errorMode)

mu = mean(X, 1, 'omitnan');
n = sum(isfinite(X), 1);

sd = std(X, 0, 1, 'omitnan');
sem = sd ./ sqrt(max(n, 1));

switch lower(errorMode)

    case 'sem'
        err = sem;

    case 'ci95'
        err = NaN(size(mu));
        good = n >= 2;

        try
            tcrit = tinv(0.975, n(good) - 1);
            err(good) = tcrit .* sem(good);
        catch
            err(good) = 1.96 .* sem(good);
        end

    otherwise
        error('errorMode must be sem or ci95.');
end

lo = mu - err;
hi = mu + err;

end

%% =====================================================================
%                         MATRIX EXTRACTION
% =====================================================================

function M = getMatrixAnyCBV(S, hemiTag)

M = [];

if ~isstruct(S)
    return
end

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

for ii = 1:numel(fns)

    val = S.(fns{ii});

    if ~isstruct(val)
        continue
    end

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

function M = getMatrixAnyGFP(S, hemiTag)

M = [];

if ~isstruct(S)
    return
end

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

for ii = 1:numel(fns)

    val = S.(fns{ii});

    if ~isstruct(val)
        continue
    end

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

function M = tryLeaves(node)

M = [];

if isempty(node)
    return
end

if isnumeric(node)

    if isvector(node)
        M = node(:).';
    else
        M = orientEventsBySamples(node);
    end

    return
end

if iscell(node)

    try
        X = cell2mat(node(:));
        M = orientEventsBySamples(X);
        return
    catch
    end
end

if ~isstruct(node)
    return
end

% Raw first. Mean is only fallback.
leafOrder = { ...
    'Raw', ...
    'raw', ...
    'NormData', ...
    'normData', ...
    'Data', ...
    'data', ...
    'traces', ...
    'eventTraces', ...
    'Mean', ...
    'mean'};

for kk = 1:numel(leafOrder)

    fn = leafOrder{kk};

    if isfield(node, fn) && ~isempty(node.(fn))

        X = node.(fn);

        if isnumeric(X)

            if isvector(X)
                M = X(:).';
            else
                M = orientEventsBySamples(X);
            end

            return
        end
    end
end

end

function Xev = orientEventsBySamples(X)

if isempty(X)
    Xev = [];
    return
end

if isvector(X)
    Xev = X(:).';
    return
end

[s1, s2] = size(X);

% Your event traces are usually around 900 samples.
isSample1 = abs(s1 - 900) <= 10;
isSample2 = abs(s2 - 900) <= 10;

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

function node = getfield_safe(S, path)

node = [];

if ~isstruct(S)
    return
end

node = S;

for ii = 1:numel(path)

    p = path{ii};

    if ~isstruct(node) || ~isfield(node, p)
        node = [];
        return
    end

    node = node.(p);
end

end

%% =====================================================================
%                         SUBGROUP HELPERS
% =====================================================================

function subgroups = listSubgroupsPresent(R, mice)

keep = string([]);

for ii = 1:numel(mice)

    id = mice{ii};

    if ~isfield(R, id)
        continue
    end

    fns = fieldnames(R.(id));

    for kk = 1:numel(fns)

        fn = string(fns{kk});
        val = R.(id).(fns{kk});

        if isstruct(val) && hasAnyLeafDeep(val)
            keep(end+1) = fn; %#ok<AGROW>
        end
    end
end

bad = lower(string({'timevector','tvec','fs','params','meta','notes','info'}));
keep = keep(~ismember(lower(keep), bad));

subgroups = unique(cellstr(keep));

end

function tf = hasAnyLeafDeep(S)

tf = false;

if ~isstruct(S)
    return
end

try
    tf = ~isempty(getMatrixAnyCBV(S, 'P_NE')) || ...
         ~isempty(getMatrixAnyCBV(S, 'P_ACh')) || ...
         ~isempty(getMatrixAnyGFP(S, 'P_NE')) || ...
         ~isempty(getMatrixAnyGFP(S, 'P_ACh'));
catch
    tf = false;
end

end

function sg = findBestSubgroup(subgroups, includeHints, excludeHints)

sg = "";

if isempty(subgroups)
    return
end

names = lower(string(subgroups));
score = zeros(size(names));

for ii = 1:numel(names)

    nm = names(ii);

    for hh = includeHints
        if contains(nm, lower(hh))
            score(ii) = score(ii) + 2;
        end
    end

    for hh = excludeHints
        if contains(nm, lower(hh))
            score(ii) = score(ii) - 2;
        end
    end
end

[bestScore, idx] = max(score);

if bestScore <= 0
    sg = string(subgroups{1});
else
    sg = string(subgroups{idx});
end

end

%% =====================================================================
%                         GENERAL HELPERS
% =====================================================================

function pairedAnimals = getPairedAnimals(animalIDs, Rwater, Rpraz)

pairedAnimals = {};

waterNames = fieldnames(Rwater);
prazNames = fieldnames(Rpraz);

for ii = 1:numel(animalIDs)

    id = char(animalIDs{ii});

    if ismember(id, waterNames) && ismember(id, prazNames)
        pairedAnimals{end+1} = id; %#ok<AGROW>
    end
end

end

function tf = hasAnyPanelData(Data, conditionNames, signalFields)

tf = false;

for cc = 1:numel(conditionNames)

    cond = conditionNames{cc};

    for ss = 1:numel(signalFields)

        sig = signalFields{ss};

        if isfield(Data, cond) && isfield(Data.(cond), sig)

            X = Data.(cond).(sig).animalMeanTrace;

            if ~isempty(X) && any(isfinite(X(:)))
                tf = true;
                return
            end
        end
    end
end

end

function maxN = maxCellTraceLength(C)

maxN = 0;

for ii = 1:numel(C)

    if ~isempty(C{ii})
        maxN = max(maxN, numel(C{ii}));
    end
end

end

function X = cellRowsToMatrix(C, N)

if N == 0
    X = [];
    return
end

X = NaN(numel(C), N);

for ii = 1:numel(C)

    if isempty(C{ii})
        continue
    end

    x = C{ii}(:).';
    n = min(numel(x), N);

    X(ii, 1:n) = x(1:n);
end

end

function out = stackRowsPad(out, M)

if isempty(M)
    return
end

M = orientEventsBySamples(M);

if isempty(out)
    out = M;
    return
end

n1 = size(out, 2);
n2 = size(M, 2);
nMax = max(n1, n2);

if n1 < nMax
    out(:, end+1:nMax) = NaN;
end

if n2 < nMax
    M(:, end+1:nMax) = NaN;
end

out = [out; M];

end

function t = buildTimeVec(N, cfg)

t = (0:(N - 1)) ./ cfg.Fs - cfg.preTimeSec;

end