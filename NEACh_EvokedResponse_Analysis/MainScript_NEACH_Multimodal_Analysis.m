function AllResults = MainScript_NEACH_Multimodal_Analysis()
% MAIN SCRIPT: NE/ACh/CBV analysis and manuscript figures.
% FIXED PHYSICAL CHANNELS (NO hemisphere selection):
% RH: GFP_P_NE with CBV_P_NE; LH: GFP_P_ACh with CBV_P_ACh.
% Pupil and whisking are shared event measurements.
%
% Figure-only mode loads AllResults.mat and does not rerun the mice.
% Manuscript figure traces now use event x time matrices for t-based 95%% CIs.
% The cache must contain WholeTrial nmTrials/cbvTrials and original event caches
% must be accessible for whisking speed and duration-comparison figures.
% Source analyses and legacy figures are preserved as separate switches.

clc;
close all;

%% 1. PATHS AND ANIMALS
rootFolder = 'D:\NEACh';
outputRoot = fullfile(rootFolder, 'NEACh_MouseSpecific_Analysis');
cacheFile = fullfile(outputRoot, 'AllResults.mat');

animalIDs = {'NEACh009', 'NEACh010', 'NEACh011', 'NEAChGi001', 'NEAChGi002', 'NEAChChR2002'};
runAnimals = animalIDs;

suiteFolder = fileparts(mfilename('fullpath'));
addpath(suiteFolder, '-begin');
rehash;
checkCodePaths(suiteFolder);

if ~isfolder(outputRoot)
    mkdir(outputRoot);
end

%% 2. WORKFLOW SWITCHES
% Set figureOnly = true to create new figure files using cached results.
% No per-mouse analysis or changes to the cache are performed in this mode.
figureOnly = true;
makeManuscriptFigures = true;

% The original figures remain available, but will not be overwritten.
regenerateLegacyFigures = false;

%% 3. NEW MANUSCRIPT FIGURE SWITCHES
makeFigure1Main = true;
makeSupplement1 = true;   % Contra vs ipsi sensory whisker responses
makeSupplement2 = true;   % Individual-animal traces
makeSupplement3 = false;  % heatmaps: preserve by default
makeSupplement4 = true;   % Five component comparisons and slope t-tests
makeSupplement5 = true;   % Whisking response categories (NE/ACh and matched CBV)
makeSupplement6 = true;   % brief, 2-5 s, and long whisking durations
makeSupplement7 = true;   % NE-CBV and ACh-CBV cross-correlation
makeSupplement8 = false;  % pointwise scatter: preserve by default
makeSupplement9 = true;  % mouse-by-mouse phenotype traces and matched CBV
makeHighLowComparisons = true; % independent NE/ACh and whisk-speed high/low tertile analyses

scatterRateHz = 5;
componentOutlierMAD = 3.0;

%% 4. PER-MOUSE ANALYSIS SWITCHES
stimCategory = 'Awake';
whiskCategory = 'Awake';
whiskEventKeys = {};      % Empty means use every Awake whisking event key.
maxLagSearchSec = 5;

runNEDynamics = true;
runCBVPhases = true;
runPupilCoupling = true;
runStimLagWindow = true;
runWhiskLagWindow = true;
runWholeTrial = true;

forceRerunAnimals = false;
forceNEDynamics = false;
forceCBVPhases = false;
forcePupilCoupling = false;
forceStimLagWindow = false;
forceWhiskLagWindow = false;
forceWholeTrial = false;

%% 5. EXISTING LEGACY FIGURE SWITCHES
plotScatterHeatmaps = false;
plotComponentScatter = true;
plotResponseClasses = true;
plotClassConditionedScatter = true;
plotXCorrDiagnostics = false;
plotSelectedWindowAudit = false;

%% 6. LOAD PREVIOUSLY COMPUTED RESULTS
AllResults = struct();
if isfile(cacheFile)
    loaded = load(cacheFile, 'AllResults');
    if isfield(loaded, 'AllResults')
        AllResults = loaded.AllResults;
    end
end

%% 7. GENERATE FIGURES WITHOUT REANALYZING MICE
if figureOnly
    if isempty(fieldnames(AllResults))
        error('NEACH:MissingCache', 'AllResults.mat was not found. Check rootFolder or run the analysis once.');
    end

    if makeManuscriptFigures
        plotManuscriptFigures();
    end

    fprintf('Figure-only mode finished. No animal analyses were rerun.\n');
    return;
end

%% 8. LOAD EXISTING STIMULUS AND WHISKING DATA
stimFile = fullfile(rootFolder, 'Stim_results_sleep_SingleBaseline.mat');
whiskFile = fullfile(rootFolder, 'Whisk_results_sleep_SingleBaseline.mat');
assert(isfile(stimFile), 'Missing stimulus data: %s', stimFile);

stimLoaded = load(stimFile, 'Stim_results');
Stim_results = stimLoaded.Stim_results;
Whisk_results = struct();

if isfile(whiskFile)
    whiskLoaded = load(whiskFile, 'Whisk_results');
    if isfield(whiskLoaded, 'Whisk_results')
        Whisk_results = whiskLoaded.Whisk_results;
    end
end

%% 9. RUN ONLY MISSING OR EXPLICITLY FORCED ANALYSES
for mouseIndex = 1:numel(runAnimals)
    animalID = runAnimals{mouseIndex};
    fprintf('\n========== %s (%d/%d) ==========\n', animalID, mouseIndex, numel(runAnimals));

    if ~isfield(Stim_results, animalID)
        warning('Missing stimulus data for %s', animalID);
        continue;
    end

    stimulus = pickCategory(Stim_results.(animalID), stimCategory);
    whisking = struct();

    if isfield(Whisk_results, animalID)
        whisking = pickCategory(Whisk_results.(animalID), whiskCategory);
        if ~isempty(whiskEventKeys)
            eventNames = fieldnames(whisking);
            for eventIndex = 1:numel(eventNames)
                if ~ismember(eventNames{eventIndex}, whiskEventKeys)
                    whisking = rmfield(whisking, eventNames{eventIndex});
                end
            end
        end
    end

    if ~isfield(AllResults, animalID)
        AllResults.(animalID) = struct();
    end

    animalFolder = fullfile(outputRoot, animalID);
    if ~isfolder(animalFolder)
        mkdir(animalFolder);
    end

    runFeature('NEDynamics', runNEDynamics, forceNEDynamics);
    runFeature('CBVPhases', runCBVPhases, forceCBVPhases);
    runFeature('PupilCoupling', runPupilCoupling, forcePupilCoupling);

    runLagAnalysis('StimLagWindowSpearman', stimulus, stimCategory, runStimLagWindow, forceStimLagWindow);
    if ~isempty(fieldnames(whisking))
        runLagAnalysis('WhiskLagWindowSpearman', whisking, whiskCategory, runWhiskLagWindow, forceWhiskLagWindow);
    end

    if runWholeTrial
        name = 'WholeTrial';
        oldVersion = true;
        if isfield(AllResults.(animalID), name)
            previous = AllResults.(animalID).(name);
            if isfield(previous, 'meta') && isfield(previous.meta, 'analysisVersion')
                versionMatches = strcmp(previous.meta.analysisVersion, 'WholeTrial_NoModel_Lag5_NEleads_v5');
                lagMatches = isfield(previous.meta, 'lagMaxSec') && previous.meta.lagMaxSec == maxLagSearchSec;
                oldVersion = ~(versionMatches && lagMatches);
            end
        end

        if needsRun(animalID, name, forceWholeTrial || oldVersion)
            try
                trialResult = NEACH_WholeTrial(stimulus, 'sourceType', 'sensory', 'lagMaxSec', maxLagSearchSec);
                if ~isempty(fieldnames(whisking))
                    whiskResult = NEACH_WholeTrial(whisking, 'sourceType', 'whisking', 'lagMaxSec', maxLagSearchSec);
                    whiskPanels = fieldnames(whiskResult.panels);
                    for panelIndex = 1:numel(whiskPanels)
                        panelName = whiskPanels{panelIndex};
                        trialResult.panels.(panelName) = whiskResult.panels.(panelName);
                    end
                end
                saveModule(animalID, name, trialResult, animalFolder, stimCategory);
            catch errorInfo
                warning('%s / %s failed:\n%s', animalID, name, getReport(errorInfo, 'extended', 'hyperlinks', 'off'));
            end
        end
    end
end

%% 10. SAVE RESULTS AND CREATE SELECTED FIGURES
save(cacheFile, 'AllResults', '-v7.3');

if regenerateLegacyFigures
    legacyFolder = fullfile(outputRoot, 'PaperFigures');
    try
        NEACH_Figures('paper', AllResults, animalIDs, legacyFolder);
        if runWholeTrial
            figureArguments = {
                'scatterRateHz', scatterRateHz;
            'timeLimits', [-5 15];
            'nmLimits', [-3 5];
            'cbvLimits', [-0.5 0.7];
            'whiskLimits', [0 200];
            'stimPeriod', [0 1];
                'plotScatterHeatmaps', plotScatterHeatmaps;
                'plotComponentScatter', plotComponentScatter;
                'plotResponseClasses', plotResponseClasses;
                'plotClassConditionedScatter', plotClassConditionedScatter;
                'plotXCorrDiagnostics', plotXCorrDiagnostics;
                'componentOutlierMAD', componentOutlierMAD
            };
            callArguments = reshape(figureArguments.', 1, []);
            NEACH_Figures('wholetrial', AllResults, animalIDs, legacyFolder, callArguments{:});
            NEACH_Figures('summary', AllResults, animalIDs, legacyFolder);
        end
        if plotSelectedWindowAudit
            auditFolder = fullfile(legacyFolder, 'SelectedWindowAudit');
            NEACH_Figures('selectedwindowaudit', AllResults, animalIDs, auditFolder, 'StimLagWindowSpearman');
        end
    catch errorInfo
        warning('Legacy plotting failed:\n%s', getReport(errorInfo, 'extended', 'hyperlinks', 'off'));
    end
end

if makeManuscriptFigures
    plotManuscriptFigures();
end

fprintf('\nAnalysis finished. Results: %s\n', outputRoot);

%% PRIVATE MAIN-SCRIPT HELPERS
    function runFeature(name, enabled, forced)
        if ~enabled || ~needsRun(animalID, name, forced)
            return;
        end
        try
            result = NEACH_ResponseFeatures(name, stimulus);
            saveModule(animalID, name, result, animalFolder, stimCategory);
        catch errorInfo
            warning('%s / %s failed:\n%s', animalID, name, getReport(errorInfo, 'extended', 'hyperlinks', 'off'));
        end
    end

    function runLagAnalysis(name, data, category, enabled, forced)
        if ~enabled
            return;
        end
        changedSettings = true;
        if isfield(AllResults.(animalID), name)
            previous = AllResults.(animalID).(name);
            if isfield(previous, 'meta')
                metadata = previous.meta;
                hasSettings = isfield(metadata, 'maxLagSec') && isfield(metadata, 'outlierMAD') && isfield(metadata, 'screeningVersion');
                if hasSettings
                    changedSettings = metadata.maxLagSec ~= maxLagSearchSec || metadata.outlierMAD ~= componentOutlierMAD;
                end
            end
        end
        if ~needsRun(animalID, name, forced || changedSettings)
            return;
        end
        try
            result = NEACH_WindowSpearman(data, 'windowSec', 0.5, 'maxLagSec', maxLagSearchSec, 'fullLagSec', 10, 'outlierMAD', componentOutlierMAD);
            saveModule(animalID, name, result, animalFolder, category);
        catch errorInfo
            warning('%s / %s failed:\n%s', animalID, name, getReport(errorInfo, 'extended', 'hyperlinks', 'off'));
        end
    end

    function required = needsRun(id, name, forced)
        required = forceRerunAnimals || forced || ~isfield(AllResults, id) || ~isfield(AllResults.(id), name);
    end

    function saveModule(id, name, result, animalFolderName, category)
        if ~isfield(result, 'meta') || ~isstruct(result.meta)
            result.meta = struct();
        end
        result.meta.animal = id;
        result.meta.module = name;
        result.meta.category = category;
        AllResults.(id).(name) = result;
        R = result; %#ok<NASGU>
        save(fullfile(animalFolderName, [name '.mat']), 'R', '-v7.3');
        save(cacheFile, 'AllResults', '-v7.3');
        fprintf('Completed %s / %s\n', id, name);
    end

    function plotManuscriptFigures()
        manuscriptFolder = fullfile(outputRoot, 'ManuscriptFigures');
        plotSwitches = {
            'rootFolder', rootFolder;
            'makeMain', makeFigure1Main;
            'makeSupplement1', makeSupplement1;
            'makeSupplement2', makeSupplement2;
            'makeSupplement3', makeSupplement3;
            'makeSupplement4', makeSupplement4;
            'makeSupplement5', makeSupplement5;
            'makeSupplement6', makeSupplement6;
            'makeSupplement7', makeSupplement7;
            'makeSupplement8', makeSupplement8;
            'makeSupplement9', makeSupplement9;
            'makeHighLowComparisons', makeHighLowComparisons;
            'screenMAD', componentOutlierMAD;
            'scatterRateHz', scatterRateHz;
            'timeLimits', [-5 15];
            'nmLimits', [-3 5];
            'cbvLimits', [-0.5 0.7];
            'whiskLimits', [0 200];
            'stimPeriod', [0 1]
        };
        argumentsList = reshape(plotSwitches.', 1, []);
        NEACH_ManuscriptFigures(AllResults, animalIDs, manuscriptFolder, argumentsList{:});
    end
end

function selected = pickCategory(animalNode, category)
selected = struct();
if ~isstruct(animalNode)
    return;
end
names = fieldnames(animalNode);
for index = 1:numel(names)
    sourceName = names{index};
    node = animalNode.(sourceName);
    if isstruct(node) && isfield(node, category)
        selected.(sourceName) = node.(category);
    end
end
end

function checkCodePaths(folder)
required = {'NEACH_ResponseFeatures', 'NEACH_WindowSpearman', 'NEACH_WholeTrial', 'NEACH_Figures', 'NEACH_ManuscriptFigures'};
for index = 1:numel(required)
    location = which(required{index});
    if isempty(location) || ~strcmpi(fileparts(location), folder)
        error('NEACH:WrongPath', 'Incorrect function path for %s: %s', required{index}, location);
    end
end
fprintf('NEACH manuscript suite loaded from %s\n', folder);
end
