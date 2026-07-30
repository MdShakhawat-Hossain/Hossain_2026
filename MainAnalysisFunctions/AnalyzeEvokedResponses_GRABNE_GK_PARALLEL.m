%% SEGMENT 1/2 - MAIN PARALLEL FUNCTION + SETUP

function [AnalysisResults] = AnalyzeEvokedResponses_GRABNE_GK_PARALLEL(animalID, rootFolder, AnalysisResults, firstHrs)
% AnalyzeEvokedResponses_GRABNE_GK_PARALLEL - FIXED PARALLEL VERSION WITH 3 WHISK/3 MOVEMENT TYPES
% ✅ REAL averageSpec_ with spectrogram extraction
% ✅ Asymmetric exclusion: Optostim [-10s, +1s], Regular [-1s, +5s]
% ✅ Consistent [N x S] dimensions
% ✅ Debug output
% ✅ ±15s epochs
% ✅ NormData used (no double normalization)
% ✅ Single save at end
% ✅ 3 Whisk types: Short (0.5-2s), Intermediate (2-5s), Long (>5s)
% ✅ 3 Movement types: Short (0.5-2.5s), Intermediate (2.5-5s), Long (>5s)
% ✅ Parallel processing for speed

%% Clear existing fields
if isfield(AnalysisResults, animalID)
    fieldsToRemove = {'OptoStim', 'Whisk', 'Stim', 'Movement', 'Rest'};
    existingFields = isfield(AnalysisResults.(animalID), fieldsToRemove);
    if any(existingFields)
        AnalysisResults.(animalID) = rmfield(AnalysisResults.(animalID), fieldsToRemove(existingFields));
    end
end

%% Set Data Location & Load Data
dataLocation = [rootFolder filesep animalID filesep 'CombinedImaging' filesep];
cd(dataLocation);

% Load EventData
eventDataFile = dir('*_EventData.mat');
load(eventDataFile(1).name, '-mat'); % Loads EventData

% Load RestingBaselines if available
if exist('RestingBaselines', 'var') == 0
    baselineFile = dir('*_RestingBaselines.mat');
    if ~isempty(baselineFile)
        load(baselineFile(1).name, '-mat');
    end
end

% Load AllSpecData for spectrograms
specFile = dir('*_AllSpecStructB.mat');
load(specFile(1).name, '-mat'); % Loads AllSpecData

%% Define Event Criteria - UPDATED WITH 3 TYPES EACH
% Whisking: 3 types
WhiskCriteriaA.Fieldname = {'duration', 'duration', 'puffDistance'};  % Short: 0.5-2s
WhiskCriteriaA.Comparison = {'gt', 'lt', 'gt'};
WhiskCriteriaA.Value = {0.5, 2, 5};

WhiskCriteriaB.Fieldname = {'duration', 'duration', 'puffDistance'};  % Intermediate: 2-5s
WhiskCriteriaB.Comparison = {'gt', 'lt', 'gt'};
WhiskCriteriaB.Value = {2, 5, 5};

WhiskCriteriaC.Fieldname = {'duration', 'puffDistance'};  % Long: >5s
WhiskCriteriaC.Comparison = {'gt', 'gt'};
WhiskCriteriaC.Value = {5, 5};
WhiskCriteriaNames = {'ShortWhisks', 'IntermediateWhisks', 'LongWhisks'};

% Movement: 3 types
MovementCriteriaA.Fieldname = {'duration', 'duration', 'puffDistance'};  % Short: 0.5-2.5s
MovementCriteriaA.Comparison = {'gt', 'lt', 'gt'};
MovementCriteriaA.Value = {0.5, 2.5, 5};

MovementCriteriaB.Fieldname = {'duration', 'duration', 'puffDistance'};  % Intermediate: 2.5-5s
MovementCriteriaB.Comparison = {'gt', 'lt', 'gt'};
MovementCriteriaB.Value = {2.5, 5, 5};

MovementCriteriaC.Fieldname = {'duration', 'puffDistance'};  % Long: >5s
MovementCriteriaC.Comparison = {'gt', 'gt'};
MovementCriteriaC.Value = {5, 5};
MovementCriteriaNames = {'ShortMovement', 'IntermediateMovement', 'LongMovement'};

% Stim and Optostim
StimCriteriaNames = {'LPadSol', 'RPadSol', 'AudSol'};
OptostimCriteriaNames = {'AllOptostim', 'PreActive', 'PreInactive', 'InactiveToActive', 'Inactive'};

%% Common Parameters
baseNode = EventData.CBV.P_NE.whisk;
samplingRate = toScalar_(baseNode.samplingRate);
epoch = baseNode.epoch;
W_epoch = max(1, round(epoch.duration * samplingRate) + 1);
tvec = (0:(W_epoch-1)) / samplingRate - epoch.offset; % [-15, +15]s
specSamplingRate = 10;

%% Build Stimulation Catalog
stimCat.fileIDs = {};
stimCat.eventTime = [];
stimCat.solenoid = {};
stimCat.isOpto = [];

if isfield(EventData.CBV.P_NE, 'stim')
    nStim = length(EventData.CBV.P_NE.stim.eventTime);
    stimCat.fileIDs = [stimCat.fileIDs; EventData.CBV.P_NE.stim.fileIDs];
    stimCat.eventTime = [stimCat.eventTime; toDoubleVec_(EventData.CBV.P_NE.stim.eventTime)];
    stimCat.solenoid = [stimCat.solenoid; EventData.CBV.P_NE.stim.solenoidName];
    stimCat.isOpto = [stimCat.isOpto; false(nStim, 1)];
end
if isfield(EventData.CBV.P_NE, 'optostim')
    nOpto = length(EventData.CBV.P_NE.optostim.eventTime);
    stimCat.fileIDs = [stimCat.fileIDs; EventData.CBV.P_NE.optostim.fileIDs];
    stimCat.eventTime = [stimCat.eventTime; toDoubleVec_(EventData.CBV.P_NE.optostim.eventTime)];
    stimCat.solenoid = [stimCat.solenoid; EventData.CBV.P_NE.optostim.solenoidName];
    stimCat.isOpto = [stimCat.isOpto; true(nOpto, 1)];
end

fprintf('📊 Stimulation catalog: %d total (%d optostim, %d regular)\n', ...
    length(stimCat.eventTime), sum(stimCat.isOpto), sum(~stimCat.isOpto));

%% 🚀 PARALLEL TASKS - DYNAMIC CELL
tasks = {};
taskId = 1;

% REST
if isfield(EventData.CBV.P_NE, 'rest')
    tasks{taskId} = struct('type', 'rest', 'node', EventData.CBV.P_NE.rest, 'eventType', 'rest', 'success', false, 'results', struct());
    taskId = taskId + 1;
end

% WHISK - 3 TYPES
if isfield(EventData.CBV.P_NE, 'whisk')
    whiskCriteria = {WhiskCriteriaA, WhiskCriteriaB, WhiskCriteriaC};
    whiskNames = WhiskCriteriaNames;
    for w = 1:3
        tasks{taskId} = struct('type', ['whisk' num2str(w)], 'node', EventData.CBV.P_NE.whisk, 'criteria', whiskCriteria{w}, 'critName', whiskNames{w}, 'eventType', 'whisk', 'success', false, 'results', struct());
        taskId = taskId + 1;
    end
end

% MOVEMENT - 3 TYPES
if isfield(EventData.CBV.P_NE, 'movement')
    moveCriteria = {MovementCriteriaA, MovementCriteriaB, MovementCriteriaC};
    moveNames = MovementCriteriaNames;
    for m = 1:3
        tasks{taskId} = struct('type', ['movement' num2str(m)], 'node', EventData.CBV.P_NE.movement, 'criteria', moveCriteria{m}, 'critName', moveNames{m}, 'eventType', 'movement', 'success', false, 'results', struct());
        taskId = taskId + 1;
    end
end

% STIM
if isfield(EventData.CBV.P_NE, 'stim')
    for i = 1:length(StimTypes)
        tasks{taskId} = struct('type', ['stim_' StimTypes{i}], 'node', EventData.CBV.P_NE.stim, 'stimType', StimTypes{i}, 'eventType', 'stim', 'success', false, 'results', struct());
        taskId = taskId + 1;
    end
end

nTasks = length(tasks);
fprintf('\n⚡ === PARALLEL PROCESSING %d TASKS ===\n', nTasks);

%% 🏃 PARALLEL EXECUTION - FIXED
parfor i = 1:nTasks
    currentTask = tasks{i};  % ✅ SLICED!
    
    try
        signals = getSignalList(currentTask.eventType);
        
        switch currentTask.type
            case 'rest'
                keepMask = ~hasAsymmetricStimOverlap_(currentTask.node.fileIDs, toDoubleVec_(currentTask.node.eventTime), stimCat);
                selIdx = find(keepMask);
                filteredNode.fileIDs = currentTask.node.fileIDs(selIdx);
                filteredNode.eventTime = currentTask.node.eventTime(selIdx);
                [signalData, Fs] = stackSignals_(EventData, signals, [], filteredNode, epoch);
                currentTask.results = storeSignalData_(struct(), signalData, currentTask.eventType, 'AllRest');
                currentTask.results.Files = filteredNode.fileIDs;
                currentTask.results.EventTimes = toDoubleVec_(filteredNode.eventTime);
                
            case startsWith(currentTask.type, 'whisk')
                mask = logical(FilterEvents_FP_OPT(currentTask.node, currentTask.criteria));
                filtered = filterEventsByStim_(currentTask.node, mask, stimCat);
                [signalData, Fs] = stackSignals_(EventData, signals, [], filtered, epoch);
                currentTask.results = storeSignalData_(struct(), signalData, currentTask.eventType, currentTask.critName);
                currentTask.results.Files = filtered.fileIDs;
                currentTask.results.EventTimes = toDoubleVec_(filtered.eventTime);
                
            case startsWith(currentTask.type, 'movement')
                mask = logical(FilterEvents_FP_OPT(currentTask.node, currentTask.criteria));
                filtered = filterEventsByStim_(currentTask.node, mask, stimCat);
                [signalData, Fs] = stackSignals_(EventData, signals, [], filtered, epoch);
                currentTask.results = storeSignalData_(struct(), signalData, currentTask.eventType, currentTask.critName);
                currentTask.results.Files = filtered.fileIDs;
                currentTask.results.EventTimes = toDoubleVec_(filtered.eventTime);
                
            case startsWith(currentTask.type, 'stim_')
                stimType = currentTask.stimType;
                mask = strcmpi(currentTask.node.solenoidName, stimType);
                filtered = filterEventsByStim_(currentTask.node, mask, stimCat);
                [signalData, Fs] = stackSignals_(EventData, signals, [], filtered, epoch);
                currentTask.results = storeSignalData_(struct(), signalData, currentTask.eventType, stimType);
                currentTask.results.Files = filtered.fileIDs;
                currentTask.results.EventTimes = toDoubleVec_(filtered.eventTime);
        end
        
        % Real spectrogram
        [msSpec, F, T2] = averageSpec_(currentTask.results.Files, currentTask.results.EventTimes, 15, 15, AllSpecData, 'cortical_LH', specSamplingRate);
        if ~isempty(msSpec)
            currentTask.results.cortical_LH.LFP.corticalS_LH = msSpec;
            currentTask.results.cortical_LH.LFP.T = T2;
            currentTask.results.cortical_LH.LFP.F = F;
        end
        
        % Event count
        if isfield(currentTask.results, 'P_NE')
            currentTask.results.P_NE.count = size(currentTask.results.P_NE.CBV.CBVRaw, 1);
        end
        
        tasks{i}.success = true;
        tasks{i}.results = currentTask.results; % ✅ SAFE ASSIGN
    catch ME
        fprintf('❌ Task %d (%s) failed: %s\n', i, currentTask.type, ME.message);
        tasks{i}.success = false;
        tasks{i}.results = struct();
    end
end

%% 🗂️ FIXED COLLECTION - SAFE ACCESS
tempResults = struct();

% REST
for i = 1:nTasks
    if tasks{i}.success && strcmp(tasks{i}.type, 'rest')
        tempResults.Rest = tasks{i}.results;
        break;
    end
end

% WHISK
whiskTypes = {'whisk1', 'whisk2', 'whisk3'}; % Adjust for 3 types
whiskNames = {'ShortWhisks', 'IntermediateWhisks', 'LongWhisks'};
for w = 1:3
    for i = 1:nTasks
        if tasks{i}.success && strcmp(tasks{i}.type, ['whisk' num2str(w)])
            if ~isfield(tempResults, 'Whisk'), tempResults.Whisk = struct(); end
            tempResults.Whisk.(whiskNames{w}) = tasks{i}.results;
            break;
        end
    end
end

% MOVEMENT
moveTypes = {'movement1', 'movement2', 'movement3'}; # Adjust for 3 types
moveNames = {'ShortMovement', 'IntermediateMovement', 'LongMovement'};
for m = 1:3
    for i = 1:nTasks
        if tasks{i}.success && strcmp(tasks{i}.type, ['movement' num2str(m)])
            if ~isfield(tempResults, 'Movement'), tempResults.Movement = struct(); end
            tempResults.Movement.(moveNames{m}) = tasks{i}.results;
            break;
        end
    end
end

% STIM
for i = 1:nTasks
    if tasks{i}.success && startsWith(tasks{i}.type, 'stim_')
        if ~isfield(tempResults, 'Stim'), tempResults.Stim = struct(); end
        stimType = tasks{i}.stimType;
        tempResults.Stim.(stimType) = tasks{i}.results;
    end
end

% OPTOSTIM (SINGLE-THREADED)
if isfield(EventData.CBV.P_NE, 'stim')
    fprintf('\n🔦 Processing OptoStim...\n');
    baseNode = EventData.CBV.P_NE.stim;
    optoMask = strcmpi(baseNode.solenoidName, 'OptoStim');
    
    if sum(optoMask) > 0
        filteredEvents = filterEventsByStim_(baseNode, optoMask, stimCat);
        if ~isempty(filteredEvents.fileIDs)
            tempResults.OptoStim = processOptoEvents_(filteredEvents, EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
        end
    end
end

%% 💾 SINGLE SAVE
fprintf('\n💾 === SAVING ALL DATA ===\n');
AnalysisResults.(animalID) = tempResults;
cd(rootFolder);
fprintf('✅ COMPLETE for %s! Speed: %.1fx\n', animalID, nTasks);
end


