function [AnalysisResults] = AnalyzeEvokedResponses_GRABNE_GK(animalID, rootFolder, AnalysisResults, firstHrs)
%% Clear existing fields
% if isfield(AnalysisResults, animalID)
%     fieldsToRemove = {'OptoStim', 'Whisk', 'Stim', 'Movement','Rest'};
%     existingFields = isfield(AnalysisResults.(animalID), fieldsToRemove);
%     if any(existingFields)
%         AnalysisResults.(animalID) = rmfield(AnalysisResults.(animalID), fieldsToRemove(existingFields));
%     end
% end

%% Set Data Location & Load Data
dataLocation = [rootFolder filesep animalID filesep 'CombinedImaging' filesep];
cd(dataLocation);

eventDataFile = dir('*_EventData.mat');
load(eventDataFile(1).name, '-mat');

if exist('RestingBaselines', 'var') == 0
    baselineFile = dir('*_RestingBaselines.mat');
    if ~isempty(baselineFile)
        load(baselineFile(1).name, '-mat');
    end
end

specFile = dir('*_AllSpecStructB.mat');
load(specFile(1).name, '-mat');

%% Define Event Criteria - 3 WHISK + 3 MOVEMENT TYPES
% WHISK: Short (0.5-2s), Intermediate (2-5s), Long (>5s)
WhiskCriteriaA.Fieldname = {'duration', 'duration', 'puffDistance'};  % Short: 0.5-2s
WhiskCriteriaA.Comparison = {'gt', 'lt', 'gt'};
WhiskCriteriaA.Value = {0.5, 2, 5};

WhiskCriteriaB.Fieldname = {'duration', 'duration', 'puffDistance'};  % Intermediate: 2-5s
WhiskCriteriaB.Comparison = {'gt', 'lt', 'gt'};
WhiskCriteriaB.Value = {2, 5, 5};

WhiskCriteriaC.Fieldname = {'duration', 'puffDistance'};              % Long: >5s
WhiskCriteriaC.Comparison = {'gt', 'gt'};
WhiskCriteriaC.Value = {5, 5};
WhiskCriteriaNames = {'ShortWhisks', 'IntermediateWhisks', 'LongWhisks'};

% MOVEMENT: Short (0.5-2.5s), Intermediate (2.5-5s), Long (>5s)
MovementCriteriaA.Fieldname = {'duration', 'duration', 'puffDistance'};  % Short: 0.5-2.5s
MovementCriteriaA.Comparison = {'gt', 'lt', 'gt'};
MovementCriteriaA.Value = {0.5, 2.5, 5};

MovementCriteriaB.Fieldname = {'duration', 'duration', 'puffDistance'};  % Intermediate: 2.5-5s
MovementCriteriaB.Comparison = {'gt', 'lt', 'gt'};
MovementCriteriaB.Value = {2.5, 5, 5};

MovementCriteriaC.Fieldname = {'duration', 'puffDistance'};              % Long: >5s
MovementCriteriaC.Comparison = {'gt', 'gt'};
MovementCriteriaC.Value = {5, 5};
MovementCriteriaNames = {'ShortMovement', 'IntermediateMovement', 'LongMovement'};

StimTypes = {'LPadSol', 'RPadSol', 'AudSol'};

%% Common Parameters
if isfield(EventData.CBV.P_NE, 'whisk')
    baseNode = EventData.CBV.P_NE.whisk;
else
    baseNode = EventData.CBV.P_NE.stim; % Fallback
end
samplingRate = toScalar_(baseNode.samplingRate);
epoch = baseNode.epoch;
W_epoch = max(1, round(epoch.duration * samplingRate) + 1);
tvec = (0:(W_epoch-1)) / samplingRate - epoch.offset;
specSamplingRate = 10;

%% 🚀 BUILD STIMCAT ONCE
stimCat = buildStimCatalog_(EventData);
fprintf('📊 Stimulation catalog: %d total (%d OptoStim, %d regular)\n', ...
    length(stimCat.eventTime), sum(stimCat.isOpto), sum(~stimCat.isOpto));

%% 🗄️ TEMPORARY STORAGE
tempResults = struct();

%% ===== REST =====
% if isfield(EventData.CBV.P_NE, 'rest')
%     fprintf('\n🔵 === PROCESSING REST ===\n');
%     [tempResults.Rest] = processEventType_(EventData.CBV.P_NE.rest, 'rest', stimCat, EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
% end

%% ===== WHISK - CONFIGURABLE FILTERS =====
% if isfield(EventData.CBV.P_NE, 'whisk')
%     fprintf('\n🧹 === PROCESSING WHISK (CONFIG MODE) ===\n');
% 
%     config = struct();
%     config.durationFilter = true;        % ✅ Keep / ❌ Disable
%     config.puffDistanceFilter = false;   % ✅ Keep / ❌ Disable
%     config.stimOverlapFilter = false;    % ✅ Keep / ❌ Disable
% 
%     whiskCriteria = {WhiskCriteriaA, WhiskCriteriaB, WhiskCriteriaC};
%     whiskNames = {'ShortWhisks', 'IntermediateWhisks', 'LongWhisks'};
% 
%     for bb = 1:length(whiskNames)
%         critName = whiskNames{bb};
%         WhiskCriteria = whiskCriteria{bb};
% 
%         % Duration filter
%         durationMask = true(length(EventData.CBV.P_NE.whisk.eventTime), 1);
%         if config.durationFilter
%             durationMask = logical(FilterEvents_FP_OPT(EventData.CBV.P_NE.whisk, WhiskCriteria));
%         end
% 
%         % Puff distance filter
%         if config.puffDistanceFilter
%             puffMask = true(length(durationMask), 1);
%             puffFirst = arrayfun(@(x) isempty(x) ? NaN : x(1), EventData.CBV.P_NE.whisk.puffDistance);
%             puffMask = puffFirst > 5;
%             durationMask = durationMask & puffMask;
%         end
% 
%         % Stim overlap filter
%         if config.stimOverlapFilter
%             filteredEvents = filterEventsByStim_(EventData.CBV.P_NE.whisk, durationMask, stimCat);
%         else
%             selIdx = find(durationMask);
%             filteredEvents = EventData.CBV.P_NE.whisk;
%             filteredEvents.fileIDs = filteredEvents.fileIDs(selIdx);
%             filteredEvents.eventTime = filteredEvents.eventTime(selIdx);
%         end
% 
%         fprintf('  📊 %s: %d events\n', critName, length(filteredEvents.eventTime));
%         if ~isempty(filteredEvents.fileIDs)
%             [tempResults.Whisk.(critName)] = processEventType_(filteredEvents, 'whisk', stimCat, EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
%         end
%     end
% end

%% ===== MOVEMENT - CONFIGURABLE FILTERS =====
% if isfield(EventData.CBV.P_NE, 'movement')
%     fprintf('\n🏃 === PROCESSING MOVEMENT (CONFIG MODE) ===\n');
% 
%     config = struct();
%     config.durationFilter = true;        % ✅ Keep / ❌ Disable
%     config.puffDistanceFilter = false;   % ✅ Keep / ❌ Disable
%     config.stimOverlapFilter = false;    % ✅ Keep / ❌ Disable
% 
%     moveCriteria = {MovementCriteriaA, MovementCriteriaB, MovementCriteriaC};
%     moveNames = {'ShortMovement', 'IntermediateMovement', 'LongMovement'};
% 
%     for mm = 1:length(moveNames)
%         critName = moveNames{mm};
%         MovementCriteria = moveCriteria{mm};
% 
%         durationMask = true(length(EventData.CBV.P_NE.movement.eventTime), 1);
%         if config.durationFilter
%             durationMask = logical(FilterEvents_FP_OPT(EventData.CBV.P_NE.movement, MovementCriteria));
%         end
% 
%         if config.puffDistanceFilter
%             puffMask = true(length(durationMask), 1);
%             puffFirst = arrayfun(@(x) isempty(x) ? NaN : x(1), EventData.CBV.P_NE.movement.puffDistance);
%             puffMask = puffFirst > 5;
%             durationMask = durationMask & puffMask;
%         end
% 
%         if config.stimOverlapFilter
%             filteredEvents = filterEventsByStim_(EventData.CBV.P_NE.movement, durationMask, stimCat);
%         else
%             selIdx = find(durationMask);
%             filteredEvents = EventData.CBV.P_NE.movement;
%             filteredEvents.fileIDs = filteredEvents.fileIDs(selIdx);
%             filteredEvents.eventTime = filteredEvents.eventTime(selIdx);
%         end
% 
%         fprintf('  📊 %s: %d events\n', critName, length(filteredEvents.eventTime));
%         if ~isempty(filteredEvents.fileIDs)
%             [tempResults.Movement.(critName)] = processEventType_(filteredEvents, 'movement', stimCat, EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
%         end
%     end
% end

%% ===== STIMULUS - CONFIGURABLE FILTERS =====
if isfield(EventData.CBV.P_NE, 'stim')
    fprintf('\n⚡ === PROCESSING STIM (CONFIG MODE) ===\n');
    baseNode = EventData.CBV.P_NE.stim;
    
    %% 🎯 CONFIGURATION - TURN FILTERS ON/OFF!
    config = struct();
    config.stimOverlapFilter = false;    % ✅ Keep / ❌ Disable
    config.debugMode = true;             % Show exclusion stats
    
    StimTypes = {'LPadSol', 'RPadSol', 'AudSol'}; % ← YOUR ACTUAL NAMES
    
    for gg = 1:length(StimTypes)
        critName = StimTypes{gg};
        solenoidMask = strcmpi(baseNode.solenoidName, critName);
        rawCount = sum(solenoidMask);
        fprintf('  🔍 %s: %d RAW events\n', critName, rawCount);
        
        if rawCount == 0, continue; end
        
        % Apply overlap filter (if enabled)
        if config.stimOverlapFilter
            filteredEvents = filterEventsByStim_(baseNode, solenoidMask, stimCat);
            filteredCount = length(filteredEvents.eventTime);
            fprintf('  ✅ %s: %d FILTERED events (%.1f%% kept)\n', ...
                critName, filteredCount, 100*filteredCount/rawCount);
        else
            % ✅ KEEP ALL EVENTS - NO FILTER!
            selIdx = find(solenoidMask);
            filteredEvents = baseNode;
            filteredEvents.fileIDs = baseNode.fileIDs(selIdx);
            filteredEvents.eventTime = baseNode.eventTime(selIdx);
            filteredCount = length(selIdx);
            fprintf('  ✅ %s: %d KEPT (no filter)\n', critName, filteredCount);
        end
        
        if filteredCount > 0
            [tempResults.Stim.(critName)] = processEventType_(filteredEvents, 'stim', stimCat, EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
            fprintf('  💾 %s: SAVED ✓\n', critName);
        end
    end
end

%% ===== OPTOSTIM - CONFIGURABLE FILTERS =====
if isfield(EventData.CBV.P_NE, 'stim')
    fprintf('\n🔦 === PROCESSING OPTOSTIM (CONFIG MODE) ===\n');
    baseNode = EventData.CBV.P_NE.stim;
    optoMask = strcmpi(baseNode.solenoidName, 'OptoStim');
    rawOptoCount = sum(optoMask);
    
    fprintf('  🔍 OptoStim RAW events: %d\n', rawOptoCount);
    
    if rawOptoCount > 0
        %% 🎯 OPTOSTIM CONFIGURATION
        config = struct();
        config.stimOverlapFilter = false;    % ✅ Keep / ❌ Disable
        config.activityCategorization = true; % ✅ Categorize / ❌ AllOptostim only
        config.debugMode = true;
        
        % Apply overlap filter (if enabled)
        if config.stimOverlapFilter
            filteredEvents = filterEventsByStim_(baseNode, optoMask, stimCat);
            filteredCount = length(filteredEvents.eventTime);
            fprintf('  ✅ OptoStim: %d FILTERED events (%.1f%% kept)\n', ...
                filteredCount, 100*filteredCount/rawOptoCount);
        else
            % ✅ KEEP ALL OPTOSTIM EVENTS - NO FILTER!
            selIdx = find(optoMask);
            filteredEvents = baseNode;
            filteredEvents.fileIDs = baseNode.fileIDs(selIdx);
            filteredEvents.eventTime = baseNode.eventTime(selIdx);
            filteredCount = length(selIdx);
            fprintf('  ✅ OptoStim: %d KEPT (no filter)\n', filteredCount);
        end
        
        if filteredCount > 0
            if config.activityCategorization
                % FULL OPTOSTIM PROCESSING (5 categories)
                [tempResults.OptoStim] = processOptoEvents_(filteredEvents, EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
                fprintf('  💾 OptoStim categories SAVED ✓\n');
            else
                % SIMPLE: Just AllOptostim
                [simpleResults] = processEventType_(filteredEvents, 'optostim', stimCat, EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
                tempResults.OptoStim.AllOptostim = simpleResults;
                fprintf('  💾 AllOptostim ONLY SAVED ✓\n');
            end
        end
    else
        fprintf('  ⚠️  No OptoStim events found\n');
    end
end
%% 💾 SELECTIVE MERGE - ULTRA-SAFE!
fprintf('\n💾 === SELECTIVE MERGE - ULTRA-SAFE ===\n');

if ~isfield(AnalysisResults, animalID)
    AnalysisResults.(animalID) = tempResults;
    fprintf('  🆕 Created new entry\n');
else
    existing = AnalysisResults.(animalID);
    
    % ✅ ONLY UPDATE FIELDS THAT WERE PROCESSED THIS RUN
    processedFields = fieldnames(tempResults);  % Rest, Whisk, Stim, etc.
    
    for f = 1:length(processedFields)
        fieldName = processedFields{f};
        existing.(fieldName) = tempResults.(fieldName);
        fprintf('  🔄 %s: Updated\n', fieldName);
    end
    
    % ✅ PRESERVE UNPROCESSED FIELDS
    fprintf('  📊 Preserved %d unprocessed fields\n', ...
        length(fieldnames(existing)) - length(processedFields));
    
    AnalysisResults.(animalID) = existing;
end
cd(rootFolder);
save('AnalysisResults.mat','AnalysisResults','-v7.3')

end

%% 🏗️ MAIN PROCESSING ENGINE - FIXED
function [results] = processEventType_(baseNode, eventType, stimCat, EventData, epoch, tvec, W_epoch, AllSpecData, specFs)
signals = getSignalList(eventType);

% Stack signals
[signalData, Fs] = stackSignals_(EventData, signals, [], baseNode, epoch);
if isempty(signalData), results = struct(); return; end

% ✅ REMOVED: signalData = baselineSubtract_(signalData, tvec, signals);
% NormData is already normalized!

results.Files = baseNode.fileIDs;
results.EventTimes = toDoubleVec_(baseNode.eventTime);
results.timeVector = tvec;

% Store processed data
results = storeSignalData_(results, signalData, eventType, 'All');

% Spectrogram
[msSpec, F, T2] = averageSpec_(results.Files, results.EventTimes, 15, 15, AllSpecData, 'cortical_LH', specFs);
if ~isempty(msSpec)
    results.cortical_LH.LFP.corticalS_LH = msSpec;
    results.cortical_LH.LFP.T = T2;
    results.cortical_LH.LFP.F = F;
end

% Count
if isfield(signalData, 'CBV') && isfield(signalData.CBV, 'P_NE')
    results.P_NE.count = size(signalData.CBV.P_NE, 1);
end
end
%% 🎯 OPTOSTIM PROCESSING
function [results] = processOptoEvents_(baseNode, EventData, epoch, tvec, W_epoch, AllSpecData, specFs)
Fs = toScalar_(baseNode.samplingRate);
fileIDs = baseNode.fileIDs;
eventTimes = toDoubleVec_(baseNode.eventTime);

seq = local_event_counts_by_file(fileIDs);
[whiskMat, forceMat, pupilMat] = getActivityMats_(EventData, seq, Fs, epoch, W_epoch);
masks = categorizeOptoEvents_(whiskMat, forceMat, pupilMat, tvec);

OptoTypes = {'AllOptostim', 'PreActive', 'PreInactive', 'InactiveToActive', 'Inactive'};
results = struct();

for cc = 1:length(OptoTypes)
    typeName = OptoTypes{cc};
    
    if strcmp(typeName, 'AllOptostim')
        subEvents = baseNode;
    else
        subMask = masks.(typeName);
        if isempty(subMask) || sum(subMask) == 0, continue; end
        
        subIdx = find(subMask);
        subEvents.fileIDs = baseNode.fileIDs(subIdx);
        subEvents.eventTime = baseNode.eventTime(subIdx);
    end
    
    if isempty(subEvents.fileIDs), continue; end
    
    subResults = processEventType_(subEvents, 'optostim', [], EventData, epoch, tvec, W_epoch, AllSpecData, specFs);
    results.(typeName) = subResults;
end
end

%% 📊 STIMCAT BUILDER
function stimCat = buildStimCatalog_(EventData)
stimCat.fileIDs = {};
stimCat.eventTime = [];
stimCat.solenoidName = {};
stimCat.isOpto = [];

if ~isfield(EventData.CBV.P_NE, 'stim'), return; end

baseStim = EventData.CBV.P_NE.stim;
stimCat.fileIDs = baseStim.fileIDs;
stimCat.eventTime = toDoubleVec_(baseStim.eventTime);
stimCat.solenoidName = baseStim.solenoidName;

nStim = length(baseStim.eventTime);
stimCat.isOpto = false(nStim, 1);
optoMask = strcmpi(baseStim.solenoidName, 'OptoStim');
stimCat.isOpto(optoMask) = true;

fprintf('   Breakdown: LPadSol=%d, RPadSol=%d, AudSol=%d, OptoStim=%d\n', ...
    sum(strcmpi(stimCat.solenoidName, 'LPadSol')), ...
    sum(strcmpi(stimCat.solenoidName, 'RPadSol')), ...
    sum(strcmpi(stimCat.solenoidName, 'AudSol')), ...
    sum(optoMask));
end

%% 🔧 STIM OVERLAP FILTER
function filteredEvents = filterEventsByStim_(baseNode, logicalMask, stimCat)
fileIDs_init = baseNode.fileIDs(logicalMask);
eventTimes_init = toDoubleVec_(baseNode.eventTime(logicalMask));

if isempty(eventTimes_init)
    filteredEvents.fileIDs = {};
    filteredEvents.eventTime = {};
    return;
end

keepMask = ~hasAsymmetricStimOverlap_(fileIDs_init, eventTimes_init, stimCat);
finalMask = false(size(baseNode.eventTime));
finalMask(logicalMask) = keepMask;

selIdx = find(finalMask);
filteredEvents = baseNode;
filteredEvents.fileIDs = baseNode.fileIDs(selIdx);
filteredEvents.eventTime = baseNode.eventTime(selIdx);
end
%% 📋 SIGNAL LIST
function signals = getSignalList(behavior)
signals = {
    {'CBV', 'P_ACh', behavior, 'NormData'}, {'CBV', 'P_NE', behavior, 'NormData'},
    {'GFP', 'P_ACh', behavior, 'NormData'}, {'GFP', 'P_NE', behavior, 'NormData'},
    {'Pupil', 'Diameter', behavior, 'NormData'}, {'Pupil', 'zDiameter', behavior, 'NormData'},
    {'cortical_LH', 'gammaBandPower', behavior, 'NormData'}, {'cortical_LH', 'gammaBandSignal', behavior, 'NormData'},
    {'binWhiskerAngle', behavior, 'data'}, {'whiskerAngle', behavior, 'NormData'},
    {'binForceSensor', behavior, 'data'}, {'forceSensor', behavior, 'NormData'}
};
end

%% 🏗️ STACK SIGNALS - CORRECT NESTED STRUCTURE!
function [signalData, Fs] = stackSignals_(EventData, signals, seq, baseNode, epoch)
signalData = struct();
Fs = toScalar_(baseNode.samplingRate);
W_epoch = max(1, round(epoch.duration * Fs) + 1);

for s = 1:numel(signals)
    sig = signals{s};
    field = sig{1};
    
    try
        if length(sig) == 4  % Nested: {'CBV', 'P_ACh', behavior, 'NormData'}
            subField = sig{2}; behavior = sig{3}; dataField = sig{4};
            
            if isfield(EventData, field) && isfield(EventData.(field), subField) && ...
               isfield(EventData.(field).(subField), behavior)
                
                dataNode = EventData.(field).(subField).(behavior);
                if isfield(dataNode, dataField) && ~isempty(dataNode.(dataField))
                    tmp = local_stack_by_filewalk_simple(dataNode, seq, Fs, epoch);
                    if ~isempty(tmp) && ~all(isnan(tmp(:)))
                        % ✅ CORRECT: Store as signalData.CBV.P_ACh.rest
                        if ~isfield(signalData, field), signalData.(field) = struct(); end
                        if ~isfield(signalData.(field), subField), signalData.(field).(subField) = struct(); end
                        signalData.(field).(subField).(behavior) = ensureNxS_(tmp, W_epoch);
                    end
                end
            end
            
        elseif length(sig) == 3  % Simple: {'binWhiskerAngle', behavior, 'data'}
            behavior = sig{2}; dataField = sig{3};
            
            if isfield(EventData, field) && isfield(EventData.(field), behavior)
                dataNode = EventData.(field).(behavior);
                if isfield(dataNode, dataField) && ~isempty(dataNode.(dataField))
                    tmp = local_stack_by_filewalk_simple(dataNode, seq, Fs, epoch);
                    if ~isempty(tmp) && ~all(isnan(tmp(:)))
                        % ✅ CORRECT: Store as signalData.binWhiskerAngle.rest
                        signalData.(field).(behavior) = ensureNxS_(tmp, W_epoch);
                    end
                end
            end
        end
        
    catch ME
        fprintf('⚠️  Warning: Failed to stack %s: %s\n', field, ME.message);
    end
end
end
%% 📊 BASELINE SUBTRACTION
% function signalData = baselineSubtract_(signalData, tvec, signals)
% preMask = tvec >= -tvec(1) & tvec < 0;
% for s = 1:numel(signals)
%     sig = signals{s};
%     field = sig{1};
% 
%     if length(sig) == 3
%         subField = []; behavior = sig{2};
%     else
%         subField = sig{2};
%     end
% 
%     try
%         if ~isempty(subField)
%             if isfield(signalData, field) && isfield(signalData.(field), subField)
%                 M = local_baseline(signalData.(field).(subField), preMask);
%                 if strcmp(field, 'cortical_LH') && contains(subField, {'gammaBandPower', 'gammaBandSignal'})
%                     M = M * 100;
%                 end
%                 signalData.(field).(subField) = M;
%             end
%         else
%             if isfield(signalData, field) && isfield(signalData.(field), behavior)
%                 M = local_baseline(signalData.(field).(behavior), preMask);
%                 signalData.(field).(behavior) = M;
%             end
%         end
%     catch
%         % Skip failed baseline correction
%     end
% end
% end

%% 📊 NO BASELINE SUBTRACTION - NormData IS ALREADY NORMALIZED!
function signalData = baselineSubtract_(signalData, tvec, signals)
% ✅ NormData is already normalized to resting baseline
% NO ADDITIONAL baseline correction needed!
%
% This function is now a NO-OP to preserve structure compatibility
return;
end

%% 🛡️ ASYMMETRIC STIM OVERLAP CHECK
function tf = hasAsymmetricStimOverlap_(fileIDs, eventTimes, stimCat)
tf = false(size(eventTimes));
if isempty(stimCat.eventTime), return; end

for k = 1:numel(eventTimes)
    fid = fileIDs{k};
    t = eventTimes(k);
    
    fileStimIdx = strcmp(stimCat.fileIDs, fid);
    if ~any(fileStimIdx), continue; end
    
    tStim = stimCat.eventTime(fileStimIdx);
    isOpto = stimCat.isOpto(fileStimIdx);
    
    % Optostim: [-10s, +1s]
    optoMask = isOpto;
    if any(optoMask)
        tOpto = tStim(optoMask);
        if any(tOpto >= (t - 10) & tOpto <= (t + 1))
            tf(k) = true; continue;
        end
    end
    
    % Regular: [-1s, +5s]
    regMask = ~isOpto;
    if any(regMask)
        tReg = tStim(regMask);
        if any(tReg >= (t - 1) & tReg <= (t + 5))
            tf(k) = true;
        end
    end
end
end
%% 🗂️ FILE EVENT COUNTER
function seq = local_event_counts_by_file(fileIDs)
uniqueFiles = unique(fileIDs);
seq = zeros(length(uniqueFiles), 2);

for f = 1:length(uniqueFiles)
    fid = uniqueFiles{f};
    count = sum(strcmp(fileIDs, fid));
    seq(f, 1) = f;        % Numeric index
    seq(f, 2) = count;    % Event count
end
end

%% 🏗️ EPOCH STACKER
function epochs = local_stack_by_filewalk_simple(baseNode, seq, Fs, epoch)
epochs = [];
W_epoch = max(1, round(epoch.duration * Fs) + 1);

if isempty(seq)
    % Use all events
    seq = local_event_counts_by_file(baseNode.fileIDs);
end

for i = 1:size(seq, 1)
    fileIdx = seq(i, 1);
    count = seq(i, 2);
    
    uniqueFiles = unique(baseNode.fileIDs);
    if fileIdx > length(uniqueFiles), continue; end
    
    fidStr = uniqueFiles{fileIdx};
    fileEventsIdx = strcmp(baseNode.fileIDs, fidStr);
    fileEvents = baseNode.eventTime(fileEventsIdx);
    
    if isempty(fileEvents), continue; end
    
    nEvents = min(count, length(fileEvents));
    for e = 1:nEvents
        epoch_data = zeros(1, W_epoch);
        
        if isfield(baseNode, 'data') && ~isempty(baseNode.data)
            t_event = fileEvents(e);
            t_start = t_event + epoch.offset;
            data_idx_start = max(1, round(t_start * Fs) + 1);
            data_idx_end = min(data_idx_start + W_epoch - 1, length(baseNode.data));
            
            valid_range = data_idx_start:data_idx_end;
            valid_range = valid_range(valid_range <= length(baseNode.data));
            
            if ~isempty(valid_range)
                epoch_data(1:length(valid_range)) = baseNode.data(valid_range);
            end
        end
        
        epochs = [epochs; epoch_data];
    end
end

epochs = ensureNxS_(epochs, W_epoch);
end

%% 🔧 UTILITY FUNCTIONS
function X = toDouble_(X)
if isa(X, 'single'), X = double(X); end
end

function s = toScalar_(x)
if iscell(x), x = x{1}; end
x = double(x);
if numel(x) > 1, x = x(1); end
s = x;
end

function v = toDoubleVec_(x)
if iscell(x), x = cell2mat(x); end
v = double(x(:));
end

function M = ensureNxS_(X, W_epoch)
if isempty(X), M = X; return; end
X = double(X);
[r, c] = size(X);

if c == W_epoch
    M = X;
elseif r == W_epoch
    M = X.';
else
    if size(X, 2) ~= W_epoch
        if size(X, 2) > W_epoch
            M = X(:, 1:W_epoch);
        else
            M = [X, zeros(size(X, 1), W_epoch - size(X, 2))];
        end
    else
        M = X;
    end
end
end

function Xb = local_baseline(X, preMask)
if isempty(X), Xb = X; return; end
mu = mean(X(:, preMask), 2, 'omitnan');
Xb = X - mu;
end

%% 🧠 ACTIVITY MATS FOR OPTO
function [whiskMat, forceMat, pupilMat] = getActivityMats_(EventData, seq, Fs, epoch, W_epoch)
whiskMat = []; forceMat = []; pupilMat = [];

try
    if isfield(EventData, 'binWhiskerAngle') && isfield(EventData.binWhiskerAngle, 'optostim')
        tmp = local_stack_by_filewalk_simple(EventData.binWhiskerAngle.optostim, seq, Fs, epoch);
        whiskMat = ensureNxS_(tmp, W_epoch);
    end
    if isfield(EventData, 'binForceSensor') && isfield(EventData.binForceSensor, 'optostim')
        tmp = local_stack_by_filewalk_simple(EventData.binForceSensor.optostim, seq, Fs, epoch);
        forceMat = ensureNxS_(tmp, W_epoch);
    end
    if isfield(EventData, 'Pupil') && isfield(EventData.Pupil, 'zDiameter') && isfield(EventData.Pupil.zDiameter, 'optostim')
        tmp = local_stack_by_filewalk_simple(EventData.Pupil.zDiameter.optostim, seq, Fs, epoch);
        pupilMat = ensureNxS_(tmp, W_epoch);
    end
catch
    % Missing data - return empty
end
end

%% 🎯 OPTO CATEGORIZATION
function masks = categorizeOptoEvents_(whiskMat, forceMat, pupilMat, tvec)
masks = struct();
masks.AllOptostim = true(max([size(whiskMat,1), size(forceMat,1), size(pupilMat,1)]), 1);

if isempty(whiskMat) && isempty(forceMat) && isempty(pupilMat)
    return;
end

preMask = tvec >= -2 & tvec < -0.5;
postMask = tvec >= 0 & tvec <= 2;

preWhisk = false(size(whiskMat,1), 1);
postWhisk = false(size(whiskMat,1), 1);
if ~isempty(whiskMat)
    preWhisk = any(whiskMat(:, preMask) > 0, 2);
    postWhisk = any(whiskMat(:, postMask) > 0, 2);
end

preForce = false(size(forceMat,1), 1);
postForce = false(size(forceMat,1), 1);
if ~isempty(forceMat)
    preForce = any(forceMat(:, preMask) > 0, 2);
    postForce = any(forceMat(:, postMask) > 0, 2);
end

prePupil = false(size(pupilMat,1), 1);
postPupil = false(size(pupilMat,1), 1);
if ~isempty(pupilMat)
    prePupil = any(pupilMat(:, preMask) > 1, 2);
    postPupil = any(pupilMat(:, postMask) > 1, 2);
end

nEvents = max([length(preWhisk), length(preForce), length(prePupil)]);
preCount = zeros(nEvents, 1);
postCount = zeros(nEvents, 1);

preCount(1:length(preWhisk)) = preWhisk + preForce(1:length(preWhisk)) + prePupil(1:length(preWhisk));
postCount(1:length(postWhisk)) = postWhisk + postForce(1:length(postWhisk)) + postPupil(1:length(postWhisk));

masks.PreActive = preCount >= 2;
masks.PreInactive = preCount < 2;
masks.InactiveToActive = masks.PreInactive & (postCount >= 2);
masks.Inactive = masks.PreInactive & (postCount < 2);
end

%% AVERAGE SPECTROGRAM
function [msSpec, F, T2] = averageSpec_(fileIDs, eventTimes, preWin, postWin, AllSpecData, hemiField, specFs)
    msSpec = [];
    F = []; T2 = (-preWin:(1/specFs):postWin);
    holdZ = [];
    for ee = 1:numel(fileIDs)
        fileID = fileIDs{ee};
        match = [];
        for ff = 1:numel(AllSpecData.(hemiField).fileIDs)
            if contains(AllSpecData.(hemiField).fileIDs{ff, 1}, fileID)
                match = ff; break
            end
        end
        if isempty(match), continue; end
        Sdat = AllSpecData.(hemiField).normS{match, 1};
        F = AllSpecData.(hemiField).F{match, 1};
        T = round(AllSpecData.(hemiField).T{match, 1}, 1);

        evStart = round(eventTimes(ee) - preWin, 1);
        evEnd = round(eventTimes(ee) + postWin, 1);
        iStart = find(T == evStart, 1, 'first');
        iEnd = find(T == evEnd, 1, 'last');
        if isempty(iStart) || isempty(iEnd) || iEnd < iStart, continue; end

        Svals = Sdat(:, iStart:iEnd);
        baseCols = max(1, round(2 * specFs));
        base = mean(Svals(:, 1:baseCols), 2);
        holdZ = cat(3, holdZ, Svals - base);
    end
    if ~isempty(holdZ)
        msSpec = mean(holdZ, 3);
    end
end

%% 🎯 FilterEvents_FP_OPT - HANDLES ARRAY-OF-ARRAYS!
function logicalMask = FilterEvents_FP_OPT(events, criteria)
logicalMask = true(size(events.eventTime));

if ~isfield(criteria, 'Fieldname') || isempty(criteria.Fieldname), return; end

nFields = length(criteria.Fieldname);
for f = 1:nFields
    fieldName = criteria.Fieldname{f};
    if ~isfield(events, fieldName), continue; end
    
    % Get field data
    fieldData = events.(fieldName);
    
    % ✅ FIXED: Handle ARRAY-OF-ARRAYS in cells!
    if iscell(fieldData)
        numericData = zeros(length(fieldData), 1); % Pre-allocate
        
        for i = 1:length(fieldData)
            cellVal = fieldData{i};
            if isnumeric(cellVal)
                numVal = double(cellVal(1));  % Take first element if array
            elseif ischar(cellVal) || isstring(cellVal)
                numVal = str2double(cellVal);
            else
                numVal = NaN;
            end
            
            % ✅ CORRECT: No ternary!
            if isnan(numVal)
                numericData(i) = NaN;
            else
                numericData(i) = numVal;
            end
        end
        
        % ✅ USE PRE-ALLOCATED ARRAY - NO cell2mat!
        fieldData = numericData;
        
    else
        % Non-cell data
        fieldData = double(fieldData);
    end
    
    % Remove NaN/Inf values
    validMask = ~isnan(fieldData) & isfinite(fieldData);
    if ~all(validMask)
        fprintf('⚠️  %s: %d/%d valid values\n', fieldName, sum(validMask), length(validMask));
    end
    
    % Apply comparison
    compFunc = getComparator(criteria.Comparison{f});
    value = criteria.Value{f};
    
    fieldMask = false(size(fieldData));
    fieldMask(validMask) = compFunc(fieldData(validMask), value);
    
    logicalMask = logicalMask & fieldMask;
end

% Ensure correct size
if length(logicalMask) ~= length(events.eventTime)
    logicalMask = logicalMask(1:length(events.eventTime));
end
end

%% 🔧 Comparator function
function func = getComparator(compStr)
switch lower(compStr)
    case 'gt', func = @(x,y) x > y;
    case 'lt', func = @(x,y) x < y;
    case 'eq', func = @(x,y) x == y;
    case 'ge', func = @(x,y) x >= y;
    case 'le', func = @(x,y) x <= y;
    otherwise, func = @(x,y) true(size(x));
end
end
%% 💾 STORE SIGNAL DATA - CORRECT NESTED STRUCTURE!
function results = storeSignalData_(results, signalData, eventType, critName)
if nargin < 4, critName = 'All'; end

% CBV - NESTED BY EVENT TYPE
if isfield(signalData, 'CBV') && isfield(signalData.CBV, 'P_ACh')
    % ✅ CORRECT: Access by eventType!
    if isfield(signalData.CBV.P_ACh, eventType)
        cbvData = signalData.CBV.P_ACh.(eventType);
        if isnumeric(cbvData) && ~isempty(cbvData) && size(cbvData, 2) == length(results.timeVector)
            results.P_ACh.CBV.CBVRaw = cbvData;
            results.P_ACh.CBV.CBV = mean(cbvData, 1, 'omitnan');
            results.P_ACh.CBV.CBVStD = std(cbvData, 0, 1, 'omitnan');
        else
            fprintf('⚠️  CBV.P_ACh.%s invalid (class: %s, size: %s)\n', ...
                eventType, class(cbvData), mat2str(size(cbvData)));
            results.P_ACh.CBV.CBVRaw = [];
            results.P_ACh.CBV.CBV = NaN(1, length(results.timeVector));
            results.P_ACh.CBV.CBVStD = NaN(1, length(results.timeVector));
        end
    end
end

if isfield(signalData, 'CBV') && isfield(signalData.CBV, 'P_NE')
    if isfield(signalData.CBV.P_NE, eventType)
        cbvData = signalData.CBV.P_NE.(eventType);
        if isnumeric(cbvData) && ~isempty(cbvData) && size(cbvData, 2) == length(results.timeVector)
            results.P_NE.CBV.CBVRaw = cbvData;
            results.P_NE.CBV.CBV = mean(cbvData, 1, 'omitnan');
            results.P_NE.CBV.CBVStD = std(cbvData, 0, 1, 'omitnan');
        else
            fprintf('⚠️  CBV.P_NE.%s invalid (class: %s, size: %s)\n', ...
                eventType, class(cbvData), mat2str(size(cbvData)));
            results.P_NE.CBV.CBVRaw = [];
            results.P_NE.CBV.CBV = NaN(1, length(results.timeVector));
            results.P_NE.CBV.CBVStD = NaN(1, length(results.timeVector));
        end
    end
end

% GFP - NESTED BY EVENT TYPE
if isfield(signalData, 'GFP') && isfield(signalData.GFP, 'P_ACh')
    if isfield(signalData.GFP.P_ACh, eventType)
        gfpData = signalData.GFP.P_ACh.(eventType);
        if isnumeric(gfpData) && ~isempty(gfpData) && size(gfpData, 2) == length(results.timeVector)
            results.P_ACh.GFP.GFPRaw = gfpData;
            results.P_ACh.GFP.GFP = mean(gfpData, 1, 'omitnan');
            results.P_ACh.GFP.GFPStD = std(gfpData, 0, 1, 'omitnan');
        else
            results.P_ACh.GFP.GFPRaw = [];
            results.P_ACh.GFP.GFP = NaN(1, length(results.timeVector));
            results.P_ACh.GFP.GFPStD = NaN(1, length(results.timeVector));
        end
    end
end

if isfield(signalData, 'GFP') && isfield(signalData.GFP, 'P_NE')
    if isfield(signalData.GFP.P_NE, eventType)
        gfpData = signalData.GFP.P_NE.(eventType);
        if isnumeric(gfpData) && ~isempty(gfpData) && size(gfpData, 2) == length(results.timeVector)
            results.P_NE.GFP.GFPRaw = gfpData;
            results.P_NE.GFP.GFP = mean(gfpData, 1, 'omitnan');
            results.P_NE.GFP.GFPStD = std(gfpData, 0, 1, 'omitnan');
        else
            results.P_NE.GFP.GFPRaw = [];
            results.P_NE.GFP.GFP = NaN(1, length(results.timeVector));
            results.P_NE.GFP.GFPStD = NaN(1, length(results.timeVector));
        end
    end
end

% PUPIL - NESTED BY EVENT TYPE
if isfield(signalData, 'Pupil') && isfield(signalData.Pupil, 'Diameter')
    if isfield(signalData.Pupil.Diameter, eventType)
        pupilData = signalData.Pupil.Diameter.(eventType);
        if isnumeric(pupilData) && ~isempty(pupilData) && size(pupilData, 2) == length(results.timeVector)
            results.Pupil.Diameter.DiameterRaw = pupilData;
            results.Pupil.Diameter.Diameter = mean(pupilData, 1, 'omitnan');
            results.Pupil.Diameter.DiameterStD = std(pupilData, 0, 1, 'omitnan');
        else
            results.Pupil.Diameter.DiameterRaw = [];
            results.Pupil.Diameter.Diameter = NaN(1, length(results.timeVector));
            results.Pupil.Diameter.DiameterStD = NaN(1, length(results.timeVector));
        end
    end
end

if isfield(signalData, 'Pupil') && isfield(signalData.Pupil, 'zDiameter')
    if isfield(signalData.Pupil.zDiameter, eventType)
        pupilData = signalData.Pupil.zDiameter.(eventType);
        if isnumeric(pupilData) && ~isempty(pupilData) && size(pupilData, 2) == length(results.timeVector)
            results.Pupil.zDiameter.DiameterRaw = pupilData;
            results.Pupil.zDiameter.Diameter = mean(pupilData, 1, 'omitnan');
            results.Pupil.zDiameter.DiameterStD = std(pupilData, 0, 1, 'omitnan');
        else
            results.Pupil.zDiameter.DiameterRaw = [];
            results.Pupil.zDiameter.Diameter = NaN(1, length(results.timeVector));
            results.Pupil.zDiameter.DiameterStD = NaN(1, length(results.timeVector));
        end
    end
end

% LFP - NESTED BY EVENT TYPE
if isfield(signalData, 'cortical_LH') && isfield(signalData.cortical_LH, 'gammaBandPower')
    if isfield(signalData.cortical_LH.gammaBandPower, eventType)
        lfpData = signalData.cortical_LH.gammaBandPower.(eventType);
        if isnumeric(lfpData) && ~isempty(lfpData) && size(lfpData, 2) == length(results.timeVector)
            results.cortical_LH.GamPower.corticalData = mean(lfpData, 1, 'omitnan');
            results.cortical_LH.GamPower.corticalStD = std(lfpData, 0, 1, 'omitnan');
        else
            results.cortical_LH.GamPower.corticalData = NaN(1, length(results.timeVector));
            results.cortical_LH.GamPower.corticalStD = NaN(1, length(results.timeVector));
        end
    end
end

if isfield(signalData, 'cortical_LH') && isfield(signalData.cortical_LH, 'gammaBandSignal')
    if isfield(signalData.cortical_LH.gammaBandSignal, eventType)
        lfpData = signalData.cortical_LH.gammaBandSignal.(eventType);
        if isnumeric(lfpData) && ~isempty(lfpData) && size(lfpData, 2) == length(results.timeVector)
            results.cortical_LH.GamSignal.corticalData = mean(lfpData, 1, 'omitnan');
            results.cortical_LH.GamSignal.corticalStD = std(lfpData, 0, 1, 'omitnan');
        else
            results.cortical_LH.GamSignal.corticalData = NaN(1, length(results.timeVector));
            results.cortical_LH.GamSignal.corticalStD = NaN(1, length(results.timeVector));
        end
    end
end

% BEHAVIORAL - DIRECT ACCESS (already by eventType)
behavioralFields = {'binWhiskerAngle', 'whiskerAngle', 'binForceSensor', 'forceSensor'};
for f = 1:length(behavioralFields)
    fieldName = behavioralFields{f};
    if isfield(signalData, fieldName) && isfield(signalData.(fieldName), eventType)
        rawData = signalData.(fieldName).(eventType);
        if isnumeric(rawData) && ~isempty(rawData)
            results.(fieldName).Raw = rawData;
        else
            results.(fieldName).Raw = [];
        end
    end
end
end