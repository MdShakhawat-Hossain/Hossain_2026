function [AnalysisResults] = AnalyzeEvokedResponses_GRABNE_GK_Config(animalID, rootFolder, AnalysisResults, firstHrs)

%% 🎛️ MASTER CONFIGURATION PANEL - CONTROL ALL FILTERS!
% ===== SET YOUR PREFERENCES HERE =====
CONFIG = struct();

% 📊 STIMULUS EVENTS
CONFIG.Stim.excludeOverlaps = false;     % Keep ALL stim events
CONFIG.Stim.debug = true;                % Show event counts

% 🧹 WHISKING EVENTS  
CONFIG.Whisk.durationFilter = true;      % Filter by duration?
CONFIG.Whisk.puffFilter = false;         % Filter by puff distance?
CONFIG.Whisk.excludeOverlaps = true;    % Exclude stim overlaps?
CONFIG.Whisk.debug = true;

% 🏃 MOVEMENT EVENTS
CONFIG.Movement.durationFilter = true;   % Filter by duration?
CONFIG.Movement.puffFilter = false;      % Filter by puff distance?
CONFIG.Movement.excludeOverlaps = true;  % Exclude stim overlaps?
CONFIG.Movement.debug = true;

% 🔦 OPTOSTIM EVENTS
CONFIG.OptoStim.excludeOverlaps = false; % Keep ALL optostim events
CONFIG.OptoStim.categorize = true;       % Split by behavior?
CONFIG.OptoStim.debug = true;


%% Set Data Location & Load Data
dataLocation = [rootFolder filesep animalID filesep 'CombinedImaging' filesep];
cd(dataLocation);

eventDataFile = dir('*_EventData.mat');
if isempty(eventDataFile), error('No EventData.mat found'); end
load(eventDataFile(1).name, '-mat');

if ~exist('RestingBaselines', 'var')
    baselineFile = dir('*_RestingBaselines.mat');
    if ~isempty(baselineFile), load(baselineFile(1).name, '-mat'); end
end

specFile = dir('*_AllSpecStructB.mat');
if isempty(specFile), error('No AllSpecStructB.mat found'); end
load(specFile(1).name, '-mat');

%% Define Event Criteria - Duration Ranges
WhiskDurations = {
    struct('name', 'ShortWhisks', 'durMin', 0.5, 'durMax', 2),
    struct('name', 'IntermediateWhisks', 'durMin', 2, 'durMax', 5),
    struct('name', 'LongWhisks', 'durMin', 5, 'durMax', Inf)
};

MovementDurations = {
    struct('name', 'ShortMovement', 'durMin', 0.5, 'durMax', 2.5),
    struct('name', 'IntermediateMovement', 'durMin', 2.5, 'durMax', 5),
    struct('name', 'LongMovement', 'durMin', 5, 'durMax', Inf)
};

StimTypes = {'LPadSol', 'RPadSol', 'AudSol'};

%% Common Parameters
if isfield(EventData.CBV.P_NE, 'whisk')
    baseNode = EventData.CBV.P_NE.whisk;
else
    baseNode = EventData.CBV.P_NE.stim;
end
samplingRate = getScalar(baseNode.samplingRate);
epoch = baseNode.epoch;
W_epoch = max(1, round(epoch.duration * samplingRate) + 1);
tvec = (0:(W_epoch-1)) / samplingRate - epoch.offset;
specSamplingRate = 10;

%% Build STIMCAT
stimCat = buildStimCatalog(EventData);
fprintf('📊 Stimulation catalog: %d total (%d OptoStim, %d regular)\n', ...
    length(stimCat.eventTime), sum(stimCat.isOpto), sum(~stimCat.isOpto));

%% Temporary Storage
tempResults = struct();

%% ===== STIMULUS =====
if isfield(EventData.CBV.P_NE, 'stim') && CONFIG.Stim.debug
    fprintf('\n⚡ === PROCESSING STIM ===\n');
    stimNode = EventData.CBV.P_NE.stim;
    
    for gg = 1:length(StimTypes)
        critName = StimTypes{gg};
        solenoidMask = strcmpi(stimNode.solenoidName, critName);
        rawCount = sum(solenoidMask);
        fprintf('  🔍 %s: %d RAW events\n', critName, rawCount);
        
        if rawCount == 0, continue; end
        
        selIdx = find(solenoidMask);
        eventTimes = stimNode.eventTime(selIdx);
        fileIDs = stimNode.fileIDs(selIdx);
        
        % [tempResults.Stim.(critName)] = processEvents(fileIDs, eventTimes, critName, EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
        res = processEvents(fileIDs, eventTimes, 'stim', EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
        res.stimType = critName;                 % record the specific solenoid label
        tempResults.Stim.(critName) = res;

        fprintf('  💾 %s: SAVED ✓\n', critName);
    end
end

%% ===== WHISK =====
if isfield(EventData.CBV.P_NE, 'whisk') && CONFIG.Whisk.debug
    fprintf('\n🧹 === PROCESSING WHISK ===\n');
    whiskNode = EventData.CBV.P_NE.whisk;

    for ww = 1:length(WhiskDurations)
        wt = WhiskDurations{ww};
        mask = true(length(whiskNode.eventTime), 1);

        if CONFIG.Whisk.durationFilter
            mask = whiskNode.duration >= wt.durMin & whiskNode.duration < wt.durMax;
        end

        if CONFIG.Whisk.puffFilter
            mask = mask & getPuffMask(whiskNode.puffDistance);
        end

        selIdx = find(mask);
        eventTimes = whiskNode.eventTime(selIdx);
        fileIDs = whiskNode.fileIDs(selIdx);

        res = processEvents(fileIDs, eventTimes, 'whisk', EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
        res.durationLabel = wt.name;
        tempResults.Whisk.(wt.name) = res;

        fprintf('  📊 %s: %d events\n', wt.name, length(eventTimes));
    end
end

%% ===== MOVEMENT =====
if isfield(EventData.CBV.P_NE, 'movement') && CONFIG.Movement.debug
    fprintf('\n🏃 === PROCESSING MOVEMENT ===\n');
    moveNode = EventData.CBV.P_NE.movement;

    for mm = 1:length(MovementDurations)
        mt = MovementDurations{mm};
        mask = true(length(moveNode.eventTime), 1);

        if CONFIG.Movement.durationFilter
            mask = moveNode.duration >= mt.durMin & moveNode.duration < mt.durMax;
        end

        if CONFIG.Movement.puffFilter
            mask = mask & getPuffMask(moveNode.puffDistance);
        end

        selIdx = find(mask);
        eventTimes = moveNode.eventTime(selIdx);
        fileIDs = moveNode.fileIDs(selIdx);

        res = processEvents(fileIDs, eventTimes, 'movement', EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
        res.durationLabel = mt.name;
        tempResults.Movement.(mt.name) = res;

        fprintf('  📊 %s: %d events\n', mt.name, length(eventTimes));
    end
end

%% ===== OPTOSTIM =====
if isfield(EventData.CBV.P_NE, 'stim') && CONFIG.OptoStim.debug
    fprintf('\n🔦 === PROCESSING OPTOSTIM ===\n');
    stimNode = EventData.CBV.P_NE.stim;
    optoMask = strcmpi(stimNode.solenoidName, 'OptoStim');
    rawOptoCount = sum(optoMask);

    if rawOptoCount > 0
        selIdx = find(optoMask);
        eventTimes = stimNode.eventTime(selIdx);
        fileIDs = stimNode.fileIDs(selIdx);

        if CONFIG.OptoStim.categorize
            % categorization routine handles calling processEvents('stim',...)
            [tempResults.OptoStim] = processOptoEvents(fileIDs, eventTimes, EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
        else
            % PASS 'stim' (the real EventData node) so processEvents can find CBV/GFP/etc.
            simpleResults = processEvents(fileIDs, eventTimes, 'stim', EventData, epoch, tvec, W_epoch, AllSpecData, specSamplingRate);
            simpleResults.optoCategory = 'AllOptostim';
            tempResults.OptoStim.AllOptostim = simpleResults;
        end
        fprintf('  💾 OptoStim: SAVED ✓\n');
    end
end
%% Save Results
fprintf('\n💾 === SAVING RESULTS ===\n');
if ~isfield(AnalysisResults, animalID)
    AnalysisResults.(animalID) = tempResults;
else
    existing = AnalysisResults.(animalID);
    newFields = fieldnames(tempResults);
    for f = 1:length(newFields)
        existing.(newFields{f}) = tempResults.(newFields{f});
    end
    AnalysisResults.(animalID) = existing;
end

cd(rootFolder);
save('AnalysisResults.mat', 'AnalysisResults', '-v7.3');
fprintf('✅ ANALYSIS COMPLETE for %s!\n', animalID);

end

function [results] = processEvents(fileIDs, eventTimes, eventType, EventData, epoch, tvec, W_epoch, AllSpecData, specFs)

results = struct();
results.Files = fileIDs;
results.EventTimes = eventTimes;
results.timeVector = tvec;
results.eventType = eventType;
results.count = numel(eventTimes);

% Build mapping from requested events -> master column indices for THIS eventType
masterIdxMap = [];
try
    % Use the same hierarchy you selected from: CBV.P_NE.(eventType)
    refNode = [];
    if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,eventType)
        refNode = EventData.CBV.P_NE.(eventType);
    end
    if ~isempty(refNode) && isfield(refNode,'eventTime') && ~isempty(refNode.eventTime)
        masterEv = double(refNode.eventTime(:));
        timeTol = 1e-3;  % seconds
        masterIdxMap = nan(numel(eventTimes),1);
        for ii = 1:numel(eventTimes)
            diffs = abs(masterEv - double(eventTimes(ii)));
            j = find(diffs <= timeTol, 1, 'first');
            if ~isempty(j), masterIdxMap(ii) = j; end
        end
        if all(isnan(masterIdxMap)), masterIdxMap = []; end
    end
catch
    masterIdxMap = [];
end

% Mx3 cell MATRIX (not nested cells)
signals = {
    'CBV',          'P_ACh',           'NormData';
    'CBV',          'P_NE',            'NormData';
    'CBV',          'Z_ACh',           'data';
    'CBV',          'Z_NE',            'data';
    'GFP',          'P_ACh',           'NormData';
    'GFP',          'P_NE',            'NormData';
    'GFP',          'Z_ACh',           'data';
    'GFP',          'Z_NE',            'data';
    'Pupil',        'Diameter',        'NormData';
    'Pupil',        'zDiameter',       'NormData';
    'binWhiskerAngle', [],             'NormData';
    'whiskerAngle',   [],              'NormData';
    'binForceSensor', [],              'NormData';
    'forceSensor',    [],              'NormData';
    'cortical_LH',  'gammaBandPower',  'NormData';
    'cortical_LH',  'gammaBandSignal', 'NormData';
};

for s = 1:size(signals,1)
    mainField = signals{s,1};
    subField  = signals{s,2};
    prefField = signals{s,3};

    try
        % locate node
        if isempty(subField)
            ok = isfield(EventData,mainField) && isfield(EventData.(mainField),eventType);
            if ~ok, fprintf('    ⚠️ %s: missing %s.%s\n', mainField, mainField, eventType); continue; end
            dataNode = EventData.(mainField).(eventType);
        else
            ok = isfield(EventData,mainField) && isfield(EventData.(mainField),subField) ...
               && isfield(EventData.(mainField).(subField),eventType);
            if ~ok, fprintf('    ⚠️ %s.%s: missing %s.%s.%s\n', mainField, subField, mainField, subField, eventType); continue; end
            dataNode = EventData.(mainField).(subField).(eventType);
        end

        % pick data field
        availableField = '';
        for cand = {prefField,'NormData','data','normData','raw'}
            if isfield(dataNode, cand{1}), availableField = cand{1}; break; end
        end
        if isempty(availableField)
            fprintf('    ⚠️ %s%s: no data field\n', mainField, iff(~isempty(subField),['.' subField],''));
            continue;
        end

        % extract (uses master column mapping; if data already epoched it will take full column)
        epochs = extractSignalEpochs(dataNode, availableField, fileIDs, eventTimes, epoch, masterIdxMap);

        % if ~isempty(epochs) && ~all(isnan(epochs(:)))
        %     results = storeSignalData(results, mainField, subField, eventType, epochs);
        %     sr = getScalarIfPossible(dataNode,'samplingRate');
        %     tag = mainField;
        %     if ~isempty(subField), tag = [tag '.' subField]; end
        %     fprintf('    ✅ %s.%s : %dx%d (from %s @%g Hz)\n', tag, eventType, size(epochs,1), size(epochs,2), availableField, iff(isempty(sr),NaN,sr));
        % else
        %     tag = mainField;
        %     if ~isempty(subField), tag = [tag '.' subField]; end
        %     fprintf('    ⚠️ %s: no valid epochs extracted from %s\n', tag, availableField);
        % end
        if ~isempty(epochs) && ~all(isnan(epochs(:)))
            results = storeSignalData(results, mainField, subField, eventType, epochs);
            sr = getScalarIfPossible(dataNode,'samplingRate');
            if isempty(sr), sr = NaN; end
            tag = mainField;
            if ~isempty(subField), tag = [tag '.' subField]; end
            fprintf('    ✅ %s.%s : %dx%d (from %s @%g Hz)\n', tag, eventType, size(epochs,1), size(epochs,2), availableField, sr);
        else
            tag = mainField;
            if ~isempty(subField), tag = [tag '.' subField]; end
            fprintf('    ⚠️ %s: no valid epochs extracted from %s\n', tag, availableField);
        end

    catch ME
        tag = mainField;
        if ~isempty(subField), tag = [tag '.' subField]; end
        fprintf('    ⚠️ Error %s.%s: %s\n', tag, eventType, ME.message);
    end
end

% Spectrogram unchanged
if exist('AllSpecData','var') && isfield(AllSpecData,'cortical_LH')
    try
        [msSpec,F,T2] = averageSpec(fileIDs, eventTimes, 15, 15, AllSpecData, 'cortical_LH', specFs);
        if ~isempty(msSpec)
            results.cortical_LH.LFP.corticalS_LH = msSpec;
            results.cortical_LH.LFP.T = T2;
            results.cortical_LH.LFP.F = F;
        end
    catch
    end
end
end

function y = iff(cond,a,b), if cond, y=a; else, y=b; end, end


function epochs = extractSignalEpochs(dataNode, dataField, fileIDs, eventTimes, epoch, masterIdxMap)
% Extract peri-event epochs from a node where data are already stored as W×N per-event matrices.
% - dataNode.(dataField) is expected to be [W_node x N_node], e.g., NormData or data
% - We select columns that correspond to each (fileID,eventTime), using node.fileIDs & node.eventTime.
% - If the node's window length doesn't match the expected window from epoch, we trim/pad.

if nargin < 6, masterIdxMap = []; end
epochs = [];

% ---- data presence ----
if isempty(dataNode) || ~isfield(dataNode, dataField) || isempty(dataNode.(dataField))
    return
end
X = double(dataNode.(dataField));            % [W_node x N_node]
if ndims(X) ~= 2
    sz = size(X);
    X = reshape(X, sz(1), []);               % collapse any channels
end
[W_node, N_node] = size(X);
if W_node == 0 || N_node == 0, return, end

% ---- node meta ----
Fs_node   = getScalarIfPossible(dataNode,'samplingRate');
if isempty(Fs_node) || ~isfinite(Fs_node), Fs_node = 30; end

W_expected = max(1, round(epoch.duration * Fs_node) + 1);
alreadyEpoched = isfield(dataNode,'epoch') || abs(W_node - W_expected) <= 2;

% ---- node lists to match columns ----
nodeTimes = [];
if isfield(dataNode,'eventTime') && ~isempty(dataNode.eventTime)
    nodeTimes = double(dataNode.eventTime(:));
end
nodeFiles = {};
if isfield(dataNode,'fileIDs') && ~isempty(dataNode.fileIDs)
    nodeFiles = dataNode.fileIDs(:);
end

nEv = numel(eventTimes);
epochs = NaN(nEv, W_expected);

% ---- pick columns for each requested event ----
colIdxs = nan(nEv,1);

% Prefer precomputed mapping (from the CBV.P_NE reference) if it fits
if ~isempty(masterIdxMap) && any(~isnan(masterIdxMap)) && max(masterIdxMap(~isnan(masterIdxMap))) <= N_node
    colIdxs = masterIdxMap;
else
    % otherwise, try exact time match (tight tol), then fileID matching, then nearest time
    tol = max(1/Fs_node, 1e-3);
    for i = 1:nEv
        % (1) time match
        if ~isempty(nodeTimes)
            d = abs(nodeTimes - double(eventTimes(i)));
            j = find(d <= tol, 1, 'first');
            if ~isempty(j), colIdxs(i) = j; continue; end
        end
        % (2) fileID match (exact, then contains)
        if ~isempty(nodeFiles) && i <= numel(fileIDs)
            j = find(strcmp(nodeFiles, fileIDs{i}), 1, 'first');
            if isempty(j)
                j = find(cellfun(@(c) ~isempty(c) && contains(c, fileIDs{i}), nodeFiles), 1, 'first');
            end
            if ~isempty(j), colIdxs(i) = j; continue; end
        end
        % (3) nearest time as last resort (limit 5 s)
        if ~isempty(nodeTimes)
            [dt, j] = min(abs(nodeTimes - double(eventTimes(i))));
            if ~isempty(dt) && dt < 5, colIdxs(i) = j; end
        end
    end
end

if all(isnan(colIdxs)), epochs = []; return, end

% ---- build epochs row-wise ----
for i = 1:nEv
    c = colIdxs(i);
    if isnan(c) || c < 1 || c > N_node, continue; end

    col = X(:,c);           % W_node x 1

    if alreadyEpoched
        % take full column and trim/pad to expected length
        L = min(numel(col), W_expected);
        epochs(i,1:L) = col(1:L).';
    else
        % if this code path is ever hit (rare for .stim), compute from event time
        % using Fs_node and epoch offset.
        t_start  = double(eventTimes(i)) + epoch.offset;
        idxStart = max(1, round(t_start*Fs_node)+1);
        idxEnd   = min(idxStart + W_expected - 1, numel(col));
        if idxStart <= idxEnd
            epochs(i,1:(idxEnd-idxStart+1)) = col(idxStart:idxEnd).';
        end
    end
end

if all(all(isnan(epochs))), epochs = []; end
end



%% ===== helper getScalarIfPossible (if you don't already have it) =====
function val = getScalarIfPossible(node, fieldName)
val = [];
if isempty(node) || ~isfield(node, fieldName)
    return;
end
try
    v = node.(fieldName);
    if iscell(v) && ~isempty(v), v = v{1}; end
    val = double(v);
    if numel(val) > 1, val = val(1); end
catch
    val = [];
end
end
%% 💾 Store Signal Data
function results = storeSignalData(results, mainField, subField, eventType, epochs)
if isempty(subField)
    if ~isfield(results, mainField), results.(mainField) = struct(); end
    results.(mainField).Raw = epochs;
    results.(mainField).Mean = mean(epochs, 1, 'omitnan');
    results.(mainField).StD = std(epochs, 0, 1, 'omitnan');
else
    if ~isfield(results, mainField), results.(mainField) = struct(); end
    if ~isfield(results.(mainField), subField), results.(mainField).(subField) = struct(); end
    results.(mainField).(subField).Raw = epochs;
    results.(mainField).(subField).Mean = mean(epochs, 1, 'omitnan');
    results.(mainField).(subField).StD = std(epochs, 0, 1, 'omitnan');
end
end

%% 🎯 Process OptoStim Events (2-of-3 rule on binarized whisk/force + pupil)
function [results] = processOptoEvents(fileIDs, eventTimes, EventData, epoch, tvec, W_epoch, AllSpecData, specFs)
results = struct();

% ---------- 1) Pull categorization signals (epochs) ----------
% binWhiskerAngle.stim  (0/1 already)
whiskMat = [];
if isfield(EventData,'binWhiskerAngle') && isfield(EventData.binWhiskerAngle,'stim')
    whiskMat = extractSignalEpochs(EventData.binWhiskerAngle.stim, 'NormData', ...
                                   fileIDs, eventTimes, epoch);
end

% binForceSensor.stim  (0/1 already)
forceMat = [];
if isfield(EventData,'binForceSensor') && isfield(EventData.binForceSensor,'stim')
    forceMat = extractSignalEpochs(EventData.binForceSensor.stim, 'NormData', ...
                                   fileIDs, eventTimes, epoch);
end

% Pupil zDiameter preferred -> Diameter
pupilMat = [];
if isfield(EventData,'Pupil')
    if isfield(EventData.Pupil,'zDiameter') && isfield(EventData.Pupil.zDiameter,'stim')
        pupilMat = extractSignalEpochs(EventData.Pupil.zDiameter.stim, 'NormData', ...
                                       fileIDs, eventTimes, epoch);
    elseif isfield(EventData.Pupil,'Diameter') && isfield(EventData.Pupil.Diameter,'stim')
        pupilMat = extractSignalEpochs(EventData.Pupil.Diameter.stim, 'NormData', ...
                                       fileIDs, eventTimes, epoch);
    end
end

% ---------- 2) Build category masks using 2-of-3 rule ----------
masks = categorizeOpto_2of3_bins(whiskMat, forceMat, pupilMat, tvec);
fprintf('    Categorization counts — PreActive:%d  PreInactive:%d  Inactive→Active:%d  Inactive:%d\n', ...
    sum(masks.PreActive), sum(masks.PreInactive), sum(masks.InactiveToActive), sum(masks.Inactive));

% ---------- 3) Materialize categories by calling processEvents once per mask ----------
optotypes = { ...
    'AllOptostim',       masks.AllOptostim; ...
    'PreActive',         masks.PreActive; ...
    'PreInactive',       masks.PreInactive; ...
    'InactiveToActive',  masks.InactiveToActive; ...
    'Inactive',          masks.Inactive ...
};

for i = 1:size(optotypes,1)
    typeName = optotypes{i,1};
    subMask  = optotypes{i,2};

    if isempty(subMask), continue; end
    idx = find(subMask);
    if isempty(idx), continue; end

    subFileIDs   = fileIDs(idx);
    subEventTime = eventTimes(idx);

    % 🔴 IMPORTANT: use 'stim' (the actual EventData node), NOT 'optostim'
    subResults = processEvents(subFileIDs, subEventTime, 'stim', ...
                               EventData, epoch, tvec, W_epoch, AllSpecData, specFs);

    % also keep the category file/time lists for traceability
    subResults.Files      = subFileIDs;
    subResults.EventTimes = subEventTime;
    subResults.timeVector = tvec;

    results.(typeName) = subResults;
    fprintf('    ✅ OptoStim.%s: %d events\n', typeName, numel(subEventTime));
end
end

%% Helper: safe window masks on any matrix width vs tvec
function [preMask, postMask] = local_window_masks_for(mat, tvec, preRange, postRange)
% Build logical masks along 2nd dimension of 'mat' using start/end of 'tvec'
% but scaled to the actual number of columns in 'mat' (size-safe).
T = size(mat, 2);
if T == 0
    preMask = false(1,0);
    postMask = false(1,0);
    return
end
tloc = linspace(tvec(1), tvec(end), T);
preMask  = tloc >= preRange(1)  & tloc <= preRange(2);
postMask = tloc >= postRange(1) & tloc <= postRange(2);
% Ensure non-empty masks (pick nearest column if needed)
if ~any(preMask)
    [~,ix] = min(abs(tloc - mean(preRange)));
    preMask = false(1,T); preMask(ix) = true;
end
if ~any(postMask)
    [~,ix] = min(abs(tloc - mean(postRange)));
    postMask = false(1,T); postMask(ix) = true;
end
end

%% Helper: 2-of-3 categorizer using binarized whisk/force + pupil (z)
function masks = categorizeOpto_2of3_bins(whiskBin, forceBin, pupilZ, tvec)
% Windows like your working script
preRange  = [-5, -0.5];
postRange = [ 0.5,  5];

nEvents = max([size(whiskBin,1), size(forceBin,1), size(pupilZ,1), 0]);
masks = struct();
masks.AllOptostim = true(nEvents,1);

% window masks for each matrix (size-safe)
if ~isempty(whiskBin), [wPreMask, wPostMask] = local_window_masks_for(whiskBin, tvec, preRange, postRange); else, wPreMask = []; wPostMask = []; end
if ~isempty(forceBin), [fPreMask, fPostMask] = local_window_masks_for(forceBin, tvec, preRange, postRange); else, fPreMask = []; fPostMask = []; end
if ~isempty(pupilZ),   [pPreMask, pPostMask] = local_window_masks_for(pupilZ,   tvec, preRange, postRange); else, pPreMask = []; pPostMask = []; end

% pupil threshold from pooled pre window (robust)
if isempty(pupilZ)
    pupilThr = 0;
else
    pAllPre = mean(pupilZ(:, pPreMask), 2, 'omitnan');
    pupilThr = mean(pAllPre, 'omitnan') + 0.25*std(pAllPre, 0, 'omitnan');
    if ~isfinite(pupilThr), pupilThr = 0; end
end

preActive  = false(nEvents,1);
postActive = false(nEvents,1);

for t = 1:nEvents
    w_pre  = ~isempty(whiskBin) && any(whiskBin(t, wPreMask)  > 0.5);
    f_pre  = ~isempty(forceBin) && any(forceBin(t, fPreMask)  > 0.5);
    p_pre  = ~isempty(pupilZ)   && (mean(pupilZ(t, pPreMask),  'omitnan') > pupilThr);

    w_post = ~isempty(whiskBin) && any(whiskBin(t, wPostMask) > 0.5);
    f_post = ~isempty(forceBin) && any(forceBin(t, fPostMask) > 0.5);
    p_post = ~isempty(pupilZ)   && (mean(pupilZ(t, pPostMask), 'omitnan') > pupilThr);

    preActive(t)  = (double(w_pre)  + double(f_pre)  + double(p_pre))  >= 2;
    postActive(t) = (double(w_post) + double(f_post) + double(p_post)) >= 2;
end

masks.PreActive        = preActive;
masks.PreInactive      = ~preActive;
masks.InactiveToActive = (~preActive) & postActive;
masks.Inactive         = (~preActive) & (~postActive);
end

%% 📊 Activity Matrices for OptoStim  (REPLACE THIS WHOLE FUNCTION)
function [whiskMat, forceMat, pupilMat] = getActivityMats(fileIDs, eventTimes, EventData, Fs, epoch, tvec) %#ok<INUSD>
% Use the binarized behavioral streams around OptoStim events from .stim nodes.
% Returns [nEvents x nSamples] matrices.

whiskMat = []; forceMat = []; pupilMat = [];

try
    % binWhiskerAngle.stim  (binary: 1 = whisking)
    if isfield(EventData,'binWhiskerAngle') && isfield(EventData.binWhiskerAngle,'stim')
        node = EventData.binWhiskerAngle.stim;
        dataField = pickDataField(node, {'NormData','data','normData','raw'});
        if ~isempty(dataField)
            whiskMat = extractSignalEpochs(node, dataField, fileIDs, eventTimes, Fs, epoch);
        end
    end

    % binForceSensor.stim   (binary: 1 = movement)
    if isfield(EventData,'binForceSensor') && isfield(EventData.binForceSensor,'stim')
        node = EventData.binForceSensor.stim;
        dataField = pickDataField(node, {'NormData','data','normData','raw'});
        if ~isempty(dataField)
            forceMat = extractSignalEpochs(node, dataField, fileIDs, eventTimes, Fs, epoch);
        end
    end

    % Pupil (optional; non-binary, useful as a tie-breaker)
    if isfield(EventData,'Pupil')
        if isfield(EventData.Pupil,'zDiameter') && isfield(EventData.Pupil.zDiameter,'stim')
            node = EventData.Pupil.zDiameter.stim;
            dataField = pickDataField(node, {'NormData','data','normData','raw'});
            if ~isempty(dataField)
                pupilMat = extractSignalEpochs(node, dataField, fileIDs, eventTimes, Fs, epoch);
            end
        elseif isfield(EventData.Pupil,'Diameter') && isfield(EventData.Pupil.Diameter,'stim')
            node = EventData.Pupil.Diameter.stim;
            dataField = pickDataField(node, {'NormData','data','normData','raw'});
            if ~isempty(dataField)
                pupilMat = extractSignalEpochs(node, dataField, fileIDs, eventTimes, Fs, epoch);
            end
        end
    end

catch
    % keep whatever was extracted
end
end

function fld = pickDataField(node, candidates)
fld = '';
for k = 1:numel(candidates)
    if isfield(node, candidates{k})
        fld = candidates{k}; return;
    end
end
end


function masks = categorizeOpto(whiskBin, forceBin, pupilZ, tvec)
% Use binarized whisk/force; pupil z optional. Size-safe vs tvec mismatches.

nEvents = max([size(whiskBin,1), size(forceBin,1), size(pupilZ,1)]);
masks = struct();
if nEvents == 0
    masks.AllOptostim = false(0,1);
    masks.PreActive = []; masks.PreInactive = [];
    masks.InactiveToActive = []; masks.Inactive = [];
    return
end
masks.AllOptostim = true(nEvents,1);

% desired windows in seconds
preR  = [-2.5 -0.5];
postR = [0 3];

% helper to compute binary pre/post flags safely
    function [preAny, postAny] = bin_flags(mat, thr)
        if isempty(mat)
            preAny = false(nEvents,1); postAny = false(nEvents,1); return
        end
        tloc = linspace(tvec(1), tvec(end), size(mat,2));
        preMask  = tloc >= preR(1)  & tloc <  preR(2);
        postMask = tloc >= postR(1) & tloc <= postR(2);
        if ~any(preMask),  preMask  = nearest_mask(tloc, mean(preR));  end
        if ~any(postMask), postMask = nearest_mask(tloc, mean(postR)); end
        preAny  = any(mat(:,preMask)  > thr, 2);
        postAny = any(mat(:,postMask) > thr, 2);
        % pad to nEvents if needed
        preAny(end+1:nEvents,1)  = false;
        postAny(end+1:nEvents,1) = false;
    end

% helper to compute pupil activity (mean z > 0.5)
    function [preAct, postAct] = pupil_flags(mat)
        if isempty(mat)
            preAct = false(nEvents,1); postAct = false(nEvents,1); return
        end
        tloc = linspace(tvec(1), tvec(end), size(mat,2));
        preMask  = tloc >= preR(1)  & tloc <  preR(2);
        postMask = tloc >= postR(1) & tloc <= postR(2);
        if ~any(preMask),  preMask  = nearest_mask(tloc, mean(preR));  end
        if ~any(postMask), postMask = nearest_mask(tloc, mean(postR)); end
        preAvg  = mean(mat(:,preMask),  2, 'omitnan');
        postAvg = mean(mat(:,postMask), 2, 'omitnan');
        preAct  = preAvg  > 0.5;
        postAct = postAvg > 0.5;
        preAct(end+1:nEvents,1)  = false;
        postAct(end+1:nEvents,1) = false;
    end

% compute flags
[wPre, wPost] = bin_flags(whiskBin, 0.5);
[fPre, fPost] = bin_flags(forceBin, 0.5);
[pPre, pPost] = pupil_flags(pupilZ);

preAny  = wPre | fPre | pPre;
postAny = wPost | fPost | pPost;

masks.PreActive        = preAny;
masks.PreInactive      = ~preAny;
masks.InactiveToActive = (~preAny) & postAny;
masks.Inactive         = (~preAny) & (~postAny);

% ------------- inner helper -------------
function m = nearest_mask(tloc, t0)
    [~,ix] = min(abs(tloc - t0));
    m = false(size(tloc)); m(ix) = true;
end
end

%% 🛠️ Utility Functions
function s = getScalar(x)
if iscell(x), x = x{1}; end
s = double(x);
if numel(s) > 1, s = s(1); end
end

function mask = getPuffMask(puffDistance)
mask = true(length(puffDistance), 1);
puffFirst = NaN(length(puffDistance), 1);
for i = 1:length(puffDistance)
    x = puffDistance{i};
    if ~isempty(x)
        puffFirst(i) = x(1);
    end
end
mask = puffFirst > 5 & ~isnan(puffFirst);
end
function stimCat = buildStimCatalog(EventData)
% buildStimCatalog - return struct with fields copied from EventData.CBV.P_NE.stim

% Make stimCat a scalar struct so dot-assignment is legal
stimCat = struct();  

if ~isfield(EventData.CBV.P_NE, 'stim'), return; end

baseStim = EventData.CBV.P_NE.stim;
stimCat.fileIDs = baseStim.fileIDs;
stimCat.eventTime = baseStim.eventTime;
stimCat.solenoidName = baseStim.solenoidName;
stimCat.isOpto = strcmpi(stimCat.solenoidName, 'OptoStim');
end

% function stimCat = buildStimCatalog(EventData)
% stimCat = struct('fileIDs', {}, 'eventTime', [], 'solenoidName', {}, 'isOpto', []);
% if ~isfield(EventData.CBV.P_NE, 'stim'), return; end
% 
% baseStim = EventData.CBV.P_NE.stim;
% stimCat.fileIDs = baseStim.fileIDs;
% stimCat.eventTime = baseStim.eventTime;
% stimCat.solenoidName = baseStim.solenoidName;
% stimCat.isOpto = strcmpi(stimCat.solenoidName, 'OptoStim');
% end

function [msSpec, F, T2] = averageSpec(fileIDs, eventTimes, preWin, postWin, AllSpecData, hemiField, specFs)
msSpec = []; F = []; T2 = (-preWin:(1/specFs):postWin);
holdZ = [];

for ee = 1:length(fileIDs)
    fileID = fileIDs{ee};
    match = [];
    for ff = 1:length(AllSpecData.(hemiField).fileIDs)
        if contains(AllSpecData.(hemiField).fileIDs{ff}, fileID)
            match = ff; break;
        end
    end
    if isempty(match), continue; end
    
    Sdat = AllSpecData.(hemiField).normS{match};
    F = AllSpecData.(hemiField).F{match};
    T = AllSpecData.(hemiField).T{match};

    evStart = round(eventTimes(ee) - preWin, 1);
    evEnd = round(eventTimes(ee) + postWin, 1);
    iStart = find(T >= evStart, 1, 'first');
    iEnd = find(T <= evEnd, 1, 'last');
    
    if isempty(iStart) || isempty(iEnd) || iEnd < iStart, continue; end
    
    Svals = Sdat(:, iStart:iEnd);
    baseCols = min(max(1, round(2 * specFs)), size(Svals, 2));
    if baseCols > 0
        base = mean(Svals(:, 1:baseCols), 2);
        holdZ = cat(3, holdZ, Svals - base);
    end
end

if ~isempty(holdZ)
    msSpec = mean(holdZ, 3);
end
end