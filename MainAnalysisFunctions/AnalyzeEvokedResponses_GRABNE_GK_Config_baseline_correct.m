function [AnalysisResults] = AnalyzeEvokedResponses_GRABNE_GK_Config_baseline_correct(animalID, rootFolder, AnalysisResults, firstHrs)
% AnalyzeEvokedResponses_GRABNE_GK_Config_baseline_correct
% - Event-type specific epoch/tvec
% - No second baseline subtraction for streams using NormData
% - Sensible spectrogram handling retained
% - Robust column matching across signals

%% 🎛️ MASTER CONFIGURATION
CONFIG = struct();
CONFIG.Stim.excludeOverlaps   = true;
CONFIG.Stim.debug             = true;
CONFIG.Whisk.durationFilter   = true;
CONFIG.Whisk.puffFilter       = false;
CONFIG.Whisk.excludeOverlaps  = true;
CONFIG.Whisk.debug            = true;
CONFIG.Movement.durationFilter = true;
CONFIG.Movement.puffFilter     = false;
CONFIG.Movement.excludeOverlaps= true;
CONFIG.Movement.debug          = true;
CONFIG.OptoStim.excludeOverlaps= false;
CONFIG.OptoStim.categorize     = true;
CONFIG.OptoStim.debug          = true;

%% Locate & Load Data
if firstHrs == "false"
    dataLocation = [rootFolder filesep animalID filesep 'CombinedImaging' filesep];
else
    dataLocation = [rootFolder filesep animalID filesep 'FirstHours' filesep];
end
cd(dataLocation);

evf = dir('*_EventData.mat');           assert(~isempty(evf), 'No EventData.mat found');
load(evf(1).name, '-mat');

mbf = dir('*_ManualBaselineFileList.mat');
ManualBaselineFileList = [];
if ~isempty(mbf), load(mbf(1).name, '-mat'); end

rbf = dir('*_RestingBaselines.mat');
if ~isempty(rbf), load(rbf(1).name, '-mat'); end

ssf = dir('*_AllSpecStructB.mat');      assert(~isempty(ssf), 'No AllSpecStructB.mat found');
load(ssf(1).name, '-mat');

%% Criteria/Types
WhiskDurations = { ...
    struct('name','ShortWhisks',        'durMin',0.5, 'durMax',2  ), ...
    struct('name','IntermediateWhisks', 'durMin',2,   'durMax',5  ), ...
    struct('name','LongWhisks',         'durMin',5,   'durMax',Inf) ...
};
MovementDurations = { ...
    struct('name','ShortMovement',      'durMin',2.5, 'durMax',5  ), ...
    struct('name','IntermediateMovement','durMin',5,  'durMax',10 ), ...
    struct('name','LongMovement',       'durMin',10,  'durMax',Inf) ...
};
StimTypes = {'LPadSol','RPadSol','AudSol'};
specSamplingRate = 10;

%% Build a simple stim catalog (optional)
stimCat = buildStimCatalog(EventData);
fprintf('📊 Stimulation catalog: %d total (%d OptoStim, %d regular)\n', ...
    length(stimCat.eventTime), sum(stimCat.isOpto), sum(~stimCat.isOpto));

%% Temp results collector
tempResults = struct();

%% ===== STIM =====
if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,'stim') && CONFIG.Stim.debug
    fprintf('\n⚡ === PROCESSING STIM ===\n');
    stimNode = EventData.CBV.P_NE.stim;

    for gg = 1:numel(StimTypes)
        critName = StimTypes{gg};
        keep = strcmpi(stimNode.solenoidName, critName);
        nRaw = sum(keep);
        fprintf('  🔍 %s: %d RAW events\n', critName, nRaw);
        if nRaw == 0, continue; end

        fileIDs    = stimNode.fileIDs(keep);
        eventTimes = stimNode.eventTime(keep);

        res = processEvents(fileIDs, eventTimes, 'stim', EventData, AllSpecData, specSamplingRate);
        res.stimType = critName;
        tempResults.Stim.(critName) = res;

        fprintf('  💾 %s: SAVED ✓\n', critName);
    end
end

%% ===== WHISK =====
if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,'whisk') && CONFIG.Whisk.debug
    fprintf('\n🧹 === PROCESSING WHISK ===\n');
    whiskNode = EventData.CBV.P_NE.whisk;

    for ww = 1:numel(WhiskDurations)
        wd = WhiskDurations{ww};
        mask = true(numel(whiskNode.eventTime),1);
        if CONFIG.Whisk.durationFilter
            mask = whiskNode.duration >= wd.durMin & whiskNode.duration < wd.durMax;
        end
        if CONFIG.Whisk.puffFilter && isfield(whiskNode,'puffDistance')
            mask = mask & getPuffMask(whiskNode.puffDistance);
        end
        fileIDs    = whiskNode.fileIDs(mask);
        eventTimes = whiskNode.eventTime(mask);

        res = processEvents(fileIDs, eventTimes, 'whisk', EventData, AllSpecData, specSamplingRate);
        res.durationLabel = wd.name;
        tempResults.Whisk.(wd.name) = res;
        fprintf('  📊 %s: %d events\n', wd.name, numel(eventTimes));
    end
end

%% ===== MOVEMENT =====
if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,'movement') && CONFIG.Movement.debug
    fprintf('\n🏃 === PROCESSING MOVEMENT ===\n');
    moveNode = EventData.CBV.P_NE.movement;

    for mm = 1:numel(MovementDurations)
        md = MovementDurations{mm};
        mask = true(numel(moveNode.eventTime),1);
        if CONFIG.Movement.durationFilter
            mask = moveNode.duration >= md.durMin & moveNode.duration < md.durMax;
        end
        if CONFIG.Movement.puffFilter && isfield(moveNode,'puffDistance')
            mask = mask & getPuffMask(moveNode.puffDistance);
        end
        fileIDs    = moveNode.fileIDs(mask);
        eventTimes = moveNode.eventTime(mask);

        res = processEvents(fileIDs, eventTimes, 'movement', EventData, AllSpecData, specSamplingRate);
        res.durationLabel = md.name;
        tempResults.Movement.(md.name) = res;
        fprintf('  📊 %s: %d events\n', md.name, numel(eventTimes));
    end
end

%% ===== OPTOSTIM (optional categories) =====
if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,'stim') && CONFIG.OptoStim.debug
    fprintf('\n🔦 === PROCESSING OPTOSTIM ===\n');
    stimNode = EventData.CBV.P_NE.stim;
    optoMask = strcmpi(stimNode.solenoidName,'OptoStim');
    nOpto = sum(optoMask);
    if nOpto > 0
        fileIDs    = stimNode.fileIDs(optoMask);
        eventTimes = stimNode.eventTime(optoMask);
        if CONFIG.OptoStim.categorize
            tempResults.OptoStim = processOptoEvents(fileIDs, eventTimes, EventData, AllSpecData, specSamplingRate);
        else
            simpleResults = processEvents(fileIDs, eventTimes, 'stim', EventData, AllSpecData, specSamplingRate);
            simpleResults.optoCategory = 'AllOptostim';
            tempResults.OptoStim.AllOptostim = simpleResults;
        end
        fprintf('  💾 OptoStim: SAVED ✓\n');
    end
end

%% Save to AnalysisResults
fprintf('\n💾 === SAVING RESULTS ===\n');
if ~isfield(AnalysisResults, animalID)
    AnalysisResults.(animalID) = tempResults;
else
    existing = AnalysisResults.(animalID);
    fn = fieldnames(tempResults);
    for k = 1:numel(fn)
        existing.(fn{k}) = tempResults.(fn{k});
    end
    AnalysisResults.(animalID) = existing;
end
cd(rootFolder);
if firstHrs == "false"
    save('AnalysisResults.mat','AnalysisResults','-v7.3');
else
    AnalysisResults_firstHrs = AnalysisResults; %#ok<NASGU>
    save('AnalysisResults_firstHrs.mat','AnalysisResults_firstHrs','-v7.3');
end
fprintf('✅ ANALYSIS COMPLETE for %s!\n', animalID);
end


%% ===== Core per-event processor (event-type specific epoch) =====
function [results] = processEvents(fileIDs, eventTimes, eventType, EventData, AllSpecData, specFs)

% Reference epoch & Fs from the CBV.P_NE node for this eventType
refNode = [];
if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,eventType)
    refNode = EventData.CBV.P_NE.(eventType);
else
    error('Missing EventData.CBV.P_NE.%s', eventType);
end
Fs_ref = getScalarIfPossible(refNode,'samplingRate'); if isempty(Fs_ref), Fs_ref = 30; end
ep_ref = refNode.epoch;
W_ref  = max(1, round(ep_ref.duration * Fs_ref) + 1);
tvec   = (0:(W_ref-1))/Fs_ref - ep_ref.offset;

results = struct();
results.Files      = fileIDs;
results.EventTimes = eventTimes;
results.timeVector = tvec;
results.eventType  = eventType;
results.count      = numel(eventTimes);

% Precompute a mapping of requested events -> reference node columns
masterIdxMap = mapToMasterColumns(refNode, eventTimes);

% Signal menu (main, sub, preferred data field search order)
signals = {
    'CBV',          'P_ACh',           {'NormData','data'};
    'CBV',          'P_NE',            {'NormData','data'};
    'GFP',          'P_ACh',           {'NormData','data'};
    'GFP',          'P_NE',            {'NormData','data'};
    'Pupil',        'Diameter',        {'NormData','data'};
    'Pupil',        'zDiameter',       {'NormData','data'};
    'binWhiskerAngle', [],             {'NormData','data'};
    'whiskerAngle',   [],              {'NormData','data'};
    'binForceSensor', [],              {'NormData','data'};
    'forceSensor',    [],              {'NormData','data'};
    'cortical_LH',  'gammaBandPower',  {'NormData','data'};
    'cortical_LH',  'gammaBandSignal', {'NormData','data'};
};

for s = 1:size(signals,1)
    mainField = signals{s,1};
    subField  = signals{s,2};
    candidates= signals{s,3};

    try
        % Locate the node for this signal/eventType
        if isempty(subField)
            ok = isfield(EventData,mainField) && isfield(EventData.(mainField),eventType);
            if ~ok, continue; end
            dataNode = EventData.(mainField).(eventType);
        else
            ok = isfield(EventData,mainField) && isfield(EventData.(mainField),subField) ...
              && isfield(EventData.(mainField).(subField),eventType);
            if ~ok, continue; end
            dataNode = EventData.(mainField).(subField).(eventType);
        end

        % Choose data field
        availableField = pickDataField(dataNode, candidates);
        if isempty(availableField), continue; end

        % Extract epochs (Row = event, Col = time)
        epochs = extractSignalEpochs(dataNode, availableField, fileIDs, eventTimes, ep_ref, masterIdxMap);

        if ~isempty(epochs)
            % IMPORTANT: do NOT re-baseline NormData (already resting-baseline corrected)
            isNorm = strcmpi(availableField,'NormData');
            if isNorm
                epochsZeroed = epochs;
                perEventBaseline = nan(size(epochs,1),1);
            else
                [epochsZeroed, perEventBaseline] = zeroToPreMean(epochs, tvec, [-7, -2]); %#ok<ASGLU>
            end

            results = storeSignalData(results, mainField, subField, eventType, epochs, epochsZeroed, perEventBaseline);

            sr = getScalarIfPossible(dataNode,'samplingRate'); if isempty(sr), sr = NaN; end
            tag = mainField; if ~isempty(subField), tag = [tag '.' subField]; end
            fprintf('    ✅ %s.%s : %dx%d (from %s @%g Hz)\n', tag, eventType, size(epochs,1), size(epochs,2), availableField, sr);
        end
    catch ME
        tag = mainField; if ~isempty(subField), tag = [tag '.' subField]; end
        fprintf('    ⚠️ Error %s.%s: %s\n', tag, eventType, ME.message);
    end
end

% Spectrogram (left cortex example, same windowing as before)
if exist('AllSpecData','var') && isfield(AllSpecData,'cortical_LH')
    try
        [msSpec,F,T2] = averageSpec(fileIDs, eventTimes, 15, 15, AllSpecData, 'cortical_LH', specFs);
        if ~isempty(msSpec)
            results.cortical_LH.LFP.corticalS_LH = msSpec;
            results.cortical_LH.LFP.T = T2;
            results.cortical_LH.LFP.F = F;
        end
    catch
        % ignore
    end
end
end


%% ===== Opto categorization path =====
function [results] = processOptoEvents(fileIDs, eventTimes, EventData, AllSpecData, specFs)
results = struct();

% Grab categorization signals around stim (binary whisk/force, plus pupil z)
whiskMat = []; forceMat = []; pupilMat = [];
if isfield(EventData,'binWhiskerAngle') && isfield(EventData.binWhiskerAngle,'stim')
    whiskMat = extractSignalEpochs(EventData.binWhiskerAngle.stim,'NormData',fileIDs,eventTimes,EventData.CBV.P_NE.stim.epoch);
end
if isfield(EventData,'binForceSensor') && isfield(EventData.binForceSensor,'stim')
    forceMat = extractSignalEpochs(EventData.binForceSensor.stim,'NormData',fileIDs,eventTimes,EventData.CBV.P_NE.stim.epoch);
end
if isfield(EventData,'Pupil')
    if isfield(EventData.Pupil,'zDiameter') && isfield(EventData.Pupil.zDiameter,'stim')
        pupilMat = extractSignalEpochs(EventData.Pupil.zDiameter.stim,'NormData',fileIDs,eventTimes,EventData.CBV.P_NE.stim.epoch);
    elseif isfield(EventData.Pupil,'Diameter') && isfield(EventData.Pupil.Diameter,'stim')
        pupilMat = extractSignalEpochs(EventData.Pupil.Diameter.stim,'NormData',fileIDs,eventTimes,EventData.CBV.P_NE.stim.epoch);
    end
end

% Build masks (2-of-3 rule) using size-safe windows
tvec = local_tvec_from_epoch(EventData.CBV.P_NE.stim.epoch, getScalarIfPossible(EventData.CBV.P_NE.stim,'samplingRate'));
masks = categorizeOpto_2of3_bins(whiskMat, forceMat, pupilMat, tvec);
fprintf('    Categorization — PreActive:%d  PreInactive:%d  Inactive→Active:%d  Inactive:%d\n', ...
    sum(masks.PreActive), sum(masks.PreInactive), sum(masks.InactiveToActive), sum(masks.Inactive));

optotypes = { ...
    'AllOptostim',       masks.AllOptostim; ...
    'PreActive',         masks.PreActive; ...
    'PreInactive',       masks.PreInactive; ...
    'InactiveToActive',  masks.InactiveToActive; ...
    'Inactive',          masks.Inactive ...
};

for i = 1:size(optotypes,1)
    nm  = optotypes{i,1};
    msk = optotypes{i,2};
    if isempty(msk), continue; end
    idx = find(msk); if isempty(idx), continue; end

    subFiles = fileIDs(idx);
    subTimes = eventTimes(idx);

    subRes = processEvents(subFiles, subTimes, 'stim', EventData, AllSpecData, specFs);
    subRes.Files      = subFiles;
    subRes.EventTimes = subTimes;
    subRes.timeVector = tvec;

    results.(nm) = subRes;
    fprintf('    ✅ OptoStim.%s: %d events\n', nm, numel(subTimes));
end
end


%% ===== Helpers =====
function masterIdxMap = mapToMasterColumns(refNode, eventTimes)
masterIdxMap = [];
try
    if ~isempty(refNode) && isfield(refNode,'eventTime') && ~isempty(refNode.eventTime)
        masterEv = double(refNode.eventTime(:));
        tol = 1e-3; % s
        masterIdxMap = nan(numel(eventTimes),1);
        for ii = 1:numel(eventTimes)
            d = abs(masterEv - double(eventTimes(ii)));
            j = find(d <= tol, 1, 'first');
            if ~isempty(j), masterIdxMap(ii) = j; end
        end
        if all(isnan(masterIdxMap)), masterIdxMap = []; end
    end
catch
    masterIdxMap = [];
end
end

function tvec = local_tvec_from_epoch(ep, Fs)
if isempty(Fs) || ~isfinite(Fs), Fs = 30; end
W = max(1, round(ep.duration * Fs) + 1);
tvec = (0:(W-1))/Fs - ep.offset;
end

function fld = pickDataField(node, candidates)
fld = '';
for k = 1:numel(candidates)
    if isfield(node, candidates{k}) && ~isempty(node.(candidates{k}))
        fld = candidates{k}; return;
    end
end
end

function epochs = extractSignalEpochs(dataNode, dataField, fileIDs, eventTimes, epoch_ref, masterIdxMap)
% Returns [nEvents x W_expected]; picks columns by (fileID,eventTime)
if nargin < 6, masterIdxMap = []; end
epochs = [];

if isempty(dataNode) || ~isfield(dataNode,dataField) || isempty(dataNode.(dataField))
    return
end

X = double(dataNode.(dataField));             % [W_node x N_node] expected
if ndims(X) ~= 2
    sz = size(X); X = reshape(X, sz(1), []);
end
[W_node, N_node] = size(X);
if W_node == 0 || N_node == 0, return, end

Fs_node = getScalarIfPossible(dataNode,'samplingRate'); if isempty(Fs_node), Fs_node = 30; end

% Use node's own epoch if it exists; else the provided reference
if isfield(dataNode,'epoch') && ~isempty(dataNode.epoch)
    epoch_use = dataNode.epoch;
else
    epoch_use = epoch_ref;
end

W_expected     = max(1, round(epoch_use.duration * Fs_node) + 1);
alreadyEpoched = isfield(dataNode,'epoch') || abs(W_node - W_expected) <= 2;

nodeTimes = []; nodeFiles = {};
if isfield(dataNode,'eventTime') && ~isempty(dataNode.eventTime)
    nodeTimes = double(dataNode.eventTime(:));
end
if isfield(dataNode,'fileIDs') && ~isempty(dataNode.fileIDs)
    nodeFiles = dataNode.fileIDs(:);
end

nEv = numel(eventTimes);
epochs = NaN(nEv, W_expected);

% Choose column indices
colIdxs = nan(nEv,1);

if ~isempty(masterIdxMap) && any(~isnan(masterIdxMap)) && max(masterIdxMap(~isnan(masterIdxMap))) <= N_node
    colIdxs = masterIdxMap;
else
    tol = max(1/Fs_node, 1e-3);
    for i = 1:nEv
        % time match
        if ~isempty(nodeTimes)
            d = abs(nodeTimes - double(eventTimes(i)));
            j = find(d <= tol, 1, 'first');
            if ~isempty(j), colIdxs(i) = j; continue; end
        end
        % fileID match
        if ~isempty(nodeFiles) && i <= numel(fileIDs)
            j = find(strcmp(nodeFiles, fileIDs{i}), 1, 'first');
            if isempty(j)
                j = find(cellfun(@(c) ~isempty(c) && contains(c, fileIDs{i}), nodeFiles), 1, 'first');
            end
            if ~isempty(j), colIdxs(i) = j; continue; end
        end
        % nearest time (cap 5 s)
        if ~isempty(nodeTimes)
            [dt, j] = min(abs(nodeTimes - double(eventTimes(i))));
            if ~isempty(dt) && dt < 5, colIdxs(i) = j; end
        end
    end
end

if all(isnan(colIdxs)), epochs = []; return, end

% Materialize epochs
for i = 1:nEv
    c = colIdxs(i);
    if isnan(c) || c < 1 || c > N_node, continue; end
    col = X(:,c);   % [W_node x 1]
    if alreadyEpoched
        L = min(numel(col), W_expected);
        epochs(i,1:L) = col(1:L).';
    else
        % Rare path (raw stream): compute from continuous data & epoch
        t_start  = double(eventTimes(i)) + epoch_use.offset;
        idxStart = max(1, round(t_start*Fs_node)+1);
        idxEnd   = min(idxStart + W_expected - 1, numel(col));
        if idxStart <= idxEnd
            epochs(i,1:(idxEnd-idxStart+1)) = col(idxStart:idxEnd).';
        end
    end
end

if all(all(isnan(epochs))), epochs = []; end
end

function val = getScalarIfPossible(node, fieldName)
val = [];
if isempty(node) || ~isfield(node, fieldName), return; end
try
    v = node.(fieldName);
    if iscell(v) && ~isempty(v), v = v{1}; end
    val = double(v);
    if numel(val) > 1, val = val(1); end
catch
    val = [];
end
end

function results = storeSignalData(results, mainField, subField, eventType, epochsRaw, epochsZeroed, perEventBaseline)
% Writes fields under results.(mainField).(subField)
if nargin < 6 || isempty(epochsZeroed), epochsZeroed = epochsRaw; end
if nargin < 7, perEventBaseline = mean(epochsRaw,2,'omitnan'); end

MeanZeroed = mean(epochsZeroed,1,'omitnan');
StDZeroed  = std(epochsZeroed,0,1,'omitnan');
MeanRaw    = mean(epochsRaw,1,'omitnan');
StDRaw     = std(epochsRaw,0,1,'omitnan');

if isempty(subField)
    if ~isfield(results, mainField), results.(mainField) = struct(); end
    results.(mainField).Raw           = epochsRaw;
    results.(mainField).Zeroed        = epochsZeroed;
    results.(mainField).BaselineUsed  = perEventBaseline;
    results.(mainField).Mean          = MeanZeroed;
    results.(mainField).StD           = StDZeroed;
    results.(mainField).MeanRaw       = MeanRaw;
    results.(mainField).StDRaw        = StDRaw;
else
    if ~isfield(results, mainField), results.(mainField) = struct(); end
    if ~isfield(results.(mainField), subField), results.(mainField).(subField) = struct(); end
    results.(mainField).(subField).Raw           = epochsRaw;
    results.(mainField).(subField).Zeroed        = epochsZeroed;
    results.(mainField).(subField).BaselineUsed  = perEventBaseline;
    results.(mainField).(subField).Mean          = MeanZeroed;
    results.(mainField).(subField).StD           = StDZeroed;
    results.(mainField).(subField).MeanRaw       = MeanRaw;
    results.(mainField).(subField).StDRaw        = StDRaw;
end
end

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
    evEnd   = round(eventTimes(ee) + postWin, 1);
    iStart  = find(T >= evStart, 1, 'first');
    iEnd    = find(T <= evEnd,   1, 'last');

    if isempty(iStart) || isempty(iEnd) || iEnd < iStart, continue; end

    Svals   = Sdat(:, iStart:iEnd);
    baseCols= min(max(1, round(2 * specFs)), size(Svals,2));
    if baseCols > 0
        base = mean(Svals(:,1:baseCols),2);
        holdZ = cat(3, holdZ, Svals - base);
    end
end

if ~isempty(holdZ)
    msSpec = mean(holdZ, 3);
end
end

function [epochsZeroed, perEventBaseline] = zeroToPreMean(epochs, tvec, preWin)
epochsZeroed = epochs;
perEventBaseline = NaN(size(epochs,1),1);
if isempty(epochs) || isempty(tvec) || size(epochs,2) == 0, return; end

W = size(epochs,2);
tloc = linspace(tvec(1), tvec(end), W);
mask = tloc >= preWin(1) & tloc <= preWin(2);
if ~any(mask)
    [~,ix] = min(abs(tloc - mean(preWin)));
    mask = false(1,W); mask(ix) = true;
end
perEventBaseline = mean(epochs(:,mask), 2, 'omitnan');
epochsZeroed = epochs - perEventBaseline;
end

function mask = getPuffMask(puffDistance)
mask = true(length(puffDistance),1);
puffFirst = NaN(length(puffDistance),1);
for i = 1:length(puffDistance)
    x = puffDistance{i};
    if ~isempty(x), puffFirst(i) = x(1); end
end
mask = puffFirst > 5 & ~isnan(puffFirst);
end

function stimCat = buildStimCatalog(EventData)
stimCat = struct();
if ~isfield(EventData,'CBV') || ~isfield(EventData.CBV,'P_NE') || ~isfield(EventData.CBV.P_NE,'stim')
    stimCat.fileIDs = {}; stimCat.eventTime = []; stimCat.solenoidName = {}; stimCat.isOpto = [];
    return
end
baseStim = EventData.CBV.P_NE.stim;
stimCat.fileIDs     = baseStim.fileIDs;
stimCat.eventTime   = baseStim.eventTime;
stimCat.solenoidName= baseStim.solenoidName;
stimCat.isOpto      = strcmpi(stimCat.solenoidName,'OptoStim');
end

function [preMask, postMask] = local_window_masks_for(mat, tvec, preRange, postRange)
T = size(mat,2);
if T == 0
    preMask = false(1,0); postMask = false(1,0); return
end
tloc = linspace(tvec(1), tvec(end), T);
preMask  = tloc >= preRange(1)  & tloc <= preRange(2);
postMask = tloc >= postRange(1) & tloc <= postRange(2);
if ~any(preMask),  [~,ix] = min(abs(tloc - mean(preRange)));  preMask = false(1,T);  preMask(ix) = true;  end
if ~any(postMask), [~,ix] = min(abs(tloc - mean(postRange))); postMask = false(1,T); postMask(ix) = true; end
end

function masks = categorizeOpto_2of3_bins(whiskBin, forceBin, pupilZ, tvec)
preRange  = [-5, -0.5];
postRange = [ 0.5,  5];

nEvents = max([size(whiskBin,1), size(forceBin,1), size(pupilZ,1), 0]);
masks = struct();
masks.AllOptostim = true(nEvents,1);

if ~isempty(whiskBin), [wPreMask, wPostMask] = local_window_masks_for(whiskBin, tvec, preRange, postRange); else, wPreMask = []; wPostMask = []; end
if ~isempty(forceBin), [fPreMask, fPostMask] = local_window_masks_for(forceBin, tvec, preRange, postRange); else, fPreMask = []; fPostMask = []; end
if ~isempty(pupilZ),   [pPreMask, pPostMask] = local_window_masks_for(pupilZ,   tvec, preRange, postRange); else, pPreMask = []; pPostMask = []; end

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
