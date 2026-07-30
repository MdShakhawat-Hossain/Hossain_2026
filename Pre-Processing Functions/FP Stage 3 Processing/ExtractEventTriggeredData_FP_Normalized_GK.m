function EventData = ExtractEventTriggeredData_FP_Normalized_GK(procdataFiles, dataTypes, RestingBaselines, baselineType, varargin)
% ExtractEventTriggeredData_FP_Normalized
% Extracts event-triggered data from ProcData files, normalizes by per-day baselines,
% and organizes into EventData struct with epochs [-15,+15]s.
% - Handles stimulation: 'stim' (LPadSol, RPadSol, AudSol), 'optostim' (OptoStim).
% - Processes all behaviors (whisk, movement, stim, optostim); skips files only if no behaviors.
% - Input: procdataFiles (char array), dataTypes (cell or string), RestingBaselines (struct), baselineType (string)
% - Output: EventData struct with [W x nEvt x C] double arrays per dataType/behavior

% Parse options
opt.force = false;
opt.incremental = false;
if ~isempty(varargin)
    for k = 1:2:numel(varargin)
        opt.(lower(varargin{k})) = varargin{k+1};
    end
end
if ~iscell(dataTypes), dataTypes = {dataTypes}; end

% Initialize
firstFile = strtrim(procdataFiles(1,:));
[animal, ~, ~] = GetFileInfo_FP(firstFile);
evtMat = [animal '_EventData.mat'];
EventData = struct();
if isfile(evtMat) && ~opt.force
    S = load(evtMat, 'EventData');
    if isfield(S, 'EventData'), EventData = S.EventData; end
end
epoch.duration = 30; % seconds
epoch.offset = 15;   % seconds

nFiles = size(procdataFiles, 1);
fprintf('Extracting + normalizing for %d files...\n', nFiles);

% Main loop over files
for i = 1:nFiles
    f = strtrim(procdataFiles(i,:));
    if ~isfile(f)
        warning('File not found: %s. Skipping.', f);
        continue
    end
    L = load(f, 'ProcData');
    if ~isfield(L, 'ProcData'), continue; end
    P = L.ProcData;
    if ~isfield(P, 'flags') || isEmpty(P.flags), continue; end

    % Copy flags
    flags = P.flags;

    % Split stim into stim/optostim if 'stim' exists and has solenoidName
    if isfield(flags, 'stim') && isfield(flags.stim, 'solenoidName') && ~isEmpty(flags.stim.solenoidName)
        names = cellstr(flags.stim.solenoidName);
        hasWhiskerStim = any(ismember(lower(names), {'lpadsol', 'rpadsol', 'audsol'}));
        hasOptoStim = any(ismember(lower(names), {'optostim'}));
        
        if hasWhiskerStim
            mask_allowed = ismember(lower(names), {'lpadsol', 'rpadsol', 'audsol'});
            flags.stim = subsetStruct(flags.stim, mask_allowed);
        end
        if hasOptoStim
            mask_opto = ismember(lower(names), {'optostim'});
            flags.optostim = subsetStruct(flags.stim, mask_opto);
        end
        if ~hasWhiskerStim && ~hasOptoStim
            % Remove 'stim' if no valid types
            flags = rmfield(flags, 'stim');
        end
    end

    % Get all behavior fields (including whisk, movement, stim, optostim)
    behaviorFields = fieldnames(flags);
    if isEmpty(behaviorFields)
        fprintf('  [%d/%d] %s: No behaviors found. Skipping.\n', i, nFiles, f);
        continue
    end
    behaviorFields = behaviorFields(1:min(4, numel(behaviorFields)));

    [~, fileDate, fileID] = GetFileInfo_FP(f);
    dayStr = ConvertDate_FP(fileDate);
    Fs = double(P.notes.dsFs);
    T = double(P.notes.trialDuration_sec);

    fprintf('  [%d/%d] %s (%s) behaviors=%d Fs=%.2f\n', i, nFiles, fileID, dayStr, numel(behaviorFields), Fs);

    % Skip if file already processed and not forcing
    if ~opt.force && isFileInEventData(EventData, dataTypes, behaviorFields, fileID)
        continue
    end

    % Process each dataType
    for a = 1:numel(dataTypes)
        dataType = dataTypes{a};
        if strcmp(dataType, 'EMG')
            subTypes = {'emg', 'emgSignal'};
        elseif ismember(dataType, {'CBV', 'GFP', 'Isos'})
            subTypes = {'Z_ACh', 'Z_NE', 'P_ACh', 'P_NE', 'P_ACh_E', 'P_NE_E'};
        elseif strcmp(dataType, 'Pupil')
            subTypes = {'Diameter', 'zDiameter'};
        elseif ismember(dataType, {'binWhiskerAngle', 'whiskerAngle', 'binForceSensor', 'forceSensor'})
            subTypes = {'direct'};
        else
            subTypes = {'deltaBandPower', 'thetaBandPower', 'alphaBandPower', 'betaBandPower', ...
                        'gammaBandPower', 'corticalPower', 'deltaBandSignal', 'thetaBandSignal', ...
                        'alphaBandSignal', 'betaBandSignal', 'gammaBandSignal', 'corticalSignal'};
        end

        % Process each subType and behavior
        for s = 1:numel(subTypes)
            sDT = subTypes{s};
            baseMap = makeBaselineMap(RestingBaselines, baselineType, dataType, sDT);

            for d = 1:numel(behaviorFields)
                behavior = behaviorFields{d};
                if ~isfield(flags, behavior) || ~isfield(flags.(behavior), 'eventTime') || isEmpty(flags.(behavior).eventTime)
                    continue
                end

                % Pull signal
                try
                    if strcmp(sDT, 'direct')
                        signal = P.data.(dataType);
                    else
                        signal = P.data.(dataType).(sDT);
                    end
                catch
                    continue
                end
                if isEmpty(signal), continue; end

                % Extract epochs
                [chunkdata, evFilter] = ExtractBehavioralData(P, epoch, behavior, signal);
                if isEmpty(chunkdata), continue; end

                % Build leaf
                leaf = struct();
                subF = fieldnames(flags.(behavior));
                for f = 1:numel(subF)
                    vals = flags.(behavior).(subF{f});
                    try
                        leaf.(subF{f}) = vals(evFilter,:)';
                    catch
                        try
                            leaf.(subF{f}) = vals(evFilter)';
                        catch
                            leaf.(subF{f}) = vals;
                        end
                    end
                end
                nE = sum(evFilter);
                leaf.fileIDs = repmat({fileID}, nE, 1);
                leaf.fileDates = repmat({dayStr}, nE, 1);
                leaf.data = double(chunkdata);
                leaf.samplingRate = Fs;
                leaf.trialDuration_sec = T;
                leaf.epoch = epoch;
                leaf.NormData = normalizeBlock(leaf.data, leaf.fileDates, dataType, baseMap);

                % Merge into EventData
                if strcmp(sDT, 'direct')
                    if ~isfield(EventData, dataType), EventData.(dataType) = struct(); end
                    EventData.(dataType).(behavior) = mergeLeaf(EventData.(dataType), behavior, leaf);
                else
                    if ~isfield(EventData, dataType), EventData.(dataType) = struct(); end
                    if ~isfield(EventData.(dataType), sDT), EventData.(dataType).(sDT) = struct(); end
                    EventData.(dataType).(sDT).(behavior) = mergeLeaf(EventData.(dataType).(sDT), behavior, leaf);
                end

                % Incremental save
                if opt.incremental
                    save(evtMat, 'EventData', '-v7.3', '-append');
                end
            end
        end
    end
end

% Final save
save(evtMat, 'EventData', '-v7.3');
end

% Helper Functions
function tf = isEmpty(x)
% Robust emptiness check for various types
if iscell(x) || isstring(x) || ischar(x) || isnumeric(x) || islogical(x)
    tf = isempty(x);
elseif isstruct(x)
    tf = numel(fieldnames(x)) == 0;
else
    try
        tf = isempty(x);
    catch
        tf = false;
    end
end
end

function S2 = subsetStruct(S, mask)
% Subset struct fields by logical mask
S2 = struct();
if isEmpty(S) || isEmpty(mask), return; end
fns = fieldnames(S);
for k = 1:numel(fns)
    v = S.(fns{k});
    try
        S2.(fns{k}) = v(mask,:);
    catch
        try
            S2.(fns{k}) = v(mask);
        catch
            S2.(fns{k}) = v;
        end
    end
end
end

function [chunkdata, evFilter] = ExtractBehavioralData(data, epoch, behavior, signal)
% Extracts epochs around behavioral events (unchanged from original)
eventTime = data.flags.(behavior).eventTime;
trialDuration = data.notes.trialDuration_sec;
samplingRate = data.notes.dsFs;
if isEmpty(eventTime), chunkdata = []; evFilter = []; return; end
if isvector(signal), signal = signal(:)'; end
rows = size(signal, 1);
cols = size(signal, 2);
expected = max(1, round(samplingRate * trialDuration));
if abs(cols - expected) <= abs(rows - expected)
    if rows > cols, signal = signal'; end
else
    signal = signal';
end
[C, Tlen] = size(signal);

allStarts = eventTime - epoch.offset;
allEnds = allStarts + epoch.duration;
evFilter = (allStarts > 0) & (round(allEnds) < trialDuration);
if ~any(evFilter), chunkdata = []; return; end

starts = max(ceil(allStarts(evFilter) * samplingRate), 1);
win = round(epoch.duration * samplingRate);
nEvt = numel(starts);
W = win + 1;
chunkdata = zeros(W, nEvt, C, 'double');

for k = 1:nEvt
    t0 = starts(k);
    t1 = min(t0 + win, Tlen);
    idx = t0:t1;
    slice = signal(:, idx);
    wK = numel(idx);
    chunkdata(1:wK, k, :) = permute(double(slice), [2 3 1]);
end
end

function baseMap = makeBaselineMap(RB, baselineType, dataType, subName)
% Create baseline map for normalization
baseMap.days = {}; baseMap.mu = []; baseMap.sd = [];
if ~isstruct(RB) || ~isfield(RB, baselineType), return; end
RBnode = RB.(baselineType);

if isfield(RBnode, dataType) && isfield(RBnode.(dataType), subName)
    D = RBnode.(dataType).(subName);
    dn = fieldnames(D);
    mu = zeros(numel(dn), 1);
    sd = ones(numel(dn), 1);
    for k = 1:numel(dn)
        mu(k) = safeField(D.(dn{k}), 'mean', 0);
        sd(k) = safeField(D.(dn{k}), 'std', 1);
        if ~isfinite(sd(k)) || sd(k) == 0, sd(k) = 1; end
    end
    baseMap.days = dn(:);
    baseMap.mu = double(mu);
    baseMap.sd = double(sd);
    return
end

if strcmp(subName, 'direct') && isfield(RBnode, dataType)
    D = RBnode.(dataType);
    dn = fieldnames(D);
    mu = []; sd = []; days = {};
    for k = 1:numel(dn)
        if ~isstruct(D.(dn{k})), continue; end
        m = safeField(D.(dn{k}), 'mean', NaN);
        s = safeField(D.(dn{k}), 'std', NaN);
        if ~isnan(m) && ~isnan(s)
            days{end+1} = dn{k};
            if ~isfinite(s) || s == 0, s = 1; end
            mu(end+1, 1) = m;
            sd(end+1, 1) = s;
        end
    end
    baseMap.days = days(:);
    baseMap.mu = double(mu);
    baseMap.sd = double(sd);
end
end

function NormBlock = normalizeBlock(block, fileDates, dataType, baseMap)
% Normalize data block using baseline map
if isEmpty(block), NormBlock = block; return; end
doZ = any(strcmpi(dataType, {'CBV', 'GFP', 'Isos'}));
fileDates = cellstr(fileDates(:));
nE = size(block, 2);
fileDates = fileDates(1:min(numel(fileDates), nE));
fileDates(numel(fileDates)+1:nE) = {''};
notEmpty = ~cellfun(@isempty, fileDates);
daysHere = unique(fileDates(notEmpty), 'stable');

NormBlock = block;
for u = 1:numel(daysHere)
    day = daysHere{u};
    [ok, mu, sd] = lookupBase(baseMap, day);
    if ~ok, continue; end
    idx = strcmp(fileDates, day);
    if doZ
        NormBlock(:, idx, :) = (NormBlock(:, idx, :) - mu) ./ sd;
    else
        if mu == 0 || ~isfinite(mu), mu = 1; end
        NormBlock(:, idx, :) = NormBlock(:, idx, :) ./ mu - 1;
    end
end
end

function [ok, mu, sd] = lookupBase(baseMap, day)
% Lookup baseline values for a day
ok = false; mu = 0; sd = 1;
if isEmpty(baseMap.days), return; end
[tf, loc] = ismember(day, baseMap.days);
if tf && loc > 0
    ok = true;
    mu = baseMap.mu(loc);
    sd = baseMap.sd(loc);
end
end

function v = safeField(S, nm, df)
% Safely access struct field with default
if isfield(S, nm) && ~isEmpty(S.(nm))
    v = S.(nm);
else
    v = df;
end
end

function L = mergeLeaf(parent, behavior, leaf)
% Merge leaf into parent struct
if ~isfield(parent, behavior) || isEmpty(parent.(behavior))
    L = leaf;
    return
end
L = parent.(behavior);
fns = fieldnames(leaf);
for k = 1:numel(fns)
    f = fns{k};
    if ismember(f, {'data', 'NormData'})
        if isfield(L, f), L.(f) = cat(2, L.(f), leaf.(f)); else, L.(f) = leaf.(f); end
    elseif ismember(f, {'fileIDs', 'fileDates'})
        if isfield(L, f), L.(f) = [L.(f); leaf.(f)]; else, L.(f) = leaf.(f); end
    elseif ismember(f, {'eventTime', 'duration', 'whiskscore_pre', 'whiskscore_post', ...
                        'movementscore_pre', 'movementscore_post', 'puffdistance'})
        if isfield(L, f) && isnumeric(L.(f)) && isnumeric(leaf.(f))
            L.(f) = [L.(f)(:); leaf.(f)(:)];
        elseif isfield(L, f)
            L.(f) = [L.(f)(:); leaf.(f)(:)];
        else
            L.(f) = leaf.(f);
        end
    elseif ismember(f, {'samplingRate', 'trialDuration_sec', 'epoch'})
        if ~isfield(L, f), L.(f) = leaf.(f); end
    else
        if isfield(L, f), L.(f) = [L.(f)(:); leaf.(f)(:)]; else, L.(f) = leaf.(f); end
    end
end
end

function tf = isFileInEventData(EventData, dataTypes, behaviorFields, fileID)
% Check if fileID exists in EventData
tf = false;
if isEmpty(EventData), return; end
for d = 1:numel(dataTypes)
    dType = dataTypes{d};
    if ~isfield(EventData, dType), continue; end
    lvl2 = fieldnames(EventData.(dType));
    for i = 1:numel(lvl2)
        nm = lvl2{i};
        if ismember(nm, behaviorFields) && isfield(EventData.(dType).(nm), 'fileIDs')
            if any(strcmp(EventData.(dType).(nm).fileIDs, fileID)), tf = true; return; end
        elseif isstruct(EventData.(dType).(nm))
            behs = fieldnames(EventData.(dType).(nm));
            for b = 1:numel(behs)
                if isfield(EventData.(dType).(nm).(behs{b}), 'fileIDs')
                    if any(strcmp(EventData.(dType).(nm).(behs{b}).fileIDs, fileID)), tf = true; return; end
                end
            end
        end
    end
end
end