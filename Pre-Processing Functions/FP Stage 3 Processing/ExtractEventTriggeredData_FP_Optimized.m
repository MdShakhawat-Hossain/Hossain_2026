function EventData = ExtractEventTriggeredData_FP_Optimized(procdataFiles, dataTypes, varargin)
% ExtractEventTriggeredData_FP_Optimized
% Fast, single-pass extractor for EventData with robust orientation,
% clamping, single-precision, and optional incremental saving.
%
% Options (name/value):
%   'force'        : false (skip files already present), true (rebuild)
%   'incremental'  : false (save once), true (append each file)
%
% Keeps your EventData schema the same:
%   chunkdata size = [samples x events x channels]

% ---------------- options ----------------
opt.force       = false;
opt.incremental = false;
if ~isempty(varargin)
    for k = 1:2:numel(varargin)
        opt.(lower(varargin{k})) = varargin{k+1};
    end
end
if ~iscell(dataTypes), dataTypes = {dataTypes}; end

% ---------------- prep -------------------
firstFile = strtrim(procdataFiles(1,:));
[animal, ~, ~] = GetFileInfo_FP(firstFile);
evtMat = [animal '_EventData.mat'];

EventData = struct();
if isfile(evtMat)
    S = load(evtMat,'EventData');
    if isfield(S,'EventData'), EventData = S.EventData; end
end

% Epoch settings (unchanged)
epoch.duration = 30;   % seconds
epoch.offset   = 15;   % seconds

nFiles = size(procdataFiles,1);
fprintf('[EventData] Extracting event-triggered data for %d files...\n', nFiles);

for i = 1:nFiles
    f = strtrim(procdataFiles(i,:));
    if ~isfile(f)
        warning('File not found: %s. Skipping.', f);
        continue
    end

    L = load(f,'ProcData');
    if ~isfield(L,'ProcData'), continue; end
    P = L.ProcData;

    if ~isfield(P,'flags') || isempty(P.flags)
        continue
    end
    behaviorFields = fieldnames(P.flags);
    if isempty(behaviorFields), continue; end
    behaviorFields = behaviorFields(1:min(4,numel(behaviorFields)));

    [~, fileDate, fileID] = GetFileInfo_FP(f);
    dayStr = ConvertDate_FP(fileDate);
    Fs     = P.notes.dsFs;
    T      = P.notes.trialDuration_sec;

    fprintf('  [%d/%d] %s (%s) behaviors=%d Fs=%.2f\n', i, nFiles, fileID, dayStr, numel(behaviorFields), Fs);

    % skip file if already present and not forcing
    if ~opt.force && filePresentForAny(EventData, dataTypes, behaviorFields, fileID)
        continue
    end

    % --------------- all requested dataTypes while P is loaded ---------------
    for a = 1:numel(dataTypes)
        dataType = dataTypes{a};

        if strcmp(dataType,'EMG')
            subTypes = {'emg','emgSignal'};
        elseif ismember(dataType,{'CBV','GFP','Isos'})
            subTypes = {'Z_ACh','Z_NE','P_ACh','P_NE'};
        elseif strcmp(dataType,'Pupil')
            subTypes = {'Diameter','zDiameter'};
        elseif ismember(dataType,{'binWhiskerAngle','whiskerAngle','binForceSensor','forceSensor'})
            subTypes = {'direct'};
        else
            subTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower', ...
                        'corticalPower','deltaBandSignal','thetaBandSignal','alphaBandSignal', ...
                        'betaBandSignal','gammaBandSignal','corticalSignal'};
        end

        % This file's contribution for this dataType
        NewPart = struct();

        for s = 1:numel(subTypes)
            sDT = subTypes{s};

            for d = 1:numel(behaviorFields)
                behavior = behaviorFields{d};

                % signal for (dataType,sDT)
                [signal, ok] = getSignalEvent(P, dataType, sDT);
                if ~ok || isempty(signal), continue; end

                % Extract epochs (robust orientation + clamping + single)
                eTime = P.flags.(behavior).eventTime;
                [chunkdata, evFilter] = extractEpochsClamped(eTime, epoch, T, Fs, signal);

                if isempty(chunkdata), continue; end

                % leaf struct
                leaf = buildBehaviorLeaf(P, behavior, evFilter, chunkdata, fileID, dayStr, Fs, T, epoch);

                % place into NewPart
                if ~isfield(NewPart, dataType), NewPart.(dataType) = struct(); end
                if strcmp(sDT,'direct')
                    NewPart.(dataType).(behavior) = mergeBehaviorLeaf(getSafe(NewPart.(dataType), behavior), leaf);
                else
                    if ~isfield(NewPart.(dataType), sDT), NewPart.(dataType).(sDT) = struct(); end
                    NewPart.(dataType).(sDT).(behavior) = mergeBehaviorLeaf(getSafe(NewPart.(dataType).(sDT), behavior), leaf);
                end
            end
        end

        % merge this file’s contribution into EventData
        if ~isempty(fieldnames(NewPart))
            EventData = mergeEventData(EventData, NewPart);
            if opt.incremental
                fastsave_nocomp(evtMat, 'EventData', EventData, 'overwrite');
            end
        end
    end
end

% final save
fastsave_nocomp(evtMat, 'EventData', EventData, 'overwrite');
end

% ===================== helpers (EVENT) =====================

function [signal, ok] = getSignalEvent(P, dataType, sDT)
ok = true;
try
    if strcmp(sDT,'direct')
        signal = P.data.(dataType);
    elseif ismember(dataType,{'CBV','GFP','Isos'})
        signal = P.data.(dataType).(sDT);  % [T x C] or [C x T] unknown
    else
        signal = P.data.(dataType).(sDT);
    end
catch
    signal = [];
    ok = false;
end
end

function [chunkdata, evFilter] = extractEpochsClamped(eTime, epoch, trialDuration, Fs, signal)
% Ensure [C x T]
sig = signal;
if isvector(sig), sig = sig(:)'; end
rows = size(sig,1); cols = size(sig,2);
expected = max(1, round(Fs*trialDuration));

% try to infer time dim
if abs(cols - expected) <= abs(rows - expected)
    % likely cols=time
    if rows > cols, sig = sig.'; end
else
    % likely rows=time
    sig = sig.';
end
[C, Tlen] = size(sig);

% valid events inside trial
allStarts = eTime - epoch.offset;
allEnds   = allStarts + epoch.duration;
evFilter  = (allStarts > 0) & (round(allEnds) < trialDuration);
if ~any(evFilter)
    chunkdata = [];
    return
end

starts = max(ceil(allStarts(evFilter)*Fs), 1);
win    = round(epoch.duration*Fs);

nEvt = numel(starts);
chunkdata = zeros(win + 1, nEvt, C, 'single');

for k = 1:nEvt
    t0 = starts(k);
    t1 = min(t0 + win, Tlen);
    idx = t0:t1;
    slice = sig(:, idx);                            % [C x W]
    chunkdata(1:numel(idx), k, :) = permute(single(slice), [2 3 1]); % [W x 1 x C]
end
end

function leaf = buildBehaviorLeaf(P, behavior, evFilter, chunkdata, fileID, dayStr, Fs, T, epoch)
leaf = struct();
subF = fieldnames(P.flags.(behavior));
for s = 1:numel(subF)
    f = subF{s};
    vals = P.flags.(behavior).(f);
    try
        leaf.(f) = vals(evFilter,:)';
    catch
        leaf.(f) = vals(evFilter)';
    end
end
leaf.fileIDs           = repmat({fileID}, 1, sum(evFilter));
leaf.fileDates         = repmat({dayStr}, 1, sum(evFilter));
leaf.data              = {chunkdata};         % keep cell, we append later
leaf.samplingRate      = {Fs};
leaf.trialDuration_sec = {T};
leaf.epoch             = epoch;
end

function L = mergeBehaviorLeaf(L, R)
% Append R into L for all fields; 'data' is cell-concatenated

    % ---- Robust guards (minimal additions) ----
    if isempty(L), L = R; return; end
    if isempty(R), return; end

    % If R is not a struct, degrade gracefully (no fieldnames on R)
    if ~isstruct(R)
        if ~isstruct(L)
            % Both are leaf-like → concatenate by shape if possible
            [ok, out] = local_try_concat(L, R);
            if ok, L = out; else, L = {L R}; end
        else
            % L is struct, R is a leaf → append under L.data
            if ~isfield(L,'data') || isempty(L.data)
                L.data = R;
            else
                if iscell(L.data)
                    L.data = [L.data R];
                else
                    [ok, out] = local_try_concat(L.data, R);
                    if ok, L.data = out; else, L.data = {L.data R}; end
                end
            end
        end
        return
    end

    % If L is a leaf but R is a struct, promote L to struct under 'data'
    if ~isstruct(L)
        L = struct('data', L);
    end
    % -------------------------------------------

    fns = fieldnames(R);
    for k = 1:numel(fns)
        f = fns{k};

        if strcmp(f,'epoch')
            if ~isfield(L,'epoch'), L.epoch = R.epoch; end
            continue
        end

        if ~isfield(L,f) || isempty(L.(f))
            L.(f) = R.(f);
        else
            % Handle cells first: if either side is a cell, make both cells and hcat
            if iscell(L.(f)) || iscell(R.(f))
                if ~iscell(L.(f)), L.(f) = {L.(f)}; end
                if ~iscell(R.(f)), R.(f) = {R.(f)}; end
                L.(f) = [L.(f) R.(f)];
            else
                % Numeric/char/logical/struct arrays: pick a compatible concat
                [ok, out] = local_try_concat(L.(f), R.(f));
                if ok
                    L.(f) = out;
                else
                    % Last-resort: preserve both by wrapping into a cell row
                    L.(f) = {L.(f) R.(f)};
                end
            end
        end
    end
end

% ---- Local helper (subfunction) ----
function [ok, out] = local_try_concat(a, b)
% Try sensible concatenations without throwing; return ok flag + result.
    ok = true;

    % Vectors → force column, then vertical concat
    if isvector(a) && isvector(b)
        out = [a(:); b(:)];
        return
    end

    sa = size(a); sb = size(b);

    % Same trailing dims (columns & higher) → vertical concat
    if numel(sa) == numel(sb) && all(sa(2:end) == sb(2:end))
        try
            out = cat(1, a, b);
            return
        catch
            % fall through
        end
    end

    % Same leading + trailing dims except columns → horizontal concat
    if numel(sa) == numel(sb) && sa(1) == sb(1) && (numel(sa) < 3 || all(sa(3:end) == sb(3:end)))
        try
            out = cat(2, a, b);
            return
        catch
            % fall through
        end
    end

    % If one is scalar, rely on implicit expansion via cat(1) or cat(2)
    if isscalar(a)
        try, out = cat(1, a, b); return; catch, end
        try, out = cat(2, a, b); return; catch, end
    elseif isscalar(b)
        try, out = cat(1, a, b); return; catch, end
        try, out = cat(2, a, b); return; catch, end
    end

    % No compatible concat
    ok = false; out = [];
end



function E = mergeEventData(E, N)
if isempty(E), E = N; return; end
top = fieldnames(N);
for t = 1:numel(top)
    dType = top{t};
    if ~isfield(E, dType)
        E.(dType) = N.(dType);
        continue
    end
    lvl2 = fieldnames(N.(dType));
    for i = 1:numel(lvl2)
        name2 = lvl2{i};
        if ~isfield(E.(dType), name2)
            E.(dType).(name2) = N.(dType).(name2); continue
        end
        if isstruct(N.(dType).(name2)) && any(structfun(@(x)isstruct(x), N.(dType).(name2)))
            behs = fieldnames(N.(dType).(name2));
            for b = 1:numel(behs)
                bh = behs{b};
                E.(dType).(name2).(bh) = mergeBehaviorLeaf(getSafe(E.(dType).(name2), bh), N.(dType).(name2).(bh));
            end
        else
            E.(dType).(name2) = mergeBehaviorLeaf(E.(dType).(name2), N.(dType).(name2));
        end
    end
end
end

% function out = getSafe(S, name)
% if isfield(S, name), out = S.(name); else, out = []; end
% end
function v = getSafe(S, fname)
% Return S.(fname) if it exists; otherwise return an empty struct
    if nargin < 2
        v = struct();  % safest default
        return
    end
    if isempty(S) || ~isstruct(S) || ~isfield(S, fname) || isempty(S.(fname))
        v = struct();  % <-- critical: return struct(), not 0 or []
    else
        v = S.(fname);
    end
end

function tf = filePresentForAny(EventData, dataTypes, behaviorFields, fileID)
tf = false;
if isempty(EventData), return; end
for a = 1:numel(dataTypes)
    dType = dataTypes{a};
    if ~isfield(EventData, dType), continue; end
    lvl2 = fieldnames(EventData.(dType));
    for i = 1:numel(lvl2)
        nm = lvl2{i};
        if ismember(nm, behaviorFields)
            if isfield(EventData.(dType).(nm),'fileIDs')
                if any(strcmp(EventData.(dType).(nm).fileIDs, fileID)), tf=true; return; end
            end
        elseif isstruct(EventData.(dType).(nm))
            behs = fieldnames(EventData.(dType).(nm));
            for b = 1:numel(behs)
                bh = behs{b};
                if isfield(EventData.(dType).(nm).(bh),'fileIDs')
                    if any(strcmp(EventData.(dType).(nm).(bh).fileIDs, fileID)), tf=true; return; end
                end
            end
        end
    end
end
end

function fastsave_nocomp(matname, varname, value, mode)
if nargin < 4 || isempty(mode), mode = 'overwrite'; end
S.(varname) = value;
if strcmpi(mode,'append') && isfile(matname)
    save(matname, '-struct', 'S', '-v7.3', '-nocompression', '-append');
else
    save(matname, '-struct', 'S', '-v7.3', '-nocompression');
end
end

