function EventData = ExtractEventTriggeredData_FP_Normalized(procdataFiles, dataTypes, RestingBaselines, baselineType, varargin)
% ExtractEventTriggeredData_FP_Normalized
% Build EventData with per-event epochs ([-15,+15]s), normalized by per-day baselines.
% - Stores epochs as DOUBLE [W x nEvt x C]
% - Concatenates events along columns (nEvt)
% - Splits ProcData.flags.stim into:
%     * stim     : only LPadSol/RPadSol/AudSol
%     * optostim : anything whose name contains 'opto' (case-insensitive)
% - Files with no events for a behavior are safely skipped.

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

% Epoch settings ([-15,+15] s)
epoch.duration = 30;   % seconds
epoch.offset   = 15;   % seconds

nFiles = size(procdataFiles,1);
fprintf('[EventData] Extracting + normalizing for %d files...\n', nFiles);

for i = 1:nFiles
    f = strtrim(procdataFiles(i,:));
    if ~isfile(f)
        warning('File not found: %s. Skipping.', f);
        continue
    end

    L = load(f,'ProcData');
    if ~isfield(L,'ProcData'), continue; end
    P = L.ProcData;

    if ~isfield(P,'flags') || isEmpty_(P.flags), continue, end
    flags2 = P.flags;

    % ---- split stim into stim / optostim by solenoidName ----
    if isfield(flags2,'stim') && isfield(flags2.stim,'solenoidName') && ~isEmpty_(flags2.stim.solenoidName)
        [mask_allowed, mask_opto] = stimSplitMasks_(flags2.stim.solenoidName);

        % Create/replace stim with only allowed (LPadSol/RPadSol/AudSol)
        flags2.stim = subsetEventFlags_(flags2.stim, mask_allowed);

        % Create optostim (subset of original stim by 'opto' mask)
        flags2.optostim = subsetEventFlags_(P.flags.stim, mask_opto);
    end

    behaviorFields = fieldnames(flags2);
    if isEmpty_(behaviorFields), continue, end
    % (optional) limit to first 4 behaviors as in your earlier code
    behaviorFields = behaviorFields(1:min(4,numel(behaviorFields)));

    [~, fileDate, fileID] = GetFileInfo_FP(f);
    dayStr = ConvertDate_FP(fileDate);
    Fs     = double(P.notes.dsFs);
    T      = double(P.notes.trialDuration_sec);

    fprintf('  [%d/%d] %s (%s) behaviors=%d Fs=%.2f\n', i, nFiles, fileID, dayStr, numel(behaviorFields), Fs);

    % Skip file if already present and not forcing
    if ~opt.force && filePresentForAny(EventData, dataTypes, behaviorFields, fileID)
        continue
    end

    % -------- all requested dataTypes while P is loaded --------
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

        NewPart = struct();

        for s = 1:numel(subTypes)
            sDT = subTypes{s};
            baseMap = makeBaselineMap_inline(RestingBaselines, baselineType, dataType, sDT);

            for d = 1:numel(behaviorFields)
                behavior = behaviorFields{d};

                % --- pull signal ---
                [signal, ok] = getSignalEvent_inline(P, dataType, sDT);
                if ~ok || isEmpty_(signal), continue; end

                % --- extract epochs -> [W x nEvt x C] (double) ---
                if ~isfield(flags2,behavior) || ~isfield(flags2.(behavior),'eventTime') || isEmpty_(flags2.(behavior).eventTime)
                    continue  % no events for this behavior in this file
                end
                eTime = flags2.(behavior).eventTime;
                [blk, evFilter] = extractEpochsClamped_inline(eTime, epoch, T, Fs, signal);
                if isEmpty_(blk), continue; end
                blk = double(blk);

                % --- build leaf (RAW) ---
                leaf = buildBehaviorLeaf_fromFlags_(flags2, behavior, evFilter, blk, fileID, dayStr, Fs, T, epoch);

                % --- normalized leaf beside .data ---
                leaf.NormData = normalizeBlock_inline(leaf.data, leaf.fileDates, dataType, baseMap);

                % --- place under NewPart ---
                if ~isfield(NewPart, dataType), NewPart.(dataType) = struct(); end
                if strcmp(sDT,'direct')
                    NewPart.(dataType).(behavior) = mergeBehaviorLeaf_simple_(getSafe_inline(NewPart.(dataType), behavior), leaf);
                else
                    if ~isfield(NewPart.(dataType), sDT), NewPart.(dataType).(sDT) = struct(); end
                    NewPart.(dataType).(sDT).(behavior) = mergeBehaviorLeaf_simple_(getSafe_inline(NewPart.(dataType).(sDT), behavior), leaf);
                end
            end
        end

        % merge this file’s contribution into EventData
        if ~isEmpty_(fieldnames(NewPart))
            EventData = mergeEventData_simple_(EventData, NewPart);
            if opt.incremental
                fastsave_inline(evtMat, 'EventData', EventData, 'append');
            end
        end
    end
end

% final save
fastsave_inline(evtMat, 'EventData', EventData, 'overwrite');
end

%% ===================== helpers (SIMPLE, shadow-safe) =====================

function tf = isEmpty_(x)
% Shadow-proof emptiness check (forces MATLAB builtin)
tf = builtin('isempty', x);
end

function [mask_allowed, mask_opto] = stimSplitMasks_(names_all)
% names_all: cellstr of solenoidName (one per event)
% 'stim'     := exactly LPadSol, RPadSol, AudSol (case-insensitive)
% 'optostim' := anything containing 'opto' (case-insensitive)
if isstring(names_all), names_all = cellstr(names_all); end
if ischar(names_all),   names_all = {names_all};        end
N = numel(names_all);
mask_allowed = false(N,1);
mask_opto    = false(N,1);
for ii = 1:N
    nm = strtrim(names_all{ii});
    if isEmpty_(nm), continue, end
    nml = lower(nm);
    if any(strcmpi(nm, {'LPadSol','RPadSol','AudSol'}))
        mask_allowed(ii) = true;
    elseif contains(nml, 'opto')
        mask_opto(ii) = true;
    end
end
end

function S2 = subsetEventFlags_(S, keepMask)
% Subset *all* fields of a flags sub-struct by a logical mask over events.
S2 = struct();
if isEmpty_(S) || isEmpty_(keepMask), return, end
fns = fieldnames(S);
for k = 1:numel(fns)
    f = fns{k};
    v = S.(f);
    try
        S2.(f) = v(keepMask,:);   % numeric row/col matrix
    catch
        try
            S2.(f) = v(keepMask); % vectors / cell arrays
        catch
            % If incompatible shape, carry original (benign)
            S2.(f) = v;
        end
    end
end
end

function [signal, ok] = getSignalEvent_inline(P, dataType, sDT)
ok = true;
try
    if strcmp(sDT,'direct')
        signal = P.data.(dataType);
    elseif ismember(dataType,{'CBV','GFP','Isos'})
        signal = P.data.(dataType).(sDT);
    else
        signal = P.data.(dataType).(sDT);
    end
catch
    signal = [];
    ok = false;
end
end

function [chunkdata, evFilter] = extractEpochsClamped_inline(eTime, epoch, trialDuration, Fs, signal)
% Output: DOUBLE [W x nEvt x C]
if isEmpty_(eTime), chunkdata = []; evFilter = []; return, end
sig = signal;
if isvector(sig), sig = sig(:)'; end
rows = size(sig,1); cols = size(sig,2);
expected = max(1, round(Fs*trialDuration));

% infer time dimension (want [C x T])
if abs(cols - expected) <= abs(rows - expected)
    if rows > cols, sig = sig.'; end
else
    sig = sig.'; % rows=time -> transpose
end
[C, Tlen] = size(sig);

% valid events fully inside window
allStarts = eTime - epoch.offset;
allEnds   = allStarts + epoch.duration;
if isEmpty_(allStarts)
    chunkdata = []; evFilter = []; return
end
evFilter  = (allStarts > 0) & (round(allEnds) < trialDuration);
if ~any(evFilter), chunkdata = []; return, end

starts = max(ceil(allStarts(evFilter)*Fs), 1);
win    = round(epoch.duration*Fs);   % samples in window (excl. last sample)

nEvt = numel(starts);
W    = win + 1;
chunkdata = zeros(W, nEvt, C, 'double');

for k = 1:nEvt
    t0  = starts(k);
    t1  = min(t0 + win, Tlen);
    idx = t0:t1;
    slice = sig(:, idx);                 % [C x wK]
    wK = numel(idx);
    chunkdata(1:wK, k, :) = permute(double(slice), [2 3 1]);  % -> [wK x 1 x C]
end
end

function leaf = buildBehaviorLeaf_fromFlags_(flags2, behavior, evFilter, chunkdata, fileID, dayStr, Fs, T, epoch)
% Build the behavior leaf by copying fields from flags2.(behavior) and indexing with evFilter
leaf = struct();
subF = fieldnames(flags2.(behavior));
for s = 1:numel(subF)
    f = subF{s};
    vals = flags2.(behavior).(f);
    try
        leaf.(f) = vals(evFilter,:)';
    catch
        try
            leaf.(f) = vals(evFilter)';  % vectors/cells
        catch
            % if the field doesn't align by events, just copy as-is
            leaf.(f) = vals;
        end
    end
end
nE = sum(evFilter);
leaf.fileIDs           = repmat({fileID},   nE, 1);
leaf.fileDates         = repmat({dayStr},   nE, 1);
leaf.data              = double(chunkdata);     % [W x nEvt x C], double
leaf.samplingRate      = double(Fs);
leaf.trialDuration_sec = double(T);
leaf.epoch             = epoch;
end

% ---------- Normalization ----------
function baseMap = makeBaselineMap_inline(RB, baselineType, dataType, subName)
baseMap.days = {}; baseMap.mu = []; baseMap.sd = [];
if ~isstruct(RB) || ~isfield(RB, baselineType), return, end
RBnode = RB.(baselineType);

% exact (dataType/sub)
if isfield(RBnode, dataType) && isfield(RBnode.(dataType), subName)
    D = RBnode.(dataType).(subName);
    dn = fieldnames(D);
    nd = numel(dn);
    mu = zeros(nd,1); sd = ones(nd,1);
    for k = 1:nd
        day = dn{k};
        mu(k) = safeField_inline(D.(day),'mean',0);
        sd(k) = safeField_inline(D.(day),'std', 1);
        if ~isfinite(sd(k)) || sd(k) == 0, sd(k) = 1; end
    end
    baseMap.days = dn(:); baseMap.mu = double(mu); baseMap.sd = double(sd);
    return
end

% direct-type (no sub)
if strcmp(subName,'direct') && isfield(RBnode, dataType)
    D = RBnode.(dataType);
    dn = fieldnames(D);
    mu = []; sd = []; days = {};
    for k = 1:numel(dn)
        day = dn{k};
        if ~isstruct(D.(day)), continue, end
        m = safeField_inline(D.(day),'mean',NaN);
        s = safeField_inline(D.(day),'std', NaN);
        if ~isnan(m) && ~isnan(s)
            days{end+1} = day; %#ok<AGROW>
            if ~isfinite(s) || s == 0, s = 1; end
            mu(end+1,1) = m; sd(end+1,1) = s; %#ok<AGROW>
        end
    end
    baseMap.days = days(:); baseMap.mu = double(mu); baseMap.sd = double(sd);
end
end

function NormBlock = normalizeBlock_inline(block, fileDates, dataType, baseMap)
% block: [W x nEvt x C] double
if isEmpty_(block), NormBlock = block; return, end
doZ = any(strcmpi(dataType, {'CBV','GFP','Isos'}));

fileDates = norm_dates_(fileDates);
nE = size(block,2);
fileDates = align_len_(fileDates, nE);
notEmpty = ~cellfun(@(c)builtin('isempty',c), fileDates);
daysHere = unique(fileDates(notEmpty), 'stable');

NormBlock = block; % copy
for u = 1:numel(daysHere)
    day = daysHere{u};
    [ok, mu, sd] = lookupBase_inline(baseMap, day);
    if ~ok, continue, end
    idx = strcmp(fileDates, day);
    idx = align_mask_(idx, nE);
    if doZ
        NormBlock(:, idx, :) = (NormBlock(:, idx, :) - mu)./sd;
    else
        if mu == 0 || ~isfinite(mu), mu = 1; end
        NormBlock(:, idx, :) = NormBlock(:, idx, :)./mu - 1;
    end
end
end

% ---------- merging ----------
function L = mergeBehaviorLeaf_simple_(L, R)
% Robust merge of two behavior leaves (same node/behavior).
% - For 'data'/'NormData': treat as per-file cell containers and append.
% - For 'fileIDs'/'fileDates': append as column cells.
% - For numeric vectors (eventTime/duration/puffDistance/whisk/move scores): vertical concat.
% - Keep samplingRate/trialDuration_sec/epoch from the left (first non-empty).

    % Early exits
    if isEmpty_(L), L = R; return; end
    if isEmpty_(R), return; end
    if ~isstruct(L), L = struct('data', L); end
    if ~isstruct(R), R = struct('data', R); end

    fnsR = fieldnames(R);
    for k = 1:numel(fnsR)
        f = fnsR{k};

        % If L is missing or empty for this field → take R as-is
        if ~isfield(L,f) || isEmpty_(L.(f))
            L.(f) = R.(f);
            continue
        end

        % If R side is empty → keep L as-is
        if isEmpty_(R.(f)), continue, end

        switch lower(f)
            case {'data','normdata'}
                L.(f) = appendCells_(L.(f), R.(f));

            case {'fileids','filedates'}
                L.(f) = catCellsCol_(L.(f), R.(f));

            case {'eventtime','duration','whiskscore_pre','whiskscore_post', ...
                  'movementscore_pre','movementscore_post','puffdistance'}
                La = L.(f); Rb = R.(f);
                if isnumeric(La) && isnumeric(Rb)
                    L.(f) = [La(:); Rb(:)];
                else
                    L.(f) = catCellsCol_(La, Rb);
                end

            case {'samplingrate','trialduration_sec','epoch'}
                % keep L (first non-empty)

            otherwise
                La = L.(f); Rb = R.(f);
                if iscell(La) || iscell(Rb) || ischar(La) || ischar(Rb) ...
                        || isstring(La) || isstring(Rb)
                    L.(f) = catCellsCol_(La, Rb);
                elseif isnumeric(La) && isnumeric(Rb)
                    if isvector(La) && isvector(Rb)
                        L.(f) = [La(:); Rb(:)];
                    else
                        L.(f) = catCellsCol_(La, Rb);
                    end
                else
                    L.(f) = catCellsCol_(La, Rb);
                end
        end
    end
end

function E = mergeEventData_simple_(E, N)
% Top-level node merge (safe for files with no events for some behaviors).
if isEmpty_(E), E = N; return; end
top = fieldnames(N);
for t = 1:numel(top)
    dType = top{t};
    if ~isfield(E, dType)
        E.(dType) = N.(dType); continue
    end
    lvl2 = fieldnames(N.(dType));
    for i = 1:numel(lvl2)
        name2 = lvl2{i};
        if ~isfield(E.(dType), name2)
            E.(dType).(name2) = N.(dType).(name2); continue
        end
        nodeN = N.(dType).(name2);
        nodeE = E.(dType).(name2);
        if isstruct(nodeN) && any(structfun(@(x)isstruct(x), nodeN))
            behs = fieldnames(nodeN);
            for b = 1:numel(behs)
                bh = behs{b};
                nodeE.(bh) = mergeBehaviorLeaf_simple_(getSafe_inline(nodeE, bh), nodeN.(bh));
            end
            E.(dType).(name2) = nodeE;
        else
            E.(dType).(name2) = mergeBehaviorLeaf_simple_(nodeE, nodeN);
        end
    end
end
end

% ---------- tiny utils ----------
function v = getSafe_inline(S, fname)
if isEmpty_(S) || ~isstruct(S) || ~isfield(S, fname) || isEmpty_(S.(fname))
    v = struct();
else
    v = S.(fname);
end
end

function d = norm_dates_(d)
if isstring(d), d = cellstr(d); end
if ischar(d),   d = {d};        end
if ~iscell(d),  d = {''};       end
d = d(:);
end

function d = align_len_(d, nE)
if numel(d) > nE
    d = d(1:nE);
elseif numel(d) < nE
    d = [d; repmat({''}, nE - numel(d), 1)];
end
end

function m = align_mask_(m, nE)
m = logical(m(:));
if numel(m) > nE
    m = m(1:nE);
elseif numel(m) < nE
    m = [m; false(nE - numel(m), 1)];
end
end

function [ok, mu, sd] = lookupBase_inline(baseMap, day)
ok = false; mu = 0; sd = 1;
if isEmpty_(baseMap.days), return, end
[tf, loc] = ismember(day, baseMap.days);
if tf && loc > 0
    ok = true;
    mu = baseMap.mu(loc);
    sd = baseMap.sd(loc);
end
end

function C = appendCells_(A, B)
% Coerce to cell-per-file and append; tolerate empties.
if isEmpty_(A), A = {}; end
if isEmpty_(B), B = {}; end
if ~iscell(A), A = {A}; end
if ~iscell(B), B = {B}; end
C = [A(:); B(:)];
end

function C = catCellsCol_(A, B)
% Safe vertical concat of “cell-ish” things (cell/char/string/numeric).
if isEmpty_(A), C = toCellCol_(B); return; end
if isEmpty_(B), C = toCellCol_(A); return; end
C = [toCellCol_(A); toCellCol_(B)];
end

function C = toCellCol_(x)
% Always return a column cell array.
if iscell(x)
    C = x(:);
elseif isstring(x)
    C = cellstr(x(:));
elseif ischar(x)
    C = {x};
elseif isnumeric(x) && isvector(x)
    C = num2cell(x(:));  % keep numeric vectors as scalar cells
elseif isEmpty_(x)
    C = {};
else
    C = {x};
end
end

function fastsave_inline(matname, varname, value, mode)
S.(varname) = value;
if nargin < 4 || isEmpty_(mode), mode = 'overwrite'; end
if strcmpi(mode,'append') && isfile(matname)
    save(matname, '-struct', 'S', '-v7.3', '-append');
else
    save(matname, '-struct', 'S', '-v7.3');
end
end

function v = safeField_inline(S, nm, df)
if isfield(S,nm) && ~isEmpty_(S.(nm))
    v = S.(nm);
else
    v = df;
end
end

function tf = filePresentForAny(EventData, dataTypes, behaviorFields, fileID)
tf = false;
if isEmpty_(EventData), return; end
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
