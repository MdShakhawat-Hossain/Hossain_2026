function [DataStruct] = NormBehavioralDataStruct_FP_Optimized(DataStruct, RestingBaselines, baselineType)
%________________________________________________________________________________________________________________________
%
% Purpose:
%   Normalize all behavioral data in DataStruct using per-day baselines.
%   Works for all data types (CBV, GFP, Isos, EMG, ACh, EEG bands, Pupil, Whisker, Force, etc.)
%   and automatically detects all behavioral fields (Stim, Whisk, Rest, Sleep, etc.)
%
% Logic:
%   • For CBV/GFP/Isos → (signal − mean) / std  (z-score)
%   • For all other types → (signal / mean) − 1  (fractional change)
%
% Output:
%   DataStruct.(dataType).(subType).(behavior).NormData
%
% Speed-ups:
%   • Build baseline (mu,sd) map once per (dataType, subType)
%   • Batch by day (vectorized indices) instead of per-entry scanning
%   • No calls to GetUniqueDays_FP/GetDayInds_FP inside hot loops
%________________________________________________________________________________________________________________________

if isempty(DataStruct)
    return
end

dataTypes = fieldnames(DataStruct);

for dt = 1:numel(dataTypes)
    dataType = dataTypes{dt};
    tData = tic;
    fprintf('\n==== Normalizing %s ====\n', dataType);

    if ~isstruct(DataStruct.(dataType))
        continue
    end
    subFields = fieldnames(DataStruct.(dataType));

    % Decide z-score vs fractional once per dataType
    doZ = any(strcmpi(dataType, {'CBV','GFP','Isos'}));

    for s = 1:numel(subFields)
        subName = subFields{s};
        subNode = DataStruct.(dataType).(subName);

        if ~isstruct(subNode)
            continue
        end

        % Build a baseline map for this (dataType, subName) ONCE:
        baseMap = makeBaselineMap(RestingBaselines, baselineType, dataType, subName);

        % Detect whether this node is:
        %  (A) a behavior collection (fields like stim/whisk/rest...) each with .data/.fileDates
        %  (B) a direct node having .data/.fileDates itself (no behavior level)
        %  (C) neither -> skip
        behaviorFields = detectBehaviorLeaves(subNode);

        if isempty(behaviorFields)
            % maybe direct node (no behaviors)
            if isfield(subNode,'data') && isfield(subNode,'fileDates')
                node = subNode;
                [normNode, didWork] = normalizeOneNode(node, baseMap, doZ);
                if didWork
                    DataStruct.(dataType).(subName).NormData = normNode;
                    fprintf(' ✓ %s.%s normalized\n', dataType, subName);
                end
            end
            % else: nothing to do
        else
            % iterate each detected behavior leaf
            for b = 1:numel(behaviorFields)
                beh = behaviorFields{b};
                node = subNode.(beh);
                if ~isfield(node,'data') || ~isfield(node,'fileDates') || isempty(node.data)
                    continue
                end
                [normNode, didWork] = normalizeOneNode(node, baseMap, doZ);
                if didWork
                    DataStruct.(dataType).(subName).(beh).NormData = normNode;
                    fprintf(' ✓ %s.%s.%s normalized\n', dataType, subName, beh);
                end
            end
        end
    end
    fprintf(' -> %s done in %.2fs\n', dataType, toc(tData));
end

fprintf('\nNormalization completed for all data types.\n');
end

% ======================================================================
% --------------------------- helpers ----------------------------------
% ======================================================================

function behaviorFields = detectBehaviorLeaves(subNode)
% Return a list of subfields that look like behavior leaves (have .data & .fileDates)
behaviorFields = {};
if ~isstruct(subNode), return; end
f = fieldnames(subNode);
cand = {};
for i = 1:numel(f)
    fld = f{i};
    val = subNode.(fld);
    if isstruct(val) && isfield(val,'data') && isfield(val,'fileDates')
        cand{end+1} = fld; %#ok<AGROW>
    end
end
behaviorFields = cand;
end

function baseMap = makeBaselineMap(RB, baselineType, dataType, subName)
% Build a struct: baseMap.days = {day1,day2,...}; baseMap.mu = []; baseMap.sd = [];
baseMap.days = {};
baseMap.mu   = [];
baseMap.sd   = [];

try
    if ~isfield(RB, baselineType), return; end
    if ~isfield(RB.(baselineType), dataType), return; end
    if ~isfield(RB.(baselineType).(dataType), subName), return; end

    D = RB.(baselineType).(dataType).(subName);
    dn = fieldnames(D);
    nd = numel(dn);
    if nd == 0, return; end

    mu = zeros(nd,1);
    sd = ones(nd,1);
    for k = 1:nd
        day = dn{k};
        mu(k) = safeField(D.(day),'mean',0);
        sd(k) = safeField(D.(day),'std', 1);
        if ~isfinite(sd(k)) || sd(k) == 0
            sd(k) = 1;
        end
    end
    baseMap.days = dn(:);
    baseMap.mu   = mu;
    baseMap.sd   = sd;
catch
    % silent; baseMap stays empty
end
end

function v = safeField(S, nm, df)
if isfield(S,nm) && ~isempty(S.(nm))
    v = S.(nm);
else
    v = df;
end
end

function [NormData, didWork] = normalizeOneNode(node, baseMap, doZ)
% node.data + node.fileDates -> NormData (same shape/container)
% Returns didWork=false if no matching base days were found.

didWork = false;

% fileDates: expected as cell array of day strings (e.g., 'Jun20')
fileDates = node.fileDates;

% Normalize per-container type
if iscell(node.data)
    NormData = node.data;  % preserve shape; assign back in place
    if isempty(NormData), return, end

    % Robust: ensure fileDates is cellstr and same/event-length aligned
    fileDates = local_norm_dates(fileDates);
    nE = numel(NormData);
    fileDates = local_align_len(fileDates, nE);   % trim/pad to nE

    % Unique days present (ignore empties)
    notEmpty = ~cellfun('isempty', fileDates);
    daysHere = unique(fileDates(notEmpty), 'stable');

    for u = 1:numel(daysHere)
        day = daysHere{u};
        [hasBase, mu, sd] = lookupBase(baseMap, day);
        if ~hasBase
            continue
        end
        didWork = true;

        % Event indices for this day, aligned to nE
        idx = strcmp(fileDates, day);
        idx = local_align_mask(idx, nE);          % <= critical fix
        evts = find(idx).';                       % safe: all evts <= nE

        for k = evts
            raw = NormData{k};
            if isempty(raw), continue, end
            if doZ
                NormData{k} = (raw - mu)./sd;
            else
                if mu == 0 || ~isfinite(mu), mu = 1; end
                NormData{k} = raw./mu - 1;
            end
        end
    end

else
    % Numeric block: [samples x events x channels] or similar
    NormData = node.data;
    if isempty(NormData), return, end

    % Align fileDates length to the events dimension (dim 2)
    fileDates = local_norm_dates(fileDates);
    nE = size(NormData, 2);
    fileDates = local_align_len(fileDates, nE);

    notEmpty = ~cellfun('isempty', fileDates);
    daysHere = unique(fileDates(notEmpty), 'stable');

    for u = 1:numel(daysHere)
        day = daysHere{u};
        [hasBase, mu, sd] = lookupBase(baseMap, day);
        if ~hasBase
            continue
        end
        didWork = true;

        idx = strcmp(fileDates, day);
        idx = local_align_mask(idx, nE);          % <= critical fix

        if ndims(NormData) == 2
            if doZ
                NormData(:, idx) = (NormData(:, idx) - mu)./sd;
            else
                if mu == 0 || ~isfinite(mu), mu = 1; end
                NormData(:, idx) = NormData(:, idx)./mu - 1;
            end
        else
            if doZ
                NormData(:, idx, :) = (NormData(:, idx, :) - mu)./sd;
            else
                if mu == 0 || ~isfinite(mu), mu = 1; end
                NormData(:, idx, :) = NormData(:, idx, :)./mu - 1;
            end
        end
    end
end
end

function d = local_norm_dates(d)
% Coerce fileDates into a cellstr column, tolerate strings/chars/mixed.
    if isstring(d), d = cellstr(d); end
    if ischar(d),   d = {d};        end
    if ~iscell(d),  d = {''};       end
    d = d(:);
end

function d = local_align_len(d, nE)
% Trim or pad fileDates to match the number of events nE.
    if numel(d) > nE
        d = d(1:nE);
    elseif numel(d) < nE
        d = [d; repmat({''}, nE - numel(d), 1)];
    end
end

function m = local_align_mask(m, nE)
% Ensure logical column mask of length nE.
    m = m(:);
    if numel(m) > nE
        m = m(1:nE);
    elseif numel(m) < nE
        m = [m; false(nE - numel(m), 1)];
    end
end


function [ok, mu, sd] = lookupBase(baseMap, day)
ok = false; mu = 0; sd = 1;
if isempty(baseMap.days), return; end
% match exact day string
[tf, loc] = ismember(day, baseMap.days);
if tf && loc > 0
    ok = true;
    mu = baseMap.mu(loc);
    sd = baseMap.sd(loc);
end
end
