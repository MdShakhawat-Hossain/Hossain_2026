function RB = CalculateManualRestingBaselines_FromRest_FP(RestData, ManualTimes, dataTypes)
% Build manualSelection baselines by intersecting RestData events with manual time windows.
% Saves to:
%   RB.manualSelection.<dataType>.<MonDD>.mean/std
%   RB.manualSelection.<dataType>.<subType>.<MonDD>.mean/std  (when subtypes exist)

RB = struct();
if ~iscell(dataTypes), dataTypes = {dataTypes}; end

% ---- unwrap .global ----
if ~isfield(ManualTimes,'global') || ~isstruct(ManualTimes.global)
    warning('ManualTimes.global not found or invalid. Returning empty RB.');
    return
end
MTg = ManualTimes.global;

% ---- build: per-day containers.Map(fileID -> [n x 2] windows) ----
% winMap.(MonDD) is a containers.Map
winMap = struct();
dayKeys = fieldnames(MTg);
for d = 1:numel(dayKeys)
    monDD = dayKeys{d};
    node  = MTg.(monDD);
    if ~isstruct(node) || ~isfield(node,'fileIDs') || ~isfield(node,'timeWindows')
        warning('ManualTimes.global.%s missing fileIDs/timeWindows; skipping.', monDD);
        continue
    end
    fids = force_cellstr(node.fileIDs);
    W    = double(node.timeWindows);
    if size(W,2) ~= 2 || numel(fids) ~= size(W,1)
        warning('ManualTimes.global.%s: fileIDs/timeWindows size mismatch; skipping.', monDD);
        continue
    end
    m = containers.Map('KeyType','char','ValueType','any');
    for i = 1:numel(fids)
        fid = strtrim(fids{i});
        if isempty(fid), continue; end
        if isKey(m, fid)
            m(fid) = [m(fid); W(i,:)];
        else
            m(fid) = W(i,:);
        end
    end
    winMap.(monDD) = m;
end

% ---- walk RestData and compute baselines ----
for a = 1:numel(dataTypes)
    dType = dataTypes{a};
    if ~isfield(RestData, dType), continue; end
    nodeDT = RestData.(dType);
    if ~isstruct(nodeDT), continue; end

    % (A) flat leaf (no subtype)
    if is_rest_leaf(nodeDT)
        [muMap, sdMap] = compute_leaf_baselines(nodeDT, winMap);
        RB = put_baselines(RB, dType, '', muMap, sdMap);
        continue
    end

    % (B) with subtypes
    subs = fieldnames(nodeDT);
    for s = 1:numel(subs)
        sub = subs{s};
        leaf = nodeDT.(sub);
        if ~is_rest_leaf(leaf), continue; end
        [muMap, sdMap] = compute_leaf_baselines(leaf, winMap);
        RB = put_baselines(RB, dType, sub, muMap, sdMap);
    end
end
end

% ================= helpers =================

function tf = is_rest_leaf(S)
tf = isstruct(S) && all(isfield(S, {'data','fileIDs','eventTimes','durations'}));
end

function [muMap, sdMap] = compute_leaf_baselines(leaf, winMap)
% Return containers.Map: key=MonDD, val=scalar
muMap = containers.Map('KeyType','char','ValueType','double');
sdMap = containers.Map('KeyType','char','ValueType','double');

fileIDs    = force_cellstr(leaf.fileIDs);
eventTimes = leaf.eventTimes(:);
durations  = leaf.durations(:);
edata      = leaf.data;

nEv = numel(eventTimes);
N = min([numel(fileIDs), numel(eventTimes), numel(durations), numel(edata)]);
fileIDs    = fileIDs(1:N);
eventTimes = eventTimes(1:N);
durations  = durations(1:N);
edata      = edata(1:N);
if N == 0, return; end

dayBuckets = struct();  % dayBuckets.(MonDD) = [means...]

for i = 1:N
    fid  = strtrim(fileIDs{i});
    if isempty(fid), continue; end

    % derive MonDD from first 6 chars of fileID
    if numel(fid) >= 6
        try, monDD = ConvertDate_FP(fid(1:6)); catch, monDD = fid(1:6); end
    else
        monDD = fid;
    end

    if ~isfield(winMap, monDD), continue; end
    m = winMap.(monDD);                 % containers.Map for this day
    if ~isKey(m, fid), continue; end
    W = m(fid);                         % [nW x 2] windows

    t0 = double(eventTimes(i));
    t1 = t0 + double(durations(i));

    % require full containment inside any manual window
    inside = any( (t0 >= W(:,1)) & (t1 <= W(:,2)) );
    if ~inside, continue; end

    xi = edata{i};
    if isempty(xi), continue; end
    evMean = mean(xi(:));

    if ~isfield(dayBuckets, monDD)
        dayBuckets.(monDD) = evMean;
    else
        dayBuckets.(monDD)(end+1,1) = evMean; %#ok<AGROW>
    end
end

days = fieldnames(dayBuckets);
for k = 1:numel(days)
    dd = days{k};
    vals = dayBuckets.(dd);
    muMap(dd) = mean(vals,'omitnan');
    sdMap(dd) = std(vals,0,'omitnan');
end
end

function RB = put_baselines(RB, dataType, subName, muMap, sdMap)
if isempty(muMap) || isempty(sdMap), return; end
keys = muMap.keys;
for i = 1:numel(keys)
    day = keys{i};
    if isempty(subName)
        RB.manualSelection.(dataType).(day).mean = muMap(day);
        RB.manualSelection.(dataType).(day).std  = sdMap(day);
    else
        RB.manualSelection.(dataType).(subName).(day).mean = muMap(day);
        RB.manualSelection.(dataType).(subName).(day).std  = sdMap(day);
    end
end
end

function C = force_cellstr(x)
if isstring(x), x = cellstr(x); end
if ischar(x),   x = {x};        end
if ~iscell(x),  x = {''};       end
C = x(:);
end
