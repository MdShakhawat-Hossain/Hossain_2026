function RestingBaselines = CalculateRestingBaselines_FP_OPT(animalID, targetMinutes, trialDuration_sec, RestData)
% Baselines for first targetMinutes of each day.
% Stores mean/std at:
%   RestingBaselines.setDuration.<dataType>.<MonDD>.mean / .std
% For nodes with subtypes, it's:
%   RestingBaselines.setDuration.<dataType>.<subType>.<MonDD>.mean / .std
%
% ALSO: Aggregates ALL selected events across days and writes
%   RestingBaselines.setDuration.baselineFileInfo.(dataType)[.(subType)]
% exactly once per leaf (no per-day overwrite).

fprintf('Calculating set-duration baselines (first %.1f min/day) for %s ...\n', targetMinutes, animalID);

% criteria
RestCriteria.Fieldname  = {'durations'};
RestCriteria.Comparison = {'gt'};
RestCriteria.Value      = {5};
puffCriteria.Fieldname  = {'puffDistances'};
puffCriteria.Comparison = {'gt'};
puffCriteria.Value      = {5};

filesPerDayTarget = targetMinutes / (trialDuration_sec/60);
RestingBaselines = struct();
dataTypes = fieldnames(RestData);

for a = 1:numel(dataTypes)
    dataType = dataTypes{a};
    node = RestData.(dataType);

    leafPaths = find_leaves_with_data(node);   % {} or {'LH'}, etc.

    for lp = 1:numel(leafPaths)
        path = leafPaths{lp};
        leaf = get_leaf(node, path);
        if ~all(isfield(leaf, {'data','fileIDs','durations','eventTimes'})), continue; end

        restLogical = FilterEvents_FP(leaf, RestCriteria);
        puffLogical = FilterEvents_FP(leaf, puffCriteria);
        keep = restLogical & puffLogical;
        if ~any(keep), continue; end

        allRestFiles      = slice_any(leaf.fileIDs, keep);
        allRestDurations  = slice_any(leaf.durations, keep);
        allRestEventTimes = slice_any(leaf.eventTimes, keep);
        restingData       = slice_any(leaf.data, keep);

        [~, uniqueDays, uniqueFiles] = canonicalize_file_list(leaf.fileIDs);
        pickMask = first_minutes_file_filter(uniqueFiles, uniqueDays, filesPerDayTarget);
        filtRestFiles = uniqueFiles(pickMask);

        eventMask = false(numel(allRestFiles),1);
        for ii = 1:numel(allRestFiles)
            eventMask(ii) = any(strcmp(to_cellstr(allRestFiles{ii}), filtRestFiles));
        end
        if ~any(eventMask), continue; end

        finalFileIDs      = allRestFiles(eventMask);
        finalFileDur      = allRestDurations(eventMask);
        finalFileTimes    = allRestEventTimes(eventMask);
        finalRestData     = restingData(eventMask);

        dayKeys = cellfun(@(s) s(1:6), finalFileIDs, 'UniformOutput', false);
        uDays   = unique(dayKeys, 'stable');

        % ==== NEW: cross-day accumulators for baselineFileInfo (per leaf) ====
        infoAll_fileIDs    = {};
        infoAll_durations  = [];
        infoAll_eventTimes = [];

        for d = 1:numel(uDays)
            dayKey     = uDays{d};
            dayMask    = strcmp(dayKeys, dayKey);
            dayData    = finalRestData(dayMask);

            evMeans    = cellfun(@(x) mean(x), force_cell_of_vectors(dayData));
            mu         = mean(evMeans);
            sigma      = std(evMeans, 0);

            monDD = dayKey_to_MonDD(dayKey);     % <-- 'Jun18'

            % build path: setDuration.<dataType>[.<subType>].<MonDD>
            if isempty(path)
                basePath = {'setDuration', dataType, monDD};
                infoPath = {'setDuration','baselineFileInfo', dataType};
            else
                basePath = [{'setDuration', dataType}, path, {monDD}];
                infoPath = [{'setDuration','baselineFileInfo', dataType}, path];
            end

            % write per-day mean/std (unchanged)
            RestingBaselines = set_in_struct(RestingBaselines, [basePath, {'mean'}],  mu);
            RestingBaselines = set_in_struct(RestingBaselines, [basePath, {'std'}],   sigma);

            % ==== NEW: append THIS day's triplets to the accumulators ====
            infoAll_fileIDs    = [infoAll_fileIDs;   finalFileIDs(dayMask)];
            infoAll_durations  = [infoAll_durations; finalFileDur(dayMask)];
            infoAll_eventTimes = [infoAll_eventTimes;finalFileTimes(dayMask)];
        end

        % ==== NEW: after looping days, write the aggregated baselineFileInfo ONCE ====
        if isempty(path)
            infoPath = {'setDuration','baselineFileInfo', dataType};
        else
            infoPath = [{'setDuration','baselineFileInfo', dataType}, path];
        end
        info = struct();
        info.fileIDs    = infoAll_fileIDs;
        info.durations  = infoAll_durations;
        info.eventTimes = infoAll_eventTimes;
        RestingBaselines = set_in_struct(RestingBaselines, infoPath, info);
    end
end

RestingBaselines.setDuration.targetMinutes = targetMinutes;
end

% ---------------- helpers (unchanged) ----------------
function leaf = get_leaf(node, path)
if isempty(path), leaf = node; else, leaf = getfield(node, path{:}); end 
end

function paths = find_leaves_with_data(S)
paths = {};
if ~isstruct(S), return; end
if isfield(S,'data'), paths{end+1} = {}; end
fn = fieldnames(S);
for k = 1:numel(fn)
    f = fn{k};
    if isstruct(S.(f))
        sub = find_leaves_with_data(S.(f));
        for i = 1:numel(sub), paths{end+1} = [{f}, sub{i}]; end %#ok<AGROW>
    end
end
end

function C = force_cell_of_vectors(x)
if iscell(x)
    C = x(:);
else
    if isvector(x), C = {x(:)}; else
        C = arrayfun(@(r) x(r,:), (1:size(x,1))', 'UniformOutput', false);
    end
end
end

function out = slice_any(x, mask)
if iscell(x)
    out = x(mask);
elseif ischar(x)
    out = cellstr(x(mask,:));
else
    out = x(mask,:);
end
end

function [fileCell, uniqueDays, uniqueFiles] = canonicalize_file_list(fileIDs)
fileCell   = to_cellstr(fileIDs);
dayKeys    = cellfun(@(s) s(1:6), fileCell, 'UniformOutput', false);
uniqueDays = unique(dayKeys,'stable');
uniqueFiles= unique(fileCell,'stable');
end

function cs = to_cellstr(x)
if iscell(x)
    cs = cellfun(@char, x(:), 'UniformOutput', false);
elseif ischar(x)
    cs = cellstr(x);
else
    error('Unsupported fileIDs type.');
end
end

function pickMask = first_minutes_file_filter(uniqueFiles, uniqueDays, filesPerDayTarget)
nF = numel(uniqueFiles);
pickMask = false(nF,1);
for di = 1:numel(uniqueDays)
    day = uniqueDays{di}; f = 0;
    for n = 1:nF
        if strncmp(uniqueFiles{n}, day, 6)
            if f < filesPerDayTarget
                pickMask(n) = true; f = f + 1;
            end
        end
    end
end
end

function S = set_in_struct(S, path, value)
if isempty(path), S = value; return; end
head = path{1};
if numel(path) == 1
    S.(head) = value;
else
    if ~isfield(S, head) || ~isstruct(S.(head)), S.(head) = struct(); end
    S.(head) = set_in_struct(S.(head), path(2:end), value);
end
end

function monDD = dayKey_to_MonDD(dayKey)
% dayKey 'yyMMdd' -> 'MonDD' (e.g., 'Jun18')
if ~ischar(dayKey) || numel(dayKey) < 6, monDD = char(dayKey); return; end
mm = str2double(dayKey(3:4)); dd = str2double(dayKey(5:6));
months = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};
if mm>=1 && mm<=12
    monDD = sprintf('%s%02d', months{mm}, dd);
else
    monDD = dayKey;
end
end

% original filter (unchanged)
function FiltArray = FilterEvents_FP(DataStruct, Criteria)
FName = Criteria.Fieldname; Comp = Criteria.Comparison; Val = Criteria.Value;
if numel(FName)~=numel(Comp) || numel(FName)~=numel(Val), error('Criteria length mismatch'); end
nRows = size_of_first_dim(DataStruct);
FiltArray = true(nRows,1);
for FN = 1:numel(FName)
    field = FName{FN};
    if ~isfield(DataStruct, field), error('Criteria field "%s" not found', field); end
    X = DataStruct.(field);
    switch Comp{FN}
        case 'gt'
            Ind = compare_all(X, @gt, Val{FN});
        case 'lt'
            Ind = compare_all(X, @lt, Val{FN});
        case 'equal'
            if iscell(X)
                Ind = strcmp(X, Val{FN});
            else
                Ind = (X == Val{FN});
            end
        otherwise
            error('Unknown comparison "%s"', Comp{FN});
    end

    FiltArray = FiltArray & Ind(:);
end
end

function n = size_of_first_dim(leaf)
if ~isfield(leaf,'data'), n = 0; return; end
D = leaf.data;
if iscell(D), n = numel(D);
elseif ischar(D), n = size(D,1);
else, n = size(D,1);
end
end

function Ind = compare_all(X, op, val)
if iscell(X)
    Ind = false(numel(X),1);
    for i = 1:numel(X)
        xi = X{i};
        Ind(i) = ~isempty(xi) && all(op(xi, val));
    end
else
    if isvector(X)
        Ind = op(X, val); Ind = Ind(:);
    else
        Ind = all(op(X, val), 2);
    end
end
end
