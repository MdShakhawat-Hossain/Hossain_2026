function [RestingBaselines] = CalculateRestingBaselines_FP_Shak(animalID,targetMinutes,trialDuration_sec,RestData)
% CalculateRestingBaselines_FP_Shak
% - Uses your FilterEvents_FP (Criteria.Fieldname/Comparison/Value)
% - Works for hierarchical leaves (e.g., RestData.CBV.Z_ACh) and direct leaves (e.g., RestData.binWhiskerAngle)
% - Ensures leaf.data is an N×1 cell so FilterEvents_FP sees one row per event

RestingBaselines = struct();
baselineType     = 'setDuration';

% ---- Your filter expects these exact field names and cell arrays ----
RestCriteria.Fieldname = {'durations'};
RestCriteria.Comparison = {'gt'};
RestCriteria.Value = {5};
puffCriteria.Fieldname = {'puffDistances'};
puffCriteria.Comparison = {'gt'};
puffCriteria.Value = {5};

dataTypes = fieldnames(RestData);

for dt = 1:numel(dataTypes)
    dataType = dataTypes{dt};
    fprintf('Calculating setDuration baselines for %s...\n', dataType);

    % Decide subDataTypes (direct vs hierarchical)
    if isfield(RestData.(dataType),'data')
        subDataTypes = {'__DIRECT__'};
    else
        subDataTypes = fieldnames(RestData.(dataType));
    end

    for sd = 1:numel(subDataTypes)
        subDataType = subDataTypes{sd};

        % ---- Get the correct leaf (struct with .data, .fileDates, etc.) ----
        node = getRestLeaf(RestData, dataType, subDataType);
        if isempty(node) || ~isstruct(node) || ~isfield(node,'data') || isempty(node.data)
            continue
        end

        % ---- Coerce node.data to N×1 cell so FilterEvents_FP sizes match ----
        node = ensureColumnCell(node);

        % ---- Run your filter (now sizes will match) ----
        try
            restLogical = FilterEvents_FP(node, RestCriteria);
        catch ME
            warning('FilterEvents failed for %s.%s: %s', dataType, subDataType, ME.message);
            continue
        end
        if ~any(restLogical), continue; end

        if ~isfield(node,'fileDates') || isempty(node.fileDates)
            continue
        end

        [uniqueDays,~,~] = GetUniqueDays_FP(node.fileDates);

        for d = 1:numel(uniqueDays)
            day   = uniqueDays{d};
            strDay= ConvertDate_FP(day);
            [~, dayInds] = GetDayInds_FP(node.fileDates, day);

            sel = false(size(restLogical));
            sel(dayInds) = true;
            sel = sel & restLogical;
            if ~any(sel), continue; end

            try
                [concatVec, nSeconds] = collect_baseline_samples(node.data, sel, node);
            catch ME
                warning('Sample collection error %s.%s (%s): %s', dataType, subDataType, strDay, ME.message);
                continue
            end
            if isempty(concatVec), continue; end

            mu  = mean(concatVec, 1, 'omitnan');
            sd  = std(concatVec, 0, 1, 'omitnan');
            sd(~isfinite(sd) | sd==0) = 1;

            % Where to store (direct uses the dataType itself as “subtype” key)
            if strcmp(subDataType,'__DIRECT__')
                sName = dataType;
            else
                sName = subDataType;
            end

            % Create tree and save
            if ~isfield(RestingBaselines, baselineType),                                  RestingBaselines.(baselineType) = struct(); end
            if ~isfield(RestingBaselines.(baselineType), dataType),                        RestingBaselines.(baselineType).(dataType) = struct(); end
            if ~isfield(RestingBaselines.(baselineType).(dataType), sName),                RestingBaselines.(baselineType).(dataType).(sName) = struct(); end

            RestingBaselines.(baselineType).(dataType).(sName).(strDay).mean     = mu;
            RestingBaselines.(baselineType).(dataType).(sName).(strDay).std      = sd;
            RestingBaselines.(baselineType).(dataType).(sName).(strDay).nSeconds = nSeconds;
        end
    end
end
end

% --------------------------- helpers ---------------------------

function node = getRestLeaf(RestData, dataType, subDataType)
node = [];
if ~isfield(RestData, dataType), return; end
if isfield(RestData.(dataType),'data')
    % direct leaf at top level
    node = RestData.(dataType);
else
    if isfield(RestData.(dataType), subDataType)
        node = RestData.(dataType).(subDataType);
    end
end
end

function node = ensureColumnCell(node)
% Make sure node.data is N×1 cell (one row per event), to match FilterEvents_FP.
if iscell(node.data)
    % If it's 1×N, transpose to N×1
    if size(node.data,1) == 1 && size(node.data,2) > 1
        node.data = node.data.';   % now N×1
    end
else
    % Numeric data -> wrap into a column cell array per event, where N must match event count
    % Use the length of node.duration (your RestData always carries per-event durations)
    if isfield(node,'duration') && ~isempty(node.duration)
        N = numel(node.duration);
        C = cell(N,1);
        % If you have numeric stacked events, you can split here if needed; otherwise keep empty
        for i = 1:N, C{i} = []; end
        node.data = C;
    else
        % As a safe fallback: wrap whole thing as one event
        node.data = {node.data};
    end
end
end

function [concatVec, nSeconds] = collect_baseline_samples(dataCell, selMask, node)
% Concatenate selected events across time into [N x C] (N samples, C channels).
% Assumes node has CBVCamSamplingRate or samplingRate{} set.

Fs = [];
if isfield(node,'CBVCamSamplingRate') && ~isempty(node.CBVCamSamplingRate)
    Fs = node.CBVCamSamplingRate;
elseif isfield(node,'samplingRate') && ~isempty(node.samplingRate) && iscell(node.samplingRate)
    Fs = node.samplingRate{1};
end
if isempty(Fs), Fs = 1; end

rows = find(selMask);
tmp = [];
for r = 1:numel(rows)
    X = dataCell{rows(r)};
    if isempty(X), continue; end
    % Make [C x W]
    if size(X,1) >= size(X,2)
        X = X.';  % now [C x W]
    end
    tmp = [tmp, X]; %#ok<AGROW>
end

% Return [N x C]
concatVec = tmp.';           % [Wtotal x C]
nSeconds  = size(concatVec,1)/Fs;
end
