function RB_man = CalculateManualRestingBaselines_FromTimes_FP_Optimized(RestData, ManualTimes)
%________________________________________________________________________________________________________________________
%
% Purpose:
%   Compute per-day/manual baselines (mean/std) using the stored manual time windows.
%   Compatible with both hierarchical (e.g., CBV.P_NE) and direct (e.g., whiskerAngle, forceSensor) data streams.
%
% Output:
%   RB_man.manualSelection.(dataType)[.(subDataType)].(date).mean/std
%
%   Example:
%       RB_man.manualSelection.CBV.P_NE.2024_07_15.mean
%       RB_man.manualSelection.whiskerAngle.2024_07_15.mean
%
%________________________________________________________________________________________________________________________

RB_man = struct();

if isempty(ManualTimes) || ~isstruct(ManualTimes)
    warning('ManualTimes is empty or invalid; manualSelection baselines will be empty.');
    return
end

% ========================================================================
% LOOP OVER TOP-LEVEL DATA CATEGORIES
% ========================================================================
mainCats = fieldnames(ManualTimes);
for c = 1:numel(mainCats)
    catName = mainCats{c};
    if ~isfield(RestData, catName)
        continue
    end

    % Create category container
    RB_man.manualSelection.(catName) = struct();
    catData = RestData.(catName);

    % Determine if this category has subtypes (CBV.P_NE) or is direct (whiskerAngle)
    if isstruct(catData) && ~isfield(catData, 'data')
        subCats = fieldnames(catData);
        hasSubtypes = true;
    else
        subCats = {};
        hasSubtypes = false;
    end

    % Loop over days in ManualTimes for this category
    Days = fieldnames(ManualTimes.(catName));
    for d = 1:numel(Days)
        day = Days{d};

        if hasSubtypes
            % ============================================================
            % Hierarchical category: CBV.P_NE, GFP.Z_ACh, etc.
            % ============================================================
            for s = 1:numel(subCats)
                sub = subCats{s};
                if ~isfield(catData.(sub), day)
                    continue
                end
                node = catData.(sub).(day);
                stats = local_compute_mean_std_from_node(node);
                RB_man.manualSelection.(catName).(sub).(day) = stats;
            end
        else
            % ============================================================
            % Direct category: whiskerAngle, forceSensor, etc.
            % ============================================================
            if isfield(catData, day)
                node = catData.(day);
                stats = local_compute_mean_std_from_node(node);
                RB_man.manualSelection.(catName).(day) = stats;
            end
        end
    end
end
end

% ========================================================================
% HELPER FUNCTION
% ========================================================================
function stats = local_compute_mean_std_from_node(node)
% Compute mean/std from a node in RestData.<cat>.<sub>.(day)
% If .mean/.std already exist → pass through
% Else if .data exists → compute from its contents.

stats = struct();

if isfield(node,'mean') && isfield(node,'std')
    stats.mean = node.mean;
    stats.std  = node.std;
    return
end

if isfield(node,'data')
    X = node.data;
    try
        if iscell(X)
            catX = [];
            for k = 1:numel(X)
                if isempty(X{k}), continue; end
                xk = X{k};
                if ~isvector(xk)
                    xk = xk(:);
                end
                catX = [catX; xk]; %#ok<AGROW>
            end
        else
            catX = X(:);
        end
        stats.mean = mean(catX,'omitnan');
        stats.std  = std(catX,0,'omitnan');
        if ~isfinite(stats.std) || stats.std == 0
            stats.std = 1;
        end
        return
    catch
        % If failed, fall back to defaults
    end
end

% Default non-breaking fallback
stats.mean = 0;
stats.std  = 1;
end
