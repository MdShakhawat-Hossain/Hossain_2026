function ManualDecisions = BuildManualDecisions_FromManualTimes(ManualTimes)
% Convert your ManualTimes structure into the legacy ManualDecisions format:
%   ManualDecisions.fileIDs   : {N x 1} cell of fileID strings (e.g., '250618_11_47_01')
%   ManualDecisions.startTimes: {N x 1} cell of doubles (seconds)
%   ManualDecisions.endTimes  : {N x 1} cell of doubles (seconds)

ManualDecisions = struct('fileIDs', {{}}, 'startTimes', {{}}, 'endTimes', {{}});

% Your data lives under ManualTimes.global.<MonDD>
if isfield(ManualTimes,'global')
    dayNodes = fieldnames(ManualTimes.global);
else
    % fallback if you stored days at the top level (rare)
    dayNodes = fieldnames(ManualTimes);
end

for d = 1:numel(dayNodes)
    dayKey = dayNodes{d};
    if isfield(ManualTimes,'global')
        node = ManualTimes.global.(dayKey);
    else
        node = ManualTimes.(dayKey);
    end
    if ~isstruct(node), continue; end
    if ~isfield(node,'fileIDs') || ~isfield(node,'timeWindows')
        continue
    end

    fids = node.fileIDs;          % {F x 1} cell of fileID strings
    wins = node.timeWindows;      % [F x 2] [start end] seconds

    if isempty(fids) || isempty(wins), continue; end
    if size(wins,2) ~= 2
        error('timeWindows for %s must be F x 2 [start end].', dayKey);
    end
    if numel(fids) ~= size(wins,1)
        error('fileIDs and timeWindows row count mismatch in %s.', dayKey);
    end

    for i = 1:numel(fids)
        ManualDecisions.fileIDs{end+1,1}    = fids{i};       %#ok<AGROW>
        ManualDecisions.startTimes{end+1,1} = wins(i,1);     %#ok<AGROW>
        ManualDecisions.endTimes{end+1,1}   = wins(i,2);     %#ok<AGROW>
    end
end
end
