function ManualDecisions = BuildManualDecisions_FromGlobal(GlobalNode)
% GlobalNode = ManualBaselineFileList.manualSelection.global
% Each GlobalNode.<MonDD> has:
%   .fileIDs     -> {F x 1} file ID strings
%   .timeWindows -> [F x 2] [start end] (seconds)

ManualDecisions = struct('fileIDs', {{}}, 'startTimes', {{}}, 'endTimes', {{}});

dayKeys = fieldnames(GlobalNode);
for d = 1:numel(dayKeys)
    dayKey = dayKeys{d};
    if ~isstruct(GlobalNode.(dayKey)), continue; end
    if ~isfield(GlobalNode.(dayKey),'fileIDs') || ~isfield(GlobalNode.(dayKey),'timeWindows'), continue; end

    fids = GlobalNode.(dayKey).fileIDs;
    wins = GlobalNode.(dayKey).timeWindows;

    if isempty(fids) || isempty(wins), continue; end
    if size(wins,2) ~= 2, error('timeWindows for %s must be [F x 2].', dayKey); end
    if numel(fids) ~= size(wins,1), error('fileIDs/timeWindows size mismatch in %s.', dayKey); end

    for i = 1:numel(fids)
        ManualDecisions.fileIDs{end+1,1}    = fids{i};      %#ok<AGROW>
        ManualDecisions.startTimes{end+1,1} = wins(i,1);    %#ok<AGROW>
        ManualDecisions.endTimes{end+1,1}   = wins(i,2);    %#ok<AGROW>
    end
end
end
