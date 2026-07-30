function [decData,decFileIDs,decDurations,decEventTimes] = RemoveSleepData(data,fileIDs,durations,eventTimes,AnimalID)
% Keep events that are awake per ProcData.sleep.logicals.Manual.awakeLogical,
% sampled in 5 s bins around the event.
%
% This version is robust to:
% - No events surviving (outputs returned as empty arrays of correct type)
% - Missing *_ProcData.mat files (skips event, warns)
% - Out-of-bounds indices
% - fileIDs with paths/extensions

% Pre-init outputs to correct shapes/types
isDataCell = iscell(data);
if isDataCell
    decData = cell(0,1);
else
    decData = zeros(0, size(data,2));
end
decFileIDs    = cell(0,1);
decDurations  = zeros(0,1);
decEventTimes = zeros(0,1);

x = 0;
nRows = size(data,1);
for a = 1:nRows
    % ---- Normalize fileID and build ProcData filename ----
    rawFileID = fileIDs{a,1};
    if iscell(rawFileID), rawFileID = rawFileID{1}; end
    rawFileID = char(rawFileID);
    [~, baseName, ~] = fileparts(rawFileID);      % strip path/ext
    % Your naming: <AnimalID>_<fileID>_ProcData.mat
    ProcFileName = [char(AnimalID) '_' baseName '_ProcData.mat'];

    if ~exist(ProcFileName,'file')
        warning('RemoveSleepData:MissingProc', 'Missing ProcData file: %s. Skipping event.', ProcFileName);
        continue
    end

    try
        S = load(ProcFileName);
    catch ME
        warning('RemoveSleepData:LoadError','Could not load %s (%s). Skipping event.', ProcFileName, ME.message);
        continue
    end

    if ~isfield(S,'ProcData') || ~isfield(S.ProcData,'sleep') || ...
       ~isfield(S.ProcData.sleep,'logicals') || ~isfield(S.ProcData.sleep.logicals,'Manual') || ...
       ~isfield(S.ProcData.sleep.logicals.Manual,'awakeLogical')
        warning('RemoveSleepData:NoAwakeLogical','No Manual.awakeLogical in %s. Skipping event.', ProcFileName);
        continue
    end

    awakeLogical = S.ProcData.sleep.logicals.Manual.awakeLogical;
    % Safety: ensure column vector of logicals
    awakeLogical = logical(awakeLogical(:));
    N = numel(awakeLogical);

    % ---- 5 s binning index around event ----
    % Original: Pre = ceil(t/5) - 1; Stim = ceil(t/5)
    t = eventTimes(a,1);
    stimIdx = ceil(t/5);
    preIdx  = stimIdx - 1;

    % Bound indices and ensure preIdx <= stimIdx and both >=1
    if stimIdx < 1, stimIdx = 1; end
    if preIdx  < 1,  preIdx  = 1; end
    if stimIdx > N, stimIdx = N; end
    if preIdx  > N,  preIdx  = N; end
    if preIdx > stimIdx
        preIdx = stimIdx;  % degenerate 1-sample window is fine
    end

    % ---- Awake check ----
    seg = awakeLogical(preIdx:stimIdx);
    SleepNumber = sum(seg);      % In your original code: 0 => keep
    if SleepNumber == 0
        x = x + 1;
        if isDataCell
            decData{x,1} = data{a,1};
        else
            decData(x,:) = data(a,:);
        end
        decFileIDs{x,1}    = fileIDs{a,1};
        decDurations(x,1)  = durations(a,1);
        decEventTimes(x,1) = eventTimes(a,1);
    end
end

% Outputs already initialized to correct empty types if x==0
end
