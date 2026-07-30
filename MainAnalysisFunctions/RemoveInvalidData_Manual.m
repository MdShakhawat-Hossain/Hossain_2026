function [decData,decFileIDs,decDurations,decEventTimes] = RemoveInvalidData_Manual(data,fileIDs,durations,eventTimes,ManualDecisions,animalID)
%________________________________________________________________________________________________________________________
% Purpose: Keep ONLY events that fall within manually-approved time windows.
%
% Supports two formats:
% 1) Legacy:
%       ManualDecisions.fileIDs     : {N×1} cellstr of fileIDs
%       ManualDecisions.startTimes  : {N×1} numeric/cell of start times (s)
%       ManualDecisions.endTimes    : {N×1} numeric/cell of end times (s)
%
% 2) New (your format):
%       ManualDecisions.manualSelection.global.<Day>.filesIDs    : {N×1} cell
%       ManualDecisions.manualSelection.global.<Day>.timeWindows : [N×2] double
%
% For each event row a, the event [startTime, endTime] must be fully contained
% within at least one allowed [start end] window for the matching fileID.
% FileID matching is done via a robust normalizer that:
%   - strips path/extension
%   - lowercases
%   - removes a leading "<animalID>_" prefix if present
%________________________________________________________________________________________________________________________

% ----------------------- Parameters (same as original) --------------------
trialDuration_sec = 3120;  % total recording length in seconds (adjust if needed)
offset            = 90;    % must be >= offset and <= trialDuration_sec - offset

% ----------------------- Build a map: fileID -> [K×2] windows --------------
fileToWindows = containers.Map('KeyType','char','ValueType','any');

if isstruct(ManualDecisions) && isfield(ManualDecisions,'manualSelection') && ...
        isfield(ManualDecisions.manualSelection,'global')
    % ----------- NEW FORMAT -----------
    dayNames = fieldnames(ManualDecisions.manualSelection.global);
    for d = 1:numel(dayNames)
        dayStruct = ManualDecisions.manualSelection.global.(dayNames{d});
        if ~isfield(dayStruct,'filesIDs') || ~isfield(dayStruct,'timeWindows')
            continue
        end
        filesIDs = dayStruct.filesIDs;          % {N×1} cell
        timeWins = dayStruct.timeWindows;       % [N×2] double

        for i = 1:numel(filesIDs)
            rawID = filesIDs{i};
            if isempty(rawID), continue; end
            manualFileID = normalizeFileID(rawID, animalID);

            if size(timeWins,2) ~= 2 || i > size(timeWins,1) || any(isnan(timeWins(i,:)))
                continue
            end

            win = timeWins(i,:);   % [start end]
            if ~isKey(fileToWindows, manualFileID)
                fileToWindows(manualFileID) = win;
            else
                fileToWindows(manualFileID) = [fileToWindows(manualFileID); win]; %#ok<AGROW>
            end
        end
    end

elseif isstruct(ManualDecisions) && isfield(ManualDecisions,'fileIDs') ...
        && isfield(ManualDecisions,'startTimes') && isfield(ManualDecisions,'endTimes')
    % ----------- LEGACY FORMAT -----------
    for i = 1:numel(ManualDecisions.fileIDs)
        rawID = ManualDecisions.fileIDs{i};
        manualFileID = normalizeFileID(rawID, animalID);

        sT = ManualDecisions.startTimes{i};
        eT = ManualDecisions.endTimes{i};
        if iscell(sT), sT = sT{1}; end
        if iscell(eT), eT = eT{1}; end
        if isempty(sT) || isempty(eT) || any(isnan([sT,eT]))
            continue
        end
        win = [sT, eT];

        if ~isKey(fileToWindows, manualFileID)
            fileToWindows(manualFileID) = win;
        else
            fileToWindows(manualFileID) = [fileToWindows(manualFileID); win]; %#ok<AGROW>
        end
    end
else
    error('ManualDecisions format not recognized. Expected ".manualSelection.global.<Day>..." or legacy fields.');
end

% ----------------------- Iterate events and keep valid ones ----------------
x = 0;
isDataCell = iscell(data);
decData = []; decFileIDs = {}; decDurations = []; decEventTimes = [];

for a = 1:size(data,1)
    fileID_raw = fileIDs{a,1};
    evtFileID  = normalizeFileID(fileID_raw, animalID);

    startTime = eventTimes(a,1);
    endTime   = startTime + durations(a,1);

    % Envelope bounds (offset)
    inEnvelope = (startTime >= offset) && (endTime <= (trialDuration_sec - offset));

    % Look up allowed windows for this file
    inManual = false;
    if isKey(fileToWindows, evtFileID)
        wins = fileToWindows(evtFileID);   % [K×2]
        inManual = any( startTime >= wins(:,1) & endTime <= wins(:,2) );
    end

    if inEnvelope && inManual
        x = x + 1;
        if isDataCell
            decData{x,1} = data{a,1};           %#ok<AGROW>
        else
            if isempty(decData); decData = zeros(0,size(data,2)); end
            decData(x,:) = data(a,:);           %#ok<AGROW>
        end
        decFileIDs{x,1}   = fileIDs{a,1};        %#ok<AGROW>
        decDurations(x,1) = durations(a,1);      %#ok<AGROW>
        decEventTimes(x,1)= eventTimes(a,1);     %#ok<AGROW>
    end
end

% Guarantee outputs exist with proper types if nothing passed the filters
if x == 0
    if isDataCell
        decData = cell(0,1);
    else
        decData = zeros(0,size(data,2));
    end
    decFileIDs   = cell(0,1);
    decDurations = zeros(0,1);
    decEventTimes= zeros(0,1);
end
end

% ============================ Local helpers ===============================
function key = normalizeFileID(rawID, animalID)
% Normalize file IDs for matching:
%  - strip path and extension
%  - lowercase
%  - strip leading "<animalID>_" prefix (case-insensitive) if present
if isempty(rawID), key = ''; return; end
if iscell(rawID), rawID = rawID{1}; end
rawID = char(rawID);
[~,name,~] = fileparts(rawID);
key = lower(strtrim(name));
if ~isempty(animalID)
    pref = [lower(char(animalID)) '_'];
    if strncmpi(key, pref, length(pref))
        key = key(length(pref)+1:end);
    end
end
% also collapse multiple spaces/underscores if any weirdness
key = regexprep(key,'\s+','_');
end
