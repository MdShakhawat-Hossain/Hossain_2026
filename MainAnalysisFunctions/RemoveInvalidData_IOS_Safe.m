function [decData,decFileIDs,decDurations,decEventTimes] = ...
    RemoveInvalidData_IOS_Safe(data,fileIDs,durations,eventTimes,ManualDecisions)

% Build a map: canonical fileID -> [N x 2] windows
winMap = containers.Map('KeyType','char','ValueType','any');
for b = 1:numel(ManualDecisions.fileIDs)
    fid_raw = ManualDecisions.fileIDs{b};
    fid     = canonical_file_id(fid_raw);
    st      = ManualDecisions.startTimes{b};
    en      = ManualDecisions.endTimes{b};
    if ~isKey(winMap, fid)
        winMap(fid) = [st, en];
    else
        winMap(fid) = [winMap(fid); st, en]; %#ok<AGROW>
    end
end

% Determine orientation: events x samples OR samples x events
nEvents = numel(fileIDs);
isCellData = iscell(data);

if isCellData
    evCount = numel(data);
    dataIsEventsRows = (evCount == nEvents);   % cell vector of events
    if ~dataIsEventsRows
        error('Cell data must be a 1-D cell array with one cell per event.');
    end
else
    [r,c] = size(data);
    if r == nEvents
        dataIsEventsRows = true;   % events are rows
    elseif c == nEvents
        dataIsEventsRows = false;  % events are columns
    else
        error('Data shape does not match number of events: [%d x %d] vs %d events.', r, c, nEvents);
    end
end

keepIdx = false(nEvents,1);

% Decide which events to keep
for a = 1:nEvents
    fid_event = canonical_file_id(fileIDs{a});
    if ~isKey(winMap, fid_event), continue; end
    t0 = eventTimes(a,1);
    t1 = t0 + durations(a,1);
    wins = winMap(fid_event);  % [N x 2]
    inAny = any( (t0 >= wins(:,1)) & (t1 <= wins(:,2)) );
    keepIdx(a) = inAny;
end

% Slice outputs
kept = find(keepIdx);
decFileIDs   = fileIDs(keepIdx);
decDurations = durations(keepIdx,:);
decEventTimes= eventTimes(keepIdx,:);

if isCellData
    decData = data(keepIdx);
else
    if dataIsEventsRows
        decData = data(keepIdx, :);
    else
        decData = data(:, keepIdx);
    end
end
end

% ---- helpers ----
function fid = canonical_file_id(name)
% Return 'DDMMYY_HH_MM_SS' from a variety of inputs:
%   'NEACh009_250618_11_47_01_ProcData.mat' -> '250618_11_47_01'
%   '250618_11_47_01'                        -> '250618_11_47_01'
%   '.../some/path/NEACh009_250618_11_47_01_RawData.mat' -> same
    if isempty(name), fid = ''; return; end
    [~,base,~] = fileparts(char(name));
    % try direct regex match on the basename
    m = regexp(base, '\d{6}_\d{2}_\d{2}_\d{2}', 'match', 'once');
    if ~isempty(m)
        fid = m; return
    end
    % if not found, try on the full string (path)
    m = regexp(char(name), '\d{6}_\d{2}_\d{2}_\d{2}', 'match', 'once');
    if ~isempty(m)
        fid = m; return
    end
    % fallback: if looks already like an ID, accept it
    if ~isempty(regexp(base, '^\d{6}_\d{2}_\d{2}_\d{2}$', 'once'))
        fid = base; return
    end
    % last resort: attempt last 4 underscore groups
    parts = split(base,'_');
    if numel(parts) >= 4
        fid = strjoin(parts(end-3:end), '_');
    else
        fid = base; % give back what we can
    end
end
