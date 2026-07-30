function [ManualTimes, ManualBaselineFileList] = CalculateManualBaselineTimes_ONLY_FP_GRABNE(~, procDataFileIDs, override)
% CalculateManualBaselineTimes_ONLY_FP_GRABNE
% Simple + robust:
%   1) Load <animal>_ManualBaselineTimes_ONLY.mat (ManualTimes.global.<day>)
%   2) Also load legacy <animal>_ManualBaselineFileList.mat (ManualDecisions.*) to fill gaps
%   3) Use containers.Map for (fileID -> [tStart tEnd]) per day (no invalid field names)
%   4) If already saved & ~override: skip prompt; print DEBUG and continue
%   5) If missing or override: prompt (uses your PlotProcSignalsAndSelectWindow_FP; numeric fallback)
%
% Saves: <animal>_ManualBaselineTimes_ONLY.mat with ManualTimes + ManualBaselineFileList

if nargin < 3 || isempty(override), override = false; end

% Gather *_ProcData.mat if not provided
if nargin < 2 || isempty(procDataFileIDs)
    P = dir('*_ProcData.mat');
    if isempty(P)
        error('No *_ProcData.mat files found in the current directory.');
    end
    procDataFileIDs = char({P.name}');
end

% Animal ID + paths
[animalID, ~, ~] = GetFileInfo_FP(strtrim(procDataFileIDs(1,:)));
timesOnlyPath = [animalID '_ManualBaselineTimes_ONLY.mat'];
legacyPath    = [animalID '_ManualBaselineFileList.mat'];

% ----------------------------------------------------------------------
% Build in-memory EXISTING maps: MapByDay.(day) = containers.Map(fileID -> [t1 t2])
% ----------------------------------------------------------------------
MapByDay = struct();

% 1) New format first: ManualTimes.global.<day>
if exist(timesOnlyPath,'file') == 2
    S = load(timesOnlyPath);
    if isfield(S,'ManualTimes') && isfield(S.ManualTimes,'global')
        days = fieldnames(S.ManualTimes.global);
        for i = 1:numel(days)
            day = days{i};
            rec = S.ManualTimes.global.(day);
            if ~isfield(MapByDay, day)
                MapByDay.(day) = containers.Map('KeyType','char','ValueType','any');
            end
            if isfield(rec,'fileIDs') && isfield(rec,'timeWindows') && ~isempty(rec.fileIDs)
                for k = 1:numel(rec.fileIDs)
                    fid = rec.fileIDs{k};
                    if isempty(fid), continue; end
                    MapByDay.(day)(fid) = rec.timeWindows(k,:);
                end
            end
        end
    end
end

% 2) Legacy fallback: ManualBaselineFileList.mat -> ManualDecisions
if exist(legacyPath,'file') == 2
    S2 = load(legacyPath);
    if isfield(S2,'ManualDecisions')
        MD = S2.ManualDecisions;
        if isfield(MD,'fileIDs') && ~isempty(MD.fileIDs) && ...
           isfield(MD,'startTimes') && isfield(MD,'endTimes')
            fidsFull = MD.fileIDs(:);
            for i = 1:numel(fidsFull)
                try
                    fullName = fidsFull{i};
                    if isempty(fullName), continue; end
                    [~, fdate, shortID] = GetFileInfo_FP(fullName);
                    day = ConvertDate_FP(fdate);
                    tStart = MD.startTimes(i);
                    tEnd   = MD.endTimes(i);
                    if ~isfinite(tStart) || ~isfinite(tEnd), continue; end
                    if ~isfield(MapByDay, day)
                        MapByDay.(day) = containers.Map('KeyType','char','ValueType','any');
                    end
                    % Only fill if missing (new format is authoritative)
                    if ~isKey(MapByDay.(day), shortID)
                        MapByDay.(day)(shortID) = [tStart tEnd];
                    end
                catch
                    % skip bad rows quietly
                end
            end
        end
    end
end

% ----------------------------------------------------------------------
% Seed outputs from MapByDay (so caller always gets full picture)
% ----------------------------------------------------------------------
ManualTimes = struct();                   ManualTimes.global = struct();
ManualBaselineFileList = struct();        ManualBaselineFileList.manualSelection.global = struct();

daysSeed = fieldnames(MapByDay);
for i = 1:numel(daysSeed)
    day = daysSeed{i};
    M = MapByDay.(day);
    keys = M.keys;
    tw   = zeros(numel(keys),2);
    for k = 1:numel(keys), tw(k,:) = M(keys{k}); end
    ManualTimes.global.(day).fileIDs    = keys(:);
    ManualTimes.global.(day).timeWindows = tw;
    ManualBaselineFileList.manualSelection.global.(day).fileIDs    = keys(:);
    ManualBaselineFileList.manualSelection.global.(day).timeWindows = tw;
end

% ----------------------------------------------------------------------
% Iterate files: skip if saved & ~override; otherwise prompt and save
% ----------------------------------------------------------------------
fprintf('\n=== Manual baseline selection (one window per file) ===\n');

nFiles = size(procDataFileIDs,1);
for i = 1:nFiles
    f = strtrim(procDataFileIDs(i,:));
    [~, fdate, fid] = GetFileInfo_FP(f);
    day = ConvertDate_FP(fdate);

    % Ensure day map exists
    if ~isfield(MapByDay, day)
        MapByDay.(day) = containers.Map('KeyType','char','ValueType','any');
    end

    % Check existing
    if isKey(MapByDay.(day), fid)
        tw = MapByDay.(day)(fid);
        fprintf('  [%d/%d] %s (%s) DEBUG: FOUND [%g, %g] — %s\n', ...
                i, nFiles, fid, day, tw(1), tw(2), iif(~override,'skip','override'));
        if ~override
            continue
        end
    else
        fprintf('  [%d/%d] %s (%s) DEBUG: MISSING — will prompt\n', i, nFiles, fid, day);
    end

    % Try your plotting helper
    tWin = []; used = false;
    try
        [tWin, used] = PlotProcSignalsAndSelectWindow_FP(f);
    catch
        % Plain numeric fallback; default [10 3100]
        fprintf('    enter start,end seconds [10 3100] or q to quit: ');
        str = strtrim(input('','s'));
        if any(strcmpi(str,{'q','quit','exit'}))
            fprintf('  -> quitting.\n'); break;
        end
        if isempty(str)
            tWin = [10 3100]; used = true;
        else
            vals = sscanf(str,'%f %f');
            if numel(vals) == 2, tWin = [min(vals) max(vals)]; used = true; end
        end
    end

    if ~used || isempty(tWin) || numel(tWin) ~= 2 || ~all(isfinite(tWin))
        fprintf('    -> no valid window. skipping.\n');
        continue
    end

    % Save in map
    MapByDay.(day)(fid) = tWin;

    % Upsert into outputs
    [ManualTimes, ManualBaselineFileList] = upsertOut(ManualTimes, ManualBaselineFileList, day, fid, tWin);

    fprintf('    -> saved window [%0.2f, %0.2f] sec\n', tWin(1), tWin(2));
end

% Save back to Times_ONLY file
save(timesOnlyPath, 'ManualTimes', 'ManualBaselineFileList', '-v7.3');
fprintf('\nSaved to: %s\n', timesOnlyPath);
end

% ----------------- helpers -----------------
function s = iif(cond, a, b)
if cond, s=a; else, s=b; end
end

function [MT, MBL] = upsertOut(MT, MBL, day, fid, tw)
% ensure fields
if ~isfield(MT,'global'), MT.global = struct(); end
if ~isfield(MT.global, day)
    MT.global.(day).fileIDs = {};
    MT.global.(day).timeWindows = zeros(0,2);
end
if ~isfield(MBL,'manualSelection'), MBL.manualSelection = struct(); end
if ~isfield(MBL.manualSelection,'global'), MBL.manualSelection.global = struct(); end
if ~isfield(MBL.manualSelection.global, day)
    MBL.manualSelection.global.(day).fileIDs = {};
    MBL.manualSelection.global.(day).timeWindows = zeros(0,2);
end

% upsert MT
rec = MT.global.(day);
idx = find(strcmp(rec.fileIDs, fid), 1);
if isempty(idx)
    rec.fileIDs{end+1,1} = fid;
    rec.timeWindows(end+1,:) = tw;
else
    rec.timeWindows(idx,:) = tw;
end
MT.global.(day) = rec;

% upsert MBL
rec2 = MBL.manualSelection.global.(day);
idx2 = find(strcmp(rec2.fileIDs, fid), 1);
if isempty(idx2)
    rec2.fileIDs{end+1,1} = fid;
    rec2.timeWindows(end+1,:) = tw;
else
    rec2.timeWindows(idx2,:) = tw;
end
MBL.manualSelection.global.(day) = rec2;
end
