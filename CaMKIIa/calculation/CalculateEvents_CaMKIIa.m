function CalculateEvents_CaMKIIa(sourceDir, mouseIDs, varargin)
% PURPOSE Fresh CaMKIIa calculation with separate read-only input and output paths.
% INPUT sourceDir (CombinedImaging), followed by original arguments below.
% OUTPUT original numerical structure; blocks 1-4 are saved by the runner.
% SOURCE MainScriptAnalysis/Analyze_Events_Sleep_Categories_SingleBaseline.m (original unchanged).
% SAFETY sourceDir is read only; rootFolder/output working directory is in tests.
AssertCalculationPaths_CaMKIIa(sourceDir,pwd);
% Analyze_Events (sleep-categorized evoked responses)
%
% This version:
% - Removes activity-dependent subsets (PreActive/PreInactive etc.)
% - Categorizes events by sleep state using ProcData.sleep.logicals.Manual.*
% - Batches ProcData loads per mouse by unique fileIDs (loads each ProcData once)
% - Adds SummaryCounts (counts per category) saved to SummaryCounts_sleep_SingleBaseline.mat
% - Supports force rerun / skip logic
%
% Output files (root-level):
%   Stim_results_sleep_SingleBaseline.mat
%   OptoStim_results_sleep_SingleBaseline.mat
%   Whisk_results_sleep_SingleBaseline.mat
%   Movement_results_sleep_SingleBaseline.mat
%   SummaryCounts_sleep_SingleBaseline.mat
%
% Sleep categories per set:
%   All, Awake, NREM, REM, NREM_nW, REM_nW, NREM_W, REM_W
%
% Options:
%   'doStim'     (true)
%   'doOpto'     (true)
%   'doWhisk'    (true)
%   'doMovement' (true)
%
%   'forceStim'  (false)  - rerun Stim for mouse if already present
%   'forceOpto'  (false)
%   'forceWhisk' (false)
%   'forceMove'  (false)
%   'forceRerun' (false)  - master force for all modalities
%
%   'skipAnimalIfExists' (false)
%     - if true and not forceRerun: if all requested analyses already exist for this mouse,
%       skip the mouse early (fast).
%
%   'sleepMode'  ('5s')   - '5s' uses 624 bins (5s), '1s' upsamples to 3120 (1 Hz)
%
%   'firstProcDataStimOnly' (false)
%     - if true, Stim analysis only uses stimulation events from the
%       first ProcData file of each recording day.
%     - Opto, Whisk, and Movement are unchanged.
% Example:
%   Analyze_Events({'NEACh056','NEACh059'}, 'sleepMode','5s', 'forceRerun',false);

% --------------------------- parse inputs ---------------------------
p = inputParser;
addParameter(p,'doStim',true,@islogical);
addParameter(p,'doOpto',true,@islogical);
addParameter(p,'doWhisk',true,@islogical);
addParameter(p,'doMovement',true,@islogical);

addParameter(p,'forceStim',false,@islogical);
addParameter(p,'forceOpto',false,@islogical);
addParameter(p,'forceWhisk',false,@islogical);
addParameter(p,'forceMove',false,@islogical);
addParameter(p,'forceRerun',false,@islogical);

addParameter(p,'skipAnimalIfExists',false,@islogical);
addParameter(p,'firstProcDataStimOnly',false,@islogical);

% Cache output control
addParameter(p,'saveCompactData',true,@islogical);
addParameter(p,'saveFullData',false,@islogical);

% Per-animal data location / crash-safety options
%   dataRoot        : if given, animal data are read from <dataRoot>\<animalID>\CombinedImaging
%                     (lets ONE call process many animals; sourceDir is then only used for the path check)
%   checkpointEvery : save caches after every N processed animals (0 = only at the end)
%   backupExisting  : keep existing cache files as *_backup_<timestamp>.mat on the first write
addParameter(p,'dataRoot','',@(x)ischar(x)||isstring(x));
addParameter(p,'checkpointEvery',1,@isnumeric);
addParameter(p,'backupExisting',false,@islogical);
%   startFresh      : ignore the existing event caches (rebuild from scratch; other animals dropped)
addParameter(p,'startFresh',false,@islogical);

addParameter(p,'sleepMode','5s',@(s)ischar(s)||isstring(s));
parse(p,varargin{:});
opt = p.Results;
opt.sleepMode = char(opt.sleepMode);
opt.dataRoot = char(opt.dataRoot);

% master force override
if opt.forceRerun
    opt.forceStim  = true;
    opt.forceOpto  = true;
    opt.forceWhisk = true;
    opt.forceMove  = true;
end

root = pwd;

% ---------------------- load existing results -----------------------
% If a full cache is being maintained, build on the full cache.
% Otherwise build on the compact cache.
Stim_results=struct(); OptoStim_results=struct(); Whisk_results=struct(); Movement_results=struct();

if opt.saveFullData
    stimLoad  = 'Stim_results_sleep_SingleBaseline_full.mat';
    optoLoad  = 'OptoStim_results_sleep_SingleBaseline_full.mat';
    whiskLoad = 'Whisk_results_sleep_SingleBaseline_full.mat';
    moveLoad  = 'Movement_results_sleep_SingleBaseline_full.mat';
else
    stimLoad  = 'Stim_results_sleep_SingleBaseline_compact.mat';
    optoLoad  = 'OptoStim_results_sleep_SingleBaseline_compact.mat';
    whiskLoad = 'Whisk_results_sleep_SingleBaseline_compact.mat';
    moveLoad  = 'Movement_results_sleep_SingleBaseline_compact.mat';
end

if opt.doStim && ~opt.startFresh, Stim_results=tryLoadRoot(stimLoad); end
if opt.doOpto && ~opt.startFresh, OptoStim_results=tryLoadRoot(optoLoad); end
if opt.doWhisk && ~opt.startFresh, Whisk_results=tryLoadRoot(whiskLoad); end
if opt.doMovement && ~opt.startFresh, Movement_results=tryLoadRoot(moveLoad); end
SummaryCounts = tryLoadRoot('SummaryCounts_sleep_SingleBaseline.mat');

% --------------------------- parameters -----------------------------
StimTypes = {'LPadSol','RPadSol','AudSol'};

WhiskBins = { ...
    struct('name','Whisk_0p5_to_2',  'min',0.5, 'max',2), ...
    struct('name','Whisk_2_to_5',    'min',2,   'max',5), ...
    struct('name','Whisk_5_to_Inf',  'min',5,   'max',Inf) ...
};
MoveBins = { ...
    struct('name','Move_2p5_to_5',   'min',2.5, 'max',5), ...
    struct('name','Move_5_to_10',    'min',5,   'max',10), ...
    struct('name','Move_10_to_Inf',  'min',10,  'max',Inf) ...
};

%%                              MAIN LOOP

nDone = 0; nSaved = 0; backupNow = opt.backupExisting;
for m = 1:numel(mouseIDs)
    animalID = mouseIDs{m};
    if isempty(opt.dataRoot)
        dataDir = sourceDir;
    else
        dataDir = fullfile(opt.dataRoot,animalID,'CombinedImaging');
    end
    if ~exist(dataDir,'dir')
        warning('[%s] Missing directory: %s', animalID, dataDir);
        continue;
    end

    % fast skip if everything requested already exists
    if opt.skipAnimalIfExists && ~opt.forceRerun
        stimDone  = ~opt.doStim     || (isfield(Stim_results, animalID)     && ~opt.forceStim);
        optoDone  = ~opt.doOpto     || (isfield(OptoStim_results, animalID) && ~opt.forceOpto);
        whiskDone = ~opt.doWhisk    || (isfield(Whisk_results, animalID)    && ~opt.forceWhisk);
        moveDone  = ~opt.doMovement || (isfield(Movement_results, animalID) && ~opt.forceMove);
        if stimDone && optoDone && whiskDone && moveDone
            fprintf('[%s] Skipping (all requested analyses already exist).\n', animalID);
            continue;
        end
    end

    [EventData, AllSpecData] = loadMouseData(dataDir);
    if isempty(EventData)
        warning('[%s] No EventData loaded.', animalID);
        continue;
    end

    [stimFiles, stimTimes, stimNames] = getStimTriplets(EventData);
    [optoFiles, optoTimes]           = getOptoTriplets(EventData);
    
    % Keep the complete stimulation list for overlap removal in the
    % Whisk and Movement analyses.
    stimFilesForAnalysis = stimFiles;
    stimTimesForAnalysis = stimTimes;
    stimNamesForAnalysis = stimNames;
    
    % Optional: restrict only the Stim analysis to the first ProcData file
    % of each recording day.
    if opt.firstProcDataStimOnly && ~isempty(stimFiles)
        firstFileMask = eventsFromFirstProcDataOfDay( ...
            stimFiles, animalID, dataDir);
    
        stimFilesForAnalysis = stimFiles(firstFileMask);
        stimTimesForAnalysis = stimTimes(firstFileMask);
        stimNamesForAnalysis = stimNames(firstFileMask);
    
        fprintf('[%s] First-ProcData Stim filter: kept %d of %d stimulation events.\n', ...
            animalID, numel(stimTimesForAnalysis), numel(stimTimes));
    end
    
    % Build the cache using all events, not only the filtered stimulation list.
    % Read sleep labels only for requested event types.
    neededFileIDs={};
    if opt.doStim, neededFileIDs=[neededFileIDs;stimFilesForAnalysis(:)]; end
    if opt.doOpto, neededFileIDs=[neededFileIDs;optoFiles(:)]; end
    for eventName={'whisk','movement'}
        wanted=(strcmp(eventName{1},'whisk')&&opt.doWhisk)||(strcmp(eventName{1},'movement')&&opt.doMovement);
        if wanted
            node=getNode(EventData,'CBV','P_NE',eventName{1});
            if isfield(node,'fileIDs'), neededFileIDs=[neededFileIDs;node.fileIDs(:)]; end
        end
    end
    neededFileIDs=unique(neededFileIDs);

    sleepCache    = buildSleepCache(dataDir, animalID, neededFileIDs, opt.sleepMode);

    % =================================================================
    %                               STIM
    % =================================================================
    if opt.doStim
        if ~isfield(Stim_results, animalID) || opt.forceStim
            S = struct();

            if isempty(stimTimesForAnalysis) || isempty(stimFilesForAnalysis)
                fprintf('[%s] No non-opto stimuli.\n', animalID);
            else
                for sIdx = 1:numel(StimTypes)
                    sol = StimTypes{sIdx};
                    maskSol = strcmpi(stimNamesForAnalysis, sol);

                    f = stimFilesForAnalysis(maskSol);
                    t = stimTimesForAnalysis(maskSol);

                    if isempty(f), continue; end

                    sm = sleepMasksForEvents(sleepCache, f, t);

                    Sol_out = struct();
                    Sol_out.All      = extractSignalsForSet(EventData,'stim', f,             t,             AllSpecData, animalID, dataDir);
                    Sol_out.Awake    = extractSignalsForSet(EventData,'stim', f(sm.Awake),   t(sm.Awake),   AllSpecData, animalID, dataDir);
                    Sol_out.NREM     = extractSignalsForSet(EventData,'stim', f(sm.NREM),    t(sm.NREM),    AllSpecData, animalID, dataDir);
                    Sol_out.REM      = extractSignalsForSet(EventData,'stim', f(sm.REM),     t(sm.REM),     AllSpecData, animalID, dataDir);
                    Sol_out.NREM_nW  = extractSignalsForSet(EventData,'stim', f(sm.NREM_nW), t(sm.NREM_nW), AllSpecData, animalID, dataDir);
                    Sol_out.REM_nW   = extractSignalsForSet(EventData,'stim', f(sm.REM_nW),  t(sm.REM_nW),  AllSpecData, animalID, dataDir);
                    Sol_out.NREM_W   = extractSignalsForSet(EventData,'stim', f(sm.NREM_W),  t(sm.NREM_W),  AllSpecData, animalID, dataDir);
                    Sol_out.REM_W    = extractSignalsForSet(EventData,'stim', f(sm.REM_W),   t(sm.REM_W),   AllSpecData, animalID, dataDir);

                    fprintf('[%s] Stim.%s.All: %d\n',     animalID, sol, Sol_out.All.count);
                    fprintf('[%s] Stim.%s.Awake: %d\n',   animalID, sol, Sol_out.Awake.count);
                    fprintf('[%s] Stim.%s.NREM: %d\n',    animalID, sol, Sol_out.NREM.count);
                    fprintf('[%s] Stim.%s.REM: %d\n',     animalID, sol, Sol_out.REM.count);
                    fprintf('[%s] Stim.%s.NREM_nW: %d\n', animalID, sol, Sol_out.NREM_nW.count);
                    fprintf('[%s] Stim.%s.REM_nW: %d\n',  animalID, sol, Sol_out.REM_nW.count);
                    fprintf('[%s] Stim.%s.NREM_W: %d\n',  animalID, sol, Sol_out.NREM_W.count);
                    fprintf('[%s] Stim.%s.REM_W: %d\n',   animalID, sol, Sol_out.REM_W.count);

                    S.(sol) = Sol_out;
                    SummaryCounts = updateSummaryCounts(SummaryCounts, animalID, 'Stim', sol, Sol_out);
                end
            end

            Stim_results.(animalID) = S;
            fprintf('[%s] Finished Stim_results_sleep in memory.\n', animalID);
        end
    end

    % =================================================================
    %                               OPTO
    % =================================================================
    if opt.doOpto
        if ~isfield(OptoStim_results, animalID) || opt.forceOpto
            O = struct();

            if isempty(optoTimes) || isempty(optoFiles)
                O = initCategoryResultStructEmpty();
            else
                f = optoFiles;
                t = optoTimes;
                sm = sleepMasksForEvents(sleepCache, f, t);

                O.All      = extractSignalsForSet(EventData,'stim', f,             t,             AllSpecData, animalID, dataDir);
                O.Awake    = extractSignalsForSet(EventData,'stim', f(sm.Awake),   t(sm.Awake),   AllSpecData, animalID, dataDir);
                O.NREM     = extractSignalsForSet(EventData,'stim', f(sm.NREM),    t(sm.NREM),    AllSpecData, animalID, dataDir);
                O.REM      = extractSignalsForSet(EventData,'stim', f(sm.REM),     t(sm.REM),     AllSpecData, animalID, dataDir);
                O.NREM_nW  = extractSignalsForSet(EventData,'stim', f(sm.NREM_nW), t(sm.NREM_nW), AllSpecData, animalID, dataDir);
                O.REM_nW   = extractSignalsForSet(EventData,'stim', f(sm.REM_nW),  t(sm.REM_nW),  AllSpecData, animalID, dataDir);
                O.NREM_W   = extractSignalsForSet(EventData,'stim', f(sm.NREM_W),  t(sm.NREM_W),  AllSpecData, animalID, dataDir);
                O.REM_W    = extractSignalsForSet(EventData,'stim', f(sm.REM_W),   t(sm.REM_W),   AllSpecData, animalID, dataDir);
            end

            fprintf('[%s] Opto.All: %d\n',     animalID, O.All.count);
            fprintf('[%s] Opto.Awake: %d\n',   animalID, O.Awake.count);
            fprintf('[%s] Opto.NREM: %d\n',    animalID, O.NREM.count);
            fprintf('[%s] Opto.REM: %d\n',     animalID, O.REM.count);
            fprintf('[%s] Opto.NREM_nW: %d\n', animalID, O.NREM_nW.count);
            fprintf('[%s] Opto.REM_nW: %d\n',  animalID, O.REM_nW.count);
            fprintf('[%s] Opto.NREM_W: %d\n',  animalID, O.NREM_W.count);
            fprintf('[%s] Opto.REM_W: %d\n',   animalID, O.REM_W.count);

            OptoStim_results.(animalID) = O;
            SummaryCounts = updateSummaryCounts(SummaryCounts, animalID, 'Opto', 'AllOpto', O);

            fprintf('[%s] Finished OptoStim_results_sleep in memory.\n', animalID);
        end
    end

    % =================================================================
    %                               WHISK
    % =================================================================
    if opt.doWhisk
        if ~isfield(Whisk_results, animalID) || opt.forceWhisk
            [W, SummaryCounts] = extractDurationBinnedSleep(EventData, 'whisk', WhiskBins, stimFiles, stimTimes, optoFiles, optoTimes, ...
                animalID, sleepCache, SummaryCounts, dataDir);

            Whisk_results.(animalID) = W;
            fprintf('[%s] Finished Whisk_results_sleep in memory.\n', animalID);
        end
    end

    % =================================================================
    %                              MOVEMENT
    % =================================================================
    if opt.doMovement
        if ~isfield(Movement_results, animalID) || opt.forceMove
            [M, SummaryCounts] = extractDurationBinnedSleep(EventData, 'movement', MoveBins, stimFiles, stimTimes, optoFiles, optoTimes, ...
                animalID, sleepCache, SummaryCounts, dataDir);

            Movement_results.(animalID) = M;
            fprintf('[%s] Finished Movement_results_sleep in memory.\n', animalID);
        end
    end

    nDone = nDone + 1;
    if opt.checkpointEvery > 0 && mod(nDone,opt.checkpointEvery) == 0
        writeEventCaches(root,opt,Stim_results,OptoStim_results,Whisk_results,Movement_results,SummaryCounts,backupNow);
        backupNow = false; nSaved = nDone;
    end

end % mice loop

% ====================================================================
%                         FINAL SAVE ONLY ONCE
% ====================================================================
% Final write (skipped only when the last checkpoint already saved everything
% and all requested files exist).
if nDone ~= nSaved || ~allRequestedFilesExist(root,opt) || nDone == 0
    writeEventCaches(root,opt,Stim_results,OptoStim_results,Whisk_results,Movement_results,SummaryCounts,backupNow);
end

fprintf('\nFinished all animals. Saved requested compact/full event caches.\n');

end % function
%% ===================== Root loaders / structs ======================
function S = tryLoadRoot(fname)
if exist(fname,'file')
    tmp = load(fname,'-mat');
    fns = fieldnames(tmp);
    S = tmp.(fns{1});
else
    S = struct();
end
end

function R = emptyResult()
R = struct('count',0,'timeVector',[]);
end

function C = initCategoryResultStructEmpty()
cats = {'All','Awake','NREM','REM','NREM_nW','REM_nW','NREM_W','REM_W'};
for i = 1:numel(cats)
    C.(cats{i}) = emptyResult();
end
end


%% ===================== Per-mouse data load =========================
function [EventData, AllSpecData] = loadMouseData(dataDir)
EventData = []; AllSpecData = [];
ev = dir(fullfile(dataDir,'*_EventData.mat'));
if ~isempty(ev)
    s = load(fullfile(dataDir,ev(1).name),'-mat');
    if isfield(s,'EventData'), EventData = s.EventData; end
end
sp = dir(fullfile(dataDir,'*_AllSpecStructB.mat'));
if ~isempty(sp)
    s2 = load(fullfile(dataDir,sp(1).name),'-mat');
    if isfield(s2,'AllSpecData'), AllSpecData = s2.AllSpecData; end
end
end


%% ===================== Event listings for overlaps =================
function [files, times, names] = getStimTriplets(EventData)
files = {}; times = []; names = {};
if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,'stim')
    st = EventData.CBV.P_NE.stim;
    if isfield(st,'fileIDs') && isfield(st,'eventTime') && isfield(st,'solenoidName')
        files = st.fileIDs(:);
        times = st.eventTime(:);
        names = st.solenoidName(:);
    end
end
if ~isempty(names)
    isOpto = strcmpi(names,'OptoStim');
    keep   = ~isOpto;
    files  = files(keep);
    times  = times(keep);
    names  = names(keep);
end
end

function [files, times] = getOptoTriplets(EventData)
files = {}; times = [];
if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,'stim')
    st = EventData.CBV.P_NE.stim;
    if isfield(st,'fileIDs') && isfield(st,'eventTime') && isfield(st,'solenoidName')
        isOpto = strcmpi(st.solenoidName,'OptoStim');
        files = st.fileIDs(isOpto);
        times = st.eventTime(isOpto);
    end
end
end
function keepMask = eventsFromFirstProcDataOfDay(eventFileIDs, animalID, dataDir)
% Keep stimulation events only when their fileID belongs to the first
% ProcData file of that recording day.

keepMask = false(numel(eventFileIDs),1);

if isempty(eventFileIDs)
    return
end

procFiles = dir(fullfile(dataDir, sprintf('%s_*_ProcData.mat', animalID)));

if isempty(procFiles)
    warning('[%s] No ProcData files found for first-file filtering.', animalID);
    return
end

% ProcData filenames normally contain the acquisition timestamp, so sorting
% filenames places the earliest recording file first.
[~, sortIdx] = sort(lower({procFiles.name}));
procFiles = procFiles(sortIdx);

firstFileIDByDay = containers.Map('KeyType','char','ValueType','char');

for ii = 1:numel(procFiles)
    procPath = fullfile(procFiles(ii).folder, procFiles(ii).name);

    try
        [~, fileDate, ~] = GetFileInfo_FP_CaMKIIa(procPath);
        dayName = ConvertDate_FP_CaMKIIa(fileDate);
        dayName = char(dayName);
    catch ME
        warning('[%s] Could not determine date for %s: %s', ...
            animalID, procFiles(ii).name, ME.message);
        continue
    end

    % Extract the fileID from:
    % animalID_fileID_ProcData.mat
    prefix = [animalID '_'];
    suffix = '_ProcData.mat';

    fileName = procFiles(ii).name;

    if ~startsWith(fileName,prefix) || ~endsWith(fileName,suffix)
        continue
    end

    fileID = extractBetween(fileName, ...
        strlength(prefix) + 1, ...
        strlength(fileName) - strlength(suffix));

    fileID = char(fileID);

    % Because files are sorted, the first file encountered for a day
    % is the first ProcData file of that day.
    if ~isKey(firstFileIDByDay,dayName)
        firstFileIDByDay(dayName) = fileID;
    end
end

firstFileIDs = values(firstFileIDByDay);
firstFileIDs = firstFileIDs(:);

for ii = 1:numel(eventFileIDs)
    if isempty(eventFileIDs{ii})
        continue
    end

    eventID = char(eventFileIDs{ii});

    % Exact match is normally sufficient.
    if any(strcmp(firstFileIDs,eventID))
        keepMask(ii) = true;
    else
        % Fallback for cases where EventData stores a shortened fileID.
        keepMask(ii) = any(cellfun(@(x) ...
            contains(x,eventID) || contains(eventID,x), firstFileIDs));
    end
end

end
function fileIDs = collectAllEventFileIDs(EventData, stimFiles, optoFiles)
fileIDs = {};
if ~isempty(stimFiles), fileIDs = [fileIDs; stimFiles(:)]; end %#ok<AGROW>
if ~isempty(optoFiles), fileIDs = [fileIDs; optoFiles(:)]; end %#ok<AGROW>
fileIDs = [fileIDs; tryGetFileIDs(EventData,'CBV','P_NE','whisk')];    %#ok<AGROW>
fileIDs = [fileIDs; tryGetFileIDs(EventData,'CBV','P_NE','movement')]; %#ok<AGROW>
fileIDs = fileIDs(~cellfun(@isempty,fileIDs));
fileIDs = unique(fileIDs);
end

function f = tryGetFileIDs(EventData, main, sub, eventType)
f = {};
node = getNode(EventData, main, sub, eventType);
if ~isempty(node) && isfield(node,'fileIDs') && ~isempty(node.fileIDs)
    f = node.fileIDs(:);
end
end


%% ===================== Sleep cache (batch ProcData loads) ==========
function cache = buildSleepCache(dataDir, animalID, fileIDs, sleepMode)
cache = containers.Map('KeyType','char','ValueType','any');
if isempty(fileIDs), return; end

for i = 1:numel(fileIDs)
    fid = fileIDs{i};
    key = char(fid);
    if isKey(cache, key), continue; end

    procName = sprintf('%s_%s_ProcData.mat', animalID, key);
    procPath = fullfile(dataDir, procName);

    if ~exist(procPath,'file')
        d = dir(fullfile(dataDir, sprintf('%s_%s*_ProcData.mat', animalID, key)));
        if ~isempty(d)
            procPath = fullfile(dataDir, d(1).name);
        end
    end

    if ~exist(procPath,'file')
        warning('[%s] Missing ProcData for fileID %s', animalID, key);
        continue;
    end

    try
        s = load(procPath,'ProcData');
        if ~isfield(s,'ProcData') || isempty(s.ProcData)
            warning('[%s] ProcData empty in %s', animalID, procPath);
            continue;
        end

        L = s.ProcData.sleep.logicals.Manual;
        awake5 = logical(L.awakeLogical(:));
        nrem5  = logical(L.nremLogical(:));
        rem5   = logical(L.remLogical(:));

        awake5 = awake5(:); nrem5 = nrem5(:); rem5 = rem5(:);

        if strcmpi(sleepMode,'1s')
            awake = repelem(awake5,5);
            nrem  = repelem(nrem5, 5);
            rem   = repelem(rem5,  5);
            Fs = 1;
        else
            awake = awake5;
            nrem  = nrem5;
            rem   = rem5;
            Fs = 0.2;
        end

        cache(key) = struct('awake',awake,'nrem',nrem,'rem',rem,'Fs',Fs);

    catch ME
        warning('[%s] Failed loading ProcData %s (%s)', animalID, procPath, ME.message);
    end
end
end


%% ===================== Sleep masks for event lists =================
function sm = sleepMasksForEvents(cache, fileIDs, eventTimes)
N = numel(eventTimes);
sm = initSleepMaskStruct(N);

for i = 1:N
    if i > numel(fileIDs) || isempty(fileIDs{i}), continue; end
    key = char(fileIDs{i});
    if ~isKey(cache, key), continue; end

    L = cache(key);
    t = double(eventTimes(i));

    [ok, preState, woke] = classifyOneEventSleep(L, t);
    if ~ok, continue; end

    if strcmp(preState,'Awake')
        sm.Awake(i) = true;
    elseif strcmp(preState,'NREM')
        sm.NREM(i) = true;
        if woke, sm.NREM_W(i) = true; else, sm.NREM_nW(i) = true; end
    elseif strcmp(preState,'REM')
        sm.REM(i) = true;
        if woke, sm.REM_W(i) = true; else, sm.REM_nW(i) = true; end
    end
end
end

function sm = initSleepMaskStruct(N)
sm = struct();
sm.Awake   = false(N,1);
sm.NREM    = false(N,1);
sm.REM     = false(N,1);
sm.NREM_nW = false(N,1);
sm.REM_nW  = false(N,1);
sm.NREM_W  = false(N,1);
sm.REM_W   = false(N,1);
end

function [ok, preState, woke] = classifyOneEventSleep(L, t)
ok = false;
preState = 'Unknown';
woke = false;

if isempty(L) || ~isfield(L,'awake') || isempty(L.awake), return; end

awake = logical(L.awake(:));
nrem  = logical(L.nrem(:));
rem   = logical(L.rem(:));
Fs    = double(L.Fs);
if Fs <= 0, return; end

preN  = round(10 * Fs);
postN = round(10 * Fs);

preEndIdx    = floor((t - 1e-9) * Fs) + 1;
postStartIdx = floor(t * Fs) + 1;

preIdx  = (preEndIdx - preN + 1) : preEndIdx;
postIdx = postStartIdx : (postStartIdx + postN - 1);

if any(preIdx < 1) || any(preIdx > numel(awake)), return; end
if any(postIdx < 1) || any(postIdx > numel(awake)), return; end

% Awake for full 10s pre
if all(awake(preIdx))
    ok = true;
    preState = 'Awake';
    woke = false;
    return
end

% Asleep for full 10s pre (can switch NREM/REM)
asleepPre = (nrem(preIdx) | rem(preIdx));
if all(asleepPre)
    ok = true;

    % "most current" pre state
    if rem(preEndIdx)
        preState = 'REM';
    else
        preState = 'NREM';
    end

    % woke if any awake in 0-10s post
    woke = any(awake(postIdx));
end
end


%% ===================== Duration-binned + sleep + summary ===========
function [Out, SummaryCounts] = extractDurationBinnedSleep(EventData, eventType, Bins, stimFiles, stimTimes, optoFiles, optoTimes, animalID, sleepCache, SummaryCounts, dataDir)
Out = struct();
node = getNode(EventData,'CBV','P_NE',eventType);
if isempty(node) || ~isfield(node,'eventTime') || ~isfield(node,'fileIDs')
    return
end

allT = node.eventTime(:);
allF = node.fileIDs(:);

dur  = [];
if isfield(node,'duration') && ~isempty(node.duration)
    dur = node.duration(:);
end

keep = true(numel(allT),1);
if ~isempty(stimTimes)
    keep = keep & noOverlap(allF, allT, stimFiles, stimTimes, 5);
end
if ~isempty(optoTimes)
    keep = keep & noOverlap(allF, allT, optoFiles, optoTimes, 5);
end

for b = 1:numel(Bins)
    name = Bins{b}.name;
    lo   = Bins{b}.min;
    hi   = Bins{b}.max;

    if isempty(dur)
        idx = find(keep);
    else
        idx = find(keep & dur >= lo & dur < hi);
    end

    f = allF(idx);
    t = allT(idx);
    sm = sleepMasksForEvents(sleepCache, f, t);

    B = struct();
    B.All      = extractSignalsForSet(EventData, eventType, f,             t,             [], animalID, dataDir);
    B.Awake    = extractSignalsForSet(EventData, eventType, f(sm.Awake),   t(sm.Awake),   [], animalID, dataDir);
    B.NREM     = extractSignalsForSet(EventData, eventType, f(sm.NREM),    t(sm.NREM),    [], animalID, dataDir);
    B.REM      = extractSignalsForSet(EventData, eventType, f(sm.REM),     t(sm.REM),     [], animalID, dataDir);
    B.NREM_nW  = extractSignalsForSet(EventData, eventType, f(sm.NREM_nW), t(sm.NREM_nW), [], animalID, dataDir);
    B.REM_nW   = extractSignalsForSet(EventData, eventType, f(sm.REM_nW),  t(sm.REM_nW),  [], animalID, dataDir);
    B.NREM_W   = extractSignalsForSet(EventData, eventType, f(sm.NREM_W),  t(sm.NREM_W),  [], animalID, dataDir);
    B.REM_W    = extractSignalsForSet(EventData, eventType, f(sm.REM_W),   t(sm.REM_W),   [], animalID, dataDir);

    Out.(name) = B;

    fprintf('[%s] %s.%s.All: %d\n',     animalID, cap(eventType), name, B.All.count);
    fprintf('[%s] %s.%s.Awake: %d\n',   animalID, cap(eventType), name, B.Awake.count);
    fprintf('[%s] %s.%s.NREM: %d\n',    animalID, cap(eventType), name, B.NREM.count);
    fprintf('[%s] %s.%s.REM: %d\n',     animalID, cap(eventType), name, B.REM.count);
    fprintf('[%s] %s.%s.NREM_nW: %d\n', animalID, cap(eventType), name, B.NREM_nW.count);
    fprintf('[%s] %s.%s.REM_nW: %d\n',  animalID, cap(eventType), name, B.REM_nW.count);
    fprintf('[%s] %s.%s.NREM_W: %d\n',  animalID, cap(eventType), name, B.NREM_W.count);
    fprintf('[%s] %s.%s.REM_W: %d\n',   animalID, cap(eventType), name, B.REM_W.count);

    SummaryCounts = updateSummaryCounts(SummaryCounts, animalID, cap(eventType), name, B);
end
end

function tf = noOverlap(files, times, otherFiles, others, w)
tf = true(numel(times),1);
if isempty(others), return; end
for k = 1:numel(times)
    if any(string(otherFiles(:))==string(files{k}) & abs(others(:) - times(k)) <= w)
        tf(k) = false;
    end
end
end


%% ===================== SummaryCounts helper ========================
function SummaryCounts = updateSummaryCounts(SummaryCounts, animalID, groupName, subName, R)
if ~isfield(SummaryCounts, animalID)
    SummaryCounts.(animalID) = struct();
end
g = cap(groupName);
if ~isfield(SummaryCounts.(animalID), g)
    SummaryCounts.(animalID).(g) = struct();
end
if ~isfield(SummaryCounts.(animalID).(g), subName)
    SummaryCounts.(animalID).(g).(subName) = struct();
end

cats = {'All','Awake','NREM','REM','NREM_nW','REM_nW','NREM_W','REM_W'};
for i = 1:numel(cats)
    c = cats{i};
    if isfield(R,c) && isfield(R.(c),'count')
        SummaryCounts.(animalID).(g).(subName).(c) = R.(c).count;
    else
        SummaryCounts.(animalID).(g).(subName).(c) = 0;
    end
end
end


%% ===================== Core signal extraction (unchanged) ==========
function R = extractSignalsForSet(EventData, eventType, fileIDs, eventTimes, AllSpecData, animalID, dataDir)
R = struct();
R.count = numel(eventTimes);
if R.count == 0
    R.timeVector = [];
    return
end

ref = [];
if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,eventType)
    ref = EventData.CBV.P_NE.(eventType);
end
Fs = getScalar(ref,'samplingRate',30);
ep = ref.epoch; W = max(1, round(ep.duration*Fs)+1);
tvec = (0:(W-1))/Fs - ep.offset;
R.timeVector = tvec;

menu = { ...
    'CBV','P_ACh',        {'data'}; ...
    'CBV','P_NE',         {'data'}; ...
    'GFP','P_ACh',        {'data'}; ...
    'GFP','P_NE',         {'data'}; ...
    'Pupil','zDiameter',  {'data'}; ...
    'Pupil','Diameter',   {'data'}; ...
    'binWhiskerAngle','', {'data'}; ...
    'binForceSensor','',  {'data'}; ...
    'whiskerAngle','',    {'data'}; ...
    'forceSensor','',     {'data'}; ...
    'cortical_LH','gammaBandPower',  {'data'}; ...
    'cortical_LH','gammaBandSignal', {'data'}; ...
};

for k = 1:size(menu,1)
    main = menu{k,1}; sub = menu{k,2}; cands = menu{k,3};
    node = getNode(EventData, main, sub, eventType);
    if isempty(node), continue; end
    fld = pickField(node, cands); if isempty(fld), continue; end
    cols = mapColumns(node, fileIDs, eventTimes);
    keepMask = cols > 0;
    X = takeColumns(node.(fld), cols);
    if isempty(X), continue; end
    fileIDsUsed = fileIDs(keepMask);
    tag = main;
    if ~isempty(sub), tag = [tag '_' sub]; end
    [Xc, Xz, baseMeta] = applySingleBaselineByFile(X, fileIDsUsed, animalID, dataDir, tag, tvec);
    assert(size(Xc,1)==numel(fileIDsUsed),'Event identity/row mismatch.');
    R.(tag).fileIDs = fileIDsUsed;
    R.(tag).eventTime = eventTimes(keepMask);
    R.(tag).Raw      = Xc;
    R.(tag).Mean     = mean(Xc,1,'omitnan');
    R.(tag).StD      = std(Xc,0,1,'omitnan');
    R.(tag).N        = sum(isfinite(Xc),1);
    R.(tag).SEM      = R.(tag).StD ./ sqrt(max(R.(tag).N,1));
    tcrit = tinv(0.975,max(R.(tag).N-1,1));
    tcrit(R.(tag).N<2) = NaN;
    R.(tag).CI95     = [R.(tag).Mean - tcrit.*R.(tag).SEM; ...
                        R.(tag).Mean + tcrit.*R.(tag).SEM];

    R.(tag).RawZ     = Xz;
    R.(tag).MeanZ    = mean(Xz,1,'omitnan');
    R.(tag).StDZ     = std(Xz,0,1,'omitnan');
    R.(tag).NZ       = sum(isfinite(Xz),1);
    R.(tag).SEMZ     = R.(tag).StDZ ./ sqrt(max(R.(tag).NZ,1));
    tcritZ = tinv(0.975,max(R.(tag).NZ-1,1));
    tcritZ(R.(tag).NZ<2) = NaN;
    R.(tag).CI95Z    = [R.(tag).MeanZ - tcritZ.*R.(tag).SEMZ; ...
                        R.(tag).MeanZ + tcritZ.*R.(tag).SEMZ];

    R.(tag).baselineMeta = baseMeta;
end

if ~isempty(AllSpecData) && isfield(AllSpecData,'cortical_LH')
    [Savg, F, T] = averageSpecForEvents(fileIDs, eventTimes, AllSpecData, 'cortical_LH', 10, 15, 15);
    if ~isempty(Savg)
        R.cortical_LH_LFP.S   = Savg;
        R.cortical_LH_LFP.F   = F;
        R.cortical_LH_LFP.T   = T;
    end
end
end


%% ===================== Generic node helpers ========================
function node = getNode(EventData, main, sub, eventType)
node = [];
if isempty(sub)
    if isfield(EventData,main) && isfield(EventData.(main),eventType)
        node = EventData.(main).(eventType);
    end
else
    if isfield(EventData,main) && isfield(EventData.(main),sub) && isfield(EventData.(main).(sub),eventType)
        node = EventData.(main).(sub).(eventType);
    end
end
end

function fld = pickField(node, candidates)
fld = '';
for k = 1:numel(candidates)
    if isfield(node, candidates{k}) && ~isempty(node.(candidates{k}))
        fld = candidates{k}; return;
    end
end
end

function cols = mapColumns(node, fileIDs, eventTimes)
% Match a unique recording/onset pair; unmatched rows remain absent.
cols=zeros(numel(eventTimes),1);
if ~isfield(node,'eventTime') || ~isfield(node,'fileIDs'), return; end
nt=double(node.eventTime(:)); nf=string(node.fileIDs(:));
tol=max(1/getScalar(node,'samplingRate',30),1e-3);
for i=1:numel(eventTimes)
    candidates=find(nf==string(fileIDs{i}) & abs(nt-double(eventTimes(i)))<=tol);
    if numel(candidates)==1, cols(i)=candidates; end
end
end

function X = takeColumns(Mat, cols)
pick = cols(cols > 0);
if isempty(pick), X = []; return; end
rows = cell(numel(pick),1);
for k = 1:numel(pick)
    c = pick(k);
    if c > size(Mat,2), continue; end
    rows{k} = Mat(:,c).';
end
rows = rows(~cellfun('isempty',rows));
if isempty(rows), X = []; return; end
X = cell2mat(rows);
end

function val = getScalar(node, field, defaultVal)
val = defaultVal;
if isempty(node) || ~isfield(node,field), return; end
v = node.(field);
if iscell(v), v = v{1}; end
try
    v = double(v);
    if isempty(v), return; end
    val = v(1);
catch
    val = defaultVal;
end
end


%% ===================== Spectrogram averaging (same) ================
function [msSpec, Fref, Tref] = averageSpecForEvents(fileIDs, eventTimes, AllSpecData, field, specFs, preWin, postWin)
msSpec = [];
Fref = [];
Tref = (-preWin:(1/specFs):postWin);

if ~isfield(AllSpecData,field), return; end

holdZ = [];
haveRef = false;

for ee = 1:numel(fileIDs)
    fileID = fileIDs{ee};

    match = [];
    for ff = 1:length(AllSpecData.(field).fileIDs)
        if contains(AllSpecData.(field).fileIDs{ff}, fileID)
            match = ff; break;
        end
    end
    if isempty(match), continue; end

    Sdat = AllSpecData.(field).normS{match};
    F    = AllSpecData.(field).F{match};
    T    = AllSpecData.(field).T{match};
    if isempty(Sdat) || isempty(F) || isempty(T), continue; end

    evStart = eventTimes(ee) - preWin;
    evEnd   = eventTimes(ee) + postWin;
    iStart  = find(T >= evStart, 1, 'first');
    iEnd    = find(T <= evEnd,   1, 'last');
    if isempty(iStart) || isempty(iEnd) || iEnd < iStart, continue; end

    Sseg = Sdat(:, iStart:iEnd);
    Tseg = T(iStart:iEnd);

    if ~haveRef
        Fref = F(:);
        haveRef = true;
    end

    if numel(Tseg) >= 2
        dt_native = median(diff(Tseg));
    else
        dt_native = 1/specFs;
    end
    baseCols = max(1, min(size(Sseg,2), round(2 / max(dt_native, eps))));
    base = mean(Sseg(:, 1:baseCols), 2);
    SsegZ = Sseg - base;

    sameF = (numel(F) == numel(Fref)) && all(abs(F(:)-Fref(:)) < 1e-9);
    sameT = (numel(Tseg) == numel(Tref)) && all(abs(Tseg(:)-Tref(:)) < 1e-9);

    if sameF && sameT
        Sref = SsegZ;
    else
        S_time = nan(numel(F), numel(Tref));
        for rr = 1:numel(F)
            S_time(rr,:) = interp1(Tseg, SsegZ(rr,:), Tref, 'linear', NaN);
        end
        Sref = nan(numel(Fref), numel(Tref));
        for cc = 1:numel(Tref)
            Sref(:,cc) = interp1(F, S_time(:,cc), Fref, 'linear', NaN);
        end
    end

    if isempty(holdZ)
        holdZ = Sref;
    else
        holdZ = cat(3, holdZ, Sref);
    end
end

if ~isempty(holdZ)
    msSpec = mean(holdZ, 3, 'omitnan');
end
end


%% ===================== small helpers ===============================
function tf = cap(s)
if isempty(s), tf = s; return; end
s = char(s); s(1) = upper(s(1));
tf = s;
end


%% ===================== Single-baseline helpers =====================
function [Xc, Xz, meta] = applySingleBaselineByFile(X, fileIDs, animalID, dataDir, signalTag, tvec)

% Behavior signals should remain untouched.
% Do NOT apply SingleBaseline.
% Do NOT apply z-score.
% Do NOT apply pre-event zeroing.
behaviorTags = {'binWhiskerAngle','whiskerAngle','binForceSensor','forceSensor'};

if ismember(signalTag, behaviorTags)
    Xc = X;
    Xz = X;

    meta = repmat(struct( ...
        'fileID','', ...
        'day','', ...
        'mean',NaN, ...
        'std',NaN, ...
        'found',false, ...
        'preEventMean',NaN, ...
        'preEventApplied',false, ...
        'normalizationSkipped',true), size(X,1), 1);

    for r = 1:size(X,1)
        if r <= numel(fileIDs) && ~isempty(fileIDs{r})
            meta(r).fileID = char(fileIDs{r});
        end
    end

    return
end

% Non-behavior signals keep your existing SingleBaseline + pre-event zeroing.
Xc = X;
Xz = nan(size(X));

meta = repmat(struct( ...
    'fileID','', ...
    'day','', ...
    'mean',NaN, ...
    'std',NaN, ...
    'found',false, ...
    'preEventMean',NaN, ...
    'preEventApplied',false, ...
    'normalizationSkipped',false), size(X,1), 1);

if isempty(X)
    return;
end

% determine pre-event indices from time vector (3 s before event onset)
preIdx = [];
if nargin >= 6 && ~isempty(tvec)
    tvec = double(tvec(:)');
    preIdx = find(tvec >= -3 & tvec < 0);
end

for r = 1:size(X,1)
    if r > numel(fileIDs) || isempty(fileIDs{r})
        continue;
    end

    [mu, sig, day, ok] = lookupSingleBaselineStats(fileIDs{r}, animalID, dataDir, signalTag);

    meta(r).fileID = char(fileIDs{r});
    meta(r).day    = day;
    meta(r).mean   = mu;
    meta(r).std    = sig;
    meta(r).found  = ok;

    % ---------------- existing single/day baseline ----------------
    xcRow = X(r,:);
    xzRow = nan(size(xcRow));

    if ok && isfinite(mu)
        xcRow = X(r,:) - mu;

        if isfinite(sig) && sig > 0
            xzRow = (X(r,:) - mu) ./ sig;
        end
    end

    % ---------------- additional pre-event zeroing ----------------
    if ~isempty(preIdx)
        validPre = preIdx(preIdx >= 1 & preIdx <= numel(xcRow));

        if ~isempty(validPre)
            preMu = mean(xcRow(validPre), 'omitnan');

            if isfinite(preMu)
                xcRow = xcRow - preMu;

                if any(isfinite(xzRow))
                    preMuZ = mean(xzRow(validPre), 'omitnan');

                    if isfinite(preMuZ)
                        xzRow = xzRow - preMuZ;
                    end
                end

                meta(r).preEventMean    = preMu;
                meta(r).preEventApplied = true;
            end
        end
    end

    Xc(r,:) = xcRow;
    Xz(r,:) = xzRow;
end

end

function [mu, sig, day, ok] = lookupSingleBaselineStats(fileID, animalID, dataDir, signalTag)
persistent cacheFile cacheData
mu = NaN; sig = NaN; day = ''; ok = false;
sbFile = fullfile(dataDir, sprintf('%s_SingleBaseline.mat', animalID));
if isempty(cacheFile) || ~strcmp(cacheFile, sbFile)
    cacheFile = sbFile;
    cacheData = [];
    if exist(sbFile,'file')
        tmp = load(sbFile,'-mat');
        fns = fieldnames(tmp);
        cacheData = tmp.(fns{1});
    end
end
if isempty(cacheData), return; end

procName = fullfile(dataDir, sprintf('%s_%s_ProcData.mat', animalID, char(fileID)));
if ~exist(procName,'file')
    d = dir(fullfile(dataDir, sprintf('%s_%s*_ProcData.mat', animalID, char(fileID))));
    if isempty(d), return; end
    procName = fullfile(dataDir, d(1).name);
end
[~, fdate, ~] = GetFileInfo_FP_CaMKIIa(procName);
day = ConvertDate_FP_CaMKIIa(fdate);

if ~isfield(cacheData,'global') || ~isfield(cacheData.global, day), return; end
rec = cacheData.global.(day);
stats = [];
if isfield(rec,'stats'), stats = rec.stats; elseif isfield(rec,'manualSelection') && isfield(rec.manualSelection,'stats'), stats = rec.manualSelection.stats; end
if isempty(stats), return; end
[mu, sig, ok] = pickSignalStats(stats, signalTag);
end

function [mu, sig, ok] = pickSignalStats(stats, signalTag)
mu = NaN; sig = NaN; ok = false;
try
    switch signalTag
        case 'CBV_P_NE'
            mu = stats.CBV.P_NE.mean; sig = stats.CBV.P_NE.std; ok = true;
        case 'CBV_P_ACh'
            mu = stats.CBV.P_ACh.mean; sig = stats.CBV.P_ACh.std; ok = true;
        case 'GFP_P_NE'
            mu = stats.GFP.P_NE.mean; sig = stats.GFP.P_NE.std; ok = true;
        case 'GFP_P_ACh'
            mu = stats.GFP.P_ACh.mean; sig = stats.GFP.P_ACh.std; ok = true;
        case 'CBV_P_NE_E'
            mu = stats.CBV.P_NE_E.mean; sig = stats.CBV.P_NE.std; ok = true;
        case 'CBV_P_ACh_E'
            mu = stats.CBV.P_ACh_E.mean; sig = stats.CBV.P_ACh.std; ok = true;
        case 'GFP_P_NE_E'
            mu = stats.GFP.P_NE_E.mean; sig = stats.GFP.P_NE.std; ok = true;
        case 'GFP_P_ACh_E'
            mu = stats.GFP.P_ACh_E.mean; sig = stats.GFP.P_ACh.std; ok = true;
        case 'Pupil_zDiameter'
            if isfield(stats,'Pupil') && isfield(stats.Pupil,'zDiameter')
                mu = stats.Pupil.zDiameter.mean; sig = stats.Pupil.zDiameter.std; ok = true;
            elseif isfield(stats,'Pupil') && isfield(stats.Pupil,'Diameter')
                mu = stats.Pupil.Diameter.mean; sig = stats.Pupil.Diameter.std; ok = true;
            end
        case 'Pupil_Diameter'
            if isfield(stats,'Pupil') && isfield(stats.Pupil,'Diameter')
                mu = stats.Pupil.Diameter.mean; sig = stats.Pupil.Diameter.std; ok = true;
            end
        case 'whiskerAngle'
            mu = stats.whiskerAngle.mean; sig = stats.whiskerAngle.std; ok = true;
        case 'forceSensor'
            mu = stats.forceSensor.mean; sig = stats.forceSensor.std; ok = true;
        case 'binWhiskerAngle'
            mu = 0; sig = 1; ok = true;
        case 'binForceSensor'
            mu = 0; sig = 1; ok = true;
        otherwise
            if startsWith(signalTag,'cortical_LH')
                mu = 0; sig = 1; ok = true;
            end
    end
catch
    mu = NaN; sig = NaN; ok = false;
end
end

%% ===================== Crash-safe cache writing ======================
function writeEventCaches(root,opt,Stim_results,OptoStim_results,Whisk_results,Movement_results,SummaryCounts,doBackup)
% Writes the requested full/compact caches atomically (temp file + verify +
% move). Compaction is applied to COPIES so the working structures keep their
% raw matrices for later checkpoints.
bk = doBackup;
if opt.saveFullData
    if opt.doStim,   SafeSaveVar_CaMKIIa(fullfile(root,'Stim_results_sleep_SingleBaseline_full.mat'),'Stim_results',Stim_results,'-v7.3',bk); end
    if opt.doOpto,   SafeSaveVar_CaMKIIa(fullfile(root,'OptoStim_results_sleep_SingleBaseline_full.mat'),'OptoStim_results',OptoStim_results,'-v7.3',bk); end
    if opt.doWhisk,  SafeSaveVar_CaMKIIa(fullfile(root,'Whisk_results_sleep_SingleBaseline_full.mat'),'Whisk_results',Whisk_results,'-v7.3',bk); end
    if opt.doMovement, SafeSaveVar_CaMKIIa(fullfile(root,'Movement_results_sleep_SingleBaseline_full.mat'),'Movement_results',Movement_results,'-v7.3',bk); end
end
if opt.saveCompactData
    if opt.doStim,   SafeSaveVar_CaMKIIa(fullfile(root,'Stim_results_sleep_SingleBaseline_compact.mat'),'Stim_results',CompactEventResults_CaMKIIa(Stim_results),'-v7',bk); end
    if opt.doOpto,   SafeSaveVar_CaMKIIa(fullfile(root,'OptoStim_results_sleep_SingleBaseline_compact.mat'),'OptoStim_results',CompactEventResults_CaMKIIa(OptoStim_results),'-v7',bk); end
    if opt.doWhisk,  SafeSaveVar_CaMKIIa(fullfile(root,'Whisk_results_sleep_SingleBaseline_compact.mat'),'Whisk_results',CompactEventResults_CaMKIIa(Whisk_results),'-v7',bk); end
    if opt.doMovement, SafeSaveVar_CaMKIIa(fullfile(root,'Movement_results_sleep_SingleBaseline_compact.mat'),'Movement_results',CompactEventResults_CaMKIIa(Movement_results),'-v7',bk); end
end
SafeSaveVar_CaMKIIa(fullfile(root,'SummaryCounts_sleep_SingleBaseline.mat'),'SummaryCounts',SummaryCounts,'-v7.3',false);
end

function tf = allRequestedFilesExist(root,opt)
names = {};
if opt.doStim,     names{end+1} = 'Stim'; end
if opt.doOpto,     names{end+1} = 'OptoStim'; end
if opt.doWhisk,    names{end+1} = 'Whisk'; end
if opt.doMovement, names{end+1} = 'Movement'; end
tf = true;
for ii = 1:numel(names)
    if opt.saveFullData
        tf = tf && isfile(fullfile(root,[names{ii} '_results_sleep_SingleBaseline_full.mat']));
    end
    if opt.saveCompactData
        tf = tf && isfile(fullfile(root,[names{ii} '_results_sleep_SingleBaseline_compact.mat']));
    end
end
end
