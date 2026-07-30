function Analyze_Events_Sleep_Categories(mouseIDs, varargin)
% Analyze_Events (sleep-categorized evoked responses)
%
% This version:
% - Removes activity-dependent subsets (PreActive/PreInactive etc.)
% - Categorizes events by sleep state using ProcData.sleep.logicals.Manual.*
% - Batches ProcData loads per mouse by unique fileIDs (loads each ProcData once)
% - Adds SummaryCounts (counts per category) saved to SummaryCounts_sleep.mat
% - Supports force rerun / skip logic
%
% Output files (root-level):
%   Stim_results_sleep.mat
%   OptoStim_results_sleep.mat
%   Whisk_results_sleep.mat
%   Movement_results_sleep.mat
%   SummaryCounts_sleep.mat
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

addParameter(p,'sleepMode','5s',@(s)ischar(s)||isstring(s));
parse(p,varargin{:});
opt = p.Results;
opt.sleepMode = char(opt.sleepMode);

% master force override
if opt.forceRerun
    opt.forceStim  = true;
    opt.forceOpto  = true;
    opt.forceWhisk = true;
    opt.forceMove  = true;
end

root = pwd;

% ---------------------- load existing results -----------------------
Stim_results      = tryLoadRoot('Stim_results_sleep.mat');
OptoStim_results  = tryLoadRoot('OptoStim_results_sleep.mat');
Whisk_results     = tryLoadRoot('Whisk_results_sleep.mat');
Movement_results  = tryLoadRoot('Movement_results_sleep.mat');
SummaryCounts     = tryLoadRoot('SummaryCounts_sleep.mat');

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

% ====================================================================
%                              MAIN LOOP
% ====================================================================
for m = 1:numel(mouseIDs)
    animalID = mouseIDs{m};
    dataDir  = fullfile(root, animalID, 'CombinedImaging');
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

    % load per mouse EventData and Spectrograms
    [EventData, AllSpecData] = loadMouseData(dataDir);
    if isempty(EventData)
        warning('[%s] No EventData loaded.', animalID);
        continue;
    end

    % collect stim/opto timestamps for overlap removal in whisk & movement
    [stimFiles, stimTimes, stimNames] = getStimTriplets(EventData);
    [optoFiles, optoTimes]           = getOptoTriplets(EventData);

    % ------------------ build ProcData sleep cache -------------------
    neededFileIDs = collectAllEventFileIDs(EventData, stimFiles, optoFiles);
    sleepCache    = buildSleepCache(dataDir, animalID, neededFileIDs, opt.sleepMode);

    % =================================================================
    %                               STIM
    % =================================================================
    if opt.doStim
        if ~isfield(Stim_results, animalID) || opt.forceStim
            S = struct();

            if isempty(stimTimes) || isempty(stimFiles)
                fprintf('[%s] No non-opto stimuli.\n', animalID);
            else
                for sIdx = 1:numel(StimTypes)
                    sol = StimTypes{sIdx};
                    maskSol = strcmpi(stimNames, sol);

                    f = stimFiles(maskSol);
                    t = stimTimes(maskSol);
                    if isempty(f), continue; end

                    sm = sleepMasksForEvents(sleepCache, f, t);

                    Sol_out = struct();
                    Sol_out.All      = extractSignalsForSet(EventData,'stim', f,             t,             AllSpecData);
                    Sol_out.Awake    = extractSignalsForSet(EventData,'stim', f(sm.Awake),   t(sm.Awake),   AllSpecData);
                    Sol_out.NREM     = extractSignalsForSet(EventData,'stim', f(sm.NREM),    t(sm.NREM),    AllSpecData);
                    Sol_out.REM      = extractSignalsForSet(EventData,'stim', f(sm.REM),     t(sm.REM),     AllSpecData);
                    Sol_out.NREM_nW  = extractSignalsForSet(EventData,'stim', f(sm.NREM_nW), t(sm.NREM_nW), AllSpecData);
                    Sol_out.REM_nW   = extractSignalsForSet(EventData,'stim', f(sm.REM_nW),  t(sm.REM_nW),  AllSpecData);
                    Sol_out.NREM_W   = extractSignalsForSet(EventData,'stim', f(sm.NREM_W),  t(sm.NREM_W),  AllSpecData);
                    Sol_out.REM_W    = extractSignalsForSet(EventData,'stim', f(sm.REM_W),   t(sm.REM_W),   AllSpecData);

                    % report
                    fprintf('[%s] Stim.%s.All: %d\n',     animalID, sol, Sol_out.All.count);
                    fprintf('[%s] Stim.%s.Awake: %d\n',   animalID, sol, Sol_out.Awake.count);
                    fprintf('[%s] Stim.%s.NREM: %d\n',    animalID, sol, Sol_out.NREM.count);
                    fprintf('[%s] Stim.%s.REM: %d\n',     animalID, sol, Sol_out.REM.count);
                    fprintf('[%s] Stim.%s.NREM_nW: %d\n', animalID, sol, Sol_out.NREM_nW.count);
                    fprintf('[%s] Stim.%s.REM_nW: %d\n',  animalID, sol, Sol_out.REM_nW.count);
                    fprintf('[%s] Stim.%s.NREM_W: %d\n',  animalID, sol, Sol_out.NREM_W.count);
                    fprintf('[%s] Stim.%s.REM_W: %d\n',   animalID, sol, Sol_out.REM_W.count);

                    S.(sol) = Sol_out;

                    % update summary counts
                    SummaryCounts = updateSummaryCounts(SummaryCounts, animalID, 'Stim', sol, Sol_out);
                end
            end

            Stim_results.(animalID) = S;
            save(fullfile(root,'Stim_results_sleep.mat'),'Stim_results','-v7.3');
            save(fullfile(root,'SummaryCounts_sleep.mat'),'SummaryCounts','-v7.3');
            fprintf('[%s] Wrote Stim_results_sleep (+SummaryCounts)\n', animalID);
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
                f = optoFiles; t = optoTimes;
                sm = sleepMasksForEvents(sleepCache, f, t);

                O.All      = extractSignalsForSet(EventData,'stim', f,             t,             AllSpecData);
                O.Awake    = extractSignalsForSet(EventData,'stim', f(sm.Awake),   t(sm.Awake),   AllSpecData);
                O.NREM     = extractSignalsForSet(EventData,'stim', f(sm.NREM),    t(sm.NREM),    AllSpecData);
                O.REM      = extractSignalsForSet(EventData,'stim', f(sm.REM),     t(sm.REM),     AllSpecData);
                O.NREM_nW  = extractSignalsForSet(EventData,'stim', f(sm.NREM_nW), t(sm.NREM_nW), AllSpecData);
                O.REM_nW   = extractSignalsForSet(EventData,'stim', f(sm.REM_nW),  t(sm.REM_nW),  AllSpecData);
                O.NREM_W   = extractSignalsForSet(EventData,'stim', f(sm.NREM_W),  t(sm.NREM_W),  AllSpecData);
                O.REM_W    = extractSignalsForSet(EventData,'stim', f(sm.REM_W),   t(sm.REM_W),   AllSpecData);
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

            % update summary counts
            SummaryCounts = updateSummaryCounts(SummaryCounts, animalID, 'Opto', 'AllOpto', O);

            save(fullfile(root,'OptoStim_results_sleep.mat'),'OptoStim_results','-v7.3');
            save(fullfile(root,'SummaryCounts_sleep.mat'),'SummaryCounts','-v7.3');
            fprintf('[%s] Wrote OptoStim_results_sleep (+SummaryCounts)\n', animalID);
        end
    end

    % =================================================================
    %                               WHISK
    % =================================================================
    if opt.doWhisk
        if ~isfield(Whisk_results, animalID) || opt.forceWhisk
            [W, SummaryCounts] = extractDurationBinnedSleep(EventData, 'whisk', WhiskBins, stimTimes, optoTimes, ...
                                                           animalID, sleepCache, SummaryCounts);
            Whisk_results.(animalID) = W;
            save(fullfile(root,'Whisk_results_sleep.mat'),'Whisk_results','-v7.3');
            save(fullfile(root,'SummaryCounts_sleep.mat'),'SummaryCounts','-v7.3');
            fprintf('[%s] Wrote Whisk_results_sleep (+SummaryCounts)\n', animalID);
        end
    end

    % =================================================================
    %                              MOVEMENT
    % =================================================================
    if opt.doMovement
        if ~isfield(Movement_results, animalID) || opt.forceMove
            [M, SummaryCounts] = extractDurationBinnedSleep(EventData, 'movement', MoveBins, stimTimes, optoTimes, ...
                                                           animalID, sleepCache, SummaryCounts);
            Movement_results.(animalID) = M;
            save(fullfile(root,'Movement_results_sleep.mat'),'Movement_results','-v7.3');
            save(fullfile(root,'SummaryCounts_sleep.mat'),'SummaryCounts','-v7.3');
            fprintf('[%s] Wrote Movement_results_sleep (+SummaryCounts)\n', animalID);
        end
    end

end % mice loop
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
function [Out, SummaryCounts] = extractDurationBinnedSleep(EventData, eventType, Bins, stimTimes, optoTimes, animalID, sleepCache, SummaryCounts)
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
    keep = keep & noOverlap(allT, stimTimes, 5);
end
if ~isempty(optoTimes)
    keep = keep & noOverlap(allT, optoTimes, 5);
end

for b = 1:numel(Bins)
    name = Bins{b}.name; lo = Bins{b}.min; hi = Bins{b}.max;

    if isempty(dur)
        idx = find(keep);
    else
        idx = find( keep & dur >= lo & dur < hi );
    end

    f = allF(idx); t = allT(idx);
    sm = sleepMasksForEvents(sleepCache, f, t);

    B = struct();
    B.All      = extractSignalsForSet(EventData, eventType, f,             t,             []);
    B.Awake    = extractSignalsForSet(EventData, eventType, f(sm.Awake),   t(sm.Awake),   []);
    B.NREM     = extractSignalsForSet(EventData, eventType, f(sm.NREM),    t(sm.NREM),    []);
    B.REM      = extractSignalsForSet(EventData, eventType, f(sm.REM),     t(sm.REM),     []);
    B.NREM_nW  = extractSignalsForSet(EventData, eventType, f(sm.NREM_nW), t(sm.NREM_nW), []);
    B.REM_nW   = extractSignalsForSet(EventData, eventType, f(sm.REM_nW),  t(sm.REM_nW),  []);
    B.NREM_W   = extractSignalsForSet(EventData, eventType, f(sm.NREM_W),  t(sm.NREM_W),  []);
    B.REM_W    = extractSignalsForSet(EventData, eventType, f(sm.REM_W),   t(sm.REM_W),   []);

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

function tf = noOverlap(times, others, w)
tf = true(numel(times),1);
if isempty(others), return; end
for k = 1:numel(times)
    if any(abs(others - times(k)) <= w)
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
function R = extractSignalsForSet(EventData, eventType, fileIDs, eventTimes, AllSpecData)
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
    'CBV','P_ACh',        {'NormData','data'}; ...
    'CBV','P_NE',         {'NormData','data'}; ...
    'GFP','P_ACh',        {'NormData','data'}; ...
    'GFP','P_NE',         {'NormData','data'}; ...
    'Pupil','zDiameter',  {'NormData','data'}; ...
    'Pupil','Diameter',   {'NormData','data'}; ...
    'binWhiskerAngle','', {'NormData','data'}; ...
    'binForceSensor','',  {'NormData','data'}; ...
    'whiskerAngle','',    {'NormData','data'}; ...
    'forceSensor','',     {'NormData','data'}; ...
    'cortical_LH','gammaBandPower',  {'NormData','data'}; ...
    'cortical_LH','gammaBandSignal', {'NormData','data'}; ...
};

for k = 1:size(menu,1)
    main = menu{k,1}; sub = menu{k,2}; cands = menu{k,3};
    node = getNode(EventData, main, sub, eventType);
    if isempty(node), continue; end
    fld = pickField(node, cands); if isempty(fld), continue; end
    cols = mapColumns(node, fileIDs, eventTimes);
    X = takeColumns(node.(fld), cols);
    if isempty(X), continue; end
    tag = main;
    if ~isempty(sub), tag = [tag '_' sub]; end
    R.(tag).Raw  = X;
    R.(tag).Mean = mean(X,1);
    R.(tag).StD  = std(X,0,1);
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
cols = zeros(numel(eventTimes),1);
nodeTimes = [];
nodeFiles = {};
if isfield(node,'eventTime') && ~isempty(node.eventTime), nodeTimes = double(node.eventTime(:)); end
if isfield(node,'fileIDs')   && ~isempty(node.fileIDs),   nodeFiles = node.fileIDs(:);          end
Fs = getScalar(node,'samplingRate',30);
tol = max(1/Fs, 1e-3);

for i = 1:numel(eventTimes)
    j = 0;

    if ~isempty(nodeTimes)
        d = abs(nodeTimes - double(eventTimes(i)));
        k = find(d <= tol, 1, 'first');
        if ~isempty(k), j = k; end
    end

    if j == 0 && ~isempty(nodeFiles) && i <= numel(fileIDs)
        k = find(strcmp(nodeFiles, fileIDs{i}), 1, 'first');
        if isempty(k)
            k = find(cellfun(@(c) ~isempty(c) && contains(c, fileIDs{i}), nodeFiles), 1, 'first');
        end
        if ~isempty(k), j = k; end
    end

    if j == 0 && ~isempty(nodeTimes)
        [dt, k] = min(abs(nodeTimes - double(eventTimes(i))));
        if ~isempty(dt) && isfinite(dt) && dt < 5, j = k; end
    end

    cols(i) = j;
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
