function Analyze_Events_SleepState(mouseIDs, varargin)
% Analyze_Events_SleepState
% Extraction + categorization of Stim / OptoStim / Whisk / Movement.
% NEW: Stim + OptoStim are categorized by sleep/wake state (Manual sleep scoring), not activity.
%
% Categories (code names) for BOTH stim and optostim:
%   AWK  = Awake during stim (state at stim bin)
%   NREM = NREM during stim
%   REM  = REM during stim
%   AR   = Stim causes arousal from sleep (baseline sleep, then awake appears post)
%   NoAR = Stim does not cause arousal (baseline sleep, no awake post)
%
% - Root folder = pwd
% - Loads per-mouse data from <pwd>/<AnimalID>/CombinedImaging/
% - Saves root-level files: Stim_results.mat / OptoStim_results.mat / Whisk_results.mat / Movement_results.mat
% - Matrices are [events x samples]. No NaN prefill; events that cannot be mapped are skipped.
%
% Options (all logical):
%   'doStim'     (true)
%   'doOpto'     (true)
%   'doWhisk'    (true)
%   'doMovement' (true)
%   'forceStim'  (false)
%   'forceOpto'  (false)
%   'forceWhisk' (false)
%   'forceMove'  (false)
%
% Example:
%   Analyze_Events_SleepState({'NEACh056','NEACh059'}, 'doStim',true,'doOpto',true);

p = inputParser;
addParameter(p,'doStim',true,@islogical);
addParameter(p,'doOpto',true,@islogical);
addParameter(p,'doWhisk',true,@islogical);
addParameter(p,'doMovement',true,@islogical);
addParameter(p,'forceStim',false,@islogical);
addParameter(p,'forceOpto',false,@islogical);
addParameter(p,'forceWhisk',false,@islogical);
addParameter(p,'forceMove',false,@islogical);
parse(p,varargin{:});
opt = p.Results;

root = pwd;

% Load existing root-level results if present
Stim_results      = tryLoadRoot('Stim_results.mat');
OptoStim_results  = tryLoadRoot('OptoStim_results.mat');
Whisk_results     = tryLoadRoot('Whisk_results.mat');
Movement_results  = tryLoadRoot('Movement_results.mat');

% Parameters
StimTypes = {'LPadSol','RPadSol','AudSol'};
preRange  = [-5, -0.5];   % baseline window for "sleep baseline" decision
postRange = [ 0.5,  5];   % window to detect awakening after stim ("arousal")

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

for m = 1:numel(mouseIDs)
    animalID = mouseIDs{m};
    dataDir  = fullfile(root, animalID, 'CombinedImaging');
    if ~exist(dataDir,'dir')
        warning('[%s] Missing directory: %s', animalID, dataDir);
        continue;
    end

    % load per mouse EventData, ProcData, Spectrograms
    [EventData, ProcData, AllSpecData] = loadMouseData(dataDir);
    if isempty(EventData)
        warning('[%s] No EventData loaded.', animalID);
        continue;
    end

    if isempty(ProcData) || ~isfield(ProcData,'sleep') || ~isfield(ProcData.sleep,'logicals') || ...
       ~isfield(ProcData.sleep.logicals,'Manual')
        warning('[%s] ProcData missing Manual sleep logicals; Stim/Opto will not be sleep-categorized.', animalID);
    end

    % get stim reference epoch/time base for masks (No alignment done, just for window edges)
    [tvecStim, ~] = getStimTimebase(EventData);
    if isempty(tvecStim)
        [tvecStim, ~] = synthesizeTimebase(EventData);
    end

    % gather stim/opto timestamps to screen overlaps for whisk & movement
    [stimFiles, stimTimes, stimNames] = getStimTriplets(EventData);
    [optoFiles, optoTimes]           = getOptoTriplets(EventData);

    % ---------- STIM ----------
    if opt.doStim
        if ~isfield(Stim_results, animalID) || opt.forceStim
            S = struct();
            if isempty(stimTimes) || all(strcmpi(stimNames,'OptoStim'))
                fprintf('[%s] No non-opto stimuli.\n', animalID);
            else
                for sIdx = 1:numel(StimTypes)
                    sol = StimTypes{sIdx};
                    maskSol = strcmpi(stimNames, sol);
                    f = stimFiles(maskSol);
                    t = stimTimes(maskSol);
                    if isempty(f), continue; end

                    cat = categorize_sleepState(ProcData, f, t, preRange, postRange);

                    Sol_out = struct();
                    Sol_out.All  = extractSignalsForSet(EventData, 'stim', f, t, AllSpecData);

                    Sol_out.AWK  = extractSignalsForSet(EventData, 'stim', f(cat.AWK),  t(cat.AWK),  AllSpecData);
                    Sol_out.NREM = extractSignalsForSet(EventData, 'stim', f(cat.NREM), t(cat.NREM), AllSpecData);
                    Sol_out.REM  = extractSignalsForSet(EventData, 'stim', f(cat.REM),  t(cat.REM),  AllSpecData);
                    Sol_out.AR   = extractSignalsForSet(EventData, 'stim', f(cat.AR),   t(cat.AR),   AllSpecData);
                    Sol_out.NoAR = extractSignalsForSet(EventData, 'stim', f(cat.NoAR), t(cat.NoAR), AllSpecData);

                    fprintf('[%s] Stim.%s.All: %d\n',  animalID, sol, Sol_out.All.count);
                    fprintf('[%s] Stim.%s.AWK: %d\n',  animalID, sol, Sol_out.AWK.count);
                    fprintf('[%s] Stim.%s.NREM: %d\n', animalID, sol, Sol_out.NREM.count);
                    fprintf('[%s] Stim.%s.REM: %d\n',  animalID, sol, Sol_out.REM.count);
                    fprintf('[%s] Stim.%s.AR: %d\n',   animalID, sol, Sol_out.AR.count);
                    fprintf('[%s] Stim.%s.NoAR: %d\n', animalID, sol, Sol_out.NoAR.count);

                    % keep some metadata
                    Sol_out.meta = struct();
                    Sol_out.meta.model = 'SleepState_v1';
                    Sol_out.meta.preRange  = preRange;
                    Sol_out.meta.postRange = postRange;

                    S.(sol) = Sol_out;
                end
            end
            Stim_results.(animalID) = S;
            save(fullfile(root,'Stim_results.mat'),'Stim_results','-v7.3');
            fprintf('[%s] Wrote Stim_results\n', animalID);
        end
    end

    % ---------- OPTO ----------
    if opt.doOpto
        if ~isfield(OptoStim_results, animalID) || opt.forceOpto
            O = struct();
            if isempty(optoTimes)
                O.AllOptostim = emptyResult();
                O.AWK  = emptyResult(); O.NREM = emptyResult(); O.REM = emptyResult();
                O.AR   = emptyResult(); O.NoAR = emptyResult();
            else
                f = optoFiles; t = optoTimes;

                cat = categorize_sleepState(ProcData, f, t, preRange, postRange);

                O.AllOptostim = extractSignalsForSet(EventData,'stim', f, t, AllSpecData);
                O.AWK  = extractSignalsForSet(EventData,'stim', f(cat.AWK),  t(cat.AWK),  AllSpecData);
                O.NREM = extractSignalsForSet(EventData,'stim', f(cat.NREM), t(cat.NREM), AllSpecData);
                O.REM  = extractSignalsForSet(EventData,'stim', f(cat.REM),  t(cat.REM),  AllSpecData);
                O.AR   = extractSignalsForSet(EventData,'stim', f(cat.AR),   t(cat.AR),   AllSpecData);
                O.NoAR = extractSignalsForSet(EventData,'stim', f(cat.NoAR), t(cat.NoAR), AllSpecData);

                fprintf('[%s] Opto.AllOptostim: %d\n', animalID, O.AllOptostim.count);
                fprintf('[%s] Opto.AWK: %d\n',         animalID, O.AWK.count);
                fprintf('[%s] Opto.NREM: %d\n',        animalID, O.NREM.count);
                fprintf('[%s] Opto.REM: %d\n',         animalID, O.REM.count);
                fprintf('[%s] Opto.AR: %d\n',          animalID, O.AR.count);
                fprintf('[%s] Opto.NoAR: %d\n',        animalID, O.NoAR.count);

                O.meta = struct();
                O.meta.model = 'SleepState_v1';
                O.meta.preRange  = preRange;
                O.meta.postRange = postRange;
            end
            OptoStim_results.(animalID) = O;
            save(fullfile(root,'OptoStim_results.mat'),'OptoStim_results','-v7.3');
            fprintf('[%s] Wrote OptoStim_results\n', animalID);
        end
    end

    % ---------- WHISK ----------
    if opt.doWhisk
        if ~isfield(Whisk_results, animalID) || opt.forceWhisk
            W = extractDurationBinned(EventData,'whisk',WhiskBins, stimTimes, optoTimes, animalID);
            Whisk_results.(animalID) = W;
            save(fullfile(root,'Whisk_results.mat'),'Whisk_results','-v7.3');
            fprintf('[%s] Wrote Whisk_results\n', animalID);
        end
    end

    % ---------- MOVEMENT ----------
    if opt.doMovement
        if ~isfield(Movement_results, animalID) || opt.forceMove
            M = extractDurationBinned(EventData,'movement',MoveBins, stimTimes, optoTimes, animalID);
            Movement_results.(animalID) = M;
            save(fullfile(root,'Movement_results.mat'),'Movement_results','-v7.3');
            fprintf('[%s] Wrote Movement_results\n', animalID);
        end
    end

end
end

%% ===================== Root loaders / structs =====================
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

%% ===================== Per-mouse data load =====================
function [EventData, ProcData, AllSpecData] = loadMouseData(dataDir)
EventData = []; ProcData = []; AllSpecData = [];

ev = dir(fullfile(dataDir,'*_EventData.mat'));
if ~isempty(ev)
    s = load(fullfile(dataDir,ev(1).name),'-mat');
    if isfield(s,'EventData'), EventData = s.EventData; end
end

pd = dir(fullfile(dataDir,'*_ProcData.mat'));
if ~isempty(pd)
    s = load(fullfile(dataDir,pd(1).name),'-mat');
    if isfield(s,'ProcData'), ProcData = s.ProcData; end
end

sp = dir(fullfile(dataDir,'*_AllSpecStructB.mat'));
if ~isempty(sp)
    s2 = load(fullfile(dataDir,sp(1).name),'-mat');
    if isfield(s2,'AllSpecData'), AllSpecData = s2.AllSpecData; end
end
end

%% ===================== Time base helpers =====================
function [tvec, Fs] = getStimTimebase(EventData)
tvec = []; Fs = [];
if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,'stim')
    node = EventData.CBV.P_NE.stim;
    Fs = getScalar(node,'samplingRate',30);
    ep = node.epoch;
    W  = max(1, round(ep.duration*Fs) + 1);
    tvec = (0:(W-1))/Fs - ep.offset;
end
end

function [tvec, Fs] = synthesizeTimebase(~)
Fs = 30;
dur = 30; off = 15;
tvec = (0:(round(dur*Fs)))/Fs - off;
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

%% ===================== Event listings for overlaps =====================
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
isOpto = ~isempty(names) & strcmpi(names,'OptoStim');
if ~isempty(isOpto)
    keep = ~isOpto;
    files = files(keep);
    times = times(keep);
    names = names(keep);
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

%% ===================== Sleep-state categorization (NEW) =====================
function cat = categorize_sleepState(ProcData, fileIDs, eventTimes, preR, postR)
% Returns logical vectors for categories:
%   AWK/NREM/REM based on state at stim bin (t=0 bin)
%   AR/NoAR based on baseline sleep in pre window and any awake in post window

n = numel(eventTimes);
cat = struct();
cat.AWK  = false(n,1);
cat.NREM = false(n,1);
cat.REM  = false(n,1);
cat.AR   = false(n,1);
cat.NoAR = false(n,1);

if isempty(ProcData) || ~isfield(ProcData,'sleep') || ~isfield(ProcData.sleep,'logicals') || ...
   ~isfield(ProcData.sleep.logicals,'Manual')
    % cannot categorize
    return;
end

% bin size (sec): default 5, but try to infer
binSec = 5;
binSec = inferSleepBinSec(ProcData, binSec);

for i = 1:n
    fID = '';
    if i <= numel(fileIDs) && ischar(fileIDs{i})
        fID = fileIDs{i};
    elseif i <= numel(fileIDs) && isstring(fileIDs{i})
        fID = char(fileIDs{i});
    end
    t0 = double(eventTimes(i));

    [awakeVec, nremVec, remVec] = getManualLogicalsForFile(ProcData, fID);

    if isempty(awakeVec) || isempty(nremVec) || isempty(remVec)
        continue;
    end

    % indices for stim bin, pre window, post window (all within same file)
    idxStim = timeToBinIndex(t0, binSec, numel(awakeVec));
    idxPre  = timeWindowToBinIndices(t0 + preR,  binSec, numel(awakeVec));
    idxPost = timeWindowToBinIndices(t0 + postR, binSec, numel(awakeVec));

    % state at stim
    isAwk  = awakeVec(idxStim) == 1;
    isNrem = nremVec(idxStim)  == 1;
    isRem  = remVec(idxStim)   == 1;

    cat.AWK(i)  = isAwk;
    cat.NREM(i) = isNrem;
    cat.REM(i)  = isRem;

    % baseline state from pre window (sleep vs awake)
    preAwake = any(awakeVec(idxPre) == 1);
    preNrem  = any(nremVec(idxPre)  == 1);
    preRem   = any(remVec(idxPre)   == 1);

    baselineSleep = (~preAwake) && (preNrem || preRem);

    % arousal: any awake in post window
    postAwake = any(awakeVec(idxPost) == 1);

    cat.AR(i)   = baselineSleep && postAwake;
    cat.NoAR(i) = baselineSleep && ~postAwake;
end
end

function binSec = inferSleepBinSec(ProcData, defaultVal)
binSec = defaultVal;

% Try common locations people store it
candidates = {
    {'sleep','parameters','binTime'};
    {'sleep','parameters','binLength'};
    {'sleep','binTime'};
    {'sleep','binLength'};
};

for k = 1:numel(candidates)
    path = candidates{k};
    v = tryGetNested(ProcData, path{:});
    if ~isempty(v) && isnumeric(v) && isfinite(v(1)) && v(1) > 0
        binSec = double(v(1));
        return;
    end
end
end

function v = tryGetNested(S, varargin)
v = [];
try
    cur = S;
    for k = 1:numel(varargin)
        f = varargin{k};
        if ~isfield(cur, f), v = []; return; end
        cur = cur.(f);
    end
    v = cur;
catch
    v = [];
end
end

function [awakeVec, nremVec, remVec] = getManualLogicalsForFile(ProcData, fileID)
% Supports:
%  (A) logicals are cell arrays per file
%  (B) logicals are full-session vectors (then returns those)

awakeVec = []; nremVec = []; remVec = [];

M = ProcData.sleep.logicals.Manual;
if ~isfield(M,'awakeLogical') || ~isfield(M,'nremLogical') || ~isfield(M,'remLogical')
    return;
end

A = M.awakeLogical;
N = M.nremLogical;
R = M.remLogical;

% Case 1: cell arrays -> pick file match
if iscell(A) || iscell(N) || iscell(R)
    idx = findProcFileIndex(ProcData, fileID);

    % if we can’t map to a file, try first non-empty cell as fallback
    if isempty(idx)
        idx = firstNonEmptyCellIndex(A, N, R);
    end
    if isempty(idx), return; end

    awakeVec = asColumnLogical(A{idx});
    nremVec  = asColumnLogical(N{idx});
    remVec   = asColumnLogical(R{idx});
    return;
end

% Case 2: numeric/logical vectors
awakeVec = asColumnLogical(A);
nremVec  = asColumnLogical(N);
remVec   = asColumnLogical(R);
end

function idx = findProcFileIndex(ProcData, fileID)
idx = [];

if isempty(fileID), return; end

% Common places: ProcData.data.fileIDs, ProcData.fileIDs, ProcData.notes.fileIDs, etc.
cands = {};

if isfield(ProcData,'data') && isfield(ProcData.data,'fileIDs')
    cands{end+1} = ProcData.data.fileIDs;
end
if isfield(ProcData,'fileIDs')
    cands{end+1} = ProcData.fileIDs;
end

for k = 1:numel(cands)
    F = cands{k};
    if ischar(F), F = cellstr(F); end
    if isstring(F), F = cellstr(F); end
    if ~iscell(F), continue; end

    % exact or substring
    j = find(strcmp(F, fileID), 1, 'first');
    if isempty(j)
        j = find(cellfun(@(c) ~isempty(c) && contains(c, fileID), F), 1, 'first');
    end
    if ~isempty(j)
        idx = j;
        return;
    end
end
end

function idx = firstNonEmptyCellIndex(A,N,R)
idx = [];
try
    n = max([numel(A), numel(N), numel(R)]);
    for k = 1:n
        okA = iscell(A) && k<=numel(A) && ~isempty(A{k});
        okN = iscell(N) && k<=numel(N) && ~isempty(N{k});
        okR = iscell(R) && k<=numel(R) && ~isempty(R{k});
        if okA && okN && okR
            idx = k; return;
        end
    end
catch
    idx = [];
end
end

function v = asColumnLogical(x)
if isempty(x), v = []; return; end
v = x(:);
v = double(v);
v = v > 0;
end

function idx = timeToBinIndex(tSec, binSec, nBins)
% bins assumed: [0..binSec), [binSec..2*binSec), ...
idx = floor(max(tSec,0)/binSec) + 1;
idx = min(max(idx,1), nBins);
end

function idx = timeWindowToBinIndices(rangeSec, binSec, nBins)
t1 = rangeSec(1);
t2 = rangeSec(2);
if t2 < t1
    tmp = t1; t1 = t2; t2 = tmp;
end
i1 = floor(max(t1,0)/binSec) + 1;
i2 = floor(max(t2,0)/binSec) + 1;
i1 = min(max(i1,1), nBins);
i2 = min(max(i2,1), nBins);
idx = i1:i2;
if isempty(idx)
    idx = min(max(round((i1+i2)/2),1), nBins);
end
end

%% ===================== Signal extraction for a set =====================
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
    X = takeColumns(node.(fld), mapColumns(node, fileIDs, eventTimes));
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
        R.cortical_LH_LFP.S = Savg;
        R.cortical_LH_LFP.F = F;
        R.cortical_LH_LFP.T = T;
    end
end
end

%% ===================== Node utilities (unchanged) =====================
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

%% ===================== Spectrogram averaging (unchanged) =====================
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

%% ===================== Duration-binned extractors with overlap removal =====================
function Out = extractDurationBinned(EventData, eventType, Bins, stimTimes, optoTimes, animalID)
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
        idx = [];
    else
        idx = find( keep & dur >= lo & dur < hi );
    end

    f = allF(idx); t = allT(idx);
    R = extractSignalsForSet(EventData, eventType, f, t, []);
    Out.(name) = R;
    fprintf('[%s] %s.%s: %d\n', animalID, cap(eventType), name, R.count);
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

function s = cap(s), if isempty(s), return; else, s(1)=upper(s(1)); end, end
