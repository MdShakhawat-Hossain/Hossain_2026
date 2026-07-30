function Analyze_evoked_stats(animalID, rootFolder, varargin)
% Analyze_evoked_stats (EventData SxN aware)
% - EventData.*.stim/whisk/rest matrices are SxN (e.g., 901xN), onset at ~451.
% - Converts kept columns (events) into 1xS cell rows for metrics.
% - Stim/Whisk: baseline [-2..0]s wrt onset; metrics [0..5]s after onset (adaptive if short).
% - Rest: from EventData.*.rest; use pre-onset slice samples [150:420] exactly.
% - CBV: combine ACh/NE by pairwise mean after per-side metrics.
% - Pupil: uses zDiameter for all; Diameter only as last fallback for REST if zDiameter missing.
% - Robust solenoidName matching + fallback to "keep all".
% - Diagnostics for counts and "too-short".

% ===================== USER-EDITABLE SETTINGS =====================
% REST window (indices into EventData.*.rest.data rows; SAMPLE-BASED)
REST_SLICE      = [300 420];     % [i0 i1] samples (at your data0s sampling rate)

% STIM metrics window and baselining (SECONDS, relative to onset)
STIM_WIN        = [0 5];         % [t0 t1] sec post-onset used for metrics
BASELINE_PRE    = 2;             % seconds BEFORE onset for baseline mean
MIN_POST        = 1;             % require at least this much post-onset data (sec)

% WHISK filtering limits
WHISK_MAX_DUR   = 5.0;           % max whisk episode duration (sec)
WHISK_MIN_PUFF  = 5.0;           % min puffDistance (use your data’s units)
% =================================================================

% -------- parse inputs --------
p = inputParser;
addParameter(p,'forceRerun',true,@islogical);
addParameter(p,'firstHrs',"false",@(x) any(validatestring(x,["false","true"])));
addParameter(p,'debug',true,@islogical);
parse(p,varargin{:});
forceRerun = p.Results.forceRerun;
firstHrs   = p.Results.firstHrs;
debug      = p.Results.debug;
dbg = @(varargin) (debug && fprintf(varargin{:}));

% -------- paths --------
if firstHrs == "false"
    dataLocation = fullfile(rootFolder, animalID, 'CombinedImaging');
else
    dataLocation = fullfile(rootFolder, animalID, 'FirstHours');
end
if ~isfolder(dataLocation), error('Data folder not found: %s', dataLocation); end

statsPath = fullfile(rootFolder, 'Mean_Stats.mat');
if exist(statsPath,'file') && ~forceRerun
    fprintf('[%s] Mean_Stats.mat exists (forceRerun=false). Skipping.\n', animalID);
    return
end

% -------- load --------
cwd = pwd; cleanup = onCleanup(@() cd(cwd)); cd(dataLocation);
restDataFileID  = firstOrEmpty(dir('*_RestData.mat'));
eventDataFileID = firstOrEmpty(dir('*_EventData.mat'));
sleepDataFileID = firstOrEmpty(dir('*_SleepData.mat'));
assert(~isempty(restDataFileID) && ~isempty(eventDataFileID) && ~isempty(sleepDataFileID), 'Missing .mat inputs.');

RestData  = load(restDataFileID,'-mat').RestData; %#ok<NASGU> % not used for REST now, but kept for SR + compatibility
EventData = load(eventDataFileID,'-mat').EventData;
SleepData = load(sleepDataFileID,'-mat').SleepData;
fprintf('\n=== %s | Loaded ===\n', animalID);

% -------- params (wired to user settings) --------
modelType   = 'Manual';
winSec      = STIM_WIN;      % metrics window after onset (seconds)
basePreSec  = BASELINE_PRE;  % baseline length before onset (seconds)
minPostSec  = MIN_POST;      % at least X sec post-onset required

% sample rates (from RestData)
srCBV   = tryGet(@() RestData.CBV.P_ACh.CBVCamSamplingRate, ...
             tryGet(@() RestData.CBV.P_ACh.RhodamineCamSamplingRate, 30));
srGFP   = tryGet(@() RestData.GFP.P_ACh.CBVCamSamplingRate, ...
             tryGet(@() RestData.GFP.P_ACh.RhodamineCamSamplingRate, 30));
srPupil = tryGet(@() RestData.Pupil.Diameter.CBVCamSamplingRate, 30);

[sosCBV,gCBV] = butterSOS(4, 1/(srCBV/2));
[sosGFP,gGFP] = butterSOS(4, 1/(srGFP/2));
[sosP,  gP  ] = butterSOS(4, 1/(srPupil/2));

% -------- STIM (robust labels, no sleep filter) --------
dbg('\n-- STIM --\n');
stimLabels_A = {'RPadSol','RPad','Right'};
stimLabels_N = {'LPadSol','LPad','Left'};

[CBV_Stim_A, stimA_t, stimA_d] = getStimColsAsCell(EventData,'CBV','P_ACh', stimLabels_A, dbg);
[CBV_Stim_N, stimN_t, stimN_d] = getStimColsAsCell(EventData,'CBV','P_NE',  stimLabels_N, dbg);
[GFP_Stim_A] = getStimColsAsCellSimple(EventData,'GFP','P_ACh', stimLabels_A, dbg);
[GFP_Stim_N] = getStimColsAsCellSimple(EventData,'GFP','P_NE',  stimLabels_N, dbg);
[PUP_Stim]   = getStimColsAsCellPupil(EventData,                  stimLabels_A, dbg);

stimWins = buildEventWindows(stimA_t, stimA_d, stimN_t, stimN_d);
dbg('stimWins=%d\n', size(stimWins,1));

% -------- REM windows to exclude whisk --------
remWins = [];
if isfield(SleepData,modelType) && isfield(SleepData.(modelType),'REM') && isfield(SleepData.(modelType).REM,'BinTimes')
    remBins = vecnum(SleepData.(modelType).REM.BinTimes);
    if ~isempty(remBins), remWins = [remBins, remBins + 5]; end
end
dbg('remWins=%d\n', size(remWins,1));

% -------- WHISK (<=WHISK_MAX_DUR s, drop overlap stim/REM, no sleep filter) --------
dbg('\n-- WHISK --\n');
[CBV_whA]   = getWhiskColsAsCell(EventData,'CBV','P_ACh', srCBV,  WHISK_MAX_DUR, WHISK_MIN_PUFF, stimWins, remWins, dbg);
[CBV_whN]   = getWhiskColsAsCell(EventData,'CBV','P_NE',  srCBV,  WHISK_MAX_DUR, WHISK_MIN_PUFF, stimWins, remWins, dbg);
[GFP_Wh_A]  = getWhiskColsAsCell(EventData,'GFP','P_ACh', srGFP,  WHISK_MAX_DUR, WHISK_MIN_PUFF, stimWins, remWins, dbg);
[GFP_Wh_N]  = getWhiskColsAsCell(EventData,'GFP','P_NE',  srGFP,  WHISK_MAX_DUR, WHISK_MIN_PUFF, stimWins, remWins, dbg);
[PUP_Wh]    = getWhiskColsAsCellPupil(EventData,           srPupil,WHISK_MAX_DUR, WHISK_MIN_PUFF, stimWins, remWins, dbg);

% -------- REST (FROM EventData.*.rest; slice REST_SLICE pre-onset) --------
dbg('\n-- REST (EventData.*.rest; slice user-defined) --\n');
CBV_restA = getRestSlice(EventData,'CBV','P_ACh',REST_SLICE(1),REST_SLICE(2),dbg);
CBV_restN = getRestSlice(EventData,'CBV','P_NE', REST_SLICE(1),REST_SLICE(2),dbg);
GFP_restA = getRestSlice(EventData,'GFP','P_ACh',REST_SLICE(1),REST_SLICE(2),dbg);
GFP_restN = getRestSlice(EventData,'GFP','P_NE', REST_SLICE(1),REST_SLICE(2),dbg);
PUP_rest  = getRestSlicePupil(EventData,          REST_SLICE(1),REST_SLICE(2),dbg);

% -------- SLEEP (as-is; N×1 cells of 1×S) --------
CBV_NREM_A = tryGet(@() SleepData.(modelType).NREM.data.CBV.P_ACh, {});
CBV_NREM_N = tryGet(@() SleepData.(modelType).NREM.data.CBV.P_NE,  {});
GFP_NREM_A = tryGet(@() SleepData.(modelType).NREM.data.GFP.P_ACh, {});
GFP_NREM_N = tryGet(@() SleepData.(modelType).NREM.data.GFP.P_NE,  {});
PUP_NREM   = tryGet(@() SleepData.(modelType).NREM.data.Pupil.zDiameter, {});

CBV_REM_A={}; CBV_REM_N={}; GFP_REM_A={}; GFP_REM_N={}; PUP_REM={};
if isfield(SleepData.(modelType),'REM')
    CBV_REM_A = tryGet(@() SleepData.(modelType).REM.data.CBV.P_ACh, {});
    CBV_REM_N = tryGet(@() SleepData.(modelType).REM.data.CBV.P_NE,  {});
    GFP_REM_A = tryGet(@() SleepData.(modelType).REM.data.GFP.P_ACh, {});
    GFP_REM_N = tryGet(@() SleepData.(modelType).REM.data.GFP.P_NE,  {});
    PUP_REM   = tryGet(@() SleepData.(modelType).REM.data.Pupil.zDiameter, {});
end

% ================= METRICS =================
% Stim/Whisk: baseline [-BASELINE_PRE..0]s; post window [STIM_WIN] (adaptive)
CBV_stA = onsetWinMetrics(CBV_Stim_A, sosCBV, gCBV, srCBV, winSec, basePreSec, minPostSec);
CBV_stN = onsetWinMetrics(CBV_Stim_N, sosCBV, gCBV, srCBV, winSec, basePreSec, minPostSec);
CBV_st  = combineMetricStruct(CBV_stA, CBV_stN);

CBV_whA = onsetWinMetrics(CBV_whA, sosCBV, gCBV, srCBV, winSec, basePreSec, minPostSec);
CBV_whN = onsetWinMetrics(CBV_whN, sosCBV, gCBV, srCBV, winSec, basePreSec, minPostSec);
CBV_wh  = combineMetricStruct(CBV_whA, CBV_whN);

% Rest: metrics on fixed slice (filtered, no extra baseline/detrend)
CBV_reA = segmentMetrics(CBV_restA, sosCBV, gCBV);
CBV_reN = segmentMetrics(CBV_restN, sosCBV, gCBV);
CBV_re  = combineMetricStruct(CBV_reA, CBV_reN);

% Sleep = full epochs (no onset baseline)
CBV_nrA = fullMetrics(CBV_NREM_A, sosCBV, gCBV);
CBV_nrN = fullMetrics(CBV_NREM_N, sosCBV, gCBV);
CBV_nr  = combineMetricStruct(CBV_nrA, CBV_nrN);

CBV_rmA = fullMetrics(CBV_REM_A,  sosCBV, gCBV);
CBV_rmN = fullMetrics(CBV_REM_N,  sosCBV, gCBV);
CBV_rm  = combineMetricStruct(CBV_rmA, CBV_rmN);

CBV = struct('Rest',CBV_re,'Whisk',CBV_wh,'Stim',CBV_st,'NREM',CBV_nr,'REM',CBV_rm);

% GFP (separate)
GFP_ACh.Rest = segmentMetrics(GFP_restA, sosGFP, gGFP);
GFP_NE.Rest  = segmentMetrics(GFP_restN,  sosGFP, gGFP);
GFP_ACh.Whisk = onsetWinMetrics(GFP_Wh_A,  sosGFP, gGFP, srGFP, winSec, basePreSec, minPostSec);
GFP_NE.Whisk  = onsetWinMetrics(GFP_Wh_N,  sosGFP, gGFP, srGFP, winSec, basePreSec, minPostSec);
GFP_ACh.Stim  = onsetWinMetrics(GFP_Stim_A, sosGFP, gGFP, srGFP, winSec, basePreSec, minPostSec);
GFP_NE.Stim   = onsetWinMetrics(GFP_Stim_N, sosGFP, gGFP, srGFP, winSec, basePreSec, minPostSec);
GFP_ACh.NREM  = fullMetrics(GFP_NREM_A, sosGFP, gGFP);
GFP_ACh.REM   = fullMetrics(GFP_REM_A,  sosGFP, gGFP);
GFP_NE.NREM   = fullMetrics(GFP_NREM_N, sosGFP, gGFP);
GFP_NE.REM    = fullMetrics(GFP_REM_N,  sosGFP, gGFP);

% Pupil
PUPIL.Rest = segmentMetrics(PUP_rest, sosP, gP);
PUPIL.Whisk = onsetWinMetrics(PUP_Wh,   sosP, gP, srPupil, winSec, basePreSec, minPostSec);
PUPIL.Stim  = onsetWinMetrics(PUP_Stim, sosP, gP, srPupil, winSec, basePreSec, minPostSec);
PUPIL.NREM  = fullMetrics(PUP_NREM, sosP, gP);
PUPIL.REM   = fullMetrics(PUP_REM,  sosP, gP);

% ---- diagnostics on STIM post-onset availability ----
if debug
    fprintf('\n[DIAG] STIM kept: CBV_A=%d, CBV_N=%d, GFP_A=%d, GFP_N=%d, PUP=%d\n', ...
        numel(CBV_Stim_A), numel(CBV_Stim_N), numel(GFP_Stim_A), numel(GFP_Stim_N), numel(PUP_Stim));
    showTooShort('CBV_A', CBV_Stim_A, srCBV, minPostSec);
    showTooShort('CBV_N', CBV_Stim_N, srCBV, minPostSec);
    showTooShort('GFP_A', GFP_Stim_A, srGFP, minPostSec);
    showTooShort('GFP_N', GFP_Stim_N, srGFP, minPostSec);
    showTooShort('PUP',   PUP_Stim,   srPupil, minPostSec);
end

% -------- save --------
cd(rootFolder);
if exist('Mean_Stats.mat','file'), Mean_Stats = load('Mean_Stats.mat','-mat').Mean_Stats; else, Mean_Stats = struct(); end
Mean_Stats.(animalID).CBV     = CBV;
Mean_Stats.(animalID).GFP_ACh = GFP_ACh;
Mean_Stats.(animalID).GFP_NE  = GFP_NE;
Mean_Stats.(animalID).Pupil   = PUPIL;
save('Mean_Stats.mat','Mean_Stats','-v7.3');

fprintf('[%s] Done.\n', animalID);
end

% ================= helpers =================
function name = firstOrEmpty(s), if isempty(s), name=''; else, name=s(1).name; end, end
function v = tryGet(f,def), try, v=f(); if isempty(v), v=def; end, catch, v=def; end, end
function [sos,g] = butterSOS(n,Wn), [z,p,k]=butter(n,Wn,'low'); [sos,g]=zp2sos(z,p,k); end

function v = vecnum(x)
if isempty(x), v=[]; return; end
if isnumeric(x), v=x(:); return; end
if iscell(x)
    try, v = cell2mat(cellfun(@(y) y(:), x(:), 'UniformOutput', false)); catch, v=[]; end
    v = v(:);
else, v=[]; end
end

function C = colsToCell(dataSxN, mask)
if isempty(dataSxN), C={}; return; end
if islogical(mask), mask = find(mask); end
if isempty(mask), C={}; return; end
sel = dataSxN(:,mask);       % S x M
sel = sel.';                  % M x S
C = arrayfun(@(i) sel(i,:), 1:size(sel,1), 'UniformOutput', false).';
end

% ---------- REST from EventData.*.rest ----------
function OUT = getRestSlice(EventData, top, hemi, i0, i1, dbg)
OUT = {};
if ~(isfield(EventData,top) && isfield(EventData.(top),hemi) && isfield(EventData.(top).(hemi),'rest'))
    dbg('%s.%s.rest: <missing>\n', top, hemi); return
end
R = EventData.(top).(hemi).rest;
S = size(R.data,1);
i0 = max(1, min(S, i0)); i1 = max(1, min(S, i1));
if i1 < i0, dbg('%s.%s.rest: invalid slice\n', top, hemi); return; end
slice = R.data(i0:i1,:);         % (len) x N
OUT   = colsToCell(slice, true(1,size(slice,2)));
dbg('%s.%s.rest: using slice [%d:%d], events=%d\n', top, hemi, i0, i1, numel(OUT));
end
function OUT = getRestSlicePupil(EventData, i0, i1, dbg)
OUT = {};
if ~(isfield(EventData,'Pupil') && isfield(EventData.Pupil,'zDiameter') && isfield(EventData.Pupil.zDiameter,'rest'))
    dbg('Pupil.zDiameter.rest: <missing>\n'); return
end
R = EventData.Pupil.zDiameter.rest;
S = size(R.data,1);
i0 = max(1, min(S, i0)); i1 = max(1, min(S, i1));
if i1 < i0, dbg('Pupil.rest: invalid slice\n'); return; end
slice = R.data(i0:i1,:);         % (len) x N
OUT   = colsToCell(slice, true(1,size(slice,2)));
dbg('Pupil.rest: using slice [%d:%d], events=%d\n', i0, i1, numel(OUT));
end

% ---------- STIM helpers ----------
function [Dcell, t, du] = getStimColsAsCell(EventData, top, hemi, labelList, dbg)
Dcell={}; t=[]; du=[];
if ~(isfield(EventData,top) && isfield(EventData.(top),hemi) && isfield(EventData.(top).(hemi),'stim'))
    dbg('%s.%s.stim: <missing>\n', top, hemi); return
end
S  = EventData.(top).(hemi).stim;
[S, mask] = labelMask(S, labelList, dbg, sprintf('%s.%s.stim',top,hemi));
Dcell = colsToCell(S.data, mask);
t  = maskPick(S,'eventTime', mask, 0);
du = maskPick(S,'duration',  mask, 0);
end

function Dcell = getStimColsAsCellSimple(EventData, top, hemi, labelList, dbg)
Dcell={};
if ~(isfield(EventData,top) && isfield(EventData.(top),hemi) && isfield(EventData.(top).(hemi),'stim')), return; end
S  = EventData.(top).(hemi).stim;
[S, mask] = labelMask(S, labelList, dbg, sprintf('%s.%s.stim',top,hemi));
Dcell = colsToCell(S.data, mask);
end

function Dcell = getStimColsAsCellPupil(EventData, labelList, dbg)
Dcell={};
if ~(isfield(EventData,'Pupil') && isfield(EventData.Pupil,'zDiameter') && isfield(EventData.Pupil.zDiameter,'stim')), return; end
S = EventData.Pupil.zDiameter.stim;
[S, mask] = labelMask(S, labelList, dbg, 'Pupil.zDiameter.stim');
Dcell = colsToCell(S.data, mask);
end

% ---------- WHISK helpers ----------
function [Wcell] = getWhiskColsAsCell(EventData, top, hemi, fs, maxDurSec, minPuff, stimWins, remWins, dbg)
Wcell = {};
if ~(isfield(EventData,top) && isfield(EventData.(top),hemi) && isfield(EventData.(top).(hemi),'whisk'))
    dbg('%s.%s.whisk: <missing>\n', top, hemi); return
end
W   = EventData.(top).(hemi).whisk;
data = W.data;                     % S x N
n0   = size(data,2);
dur  = getNumCol(getfield_safe(W,'duration', getfield_safe(W,'durations',[]))); dur = fitLen(dur,n0,NaN);
puff = getNumCol(getfield_safe(W,'puffDistance', getfield_safe(W,'puffDistances',[]))); puff = fitLen(puff,n0,NaN);
evtT = getNumCol(getfield_safe(W,'eventTime',[])); evtT = fitLen(evtT,n0,NaN);

% durations already in seconds for whisk (usually), but guard:
d_sec = dur;
valid = isfinite(dur) & ~isnan(dur);
if any(dur(valid) > 60) && fs>0
    d_sec = dur./fs;
end
passDur  = d_sec <= (maxDurSec + 1e-9);
passPuff = puff  >  (minPuff   + 1e-12);
passDur(isnan(passDur)) = false; passPuff(isnan(passPuff)) = false;
keep1 = passDur & passPuff;

t_good = evtT(keep1);
d_good = d_sec(keep1);
keep2  = ~overlap_with_windows(t_good, d_good, stimWins) & ~in_windows(t_good, remWins);
mask   = false(n0,1); idx = find(keep1); mask(idx(keep2)) = true;

dbg('%s.%s.whisk total=%d\n', top, hemi, n0);
dbg('  pass dur<=%.1fs & puff>%.1f = %d; drop overlap -> kept=%d\n', maxDurSec, minPuff, sum(keep1), sum(mask));
Wcell = colsToCell(data, mask);
end

function Wcell = getWhiskColsAsCellPupil(EventData, fs, maxDurSec, minPuff, stimWins, remWins, dbg)
Wcell = {};
if ~(isfield(EventData,'Pupil') && isfield(EventData.Pupil,'zDiameter') && isfield(EventData.Pupil.zDiameter,'whisk')), return; end
W   = EventData.Pupil.zDiameter.whisk;
data= W.data; n0 = size(data,2);
dur  = getNumCol(getfield_safe(W,'duration', getfield_safe(W,'durations',[]))); dur = fitLen(dur,n0,NaN);
puff = getNumCol(getfield_safe(W,'puffDistance', getfield_safe(W,'puffDistances',[]))); puff = fitLen(puff,n0,NaN);
evtT = getNumCol(getfield_safe(W,'eventTime',[])); evtT = fitLen(evtT,n0,NaN);

d_sec = dur;
valid = isfinite(dur) & ~isnan(dur);
if any(dur(valid) > 60) && fs>0, d_sec = dur./fs; end
passDur  = d_sec <= (maxDurSec + 1e-9);
passPuff = puff  >  (minPuff   + 1e-12);
passDur(isnan(passDur)) = false; passPuff(isnan(passPuff)) = false;
keep1 = passDur & passPuff;

t_good = evtT(keep1);
d_good = d_sec(keep1);
keep2  = ~overlap_with_windows(t_good, d_good, stimWins) & ~in_windows(t_good, remWins);
mask   = false(n0,1); idx = find(keep1); mask(idx(keep2)) = true;

dbg('Pupil.whisk kept=%d\n', sum(mask));
Wcell = colsToCell(data, mask);
end

% ---- windows / masks ----
function stimWins = buildEventWindows(tA, dA, tN, dN)
tA = vecnum(tA); dA = vecnum(dA); if isempty(dA)&&~isempty(tA), dA = zeros(size(tA)); end
tN = vecnum(tN); dN = vecnum(dN); if isempty(dN)&&~isempty(tN), dN = zeros(size(tN)); end
Aw = []; Nw = [];
if ~isempty(tA), Aw = [tA, tA + max(dA, 1)]; end
if ~isempty(tN), Nw = [tN, tN + max(dN, 1)]; end
stimWins = [Aw; Nw]; stimWins = stimWins(~any(isnan(stimWins),2),:);
end

function tf = overlap_with_windows(evTimes, evDur, wins)
if isempty(evTimes), tf = false(0,1); return, end
evTimes = evTimes(:); evDur = evDur(:);
if isempty(wins), tf = false(size(evTimes)); return, end
tf = false(numel(evTimes),1);
for i=1:numel(evTimes)
    A0 = evTimes(i); A1 = evTimes(i) + max(evDur(i), 1e-6);
    tf(i) = any( (A0 < wins(:,2)) & (A1 > wins(:,1)) );
end
end

function tf = in_windows(evTimes, wins)
if isempty(evTimes), tf = false(0,1); return, end
evTimes = evTimes(:);
if isempty(wins), tf = false(size(evTimes)); return, end
tf = false(numel(evTimes),1);
for i=1:numel(evTimes)
    t = evTimes(i);
    tf(i) = any( (t >= wins(:,1)) & (t < wins(:,2)) );
end
end

% ---- label mask for stim ----
function [Sout, mask] = labelMask(Sin, labelList, dbg, tag)
Sout = Sin;
n0 = size(Sin.data,2);         % columns = events
names = canonizeNamesVector(getfield_safe(Sin,'solenoidName',[]), n0);
want  = lower(string(labelList(:)));
if isempty(want)
    mask = true(n0,1);
else
    mask = ismember(names, want);
    if ~any(mask)
        dbg('  [%s fallback] No label match; keeping ALL.\n', tag);
        mask = true(n0,1);
    else
        dbg('  pass(labels) = %d\n', sum(mask));
    end
end
end

function names = canonizeNamesVector(rawNames, n0)
if isempty(rawNames)
    names = strings(n0,1);
elseif iscell(rawNames)
    names = string(rawNames(:));
elseif isstring(rawNames)
    names = rawNames(:);
elseif ischar(rawNames)
    names = string(cellstr(rawNames));
else
    names = strings(n0,1);
end
names = lower(names(:));
if numel(names) > n0, names = names(1:n0); end
if numel(names) < n0, names = [names; strings(n0 - numel(names),1)]; end
end

function out = getfield_safe(S, f, defaultVal)
if isstruct(S) && isfield(S,f), out = S.(f); else, out = defaultVal; end
end

function v = maskPick(S, f, mask, defaultVal)
v = defaultVal*ones(sum(mask),1);
if ~isfield(S,f) || isempty(S.(f)), return; end
x = S.(f);
if iscell(x)
    try, x = cell2mat(cellfun(@(y) y(:), x(:), 'UniformOutput', false)); catch, x = []; end
end
x = x(:);
if numel(x) >= numel(mask)
    v = x(mask);
end
end

% ---- metrics ----
function M = onsetWinMetrics(cellTraces, sos, g, fs, winSec, basePreSec, minPostSec)
% Each element is a 1xS row with onset at ~mid-point (S/2+1).
M = struct('mean',[],'peak',[],'p2p',[]);
if isempty(cellTraces), return; end
C = cellTraces; if ~iscell(C), C = num2cell(C,2); end
n  = numel(C);
mv = nan(n,1); pk = nan(n,1); pp = nan(n,1);
for i=1:n
    x = C{i}; if isempty(x), continue; end
    x = filtfilt(sos,g,x(:)'); N = numel(x);
    idx0 = max(1, round(N/2));           % onset sample index (451 for 901)
    % baseline [-basePre..0]s -> indices [idx0-basePre*fs .. idx0-1]
    bSamp = max(1, idx0 - round(basePreSec*fs));
    bEnd  = max(1, idx0 - 1);
    if bEnd < bSamp, bSamp = 1; end
    base  = mean(x(bSamp:bEnd), 'omitnan');
    x     = x - base;
    % post window [0..winSec(2)] -> [idx0 .. idx0 + winSec(2)*fs]
    i0 = idx0;
    maxPost = N - i0 + 1;
    if maxPost < round(minPostSec*fs), continue; end
    i1 = i0 -1 + min(maxPost, round((winSec(2)-winSec(1))*fs));
    seg = x(i0:i1);
    if isempty(seg), continue; end
    mv(i) = mean(seg,'omitnan');
    pk(i) = max(seg);
    pp(i) = max(seg) - min(seg);
end
M.mean = mv(~isnan(mv)); M.peak = pk(~isnan(pk)); M.p2p = pp(~isnan(pp));
end

function M = segmentMetrics(cellTraces, sos, g)
% Direct metrics on provided segment (filtered).
M = struct('mean',[],'peak',[],'p2p',[]);
if isempty(cellTraces), return; end
C = cellfun(@(x) x(:)', cellTraces, 'UniformOutput', false);
n  = numel(C);
mv = nan(n,1); pk = nan(n,1); pp = nan(n,1);
for i=1:n
    x = C{i}; if isempty(x), continue; end
    x = filtfilt(sos,g,x(:)'); 
    mv(i) = mean(x,'omitnan');
    pk(i) = max(x);
    pp(i) = max(x)-min(x);
end
M.mean = mv(~isnan(mv)); M.peak = pk(~isnan(pk)); M.p2p = pp(~isnan(pp));
end

function M = fullMetrics(cellTraces, sos, g)
M = segmentMetrics(cellTraces, sos, g);
end

function Z = combineMetricStruct(A, N)
Z.mean = pairmean(A.mean, N.mean);
Z.peak = pairmean(A.peak, N.peak);
Z.p2p  = pairmean(A.p2p,  N.p2p);
end
function v = pairmean(a,n)
if isempty(a) && isempty(n), v=[]; return; end
a=a(:); n=n(:); L=max(numel(a),numel(n));
aa=nan(L,1); nn=nan(L,1);
if ~isempty(a), aa(1:numel(a))=a; end
if ~isempty(n), nn(1:numel(n))=n; end
v = mean([aa,nn],2,'omitnan'); if all(isnan(v)), v=[]; end
end

function showTooShort(tag, C, fs, minPostSec)
if isempty(C), fprintf('  %s: empty\n', tag); return; end
n = numel(C); ts=0;
for i=1:n
    x=C{i};
    idx0 = max(1, round(numel(x)/2));
    if numel(x) - idx0 +1 < round(minPostSec*fs), ts=ts+1; end
end
fprintf('  %s: trials=%d, too-short(<%.1fs post)=%d\n', tag, n, minPostSec, ts);
end

function v = getNumCol(x)
% Normalize inputs (numeric / cell arrays) to a single column vector.
if isempty(x), v = []; return; end
if isnumeric(x)
    v = x(:);
    return
end
if iscell(x)
    try
        v = cell2mat(cellfun(@(y) y(:), x(:), 'UniformOutput', false)); 
    catch
        v = [];
    end
    v = v(:);
else
    v = [];
end
end

function v = fitLen(v, n, pad)
% Ensure vector v has exactly n elements (trim or pad with PAD).
if isempty(v)
    v = pad*ones(n,1);
    return
end
v = v(:);
if numel(v) > n
    v = v(1:n);
elseif numel(v) < n
    v = [v; pad*ones(n - numel(v), 1)];
end
end

