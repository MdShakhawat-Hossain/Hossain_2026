function Analyze_Events(mouseIDs, varargin)
% Analyze_Events
% Simple, robust extraction and categorization of Stim / OptoStim / Whisk / Movement.
% - Root folder = pwd
% - Loads per-mouse data from <pwd>/<AnimalID>/CombinedImaging/
% - Saves root-level files: Stim_results.mat / OptoStim_results.mat / Whisk_results.mat / Movement_results.mat
% - Matrices are [events x samples]. No NaN prefill; events that cannot be mapped are skipped.
%
% Options (all logical):
%   'doStim'     (true)   - run Stim (LPadSol/RPadSol/AudSol) + (All/PreActive/PreInactive per solenoid)
%   'doOpto'     (true)   - run OptoStim (AllOptostim/PreActive/PreInactive/InactiveToActive/Inactive)
%   'doWhisk'    (true)   - run Whisk (duration bins)
%   'doMovement' (true)   - run Movement (duration bins)
%   'forceStim'  (false)  - overwrite existing Stim_results for mice present
%   'forceOpto'  (false)
%   'forceWhisk' (false)
%   'forceMove'  (false)
%
% Example:
%   Analyze_Events({'NEACh056','NEACh059','NEACh065','NEACh066'}, 'doStim',true,'doOpto',true,'doWhisk',true,'doMovement',true);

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
preRange  = [-5, -0.5];
postRange = [ 0.5,  5];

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

    % load per mouse EventData and Spectrograms
    [EventData, AllSpecData] = loadMouseData(dataDir);
    if isempty(EventData)
        warning('[%s] No EventData loaded.', animalID);
        continue;
    end

    % get stim reference epoch/time base for masks (No alignment done, just for window edges)
    [tvecStim, FsStim] = getStimTimebase(EventData);
    if isempty(tvecStim)
        % If no stim node exists, synthesize a timebase from any available CBT node (rarely needed)
        [tvecStim, FsStim] = synthesizeTimebase(EventData);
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

                    % build activity bins around those stims for categorization
                    [whisk, force, pupil] = pullActivityBins(EventData, f, t, 'stim');

                    % categorize pre/post with size-safe windows using tvecStim
                    cat = categorize_2of3(whisk, force, pupil, tvecStim, preRange, postRange);

                    % extract signals (All, PreActive, PreInactive)
                    Sol_out = struct();
                    Sol_out.All         = extractSignalsForSet(EventData, 'stim', f, t, AllSpecData);
                    if any(cat.PreActive)
                        Sol_out.PreActive   = extractSignalsForSet(EventData, 'stim', f(cat.PreActive), t(cat.PreActive), AllSpecData);
                    else
                        Sol_out.PreActive   = emptyResultLike(Sol_out.All);
                    end
                    if any(~cat.PreActive)
                        Sol_out.PreInactive = extractSignalsForSet(EventData, 'stim', f(~cat.PreActive), t(~cat.PreActive), AllSpecData);
                    else
                        Sol_out.PreInactive = emptyResultLike(Sol_out.All);
                    end

                    % counts
                    fprintf('[%s] Stim.%s.All: %d\n',        animalID, sol, Sol_out.All.count);
                    fprintf('[%s] Stim.%s.PreActive: %d\n',  animalID, sol, Sol_out.PreActive.count);
                    fprintf('[%s] Stim.%s.PreInactive: %d\n',animalID, sol, Sol_out.PreInactive.count);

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
                % none
                O.AllOptostim = emptyResult();
                O.PreActive = emptyResult(); O.PreInactive = emptyResult();
                O.InactiveToActive = emptyResult(); O.Inactive = emptyResult();
            else
                f = optoFiles; t = optoTimes;

                % bin activity around opto (binWhisk/binForce + (optional) pupil)
                [whisk, force, pupil] = pullActivityBins(EventData, f, t, 'stim');

                % 2-of-3 categorization
                cat = categorize_2of3(whisk, force, pupil, tvecStim, preRange, postRange);

                % materialize each category
                O.AllOptostim      = extractSignalsForSet(EventData,'stim', f, t, AllSpecData);
                O.PreActive        = extractSignalsForSet(EventData,'stim', f(cat.PreActive), t(cat.PreActive), AllSpecData);
                O.PreInactive      = extractSignalsForSet(EventData,'stim', f(cat.PreActive==0), t(cat.PreActive==0), AllSpecData);
                O.InactiveToActive = extractSignalsForSet(EventData,'stim', f(~cat.PreActive &  cat.PostActive), t(~cat.PreActive &  cat.PostActive), AllSpecData);
                O.Inactive         = extractSignalsForSet(EventData,'stim', f(~cat.PreActive & ~cat.PostActive), t(~cat.PreActive & ~cat.PostActive), AllSpecData);

                % report
                fprintf('[%s] Opto.AllOptostim: %d\n',    animalID, O.AllOptostim.count);
                fprintf('[%s] Opto.PreActive: %d\n',      animalID, O.PreActive.count);
                fprintf('[%s] Opto.PreInactive: %d\n',    animalID, O.PreInactive.count);
                fprintf('[%s] Opto.InactiveToActive: %d\n',animalID, O.InactiveToActive.count);
                fprintf('[%s] Opto.Inactive: %d\n',       animalID, O.Inactive.count);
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
R = struct('count',0,'timeVector',[]);  % signals will be absent
end

function R = emptyResultLike(A)
if isempty(A) || ~isfield(A,'timeVector')
    R = emptyResult();
else
    R = emptyResult();
    R.timeVector = A.timeVector;
end
end

%% ===================== Per-mouse data load =====================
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

function [tvec, Fs] = synthesizeTimebase(EventData)
% fallback if stim node missing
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
% keep only non-opto for “Stim”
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

%% ===================== Pull binarized activity around events =====================
function [whisk, force, pupil] = pullActivityBins(EventData, fileIDs, eventTimes, eventType)
% Uses the TARGET node's column mapping (no cross-node mapping).
whisk = tryExtract(EventData,'binWhiskerAngle','',eventType,fileIDs,eventTimes);
force = tryExtract(EventData,'binForceSensor','', eventType,fileIDs,eventTimes);
% Pupil is optional; use zDiameter if available, else Diameter; if neither, return []
pupil = [];
Pz = tryExtract(EventData,'Pupil','zDiameter',eventType,fileIDs,eventTimes);
if ~isempty(Pz), pupil = Pz; else
    Pd = tryExtract(EventData,'Pupil','Diameter',eventType,fileIDs,eventTimes);
    pupil = Pd;
end
end

function X = tryExtract(EventData, main, sub, eventType, fileIDs, eventTimes)
node = getNode(EventData, main, sub, eventType);
if isempty(node), X = []; return; end
fld = pickField(node, {'NormData','data'});
if isempty(fld) || isempty(node.(fld)), X = []; return; end

% Map **on the target node**
cols = mapColumns(node, fileIDs, eventTimes);
X = takeColumns(node.(fld), cols);
end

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
% Return indices into node.(fld) columns that correspond to requested (fileIDs,eventTimes)
cols = zeros(numel(eventTimes),1);   % 0 => skip
nodeTimes = [];
nodeFiles = {};
if isfield(node,'eventTime') && ~isempty(node.eventTime), nodeTimes = double(node.eventTime(:)); end
if isfield(node,'fileIDs')   && ~isempty(node.fileIDs),   nodeFiles = node.fileIDs(:);          end
Fs = getScalar(node,'samplingRate',30);
tol = max(1/Fs, 1e-3);

for i = 1:numel(eventTimes)
    j = 0;

    % (1) try time match
    if ~isempty(nodeTimes)
        d = abs(nodeTimes - double(eventTimes(i)));
        k = find(d <= tol, 1, 'first');
        if ~isempty(k), j = k; end
    end

    % (2) fallback: same fileID (exact or substring)
    if j == 0 && ~isempty(nodeFiles) && i <= numel(fileIDs)
        k = find(strcmp(nodeFiles, fileIDs{i}), 1, 'first');
        if isempty(k)
            k = find(cellfun(@(c) ~isempty(c) && contains(c, fileIDs{i}), nodeFiles), 1, 'first');
        end
        if ~isempty(k), j = k; end
    end

    % (3) last resort: nearest time within 5 s
    if j == 0 && ~isempty(nodeTimes)
        [dt, k] = min(abs(nodeTimes - double(eventTimes(i))));
        if ~isempty(dt) && isfinite(dt) && dt < 5, j = k; end
    end

    cols(i) = j;  % 0 => will be skipped
end
end

function X = takeColumns(Mat, cols)
% Returns [events x samples]; skips cols==0; trims to node width; no NaNs.
W = size(Mat,1);
pick = cols(cols > 0);
if isempty(pick), X = []; return; end
% build row-wise without pre-filling NaN
rows = cell(numel(pick),1);
for k = 1:numel(pick)
    c = pick(k);
    if c > size(Mat,2), continue; end
    rows{k} = Mat(:,c).';   % 1 x W
end
rows = rows(~cellfun('isempty',rows));
if isempty(rows), X = []; return; end
X = cell2mat(rows);         % [events x W]
end

%% ===================== Categorization =====================
function cat = categorize_2of3(whisk, force, pupil, tvec, preR, postR)
% Build boolean masks on each stream with size-safe windows from tvec.
preMaskW  = timeMaskLike(whisk, tvec, preR);
postMaskW = timeMaskLike(whisk, tvec, postR);
preMaskF  = timeMaskLike(force, tvec, preR);
postMaskF = timeMaskLike(force, tvec, postR);
preMaskP  = timeMaskLike(pupil, tvec, preR);
postMaskP = timeMaskLike(pupil, tvec, postR);

n = max([size(whisk,1), size(force,1), size(pupil,1), 0]);
cat = struct('PreActive',false(n,1),'PostActive',false(n,1));
cat.All = true(n,1);

% pupil threshold from pooled pre-window (robust)
if isempty(pupil)
    thrP = 0;
else
    ppre = mean(pupil(:,preMaskP),2,'omitnan');
    thrP = mean(ppre,'omitnan') + 0.25*std(ppre,0,'omitnan');
    if ~isfinite(thrP), thrP = 0; end
end

for i = 1:n
    wpre  = ~isempty(whisk) && any(whisk(i,preMaskW)  > 0.5);
    fpre  = ~isempty(force) && any(force(i,preMaskF)  > 0.5);
    ppre  = ~isempty(pupil) && (mean(pupil(i,preMaskP),'omitnan') > thrP);

    wpost = ~isempty(whisk) && any(whisk(i,postMaskW) > 0.5);
    fpost = ~isempty(force) && any(force(i,postMaskF) > 0.5);
    ppost = ~isempty(pupil) && (mean(pupil(i,postMaskP),'omitnan') > thrP);

    cat.PreActive(i)  = (double(wpre)+double(fpre)+double(ppre))   >= 2;
    cat.PostActive(i) = (double(wpost)+double(fpost)+double(ppost))>= 2;
end
end

function m = timeMaskLike(mat, tvec, range)
if isempty(mat), m = []; return; end
T  = size(mat,2);
tv = linspace(tvec(1), tvec(end), T);
m  = tv >= range(1) & tv <= range(2);
if ~any(m)
    [~,ix] = min(abs(tv - mean(range)));
    m = false(1,T); m(ix) = true;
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

% timeVector from the **eventType's** CBV.P_NE node
ref = [];
if isfield(EventData,'CBV') && isfield(EventData.CBV,'P_NE') && isfield(EventData.CBV.P_NE,eventType)
    ref = EventData.CBV.P_NE.(eventType);
end
Fs = getScalar(ref,'samplingRate',30);
ep = ref.epoch; W = max(1, round(ep.duration*Fs)+1);
tvec = (0:(W-1))/Fs - ep.offset;
R.timeVector = tvec;

% signals to collect: [events x samples]
menu = { ...
    'CBV','P_ACh',        {'NormData','data'};
    'CBV','P_NE',         {'NormData','data'};
    'GFP','P_ACh',        {'NormData','data'};
    'GFP','P_NE',         {'NormData','data'};
    'Pupil','zDiameter',  {'NormData','data'};
    'Pupil','Diameter',   {'NormData','data'};
    'binWhiskerAngle','', {'NormData','data'};
    'binForceSensor','',  {'NormData','data'};
    'whiskerAngle','',    {'NormData','data'};
    'forceSensor','',     {'NormData','data'};
    'cortical_LH','gammaBandPower',  {'NormData','data'};
    'cortical_LH','gammaBandSignal', {'NormData','data'};
};

for k = 1:size(menu,1)
    main = menu{k,1}; sub = menu{k,2}; cands = menu{k,3};
    node = getNode(EventData, main, sub, eventType);
    if isempty(node), continue; end
    fld = pickField(node, cands); if isempty(fld), continue; end
    X = takeColumns(node.(fld), mapColumns(node, fileIDs, eventTimes));
    if isempty(X), continue; end

    % store
    tag = main;
    if ~isempty(sub), tag = [tag '_' sub]; end
    R.(tag).Raw  = X;
    R.(tag).Mean = mean(X,1);
    R.(tag).StD  = std(X,0,1);
end

% Spectrogram (optional if present)
if ~isempty(AllSpecData) && isfield(AllSpecData,'cortical_LH')
    [Savg, F, T] = averageSpecForEvents(fileIDs, eventTimes, AllSpecData, 'cortical_LH', 10, 15, 15);
    if ~isempty(Savg)
        R.cortical_LH_LFP.S   = Savg;  % z-like referenced (baseline-subtracted per event)
        R.cortical_LH_LFP.F   = F;
        R.cortical_LH_LFP.T   = T;     % from -15..+15 at 0.1 s resolution
    end
end
end

function [msSpec, Fref, Tref] = averageSpecForEvents(fileIDs, eventTimes, AllSpecData, field, specFs, preWin, postWin)
% Average spectrogram slices on a common (F,T) grid with per-event baseline subtraction.
% Returns:
%   msSpec [nF x nT], Fref [nF x 1], Tref [1 x nT]

msSpec = [];
Fref = [];
Tref = (-preWin:(1/specFs):postWin);     % common target time grid

if ~isfield(AllSpecData,field), return; end

holdZ = [];
haveRef = false;

for ee = 1:numel(fileIDs)
    fileID = fileIDs{ee};

    % find spectrogram for this file
    match = [];
    for ff = 1:length(AllSpecData.(field).fileIDs)
        if contains(AllSpecData.(field).fileIDs{ff}, fileID)
            match = ff; break;
        end
    end
    if isempty(match), continue; end

    Sdat = AllSpecData.(field).normS{match};   % [nF x nTorig]
    F    = AllSpecData.(field).F{match};       % [nF x 1]
    T    = AllSpecData.(field).T{match};       % [1 x nTorig]

    if isempty(Sdat) || isempty(F) || isempty(T), continue; end

    % compute time window indices in the *native* T grid
    evStart = eventTimes(ee) - preWin;
    evEnd   = eventTimes(ee) + postWin;
    iStart  = find(T >= evStart, 1, 'first');
    iEnd    = find(T <= evEnd,   1, 'last');
    if isempty(iStart) || isempty(iEnd) || iEnd < iStart, continue; end

    Sseg = Sdat(:, iStart:iEnd);       % [nF x nTseg]
    Tseg = T(iStart:iEnd);             % [1 x nTseg]

    % establish reference F the first time we have a valid event
    if ~haveRef
        Fref = F(:);                   % use this event's freq grid as reference
        haveRef = true;
    end

    % --- Baseline over first ~2 s of Tseg (like before) ---
    % translate "~2 s" to columns in the native Tseg
    if numel(Tseg) >= 2
        dt_native = median(diff(Tseg));
    else
        dt_native = 1/specFs; % fallback
    end
    baseCols = max(1, min(size(Sseg,2), round(2 / max(dt_native, eps))));
    base = mean(Sseg(:, 1:baseCols), 2);   % [nF x 1]
    SsegZ = Sseg - base;                   % baseline subtracted

    % --- Interpolate to common (Fref, Tref) ---
    % If grids already match closely, skip heavy interpolation.
    sameF = (numel(F) == numel(Fref)) && all(abs(F(:)-Fref(:)) < 1e-9);
    sameT = (numel(Tseg) == numel(Tref)) && all(abs(Tseg(:)-Tref(:)) < 1e-9);

    if sameF && sameT
        Sref = SsegZ;  % already aligned
    else
        % two-step interp: time first (per frequency), then frequency (per time)
        % 1) time interp to Tref
        S_time = nan(numel(F), numel(Tref));
        for rr = 1:numel(F)
            S_time(rr,:) = interp1(Tseg, SsegZ(rr,:), Tref, 'linear', NaN);
        end
        % 2) freq interp to Fref (column-wise)
        Sref = nan(numel(Fref), numel(Tref));
        for cc = 1:numel(Tref)
            Sref(:,cc) = interp1(F, S_time(:,cc), Fref, 'linear', NaN);
        end
    end

    % stack — guaranteed same size now
    if isempty(holdZ)
        holdZ = Sref;                           % [nF x nT]
    else
        holdZ = cat(3, holdZ, Sref);            % [nF x nT x nEvents]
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

% overlap remove: any candidate with a stim/opto within [-5,+5] s of its time is dropped
keep = true(numel(allT),1);
if ~isempty(stimTimes)
    keep = keep & noOverlap(allT, stimTimes, 5);
end
if ~isempty(optoTimes)
    keep = keep & noOverlap(allT, optoTimes, 5);
end

for b = 1:numel(Bins)
    name = Bins{b}.name; lo = Bins{b}.min; hi = Bins{b}.max;
    idx = find( keep & ~isempty(dur) & dur >= lo & dur < hi );
    f = allF(idx); t = allT(idx);
    R = extractSignalsForSet(EventData, eventType, f, t, []);
    Out.(name) = R;
    % Use the known animalID instead of guessing from fileIDs
    fprintf('[%s] %s.%s: %d\n', animalID, cap(eventType), name, R.count);
end
end


function tf = noOverlap(times, others, w)
% true if |times - others| > w everywhere
tf = true(numel(times),1);
if isempty(others), return; end
for k = 1:numel(times)
    if any(abs(others - times(k)) <= w)
        tf(k) = false;
    end
end
end

function s = cap(s), if isempty(s), return; else, s(1)=upper(s(1)); end, end
