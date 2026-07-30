function Cache = BuildAllXcorrCache_FromEventAndSleep(animalID, rootFolder, cfgIn)
% BuildAllXcorrCache_FromEventAndSleep
% -------------------------------------------------------------------------
% One-stop builder for EVENT + SLEEP xcorr:
%   1) Extract signal segments used for xcorr (events: epochs; sleep: per-episode cells)
%   2) Cache those extracted segments to disk for fast reruns
%   3) If cached segments exist (same cfgSignature), skip extraction and just run xcorr
%
% Output saved to:
%   <rootFolder>/<animalID>/CombinedImaging/<animalID>_XcorrCache.mat
%
% Cache contains:
%   Cache.cfgSignature
%   Cache.signals.events.<eventKey>.<signal>.<side>  (NxW double)
%   Cache.signals.sleep.<sleepType>.<signal>.<side>  (cell, each episode vector)
%   Cache.xcorr.events.<eventKey>.<pairName>.<storeSide>  (xcorr results)
%   Cache.xcorr.sleep.<sleepType>.<pairName>.<storeSide>  (xcorr results)
%
% Signals used here:
%   - CBV:   sides cfg.sides (P_NE, P_ACh) + optional Combined
%   - GFP:   sides cfg.sides
%   - Pupil: stored under side cfg.pupil.sideName (default 'OTHER')
%
% Requested 5 pairs (computed for BOTH events + sleep):
%   1) GFP NE  vs CBV NE
%   2) GFP ACh vs CBV ACh
%   3) Pupil   vs CBV  (Combined OR Separate; selectable)
%   4) GFP NE  vs Pupil
%   5) GFP ACh vs Pupil
%
% MdS (2026) - tailored for your CBV/GFP/Pupil pipelines

%% ---------------- DEFAULT CFG ----------------
cfg = struct();

% ---- IO / behavior ----
cfg.saveToDisk            = true;
cfg.forceReExtractSignals  = false; % if true, ignore cached signals and rebuild them
cfg.forceRecomputeXcorr    = true;  % typically true; if false and xcorr exists, skip

% ---- Sampling ----
cfg.Fs = 30;

% ---- Which sources ----
cfg.doEvents = true;
cfg.doSleep  = true;

% ---- Which event keys to compute ----
cfg.events.doRest     = true;
cfg.events.doWhisk    = true;
cfg.events.doMovement = true;
cfg.events.doStim     = true;

% ---- Stim splitting options ----
cfg.stim.splitContraIpsi  = true;   % makes StimContra + StimIpsi
cfg.stim.includeAuditory  = true;   % makes StimAuditory if AudSol exists
cfg.stim.includeOptoSubset= true;   % makes OptoStim subset (solenoidName=='OptoStim')
cfg.stim.excludeOptoFromPadPools = true;

% Convention you’ve used before:
%   P_NE contra = LPadSol
%   P_ACh contra = RPadSol
cfg.stim.contraForSide.P_NE  = 'LPadSol';
cfg.stim.contraForSide.P_ACh = 'RPadSol';
cfg.stim.ipsiForSide.P_NE    = 'RPadSol';
cfg.stim.ipsiForSide.P_ACh   = 'LPadSol';

% ---- Sleep types ----
cfg.sleep.doNREM = true;
cfg.sleep.doREM  = true;

% ---- Signals to extract/cache ----
cfg.signals = struct();
cfg.signals.wantCBV   = true;
cfg.signals.wantGFP   = true;
cfg.signals.wantPupil = true;   % REQUIRED for your requested 5 pairs

% Hemisphere sides available in your data
cfg.sides = {'P_NE','P_ACh'};

% Pupil storage "side" name
cfg.pupil = struct();
cfg.pupil.sideName = 'OTHER';    % where pupil will be stored: Pupil.OTHER

% ---- Combined hemispheres for xcorr ----
cfg.combineCBV = true;  % needed for Pupil vs CBV Combined option
cfg.combineGFP = false;

% ---- Pupil vs CBV mode ----
% 'combined' -> Pupil vs CBV.Combined only
% 'separate' -> Pupil vs CBV.P_NE AND Pupil vs CBV.P_ACh
cfg.pupilVsCBVMode = 'combined';

% ---- XCORR settings ----
cfg.xcorr = struct();
cfg.xcorr.maxLagSec  = 10;        % +/- seconds
cfg.xcorr.normalize  = 'coeff';   % 'coeff' is typical
cfg.xcorr.useDetrend = true;      % detrend each segment before xcorr
cfg.xcorr.useZscore  = false;     % optional

% ---- NEW: Optional low-pass before xcorr (DEFAULT TRUE) ----
cfg.xcorr.useLowpass   = true;    % default ON
cfg.xcorr.lowpassFcHz  = 1;       % cutoff (Hz)
cfg.xcorr.lowpassOrder = 4;       % Butterworth order (filtfilt)

% ---- Windows used to TRIM signal segments BEFORE xcorr ----
cfg.event = struct();
cfg.event.preSec = 15;                 % onset index = preSec*Fs + 1
cfg.eventXcorrWin = struct();          % optional per-event/per-signal/per-side overrides
cfg.eventXcorrWinDefault = [-2, 10];   % relative to onset

cfg.sleepXcorrWinDefault = struct('lenSec', 30, 'endOffsetSec', 0, 'startOffsetSec', []);
cfg.sleepXcorrWin = struct();          % optional overrides

% ---- Apply cfgIn overrides ----
if exist('cfgIn','var') && ~isempty(cfgIn)
    cfg = mergeCfgStruct(cfg, cfgIn);
end

% ---- Build the requested 5 pairs (after cfgIn override) ----
cfg = buildRequestedPairs(cfg);

%% ---------------- Locate files ----------------
dataLocation = fullfile(rootFolder, animalID, 'CombinedImaging');
if ~exist(dataLocation,'dir')
    error('Missing CombinedImaging folder: %s', dataLocation);
end
cd(dataLocation);

eventDataFile = dir('*_EventData.mat');
sleepDataFile = dir('*_SleepData.mat');

E = []; S = [];
if ~isempty(eventDataFile)
    tmp = load(eventDataFile(1).name,'-mat');
    if isfield(tmp,'EventData'), E = tmp.EventData; end
end
if ~isempty(sleepDataFile)
    tmp = load(sleepDataFile(1).name,'-mat');
    if isfield(tmp,'SleepData'), S = tmp.SleepData; end
end

cacheFile = fullfile(dataLocation, [animalID '_XcorrCache.mat']);

%% ---------------- Load existing cache (if any) ----------------
Cache = struct();
Cache.animalID = animalID;
Cache.rootFolder = rootFolder;

cfgSignature = makeCfgSignature(cfg);
Cache.cfgSignature = cfgSignature;

loadedCache = [];
if exist(cacheFile,'file')
    try
        loadedCache = load(cacheFile,'-mat');
        if isfield(loadedCache,'Cache')
            loadedCache = loadedCache.Cache;
        end
    catch
        loadedCache = [];
    end
end

% Decide whether we can reuse signals
reuseSignals = false;
if ~isempty(loadedCache) && isfield(loadedCache,'signals') && isfield(loadedCache,'cfgSignature') ...
        && strcmpi(loadedCache.cfgSignature, cfgSignature) && ~cfg.forceReExtractSignals
    reuseSignals = true;
    Cache.signals = loadedCache.signals;
else
    Cache.signals = struct('events',struct(),'sleep',struct());
end

% Decide whether we can reuse xcorr (usually you want to recompute)
reuseXcorr = false;
if ~isempty(loadedCache) && isfield(loadedCache,'xcorr') && ~cfg.forceRecomputeXcorr
    Cache.xcorr = loadedCache.xcorr;
    reuseXcorr = true;
else
    Cache.xcorr = struct('events',struct(),'sleep',struct());
end

%% ======================================================================
%                           EXTRACT SIGNALS
% ======================================================================
if cfg.doEvents
    if isempty(E)
        warning('No EventData found for %s', animalID);
    else
        if ~reuseSignals || ~isfield(Cache.signals,'events')
            Cache.signals.events = struct();
        end

        if cfg.events.doRest,     Cache = ensureEventSignals(Cache, E, cfg, 'rest');      end
        if cfg.events.doWhisk,    Cache = ensureEventSignals(Cache, E, cfg, 'whisk');     end
        if cfg.events.doMovement, Cache = ensureEventSignals(Cache, E, cfg, 'movement');  end

        if cfg.events.doStim
            Cache = ensureStimSignals(Cache, E, cfg);
        end
    end
end

if cfg.doSleep
    if isempty(S) || ~isfield(S,'Manual')
        warning('No SleepData.Manual found for %s', animalID);
    else
        if ~reuseSignals || ~isfield(Cache.signals,'sleep')
            Cache.signals.sleep = struct();
        end

        if cfg.sleep.doNREM && isfield(S.Manual,'NREM')
            Cache = ensureSleepSignals(Cache, S.Manual.NREM, cfg, 'NREM');
        end
        if cfg.sleep.doREM && isfield(S.Manual,'REM')
            Cache = ensureSleepSignals(Cache, S.Manual.REM, cfg, 'REM');
        end
    end
end

%% ======================================================================
%                           COMPUTE XCORR
% ======================================================================
if ~reuseXcorr
    % EVENTS
    if cfg.doEvents && isfield(Cache.signals,'events')
        evKeys = fieldnames(Cache.signals.events);
        for iK = 1:numel(evKeys)
            eventKey = evKeys{iK};
            Cache = computeXcorrForOneDomain(Cache, cfg, 'events', eventKey);
        end
    end

    % SLEEP
    if cfg.doSleep && isfield(Cache.signals,'sleep')
        slKeys = fieldnames(Cache.signals.sleep);
        for iK = 1:numel(slKeys)
            sleepType = slKeys{iK};
            Cache = computeXcorrForOneDomain(Cache, cfg, 'sleep', sleepType);
        end
    end
end

%% ---------------- Save ----------------
Cache.createdOn = datestr(now);
Cache.matlabVersion = version;

if cfg.saveToDisk
    try
        save(cacheFile,'Cache','-v7.3');
    catch ME
        warning('Failed saving cache: %s', ME.message);
    end
end

end

%% ======================================================================
% ============================ HELPERS ===================================
% ======================================================================

function cfg = buildRequestedPairs(cfg)
% Build the 5 requested pairs. Uses fixed sides for NE vs ACh.

pupilSide = cfg.pupil.sideName;

pairs = {};

% 1) GFP NE vs CBV NE
pairs{end+1} = struct( ...
    'name','GFP_P_NE_vs_CBV_P_NE', ...
    'A','GFP','B','CBV', ...
    'sideA','P_NE','sideB','P_NE', ...
    'storeSide','P_NE');

% 2) GFP ACh vs CBV ACh
pairs{end+1} = struct( ...
    'name','GFP_P_ACh_vs_CBV_P_ACh', ...
    'A','GFP','B','CBV', ...
    'sideA','P_ACh','sideB','P_ACh', ...
    'storeSide','P_ACh');

% 3) Pupil vs CBV (Combined OR Separate)
mode = lower(string(cfg.pupilVsCBVMode));
if mode == "combined"
    pairs{end+1} = struct( ...
        'name','Pupil_vs_CBV_Combined', ...
        'A','Pupil','B','CBV', ...
        'sideA',pupilSide,'sideB','Combined', ...
        'storeSide','Combined');
else
    pairs{end+1} = struct( ...
        'name','Pupil_vs_CBV_P_NE', ...
        'A','Pupil','B','CBV', ...
        'sideA',pupilSide,'sideB','P_NE', ...
        'storeSide','P_NE');
    pairs{end+1} = struct( ...
        'name','Pupil_vs_CBV_P_ACh', ...
        'A','Pupil','B','CBV', ...
        'sideA',pupilSide,'sideB','P_ACh', ...
        'storeSide','P_ACh');
end

% 4) GFP NE vs Pupil
pairs{end+1} = struct( ...
    'name','GFP_P_NE_vs_Pupil', ...
    'A','GFP','B','Pupil', ...
    'sideA','P_NE','sideB',pupilSide, ...
    'storeSide','P_NE');

% 5) GFP ACh vs Pupil
pairs{end+1} = struct( ...
    'name','GFP_P_ACh_vs_Pupil', ...
    'A','GFP','B','Pupil', ...
    'sideA','P_ACh','sideB',pupilSide, ...
    'storeSide','P_ACh');

cfg.xcorr.pairs = pairs;
end

function Cache = ensureEventSignals(Cache, E, cfg, eventType)
eventKey = upperFirst(eventType); % Rest/Whisk/Movement
if isfield(Cache.signals.events, eventKey)
    return
end

raw = struct();

% CBV
if cfg.signals.wantCBV && isfield(E,'CBV')
    for s = 1:numel(cfg.sides)
        side = cfg.sides{s};
        raw.CBV.(side) = safeGetEventEpochs(E,'CBV',side,eventType);
    end
end

% GFP
if cfg.signals.wantGFP && isfield(E,'GFP')
    for s = 1:numel(cfg.sides)
        side = cfg.sides{s};
        raw.GFP.(side) = safeGetEventEpochs(E,'GFP',side,eventType);
    end
end

% Pupil -> store as Pupil.(cfg.pupil.sideName)
if cfg.signals.wantPupil && isfield(E,'Pupil')
    ps = cfg.pupil.sideName;
    if isfield(E.Pupil,'zDiameter')
        raw.Pupil.(ps) = safeGetEventEpochs2(E.Pupil,'zDiameter',eventType);
    elseif isfield(E.Pupil,'Diameter')
        raw.Pupil.(ps) = safeGetEventEpochs2(E.Pupil,'Diameter',eventType);
    end
end

rawTrim = trimEventEpochsForXcorr(raw, cfg, eventType);
rawTrim = addCombinedSignals(rawTrim, cfg);

Cache.signals.events.(eventKey) = rawTrim;
end

function Cache = ensureStimSignals(Cache, E, cfg)
if ~isfield(E,'CBV') || ~isfield(E.CBV,'P_NE') || ~isfield(E.CBV.P_NE,'stim')
    return
end

stimNode = E.CBV.P_NE.stim;
if ~isfield(stimNode,'solenoidName') || isempty(stimNode.solenoidName)
    if ~isfield(Cache.signals.events,'Stim')
        Cache.signals.events.Stim = ensureStimPool(E, cfg, 'Stim', []);
    end
    return
end

sol = stimNode.solenoidName(:);

maskOpt = strcmpi(sol,'OptoStim');
maskAud = strcmpi(sol,'AudSol');
maskL   = strcmpi(sol,'LPadSol');
maskR   = strcmpi(sol,'RPadSol');

if cfg.stim.excludeOptoFromPadPools
    maskL = maskL & ~maskOpt;
    maskR = maskR & ~maskOpt;
end

if cfg.stim.splitContraIpsi
    if ~isfield(Cache.signals.events,'StimContra')
        masksContra = struct();
        masksContra.P_NE  = strcmpi(sol, cfg.stim.contraForSide.P_NE);
        masksContra.P_ACh = strcmpi(sol, cfg.stim.contraForSide.P_ACh);
        if cfg.stim.excludeOptoFromPadPools
            masksContra.P_NE  = masksContra.P_NE  & ~maskOpt;
            masksContra.P_ACh = masksContra.P_ACh & ~maskOpt;
        end
        Cache.signals.events.StimContra = ensureStimPool(E, cfg, 'StimContra', masksContra);
    end

    if ~isfield(Cache.signals.events,'StimIpsi')
        masksIpsi = struct();
        masksIpsi.P_NE  = strcmpi(sol, cfg.stim.ipsiForSide.P_NE);
        masksIpsi.P_ACh = strcmpi(sol, cfg.stim.ipsiForSide.P_ACh);
        if cfg.stim.excludeOptoFromPadPools
            masksIpsi.P_NE  = masksIpsi.P_NE  & ~maskOpt;
            masksIpsi.P_ACh = masksIpsi.P_ACh & ~maskOpt;
        end
        Cache.signals.events.StimIpsi = ensureStimPool(E, cfg, 'StimIpsi', masksIpsi);
    end
else
    if ~isfield(Cache.signals.events,'Stim')
        masksAll = struct('P_NE', maskL|maskR, 'P_ACh', maskL|maskR);
        Cache.signals.events.Stim = ensureStimPool(E, cfg, 'Stim', masksAll);
    end
end

if cfg.stim.includeAuditory && any(maskAud) && ~isfield(Cache.signals.events,'StimAuditory')
    masksAud = struct('P_NE', maskAud, 'P_ACh', maskAud);
    Cache.signals.events.StimAuditory = ensureStimPool(E, cfg, 'StimAuditory', masksAud);
end

if cfg.stim.includeOptoSubset && any(maskOpt) && ~isfield(Cache.signals.events,'OptoStim')
    masksOpt = struct('P_NE', maskOpt, 'P_ACh', maskOpt);
    Cache.signals.events.OptoStim = ensureStimPool(E, cfg, 'OptoStim', masksOpt);
end

end

function out = ensureStimPool(E, cfg, keyName, masks)
raw = struct();

% CBV
if cfg.signals.wantCBV && isfield(E,'CBV')
    for s = 1:numel(cfg.sides)
        side = cfg.sides{s};
        m = [];
        if isstruct(masks) && isfield(masks, side), m = masks.(side); end
        raw.CBV.(side) = safeGetEventEpochs(E,'CBV',side,'stim', m);
    end
end

% GFP
if cfg.signals.wantGFP && isfield(E,'GFP')
    for s = 1:numel(cfg.sides)
        side = cfg.sides{s};
        m = [];
        if isstruct(masks) && isfield(masks, side), m = masks.(side); end
        raw.GFP.(side) = safeGetEventEpochs(E,'GFP',side,'stim', m);
    end
end

% Pupil (union mask for pupil epochs)
if cfg.signals.wantPupil && isfield(E,'Pupil')
    ps = cfg.pupil.sideName;
    m = [];
    if isstruct(masks) && isfield(masks,'P_NE')
        m = masks.P_NE;
        if isfield(masks,'P_ACh'), m = (m | masks.P_ACh); end
    end
    if isfield(E.Pupil,'zDiameter')
        raw.Pupil.(ps) = safeGetEventEpochs2(E.Pupil,'zDiameter','stim', m);
    elseif isfield(E.Pupil,'Diameter')
        raw.Pupil.(ps) = safeGetEventEpochs2(E.Pupil,'Diameter','stim', m);
    end
end

rawTrim = trimEventEpochsForXcorr(raw, cfg, 'stim');
rawTrim = addCombinedSignals(rawTrim, cfg);

out = rawTrim;
out.meta.keyName = keyName;
out.meta.type = 'stim';
out.meta.hasMasks = ~isempty(masks);
end

function Cache = ensureSleepSignals(Cache, SleepNode, cfg, sleepType)
if isfield(Cache.signals.sleep, sleepType)
    return
end
if ~isfield(SleepNode,'data')
    return
end

D = SleepNode.data;
raw = struct();

% CBV
if cfg.signals.wantCBV && isfield(D,'CBV')
    for s = 1:numel(cfg.sides)
        side = cfg.sides{s};
        raw.CBV.(side) = safeGetSleepCells(D,'CBV',side);
    end
end

% GFP
if cfg.signals.wantGFP && isfield(D,'GFP')
    for s = 1:numel(cfg.sides)
        side = cfg.sides{s};
        raw.GFP.(side) = safeGetSleepCells(D,'GFP',side);
    end
end

% Pupil -> store as Pupil.(cfg.pupil.sideName)
if cfg.signals.wantPupil && isfield(D,'Pupil')
    ps = cfg.pupil.sideName;
    if isfield(D.Pupil,'zDiameter')
        tmp = D.Pupil.zDiameter;
        if iscell(tmp), raw.Pupil.(ps) = tmp; end
    elseif isfield(D.Pupil,'Diameter')
        tmp = D.Pupil.Diameter;
        if iscell(tmp), raw.Pupil.(ps) = tmp; end
    end
end

rawTrim = trimSleepCellsForXcorr(raw, cfg, sleepType);
rawTrim = addCombinedSignals(rawTrim, cfg);

Cache.signals.sleep.(sleepType) = rawTrim;
end

function Cache = computeXcorrForOneDomain(Cache, cfg, domain, key)
if ~isfield(Cache.signals, domain) || ~isfield(Cache.signals.(domain), key)
    return
end

sig = Cache.signals.(domain).(key);
maxLag = round(cfg.xcorr.maxLagSec * cfg.Fs);

for ip = 1:numel(cfg.xcorr.pairs)
    pair = cfg.xcorr.pairs{ip};
    pairName = pair.name;

    sideA = char(pair.sideA);
    sideB = char(pair.sideB);

    [Xa, Xb] = getPairData2(sig, pair.A, pair.B, sideA, sideB);
    if isempty(Xa) || isempty(Xb)
        continue
    end

    res = runXcorrBatch(Xa, Xb, maxLag, cfg);

    storeSide = char(pair.storeSide);
    Cache.xcorr.(domain).(key).(pairName).(storeSide) = res;
end

Cache.xcorr.(domain).(key).meta.Fs = cfg.Fs;
Cache.xcorr.(domain).(key).meta.maxLagSec = cfg.xcorr.maxLagSec;
Cache.xcorr.(domain).(key).meta.normalize = cfg.xcorr.normalize;
Cache.xcorr.(domain).(key).meta.useLowpass = cfg.xcorr.useLowpass;
Cache.xcorr.(domain).(key).meta.lowpassFcHz = cfg.xcorr.lowpassFcHz;
Cache.xcorr.(domain).(key).meta.lowpassOrder = cfg.xcorr.lowpassOrder;
Cache.xcorr.(domain).(key).meta.pairsBuiltOn = datestr(now);
Cache.xcorr.(domain).(key).meta.pupilVsCBVMode = cfg.pupilVsCBVMode;
end

function res = runXcorrBatch(Xa, Xb, maxLag, cfg)
res = struct();

if iscell(Xa)
    n = min(numel(Xa), numel(Xb));
    lags = (-maxLag:maxLag);
    L = numel(lags);
    rmat = nan(n, L);

    for i = 1:n
        a = Xa{i}; b = Xb{i};
        if isempty(a) || isempty(b) || ~isnumeric(a) || ~isnumeric(b), continue; end
        a = double(a(:)); b = double(b(:));
        m = min(numel(a), numel(b));
        if m < 5, continue; end
        a = a(1:m); b = b(1:m);

        [c, ~] = oneXcorr(a, b, maxLag, cfg);
        rmat(i,:) = c(:).';
    end

    res.lagsSec = lags / cfg.Fs;
    res.r = rmat;

else
    n = min(size(Xa,1), size(Xb,1));
    Xa = Xa(1:n,:); Xb = Xb(1:n,:);
    W = min(size(Xa,2), size(Xb,2));
    Xa = Xa(:,1:W); Xb = Xb(:,1:W);

    lags = (-maxLag:maxLag);
    L = numel(lags);
    rmat = nan(n, L);

    for i = 1:n
        a = Xa(i,:); b = Xb(i,:);
        if all(isnan(a)) || all(isnan(b)), continue; end
        a = a(:); b = b(:);
        m = min(numel(a), numel(b));
        if m < 5, continue; end
        a = a(1:m); b = b(1:m);

        [c, ~] = oneXcorr(a, b, maxLag, cfg);
        rmat(i,:) = c(:).';
    end

    res.lagsSec = lags / cfg.Fs;
    res.r = rmat;
end
end

function [c, lags] = oneXcorr(a, b, maxLag, cfg)
a = a(:); b = b(:);

% Remove non-finite first (filters + detrend behave badly with NaNs/Infs)
good = isfinite(a) & isfinite(b);
a = a(good);
b = b(good);

lags = (-maxLag:maxLag);
if numel(a) < 5 || numel(b) < 5
    c = nan(size(lags));
    return
end

% OPTIONAL low-pass filtering BEFORE detrend/zscore (DEFAULT TRUE)
if isfield(cfg,'xcorr') && isfield(cfg.xcorr,'useLowpass') && cfg.xcorr.useLowpass
    a = applyLowpass1D(a, cfg.Fs, cfg.xcorr.lowpassFcHz, cfg.xcorr.lowpassOrder);
    b = applyLowpass1D(b, cfg.Fs, cfg.xcorr.lowpassFcHz, cfg.xcorr.lowpassOrder);
end

if cfg.xcorr.useDetrend
    a = detrend(a);
    b = detrend(b);
end
if cfg.xcorr.useZscore
    a = zscore(a);
    b = zscore(b);
end

[c, lags] = xcorr(a, b, maxLag, cfg.xcorr.normalize);
end

function [Xa, Xb] = getPairData2(sig, A, B, sideA, sideB)
Xa = []; Xb = [];
if ~isfield(sig,A) || ~isfield(sig,B), return; end
if ~isfield(sig.(A),sideA) || ~isfield(sig.(B),sideB), return; end
Xa = sig.(A).(sideA);
Xb = sig.(B).(sideB);
end

function rawTrim = trimEventEpochsForXcorr(raw, cfg, eventType)
rawTrim = raw;
Fs = cfg.Fs;

fields = fieldnames(raw);
for iF = 1:numel(fields)
    sigName = fields{iF};
    sub = raw.(sigName);
    if ~isstruct(sub), continue; end

    sides = fieldnames(sub);
    for iS = 1:numel(sides)
        side = sides{iS};
        X = sub.(side);
        if isempty(X), continue; end

        tWin = cfg.eventXcorrWinDefault;
        try
            if isfield(cfg,'eventXcorrWin') && isfield(cfg.eventXcorrWin, eventType) && ...
               isfield(cfg.eventXcorrWin.(eventType), sigName) && ...
               isfield(cfg.eventXcorrWin.(eventType).(sigName), side)
                tWin = cfg.eventXcorrWin.(eventType).(sigName).(side);
            end
        catch
        end

        W = size(X,2);
        onsetIdx = round(cfg.event.preSec*Fs) + 1;
        i0 = onsetIdx + round(tWin(1)*Fs);
        i1 = onsetIdx + round(tWin(2)*Fs);
        i0 = max(1, i0); i1 = min(W, i1);

        if i1 < i0
            rawTrim.(sigName).(side) = X;
        else
            rawTrim.(sigName).(side) = X(:, i0:i1);
        end
    end
end
end

function rawTrim = trimSleepCellsForXcorr(raw, cfg, sleepType)
rawTrim = raw;
Fs = cfg.Fs;

fields = fieldnames(raw);
for iF = 1:numel(fields)
    sigName = fields{iF};
    sub = raw.(sigName);
    if ~isstruct(sub), continue; end

    sides = fieldnames(sub);
    for iS = 1:numel(sides)
        side = sides{iS};
        C = sub.(side);
        if isempty(C) || ~iscell(C), continue; end

        spec = cfg.sleepXcorrWinDefault;
        try
            if isfield(cfg,'sleepXcorrWin') && isfield(cfg.sleepXcorrWin, sleepType) && ...
               isfield(cfg.sleepXcorrWin.(sleepType), sigName) && ...
               isfield(cfg.sleepXcorrWin.(sleepType).(sigName), side)
                spec = cfg.sleepXcorrWin.(sleepType).(sigName).(side);
            end
        catch
        end
        if ~isfield(spec,'lenSec'), spec.lenSec = cfg.sleepXcorrWinDefault.lenSec; end
        if ~isfield(spec,'endOffsetSec'), spec.endOffsetSec = cfg.sleepXcorrWinDefault.endOffsetSec; end
        if ~isfield(spec,'startOffsetSec'), spec.startOffsetSec = cfg.sleepXcorrWinDefault.startOffsetSec; end

        rawTrim.(sigName).(side) = trimSleepCellsBySpec(C, Fs, spec);
    end
end
end

function C2 = trimSleepCellsBySpec(C, Fs, spec)
C2 = C;
lenN = max(1, round(spec.lenSec*Fs));
useStart = ~isempty(spec.startOffsetSec) && isfinite(spec.startOffsetSec);

for i = 1:numel(C)
    x = C{i};
    if isempty(x) || ~isnumeric(x), continue; end
    x = double(x(:));
    n = numel(x);

    if useStart
        s0 = max(1, round(spec.startOffsetSec*Fs) + 1);
        s1 = min(n, s0 + lenN - 1);
    else
        offN = max(0, round(spec.endOffsetSec*Fs));
        endIdx = n - offN;
        s1 = min(n, endIdx);
        s0 = max(1, s1 - lenN + 1);
    end

    if s1 < s0
        C2{i} = x;
    else
        C2{i} = x(s0:s1);
    end
end
end

function out = addCombinedSignals(in, cfg)
out = in;

if cfg.combineCBV && isfield(out,'CBV') && isfield(out.CBV,'P_NE') && isfield(out.CBV,'P_ACh')
    out.CBV.Combined = combineTwoDomains(out.CBV.P_NE, out.CBV.P_ACh);
end

if cfg.combineGFP && isfield(out,'GFP') && isfield(out.GFP,'P_NE') && isfield(out.GFP,'P_ACh')
    out.GFP.Combined = combineTwoDomains(out.GFP.P_NE, out.GFP.P_ACh);
end
end

function C = combineTwoDomains(A, B)
if isempty(A) || isempty(B)
    C = [];
    return
end

if iscell(A) && iscell(B)
    n = min(numel(A), numel(B));
    C = cell(n,1);
    for i = 1:n
        a = A{i}; b = B{i};
        if isempty(a) || isempty(b)
            C{i} = [];
            continue
        end
        a = double(a(:)); b = double(b(:));
        m = min(numel(a), numel(b));
        C{i} = mean([a(1:m), b(1:m)], 2, 'omitnan');
    end
else
    n = min(size(A,1), size(B,1));
    w = min(size(A,2), size(B,2));
    C = mean(cat(3, A(1:n,1:w), B(1:n,1:w)), 3, 'omitnan');
end
end

function X = safeGetEventEpochs(E, main, side, eventType, subsetMask)
X = [];
try
    if ~isfield(E,main), return; end
    if ~isfield(E.(main),side), return; end
    if ~isfield(E.(main).(side),eventType), return; end
    nd = E.(main).(side).(eventType);

    df = pickDataField(nd, {'data','NormData','normData','raw'});
    if isempty(df) || ~isfield(nd,df), return; end
    M = nd.(df); % [W x N]
    if isempty(M), return; end

    if nargin >= 5 && ~isempty(subsetMask)
        subsetMask = logical(subsetMask(:));
        if size(M,2) == numel(subsetMask)
            M = M(:, subsetMask);
        end
    end

    X = M.'; % [N x W]
catch
    X = [];
end
end

function X = safeGetEventEpochs2(node, subField, eventType, subsetMask)
X = [];
try
    if ~isfield(node,subField), return; end
    nd = node.(subField);
    if ~isfield(nd,eventType), return; end
    nd2 = nd.(eventType);

    df = pickDataField(nd2, {'data','NormData','normData','raw'});
    if isempty(df) || ~isfield(nd2,df), return; end
    M = nd2.(df); % [W x N]
    if isempty(M), return; end

    if nargin >= 4 && ~isempty(subsetMask)
        subsetMask = logical(subsetMask(:));
        if size(M,2) == numel(subsetMask)
            M = M(:, subsetMask);
        end
    end

    X = M.'; % [N x W]
catch
    X = [];
end
end

function C = safeGetSleepCells(D, main, side)
C = [];
try
    if ~isfield(D,main), return; end
    if ~isfield(D.(main),side), return; end
    tmp = D.(main).(side);
    if iscell(tmp), C = tmp; end
catch
    C = [];
end
end

function df = pickDataField(node, candidates)
df = '';
for k = 1:numel(candidates)
    if isfield(node, candidates{k})
        df = candidates{k};
        return
    end
end
end

function s = upperFirst(t)
t = char(t);
s = lower(t);
s(1) = upper(s(1));
end

function sig = makeCfgSignature(cfg)
try
    b = getByteStreamFromArray(cfg);
    sig = sprintf('CFG_%08X', sum(uint32(b)));
catch
    sig = ['CFG_' num2str(randi(1e9))];
end
end

function out = mergeCfgStruct(def, in)
out = def;
if isempty(in), return; end
f = fieldnames(in);
for k = 1:numel(f)
    key = f{k};
    if isstruct(in.(key))
        if isfield(out,key) && isstruct(out.(key))
            out.(key) = mergeCfgStruct(out.(key), in.(key));
        else
            out.(key) = in.(key);
        end
    else
        out.(key) = in.(key);
    end
end
end

% ---------------- NEW helper: zero-phase low-pass ----------------
function y = applyLowpass1D(x, Fs, fcHz, order)
% applyLowpass1D - zero-phase Butterworth low-pass via filtfilt
x = double(x(:));

if isempty(fcHz) || ~isfinite(fcHz) || fcHz <= 0 || ~isfinite(Fs) || Fs <= 0
    y = x; return
end

nyq = Fs/2;
if fcHz >= nyq
    y = x; return
end

if isempty(order) || ~isfinite(order) || order < 1
    order = 4;
end

% filtfilt needs enough points to be stable
if numel(x) < (3*order + 1)
    y = x; return
end

Wn = fcHz / nyq;
[b,a] = butter(order, Wn, 'low');
y = filtfilt(b, a, x);
end