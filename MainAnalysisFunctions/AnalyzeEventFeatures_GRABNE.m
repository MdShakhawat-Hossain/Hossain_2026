function [AnalysisResults] = AnalyzeEventFeatures_GRABNE(animalID, rootFolder, AnalysisResults, cfgIn)
% AnalyzeEventFeatures_GRABNE
% -------------------------------------------------------------------------
% Extract per-event features (peak, peak-to-peak, mean, median, std)
% for GFP, CBV, Pupil, Whisker, Force, EMG, and cortical power.
%
% SOURCES:
%   - EventData: Rest, Whisk, Movement, Stim (and OptoStim subset if present)
%   - SleepData: NREM and REM episodes (cells), BUT bout-baseline uses ProcData
%
% BASELINES (OPTIONS):
%   A) Event baseline (EventData field NormData if available, or subtract pre-window mean)
%   B) Bout baseline:
%        - For whisk/move/stim/rest: baseline from RestData/ProcData resting baseline preceding event onset
%        - For NREM/REM: baseline from Awake-before-NREM within same file (using SleepData BinTimes),
%          computed from ProcData with resting-window fail-safes. REM uses nearest prior NREM bout baseline.
%
% HEMISPHERE COMBINING (OPTIONS):
%   - CBV: combine P_NE and P_ACh (mean) or keep separate
%   - GFP: combine P_NE and P_ACh (mean) or keep separate
%
% FEATURE WINDOWS:
%   - NOW SUPPORTS per-eventType/per-signal/per-side:
%       cfg.featWin.<eventType>.<signal>.<side> = [t0 t1]
%
% SLEEP WINDOWS:
%   - NOW SUPPORTS per sleepType/per-signal/per-side:
%       cfg.sleepWin.<NREM|REM>.<signal>.<side>.lenSec
%       cfg.sleepWin.<NREM|REM>.<signal>.<side>.endOffsetSec
%
% STIM (NEW):
%   - CONTRA-ONLY stim inside this function using solenoidName:
%       For P_NE signals: contra = LPadSol
%       For P_ACh signals: contra = RPadSol
%   - No ipsi stim is produced.
%
% USAGE:
%   AnalysisResults = AnalyzeEventFeatures_GRABNE(sid, rootFolder, AnalysisResults);
% -------------------------------------------------------------------------

%% ===================== USER CONFIG =====================
cfg = struct();

% --------- Which event types to analyze from EventData ---------
cfg.doRest     = true;
cfg.doWhisk    = true;
cfg.doMovement = true;
cfg.doStim     = true;

cfg.doOptoStimSubset = true;   % subset of Stim based on solenoidName == 'OptoStim' (if available)

% ---- Stim options ----
cfg.stimContraOnly = true;
cfg.includeAuditoryStim = false; % set true if you want AudSol separately

% --------- Which sleep types to analyze from SleepData ---------
cfg.doNREM = true;
cfg.doREM  = true;

% --------- Hemisphere combining ---------
cfg.combineCBV = true;
cfg.combineGFP = false;

% --------- Sampling rates ---------
cfg.Fs = 30;           % time-series sampling rate
cfg.binSec = 5;        % SleepData BinTimes step is 5 s

% --------- Event windows (EventData is -15 to +15 s in your case) ---------
cfg.eventWinSec = 30;      % total window length in seconds (e.g., 30 for -15..+15)
cfg.eventPreSec = 15;      % pre duration (e.g., 15 s)

% --------- Baseline mode toggles ---------
cfg.computeEventBaseline = true;   % compute EventBL features (event-triggered baseline)
cfg.computeBoutBaseline  = true;   % compute BoutBL features

% --------- FEATURE windows per event/signal/side (sec relative to onset) ---------
cfg.featWinDefault = [-cfg.eventPreSec, cfg.eventWinSec - cfg.eventPreSec];
cfg.featWin = struct();

% ===================== FEATURE WINDOWS (EVENTS) =====================
% NOTE: Pupil/Whisk/Force/EMG/Power are handled as signalName='OTHER', sideName='OTHER'
% so set cfg.featWin.<eventType>.OTHER.OTHER = [t0 t1] for pupil durations.

% STIM
cfg.featWin.stim.CBV.P_NE     = [0 3];
cfg.featWin.stim.CBV.P_ACh    = [0 3];
cfg.featWin.stim.GFP.P_NE     = [2 5];
cfg.featWin.stim.GFP.P_ACh    = [2 5];
cfg.featWin.stim.OTHER.OTHER  = [0 5];

% WHISK
cfg.featWin.whisk.CBV.P_NE    = [0 3];
cfg.featWin.whisk.CBV.P_ACh   = [0 3];
cfg.featWin.whisk.GFP.P_NE    = [0 5];
cfg.featWin.whisk.GFP.P_ACh   = [0 5];
cfg.featWin.whisk.OTHER.OTHER = [0 5];

% MOVEMENT
cfg.featWin.movement.CBV.P_NE    = [0 2];
cfg.featWin.movement.CBV.P_ACh   = [0 2];
cfg.featWin.movement.GFP.P_NE    = [2 5];
cfg.featWin.movement.GFP.P_ACh   = [2 5];
cfg.featWin.movement.OTHER.OTHER = [2 5];

% REST
cfg.featWin.rest.CBV.P_NE     = [-7 -3];
cfg.featWin.rest.CBV.P_ACh    = [-7 -3];
cfg.featWin.rest.GFP.P_NE     = [-7 -3];
cfg.featWin.rest.GFP.P_ACh    = [-7 -3];
cfg.featWin.rest.OTHER.OTHER  = [-7 -3];

% ===================== FEATURE WINDOWS (SLEEP) =====================
% NOTE: Pupil/EMG use getSleepWinSpec(cfg, sleepType, 'OTHER', 'OTHER')

cfg.sleepWinDefault.lenSec       = 15;
cfg.sleepWinDefault.endOffsetSec = 5;

cfg.sleepWin = struct();

% NREM
cfg.sleepWin.NREM.CBV.P_NE     = struct('lenSec',15,'endOffsetSec',5);
cfg.sleepWin.NREM.CBV.P_ACh    = struct('lenSec',15,'endOffsetSec',5);
cfg.sleepWin.NREM.GFP.P_NE     = struct('lenSec',15,'endOffsetSec',5);
cfg.sleepWin.NREM.GFP.P_ACh    = struct('lenSec',15,'endOffsetSec',5);
cfg.sleepWin.NREM.OTHER.OTHER  = struct('lenSec',15,'endOffsetSec',5);

% REM
cfg.sleepWin.REM.CBV.P_NE      = struct('lenSec',15,'endOffsetSec',5);
cfg.sleepWin.REM.CBV.P_ACh     = struct('lenSec',15,'endOffsetSec',5);
cfg.sleepWin.REM.GFP.P_NE      = struct('lenSec',15,'endOffsetSec',5);
% cfg.sleepWin.REM.GFP.P_ACh     = struct('lenSec',15,'endOffsetSec',5);
% For REM GFP ACh ONLY: take the first 15 s starting at REM onset 
cfg.sleepWin.REM.GFP.P_ACh     = struct('lenSec',15,'startOffsetSec',5);
cfg.sleepWin.REM.OTHER.OTHER   = struct('lenSec',15,'endOffsetSec',5);

% --------- OPTIONAL duration filtering (ON as requested) ---------
cfg.filterByDuration = true;
cfg.durationWin = struct();
cfg.durationWin.whisk    = [2.0, 5.0];
cfg.durationWin.movement = [2.0, 5.0];

% --------- Sleep bout baseline window (Awake before NREM onset) ---------
cfg.sleepBoutBaselineRel = [-30, -20];

% --------- Fail-safe search BEFORE onset for a resting window ---------
cfg.REST = struct();
cfg.REST.max_active_frac = 0.05;
cfg.REST.search_step_s   = 5;
cfg.REST.search_max_s    = 120;
cfg.REST.stim_field_hints = {'solenoid','solenoids','LPadSol','RPadSol','AudSol','OptoStim','opto'};

% --------- Last-resort baseline if everything fails ---------
cfg.lastResortRel = [-7, -2];

% --------- RestData bout baseline for non-sleep events ---------
cfg.useRestDataForBoutBL = true;

% --------- Save behavior ---------
cfg.saveToDisk = true;

% ===================== APPLY cfgIn OVERRIDES =====================
% Deep merge: fields in cfgIn override defaults above, without requiring you
% to re-specify the rest of cfg.
if exist('cfgIn','var') && ~isempty(cfgIn)
    cfg = mergeCfgStruct(cfg, cfgIn);
end
%% ===================== Locate & load =====================
dataLocation = fullfile(rootFolder, animalID, 'CombinedImaging');
if ~exist(dataLocation, 'dir')
    warning('AnalyzeEventFeatures_GRABNE: missing folder for %s: %s', animalID, dataLocation);
    return
end
cd(dataLocation);

E = []; R = []; S = [];
eventDataFile = dir('*_EventData.mat'); if ~isempty(eventDataFile), load(eventDataFile(1).name,'-mat'); E = EventData; end
restDataFile  = dir('*_RestData.mat');  if ~isempty(restDataFile),  load(restDataFile(1).name,'-mat');   R = RestData;  end
sleepDataFile = dir('*_SleepData.mat'); if ~isempty(sleepDataFile), load(sleepDataFile(1).name,'-mat');  S = SleepData; end
clear EventData RestData SleepData

% destination
if ~isfield(AnalysisResults, animalID)
    AnalysisResults.(animalID) = struct();
end
AnalysisResults.(animalID).EventFeatures = struct();
AnalysisResults.(animalID).EventFeatures.cfg = cfg;

%% ===================== Helper handles =====================
% Prefer NormData for EventBL if present
pickField = @(node) pickDataField(node, {'data','NormData'});

% Event epochs from EventData: returns [N x W] (events x samples)
get_epochs = @(node, eventType, subsetMask) getEventEpochs(node, eventType, subsetMask, pickField);

% Basic features (rows = events, cols = samples)
compute_feats = @(M) computeBasicFeats(M);

% Baseline subtract: per-event pre-window mean
event_baseline_subtract = @(X, Fs, preSec) subtractPreMean(X, Fs, preSec);

% Convert cell-of-vectors to padded matrix (events x samples)
cellsToMat = @(C) cellsToMatrix(C);

% ---- ProcData cache per file to avoid repeated loads ----
procCache = containers.Map('KeyType','char','ValueType','any');

%% ===================== EVENTDATA-BASED EVENTS =====================
if ~isempty(E)
    % REST
    if cfg.doRest && isfield(E,'CBV') && isfield(E.CBV,'P_NE') && isfield(E.CBV.P_NE,'rest')
        AnalysisResults.(animalID).EventFeatures.Rest = analyzeOneEventType(E, R, procCache, 'rest', [], cfg, ...
            get_epochs, compute_feats, event_baseline_subtract);
    end

    % WHISK
    if cfg.doWhisk && isfield(E,'CBV') && isfield(E.CBV,'P_NE') && isfield(E.CBV.P_NE,'whisk')
        AnalysisResults.(animalID).EventFeatures.Whisk = analyzeOneEventType(E, R, procCache, 'whisk', [], cfg, ...
            get_epochs, compute_feats, event_baseline_subtract);
    end

    % MOVEMENT
    if cfg.doMovement && isfield(E,'CBV') && isfield(E.CBV,'P_NE') && isfield(E.CBV.P_NE,'movement')
        AnalysisResults.(animalID).EventFeatures.Movement = analyzeOneEventType(E, R, procCache, 'movement', [], cfg, ...
            get_epochs, compute_feats, event_baseline_subtract);
    end

    % STIM (CONTRA ONLY) + optional OPTO subset
    if cfg.doStim && isfield(E,'CBV') && isfield(E.CBV,'P_NE') && isfield(E.CBV.P_NE,'stim')

        stimNode = E.CBV.P_NE.stim;

        % Build contra-only masks based on solenoidName (your plotting convention)
        stimMasks = buildContraStimMasks(stimNode, cfg);

        % main stim output = Contra only
        AnalysisResults.(animalID).EventFeatures.StimContra = analyzeOneEventType(E, R, procCache, 'stim', stimMasks, cfg, ...
            get_epochs, compute_feats, event_baseline_subtract);

        % Optional: Auditory separate
        if cfg.includeAuditoryStim && isfield(stimMasks,'audMask') && any(stimMasks.audMask)
            stimMasksAud = stimMasks;
            stimMasksAud.CBV_P_NE  = stimMasks.audMask;
            stimMasksAud.CBV_P_ACh = stimMasks.audMask;
            stimMasksAud.GFP_P_NE  = stimMasks.audMask;
            stimMasksAud.GFP_P_ACh = stimMasks.audMask;
            stimMasksAud.OTHER     = stimMasks.audMask;
            stimMasksAud.metaMask  = stimMasks.audMask;
            AnalysisResults.(animalID).EventFeatures.StimAuditory = analyzeOneEventType(E, R, procCache, 'stim', stimMasksAud, cfg, ...
                get_epochs, compute_feats, event_baseline_subtract);
        end

        % OptoStim subset by solenoidName (separate)
        if cfg.doOptoStimSubset
            if isfield(stimNode,'solenoidName') && ~isempty(stimNode.solenoidName)
                sol = stimNode.solenoidName;
                optoMask = strcmpi(sol, 'OptoStim');
                if any(optoMask)
                    AnalysisResults.(animalID).EventFeatures.OptoStim = analyzeOneEventType(E, R, procCache, 'stim', optoMask, cfg, ...
                        get_epochs, compute_feats, event_baseline_subtract);
                end
            end
        end
    end
end

%% ===================== SLEEPDATA-BASED NREM/REM (Bout Baseline from ProcData) =====================
if ~isempty(S) && isfield(S,'Manual')
    % -------- NREM --------
    if cfg.doNREM && isfield(S.Manual,'NREM')
        AnalysisResults.(animalID).EventFeatures.NREM = analyzeSleepEpisodesBoutBL( ...
            S.Manual.NREM, 'NREM', procCache, cfg);
    end

    % -------- REM --------
    if cfg.doREM && isfield(S.Manual,'REM')
        nremBoutMap = [];
        try
            if isfield(AnalysisResults.(animalID).EventFeatures,'NREM') && isfield(AnalysisResults.(animalID).EventFeatures.NREM,'BoutBL') ...
                    && isfield(AnalysisResults.(animalID).EventFeatures.NREM.BoutBL,'boutBaselineIndex')
                nremBoutMap = AnalysisResults.(animalID).EventFeatures.NREM.BoutBL.boutBaselineIndex;
            end
        catch
            nremBoutMap = [];
        end
        AnalysisResults.(animalID).EventFeatures.REM = analyzeSleepEpisodesBoutBL( ...
            S.Manual.REM, 'REM', procCache, cfg, nremBoutMap);
    end
end

%% ===================== Save =====================
if cfg.saveToDisk
    cd(rootFolder);
    save('AnalysisResults.mat','AnalysisResults','-v7.3');
end
end

%% ========================================================================
% ============================= SUBFUNCTIONS ===============================
% ========================================================================

function masks = buildContraStimMasks(stimNode, cfg)
% Build stim masks for CONTRA ONLY based on solenoidName.
% Convention from your plotting code:
%   - P_NE (NE-side) contra uses LPadSol
%   - P_ACh (ACh-side) contra uses RPadSol
% Also creates OTHER/meta masks for non-side-specific channels (union of L/R).

masks = struct();
masks.type = 'stimContra';

masks.CBV_P_NE  = [];
masks.CBV_P_ACh = [];
masks.GFP_P_NE  = [];
masks.GFP_P_ACh = [];
masks.OTHER     = [];
masks.metaMask  = [];

if ~isfield(stimNode,'solenoidName') || isempty(stimNode.solenoidName)
    % no solenoidName => cannot split; fall back to "all stim"
    masks.CBV_P_NE  = [];
    masks.CBV_P_ACh = [];
    masks.GFP_P_NE  = [];
    masks.GFP_P_ACh = [];
    masks.OTHER     = [];
    masks.metaMask  = [];
    return
end

sol = stimNode.solenoidName(:);

maskL   = strcmpi(sol,'LPadSol');
maskR   = strcmpi(sol,'RPadSol');
maskAud = strcmpi(sol,'AudSol');
maskOpt = strcmpi(sol,'OptoStim');

% Contra only (exclude opto from the contra pool by default)
maskL = maskL & ~maskOpt;
maskR = maskR & ~maskOpt;

% Side-specific contra
masks.CBV_P_NE  = maskL;  % NE contra = LPadSol
masks.GFP_P_NE  = maskL;

masks.CBV_P_ACh = maskR;  % ACh contra = RPadSol
masks.GFP_P_ACh = maskR;

% For channels without side meaning (Pupil/whisk/force/EMG/power):
% use union of lateral pads as "contra stim pool"
masks.OTHER    = (maskL | maskR);

% For event meta (if needed): use union too
masks.metaMask = masks.OTHER;

% Keep auditory mask if you want it later
masks.audMask  = maskAud & ~maskOpt;

% If user somehow wants "contra only" but none exist, masks will just be empty.
end

function out = analyzeOneEventType(E, R, procCache, eventType, subsetMask, cfg, get_epochs, compute_feats, event_baseline_subtract)
% Analyze EventData for one event type. Produces:
%   out.EventBL  (baseline-corrected per-event to its own pre-window)
%   out.BoutBL   (baseline-corrected to prior resting baseline from RestData/ProcData if possible)
%   out.Raw      (raw epochs used)

out = struct();
Fs = cfg.Fs;

% ---------- Pull raw epochs ----------
raw = struct();
meta = struct(); % per-signal eventTimes/fileIDs for BoutBL (needed for stimContra)

% helper for subset selection (allows numeric mask or struct masks)
subFor = @(tag) pickSubset(subsetMask, tag);

% CBV
raw.CBV.P_NE  = safeGetEpochs(E,'CBV','P_NE',eventType, subFor('CBV_P_NE'),  get_epochs);
raw.CBV.P_ACh = safeGetEpochs(E,'CBV','P_ACh',eventType,subFor('CBV_P_ACh'), get_epochs);

% GFP
raw.GFP.P_NE  = safeGetEpochs(E,'GFP','P_NE',eventType, subFor('GFP_P_NE'),  get_epochs);
raw.GFP.P_ACh = safeGetEpochs(E,'GFP','P_ACh',eventType,subFor('GFP_P_ACh'), get_epochs);

% Pupil (uses OTHER mask if stimContra; otherwise uses subsetMask directly)
raw.Pupil = [];
if isfield(E,'Pupil')
    if isfield(E.Pupil,'zDiameter')
        raw.Pupil = safeGetEpochs2(E.Pupil,'zDiameter',eventType, subFor('OTHER'), get_epochs);
    elseif isfield(E.Pupil,'Diameter')
        raw.Pupil = safeGetEpochs2(E.Pupil,'Diameter', eventType, subFor('OTHER'), get_epochs);
    end
end

% Whisk/Force (OTHER mask)
raw.whiskerAngle = safeGetEpochsSimple(E,'whiskerAngle',eventType, subFor('OTHER'), get_epochs);
raw.forceSensor  = safeGetEpochsSimple(E,'forceSensor', eventType, subFor('OTHER'), get_epochs);

% EMG (OTHER mask)
raw.EMG = safeGetEMGEpochs(E, eventType, subFor('OTHER'));

% Cortical power (EventData) (OTHER mask)
raw.cortical_LH = safeGetPowerEpochs(E, eventType, subFor('OTHER'), get_epochs);

out.Raw = raw;

% ---------- Pull meta (for optional duration filtering and BoutBL) ----------
% For stimContra, meta is signal-specific. For other event types, metaMask is same for all.
if isstruct(subsetMask) && isfield(subsetMask,'type') && strcmpi(subsetMask.type,'stimContra')
    % meta for each signal separately (needed because event sets differ)
    meta.CBV_P_NE  = getEventMetaFromNode(E,'CBV','P_NE',eventType, subsetMask.CBV_P_NE);
    meta.CBV_P_ACh = getEventMetaFromNode(E,'CBV','P_NE',eventType, subsetMask.CBV_P_ACh); % meta pulled from CBV.P_NE.stim still ok
    meta.GFP_P_NE  = getEventMetaFromNode(E,'CBV','P_NE',eventType, subsetMask.GFP_P_NE);
    meta.GFP_P_ACh = getEventMetaFromNode(E,'CBV','P_NE',eventType, subsetMask.GFP_P_ACh);
    meta.OTHER     = getEventMetaFromNode(E,'CBV','P_NE',eventType, subsetMask.OTHER);

    % duration filtering does not apply to stim
else
    [evTimes, evDur, evFileIDs] = getEventMeta(E, eventType, subsetMask);
    meta.ALL = struct('eventTimes',evTimes,'eventDur',evDur,'fileIDs',{evFileIDs});
end

% ---------- OPTIONAL duration filtering (whisk/movement) ----------
if cfg.filterByDuration && (strcmpi(eventType,'whisk') || strcmpi(eventType,'movement'))
    % only valid for non-stim/non-rest
    if isfield(meta,'ALL')
        evTimes   = meta.ALL.eventTimes;
        evDur     = meta.ALL.eventDur;
        evFileIDs = meta.ALL.fileIDs;

        if ~isempty(evDur)
            keepMask = true(size(evDur));
            if strcmpi(eventType,'whisk') && isfield(cfg,'durationWin') && isfield(cfg.durationWin,'whisk')
                w = cfg.durationWin.whisk;
                keepMask = evDur >= w(1) & evDur <= w(2);
            elseif strcmpi(eventType,'movement') && isfield(cfg,'durationWin') && isfield(cfg.durationWin,'movement')
                w = cfg.durationWin.movement;
                keepMask = evDur >= w(1) & evDur <= w(2);
            end

            raw = applyEventMaskToRaw(raw, keepMask);

            if ~isempty(evTimes) && numel(evTimes)==numel(keepMask), evTimes = evTimes(keepMask); end
            if ~isempty(evDur)   && numel(evDur)==numel(keepMask),   evDur   = evDur(keepMask);   end
            if ~isempty(evFileIDs) && numel(evFileIDs)==numel(keepMask), evFileIDs = evFileIDs(keepMask); end

            out.Raw = raw;
            meta.ALL.eventTimes = evTimes;
            meta.ALL.eventDur   = evDur;
            meta.ALL.fileIDs    = evFileIDs;
        end
    end
end

% ---------- EVENT BASELINE (EventBL) ----------
if cfg.computeEventBaseline
    evBL = struct();
    preSec = cfg.eventPreSec;

    evBL = addFeatsForSignals_Windowed_EventBL(evBL, raw, cfg, compute_feats, ...
        @(X) event_baseline_subtract(X, Fs, preSec), eventType, Fs);

    out.EventBL = evBL;
end

% ---------- BOUT BASELINE (BoutBL) ----------
if cfg.computeBoutBaseline
    boutBL = struct();

    if cfg.useRestDataForBoutBL && ~isempty(R)
        % Compute per-signal baseline vectors (critical for stimContra)
        [bMeans, bMeta] = computeBoutBaselinesPerSignal(R, procCache, meta, cfg);

        boutBL = addFeatsForSignals_Windowed_BoutBL(boutBL, raw, cfg, compute_feats, bMeans, eventType, Fs);
        boutBL.baselineMeta = bMeta;
    else
        % fallback to EventBL-style baseline
        preSec = cfg.eventPreSec;
        boutBL = addFeatsForSignals_Windowed_EventBL(boutBL, raw, cfg, compute_feats, ...
            @(X) event_baseline_subtract(X, Fs, preSec), eventType, Fs);
        boutBL.baselineMeta = struct('mode','eventPreFallback','note','RestData unavailable; used event pre window');
    end

    out.BoutBL = boutBL;
end
end

function sub = pickSubset(subsetMask, tag)
% tag examples: 'CBV_P_NE','CBV_P_ACh','GFP_P_NE','GFP_P_ACh','OTHER'
% If subsetMask is numeric/logical, return it.
% If subsetMask is struct and has requested tag, return that; else [].

sub = subsetMask;
if isempty(subsetMask), sub = []; return; end

if isstruct(subsetMask)
    if isfield(subsetMask, tag)
        sub = subsetMask.(tag);
    else
        % If it's stimContra and asked for OTHER etc but missing, default empty (means "no subsetting")
        sub = [];
    end
else
    % numeric/logical mask
    sub = subsetMask;
end
end

function [bMeans, bMeta] = computeBoutBaselinesPerSignal(R, procCache, meta, cfg)
% Return baseline mean vectors aligned to each signal's event list.
% bMeans fields correspond to raw matrices:
%   bMeans.CBV.P_NE  = [nEvents x 1], etc.
%
% For non-stimContra events, uses meta.ALL (shared) and returns same-length vectors.

bMeans = struct();
bMeta  = struct();

% helper to run baseline extraction on a given event list
runOne = @(fileIDs, eventTimes) boutBaselineFromRestData(R, procCache, fileIDs, eventTimes, cfg);

% If stimContra: meta has per-signal lists
if isfield(meta,'CBV_P_NE')
    % CBV.P_NE
    [bmNE, mNE] = runOne(meta.CBV_P_NE.fileIDs, meta.CBV_P_NE.eventTimes);
    bMeans.CBV.P_NE = packBMeans(bmNE,'CBV_P_NE');
    bMeans.GFP.P_NE = packBMeans(bmNE,'GFP_P_NE'); % uses same baseline window means (fields exist)
    bMeta.CBV_P_NE  = mNE;

    % CBV.P_ACh
    [bmACh, mACh] = runOne(meta.CBV_P_ACh.fileIDs, meta.CBV_P_ACh.eventTimes);
    bMeans.CBV.P_ACh = packBMeans(bmACh,'CBV_P_ACh');
    bMeans.GFP.P_ACh = packBMeans(bmACh,'GFP_P_ACh');
    bMeta.CBV_P_ACh  = mACh;

    % OTHER (pupil/whisk/force/emg/power)
    [bmO, mO] = runOne(meta.OTHER.fileIDs, meta.OTHER.eventTimes);
    bMeans.Pupil = bmO.Pupil;
    bMeans.EMG   = bmO.EMG;
    bMeta.OTHER  = mO;

else
    % shared event list
    if ~isfield(meta,'ALL')
        return
    end
    fileIDs = meta.ALL.fileIDs;
    evTimes = meta.ALL.eventTimes;
    [bm, m] = runOne(fileIDs, evTimes);

    bMeans.CBV.P_NE  = bm.CBV_P_NE;
    bMeans.CBV.P_ACh = bm.CBV_P_ACh;
    bMeans.GFP.P_NE  = bm.GFP_P_NE;
    bMeans.GFP.P_ACh = bm.GFP_P_ACh;
    bMeans.Pupil     = bm.Pupil;
    bMeans.EMG       = bm.EMG;

    bMeta.ALL = m;
end
end

function vec = packBMeans(bm, which)
% bm is struct from boutBaselineFromRestData with fields:
%   CBV_P_NE, CBV_P_ACh, GFP_P_NE, GFP_P_ACh, Pupil, EMG
switch upper(which)
    case 'CBV_P_NE'
        vec = bm.CBV_P_NE;
    case 'CBV_P_ACH'
        vec = bm.CBV_P_ACh;
    case 'GFP_P_NE'
        vec = bm.GFP_P_NE;
    case 'GFP_P_ACH'
        vec = bm.GFP_P_ACh;
    otherwise
        vec = nan(size(bm.CBV_P_NE));
end
end

function feats = addFeatsForSignals_Windowed_EventBL(feats, raw, cfg, compute_feats, baselineFcn, eventType, Fs)
% EventBL: baseline on full epoch, then compute feats on signal-specific windows.

% CBV
if isfield(raw,'CBV')
    if isfield(raw.CBV,'P_NE') && ~isempty(raw.CBV.P_NE)
        Xb = baselineFcn(raw.CBV.P_NE);
        cols = getEventFeatCols_Specific(cfg, eventType, 'CBV', 'P_NE', size(Xb,2), Fs);
        feats.CBV.P_NE = compute_feats(windowEpochs(Xb, cols));
    end
    if isfield(raw.CBV,'P_ACh') && ~isempty(raw.CBV.P_ACh)
        Xb = baselineFcn(raw.CBV.P_ACh);
        cols = getEventFeatCols_Specific(cfg, eventType, 'CBV', 'P_ACh', size(Xb,2), Fs);
        feats.CBV.P_ACh = compute_feats(windowEpochs(Xb, cols));
    end
end

% GFP
if isfield(raw,'GFP')
    if isfield(raw.GFP,'P_NE') && ~isempty(raw.GFP.P_NE)
        Xb = baselineFcn(raw.GFP.P_NE);
        cols = getEventFeatCols_Specific(cfg, eventType, 'GFP', 'P_NE', size(Xb,2), Fs);
        feats.GFP.P_NE = compute_feats(windowEpochs(Xb, cols));
    end
    if isfield(raw.GFP,'P_ACh') && ~isempty(raw.GFP.P_ACh)
        Xb = baselineFcn(raw.GFP.P_ACh);
        cols = getEventFeatCols_Specific(cfg, eventType, 'GFP', 'P_ACh', size(Xb,2), Fs);
        feats.GFP.P_ACh = compute_feats(windowEpochs(Xb, cols));
    end
end

% Pupil / Whisk / Force / EMG / Power: use default window unless you add cfg.featWin for OTHER
if isfield(raw,'Pupil') && ~isempty(raw.Pupil)
    Xb = baselineFcn(raw.Pupil);
    cols = getEventFeatCols_Specific(cfg, eventType, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.Pupil = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'whiskerAngle') && ~isempty(raw.whiskerAngle)
    Xb = baselineFcn(raw.whiskerAngle);
    cols = getEventFeatCols_Specific(cfg, eventType, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.whiskerAngle = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'forceSensor') && ~isempty(raw.forceSensor)
    Xb = baselineFcn(raw.forceSensor);
    cols = getEventFeatCols_Specific(cfg, eventType, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.forceSensor = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'EMG') && ~isempty(raw.EMG)
    Xb = baselineFcn(raw.EMG);
    cols = getEventFeatCols_Specific(cfg, eventType, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.EMG = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'cortical_LH') && ~isempty(raw.cortical_LH)
    feats.cortical_LH = struct();
    flds = fieldnames(raw.cortical_LH);
    for k = 1:numel(flds)
        nm = flds{k};
        X = raw.cortical_LH.(nm);
        if ~isempty(X)
            Xb = baselineFcn(X);
            cols = getEventFeatCols_Specific(cfg, eventType, 'OTHER', 'OTHER', size(Xb,2), Fs);
            feats.cortical_LH.(nm) = compute_feats(windowEpochs(Xb, cols));
        end
    end
end

feats = addCombinedIfRequested(feats, cfg);
end

function feats = addFeatsForSignals_Windowed_BoutBL(feats, raw, cfg, compute_feats, bMeans, eventType, Fs)
% BoutBL: subtract per-event baseline mean vectors (aligned to each matrix), then compute feats.

% CBV
if isfield(raw,'CBV')
    if isfield(raw.CBV,'P_NE') && ~isempty(raw.CBV.P_NE)
        Xb = subtractPerEventBaseline(raw.CBV.P_NE, bMeans.CBV.P_NE, []);
        cols = getEventFeatCols_Specific(cfg, eventType, 'CBV', 'P_NE', size(Xb,2), Fs);
        feats.CBV.P_NE = compute_feats(windowEpochs(Xb, cols));
    end
    if isfield(raw.CBV,'P_ACh') && ~isempty(raw.CBV.P_ACh)
        Xb = subtractPerEventBaseline(raw.CBV.P_ACh, bMeans.CBV.P_ACh, []);
        cols = getEventFeatCols_Specific(cfg, eventType, 'CBV', 'P_ACh', size(Xb,2), Fs);
        feats.CBV.P_ACh = compute_feats(windowEpochs(Xb, cols));
    end
end

% GFP
if isfield(raw,'GFP')
    if isfield(raw.GFP,'P_NE') && ~isempty(raw.GFP.P_NE)
        Xb = subtractPerEventBaseline(raw.GFP.P_NE, bMeans.GFP.P_NE, []);
        cols = getEventFeatCols_Specific(cfg, eventType, 'GFP', 'P_NE', size(Xb,2), Fs);
        feats.GFP.P_NE = compute_feats(windowEpochs(Xb, cols));
    end
    if isfield(raw.GFP,'P_ACh') && ~isempty(raw.GFP.P_ACh)
        Xb = subtractPerEventBaseline(raw.GFP.P_ACh, bMeans.GFP.P_ACh, []);
        cols = getEventFeatCols_Specific(cfg, eventType, 'GFP', 'P_ACh', size(Xb,2), Fs);
        feats.GFP.P_ACh = compute_feats(windowEpochs(Xb, cols));
    end
end

% Pupil/Whisk/Force/EMG: use bMeans.Pupil/EMG if present; otherwise fall back to event-pre (rare)
if isfield(raw,'Pupil') && ~isempty(raw.Pupil)
    if isfield(bMeans,'Pupil') && ~isempty(bMeans.Pupil)
        Xb = subtractPerEventBaseline(raw.Pupil, bMeans.Pupil, []);
    else
        Xb = raw.Pupil;
    end
    cols = getEventFeatCols_Specific(cfg, eventType, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.Pupil = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'whiskerAngle') && ~isempty(raw.whiskerAngle)
    Xb = raw.whiskerAngle; % no per-event baseline vector for whiskerAngle in ProcData by default
    cols = getEventFeatCols_Specific(cfg, eventType, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.whiskerAngle = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'forceSensor') && ~isempty(raw.forceSensor)
    Xb = raw.forceSensor; % same
    cols = getEventFeatCols_Specific(cfg, eventType, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.forceSensor = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'EMG') && ~isempty(raw.EMG)
    if isfield(bMeans,'EMG') && ~isempty(bMeans.EMG)
        Xb = subtractPerEventBaseline(raw.EMG, bMeans.EMG, []);
    else
        Xb = raw.EMG;
    end
    cols = getEventFeatCols_Specific(cfg, eventType, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.EMG = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'cortical_LH') && ~isempty(raw.cortical_LH)
    feats.cortical_LH = struct();
    flds = fieldnames(raw.cortical_LH);
    for k = 1:numel(flds)
        nm = flds{k};
        X = raw.cortical_LH.(nm);
        if ~isempty(X)
            Xb = X; % baseline per-event for spec bands not implemented here
            cols = getEventFeatCols_Specific(cfg, eventType, 'OTHER', 'OTHER', size(Xb,2), Fs);
            feats.cortical_LH.(nm) = compute_feats(windowEpochs(Xb, cols));
        end
    end
end

feats = addCombinedIfRequested(feats, cfg);
end

function cols = getEventFeatCols_Specific(cfg, eventType, signalName, sideName, W, Fs)
% Determine [t0 t1] for this event/signal/side, then convert to cols.

tWin = cfg.featWinDefault;

try
    if isfield(cfg,'featWin') && isfield(cfg.featWin, eventType) ...
            && isfield(cfg.featWin.(eventType), signalName) ...
            && isfield(cfg.featWin.(eventType).(signalName), sideName)
        tWin = cfg.featWin.(eventType).(signalName).(sideName);
    end
catch
end

onsetIdx = round(cfg.eventPreSec*Fs) + 1;
i0 = onsetIdx + round(tWin(1)*Fs);
i1 = onsetIdx + round(tWin(2)*Fs);

i0 = max(1, i0);
i1 = min(W, i1);

if i1 < i0
    cols = 1:W;
else
    cols = i0:i1;
end
end

function M = windowEpochs(M, cols)
if isempty(M) || isempty(cols), return; end
cols = cols(cols>=1 & cols<=size(M,2));
if isempty(cols), return; end
M = M(:, cols);
end

%% ===================== SLEEP ANALYSIS (with len + endOffset per side) =====================

function out = analyzeSleepEpisodesBoutBL(SleepNode, sleepType, procCache, cfg, nremBoutIndex)
if nargin < 5
    nremBoutIndex = [];
end

out = struct();
out.Raw = struct();
out.BoutBL = struct();

Fs = cfg.Fs;

if ~isfield(SleepNode,'FileIDs') || ~isfield(SleepNode,'BinTimes') || ~isfield(SleepNode,'data')
    out.note = 'SleepNode missing FileIDs/BinTimes/data';
    return
end

FileIDs = SleepNode.FileIDs;
D = SleepNode.data;

nEp = numel(FileIDs);

% ---------- Pull raw sleep episode signals (cells) ----------
raw = struct();
raw.CBV.P_NE  = safeCellField(D,'CBV','P_NE');
raw.CBV.P_ACh = safeCellField(D,'CBV','P_ACh');
raw.GFP.P_NE  = safeCellField(D,'GFP','P_NE');
raw.GFP.P_ACh = safeCellField(D,'GFP','P_ACh');

raw.Pupil = safeCellField(D,'Pupil','zDiameter');
raw.EMG   = safeCellEMG(D);
out.Raw = raw;

% ---------- Compute bout baselines per episode ----------
baselineMeta = repmat(struct('mode','','b0_sec',NaN,'b1_sec',NaN,'usedFallback',false,'note',''), nEp, 1);

b = struct();
b.CBV.P_NE  = nan(nEp,1);
b.CBV.P_ACh = nan(nEp,1);
b.GFP.P_NE  = nan(nEp,1);
b.GFP.P_ACh = nan(nEp,1);
b.Pupil     = nan(nEp,1);
b.EMG       = nan(nEp,1);

if strcmpi(sleepType,'NREM')
    boutBaselineIndex = struct();
    boutBaselineIndex.fileID = cell(nEp,1);
    boutBaselineIndex.on_sec = nan(nEp,1);
else
    boutBaselineIndex = [];
end

for i = 1:nEp
    fileID = FileIDs{i};
    tvec = SleepNode.BinTimes{i};
    if isempty(tvec) || ~isnumeric(tvec)
        baselineMeta(i).mode = 'invalidBinTimes';
        baselineMeta(i).note = 'Empty/invalid BinTimes';
        continue
    end

    onset_sec = min(tvec(:));

    ProcData = loadProcDataForFile(procCache, fileID, cfg);
    if isempty(ProcData)
        baselineMeta(i).mode = 'missingProcData';
        baselineMeta(i).note = 'ProcData not found';
        continue
    end

    if strcmpi(sleepType,'REM') && ~isempty(nremBoutIndex)
        [useB, useMeta] = lookupNearestPriorNREMbaseline(nremBoutIndex, fileID, onset_sec);
        if ~isempty(useB)
            b.CBV.P_NE(i)  = useB.CBV_P_NE;
            b.CBV.P_ACh(i) = useB.CBV_P_ACh;
            b.GFP.P_NE(i)  = useB.GFP_P_NE;
            b.GFP.P_ACh(i) = useB.GFP_P_ACh;
            b.Pupil(i)     = useB.Pupil;
            b.EMG(i)       = useB.EMG;
            baselineMeta(i) = useMeta;
            baselineMeta(i).mode = 'fromNearestNREM';
            continue
        end
    end

    [b0_sec, b1_sec, usedFallback, note] = preOnsetRestingBaselineWindow(ProcData, onset_sec, cfg.sleepBoutBaselineRel, cfg);
    baselineMeta(i).mode = 'computed';
    baselineMeta(i).b0_sec = b0_sec;
    baselineMeta(i).b1_sec = b1_sec;
    baselineMeta(i).usedFallback = usedFallback;
    baselineMeta(i).note = note;

    Nmax = numel(ProcData.data.CBV.P_NE);
    [b0, b1] = sec2inds(b0_sec, b1_sec, Fs, Nmax);

    b.CBV.P_NE(i)  = mean(ProcData.data.CBV.P_NE(b0:b1),  'omitnan');
    b.CBV.P_ACh(i) = mean(ProcData.data.CBV.P_ACh(b0:b1), 'omitnan');
    b.GFP.P_NE(i)  = mean(ProcData.data.GFP.P_NE(b0:b1),  'omitnan');
    b.GFP.P_ACh(i) = mean(ProcData.data.GFP.P_ACh(b0:b1), 'omitnan');

    if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
        b.Pupil(i) = mean(ProcData.data.Pupil.zDiameter(b0:b1), 'omitnan');
    else
        b.Pupil(i) = NaN;
    end

    if isfield(ProcData.data,'EMG') && isfield(ProcData.data.EMG,'emg')
        b.EMG(i) = mean(ProcData.data.EMG.emg(b0:b1), 'omitnan');
    else
        b.EMG(i) = NaN;
    end

    if strcmpi(sleepType,'NREM')
        boutBaselineIndex.fileID{i} = fileID;
        boutBaselineIndex.on_sec(i) = onset_sec;
    end
end

if strcmpi(sleepType,'NREM')
    boutBaselineIndex.CBV_P_NE  = b.CBV.P_NE;
    boutBaselineIndex.CBV_P_ACh = b.CBV.P_ACh;
    boutBaselineIndex.GFP_P_NE  = b.GFP.P_NE;
    boutBaselineIndex.GFP_P_ACh = b.GFP.P_ACh;
    boutBaselineIndex.Pupil     = b.Pupil;
    boutBaselineIndex.EMG       = b.EMG;
    boutBaselineIndex.baselineMeta = baselineMeta;
    out.BoutBL.boutBaselineIndex = boutBaselineIndex;
end

% ---------- Apply baselines to SleepData cells, then compute feats on selected windows ----------
winSpecFcn = @(signalName, sideName) getSleepWinSpec(cfg, sleepType, signalName, sideName);

rawTrim = trimCellsSleepWindow(raw, Fs, winSpecFcn);

if cfg.computeBoutBaseline
    bout = struct();

    boutCells = struct();
    boutCells.CBV.P_NE  = subtractBaselineFromCells(raw.CBV.P_NE,  b.CBV.P_NE);
    boutCells.CBV.P_ACh = subtractBaselineFromCells(raw.CBV.P_ACh, b.CBV.P_ACh);
    boutCells.GFP.P_NE  = subtractBaselineFromCells(raw.GFP.P_NE,  b.GFP.P_NE);
    boutCells.GFP.P_ACh = subtractBaselineFromCells(raw.GFP.P_ACh, b.GFP.P_ACh);

    if ~isempty(raw.Pupil)
        boutCells.Pupil = subtractBaselineFromCells(raw.Pupil, b.Pupil);
    else
        boutCells.Pupil = [];
    end
    if ~isempty(raw.EMG)
        boutCells.EMG = subtractBaselineFromCells(raw.EMG, b.EMG);
    else
        boutCells.EMG = [];
    end

    boutTrim = trimCellsSleepWindow(boutCells, Fs, winSpecFcn);

    bout.CBV.P_NE  = computeBasicFeats(cellsToMatrix(boutTrim.CBV.P_NE));
    bout.CBV.P_ACh = computeBasicFeats(cellsToMatrix(boutTrim.CBV.P_ACh));
    bout.GFP.P_NE  = computeBasicFeats(cellsToMatrix(boutTrim.GFP.P_NE));
    bout.GFP.P_ACh = computeBasicFeats(cellsToMatrix(boutTrim.GFP.P_ACh));

    if ~isempty(boutTrim.Pupil), bout.Pupil = computeBasicFeats(cellsToMatrix(boutTrim.Pupil)); end
    if ~isempty(boutTrim.EMG),   bout.EMG   = computeBasicFeats(cellsToMatrix(boutTrim.EMG));   end

    bout = addCombinedIfRequested(bout, cfg);
    bout.baselineMeta = baselineMeta;

    out.BoutBL = mergeStructs(out.BoutBL, bout);
end

rawFeats = struct();
rawFeats.CBV.P_NE  = computeBasicFeats(cellsToMatrix(rawTrim.CBV.P_NE));
rawFeats.CBV.P_ACh = computeBasicFeats(cellsToMatrix(rawTrim.CBV.P_ACh));
rawFeats.GFP.P_NE  = computeBasicFeats(cellsToMatrix(rawTrim.GFP.P_NE));
rawFeats.GFP.P_ACh = computeBasicFeats(cellsToMatrix(rawTrim.GFP.P_ACh));
if ~isempty(rawTrim.Pupil), rawFeats.Pupil = computeBasicFeats(cellsToMatrix(rawTrim.Pupil)); end
if ~isempty(rawTrim.EMG),   rawFeats.EMG   = computeBasicFeats(cellsToMatrix(rawTrim.EMG));   end
rawFeats = addCombinedIfRequested(rawFeats, cfg);

out.RawFeats = rawFeats;
end

function spec = getSleepWinSpec(cfg, sleepType, signalName, sideName)
spec = cfg.sleepWinDefault;
try
    if isfield(cfg,'sleepWin') && isfield(cfg.sleepWin, sleepType) ...
            && isfield(cfg.sleepWin.(sleepType), signalName) ...
            && isfield(cfg.sleepWin.(sleepType).(signalName), sideName)
        spec = cfg.sleepWin.(sleepType).(signalName).(sideName);
    end
catch
end
if ~isfield(spec,'lenSec'), spec.lenSec = cfg.sleepWinDefault.lenSec; end
if ~isfield(spec,'endOffsetSec'), spec.endOffsetSec = cfg.sleepWinDefault.endOffsetSec; end

% default startOffsetSec to empty (meaning "use endOffsetSec mode")
if ~isfield(spec,'startOffsetSec'), spec.startOffsetSec = []; end
end

function out = trimCellsSleepWindow(in, Fs, winSpecFcn)
out = in;

if isfield(in,'CBV')
    if isfield(in.CBV,'P_NE'),  out.CBV.P_NE  = trimCellVecs_EndOffset(in.CBV.P_NE,  Fs, winSpecFcn('CBV','P_NE')); end
    if isfield(in.CBV,'P_ACh'), out.CBV.P_ACh = trimCellVecs_EndOffset(in.CBV.P_ACh, Fs, winSpecFcn('CBV','P_ACh')); end
end
if isfield(in,'GFP')
    if isfield(in.GFP,'P_NE'),  out.GFP.P_NE  = trimCellVecs_EndOffset(in.GFP.P_NE,  Fs, winSpecFcn('GFP','P_NE')); end
    if isfield(in.GFP,'P_ACh'), out.GFP.P_ACh = trimCellVecs_EndOffset(in.GFP.P_ACh, Fs, winSpecFcn('GFP','P_ACh')); end
end

if isfield(in,'Pupil'), out.Pupil = trimCellVecs_EndOffset(in.Pupil, Fs, winSpecFcn('OTHER','OTHER')); end
if isfield(in,'EMG'),   out.EMG   = trimCellVecs_EndOffset(in.EMG,   Fs, winSpecFcn('OTHER','OTHER')); end
end

function C2 = trimCellVecs_EndOffset(C, Fs, spec)
% Backward-compatible name, but now supports:
%   - startOffsetSec (trim relative to onset)
%   - endOffsetSec   (trim relative to end; current behavior)
%
% Rule: if startOffsetSec is non-empty -> use onset-based window.
% Otherwise -> use end-based window.

C2 = C;
if isempty(C) || ~iscell(C), return; end

if ~isfield(spec,'lenSec'), spec.lenSec = 15; end
if ~isfield(spec,'endOffsetSec'), spec.endOffsetSec = 0; end
if ~isfield(spec,'startOffsetSec'), spec.startOffsetSec = []; end

lenN = max(1, round(spec.lenSec*Fs));
useStart = ~isempty(spec.startOffsetSec) && isfinite(spec.startOffsetSec);
if useStart
    startN = max(0, round(spec.startOffsetSec*Fs));
else
    offN = max(0, round(spec.endOffsetSec*Fs));
end

for i = 1:numel(C)
    x = C{i};
    if isempty(x) || ~isnumeric(x)
        continue
    end
    x = double(x(:));
    n = numel(x);

    if useStart
        startIdx = 1 + startN;
        endIdx   = startIdx + lenN - 1;
    else
        endIdx   = n - offN;
        startIdx = endIdx - lenN + 1;
    end

    % clamp
    startIdx = max(1, startIdx);
    endIdx   = min(n, endIdx);

    if endIdx < startIdx
        C2{i} = x;   % fallback: leave as-is if window invalid
    else
        C2{i} = x(startIdx:endIdx);
    end
end
end

%% ===================== ProcData loaders + baseline search =====================

function ProcData = loadProcDataForFile(procCache, fileID, cfg)
ProcData = [];
key = char(fileID);
if isKey(procCache, key)
    ProcData = procCache(key);
    return
end

pat = {['*_' key '_ProcData.mat'], ['*' key '*_ProcData.mat'], ['*' key '*ProcData.mat']};
fname = '';
for i = 1:numel(pat)
    d = dir(pat{i});
    if ~isempty(d)
        fname = d(1).name;
        break
    end
end
if isempty(fname)
    procCache(key) = [];
    return
end

try
    S = load(fname,'-mat');
    if isfield(S,'ProcData')
        ProcData = S.ProcData;
    else
        ProcData = S;
        if ~isfield(ProcData,'data')
            ProcData = [];
        end
    end
catch
    ProcData = [];
end
procCache(key) = ProcData;
end

function [b0_sec, b1_sec, usedFallback, note] = preOnsetRestingBaselineWindow(ProcData, onset_sec, relWin, cfg)
usedFallback = false;
note = '';

b0_sec = onset_sec + relWin(1);
b1_sec = onset_sec + relWin(2);

if ~isfinite(b0_sec) || ~isfinite(b1_sec) || b1_sec <= b0_sec || b0_sec < 0
    usedFallback = true;
    note = 'Primary baseline invalid (file start).';
else
    if is_resting_window(ProcData, b0_sec, b1_sec, cfg.REST, cfg.Fs)
        return
    else
        usedFallback = true;
        note = 'Primary baseline not resting; searching backward.';
    end
end

for step = 0:cfg.REST.search_step_s:cfg.REST.search_max_s
    s0 = (onset_sec + relWin(1)) - step;
    s1 = (onset_sec + relWin(2)) - step;
    if s0 < 0, continue; end
    if s1 <= s0, continue; end
    if is_resting_window(ProcData, s0, s1, cfg.REST, cfg.Fs)
        b0_sec = s0; b1_sec = s1;
        return
    end
end

lr0 = onset_sec + cfg.lastResortRel(1);
lr1 = onset_sec + cfg.lastResortRel(2);
if lr0 < 0, lr0 = 0; end
if lr1 <= lr0, lr1 = lr0 + 0.5; end

b0_sec = lr0; b1_sec = lr1;
usedFallback = true;
note = [note ' Used last-resort window.'];
end

function [bMeans, meta] = boutBaselineFromRestData(R, procCache, fileIDs, eventTimes, cfg)
% NOTE: Uses ProcData window search; RestData structure varies.
nEv = numel(eventTimes);
bMeans = struct();
bMeans.CBV_P_NE  = nan(nEv,1);
bMeans.CBV_P_ACh = nan(nEv,1);
bMeans.GFP_P_NE  = nan(nEv,1);
bMeans.GFP_P_ACh = nan(nEv,1);
bMeans.Pupil     = nan(nEv,1);
bMeans.EMG       = nan(nEv,1);

meta = repmat(struct('mode','','b0_sec',NaN,'b1_sec',NaN,'usedFallback',false,'note',''), nEv, 1);

relWin = [-10, -5];

for i = 1:nEv
    fid = fileIDs{i};
    t0 = eventTimes(i);

    ProcData = loadProcDataForFile(procCache, fid, cfg);
    if isempty(ProcData)
        meta(i).mode = 'missingProcData';
        meta(i).note = 'ProcData not found';
        continue
    end

    [b0_sec,b1_sec,usedFallback,note] = preOnsetRestingBaselineWindow(ProcData, t0, relWin, cfg);
    meta(i).mode = 'procRestingWindow';
    meta(i).b0_sec = b0_sec; meta(i).b1_sec = b1_sec;
    meta(i).usedFallback = usedFallback;
    meta(i).note = note;

    Nmax = numel(ProcData.data.CBV.P_NE);
    [b0,b1] = sec2inds(b0_sec,b1_sec,cfg.Fs,Nmax);

    bMeans.CBV_P_NE(i)  = mean(ProcData.data.CBV.P_NE(b0:b1),  'omitnan');
    bMeans.CBV_P_ACh(i) = mean(ProcData.data.CBV.P_ACh(b0:b1), 'omitnan');
    bMeans.GFP_P_NE(i)  = mean(ProcData.data.GFP.P_NE(b0:b1),  'omitnan');
    bMeans.GFP_P_ACh(i) = mean(ProcData.data.GFP.P_ACh(b0:b1), 'omitnan');

    if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
        bMeans.Pupil(i) = mean(ProcData.data.Pupil.zDiameter(b0:b1),'omitnan');
    else
        bMeans.Pupil(i) = NaN;
    end
    if isfield(ProcData.data,'EMG') && isfield(ProcData.data.EMG,'emg')
        bMeans.EMG(i) = mean(ProcData.data.EMG.emg(b0:b1),'omitnan');
    else
        bMeans.EMG(i) = NaN;
    end
end
end

%% ===================== Event meta helpers =====================

function meta = getEventMetaFromNode(E, main, sub, eventType, subsetMask)
% Pull eventTimes/fileIDs/duration from a chosen node (usually CBV.P_NE.stim)
meta = struct('eventTimes',[],'eventDur',[],'fileIDs',{{}});
try
    if ~isfield(E,main), return; end
    node = E.(main);
    if ~isfield(node,sub), return; end
    node2 = node.(sub);
    if ~isfield(node2,eventType), return; end
    nd = node2.(eventType);

    if isfield(nd,'eventTime'), meta.eventTimes = nd.eventTime(:); end
    if isfield(nd,'duration'),  meta.eventDur   = nd.duration(:);  end
    if isfield(nd,'fileIDs'),   meta.fileIDs    = nd.fileIDs(:);   end

    if ~isempty(subsetMask)
        subsetMask = logical(subsetMask(:));
        if ~isempty(meta.eventTimes) && numel(meta.eventTimes)==numel(subsetMask), meta.eventTimes = meta.eventTimes(subsetMask); end
        if ~isempty(meta.eventDur)   && numel(meta.eventDur)==numel(subsetMask),   meta.eventDur   = meta.eventDur(subsetMask);   end
        if ~isempty(meta.fileIDs)    && numel(meta.fileIDs)==numel(subsetMask),    meta.fileIDs    = meta.fileIDs(subsetMask);    end
    end
catch
end
end

function [eventTimes, eventDur, fileIDs] = getEventMeta(E, eventType, subsetMask)
eventTimes = []; eventDur = []; fileIDs = {};

cands = {};
try
    if isfield(E,'GFP') && isfield(E.GFP,'P_NE') && isfield(E.GFP.P_NE,eventType)
        cands{end+1} = E.GFP.P_NE.(eventType); %#ok<AGROW>
    end
    if isfield(E,'CBV') && isfield(E.CBV,'P_NE') && isfield(E.CBV.P_NE,eventType)
        cands{end+1} = E.CBV.P_NE.(eventType); %#ok<AGROW>
    end
catch
end
if isempty(cands), return; end

nd = cands{1};
if isfield(nd,'eventTime'), eventTimes = nd.eventTime; end
if isfield(nd,'duration'),  eventDur   = nd.duration;  end
if isfield(nd,'fileIDs'),   fileIDs    = nd.fileIDs;   end

if ~isempty(subsetMask)
    try
        subsetMask = logical(subsetMask(:));
        if ~isempty(eventTimes) && numel(eventTimes)==numel(subsetMask), eventTimes = eventTimes(subsetMask); end
        if ~isempty(eventDur)   && numel(eventDur)==numel(subsetMask),   eventDur   = eventDur(subsetMask);   end
        if ~isempty(fileIDs)    && numel(fileIDs)==numel(subsetMask),    fileIDs    = fileIDs(subsetMask);    end
    catch
    end
end
end

%% ===================== Generic helpers (mostly from your original) =====================

function feats = addCombinedIfRequested(feats, cfg)
if cfg.combineCBV
    if isfield(feats,'CBV') && isfield(feats.CBV,'P_NE') && isfield(feats.CBV,'P_ACh') ...
            && ~isempty(feats.CBV.P_NE) && ~isempty(feats.CBV.P_ACh)
        feats.CBV.Combined = combineFeatStructs(feats.CBV.P_NE, feats.CBV.P_ACh);
    end
end
if cfg.combineGFP
    if isfield(feats,'GFP') && isfield(feats.GFP,'P_NE') && isfield(feats.GFP,'P_ACh') ...
            && ~isempty(feats.GFP.P_NE) && ~isempty(feats.GFP.P_ACh)
        feats.GFP.Combined = combineFeatStructs(feats.GFP.P_NE, feats.GFP.P_ACh);
    end
end
end

function C = combineFeatStructs(A, B)
C = struct();
flds = fieldnames(A);
for k = 1:numel(flds)
    f = flds{k};
    if isfield(B,f)
        a = A.(f); b = B.(f);
        if isempty(a) || isempty(b)
            C.(f) = [];
        else
            n = min(numel(a), numel(b));
            C.(f) = mean([a(1:n), b(1:n)], 2, 'omitnan');
        end
    end
end
end

function raw = applyEventMaskToRaw(raw, keepMask)
if isempty(keepMask), return; end
keepMask = logical(keepMask(:));
maskMat = @(X) maskEpochMat(X, keepMask);

if isfield(raw,'CBV')
    if isfield(raw.CBV,'P_NE'),  raw.CBV.P_NE  = maskMat(raw.CBV.P_NE);  end
    if isfield(raw.CBV,'P_ACh'), raw.CBV.P_ACh = maskMat(raw.CBV.P_ACh); end
end
if isfield(raw,'GFP')
    if isfield(raw.GFP,'P_NE'),  raw.GFP.P_NE  = maskMat(raw.GFP.P_NE);  end
    if isfield(raw.GFP,'P_ACh'), raw.GFP.P_ACh = maskMat(raw.GFP.P_ACh); end
end
if isfield(raw,'Pupil'),        raw.Pupil        = maskMat(raw.Pupil);        end
if isfield(raw,'whiskerAngle'), raw.whiskerAngle = maskMat(raw.whiskerAngle); end
if isfield(raw,'forceSensor'),  raw.forceSensor  = maskMat(raw.forceSensor);  end
if isfield(raw,'EMG'),          raw.EMG          = maskMat(raw.EMG);          end

if isfield(raw,'cortical_LH') && ~isempty(raw.cortical_LH)
    flds = fieldnames(raw.cortical_LH);
    for k = 1:numel(flds)
        nm = flds{k};
        raw.cortical_LH.(nm) = maskMat(raw.cortical_LH.(nm));
    end
end
end

function X = maskEpochMat(X, keepMask)
if isempty(X), return; end
if size(X,1) == numel(keepMask)
    X = X(keepMask,:);
end
end

function Xb = subtractPreMean(X, Fs, preSec)
Xb = X;
if isempty(X), return; end
W = size(X,2);
preN = min(W, max(1, round(preSec*Fs)));
mu = mean(X(:,1:preN), 2, 'omitnan');
Xb = X - mu;
end

function Xout = subtractPerEventBaseline(Xin, baselineMeans, meta)
if nargin < 2
    Xout = Xin;
    return
end
if nargin < 3 %#ok<NASGU>
    meta = [];
end

Xout = Xin;

if isempty(Xin) || isempty(baselineMeans)
    return
end

bm = baselineMeans(:)';          % force row
Nbm = numel(bm);

if size(Xin,2) == Nbm
    Xout = Xin - bm;
    return
end

if size(Xin,1) == Nbm
    Xout = Xin - bm(:);
    return
end

Xt = Xin.';
if size(Xt,2) == Nbm
    Xout = (Xt - bm).';
    return
end
if size(Xt,1) == Nbm
    Xout = (Xt - bm(:)).';
    return
end
end

function Xb = subtractBaselineFromCells(C, bvec)
if isempty(C) || ~iscell(C)
    Xb = [];
    return
end
n = numel(C);
Xb = cell(size(C));
for i = 1:n
    x = C{i};
    if isempty(x) || ~isnumeric(x)
        Xb{i} = x;
        continue
    end
    bi = NaN;
    if i <= numel(bvec), bi = bvec(i); end
    Xb{i} = double(x) - bi;
end
end

function rawC = safeCellField(D, mainField, subField)
rawC = [];
if ~isfield(D,mainField), return; end
node = D.(mainField);
if ~isfield(node,subField), return; end
C = node.(subField);
if iscell(C), rawC = C; end
end

function rawC = safeCellEMG(D)
rawC = [];
if ~isfield(D,'EMG'), return; end
E = D.EMG;
if isfield(E,'emg') && iscell(E.emg), rawC = E.emg;
elseif isfield(E,'emgSignal') && iscell(E.emgSignal), rawC = E.emgSignal;
end
end

function [useB, useMeta] = lookupNearestPriorNREMbaseline(nremBoutIndex, fileID, remOn_sec)
useB = [];
useMeta = struct('mode','','b0_sec',NaN,'b1_sec',NaN,'usedFallback',false,'note','');
if isempty(nremBoutIndex), return; end
try
    fid = nremBoutIndex.fileID;
    t   = nremBoutIndex.on_sec;
    msk = strcmp(fid, fileID) & isfinite(t) & (t <= remOn_sec);
    if ~any(msk), return; end
    [~,ii] = max(t(msk));
    idxList = find(msk);
    idx = idxList(ii);

    useB = struct();
    useB.CBV_P_NE  = nremBoutIndex.CBV_P_NE(idx);
    useB.CBV_P_ACh = nremBoutIndex.CBV_P_ACh(idx);
    useB.GFP_P_NE  = nremBoutIndex.GFP_P_NE(idx);
    useB.GFP_P_ACh = nremBoutIndex.GFP_P_ACh(idx);
    useB.Pupil     = nremBoutIndex.Pupil(idx);
    useB.EMG       = nremBoutIndex.EMG(idx);

    if isfield(nremBoutIndex,'baselineMeta')
        useMeta = nremBoutIndex.baselineMeta(idx);
    end
catch
    useB = [];
end
end

function X = safeGetEpochs(E, main, sub, eventType, subsetMask, get_epochs)
X = [];
if ~isfield(E,main), return; end
node = E.(main);
if ~isfield(node,sub), return; end
X = get_epochs(node.(sub), eventType, subsetMask);
end

function X = safeGetEpochs2(mainNode, subField, eventType, subsetMask, get_epochs)
X = [];
if ~isfield(mainNode,subField), return; end
X = get_epochs(mainNode.(subField), eventType, subsetMask);
end

function X = safeGetEpochsSimple(E, fieldName, eventType, subsetMask, get_epochs)
X = [];
if ~isfield(E,fieldName), return; end
X = get_epochs(E.(fieldName), eventType, subsetMask);
end

function X = safeGetEMGEpochs(E, eventType, subsetMask)
X = [];
if ~isfield(E,'EMG') || ~isfield(E.EMG,eventType), return; end
emgNode = E.EMG.(eventType);

if isfield(emgNode,'emg')
    X = pickFromNode(emgNode,'emg');
elseif isfield(emgNode,'emgSignal')
    X = pickFromNode(emgNode,'emgSignal');
end

if ~isempty(subsetMask) && ~isempty(X)
    subsetMask = logical(subsetMask(:));
    if size(X,1) == numel(subsetMask)
        X = X(subsetMask,:);
    end
end
end

function out = safeGetPowerEpochs(E, eventType, subsetMask, get_epochs)
out = struct();
if ~isfield(E,'cortical_LH'), out = []; return; end
subf = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
cc = struct();
for i = 1:numel(subf)
    nm = subf{i};
    if isfield(E.cortical_LH,nm) && isfield(E.cortical_LH.(nm), eventType)
        X = get_epochs(E.cortical_LH.(nm), eventType, subsetMask);
        cc.(nm) = X;
    end
end
if ~isempty(fieldnames(cc)), out = cc; else, out = []; end
end

function M = getEventEpochs(node, eventType, subsetMask, pickField)
M = [];
if ~isfield(node, eventType), return; end
nd = node.(eventType);
df = pickField(nd);
if isempty(df) || ~isfield(nd, df), return; end
X = nd.(df);                  % [W x N]
if isempty(X), return; end

if ~isempty(subsetMask)
    subsetMask = logical(subsetMask(:));
    if size(X,2) == numel(subsetMask)
        X = X(:, subsetMask);
    end
end

M = X.';                      % [N x W]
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

function feats = computeBasicFeats(M)
feats = struct('peak',[],'p2p',[],'mean',[],'median',[],'std',[]);
if isempty(M), return; end
if size(M,1)==1 && size(M,2)>1
elseif size(M,2)==1 && size(M,1)>1
    M = M.';
end
mx  = max(M,[],2,'omitnan');
mn  = min(M,[],2,'omitnan');
feats.peak   = mx;
feats.p2p    = mx - mn;
feats.mean   = mean(M,2,'omitnan');
feats.median = median(M,2,'omitnan');
feats.std    = std(M,0,2,'omitnan');
end

function M = cellsToMatrix(C)
M = [];
if isempty(C) || ~iscell(C), return; end
C = C(:);
L = cellfun(@numel,C);
if all(L==0), return; end
W = max(L);
N = numel(C);
M = nan(N,W);
for i = 1:N
    x = double(C{i});
    if isempty(x), continue; end
    M(i,1:numel(x)) = x(:).';
end
end

function Y = pickFromNode(nd, inner)
Y = [];
if isfield(nd, inner)
    node2 = nd.(inner);
    if isstruct(node2)
        df = '';
        cands = {'NormData','normData','data','raw'};
        for k = 1:numel(cands)
            if isfield(node2,cands{k}), df = cands{k}; break; end
        end
        if ~isempty(df)
            X = node2.(df);   % [W x N]
            Y = X.';          % [N x W]
        end
    end
end
end

function [i0,i1] = sec2inds(s0, s1, Fs, Nmax)
i0 = max(1, floor(s0*Fs)+1);
i1 = min(Nmax, floor(s1*Fs));
end

function tf = is_resting_window(ProcData, s0, s1, REST, Fs)
N = numel(ProcData.data.CBV.P_NE);
i0 = max(1, floor(s0*Fs)+1);
i1 = min(N, floor(s1*Fs));
if i1 <= i0, tf = false; return; end

stim_active = false;
tryFields = REST.stim_field_hints;
for t = 1:numel(tryFields)
    k = tryFields{t};

    if isfield(ProcData.data, k)
        v = ProcData.data.(k);
        vv = extractNumericFromMaybeStruct(v);
        if ~isempty(vv) && slice_and_any_nonzero(vv, i0, i1)
            stim_active = true; break
        end
    end

    groups = fieldnames(ProcData.data);
    for g = 1:numel(groups)
        G = ProcData.data.(groups{g});
        if isstruct(G) && isfield(G, k)
            v = G.(k);
            if isnumeric(v) && slice_and_any_nonzero(v, i0, i1)
                stim_active = true; break
            end
        end
    end

    if stim_active, break; end
end
if stim_active, tf = false; return; end

active_frac = 0; have_any = false;
if isfield(ProcData.data,'binWhiskerAngle')
    w = ProcData.data.binWhiskerAngle;
    w = w(max(1,i0):min(i1,numel(w)));
    if ~isempty(w)
        active_frac = active_frac + mean(w > 0.5);
        have_any = true;
    end
end
if isfield(ProcData.data,'binForceSensor')
    f = ProcData.data.binForceSensor;
    f = f(max(1,i0):min(i1,numel(f)));
    if ~isempty(f)
        active_frac = active_frac + mean(f > 0.5);
        have_any = true;
    end
end
if have_any
    denom = (isfield(ProcData.data,'binWhiskerAngle')>0) + (isfield(ProcData.data,'binForceSensor')>0);
    active_frac = active_frac / max(denom,1);
else
    active_frac = 0;
end
tf = active_frac <= REST.max_active_frac;
end

function vv = extractNumericFromMaybeStruct(v)
vv = [];
if isnumeric(v)
    vv = v;
elseif isstruct(v)
    names = fieldnames(v);
    for j = 1:numel(names)
        x = v.(names{j});
        if isnumeric(x)
            vv = x;
            return
        end
    end
end
end

function anynz = slice_and_any_nonzero(v, i0, i1)
sz = size(v);
if isvector(v)
    s0 = max(1,i0); s1 = min(numel(v), i1);
    if s1 < s0, anynz = false; return; end
    anynz = any(v(s0:s1) ~= 0);
else
    T = sz(1);
    s0 = max(1,i0); s1 = min(T, i1);
    if s1 < s0, anynz = false; return; end
    anynz = any(any(v(s0:s1,:) ~= 0, 2));
end
end

function feats = mergeStructs(a,b)
feats = a;
fb = fieldnames(b);
for i = 1:numel(fb)
    feats.(fb{i}) = b.(fb{i});
end
end

function out = mergeCfgStruct(def, in)
% Deep-merge struct "in" into "def" (in wins).
out = def;

if isempty(in), return; end
if ~isstruct(in)
    error('cfgIn must be a struct.');
end

f = fieldnames(in);
for k = 1:numel(f)
    key = f{k};
    if isstruct(in.(key))
        if isfield(out, key) && isstruct(out.(key))
            out.(key) = mergeCfgStruct(out.(key), in.(key));
        else
            out.(key) = in.(key);
        end
    else
        out.(key) = in.(key);
    end
end
end