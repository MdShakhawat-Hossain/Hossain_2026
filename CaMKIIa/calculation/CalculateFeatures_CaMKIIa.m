function [AnalysisResults] = CalculateFeatures_CaMKIIa(sourceDir, animalID, rootFolder, AnalysisResults, cfgIn)
% PURPOSE Fresh CaMKIIa calculation with separate read-only input and output paths.
% INPUT sourceDir (CombinedImaging), followed by original arguments below.
% OUTPUT original numerical structure; blocks 1-4 are saved by the runner.
% SOURCE MainScriptAnalysis/AnalyzeEventFeatures_GRABNE_SingleBaseline.m (original unchanged).
% SAFETY sourceDir is read only; rootFolder/output working directory is in tests.
AssertCalculationPaths_CaMKIIa(sourceDir,rootFolder);
originalDirectory=pwd; directoryCleanup=onCleanup(@()cd(originalDirectory)); %#ok<NASGU>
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
%   - per-eventKey/per-signal/per-side:
%       cfg.featWin.<eventKey>.<signal>.<side> = [t0 t1]
%     where eventKey can be:
%       'stim'      -> normal pad stim (StimContra / StimAuditory)
%       'optoStim'  -> OptoStim subset (longer windows)
%       'whisk','movement','rest', etc.
%
% SLEEP WINDOWS:
%   - per sleepType/per-signal/per-side:
%       cfg.sleepWin.<NREM|REM>.<signal>.<side>.lenSec
%       cfg.sleepWin.<NREM|REM>.<signal>.<side>.endOffsetSec
%
% STIM:
%   - CONTRA-ONLY stim inside this function using solenoidName:
%       For P_NE signals: contra = LPadSol
%       For P_ACh signals: contra = RPadSol
%   - No ipsi stim is produced.
%
% USAGE:
%   AnalysisResults = AnalyzeEventFeatures_GRABNE(sid, rootFolder, AnalysisResults);
%   AnalysisResults = AnalyzeEventFeatures_GRABNE(sid, rootFolder, AnalysisResults, cfgIn);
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
cfg.computeEventBaseline = false;  % replaced by single manual baseline
cfg.computeBoutBaseline  = false;  % replaced by single manual baseline
cfg.computeSingleBaseline = true;  % manual day baseline selected by user
cfg.computeSingleBaselineZ = true; % z-score version from same baseline

% --------- FEATURE windows per event/signal/side (sec relative to onset) ---------
cfg.featWinDefault = [-cfg.eventPreSec, cfg.eventWinSec - cfg.eventPreSec];
cfg.featWin = struct();

% ===================== FEATURE WINDOWS (EVENTS) =====================
% NOTE: Pupil/Whisk/Force/EMG/Power are handled as signalName='OTHER', sideName='OTHER'
% so set cfg.featWin.<eventKey>.OTHER.OTHER = [t0 t1] for those durations.

% ---- STIM (pad stim: StimContra / StimAuditory) ----
cfg.featWin.stim.CBV.P_NE     = [0 3];
cfg.featWin.stim.CBV.P_ACh    = [0 3];
cfg.featWin.stim.GFP.P_NE     = [2 5];
cfg.featWin.stim.GFP.P_ACh    = [2 5];
cfg.featWin.stim.OTHER.OTHER  = [0 5];

% ---- OPTOSTIM (longer duration; OptoStim subset only) ----
% You can override these via cfgIn.featWin.optoStim.<signal>.<side> = [t0 t1]
cfg.featWin.optoStim.CBV.P_NE     = [0 8];
cfg.featWin.optoStim.CBV.P_ACh    = [0 8];
cfg.featWin.optoStim.GFP.P_NE     = [2 10];
cfg.featWin.optoStim.GFP.P_ACh    = [2 10];
cfg.featWin.optoStim.OTHER.OTHER  = [0 10];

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
% For REM GFP ACh ONLY: take the first 15 s starting near REM onset
cfg.sleepWin.REM.GFP.P_ACh     = struct('lenSec',15,'startOffsetSec',5);
cfg.sleepWin.REM.OTHER.OTHER   = struct('lenSec',15,'endOffsetSec',5);

% --------- OPTIONAL duration filtering (ON as requested) ---------
cfg.filterByDuration = true;
cfg.durationWin = struct();
cfg.durationWin.whisk    = [2.0, 5.0];
cfg.durationWin.movement = [2.0, 5.0];

% --------- Sleep bout baseline window (Awake before NREM onset) ---------
cfg.sleepBoutBaselineRel = [-30, -20];
% --------- Additional mean subtraction on top of single baseline ---------
cfg.computeEventMeanSubtract = true;
cfg.eventMeanSubtractRelWin  = [-3, 0];   % sec relative to event onset

cfg.computeSleepMeanSubtract = true;      % use sleep-bout baseline on top of single baseline
% --------- Fail-safe search BEFORE onset for a resting window ---------
cfg.REST = struct();
cfg.REST.max_active_frac = 0.05;
cfg.REST.search_step_s   = 5;
cfg.REST.search_max_s    = 120;
cfg.REST.stim_field_hints = {'solenoid','solenoids','LPadSol','RPadSol','AudSol','OptoStim','opto'};

% --------- Last-resort baseline if everything fails ---------
cfg.lastResortRel = [-7, -2];

% --------- RestData bout baseline for non-sleep events ---------
cfg.useRestDataForBoutBL = false;

% --------- Save behavior ---------
cfg.saveToDisk = true;

% ===================== APPLY cfgIn OVERRIDES =====================
% Deep merge: fields in cfgIn override defaults above, without requiring you
% to re-specify the rest of cfg.
if exist('cfgIn','var') && ~isempty(cfgIn)
    cfg = mergeCfgStruct(cfg, cfgIn);
end
cfg.singleBaselineFile = fullfile(sourceDir, [animalID '_SingleBaseline.mat']);

%% ===================== Locate & load =====================
dataLocation = sourceDir;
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
% Single-baseline version always uses raw event data
pickField = @(node) pickDataField(node, {'data'});

% Event epochs from EventData: returns [N x W] (events x samples)
get_epochs = @(node, eventType, subsetMask) getEventEpochs(node, eventType, subsetMask, pickField);

% Basic features (rows = events, cols = samples)
compute_feats = @(M) computeBasicFeats(M);

% Baseline subtract: per-event pre-window mean
% event_baseline_subtract = @(X, Fs, preSec) subtractPreMean(X, Fs, preSec);
event_baseline_subtract = @(X, Fs, relWin) subtractPreOnsetMean(X, Fs, cfg.eventPreSec, relWin);
% Convert cell-of-vectors to padded matrix (events x samples)
cellsToMat = @(C) cellsToMatrix(C); %#ok<NASGU>

% ---- ProcData cache per file to avoid repeated loads ----
procCache = containers.Map('KeyType','char','ValueType','any');

%% ===================== EVENTDATA-BASED EVENTS =====================
if ~isempty(E)
    % REST
    if cfg.doRest && isfield(E,'CBV') && isfield(E.CBV,'P_NE') && isfield(E.CBV.P_NE,'rest')
        AnalysisResults.(animalID).EventFeatures.Rest = analyzeOneEventType(E, R, procCache, 'rest', [], cfg, ...
            get_epochs, compute_feats, event_baseline_subtract, 'rest');
    end

    % WHISK
    if cfg.doWhisk && isfield(E,'CBV') && isfield(E.CBV,'P_NE') && isfield(E.CBV.P_NE,'whisk')
        AnalysisResults.(animalID).EventFeatures.Whisk = analyzeOneEventType(E, R, procCache, 'whisk', [], cfg, ...
            get_epochs, compute_feats, event_baseline_subtract, 'whisk');
    end

    % MOVEMENT
    if cfg.doMovement && isfield(E,'CBV') && isfield(E.CBV,'P_NE') && isfield(E.CBV.P_NE,'movement')
        AnalysisResults.(animalID).EventFeatures.Movement = analyzeOneEventType(E, R, procCache, 'movement', [], cfg, ...
            get_epochs, compute_feats, event_baseline_subtract, 'movement');
    end

    % STIM (CONTRA ONLY) + optional OPTO subset
    if cfg.doStim && isfield(E,'CBV') && isfield(E.CBV,'P_NE') && isfield(E.CBV.P_NE,'stim')

        stimNode = E.CBV.P_NE.stim;

        % Build contra-only masks based on solenoidName (your plotting convention)
        stimMasks = buildContraStimMasks(stimNode, cfg);

        % main stim output = Contra only (use 'stim' windows)
        AnalysisResults.(animalID).EventFeatures.StimContra = analyzeOneEventType(E, R, procCache, 'stim', stimMasks, cfg, ...
            get_epochs, compute_feats, event_baseline_subtract, 'stim');

        % Optional: Auditory separate (still use 'stim' windows unless you define cfg.featWin.audStim...)
        if cfg.includeAuditoryStim && isfield(stimMasks,'audMask') && any(stimMasks.audMask)
            stimMasksAud = stimMasks;
            stimMasksAud.CBV_P_NE  = stimMasks.audMask;
            stimMasksAud.CBV_P_ACh = stimMasks.audMask;
            stimMasksAud.GFP_P_NE  = stimMasks.audMask;
            stimMasksAud.GFP_P_ACh = stimMasks.audMask;
            stimMasksAud.OTHER     = stimMasks.audMask;
            stimMasksAud.metaMask  = stimMasks.audMask;

            AnalysisResults.(animalID).EventFeatures.StimAuditory = analyzeOneEventType(E, R, procCache, 'stim', stimMasksAud, cfg, ...
                get_epochs, compute_feats, event_baseline_subtract, 'stim');
        end

        % OptoStim subset by solenoidName (separate) -> use 'optoStim' windows
        if cfg.doOptoStimSubset
            if isfield(stimNode,'solenoidName') && ~isempty(stimNode.solenoidName)
                sol = stimNode.solenoidName;
                optoMask = strcmpi(sol, 'OptoStim');
                if any(optoMask)
                    AnalysisResults.(animalID).EventFeatures.OptoStim = analyzeOneEventType(E, R, procCache, 'stim', optoMask, cfg, ...
                        get_epochs, compute_feats, event_baseline_subtract, 'optoStim');
                end
            end
        end
    end
end

%% ===================== SLEEPDATA-BASED NREM/REM (Bout Baseline from ProcData) =====================
if ~isempty(S) && isfield(S,'Manual')
    nremBoutIndex = [];

    % -------- NREM --------
    if cfg.doNREM && isfield(S.Manual,'NREM')
        AnalysisResults.(animalID).EventFeatures.NREM = analyzeSleepEpisodesSingleBaseline( ...
            S.Manual.NREM, 'NREM', procCache, cfg);

        if isfield(AnalysisResults.(animalID).EventFeatures.NREM,'SingleBaseline') && ...
           isfield(AnalysisResults.(animalID).EventFeatures.NREM.SingleBaseline,'boutBaselineIndex')
            nremBoutIndex = AnalysisResults.(animalID).EventFeatures.NREM.SingleBaseline.boutBaselineIndex;
        end
    end

    % -------- REM --------
    if cfg.doREM && isfield(S.Manual,'REM')
        AnalysisResults.(animalID).EventFeatures.REM = analyzeSleepEpisodesSingleBaseline( ...
            S.Manual.REM, 'REM', procCache, cfg, nremBoutIndex);
    end
end

%% ===================== Save =====================
if cfg.saveToDisk
    cd(rootFolder);

    % Saved separately by RunFreshMouse_CaMKIIa.
end
end

%% ========================================================================
% ============================= SUBFUNCTIONS ===============================
% ========================================================================

function masks = buildContraStimMasks(stimNode, cfg) %#ok<INUSD>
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
end

function out = analyzeOneEventType(E, R, procCache, eventType, subsetMask, cfg, get_epochs, compute_feats, event_baseline_subtract, eventKeyForWin)
% Analyze EventData for one event type. Produces:
%   out.EventBL  (baseline-corrected per-event to its own pre-window)
%   out.BoutBL   (baseline-corrected to prior resting baseline from RestData/ProcData if possible)
%   out.Raw      (raw epochs used)
%
% eventType: the actual EventData key to pull epochs (e.g. 'stim')
% eventKeyForWin: which cfg.featWin.<eventKeyForWin> to use (e.g. 'stim' or 'optoStim')

if nargin < 10 || isempty(eventKeyForWin)
    eventKeyForWin = eventType;
end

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
else
    [evTimes, evDur, evFileIDs] = getEventMeta(E, eventType, subsetMask);
    meta.ALL = struct('eventTimes',evTimes,'eventDur',evDur,'fileIDs',{evFileIDs});
end

% ---------- OPTIONAL duration filtering (whisk/movement) ----------
if cfg.filterByDuration && (strcmpi(eventType,'whisk') || strcmpi(eventType,'movement'))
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

            if ~isempty(evTimes)   && numel(evTimes)==numel(keepMask),   evTimes   = evTimes(keepMask);   end
            if ~isempty(evDur)     && numel(evDur)==numel(keepMask),     evDur     = evDur(keepMask);     end
            if ~isempty(evFileIDs) && numel(evFileIDs)==numel(keepMask), evFileIDs = evFileIDs(keepMask); end

            out.Raw = raw;
            meta.ALL.eventTimes = evTimes;
            meta.ALL.eventDur   = evDur;
            meta.ALL.fileIDs    = evFileIDs;
        end
    end
end

% ---------- SINGLE MANUAL BASELINE (+ optional event mean subtraction) ----------
if cfg.computeSingleBaseline
    [bMeans, bStds, bMeta] = computeSingleBaselinesPerSignal(meta, cfg);

    % First: subtract day-level single baseline
    rawSB = applySingleBaselineToRaw(raw, bMeans);

    % Then: subtract event-wise mean from -3..0 s before onset
    if isfield(cfg,'computeEventMeanSubtract') && cfg.computeEventMeanSubtract
        rawSB2 = applyEventMeanSubtractToRaw(rawSB, cfg, event_baseline_subtract, Fs);
    else
        rawSB2 = rawSB;
    end

    sb = struct();
    sb = addFeatsForSignals_Windowed_Raw(sb, rawSB2, cfg, compute_feats, eventKeyForWin, Fs);
    sb.baselineMeta = bMeta;
    out.SingleBaseline = sb;

    if cfg.computeSingleBaselineZ
        rawSBz = applySingleBaselineZToRaw(raw, bMeans, bStds);

        if isfield(cfg,'computeEventMeanSubtract') && cfg.computeEventMeanSubtract
            rawSBz2 = applyEventMeanSubtractToRaw(rawSBz, cfg, event_baseline_subtract, Fs);
        else
            rawSBz2 = rawSBz;
        end

        sbz = struct();
        sbz = addFeatsForSignals_Windowed_Raw(sbz, rawSBz2, cfg, compute_feats, eventKeyForWin, Fs);
        sbz.baselineMeta = bMeta;
        out.SingleBaselineZ = sbz;
    end

    % compatibility aliases
    out.EventBL = sb;
    out.BoutBL  = sb;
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
        sub = [];
    end
else
    sub = subsetMask;
end
end

function [bMeans, bMeta] = computeBoutBaselinesPerSignal(R, procCache, meta, cfg)
% Return baseline mean vectors aligned to each signal's event list.
% bMeans fields correspond to raw matrices.
% For non-stimContra events, uses meta.ALL (shared) and returns same-length vectors.
bMeans = struct();
bMeta  = struct();
runOne = @(fileIDs, eventTimes) boutBaselineFromRestData(R, procCache, fileIDs, eventTimes, cfg);

if isfield(meta,'CBV_P_NE')
    % CBV.P_NE
    [bmNE, mNE] = runOne(meta.CBV_P_NE.fileIDs, meta.CBV_P_NE.eventTimes);
    bMeans.CBV.P_NE = packBMeans(bmNE,'CBV_P_NE');
    bMeans.GFP.P_NE = packBMeans(bmNE,'GFP_P_NE');
    bMeta.CBV_P_NE  = mNE;

    % CBV.P_ACh
    [bmACh, mACh] = runOne(meta.CBV_P_ACh.fileIDs, meta.CBV_P_ACh.eventTimes);
    bMeans.CBV.P_ACh = packBMeans(bmACh,'CBV_P_ACh');
    bMeans.GFP.P_ACh = packBMeans(bmACh,'GFP_P_ACh');
    bMeta.CBV_P_ACh  = mACh;

    % OTHER
    [bmO, mO] = runOne(meta.OTHER.fileIDs, meta.OTHER.eventTimes);
    bMeans.Pupil = bmO.Pupil;
    bMeans.EMG   = bmO.EMG;
    bMeta.OTHER  = mO;
else
    if ~isfield(meta,'ALL'); return; end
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

function feats = addFeatsForSignals_Windowed_EventBL(feats, raw, cfg, compute_feats, baselineFcn, eventKey, Fs)
% EventBL: baseline on full epoch, then compute feats on signal-specific windows.

% CBV
if isfield(raw,'CBV')
    if isfield(raw.CBV,'P_NE') && ~isempty(raw.CBV.P_NE)
        Xb = baselineFcn(raw.CBV.P_NE);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'CBV', 'P_NE', size(Xb,2), Fs);
        feats.CBV.P_NE = compute_feats(windowEpochs(Xb, cols));
    end
    if isfield(raw.CBV,'P_ACh') && ~isempty(raw.CBV.P_ACh)
        Xb = baselineFcn(raw.CBV.P_ACh);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'CBV', 'P_ACh', size(Xb,2), Fs);
        feats.CBV.P_ACh = compute_feats(windowEpochs(Xb, cols));
    end
end

% GFP
if isfield(raw,'GFP')
    if isfield(raw.GFP,'P_NE') && ~isempty(raw.GFP.P_NE)
        Xb = baselineFcn(raw.GFP.P_NE);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'GFP', 'P_NE', size(Xb,2), Fs);
        feats.GFP.P_NE = compute_feats(windowEpochs(Xb, cols));
    end
    if isfield(raw.GFP,'P_ACh') && ~isempty(raw.GFP.P_ACh)
        Xb = baselineFcn(raw.GFP.P_ACh);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'GFP', 'P_ACh', size(Xb,2), Fs);
        feats.GFP.P_ACh = compute_feats(windowEpochs(Xb, cols));
    end
end

% OTHER
if isfield(raw,'Pupil') && ~isempty(raw.Pupil)
    Xb = baselineFcn(raw.Pupil);
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.Pupil = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'whiskerAngle') && ~isempty(raw.whiskerAngle)
    Xb = baselineFcn(raw.whiskerAngle);
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.whiskerAngle = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'forceSensor') && ~isempty(raw.forceSensor)
    Xb = baselineFcn(raw.forceSensor);
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.forceSensor = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'EMG') && ~isempty(raw.EMG)
    Xb = baselineFcn(raw.EMG);
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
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
            cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
            feats.cortical_LH.(nm) = compute_feats(windowEpochs(Xb, cols));
        end
    end
end

feats = addCombinedIfRequested(feats, cfg);
end

function feats = addFeatsForSignals_Windowed_BoutBL(feats, raw, cfg, compute_feats, bMeans, eventKey, Fs)
% BoutBL: subtract per-event baseline mean vectors (aligned to each matrix), then compute feats.

% CBV
if isfield(raw,'CBV')
    if isfield(raw.CBV,'P_NE') && ~isempty(raw.CBV.P_NE)
        Xb = subtractPerEventBaseline(raw.CBV.P_NE, bMeans.CBV.P_NE, []);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'CBV', 'P_NE', size(Xb,2), Fs);
        feats.CBV.P_NE = compute_feats(windowEpochs(Xb, cols));
    end
    if isfield(raw.CBV,'P_ACh') && ~isempty(raw.CBV.P_ACh)
        Xb = subtractPerEventBaseline(raw.CBV.P_ACh, bMeans.CBV.P_ACh, []);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'CBV', 'P_ACh', size(Xb,2), Fs);
        feats.CBV.P_ACh = compute_feats(windowEpochs(Xb, cols));
    end
end

% GFP
if isfield(raw,'GFP')
    if isfield(raw.GFP,'P_NE') && ~isempty(raw.GFP.P_NE)
        Xb = subtractPerEventBaseline(raw.GFP.P_NE, bMeans.GFP.P_NE, []);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'GFP', 'P_NE', size(Xb,2), Fs);
        feats.GFP.P_NE = compute_feats(windowEpochs(Xb, cols));
    end
    if isfield(raw.GFP,'P_ACh') && ~isempty(raw.GFP.P_ACh)
        Xb = subtractPerEventBaseline(raw.GFP.P_ACh, bMeans.GFP.P_ACh, []);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'GFP', 'P_ACh', size(Xb,2), Fs);
        feats.GFP.P_ACh = compute_feats(windowEpochs(Xb, cols));
    end
end

% OTHER
if isfield(raw,'Pupil') && ~isempty(raw.Pupil)
    if isfield(bMeans,'Pupil') && ~isempty(bMeans.Pupil)
        Xb = subtractPerEventBaseline(raw.Pupil, bMeans.Pupil, []);
    else
        Xb = raw.Pupil;
    end
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.Pupil = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'whiskerAngle') && ~isempty(raw.whiskerAngle)
    Xb = raw.whiskerAngle;
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.whiskerAngle = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'forceSensor') && ~isempty(raw.forceSensor)
    Xb = raw.forceSensor;
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.forceSensor = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'EMG') && ~isempty(raw.EMG)
    if isfield(bMeans,'EMG') && ~isempty(bMeans.EMG)
        Xb = subtractPerEventBaseline(raw.EMG, bMeans.EMG, []);
    else
        Xb = raw.EMG;
    end
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.EMG = compute_feats(windowEpochs(Xb, cols));
end

if isfield(raw,'cortical_LH') && ~isempty(raw.cortical_LH)
    feats.cortical_LH = struct();
    flds = fieldnames(raw.cortical_LH);
    for k = 1:numel(flds)
        nm = flds{k};
        X = raw.cortical_LH.(nm);
        if ~isempty(X)
            Xb = X;
            cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
            feats.cortical_LH.(nm) = compute_feats(windowEpochs(Xb, cols));
        end
    end
end

feats = addCombinedIfRequested(feats, cfg);
end

function cols = getEventFeatCols_Specific(cfg, eventKey, signalName, sideName, W, Fs)
% Determine [t0 t1] for this eventKey/signal/side, then convert to cols.
tWin = cfg.featWinDefault;
try
    if isfield(cfg,'featWin') && isfield(cfg.featWin, eventKey) ...
            && isfield(cfg.featWin.(eventKey), signalName) ...
            && isfield(cfg.featWin.(eventKey).(signalName), sideName)
        tWin = cfg.featWin.(eventKey).(signalName).(sideName);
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

% default startOffsetSec to empty = use endOffsetSec mode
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
        i0 = 1 + startN;
        i1 = min(n, i0 + lenN - 1);
    else
        i1 = max(1, n - offN);
        i0 = max(1, i1 - lenN + 1);
    end

    if i0 > n || i1 < 1 || i1 < i0
        C2{i} = nan(0,1);
    else
        C2{i} = x(i0:i1);
    end
end
end

%% ===================== ProcData loaders + baseline search =====================

function ProcData = loadProcDataForFile(procCache, fileID, cfg) %#ok<INUSD>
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

function [bMeans, meta] = boutBaselineFromRestData(R, procCache, fileIDs, eventTimes, cfg) %#ok<INUSD>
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

function Xb = subtractPreMean(X, Fs, preSec) %#ok<INUSD>
Xb = X;
if isempty(X), return; end
W = size(X,2);
preN = min(W, max(1, round(preSec*Fs)));
mu = mean(X(:,1:preN), 2, 'omitnan');
Xb = X - mu;
end
function Xb = subtractPreOnsetMean(X, Fs, eventPreSec, relWin)
Xb = X;
if isempty(X), return; end

W = size(X,2);
onsetIdx = round(eventPreSec*Fs) + 1;

i0 = onsetIdx + round(relWin(1)*Fs);
i1 = onsetIdx + round(relWin(2)*Fs) - 1;

i0 = max(1, i0);
i1 = min(W, i1);

if i1 < i0
    return
end

mu = mean(X(:,i0:i1), 2, 'omitnan');
Xb = X - mu;
end
function Xout = subtractPerEventBaseline(X, bm, bs)
% X  : events x samples
% bm : events x 1 baseline mean
% bs : events x 1 baseline std

    Xout = X;

    if isempty(X) || isempty(bm)
        return
    end

    % force column vectors
    bm = bm(:);
    if nargin < 3 || isempty(bs)
        bs = [];
    else
        bs = bs(:);
    end

    % align lengths to number of events
    nEvt = size(X,1);
    if numel(bm) ~= nEvt
        n = min(numel(bm), nEvt);
        bm = bm(1:n);
        Xout = Xout(1:n,:);
        nEvt = size(Xout,1);
        if ~isempty(bs)
            bs = bs(1:min(numel(bs),nEvt));
        end
    end

    % subtract mean
    goodMean = isfinite(bm);
    if any(goodMean)
        Xout(goodMean,:) = Xout(goodMean,:) - bm(goodMean);
    end

    % divide by std if provided
    if ~isempty(bs)
        if numel(bs) ~= nEvt
            n = min(numel(bs), nEvt);
            bs = bs(1:n);
            Xout = Xout(1:n,:);
            bm   = bm(1:n);
            nEvt = size(Xout,1);
            goodMean = isfinite(bm);
        end

        goodStd = isfinite(bs) & bs > 0;
        if any(goodStd)
            Xout(goodStd,:) = Xout(goodStd,:) ./ bsxfun(@times, bs(goodStd), ones(1,size(Xout,2)));
        end

        badStd = ~goodStd;
        if any(badStd)
            Xout(badStd,:) = NaN;
        end
    end
end

function Xb = subtractBaselineFromCells(C, bvec, svec)
if nargin < 3
    svec = [];
end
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
    si = NaN;
    if i <= numel(bvec), bi = bvec(i); end
    if i <= numel(svec), si = svec(i); end
    y = double(x) - bi;
    if isfinite(si) && si > 0
        y = y ./ si;
    end
    Xb{i} = y;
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

%% ===================== Single-baseline feature helpers =====================

function [bMeans, bStds, bMeta] = computeSingleBaselinesPerSignal(meta, cfg)
bMeans = struct(); bStds = struct(); bMeta = struct();
if isfield(meta,'CBV_P_NE')
    [bMeans.CBV.P_NE,  bStds.CBV.P_NE,  bMeta.CBV_P_NE]  = baselineVecFromFileIDs(meta.CBV_P_NE.fileIDs,  cfg, 'CBV_P_NE');
    [bMeans.CBV.P_ACh, bStds.CBV.P_ACh, bMeta.CBV_P_ACh] = baselineVecFromFileIDs(meta.CBV_P_ACh.fileIDs, cfg, 'CBV_P_ACh');
    [bMeans.GFP.P_NE,  bStds.GFP.P_NE,  bMeta.GFP_P_NE]  = baselineVecFromFileIDs(meta.GFP_P_NE.fileIDs,  cfg, 'GFP_P_NE');
    [bMeans.GFP.P_ACh, bStds.GFP.P_ACh, bMeta.GFP_P_ACh] = baselineVecFromFileIDs(meta.GFP_P_ACh.fileIDs, cfg, 'GFP_P_ACh');
    [bMeans.Pupil,     bStds.Pupil,     bMeta.Pupil]     = baselineVecFromFileIDs(meta.OTHER.fileIDs,     cfg, 'Pupil_zDiameter');
    [bMeans.EMG,       bStds.EMG,       bMeta.EMG]       = baselineVecFromFileIDs(meta.OTHER.fileIDs,     cfg, 'EMG');
else
    if ~isfield(meta,'ALL')
        return
    end
    [bMeans.CBV.P_NE,  bStds.CBV.P_NE,  bMeta.CBV_P_NE]  = baselineVecFromFileIDs(meta.ALL.fileIDs, cfg, 'CBV_P_NE');
    [bMeans.CBV.P_ACh, bStds.CBV.P_ACh, bMeta.CBV_P_ACh] = baselineVecFromFileIDs(meta.ALL.fileIDs, cfg, 'CBV_P_ACh');
    [bMeans.GFP.P_NE,  bStds.GFP.P_NE,  bMeta.GFP_P_NE]  = baselineVecFromFileIDs(meta.ALL.fileIDs, cfg, 'GFP_P_NE');
    [bMeans.GFP.P_ACh, bStds.GFP.P_ACh, bMeta.GFP_P_ACh] = baselineVecFromFileIDs(meta.ALL.fileIDs, cfg, 'GFP_P_ACh');
    [bMeans.Pupil,     bStds.Pupil,     bMeta.Pupil]     = baselineVecFromFileIDs(meta.ALL.fileIDs, cfg, 'Pupil_zDiameter');
    [bMeans.EMG,       bStds.EMG,       bMeta.EMG]       = baselineVecFromFileIDs(meta.ALL.fileIDs, cfg, 'EMG');
end
end

function [muVec, sdVec, meta] = baselineVecFromFileIDs(fileIDs, cfg, signalTag)
n = numel(fileIDs);
muVec = nan(n,1);
sdVec = nan(n,1);
meta  = repmat(struct('fileID','','day','','mean',NaN,'std',NaN,'found',false), n, 1);
for i = 1:n
    if isempty(fileIDs{i}), continue; end
    [mu, sd, day, ok] = lookupSingleBaselineFromFileID(fileIDs{i}, cfg, signalTag);
    muVec(i) = mu; sdVec(i) = sd;
    meta(i).fileID = char(fileIDs{i});
    meta(i).day = day;
    meta(i).mean = mu;
    meta(i).std = sd;
    meta(i).found = ok;
end
end

function [mu, sd, day, ok] = lookupSingleBaselineFromFileID(fileID, cfg, signalTag)
persistent SB SBfile
mu = NaN; sd = NaN; day = ''; ok = false;
if isempty(SBfile) || ~strcmp(SBfile, cfg.singleBaselineFile)
    SBfile = cfg.singleBaselineFile;
    SB = [];
    if exist(SBfile,'file')
        tmp = load(SBfile,'-mat');
        fns = fieldnames(tmp);
        SB = tmp.(fns{1});
    end
end
if isempty(SB), return; end

pat = {['*_' char(fileID) '_ProcData.mat'], ['*' char(fileID) '*_ProcData.mat']};
fname = '';
for i = 1:numel(pat)
    d = dir(fullfile(fileparts(cfg.singleBaselineFile), pat{i}));
    if ~isempty(d), fname = fullfile(d(1).folder,d(1).name); break; end
end
if isempty(fname), return; end
[~, fdate, ~] = GetFileInfo_FP_CaMKIIa(fname);
day = ConvertDate_FP_CaMKIIa(fdate);
if ~isfield(SB,'global') || ~isfield(SB.global, day), return; end
rec = SB.global.(day);
if ~isfield(rec,'stats'), return; end
[mu, sd, ok] = pickSingleBaselineStats(rec.stats, signalTag);
end

function [mu, sd, ok] = pickSingleBaselineStats(stats, signalTag)
mu = NaN; sd = NaN; ok = false;
try
    switch signalTag
        case 'CBV_P_NE'
            mu = stats.CBV.P_NE.mean; sd = stats.CBV.P_NE.std; ok = true;
        case 'CBV_P_ACh'
            mu = stats.CBV.P_ACh.mean; sd = stats.CBV.P_ACh.std; ok = true;
        case 'GFP_P_NE'
            mu = stats.GFP.P_NE.mean; sd = stats.GFP.P_NE.std; ok = true;
        case 'GFP_P_ACh'
            mu = stats.GFP.P_ACh.mean; sd = stats.GFP.P_ACh.std; ok = true;
        case 'Pupil_zDiameter'
            if isfield(stats,'Pupil') && isfield(stats.Pupil,'zDiameter')
                mu = stats.Pupil.zDiameter.mean; sd = stats.Pupil.zDiameter.std; ok = true;
            elseif isfield(stats,'Pupil') && isfield(stats.Pupil,'Diameter')
                mu = stats.Pupil.Diameter.mean; sd = stats.Pupil.Diameter.std; ok = true;
            end
        case 'EMG'
            if isfield(stats,'EMG') && isfield(stats.EMG,'emg')
                mu = stats.EMG.emg.mean; sd = stats.EMG.emg.std; ok = true;
            elseif isfield(stats,'EMG')
                mu = stats.EMG.mean; sd = stats.EMG.std; ok = true;
            end
    end
catch
end
end

function feats = addFeatsForSignals_Windowed_ZBL(feats, raw, cfg, compute_feats, bMeans, bStds, eventKey, Fs)
if isfield(raw,'CBV')
    if isfield(raw.CBV,'P_NE') && ~isempty(raw.CBV.P_NE)
        Xb = subtractPerEventBaseline(raw.CBV.P_NE, bMeans.CBV.P_NE, bStds.CBV.P_NE);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'CBV', 'P_NE', size(Xb,2), Fs);
        feats.CBV.P_NE = compute_feats(windowEpochs(Xb, cols));
    end
    if isfield(raw.CBV,'P_ACh') && ~isempty(raw.CBV.P_ACh)
        Xb = subtractPerEventBaseline(raw.CBV.P_ACh, bMeans.CBV.P_ACh, bStds.CBV.P_ACh);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'CBV', 'P_ACh', size(Xb,2), Fs);
        feats.CBV.P_ACh = compute_feats(windowEpochs(Xb, cols));
    end
end
if isfield(raw,'GFP')
    if isfield(raw.GFP,'P_NE') && ~isempty(raw.GFP.P_NE)
        Xb = subtractPerEventBaseline(raw.GFP.P_NE, bMeans.GFP.P_NE, bStds.GFP.P_NE);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'GFP', 'P_NE', size(Xb,2), Fs);
        feats.GFP.P_NE = compute_feats(windowEpochs(Xb, cols));
    end
    if isfield(raw.GFP,'P_ACh') && ~isempty(raw.GFP.P_ACh)
        Xb = subtractPerEventBaseline(raw.GFP.P_ACh, bMeans.GFP.P_ACh, bStds.GFP.P_ACh);
        cols = getEventFeatCols_Specific(cfg, eventKey, 'GFP', 'P_ACh', size(Xb,2), Fs);
        feats.GFP.P_ACh = compute_feats(windowEpochs(Xb, cols));
    end
end
if isfield(raw,'Pupil') && ~isempty(raw.Pupil)
    Xb = subtractPerEventBaseline(raw.Pupil, bMeans.Pupil, bStds.Pupil);
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.Pupil = compute_feats(windowEpochs(Xb, cols));
end
if isfield(raw,'EMG') && ~isempty(raw.EMG)
    Xb = subtractPerEventBaseline(raw.EMG, bMeans.EMG, bStds.EMG);
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(Xb,2), Fs);
    feats.EMG = compute_feats(windowEpochs(Xb, cols));
end
if isfield(raw,'whiskerAngle') && ~isempty(raw.whiskerAngle)
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(raw.whiskerAngle,2), Fs);
    feats.whiskerAngle = compute_feats(windowEpochs(raw.whiskerAngle, cols));
end
if isfield(raw,'forceSensor') && ~isempty(raw.forceSensor)
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(raw.forceSensor,2), Fs);
    feats.forceSensor = compute_feats(windowEpochs(raw.forceSensor, cols));
end
if isfield(raw,'cortical_LH') && ~isempty(raw.cortical_LH)
    feats.cortical_LH = struct();
    flds = fieldnames(raw.cortical_LH);
    for k = 1:numel(flds)
        nm = flds{k};
        X = raw.cortical_LH.(nm);
        if ~isempty(X)
            cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(X,2), Fs);
            feats.cortical_LH.(nm) = compute_feats(windowEpochs(X, cols));
        end
    end
end
feats = addCombinedIfRequested(feats, cfg);
end

function out = analyzeSleepEpisodesSingleBaseline(SleepNode, sleepType, procCache, cfg, nremBoutIndex)
if nargin < 5
    nremBoutIndex = [];
end

out = struct();
out.Raw = struct();

Fs = cfg.Fs;
if ~isfield(SleepNode,'FileIDs') || ~isfield(SleepNode,'data')
    out.note = 'SleepNode missing FileIDs/data';
    return
end

FileIDs = SleepNode.FileIDs;
D = SleepNode.data;
raw = struct();
raw.CBV.P_NE  = safeCellField(D,'CBV','P_NE');
raw.CBV.P_ACh = safeCellField(D,'CBV','P_ACh');
raw.GFP.P_NE  = safeCellField(D,'GFP','P_NE');
raw.GFP.P_ACh = safeCellField(D,'GFP','P_ACh');
raw.Pupil = safeCellField(D,'Pupil','zDiameter');
raw.EMG   = safeCellEMG(D);
out.Raw = raw;

% ---------- First baseline: day-level single baseline ----------
[muNE, sdNE, metaNE]   = baselineVecFromFileIDs(FileIDs, cfg, 'CBV_P_NE');
[muA,  sdA,  metaA]    = baselineVecFromFileIDs(FileIDs, cfg, 'CBV_P_ACh');
[muGN, sdGN, metaGN]   = baselineVecFromFileIDs(FileIDs, cfg, 'GFP_P_NE');
[muGA, sdGA, metaGA]   = baselineVecFromFileIDs(FileIDs, cfg, 'GFP_P_ACh');
[muP,  sdP,  metaP]    = baselineVecFromFileIDs(FileIDs, cfg, 'Pupil_zDiameter');
[muE,  sdE,  metaE]    = baselineVecFromFileIDs(FileIDs, cfg, 'EMG');

sbCells = struct();
sbCells.CBV.P_NE  = subtractBaselineFromCells(raw.CBV.P_NE,  muNE);
sbCells.CBV.P_ACh = subtractBaselineFromCells(raw.CBV.P_ACh, muA);
sbCells.GFP.P_NE  = subtractBaselineFromCells(raw.GFP.P_NE,  muGN);
sbCells.GFP.P_ACh = subtractBaselineFromCells(raw.GFP.P_ACh, muGA);
if ~isempty(raw.Pupil), sbCells.Pupil = subtractBaselineFromCells(raw.Pupil, muP); else, sbCells.Pupil = []; end
if ~isempty(raw.EMG),   sbCells.EMG   = subtractBaselineFromCells(raw.EMG,   muE); else, sbCells.EMG = []; end

sbzCells = struct();
sbzCells.CBV.P_NE  = subtractBaselineFromCells(raw.CBV.P_NE,  muNE, sdNE);
sbzCells.CBV.P_ACh = subtractBaselineFromCells(raw.CBV.P_ACh, muA,  sdA);
sbzCells.GFP.P_NE  = subtractBaselineFromCells(raw.GFP.P_NE,  muGN, sdGN);
sbzCells.GFP.P_ACh = subtractBaselineFromCells(raw.GFP.P_ACh, muGA, sdGA);
if ~isempty(raw.Pupil), sbzCells.Pupil = subtractBaselineFromCells(raw.Pupil, muP, sdP); else, sbzCells.Pupil = []; end
if ~isempty(raw.EMG),   sbzCells.EMG   = subtractBaselineFromCells(raw.EMG,   muE, sdE); else, sbzCells.EMG = []; end

% ---------- Second baseline: sleep mean subtraction from old bout logic ----------
nEp = numel(FileIDs);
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

    % mean subtraction uses single-baselined continuous data
    b.CBV.P_NE(i)  = mean(ProcData.data.CBV.P_NE(b0:b1)  - muNE(i), 'omitnan');
    b.CBV.P_ACh(i) = mean(ProcData.data.CBV.P_ACh(b0:b1) - muA(i),  'omitnan');
    b.GFP.P_NE(i)  = mean(ProcData.data.GFP.P_NE(b0:b1)  - muGN(i), 'omitnan');
    b.GFP.P_ACh(i) = mean(ProcData.data.GFP.P_ACh(b0:b1) - muGA(i), 'omitnan');

    if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
        b.Pupil(i) = mean(ProcData.data.Pupil.zDiameter(b0:b1) - muP(i), 'omitnan');
    else
        b.Pupil(i) = NaN;
    end

    if isfield(ProcData.data,'EMG') && isfield(ProcData.data.EMG,'emg')
        b.EMG(i) = mean(ProcData.data.EMG.emg(b0:b1) - muE(i), 'omitnan');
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
    out.SingleBaseline.boutBaselineIndex = boutBaselineIndex;
end

if isfield(cfg,'computeSleepMeanSubtract') && cfg.computeSleepMeanSubtract
    sbCells.CBV.P_NE  = subtractBaselineFromCells(sbCells.CBV.P_NE,  b.CBV.P_NE);
    sbCells.CBV.P_ACh = subtractBaselineFromCells(sbCells.CBV.P_ACh, b.CBV.P_ACh);
    sbCells.GFP.P_NE  = subtractBaselineFromCells(sbCells.GFP.P_NE,  b.GFP.P_NE);
    sbCells.GFP.P_ACh = subtractBaselineFromCells(sbCells.GFP.P_ACh, b.GFP.P_ACh);
    if ~isempty(sbCells.Pupil), sbCells.Pupil = subtractBaselineFromCells(sbCells.Pupil, b.Pupil); end
    if ~isempty(sbCells.EMG),   sbCells.EMG   = subtractBaselineFromCells(sbCells.EMG,   b.EMG);   end

    sbzCells.CBV.P_NE  = subtractBaselineFromCells(sbzCells.CBV.P_NE,  b.CBV.P_NE);
    sbzCells.CBV.P_ACh = subtractBaselineFromCells(sbzCells.CBV.P_ACh, b.CBV.P_ACh);
    sbzCells.GFP.P_NE  = subtractBaselineFromCells(sbzCells.GFP.P_NE,  b.GFP.P_NE);
    sbzCells.GFP.P_ACh = subtractBaselineFromCells(sbzCells.GFP.P_ACh, b.GFP.P_ACh);
    if ~isempty(sbzCells.Pupil), sbzCells.Pupil = subtractBaselineFromCells(sbzCells.Pupil, b.Pupil); end
    if ~isempty(sbzCells.EMG),   sbzCells.EMG   = subtractBaselineFromCells(sbzCells.EMG,   b.EMG);   end
end

winSpecFcn = @(signalName, sideName) getSleepWinSpec(cfg, sleepType, signalName, sideName);
sbTrim  = trimCellsSleepWindow(sbCells,  Fs, winSpecFcn);
sbzTrim = trimCellsSleepWindow(sbzCells, Fs, winSpecFcn);

sb = struct();
sb.CBV.P_NE  = computeBasicFeats(cellsToMatrix(sbTrim.CBV.P_NE));
sb.CBV.P_ACh = computeBasicFeats(cellsToMatrix(sbTrim.CBV.P_ACh));
sb.GFP.P_NE  = computeBasicFeats(cellsToMatrix(sbTrim.GFP.P_NE));
sb.GFP.P_ACh = computeBasicFeats(cellsToMatrix(sbTrim.GFP.P_ACh));
if ~isempty(sbTrim.Pupil), sb.Pupil = computeBasicFeats(cellsToMatrix(sbTrim.Pupil)); end
if ~isempty(sbTrim.EMG),   sb.EMG   = computeBasicFeats(cellsToMatrix(sbTrim.EMG));   end
sb = addCombinedIfRequested(sb, cfg);
sb.baselineMeta = struct('CBV_P_NE',metaNE,'CBV_P_ACh',metaA,'GFP_P_NE',metaGN,'GFP_P_ACh',metaGA,'Pupil',metaP,'EMG',metaE,'sleepMeanSubtract',baselineMeta);
out.SingleBaseline = sb;

sbz = struct();
sbz.CBV.P_NE  = computeBasicFeats(cellsToMatrix(sbzTrim.CBV.P_NE));
sbz.CBV.P_ACh = computeBasicFeats(cellsToMatrix(sbzTrim.CBV.P_ACh));
sbz.GFP.P_NE  = computeBasicFeats(cellsToMatrix(sbzTrim.GFP.P_NE));
sbz.GFP.P_ACh = computeBasicFeats(cellsToMatrix(sbzTrim.GFP.P_ACh));
if ~isempty(sbzTrim.Pupil), sbz.Pupil = computeBasicFeats(cellsToMatrix(sbzTrim.Pupil)); end
if ~isempty(sbzTrim.EMG),   sbz.EMG   = computeBasicFeats(cellsToMatrix(sbzTrim.EMG));   end
sbz = addCombinedIfRequested(sbz, cfg);
sbz.baselineMeta = sb.baselineMeta;
out.SingleBaselineZ = sbz;

% compatibility aliases
out.BoutBL  = out.SingleBaseline;
out.RawFeats = sb;
end

function raw2 = applySingleBaselineToRaw(raw, bMeans)
raw2 = raw;

if isfield(raw,'CBV')
    if isfield(raw.CBV,'P_NE') && ~isempty(raw.CBV.P_NE)
        raw2.CBV.P_NE = subtractPerEventBaseline(raw.CBV.P_NE, bMeans.CBV.P_NE, []);
    end
    if isfield(raw.CBV,'P_ACh') && ~isempty(raw.CBV.P_ACh)
        raw2.CBV.P_ACh = subtractPerEventBaseline(raw.CBV.P_ACh, bMeans.CBV.P_ACh, []);
    end
end

if isfield(raw,'GFP')
    if isfield(raw.GFP,'P_NE') && ~isempty(raw.GFP.P_NE)
        raw2.GFP.P_NE = subtractPerEventBaseline(raw.GFP.P_NE, bMeans.GFP.P_NE, []);
    end
    if isfield(raw.GFP,'P_ACh') && ~isempty(raw.GFP.P_ACh)
        raw2.GFP.P_ACh = subtractPerEventBaseline(raw.GFP.P_ACh, bMeans.GFP.P_ACh, []);
    end
end

if isfield(raw,'Pupil') && ~isempty(raw.Pupil) && isfield(bMeans,'Pupil')
    raw2.Pupil = subtractPerEventBaseline(raw.Pupil, bMeans.Pupil, []);
end
if isfield(raw,'EMG') && ~isempty(raw.EMG) && isfield(bMeans,'EMG')
    raw2.EMG = subtractPerEventBaseline(raw.EMG, bMeans.EMG, []);
end
end

function raw2 = applySingleBaselineZToRaw(raw, bMeans, bStds)
raw2 = raw;

if isfield(raw,'CBV')
    if isfield(raw.CBV,'P_NE') && ~isempty(raw.CBV.P_NE)
        raw2.CBV.P_NE = subtractPerEventBaseline(raw.CBV.P_NE, bMeans.CBV.P_NE, bStds.CBV.P_NE);
    end
    if isfield(raw.CBV,'P_ACh') && ~isempty(raw.CBV.P_ACh)
        raw2.CBV.P_ACh = subtractPerEventBaseline(raw.CBV.P_ACh, bMeans.CBV.P_ACh, bStds.CBV.P_ACh);
    end
end

if isfield(raw,'GFP')
    if isfield(raw.GFP,'P_NE') && ~isempty(raw.GFP.P_NE)
        raw2.GFP.P_NE = subtractPerEventBaseline(raw.GFP.P_NE, bMeans.GFP.P_NE, bStds.GFP.P_NE);
    end
    if isfield(raw.GFP,'P_ACh') && ~isempty(raw.GFP.P_ACh)
        raw2.GFP.P_ACh = subtractPerEventBaseline(raw.GFP.P_ACh, bMeans.GFP.P_ACh, bStds.GFP.P_ACh);
    end
end

if isfield(raw,'Pupil') && ~isempty(raw.Pupil) && isfield(bMeans,'Pupil') && isfield(bStds,'Pupil')
    raw2.Pupil = subtractPerEventBaseline(raw.Pupil, bMeans.Pupil, bStds.Pupil);
end
if isfield(raw,'EMG') && ~isempty(raw.EMG) && isfield(bMeans,'EMG') && isfield(bStds,'EMG')
    raw2.EMG = subtractPerEventBaseline(raw.EMG, bMeans.EMG, bStds.EMG);
end
end

function raw2 = applyEventMeanSubtractToRaw(raw, cfg, event_baseline_subtract, Fs)
raw2 = raw;
relWin = cfg.eventMeanSubtractRelWin;

if isfield(raw,'CBV')
    if isfield(raw.CBV,'P_NE') && ~isempty(raw.CBV.P_NE)
        raw2.CBV.P_NE = event_baseline_subtract(raw.CBV.P_NE, Fs, relWin);
    end
    if isfield(raw.CBV,'P_ACh') && ~isempty(raw.CBV.P_ACh)
        raw2.CBV.P_ACh = event_baseline_subtract(raw.CBV.P_ACh, Fs, relWin);
    end
end

if isfield(raw,'GFP')
    if isfield(raw.GFP,'P_NE') && ~isempty(raw.GFP.P_NE)
        raw2.GFP.P_NE = event_baseline_subtract(raw.GFP.P_NE, Fs, relWin);
    end
    if isfield(raw.GFP,'P_ACh') && ~isempty(raw.GFP.P_ACh)
        raw2.GFP.P_ACh = event_baseline_subtract(raw.GFP.P_ACh, Fs, relWin);
    end
end

if isfield(raw,'Pupil') && ~isempty(raw.Pupil)
    raw2.Pupil = event_baseline_subtract(raw.Pupil, Fs, relWin);
end
if isfield(raw,'whiskerAngle') && ~isempty(raw.whiskerAngle)
    raw2.whiskerAngle = event_baseline_subtract(raw.whiskerAngle, Fs, relWin);
end
if isfield(raw,'forceSensor') && ~isempty(raw.forceSensor)
    raw2.forceSensor = event_baseline_subtract(raw.forceSensor, Fs, relWin);
end
if isfield(raw,'EMG') && ~isempty(raw.EMG)
    raw2.EMG = event_baseline_subtract(raw.EMG, Fs, relWin);
end

if isfield(raw,'cortical_LH') && ~isempty(raw.cortical_LH)
    flds = fieldnames(raw.cortical_LH);
    for k = 1:numel(flds)
        nm = flds{k};
        X = raw.cortical_LH.(nm);
        if ~isempty(X)
            raw2.cortical_LH.(nm) = event_baseline_subtract(X, Fs, relWin);
        end
    end
end
end

function feats = addFeatsForSignals_Windowed_Raw(feats, raw, cfg, compute_feats, eventKey, Fs)
% Same windowing as your other helpers, but assumes raw is already baseline-corrected.

if isfield(raw,'CBV')
    if isfield(raw.CBV,'P_NE') && ~isempty(raw.CBV.P_NE)
        cols = getEventFeatCols_Specific(cfg, eventKey, 'CBV', 'P_NE', size(raw.CBV.P_NE,2), Fs);
        feats.CBV.P_NE = compute_feats(windowEpochs(raw.CBV.P_NE, cols));
    end
    if isfield(raw.CBV,'P_ACh') && ~isempty(raw.CBV.P_ACh)
        cols = getEventFeatCols_Specific(cfg, eventKey, 'CBV', 'P_ACh', size(raw.CBV.P_ACh,2), Fs);
        feats.CBV.P_ACh = compute_feats(windowEpochs(raw.CBV.P_ACh, cols));
    end
end

if isfield(raw,'GFP')
    if isfield(raw.GFP,'P_NE') && ~isempty(raw.GFP.P_NE)
        cols = getEventFeatCols_Specific(cfg, eventKey, 'GFP', 'P_NE', size(raw.GFP.P_NE,2), Fs);
        feats.GFP.P_NE = compute_feats(windowEpochs(raw.GFP.P_NE, cols));
    end
    if isfield(raw.GFP,'P_ACh') && ~isempty(raw.GFP.P_ACh)
        cols = getEventFeatCols_Specific(cfg, eventKey, 'GFP', 'P_ACh', size(raw.GFP.P_ACh,2), Fs);
        feats.GFP.P_ACh = compute_feats(windowEpochs(raw.GFP.P_ACh, cols));
    end
end

if isfield(raw,'Pupil') && ~isempty(raw.Pupil)
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(raw.Pupil,2), Fs);
    feats.Pupil = compute_feats(windowEpochs(raw.Pupil, cols));
end
if isfield(raw,'whiskerAngle') && ~isempty(raw.whiskerAngle)
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(raw.whiskerAngle,2), Fs);
    feats.whiskerAngle = compute_feats(windowEpochs(raw.whiskerAngle, cols));
end
if isfield(raw,'forceSensor') && ~isempty(raw.forceSensor)
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(raw.forceSensor,2), Fs);
    feats.forceSensor = compute_feats(windowEpochs(raw.forceSensor, cols));
end
if isfield(raw,'EMG') && ~isempty(raw.EMG)
    cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(raw.EMG,2), Fs);
    feats.EMG = compute_feats(windowEpochs(raw.EMG, cols));
end

if isfield(raw,'cortical_LH') && ~isempty(raw.cortical_LH)
    feats.cortical_LH = struct();
    flds = fieldnames(raw.cortical_LH);
    for k = 1:numel(flds)
        nm = flds{k};
        X = raw.cortical_LH.(nm);
        if ~isempty(X)
            cols = getEventFeatCols_Specific(cfg, eventKey, 'OTHER', 'OTHER', size(X,2), Fs);
            feats.cortical_LH.(nm) = compute_feats(windowEpochs(X, cols));
        end
    end
end

feats = addCombinedIfRequested(feats, cfg);
end