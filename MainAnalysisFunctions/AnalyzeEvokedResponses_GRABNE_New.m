function [AnalysisResults] = AnalyzeEvokedResponses_GRABNE_New(animalID,rootFolder,AnalysisResults,firstHrs)
%________________________________________________________________________________________________________________________
%
% Purpose: Analyze stimulus-evoked, whisking-evoked, and movement-evoked responses.
%          Simple fixes:
%           - robust event selection across SxN / NxS
%           - stim mask built from solenoidName (+ remove pre-stim whisking using EventData.binWhiskerAngle.stim.data)
%           - remove whisk/movement events that overlap any stimulation window
%           - convert singles to doubles
%           - extract whisker angle and force sensor data when available
%________________________________________________________________________________________________________________________

%% Resolve data location
if firstHrs == "false"
    dataLocation = [rootFolder filesep animalID filesep 'CombinedImaging' filesep];
else
    dataLocation = [rootFolder filesep animalID filesep 'FirstHours' filesep];
end

%% Load required structures
cd(dataLocation)
eventDataFileStruct   = dir('*_EventData.mat');            load(eventDataFileStruct(1).name,   '-mat')  % EventData
manualBaselineStruct  = dir('*_ManualBaselineFileList.mat'); %#ok<NASGU> (kept for compatibility if used elsewhere)
if ~isempty(manualBaselineStruct); load(manualBaselineStruct(1).name,'-mat'); end
baselineDataStruct    = dir('*_RestingBaselines.mat');     %#ok<NASGU>
if ~isempty(baselineDataStruct);   load(baselineDataStruct(1).name,  '-mat'); end
allSpecStructFileStruct = dir('*_AllSpecStructB.mat');     load(allSpecStructFileStruct(1).name,'-mat') % AllSpecData

%% Criteria
WhiskCriteriaA.Fieldname = {'duration','duration','puffDistance'};
WhiskCriteriaA.Comparison = {'gt','lt','gt'};
WhiskCriteriaA.Value = {0.5,2,5};
WhiskCriteriaB.Fieldname = {'duration','duration','puffDistance'};
WhiskCriteriaB.Comparison = {'gt','lt','gt'};
WhiskCriteriaB.Value = {2,5,5};
WhiskCriteriaNames = {'ShortWhisks','IntermediateWhisks'}; % keep two, as in your current code

movementCriteriaA.Fieldname = {'duration','duration','puffDistance'};
movementCriteriaA.Comparison = {'gt','lt','gt'};
movementCriteriaA.Value = {2.5,5,5};
movementCriteriaNames = {'ShortMovement'};  % keep short only, as in your current code

StimCriteriaA.Value = {'LPadSol'}; StimCriteriaA.Fieldname = {'solenoidName'}; StimCriteriaA.Comparison = {'equal'};
StimCriteriaB.Value = {'RPadSol'}; StimCriteriaB.Fieldname = {'solenoidName'}; StimCriteriaB.Comparison = {'equal'};
StimCriteriaC.Value = {'AudSol'};  StimCriteriaC.Fieldname = {'solenoidName'}; StimCriteriaC.Comparison = {'equal'};
stimCriteriaNames = {'stimCriteriaA','stimCriteriaB','stimCriteriaC'};

%% Common numeric params from whisk (used for filtering/offsets)
% Use whisk node to define default rates; guard in case of vector
samplingRate_whisk = toScalar_(EventData.CBV.P_NE.whisk.samplingRate);
trialDuration_whisk = toScalar_(EventData.CBV.P_NE.whisk.trialDuration_sec);
epoch_whisk = EventData.CBV.P_NE.whisk.epoch;
timeVector_whisk = (0:(epoch_whisk.duration*samplingRate_whisk))/samplingRate_whisk - epoch_whisk.offset;
offset_whisk = epoch_whisk.offset;
specSamplingRate = 10; % fixed in original

%% ---------- Helper: build stim catalog for cross-exclusion ----------
% Build per-event stim table for easy overlap tests against whisk/movement
stimCat.fileIDs   = EventData.CBV.P_NE.stim.fileIDs;       % 240x1 cell
stimCat.eventTime = toDoubleVec_(EventData.CBV.P_NE.stim.eventTime);  % 240x1 double
stimCat.solenoid  = EventData.CBV.P_NE.stim.solenoidName;  % 240x1 cell

% For overlap checks we’ll treat any stim window as [t-0.5, t+0.5] sec (narrow TTL)
stimCat.winPre  = 0.5;
stimCat.winPost = 0.5;
%% ========================================
%  WHISKING-EVOKED (no stim overlap)
% ========================================
if firstHrs == "false"
    for bb = 1:numel(WhiskCriteriaNames)
        whiskCriteriaName = WhiskCriteriaNames{bb};
        if strcmp(whiskCriteriaName,'ShortWhisks')
            WhiskCriteria = WhiskCriteriaA;
        elseif strcmp(whiskCriteriaName,'IntermediateWhisks')
            WhiskCriteria = WhiskCriteriaB;
        else
            continue
        end

        % Filter over events (produces a logical mask per event)
        whiskLogical = logical(FilterEvents_FP_OPT(EventData.CBV.P_NE.whisk,WhiskCriteria));

        % --- Remove any whisk events that overlap a stimulus in same file ---
        whisk_fileIDs = EventData.CBV.P_NE.whisk.fileIDs(whiskLogical);
        whisk_times   = toDoubleVec_(EventData.CBV.P_NE.whisk.eventTime(whiskLogical));
        keepMask      = ~hasStimOverlap_(whisk_fileIDs, whisk_times, stimCat, 2, 15); % window [-2, +15] around whisk onset
        % Final mask (full length over all events)
        combMask = false(size(EventData.CBV.P_NE.whisk.eventTime));
        combMask(find(whiskLogical)) = keepMask; %#ok<FNDSB>

        % --- Pull data safely as SxM (robust to SxN or NxS) ---
        AChWhiskCBV = selectEvents_(EventData.CBV.P_ACh.whisk.NormData, combMask);
        NEWhiskCBV  = selectEvents_(EventData.CBV.P_NE.whisk.NormData,  combMask);
        AChWhiskGFP = selectEvents_(EventData.GFP.P_ACh.whisk.NormData, combMask);
        NEWhiskGFP  = selectEvents_(EventData.GFP.P_NE.whisk.NormData,  combMask);

        PupWhisk    = selectEvents_(EventData.Pupil.Diameter.whisk.NormData,             combMask);
        MUA_LH_W    = selectEvents_(EventData.cortical_LH.corticalPower.whisk.NormData,  combMask);
        Gam_LH_W    = selectEvents_(EventData.cortical_LH.gammaBandPower.whisk.NormData, combMask);

        % Optional: whisker angle & force if present
        WhiskAng_W  = pickIfExists_(EventData, {'binWhiskerAngle','whisk','data'}, combMask);
        Force_W     = pickIfExists_(EventData, {'ForceSensor','whisk','NormData'}, combMask);

        % IDs & times for windowing checks / spectrogram assembly
        allWhiskFileIDs  = EventData.CBV.P_NE.whisk.fileIDs(combMask);
        allWhiskEventTimes = toDoubleVec_(EventData.CBV.P_NE.whisk.eventTime(combMask));
        allWhiskDurations  = toDoubleVec_(EventData.CBV.P_NE.whisk.duration(combMask));

        % --- Process each event: filter & mean-subtract by first 2 s ---
        S  = size(NEWhiskCBV,1);
        Fs = samplingRate_whisk;
        preSamps = max(1, floor(offset_whisk*Fs));

        AChproc = zeros(size(AChWhiskCBV));  NEproc = zeros(size(NEWhiskCBV));
        AChGFPp = zeros(size(AChWhiskGFP));  NEGFPp = zeros(size(NEWhiskGFP));
        Pupilp  = zeros(size(PupWhisk));
        MUAp_LH = zeros(size(MUA_LH_W));     Gamp_LH = zeros(size(Gam_LH_W));

        for k = 1:size(NEWhiskCBV,2)
            AChproc(:,k) = sgolayfilt(AChWhiskCBV(:,k),3,9) - mean(AChWhiskCBV(1:preSamps,k));
            NEproc(:,k)  = sgolayfilt(NEWhiskCBV(:,k),3,9)  - mean(NEWhiskCBV(1:preSamps,k));
            AChGFPp(:,k) = sgolayfilt(AChWhiskGFP(:,k),3,9) - mean(AChWhiskGFP(1:preSamps,k));
            NEGFPp(:,k)  = sgolayfilt(NEWhiskGFP(:,k),3,9)  - mean(NEWhiskGFP(1:preSamps,k));
            Pupilp(:,k)  = sgolayfilt(PupWhisk(:,k),3,9)    - mean(PupWhisk(1:preSamps,k));
            MUAp_LH(:,k) = MUA_LH_W(:,k)  - mean(MUA_LH_W(1:preSamps,k));
            Gamp_LH(:,k) = Gam_LH_W(:,k)  - mean(Gam_LH_W(1:preSamps,k));
        end

        % Means / stds
        AChmeanCBV = mean(AChproc,2);  AChstdCBV = std(AChproc,0,2);
        NEmeanCBV  = mean(NEproc,2);   NEstdCBV  = std(NEproc,0,2);

        AChmeanGFP = mean(AChGFPp,2);  AChstdGFP = std(AChGFPp,0,2);
        NEmeanGFP  = mean(NEGFPp,2);   NEstdGFP  = std(NEGFPp,0,2);

        meanPupil  = mean(Pupilp,2);   stdPupil  = std(Pupilp,0,2);
        meanMUA_LH = mean(MUAp_LH,2)*100; stdMUA_LH = std(MUAp_LH,0,2)*100;
        meanGam_LH = mean(Gamp_LH,2)*100; stdGam_LH = std(Gamp_LH,0,2)*100;

        % ---- Spectrogram aggregation (LH) ----
        [msStimWhiskS_LH, F, T2] = averageSpec_(allWhiskFileIDs, allWhiskEventTimes, 2, 15, ...
            AllSpecData, 'cortical_LH', specSamplingRate);

        % ---- Save ----
        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).CBV.CBV = AChmeanCBV;
        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).CBV.CBVStD = AChstdCBV;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).CBV.CBV = NEmeanCBV;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).CBV.CBVStD = NEstdCBV;

        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).GFP.GFP = AChmeanGFP;
        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).GFP.GFPStD = AChstdGFP;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).GFP.GFP = NEmeanGFP;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).GFP.GFPStD = NEstdGFP;

        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).CBV.CBVRaw = AChproc;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).CBV.CBVRaw = NEproc;
        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).GFP.GFPRaw = AChGFPp;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).GFP.GFPRaw = NEGFPp;

        AnalysisResults.(animalID).Whisk.Pupil.(whiskCriteriaName).Diameter.Diameter = meanPupil;
        AnalysisResults.(animalID).Whisk.Pupil.(whiskCriteriaName).Diameter.DiameterStD = stdPupil;
        AnalysisResults.(animalID).Whisk.Pupil.(whiskCriteriaName).Diameter.DiameterRaw = Pupilp;

        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).MUA.corticalData = meanMUA_LH;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).MUA.corticalStD = stdMUA_LH;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).Gam.corticalData = meanGam_LH;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).Gam.corticalStD = stdGam_LH;

        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).timeVector = timeVector_whisk;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).LFP.corticalS_LH = msStimWhiskS_LH;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).LFP.T = T2;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).LFP.F = F;

        % Store raw angle / force if present
        if ~isempty(WhiskAng_W)
            AnalysisResults.(animalID).Whisk.WhiskerAngle.(whiskCriteriaName).Raw = WhiskAng_W;
        end
        if ~isempty(Force_W)
            AnalysisResults.(animalID).Whisk.ForceSensor.(whiskCriteriaName).Raw = Force_W;
        end
    end
end

%% ========================================
%  MOVEMENT-EVOKED (no stim overlap; whisk may co-occur)
% ========================================
if firstHrs == "false"
    % Use your "short" movement criteria only
    MovementCriteria = movementCriteriaA;
    moveLogical = logical(FilterEvents_FP_OPT(EventData.CBV.P_NE.movement,MovementCriteria));

    % Remove events overlapping any stim (window [-2,+15] around movement)
    mv_fileIDs = EventData.CBV.P_NE.movement.fileIDs(moveLogical);
    mv_times   = toDoubleVec_(EventData.CBV.P_NE.movement.eventTime(moveLogical));
    keepMask   = ~hasStimOverlap_(mv_fileIDs, mv_times, stimCat, 2, 15);

    combMask = false(size(EventData.CBV.P_NE.movement.eventTime));
    combMask(find(moveLogical)) = keepMask; %#ok<FNDSB>

    % Pull data SxM robustly
    AChMoveCBV = selectEvents_(EventData.CBV.P_ACh.movement.NormData, combMask);
    NEMoveCBV  = selectEvents_(EventData.CBV.P_NE.movement.NormData,  combMask);
    AChMoveGFP = selectEvents_(EventData.GFP.P_ACh.movement.NormData, combMask);
    NEMoveGFP  = selectEvents_(EventData.GFP.P_NE.movement.NormData,  combMask);

    PupMove    = selectEvents_(EventData.Pupil.Diameter.movement.NormData,             combMask);
    MUA_LH_M   = selectEvents_(EventData.cortical_LH.corticalPower.movement.NormData,  combMask);
    Gam_LH_M   = selectEvents_(EventData.cortical_LH.gammaBandPower.movement.NormData, combMask);

    % Optional: angle & force if present
    WhiskAng_M = pickIfExists_(EventData, {'binWhiskerAngle','movement','data'}, combMask);
    Force_M    = pickIfExists_(EventData, {'ForceSensor','movement','NormData'}, combMask);

    % FileIDs/times for spec assembly
    allMoveFileIDs   = EventData.CBV.P_NE.movement.fileIDs(combMask);
    allMoveEventTime = toDoubleVec_(EventData.CBV.P_NE.movement.eventTime(combMask));

    % Numeric params from movement node
    samplingRate_move = toScalar_(EventData.CBV.P_NE.movement.samplingRate);
    offset_move = EventData.CBV.P_NE.movement.epoch.offset;

    % Process (filter & subtract by first 2 s)
    Fs = samplingRate_move;
    preSamps = max(1, floor(offset_move*Fs));

    AChMp = zeros(size(AChMoveCBV)); NEMp = zeros(size(NEMoveCBV));
    AChGFp = zeros(size(AChMoveGFP)); NEGFp = zeros(size(NEMoveGFP));
    Pupilp = zeros(size(PupMove));
    MUAp_LH = zeros(size(MUA_LH_M)); Gamp_LH = zeros(size(Gam_LH_M));

    for k = 1:size(NEMoveCBV,2)
        AChMp(:,k)  = sgolayfilt(AChMoveCBV(:,k),3,9)  - mean(AChMoveCBV(1:preSamps,k));
        NEMp(:,k)   = sgolayfilt(NEMoveCBV(:,k),3,9)   - mean(NEMoveCBV(1:preSamps,k));
        AChGFp(:,k) = sgolayfilt(AChMoveGFP(:,k),3,9)  - mean(AChMoveGFP(1:preSamps,k));
        NEGFp(:,k)  = sgolayfilt(NEMoveGFP(:,k),3,9)   - mean(NEMoveGFP(1:preSamps,k));
        Pupilp(:,k) = sgolayfilt(PupMove(:,k),3,9)     - mean(PupMove(1:preSamps,k));
        MUAp_LH(:,k)= MUA_LH_M(:,k) - mean(MUA_LH_M(1:preSamps,k));
        Gamp_LH(:,k)= Gam_LH_M(:,k) - mean(Gam_LH_M(1:preSamps,k));
    end

    AChmeanCBV = mean(AChMp,2);  AChstdCBV = std(AChMp,0,2);
    NEmeanCBV  = mean(NEMp,2);   NEstdCBV  = std(NEMp,0,2);
    AChmeanGFP = mean(AChGFp,2); AChstdGFP = std(AChGFp,0,2);
    NEmeanGFP  = mean(NEGFp,2);  NEstdGFP  = std(NEGFp,0,2);

    meanPupil  = mean(Pupilp,2); stdPupil = std(Pupilp,0,2);
    meanMUA_LH = mean(MUAp_LH,2)*100; stdMUA_LH = std(MUAp_LH,0,2)*100;
    meanGam_LH = mean(Gamp_LH,2)*100; stdGam_LH = std(Gamp_LH,0,2)*100;

    % Spectrogram aggregation
    [msStimMoveS_LH, Fm, Tm] = averageSpec_(allMoveFileIDs, allMoveEventTime, 2, 15, ...
        AllSpecData, 'cortical_LH', specSamplingRate);

    % Save
    movementCriteriaName = movementCriteriaNames{1};

    AnalysisResults.(animalID).Movement.P_ACh.(movementCriteriaName).CBV.CBV = AChmeanCBV;
    AnalysisResults.(animalID).Movement.P_ACh.(movementCriteriaName).CBV.CBVStD = AChstdCBV;
    AnalysisResults.(animalID).Movement.P_NE.(movementCriteriaName).CBV.CBV = NEmeanCBV;
    AnalysisResults.(animalID).Movement.P_NE.(movementCriteriaName).CBV.CBVStD = NEstdCBV;

    AnalysisResults.(animalID).Movement.P_ACh.(movementCriteriaName).GFP.GFP = AChmeanGFP;
    AnalysisResults.(animalID).Movement.P_ACh.(movementCriteriaName).GFP.GFPStD = AChstdGFP;
    AnalysisResults.(animalID).Movement.P_NE.(movementCriteriaName).GFP.GFP = NEmeanGFP;
    AnalysisResults.(animalID).Movement.P_NE.(movementCriteriaName).GFP.GFPStD = NEstdGFP;

    AnalysisResults.(animalID).Movement.P_ACh.(movementCriteriaName).CBV.CBVRaw = AChMp;
    AnalysisResults.(animalID).Movement.P_NE.(movementCriteriaName).CBV.CBVRaw = NEMp;
    AnalysisResults.(animalID).Movement.P_ACh.(movementCriteriaName).GFP.GFPRaw = AChGFp;
    AnalysisResults.(animalID).Movement.P_NE.(movementCriteriaName).GFP.GFPRaw = NEGFp;

    AnalysisResults.(animalID).Movement.Pupil.(movementCriteriaName).Diameter.Diamter = meanPupil;
    AnalysisResults.(animalID).Movement.Pupil.(movementCriteriaName).Diameter.DiameterStD = stdPupil;
    AnalysisResults.(animalID).Movement.Pupil.(movementCriteriaName).Diameter.DiameterRaw = Pupilp;

    AnalysisResults.(animalID).Movement.cortical_LH.(movementCriteriaName).MUA.corticalData = meanMUA_LH;
    AnalysisResults.(animalID).Movement.cortical_LH.(movementCriteriaName).MUA.corticalStD = stdMUA_LH;
    AnalysisResults.(animalID).Movement.cortical_LH.(movementCriteriaName).Gam.corticalData = meanGam_LH;
    AnalysisResults.(animalID).Movement.cortical_LH.(movementCriteriaName).Gam.corticalStD = stdGam_LH;

    AnalysisResults.(animalID).Movement.cortical_LH.(movementCriteriaName).timeVector = ...
        (0:(EventData.CBV.P_NE.movement.epoch.duration*samplingRate_move))/samplingRate_move - offset_move;
    AnalysisResults.(animalID).Movement.cortical_LH.(movementCriteriaName).LFP.corticalS_LH = msStimMoveS_LH;
    AnalysisResults.(animalID).Movement.cortical_LH.(movementCriteriaName).LFP.T = Tm;
    AnalysisResults.(animalID).Movement.cortical_LH.(movementCriteriaName).LFP.F = Fm;

    if ~isempty(WhiskAng_M)
        AnalysisResults.(animalID).Movement.WhiskerAngle.(movementCriteriaName).Raw = WhiskAng_M;
    end
    if ~isempty(Force_M)
        AnalysisResults.(animalID).Movement.ForceSensor.(movementCriteriaName).Raw = Force_M;
    end
end
%}

%% =============================== Stimulus-evoked responses (no manual-times) ===============================
% Uses EventData.binWhiskerAngle.stim.data to remove events with whisking in last 2 s pre-onset.

stimCriteriaNames = {'stimCriteriaA','stimCriteriaB','stimCriteriaC'};
for gg = 1:numel(stimCriteriaNames)
    critName = stimCriteriaNames{gg};
    switch critName
        case 'stimCriteriaA', solenoid = 'LPadSol';
        case 'stimCriteriaB', solenoid = 'RPadSol';
        case 'stimCriteriaC', solenoid = 'AudSol';
        otherwise, continue
    end

    % ---------- Base node (for metadata/Fs/epoch) ----------
    baseNode = EventData.CBV.P_NE.stim;

    % samplingRate / epoch to doubles (use first if arrays/cells)
    Fs = baseNode.samplingRate;
    if iscell(Fs), Fs = Fs{1}; end
    if numel(Fs)>1, Fs = Fs(1); end
    Fs = double(Fs);
    if isempty(Fs) || ~isfinite(Fs) || Fs <= 0, Fs = 30; end

    epoch = baseNode.epoch;
    dur   = epoch.duration; if numel(dur)>1,   dur = dur(1);   end, dur   = double(dur);   if isempty(dur)   || ~isfinite(dur)   || dur<=0,   dur = 30; end
    offset= epoch.offset;   if numel(offset)>1, offset = offset(1); end, offset= double(offset); if isempty(offset)|| ~isfinite(offset), offset = 5;  end
    W_epoch = max(1, round(dur*Fs)+1);

    % context tag for printing
    ctx = sprintf('%s|%s', animalID, solenoid);
    fprintf('\n[DBG] ===== Stim pass: %s | Fs=%.3f, duration=%.3f, offset=%.3f, W_epoch=%d =====\n', ...
        ctx, Fs, dur, offset, W_epoch);

    % ---------- Step 1: select by solenoidName (N events) ----------
    N = numel(baseNode.solenoidName);
    stimMask = false(N,1);
    for i = 1:N
        s = baseNode.solenoidName{i};
        stimMask(i) = strcmpi(s, solenoid);
    end
    fprintf('[DBG] %s | initial events: %d, matched "%s": %d\n', ctx, N, solenoid, nnz(stimMask));

    % ---------- Step 2: remove pre-whisking (last 2 s) using binWhiskerAngle ----------
    selIdx = find(stimMask);
    fidSel = baseNode.fileIDs(selIdx);
    seq    = local_event_counts_by_file(fidSel);

    whiskBinMat = [];
    if isfield(EventData,'binWhiskerAngle') && isfield(EventData.binWhiskerAngle,'stim') ...
            && isfield(EventData.binWhiskerAngle.stim,'data')
        whiskBinMat = local_stack_by_filewalk_simple(EventData.binWhiskerAngle.stim, seq, Fs, epoch); % [nSel x W_epoch], single
    end
    dbg_(ctx,'whiskBinMat (pre-whisk mask source)', whiskBinMat)

    preWhiskAll = false(N,1);
    if ~isempty(whiskBinMat)
        tv = ((0:size(whiskBinMat,2)-1)/Fs) - offset;
        pre2s = tv >= -2 & tv < 0;
        preWhiskSel = any(whiskBinMat(:,pre2s) > 0, 2);
        preWhiskAll(selIdx) = preWhiskSel;
    end
    stimMask = stimMask & ~preWhiskAll;
    fprintf('[DBG] %s | after pre-whisk removal: %d events kept\n', ctx, nnz(stimMask));

    % Final selected events
    selIdx  = find(stimMask);
    if isempty(selIdx)
        AnalysisResults.(animalID).Stim.P_NE.(solenoid).count = 0;
        AnalysisResults.(animalID).Stim.cortical_LH.(solenoid).timeVector = ((0:W_epoch-1)/Fs) - offset;
        AnalysisResults.(animalID).Stim.(solenoid).Files = {};
        AnalysisResults.(animalID).Stim.(solenoid).EventTimes = [];
        fprintf('[DBG] %s | no events after filtering; wrote empty fields.\n', ctx);
        continue
    end
    fileIDs_sel = baseNode.fileIDs(selIdx);
    times_sel   = double(baseNode.eventTime(selIdx));
    seq         = local_event_counts_by_file(fileIDs_sel);

    % ---------- Step 3: stack signals then ENFORCE N×S with W_epoch ----------
    tmp = local_stack_by_filewalk_simple(EventData.CBV.P_NE.stim,  seq, Fs, epoch);
    dbg_(ctx,'NE.CBV stack (raw from stacker)', tmp);
    NEcbv  = ensureNxS_(tmp, W_epoch);
    dbg_(ctx,'NE.CBV after ensureNxS_', NEcbv);

    tmp = local_stack_by_filewalk_simple(EventData.CBV.P_ACh.stim, seq, Fs, epoch);
    dbg_(ctx,'ACh.CBV stack (raw from stacker)', tmp);
    AChcbv = ensureNxS_(tmp, W_epoch);
    dbg_(ctx,'ACh.CBV after ensureNxS_', AChcbv);

    tmp = local_stack_by_filewalk_simple(EventData.GFP.P_NE.stim,  seq, Fs, epoch);
    dbg_(ctx,'NE.GFP stack (raw from stacker)', tmp);
    NEgfp  = ensureNxS_(tmp, W_epoch);
    dbg_(ctx,'NE.GFP after ensureNxS_', NEgfp);

    tmp = local_stack_by_filewalk_simple(EventData.GFP.P_ACh.stim, seq, Fs, epoch);
    dbg_(ctx,'ACh.GFP stack (raw from stacker)', tmp);
    AChgfp = ensureNxS_(tmp, W_epoch);
    dbg_(ctx,'ACh.GFP after ensureNxS_', AChgfp);

    pupil  = [];
    if isfield(EventData,'Pupil')
        if isfield(EventData.Pupil,'zDiameter') && isfield(EventData.Pupil.zDiameter,'stim')
            tmp = local_stack_by_filewalk_simple(EventData.Pupil.zDiameter.stim, seq, Fs, epoch);
            dbg_(ctx,'Pupil.zDiameter stack (raw from stacker)', tmp);
            pupil = ensureNxS_(tmp, W_epoch);
            dbg_(ctx,'Pupil.zDiameter after ensureNxS_', pupil);
        elseif isfield(EventData.Pupil,'Diameter') && isfield(EventData.Pupil.Diameter,'stim')
            tmp = local_stack_by_filewalk_simple(EventData.Pupil.Diameter.stim,  seq, Fs, epoch);
            dbg_(ctx,'Pupil.Diameter stack (raw from stacker)', tmp);
            pupil = ensureNxS_(tmp, W_epoch);
            dbg_(ctx,'Pupil.Diameter after ensureNxS_', pupil);
        end
    end

    whiskA = [];
    if isfield(EventData,'whiskerAngle') && isfield(EventData.whiskerAngle,'stim')
        tmp = local_stack_by_filewalk_simple(EventData.whiskerAngle.stim, seq, Fs, epoch);
        dbg_(ctx,'whiskerAngle stack (raw from stacker)', tmp);
        whiskA = ensureNxS_(tmp, W_epoch);
        dbg_(ctx,'whiskerAngle after ensureNxS_', whiskA);
    end

    forceS = [];
    if isfield(EventData,'forceSensor') && isfield(EventData.forceSensor,'stim')
        tmp = local_stack_by_filewalk_simple(EventData.forceSensor.stim,  seq, Fs, epoch);
        dbg_(ctx,'forceSensor stack (raw from stacker)', tmp);
        forceS = ensureNxS_(tmp, W_epoch);
        dbg_(ctx,'forceSensor after ensureNxS_', forceS);
    end

    % time vector
    tvec = ((0:size(NEcbv,2)-1)/Fs) - offset;
    fprintf('[DBG] %s | timeVector length = %d (S), preBaseline cols = %d\n', ...
        ctx, numel(tvec), nnz(tvec >= -offset & tvec < 0));

    % ---------- Step 4: baseline subtraction ----------
    preMask = tvec >= -offset & tvec < 0;
    NEcbv  = local_baseline(NEcbv,  preMask);
    AChcbv = local_baseline(AChcbv, preMask);
    NEgfp  = local_baseline(NEgfp,  preMask);
    AChgfp = local_baseline(AChgfp, preMask);
    if ~isempty(pupil),  pupil  = local_baseline(pupil,  preMask); end
    if ~isempty(whiskA), whiskA = local_baseline(whiskA, preMask); end
    if ~isempty(forceS), forceS = local_baseline(forceS, preMask); end

    % ---------- Step 5: save into AnalysisResults ----------
    AnalysisResults.(animalID).Stim.P_NE.(solenoid).count = size(NEcbv,1);

    % CORRECTED: pass 'NE'/'ACh' (saveSig_ adds 'P_' internally)
    saveSig_('NE',  'CBV', NEcbv,animalID,solenoid);  dbg_(ctx,'SAVED NE.CBV Raw',  AnalysisResults.(animalID).Stim.P_NE.(solenoid).CBV.CBVRaw);
    saveSig_('ACh', 'CBV', AChcbv,animalID,solenoid); dbg_(ctx,'SAVED ACh.CBV Raw', AnalysisResults.(animalID).Stim.P_ACh.(solenoid).CBV.CBVRaw);
    saveSig_('NE',  'GFP', NEgfp,animalID,solenoid);  dbg_(ctx,'SAVED NE.GFP Raw',  AnalysisResults.(animalID).Stim.P_NE.(solenoid).GFP.GFPRaw);
    saveSig_('ACh', 'GFP', AChgfp,animalID,solenoid); dbg_(ctx,'SAVED ACh.GFP Raw', AnalysisResults.(animalID).Stim.P_ACh.(solenoid).GFP.GFPRaw);

    saveAux_('Pupil',        pupil,animalID,solenoid);        
    dbg_(ctx,'SAVED Pupil Raw',        AnalysisResults.(animalID).Stim.Pupil.(solenoid).Diameter.DiameterRaw);
    saveAux_('whiskerAngle', whiskA,animalID,solenoid);       dbg_(ctx,'SAVED whiskerAngle Raw', AnalysisResults.(animalID).Stim.WhiskerAngle.(solenoid).Raw);
    saveAux_('forceSensor',  forceS,animalID,solenoid);       dbg_(ctx,'SAVED forceSensor Raw',  AnalysisResults.(animalID).Stim.WhiskerAngle.(solenoid).forceSensor.forceSensorRaw);

    AnalysisResults.(animalID).Stim.cortical_LH.(solenoid).timeVector = tvec;
    AnalysisResults.(animalID).Stim.(solenoid).Files      = fileIDs_sel(:)';
    AnalysisResults.(animalID).Stim.(solenoid).EventTimes = times_sel(:)';

    fprintf('[DBG] %s | FINAL NE.CBV Raw size written: [%d x %d] (N×S)\n', ctx, size(NEcbv,1), size(NEcbv,2));
end

%% Save outputs
cd(rootFolder)

% save('AnalysisResults.mat','AnalysisResults','-v7.3')

end  % ======= end main function =======


%% ----------------- helpers -----------------
function X = toDouble_(X)
    if iscell(X); error('Expected numeric matrix, got cell.'); end
    if isa(X,'single'); X = double(X); end
end

function s = toScalar_(x)
    if iscell(x); x = x{1}; end
    x = double(x);
    if numel(x) > 1; x = x(1); end
    s = x;
end

function v = toDoubleVec_(x)
    if iscell(x); x = cell2mat(x); end
    v = double(x(:));
end

function out = selectEvents_(mat, mask)
    % Select events as SxM regardless of input orientation SxN or NxS.
    if iscell(mat), error('selectEvents_: input is cell. Flatten upstream to numeric SxN.'); end
    mat  = toDouble_(mat);
    mask = mask(:);
    m = numel(mask);
    if size(mat,2) == m
        out = mat(:, mask);           % S x M
    elseif size(mat,1) == m
        out = mat(mask, :).';         % NxS -> SxM
    else
        error('selectEvents_: mask length (%d) does not match mat size [%d %d]', m, size(mat,1), size(mat,2));
    end
end

function X = pickIfExists_(S, path, mask)
    % path like {'binWhiskerAngle','whisk','data'} or {'ForceSensor','stim','NormData'}
    try
        node = S.(path{1}).(path{2}).(path{3});
    catch
        X = []; return
    end
    if iscell(node)
        error('pickIfExists_: data at %s/%s/%s is a cell; flatten to numeric SxN first.', path{1},path{2},path{3});
    end
    X = selectEvents_(node, mask);
end

function tf = hasStimOverlap_(fileIDs, eventTimes, stimCat, preSec, postSec)
    % For each event (fileID, time), check if any stim in same file falls in [t-preSec, t+postSec].
    tf = false(size(eventTimes));
    for k = 1:numel(eventTimes)
        fid = fileIDs{k};
        t   = eventTimes(k);
        idx = strcmp(stimCat.fileIDs, fid);
        if any(idx)
            tStim = stimCat.eventTime(idx);
            tf(k) = any( tStim >= (t - preSec) & tStim <= (t + postSec) );
        end
    end
end

function [msSpec, F, T2] = averageSpec_(fileIDs, eventTimes, preWin, postWin, AllSpecData, hemiField, specFs)
    % Assemble mean-subtracted spectrogram about each event.
    % preWin seconds before, postWin after the preWin-aligned start.
    msSpec = [];
    F = []; T2 = (-preWin:(1/specFs):postWin);
    holdZ = [];
    for ee = 1:numel(fileIDs)
        whiskFileID = fileIDs{ee};
        whiskSpecDataFileID = [extractAnimal_(whiskFileID) '_' whiskFileID '_SpecDataB.mat']; %#ok<NASGU> (not needed, kept for compatibility)
        specField = hemiField; % 'cortical_LH'
        % Find matching file among AllSpecData.(specField).fileIDs
        match = [];
        for ff = 1:numel(AllSpecData.(specField).fileIDs)
            % Stored as full filename like 'Animal_date_time_..._SpecDataB.mat'
            if contains(AllSpecData.(specField).fileIDs{ff,1}, whiskFileID)
                match = ff; break
            end
        end
        if isempty(match), continue; end
        Sdat = AllSpecData.(specField).normS{match,1};
        F    = AllSpecData.(specField).F{match,1};
        T    = round(AllSpecData.(specField).T{match,1},1);

        evStart = round(eventTimes(ee) - preWin, 1);
        evEnd   = round(eventTimes(ee) + postWin, 1);
        iStart  = find(T == evStart, 1, 'first');
        iEnd    = find(T == evEnd,   1, 'last');
        if isempty(iStart) || isempty(iEnd) || iEnd < iStart, continue; end

        Svals = Sdat(:, iStart:iEnd);
        % mean-subtract by first 2 seconds prior to "zero"
        baseCols = max(1, round(2*specFs));
        base = mean(Svals(:, 1:baseCols), 2);
        holdZ = cat(3, holdZ, Svals - base);
    end
    if ~isempty(holdZ)
        msSpec = mean(holdZ, 3);
    else
        msSpec = [];
    end
end

function a = extractAnimal_(fileID)
    % best-effort extraction of animal prefix before first underscore in a fileID
    u = strfind(fileID, '_');
    if isempty(u), a = ''; else, a = fileID(1:u(1)-1); end
end
function seq = local_event_counts_by_file(fileIDs_sel)
% Build run-length counts per file (in encountered order).
fileIDs_sel = fileIDs_sel(:);
seq = struct('file', {}, 'n', {});
if isempty(fileIDs_sel), return, end
cur = fileIDs_sel{1}; cnt = 1;
for i = 2:numel(fileIDs_sel)
    if strcmp(fileIDs_sel{i}, cur)
        cnt = cnt + 1;
    else
        seq(end+1) = struct('file',cur,'n',cnt); %#ok<AGROW>
        cur = fileIDs_sel{i}; cnt = 1;
    end
end
seq(end+1) = struct('file',cur,'n',cnt);
end

function M = local_stack_by_filewalk_simple(node, seq, Fs, epoch)
% Build [nSel x W_epoch] in double by walking node.(data|NormData).
% Accepts:
%   - node.data OR node.NormData
%   - cell array (per-file) OR numeric array (all events)
%   - shapes [W x N], [N x W], [W x N x C], etc. (channels averaged)
%   - seq is run-length counts per file; if empty, take all events in order.

% ---------- Fs / duration / W_epoch ----------
if iscell(Fs), Fs = Fs{1}; end
if isempty(Fs), Fs = 30; end
Fs = double(Fs); if ~isfinite(Fs) || Fs <= 0, Fs = 30; end

dur = [];
if isstruct(epoch) && isfield(epoch,'duration'), dur = epoch.duration; end
if isempty(dur), dur = 30; end
dur = double(dur); if numel(dur) > 1, dur = dur(1); end
if ~isfinite(dur) || dur <= 0, dur = 30; end

W_epoch = max(1, round(dur*Fs) + 1);

% ---------- locate data field (data or NormData) ----------
if isfield(node,'data') && ~isempty(node.data)
    D = node.data;
elseif isfield(node,'NormData') && ~isempty(node.NormData)
    D = node.NormData;
else
    M = nan(0, W_epoch);   % nothing to stack
    return
end

% ---------- how many rows (trials) to preallocate? ----------
if nargin < 2 || isempty(seq)
    % No seq provided: we’ll just take ALL events from D
    nSel = [];  % infer from D after normalization
else
    nSel = double(sum([seq.n]));
end

% ---------- CASE A: cell array (per-file) ----------
if iscell(D)
    cells = D(:);
    if isempty(nSel)
        % infer nSel from total events across cells
        totN = 0;
        for ii = 1:numel(cells)
            if isempty(cells{ii}), continue, end
            X2 = normalize_to_WxN_(double(cells{ii}), W_epoch);
            totN = totN + size(X2,2);
        end
        nSel = totN;
    end
    M = nan(nSel, W_epoch);   % double

    rowPos = 1;
    if isempty(seq)
        % consume ALL events across cells in order
        for d = 1:numel(cells)
            if isempty(cells{d}), continue, end
            X2 = normalize_to_WxN_(double(cells{d}), W_epoch);  % [W x nE]
            take = size(X2,2);
            if take > 0
                M(rowPos:rowPos+take-1, :) = X2(:,1:take).';   % [take x W]
                rowPos = rowPos + take;
            end
        end
    else
        % consume events per seq (per-file run-lengths)
        d = 1; Fnode = numel(cells);
        for k = 1:numel(seq)
            need = seq(k).n;
            if need <= 0, continue, end

            if d > Fnode || isempty(cells{d})
                rowPos = rowPos + need;  % skip missing file
                d = d + 1;
                continue
            end
            X2 = normalize_to_WxN_(double(cells{d}), W_epoch);  % [W x nE]
            take = min(need, size(X2,2));
            if take > 0
                M(rowPos:rowPos+take-1, :) = X2(:,1:take).';    % [take x W]
            end
            rowPos = rowPos + need;
            d = d + 1;
        end
    end
    return
end

% ---------- CASE B: numeric array (all events in one array) ----------
if isnumeric(D)
    X2 = normalize_to_WxN_(double(D), W_epoch);    % [W x Nall]
    Nall = size(X2,2);
    if isempty(nSel)
        nSel = Nall;   % take all
        M = nan(nSel, W_epoch);
        M(:,:) = X2.'; % [Nall x W]
        return
    end
    M = nan(nSel, W_epoch);

    % walk by seq: slice consecutive events
    evPtr = 0;
    rowPos = 1;
    for k = 1:numel(seq)
        need = seq(k).n;
        if need <= 0, continue, end
        remaining = Nall - evPtr;
        take = min(need, remaining);
        if take > 0
            M(rowPos:rowPos+take-1, :) = X2(:, evPtr+(1:take)).';
            evPtr = evPtr + take;
        end
        rowPos = rowPos + need;
    end
    return
end

error('local_stack_by_filewalk_simple: node.(data|NormData) must be cell or numeric.');
end

% ===== helpers =====
function X2 = normalize_to_WxN_(X, W_epoch)
% Normalize X to [W_epoch x N] (double); average channels if present
sz = size(X); nd = ndims(X);
switch nd
    case 2
        if size(X,1) == W_epoch
            Xw = X;                    % [W x N]
        elseif size(X,2) == W_epoch
            Xw = X.';                  % [W x N]
        else
            % assume rows are W; width-fix later
            Xw = X;
        end
    otherwise
        % try [W x N x C]
        if size(X,1) == W_epoch
            if nd == 3
                Xw = mean(X,3,'omitnan');
            else
                s = size(X); tail = prod(s(3:end));
                Xw = mean(reshape(X, s(1), s(2), tail), 3, 'omitnan');
            end
        else
            % try to bring W to first dim
            if nd == 3 && size(X,2) == W_epoch
                Xp = permute(X,[2 1 3]);
            elseif nd == 3 && size(X,3) == W_epoch
                Xp = permute(X,[3 1 2]);
            else
                Xp = X;
            end
            if size(Xp,1) ~= W_epoch
                Xp = fix_width_nd_(Xp, W_epoch);
            end
            if ndims(Xp) == 3
                Xw = mean(Xp,3,'omitnan');
            else
                s = size(Xp);
                Xw = reshape(Xp, s(1), []);
            end
        end
end
% final width adjust
if size(Xw,1) ~= W_epoch
    Xw = fix_width_(Xw, W_epoch);
end
X2 = double(Xw);
end

function Xout = fix_width_(X, W_epoch)
% Pad/crop rows to W_epoch
if size(X,1) > W_epoch
    Xout = X(1:W_epoch, :);
else
    Xout = zeros(W_epoch, size(X,2));
    Xout(1:size(X,1), :) = X;
end
end

function Xout = fix_width_nd_(X, W_epoch)
% Pad/crop first dimension of N-D array to W_epoch
s = size(X);
if s(1) > W_epoch
    idx = repmat({':'},1,ndims(X)); idx{1} = 1:W_epoch;
    Xout = X(idx{:});
else
    s2 = s; s2(1) = W_epoch;
    Xout = zeros(s2);
    idx = repmat({':'},1,ndims(X)); idx{1} = 1:s(1);
    Xout(idx{:}) = X;
end
end


function Xb = local_baseline(X, preMask)
if isempty(X), Xb = X; return, end
mu = mean(X(:, preMask), 2, 'omitnan');
Xb = X - mu;
end

function saveSig_(probe, field, M,animalID,solenoid)
% Save Raw/Mean/Std under AnalysisResults.(animalID).Stim.(probe).(solenoid).(field)
    if isempty(M), return, end
    tgt = ['P_' probe];
    AnalysisResults.(animalID).Stim.(tgt).(solenoid).(field).Raw  = M;
    AnalysisResults.(animalID).Stim.(tgt).(solenoid).(field).Mean = mean(M,1,'omitnan');
    AnalysisResults.(animalID).Stim.(tgt).(solenoid).(field).Std  = std(M,0,1,'omitnan');
end

function saveAux_(name, M,animalID,solenoid)
% Save auxiliary signals similarly under AnalysisResults.(animalID).Stim.(solenoid).<name>
    if isempty(M), return, end
    AnalysisResults.(animalID).Stim.(solenoid).(name).Raw  = M;
    AnalysisResults.(animalID).Stim.(solenoid).(name).Mean = mean(M,1,'omitnan');
    AnalysisResults.(animalID).Stim.(solenoid).(name).Std  = std(M,0,1,'omitnan');
end

function M = ensureNxS_(X, W_epoch)
% Force 2-D matrix to [N x S] with S==W_epoch. If time is rows, transpose.
    if isempty(X), M = X; return, end
    X = double(X);
    if ndims(X) ~= 2
        error('ensureNxS_: expected 2-D matrix, got %d-D.', ndims(X));
    end
    [r,c] = size(X);
    fprintf('[DBG] ensureNxS_: in size=[%d %d], W_epoch=%d\n', r, c, W_epoch);
    if c == W_epoch
        M = X;             % already N x S
    elseif r == W_epoch
        M = X.';           % was S x N -> N x S
    else
        if abs(r - W_epoch) < abs(c - W_epoch)
            M = X.';       % treat rows as time
        else
            M = X;         % treat cols as time
        end
        if size(M,2) > W_epoch
            M = M(:,1:W_epoch);
        elseif size(M,2) < W_epoch
            M(:,end+1:W_epoch) = 0;
        end
    end
    fprintf('[DBG] ensureNxS_: out size=[%d %d]\n', size(M,1), size(M,2));
end

function dbg_(ctx,label,X)
% Lightweight size printer: ctx = 'animalID|solenoid'
    try
        if nargin < 3 || isempty(X)
            fprintf('[DBG] %s | %s: EMPTY\n', ctx, label);
            return
        end
        s = size(X);
        dims = sprintf('%dx', s); dims = dims(1:end-1);
        fprintf('[DBG] %s | %s: size=[%s], ndims=%d, class=%s, hint=%s\n', ...
            ctx, label, dims, ndims(X), class(X), orientation_hint_(X));
    catch ME
        fprintf('[DBG] %s | %s: <print error: %s>\n', ctx, label, ME.message);
    end
end

function h = orientation_hint_(X)
% Quick “which side is longer” hint to spot SxN vs NxS at a glance
    if ~ismatrix(X)
        h = 'nd>2'; return
    end
    [r,c] = size(X);
    if r == c, h = 'square';
    elseif r > c, h = 'rows>cols (likely N×S)';
    else, h = 'cols>rows (likely S×N)';
    end
end
