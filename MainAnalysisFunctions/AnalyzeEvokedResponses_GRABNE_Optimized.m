function [AnalysisResults] = AnalyzeEvokedResponses_GRABNE_Optimized(animalID,rootFolder,AnalysisResults,firstHrs)
%__________________________________________________________________________
% Purpose: Analyze stimulus-, whisker-, and movement-evoked responses.
%   - Uses ManualBaselineFileList.manualSelection.global.* directly
%   - Converts singles -> doubles
%   - Stim: remove trials with whisking in last 2 s pre-onset (binWhiskerAngle)
%   - Whisk/Movement: remove trials overlapping any stim window
%   - Extracts whiskerAngle and forceSensor (when available) for all
%   - FIX: per-event trialDuration & offset vectors handled to avoid
%     scalar-vs-vector logical issues
%__________________________________________________________________________

%% resolve data location
if firstHrs == "false"
    dataLocation = [rootFolder '\' animalID '\CombinedImaging\'];
else
    dataLocation = [rootFolder '\' animalID '\FirstHours\'];
end

%% load required files
cd(dataLocation)
eventDataFile = dir('*_EventData.mat');          load(eventDataFile(1).name,'-mat');               % EventData
manualBaselineFile = dir('*_ManualBaselineFileList.mat'); load(manualBaselineFile(1).name,'-mat'); % ManualBaselineFileList
baselineDataFile = dir('*_RestingBaselines.mat'); load(baselineDataFile(1).name,'-mat');           % RestingBaselines (unused here but loaded)
allSpecStructFile = dir('*_AllSpecStructB.mat');  load(allSpecStructFile(1).name,'-mat');          % AllSpecData

% Build “global” manual windows list (fileIDs/timeWindows)
GlobalNode = ManualBaselineFileList.manualSelection.global;
[globalFileIDs, globalWindows] = flattenGlobal_(GlobalNode);  % cellstr & Nx2 double

%% ---- Criteria (same names as your original) -----------------------------
WhiskCriteriaA.Fieldname = {'duration','duration','puffDistance'};
WhiskCriteriaA.Comparison = {'gt','lt','gt'};
WhiskCriteriaA.Value      = {0.5,2,5};

WhiskCriteriaB.Fieldname = {'duration','duration','puffDistance'};
WhiskCriteriaB.Comparison = {'gt','lt','gt'};
WhiskCriteriaB.Value      = {2,5,5};

WhiskCriteriaNames = {'ShortWhisks','IntermediateWhisks'};  % 'LongWhisks' omitted as in your code

movementCriteriaA.Fieldname = {'duration','duration','puffDistance'};
movementCriteriaA.Comparison = {'gt','lt','gt'};
movementCriteriaA.Value      = {2.5,5,5};
movementCriteriaNames = {'ShortMovement'};

StimCriteriaA.Value = {'LPadSol'};  StimCriteriaA.Fieldname = {'solenoidName'}; StimCriteriaA.Comparison = {'equal'};
StimCriteriaB.Value = {'RPadSol'};  StimCriteriaB.Fieldname = {'solenoidName'}; StimCriteriaB.Comparison = {'equal'};
StimCriteriaC.Value = {'AudSol'};   StimCriteriaC.Fieldname = {'solenoidName'}; StimCriteriaC.Comparison = {'equal'};
stimCriteriaNames = {'stimCriteriaA','stimCriteriaB','stimCriteriaC'};

%% ------------------------- WHISK ANALYSIS -------------------------------

% if firstHrs == "false"
    Fs_wh   = firstOf_(EventData.CBV.P_NE.whisk.samplingRate);
    specFs  = 10;
    timeVector = (0:(EventData.CBV.P_NE.whisk.epoch.duration*Fs_wh))/Fs_wh ...
                 - firstOf_(EventData.CBV.P_NE.whisk.epoch.offset);

    % Collect all stimulus windows to later exclude whisk events that overlap
    [allStimFileIDs_all, allStimTimes_all] = getStimFileTimes_(EventData);
    stimWin_all = [allStimTimes_all - 5, allStimTimes_all + 15];   % match your stim extraction window

    for bb = 1:length(WhiskCriteriaNames)
        whiskCriteriaName = WhiskCriteriaNames{bb};
        if strcmp(whiskCriteriaName,'ShortWhisks')
            WhiskCriteria = WhiskCriteriaA;
        else
            WhiskCriteria = WhiskCriteriaB;
        end

        whiskLogical = FilterEvents_FP_OPT(EventData.CBV.P_NE.whisk,WhiskCriteria);
        combMask = logical(whiskLogical(:));

        % Per-event trialDuration and offset (handle scalar or vector)
        td_all = toDouble_(EventData.CBV.P_NE.whisk.trialDuration_sec);
        of_all = toDouble_(EventData.CBV.P_NE.whisk.epoch.offset);
        td_ev  = perEventVec_(td_all, combMask);
        of_ev  = perEventVec_(of_all, combMask);

        % Core signals (SxN -> pick columns)
        AChWhiskCBV = toDouble_(pickCols_(EventData.CBV.P_ACh.whisk.NormData, combMask));
        NEWhiskCBV  = toDouble_(pickCols_(EventData.CBV.P_NE.whisk.NormData,  combMask));
        AChWhiskGFP = toDouble_(pickCols_(EventData.GFP.P_ACh.whisk.NormData, combMask));
        NEWhiskGFP  = toDouble_(pickCols_(EventData.GFP.P_NE.whisk.NormData,  combMask));

        WPupil      = toDouble_(pickCols_(EventData.Pupil.Diameter.whisk.NormData, combMask));
        WMUA_LH     = toDouble_(pickCols_(EventData.cortical_LH.corticalPower.whisk.NormData,     combMask));
        WGam_LH     = toDouble_(pickCols_(EventData.cortical_LH.gammaBandPower.whisk.NormData,    combMask));

        % Optional channels (whisker angle / force)
        WAngle_all  = tryPickWhiskAngle_(EventData,'whisk',combMask,'cols');
        WForce_all  = tryPickForce_(EventData,'whisk',combMask,'cols');

        % Meta (cells/vectors of length N)
        allWhiskFileIDs   = EventData.CBV.P_NE.whisk.fileIDs(combMask);
        allWhiskEventTime = toDouble_(EventData.CBV.P_NE.whisk.eventTime(combMask));
        allWhiskDur       = toDouble_(EventData.CBV.P_NE.whisk.duration(combMask));

        % Keep only events in manual “global” windows and inside [offset, trialDuration-offset]
        keepValid = makeValidMask_(allWhiskFileIDs, allWhiskEventTime, allWhiskDur, ...
                                   globalFileIDs, globalWindows, td_ev, of_ev);

        % Remove ANY event that overlaps ANY stimulus window in the same file
        keepNoStim = ~overlapsAnyStim_(allWhiskFileIDs, allWhiskEventTime, allWhiskDur, ...
                                       allStimFileIDs_all, stimWin_all);

        keep = keepValid & keepNoStim;

        % Now convert SxM -> MxS (events-as-rows) to match downstream usage
        [AChW, NEW]   = rowsFromCols_(AChWhiskCBV(:,keep), NEWhiskCBV(:,keep));
        [AChWG, NEWG] = rowsFromCols_(AChWhiskGFP(:,keep), NEWhiskGFP(:,keep));
        [WPup, WMUA, WGam] = rowsFromCols_(WPupil(:,keep), WMUA_LH(:,keep), WGam_LH(:,keep));
        [WAng, WForce]     = rowsFromCols_(WAngle_all(keep,:)', WForce_all(keep,:)');

        finalIDs   = allWhiskFileIDs(keep);
        finalTimes = allWhiskEventTime(keep);

        % Use a single offset (samples) from the first kept event; if of_ev varies,
        % the per-event preprocessing uses its own base length below.
        Fs = Fs_wh;

        % Preprocess (per-event baseline from first offset seconds)
        [AChprocWhiskCBVData, NEprocWhiskCBVData, ...
         AChprocWhiskGFPData, NEprocWhiskGFPData, ...
         procWhiskPupilData,  procWhiskCortMUAData_LH, procWhiskCortGamData_LH] = ...
            preprocessEpochs_perEventOffset_(AChW, NEW, AChWG, NEWG, WPup, WMUA, WGam, of_ev(keep), Fs);

        % Means/stds
        AChmeanWhiskCBVData = mean(AChprocWhiskCBVData,1);
        AChstdWhiskCBVData  = std(AChprocWhiskCBVData,0,1);
        NEmeanWhiskCBVData  = mean(NEprocWhiskCBVData,1);
        NEstdWhiskCBVData   = std(NEprocWhiskCBVData,0,1);

        AChmeanWhiskGFPData = mean(AChprocWhiskGFPData,1);
        AChstdWhiskGFPData  = std(AChprocWhiskGFPData,0,1);
        NEmeanWhiskGFPData  = mean(NEprocWhiskGFPData,1);
        NEstdWhiskGFPData   = std(NEprocWhiskGFPData,0,1);

        meanWhiskPupilData = mean(procWhiskPupilData,1);
        stdWhiskPupilData  = std(procWhiskPupilData,0,1);

        meanWhiskCortMUAData_LH = mean(procWhiskCortMUAData_LH,1)*100;
        stdWhiskCortMUAData_LH  = std(procWhiskCortMUAData_LH,0,1)*100;
        meanWhiskCortGamData_LH = mean(procWhiskCortGamData_LH,1)*100;
        stdWhiskCortGamData_LH  = std(procWhiskCortGamData_LH,0,1)*100;

        % Spectrograms for LH (as in your original)
        [msStimWhiskS_Vals_LH, F, T2] = buildMeanSubSpec_(finalIDs, finalTimes, ...
            -2, +13, specFs, 'cortical_LH', animalID, AllSpecData);

        % Save
        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).CBV.CBV     = AChmeanWhiskCBVData;
        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).CBV.CBVStD  = AChstdWhiskCBVData;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).CBV.CBV      = NEmeanWhiskCBVData;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).CBV.CBVStD   = NEstdWhiskCBVData;

        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).GFP.GFP     = AChmeanWhiskGFPData;
        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).GFP.GFPStD  = AChstdWhiskGFPData;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).GFP.GFP      = NEmeanWhiskGFPData;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).GFP.GFPStD   = NEstdWhiskGFPData;

        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).CBV.CBVRaw  = AChprocWhiskCBVData;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).CBV.CBVRaw   = NEprocWhiskCBVData;
        AnalysisResults.(animalID).Whisk.P_ACh.(whiskCriteriaName).GFP.GFPRaw  = AChprocWhiskGFPData;
        AnalysisResults.(animalID).Whisk.P_NE.(whiskCriteriaName).GFP.GFPRaw   = NEprocWhiskGFPData;

        AnalysisResults.(animalID).Whisk.Pupil.(whiskCriteriaName).Diameter.Diameter    = meanWhiskPupilData;
        AnalysisResults.(animalID).Whisk.Pupil.(whiskCriteriaName).Diameter.DiameterStD = stdWhiskPupilData;
        AnalysisResults.(animalID).Whisk.Pupil.(whiskCriteriaName).Diameter.DiameterRaw = procWhiskPupilData;

        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).MUA.corticalData = meanWhiskCortMUAData_LH;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).MUA.corticalStD  = stdWhiskCortMUAData_LH;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).Gam.corticalData = meanWhiskCortGamData_LH;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).Gam.corticalStD  = stdWhiskCortGamData_LH;

        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).timeVector     = timeVector;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).LFP.corticalS_LH = msStimWhiskS_Vals_LH;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).LFP.T = T2;
        AnalysisResults.(animalID).Whisk.cortical_LH.(whiskCriteriaName).LFP.F = F;

        % Save extracted whisker angle / force (means, stds, raws)
        if ~isempty(WAng)
            AnalysisResults.(animalID).Whisk.WhiskerAngle.(whiskCriteriaName).Raw = WAng;
            AnalysisResults.(animalID).Whisk.WhiskerAngle.(whiskCriteriaName).Mean = mean(WAng,1);
            AnalysisResults.(animalID).Whisk.WhiskerAngle.(whiskCriteriaName).Std  = std(WAng,0,1);
        end
        if ~isempty(WForce)
            AnalysisResults.(animalID).Whisk.Force.(whiskCriteriaName).Raw = WForce;
            AnalysisResults.(animalID).Whisk.Force.(whiskCriteriaName).Mean = mean(WForce,1);
            AnalysisResults.(animalID).Whisk.Force.(whiskCriteriaName).Std  = std(WForce,0,1);
        end
    end
% end
%}
%% ----------------------- MOVEMENT ANALYSIS ------------------------------

% if firstHrs == "false"
    Fs_mv   = firstOf_(EventData.CBV.P_NE.movement.samplingRate);
    specFs  = 10;
    timeVector = (0:(EventData.CBV.P_NE.movement.epoch.duration*Fs_mv))/Fs_mv ...
                 - firstOf_(EventData.CBV.P_NE.movement.epoch.offset);

    % Stim windows for exclusion (same file, any overlap)
    [allStimFileIDs_all, allStimTimes_all] = getStimFileTimes_(EventData);
    stimWin_all = [allStimTimes_all - 5, allStimTimes_all + 15];

    for bb = 1:length(movementCriteriaNames)
        movementCriteriaName = movementCriteriaNames{bb};
        MovementCriteria = movementCriteriaA;  % as in your original

        % Logical over *events* (N_total x 1)
        movementLogical = FilterEvents_FP_OPT(EventData.CBV.P_NE.movement, MovementCriteria);
        combMask = logical(movementLogical(:));

        % Per-event trialDuration and offset (handle scalar or vector; subset by mask)
        td_all = toDouble_(EventData.CBV.P_NE.movement.trialDuration_sec);
        of_all = toDouble_(EventData.CBV.P_NE.movement.epoch.offset);
        td_ev  = perEventVec_(td_all, combMask);
        of_ev  = perEventVec_(of_all, combMask);

        % ---------------- Core signals (SxN) -> pick *columns* with mask
        AChMoveCBV_col = toDouble_(pickCols_(EventData.CBV.P_ACh.movement.NormData, combMask));
        NEMoveCBV_col  = toDouble_(pickCols_(EventData.CBV.P_NE.movement.NormData,  combMask));
        AChMoveGFP_col = toDouble_(pickCols_(EventData.GFP.P_ACh.movement.NormData, combMask));
        NEMoveGFP_col  = toDouble_(pickCols_(EventData.GFP.P_NE.movement.NormData,  combMask));

        MPupil_col     = toDouble_(pickCols_(EventData.Pupil.Diameter.movement.NormData, combMask));
        MMUA_LH_col    = toDouble_(pickCols_(EventData.cortical_LH.corticalPower.movement.NormData,   combMask));
        MGam_LH_col    = toDouble_(pickCols_(EventData.cortical_LH.gammaBandPower.movement.NormData,  combMask));

        % Optional channels (whisker angle / force) — movement data also SxN; use 'cols'
        MAngle_all = tryPickWhiskAngle_(EventData, 'movement', combMask, 'cols');  % returns NxS
        MForce_all = tryPickForce_(EventData,      'movement', combMask, 'cols');  % returns NxS

        % ---------------- Meta for the *masked* events
        allMoveFileIDs   = EventData.CBV.P_NE.movement.fileIDs(combMask);
        allMoveEventTime = toDouble_(EventData.CBV.P_NE.movement.eventTime(combMask));
        allMoveDur       = toDouble_(EventData.CBV.P_NE.movement.duration(combMask));

        % Keep only events inside manual global windows & [offset, trialDur-offset]
        keepValid = makeValidMask_(allMoveFileIDs, allMoveEventTime, allMoveDur, ...
                                   globalFileIDs, globalWindows, td_ev, of_ev);

        % Remove events overlapping any stimulus window in same file
        keepNoStim = ~overlapsAnyStim_(allMoveFileIDs, allMoveEventTime, allMoveDur, ...
                                       allStimFileIDs_all, stimWin_all);

        keep = keepValid & keepNoStim;

        % ---------------- Convert SxM -> MxS (events-as-rows), then apply 'keep'
        [AChMoveCBV, NEMoveCBV, AChMoveGFP, NEMoveGFP, MPupil, MMUA_LH, MGam_LH] = ...
            rowsFromCols_(AChMoveCBV_col, NEMoveCBV_col, AChMoveGFP_col, NEMoveGFP_col, MPupil_col, MMUA_LH_col, MGam_LH_col);

        AChMoveCBV = AChMoveCBV(keep,:);  NEMoveCBV  = NEMoveCBV(keep,:);
        AChMoveGFP = AChMoveGFP(keep,:);  NEMoveGFP  = NEMoveGFP(keep,:);
        MPupil     = MPupil(keep,:);      MMUA_LH    = MMUA_LH(keep,:);
        MGam_LH    = MGam_LH(keep,:);

        % Angle/Force are already NxS; just apply the same keep
        MAngle = MAngle_all(keep,:);      
        MForce = MForce_all(keep,:);

        finalIDs   = allMoveFileIDs(keep);
        finalTimes = allMoveEventTime(keep);

        % Use per-event offset for baseline (aligned to 'keep')
        of_kept = of_ev(keep);

        % ---------------- Preprocess (per-event baseline; SG filter for CBV/GFP/Pupil)
        [AChprocMoveCBVData, NEmoveCBVData, ...
         AChprocMoveGFPData, NEmoveGFPData, ...
         procMovePupilData,  procMoveMUA_LH,  procMoveGam_LH] = ...
            preprocessEpochs_perEventOffset_(AChMoveCBV, NEMoveCBV, AChMoveGFP, NEMoveGFP, MPupil, MMUA_LH, MGam_LH, of_kept, Fs_mv);

        % ---------------- Means/stds
        AChmeanMoveCBVData = mean(AChprocMoveCBVData,1);
        AChstdMoveCBVData  = std(AChprocMoveCBVData,0,1);
        NEmeanMoveCBVData  = mean(NEmoveCBVData,1);
        NEstdMoveCBVData   = std(NEmoveCBVData,0,1);

        AChmeanMoveGFPData = mean(AChprocMoveGFPData,1);
        AChstdMoveGFPData  = std(AChprocMoveGFPData,0,1);
        NEmeanMoveGFPData  = mean(NEmoveGFPData,1);
        NEstdMoveGFPData   = std(NEmoveGFPData,0,1);

        meanMovePupilData = mean(procMovePupilData,1);
        stdMovePupilData  = std(procMovePupilData,0,1);

        meanMoveMUA_LH = mean(procMoveMUA_LH,1)*100;
        stdMoveMUA_LH  = std(procMoveMUA_LH,0,1)*100;
        meanMoveGam_LH = mean(procMoveGam_LH,1)*100;
        stdMoveGam_LH  = std(procMoveGam_LH,0,1)*100;

        % ---------------- Spectrogram (LH), same windowing as whisk (−2 to +13 s)
        [msStimMoveS_Vals_LH, F, T2] = buildMeanSubSpec_(finalIDs, finalTimes, ...
            -2, +13, specFs, 'cortical_LH', animalID, AllSpecData);

        % ---------------- Save
        name = movementCriteriaName;
        AnalysisResults.(animalID).Movement.P_ACh.(name).CBV.CBV     = AChmeanMoveCBVData;
        AnalysisResults.(animalID).Movement.P_ACh.(name).CBV.CBVStD  = AChstdMoveCBVData;
        AnalysisResults.(animalID).Movement.P_NE.(name).CBV.CBV      = NEmeanMoveCBVData;
        AnalysisResults.(animalID).Movement.P_NE.(name).CBV.CBVStD   = NEstdMoveCBVData;

        AnalysisResults.(animalID).Movement.P_ACh.(name).GFP.GFP     = AChmeanMoveGFPData;
        AnalysisResults.(animalID).Movement.P_ACh.(name).GFP.GFPStD  = AChstdMoveGFPData;
        AnalysisResults.(animalID).Movement.P_NE.(name).GFP.GFP      = NEmeanMoveGFPData;
        AnalysisResults.(animalID).Movement.P_NE.(name).GFP.GFPStD   = NEstdMoveGFPData;

        AnalysisResults.(animalID).Movement.P_ACh.(name).CBV.CBVRaw  = AChprocMoveCBVData;
        AnalysisResults.(animalID).Movement.P_NE.(name).CBV.CBVRaw   = NEmoveCBVData;
        AnalysisResults.(animalID).Movement.P_ACh.(name).GFP.GFPRaw  = AChprocMoveGFPData;
        AnalysisResults.(animalID).Movement.P_NE.(name).GFP.GFPRaw   = NEmoveGFPData;

        AnalysisResults.(animalID).Movement.Pupil.(name).Diameter.Diamter     = meanMovePupilData;
        AnalysisResults.(animalID).Movement.Pupil.(name).Diameter.DiameterStD = stdMovePupilData;
        AnalysisResults.(animalID).Movement.Pupil.(name).Diameter.DiameterRaw = procMovePupilData;

        AnalysisResults.(animalID).Movement.cortical_LH.(name).MUA.corticalData = meanMoveMUA_LH;
        AnalysisResults.(animalID).Movement.cortical_LH.(name).MUA.corticalStD  = stdMoveMUA_LH;
        AnalysisResults.(animalID).Movement.cortical_LH.(name).Gam.corticalData = meanMoveGam_LH;
        AnalysisResults.(animalID).Movement.cortical_LH.(name).Gam.corticalStD  = stdMoveGam_LH;

        AnalysisResults.(animalID).Movement.cortical_LH.(name).timeVector       = timeVector;
        AnalysisResults.(animalID).Movement.cortical_LH.(name).LFP.corticalS_LH = msStimMoveS_Vals_LH;
        AnalysisResults.(animalID).Movement.cortical_LH.(name).LFP.T = T2;
        AnalysisResults.(animalID).Movement.cortical_LH.(name).LFP.F = F;

        % Save extracted whisker angle / force
        if ~isempty(MAngle)
            AnalysisResults.(animalID).Movement.WhiskerAngle.(name).Raw  = MAngle;
            AnalysisResults.(animalID).Movement.WhiskerAngle.(name).Mean = mean(MAngle,1);
            AnalysisResults.(animalID).Movement.WhiskerAngle.(name).Std  = std(MAngle,0,1);
        end
        if ~isempty(MForce)
            AnalysisResults.(animalID).Movement.Force.(name).Raw  = MForce;
            AnalysisResults.(animalID).Movement.Force.(name).Mean = mean(MForce,1);
            AnalysisResults.(animalID).Movement.Force.(name).Std  = std(MForce,0,1);
        end
    end
% end

%}
%% ----------------------- STIMULUS ANALYSIS ------------------------------
if firstHrs == "true" || firstHrs == "false"
    Fs_st   = firstOf_(EventData.CBV.P_NE.stim.samplingRate);
    specFs  = 10;
    timeVector = (0:(EventData.CBV.P_NE.stim.epoch.duration*Fs_st))/Fs_st ...
                 - firstOf_(EventData.CBV.P_NE.stim.epoch.offset);

    % Whisker angle for stim (required for pre-stim whisking rejection)
    [StimAngle_all, stimAngleSR] = getStimWhiskAngle_(EventData);  % (NxS) and SR (best guess)

    for gg = 1:length(stimCriteriaNames)
        stimCriteriaName = stimCriteriaNames{gg};
        if strcmp(stimCriteriaName,'stimCriteriaA')
            StimCriteria = StimCriteriaA; solenoid = 'LPadSol';
        elseif strcmp(stimCriteriaName,'stimCriteriaB')
            StimCriteria = StimCriteriaB; solenoid = 'RPadSol';
        else
            StimCriteria = StimCriteriaC; solenoid = 'AudSol';
        end

        allStimFilter = FilterEvents_IOS(EventData.CBV.P_NE.stim,StimCriteria);  % logical over events (rows)

        % Per-event trialDuration and offset
        td_all = toDouble_(EventData.CBV.P_NE.stim.trialDuration_sec);
        of_all = toDouble_(EventData.CBV.P_NE.stim.epoch.offset);
        td_ev  = perEventVec_(td_all, allStimFilter);
        of_ev  = perEventVec_(of_all, allStimFilter);

        AChStimCBV = toDouble_(EventData.CBV.P_ACh.stim.NormData(allStimFilter,:));
        NEStimCBV  = toDouble_(EventData.CBV.P_NE.stim.NormData(allStimFilter,:));
        AChStimGFP = toDouble_(EventData.GFP.P_ACh.stim.NormData(allStimFilter,:));
        NEStimGFP  = toDouble_(EventData.GFP.P_NE.stim.NormData(allStimFilter,:));
        SPupil     = toDouble_(EventData.Pupil.Diameter.stim.NormData(allStimFilter,:));
        SMUA_LH    = toDouble_(EventData.cortical_LH.corticalPower.stim.NormData(allStimFilter,:));
        SGam_LH    = toDouble_(EventData.cortical_LH.gammaBandPower.stim.NormData(allStimFilter,:));

        % Optional: force sensor & whisker angle for stim
        SAngle      = tryCutRows_(StimAngle_all, allStimFilter);        % NxS if available
        SForce      = tryPickForce_(EventData,'stim',allStimFilter,'rows');

        % Meta
        allStimFileIDs   = EventData.CBV.P_NE.stim.fileIDs(allStimFilter,:);
        allStimEventTime = toDouble_(EventData.CBV.P_NE.stim.eventTime(allStimFilter,:));
        allStimDurations = ones(length(allStimEventTime),1);

        % Keep only events in manual “global” windows and inside [offset, trialDuration-offset]
        keepValid = makeValidMask_(allStimFileIDs, allStimEventTime, allStimDurations, ...
                                   globalFileIDs, globalWindows, td_ev, of_ev);

        % Remove stim with whisking in the last 2 s pre-onset (use StimAngle)
        keepQuiet = keepQuietPreStim_(SAngle, stimAngleSR, 2);  % logical per event

        keep = keepValid & keepQuiet;

        % Apply keep (rows)
        AChStimCBV = AChStimCBV(keep,:); NEStimCBV = NEStimCBV(keep,:);
        AChStimGFP = AChStimGFP(keep,:); NEStimGFP = NEStimGFP(keep,:);
        SPupil     = SPupil(keep,:);     SMUA_LH   = SMUA_LH(keep,:);
        SGam_LH    = SGam_LH(keep,:);
        SAngle     = SAngle(keep,:);     SForce    = SForce(keep,:);
        finalIDs   = allStimFileIDs(keep); finalTimes = allStimEventTime(keep);

        % Preprocess (per-event baseline)
        [AChprocStimCBVData, NEprocStimCBVData, ...
         AChprocStimGFPData, NEprocStimGFPData, ...
         procStimPupilData,  procStimMUA_LH,  procStimGam_LH] = ...
            preprocessEpochs_perEventOffset_(AChStimCBV, NEStimCBV, AChStimGFP, NEStimGFP, SPupil, SMUA_LH, SGam_LH, of_ev(keep), Fs_st);

        % Means/stds
        AChmeanStimCBVData = mean(AChprocStimCBVData,1);
        AChstdStimCBVData  = std(AChprocStimCBVData,0,1);
        NEmeanStimCBVData  = mean(NEprocStimCBVData,1);
        NEstdStimCBVData   = std(NEprocStimCBVData,0,1);

        AChmeanStimGFPData = mean(AChprocStimGFPData,1);
        AChstdStimGFPData  = std(AChprocStimGFPData,0,1);
        NEmeanStimGFPData  = mean(NEprocStimGFPData,1);
        NEstdStimGFPData   = std(NEprocStimGFPData,0,1);

        meanStimPupilData = mean(procStimPupilData,1);
        stdStimPupilData  = std(procStimPupilData,0,1);

        meanStimMUA_LH = mean(procStimMUA_LH,1)*100;
        stdStimMUA_LH  = std(procStimMUA_LH,0,1)*100;
        meanStimGam_LH = mean(procStimGam_LH,1)*100;
        stdStimGam_LH  = std(procStimGam_LH,0,1)*100;

        [msStimCortS_Vals_LH, F, T2] = buildMeanSubSpec_(finalIDs, finalTimes, ...
            -5, +15, specFs, 'cortical_LH', animalID, AllSpecData);

        % Save
        AnalysisResults.(animalID).Stim.P_NE.(solenoid).count = size(procStimMUA_LH,1);

        AnalysisResults.(animalID).Stim.P_ACh.(solenoid).CBV.CBV     = AChmeanStimCBVData;
        AnalysisResults.(animalID).Stim.P_ACh.(solenoid).CBV.CBVStD  = AChstdStimCBVData;
        AnalysisResults.(animalID).Stim.P_NE.(solenoid).CBV.CBV      = NEmeanStimCBVData;
        AnalysisResults.(animalID).Stim.P_NE.(solenoid).CBV.CBVStD   = NEstdStimCBVData;

        AnalysisResults.(animalID).Stim.P_ACh.(solenoid).GFP.GFP     = AChmeanStimGFPData;
        AnalysisResults.(animalID).Stim.P_ACh.(solenoid).GFP.GFPStD  = AChstdStimGFPData;
        AnalysisResults.(animalID).Stim.P_NE.(solenoid).GFP.GFP      = NEmeanStimGFPData;
        AnalysisResults.(animalID).Stim.P_NE.(solenoid).GFP.GFPStD   = NEstdStimGFPData;

        AnalysisResults.(animalID).Stim.P_ACh.(solenoid).CBV.CBVRaw  = AChprocStimCBVData;
        AnalysisResults.(animalID).Stim.P_NE.(solenoid).CBV.CBVRaw   = NEprocStimCBVData;
        AnalysisResults.(animalID).Stim.P_ACh.(solenoid).GFP.GFPRaw  = AChprocStimGFPData;
        AnalysisResults.(animalID).Stim.P_NE.(solenoid).GFP.GFPRaw   = NEprocStimGFPData;

        AnalysisResults.(animalID).Stim.Pupil.(solenoid).Diameter.Diameter    = meanStimPupilData;
        AnalysisResults.(animalID).Stim.Pupil.(solenoid).Diameter.DiameterStD = stdStimPupilData;
        AnalysisResults.(animalID).Stim.Pupil.(solenoid).Diameter.DiameterRaw = procStimPupilData;

        AnalysisResults.(animalID).Stim.cortical_LH.(solenoid).MUA.corticalData = meanStimMUA_LH;
        AnalysisResults.(animalID).Stim.cortical_LH.(solenoid).MUA.corticalStD  = stdStimMUA_LH;
        AnalysisResults.(animalID).Stim.cortical_LH.(solenoid).Gam.corticalData = meanStimGam_LH;
        AnalysisResults.(animalID).Stim.cortical_LH.(solenoid).Gam.corticalStD  = stdStimGam_LH;

        AnalysisResults.(animalID).Stim.cortical_LH.(solenoid).timeVector       = timeVector;
        AnalysisResults.(animalID).Stim.cortical_LH.(solenoid).LFP.corticalS_LH = msStimCortS_Vals_LH;
        AnalysisResults.(animalID).Stim.cortical_LH.(solenoid).LFP.T = T2;
        AnalysisResults.(animalID).Stim.cortical_LH.(solenoid).LFP.F = F;

        % Save extracted whisker angle / force
        if ~isempty(SAngle)
            AnalysisResults.(animalID).Stim.WhiskerAngle.(solenoid).Raw = SAngle;
            AnalysisResults.(animalID).Stim.WhiskerAngle.(solenoid).Mean = mean(SAngle,1);
            AnalysisResults.(animalID).Stim.WhiskerAngle.(solenoid).Std  = std(SAngle,0,1);
        end
        if ~isempty(SForce)
            AnalysisResults.(animalID).Stim.Force.(solenoid).Raw = SForce;
            AnalysisResults.(animalID).Stim.Force.(solenoid).Mean = mean(SForce,1);
            AnalysisResults.(animalID).Stim.Force.(solenoid).Std  = std(SForce,0,1);
        end
    end
end

%% SAVE
cd(rootFolder)
if firstHrs == "false"
    save('AnalysisResults.mat','AnalysisResults','-v7.3')
else
    AnalysisResults_firstHrs = AnalysisResults;
    save('AnalysisResults_firstHrs','AnalysisResults_firstHrs','-v7.3')
end

end % ---- end main function ----


%% ====================== Local helpers (simple/robust) ====================

function x = firstOf_(x)
    x = toDouble_(x);
    if numel(x) > 1, x = x(1); end
end

function X = toDouble_(X)
    if isa(X,'single'), X = double(X); end
    if iscell(X)
        for k=1:numel(X)
            if isa(X{k},'single'), X{k} = double(X{k}); end
        end
    end
end

function vec = perEventVec_(val, mask)
% Return a per-event vector aligned to a logical mask on events.
% If val is scalar -> replicate; if vector-sized to all events -> subset.
    mask = logical(mask(:));
    if isscalar(val)
        vec = repmat(double(val), sum(mask), 1);
    else
        v = toDouble_(val(:));
        if numel(v) ~= numel(mask)
            % Fallback: if dimensions mismatch, use first element replicated
            vec = repmat(double(v(1)), sum(mask), 1);
        else
            vec = v(mask);
        end
    end
end

function Y = pickCols_(X, mask)
% X is SxN (events in columns), mask is Nx1
    if size(X,2) ~= numel(mask)
        error('pickCols_: mask length (%d) does not match size(X,2) (%d).',numel(mask),size(X,2));
    end
    Y = X(:,mask);
end

function Y = pickRows_(X, mask)
% X is NxS (events in rows), mask is Nx1
    if size(X,1) ~= numel(mask)
        error('pickRows_: mask length (%d) does not match size(X,1) (%d).',numel(mask),size(X,1));
    end
    Y = X(mask,:);
end

function [A,B,varargout] = rowsFromCols_(Acol, Bcol, varargin)
% Convert SxM -> MxS for a pair (and any number of extra) inputs
    A = Acol.'; B = Bcol.';
    varargout = cell(size(varargin));
    for i=1:numel(varargin)
        varargout{i} = varargin{i}.';
    end
end

function [fileIDs_all, windows_all] = flattenGlobal_(GlobalNode)
% Concatenate all days under .manualSelection.global.*
    dayNames = fieldnames(GlobalNode);
    fileIDs_all = {};
    windows_all = [];
    for i=1:numel(dayNames)
        dayNode = GlobalNode.(dayNames{i});
        if isfield(dayNode,'fileIDs') && isfield(dayNode,'timeWindows')
            fids = dayNode.fileIDs;
            tw   = toDouble_(dayNode.timeWindows);
            if ischar(fids), fids = cellstr(fids); end
            if iscolumn(fids), fids = fids; else, fids = fids(:); end
            fileIDs_all = [fileIDs_all; fids]; %#ok<AGROW>
            windows_all = [windows_all; tw];    %#ok<AGROW>
        end
    end
end

function keep = makeValidMask_(fileIDs, eventTimes, durations, gFileIDs, gWindows, trialDur_ev, offset_ev)
% Keep event if:
%   - event in [offset(i), trialDur_ev(i) - offset(i)]
%   - [start,end] fully contained in ANY matching manual window for same fileID
    N = numel(eventTimes);
    keep = false(N,1);
    for i=1:N
        st = eventTimes(i); en = st + durations(i);
        off = offset_ev(min(i,end));        % per-event offset
        tdl = trialDur_ev(min(i,end));      % per-event trial duration

        if ~(st >= off && en <= (tdl - off))
            keep(i) = false; continue
        end
        fid = fileIDs{i};
        matchIdx = strcmp(fid, gFileIDs);
        if ~any(matchIdx)
            keep(i) = false; continue
        end
        tw = gWindows(matchIdx,:);  % Kx2
        keep(i) = any( st >= tw(:,1) & en <= tw(:,2) );
    end
end

function bad = overlapsAnyStim_(fileIDs, eventTimes, durations, stimFileIDs, stimWindows)
% For whisk/movement: exclude any event overlapping ANY stim window in the SAME file
    N = numel(eventTimes);
    bad = false(N,1);
    for i=1:N
        fid = fileIDs{i};
        st  = eventTimes(i) - 2;  % whisk/move window starts 2 s before
        en  = st + 15;            % total 15 s after start
        sMask = strcmp(fid, stimFileIDs);
        if ~any(sMask), continue; end
        sW = stimWindows(sMask,:);  % Kx2
        bad(i) = any( (st <= sW(:,2)) & (en >= sW(:,1)) );
    end
end

function [stimFileIDs, stimTimes] = getStimFileTimes_(EventData)
% All stim fileIDs/times (no filtering)
    stimFileIDs = EventData.CBV.P_NE.stim.fileIDs(:);
    stimTimes   = toDouble_(EventData.CBV.P_NE.stim.eventTime(:));
end

function [procAChCBV, procNECBV, procAChGFP, procNEGFP, procPupil, procMUA, procGam] = ...
    preprocessEpochs_perEventOffset_(AChCBV, NECBV, AChGFP, NEGFP, Pupil, MUA, Gam, offsetVec, Fs)
% Mean-subtract from first 'offset(i)' seconds per-event; Savitzky-Golay for CBV/GFP/Pupil
    AChCBV = toDouble_(AChCBV); NECBV = toDouble_(NECBV);
    AChGFP = toDouble_(AChGFP); NEGFP = toDouble_(NEGFP);
    Pupil  = toDouble_(Pupil);  MUA   = toDouble_(MUA);
    Gam    = toDouble_(Gam);
    offsetVec = toDouble_(offsetVec(:));
    filt = @(x) sgolayfilt(x,3,9);

    nEvt = size(AChCBV,1);
    procAChCBV = zeros(size(AChCBV)); procNECBV = zeros(size(NECBV));
    procAChGFP = zeros(size(AChGFP)); procNEGFP = zeros(size(NEGFP));
    procPupil  = zeros(size(Pupil));
    procMUA    = zeros(size(MUA));     procGam  = zeros(size(Gam));

    for i=1:nEvt
        nSampBase = max(1, round(offsetVec(min(i,end))*Fs));
        procAChCBV(i,:) = filt(AChCBV(i,:)) - mean(AChCBV(i,1:nSampBase));
        procNECBV(i,:)  = filt(NECBV(i,:))  - mean(NECBV(i,1:nSampBase));
        procAChGFP(i,:) = filt(AChGFP(i,:)) - mean(AChGFP(i,1:nSampBase));
        procNEGFP(i,:)  = filt(NEGFP(i,:))  - mean(NEGFP(i,1:nSampBase));
        procPupil(i,:)  = filt(Pupil(i,:))  - mean(Pupil(i,1:nSampBase));

        procMUA(i,:)    = MUA(i,:) - mean(MUA(i,1:nSampBase));
        procGam(i,:)    = Gam(i,:) - mean(Gam(i,1:nSampBase));
    end
end

function [msSpec, F, T2] = buildMeanSubSpec_(finalIDs, finalTimes, pre, post, specFs, hemiField, animalID, AllSpecData)
% Build mean-subtracted spectrogram average for a set of events
    msList = [];
    for ee = 1:numel(finalIDs)
        whiskFileID = finalIDs{ee};
        specDataFileID = [animalID '_' whiskFileID '_SpecDataB.mat'];
        S = []; F = []; T = [];
        for ff = 1:length(AllSpecData.(hemiField).fileIDs)
            if strcmp(AllSpecData.(hemiField).fileIDs{ff}, specDataFileID)
                S = AllSpecData.(hemiField).normS{ff};
                F = AllSpecData.(hemiField).F{ff};
                T = round(AllSpecData.(hemiField).T{ff},1);
                break
            end
        end
        if isempty(S), continue, end
        startIdx = find(T == round(finalTimes(ee)+pre,1), 1, 'first');
        endIdx   = find(T == round(finalTimes(ee)+post,1), 1, 'last');
        if isempty(startIdx) || isempty(endIdx) || endIdx <= startIdx, continue, end
        Sseg = S(:, startIdx:endIdx);
        msList = cat(3, msList, Sseg);
    end
    if isempty(msList)
        msSpec = []; F = []; T2 = [];
        return
    end
    meanS = mean(msList,3);
    base  = mean(meanS(:, 1:round((abs(pre))*specFs*0.75)), 2);  % ~first 1.5 s of pre
    msSpec = meanS - base .* ones(size(meanS));
    T2 = pre:(1/specFs):post;
end

function W = tryPickWhiskAngle_(EventData, kind, mask, orient)
% EventData.binWhiskerAngle.<kind>.data
    W = [];
    if ~isfield(EventData,'binWhiskerAngle') || ~isfield(EventData.binWhiskerAngle,kind)
        return
    end
    src = EventData.binWhiskerAngle.(kind);
    if ~isfield(src,'data') || isempty(src.data)
        return
    end
    X = toDouble_(src.data);
    mask = logical(mask(:));
    if strcmp(orient,'cols')
        if size(X,2) ~= numel(mask), return, end
        W = (X(:,mask)).';  % return NxS (events-as-rows)
    else
        if size(X,1) ~= numel(mask), return, end
        W = X(mask,:);      % already NxS
    end
end

function [W, sr] = getStimWhiskAngle_(EventData)
% Return NxS and sampling rate if present; else sr=10 (fallback)
    W = []; sr = 10;
    if isfield(EventData,'binWhiskerAngle') && isfield(EventData.binWhiskerAngle,'stim')
        S = EventData.binWhiskerAngle.stim;
        if isfield(S,'data') && ~isempty(S.data)
            W = toDouble_(S.data);
            if isfield(S,'samplingRate') && ~isempty(S.samplingRate)
                sr = double(S.samplingRate(1));
            end
        end
    end
end

function keep = keepQuietPreStim_(SAngle, sr, preSeconds)
% SAngle: NxS (events rows). True if last 'preSeconds' before t=0 are QUIET.
% Metric: std of angle in that segment <= 2.0 degrees
    if isempty(SAngle), keep = true(size(SAngle,1),1); return, end
    segLen = max(1, round(preSeconds*sr));
    N = size(SAngle,1);
    keep = true(N,1);
    for i=1:N
        x = SAngle(i,:);
        if numel(x) < segLen
            keep(i) = true; continue
        end
        seg = x(end-segLen+1:end);
        keep(i) = std(seg) <= 2.0;
    end
end

function F = tryPickForce_(EventData, kind, mask, orient)
% Try both .NormData and .data under EventData.forceSensor.(kind)
    F = [];
    if ~isfield(EventData,'forceSensor') || ~isfield(EventData.forceSensor,kind)
        return
    end
    src = EventData.forceSensor.(kind);
    if isfield(src,'NormData') && ~isempty(src.NormData)
        X = toDouble_(src.NormData);
    elseif isfield(src,'data') && ~isempty(src.data)
        X = toDouble_(src.data);
    else
        return
    end
    mask = logical(mask(:));
    if strcmp(orient,'cols')
        if size(X,2) ~= numel(mask), return, end
        F = (X(:,mask)).';
    else
        if size(X,1) ~= numel(mask), return, end
        F = X(mask,:);
    end
end

function S = tryCutRows_(X, mask)
% For preloaded NxS arrays (e.g., stim whisker angle) apply rows mask
    S = X;
    if isempty(X), return, end
    mask = logical(mask(:));
    if size(X,1) ~= numel(mask)
        S = [];
        return
    end
    S = X(mask,:);
end
