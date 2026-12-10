function [AnalysisResults] = CC_Transitions(sourceDir, animalID,saveFigs,rootFolder,AnalysisResults)
% PURPOSE Fresh CaMKIIa calculation with separate read-only input and output paths.
% INPUT sourceDir (CombinedImaging), followed by original arguments below.
% OUTPUT original numerical structure; blocks 1-4 are saved by the runner.
% SOURCE MainScriptAnalysis/AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline.m (original unchanged).
% SAFETY sourceDir is read only; rootFolder/output working directory is in tests.
% Output is managed by the caller; no source writes.
originalDirectory=pwd; directoryCleanup=onCleanup(@()cd(originalDirectory)); %#ok<NASGU>
% AnalyzeTransitionalAverages_FP_GRABNE_baseline
%
% Transition-triggered averages for GRAB-NE / GRAB-ACh + CBV + behavior.
% Uses ProcData.data signals (NOT NormData).
%
% KEY FEATURE: Flexible baseline modes + robust bout-specific baseline with fail-safes.
%
% CALL (as you do):
%   AnalysisResults = AnalyzeTransitionalAverages_FP_GRABNE_baseline(animalID,saveFigs,rootFolder,AnalysisResults)
%
% OUTPUT FIELDS (compatible with your Fig4 plotting code):
%   AnalysisResults.(animalID).Transitions.(tr).AChGFPRaw, NEGFPRaw, AChCBVRaw, NECBVRaw
%   plus means: GRAB_NE, GRAB_ACh, NE_CBV, ACh_CBV, whisk, force, EMG, etc.
%
% BASELINE MODES (edit cfg.normMode below):
%   "boutOnly"  : subtract ONLY bout baseline (pre-NREM Awake)    [your current request]
%   "dayOnly"   : subtract ONLY day baseline from RestingBaselines
%   "day+bout"  : subtract day baseline then bout baseline
%   "event"     : original event-specific baseline windows (AwakeRelNREM / NREMRelREM)
%   "none"      : no baseline subtraction at all (raw ProcData.data)
%
% Bout baseline definition:
%   - Find most recent Awake->NREM onset (label 1->2) BEFORE the trial in the SAME file.
%   - Baseline window relative to that NREM onset: cfg.boutAwakeRelNREM (e.g., [-30 -20]).
%   - Validate window is Awake-labeled; if not, search for nearest Awake run before onset.
%   - If still not found, fallback to resting_fallback_window() (quiet/no stim).
%   - Last resort: use window just before trial start.

%% ===================== USER CONFIG (EDIT THESE) =====================
cfg = struct();

% Choose baseline mode:
cfg.normMode = "singlebaseline";  
% cfg.normMode = "dayOnly";
% cfg.normMode = "day+bout";
% cfg.normMode = "event";
% cfg.normMode = "none";
% cfg.normMode = "boutOnly";

% Bout baseline window relative to NREM onset (seconds):
% Example [-30 -20] = 30s to 20s before NREM onset (10s window, Awake).
cfg.boutAwakeRelNREM = [-30, -20];

% How far back to search for an Awake segment (if the primary window isn't Awake), seconds:
cfg.boutSearchMaxSec = 120;

% If we cannot find a valid bout baseline, use a last-resort pre-trial window:
cfg.lastResortRelTrial = [-30, -20];

% Toggle pupil baseline subtraction behavior (optional)
cfg.pupilSubtractBaseline = true;

% ===== If cfg.normMode == "event", use these event baseline windows (seconds) =====
BASELINE = struct();
BASELINE.AwakeRelNREM      = [-32, -30];
BASELINE.NREMRelREM        = [-12, -10];
BASELINE.FallbackAfterNREM = [+30, +32];
BASELINE.FallbackAfterREM  = [+30, +32];

% ===== Resting-window constraints for fallback (quiet/no stim) =====
REST = struct();
REST.max_active_frac  = 0.05;
REST.search_step_s    = 5;
REST.search_max_s     = 120;
REST.stim_field_hints = {'solenoid','solenoids','LPadSol','RPadSol','AudSol','OptoStim','opto'};

% ===== Misc =====
Fs     = 30;      % timeseries sampling rate
specFs = 10;      % spectrogram rate

%% ===================== PATHS / TRANSITIONS =====================
dataLocation = sourceDir;
transitions  = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

cd(dataLocation);

% validate normMode
cfg.normMode = lower(string(cfg.normMode));
if cfg.normMode == "daybout", cfg.normMode = "day+bout"; end
validModes = ["singlebaseline","boutonly","dayonly","day+bout","event","none"];
if ~any(cfg.normMode == validModes)
    warning('Unknown cfg.normMode "%s". Using "boutOnly".', cfg.normMode);
    cfg.normMode = "boutonly";
end

% Single-baseline mode uses manually selected day baseline, not RestingBaselines
SingleBaselineFile = fullfile(dataLocation, [animalID '_SingleBaseline.mat']);

% Model files needed for TrainingData/labels
modelDataFileStruct = dir('*_ModelData.mat');
modelDataFile = {modelDataFileStruct.name}';
modelDataFileIDs = char(modelDataFile);
if isempty(modelDataFileIDs)
    warning('%s: No *_ModelData.mat files found in %s', animalID, dataLocation);
    return
end

%% --------- Load label tables (5 s bins) ----------
for a = 1:size(modelDataFileIDs,1)
    modelDataFileID = modelDataFileIDs(a,:);
    mdlIdx = strfind(modelDataFileID,'_');
    trainDataFileID = [modelDataFileID(1:mdlIdx(end)) 'TrainingData.mat'];
    if a == 1
        load(trainDataFileID)   % trainingTable
        binsPerFile = size(trainingTable,1);
        joinedTable = trainingTable;
        joinedFileList = repmat({modelDataFileID}, binsPerFile, 1);
    else
        load(trainDataFileID)
        joinedTable = vertcat(joinedTable, trainingTable);
        joinedFileList = vertcat(joinedFileList, repmat({modelDataFileID}, size(trainingTable,1), 1));
    end
end
labelsCell = table2cell(joinedTable(:,end));

% Map labels to codes: 1=AWAKE(Not Sleep), 2=NREM, 3=REM
labelNum = zeros(length(labelsCell),1);
for i = 1:length(labelsCell)
    s = labelsCell{i};
    if strcmp(s,'Not Sleep')
        labelNum(i)=1;
    elseif strcmp(s,'NREM Sleep')
        labelNum(i)=2;
    elseif strcmp(s,'REM Sleep')
        labelNum(i)=3;
    end
end

fileIDs = unique(joinedFileList,'stable');
fileLabels = reshape(labelNum, binsPerFile, size(modelDataFileIDs,1))';  % rows: files, cols: 5-s bins

%% --------- Find transition indices via 12-bin patterns (30 s + 30 s) ----------
data = struct();
for d = 1:length(transitions)
    tr = transitions{d};
    switch tr
        case 'AWAKEtoNREM', pat = [ones(1,6), 2*ones(1,6)];
        case 'NREMtoAWAKE', pat = [2*ones(1,6), ones(1,6)];
        case 'NREMtoREM',   pat = [2*ones(1,6), 3*ones(1,6)];
        case 'REMtoAWAKE',  pat = [3*ones(1,6), ones(1,6)];
    end

    idx = 1;
    for f = 1:length(fileIDs)
        fileID = fileIDs{f,1};
        L = fileLabels(f,:);
        hits = strfind(L, pat);
        for k = 1:numel(hits)
            data.(tr).files{idx,1}    = fileID;
            data.(tr).startInd(idx,1) = hits(k);   % first bin of the 12-bin window
            data.(tr).fileRow(idx,1)  = f;         % row to re-reference labels
            idx = idx + 1;
        end
    end
end

% keep only transitions that exist
transitionList = fieldnames(data);
transitions = intersect(transitions, transitionList);

%% ===================== EXTRACT / BASELINE / STORE TRIALS =====================
cachedProcID='';
for d = 1:length(transitions)
    tr = transitions{d};
    if ~isfield(data,tr), continue; end

    iq = 1;
    for i = 1:length(data.(tr).files)
        file     = data.(tr).files{i,1};
        startBin = data.(tr).startInd(i,1);
        frow     = data.(tr).fileRow(i,1);

        % conservative guard for typical 52-min sessions (624 bins of 5s)
        if startBin <= 1 || startBin >= (size(fileLabels,2) - 12), continue; end

        [animalID2,fileDate,fileID] = CC_FileInfo(file); %#ok<ASGLU>
        strDay = ConvertDate_FP(fileDate);

        procID = [animalID '_' fileID '_ProcData.mat'];
        specID = [animalID '_' fileID '_SpecDataB.mat'];
        if ~isfile(procID) || ~isfile(specID), continue; end

        % Reuse only the immediately preceding recording; preserve trial order.
        if ~strcmp(cachedProcID,procID)
            load(procID) %#ok<LOAD>
            load(specID) %#ok<LOAD>
            cachedProcID=procID;
        end

        if ~isfield(ProcData.data,'stimulations') || ~isfield(ProcData.data.stimulations,'OptoStim') || ~isempty(ProcData.data.stimulations.OptoStim), continue; end
        % 60 s window around transition boundary
        startTime = (startBin - 1)*5;    % sec
        endTime   = startTime + 60;      % sec
        idx0 = startTime*Fs + 1;
        idx1 = endTime*Fs;

        % Guard against short files
        Nsig = numel(ProcData.data.GFP.P_NE);
        if idx1 > Nsig || idx0 < 1, continue; end

        % ===== Spectrogram slice =====
        Tspec = round(SpecData.cortical_LH.T,1);
        F = SpecData.cortical_LH.F;
        S = SpecData.cortical_LH.normS;
        s0 = find(Tspec == startTime,1);
        s1 = find(Tspec == endTime,1,'last');
        if isempty(s0) || isempty(s1) || s1 <= s0
            continue
        end
        cortSpec = S(:, s0+1:s1);
        T_short  = Tspec(1:size(cortSpec,2));

        % ===== Filters =====
        [z1,p1,k1] = butter(4,10/(Fs/2),'low');
        [sos1,g1]  = zp2sos(z1,p1,k1);

        % ===== Behavioral =====
        whisk = ProcData.data.whiskerAngle(idx0:idx1);
        force = ProcData.data.forceSensor(idx0:idx1);
        EMG   = ProcData.data.EMG.emg(idx0:idx1);

        binForce = ProcData.data.binForceSensor(idx0:idx1);
        binWhisk = ProcData.data.binWhiskerAngle(idx0:idx1);

        filtWhisk = filtfilt(sos1,g1,whisk);
        filtForce = filtfilt(sos1,g1,force);

        % ===== Continuous signals (RAW from ProcData.data) =====
        ACh_CBV_raw = ProcData.data.CBV.P_ACh;
        NE_CBV_raw  = ProcData.data.CBV.P_NE;
        GA_raw      = ProcData.data.GFP.P_ACh;
        GN_raw      = ProcData.data.GFP.P_NE;

        % ===== Manual single baseline by day =====
        [sb, sbMeta] = loadSingleBaselineForDay(SingleBaselineFile, strDay);

        ACh_CBV_full = ACh_CBV_raw;
        NE_CBV_full  = NE_CBV_raw;
        GA_full      = GA_raw;
        GN_full      = GN_raw;

        % ===== First baseline: single baseline by day =====
        if sb.found
            ACh_CBV_full_sb = ACh_CBV_full - sb.CBV.P_ACh.mean;
            NE_CBV_full_sb  = NE_CBV_full  - sb.CBV.P_NE.mean;
            GA_full_sb      = GA_full      - sb.GFP.P_ACh.mean;
            GN_full_sb      = GN_full      - sb.GFP.P_NE.mean;

            if isfinite(sb.CBV.P_ACh.std) && sb.CBV.P_ACh.std > 0
                ACh_CBV_full_z = (ACh_CBV_full - sb.CBV.P_ACh.mean) ./ sb.CBV.P_ACh.std;
            else
                ACh_CBV_full_z = nan(size(ACh_CBV_full));
            end
            if isfinite(sb.CBV.P_NE.std) && sb.CBV.P_NE.std > 0
                NE_CBV_full_z = (NE_CBV_full - sb.CBV.P_NE.mean) ./ sb.CBV.P_NE.std;
            else
                NE_CBV_full_z = nan(size(NE_CBV_full));
            end
            if isfinite(sb.GFP.P_ACh.std) && sb.GFP.P_ACh.std > 0
                GA_full_z = (GA_full - sb.GFP.P_ACh.mean) ./ sb.GFP.P_ACh.std;
            else
                GA_full_z = nan(size(GA_full));
            end
            if isfinite(sb.GFP.P_NE.std) && sb.GFP.P_NE.std > 0
                GN_full_z = (GN_full - sb.GFP.P_NE.mean) ./ sb.GFP.P_NE.std;
            else
                GN_full_z = nan(size(GN_full));
            end
        else
            ACh_CBV_full_sb = ACh_CBV_full;
            NE_CBV_full_sb  = NE_CBV_full;
            GA_full_sb      = GA_full;
            GN_full_sb      = GN_full;

            ACh_CBV_full_z = nan(size(ACh_CBV_full));
            NE_CBV_full_z  = nan(size(NE_CBV_full));
            GA_full_z      = nan(size(GA_full));
            GN_full_z      = nan(size(GN_full));
        end

        % Windowed extracts after single-baseline
        ACh_CBV_win_sb = ACh_CBV_full_sb(idx0:idx1);
        NE_CBV_win_sb  = NE_CBV_full_sb(idx0:idx1);
        GA_win_sb      = GA_full_sb(idx0:idx1);
        GN_win_sb      = GN_full_sb(idx0:idx1);

        ACh_CBV_win_z = ACh_CBV_full_z(idx0:idx1);
        NE_CBV_win_z  = NE_CBV_full_z(idx0:idx1);
        GA_win_z      = GA_full_z(idx0:idx1);
        GN_win_z      = GN_full_z(idx0:idx1);

        % ===== Anchors / ends in bins/seconds =====
        L = fileLabels(frow,:);
        [anchor_bin, sleep_end_bin, rem_on_bin] = anchors_for_transition(tr, startBin, L);
        anchor_sec    = bin2sec_safe(anchor_bin);
        sleep_end_sec = bin2sec_safe(sleep_end_bin);
        rem_on_sec    = bin2sec_safe(rem_on_bin);

        % ===== Second baseline: bout-style baseline relative to NREM onset =====
        % Primary target is [-30 -20] s before NREM onset; if unavailable,
        % use existing fallback logic (including end-of-bout fallback).
        [b0_sec,b1_sec,bmeta] = bout_awake_baseline_window(L, startBin, cfg, REST, ProcData, sleep_end_sec, BASELINE, Fs);

        % Last-resort fallback if baseline window is still invalid
        if ~isfinite(b0_sec) || ~isfinite(b1_sec) || b1_sec <= b0_sec
            b0_sec = max(startTime + cfg.lastResortRelTrial(1), 0);
            b1_sec = max(startTime + cfg.lastResortRelTrial(2), b0_sec + 1);
            bmeta.code = 3;
            bmeta.b0_sec = b0_sec;
            bmeta.b1_sec = b1_sec;
        end

        [b0,b1] = sec2inds(b0_sec, b1_sec, Fs, numel(GN_full_sb));
        if b1 < b0 || b0 > numel(GN_full_sb), continue; end

        % subtract bout baseline from already single-baselined signals
        bACh = mean(ACh_CBV_full_sb(b0:b1), 'omitnan');
        bNE  = mean(NE_CBV_full_sb(b0:b1),  'omitnan');
        bGA  = mean(GA_full_sb(b0:b1),      'omitnan');
        bGN  = mean(GN_full_sb(b0:b1),      'omitnan');

        ACh_CBV_out = ACh_CBV_win_sb - bACh;
        NE_CBV_out  = NE_CBV_win_sb  - bNE;
        GA_out      = GA_win_sb      - bGA;
        GN_out      = GN_win_sb      - bGN;

        % z versions: keep aligned with same two-step logic
        bACh_z = mean(ACh_CBV_full_z(b0:b1), 'omitnan');
        bNE_z  = mean(NE_CBV_full_z(b0:b1),  'omitnan');
        bGA_z  = mean(GA_full_z(b0:b1),      'omitnan');
        bGN_z  = mean(GN_full_z(b0:b1),      'omitnan');

        if isfinite(bACh_z)
            ACh_CBV_z = ACh_CBV_win_z - bACh_z;
        else
            ACh_CBV_z = ACh_CBV_win_z;
        end
        if isfinite(bNE_z)
            NE_CBV_z = NE_CBV_win_z - bNE_z;
        else
            NE_CBV_z = NE_CBV_win_z;
        end
        if isfinite(bGA_z)
            GA_z = GA_win_z - bGA_z;
        else
            GA_z = GA_win_z;
        end
        if isfinite(bGN_z)
            GN_z = GN_win_z - bGN_z;
        else
            GN_z = GN_win_z;
        end

        % ===== Pupil =====
        if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
            P_full = ProcData.data.Pupil.zDiameter;

            if sb.found && isfield(sb,'Pupil') && isfield(sb.Pupil,'zDiameter')
                P_full_sb = P_full - sb.Pupil.zDiameter.mean;
                if isfinite(sb.Pupil.zDiameter.std) && sb.Pupil.zDiameter.std > 0
                    P_full_z = (P_full - sb.Pupil.zDiameter.mean) ./ sb.Pupil.zDiameter.std;
                else
                    P_full_z = nan(size(P_full));
                end
            else
                P_full_sb = P_full;
                P_full_z  = nan(size(P_full));
            end

            P_win_sb = P_full_sb(idx0:idx1);
            P_win_z  = P_full_z(idx0:idx1);

            if cfg.pupilSubtractBaseline
                bP = mean(P_full_sb(b0:b1), 'omitnan');
                P_out = P_win_sb - bP;

                bP_z = mean(P_full_z(b0:b1), 'omitnan');
                if isfinite(bP_z)
                    P_z = P_win_z - bP_z;
                else
                    P_z = P_win_z;
                end
            else
                P_out = P_win_sb;
                P_z   = P_win_z;
            end
        else
            P_out = NaN(1, idx1-idx0+1);
            P_z   = NaN(1, idx1-idx0+1);
        end

        % combine metadata from both baseline stages
        bmeta.singleBaseline = sbMeta;
        bmeta.anchor_sec    = anchor_sec;
        bmeta.sleep_end_sec = sleep_end_sec;
        bmeta.rem_on_sec    = rem_on_sec;
        bmeta.startTime_sec = startTime;
        bmeta.fileID = fileID;

        % ===== Store trial rows =====
        data.(tr).whisk(iq,:)    = filtWhisk;
        data.(tr).force(iq,:)    = filtForce;
        data.(tr).binforce(iq,:) = binForce;
        data.(tr).binwhisk(iq,:) = binWhisk;
        data.(tr).EMG(iq,:)      = EMG;

        data.(tr).LH_Cort(:,:,iq) = cortSpec(:,1:min(size(cortSpec,2), specFs*60));
        data.(tr).T_short          = T_short(1:min(numel(T_short), specFs*60));
        data.(tr).F                = F;

        % Output matrices your plotting expects
        data.(tr).ACh_CBV(iq,:)    = ACh_CBV_out;
        data.(tr).NE_CBV(iq,:)     = NE_CBV_out;
        data.(tr).GRAB_ACh(iq,:)   = GA_out;
        data.(tr).GRAB_NE(iq,:)    = GN_out;
        data.(tr).Pupil(iq,:)      = P_out;
        data.(tr).ACh_CBV_Z(iq,:)  = ACh_CBV_z;
        data.(tr).NE_CBV_Z(iq,:)   = NE_CBV_z;
        data.(tr).GRAB_ACh_Z(iq,:) = GA_z;
        data.(tr).GRAB_NE_Z(iq,:)  = GN_z;
        data.(tr).Pupil_Z(iq,:)    = P_z;

        % Baseline meta (debug/QA)
        data.(tr).baselineMeta(iq,1) = bmeta;

        iq = iq + 1;
    end
end

%% ===================== AVERAGING + SAVE INTO AnalysisResults =====================

movecond = {'move_0s','move_1s','move_2s','nomove_0s','nomove_1s','nomove_2s'};
for d = 1:length(transitions)
    tr = transitions{d};
    if ~isfield(data,tr) || ~isfield(data.(tr),'whisk')
        warning('%s: Skipping transition %s (no data)', animalID, tr); %#ok<WNTAG>
        continue
    end

    forcemovement  = sum(data.(tr).binforce,2);
    whiskmovement  = sum(data.(tr).binwhisk,2);
    arrayIdx       = 1:length(forcemovement);
    forceidx_0s    = find(forcemovement==0);
    forceidx_1s    = find(forcemovement>30);
    forceidx_2s    = find(forcemovement>60);
    whiskidx_1s    = find(whiskmovement>30);
    whiskidx_2s    = find(whiskmovement>60);
    whiskidx_0s    = find(whiskmovement==0);

    data.(tr).nomove_0s = union(forceidx_0s,whiskidx_0s);
    data.(tr).move_1s   = union(forceidx_1s,whiskidx_1s);
    data.(tr).move_2s   = union(forceidx_2s,whiskidx_2s);
    data.(tr).move_0s   = setdiff(arrayIdx, data.(tr).nomove_0s);
    data.(tr).nomove_1s = setdiff(arrayIdx, data.(tr).move_1s);
    data.(tr).nomove_2s = setdiff(arrayIdx, data.(tr).move_2s);

    % for mvn = 1:length(movecond)
    %     movementname = movecond{1,mvn};
    %     AnalysisResults.(animalID).Transitions.(tr).(movementname).Idx   = data.(tr).(movementname);
    %     AnalysisResults.(animalID).Transitions.(tr).(movementname).whisk = nanmean(data.(tr).whisk(data.(tr).(movementname),:),1);
    %     AnalysisResults.(animalID).Transitions.(tr).(movementname).force = nanmean(data.(tr).force(data.(tr).(movementname),:),1);
    %     AnalysisResults.(animalID).Transitions.(tr).(movementname).EMG   = nanmean(data.(tr).EMG(data.(tr).(movementname),:),1);
    %     if isfield(data.(tr),'Pupil')
    %         AnalysisResults.(animalID).Transitions.(tr).(movementname).Pupil = nanmean(data.(tr).Pupil(data.(tr).(movementname),:),1);
    %     end
    %     AnalysisResults.(animalID).Transitions.(tr).(movementname).T = data.(tr).T_short;
    %     AnalysisResults.(animalID).Transitions.(tr).(movementname).F = data.(tr).F;
    % end

    % ---- Means ----
    AnalysisResults.(animalID).Transitions.(tr).whisk    = mean(data.(tr).whisk,1,'omitnan');
    AnalysisResults.(animalID).Transitions.(tr).force    = mean(data.(tr).force,1,'omitnan');
    AnalysisResults.(animalID).Transitions.(tr).EMG      = mean(data.(tr).EMG,1,'omitnan');
    AnalysisResults.(animalID).Transitions.(tr).ACh_CBV  = mean(data.(tr).ACh_CBV,1,'omitnan');
    AnalysisResults.(animalID).Transitions.(tr).NE_CBV   = mean(data.(tr).NE_CBV,1,'omitnan');
    AnalysisResults.(animalID).Transitions.(tr).GRAB_ACh = mean(data.(tr).GRAB_ACh,1,'omitnan');
    AnalysisResults.(animalID).Transitions.(tr).GRAB_NE  = mean(data.(tr).GRAB_NE,1,'omitnan');

    % ---- Save RAW matrices expected by your plotting code ----
    AnalysisResults.(animalID).Transitions.(tr).AChCBVRaw = data.(tr).ACh_CBV;
    AnalysisResults.(animalID).Transitions.(tr).NECBVRaw  = data.(tr).NE_CBV;
    AnalysisResults.(animalID).Transitions.(tr).AChGFPRaw = data.(tr).GRAB_ACh;
    AnalysisResults.(animalID).Transitions.(tr).NEGFPRaw  = data.(tr).GRAB_NE;
    if isfield(data.(tr),'ACh_CBV_Z')
        AnalysisResults.(animalID).Transitions.(tr).ACh_CBV_Z  = mean(data.(tr).ACh_CBV_Z,1,'omitnan');
        AnalysisResults.(animalID).Transitions.(tr).NE_CBV_Z   = mean(data.(tr).NE_CBV_Z,1,'omitnan');
        AnalysisResults.(animalID).Transitions.(tr).GRAB_ACh_Z = mean(data.(tr).GRAB_ACh_Z,1,'omitnan');
        AnalysisResults.(animalID).Transitions.(tr).GRAB_NE_Z  = mean(data.(tr).GRAB_NE_Z,1,'omitnan');
        AnalysisResults.(animalID).Transitions.(tr).Pupil_Z    = mean(data.(tr).Pupil_Z,1,'omitnan');
        AnalysisResults.(animalID).Transitions.(tr).AChCBVRawZ = data.(tr).ACh_CBV_Z;
        AnalysisResults.(animalID).Transitions.(tr).NECBVRawZ  = data.(tr).NE_CBV_Z;
        AnalysisResults.(animalID).Transitions.(tr).AChGFPRawZ = data.(tr).GRAB_ACh_Z;
        AnalysisResults.(animalID).Transitions.(tr).NEGFPRawZ  = data.(tr).GRAB_NE_Z;
    end

    % Baseline meta + pupil raw
    if isfield(data.(tr),'baselineMeta')
        AnalysisResults.(animalID).Transitions.(tr).baselineMeta = data.(tr).baselineMeta;
    end
    if isfield(data.(tr),'Pupil')
        AnalysisResults.(animalID).Transitions.(tr).Pupil     = mean(data.(tr).Pupil,1,'omitnan');
        AnalysisResults.(animalID).Transitions.(tr).Pupil_std = std(data.(tr).Pupil,[],1,'omitnan');
        AnalysisResults.(animalID).Transitions.(tr).PupilRaw  = data.(tr).Pupil;
    end
end
%}
%% ===================== SAVE =====================
cd(rootFolder)
% Saved separately by the main script.
end

%% ===================== HELPERS =====================

function [i0,i1] = sec2inds(s0, s1, Fs, Nmax)
i0 = max(1, floor(s0*Fs)+1);
i1 = min(Nmax, floor(s1*Fs));
end

function sec = bin2sec_safe(bin_idx)
if isempty(bin_idx), sec = NaN; else, sec = (bin_idx - 1)*5; end
end

function [anchor_bin, sleep_end_bin, rem_on_bin] = anchors_for_transition(tr, startBin, L)
anchor_bin = []; sleep_end_bin = []; rem_on_bin = [];
switch tr
    case 'AWAKEtoNREM'
        anchor_bin = startBin + 6; % boundary at middle of 12-bin window
        sleep_end_bin = find_first_boundary(L, anchor_bin, 2, [1 3]);
    case 'NREMtoAWAKE'
        anchor_bin = startBin;
        sleep_end_bin = find_first_boundary(L, anchor_bin, 2, 1);
    case 'NREMtoREM'
        anchor_bin = startBin;
        rem_on_bin = startBin + 6;
        sleep_end_bin = find_first_boundary(L, rem_on_bin, 3, [1 2]);
    case 'REMtoAWAKE'
        anchor_bin = find_prior_nrem_onset(L, startBin);
        curr_rem_on = startBin;
        sleep_end_bin = find_first_boundary(L, curr_rem_on, 3, 1);
end
end

function k = find_prior_nrem_onset(L, startBin)
k = [];
i = startBin - 1;
while i >= 2
    if L(i)==2 && L(i-1)==1
        k = i; return
    end
    i = i - 1;
end
end

function k = find_first_boundary(L, fromBin, srcState, dstState)
k = [];
i = fromBin;
while i < numel(L)
    if L(i) ~= srcState
        if any(L(i) == dstState), k = i; return
        else, i = i + 1; continue
        end
    end
    i = i + 1;
    if i <= numel(L) && L(i) ~= srcState
        if any(L(i) == dstState), k = i; return, end
    end
end
end

%% -------- Event baseline (original logic) --------
function [b0_sec,b1_sec,usedFallback] = event_baseline_window(tr, anchor_sec, rem_on_sec, sleep_end_sec, ProcData, BASELINE, REST, Fs)
usedFallback = false;
b0_sec = NaN; b1_sec = NaN;

switch tr
    case {'AWAKEtoNREM','NREMtoAWAKE','REMtoAWAKE'}
        if isempty(anchor_sec) || ~isfinite(anchor_sec)
            usedFallback = true;
        else
            b0_sec = anchor_sec + BASELINE.AwakeRelNREM(1);
            b1_sec = anchor_sec + BASELINE.AwakeRelNREM(2);
            usedFallback = ~isfinite(b0_sec) || ~isfinite(b1_sec) || b1_sec <= 0 || b1_sec <= b0_sec;
        end
        if usedFallback
            [b0_sec,b1_sec] = resting_fallback_window(ProcData, sleep_end_sec, BASELINE.FallbackAfterNREM, REST, Fs);
        end

    case 'NREMtoREM'
        if isempty(rem_on_sec) || ~isfinite(rem_on_sec)
            usedFallback = true;
        else
            b0_sec = rem_on_sec + BASELINE.NREMRelREM(1);
            b1_sec = rem_on_sec + BASELINE.NREMRelREM(2);
            usedFallback = ~isfinite(b0_sec) || ~isfinite(b1_sec) || b1_sec <= 0 || b1_sec <= b0_sec;
        end
        if usedFallback
            [b0_sec,b1_sec] = resting_fallback_window(ProcData, sleep_end_sec, BASELINE.FallbackAfterREM, REST, Fs);
        end
end

% final guard
if ~isfinite(b0_sec) || ~isfinite(b1_sec) || b1_sec <= b0_sec
    b0_sec = NaN; b1_sec = NaN;
end
end

%% -------- Bout baseline with fail-safe --------
function [b0_sec,b1_sec,meta] = bout_awake_baseline_window(L, startBin, cfg, REST, ProcData, sleep_end_sec, BASELINE, Fs)
meta = struct('mode',char(cfg.normMode), ...
              'code',NaN, ...            % 0 primary window valid; 1 alternate Awake segment; 2 resting fallback
              'bout_on_sec',NaN, ...
              'b0_sec',NaN,'b1_sec',NaN);

% Find most recent Awake->NREM onset (1->2) prior to trial
bout_on_bin = find_prior_awake_to_nrem_onset(L, startBin + 6);
bout_on_sec = bin2sec_safe(bout_on_bin);
meta.bout_on_sec = bout_on_sec;

dur_sec = cfg.boutAwakeRelNREM(2) - cfg.boutAwakeRelNREM(1);
if dur_sec <= 0, dur_sec = 10; end

% Try primary window relative to bout NREM onset
if isfinite(bout_on_sec)
    b0_sec_try = bout_on_sec + cfg.boutAwakeRelNREM(1);
    b1_sec_try = bout_on_sec + cfg.boutAwakeRelNREM(2);

    if isfinite(b0_sec_try) && isfinite(b1_sec_try) && b1_sec_try > b0_sec_try && b0_sec_try >= 0
        if is_window_state(L, b0_sec_try, b1_sec_try, 1)
            b0_sec = b0_sec_try;
            b1_sec = b1_sec_try;
            meta.code = 0;
            meta.b0_sec = b0_sec; meta.b1_sec = b1_sec;
            return
        end
    end

    % Search for any Awake segment before onset with desired duration
    [b0_sec2,b1_sec2,ok] = search_awake_segment_before(L, bout_on_bin, dur_sec, cfg.boutSearchMaxSec);
    if ok
        b0_sec = b0_sec2; b1_sec = b1_sec2;
        meta.code = 1;
        meta.b0_sec = b0_sec; meta.b1_sec = b1_sec;
        return
    end
end

% Fallback to resting window (quiet/no stim) after sleep_end_sec
[b0_sec,b1_sec] = resting_fallback_window(ProcData, sleep_end_sec, BASELINE.FallbackAfterNREM, REST, Fs);
meta.code = 2;
meta.b0_sec = b0_sec; meta.b1_sec = b1_sec;
end

function onsetBin = find_prior_awake_to_nrem_onset(L, fromBin)
% Find nearest prior boundary where Awake (1) -> NREM (2). Returns first NREM bin.
onsetBin = [];
fromBin = min(fromBin, numel(L));
for k = fromBin:-1:2
    if L(k)==2 && L(k-1)==1
        onsetBin = k;
        return
    end
end
end

function tf = is_window_state(L, b0_sec, b1_sec, stateCode)
% Check if all 5-s bins overlapping [b0_sec,b1_sec] are in stateCode
bin0 = floor(b0_sec/5) + 1;
bin1 = floor(b1_sec/5) + 1;
bin0 = max(1, bin0);
bin1 = min(numel(L), bin1);
if bin1 < bin0, tf = false; return; end
seg = L(bin0:bin1);
tf = all(seg == stateCode);
end

function [b0_sec,b1_sec,ok] = search_awake_segment_before(L, bout_on_bin, dur_sec, maxLookbackSec)
ok = false;
b0_sec = NaN; b1_sec = NaN;

if isempty(bout_on_bin) || ~isfinite(bout_on_bin), return; end

needBins = ceil(dur_sec/5);          % 10s -> 2 bins
maxBins  = ceil(maxLookbackSec/5);   % 120s -> 24 bins

startBin = max(1, bout_on_bin - 1);
minBin   = max(1, startBin - maxBins);

i = startBin;
while i >= minBin
    if L(i) == 1
        j = i;
        while j >= minBin && L(j) == 1
            j = j - 1;
        end
        runStart = j + 1;
        runEnd   = i;

        if (runEnd - runStart + 1) >= needBins
            pickEnd   = runEnd;
            pickStart = pickEnd - needBins + 1;

            b0_sec = (pickStart - 1)*5;
            b1_sec = (pickEnd   - 1)*5 + 5;
            ok = true;
            return
        end
        i = j; % jump
    else
        i = i - 1;
    end
end
end

%% -------- Resting fallback window --------
function [b0_sec,b1_sec] = resting_fallback_window(ProcData, sleep_end_sec, baseRel, REST, Fs)
if ~isfinite(sleep_end_sec)
    b0_sec = NaN; b1_sec = NaN; return
end
start0 = sleep_end_sec + baseRel(1);
end0   = sleep_end_sec + baseRel(2);

b0_sec = NaN; b1_sec = NaN;
for step = 0:REST.search_step_s:REST.search_max_s
    s0 = start0 + step;
    s1 = end0   + step;
    if s1 <= s0, continue, end
    if is_resting_window(ProcData, s0, s1, REST, Fs)
        b0_sec = s0; b1_sec = s1; return
    end
end
b0_sec = start0; b1_sec = end0;
end

function tf = is_resting_window(ProcData, s0, s1, REST, Fs)
N = numel(ProcData.data.CBV.P_ACh);
i0 = max(1, floor(s0*Fs)+1);
i1 = min(N, floor(s1*Fs));
if i1 <= i0, tf = false; return, end

% reject if any stim-like channel active
stim_active = false;
tryFields = REST.stim_field_hints;
for t = 1:numel(tryFields)
    k = tryFields{t};

    if isfield(ProcData.data, k)
        v = ProcData.data.(k);
        vv = [];
        if isnumeric(v)
            vv = v;
        elseif isstruct(v)
            names = fieldnames(v);
            for j = 1:numel(names)
                x = v.(names{j});
                if isnumeric(x), vv = x; break, end
            end
        end
        if ~isempty(vv)
            if slice_and_any_nonzero(vv, i0, i1)
                stim_active = true; break
            end
        end
    end

    groups = fieldnames(ProcData.data);
    for g = 1:numel(groups)
        G = ProcData.data.(groups{g});
        if isstruct(G) && isfield(G, k)
            v = G.(k);
            if isnumeric(v)
                if slice_and_any_nonzero(v, i0, i1)
                    stim_active = true; break
                end
            end
        end
    end
    if stim_active, break, end
end
if stim_active, tf = false; return, end

% behavior quiet fraction (binWhiskerAngle/binForceSensor expected 0/1-ish)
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
    denom = max(denom,1);
    active_frac = active_frac / denom;
else
    active_frac = 0;
end

tf = active_frac <= REST.max_active_frac;
end

function anynz = slice_and_any_nonzero(v, i0, i1)
sz = size(v);
if isvector(v)
    s0 = max(1,i0); s1 = min(numel(v), i1);
    if s1 < s0, anynz = false; return, end
    anynz = any(v(s0:s1) ~= 0);
else
    T = sz(1);
    s0 = max(1,i0); s1 = min(T, i1);
    if s1 < s0, anynz = false; return, end
    anynz = any(any(v(s0:s1,:) ~= 0, 2));
end
end

%% ===================== Single-baseline helpers =====================
function [sb, meta] = loadSingleBaselineForDay(SingleBaselineFile, strDay)
sb = struct('found',false);
meta = struct('file',SingleBaselineFile,'day',strDay,'found',false);
persistent SBcache SBfile
if isempty(SBfile) || ~strcmp(SBfile, SingleBaselineFile)
    SBfile = SingleBaselineFile;
    SBcache = [];
    if exist(SingleBaselineFile,'file')
        tmp = load(SingleBaselineFile,'-mat');
        fns = fieldnames(tmp);
        SBcache = tmp.(fns{1});
    end
end
if isempty(SBcache) || ~isfield(SBcache,'global') || ~isfield(SBcache.global,strDay)
    return
end
rec = SBcache.global.(strDay);
if ~isfield(rec,'stats'), return; end
sb = rec.stats;
sb.found = true;
meta.found = true;
if isfield(rec,'sourceFileID'), meta.sourceFileID = rec.sourceFileID; end
if isfield(rec,'timeWindow'), meta.timeWindow = rec.timeWindow; end
end

function [animalID,fileDate,fileID]=CC_FileInfo(file)
[~,name]=fileparts(file); tok=regexp(name,'^([^_]+)_(.+)_ModelData$','tokens','once'); assert(~isempty(tok),'Bad model filename'); animalID=tok{1}; fileID=tok{2}; fileDate=regexp(fileID,'^[^_]+','match','once');
end
