function [AnalysisResults_splitHr] = AnalyzeTransitionalAverages_FP_splitHr(animalID,saveFigs,rootFolder,AnalysisResults_splitHr,firstHrs)
% AnalyzeTransitionalAverages_FP_GRABNE_baseline
%
% Transition-triggered averages for GRAB-NE / GRAB-ACh + CBV + behavior.
% Uses ProcData.data signals (NOT NormData).
%
% UPDATED VERSION:
%   - keeps original pooled transition results under .All
%   - removes movement-related splits
%   - adds split by recording ORDER within each day:
%       hr1 = 1st file of the day
%       hr2 = 2nd file of the day
%       hr3 = 3rd file of the day
%       hr4 = 4th file of the day
%   - saves to separate file: AnalysisResults_splitHr.mat
%
% CALL:
%   AnalysisResults_splitHr = AnalyzeTransitionalAverages_FP_GRABNE_baseline( ...
%       animalID,saveFigs,rootFolder,AnalysisResults_splitHr,firstHrs)
%
% OUTPUT FIELDS:
%   AnalysisResults_splitHr.(animalID).Transitions.(tr).All
%   AnalysisResults_splitHr.(animalID).Transitions.(tr).hr1
%   AnalysisResults_splitHr.(animalID).Transitions.(tr).hr2
%   AnalysisResults_splitHr.(animalID).Transitions.(tr).hr3
%   AnalysisResults_splitHr.(animalID).Transitions.(tr).hr4
%
% Each subgroup contains:
%   whisk, force, EMG, ACh_CBV, NE_CBV, GRAB_ACh, GRAB_NE
%   AChCBVRaw, NECBVRaw, AChGFPRaw, NEGFPRaw
%   Pupil / Pupil_std / PupilRaw (if present)
%   baselineMeta (if present)
%   files, fileDate, fileOrderWithinDay
%
% BASELINE MODES:
%   "boutOnly"  : subtract ONLY bout baseline (pre-NREM Awake)
%   "dayOnly"   : subtract ONLY day baseline from RestingBaselines
%   "day+bout"  : subtract day baseline then bout baseline
%   "event"     : original event-specific baseline windows
%   "none"      : no baseline subtraction at all (raw ProcData.data)

%% ===================== USER CONFIG (EDIT THESE) =====================
cfg = struct();

% Choose baseline mode:
cfg.normMode = "boutOnly";

% Bout baseline window relative to NREM onset (seconds):
cfg.boutAwakeRelNREM = [-30, -20];

% How far back to search for an Awake segment (if primary window isn't Awake), seconds:
cfg.boutSearchMaxSec = 120;

% If valid baseline not found, use a last-resort pre-trial window:
cfg.lastResortRelTrial = [-30, -20];

% Toggle pupil baseline subtraction behavior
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
if nargin < 5 || isempty(firstHrs)
    firstHrs = "false";
end

if firstHrs == "false"
    dataLocation = [rootFolder '\' animalID '\CombinedImaging\'];
    transitions  = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
else
    dataLocation = [rootFolder '\' animalID '\FirstHours\'];
    transitions  = {'AWAKEtoNREM','NREMtoAWAKE'};
end

cd(dataLocation);

% validate normMode
cfg.normMode = lower(string(cfg.normMode));
if cfg.normMode == "daybout"
    cfg.normMode = "day+bout";
end
validModes = ["boutonly","dayonly","day+bout","event","none"];
if ~any(cfg.normMode == validModes)
    warning('Unknown cfg.normMode "%s". Using "boutOnly".', cfg.normMode);
    cfg.normMode = "boutonly";
end

% Load RestingBaselines only if needed
RestingBaselines = [];
if cfg.normMode == "dayonly" || cfg.normMode == "day+bout"
    baselineFileStruct = dir('*_RestingBaselines.mat');
    baselineFile = {baselineFileStruct.name}';
    baselineFileID = char(baselineFile);
    if isempty(baselineFileID)
        error('RestingBaselines file not found, but cfg.normMode requires it (dayOnly/day+bout).');
    end
    load(baselineFileID); %#ok<LOAD>
end

% Model files needed for TrainingData/labels
modelDataFileStruct = dir('*_ModelData.mat');
modelDataFile = {modelDataFileStruct.name}';
modelDataFileIDs = char(modelDataFile);
if isempty(modelDataFileIDs)
    warning('%s: No *_ModelData.mat files found in %s', animalID, dataLocation);
    return
end

%% --------- Build file info table and assign daily order (hr1-hr4) ----------
fileInfo = build_file_order_table(modelDataFile);

%% --------- Load label tables (5 s bins) ----------
for a = 1:size(modelDataFileIDs,1)
    modelDataFileID = strtrim(modelDataFileIDs(a,:));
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

fileIDs = unique(joinedFileList);
fileLabels = reshape(labelNum, binsPerFile, size(modelDataFileIDs,1))';  % rows: files, cols: 5-s bins

%% --------- Find transition indices via 12-bin patterns (30 s + 30 s) ----------
data = struct();
for d = 1:length(transitions)
    tr = transitions{d};
    switch tr
        case 'AWAKEtoNREM'
            pat = [ones(1,6), 2*ones(1,6)];
        case 'NREMtoAWAKE'
            pat = [2*ones(1,6), ones(1,6)];
        case 'NREMtoREM'
            pat = [2*ones(1,6), 3*ones(1,6)];
        case 'REMtoAWAKE'
            pat = [3*ones(1,6), ones(1,6)];
    end

    idx = 1;
    for f = 1:length(fileIDs)
        fileID = strtrim(fileIDs{f,1});
        L = fileLabels(f,:);
        hits = strfind(L, pat);

        % lookup split-hour metadata
        thisDay   = '';
        thisOrder = NaN;
        infoIdx = find(strcmp(fileInfo.fileName, fileID), 1, 'first');
        if ~isempty(infoIdx)
            thisDay   = fileInfo.fileDate{infoIdx};
            thisOrder = fileInfo.fileOrderWithinDay(infoIdx);
        end

        for k = 1:numel(hits)
            data.(tr).files{idx,1}              = fileID;
            data.(tr).startInd(idx,1)           = hits(k);   % first bin of 12-bin window
            data.(tr).fileRow(idx,1)            = f;         % row to re-reference labels
            data.(tr).fileDate{idx,1}           = thisDay;
            data.(tr).fileOrderWithinDay(idx,1) = thisOrder; % 1..4
            idx = idx + 1;
        end
    end
end

% keep only transitions that exist
transitionList = fieldnames(data);
transitions = intersect(transitions, transitionList);

%% ===================== EXTRACT / BASELINE / STORE TRIALS =====================
for d = 1:length(transitions)
    tr = transitions{d};
    if ~isfield(data,tr)
        continue
    end

    iq = 1;
    for i = 1:length(data.(tr).files)
        file     = strtrim(data.(tr).files{i,1});
        startBin = data.(tr).startInd(i,1);
        frow     = data.(tr).fileRow(i,1);

        % keep split info
        thisFileDate   = data.(tr).fileDate{i,1};
        thisFileOrder  = data.(tr).fileOrderWithinDay(i,1);

        % conservative guard for typical 52-min sessions (624 bins of 5s)
        if startBin <= 1 || startBin >= (624 - 12)
            continue
        end

        [animalID2,fileDate,fileID] = GetFileInfo_FP(file); %#ok<ASGLU>
        strDay = ConvertDate_FP(fileDate);

        procID = [animalID '_' fileID '_ProcData.mat'];
        specID = [animalID '_' fileID '_SpecDataB.mat'];
        if ~isfile(procID) || ~isfile(specID)
            continue
        end

        load(procID) %#ok<LOAD>
        load(specID) %#ok<LOAD>

        % 60 s window around transition boundary
        startTime = (startBin - 1)*5;    % sec
        endTime   = startTime + 60;      % sec
        idx0 = startTime*Fs + 1;
        idx1 = endTime*Fs;

        % Guard against short files
        Nsig = numel(ProcData.data.GFP.P_NE);
        if idx1 > Nsig || idx0 < 1
            continue
        end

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

        % ===== Optional day baseline subtraction =====
        if cfg.normMode == "dayonly" || cfg.normMode == "day+bout"
            dayAChCBV = RestingBaselines.manualSelection.CBV.P_ACh.(strDay).mean;
            dayNECBV  = RestingBaselines.manualSelection.CBV.P_NE.(strDay).mean;
            dayAChGFP = RestingBaselines.manualSelection.GFP.P_ACh.(strDay).mean;
            dayNE_GFP = RestingBaselines.manualSelection.GFP.P_NE.(strDay).mean;

            ACh_CBV_full = ACh_CBV_raw - dayAChCBV;
            NE_CBV_full  = NE_CBV_raw  - dayNECBV;
            GA_full      = GA_raw      - dayAChGFP;
            GN_full      = GN_raw      - dayNE_GFP;
        else
            ACh_CBV_full = ACh_CBV_raw;
            NE_CBV_full  = NE_CBV_raw;
            GA_full      = GA_raw;
            GN_full      = GN_raw;
        end

        % Windowed extracts
        ACh_CBV_win = ACh_CBV_full(idx0:idx1);
        NE_CBV_win  = NE_CBV_full(idx0:idx1);
        GA_win      = GA_full(idx0:idx1);
        GN_win      = GN_full(idx0:idx1);

        % ===== Anchors / ends in bins/seconds =====
        L = fileLabels(frow,:);
        [anchor_bin, sleep_end_bin, rem_on_bin] = anchors_for_transition(tr, startBin, L);
        anchor_sec    = bin2sec_safe(anchor_bin);
        sleep_end_sec = bin2sec_safe(sleep_end_bin);
        rem_on_sec    = bin2sec_safe(rem_on_bin);

        % ===== Choose baseline window =====
        b0_sec = NaN;
        b1_sec = NaN;
        bmeta  = struct('mode',char(cfg.normMode), ...
                        'code',NaN, ...
                        'bout_on_sec',NaN, ...
                        'b0_sec',NaN,'b1_sec',NaN);

        if cfg.normMode == "boutonly" || cfg.normMode == "day+bout"
            [b0_sec,b1_sec,bmeta_local] = bout_awake_baseline_window(L, startBin, cfg, REST, ProcData, sleep_end_sec, BASELINE, Fs);
            bmeta = bmeta_local;
        elseif cfg.normMode == "event"
            [b0_sec,b1_sec,usedFallback] = event_baseline_window(tr, anchor_sec, rem_on_sec, sleep_end_sec, ProcData, BASELINE, REST, Fs);
            bmeta.code = 9;
            bmeta.b0_sec = b0_sec;
            bmeta.b1_sec = b1_sec;
            if usedFallback
                bmeta.code = 2;
            end
        elseif cfg.normMode == "dayonly" || cfg.normMode == "none"
            % no extra baseline window needed
        end

        % Last resort if baseline still invalid in modes that require it
        needBaseline = (cfg.normMode == "boutonly" || cfg.normMode == "day+bout" || cfg.normMode == "event");
        if needBaseline && (~isfinite(b0_sec) || ~isfinite(b1_sec) || b1_sec <= b0_sec)
            b0_sec = max(startTime + cfg.lastResortRelTrial(1), 0);
            b1_sec = max(startTime + cfg.lastResortRelTrial(2), b0_sec + 1);
            bmeta.code = 3;
            bmeta.b0_sec = b0_sec;
            bmeta.b1_sec = b1_sec;
        end

        % Convert to indices
        if needBaseline
            [b0,b1] = sec2inds(b0_sec, b1_sec, Fs, numel(GN_full));
        else
            b0 = [];
            b1 = [];
        end

        % ===== Apply baseline subtraction =====
        if cfg.normMode == "none" || cfg.normMode == "dayonly"
            ACh_CBV_out = ACh_CBV_win;
            NE_CBV_out  = NE_CBV_win;
            GA_out      = GA_win;
            GN_out      = GN_win;
        else
            bACh = mean(ACh_CBV_full(b0:b1), 'omitnan');
            bNE  = mean(NE_CBV_full(b0:b1),  'omitnan');
            bGA  = mean(GA_full(b0:b1),      'omitnan');
            bGN  = mean(GN_full(b0:b1),      'omitnan');

            ACh_CBV_out = ACh_CBV_win - bACh;
            NE_CBV_out  = NE_CBV_win  - bNE;
            GA_out      = GA_win      - bGA;
            GN_out      = GN_win      - bGN;
        end

        % ===== Pupil =====
        if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
            P_full = ProcData.data.Pupil.zDiameter;
            P_win  = P_full(idx0:idx1);
            if cfg.pupilSubtractBaseline && needBaseline
                bP = mean(P_full(b0:b1), 'omitnan');
                P_out = P_win - bP;
            else
                P_out = P_win;
            end
        else
            P_out = NaN(1, idx1-idx0+1);
        end

        % ===== Store trial rows =====
        data.(tr).whisk(iq,:)    = filtWhisk;
        data.(tr).force(iq,:)    = filtForce;
        data.(tr).binforce(iq,:) = binForce;
        data.(tr).binwhisk(iq,:) = binWhisk;
        data.(tr).EMG(iq,:)      = EMG;

        data.(tr).LH_Cort(:,:,iq) = cortSpec(:,1:min(size(cortSpec,2), specFs*60));
        data.(tr).T_short          = T_short(1:min(numel(T_short), specFs*60));
        data.(tr).F                = F;

        data.(tr).ACh_CBV(iq,:)  = ACh_CBV_out;
        data.(tr).NE_CBV(iq,:)   = NE_CBV_out;
        data.(tr).GRAB_ACh(iq,:) = GA_out;
        data.(tr).GRAB_NE(iq,:)  = GN_out;
        data.(tr).Pupil(iq,:)    = P_out;

        % metadata
        bmeta.anchor_sec    = anchor_sec;
        bmeta.sleep_end_sec = sleep_end_sec;
        bmeta.rem_on_sec    = rem_on_sec;
        bmeta.startTime_sec = startTime;

        data.(tr).baselineMeta(iq,1)      = bmeta;
        data.(tr).trialFile{iQsafe(iq),1} = file;
        data.(tr).trialDate{iQsafe(iq),1} = thisFileDate;
        data.(tr).trialHrOrder(iq,1)      = thisFileOrder;

        iq = iq + 1;
    end
end

%% ===================== BUILD OUTPUT GROUPS =====================
splitNames = {'All','hr1','hr2','hr3','hr4'};

for d = 1:length(transitions)
    tr = transitions{d};

    if ~isfield(data,tr) || ~isfield(data.(tr),'whisk') || isempty(data.(tr).whisk)
        warning('%s: Skipping transition %s (no data)', animalID, tr);
        continue
    end

    nTrials = size(data.(tr).whisk,1);

    groupIdx.All = (1:nTrials)';
    if isfield(data.(tr),'trialHrOrder')
        hrOrder = data.(tr).trialHrOrder;
    else
        hrOrder = nan(nTrials,1);
    end
    groupIdx.hr1 = find(hrOrder == 1);
    groupIdx.hr2 = find(hrOrder == 2);
    groupIdx.hr3 = find(hrOrder == 3);
    groupIdx.hr4 = find(hrOrder == 4);

    for g = 1:numel(splitNames)
        gName = splitNames{g};
        idxUse = groupIdx.(gName);

        if isempty(idxUse)
            % store empty placeholders
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).Idx        = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).whisk      = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).force      = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).EMG        = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).ACh_CBV    = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).NE_CBV     = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).GRAB_ACh   = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).GRAB_NE    = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).AChCBVRaw  = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).NECBVRaw   = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).AChGFPRaw  = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).NEGFPRaw   = [];
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).T          = data.(tr).T_short;
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).F          = data.(tr).F;
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).files      = {};
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).fileDate   = {};
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).fileOrderWithinDay = [];
            if isfield(data.(tr),'Pupil')
                AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).Pupil     = [];
                AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).Pupil_std = [];
                AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).PupilRaw  = [];
            end
            if isfield(data.(tr),'baselineMeta')
                AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).baselineMeta = struct([]);
            end
            continue
        end

        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).Idx      = idxUse;
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).whisk    = mean(data.(tr).whisk(idxUse,:),1,'omitnan');
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).force    = mean(data.(tr).force(idxUse,:),1,'omitnan');
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).EMG      = mean(data.(tr).EMG(idxUse,:),1,'omitnan');
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).ACh_CBV  = mean(data.(tr).ACh_CBV(idxUse,:),1,'omitnan');
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).NE_CBV   = mean(data.(tr).NE_CBV(idxUse,:),1,'omitnan');
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).GRAB_ACh = mean(data.(tr).GRAB_ACh(idxUse,:),1,'omitnan');
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).GRAB_NE  = mean(data.(tr).GRAB_NE(idxUse,:),1,'omitnan');

        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).AChCBVRaw = data.(tr).ACh_CBV(idxUse,:);
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).NECBVRaw  = data.(tr).NE_CBV(idxUse,:);
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).AChGFPRaw = data.(tr).GRAB_ACh(idxUse,:);
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).NEGFPRaw  = data.(tr).GRAB_NE(idxUse,:);

        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).T = data.(tr).T_short;
        AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).F = data.(tr).F;

        if isfield(data.(tr),'trialFile')
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).files = data.(tr).trialFile(idxUse);
        else
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).files = {};
        end
        if isfield(data.(tr),'trialDate')
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).fileDate = data.(tr).trialDate(idxUse);
        else
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).fileDate = {};
        end
        if isfield(data.(tr),'trialHrOrder')
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).fileOrderWithinDay = data.(tr).trialHrOrder(idxUse);
        else
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).fileOrderWithinDay = [];
        end

        if isfield(data.(tr),'baselineMeta')
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).baselineMeta = data.(tr).baselineMeta(idxUse);
        end

        if isfield(data.(tr),'Pupil')
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).Pupil     = mean(data.(tr).Pupil(idxUse,:),1,'omitnan');
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).Pupil_std = std(data.(tr).Pupil(idxUse,:),[],1,'omitnan');
            AnalysisResults_splitHr.(animalID).Transitions.(tr).(gName).PupilRaw  = data.(tr).Pupil(idxUse,:);
        end
    end
end

%% ===================== SAVE =====================
cd(rootFolder)
if firstHrs == "false"
    save('AnalysisResults_splitHr.mat','AnalysisResults_splitHr','-v7.3')
else
    save('AnalysisResults_splitHr_firstHrs.mat','AnalysisResults_splitHr','-v7.3')
end

end

%% ===================== HELPERS =====================

function [i0,i1] = sec2inds(s0, s1, Fs, Nmax)
i0 = max(1, floor(s0*Fs)+1);
i1 = min(Nmax, floor(s1*Fs));
end

function sec = bin2sec_safe(bin_idx)
if isempty(bin_idx)
    sec = NaN;
else
    sec = (bin_idx - 1)*5;
end
end

function [anchor_bin, sleep_end_bin, rem_on_bin] = anchors_for_transition(tr, startBin, L)
anchor_bin = [];
sleep_end_bin = [];
rem_on_bin = [];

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
        k = i;
        return
    end
    i = i - 1;
end
end

function k = find_first_boundary(L, fromBin, srcState, dstState)
k = [];
i = fromBin;
while i < numel(L)
    if L(i) ~= srcState
        if any(L(i) == dstState)
            k = i;
            return
        else
            i = i + 1;
            continue
        end
    end
    i = i + 1;
    if i <= numel(L) && L(i) ~= srcState
        if any(L(i) == dstState)
            k = i;
            return
        end
    end
end
end

%% -------- Event baseline (original logic) --------
function [b0_sec,b1_sec,usedFallback] = event_baseline_window(tr, anchor_sec, rem_on_sec, sleep_end_sec, ProcData, BASELINE, REST, Fs)
usedFallback = false;
b0_sec = NaN;
b1_sec = NaN;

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

if ~isfinite(b0_sec) || ~isfinite(b1_sec) || b1_sec <= b0_sec
    b0_sec = NaN;
    b1_sec = NaN;
end
end

%% -------- Bout baseline with fail-safe --------
function [b0_sec,b1_sec,meta] = bout_awake_baseline_window(L, startBin, cfg, REST, ProcData, sleep_end_sec, BASELINE, Fs)
meta = struct('mode',char(cfg.normMode), ...
              'code',NaN, ...
              'bout_on_sec',NaN, ...
              'b0_sec',NaN,'b1_sec',NaN);

% Find most recent Awake->NREM onset prior to trial
bout_on_bin = find_prior_awake_to_nrem_onset(L, startBin + 6);
bout_on_sec = bin2sec_safe(bout_on_bin);
meta.bout_on_sec = bout_on_sec;

dur_sec = cfg.boutAwakeRelNREM(2) - cfg.boutAwakeRelNREM(1);
if dur_sec <= 0
    dur_sec = 10;
end

% Try primary window
if isfinite(bout_on_sec)
    b0_sec_try = bout_on_sec + cfg.boutAwakeRelNREM(1);
    b1_sec_try = bout_on_sec + cfg.boutAwakeRelNREM(2);

    if isfinite(b0_sec_try) && isfinite(b1_sec_try) && b1_sec_try > b0_sec_try && b0_sec_try >= 0
        if is_window_state(L, b0_sec_try, b1_sec_try, 1)
            b0_sec = b0_sec_try;
            b1_sec = b1_sec_try;
            meta.code = 0;
            meta.b0_sec = b0_sec;
            meta.b1_sec = b1_sec;
            return
        end
    end

    % Search for any Awake segment before onset with desired duration
    [b0_sec2,b1_sec2,ok] = search_awake_segment_before(L, bout_on_bin, dur_sec, cfg.boutSearchMaxSec);
    if ok
        b0_sec = b0_sec2;
        b1_sec = b1_sec2;
        meta.code = 1;
        meta.b0_sec = b0_sec;
        meta.b1_sec = b1_sec;
        return
    end
end

% Fallback to resting window
[b0_sec,b1_sec] = resting_fallback_window(ProcData, sleep_end_sec, BASELINE.FallbackAfterNREM, REST, Fs);
meta.code = 2;
meta.b0_sec = b0_sec;
meta.b1_sec = b1_sec;
end

function onsetBin = find_prior_awake_to_nrem_onset(L, fromBin)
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
bin0 = floor(b0_sec/5) + 1;
bin1 = floor(b1_sec/5) + 1;
bin0 = max(1, bin0);
bin1 = min(numel(L), bin1);
if bin1 < bin0
    tf = false;
    return
end
seg = L(bin0:bin1);
tf = all(seg == stateCode);
end

function [b0_sec,b1_sec,ok] = search_awake_segment_before(L, bout_on_bin, dur_sec, maxLookbackSec)
ok = false;
b0_sec = NaN;
b1_sec = NaN;

if isempty(bout_on_bin) || ~isfinite(bout_on_bin)
    return
end

needBins = ceil(dur_sec/5);
maxBins  = ceil(maxLookbackSec/5);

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
        i = j;
    else
        i = i - 1;
    end
end
end

%% -------- Resting fallback window --------
function [b0_sec,b1_sec] = resting_fallback_window(ProcData, sleep_end_sec, baseRel, REST, Fs)
if ~isfinite(sleep_end_sec)
    b0_sec = NaN;
    b1_sec = NaN;
    return
end

start0 = sleep_end_sec + baseRel(1);
end0   = sleep_end_sec + baseRel(2);

b0_sec = NaN;
b1_sec = NaN;
for step = 0:REST.search_step_s:REST.search_max_s
    s0 = start0 + step;
    s1 = end0   + step;
    if s1 <= s0
        continue
    end
    if is_resting_window(ProcData, s0, s1, REST, Fs)
        b0_sec = s0;
        b1_sec = s1;
        return
    end
end
b0_sec = start0;
b1_sec = end0;
end

function tf = is_resting_window(ProcData, s0, s1, REST, Fs)
N = numel(ProcData.data.CBV.P_ACh);
i0 = max(1, floor(s0*Fs)+1);
i1 = min(N, floor(s1*Fs));
if i1 <= i0
    tf = false;
    return
end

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
                if isnumeric(x)
                    vv = x;
                    break
                end
            end
        end
        if ~isempty(vv)
            if slice_and_any_nonzero(vv, i0, i1)
                stim_active = true;
                break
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
                    stim_active = true;
                    break
                end
            end
        end
    end
    if stim_active
        break
    end
end
if stim_active
    tf = false;
    return
end

% behavior quiet fraction
active_frac = 0;
have_any = false;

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
    s0 = max(1,i0);
    s1 = min(numel(v), i1);
    if s1 < s0
        anynz = false;
        return
    end
    anynz = any(v(s0:s1) ~= 0);
else
    T = sz(1);
    s0 = max(1,i0);
    s1 = min(T, i1);
    if s1 < s0
        anynz = false;
        return
    end
    anynz = any(any(v(s0:s1,:) ~= 0, 2));
end
end

%% -------- File ordering helper --------
function fileInfo = build_file_order_table(modelDataFile)
% modelDataFile: cell array of filenames, e.g.
%   NEACh009_231212_13_13_56_ModelData.mat

nFiles = numel(modelDataFile);
fileInfo = struct();
fileInfo.fileName = cell(nFiles,1);
fileInfo.fileDate = cell(nFiles,1);
fileInfo.timeStr  = cell(nFiles,1);
fileInfo.timeNum  = nan(nFiles,1);
fileInfo.fileOrderWithinDay = nan(nFiles,1);

for i = 1:nFiles
    f = strtrim(modelDataFile{i});
    fileInfo.fileName{i} = f;

    tok = regexp(f, '^[^_]+_(\d{6})_(\d{2})_(\d{2})_(\d{2})_ModelData\.mat$', 'tokens', 'once');
    if isempty(tok)
        error('Could not parse filename for date/time: %s', f);
    end

    yymmdd = tok{1};
    hh = tok{2};
    mm = tok{3};
    ss = tok{4};

    fileInfo.fileDate{i} = yymmdd;
    fileInfo.timeStr{i}  = [hh '_' mm '_' ss];
    fileInfo.timeNum(i)  = str2double(hh)*3600 + str2double(mm)*60 + str2double(ss);
end

allDays = unique(fileInfo.fileDate);
for d = 1:numel(allDays)
    thisDay = allDays{d};
    dayIdx = find(strcmp(fileInfo.fileDate, thisDay));
    [~,ord] = sort(fileInfo.timeNum(dayIdx), 'ascend');
    sortedIdx = dayIdx(ord);

    % assign 1..N within day
    for k = 1:numel(sortedIdx)
        fileInfo.fileOrderWithinDay(sortedIdx(k)) = k;
    end
end
end

function q = iQsafe(iq)
% tiny helper to keep cell indexing readable
q = iq;
end