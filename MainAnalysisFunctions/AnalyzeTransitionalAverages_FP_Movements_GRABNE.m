function [AnalysisResults] = AnalyzeTransitionalAverages_FP_Movements_GRABNE(animalID,saveFigs,rootFolder,AnalysisResults,firstHrs)
%________________________________________________________________________________________________________________________
%
%   Purpose: Analyze transitions between arousal-states (FP) and extract Pupil diameter
%            Safe for animals with no REM transitions
%________________________________________________________________________________________________________________________

%% Select data location
if firstHrs == "false"
    dataLocation = [rootFolder '\' animalID '\CombinedImaging\'];
    transitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
elseif firstHrs == "true"
    dataLocation = [rootFolder '\' animalID '\FirstHours\'];
    transitions = {'AWAKEtoNREM','NREMtoAWAKE'};
end

cd(dataLocation)
modelDataFileStruct = dir('*_ModelData.mat');
modelDataFile = {modelDataFileStruct.name}';
modelDataFileIDs = char(modelDataFile);

baselineFileStruct = dir('*_RestingBaselines.mat');
baselineFile = {baselineFileStruct.name}';
baselineFileID = char(baselineFile);
load(baselineFileID)

samplingRate = 30;
specSamplingRate = 10;
fileDates = fieldnames(RestingBaselines.manualSelection.cortical_LH.deltaBandPower);

%% Combine all modelData
for a = 1:size(modelDataFileIDs,1)
    modelDataFileID = modelDataFileIDs(a,:);
    mdlIdx = strfind(modelDataFileID,'_');
    trainDataFileID = [modelDataFileID(1:mdlIdx(end)) 'TrainingData.mat'];
    if a == 1
        load(trainDataFileID)
        dataLength = size(trainingTable,1);
        joinedTable = trainingTable;
        joinedFileList = cell(size(trainingTable,1),1);
        joinedFileList(:) = {modelDataFileID};
    else
        load(trainDataFileID)
        fileIDCells = cell(size(trainingTable,1),1);
        fileIDCells(:) = {modelDataFileID};
        joinedTable = vertcat(joinedTable,trainingTable);
        joinedFileList = vertcat(joinedFileList,fileIDCells);
    end
end

scoringTable = table2cell(joinedTable(:,end));
labels = scoringTable;

%% Convert states to numeric codes
labelNumbers = zeros(length(labels),1);
for d = 1:length(labels)
    if strcmp(labels{d,1},'Not Sleep')
        labelNumbers(d,1) = 1;
    elseif strcmp(labels{d,1},'NREM Sleep')
        labelNumbers(d,1) = 2;
    elseif strcmp(labels{d,1},'REM Sleep')
        labelNumbers(d,1) = 3;
    end
end

fileIDs = unique(joinedFileList);
fileLabels = reshape(labelNumbers,dataLength,size(modelDataFileIDs,1))';

%% Find transition indices
data = struct();
for d = 1:length(transitions)
    transition = transitions{1,d};
    if strcmp(transition,'AWAKEtoNREM')
        stringArray = [ones(1,6),2*ones(1,6)];
    elseif strcmp(transition,'NREMtoAWAKE')
        stringArray = [2*ones(1,6),ones(1,6)];
    elseif strcmp(transition,'NREMtoREM')
        stringArray = [2*ones(1,6),3*ones(1,6)];
    elseif strcmp(transition,'REMtoAWAKE')
        stringArray = [3*ones(1,6),ones(1,6)];
    end

    idx = 1;
    for f = 1:length(fileIDs)
        fileID = fileIDs{f,1};
        labelArray = fileLabels(f,:);
        indeces = strfind(labelArray,stringArray);
        if ~isempty(indeces)
            for g1 = 1:length(indeces)
                data.(transition).files{idx,1} = fileID;
                data.(transition).startInd(idx,1) = indeces(1,g1);
                idx = idx + 1;
            end
        end
    end
end

%% Handle missing transitions (e.g., no REM)
transitionList = fieldnames(data);
transitions = intersect(transitions, transitionList);

%% ===================== DATA EXTRACTION =====================
for h = 1:length(transitions)
    transition = transitions{h,1};
    iqx = 1;
    for i = 1:length(data.(transition).files)
        file = data.(transition).files{i,1};
        startBin = data.(transition).startInd(i,1);
        if startBin > 1 && startBin < (624 - 12)
            [animalID,fileDate,fileID] = GetFileInfo_FP(file);
            strDay = ConvertDate_FP(fileDate);
            procDataFileID = [animalID '_' fileID '_ProcData.mat'];
            specDataFileID = [animalID '_' fileID '_SpecDataB.mat'];
            if ~isfile(procDataFileID) || ~isfile(specDataFileID)
                continue
            end
            load(procDataFileID)
            load(specDataFileID)

            startTime = (startBin - 1)*5;
            endTime   = startTime + (12*5);

            % Filters
            [z1,p1,k1] = butter(4,10/(samplingRate/2),'low');
            [sos1,g1] = zp2sos(z1,p1,k1);
            [z2,p2,k2] = butter(4,1/(samplingRate/2),'low');
            [sos2,g2] = zp2sos(z2,p2,k2);

            % Behavioral data
            filtWhiskAngle = filtfilt(sos1,g1,ProcData.data.whiskerAngle(startTime*samplingRate + 1:endTime*samplingRate));
            filtforce = filtfilt(sos1,g1,ProcData.data.forceSensor(startTime*samplingRate + 1:endTime*samplingRate));
            binforce = ProcData.data.binForceSensor(startTime*samplingRate + 1:endTime*samplingRate-1);
            binwhisk = ProcData.data.binWhiskerAngle(startTime*samplingRate + 1:endTime*samplingRate-2);
            EMG = ProcData.data.EMG.emg(startTime*samplingRate + 1:endTime*samplingRate);

            % Spectrogram
            cortical_LHnormS = SpecData.cortical_LH.normS;
            T = round(SpecData.cortical_LH.T,1);
            F = SpecData.cortical_LH.F;
            specStartIndex = find(T == startTime,1);
            specEndIndex = find(T == endTime,1,'last');
            LH_CortSpec = cortical_LHnormS(:,specStartIndex + 1:specEndIndex);
            T_short = T(1:size(LH_CortSpec,2));

            % CBV signals
            ACh_CBV = ProcData.data.CBV.P_ACh;
            NE_CBV = ProcData.data.CBV.P_NE;
            filtACh_CBV = ACh_CBV(startTime*samplingRate + 1:endTime*samplingRate) - RestingBaselines.manualSelection.CBV.P_ACh.(strDay).mean;
            filtNE_CBV  = NE_CBV(startTime*samplingRate + 1:endTime*samplingRate) - RestingBaselines.manualSelection.CBV.P_NE.(strDay).mean;

            % GRAB signals
            GRAB_ACh = ProcData.data.GFP.P_ACh;
            GRAB_NE  = ProcData.data.GFP.P_NE;
            filtGRAB_ACh = GRAB_ACh(startTime*samplingRate + 1:endTime*samplingRate) - RestingBaselines.manualSelection.GFP.P_ACh.(strDay).mean;
            filtGRAB_NE  = GRAB_NE(startTime*samplingRate + 1:endTime*samplingRate) - RestingBaselines.manualSelection.GFP.P_NE.(strDay).mean;

            % Pupil (safe extraction)
            if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
                trace = ProcData.data.Pupil.zDiameter;
                startIdx = startTime*samplingRate + 1;
                endIdx = min(endTime*samplingRate, numel(trace));
                pupilTrace = trace(startIdx:endIdx);
                if isfield(RestingBaselines.manualSelection,'Pupil') && ...
                   isfield(RestingBaselines.manualSelection.Pupil,'zDiameter') && ...
                   isfield(RestingBaselines.manualSelection.Pupil.zDiameter,strDay)
                    pupilTrace = pupilTrace - RestingBaselines.manualSelection.Pupil.zDiameter.(strDay).mean;
                end
            else
                pupilTrace = NaN(1,(endTime - startTime)*samplingRate);
            end

            % Store data
            data.(transition).fileDate{iqx,1} = strDay;
            data.(transition).whisk(iqx,:) = filtWhiskAngle;
            data.(transition).binforce(iqx,:) = binforce;
            data.(transition).binwhisk(iqx,:) = binwhisk;
            data.(transition).force(iqx,:) = filtforce;
            data.(transition).EMG(iqx,:) = EMG;
            data.(transition).LH_Cort(:,:,iqx) = LH_CortSpec(:,1:specSamplingRate*60);
            data.(transition).T_short = T_short(1:specSamplingRate*60);
            data.(transition).F = F;
            data.(transition).ACh_CBV(iqx,:) = filtACh_CBV;
            data.(transition).NE_CBV(iqx,:) = filtNE_CBV;
            data.(transition).GRAB_ACh(iqx,:) = filtGRAB_ACh;
            data.(transition).GRAB_NE(iqx,:) = filtGRAB_NE;
            data.(transition).Pupil(iqx,:) = pupilTrace;
            iqx = iqx + 1;
        end
    end
end

%% ===================== AVERAGING =====================
movecond = {'move_0s','move_1s','move_2s','nomove_0s','nomove_1s','nomove_2s'};
for d = 1:length(transitions)
    transition = transitions{d,1};
    if ~isfield(data,transition) || ~isfield(data.(transition),'whisk')
        warning('%s: Skipping transition %s (no data)', animalID, transition);
        continue
    end

    forcemovement = sum(data.(transition).binforce,2);
    arrayIdx = 1:length(forcemovement);
    forceidx_0s = find(forcemovement==0);
    forceidx_1s = find(forcemovement>30);
    forceidx_2s = find(forcemovement>60);
    whiskmovement = sum(data.(transition).binwhisk,2);
    whiskidx_1s = find(whiskmovement>30);
    whiskidx_2s = find(whiskmovement>60);
    whiskidx_0s = find(whiskmovement==0);

    data.(transition).nomove_0s = union(forceidx_0s,whiskidx_0s);
    data.(transition).move_1s = union(forceidx_1s,whiskidx_1s);
    data.(transition).move_2s = union(forceidx_2s,whiskidx_2s);
    data.(transition).move_0s = setdiff(arrayIdx,data.(transition).nomove_0s);
    data.(transition).nomove_1s = setdiff(arrayIdx,data.(transition).move_1s);
    data.(transition).nomove_2s = setdiff(arrayIdx,data.(transition).move_2s);

    for mvn = 1:length(movecond)
        movementname = movecond{1,mvn};
        AnalysisResults.(animalID).Transitions.(transition).(movementname).Idx = data.(transition).(movementname);
        AnalysisResults.(animalID).Transitions.(transition).(movementname).whisk = nanmean(data.(transition).whisk(data.(transition).(movementname),:),1);
        AnalysisResults.(animalID).Transitions.(transition).(movementname).force = nanmean(data.(transition).force(data.(transition).(movementname),:),1);
        AnalysisResults.(animalID).Transitions.(transition).(movementname).EMG = nanmean(data.(transition).EMG(data.(transition).(movementname),:),1);
        if isfield(data.(transition),'Pupil')
            AnalysisResults.(animalID).Transitions.(transition).(movementname).Pupil = nanmean(data.(transition).Pupil(data.(transition).(movementname),:),1);
        end
        AnalysisResults.(animalID).Transitions.(transition).(movementname).T = data.(transition).T_short;
        AnalysisResults.(animalID).Transitions.(transition).(movementname).F = data.(transition).F;
    end

    % Global averages
    AnalysisResults.(animalID).Transitions.(transition).whisk = mean(data.(transition).whisk,1);
    AnalysisResults.(animalID).Transitions.(transition).force = mean(data.(transition).force,1);
    AnalysisResults.(animalID).Transitions.(transition).EMG = mean(data.(transition).EMG,1);
    AnalysisResults.(animalID).Transitions.(transition).ACh_CBV = mean(data.(transition).ACh_CBV,1);
    AnalysisResults.(animalID).Transitions.(transition).NE_CBV = mean(data.(transition).NE_CBV,1);
    AnalysisResults.(animalID).Transitions.(transition).GRAB_ACh = mean(data.(transition).GRAB_ACh,1);
    AnalysisResults.(animalID).Transitions.(transition).GRAB_NE = mean(data.(transition).GRAB_NE,1);

    if isfield(data.(transition),'Pupil')
        AnalysisResults.(animalID).Transitions.(transition).Pupil = mean(data.(transition).Pupil,1,'omitnan');
        AnalysisResults.(animalID).Transitions.(transition).Pupil_std = std(data.(transition).Pupil,[],1,'omitnan');
        AnalysisResults.(animalID).Transitions.(transition).PupilRaw = data.(transition).Pupil;
    end
end

%% ===================== SAVE =====================
cd(rootFolder)
if firstHrs == "false"
    save('AnalysisResults.mat','AnalysisResults','-v7.3')
elseif firstHrs == "true"
    AnalysisResults_firstHrs = AnalysisResults;
    save('AnalysisResults_firstHrs','AnalysisResults_firstHrs','-v7.3')
end

end
