function [AnalysisResults] = AnalyzeTransitionalAverages_FP_Movements_GRABNE_Pupil(animalID,saveFigs,rootFolder,AnalysisResults,firstHrs)
%________________________________________________________________________________________________________________________
%
%   Purpose: Extract pupil diameter (zDiameter) during transitions only
%            Safe for animals lacking REM transitions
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

%% Build joined table of labels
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

%% Convert sleep labels to numeric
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

%% Identify transitions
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

%% Remove missing transitions (e.g., no REM)
transitionList = fieldnames(data);
transitions = intersect(transitions, transitionList); % keep only valid ones

%% ================= Pupil Extraction =================
for h = 1:length(transitions)
    transition = transitions{h};
    iqx = 1;
    for i = 1:length(data.(transition).files)
        file = data.(transition).files{i,1};
        startBin = data.(transition).startInd(i,1);
        if startBin > 1 && startBin < (624 - 12)
            [animalID,fileDate,fileID] = GetFileInfo_FP(file);
            strDay = ConvertDate_FP(fileDate);
            procDataFileID = [animalID '_' fileID '_ProcData.mat'];
            if ~isfile(procDataFileID)
                continue
            end
            load(procDataFileID)

            startTime = (startBin - 1)*5;
            endTime   = startTime + (12*5);

            % Safe pupil extraction
            if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
                trace = ProcData.data.Pupil.zDiameter;
                startIdx = startTime*samplingRate + 1;
                endIdx   = min(endTime*samplingRate, numel(trace));
                pupilTrace = trace(startIdx:endIdx);
                if isfield(RestingBaselines.manualSelection,'Pupil') && ...
                   isfield(RestingBaselines.manualSelection.Pupil,'zDiameter') && ...
                   isfield(RestingBaselines.manualSelection.Pupil.zDiameter,strDay)
                    pupilTrace = pupilTrace - RestingBaselines.manualSelection.Pupil.zDiameter.(strDay).mean;
                end
            else
                pupilTrace = NaN(1,(endTime - startTime)*samplingRate);
            end

            data.(transition).Pupil(iqx,:) = pupilTrace;
            iqx = iqx + 1;
        end
    end

    % Skip empty transitions safely
    if ~isfield(data.(transition),'Pupil') || isempty(data.(transition).Pupil)
        warning('%s: No valid pupil data for transition %s', animalID, transition);
        continue
    end

    % Average and store
    AnalysisResults.(animalID).Transitions.(transition).Pupil = mean(data.(transition).Pupil,1,'omitnan');
    AnalysisResults.(animalID).Transitions.(transition).Pupil_std = std(data.(transition).Pupil,[],1,'omitnan');
    AnalysisResults.(animalID).Transitions.(transition).PupilRaw = data.(transition).Pupil;
end

%% Save back
cd(rootFolder)
if firstHrs == "false"
    save('AnalysisResults.mat','AnalysisResults','-v7.3')
elseif firstHrs == "true"
    AnalysisResults_firstHrs = AnalysisResults;
    save('AnalysisResults_firstHrs','AnalysisResults_firstHrs','-v7.3')
end

end
