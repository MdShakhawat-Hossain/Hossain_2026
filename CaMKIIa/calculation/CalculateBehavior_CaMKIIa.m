function [AnalysisResults] = CalculateBehavior_CaMKIIa(sourceDir, animalID,rootFolder,AnalysisResults)
% PURPOSE Fresh CaMKIIa calculation with separate read-only input and output paths.
% INPUT sourceDir (CombinedImaging), followed by original arguments below.
% OUTPUT original numerical structure; blocks 1-4 are saved by the runner.
% SOURCE MainAnalysisFunctions/AnalyzeBehavioralDistributions_GRABNE.m (original unchanged).
% SAFETY sourceDir is read only; rootFolder/output working directory is in tests.
AssertCalculationPaths_CaMKIIa(sourceDir,rootFolder);
originalDirectory=pwd; directoryCleanup=onCleanup(@()cd(originalDirectory)); %#ok<NASGU>
%________________________________________________________________________________________________________________________
% Written by Kevin L. Turner
% The Pennsylvania State University, Dept. of Biomedical Engineering
% https://github.com/KL-Turner
%________________________________________________________________________________________________________________________
%
%   Purpose: Analyze the arousal-state distribution of different behavioral measurements (IOS)
%________________________________________________________________________________________________________________________

%% function parameters
%% only run analysis for valid animal IDs
% if any(strcmp(animalIDs,animalID))
    dataLocation = sourceDir;
    cd(dataLocation)
    % character list of all ProcData files
    procDataFileStruct = dir('*_ProcData.mat');
    procDataFiles = {procDataFileStruct.name}';
    procDataFileIDs = char(procDataFiles);
    % find and load RestData.mat struct
    forestModelID = [animalID '_Manual_ScoringResults.mat'];
    load(forestModelID,'-mat')
    % find and load RestingBaselines.mat strut
    baselineDataFileStruct = dir('*_RestingBaselines.mat');
    baselineDataFile = {baselineDataFileStruct.name}';
    baselineDataFileID = char(baselineDataFile);
    load(baselineDataFileID)
    % lowpass filter
    samplingRate = 30;
    [z,p,k] = butter(4,10/(samplingRate/2),'low');
    [sos,g] = zp2sos(z,p,k);
    %% go through each file ID and create determine the average EMG
    awakeEMG = []; nremEMG = []; remEMG = [];
    awakeWhisk = []; nremWhisk = []; remWhisk = [];
    for aa = 1:size(procDataFileIDs,1)
        procDataFileID = procDataFileIDs(aa,:);
        [~,fileDate,fileID] = GetFileInfo_IOS_CaMKIIa(procDataFileID);
        strDay = ConvertDate_IOS_CaMKIIa(fileDate);
        load(procDataFileID,'-mat')
        for bb = 1:length(ScoringResults.fileIDs)
            if strcmp(fileID,ScoringResults.fileIDs{bb,1}) == true
                labels = ScoringResults.labels{bb,1};
            end
        end
        % process data for subdividing
        EMG_prefilt = (ProcData.data.EMG.emg - RestingBaselines.manualSelection.EMG.emg.(strDay).mean);
        % replace any nan values
        if sum(isinf(EMG_prefilt)|isnan(EMG_prefilt)) 
        Dummy_EMG_prefilt = EMG_prefilt;
        Dummy_EMG_prefilt(isinf(EMG_prefilt)|isnan(EMG_prefilt)) = [];
        EMG_prefilt(isinf(EMG_prefilt)|isnan(EMG_prefilt)) = nanmean(Dummy_EMG_prefilt);
        end
        

        EMG = filtfilt(sos,g,EMG_prefilt);
        
        whiskers = ProcData.data.whiskerAngle;
        for cc = 1:length(labels)
            label = labels{cc,1};
            if cc == 1
                startPoint = 1;
                endPoint = 5*samplingRate;
                startPoint2 = 1;
                endPoint2 = 5;
            else
                startPoint = (cc-1)*5*samplingRate + 1;
                endPoint = cc*5*samplingRate;
                startPoint2 = (cc-1)*5 + 1;
                endPoint2 = cc*5;
            end
            if strcmp(label,'Not Sleep') == true
                awakeEMG = vertcat(awakeEMG,EMG(startPoint:endPoint)); %#ok<*AGROW>
                awakeWhisk = vertcat(awakeWhisk,whiskers(startPoint:endPoint));
            elseif strcmp(label,'NREM Sleep') == true
                nremEMG = vertcat(nremEMG,EMG(startPoint:endPoint));
                nremWhisk = vertcat(nremWhisk,whiskers(startPoint:endPoint));
            elseif strcmp(label,'REM Sleep') == true
                remEMG = vertcat(remEMG,EMG(startPoint:endPoint));
                remWhisk = vertcat(remWhisk,whiskers(startPoint:endPoint));
            end
        end
    end
    % save results
    AnalysisResults.(animalID).BehaviorDistributions = [];
    AnalysisResults.(animalID).BehaviorDistributions.Awake.EMG = mean(awakeEMG,2);
    AnalysisResults.(animalID).BehaviorDistributions.Awake.Whisk = var(awakeWhisk,0,2);
    AnalysisResults.(animalID).BehaviorDistributions.NREM.EMG = mean(nremEMG,2);
    AnalysisResults.(animalID).BehaviorDistributions.NREM.Whisk = var(nremWhisk,0,2);
    AnalysisResults.(animalID).BehaviorDistributions.REM.EMG = mean(remEMG,2);
    AnalysisResults.(animalID).BehaviorDistributions.REM.Whisk = var(remWhisk,0,2);
% end
 % save data
    cd(rootFolder)
    % Saved separately by the main script.

end

