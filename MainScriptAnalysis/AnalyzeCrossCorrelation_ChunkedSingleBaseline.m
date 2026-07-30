function [AnalysisResults] = AnalyzeCrossCorrelation_ChunkedSingleBaseline(animalID, rootFolder, AnalysisResults)
% AnalyzeCrossCorrelation_ChunkedSingleBaseline
% -------------------------------------------------------------------------
% Cross-correlation analysis using current data organization.
%
% Updates relative to old AnalyzeCrossCorrelation_DataDivision:
%   1) Removes any FirstHours logic
%   2) Uses 15-minute chunks for Alert / Asleep / All
%   3) Alert chunk criterion: >= 12 min awake in 15 min
%   4) Asleep chunk criterion: >= 12 min asleep in 15 min
%   5) Fixes indexing bugs in the old Rest section
%   6) Applies baseline correction before filtering/detrending:
%        - Rest / Alert / Asleep / All: single-baseline correction
%        - NREM / REM: single-baseline + sleep baseline correction
%
% Notes:
%   - This function assumes the project helper functions below exist in your
%     path/environment:
%         FilterEvents_JNeurosci2022
%         RemoveInvalidData_JNeurosci2022
%         RemoveStimSleepData_IOS
%         GetFileInfo_FP OR GetFileInfo_JNeurosci2022
%         ConvertDate_FP
%   - If both GetFileInfo_FP and GetFileInfo_JNeurosci2022 exist, FP is used.
% -------------------------------------------------------------------------

%% parameters
dataTypes = {'NE_CBV','NE_GFP','ACh_CBV','ACh_GFP'};
pairTypes = {'NE_CBV','NE_GFP','ACh_CBV','ACh_GFP'};
modelType = 'Manual';

params.minTime.Rest = 5;    % seconds
params.minTime.NREM = 30;   % seconds
params.minTime.REM  = 60;   % seconds

% chunking for Alert / Asleep / All
params.chunkDurMin = 15;                     % minutes
params.scoreBinsPerMin = 12;                 % 5 s bins
params.minAwakeMinForAlert = 12;             % min awake within 15-min chunk
params.minSleepMinForAsleep = 12;            % min asleep within 15-min chunk
params.chunkDurSec = params.chunkDurMin*60;
params.chunkScoreBins = params.chunkDurMin*params.scoreBinsPerMin;      % 180
params.minAwakeBinsForAlert = params.minAwakeMinForAlert*params.scoreBinsPerMin;   % 144
params.maxAwakeBinsForAsleep = (params.chunkDurMin - params.minSleepMinForAsleep)*params.scoreBinsPerMin; % 36

% sleep baseline correction
params.sleepBaselineRelSec = [-30 -20];  % relative to NREM onset
params.sleepFallbackRelEndSec = [5 15];  % fallback after end of contiguous sleep bout

%% data location
dataLocation = fullfile(rootFolder, animalID, 'CombinedImaging');
if ~exist(dataLocation,'dir')
    error('Data directory not found: %s', dataLocation);
end
origDir = pwd;
cleanupObj = onCleanup(@() cd(origDir));
cd(dataLocation);

%% load files
RestData = loadOneStruct('*_RestData.mat', 'RestData');
SleepData = loadOneStruct('*_SleepData.mat', 'SleepData');
ScoringResults = loadOneStruct('*Manual_ScoringResults.mat', 'ScoringResults');

% Optional legacy files: loaded only if they exist, but not required here
ManualDecisions = [];
tmp = loadIfExists('*_ManualBaselineFileList.mat');
if isfield(tmp,'ManualDecisions')
    ManualDecisions = tmp.ManualDecisions;
elseif isfield(tmp,'manualDecisions')
    ManualDecisions = tmp.manualDecisions;
end

% Current single baseline file
singleBaselineFile = [];
sbStruct = dir('*_SingleBaseline.mat');
if ~isempty(sbStruct)
    singleBaselineFile = fullfile(dataLocation, sbStruct(1).name);
end

% ProcData file list
procDataFileStruct = dir('*_ProcData.mat');
procDataFiles = {procDataFileStruct.name}';

if isempty(procDataFiles)
    warning('[%s] No ProcData files found.', animalID);
    cd(rootFolder);
    save('AnalysisResults.mat','AnalysisResults','-v7.3');
    return
end

%% sampling rate
try
    samplingRate = RestData.GFP.P_ACh.CBVCamSamplingRate;
catch
    try
        samplingRate = RestData.GFP.P_ACh.RhodamineCamSamplingRate;
    catch
        samplingRate = 30;
    end
end

%% filter
[z,p,k] = butter(4,1/(samplingRate/2),'low');
[sos,g] = zp2sos(z,p,k);

%% resting criteria
RestCriteria.Fieldname = {'durations'};
RestCriteria.Comparison = {'gt'};
RestCriteria.Value = {params.minTime.Rest};

RestPuffCriteria.Fieldname = {'puffDistances'};
RestPuffCriteria.Comparison = {'gt'};
RestPuffCriteria.Value = {5};

%% caches
singleBaselineCache = [];
procDataCache = containers.Map('KeyType','char','ValueType','any');
scoringMap = buildScoringMap(ScoringResults);

%% main pair loop
for aa = 1:numel(dataTypes)
    dataType = dataTypes{aa};

    for bb = 1:numel(pairTypes)
        pairType = pairTypes{bb};

        %% =================================================================
        % REST
        % ==================================================================
        restXcVals = [];
        restLags = [];

        try
            [restLogical] = FilterEvents_JNeurosci2022(RestData.GFP.P_NE, RestCriteria);
            [puffLogical] = FilterEvents_JNeurosci2022(RestData.GFP.P_NE, RestPuffCriteria);
            combRestLogical = logical(restLogical .* puffLogical);

            restFileIDs = RestData.GFP.P_NE.fileIDs(combRestLogical,:);
            restDurations = RestData.GFP.P_NE.durations(combRestLogical,:);
            restEventTimes = RestData.GFP.P_NE.eventTimes(combRestLogical,:);

            restData = getRestSignalByType(RestData, dataType, combRestLogical);
            pairRestData = getRestSignalByType(RestData, pairType, combRestLogical);

            [finalRestData, finalRestFileIDs, ~, ~] = RemoveInvalidData_JNeurosci2022( ...
                restData, restFileIDs, restDurations, restEventTimes, ManualDecisions);
            [finalPairRestData, finalPairRestFileIDs, ~, ~] = RemoveInvalidData_JNeurosci2022( ...
                pairRestData, restFileIDs, restDurations, restEventTimes, ManualDecisions);

            catRestData = {};
            catPairRestData = {};
            cc = 1;

            for dd = 1:length(finalRestData)
                if dd > length(finalPairRestData)
                    continue
                end
                if isempty(finalRestData{dd,1}) || isempty(finalPairRestData{dd,1})
                    continue
                end
                if any(isnan(finalPairRestData{dd,1}))
                    continue
                end

                thisFileID = finalRestFileIDs{dd,1};
                if isempty(thisFileID) && dd <= length(finalPairRestFileIDs)
                    thisFileID = finalPairRestFileIDs{dd,1};
                end

                x = finalRestData{dd,1};
                y = finalPairRestData{dd,1};

                % single-baseline correction
                x = applySingleBaselineToVector(x, thisFileID, animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache);
                y = applySingleBaselineToVector(y, thisFileID, animalID, dataLocation, pairType, singleBaselineFile, singleBaselineCache);

                % minimum rest duration handling
                targetLen = round(params.minTime.Rest*samplingRate);
                if length(x) < targetLen
                    x = padWithLastValue(x, targetLen);
                    y = padWithLastValue(y, targetLen);
                else
                    x = x(1:targetLen);
                    y = y(1:targetLen);
                end

                x = filtfilt(sos,g,detrend(x,'constant'));
                y = filtfilt(sos,g,detrend(y,'constant'));

                catRestData{cc,1} = x; %#ok<AGROW>
                catPairRestData{cc,1} = y; %#ok<AGROW>
                cc = cc + 1;
            end

            if ~isempty(catRestData)
                restMaxLag = round(30*samplingRate);
                for ee = 1:length(catRestData)
                    [restXcVals(ee,:), restLags] = xcorr(catRestData{ee,1}, catPairRestData{ee,1}, restMaxLag, 'coeff'); %#ok<AGROW>
                end
            end
        catch ME
            warning('[%s] Rest analysis failed for %s vs %s: %s', animalID, dataType, pairType, ME.message);
        end

        if ~isempty(restXcVals)
            AnalysisResults.(animalID).CrossCorrelation.Rest.(dataType).(pairType).lags = restLags;
            AnalysisResults.(animalID).CrossCorrelation.Rest.(dataType).(pairType).xcVals = mean(restXcVals,1,'omitnan');
        else
            AnalysisResults.(animalID).CrossCorrelation.Rest.(dataType).(pairType).lags = [];
            AnalysisResults.(animalID).CrossCorrelation.Rest.(dataType).(pairType).xcVals = [];
        end

        %% =================================================================
        % ALERT / ASLEEP / ALL  (15-min chunking)
        % ==================================================================
        alertChunks = {};
        alertPairChunks = {};

        asleepChunks = {};
        asleepPairChunks = {};

        allChunks = {};
        allPairChunks = {};

        for cc = 1:numel(procDataFiles)
            procDataFileID = procDataFiles{cc};
            ProcData = loadProcDataCached(procDataFileID, procDataCache);

            if isempty(ProcData) || ~isfield(ProcData,'data')
                continue
            end

            fileID = getFileIDFromProcFile(procDataFileID);
            scoringLabels = {};
            if isKey(scoringMap, fileID)
                scoringLabels = scoringMap(fileID);
            end
            if isempty(scoringLabels)
                continue
            end

            % skip files with stim
            if hasStimulations(ProcData)
                continue
            end

            % require good measurement in the old sense
            if ~isfield(ProcData.data,'Pupil') || ~isfield(ProcData.data.Pupil,'zDiameter')
                continue
            end
            if any(isnan(ProcData.data.Pupil.zDiameter))
                continue
            end

            dsFs = getProcSamplingRate(ProcData, samplingRate);
            dataChunkSize = round(params.chunkDurSec*dsFs);
            scoreChunkSize = params.chunkScoreBins;

            xFull = getProcSignalByType(ProcData, dataType);
            yFull = getProcSignalByType(ProcData, pairType);
            if isempty(xFull) || isempty(yFull)
                continue
            end

            % single-baseline correction before chunking/filtering
            xFull = applySingleBaselineToVector(xFull, fileID, animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache);
            yFull = applySingleBaselineToVector(yFull, fileID, animalID, dataLocation, pairType, singleBaselineFile, singleBaselineCache);

            nChunksByScore = floor(numel(scoringLabels)/scoreChunkSize);
            nChunksByData = floor(min(numel(xFull), numel(yFull))/dataChunkSize);
            nChunks = min(nChunksByScore, nChunksByData);

            for ssl = 1:nChunks
                scoreIdx = ((ssl-1)*scoreChunkSize + 1):(ssl*scoreChunkSize);
                dataIdx  = ((ssl-1)*dataChunkSize + 1):(ssl*dataChunkSize);

                scoreLabels = scoringLabels(scoreIdx);
                nAwake = sum(strcmp(scoreLabels,'Not Sleep'));
                nSleep = numel(scoreLabels) - nAwake;

                xChunk = xFull(dataIdx);
                yChunk = yFull(dataIdx);

                % ALL
                allChunks{end+1,1} = xChunk; %#ok<AGROW>
                allPairChunks{end+1,1} = yChunk; %#ok<AGROW>

                % ALERT: >= 12 min awake in 15 min
                if nAwake >= params.minAwakeBinsForAlert
                    alertChunks{end+1,1} = xChunk; %#ok<AGROW>
                    alertPairChunks{end+1,1} = yChunk; %#ok<AGROW>
                end

                % ASLEEP: >= 12 min asleep in 15 min
                if nSleep >= params.minSleepMinForAsleep*params.scoreBinsPerMin
                    asleepChunks{end+1,1} = xChunk; %#ok<AGROW>
                    asleepPairChunks{end+1,1} = yChunk; %#ok<AGROW>
                end
            end
        end

        % ALERT
        [alertMeanXcVals, alertLags] = computeChunkXCorr(alertChunks, alertPairChunks, sos, g, samplingRate);
        AnalysisResults.(animalID).CrossCorrelation.Alert.(dataType).(pairType).lags = alertLags;
        AnalysisResults.(animalID).CrossCorrelation.Alert.(dataType).(pairType).xcVals = alertMeanXcVals;

        % ASLEEP
        [asleepMeanXcVals, asleepLags] = computeChunkXCorr(asleepChunks, asleepPairChunks, sos, g, samplingRate);
        AnalysisResults.(animalID).CrossCorrelation.Asleep.(dataType).(pairType).lags = asleepLags;
        AnalysisResults.(animalID).CrossCorrelation.Asleep.(dataType).(pairType).xcVals = asleepMeanXcVals;

        % ALL
        [allMeanXcVals, allLags] = computeChunkXCorr(allChunks, allPairChunks, sos, g, samplingRate);
        AnalysisResults.(animalID).CrossCorrelation.All.(dataType).(pairType).lags = allLags;
        AnalysisResults.(animalID).CrossCorrelation.All.(dataType).(pairType).xcVals = allMeanXcVals;

        %% =================================================================
        % NREM  (single-baseline + sleep baseline correction)
        % ==================================================================
        nremMeanXcVals = [];
        nremLags = [];
        try
            if isfield(SleepData,modelType) && isfield(SleepData.(modelType),'NREM')
                if strcmp(dataType,'ACh_CBV')
                    [NREM_finalData,NREM_fileIDs,NREM_binTimes] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).NREM.data.CBV.P_ACh, ...
                        SleepData.(modelType).NREM.FileIDs, SleepData.(modelType).NREM.BinTimes);
                elseif strcmp(dataType,'NE_CBV')
                    [NREM_finalData,NREM_fileIDs,NREM_binTimes] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).NREM.data.CBV.P_NE, ...
                        SleepData.(modelType).NREM.FileIDs, SleepData.(modelType).NREM.BinTimes);
                elseif strcmp(dataType,'ACh_GFP')
                    [NREM_finalData,NREM_fileIDs,NREM_binTimes] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).NREM.data.GFP.P_ACh, ...
                        SleepData.(modelType).NREM.FileIDs, SleepData.(modelType).NREM.BinTimes);
                else
                    [NREM_finalData,NREM_fileIDs,NREM_binTimes] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).NREM.data.GFP.P_NE, ...
                        SleepData.(modelType).NREM.FileIDs, SleepData.(modelType).NREM.BinTimes);
                end

                if strcmp(pairType,'ACh_CBV')
                    [NREM_finalPairData,~,~] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).NREM.data.CBV.P_ACh, ...
                        SleepData.(modelType).NREM.FileIDs, SleepData.(modelType).NREM.BinTimes);
                elseif strcmp(pairType,'NE_CBV')
                    [NREM_finalPairData,~,~] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).NREM.data.CBV.P_NE, ...
                        SleepData.(modelType).NREM.FileIDs, SleepData.(modelType).NREM.BinTimes);
                elseif strcmp(pairType,'ACh_GFP')
                    [NREM_finalPairData,~,~] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).NREM.data.GFP.P_ACh, ...
                        SleepData.(modelType).NREM.FileIDs, SleepData.(modelType).NREM.BinTimes);
                else
                    [NREM_finalPairData,~,~] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).NREM.data.GFP.P_NE, ...
                        SleepData.(modelType).NREM.FileIDs, SleepData.(modelType).NREM.BinTimes);
                end

                nremVals = {};
                nremPairVals = {};
                dd = 1;
                targetLen = round(params.minTime.NREM*samplingRate);

                for cc = 1:length(NREM_finalData)
                    if cc > length(NREM_finalPairData) || cc > length(NREM_fileIDs) || cc > length(NREM_binTimes)
                        continue
                    end
                    if isempty(NREM_finalData{cc,1}) || isempty(NREM_finalPairData{cc,1})
                        continue
                    end
                    if any(isnan(NREM_finalPairData{cc,1}))
                        continue
                    end
                    if numel(NREM_finalData{cc,1}) < targetLen || numel(NREM_finalPairData{cc,1}) < targetLen
                        continue
                    end

                    fileID = NREM_fileIDs{cc,1};
                    binTimes = NREM_binTimes{cc,1};

                    x = NREM_finalData{cc,1}(1:targetLen);
                    y = NREM_finalPairData{cc,1}(1:targetLen);

                    x = applySingleBaselineToVector(x, fileID, animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache);
                    y = applySingleBaselineToVector(y, fileID, animalID, dataLocation, pairType, singleBaselineFile, singleBaselineCache);

                    x = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, ProcData, procDataCache, ...
                        animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache, scoringMap, params, 'NREM');
                    y = applySleepBaselineCorrectionToEpisode(y, fileID, binTimes, ProcData, procDataCache, ...
                        animalID, dataLocation, pairType, singleBaselineFile, singleBaselineCache, scoringMap, params, 'NREM');

                    x = filtfilt(sos,g,detrend(x,'constant'));
                    y = filtfilt(sos,g,detrend(y,'constant'));

                    nremVals{dd,1} = x; %#ok<AGROW>
                    nremPairVals{dd,1} = y; %#ok<AGROW>
                    dd = dd + 1;
                end

                [nremMeanXcVals, nremLags] = computeChunkXCorr(nremVals, nremPairVals, sos, g, samplingRate, false);
            end
        catch ME
            warning('[%s] NREM analysis failed for %s vs %s: %s', animalID, dataType, pairType, ME.message);
        end

        AnalysisResults.(animalID).CrossCorrelation.NREM.(dataType).(pairType).lags = nremLags;
        AnalysisResults.(animalID).CrossCorrelation.NREM.(dataType).(pairType).xcVals = nremMeanXcVals;

        %% =================================================================
        % REM  (single-baseline + sleep baseline correction)
        % ==================================================================
        remMeanXcVals = [];
        remLags = [];
        try
            if isfield(SleepData,modelType) && isfield(SleepData.(modelType),'REM')
                if strcmp(dataType,'ACh_CBV')
                    [REM_finalData,REM_fileIDs,REM_binTimes] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).REM.data.CBV.P_ACh, ...
                        SleepData.(modelType).REM.FileIDs, SleepData.(modelType).REM.BinTimes);
                elseif strcmp(dataType,'NE_CBV')
                    [REM_finalData,REM_fileIDs,REM_binTimes] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).REM.data.CBV.P_NE, ...
                        SleepData.(modelType).REM.FileIDs, SleepData.(modelType).REM.BinTimes);
                elseif strcmp(dataType,'ACh_GFP')
                    [REM_finalData,REM_fileIDs,REM_binTimes] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).REM.data.GFP.P_ACh, ...
                        SleepData.(modelType).REM.FileIDs, SleepData.(modelType).REM.BinTimes);
                else
                    [REM_finalData,REM_fileIDs,REM_binTimes] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).REM.data.GFP.P_NE, ...
                        SleepData.(modelType).REM.FileIDs, SleepData.(modelType).REM.BinTimes);
                end

                if strcmp(pairType,'ACh_CBV')
                    [REM_finalPairData,~,~] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).REM.data.CBV.P_ACh, ...
                        SleepData.(modelType).REM.FileIDs, SleepData.(modelType).REM.BinTimes);
                elseif strcmp(pairType,'NE_CBV')
                    [REM_finalPairData,~,~] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).REM.data.CBV.P_NE, ...
                        SleepData.(modelType).REM.FileIDs, SleepData.(modelType).REM.BinTimes);
                elseif strcmp(pairType,'ACh_GFP')
                    [REM_finalPairData,~,~] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).REM.data.GFP.P_ACh, ...
                        SleepData.(modelType).REM.FileIDs, SleepData.(modelType).REM.BinTimes);
                else
                    [REM_finalPairData,~,~] = RemoveStimSleepData_IOS( ...
                        animalID, SleepData.(modelType).REM.data.GFP.P_NE, ...
                        SleepData.(modelType).REM.FileIDs, SleepData.(modelType).REM.BinTimes);
                end

                remVals = {};
                remPairVals = {};
                dd = 1;
                targetLen = round(params.minTime.REM*samplingRate);

                for cc = 1:length(REM_finalData)
                    if cc > length(REM_finalPairData) || cc > length(REM_fileIDs) || cc > length(REM_binTimes)
                        continue
                    end
                    if isempty(REM_finalData{cc,1}) || isempty(REM_finalPairData{cc,1})
                        continue
                    end
                    if any(isnan(REM_finalPairData{cc,1}))
                        continue
                    end
                    if numel(REM_finalData{cc,1}) < targetLen || numel(REM_finalPairData{cc,1}) < targetLen
                        continue
                    end

                    fileID = REM_fileIDs{cc,1};
                    binTimes = REM_binTimes{cc,1};

                    x = REM_finalData{cc,1}(1:targetLen);
                    y = REM_finalPairData{cc,1}(1:targetLen);

                    x = applySingleBaselineToVector(x, fileID, animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache);
                    y = applySingleBaselineToVector(y, fileID, animalID, dataLocation, pairType, singleBaselineFile, singleBaselineCache);

                    x = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, ProcData, procDataCache, ...
                        animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache, scoringMap, params, 'REM');
                    y = applySleepBaselineCorrectionToEpisode(y, fileID, binTimes, ProcData, procDataCache, ...
                        animalID, dataLocation, pairType, singleBaselineFile, singleBaselineCache, scoringMap, params, 'REM');

                    x = filtfilt(sos,g,detrend(x,'constant'));
                    y = filtfilt(sos,g,detrend(y,'constant'));

                    remVals{dd,1} = x; %#ok<AGROW>
                    remPairVals{dd,1} = y; %#ok<AGROW>
                    dd = dd + 1;
                end

                [remMeanXcVals, remLags] = computeChunkXCorr(remVals, remPairVals, sos, g, samplingRate, false);
            end
        catch ME
            warning('[%s] REM analysis failed for %s vs %s: %s', animalID, dataType, pairType, ME.message);
        end

        AnalysisResults.(animalID).CrossCorrelation.REM.(dataType).(pairType).lags = remLags;
        AnalysisResults.(animalID).CrossCorrelation.REM.(dataType).(pairType).xcVals = remMeanXcVals;
    end
end

%% save
cd(rootFolder);
save('AnalysisResults.mat','AnalysisResults','-v7.3');

end

%% =========================================================================
% Helpers
% =========================================================================
function S = loadOneStruct(pattern, varName)
d = dir(pattern);
if isempty(d)
    error('Could not find file matching pattern: %s', pattern);
end
tmp = load(d(1).name,'-mat');
if isfield(tmp,varName)
    S = tmp.(varName);
else
    fns = fieldnames(tmp);
    S = tmp.(fns{1});
end
end

function S = loadIfExists(pattern)
S = struct();
d = dir(pattern);
if ~isempty(d)
    tmp = load(d(1).name,'-mat');
    fns = fieldnames(tmp);
    for i = 1:numel(fns)
        S.(fns{i}) = tmp.(fns{i});
    end
end
end

function scoringMap = buildScoringMap(ScoringResults)
scoringMap = containers.Map('KeyType','char','ValueType','any');
if ~isfield(ScoringResults,'fileIDs') || ~isfield(ScoringResults,'labels')
    return
end
for i = 1:numel(ScoringResults.fileIDs)
    try
        scoringMap(char(ScoringResults.fileIDs{i})) = ScoringResults.labels{i};
    catch
    end
end
end

function ProcData = loadProcDataCached(procDataFileID, procDataCache)
if isKey(procDataCache, procDataFileID)
    ProcData = procDataCache(procDataFileID);
    return
end
tmp = load(procDataFileID,'ProcData');
if isfield(tmp,'ProcData')
    ProcData = tmp.ProcData;
else
    ProcData = [];
end
procDataCache(procDataFileID) = ProcData;
end

function tf = hasStimulations(ProcData)
tf = false;
try
    if isfield(ProcData.data,'stimulations') && isfield(ProcData.data.stimulations,'LPadSol')
        tf = ~isempty(ProcData.data.stimulations.LPadSol);
        return
    end
catch
end
try
    if isfield(ProcData.data,'solenoids') && isfield(ProcData.data.solenoids,'LPadSol')
        tf = ~isempty(ProcData.data.solenoids.LPadSol);
        return
    end
catch
end
end

function fs = getProcSamplingRate(ProcData, defaultFs)
fs = defaultFs;
try
    if isfield(ProcData,'notes') && isfield(ProcData.notes,'dsFs') && ~isempty(ProcData.notes.dsFs)
        fs = ProcData.notes.dsFs;
    end
catch
end
end

function fileID = getFileIDFromProcFile(procDataFileID)
fileID = '';
try
    if exist('GetFileInfo_FP','file') == 2
        [~,~,fileID] = GetFileInfo_FP(procDataFileID);
        return
    elseif exist('GetFileInfo_JNeurosci2022','file') == 2
        [~,~,fileID] = GetFileInfo_JNeurosci2022(procDataFileID);
        return
    end
catch
end

tok = regexp(procDataFileID,'^[^_]+_(.*?)_ProcData\.mat$','tokens','once');
if ~isempty(tok)
    fileID = tok{1};
end
end

function strDay = getDayStringFromFileID(fileID, animalID, dataLocation)
strDay = '';
procMatch = dir(fullfile(dataLocation, sprintf('%s_%s*_ProcData.mat', animalID, fileID)));
if isempty(procMatch)
    return
end
procName = procMatch(1).name;
try
    if exist('GetFileInfo_FP','file') == 2 && exist('ConvertDate_FP','file') == 2
        [~,fileDate,~] = GetFileInfo_FP(procName);
        strDay = ConvertDate_FP(fileDate);
        return
    elseif exist('GetFileInfo_JNeurosci2022','file') == 2 && exist('ConvertDate_FP','file') == 2
        [~,fileDate,~] = GetFileInfo_JNeurosci2022(procName);
        strDay = ConvertDate_FP(fileDate);
        return
    end
catch
end
end

function x = getProcSignalByType(ProcData, sigType)
x = [];
switch sigType
    case 'ACh_CBV'
        if isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_ACh')
            x = ProcData.data.CBV.P_ACh;
        end
    case 'NE_CBV'
        if isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_NE')
            x = ProcData.data.CBV.P_NE;
        end
    case 'ACh_GFP'
        if isfield(ProcData.data,'GFP') && isfield(ProcData.data.GFP,'P_ACh')
            x = ProcData.data.GFP.P_ACh;
        end
    case 'NE_GFP'
        if isfield(ProcData.data,'GFP') && isfield(ProcData.data.GFP,'P_NE')
            x = ProcData.data.GFP.P_NE;
        end
end
if ~isempty(x)
    x = double(x(:))';
end
end

function X = getRestSignalByType(RestData, sigType, logicalMask)
switch sigType
    case 'ACh_CBV'
        X = RestData.CBV.P_ACh.data(logicalMask,:);
    case 'NE_CBV'
        X = RestData.CBV.P_NE.data(logicalMask,:);
    case 'ACh_GFP'
        X = RestData.GFP.P_ACh.data(logicalMask,:);
    case 'NE_GFP'
        X = RestData.GFP.P_NE.data(logicalMask,:);
    otherwise
        X = [];
end
end

function [meanXc, lags] = computeChunkXCorr(xChunks, yChunks, sos, g, samplingRate, doPreFilter)
if nargin < 6
    doPreFilter = true;
end

meanXc = [];
lags = [];

if isempty(xChunks) || isempty(yChunks)
    return
end

xcVals = [];
maxLag = round(30*samplingRate);

for i = 1:min(length(xChunks), length(yChunks))
    x = xChunks{i,1};
    y = yChunks{i,1};

    if isempty(x) || isempty(y)
        continue
    end

    if doPreFilter
        x = filtfilt(sos,g,detrend(x,'constant'));
        y = filtfilt(sos,g,detrend(y,'constant'));
    end

    minLen = min(length(x), length(y));
    if minLen < 2
        continue
    end
    x = x(1:minLen);
    y = y(1:minLen);

    [xcVals(end+1,:), lags] = xcorr(x, y, maxLag, 'coeff'); %#ok<AGROW>
end

if ~isempty(xcVals)
    meanXc = mean(xcVals,1,'omitnan');
end
end

function xPad = padWithLastValue(x, targetLen)
x = x(:)';
if isempty(x)
    xPad = nan(1,targetLen);
    return
end
if length(x) >= targetLen
    xPad = x(1:targetLen);
else
    xPad = [x, repmat(x(end), 1, targetLen - length(x))];
end
end

function x = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache)
if isempty(x) || isempty(fileID) || isempty(singleBaselineFile)
    return
end

[strDay, okDay] = getDayForFileIDCached(fileID, animalID, dataLocation);
if ~okDay
    return
end

[mu, okMu, singleBaselineCache] = lookupSingleBaselineMean(singleBaselineFile, singleBaselineCache, strDay, sigType);
if okMu && isfinite(mu)
    x = x - mu;
end
end

function [strDay, ok] = getDayForFileIDCached(fileID, animalID, dataLocation)
strDay = getDayStringFromFileID(fileID, animalID, dataLocation);
ok = ~isempty(strDay);
end

function [mu, ok, cache] = lookupSingleBaselineMean(singleBaselineFile, cache, strDay, sigType)
mu = NaN; ok = false;

if isempty(singleBaselineFile) || ~exist(singleBaselineFile,'file')
    return
end

if isempty(cache)
    tmp = load(singleBaselineFile,'-mat');
    fns = fieldnames(tmp);
    cache = tmp.(fns{1});
end

if ~isfield(cache,'global') || ~isfield(cache.global, strDay)
    return
end

rec = cache.global.(strDay);
stats = [];
if isfield(rec,'stats')
    stats = rec.stats;
elseif isfield(rec,'manualSelection') && isfield(rec.manualSelection,'stats')
    stats = rec.manualSelection.stats;
end
if isempty(stats)
    return
end

try
    switch sigType
        case 'CBV_P_NE'
            mu = stats.CBV.P_NE.mean;
        case 'CBV_P_ACh'
            mu = stats.CBV.P_ACh.mean;
        case 'GFP_P_NE'
            mu = stats.GFP.P_NE.mean;
        case 'GFP_P_ACh'
            mu = stats.GFP.P_ACh.mean;
        case 'NE_CBV'
            mu = stats.CBV.P_NE.mean;
        case 'ACh_CBV'
            mu = stats.CBV.P_ACh.mean;
        case 'NE_GFP'
            mu = stats.GFP.P_NE.mean;
        case 'ACh_GFP'
            mu = stats.GFP.P_ACh.mean;
        otherwise
            mu = NaN;
    end
    ok = isfinite(mu);
catch
    mu = NaN; ok = false;
end
end

function x = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, ~, procDataCache, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache, scoringMap, params, sleepState)
if isempty(x) || isempty(fileID) || isempty(binTimes)
    return
end

procFile = findProcFileByFileID(dataLocation, animalID, fileID);
if isempty(procFile)
    return
end
ProcData = loadProcDataCached(procFile, procDataCache);
if isempty(ProcData) || ~isfield(ProcData,'data')
    return
end

fullSig = getProcSignalByType(ProcData, sigType);
if isempty(fullSig)
    return
end

% apply single baseline to continuous signal first
fullSig = applySingleBaselineToVector(fullSig, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache);

labels = {};
if isKey(scoringMap, fileID)
    labels = scoringMap(fileID);
end

episodeOnsetSec = min(binTimes(:));
episodeEndSec = max(binTimes(:)) + 5;

% find anchor NREM onset
anchorSec = findNearestPriorNREMOnsetSec(labels, episodeOnsetSec, sleepState);

% preferred baseline window: [-30 -20] before NREM onset
if isfinite(anchorSec)
    b0Sec = anchorSec + params.sleepBaselineRelSec(1);
    b1Sec = anchorSec + params.sleepBaselineRelSec(2);
else
    b0Sec = NaN;
    b1Sec = NaN;
end

% fallback after contiguous sleep bout end
if ~isfinite(b0Sec) || b0Sec < 0 || b1Sec <= b0Sec
    sleepEndSec = findContiguousSleepBoutEndSec(labels, episodeOnsetSec, episodeEndSec);
    b0Sec = sleepEndSec + params.sleepFallbackRelEndSec(1);
    b1Sec = sleepEndSec + params.sleepFallbackRelEndSec(2);
end

N = numel(fullSig);
[b0,b1,ok] = sec2indsLocal(b0Sec, b1Sec, getProcSamplingRate(ProcData, 30), N);
if ~ok
    return
end

bmu = mean(fullSig(b0:b1), 'omitnan');
if isfinite(bmu)
    x = x - bmu;
end
end

function anchorSec = findNearestPriorNREMOnsetSec(labels, episodeOnsetSec, sleepState)
anchorSec = NaN;
if isempty(labels)
    return
end

episodeOnsetBin = max(1, floor(episodeOnsetSec/5) + 1);
episodeOnsetBin = min(episodeOnsetBin, numel(labels));

% all NREM bout starts up to current onset
nremStarts = [];
for i = 1:numel(labels)
    isNREM = strcmp(labels{i}, 'NREM Sleep');
    prevIsNREM = i > 1 && strcmp(labels{i-1}, 'NREM Sleep');
    if isNREM && ~prevIsNREM
        nremStarts(end+1) = i; %#ok<AGROW>
    end
end

if isempty(nremStarts)
    return
end

priorStarts = nremStarts(nremStarts <= episodeOnsetBin);
if isempty(priorStarts)
    return
end

switch upper(sleepState)
    case 'NREM'
        anchorBin = priorStarts(end);   % usually current NREM onset
    case 'REM'
        anchorBin = priorStarts(end);   % nearest prior NREM onset
    otherwise
        anchorBin = priorStarts(end);
end

anchorSec = (anchorBin - 1)*5;
end

function sleepEndSec = findContiguousSleepBoutEndSec(labels, episodeOnsetSec, defaultEndSec)
sleepEndSec = defaultEndSec;
if isempty(labels)
    return
end

startBin = max(1, floor(episodeOnsetSec/5) + 1);
startBin = min(startBin, numel(labels));
lastSleepBin = startBin;

for i = startBin:numel(labels)
    if strcmp(labels{i}, 'Not Sleep')
        break
    end
    lastSleepBin = i;
end

sleepEndSec = lastSleepBin*5;
end

function [i0,i1,ok] = sec2indsLocal(t0, t1, Fs, N)
ok = false;
i0 = NaN; i1 = NaN;
if ~isfinite(t0) || ~isfinite(t1) || t1 <= t0
    return
end
i0 = max(1, floor(t0*Fs) + 1);
i1 = min(N, floor(t1*Fs));
ok = i1 > i0 && i0 >= 1 && i1 <= N;
end

function procFile = findProcFileByFileID(dataLocation, animalID, fileID)
procFile = '';
d = dir(fullfile(dataLocation, sprintf('%s_%s*_ProcData.mat', animalID, fileID)));
if ~isempty(d)
    procFile = d(1).name;
end
end