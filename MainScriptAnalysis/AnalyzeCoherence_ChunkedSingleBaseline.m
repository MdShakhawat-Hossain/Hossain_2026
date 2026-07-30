function [AnalysisResults] = AnalyzeCoherence_ChunkedSingleBaseline(animalID, rootFolder, AnalysisResults, varargin)
% AnalyzeCoherence_ChunkedSingleBaseline
% -------------------------------------------------------------------------
% Coherence analysis between selected signal pairs using current data layout.
%
% CURRENT ACTIVE STATES
%   - Alert
%   - Asleep
%   - All
%
% AVAILABLE BUT CURRENTLY INACTIVE
%   - Rest
%   - NREM
%   - REM
%
% FILE EXCLUSION RULES FOR FILE-BASED STATES (Alert / Asleep / All)
%   1) Exclude entire file if ANY field in ProcData.data.stimulations is non-empty
%   2) Exclude the FIRST file of each day (earliest HH_MM_SS within each YYMMDD)
%
% CHUNK RULES FOR Alert / Asleep / All
%   - 15 min chunks
%   - Alert:  >= 12 min awake within 15 min
%   - Asleep: >= 12 min asleep within 15 min
%   - All:    all valid 15 min chunks
%
% BASELINE CORRECTION
%   - Alert / Asleep / All: single-baseline correction
%   - Rest / NREM / REM code retained but inactive for now
%
% PAIR OPTIONS
%   - 'NE_CBV_NE_GFP'    (default)
%   - 'ACh_CBV_ACh_GFP'
%   - 'NE_GFP_Pupil'
%   - 'ACh_GFP_Pupil'
%
% EXAMPLE
%   AnalysisResults = AnalyzeCoherence_ChunkedSingleBaseline( ...
%       animalID, rootFolder, AnalysisResults, ...
%       'pairType', 'ACh_CBV_ACh_GFP');
% -------------------------------------------------------------------------

%% --------------------------- parse inputs ---------------------------
p = inputParser;
addParameter(p,'pairType','NE_CBV_NE_GFP',@(s)ischar(s)||isstring(s));
parse(p,varargin{:});
opt = p.Results;
opt.pairType = char(string(opt.pairType));

[sig1Type, sig2Type] = resolvePairType(opt.pairType);
pairLabel1 = sig1Type;
pairLabel2 = sig2Type;

%% --------------------------- parameters ----------------------------
modelType = 'Manual';

params.minTime.Rest = 10;   % seconds
params.minTime.NREM = 30;   % seconds
params.minTime.REM  = 60;   % seconds

params.chunkDurMin = 15;
params.scoreBinsPerMin = 12;  % 5 s scoring bins
params.chunkDurSec = params.chunkDurMin*60;
params.chunkScoreBins = params.chunkDurMin*params.scoreBinsPerMin;   % 180

params.minAwakeMinForAlert = 12;
params.minSleepMinForAsleep = 12;
params.minAwakeBinsForAlert = params.minAwakeMinForAlert*params.scoreBinsPerMin;   % 144
params.minSleepBinsForAsleep = params.minSleepMinForAsleep*params.scoreBinsPerMin; % 144

params.sleepBaselineRelSec = [-30 -20];
params.sleepFallbackRelEndSec = [5 15];

% coherencyc params by state
cohParams.Rest.tapers   = [2,3];
cohParams.Rest.pad      = 1;
cohParams.Rest.fpass    = [0,1];
cohParams.Rest.trialave = 1;
cohParams.Rest.err      = [2,0.05];

cohParams.Alert         = cohParams.Rest;
cohParams.Alert.tapers  = [2,3];

cohParams.Asleep        = cohParams.Rest;
cohParams.Asleep.tapers = [2,3];

cohParams.All           = cohParams.Rest;
cohParams.All.tapers    = [2,3];

cohParams.NREM          = cohParams.Rest;
cohParams.NREM.tapers   = [2,3];

cohParams.REM           = cohParams.Rest;
cohParams.REM.tapers    = [2,3];

%% --------------------------- active states -------------------------
% Keep Rest/NREM/REM available but inactive for now.
runStates.Rest   = false;
runStates.Alert  = true;
runStates.Asleep = true;
runStates.All    = true;
runStates.NREM   = false;
runStates.REM    = false;
%% --------------------------- file filtering -------------------------
useFileExclusion = false;   % ← set to false to include ALL files
%% --------------------------- paths/files ---------------------------
dataLocation = fullfile(rootFolder, animalID, 'CombinedImaging');
if ~exist(dataLocation,'dir')
    error('Data directory not found: %s', dataLocation);
end

origDir = pwd;
cleanupObj = onCleanup(@() cd(origDir)); %#ok<NASGU>
cd(dataLocation);

RestData = loadOneStruct('*_RestData.mat', 'RestData');
SleepData = loadOneStruct('*_SleepData.mat', 'SleepData');
ScoringResults = loadOneStruct('*Manual_ScoringResults.mat', 'ScoringResults');

ManualDecisions = [];
tmp = loadIfExists('*_ManualBaselineFileList.mat');
if isfield(tmp,'ManualDecisions')
    ManualDecisions = tmp.ManualDecisions;
elseif isfield(tmp,'manualDecisions')
    ManualDecisions = tmp.manualDecisions;
end

singleBaselineFile = [];
sbStruct = dir('*_SingleBaseline.mat');
if ~isempty(sbStruct)
    singleBaselineFile = fullfile(dataLocation, sbStruct(1).name);
end

procDataFileStruct = dir('*_ProcData.mat');
procDataFiles = {procDataFileStruct.name}';

if isempty(procDataFiles)
    warning('[%s] No ProcData files found.', animalID);
    cd(rootFolder);
    save('AnalysisResults.mat','AnalysisResults','-v7.3');
    return
end

%% ---------------------- file eligibility cache ---------------------
if useFileExclusion
    eligibilityCacheFile = fullfile(dataLocation, [animalID '_CoherenceEligibleProcFiles.mat']);
    eligibleFileMap = buildEligibleProcFileMap(procDataFiles, eligibilityCacheFile);
else
    % include ALL files
    eligibleFileMap = containers.Map('KeyType','char','ValueType','logical');
    for i = 1:numel(procDataFiles)
        eligibleFileMap(procDataFiles{i}) = true;
    end
end
%% --------------------------- sampling rate -------------------------
try
    samplingRate = RestData.GFP.P_ACh.CBVCamSamplingRate;
catch
    try
        samplingRate = RestData.GFP.P_ACh.RhodamineCamSamplingRate;
    catch
        samplingRate = 30;
    end
end

%% --------------------------- rest criteria -------------------------
RestCriteria.Fieldname = {'durations'};
RestCriteria.Comparison = {'gt'};
RestCriteria.Value = {params.minTime.Rest};

RestPuffCriteria.Fieldname = {'puffDistances'};
RestPuffCriteria.Comparison = {'gt'};
RestPuffCriteria.Value = {10};

%% --------------------------- caches -------------------------------
singleBaselineCache = [];
procDataCache = containers.Map('KeyType','char','ValueType','any');
scoringMap = buildScoringMap(ScoringResults);

%% =================================================================
% Rest (inactive for now, code retained)
% ==================================================================
if runStates.Rest
    restMat1 = [];
    restMat2 = [];
    try
        [restLogical] = FilterEvents_JNeurosci2022(RestData.GFP.P_NE, RestCriteria);
    catch
        [restLogical] = FilterEvents_IOS(RestData.GFP.P_NE, RestCriteria);
    end
    try
        [puffLogical] = FilterEvents_JNeurosci2022(RestData.GFP.P_NE, RestPuffCriteria);
    catch
        [puffLogical] = FilterEvents_IOS(RestData.GFP.P_NE, RestPuffCriteria);
    end
    combRestLogical = logical(restLogical .* puffLogical);

    restFileIDs = RestData.GFP.P_NE.fileIDs(combRestLogical,:);
    restEventTimes = RestData.GFP.P_NE.eventTimes(combRestLogical,:);
    restDurations = RestData.GFP.P_NE.durations(combRestLogical,:);

    restData1 = getRestSignalByType(RestData, sig1Type, combRestLogical);
    restData2 = getRestSignalByType(RestData, sig2Type, combRestLogical);

    if ~isempty(restData1) && ~isempty(restData2)
        try
            [finalRestData1, finalRestFileIDs1, ~, ~] = RemoveInvalidData_JNeurosci2022(restData1, restFileIDs, restDurations, restEventTimes, ManualDecisions);
            [finalRestData2, finalRestFileIDs2, ~, ~] = RemoveInvalidData_JNeurosci2022(restData2, restFileIDs, restDurations, restEventTimes, ManualDecisions);
        catch
            [finalRestData1, finalRestFileIDs1, ~, ~] = RemoveInvalidData_IOS(restData1, restFileIDs, restDurations, restEventTimes, ManualDecisions);
            [finalRestData2, finalRestFileIDs2, ~, ~] = RemoveInvalidData_IOS(restData2, restFileIDs, restDurations, restEventTimes, ManualDecisions);
        end

        targetLen = round(params.minTime.Rest*samplingRate);
        good1 = {};
        good2 = {};
        gg = 1;
        for ii = 1:length(finalRestData1)
            if ii > length(finalRestData2)
                continue
            end
            if isempty(finalRestData1{ii,1}) || isempty(finalRestData2{ii,1})
                continue
            end
            if any(isnan(finalRestData2{ii,1}))
                continue
            end

            fileID = '';
            if ii <= length(finalRestFileIDs1) && ~isempty(finalRestFileIDs1{ii,1})
                fileID = finalRestFileIDs1{ii,1};
            elseif ii <= length(finalRestFileIDs2) && ~isempty(finalRestFileIDs2{ii,1})
                fileID = finalRestFileIDs2{ii,1};
            end

            x = finalRestData1{ii,1};
            y = finalRestData2{ii,1};

            [x, singleBaselineCache] = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sig1Type, singleBaselineFile, singleBaselineCache);
            [y, singleBaselineCache] = applySingleBaselineToVector(y, fileID, animalID, dataLocation, sig2Type, singleBaselineFile, singleBaselineCache);

            x = padOrTrimVector(x, targetLen);
            y = padOrTrimVector(y, targetLen);

            x = detrend(x,'constant');
            y = detrend(y,'constant');

            good1{gg,1} = x; %#ok<AGROW>
            good2{gg,1} = y; %#ok<AGROW>
            gg = gg + 1;
        end

        [restMat1, restMat2] = chunksToMatrices(good1, good2);
    end

    [C,f,confC,cErr] = runCoherenceFromMatrices(restMat1, restMat2, samplingRate, cohParams.Rest);
    AnalysisResults.(animalID).Coherence.Rest.(pairLabel1).(pairLabel2).C = C;
    AnalysisResults.(animalID).Coherence.Rest.(pairLabel1).(pairLabel2).f = f;
    AnalysisResults.(animalID).Coherence.Rest.(pairLabel1).(pairLabel2).confC = confC;
    AnalysisResults.(animalID).Coherence.Rest.(pairLabel1).(pairLabel2).cErr = cErr;
end

%% =================================================================
% Alert / Asleep / All (15-min chunking, active)
% ==================================================================
alertChunks1 = {};
alertChunks2 = {};
asleepChunks1 = {};
asleepChunks2 = {};
allChunks1 = {};
allChunks2 = {};

for cc = 1:numel(procDataFiles)
    procDataFileID = procDataFiles{cc};

    if isKey(eligibleFileMap, procDataFileID)
        if ~eligibleFileMap(procDataFileID)
            continue
        end
    else
        continue
    end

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

    if ~isfield(ProcData.data,'Pupil') || ~isfield(ProcData.data.Pupil,'zDiameter')
        continue
    end
    if any(isnan(ProcData.data.Pupil.zDiameter))
        continue
    end

    dsFs = getProcSamplingRate(ProcData, samplingRate);
    dataChunkSize = round(params.chunkDurSec*dsFs);
    scoreChunkSize = params.chunkScoreBins;

    xFull = getProcSignalByType(ProcData, sig1Type);
    yFull = getProcSignalByType(ProcData, sig2Type);
    if isempty(xFull) || isempty(yFull)
        continue
    end

    [xFull, singleBaselineCache] = applySingleBaselineToVector(xFull, fileID, animalID, dataLocation, sig1Type, singleBaselineFile, singleBaselineCache);
    [yFull, singleBaselineCache] = applySingleBaselineToVector(yFull, fileID, animalID, dataLocation, sig2Type, singleBaselineFile, singleBaselineCache);

    nChunksByScore = floor(numel(scoringLabels)/scoreChunkSize);
    nChunksByData  = floor(min(numel(xFull), numel(yFull))/dataChunkSize);
    nChunks = min(nChunksByScore, nChunksByData);

    for ssl = 1:nChunks
        scoreIdx = ((ssl-1)*scoreChunkSize + 1):(ssl*scoreChunkSize);
        dataIdx  = ((ssl-1)*dataChunkSize + 1):(ssl*dataChunkSize);

        scoreLabels = scoringLabels(scoreIdx);
        nAwake = sum(strcmp(scoreLabels,'Not Sleep'));
        nSleep = numel(scoreLabels) - nAwake;

        xChunk = detrend(xFull(dataIdx),'constant');
        yChunk = detrend(yFull(dataIdx),'constant');

        allChunks1{end+1,1} = xChunk; %#ok<AGROW>
        allChunks2{end+1,1} = yChunk; %#ok<AGROW>

        if nAwake >= params.minAwakeBinsForAlert
            alertChunks1{end+1,1} = xChunk; %#ok<AGROW>
            alertChunks2{end+1,1} = yChunk; %#ok<AGROW>
        end

        if nSleep >= params.minSleepBinsForAsleep
            asleepChunks1{end+1,1} = xChunk; %#ok<AGROW>
            asleepChunks2{end+1,1} = yChunk; %#ok<AGROW>
        end
    end
end

if runStates.Alert
    [alertMat1, alertMat2] = chunksToMatrices(alertChunks1, alertChunks2);
    [C,f,confC,cErr] = runCoherenceFromMatrices(alertMat1, alertMat2, samplingRate, cohParams.Alert);
    AnalysisResults.(animalID).Coherence.Alert.(pairLabel1).(pairLabel2).C = C;
    AnalysisResults.(animalID).Coherence.Alert.(pairLabel1).(pairLabel2).f = f;
    AnalysisResults.(animalID).Coherence.Alert.(pairLabel1).(pairLabel2).confC = confC;
    AnalysisResults.(animalID).Coherence.Alert.(pairLabel1).(pairLabel2).cErr = cErr;
end

if runStates.Asleep
    [asleepMat1, asleepMat2] = chunksToMatrices(asleepChunks1, asleepChunks2);
    [C,f,confC,cErr] = runCoherenceFromMatrices(asleepMat1, asleepMat2, samplingRate, cohParams.Asleep);
    AnalysisResults.(animalID).Coherence.Asleep.(pairLabel1).(pairLabel2).C = C;
    AnalysisResults.(animalID).Coherence.Asleep.(pairLabel1).(pairLabel2).f = f;
    AnalysisResults.(animalID).Coherence.Asleep.(pairLabel1).(pairLabel2).confC = confC;
    AnalysisResults.(animalID).Coherence.Asleep.(pairLabel1).(pairLabel2).cErr = cErr;
end

if runStates.All
    [allMat1, allMat2] = chunksToMatrices(allChunks1, allChunks2);
    [C,f,confC,cErr] = runCoherenceFromMatrices(allMat1, allMat2, samplingRate, cohParams.All);
    AnalysisResults.(animalID).Coherence.All.(pairLabel1).(pairLabel2).C = C;
    AnalysisResults.(animalID).Coherence.All.(pairLabel1).(pairLabel2).f = f;
    AnalysisResults.(animalID).Coherence.All.(pairLabel1).(pairLabel2).confC = confC;
    AnalysisResults.(animalID).Coherence.All.(pairLabel1).(pairLabel2).cErr = cErr;
end

%% =================================================================
% NREM (inactive for now, code retained)
% ==================================================================
if runStates.NREM
    nremChunks1 = {};
    nremChunks2 = {};

    if isfield(SleepData,modelType) && isfield(SleepData.(modelType),'NREM')
        [sleepData1, sleepFileIDs1, sleepBinTimes1] = getSleepSignalByType(animalID, SleepData.(modelType).NREM, sig1Type);
        [sleepData2, sleepFileIDs2, sleepBinTimes2] = getSleepSignalByType(animalID, SleepData.(modelType).NREM, sig2Type);

        targetLen = round(params.minTime.NREM*samplingRate);
        gg = 1;
        for ii = 1:length(sleepData1)
            if ii > length(sleepData2) || ii > length(sleepFileIDs1) || ii > length(sleepBinTimes1)
                continue
            end
            if isempty(sleepData1{ii,1}) || isempty(sleepData2{ii,1})
                continue
            end
            if any(isnan(sleepData2{ii,1}))
                continue
            end
            if numel(sleepData1{ii,1}) < targetLen || numel(sleepData2{ii,1}) < targetLen
                continue
            end

            fileID = sleepFileIDs1{ii,1};
            binTimes = sleepBinTimes1{ii,1};

            x = sleepData1{ii,1}(1:targetLen);
            y = sleepData2{ii,1}(1:targetLen);

            [x, singleBaselineCache] = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sig1Type, singleBaselineFile, singleBaselineCache);
            [y, singleBaselineCache] = applySingleBaselineToVector(y, fileID, animalID, dataLocation, sig2Type, singleBaselineFile, singleBaselineCache);

            [x, singleBaselineCache] = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, procDataCache, animalID, dataLocation, sig1Type, singleBaselineFile, singleBaselineCache, scoringMap, params, 'NREM');
            [y, singleBaselineCache] = applySleepBaselineCorrectionToEpisode(y, fileID, binTimes, procDataCache, animalID, dataLocation, sig2Type, singleBaselineFile, singleBaselineCache, scoringMap, params, 'NREM');

            x = detrend(x,'constant');
            y = detrend(y,'constant');

            nremChunks1{gg,1} = x; %#ok<AGROW>
            nremChunks2{gg,1} = y; %#ok<AGROW>
            gg = gg + 1;
        end
    end

    [nremMat1, nremMat2] = chunksToMatrices(nremChunks1, nremChunks2);
    [C,f,confC,cErr] = runCoherenceFromMatrices(nremMat1, nremMat2, samplingRate, cohParams.NREM);
    AnalysisResults.(animalID).Coherence.NREM.(pairLabel1).(pairLabel2).C = C;
    AnalysisResults.(animalID).Coherence.NREM.(pairLabel1).(pairLabel2).f = f;
    AnalysisResults.(animalID).Coherence.NREM.(pairLabel1).(pairLabel2).confC = confC;
    AnalysisResults.(animalID).Coherence.NREM.(pairLabel1).(pairLabel2).cErr = cErr;
end

%% =================================================================
% REM (inactive for now, code retained)
% ==================================================================
if runStates.REM
    remChunks1 = {};
    remChunks2 = {};

    if isfield(SleepData,modelType) && isfield(SleepData.(modelType),'REM')
        [sleepData1, sleepFileIDs1, sleepBinTimes1] = getSleepSignalByType(animalID, SleepData.(modelType).REM, sig1Type);
        [sleepData2, sleepFileIDs2, sleepBinTimes2] = getSleepSignalByType(animalID, SleepData.(modelType).REM, sig2Type);

        targetLen = round(params.minTime.REM*samplingRate);
        gg = 1;
        for ii = 1:length(sleepData1)
            if ii > length(sleepData2) || ii > length(sleepFileIDs1) || ii > length(sleepBinTimes1)
                continue
            end
            if isempty(sleepData1{ii,1}) || isempty(sleepData2{ii,1})
                continue
            end
            if any(isnan(sleepData2{ii,1}))
                continue
            end
            if numel(sleepData1{ii,1}) < targetLen || numel(sleepData2{ii,1}) < targetLen
                continue
            end

            fileID = sleepFileIDs1{ii,1};
            binTimes = sleepBinTimes1{ii,1};

            x = sleepData1{ii,1}(1:targetLen);
            y = sleepData2{ii,1}(1:targetLen);

            [x, singleBaselineCache] = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sig1Type, singleBaselineFile, singleBaselineCache);
            [y, singleBaselineCache] = applySingleBaselineToVector(y, fileID, animalID, dataLocation, sig2Type, singleBaselineFile, singleBaselineCache);

            [x, singleBaselineCache] = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, procDataCache, animalID, dataLocation, sig1Type, singleBaselineFile, singleBaselineCache, scoringMap, params, 'REM');
            [y, singleBaselineCache] = applySleepBaselineCorrectionToEpisode(y, fileID, binTimes, procDataCache, animalID, dataLocation, sig2Type, singleBaselineFile, singleBaselineCache, scoringMap, params, 'REM');

            x = detrend(x,'constant');
            y = detrend(y,'constant');

            remChunks1{gg,1} = x; %#ok<AGROW>
            remChunks2{gg,1} = y; %#ok<AGROW>
            gg = gg + 1;
        end
    end

    [remMat1, remMat2] = chunksToMatrices(remChunks1, remChunks2);
    [C,f,confC,cErr] = runCoherenceFromMatrices(remMat1, remMat2, samplingRate, cohParams.REM);
    AnalysisResults.(animalID).Coherence.REM.(pairLabel1).(pairLabel2).C = C;
    AnalysisResults.(animalID).Coherence.REM.(pairLabel1).(pairLabel2).f = f;
    AnalysisResults.(animalID).Coherence.REM.(pairLabel1).(pairLabel2).confC = confC;
    AnalysisResults.(animalID).Coherence.REM.(pairLabel1).(pairLabel2).cErr = cErr;
end

%% ------------------------------ save ------------------------------
cd(rootFolder);
save('AnalysisResults.mat','AnalysisResults','-v7.3');

end

%% =========================================================================
% Helpers
% =========================================================================
function [sig1Type, sig2Type] = resolvePairType(pairType)
switch char(pairType)
    case 'NE_CBV_NE_GFP'
        sig1Type = 'NE_CBV';
        sig2Type = 'NE_GFP';
    case 'ACh_CBV_ACh_GFP'
        sig1Type = 'ACh_CBV';
        sig2Type = 'ACh_GFP';
    case 'NE_GFP_Pupil'
        sig1Type = 'NE_GFP';
        sig2Type = 'Pupil';
    case 'ACh_GFP_Pupil'
        sig1Type = 'ACh_GFP';
        sig2Type = 'Pupil';
    otherwise
        error('Unknown pairType: %s', pairType);
end
end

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

function eligibleFileMap = buildEligibleProcFileMap(procDataFiles, cacheFile)
eligibleFileMap = containers.Map('KeyType','char','ValueType','logical');

% try loading cache first
if exist(cacheFile,'file') == 2
    try
        tmp = load(cacheFile,'eligibleFileStruct');
        if isfield(tmp,'eligibleFileStruct')
            s = tmp.eligibleFileStruct;
            if isstruct(s) && isfield(s,'fileNames') && isfield(s,'isEligible')
                cacheCoversAll = numel(s.fileNames) == numel(procDataFiles) && all(ismember(procDataFiles, s.fileNames));
                if cacheCoversAll
                    for i = 1:numel(s.fileNames)
                        eligibleFileMap(s.fileNames{i}) = logical(s.isEligible(i));
                    end
                    return
                end
            end
        end
    catch
    end
end

[fileDays, fileTimes] = parseProcFileDaysAndTimes(procDataFiles);
isFirstOfDay = false(size(procDataFiles));

validDayMask = ~cellfun(@isempty,fileDays);
uDays = unique(fileDays(validDayMask));

for d = 1:numel(uDays)
    thisDay = uDays{d};
    dayIdx = find(strcmp(fileDays, thisDay));
    if isempty(dayIdx)
        continue
    end
    [~, localMinIdx] = min(fileTimes(dayIdx));
    isFirstOfDay(dayIdx(localMinIdx)) = true;
end

isEligible = false(size(procDataFiles));
for i = 1:numel(procDataFiles)
    tfHasStim = fileHasAnyStim(procDataFiles{i});
    isEligible(i) = ~isFirstOfDay(i) && ~tfHasStim;
    eligibleFileMap(procDataFiles{i}) = isEligible(i);
end

eligibleFileStruct = struct();
eligibleFileStruct.fileNames = procDataFiles(:)';
eligibleFileStruct.fileDays = fileDays(:)';
eligibleFileStruct.fileTimes = fileTimes(:)';
eligibleFileStruct.isFirstOfDay = isFirstOfDay(:)';
eligibleFileStruct.isEligible = isEligible(:)';

try
    save(cacheFile,'eligibleFileStruct','-mat');
catch
end
end

function [fileDays, fileTimes] = parseProcFileDaysAndTimes(procDataFiles)
fileDays = cell(size(procDataFiles));
fileTimes = nan(size(procDataFiles));

for i = 1:numel(procDataFiles)
    f = procDataFiles{i};

    % expected example:
    % NEAChGi002_231018_17_11_13_ProcData.mat
    tok = regexp(f,'^[^_]+_(\d{6})_(\d{2})_(\d{2})_(\d{2})_ProcData\.mat$','tokens','once');

    if isempty(tok)
        fileDays{i} = '';
        fileTimes(i) = inf;
        continue
    end

    yyMMdd = tok{1};
    HH = str2double(tok{2});
    MM = str2double(tok{3});
    SS = str2double(tok{4});

    fileDays{i} = yyMMdd;
    fileTimes(i) = HH*3600 + MM*60 + SS;
end
end

function tf = fileHasAnyStim(procDataFile)
tf = false;

try
    tmp = load(procDataFile,'ProcData');
    if ~isfield(tmp,'ProcData')
        return
    end
    ProcData = tmp.ProcData;
catch
    return
end

try
    if isfield(ProcData,'data') && isfield(ProcData.data,'stimulations') && ~isempty(ProcData.data.stimulations)
        stimStruct = ProcData.data.stimulations;
        stimFields = fieldnames(stimStruct);

        for ff = 1:numel(stimFields)
            thisVal = stimStruct.(stimFields{ff});

            if iscell(thisVal)
                if isempty(thisVal)
                    continue
                end
                nonEmptyCell = cellfun(@(x) ~isempty(x), thisVal);
                if any(nonEmptyCell)
                    tf = true;
                    return
                end
            else
                if ~isempty(thisVal)
                    tf = true;
                    return
                end
            end
        end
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
    case 'Pupil'
        X = RestData.Pupil.zDiameter.data(logicalMask,:);
    otherwise
        X = [];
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
    case 'Pupil'
        if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
            x = ProcData.data.Pupil.zDiameter;
        end
end
if ~isempty(x)
    x = double(x(:))';
end
end

function [finalData, fileIDs, binTimes] = getSleepSignalByType(animalID, SleepNode, sigType)
switch sigType
    case 'ACh_CBV'
        src = SleepNode.data.CBV.P_ACh;
    case 'NE_CBV'
        src = SleepNode.data.CBV.P_NE;
    case 'ACh_GFP'
        src = SleepNode.data.GFP.P_ACh;
    case 'NE_GFP'
        src = SleepNode.data.GFP.P_NE;
    case 'Pupil'
        src = SleepNode.data.Pupil;
    otherwise
        src = [];
end

if isempty(src)
    finalData = {};
    fileIDs = {};
    binTimes = {};
    return
end

[finalData, fileIDs, binTimes] = RemoveStimSleepData_IOS(animalID, src, SleepNode.FileIDs, SleepNode.BinTimes);
end

function [x, cache] = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sigType, singleBaselineFile, cache)
if isempty(x) || isempty(fileID) || isempty(singleBaselineFile)
    return
end
strDay = getDayStringFromFileID(fileID, animalID, dataLocation);
if isempty(strDay)
    return
end
[mu, ok, cache] = lookupSingleBaselineMean(singleBaselineFile, cache, strDay, sigType);
if ok && isfinite(mu)
    x = x - mu;
end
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
        case {'NE_CBV','CBV_P_NE'}
            mu = stats.CBV.P_NE.mean;
        case {'ACh_CBV','CBV_P_ACh'}
            mu = stats.CBV.P_ACh.mean;
        case {'NE_GFP','GFP_P_NE'}
            mu = stats.GFP.P_NE.mean;
        case {'ACh_GFP','GFP_P_ACh'}
            mu = stats.GFP.P_ACh.mean;
        case 'Pupil'
            if isfield(stats,'Pupil') && isfield(stats.Pupil,'zDiameter')
                mu = stats.Pupil.zDiameter.mean;
            elseif isfield(stats,'Pupil') && isfield(stats.Pupil,'Diameter')
                mu = stats.Pupil.Diameter.mean;
            end
        otherwise
            mu = NaN;
    end
    ok = isfinite(mu);
catch
    mu = NaN;
    ok = false;
end
end

function [x, singleBaselineCache] = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, procDataCache, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache, scoringMap, params, sleepState)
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

[fullSig, singleBaselineCache] = applySingleBaselineToVector(fullSig, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache);

labels = {};
if isKey(scoringMap, fileID)
    labels = scoringMap(fileID);
end

episodeOnsetSec = min(binTimes(:));
episodeEndSec = max(binTimes(:)) + 5;

anchorSec = findNearestPriorNREMOnsetSec(labels, episodeOnsetSec, sleepState);

if isfinite(anchorSec)
    b0Sec = anchorSec + params.sleepBaselineRelSec(1);
    b1Sec = anchorSec + params.sleepBaselineRelSec(2);
else
    b0Sec = NaN;
    b1Sec = NaN;
end

if ~isfinite(b0Sec) || b0Sec < 0 || b1Sec <= b0Sec
    sleepEndSec = findContiguousSleepBoutEndSec(labels, episodeOnsetSec, episodeEndSec);
    b0Sec = sleepEndSec + params.sleepFallbackRelEndSec(1);
    b1Sec = sleepEndSec + params.sleepFallbackRelEndSec(2);
end

Fs = getProcSamplingRate(ProcData, 30);
N = numel(fullSig);
[b0,b1,ok] = sec2indsLocal(b0Sec, b1Sec, Fs, N);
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
        anchorBin = priorStarts(end);
    case 'REM'
        anchorBin = priorStarts(end);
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

function x = padOrTrimVector(x, targetLen)
x = x(:)';
if isempty(x)
    x = nan(1,targetLen);
elseif length(x) < targetLen
    x = [x, repmat(x(end), 1, targetLen - length(x))];
else
    x = x(1:targetLen);
end
end

function [mat1, mat2] = chunksToMatrices(chunks1, chunks2)
mat1 = [];
mat2 = [];
if isempty(chunks1) || isempty(chunks2)
    return
end

n = min(numel(chunks1), numel(chunks2));
goodLens = [];
for i = 1:n
    if isempty(chunks1{i,1}) || isempty(chunks2{i,1})
        continue
    end
    if any(isnan(chunks2{i,1}))
        continue
    end
    goodLens(end+1) = min(numel(chunks1{i,1}), numel(chunks2{i,1})); %#ok<AGROW>
end

if isempty(goodLens)
    return
end

L = min(goodLens);
if L < 2
    return
end

mat1 = nan(L,n);
mat2 = nan(L,n);
keep = false(1,n);
for i = 1:n
    if isempty(chunks1{i,1}) || isempty(chunks2{i,1})
        continue
    end
    x = chunks1{i,1};
    y = chunks2{i,1};
    if any(isnan(y))
        continue
    end
    if numel(x) < L || numel(y) < L
        continue
    end
    mat1(:,i) = x(1:L);
    mat2(:,i) = y(1:L);
    keep(i) = true;
end

mat1 = mat1(:,keep);
mat2 = mat2(:,keep);
end

function [C,f,confC,cErr] = runCoherenceFromMatrices(mat1, mat2, Fs, P)
C = []; f = []; confC = []; cErr = [];
if isempty(mat1) || isempty(mat2)
    return
end
if size(mat1,1) > size(mat2,1)
    mat1 = mat1(1:size(mat2,1),:);
elseif size(mat2,1) > size(mat1,1)
    mat2 = mat2(1:size(mat1,1),:);
end
if isempty(mat1) || isempty(mat2) || size(mat1,2) < 1 || size(mat2,2) < 1
    return
end

params = struct();
params.tapers = P.tapers;
params.pad = P.pad;
params.Fs = Fs;
params.fpass = P.fpass;
params.trialave = P.trialave;
params.err = P.err;

[C,~,~,~,~,f,confC,~,cErr] = coherencyc(mat1, mat2, params);
end