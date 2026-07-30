function [AnalysisResults] = AnalyzePowerSpectrum_ChunkedSingleBaseline(animalID, rootFolder, AnalysisResults, varargin)
% AnalyzePowerSpectrum_ChunkedSingleBaseline
% -------------------------------------------------------------------------
% Power spectrum analysis using current data layout and updated segmentation.
%
% INCLUDED STATES
%   - Rest
%   - Alert
%   - Asleep
%   - All
%   - NREM
%   - REM
%
% CHUNK RULES FOR Alert / Asleep / All
%   - 15 min chunks
%   - Alert:  >= 12 min awake within 15 min
%   - Asleep: >= 12 min asleep within 15 min
%   - All:    all valid 15 min chunks
%
% BASELINE CORRECTION
%   - Rest / Alert / Asleep / All: single-baseline correction
%   - NREM / REM: single-baseline + sleep baseline correction
%
% DEFAULT SIGNALS
%   - ACh_CBV
%   - NE_CBV
%   - ACh_GFP
%   - NE_GFP
%
% OPTIONAL
%   'dataTypes', {'ACh_CBV','NE_CBV',...}
% -------------------------------------------------------------------------

%% --------------------------- parse inputs ---------------------------
p = inputParser;
addParameter(p,'dataTypes',{'ACh_CBV','NE_CBV','ACh_GFP','NE_GFP'}, ...
    @(x) ischar(x) || isstring(x) || iscell(x));
parse(p,varargin{:});
opt = p.Results;

if ischar(opt.dataTypes) || isstring(opt.dataTypes)
    dataTypes = cellstr(string(opt.dataTypes));
else
    dataTypes = cellstr(string(opt.dataTypes));
end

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

% mtspectrumc params by state
specParams.Rest.tapers   = [3,5];
specParams.Rest.pad      = 1;
specParams.Rest.fpass    = [0,1];
specParams.Rest.trialave = 1;
specParams.Rest.err      = [2,0.05];

specParams.Alert         = specParams.Rest;
specParams.Alert.tapers  = [5,9];

specParams.Asleep        = specParams.Rest;
specParams.Asleep.tapers = [5,9];

specParams.All           = specParams.Rest;
specParams.All.tapers    = [5,9];

specParams.NREM          = specParams.Rest;
specParams.NREM.tapers   = [3,5];

specParams.REM           = specParams.Rest;
specParams.REM.tapers    = [3,5];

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

%% --------------------------- sampling rate -------------------------
try
    samplingRate = RestData.CBV.P_ACh.CBVCamSamplingRate;
catch
    try
        samplingRate = RestData.GFP.P_ACh.CBVCamSamplingRate;
    catch
        try
            samplingRate = RestData.GFP.P_ACh.RhodamineCamSamplingRate;
        catch
            samplingRate = 30;
        end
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
% Main loop over signals
% ==================================================================
for aa = 1:numel(dataTypes)
    dataType = dataTypes{aa};

    %% ==============================================================
    % Rest
    % ===============================================================
    restMat = [];
    try
        restNode = getRestNodeSafe(RestData, dataType);
        if isempty(restNode)
            error('Could not find RestData node for %s', dataType);
        end

        try
            [restLogical] = FilterEvents_JNeurosci2022(restNode, RestCriteria);
        catch
            [restLogical] = FilterEvents_IOS(restNode, RestCriteria);
        end

        try
            [puffLogical] = FilterEvents_JNeurosci2022(restNode, RestPuffCriteria);
        catch
            [puffLogical] = FilterEvents_IOS(restNode, RestPuffCriteria);
        end

        combRestLogical = logical(restLogical .* puffLogical);

        restFileIDs    = safeFieldOrEmpty(restNode, 'fileIDs');
        restEventTimes = safeFieldOrEmpty(restNode, 'eventTimes');
        restDurations  = safeFieldOrEmpty(restNode, 'durations');

        if isempty(restFileIDs) || isempty(restEventTimes) || isempty(restDurations)
            error('Missing rest fileIDs/eventTimes/durations for %s', dataType);
        end

        restFileIDs    = restFileIDs(combRestLogical,:);
        restEventTimes = restEventTimes(combRestLogical,:);
        restDurations  = restDurations(combRestLogical,:);

        restData = getRestSignalByTypeSafe(RestData, dataType, combRestLogical);
        if isempty(restData)
            error('Missing rest data for %s', dataType);
        end

        try
            [finalRestData, finalRestFileIDs, ~, ~] = RemoveInvalidData_JNeurosci2022( ...
                restData, restFileIDs, restDurations, restEventTimes, ManualDecisions);
        catch
            [finalRestData, finalRestFileIDs, ~, ~] = RemoveInvalidData_IOS( ...
                restData, restFileIDs, restDurations, restEventTimes, ManualDecisions);
        end

        targetLen = round(params.minTime.Rest*samplingRate);
        good = {};
        gg = 1;

        for ii = 1:length(finalRestData)
            if isempty(finalRestData{ii,1})
                continue
            end
            if any(isnan(finalRestData{ii,1}))
                continue
            end

            fileID = '';
            if ii <= length(finalRestFileIDs) && ~isempty(finalRestFileIDs{ii,1})
                fileID = finalRestFileIDs{ii,1};
            end

            x = finalRestData{ii,1};
            x = applySingleBaselineToVector(x, fileID, animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache);
            x = padOrTrimVector(x, targetLen);
            x = detrend(x,'constant');

            good{gg,1} = x; %#ok<AGROW>
            gg = gg + 1;
        end

        restMat = chunksToMatrix(good);
    catch ME
        warning('[%s] Rest power spectrum failed for %s: %s', animalID, dataType, ME.message);
    end

    [S,f,sErr] = runSpectrumFromMatrix(restMat, samplingRate, specParams.Rest);
    AnalysisResults.(animalID).PowerSpectrum.Rest.(dataType).S = S;
    AnalysisResults.(animalID).PowerSpectrum.Rest.(dataType).f = f;
    AnalysisResults.(animalID).PowerSpectrum.Rest.(dataType).sErr = sErr;

    %% ==============================================================
    % Alert / Asleep / All (15-min chunking)
    % ===============================================================
    alertChunks = {};
    asleepChunks = {};
    allChunks = {};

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

        if hasStimulations(ProcData)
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

        xFull = getProcSignalByType(ProcData, dataType);
        if isempty(xFull)
            continue
        end

        xFull = applySingleBaselineToVector(xFull, fileID, animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache);

        nChunksByScore = floor(numel(scoringLabels)/scoreChunkSize);
        nChunksByData  = floor(numel(xFull)/dataChunkSize);
        nChunks = min(nChunksByScore, nChunksByData);

        for ssl = 1:nChunks
            scoreIdx = ((ssl-1)*scoreChunkSize + 1):(ssl*scoreChunkSize);
            dataIdx  = ((ssl-1)*dataChunkSize + 1):(ssl*dataChunkSize);

            scoreLabels = scoringLabels(scoreIdx);
            nAwake = sum(strcmp(scoreLabels,'Not Sleep'));
            nSleep = numel(scoreLabels) - nAwake;

            xChunk = detrend(xFull(dataIdx),'constant');

            allChunks{end+1,1} = xChunk; %#ok<AGROW>

            if nAwake >= params.minAwakeBinsForAlert
                alertChunks{end+1,1} = xChunk; %#ok<AGROW>
            end

            if nSleep >= params.minSleepBinsForAsleep
                asleepChunks{end+1,1} = xChunk; %#ok<AGROW>
            end
        end
    end

    alertMat = chunksToMatrix(alertChunks);
    [S,f,sErr] = runSpectrumFromMatrix(alertMat, samplingRate, specParams.Alert);
    AnalysisResults.(animalID).PowerSpectrum.Alert.(dataType).S = S;
    AnalysisResults.(animalID).PowerSpectrum.Alert.(dataType).f = f;
    AnalysisResults.(animalID).PowerSpectrum.Alert.(dataType).sErr = sErr;

    asleepMat = chunksToMatrix(asleepChunks);
    [S,f,sErr] = runSpectrumFromMatrix(asleepMat, samplingRate, specParams.Asleep);
    AnalysisResults.(animalID).PowerSpectrum.Asleep.(dataType).S = S;
    AnalysisResults.(animalID).PowerSpectrum.Asleep.(dataType).f = f;
    AnalysisResults.(animalID).PowerSpectrum.Asleep.(dataType).sErr = sErr;

    allMat = chunksToMatrix(allChunks);
    [S,f,sErr] = runSpectrumFromMatrix(allMat, samplingRate, specParams.All);
    AnalysisResults.(animalID).PowerSpectrum.All.(dataType).S = S;
    AnalysisResults.(animalID).PowerSpectrum.All.(dataType).f = f;
    AnalysisResults.(animalID).PowerSpectrum.All.(dataType).sErr = sErr;

    %% ==============================================================
    % NREM
    % ===============================================================
    nremChunks = {};

    if isfield(SleepData,modelType) && isfield(SleepData.(modelType),'NREM')
        [sleepData, sleepFileIDs, sleepBinTimes] = getSleepSignalByType(animalID, SleepData.(modelType).NREM, dataType);

        targetLen = round(params.minTime.NREM*samplingRate);
        gg = 1;
        for ii = 1:length(sleepData)
            if ii > length(sleepFileIDs) || ii > length(sleepBinTimes)
                continue
            end
            if isempty(sleepData{ii,1})
                continue
            end
            if any(isnan(sleepData{ii,1}))
                continue
            end
            if numel(sleepData{ii,1}) < targetLen
                continue
            end

            fileID = sleepFileIDs{ii,1};
            binTimes = sleepBinTimes{ii,1};

            x = sleepData{ii,1}(1:targetLen);
            x = applySingleBaselineToVector(x, fileID, animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache);
            x = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, procDataCache, animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache, scoringMap, params, 'NREM');
            x = detrend(x,'constant');

            nremChunks{gg,1} = x; %#ok<AGROW>
            gg = gg + 1;
        end
    end

    nremMat = chunksToMatrix(nremChunks);
    [S,f,sErr] = runSpectrumFromMatrix(nremMat, samplingRate, specParams.NREM);
    AnalysisResults.(animalID).PowerSpectrum.NREM.(dataType).S = S;
    AnalysisResults.(animalID).PowerSpectrum.NREM.(dataType).f = f;
    AnalysisResults.(animalID).PowerSpectrum.NREM.(dataType).sErr = sErr;

    %% ==============================================================
    % REM
    % ===============================================================
    remChunks = {};

    if isfield(SleepData,modelType) && isfield(SleepData.(modelType),'REM')
        [sleepData, sleepFileIDs, sleepBinTimes] = getSleepSignalByType(animalID, SleepData.(modelType).REM, dataType);

        targetLen = round(params.minTime.REM*samplingRate);
        gg = 1;
        for ii = 1:length(sleepData)
            if ii > length(sleepFileIDs) || ii > length(sleepBinTimes)
                continue
            end
            if isempty(sleepData{ii,1})
                continue
            end
            if any(isnan(sleepData{ii,1}))
                continue
            end
            if numel(sleepData{ii,1}) < targetLen
                continue
            end

            fileID = sleepFileIDs{ii,1};
            binTimes = sleepBinTimes{ii,1};

            x = sleepData{ii,1}(1:targetLen);
            x = applySingleBaselineToVector(x, fileID, animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache);
            x = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, procDataCache, animalID, dataLocation, dataType, singleBaselineFile, singleBaselineCache, scoringMap, params, 'REM');
            x = detrend(x,'constant');

            remChunks{gg,1} = x; %#ok<AGROW>
            gg = gg + 1;
        end
    end

    remMat = chunksToMatrix(remChunks);
    [S,f,sErr] = runSpectrumFromMatrix(remMat, samplingRate, specParams.REM);
    AnalysisResults.(animalID).PowerSpectrum.REM.(dataType).S = S;
    AnalysisResults.(animalID).PowerSpectrum.REM.(dataType).f = f;
    AnalysisResults.(animalID).PowerSpectrum.REM.(dataType).sErr = sErr;
end

%% ------------------------------ save ------------------------------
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

function node = getRestNodeSafe(RestData, sigType)
node = [];

if isempty(RestData) || ~isstruct(RestData)
    return
end

try
    switch sigType
        case 'ACh_CBV'
            if isfield(RestData,'CBV') && isfield(RestData.CBV,'P_ACh')
                node = RestData.CBV.P_ACh;
            end
        case 'NE_CBV'
            if isfield(RestData,'CBV') && isfield(RestData.CBV,'P_NE')
                node = RestData.CBV.P_NE;
            end
        case 'ACh_GFP'
            if isfield(RestData,'GFP') && isfield(RestData.GFP,'P_ACh')
                node = RestData.GFP.P_ACh;
            end
        case 'NE_GFP'
            if isfield(RestData,'GFP') && isfield(RestData.GFP,'P_NE')
                node = RestData.GFP.P_NE;
            end
        case 'Pupil'
            if isfield(RestData,'Pupil')
                if isfield(RestData.Pupil,'zDiameter')
                    node = RestData.Pupil.zDiameter;
                elseif isfield(RestData.Pupil,'Diameter')
                    node = RestData.Pupil.Diameter;
                end
            end
    end
catch
    node = [];
end
end

function X = getRestSignalByTypeSafe(RestData, sigType, logicalMask)
X = [];
node = getRestNodeSafe(RestData, sigType);
if isempty(node)
    return
end

if isfield(node,'data') && ~isempty(node.data)
    X = node.data(logicalMask,:);
elseif isnumeric(node)
    X = node(logicalMask,:);
end
end

function val = safeFieldOrEmpty(S, fieldName)
val = [];
if isstruct(S) && isfield(S, fieldName)
    val = S.(fieldName);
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

function x = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache)
if isempty(x) || isempty(fileID) || isempty(singleBaselineFile)
    return
end
strDay = getDayStringFromFileID(fileID, animalID, dataLocation);
if isempty(strDay)
    return
end
[mu, ok, singleBaselineCache] = lookupSingleBaselineMean(singleBaselineFile, singleBaselineCache, strDay, sigType); %#ok<ASGLU>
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

function x = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, procDataCache, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache, scoringMap, params, sleepState)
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

fullSig = applySingleBaselineToVector(fullSig, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache);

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

function mat = chunksToMatrix(chunks)
mat = [];
if isempty(chunks)
    return
end

validLens = [];
for i = 1:numel(chunks)
    if isempty(chunks{i,1})
        continue
    end
    if any(isnan(chunks{i,1}))
        continue
    end
    validLens(end+1) = numel(chunks{i,1}); %#ok<AGROW>
end

if isempty(validLens)
    return
end

L = min(validLens);
if L < 2
    return
end

tmp = nan(L, numel(chunks));
keep = false(1, numel(chunks));
for i = 1:numel(chunks)
    x = chunks{i,1};
    if isempty(x) || any(isnan(x)) || numel(x) < L
        continue
    end
    tmp(:,i) = x(1:L);
    keep(i) = true;
end
mat = tmp(:,keep);
end

function [S,f,sErr] = runSpectrumFromMatrix(mat, Fs, P)
S = [];
f = [];
sErr = [];
if isempty(mat) || size(mat,2) < 1
    return
end

params = struct();
params.tapers = P.tapers;
params.pad = P.pad;
params.Fs = Fs;
params.fpass = P.fpass;
params.trialave = P.trialave;
params.err = P.err;

[S,f,sErr] = mtspectrumc(mat, params);
end