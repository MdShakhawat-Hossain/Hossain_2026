function CrossCorrResults = CalculateCrossCorrelation_CaMKIIa(sourceDir, animalID, rootFolder, CrossCorrResults, varargin)
% PURPOSE Fresh CaMKIIa calculation with separate read-only input and output paths.
% INPUT sourceDir (CombinedImaging), followed by original arguments below.
% OUTPUT original numerical structure; blocks 1-4 are saved by the runner.
% SOURCE MainAnalysisFunctions/AnalyzeCrossCorrelation_ChunkedSingleBaseline_fast.m (original unchanged).
% SAFETY sourceDir is read only; rootFolder/output working directory is in tests.
AssertCalculationPaths_CaMKIIa(sourceDir,rootFolder);
originalDirectory=pwd; directoryCleanup=onCleanup(@()cd(originalDirectory)); %#ok<NASGU>
% AnalyzeCrossCorrelation_ChunkedSingleBaseline
% -------------------------------------------------------------------------
% Cross-correlation analysis with coherence-style state separation.
%
% WHAT THIS VERSION DOES
%   - Uses a results struct (CrossCorrResults)
%   - Reuses an animal cache unless forceRecalc = true
%   - Skips Rest by default (can be enabled later)
%   - Uses 15 min chunking for Alert / Asleep / All / Stim
%   - All/Alert/Asleep use files with no stimulation
%   - Stim uses files with LPadSol/RPadSol/AudSol and no OptoStim
%   - NREM/REM currently still exclude files with any stimulation
%   - Computes NREM / REM using sleep episodes
%   - Saves nothing here; saving is handled only after all animals + plots
%
% DEFAULT PAIRS
%   1) NE_GFP   vs NE_CBV    -> "NE vs CBV"
%   2) ACh_GFP  vs ACh_CBV   -> "ACh vs CBV"
%   3) Pupil    vs NE_CBV    -> "Pupil vs CBV"
%   4) NE_GFP   vs Pupil     -> "NE vs Pupil"
%   5) ACh_GFP  vs Pupil     -> "ACh vs Pupil"
% -------------------------------------------------------------------------

%% parse inputs
p = inputParser;
addParameter(p, 'forceRecalc', false, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'includeRest', false, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'saveAnimalCache', true, @(x)islogical(x) || isnumeric(x));
parse(p, varargin{:});
opt = p.Results;

if nargin < 3 || isempty(CrossCorrResults)
    CrossCorrResults = struct();
end

%% parameters
params = struct();
params.modelType = 'Manual';
params.includeRest = logical(opt.includeRest);
params.minTime.Rest = 10;   % seconds
params.minTime.NREM = 30;   % seconds
params.minTime.REM  = 60;   % seconds
params.chunkDurMin = 15;
params.scoreBinsPerMin = 12;   % 5 s bins
params.chunkDurSec = params.chunkDurMin*60;
params.chunkScoreBins = params.chunkDurMin*params.scoreBinsPerMin;
params.minAwakeMinForAlert = 12;
params.minSleepMinForAsleep = 8; % 12minutes
params.minAwakeBinsForAlert = params.minAwakeMinForAlert*params.scoreBinsPerMin;
params.minSleepBinsForAsleep = params.minSleepMinForAsleep*params.scoreBinsPerMin;
params.sleepBaselineRelSec = [-30 -20];
params.sleepFallbackRelEndSec = [5 15];
params.lowpassHz = 1;
params.maxLagSec = 30;

pairDefs = get_pair_definitions();

%% cache paths
cacheDir = fullfile(rootFolder, 'CrossCorrelation_ChunkedSingleBaseline');
if ~exist(cacheDir, 'dir')
    mkdir(cacheDir);
end
animalCacheFile = fullfile(cacheDir, [animalID '_CrossCorrelation_ChunkedSingleBaseline.mat']);

if exist(animalCacheFile, 'file') == 2 && ~logical(opt.forceRecalc)
    tmp = load(animalCacheFile, '-mat');
    if isfield(tmp, 'AnimalCrossCorr')
        CrossCorrResults.(animalID) = tmp.AnimalCrossCorr;
        return
    end
end

%% paths/files
dataLocation = sourceDir;
if ~exist(dataLocation, 'dir')
    error('Data directory not found: %s', dataLocation);
end

origDir = pwd;
cleanupObj = onCleanup(@() cd(origDir)); %#ok<NASGU>
cd(dataLocation);

RestData = loadOneStruct('*_RestData.mat', 'RestData');
SleepData = loadOneStruct('*_SleepData.mat', 'SleepData');
ScoringResults = loadOneStruct('*Manual_ScoringResults.mat', 'ScoringResults');
%%
ManualDecisions.fileIDs = {};
ManualDecisions.startTimes = {};
ManualDecisions.endTimes = {};

tmp = loadIfExists('*_ManualBaselineFileList.mat');

if isfield(tmp,'ManualBaselineFileList')
    MT = tmp.ManualBaselineFileList.manualSelection.global;
    days = fieldnames(MT);

    k = 1;
    for d = 1:numel(days)

        day = days{d};

        fIDs = MT.(day).fileIDs;
        tw   = MT.(day).timeWindows;

        for i = 1:length(fIDs)
            ManualDecisions.fileIDs{k,1} = fIDs{i};
            ManualDecisions.startTimes{k,1} = tw(i,1);
            ManualDecisions.endTimes{k,1} = tw(i,2);
            k = k + 1;
        end
    end
end

%%
singleBaselineFile = [];
sbStruct = dir('*_SingleBaseline.mat');
if ~isempty(sbStruct)
    singleBaselineFile = fullfile(dataLocation, sbStruct(1).name);
end

procDataFileStruct = dir('*_ProcData.mat');
procDataFiles = {procDataFileStruct.name}';

if isempty(procDataFiles)
    warning('[%s] No ProcData files found.', animalID);
    AnimalCrossCorr = initialize_animal_result(animalID, pairDefs, params);
    AnimalCrossCorr.meta.status = 'No ProcData files found';
    CrossCorrResults.(animalID) = AnimalCrossCorr;
    if logical(opt.saveAnimalCache)
        save(animalCacheFile, 'AnimalCrossCorr', '-v7.3');
    end
    return
end

%% sampling rate

samplingRate = RestData.GFP.P_ACh.CBVCamSamplingRate;


[z,pb,k] = butter(4, params.lowpassHz/(samplingRate/2), 'low');
[sos,g] = zp2sos(z,pb,k);

%% rest criteria (kept for future option)
RestCriteria.Fieldname = {'durations'};
RestCriteria.Comparison = {'gt'};
RestCriteria.Value = {params.minTime.Rest};
RestPuffCriteria.Fieldname = {'puffDistances'};
RestPuffCriteria.Comparison = {'gt'};
RestPuffCriteria.Value = {10};

%% caches
singleBaselineCache = [];
procDataCache = containers.Map('KeyType', 'char', 'ValueType', 'any');
scoringMap = buildScoringMap(ScoringResults);

%% initialize animal struct
AnimalCrossCorr = initialize_animal_result(animalID, pairDefs, params);
AnimalCrossCorr.meta.samplingRate = samplingRate;
AnimalCrossCorr.meta.cacheFile = animalCacheFile;
AnimalCrossCorr.meta.computeDate = datestr(now);
AnimalCrossCorr.meta.statesComputed = {'Alert','Asleep','All','Stim','NREM','REM'};
AnimalCrossCorr.meta.includeRest = params.includeRest;

%% main pair loop
for pp = 1:numel(pairDefs)
    pairDef = pairDefs(pp);
    pairKey = pairDef.key;

    %% REST (optional only)
    if params.includeRest
        restChunks1 = {};
        restChunks2 = {};
        try
            [restLogical] = FilterEvents_JNeurosci2022(RestData.GFP.P_NE, RestCriteria);
        catch
            [restLogical] = FilterEvents_IOS_CaMKIIa(RestData.GFP.P_NE, RestCriteria);
        end
        try
            [puffLogical] = FilterEvents_JNeurosci2022(RestData.GFP.P_NE, RestPuffCriteria);
        catch
            [puffLogical] = FilterEvents_IOS_CaMKIIa(RestData.GFP.P_NE, RestPuffCriteria);
        end
        combRestLogical = logical(restLogical .* puffLogical);
        restFileIDs = RestData.GFP.P_NE.fileIDs(combRestLogical,:);
        restEventTimes = RestData.GFP.P_NE.eventTimes(combRestLogical,:);
        restDurations = RestData.GFP.P_NE.durations(combRestLogical,:);
        restData1 = getRestSignalByType(RestData, pairDef.sig1Type, combRestLogical);
        restData2 = getRestSignalByType(RestData, pairDef.sig2Type, combRestLogical);
        if ~isempty(restData1) && ~isempty(restData2)
  
                [finalRestData1, finalRestFileIDs1, ~, ~] = RemoveInvalidData_IOS_CaMKIIa(restData1, restFileIDs, restDurations, restEventTimes, ManualDecisions);
                [finalRestData2, finalRestFileIDs2, ~, ~] = RemoveInvalidData_IOS_CaMKIIa(restData2, restFileIDs, restDurations, restEventTimes, ManualDecisions);

            targetLen = round(params.minTime.Rest*samplingRate);
            gg = 1;
            for ii = 1:length(finalRestData1)
                if ii > length(finalRestData2), continue; end
                if isempty(finalRestData1{ii,1}) || isempty(finalRestData2{ii,1}), continue; end
                if any(isnan(finalRestData2{ii,1})), continue; end
                fileID = '';
                if ii <= length(finalRestFileIDs1) && ~isempty(finalRestFileIDs1{ii,1})
                    fileID = finalRestFileIDs1{ii,1};
                elseif ii <= length(finalRestFileIDs2) && ~isempty(finalRestFileIDs2{ii,1})
                    fileID = finalRestFileIDs2{ii,1};
                end
                x = finalRestData1{ii,1};
                y = finalRestData2{ii,1};
                [x, singleBaselineCache] = applySingleBaselineToVector(x, fileID, animalID, dataLocation, pairDef.sig1Type, singleBaselineFile, singleBaselineCache);
                [y, singleBaselineCache] = applySingleBaselineToVector(y, fileID, animalID, dataLocation, pairDef.sig2Type, singleBaselineFile, singleBaselineCache);
                x = padOrTrimVector(x, targetLen);
                y = padOrTrimVector(y, targetLen);
                restChunks1{gg,1} = x; %#ok<AGROW>
                restChunks2{gg,1} = y; %#ok<AGROW>
                gg = gg + 1;
            end
        end
        [meanXc, semXc, lagsSec, nSeg] = computeChunkXCorr(restChunks1, restChunks2, sos, g, samplingRate, params.maxLagSec, true);
        AnimalCrossCorr.states.Rest.pairs.(pairKey).lagsSec = lagsSec;
        AnimalCrossCorr.states.Rest.pairs.(pairKey).xcVals = meanXc;
        AnimalCrossCorr.states.Rest.pairs.(pairKey).sem = semXc;
        AnimalCrossCorr.states.Rest.pairs.(pairKey).nSegments = nSeg;
    end

    %% ALERT / ASLEEP / ALL / STIM
    alertChunks1 = {};
    alertChunks2 = {};
    asleepChunks1 = {};
    asleepChunks2 = {};
    allChunks1 = {};
    allChunks2 = {};
    stimChunks1 = {};
    stimChunks2 = {};

    for cc = 1:numel(procDataFiles)
        procDataFileID = procDataFiles{cc};

        ProcData = loadProcDataCached(procDataFileID, procDataCache);
        if isempty(ProcData) || ~isfield(ProcData, 'data')
            continue
        end
        
        isAnyStim = fileHasAnyStimProcData(ProcData);
        isStimFile = fileHasStimButNotOpto(ProcData);

        fileID = getFileIDFromProcFile(procDataFileID);
        scoringLabels = {};
        if isKey(scoringMap, fileID)
            scoringLabels = scoringMap(fileID);
        end
        if isempty(scoringLabels)
            continue
        end
        if ~isfield(ProcData.data, 'Pupil') || ~isfield(ProcData.data.Pupil, 'zDiameter')
            continue
        end
        if any(isnan(ProcData.data.Pupil.zDiameter))
            continue
        end
        dsFs = getProcSamplingRate(ProcData, samplingRate);
        dataChunkSize = round(params.chunkDurSec*dsFs);
        scoreChunkSize = params.chunkScoreBins;
        xFull = getProcSignalByType(ProcData, pairDef.sig1Type);
        yFull = getProcSignalByType(ProcData, pairDef.sig2Type);
        if isempty(xFull) || isempty(yFull)
            continue
        end
        [xFull, singleBaselineCache] = applySingleBaselineToVector(xFull, fileID, animalID, dataLocation, pairDef.sig1Type, singleBaselineFile, singleBaselineCache);
        [yFull, singleBaselineCache] = applySingleBaselineToVector(yFull, fileID, animalID, dataLocation, pairDef.sig2Type, singleBaselineFile, singleBaselineCache);
        nChunksByScore = floor(numel(scoringLabels)/scoreChunkSize);
        nChunksByData = floor(min(numel(xFull), numel(yFull))/dataChunkSize);
        nChunks = min(nChunksByScore, nChunksByData);
        for ssl = 1:nChunks
            scoreIdx = ((ssl-1)*scoreChunkSize + 1):(ssl*scoreChunkSize);
            dataIdx = ((ssl-1)*dataChunkSize + 1):(ssl*dataChunkSize);
            scoreLabels = scoringLabels(scoreIdx);
            nAwake = sum(strcmp(scoreLabels, 'Not Sleep'));
            nSleep = numel(scoreLabels) - nAwake;

            xChunk = xFull(dataIdx);
            yChunk = yFull(dataIdx);
            
            if ~isAnyStim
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
            
            if isStimFile
                stimChunks1{end+1,1} = xChunk; %#ok<AGROW>
                stimChunks2{end+1,1} = yChunk; %#ok<AGROW>
            end
        end
    end

    [meanXc, semXc, lagsSec, nSeg] = computeChunkXCorr(alertChunks1, alertChunks2, sos, g, samplingRate, params.maxLagSec, true);
    AnimalCrossCorr.states.Alert.pairs.(pairKey).lagsSec = lagsSec;
    AnimalCrossCorr.states.Alert.pairs.(pairKey).xcVals = meanXc;
    AnimalCrossCorr.states.Alert.pairs.(pairKey).sem = semXc;
    AnimalCrossCorr.states.Alert.pairs.(pairKey).nSegments = nSeg;

    [meanXc, semXc, lagsSec, nSeg] = computeChunkXCorr(asleepChunks1, asleepChunks2, sos, g, samplingRate, params.maxLagSec, true);
    AnimalCrossCorr.states.Asleep.pairs.(pairKey).lagsSec = lagsSec;
    AnimalCrossCorr.states.Asleep.pairs.(pairKey).xcVals = meanXc;
    AnimalCrossCorr.states.Asleep.pairs.(pairKey).sem = semXc;
    AnimalCrossCorr.states.Asleep.pairs.(pairKey).nSegments = nSeg;

    [meanXc, semXc, lagsSec, nSeg] = computeChunkXCorr(allChunks1, allChunks2, sos, g, samplingRate, params.maxLagSec, true);
    AnimalCrossCorr.states.All.pairs.(pairKey).lagsSec = lagsSec;
    AnimalCrossCorr.states.All.pairs.(pairKey).xcVals = meanXc;
    AnimalCrossCorr.states.All.pairs.(pairKey).sem = semXc;
    AnimalCrossCorr.states.All.pairs.(pairKey).nSegments = nSeg;

    [meanXc, semXc, lagsSec, nSeg] = computeChunkXCorr(stimChunks1, stimChunks2, sos, g, samplingRate, params.maxLagSec, true);
    AnimalCrossCorr.states.Stim.pairs.(pairKey).lagsSec = lagsSec;
    AnimalCrossCorr.states.Stim.pairs.(pairKey).xcVals = meanXc;
    AnimalCrossCorr.states.Stim.pairs.(pairKey).sem = semXc;
    AnimalCrossCorr.states.Stim.pairs.(pairKey).nSegments = nSeg;
%% =============================================================
% NREM
% =============================================================
nremChunks1 = {};
nremChunks2 = {};
if isfield(SleepData, params.modelType) && isfield(SleepData.(params.modelType), 'NREM')
    [sleepData1, sleepFileIDs1, sleepBinTimes1] = getSleepSignalByType(SleepData.(params.modelType).NREM, pairDef.sig1Type);
    [sleepData2, sleepFileIDs2, sleepBinTimes2] = getSleepSignalByType(SleepData.(params.modelType).NREM, pairDef.sig2Type); %#ok<NASGU>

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

        % ---- exclude any file with any stimulation ----
        procFile = findProcFileByFileID(dataLocation, animalID, fileID);
        if isempty(procFile)
            continue
        end
        ProcData = loadProcDataCached(procFile, procDataCache);
        if isempty(ProcData) || ~isfield(ProcData, 'data')
            continue
        end
        if fileHasAnyStimProcData(ProcData)
            continue
        end

        x = sleepData1{ii,1}(1:targetLen);
        y = sleepData2{ii,1}(1:targetLen);

        [x, singleBaselineCache] = applySingleBaselineToVector( ...
            x, fileID, animalID, dataLocation, pairDef.sig1Type, ...
            singleBaselineFile, singleBaselineCache);
        [y, singleBaselineCache] = applySingleBaselineToVector( ...
            y, fileID, animalID, dataLocation, pairDef.sig2Type, ...
            singleBaselineFile, singleBaselineCache);

        [x, singleBaselineCache] = applySleepBaselineCorrectionToEpisode( ...
            x, fileID, binTimes, procDataCache, animalID, dataLocation, ...
            pairDef.sig1Type, singleBaselineFile, singleBaselineCache, ...
            scoringMap, params, 'NREM');
        [y, singleBaselineCache] = applySleepBaselineCorrectionToEpisode( ...
            y, fileID, binTimes, procDataCache, animalID, dataLocation, ...
            pairDef.sig2Type, singleBaselineFile, singleBaselineCache, ...
            scoringMap, params, 'NREM');

        nremChunks1{gg,1} = x; %#ok<AGROW>
        nremChunks2{gg,1} = y; %#ok<AGROW>
        gg = gg + 1;
    end
end

[meanXc, semXc, lagsSec, nSeg] = computeChunkXCorr(nremChunks1, nremChunks2, sos, g, samplingRate, params.maxLagSec, true);

AnimalCrossCorr.states.NREM.pairs.(pairKey).lagsSec = lagsSec;
AnimalCrossCorr.states.NREM.pairs.(pairKey).xcVals = meanXc;
AnimalCrossCorr.states.NREM.pairs.(pairKey).sem = semXc;
AnimalCrossCorr.states.NREM.pairs.(pairKey).nSegments = nSeg;
%% =============================================================
% REM
% =============================================================
remChunks1 = {};
remChunks2 = {};
if isfield(SleepData, params.modelType) && isfield(SleepData.(params.modelType), 'REM')
    [sleepData1, sleepFileIDs1, sleepBinTimes1] = getSleepSignalByType(SleepData.(params.modelType).REM, pairDef.sig1Type);
    [sleepData2, sleepFileIDs2, sleepBinTimes2] = getSleepSignalByType(SleepData.(params.modelType).REM, pairDef.sig2Type); %#ok<NASGU>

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

        % ---- exclude any file with any stimulation ----
        procFile = findProcFileByFileID(dataLocation, animalID, fileID);
        if isempty(procFile)
            continue
        end
        ProcData = loadProcDataCached(procFile, procDataCache);
        if isempty(ProcData) || ~isfield(ProcData, 'data')
            continue
        end
        if fileHasAnyStimProcData(ProcData)
            continue
        end

        x = sleepData1{ii,1}(1:targetLen);
        y = sleepData2{ii,1}(1:targetLen);

        [x, singleBaselineCache] = applySingleBaselineToVector( ...
            x, fileID, animalID, dataLocation, pairDef.sig1Type, ...
            singleBaselineFile, singleBaselineCache);
        [y, singleBaselineCache] = applySingleBaselineToVector( ...
            y, fileID, animalID, dataLocation, pairDef.sig2Type, ...
            singleBaselineFile, singleBaselineCache);

        [x, singleBaselineCache] = applySleepBaselineCorrectionToEpisode( ...
            x, fileID, binTimes, procDataCache, animalID, dataLocation, ...
            pairDef.sig1Type, singleBaselineFile, singleBaselineCache, ...
            scoringMap, params, 'REM');
        [y, singleBaselineCache] = applySleepBaselineCorrectionToEpisode( ...
            y, fileID, binTimes, procDataCache, animalID, dataLocation, ...
            pairDef.sig2Type, singleBaselineFile, singleBaselineCache, ...
            scoringMap, params, 'REM');

        remChunks1{gg,1} = x; %#ok<AGROW>
        remChunks2{gg,1} = y; %#ok<AGROW>
        gg = gg + 1;
    end
end

[meanXc, semXc, lagsSec, nSeg] = computeChunkXCorr(remChunks1, remChunks2, sos, g, samplingRate, params.maxLagSec, true);

AnimalCrossCorr.states.REM.pairs.(pairKey).lagsSec = lagsSec;
AnimalCrossCorr.states.REM.pairs.(pairKey).xcVals = meanXc;
AnimalCrossCorr.states.REM.pairs.(pairKey).sem = semXc;
AnimalCrossCorr.states.REM.pairs.(pairKey).nSegments = nSeg;
end

AnimalCrossCorr.meta.status = 'computed';
CrossCorrResults.(animalID) = AnimalCrossCorr;
if logical(opt.saveAnimalCache)
    save(animalCacheFile, 'AnimalCrossCorr', '-v7.3');
end
end

%% helper functions
function pairDefs = get_pair_definitions()
pairDefs = struct([]);
pairDefs(1).key = 'NE_vs_CBV';
pairDefs(1).sig1Type = 'NE_GFP';
pairDefs(1).sig2Type = 'NE_CBV';
pairDefs(1).displayName = 'NE vs CBV';
pairDefs(1).group = 'CBV';
pairDefs(2).key = 'ACh_vs_CBV';
pairDefs(2).sig1Type = 'ACh_GFP';
pairDefs(2).sig2Type = 'ACh_CBV';
pairDefs(2).displayName = 'ACh vs CBV';
pairDefs(2).group = 'CBV';
pairDefs(3).key = 'Pupil_vs_NE_CBV';
pairDefs(3).sig1Type = 'Pupil';
pairDefs(3).sig2Type = 'NE_CBV';
pairDefs(3).displayName = 'Pupil vs CBV';
pairDefs(3).group = 'Pupil';
pairDefs(4).key = 'NE_vs_Pupil';
pairDefs(4).sig1Type = 'NE_GFP';
pairDefs(4).sig2Type = 'Pupil';
pairDefs(4).displayName = 'NE vs Pupil';
pairDefs(4).group = 'Pupil';
pairDefs(5).key = 'ACh_vs_Pupil';
pairDefs(5).sig1Type = 'ACh_GFP';
pairDefs(5).sig2Type = 'Pupil';
pairDefs(5).displayName = 'ACh vs Pupil';
pairDefs(5).group = 'Pupil';
pairDefs(6).key = 'Pupil_vs_ACh_CBV';
pairDefs(6).sig1Type = 'Pupil';
pairDefs(6).sig2Type = 'ACh_CBV';
pairDefs(6).displayName = 'Pupil vs Left CBV';
pairDefs(6).group = 'Pupil';
end

function AnimalCrossCorr = initialize_animal_result(animalID, pairDefs, params)
AnimalCrossCorr = struct();
AnimalCrossCorr.animalID = animalID;
AnimalCrossCorr.meta = struct();
AnimalCrossCorr.meta.includeRest = params.includeRest;
AnimalCrossCorr.meta.maxLagSec = params.maxLagSec;
AnimalCrossCorr.meta.lowpassHz = params.lowpassHz;
AnimalCrossCorr.meta.chunkDurMin = params.chunkDurMin;
AnimalCrossCorr.meta.minAwakeMinForAlert = params.minAwakeMinForAlert;
AnimalCrossCorr.meta.minSleepMinForAsleep = params.minSleepMinForAsleep;
stateNames = {'Alert','Asleep','All','Stim','NREM','REM'};
if params.includeRest, stateNames = [{'Rest'}, stateNames]; end
for ss = 1:numel(stateNames)
    st = stateNames{ss};
    AnimalCrossCorr.states.(st).pairs = struct();
    for pp = 1:numel(pairDefs)
        pk = pairDefs(pp).key;
        AnimalCrossCorr.states.(st).pairs.(pk) = struct('sig1Type', pairDefs(pp).sig1Type, 'sig2Type', pairDefs(pp).sig2Type, 'displayName', pairDefs(pp).displayName, 'lagsSec', [], 'xcVals', [], 'sem', [], 'nSegments', 0);
    end
end
end

function S = loadOneStruct(pattern, varName)
d = dir(pattern);
if isempty(d), error('Could not find file matching pattern: %s', pattern); end
tmp = load(d(1).name, '-mat');
if isfield(tmp, varName), S = tmp.(varName); else, fns = fieldnames(tmp); S = tmp.(fns{1}); end
end

function S = loadIfExists(pattern)
S = struct();
d = dir(pattern);
if ~isempty(d)
    tmp = load(d(1).name, '-mat');
    fns = fieldnames(tmp);
    for i = 1:numel(fns), S.(fns{i}) = tmp.(fns{i}); end
end
end

function scoringMap = buildScoringMap(ScoringResults)
scoringMap = containers.Map('KeyType', 'char', 'ValueType', 'any');
if ~isfield(ScoringResults, 'fileIDs') || ~isfield(ScoringResults, 'labels'), return; end
for i = 1:numel(ScoringResults.fileIDs)
    try, scoringMap(char(ScoringResults.fileIDs{i})) = ScoringResults.labels{i}; catch, end
end
end

function ProcData = loadProcDataCached(procDataFileID, procDataCache)
if isKey(procDataCache, procDataFileID), ProcData = procDataCache(procDataFileID); return; end
tmp = load(procDataFileID, 'ProcData');
if isfield(tmp, 'ProcData'), ProcData = tmp.ProcData; else, ProcData = []; end
procDataCache(procDataFileID) = ProcData;
end

function tf = fileHasAnyStimProcData(ProcData)
tf = false;
try
    if isfield(ProcData, 'data') && isfield(ProcData.data, 'stimulations') && ~isempty(ProcData.data.stimulations)
        stimStruct = ProcData.data.stimulations;
        stimFields = fieldnames(stimStruct);
        for ff = 1:numel(stimFields)
            thisVal = stimStruct.(stimFields{ff});
            if iscell(thisVal)
                if isempty(thisVal), continue; end
                if any(cellfun(@(x) ~isempty(x), thisVal)), tf = true; return; end
            else
                if ~isempty(thisVal), tf = true; return; end
            end
        end
    end
catch
end
end

function tf = fileHasStimButNotOpto(ProcData)
tf = false;

if ~isfield(ProcData,'data') || ~isfield(ProcData.data,'stimulations') || isempty(ProcData.data.stimulations)
    return
end

stim = ProcData.data.stimulations;

hasOpto = false;
hasStim = false;

if isfield(stim,'OptoStim') && ~isempty(stim.OptoStim)
    hasOpto = true;
end

if isfield(stim,'LPadSol') && ~isempty(stim.LPadSol)
    hasStim = true;
end

if isfield(stim,'RPadSol') && ~isempty(stim.RPadSol)
    hasStim = true;
end

if isfield(stim,'AudSol') && ~isempty(stim.AudSol)
    hasStim = true;
end

tf = hasStim && ~hasOpto;
end

function fs = getProcSamplingRate(ProcData, defaultFs)
fs = defaultFs;
try
    if isfield(ProcData, 'notes') && isfield(ProcData.notes, 'dsFs') && ~isempty(ProcData.notes.dsFs)
        fs = ProcData.notes.dsFs;
    end
catch
end
end

function fileID = getFileIDFromProcFile(procDataFileID)
fileID = '';
try
    if exist('GetFileInfo_FP_CaMKIIa', 'file') == 2
        [~,~,fileID] = GetFileInfo_FP_CaMKIIa(procDataFileID); return
    elseif exist('GetFileInfo_JNeurosci2022_CaMKIIa', 'file') == 2
        [~,~,fileID] = GetFileInfo_JNeurosci2022_CaMKIIa(procDataFileID); return
    end
catch
end
tok = regexp(procDataFileID, '^[^_]+_(.*?)_ProcData\.mat$', 'tokens', 'once');
if ~isempty(tok), fileID = tok{1}; end
end

function strDay = getDayStringFromFileID(fileID, animalID, dataLocation)
strDay = '';
procMatch = dir(fullfile(dataLocation, sprintf('%s_%s*_ProcData.mat', animalID, fileID)));
if isempty(procMatch), return; end
procName = procMatch(1).name;
try
    if exist('GetFileInfo_FP_CaMKIIa', 'file') == 2 && exist('ConvertDate_FP_CaMKIIa', 'file') == 2
        [~,fileDate,~] = GetFileInfo_FP_CaMKIIa(procName); strDay = ConvertDate_FP_CaMKIIa(fileDate); return
    elseif exist('GetFileInfo_JNeurosci2022_CaMKIIa', 'file') == 2 && exist('ConvertDate_FP_CaMKIIa', 'file') == 2
        [~,fileDate,~] = GetFileInfo_JNeurosci2022_CaMKIIa(procName); strDay = ConvertDate_FP_CaMKIIa(fileDate); return
    end
catch
end
end

function x = getProcSignalByType(ProcData, sigType)
x = [];
switch sigType
    case 'ACh_CBV'
        if isfield(ProcData.data, 'CBV') && isfield(ProcData.data.CBV, 'P_ACh'), x = ProcData.data.CBV.P_ACh; end
    case 'NE_CBV'
        if isfield(ProcData.data, 'CBV') && isfield(ProcData.data.CBV, 'P_NE'), x = ProcData.data.CBV.P_NE; end
    case 'ACh_GFP'
        if isfield(ProcData.data, 'GFP') && isfield(ProcData.data.GFP, 'P_ACh'), x = ProcData.data.GFP.P_ACh; end
    case 'NE_GFP'
        if isfield(ProcData.data, 'GFP') && isfield(ProcData.data.GFP, 'P_NE'), x = ProcData.data.GFP.P_NE; end
    case 'Pupil'
        if isfield(ProcData.data, 'Pupil') && isfield(ProcData.data.Pupil, 'zDiameter'), x = ProcData.data.Pupil.zDiameter; end
end
if ~isempty(x), x = double(x(:))'; end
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

function [finalData, fileIDs, binTimes] = getSleepSignalByType(SleepNode, sigType)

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
        if isstruct(SleepNode.data.Pupil) && isfield(SleepNode.data.Pupil,'zDiameter')
            src = SleepNode.data.Pupil.zDiameter;
        else
            src = SleepNode.data.Pupil;
        end
    otherwise
        src = [];
end

if isempty(src)
    finalData = {};
    fileIDs = {};
    binTimes = {};
    return
end

finalData = src;
fileIDs = SleepNode.FileIDs;
binTimes = SleepNode.BinTimes;

% --- normalize finalData ---
if ~iscell(finalData)
    if isnumeric(finalData)
        if isvector(finalData)
            finalData = {finalData(:)'};
        else
            tmp = cell(size(finalData,1),1);
            for ii = 1:size(finalData,1)
                tmp{ii,1} = finalData(ii,:);
            end
            finalData = tmp;
        end
    else
        finalData = {finalData};
    end
end
finalData = finalData(:);

% --- normalize fileIDs ---
if ~iscell(fileIDs)
    if ischar(fileIDs) || isstring(fileIDs)
        fileIDs = cellstr(fileIDs);
    else
        fileIDs = num2cell(fileIDs,2);
    end
end
fileIDs = fileIDs(:);

% --- normalize binTimes ---
if ~iscell(binTimes)
    if isnumeric(binTimes)
        if isvector(binTimes)
            binTimes = {binTimes(:)'};
        else
            tmp = cell(size(binTimes,1),1);
            for ii = 1:size(binTimes,1)
                tmp{ii,1} = binTimes(ii,:);
            end
            binTimes = tmp;
        end
    else
        binTimes = {binTimes};
    end
end
binTimes = binTimes(:);

end

function [x, cache] = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sigType, singleBaselineFile, cache)
if isempty(x) || isempty(fileID) || isempty(singleBaselineFile), return; end
strDay = getDayStringFromFileID(fileID, animalID, dataLocation);
if isempty(strDay), return; end
[mu, ok, cache] = lookupSingleBaselineMean(singleBaselineFile, cache, strDay, sigType);
if ok && isfinite(mu), x = x - mu; end
end

function [mu, ok, cache] = lookupSingleBaselineMean(singleBaselineFile, cache, strDay, sigType)
mu = NaN; ok = false;
if isempty(singleBaselineFile) || ~exist(singleBaselineFile, 'file'), return; end
if isempty(cache)
    tmp = load(singleBaselineFile, '-mat');
    fns = fieldnames(tmp);
    cache = tmp.(fns{1});
end
if ~isfield(cache, 'global') || ~isfield(cache.global, strDay), return; end
rec = cache.global.(strDay);
stats = [];
if isfield(rec, 'stats'), stats = rec.stats; elseif isfield(rec, 'manualSelection') && isfield(rec.manualSelection, 'stats'), stats = rec.manualSelection.stats; end
if isempty(stats), return; end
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
            if isfield(stats, 'Pupil') && isfield(stats.Pupil, 'zDiameter')
                mu = stats.Pupil.zDiameter.mean;
            elseif isfield(stats, 'Pupil') && isfield(stats.Pupil, 'Diameter')
                mu = stats.Pupil.Diameter.mean;
            end
        otherwise
            mu = NaN;
    end
    ok = isfinite(mu);
catch
    mu = NaN; ok = false;
end
end

function [x, singleBaselineCache] = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, procDataCache, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache, scoringMap, params, sleepState)
if isempty(x) || isempty(fileID) || isempty(binTimes), return; end
procFile = findProcFileByFileID(dataLocation, animalID, fileID);
if isempty(procFile), return; end
ProcData = loadProcDataCached(procFile, procDataCache);
if isempty(ProcData) || ~isfield(ProcData, 'data'), return; end
fullSig = getProcSignalByType(ProcData, sigType);
if isempty(fullSig), return; end
[fullSig, singleBaselineCache] = applySingleBaselineToVector(fullSig, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache);
labels = {};
if isKey(scoringMap, fileID), labels = scoringMap(fileID); end
episodeOnsetSec = min(binTimes(:));
episodeEndSec = max(binTimes(:)) + 5;
anchorSec = findNearestPriorNREMOnsetSec(labels, episodeOnsetSec, sleepState);
if isfinite(anchorSec)
    b0Sec = anchorSec + params.sleepBaselineRelSec(1);
    b1Sec = anchorSec + params.sleepBaselineRelSec(2);
else
    b0Sec = NaN; b1Sec = NaN;
end
if ~isfinite(b0Sec) || b0Sec < 0 || b1Sec <= b0Sec
    sleepEndSec = findContiguousSleepBoutEndSec(labels, episodeOnsetSec, episodeEndSec);
    b0Sec = sleepEndSec + params.sleepFallbackRelEndSec(1);
    b1Sec = sleepEndSec + params.sleepFallbackRelEndSec(2);
end
N = numel(fullSig);
[b0,b1,ok] = sec2indsLocal(b0Sec, b1Sec, getProcSamplingRate(ProcData, 30), N);
if ok
    mu = mean(fullSig(b0:b1), 'omitnan');
    if isfinite(mu), x = x - mu; end
end
end

function anchorSec = findNearestPriorNREMOnsetSec(labels, episodeOnsetSec, sleepState)
anchorSec = NaN;
if isempty(labels), return; end
episodeStartBin = max(1, floor(episodeOnsetSec/5) + 1);
episodeStartBin = min(episodeStartBin, numel(labels));
priorStarts = [];
for i = 2:episodeStartBin
    prevLabel = labels{i-1}; currLabel = labels{i};
    if ~strcmp(prevLabel, 'NREM Sleep') && strcmp(currLabel, 'NREM Sleep')
        priorStarts(end+1) = i; %#ok<AGROW>
    end
end
if isempty(priorStarts), return; end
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
if isempty(labels), return; end
startBin = max(1, floor(episodeOnsetSec/5) + 1);
startBin = min(startBin, numel(labels));
lastSleepBin = startBin;
for i = startBin:numel(labels)
    if strcmp(labels{i}, 'Not Sleep'), break; end
    lastSleepBin = i;
end
sleepEndSec = lastSleepBin*5;
end

function [i0,i1,ok] = sec2indsLocal(t0, t1, Fs, N)
ok = false; i0 = NaN; i1 = NaN;
if ~isfinite(t0) || ~isfinite(t1) || t1 <= t0, return; end
i0 = max(1, floor(t0*Fs) + 1);
i1 = min(N, floor(t1*Fs));
ok = i1 > i0 && i0 >= 1 && i1 <= N;
end

function procFile = findProcFileByFileID(dataLocation, animalID, fileID)
procFile = '';
d = dir(fullfile(dataLocation, sprintf('%s_%s*_ProcData.mat', animalID, fileID)));
if ~isempty(d), procFile = d(1).name; end
end

function x = padOrTrimVector(x, targetLen)
x = x(:)';
if isempty(x)
    x = nan(1, targetLen);
elseif length(x) < targetLen
    x = [x, repmat(x(end), 1, targetLen - length(x))];
else
    x = x(1:targetLen);
end
end


function [meanXc, semXc, lagsSec, nSeg, xcVals] = computeChunkXCorr( ...
    xChunks, yChunks, sos, g, samplingRate, maxLagSec, doPreFilter)

if nargin < 7 || isempty(doPreFilter)
    doPreFilter = false;
end

meanXc = [];
semXc  = [];
lagsSec = [];
nSeg   = 0;
xcVals = [];

if isempty(xChunks) || isempty(yChunks)
    return;
end

maxLag = round(maxLagSec * samplingRate);

% smoothing settings
smoothRawSignals = false;
smoothXCorrTraces = false;

sgolayOrder = 3;
rawFrame = 31;    % smooth raw signal/chunk before xcorr
xcFrame  = 31;    % smooth each xcorr trace before averaging

for i = 1:min(length(xChunks), length(yChunks))

    x = xChunks{i,1};
    y = yChunks{i,1};

    if isempty(x) || isempty(y), continue; end
    if any(~isfinite(x)) || any(~isfinite(y)), continue; end

    x = double(x(:));
    y = double(y(:));

    minLen = min(length(x), length(y));
    if minLen < 2, continue; end

    x = x(1:minLen);
    y = y(1:minLen);

    % --- smooth raw chunk-level signals before xcorr ---
    if smoothRawSignals
        if length(x) >= rawFrame
            x = sgolayfilt(x, sgolayOrder, rawFrame);
        end
        if length(y) >= rawFrame
            y = sgolayfilt(y, sgolayOrder, rawFrame);
        end
    end

    % --- remove mean after smoothing ---
    x = x - mean(x,'omitnan');
    y = y - mean(y,'omitnan');

    % --- optional low-pass filter ---
    if doPreFilter
        x = filtfilt(sos, g, x);
        y = filtfilt(sos, g, y);
    end

    [xc, lags] = xcorr(x, y, maxLag, 'coeff');

    % --- smooth calculated cross-correlation trace per chunk ---
    if smoothXCorrTraces && length(xc) >= xcFrame
        xc = sgolayfilt(xc(:), sgolayOrder, xcFrame)';
    end

    xcVals(end+1,:) = xc; %#ok<AGROW>
end

if ~isempty(xcVals)
    nSeg = size(xcVals,1);

    % This is now the average of ALL chunk-level cross-correlations
    meanXc = mean(xcVals, 1, 'omitnan');

    if nSeg > 1
        semXc = std(xcVals, 0, 1, 'omitnan') ./ sqrt(nSeg);
    else
        semXc = nan(size(meanXc));
    end

    lagsSec = lags(:)' ./ samplingRate;
end
end
