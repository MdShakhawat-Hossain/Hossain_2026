function SpectralResults = CalculateSpectral_CaMKIIa(sourceDir, animalID, rootFolder, SpectralResults, varargin)
% PURPOSE Fresh CaMKIIa calculation with separate read-only input and output paths.
% INPUT sourceDir (CombinedImaging), followed by original arguments below.
% OUTPUT original numerical structure; blocks 1-4 are saved by the runner.
% SOURCE MainAnalysisFunctions/AnalyzePSDCoherence_ChunkedSingleBaseline_MultiPair.m (original unchanged).
% SAFETY sourceDir is read only; rootFolder/output working directory is in tests.
AssertCalculationPaths_CaMKIIa(sourceDir,rootFolder);
originalDirectory=pwd; directoryCleanup=onCleanup(@()cd(originalDirectory)); %#ok<NASGU>
% AnalyzePSDCoherence_ChunkedSingleBaseline_MultiPair
% -------------------------------------------------------------------------
% Computes PSD and coherence for MULTIPLE pairs in one pass through the
% animal's data using the same state/chunk logic as the chunked workflows.
%
% KEY FEATURES
%   - New results struct only (SpectralResults)
%   - Reuses per-animal cache unless forceRecalc = true
%   - All / Alert / Asleep use files with no stimulation
%   - Stim uses files with LPadSol/RPadSol/AudSol and no OptoStim
%   - Alert / Asleep / All / Stim use 15 min chunking
%   - NREM / REM use sleep episodes
%   - Rest kept as an option, but skipped by default
%   - Computes PSD and coherence together from the same extracted segments
%
% DEFAULT pairTypes
%   {'NE_CBV_NE_GFP','ACh_CBV_ACh_GFP','NE_CBV_Pupil','NE_GFP_Pupil','ACh_GFP_Pupil'}
% -------------------------------------------------------------------------

%% --------------------------- parse inputs ---------------------------
p = inputParser;
addParameter(p,'pairTypes',{'NE_CBV_NE_GFP','ACh_CBV_ACh_GFP','NE_CBV_Pupil','ACh_CBV_Pupil','NE_GFP_Pupil','ACh_GFP_Pupil'},@(x)iscell(x)||isstring(x)||ischar(x));
addParameter(p,'forceRecalc',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'includeRest',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'saveAnimalCache',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'minSleepMinForAsleep',10,@(x)isnumeric(x)&&isscalar(x));
parse(p,varargin{:});
opt = p.Results;
if ischar(opt.pairTypes) || isstring(opt.pairTypes)
    pairTypes = cellstr(opt.pairTypes);
else
    pairTypes = opt.pairTypes;
end
pairTypes = cellfun(@char, pairTypes, 'UniformOutput', false);

if nargin < 3 || isempty(SpectralResults)
    SpectralResults = struct();
end

pairInfo = resolvePairTypes(pairTypes);
allSigTypes = unique([{pairInfo.sig1Type}, {pairInfo.sig2Type}], 'stable');
%% --------------------------- parameters ----------------------------
params.modelType = 'Manual';
params.includeRest = logical(opt.includeRest);

params.minTime.Rest = 10;   % seconds
params.minTime.NREM = 30;   % seconds
params.minTime.REM  = 60;   % seconds

params.chunkDurMin = 15;
params.scoreBinsPerMin = 12;
params.chunkDurSec = params.chunkDurMin*60;
params.chunkScoreBins = params.chunkDurMin*params.scoreBinsPerMin;

params.minAwakeMinForAlert = 12;
params.minSleepMinForAsleep = opt.minSleepMinForAsleep;
params.minAwakeBinsForAlert = params.minAwakeMinForAlert*params.scoreBinsPerMin;
params.minSleepBinsForAsleep = round(params.minSleepMinForAsleep*params.scoreBinsPerMin);

params.sleepBaselineRelSec = [-30 -20];
params.sleepFallbackRelEndSec = [5 15];

%% --------------------------- output/cache paths --------------------
cacheDir = fullfile(rootFolder, 'PSD_Coherence_ChunkedSingleBaseline');
if ~exist(cacheDir,'dir')
    mkdir(cacheDir);
end
cacheFile = fullfile(cacheDir, sprintf('%s_PSDCoherence_MultiPair.mat', animalID));

if exist(cacheFile,'file') == 2 && ~logical(opt.forceRecalc)
    tmp = load(cacheFile, '-mat');
    if isfield(tmp,'AnimalSpectral')
        SpectralResults.(animalID) = tmp.AnimalSpectral;
        return
    end
end

%% --------------------------- paths/files ---------------------------
dataLocation = sourceDir;
if ~exist(dataLocation,'dir')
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
    AnimalSpectral = initializeAnimalStruct(animalID, pairInfo, opt);
    SpectralResults.(animalID) = AnimalSpectral;
    if logical(opt.saveAnimalCache)
        save(cacheFile,'AnimalSpectral','-v7.3');
    end
    return
end

%% --------------------------- sampling rate -------------------------

samplingRate = RestData.GFP.P_ACh.CBVCamSamplingRate;

cohParams = getChronuxParams(samplingRate);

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

%% ---------------------- initialize output -------------------------
AnimalSpectral = initializeAnimalStruct(animalID, pairInfo, opt);
AnimalSpectral.meta.samplingRate = samplingRate;
AnimalSpectral.meta.pairTypes = pairTypes;
AnimalSpectral.meta.cacheFile = cacheFile;
AnimalSpectral.meta.minSleepMinForAsleep = opt.minSleepMinForAsleep;
AnimalSpectral.meta.statesComputed = {'Alert','Asleep','All','Stim','NREM','REM'};

%% ============================ REST =================================
if params.includeRest
    restBySignal = struct();
    for ss = 1:numel(allSigTypes)
        restBySignal.(allSigTypes{ss}) = {};
    end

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
    restDurations = RestData.GFP.P_NE.durations(combRestLogical,:);
    restEventTimes = RestData.GFP.P_NE.eventTimes(combRestLogical,:);

    finalDataBySignal = struct();
    finalFileIDsBySignal = struct();
    for ss = 1:numel(allSigTypes)
        sigType = allSigTypes{ss};
        restData = getRestSignalByType(RestData, sigType, combRestLogical);
            [finalDataBySignal.(sigType), finalFileIDsBySignal.(sigType), ~, ~] = RemoveInvalidData_IOS_CaMKIIa(restData, restFileIDs, restDurations, restEventTimes, ManualDecisions);
    end

    targetLen = round(params.minTime.Rest*samplingRate);
    maxN = 0;
    for ss = 1:numel(allSigTypes)
        maxN = max(maxN, length(finalDataBySignal.(allSigTypes{ss})));
    end

    for ii = 1:maxN
        fileID = '';
        for ss = 1:numel(allSigTypes)
            sigType = allSigTypes{ss};
            if ii <= length(finalFileIDsBySignal.(sigType)) && ~isempty(finalFileIDsBySignal.(sigType){ii,1})
                fileID = finalFileIDsBySignal.(sigType){ii,1};
                break
            end
        end

        for ss = 1:numel(allSigTypes)
            sigType = allSigTypes{ss};
            if ii > length(finalDataBySignal.(sigType))
                continue
            end
            x = finalDataBySignal.(sigType){ii,1};
            if isempty(x) || ~isnumeric(x) || any(isnan(x(:)))
                continue
            end
            [x, singleBaselineCache] = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache);
            x = padOrTrimVector(x, targetLen);
            restBySignal.(sigType){end+1,1} = x; %#ok<AGROW>
        end
    end

    for pp = 1:numel(pairInfo)
        pairKey = pairInfo(pp).pairKey;
        sig1 = pairInfo(pp).sig1Type;
        sig2 = pairInfo(pp).sig2Type;
        AnimalSpectral.pairs.(pairKey).states.Rest = computeSpectralState(restBySignal.(sig1), restBySignal.(sig2), cohParams.Rest);
    end
end

%% ================= ALERT / ASLEEP / ALL / STIM =====================
alertBySignal = initSignalCells(allSigTypes);
asleepBySignal = initSignalCells(allSigTypes);
allBySignal = initSignalCells(allSigTypes);
stimBySignal = initSignalCells(allSigTypes);

for cc = 1:numel(procDataFiles)
    procDataFileID = procDataFiles{cc};

    ProcData = loadProcDataCached(procDataFileID, procDataCache);
    if isempty(ProcData) || ~isfield(ProcData,'data')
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

    if ~isfield(ProcData.data,'Pupil') || ~isfield(ProcData.data.Pupil,'zDiameter')
        continue
    end
    if any(isnan(ProcData.data.Pupil.zDiameter))
        continue
    end

    dsFs = getProcSamplingRate(ProcData, samplingRate);
    dataChunkSize = round(params.chunkDurSec*dsFs);
    scoreChunkSize = params.chunkScoreBins;

    fullSig = struct();
    validFile = true;
    for ss = 1:numel(allSigTypes)
        sigType = allSigTypes{ss};
        x = getProcSignalByType(ProcData, sigType);
        if isempty(x)
            validFile = false;
            break
        end
        [x, singleBaselineCache] = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache);
        fullSig.(sigType) = x;
    end
    if ~validFile
        continue
    end

    minLen = inf;
    for ss = 1:numel(allSigTypes)
        minLen = min(minLen, numel(fullSig.(allSigTypes{ss})));
    end

    nChunksByScore = floor(numel(scoringLabels)/scoreChunkSize);
    nChunksByData  = floor(minLen/dataChunkSize);
    nChunks = min(nChunksByScore, nChunksByData);

    for ssl = 1:nChunks
        scoreIdx = ((ssl-1)*scoreChunkSize + 1):(ssl*scoreChunkSize);
        dataIdx  = ((ssl-1)*dataChunkSize + 1):(ssl*dataChunkSize);

        scoreLabels = scoringLabels(scoreIdx);
        nAwake = sum(strcmp(scoreLabels,'Not Sleep'));
        nSleep = numel(scoreLabels) - nAwake;

        for ss = 1:numel(allSigTypes)
            sigType = allSigTypes{ss};
            xChunk = fullSig.(sigType)(dataIdx);
        
            if ~isAnyStim
                allBySignal.(sigType){end+1,1} = xChunk; %#ok<AGROW>
        
                if nAwake >= params.minAwakeBinsForAlert
                    alertBySignal.(sigType){end+1,1} = xChunk; %#ok<AGROW>
                end
        
                if nSleep >= params.minSleepBinsForAsleep
                    asleepBySignal.(sigType){end+1,1} = xChunk; %#ok<AGROW>
                end
            end
        
            if isStimFile
                stimBySignal.(sigType){end+1,1} = xChunk; %#ok<AGROW>
            end
        end

    end
end

for pp = 1:numel(pairInfo)
    pairKey = pairInfo(pp).pairKey;
    sig1 = pairInfo(pp).sig1Type;
    sig2 = pairInfo(pp).sig2Type;

    AnimalSpectral.pairs.(pairKey).states.Alert  = computeSpectralState(alertBySignal.(sig1),  alertBySignal.(sig2),  cohParams.Alert);
    AnimalSpectral.pairs.(pairKey).states.Asleep = computeSpectralState(asleepBySignal.(sig1), asleepBySignal.(sig2), cohParams.Asleep);
    AnimalSpectral.pairs.(pairKey).states.All    = computeSpectralState(allBySignal.(sig1),    allBySignal.(sig2),    cohParams.All);
    AnimalSpectral.pairs.(pairKey).states.Stim   = computeSpectralState(stimBySignal.(sig1),   stimBySignal.(sig2),   cohParams.All);
end

%% ============================== NREM ===============================
nremBySignal = initSignalCells(allSigTypes);
if isfield(SleepData, params.modelType) && isfield(SleepData.(params.modelType), 'NREM')
    sleepStruct = struct();
    fileIDs1 = {}; binTimes1 = {};
    for ss = 1:numel(allSigTypes)
        sigType = allSigTypes{ss};
        [sleepStruct.(sigType), fileIDsTmp, binTimesTmp] = getSleepSignalByType(SleepData.(params.modelType).NREM, sigType);
        if isempty(fileIDs1)
            fileIDs1 = fileIDsTmp;
            binTimes1 = binTimesTmp;
        end
    end

    targetLen = round(params.minTime.NREM*samplingRate);
    maxN = min([numel(fileIDs1), numel(binTimes1), cellfun(@numel, struct2cell(sleepStruct)).']);
    for ii = 1:maxN
        fileID = fileIDs1{ii,1};
        binTimes = binTimes1{ii,1};

        procFile = findProcFileByFileID(dataLocation, animalID, fileID);
        if isempty(procFile), continue; end
        ProcData = loadProcDataCached(procFile, procDataCache);
        if isempty(ProcData) || ~isfield(ProcData,'data'), continue; end
        if fileHasAnyStimProcData(ProcData), continue; end

        validEpisode = true;
        episodeSig = struct();
        for ss = 1:numel(allSigTypes)
            sigType = allSigTypes{ss};
            xRaw = sleepStruct.(sigType){ii,1};
            if ~isnumeric(xRaw) || isempty(xRaw) || any(isnan(xRaw(:))) || numel(xRaw) < targetLen
                validEpisode = false;
                break
            end
            x = xRaw(1:targetLen);
            [x, singleBaselineCache] = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache);
            [x, singleBaselineCache] = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, procDataCache, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache, scoringMap, params, 'NREM');
            episodeSig.(sigType) = x;
        end
        if ~validEpisode
            continue
        end
        for ss = 1:numel(allSigTypes)
            sigType = allSigTypes{ss};
            nremBySignal.(sigType){end+1,1} = episodeSig.(sigType); %#ok<AGROW>
        end
    end
end

for pp = 1:numel(pairInfo)
    pairKey = pairInfo(pp).pairKey;
    sig1 = pairInfo(pp).sig1Type;
    sig2 = pairInfo(pp).sig2Type;
    AnimalSpectral.pairs.(pairKey).states.NREM = computeSpectralState(nremBySignal.(sig1), nremBySignal.(sig2), cohParams.NREM);
end

%% =============================== REM ===============================
remBySignal = initSignalCells(allSigTypes);
if isfield(SleepData, params.modelType) && isfield(SleepData.(params.modelType), 'REM')
    sleepStruct = struct();
    fileIDs1 = {}; binTimes1 = {};
    for ss = 1:numel(allSigTypes)
        sigType = allSigTypes{ss};
        [sleepStruct.(sigType), fileIDsTmp, binTimesTmp] = getSleepSignalByType(SleepData.(params.modelType).REM, sigType);
        if isempty(fileIDs1)
            fileIDs1 = fileIDsTmp;
            binTimes1 = binTimesTmp;
        end
    end

    targetLen = round(params.minTime.REM*samplingRate);
    maxN = min([numel(fileIDs1), numel(binTimes1), cellfun(@numel, struct2cell(sleepStruct)).']);
    for ii = 1:maxN
        fileID = fileIDs1{ii,1};
        binTimes = binTimes1{ii,1};

        procFile = findProcFileByFileID(dataLocation, animalID, fileID);
        if isempty(procFile), continue; end
        ProcData = loadProcDataCached(procFile, procDataCache);
        if isempty(ProcData) || ~isfield(ProcData,'data'), continue; end
        if fileHasAnyStimProcData(ProcData), continue; end

        validEpisode = true;
        episodeSig = struct();
        for ss = 1:numel(allSigTypes)
            sigType = allSigTypes{ss};
            xRaw = sleepStruct.(sigType){ii,1};
            if ~isnumeric(xRaw) || isempty(xRaw) || any(isnan(xRaw(:))) || numel(xRaw) < targetLen
                validEpisode = false;
                break
            end
            x = xRaw(1:targetLen);
            [x, singleBaselineCache] = applySingleBaselineToVector(x, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache);
            [x, singleBaselineCache] = applySleepBaselineCorrectionToEpisode(x, fileID, binTimes, procDataCache, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache, scoringMap, params, 'REM');
            episodeSig.(sigType) = x;
        end
        if ~validEpisode
            continue
        end
        for ss = 1:numel(allSigTypes)
            sigType = allSigTypes{ss};
            remBySignal.(sigType){end+1,1} = episodeSig.(sigType); %#ok<AGROW>
        end
    end
end

for pp = 1:numel(pairInfo)
    pairKey = pairInfo(pp).pairKey;
    sig1 = pairInfo(pp).sig1Type;
    sig2 = pairInfo(pp).sig2Type;
    AnimalSpectral.pairs.(pairKey).states.REM = computeSpectralState(remBySignal.(sig1), remBySignal.(sig2), cohParams.REM);
end

%% ---------------------------- finalize -----------------------------
SpectralResults.(animalID) = AnimalSpectral;
if logical(opt.saveAnimalCache)
    save(cacheFile,'AnimalSpectral','-v7.3');
end

end

%% =========================================================================
% SPECTRAL HELPERS
%% =========================================================================
% function out = computeSpectralState(chunks1, chunks2, params)
% % computeSpectralState
% % -------------------------------------------------------------------------
% % Computes PSD, raw coherence, coherence^2, phase, and theoretical
% % Chronux-style coherence confidence threshold.
% %
% % IMPORTANT:
% %   This version does NOT request confC from coherencyc_CaMKIIa because your Chronux
% %   version does not assign that output. Instead, it calculates:
% %
% %       confC = sqrt(1 - p^(1/(K - 1)))
% %
% %   where K is the number of tapers and p is params.err(2).
% % -------------------------------------------------------------------------
% 
% out = struct( ...
%     'f',[], ...
%     'S1_mean',[],'S1_sem',[], ...
%     'S2_mean',[],'S2_sem',[], ...
%     'C_mean',[],'C_sem',[], ...
%     'C2_mean',[],'C2_sem',[], ...
%     'phi_mean',[], ...
%     'confC_mean',[], ...
%     'confC_sem',[], ...
%     'nSegments',0, ...
%     'nInputChunks',0, ...
%     'nSkippedEmpty',0, ...
%     'nSkippedNonFinite',0, ...
%     'nSkippedTooShort',0, ...
%     'nChronuxErrors',0, ...
%     'lastChronuxError','');
% 
% if isempty(chunks1) || isempty(chunks2)
%     out.lastChronuxError = 'Input chunks were empty.';
%     return
% end
% 
% nLoop = min(length(chunks1), length(chunks2));
% out.nInputChunks = nLoop;
% 
% S1_all = [];
% S2_all = [];
% C_all = [];
% C2_all = [];
% phi_all = [];
% f_ref = [];
% 
% % Calculate theoretical coherence confidence threshold manually.
% confC_value = calculateCoherenceConfC(params);
% 
% % Minimum length check
% minSamples = 10;
% if isfield(params,'Fs') && isfield(params,'tapers')
%     minSamples = max(minSamples, round(params.tapers(1) * params.Fs));
% end
% 
% for ii = 1:nLoop
%     x = chunks1{ii,1};
%     y = chunks2{ii,1};
% 
%     if isempty(x) || isempty(y) || ~isnumeric(x) || ~isnumeric(y)
%         out.nSkippedEmpty = out.nSkippedEmpty + 1;
%         continue
%     end
% 
%     x = double(x(:));
%     y = double(y(:));
% 
%     minLen = min(numel(x), numel(y));
% 
%     if minLen < minSamples
%         out.nSkippedTooShort = out.nSkippedTooShort + 1;
%         continue
%     end
% 
%     x = x(1:minLen);
%     y = y(1:minLen);
% 
%     if any(~isfinite(x)) || any(~isfinite(y))
%         out.nSkippedNonFinite = out.nSkippedNonFinite + 1;
%         continue
%     end
% 
%     x = detrend(x, 'constant');
%     y = detrend(y, 'constant');
% 
%     if std(x,0,'omitnan') == 0 || std(y,0,'omitnan') == 0
%         out.nSkippedNonFinite = out.nSkippedNonFinite + 1;
%         continue
%     end
% 
%     try
%         % Main coherence calculation.
%         % Do NOT request confC from this Chronux version.
%         [C,phi,~,~,~,f] = coherencyc_CaMKIIa(x, y, params);
% 
%         % PSD for both signals.
%         [S1,f1] = mtspectrumc(x, params);
%         [S2,f2] = mtspectrumc(y, params);
% 
%     catch ME
%         out.nChronuxErrors = out.nChronuxErrors + 1;
%         out.lastChronuxError = ME.message;
% 
%         if out.nChronuxErrors <= 5
%             warning('Chronux error in chunk %d: %s', ii, ME.message);
%         end
% 
%         continue
%     end
% 
%     if isempty(C) || isempty(f) || isempty(S1) || isempty(S2)
%         out.nChronuxErrors = out.nChronuxErrors + 1;
%         out.lastChronuxError = 'Chronux returned empty C, f, S1, or S2.';
%         continue
%     end
% 
%     f = f(:)';
%     C = C(:)';
%     phi = phi(:)';
%     S1 = S1(:)';
%     S2 = S2(:)';
% 
%     if isempty(f_ref)
%         f_ref = f;
%     end
% 
%     if numel(f) ~= numel(f_ref) || any(abs(f - f_ref) > 1e-9)
%         C   = interp1(f,  C,   f_ref, 'linear', nan);
%         phi = interp1(f,  phi, f_ref, 'linear', nan);
%         S1  = interp1(f1, S1,  f_ref, 'linear', nan);
%         S2  = interp1(f2, S2,  f_ref, 'linear', nan);
%     end
% 
%     if all(~isfinite(C))
%         out.nChronuxErrors = out.nChronuxErrors + 1;
%         out.lastChronuxError = 'C was all NaN after interpolation.';
%         continue
%     end
% 
%     C2 = C.^2;
% 
%     C_all(end+1,:)    = C;       %#ok<AGROW>
%     C2_all(end+1,:)   = C2;      %#ok<AGROW>
%     phi_all(end+1,:)  = phi;     %#ok<AGROW>
%     S1_all(end+1,:)   = S1;      %#ok<AGROW>
%     S2_all(end+1,:)   = S2;      %#ok<AGROW>
% end
% 
% if isempty(C_all)
%     fprintf('\ncomputeSpectralState produced no values.\n');
%     fprintf('Input chunks: %d\n', out.nInputChunks);
%     fprintf('Skipped empty: %d\n', out.nSkippedEmpty);
%     fprintf('Skipped non-finite/zero-variance: %d\n', out.nSkippedNonFinite);
%     fprintf('Skipped too short: %d\n', out.nSkippedTooShort);
%     fprintf('Chronux errors: %d\n', out.nChronuxErrors);
%     fprintf('Last Chronux error: %s\n\n', out.lastChronuxError);
%     return
% end
% 
% out.f = f_ref;
% 
% out.S1_mean = mean(S1_all,1,'omitnan');
% out.S2_mean = mean(S2_all,1,'omitnan');
% 
% out.C_mean  = mean(C_all,1,'omitnan');
% out.C2_mean = mean(C2_all,1,'omitnan');
% 
% out.phi_mean = mean(phi_all,1,'omitnan');
% 
% out.nSegments = size(C_all,1);
% 
% % Same theoretical confidence line for all chunks in this state because
% % params.tapers and params.err are the same for the state.
% out.confC_mean = confC_value;
% out.confC_sem  = 0;
% 
% if out.nSegments > 1
%     out.S1_sem = std(S1_all,0,1,'omitnan') ./ sqrt(out.nSegments);
%     out.S2_sem = std(S2_all,0,1,'omitnan') ./ sqrt(out.nSegments);
% 
%     out.C_sem  = std(C_all,0,1,'omitnan') ./ sqrt(out.nSegments);
%     out.C2_sem = std(C2_all,0,1,'omitnan') ./ sqrt(out.nSegments);
% else
%     out.S1_sem = nan(size(out.S1_mean));
%     out.S2_sem = nan(size(out.S2_mean));
% 
%     out.C_sem  = nan(size(out.C_mean));
%     out.C2_sem = nan(size(out.C2_mean));
% end
% 
% end

function out = computeSpectralState(chunks1, chunks2, params)
% computeSpectralState
% -------------------------------------------------------------------------
% Computes PSD and coherence using the most accurate Chronux approach for
% your current chunked workflow.
%
% KEY CHANGE:
%   Instead of running coherencyc_CaMKIIa separately on each chunk and then averaging
%   coherence, this version stacks valid chunks into:
%
%       Xmat = samples x chunks
%       Ymat = samples x chunks
%
%   and calls Chronux once with:
%
%       params.trialave = 1
%
%   This allows Chronux to treat chunks/episodes as trials and compute
%   trial-averaged coherence internally.
%
% CONFIDENCE LINE:
%   Requests the theoretical threshold directly from coherencyc_CaMKIIa
%   with trialave=1 and err=[1 p], using the actual valid state trials.
%   The output is not a population-level significance threshold.
%
% SEM:
%   For plotting shaded variability, this function makes a second Chronux
%   call with trialave = 0 and err = 0, then computes SEM across chunks.
%   This SEM is for chunk-to-chunk variability, not the same as Chronux Cerr.
% -------------------------------------------------------------------------

out = struct( ...
    'f',[], ...
    'S1_mean',[],'S1_sem',[], ...
    'S2_mean',[],'S2_sem',[], ...
    'C_mean',[],'C_sem',[], ...
    'C2_mean',[],'C2_sem',[], ...
    'phi_mean',[], ...
    'confC_mean',[], ...
    'confC_sem',[], ...
    'nSegments',0, ...
    'nInputChunks',0, ...
    'nSkippedEmpty',0, ...
    'nSkippedNonFinite',0, ...
    'nSkippedTooShort',0, ...
    'nChronuxErrors',0, ...
    'lastChronuxError','');

if isempty(chunks1) || isempty(chunks2)
    out.lastChronuxError = 'Input chunks were empty.';
    return
end

nLoop = min(length(chunks1), length(chunks2));
out.nInputChunks = nLoop;

%% ---------------- minimum length check ----------------
minSamples = 10;

if isfield(params,'Fs') && isfield(params,'tapers')
    minSamples = max(minSamples, round(params.tapers(1) * params.Fs));
end

%% ---------------- collect valid chunks ----------------
validX = {};
validY = {};
minLenAll = inf;

for ii = 1:nLoop

    x = chunks1{ii,1};
    y = chunks2{ii,1};

    if isempty(x) || isempty(y) || ~isnumeric(x) || ~isnumeric(y)
        out.nSkippedEmpty = out.nSkippedEmpty + 1;
        continue
    end

    x = double(x(:));
    y = double(y(:));

    minLen = min(numel(x), numel(y));

    if minLen < minSamples
        out.nSkippedTooShort = out.nSkippedTooShort + 1;
        continue
    end

    x = x(1:minLen);
    y = y(1:minLen);

    if any(~isfinite(x)) || any(~isfinite(y))
        out.nSkippedNonFinite = out.nSkippedNonFinite + 1;
        continue
    end

    x = detrend(x, 'constant');
    y = detrend(y, 'constant');

    if std(x,0,'omitnan') == 0 || std(y,0,'omitnan') == 0
        out.nSkippedNonFinite = out.nSkippedNonFinite + 1;
        continue
    end

    validX{end+1,1} = x; %#ok<AGROW>
    validY{end+1,1} = y; %#ok<AGROW>

    minLenAll = min(minLenAll, minLen);
end

nSeg = numel(validX);
out.nSegments = nSeg;

if nSeg == 0
    out.lastChronuxError = 'No valid chunks after filtering.';
    fprintf('\ncomputeSpectralState produced no valid chunks.\n');
    fprintf('Input chunks: %d\n', out.nInputChunks);
    fprintf('Skipped empty: %d\n', out.nSkippedEmpty);
    fprintf('Skipped non-finite/zero-variance: %d\n', out.nSkippedNonFinite);
    fprintf('Skipped too short: %d\n', out.nSkippedTooShort);
    return
end

%% ---------------- make samples x trials matrices ----------------
Xmat = nan(minLenAll, nSeg);
Ymat = nan(minLenAll, nSeg);

for ii = 1:nSeg
    Xmat(:,ii) = validX{ii}(1:minLenAll);
    Ymat(:,ii) = validY{ii}(1:minLenAll);
end

%% ---------------- get alpha from params.err ----------------
pval = 0.05;

if isfield(params,'err') && numel(params.err) >= 2 && isfinite(params.err(2))
    pval = params.err(2);
end

%% =========================================================================
% Main Chronux call: trial-averaged coherence
%% =========================================================================
paramsTrial = params;
paramsTrial.trialave = 1;

% Request theoretical Chronux confC using the actual selected state trials.
% err=[1 alpha] returns the analytical coherence threshold from coherr.
% For trialave=1, Chronux uses dof=2*K*nSeg (K tapers, nSeg trials).
paramsTrial.err = [1 pval];

try
    [C, phi, ~, S1, S2, f, confC, ~] = ...
        coherencyc_CaMKIIa(Xmat, Ymat, paramsTrial);

catch ME
    out.nChronuxErrors = out.nChronuxErrors + 1;
    out.lastChronuxError = ME.message;

    warning('Chronux trial-averaged coherencyc_CaMKIIa error: %s', ME.message);
    return
end

if isempty(C) || isempty(f) || isempty(S1) || isempty(S2)
    out.nChronuxErrors = out.nChronuxErrors + 1;
    out.lastChronuxError = 'Chronux returned empty C, f, S1, or S2.';
    return
end

out.f = f(:)';

out.C_mean = C(:)';
out.C2_mean = out.C_mean .^ 2;

out.phi_mean = phi(:)';

out.S1_mean = S1(:)';
out.S2_mean = S2(:)';

% Use the actual Chronux threshold, not a threshold inferred from mean C.
% This is an individual-animal/state threshold, NOT a population inference.
if isscalar(confC) && isnumeric(confC) && isfinite(confC) && confC >= 0 && confC <= 1
    out.confC_mean = double(confC);
else
    warning('Chronux returned invalid confC for state with %d segments.', nSeg);
    out.confC_mean = NaN;
end
out.confC_sem = 0;
%% =========================================================================
% Second Chronux call: trialwise estimates for SEM across chunks
%% =========================================================================
if nSeg > 1

    paramsEach = params;
    paramsEach.trialave = 0;
    paramsEach.err = 0;

    try
        [C_each, phi_each, ~, S1_each, S2_each, f_each] = coherencyc_CaMKIIa(Xmat, Ymat, paramsEach); %#ok<ASGLU>

        f_each = f_each(:)';

        % Make outputs trials x frequencies
        C_each  = orientChronuxTrialOutput(C_each,  nSeg, numel(f_each));
        S1_each = orientChronuxTrialOutput(S1_each, nSeg, numel(f_each));
        S2_each = orientChronuxTrialOutput(S2_each, nSeg, numel(f_each));

        % If frequency vector differs for any reason, interpolate onto out.f.
        if numel(f_each) ~= numel(out.f) || any(abs(f_each - out.f) > 1e-9)

            C_tmp  = nan(nSeg, numel(out.f));
            S1_tmp = nan(nSeg, numel(out.f));
            S2_tmp = nan(nSeg, numel(out.f));

            for ii = 1:nSeg
                C_tmp(ii,:)  = interp1(f_each, C_each(ii,:),  out.f, 'linear', nan);
                S1_tmp(ii,:) = interp1(f_each, S1_each(ii,:), out.f, 'linear', nan);
                S2_tmp(ii,:) = interp1(f_each, S2_each(ii,:), out.f, 'linear', nan);
            end

            C_each  = C_tmp;
            S1_each = S1_tmp;
            S2_each = S2_tmp;
        end

        out.C_sem  = std(C_each,  0, 1, 'omitnan') ./ sqrt(nSeg);
        out.C2_sem = std(C_each.^2, 0, 1, 'omitnan') ./ sqrt(nSeg);

        out.S1_sem = std(S1_each, 0, 1, 'omitnan') ./ sqrt(nSeg);
        out.S2_sem = std(S2_each, 0, 1, 'omitnan') ./ sqrt(nSeg);

    catch ME
        out.nChronuxErrors = out.nChronuxErrors + 1;
        out.lastChronuxError = ['SEM calculation failed: ' ME.message];

        warning('Chronux trialwise SEM calculation failed: %s', ME.message);

        out.C_sem  = nan(size(out.C_mean));
        out.C2_sem = nan(size(out.C2_mean));
        out.S1_sem = nan(size(out.S1_mean));
        out.S2_sem = nan(size(out.S2_mean));
    end

else
    out.C_sem  = nan(size(out.C_mean));
    out.C2_sem = nan(size(out.C2_mean));
    out.S1_sem = nan(size(out.S1_mean));
    out.S2_sem = nan(size(out.S2_mean));
end

end
function M = orientChronuxTrialOutput(M, nTrials, nFreq)
% orientChronuxTrialOutput
% -------------------------------------------------------------------------
% Chronux trialave=0 outputs can sometimes be frequencies x trials or
% trials x frequencies depending on function/version/output.
%
% This helper returns:
%
%       trials x frequencies
% -------------------------------------------------------------------------

if isempty(M)
    M = nan(nTrials, nFreq);
    return
end

if isvector(M)
    M = M(:)';

    if nTrials == 1 && numel(M) == nFreq
        return
    else
        M = nan(nTrials, nFreq);
        return
    end
end

sz = size(M);

if sz(1) == nFreq && sz(2) == nTrials
    M = M';
elseif sz(1) == nTrials && sz(2) == nFreq
    % already trials x frequencies
else
    warning('Unexpected Chronux trial output size: [%d %d]. Expected [%d %d] or [%d %d].', ...
        sz(1), sz(2), nTrials, nFreq, nFreq, nTrials);

    M = nan(nTrials, nFreq);
end

end

function confC = calculateCoherenceConfC(params)
% calculateCoherenceConfC
% -------------------------------------------------------------------------
% Calculates approximate theoretical coherence confidence threshold.
%
% For magnitude coherence:
%   confC = sqrt(1 - p^(1/(K - 1)))
%
% K = number of tapers.
% p = significance level, usually 0.05.
% -------------------------------------------------------------------------

confC = nan;

% Default alpha
pval = 0.05;
if isfield(params,'err') && numel(params.err) >= 2 && isfinite(params.err(2))
    pval = params.err(2);
end

% Get number of tapers K
K = nan;

if isfield(params,'tapers') && ~isempty(params.tapers)
    tapers = params.tapers;

    if isnumeric(tapers)
        if numel(tapers) >= 2
            % Chronux style [TW K]
            K = tapers(2);
        elseif ismatrix(tapers)
            % Precomputed tapers can be samples x K
            K = size(tapers,2);
        end
    end
end

if ~isfinite(K) || K <= 1 || ~isfinite(pval) || pval <= 0 || pval >= 1
    return
end

confC = sqrt(1 - pval^(1/(K - 1)));

end
function cohParams = getChronuxParams(Fs)

% --- Base (used for Alert / Asleep / All) ---
cohParams.Rest.tapers   = [5,9];     
cohParams.Rest.pad      = 1;
cohParams.Rest.fpass    = [0,1];   
cohParams.Rest.trialave = 0;
cohParams.Rest.err      = [2,0.05];
cohParams.Rest.Fs       = Fs;

% --- Copy base ---
cohParams.Alert  = cohParams.Rest;
cohParams.Asleep = cohParams.Rest;
cohParams.All    = cohParams.Rest;

% --- Sleep states 
cohParams.NREM = cohParams.Rest;
cohParams.NREM.tapers = [3,5];

cohParams.REM  = cohParams.Rest;
cohParams.REM.tapers = [3,5];

end


function S = initSignalCells(allSigTypes)
S = struct();

if isstring(allSigTypes)
    allSigTypes = cellstr(allSigTypes);
elseif ischar(allSigTypes)
    allSigTypes = {allSigTypes};
end

for ii = 1:numel(allSigTypes)
    sigName = allSigTypes{ii};
    S.(sigName) = {};
end
end

function AnimalSpectral = initializeAnimalStruct(animalID, pairInfo, opt)
AnimalSpectral = struct();
AnimalSpectral.animalID = animalID;
AnimalSpectral.meta = struct();
AnimalSpectral.meta.forceRecalc = logical(opt.forceRecalc);
AnimalSpectral.meta.includeRest = logical(opt.includeRest);
AnimalSpectral.meta.minSleepMinForAsleep = opt.minSleepMinForAsleep;
AnimalSpectral.pairs = struct();

for ii = 1:numel(pairInfo)
    pk = pairInfo(ii).pairKey;
    AnimalSpectral.pairs.(pk).sig1Type = pairInfo(ii).sig1Type;
    AnimalSpectral.pairs.(pk).sig2Type = pairInfo(ii).sig2Type;
    AnimalSpectral.pairs.(pk).pairType = pairInfo(ii).pairType;
    AnimalSpectral.pairs.(pk).states = struct();
    AnimalSpectral.pairs.(pk).states.Alert = struct();
    AnimalSpectral.pairs.(pk).states.Asleep = struct();
    AnimalSpectral.pairs.(pk).states.All = struct();
    AnimalSpectral.pairs.(pk).states.Stim = struct();
    AnimalSpectral.pairs.(pk).states.NREM = struct();
    AnimalSpectral.pairs.(pk).states.REM = struct();
    if logical(opt.includeRest)
        AnimalSpectral.pairs.(pk).states.Rest = struct();
    end
end

end

%% =========================================================================
% General helpers
%% =========================================================================
function pairInfo = resolvePairTypes(pairTypes)
pairInfo = struct([]);
for ii = 1:numel(pairTypes)
    [sig1Type, sig2Type] = resolvePairType(pairTypes{ii});
    pairInfo(ii).pairType = pairTypes{ii};
    pairInfo(ii).sig1Type = sig1Type;
    pairInfo(ii).sig2Type = sig2Type;
    pairInfo(ii).pairKey = matlab.lang.makeValidName([sig1Type '_vs_' sig2Type]);
end
end

function [sig1Type, sig2Type] = resolvePairType(pairType)
switch char(pairType)
    case 'NE_CBV_NE_GFP'
        sig1Type = 'NE_CBV';
        sig2Type = 'NE_GFP';
    case 'ACh_CBV_ACh_GFP'
        sig1Type = 'ACh_CBV';
        sig2Type = 'ACh_GFP';
    case 'NE_CBV_Pupil'
        sig1Type = 'NE_CBV';
        sig2Type = 'Pupil';
    case 'ACh_CBV_Pupil'
        sig1Type = 'ACh_CBV';
        sig2Type = 'Pupil';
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
if isempty(d), error('Could not find file matching pattern: %s', pattern); end
tmp = load(d(1).name,'-mat');
if isfield(tmp,varName), S = tmp.(varName);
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
if ~isfield(ScoringResults,'fileIDs') || ~isfield(ScoringResults,'labels'), return; end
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
if isfield(tmp,'ProcData'), ProcData = tmp.ProcData; else, ProcData = []; end
procDataCache(procDataFileID) = ProcData;
end

function tf = fileHasAnyStimProcData(ProcData)
tf = false;
try
    if isfield(ProcData,'data') && isfield(ProcData.data,'stimulations') && ~isempty(ProcData.data.stimulations)
        stimStruct = ProcData.data.stimulations;
        stimFields = fieldnames(stimStruct);
        for ff = 1:numel(stimFields)
            thisVal = stimStruct.(stimFields{ff});
            if iscell(thisVal)
                if isempty(thisVal), continue; end
                if any(cellfun(@(x) ~isempty(x), thisVal))
                    tf = true; return
                end
            else
                if ~isempty(thisVal)
                    tf = true; return
                end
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
    if isfield(ProcData,'notes') && isfield(ProcData.notes,'dsFs') && ~isempty(ProcData.notes.dsFs)
        fs = ProcData.notes.dsFs;
    end
catch
end
end

function fileID = getFileIDFromProcFile(procDataFileID)
fileID = '';
try
    if exist('GetFileInfo_FP_CaMKIIa','file') == 2
        [~,~,fileID] = GetFileInfo_FP_CaMKIIa(procDataFileID);
        return
    elseif exist('GetFileInfo_JNeurosci2022_CaMKIIa','file') == 2
        [~,~,fileID] = GetFileInfo_JNeurosci2022_CaMKIIa(procDataFileID);
        return
    end
catch
end
tok = regexp(procDataFileID,'^[^_]+_(.*?)_ProcData\.mat$','tokens','once');
if ~isempty(tok), fileID = tok{1}; end
end

function procFile = findProcFileByFileID(dataLocation, animalID, fileID)
procFile = '';
d = dir(fullfile(dataLocation, sprintf('%s_%s*_ProcData.mat', animalID, fileID)));
if ~isempty(d), procFile = d(1).name; end
end

function strDay = getDayStringFromFileID(fileID, animalID, dataLocation)
strDay = '';
procMatch = dir(fullfile(dataLocation, sprintf('%s_%s*_ProcData.mat', animalID, fileID)));
if isempty(procMatch), return; end
procName = procMatch(1).name;
try
    if exist('GetFileInfo_FP_CaMKIIa','file') == 2 && exist('ConvertDate_FP_CaMKIIa','file') == 2
        [~,fileDate,~] = GetFileInfo_FP_CaMKIIa(procName);
        strDay = ConvertDate_FP_CaMKIIa(fileDate);
    elseif exist('GetFileInfo_JNeurosci2022_CaMKIIa','file') == 2 && exist('ConvertDate_FP_CaMKIIa','file') == 2
        [~,fileDate,~] = GetFileInfo_JNeurosci2022_CaMKIIa(procName);
        strDay = ConvertDate_FP_CaMKIIa(fileDate);
    end
catch
end
end

function x = getProcSignalByType(ProcData, sigType)
x = [];
switch sigType
    case 'ACh_CBV'
        if isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_ACh'), x = ProcData.data.CBV.P_ACh; end
    case 'NE_CBV'
        if isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_NE'), x = ProcData.data.CBV.P_NE; end
    case 'ACh_GFP'
        if isfield(ProcData.data,'GFP') && isfield(ProcData.data.GFP,'P_ACh'), x = ProcData.data.GFP.P_ACh; end
    case 'NE_GFP'
        if isfield(ProcData.data,'GFP') && isfield(ProcData.data.GFP,'P_NE'), x = ProcData.data.GFP.P_NE; end
    case 'Pupil'
        if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter'), x = ProcData.data.Pupil.zDiameter; end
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

if ~iscell(fileIDs)
    if ischar(fileIDs) || isstring(fileIDs)
        fileIDs = cellstr(fileIDs);
    else
        fileIDs = num2cell(fileIDs,2);
    end
end
fileIDs = fileIDs(:);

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
if isempty(singleBaselineFile) || ~exist(singleBaselineFile,'file'), return; end

if isempty(cache)
    tmp = load(singleBaselineFile,'-mat');
    fns = fieldnames(tmp);
    cache = tmp.(fns{1});
end

if ~isfield(cache,'global') || ~isfield(cache.global, strDay), return; end

rec = cache.global.(strDay);
stats = [];
if isfield(rec,'stats')
    stats = rec.stats;
elseif isfield(rec,'manualSelection') && isfield(rec.manualSelection,'stats')
    stats = rec.manualSelection.stats;
end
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
            if isfield(stats,'Pupil') && isfield(stats.Pupil,'zDiameter')
                mu = stats.Pupil.zDiameter.mean;
            elseif isfield(stats,'Pupil') && isfield(stats.Pupil,'Diameter')
                mu = stats.Pupil.Diameter.mean;
            end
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
if isempty(ProcData) || ~isfield(ProcData,'data'), return; end

fullSig = getProcSignalByType(ProcData, sigType);
if isempty(fullSig), return; end

[xfull, singleBaselineCache] = applySingleBaselineToVector(fullSig, fileID, animalID, dataLocation, sigType, singleBaselineFile, singleBaselineCache); %#ok<NASGU>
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
    b0Sec = NaN; b1Sec = NaN;
end

if ~isfinite(b0Sec) || b0Sec < 0 || b1Sec <= b0Sec
    sleepEndSec = findContiguousSleepBoutEndSec(labels, episodeOnsetSec, episodeEndSec);
    b0Sec = sleepEndSec + params.sleepFallbackRelEndSec(1);
    b1Sec = sleepEndSec + params.sleepFallbackRelEndSec(2);
end

N = numel(fullSig);
[b0,b1,ok] = sec2indsLocal(b0Sec, b1Sec, getProcSamplingRate(ProcData, 30), N);
if ~ok, return; end

bmu = mean(fullSig(b0:b1), 'omitnan');
if isfinite(bmu), x = x - bmu; end
end

function anchorSec = findNearestPriorNREMOnsetSec(labels, episodeOnsetSec, sleepState)
anchorSec = NaN;
if isempty(labels), return; end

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

if isempty(nremStarts), return; end
priorStarts = nremStarts(nremStarts <= episodeOnsetBin);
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
    if strcmp(labels{i}, 'Not Sleep')
        break
    end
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
function confC = calculateCoherenceConfC_fromTrials(params, nSegments)
% calculateCoherenceConfC_fromTrials
% -------------------------------------------------------------------------
% Manual theoretical coherence confidence threshold.
%
% For magnitude coherence:
%
%   dof = 2 * K * nSegments
%   confC = sqrt(1 - p^(1/(dof/2 - 1)))
%
% This simplifies to:
%
%   confC = sqrt(1 - p^(1/(K*nSegments - 1)))
%
% where:
%   K         = number of tapers
%   nSegments = number of independent chunks/trials
%   p         = significance level, usually 0.05
% -------------------------------------------------------------------------

confC = nan;

if nargin < 2 || isempty(nSegments) || ~isfinite(nSegments)
    nSegments = 1;
end

nSegments = max(1, round(nSegments));

% Default alpha
pval = 0.05;

if isfield(params, 'err') && numel(params.err) >= 2 && isfinite(params.err(2))
    pval = params.err(2);
end

% Get number of tapers K
K = nan;

if isfield(params, 'tapers') && ~isempty(params.tapers)

    tapers = params.tapers;

    if isnumeric(tapers)

        if isvector(tapers) && numel(tapers) >= 2
            % Chronux style: [TW K]
            K = tapers(2);

        elseif ismatrix(tapers)
            % Precomputed tapers: samples x K
            K = size(tapers, 2);
        end
    end
end

if ~isfinite(K) || K <= 1 || ~isfinite(pval) || pval <= 0 || pval >= 1
    return
end

denom = K * nSegments - 1;

if denom <= 0
    return
end

confC = sqrt(1 - pval^(1 / denom));

end
