function StageThreeProcessing_FP_GRABNE_Optimized()

% PIPELINE (in order)
%   1) Gather file lists / data types / dirs
%   2) Create trial spectrograms (your CreateTrialSpectrograms_GRABNE)
%   3) Capture manual baseline TIME WINDOWS ONLY (no stats yet)
%   4) CategorizeData_FP (adds flags)
%   5) Extract RestData (ExtractRestingData_FP_GRABNE)
%   6) Extract EventData (ExtractEventTriggeredData_FP_GRABNE)
%   7) Compute BOTH baselines in one pass:
%        - setDuration (CalculateRestingBaselines_FP_Shak)
%        - manualSelection (computed later from stored times)
%      Saves: [animal]_ManualBaselineFileList.mat and [animal]_RestingBaselines.mat
%   8) Inject zPupil (zDiameter) into RestData/EventData + baseline struct
%   9) Normalize RestData   (NormBehavioralDataStruct_FP_EEG)
%  10) Normalize EventData  (NormBehavioralDataStruct_FP_EEG)
%  11) Spectrogram baselines (CalculateSpectrogramBaselines_FP)
%  12) Normalize spectrograms (NormalizeSpectrograms_FP)
%  13) Create AllSpecData struct (CreateAllSpecDataStruct_FP)
%  14) Generate single-trial figures 
%
% USAGE
%   >> StageThreeProcessing_FP_GRABNE_Optimized

%% ---------------- [1] Gather file lists / types / dirs ----------------
clearvars; clc;
disp('[1] Gathering files & metadata...')
rawDataFileStruct = dir('*_RawData.mat');
rawDataFiles      = {rawDataFileStruct.name}';
rawDataFileIDs    = char(rawDataFiles);

procDataFileStruct = dir('*_ProcData.mat');
if isempty(procDataFileStruct)
    error('No *_ProcData.mat found in this folder.');
end
procDataFiles   = {procDataFileStruct.name}';
procDataFileIDs = char(procDataFiles);

[animalID,~,~] = GetFileInfo_FP(procDataFileIDs(1,:));

% You can change these as needed
dataTypes       = {'CBV','GFP','Isos','cortical_LH','EMG','Pupil','binWhiskerAngle','whiskerAngle','binForceSensor','forceSensor'};
neuralDataTypes = {'cortical_LH'};
basefile        = [animalID '_RestingBaselines.mat'];

curDir     = cd; %#ok<NASGU>
stimulationType = 'pulse';

% trial duration & setDuration minutes
S = load(procDataFileIDs(1,:),'ProcData');
ProcData = S.ProcData;
trialDuration_sec = length(ProcData.data.EMG.emg)/ProcData.notes.dsFs;
targetMinutes     = trialDuration_sec/60;

%% ---------------- [2] Manual baseline times ONLY ----------------------

disp('[2] Capture manual baseline time windows (times only)...')
fiberType = 2;
[ManualTimes, ManualBaselineFileList] = CalculateManualBaselineTimes_ONLY_FP_GRABNE(fiberType, procDataFileIDs,false);
save([animalID '_ManualBaselineTimes_ONLY.mat'],'ManualTimes','-v7.3','-nocompression');
save([animalID '_ManualBaselineFileList.mat'],'ManualBaselineFileList','-v7.3','-nocompression');

%% ---------------- [3] Calculate trial spectrograms --------------------
disp('[3] Creating trial spectrograms...')
CreateTrialSpectrograms_GRABNE(rawDataFileIDs, neuralDataTypes,'whichSpec','AB');

%% ---------------- [4] calculate Zscores  -------------------------------
disp('[5] Calculating Zscore for Pupil (flags)...')
InjectZDiameter_PerDay(procDataFileIDs, 'ForceRecompute',false); 
%% ---------------- [5] CategorizeData_FP -------------------------------
disp('[5] Categorizing data (flags)...')
for a = 1:size(procDataFileIDs,1)
    procDataFileID = procDataFileIDs(a,:);
    CategorizeData_FP(procDataFileID, stimulationType); %,true
end
%% ---------------- [6] Extract RestData -------------------------------
disp('[6] Extracting RestData...')
tic;
RestData = ExtractRestingData_FP_Optimized(procDataFileIDs, dataTypes, 'force', false);
toc;
%% ---------------- [7] Compute BOTH baselines (setDuration + manual) ---
disp('[7] Computing RestingBaselines (setDuration + manual) ...')


if ~exist('RestData','var') && isfile([animalID '_RestData.mat'])
    load([animalID '_RestData.mat'],'RestData');
end
% Load the manual time windows produced in step 3 (if not already in memory)
manualTimesFile = [animalID '_ManualBaselineTimes_ONLY.mat'];
if ~exist('ManualTimes','var')
    if isfile(manualTimesFile)
        Smt = load(manualTimesFile,'ManualTimes');
        if isfield(Smt,'ManualTimes'); ManualTimes = Smt.ManualTimes; else; ManualTimes = struct('global',struct()); end
    else
        warning('No ManualBaselineTimes_ONLY MAT found. Manual baselines will be empty.');
        ManualTimes = struct('global',struct());
    end
end

% Build both: setDuration + manualSelection (from ManualTimes)
RestingBaselines = CalculateRestingBaselines_BothModes_FP_GRABNE( ...
    animalID, targetMinutes, trialDuration_sec, RestData, ManualTimes);
save(basefile,'RestingBaselines','-v7.3','-nocompression');

%% ---------------- [7.5] Pick baseline type ---------------------
if ~exist('RestingBaselines','var') && isfile([animalID '_RestingBaselines.mat'])
    load([animalID '_RestingBaselines.mat'],'RestingBaselines');
end
updatedBaselineType = 'manualSelection';
if ~isfield(RestingBaselines, updatedBaselineType) || isempty(RestingBaselines.(updatedBaselineType))
    warning('manualSelection baselines are empty. Falling back to setDuration.');
    updatedBaselineType = 'setDuration';
end
%% ---------------- [8] Extract EventData ------------------------------
tic;
disp('[8] Extracting EventData and Normalize using resting baseline...')
dataTypes = {'CBV','GFP','Isos','cortical_LH','EMG','Pupil', ...
             'binWhiskerAngle','whiskerAngle','binForceSensor','forceSensor'};
EventData = ExtractEventTriggeredData_FP_Normalized_GK( ...
    procDataFileIDs, ...
    dataTypes, ...
    RestingBaselines, ...
    updatedBaselineType, ...    
    'force', true, ...
    'incremental', false);
toc;
%% ---------------- [9] Normalize RestData ------------------------------
disp('[9] Normalizing RestData...')
RestData = NormBehavioralDataStruct_FP_Optimized(RestData, RestingBaselines, updatedBaselineType);
tic;
save([animalID '_RestData.mat'],'RestData','-v7.3','-nocompression');
toc;

%% ---------------- [10] Spectrogram baselines -------------

disp('[10] Calculating spectrogram baselines...')

% --- ensure ManualBaselineFileList exists; if not, load it ---
if ~exist('ManualBaselineFileList','var')
    mbl_file = [animalID '_ManualBaselineFileList.mat'];
    assert(isfile(mbl_file), 'ManualBaselineFileList file not found: %s', mbl_file);
    S = load(mbl_file, 'ManualBaselineFileList');   % exact var name
    ManualBaselineFileList = S.ManualBaselineFileList;
end

% --- ensure RestingBaselines exists; if not, load it if present ---
if ~exist('RestingBaselines','var') && isfile([animalID '_RestingBaselines.mat'])
    S = load([animalID '_RestingBaselines.mat'], 'RestingBaselines');
    RestingBaselines = S.RestingBaselines;
end

% require setDuration.baselineFileInfo to be present
assert(isfield(RestingBaselines,'setDuration') && ...
       isfield(RestingBaselines.setDuration,'baselineFileInfo'), ...
       'RestingBaselines.setDuration.baselineFileInfo is required and missing.');

% RestingBaselines = CalculateSpectrogramBaselines_FP( ...
%     animalID, neuralDataTypes, trialDuration_sec, RestingBaselines, updatedBaselineType);
% save(basefile,'RestingBaselines','-v7.3','-nocompression');

% --- run spectrogram baselines (updates ONLY RestingBaselines.Spectrograms.*) ---
RestingBaselines = CalculateSpectrogramBaselines_FromSetAndManual_FP( ...
    animalID, neuralDataTypes, trialDuration_sec, RestingBaselines, ManualBaselineFileList,'whichSpec','AB');

% --- save back: update only RestingBaselines (append to keep everything else on disk) ---
save([animalID '_RestingBaselines.mat'], 'RestingBaselines', '-append');

disp('Spectrogram baselines updated in RestingBaselines.Spectrograms.* and saved.');
%% ---------------- [11] Normalize spectrograms ------------
disp('[11] Normalizing spectrograms...')
tic;
NormalizeSpectrograms_FP(neuralDataTypes, RestingBaselines, 'whichSpec', 'AB');  % skips A
toc;

%% ---------------- [12] Create AllSpecData struct ----------------------
disp('[12] Creating AllSpecData struct...')
tic;
CreateAllSpecDataStruct_FP(animalID, neuralDataTypes, 'whichSpec','AB');  % skips A
toc;
%}
%% ---------------- [13] Plots ----------
disp('[13] Generating single-trial figures...')
Bilateral = 'n';%input('Is the ECoG bilateral: (y/n): ','s'); disp(' ')
saveFigs = 'y';
if strcmpi(Bilateral,'y')
    for bb = 1:size(procDataFileIDs,1)
        procDataFileID = procDataFileIDs(bb,:);
        h = GenerateSingleFigures_FP_GRABNE_BilateralECoG(procDataFileID, saveFigs);
        close(h)
    end
else
    for bb = 1:size(procDataFileIDs,1)
        procDataFileID = procDataFileIDs(bb,:);
        h = GenerateSingleFigures_FP_GRABNE(procDataFileID, saveFigs);
        close(h)
    end
end

disp('StageThreeProcessing — complete.')

end
