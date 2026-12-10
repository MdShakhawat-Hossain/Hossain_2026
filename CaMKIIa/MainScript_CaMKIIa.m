function outputFolder = MainScript_CaMKIIa(makeFigures)
% MainScript_CaMKIIa
%

% INPUT : per-animal CombinedImaging folders under the current MATLAB folder.
% OUTPUT: compact/full caches, figures and mean files in <pwd>\CaMKIIa_Analysis.
%
% Default reuses completed analysis. MainScript_CaMKIIa(false) verifies loads
% and selection without generating figures. All settings remain in this file.
%
% Data-safety rules used throughout:
%   * Every cache is written to a temporary file first and only moved over the
%     real file after the write has been verified (SafeSaveVar_CaMKIIa).
%   * Per-animal checkpoints: a crash only loses the animal being processed.
%   * a block's runFromStart flag replaces only the animals in FP_animalIDs inside
%     that block's existing caches; remake* flags rewrite a file from scratch (warning shown at start) and
%     the old file is kept as *_backup_<timestamp>.mat when backupOnRemake = true.
%   * Caches record an analysis-version / settings signature; a change is
%     detected and triggers a (confirmed, backed-up) rebuild instead of silently
%     reusing stale results.

if nargin<1, makeFigures=true; end
clc; close all
multiWaitbar('CloseAll');
waitbarCleanup = onCleanup(@() multiWaitbar('CloseAll')); %#ok<NASGU>

%% Animal IDs and physical hemisphere inclusion
% Select only the animals you want to analyze here.
% Each animal data folder is expected at:  <pwd>\<animalID>\CombinedImaging
% FP_animalIDs = {'NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079','NEACh081','NEACh083','NEACh084','NEACh091','NEACh092'};
FP_animalIDs = {'NEACh065','NEACh066','NEACh067','NEACh077','NEACh079'}; 

% NEACh076 and NEACh091 extremely high CBV
%% Master hemisphere selection
% LEFT  hemisphere = P_ACh = CaMKIIa LH
% RIGHT hemisphere = P_NE  = CaMKIIa RH
% Allowed values: 'Both' | 'LH' | 'RH'
hemisphereSelection = struct();
hemisphereSelection.NEACh065 = 'Both'; % opto
hemisphereSelection.NEACh066 = 'Both'; % opto
hemisphereSelection.NEACh067 = 'Both';
hemisphereSelection.NEACh076 = 'LH'; % High CBV
hemisphereSelection.NEACh077 = 'Both'; % opto
hemisphereSelection.NEACh078 = 'LH'; % Weak
hemisphereSelection.NEACh079 = 'Both';
hemisphereSelection.NEACh081 = 'Both'; % no CBV
hemisphereSelection.NEACh083 = 'LH'; % no CBV
hemisphereSelection.NEACh084 = 'Both'; % Nothing is useful
hemisphereSelection.NEACh091 = 'LH'; % High CBV
hemisphereSelection.NEACh092 = 'LH'; % High CBV


%% Figure controls
figureOnlyMode = false; % true: export all available cached figures without recomputation
combineValidHemispheres = true; % false: retain separated LH/RH plots

%% Match selected animals to their hemisphere information
includeLeft  = false(1,numel(FP_animalIDs));
includeRight = false(1,numel(FP_animalIDs));
for aa = 1:numel(FP_animalIDs)
    animalID = FP_animalIDs{aa};
    assert(isfield(hemisphereSelection,animalID), ...
        'No hemisphere selection defined for %s.',animalID);
    side = hemisphereSelection.(animalID);
    switch side
        case 'Both'
            includeLeft(aa)  = true;
            includeRight(aa) = true;
        case 'LH'
            includeLeft(aa)  = true;
            includeRight(aa) = false;
        case 'RH'
            includeLeft(aa)  = false;
            includeRight(aa) = true;
        otherwise
            error('Invalid hemisphere selection for %s: %s',animalID,side);
    end
end

%% Animal groups used downstream
leftAnimals  = FP_animalIDs(includeLeft);
rightAnimals = FP_animalIDs(includeRight);

%% Folders and save flags
% The MATLAB working directory is the experiment/data root.
rootFolder = pwd;

% Add only the code repository to the MATLAB path (not the data directory).
codeFolder = fileparts(mfilename('fullpath'));
addpath(genpath(codeFolder));
originalDirectory = pwd;
cleanupDirectory = onCleanup(@()cd(originalDirectory)); %#ok<NASGU>

% ALL generated analysis data lives with the dataset, not in the code repo.
resultsFolder = fullfile(rootFolder,'CaMKIIa_Analysis');
if ~isfolder(resultsFolder), mkdir(resultsFolder); end
manifestFile = fullfile(resultsFolder,'CacheManifest_CaMKIIa.mat');

if figureOnlyMode
    FigureOnly_CaMKIIa(resultsFolder,FP_animalIDs,hemisphereSelection,combineValidHemispheres);
    outputFolder=resultsFolder;
    return;
end

saveFigs='y';
saveMeanResults_Events=true;
saveMeanResults_Transitions=true;
% Per-block rerun flags.  'n': calculate only what is missing
%                         'y': recalculate the animals in FP_animalIDs for THAT block and
%                              REPLACE ONLY those animals inside its cache files
%                              (other animals in the files are kept)
% runFromStart.all = 'y' redoes every block.
runFromStart = struct();
runFromStart.all              = 'n';
runFromStart.sleepProbability = 'n';   % Block [1]
runFromStart.behavior         = 'n';   % Block [2]
runFromStart.transitions      = 'n';   % Block [3]
runFromStart.features         = 'n';   % Block [4] EventFeatures
runFromStart.events           = 'n';   % Event responses (stim / whisk / movement)
runFromStart.crossCorr        = 'n';   % Block [6]
runFromStart.spectral         = 'n';   % Block [7]
redo = @(blockName) strcmpi(runFromStart.all,'y') || strcmpi(runFromStart.(blockName),'y');
runSpearman=true;
runModel=true;            % model has its own settings in CBV_Model_CaMKIIa_Pupil

%% Simple workflow controls
% true  -> save LH and RH event/transition QC figures separately for every
%          animal, ignore hemisphereSelection for QC, then stop.
% false -> use hemisphereSelection for final animal-level population figures.
qcHemispheres = false;

% Used only after qcHemispheres = false.
% true  -> stop after final EventFeatures / transition / event figures.
% false -> continue to correlations, PSD/coherence, and modeling.
testPlotsOnly = false;

%% Large-cache save options
% Compact caches are the normal working files; full caches also keep all raw
% trial/event matrices (see README).
% make*   true -> ensure that version exists.
% remake  true -> REWRITE that cache file FROM SCRATCH using only the animals in
%                 FP_animalIDs (animals stored in the file but not listed are dropped).
%                 A warning/confirmation is shown at the start. To redo just some
%                 animals WITHOUT touching the rest, use that block's runFromStart flag instead.
% NOTE: leave all remake flags false for normal runs. They rebuild every time.
makeCompactData   = true;
makeFullData      = true;

% Remake flags per cache (each block has its own compact/full files):
%   transitions -> transitions_compact.mat / transitions_full.mat
%   features    -> features_compact.mat    / features_full.mat
%   events      -> Stim/Whisk/Movement_results_sleep_SingleBaseline_compact/_full.mat
remake = struct();
remake.transitions = struct('compact',false,'full',false);
remake.features    = struct('compact',false,'full',false);
remake.events      = struct('compact',false,'full',false);
% Shortcut: true here applies to ALL three blocks above.
remakeCompactData = false;
remakeFullData    = false;

%% Safety / convenience options
headless        = true;  % true: no 'missing results' dialogs (unattended runs). The remake warning/confirmation is ALWAYS shown.
backupOnRemake  = false;  % true: keep the old cache as *_backup_<timestamp>.mat before a remake/rebuild
checkpointEvery = 1;      % save caches after every N animals while calculating

%% Analysis versions
% Bump a string whenever you change the corresponding Calculate* code or its
% internal parameters. A mismatch with the saved cache triggers a rebuild
% prompt. (Feature windows below are tracked automatically.)
analysisVersion = struct();
analysisVersion.transitions = 'v1';
analysisVersion.events      = 'v1';
analysisVersion.features    = 'v1';

% What each mode does to the cache files:
%   normal            : only missing animals are calculated and added to the files
%   runFromStart.<block>='y' : animals in FP_animalIDs are recalculated and REPLACED in that block's files;
%                       animals not in FP_animalIDs stay exactly as they are
%   remake flags      : that cache file rewritten from scratch from FP_animalIDs only
% Effective wipe flags per block (a version is only wiped if it is also being made).
wipe = struct();
for bn = {'transitions','features','events'}
    wipe.(bn{1}).compact = makeCompactData && (remakeCompactData || remake.(bn{1}).compact);
    wipe.(bn{1}).full    = makeFullData    && (remakeFullData    || remake.(bn{1}).full);
end
clear bn
confirmRemakeStart(wipe,numel(FP_animalIDs),backupOnRemake);

%% Execution mode
fprintf('Running all analysis blocks serially.\n');

%% Output location
outputFolder = resultsFolder;
AnalysisResults = struct();
Manifest = readManifest(manifestFile);

%% Block [0] Build / reuse manual single baseline per day for each animal
overrideSingleBaseline = false;

for aa = 1:numel(FP_animalIDs)
    sid = FP_animalIDs{aa};
    dataLocation = fullfile(rootFolder,sid,'CombinedImaging');

    if ~isfolder(dataLocation)
        warning('Missing CombinedImaging folder for %s: %s',sid,dataLocation);
        continue
    end

    prevDir = pwd;
    cd(dataLocation);

    procFiles = dir('*_ProcData.mat');
    if isempty(procFiles)
        warning('No *_ProcData.mat files found for %s in %s',sid,dataLocation);
        cd(prevDir);
        continue
    end

    procDataFileIDs = char({procFiles.name}');
    try
        SelectManualBaselineWindow_SingleBaseline([],procDataFileIDs,overrideSingleBaseline);
    catch ME
        cd(prevDir);
        rethrow(ME);
    end

    cd(prevDir);
    multiWaitbar('Selecting single baselines','Value',aa/numel(FP_animalIDs));
end

assert(isfolder(resultsFolder),'Missing saved-results folder.');

%% Block [1] SleepProbability
% Reuse saved results; calculate only missing animals (saved after each animal).
BlockResults = simpleAnimalBlock('SleepProbability','Analyzing sleep probability', ...
    fullfile(resultsFolder,'sleepProbability.mat'),FP_animalIDs,rootFolder, ...
    redo('sleepProbability'),headless, ...
    @(sid)CalculateSleepProbability_CaMKIIa(fullfile(rootFolder,sid,'CombinedImaging'), ...
        sid,'n',resultsFolder,struct()), ...
    'SleepProbability');
for aa = 1:numel(FP_animalIDs)
    sid = FP_animalIDs{aa};
    AnalysisResults.(sid).SleepProbability = BlockResults.(sid);
end
clear BlockResults

%% Block [2] BehaviorDistributions
BlockResults = simpleAnimalBlock('BehaviorDistributions','Analyzing behavioral distributions', ...
    fullfile(resultsFolder,'behavior.mat'),FP_animalIDs,rootFolder, ...
    redo('behavior'),headless, ...
    @(sid)CalculateBehavior_CaMKIIa(fullfile(rootFolder,sid,'CombinedImaging'), ...
        sid,resultsFolder,struct()), ...
    'BehaviorDistributions');
for aa = 1:numel(FP_animalIDs)
    sid = FP_animalIDs{aa};
    AnalysisResults.(sid).BehaviorDistributions = BlockResults.(sid);
end
clear BlockResults

%% Block [3] Transitions
trSig = struct('version',analysisVersion.transitions);
trStatus = signatureStatus(Manifest,'transitions',trSig);
trRebuild = strcmp(trStatus,'changed') && decideSignatureChange('Transitions',headless);
trKeepOld = strcmp(trStatus,'changed') && ~trRebuild;

o = struct();
o.makeFull = makeFullData;          o.makeCompact = makeCompactData;
o.wipeFull = wipe.transitions.full || trRebuild;  o.wipeCompact = wipe.transitions.compact || trRebuild;
o.redo = redo('transitions');        o.headless = headless;
o.backupOnRemake = backupOnRemake;   o.checkpointEvery = checkpointEvery;

TransitionResultsForUse = cachedAnimalBlock('Transitions', ...
    'Analyzing behavioral transitions triggered changes',FP_animalIDs,rootFolder, ...
    fullfile(resultsFolder,'transitions_full.mat'), ...
    fullfile(resultsFolder,'transitions_compact.mat'), ...
    @(sid)getResultField(CalculateTransitions_CaMKIIa( ...
        fullfile(rootFolder,sid,'CombinedImaging'),sid,'n',resultsFolder,struct()), ...
        sid,'Transitions'), ...
    @compactTransitionsOne,o);

% MODEL INPUT FIX: cachedAnimalBlock returns Compact when makeCompactData=true.
% Always load the FULL transition cache before constructing model means.
if saveMeanResults_Transitions && runModel && ~qcHemispheres
    fullTransitionFile = fullfile(resultsFolder,'transitions_full.mat');
    assert(isfile(fullTransitionFile), ...
        'Missing full transition cache: %s',fullTransitionFile);
    fprintf('Loading FULL transition trials for model means: %s\n',fullTransitionFile);
    FullTransitionData = loadBlockResults(fullTransitionFile);
    transitionNames = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
    rawNames = {'AChGFPRaw','NEGFPRaw','AChCBVRaw','NECBVRaw','PupilRaw'};
    for aa = 1:numel(FP_animalIDs)
        sid = FP_animalIDs{aa};
        assert(isfield(FullTransitionData,sid), ...
            'Full transition cache has no entry for %s.',sid);
        A = FullTransitionData.(sid);
        for tt = 1:numel(transitionNames)
            tr = transitionNames{tt};
            assert(isfield(A,tr), ...
                'Full transition cache has no %s for %s.',tr,sid);
            T = A.(tr);
            hasRaw = false;
            for rr = 1:numel(rawNames)
                fld = rawNames{rr};
                if isfield(T,fld) && ~isempty(T.(fld))
                    hasRaw = true;
                    break
                end
            end
            if ~hasRaw
                error('CaMKIIa:MissingFullTransitionTrials', ...
                    ['Full transition cache has NO raw trial matrices for %s/%s. ' ...
                     'This is not a compact/full selection bug anymore. ' ...
                     'Check CalculateTransitions_CaMKIIa and rebuild the full ' ...
                     'transition cache with Raw trial fields preserved.'],sid,tr);
            end
        end
    end
    TransitionResultsForUse = FullTransitionData;
    clear FullTransitionData transitionNames rawNames
end

if ~trKeepOld && ~strcmp(trStatus,'same')
    writeManifestEntry(manifestFile,'transitions',trSig);
end
for aa = 1:numel(FP_animalIDs)
    sid = FP_animalIDs{aa};
    AnalysisResults.(sid).Transitions = TransitionResultsForUse.(sid);
end
clear TransitionResultsForUse o

%% Block [4] EventFeatures
cfg=struct();
% STIM
cfg.featWin.stim.CBV.P_NE    = [0 3];
cfg.featWin.stim.CBV.P_ACh   = [0 3];
cfg.featWin.stim.GFP.P_NE    = [0 3];
cfg.featWin.stim.GFP.P_ACh   = [0 3];
cfg.featWin.stim.OTHER.OTHER = [0 5];
% WHISK
cfg.featWin.whisk.CBV.P_NE    = [0 3];
cfg.featWin.whisk.CBV.P_ACh   = [0 3];
cfg.featWin.whisk.GFP.P_NE    = [0 5];
cfg.featWin.whisk.GFP.P_ACh   = [0 5];
cfg.featWin.whisk.OTHER.OTHER = [0 5];
% MOVEMENT
cfg.featWin.movement.CBV.P_NE    = [0 2];
cfg.featWin.movement.CBV.P_ACh   = [0 2];
cfg.featWin.movement.GFP.P_NE    = [0 5];
cfg.featWin.movement.GFP.P_ACh   = [0 5];
cfg.featWin.movement.OTHER.OTHER = [0 5];
% REST
cfg.featWin.rest.CBV.P_NE    = [-7 -3];
cfg.featWin.rest.CBV.P_ACh   = [-7 -3];
cfg.featWin.rest.GFP.P_NE    = [-7 -3];
cfg.featWin.rest.GFP.P_ACh   = [-7 -3];
cfg.featWin.rest.OTHER.OTHER = [-7 -3];
% OPTOSTIM
cfg.featWin.optoStim.CBV.P_NE    = [3 7];
cfg.featWin.optoStim.CBV.P_ACh   = [3 7];
cfg.featWin.optoStim.GFP.P_NE    = [2 7];
cfg.featWin.optoStim.GFP.P_ACh   = [2 7];
cfg.featWin.optoStim.OTHER.OTHER = [2 8];
cfg.saveToDisk=false;

% Event features are only needed for the final population figures. In QC mode
% they are skipped entirely (nothing downstream uses them).
if ~qcHemispheres
    ftSig = struct('version',analysisVersion.features,'featWin',cfg.featWin);
    ftStatus = signatureStatus(Manifest,'features',ftSig);
    ftRebuild = strcmp(ftStatus,'changed') && decideSignatureChange('EventFeatures',headless);
    ftKeepOld = strcmp(ftStatus,'changed') && ~ftRebuild;

    o = struct();
    o.makeFull = makeFullData;          o.makeCompact = makeCompactData;
    o.wipeFull = wipe.features.full || ftRebuild;  o.wipeCompact = wipe.features.compact || ftRebuild;
    o.redo = redo('features');           o.headless = headless;
    o.backupOnRemake = backupOnRemake;   o.checkpointEvery = checkpointEvery;

    cfgFeat = cfg;
    FeatureResultsForUse = cachedAnimalBlock('EventFeatures', ...
        'Analyzing event features',FP_animalIDs,rootFolder, ...
        fullfile(resultsFolder,'features_full.mat'), ...
        fullfile(resultsFolder,'features_compact.mat'), ...
        @(sid)getResultField(CalculateFeatures_CaMKIIa( ...
            fullfile(rootFolder,sid,'CombinedImaging'),sid,resultsFolder,struct(),cfgFeat), ...
            sid,'EventFeatures'), ...
        @compactFeaturesOne,o);

    if ~ftKeepOld && ~strcmp(ftStatus,'same')
        writeManifestEntry(manifestFile,'features',ftSig);
    end
    for aa = 1:numel(FP_animalIDs)
        sid = FP_animalIDs{aa};
        AnalysisResults.(sid).EventFeatures = FeatureResultsForUse.(sid);
    end
    clear FeatureResultsForUse o cfgFeat
end

%% Plot event-related mean features -- original figure and settings
groups=struct();
groups.GFP_NE=rightAnimals; groups.GFP_ACh=leftAnimals;
groups.CBV_NE=rightAnimals; groups.CBV_ACh=leftAnimals;
groups.GFP_Comb=union(leftAnimals,rightAnimals);
groups.CBV_Comb=union(leftAnimals,rightAnimals);
groups.Pupil=FP_animalIDs; groups.OptoStim=FP_animalIDs;
if makeFigures && ~qcHemispheres
    OriginalFeatures_CaMKIIa(outputFolder,saveFigs,filesep,AnalysisResults,FP_animalIDs,'mean',true, ...
        'baselineMode','BoutBL','plotGFPMode','combined','plotCBVMode','combined', ...
        'groups',groups,'useOptoStim',false,'makeStimNormalizedCopy',false, ...
        'normalizationEvent','Stim','stimNormUseAbs',true,'normMinDenom',1e-6, ...
        'combineValidHemispheres',combineValidHemispheres,'hemisphereSelection',hemisphereSelection);
    close all
end
%% Plot the sleep transitions
cfg = struct();
cfg.useMedianFilterCBV   = false;
cfg.useMedianFilterGFP   = false;
cfg.useMedianFilterPupil = false;
cfg.medFiltWin           = 15; % legacy; median filtering disabled
cfg.plotLowPassHz        = 1;
cfg.plotFs               = 30;
% Which figures to generate
cfg.plotMain       = true;
cfg.plotCBVvsPupil = true;
cfg.plotGFPvsPupil = true;
% Modes
cfg.cbvMode = 'combined';     % valid hemispheres combined within each animal
cfg.gfpMode = 'ne';           % combined CaMKIIa is stored in the canonical NE slot by plotting code
% Legacy toggles
cfg.plotOnlyCBV = false;
cfg.plotOnlyGFP = false;
% Labels
cfg.labels.CBVRH       = 'CBV RH';
cfg.labels.CBVLH       = 'CBV LH';
cfg.labels.CBVCombined = 'CBV';
cfg.labels.NE          = 'CaMKIIa';
cfg.labels.ACh         = 'CaMKIIa LH';
cfg.labels.Pupil       = 'Pupil';
% Legacy ACh toggle
cfg.plotACh = false;
% ===================== Per-transition yyaxis limits =====================
cfg.ylims = struct();
cfg.ylims.AWAKEtoNREM.left  = [-0.75 1];
cfg.ylims.AWAKEtoNREM.right = [-3.5 3];
cfg.ylims.NREMtoAWAKE.left  = [-0.75 1];
cfg.ylims.NREMtoAWAKE.right = [-3.5 3];
cfg.ylims.NREMtoREM.left    = [-0.75 2];
cfg.ylims.NREMtoREM.right   = [-3.5 7];
cfg.ylims.REMtoAWAKE.left   = [-0.75 2];
cfg.ylims.REMtoAWAKE.right  = [-3.5 7];
% ===================== OPTIONAL: CBV vs Pupil limits =====================
cfg.ylims_CBV_Pupil = struct();
cfg.ylims_CBV_Pupil.AWAKEtoNREM.left  = [-0.75 1];
cfg.ylims_CBV_Pupil.AWAKEtoNREM.right = [-2 1.5];
cfg.ylims_CBV_Pupil.NREMtoAWAKE.left  = [-0.75 1];
cfg.ylims_CBV_Pupil.NREMtoAWAKE.right = [-2 1.5];
cfg.ylims_CBV_Pupil.NREMtoREM.left    = [-0.75 2];
cfg.ylims_CBV_Pupil.NREMtoREM.right   = [-2 3];
cfg.ylims_CBV_Pupil.REMtoAWAKE.left   = [-0.75 2];
cfg.ylims_CBV_Pupil.REMtoAWAKE.right  = [-2 3];
% ===================== OPTIONAL: GFP vs Pupil limits =====================
cfg.ylims_GFP_Pupil = struct();
cfg.ylims_GFP_Pupil.AWAKEtoNREM.left  = [-3.5 3];
cfg.ylims_GFP_Pupil.AWAKEtoNREM.right = [-2 1.5];
cfg.ylims_GFP_Pupil.NREMtoAWAKE.left  = [-3.5 3];
cfg.ylims_GFP_Pupil.NREMtoAWAKE.right = [-2 1.5];
cfg.ylims_GFP_Pupil.NREMtoREM.left    = [-3.5 7];
cfg.ylims_GFP_Pupil.NREMtoREM.right   = [-2 3];
cfg.ylims_GFP_Pupil.REMtoAWAKE.left   = [-3.5 7];
cfg.ylims_GFP_Pupil.REMtoAWAKE.right  = [-2 3];
% ================= Legend locations per transition =================
cfg.legend = struct();
cfg.legend.location = struct();
cfg.legend.location.AWAKEtoNREM = 'northwest';
cfg.legend.location.NREMtoAWAKE = 'northeast';
cfg.legend.location.NREMtoREM   = 'northwest';
cfg.legend.location.REMtoAWAKE  = 'northeast';
% animal groups
cfg.groups.NE_GFP   = FP_animalIDs;
cfg.groups.ACh_GFP  = FP_animalIDs;
cfg.groups.NE_CBV   = FP_animalIDs;
cfg.groups.ACh_CBV  = FP_animalIDs;
cfg.groups.Pupil    = FP_animalIDs;
cfg.groups.CBV_Comb = cfg.groups.NE_CBV;
cfg.groups.NE_GFP=rightAnimals; cfg.groups.ACh_GFP=leftAnimals;
cfg.groups.NE_CBV=rightAnimals; cfg.groups.ACh_CBV=leftAnimals;
cfg.groups.CBV_Comb=union(leftAnimals,rightAnimals);
cfg.combineValidHemispheres = combineValidHemispheres;
cfg.hemisphereSelection = hemisphereSelection;
cfg.savePopMeanCI=saveMeanResults_Transitions;
cfg.makeFigures=makeFigures;
if ~qcHemispheres && (makeFigures || saveMeanResults_Transitions)
    OriginalTransitions_CaMKIIa(outputFolder,saveFigs,filesep,AnalysisResults,FP_animalIDs,'CaMKIIa','cfg',cfg);
    close all
end
%% QC: save LH and RH transition plots separately for every animal
if qcHemispheres && makeFigures
    for aa = 1:numel(FP_animalIDs)
        sid = FP_animalIDs{aa};
        for hh = 1:2
            cfgQC = cfg;
            cfgQC.combineValidHemispheres = false;
            cfgQC.hemisphereSelection = struct();
            cfgQC.savePopMeanCI = false;
            cfgQC.runPrePostStats = false;
            cfgQC.makeFigures = true;
            cfgQC.groups.Pupil = {sid};
            cfgQC.groups.CBV_Comb = {sid};
            if hh == 1
                side = 'LH';
                hemi = 'ach';
                cfgQC.groups.NE_GFP = {};
                cfgQC.groups.ACh_GFP = {sid};
                cfgQC.groups.NE_CBV = {};
                cfgQC.groups.ACh_CBV = {sid};
            else
                side = 'RH';
                hemi = 'ne';
                cfgQC.groups.NE_GFP = {sid};
                cfgQC.groups.ACh_GFP = {};
                cfgQC.groups.NE_CBV = {sid};
                cfgQC.groups.ACh_CBV = {};
            end
            cfgQC.gfpMode = hemi;
            cfgQC.cbvMode = hemi;
            cfgQC.fileTag = [sid '_' side];
            fprintf('QC transition plots: %s %s\n',sid,side);
            OriginalTransitions_CaMKIIa(outputFolder,saveFigs,filesep,AnalysisResults,{sid},'CaMKIIa','cfg',cfgQC);
            close all
        end
    end
end
clear AnalysisResults
%% Event responses: sensory stimulation, whisking and movement
% Event caches use separate compact/full files:
%   *_compact.mat -> mean/SD/SEM/CI95/N + minimal event identity
%   *_full.mat    -> all of the above + Raw/RawZ trial matrices

eventBases = {'Stim','Whisk','Movement'};
compactEventFiles = cellfun(@(x)fullfile(resultsFolder, ...
    [x '_results_sleep_SingleBaseline_compact.mat']),eventBases,'UniformOutput',false);
fullEventFiles = cellfun(@(x)fullfile(resultsFolder, ...
    [x '_results_sleep_SingleBaseline_full.mat']),eventBases,'UniformOutput',false);
eventVars = {'Stim_results','Whisk_results','Movement_results'};

evSig = struct('version',analysisVersion.events);
evStatus = signatureStatus(Manifest,'events',evSig);
evRebuild = strcmp(evStatus,'changed') && decideSignatureChange('Event responses',headless);
evKeepOld = strcmp(evStatus,'changed') && ~evRebuild;

% Spearman (Block 5) correlates single trials, so it needs the Raw matrices that
% only the full event cache keeps. Build the full cache automatically in that case.
needFullForSpearman = runSpearman && ~qcHemispheres && ~testPlotsOnly;
wantFullEv = makeFullData || needFullForSpearman;

wipeCompactEv = wipe.events.compact || evRebuild;   % rewrite compact file from scratch
wipeFullEv    = wipe.events.full    || evRebuild;   % rewrite full file from scratch
redoEv        = redo('events');              % replace only the animals in FP_animalIDs

% Completeness checks load each file once. Full files (large) are only
% inspected when they can actually matter.
compactComplete = eventSetComplete(compactEventFiles,eventVars,FP_animalIDs);
needCompactEvents = makeCompactData && (wipeCompactEv || redoEv || ~compactComplete);

fullComplete = false;
if wantFullEv || (needCompactEvents && ~wipeFullEv && ~redoEv)
    fullComplete = eventSetComplete(fullEventFiles,eventVars,FP_animalIDs);
end
needFullEvents = wantFullEv && (wipeFullEv || redoEv || ~fullComplete);

% If only compact needs (re)building and a valid full cache holds all selected
% animals, derive compact from full without touching source data.
if needCompactEvents && ~needFullEvents && fullComplete && ~wipeFullEv && ~redoEv
    for ii = 1:numel(eventBases)
        S = load(fullEventFiles{ii},eventVars{ii});
        X = CompactEventResults_CaMKIIa(S.(eventVars{ii}));
        SafeSaveVar_CaMKIIa(compactEventFiles{ii},eventVars{ii},X,'-v7', ...
            backupOnRemake && wipeCompactEv);
        clear S X
    end
    needCompactEvents = false;
    compactComplete = true;
end

if needCompactEvents || needFullEvents
    % One call for all animals: caches are loaded once, checkpointed after
    % every animal (atomic writes) and compacted once. Existing animals are
    % skipped unless a rebuild was requested.
    forceEv = redoEv || (needCompactEvents && wipeCompactEv) || (needFullEvents && wipeFullEv);
    % Start from an empty cache only for a wipe/remake of the cache being built on.
    % During a wipe there are NO intermediate saves, so the existing file stays
    % intact until the complete new one is ready.
    if wantFullEv, startFreshEv = wipeFullEv; else, startFreshEv = wipeCompactEv; end
    ckptEv = checkpointEvery;
    if startFreshEv, ckptEv = 0; end
    firstDir = fullfile(rootFolder,FP_animalIDs{1},'CombinedImaging');
    assert(isfolder(firstDir),'Missing CombinedImaging folder: %s',firstDir);

    if ~forceEv
        % Only genuinely missing animals reach this point; ask once.
        confirmMissingAnalysis('Event responses',FP_animalIDs,headless);
    end

    old = pwd;
    evCleanup = onCleanup(@()cd(old)); %#ok<NASGU>
    cd(resultsFolder);

    CalculateEvents_CaMKIIa(firstDir,FP_animalIDs, ...
        'dataRoot',rootFolder, ...
        'doStim',true, ...
        'doOpto',false, ...
        'doWhisk',true, ...
        'doMovement',true, ...
        'forceRerun',forceEv, ...
        'skipAnimalIfExists',~forceEv, ...
        'saveCompactData',makeCompactData, ...
        'saveFullData',wantFullEv, ...
        'startFresh',startFreshEv, ...
        'checkpointEvery',ckptEv, ...
        'backupExisting',backupOnRemake && startFreshEv);

    cd(old);
    compactComplete = eventSetComplete(compactEventFiles,eventVars,FP_animalIDs);
    fullComplete = false;
end

% Model-compatible mean exports require Raw trial matrices.
% Prefer full whenever event means will be saved for modeling.
if saveMeanResults_Events && runModel && ~qcHemispheres
    if ~fullComplete
        fullComplete = eventSetComplete(fullEventFiles,eventVars,FP_animalIDs);
    end
    assert(fullComplete, ['Full event cache is missing or incomplete for the ' ...
        'selected animals. Set makeFullData=true and rebuild the events block.']);
    eventDataVersion = 'full';
elseif compactComplete
    eventDataVersion = 'compact';
else
    if ~fullComplete
        fullComplete = eventSetComplete(fullEventFiles,eventVars,FP_animalIDs);
    end
    if fullComplete
        eventDataVersion = 'full';
    else
        error('Neither a complete compact nor full event cache set is available.');
    end
end
fprintf('Event population means source: %s cache\n',eventDataVersion);

if ~evKeepOld && ~strcmp(evStatus,'same')
    writeManifestEntry(manifestFile,'events',evSig);
end

% Original event plotting settings.
cfg = struct();
cfg.labels.data.CBVLH = 'CBV LH';
cfg.labels.data.CBVRH = 'CBV RH';
cfg.labels.data.NE    = 'CaMKIIa';
cfg.labels.data.ACh   = 'CaMKIIa LH';
cfg.labels.data.Pupil = 'Pupil (zD)';

% Left axis = CBV; Right axis = CaMKIIa

cfg.ylims.stim.left       = [-1 1];
cfg.ylims.stim.right      = [-1.5 6];

cfg.ylims.whisk.left      = [-1 1];
cfg.ylims.whisk.right     = [-1.5 6];

cfg.ylims.movement.left   = [-1 1];
cfg.ylims.movement.right  = [-1.5 6];

% Optostimulation
cfg.ylims.opto.left  = [-1 1];  % CBV
cfg.ylims.opto.right = [-1.5 6];   % CaMKIIa
cfg.ylims.optopupil = [-4 4];

cfg.groups.GFP_NE = FP_animalIDs;
cfg.groups.GFP_ACh = FP_animalIDs;
cfg.groups.CBV_NE = FP_animalIDs;
cfg.groups.CBV_ACh = FP_animalIDs;
cfg.groups.Pupil = FP_animalIDs;
cfg.groups.GFP_NE=rightAnimals; cfg.groups.GFP_ACh=leftAnimals;
cfg.groups.CBV_NE=rightAnimals; cfg.groups.CBV_ACh=leftAnimals;
cfg.combineValidHemispheres = combineValidHemispheres;
cfg.hemisphereSelection = hemisphereSelection;
if ~qcHemispheres && (makeFigures || saveMeanResults_Events)
    for eventType={'stim','whisk','movement'}
        OriginalEvents_CaMKIIa(resultsFolder,outputFolder,eventType{1},FP_animalIDs, ...
            'saveFigs',saveFigs,'savePopMeanCI',saveMeanResults_Events,'makeFigures',makeFigures,'cfg',cfg, ...
            'useSleepCats',true,'combineCBV',true,'cbvCombineMode','meanOfMeans', ...
            'gfpHemi','ne','legendMode','CAMKIIA','dataVersion',eventDataVersion);
    end
end
%% QC: save LH and RH event plots separately for every animal
if qcHemispheres && makeFigures
    for aa = 1:numel(FP_animalIDs)
        sid = FP_animalIDs{aa};
        for hh = 1:2
            cfgQC = cfg;
            cfgQC.combineValidHemispheres = false;
            cfgQC.hemisphereSelection = struct();
            cfgQC.groups.Pupil = {sid};
            if hh == 1
                side = 'LH';
                hemi = 'ach';
                cfgQC.groups.GFP_NE = {};
                cfgQC.groups.GFP_ACh = {sid};
                cfgQC.groups.CBV_NE = {};
                cfgQC.groups.CBV_ACh = {sid};
            else
                side = 'RH';
                hemi = 'ne';
                cfgQC.groups.GFP_NE = {sid};
                cfgQC.groups.GFP_ACh = {};
                cfgQC.groups.CBV_NE = {sid};
                cfgQC.groups.CBV_ACh = {};
            end
            fprintf('QC event plots: %s %s\n',sid,side);
            for eventType={'stim','whisk','movement'}
                OriginalEvents_CaMKIIa(resultsFolder,outputFolder,eventType{1},{sid}, ...
                    'saveFigs',saveFigs,'savePopMeanCI',false,'makeFigures',true,'cfg',cfgQC, ...
                    'useSleepCats',true,'combineCBV',false, ...
                    'gfpHemi',hemi,'legendMode','CAMKIIA','dataVersion',eventDataVersion);
            end
            close all
        end
    end
end
if qcHemispheres
    multiWaitbar('CloseAll');
    fprintf('\nQC MODE COMPLETE. Review LH/RH figures in: %s\n',fullfile(outputFolder,'Figures'));
    fprintf('Update hemisphereSelection, set qcHemispheres=false, and rerun.\n\n');
    return
end
if testPlotsOnly
    multiWaitbar('CloseAll');
    fprintf('\nEVENT/TRANSITION TEST COMPLETE.\n');
    fprintf('Set testPlotsOnly=false to continue to correlations and spectral analyses.\n\n');
    return
end
%% Block [5] Spearman: matched trials, separate delayed response windows
% Window durations can differ. File/onset identity, not row count, pairs trials.
windows.stim.GCaMP=[0.4 1.4]; windows.stim.CBV=[0.9 1.9];
windows.whisk.GCaMP=[0 3]; windows.whisk.CBV=[1 4];
windows.movement.GCaMP=[0 3]; windows.movement.CBV=[1 4];
if runSpearman
    SpearmanResults=AnalyzeSpearman_CaMKIIa(resultsFolder,FP_animalIDs,includeLeft,includeRight,windows);
    SafeSaveVar_CaMKIIa(fullfile(outputFolder,'SpearmanResults_CaMKIIa.mat'),'SpearmanResults',SpearmanResults,'-v7.3',false);
end

%% Block [6] Cross correlation
crossCorrCacheFolder = fullfile(resultsFolder,'CrossCorrelation_ChunkedSingleBaseline');

if redo('crossCorr')
    animalsToRun = FP_animalIDs;
else
    missingMask = false(size(FP_animalIDs));
    for aa = 1:numel(FP_animalIDs)
        sid = FP_animalIDs{aa};
        cacheFile = fullfile(crossCorrCacheFolder,[sid '_CrossCorrelation_ChunkedSingleBaseline.mat']);
        missingMask(aa) = ~matVariableExists(cacheFile,'AnimalCrossCorr');
    end
    animalsToRun = FP_animalIDs(missingMask);
    if ~isempty(animalsToRun)
        confirmMissingAnalysis('Cross correlation',animalsToRun,headless);
    end
end

nRun = numel(animalsToRun);
for aa = 1:nRun
    sid = animalsToRun{aa};
    dataLocation = fullfile(rootFolder,sid,'CombinedImaging');
    assert(isfolder(dataLocation),'Missing CombinedImaging folder for %s: %s',sid,dataLocation);

    cacheFile = fullfile(crossCorrCacheFolder,[sid '_CrossCorrelation_ChunkedSingleBaseline.mat']);
    if backupOnRemake && redo('crossCorr')
        backupCopy(cacheFile);   % the Calculate function overwrites its own cache
    end

    CalculateCrossCorrelation_CaMKIIa(dataLocation,sid,resultsFolder,struct(), ...
        'forceRecalc',true, ...
        'includeRest',true, ...
        'saveAnimalCache',true);

    multiWaitbar('Analyzing cross correlation','Value',aa/max(nRun,1));
end

CrossCorrResults = struct();
for aa = 1:numel(FP_animalIDs)
    sid = FP_animalIDs{aa};
    cacheFile = fullfile(crossCorrCacheFolder,[sid '_CrossCorrelation_ChunkedSingleBaseline.mat']);
    assert(matVariableExists(cacheFile,'AnimalCrossCorr'), ...
        'Missing cross-correlation cache for %s: %s',sid,cacheFile);

    S = load(cacheFile,'AnimalCrossCorr');
    CrossCorrResults.(sid) = S.AnimalCrossCorr;

    for st = string(fieldnames(CrossCorrResults.(sid).states))'
        pairs = CrossCorrResults.(sid).states.(st).pairs;
        for pk = string(fieldnames(pairs))'
            p = pairs.(pk);
            sig = [string(p.sig1Type) string(p.sig2Type)];
            if (~includeLeft(aa) && any(contains(sig,'ACh'))) || ...
               (~includeRight(aa) && any(contains(sig,'NE')))
                CrossCorrResults.(sid).states.(st).pairs = ...
                    rmfield(CrossCorrResults.(sid).states.(st).pairs,pk);
            end
        end
    end
end

SafeSaveVar_CaMKIIa(fullfile(outputFolder,'CrossCorrelation_CaMKIIa.mat'), ...
    'CrossCorrResults',CrossCorrResults,'-v7.3',false);

if makeFigures
    OriginalCrossCorrelation_CaMKIIa(outputFolder,FP_animalIDs,CrossCorrResults, ...
        'includeRest',true, ...
        'saveFigs',strcmpi(saveFigs,'y'), ...
        'useCaMKIIaLabels',true, ...
        'showError',true, ...
        'errorType','sem', ...
        'smoothPeakDetection',false, ...
        'smoothErrorForPlot',false, ...
        'combineValidHemispheres',combineValidHemispheres, ...
        'hemisphereSelection',hemisphereSelection);
    close all
end
clear animalsToRun missingMask S CrossCorrResults

%% Block [7] Coherence and PSD
spectralCacheFolder = fullfile(resultsFolder,'PSD_Coherence_ChunkedSingleBaseline');

if redo('spectral')
    animalsToRun = FP_animalIDs;
else
    missingMask = false(size(FP_animalIDs));
    for aa = 1:numel(FP_animalIDs)
        sid = FP_animalIDs{aa};
        cacheFile = fullfile(spectralCacheFolder,[sid '_PSDCoherence_MultiPair.mat']);
        missingMask(aa) = ~matVariableExists(cacheFile,'AnimalSpectral');
    end
    animalsToRun = FP_animalIDs(missingMask);
    if ~isempty(animalsToRun)
        confirmMissingAnalysis('PSD + coherence',animalsToRun,headless);
    end
end

nRun = numel(animalsToRun);
for aa = 1:nRun
    sid = animalsToRun{aa};
    dataLocation = fullfile(rootFolder,sid,'CombinedImaging');
    assert(isfolder(dataLocation),'Missing CombinedImaging folder for %s: %s',sid,dataLocation);

    cacheFile = fullfile(spectralCacheFolder,[sid '_PSDCoherence_MultiPair.mat']);
    if backupOnRemake && redo('spectral')
        backupCopy(cacheFile);
    end

    CalculateSpectral_CaMKIIa(dataLocation,sid,resultsFolder,struct(), ...
        'forceRecalc',true, ...
        'includeRest',true, ...
        'saveAnimalCache',true);

    multiWaitbar('Analyzing PSD + coherence','Value',aa/max(nRun,1));
end

SpectralResults = struct();
for aa = 1:numel(FP_animalIDs)
    sid = FP_animalIDs{aa};
    cacheFile = fullfile(spectralCacheFolder,[sid '_PSDCoherence_MultiPair.mat']);
    assert(matVariableExists(cacheFile,'AnimalSpectral'), ...
        'Missing PSD/coherence cache for %s: %s',sid,cacheFile);

    S = load(cacheFile,'AnimalSpectral');
    SpectralResults.(sid) = S.AnimalSpectral;

    for pk = string(fieldnames(SpectralResults.(sid).pairs))'
        p = SpectralResults.(sid).pairs.(pk);
        sig = [string(p.sig1Type) string(p.sig2Type)];
        if (~includeLeft(aa) && any(contains(sig,'ACh'))) || ...
           (~includeRight(aa) && any(contains(sig,'NE')))
            SpectralResults.(sid).pairs = rmfield(SpectralResults.(sid).pairs,pk);
        end
    end
end

SafeSaveVar_CaMKIIa(fullfile(outputFolder,'CoherencePSD_CaMKIIa.mat'), ...
    'SpectralResults',SpectralResults,'-v7.3',false);

if makeFigures
    OriginalSpectral_CaMKIIa(outputFolder,FP_animalIDs,SpectralResults,'includeRest',true, ...
        'saveFigs',strcmpi(saveFigs,'y'), ...
        'fpass',[5e-3 1], ...
        'fontName','Arial', ...
        'fontSize',14, ...
        'useCaMKIIaNames',true, ...
        'showError',true, ...
        'errorMode','sem', ...
        'combineValidHemispheres',combineValidHemispheres, ...
        'hemisphereSelection',hemisphereSelection);
    close all
end
clear animalsToRun missingMask S SpectralResults

%% Block [8] CBV modeling

if runModel
    fprintf('\n========================================\n');
    fprintf('Running CaMKIIa-CBV models\n');
    fprintf('Hemisphere selection: LH / RH / BOTH\n');
    fprintf('========================================\n');

    
    % Fit only selected-hemisphere combined model (no LH/RH standalone fits).
    ModelOutputs = CBV_Model_CaMKIIa_Pupil( ...
        outputFolder, ...
        makeFigures, ...
        hemisphereSelection, ...
        FP_animalIDs, ...
        'combined');


    % Save model output summary
    save(fullfile(outputFolder,'ModelOutputs_CaMKIIa.mat'), ...
        'ModelOutputs','-v7.3');

    fprintf('Model results saved to: %s\n', ...
        fullfile(outputFolder,'models'));
end

%% Save analysis settings

save(fullfile(outputFolder,'RunSettings_CaMKIIa.mat'), ...
    'FP_animalIDs', ...
    'includeLeft','includeRight', ...
    'hemisphereSelection', ...
    'rootFolder','resultsFolder', ...
    'saveMeanResults_Events', ...
    'saveMeanResults_Transitions', ...
    'qcHemispheres','testPlotsOnly', ...
    'makeCompactData','makeFullData', ...
    'remakeCompactData','remakeFullData','remake', ...
    'analysisVersion','headless','backupOnRemake', ...
    'checkpointEvery','runFromStart', ...
    'runModel', ...
    '-v7.3');

multiWaitbar('CloseAll');
fprintf('CaMKIIa analysis complete: %s\n',outputFolder);

end

%% ======================= Local helper functions =======================

function confirmMissingAnalysis(analysisName,animalsToRun,headless)
% Warn the user and ask once per analysis before calculating missing work.
% headless = true: no dialog, just report and continue.
missingList = strjoin(animalsToRun,', ');
warning('%s results are missing/required for: %s',analysisName,missingList);
if nargin>=3 && headless
    fprintf('[headless] Proceeding with %s for: %s\n',analysisName,missingList);
    return
end
message = sprintf([ ...
    'Saved %s results do not exist (or a rebuild was requested) for:\n\n%s\n\n' ...
    'Would you like to calculate the analysis now?'], ...
    analysisName,missingList);
answer = questdlg(message,['Missing ' analysisName ' Results'],'Yes','No','Yes');
if ~strcmpi(answer,'Yes')
    error('CaMKIIa:MissingAnalysisDeclined', ...
        '%s analysis stopped because required results are missing.',analysisName);
end
end

function confirmRemakeStart(wipe,nAnimals,backupOnRemake)
% Start-up warning when a remake flag will rewrite cache files from scratch.
files = struct();
files.transitions = {'transitions_compact.mat','transitions_full.mat'};
files.features    = {'features_compact.mat','features_full.mat'};
files.events      = {'Stim/Whisk/Movement_results_sleep_SingleBaseline_compact.mat', ...
                     'Stim/Whisk/Movement_results_sleep_SingleBaseline_full.mat'};
lines = {};
for bn = fieldnames(wipe)'
    b = bn{1};
    if wipe.(b).compact, lines{end+1} = files.(b){1}; end %#ok<AGROW>
    if wipe.(b).full,    lines{end+1} = files.(b){2}; end %#ok<AGROW>
end
if isempty(lines), return; end
if backupOnRemake
    bk = 'The previous files will be kept as *_backup_<timestamp>.mat.';
else
    bk = 'The previous files will NOT be backed up (backupOnRemake = false).';
end
msg = sprintf(['REMAKE REQUESTED.\n\nThese caches will be REWRITTEN FROM SCRATCH using ONLY the %d ' ...
    'animals in FP_animalIDs:\n  - %s\n\nAnimals stored in these files but not listed in FP_animalIDs ' ...
    'will be DROPPED.\n%s\nThe existing files are not replaced until the new ones are complete.\n\n' ...
    'To redo only some animals and keep the rest, use the runFromStart flag of that block instead.'], ...
    nAnimals,strjoin(lines,'\n  - '),bk);
warning('MainScript:RemakeRewritesFiles','%s',msg);
% Shown even when headless = true: a remake rewrites files and must be confirmed.
answer = questdlg(msg,'Remake will rewrite cache files','Continue','Cancel','Cancel');
if ~strcmp(answer,'Continue')
    error('MainScript:RemakeCancelled','Cancelled: remake would rewrite the cache files.');
end
end

function rebuild = decideSignatureChange(name,headless)
% The saved cache was made with a different analysis version / settings.
warning('%s: analysis version/settings differ from the saved cache.',name);
if headless
    rebuild = true;
    return
end
answer = questdlg(sprintf(['The saved %s cache was made with different ' ...
    'settings or analysis version.\n\nRebuild it now? This REWRITES the whole ' ...
    'cache file from scratch using only the animals in FP_animalIDs (other animals ' ...
    'stored in the file are dropped). The old file stays untouched until the new ' ...
    'one is complete.'],name), ...
    'Cache settings changed','Rebuild','Keep old','Rebuild');
rebuild = strcmp(answer,'Rebuild');
end

function M = readManifest(file)
M = struct();
if isfile(file)
    try
        S = load(file,'Manifest');
        if isfield(S,'Manifest'), M = S.Manifest; end
    catch
        warning('Could not read cache manifest %s; ignoring it.',file);
    end
end
end

function status = signatureStatus(M,key,sig)
% 'new'     : nothing recorded yet (existing caches are accepted as current)
% 'same'    : matches the recorded signature
% 'changed' : differs from the recorded signature
if ~isfield(M,key)
    status = 'new';
elseif isequaln(M.(key),sig)
    status = 'same';
else
    status = 'changed';
end
end

function writeManifestEntry(file,key,sig)
M = readManifest(file);
M.(key) = sig;
SafeSaveVar_CaMKIIa(file,'Manifest',M,'-v7',false);
end

function backupCopy(fileName)
% Copy (not move) an existing file to *_backup_<timestamp>.mat.
if ~isfile(fileName), return; end
[p,n,e] = fileparts(fileName);
copyfile(fileName,fullfile(p,sprintf('%s_backup_%s%s',n,datestr(now,'yyyymmdd_HHMMSS'),e)));
end

function tf = matVariableExists(fileName,variableName)
% True only when the MAT file exists and contains the expected variable.
tf = false;
if ~isfile(fileName), return; end
info = whos('-file',fileName);
tf = any(strcmp({info.name},variableName));
end

function tf = eventSetComplete(files,vars,animalIDs)
tf = true;
for ii = 1:numel(files)
    if ~eventCacheHasAnimals_CaMKIIa(files{ii},vars{ii},animalIDs)
        tf = false;
        return
    end
end
end

function tf = eventCacheHasAnimals_CaMKIIa(fileName,varName,animalIDs)
tf = false;
if ~isfile(fileName), return; end
try
    S = load(fileName,varName);
catch
    return
end
if ~isfield(S,varName) || ~isstruct(S.(varName)), return; end
R = S.(varName);
tf = all(cellfun(@(sid)isfield(R,sid),animalIDs));
end

function R = loadBlockResults(fileName)
S = load(fileName,'BlockResults');
assert(isfield(S,'BlockResults'),'File %s has no BlockResults variable.',fileName);
R = S.BlockResults;
end

function v = getResultField(R,sid,fld)
v = R.(sid).(fld);
end

function C = compactTransitionsOne(sid,full)
tmp = struct();
tmp.(sid) = full;
tmp = CompactTransitions_CaMKIIa(tmp);
C = tmp.(sid);
end

function C = compactFeaturesOne(~,full)
C = CompactFeatures_CaMKIIa(full);
end

function BlockResults = simpleAnimalBlock(blockName,waitLabel,blockFile,animalIDs, ...
    rootFolder,runY,headless,calcFcn,fieldName)
% Single-file per-block cache (sleep probability, behavior). The file is saved
% atomically after EVERY animal, so a crash never loses finished animals.
BlockResults = struct();
if isfile(blockFile)
    BlockResults = loadBlockResults(blockFile);
end

if runY
    toRun = animalIDs;
else
    toRun = animalIDs(~cellfun(@(s)isfield(BlockResults,s),animalIDs));
    if ~isempty(toRun)
        confirmMissingAnalysis(blockName,toRun,headless);
    end
end

for aa = 1:numel(toRun)
    sid = toRun{aa};
    dataLocation = fullfile(rootFolder,sid,'CombinedImaging');
    assert(isfolder(dataLocation),'Missing CombinedImaging folder for %s: %s',sid,dataLocation);

    R = calcFcn(sid);
    BlockResults.(sid) = R.(sid).(fieldName);
    SafeSaveVar_CaMKIIa(blockFile,'BlockResults',BlockResults,'-v7.3',false);
    multiWaitbar(waitLabel,'Value',aa/max(numel(toRun),1));
end

for aa = 1:numel(animalIDs)
    assert(isfield(BlockResults,animalIDs{aa}), ...
        'Missing saved %s for %s',blockName,animalIDs{aa});
end
end

function Results = cachedAnimalBlock(blockName,waitLabel,animalIDs,rootFolder, ...
    fullFile,compactFile,calcFcn,compactFcn,o)
% Shared compact/full cache logic for transitions and event features.
%   o.makeFull/makeCompact : versions that must exist
%   o.redo                 : recalculate every animal in animalIDs and REPLACE only those
%                            animals in the existing file; all other animals are kept
%   o.wipeFull/wipeCompact : rewrite that file from scratch with only animalIDs
%                            (other animals dropped). The existing file is not touched
%                            until the new one is complete (no intermediate saves);
%                            optionally backed up (o.backupOnRemake).
% Otherwise only missing animals are calculated and added.
%   * The (large) full file is only read when it is needed.
%   * A missing compact animal is derived from the full cache when available.
%   * Outside a wipe, changes are saved atomically every o.checkpointEvery animals.
Full = struct(); Compact = struct();
wiping = o.wipeFull || o.wipeCompact;

if isfile(compactFile) && ~o.wipeCompact
    Compact = loadBlockResults(compactFile);
end
missingCompact = ~cellfun(@(s)isfield(Compact,s),animalIDs);
needCompactAny = o.makeCompact && (o.wipeCompact || o.redo || any(missingCompact));
if isfile(fullFile) && ~o.wipeFull && (o.makeFull || (needCompactAny && ~o.redo))
    Full = loadBlockResults(fullFile);
end

needCalc = false(size(animalIDs));
fullDirty = false; compactDirty = false;
for aa = 1:numel(animalIDs)
    sid = animalIDs{aa};
    nF = o.makeFull    && (o.wipeFull    || o.redo || ~isfield(Full,sid));
    nC = o.makeCompact && (o.wipeCompact || o.redo || ~isfield(Compact,sid));

    % Compact can be rebuilt from an existing full result without recalculation
    % (not when the animals are being deliberately recalculated).
    if nC && ~o.redo && isfield(Full,sid)
        Compact.(sid) = compactFcn(sid,Full.(sid));
        compactDirty = true;
        nC = false;
    end
    needCalc(aa) = nF || nC;
end

toRun = animalIDs(needCalc);
if ~isempty(toRun) && ~(o.redo || wiping)
    confirmMissingAnalysis(blockName,toRun,o.headless);
end

backupFull = o.wipeFull; backupCompact = o.wipeCompact;

for aa = 1:numel(toRun)
    sid = toRun{aa};
    dataLocation = fullfile(rootFolder,sid,'CombinedImaging');
    assert(isfolder(dataLocation),'Missing CombinedImaging folder for %s: %s',sid,dataLocation);

    fprintf('\nCalculating %s: %s (%d/%d)\n',blockName,sid,aa,numel(toRun));
    oneFull = calcFcn(sid);

    if o.makeFull
        Full.(sid) = oneFull;
        fullDirty = true;
    end
    if o.makeCompact
        Compact.(sid) = compactFcn(sid,oneFull);
        compactDirty = true;
    end
    clear oneFull

    if ~wiping && mod(aa,max(o.checkpointEvery,1))==0 && aa<numel(toRun)
        [backupFull,backupCompact] = writeCaches(o,fullFile,compactFile,Full,Compact, ...
            fullDirty,compactDirty,backupFull,backupCompact);
        fullDirty = false; compactDirty = false;
    end
    multiWaitbar(waitLabel,'Value',aa/max(numel(toRun),1));
end

writeCaches(o,fullFile,compactFile,Full,Compact,fullDirty,compactDirty,backupFull,backupCompact);

% Prefer compact for normal plotting/statistics; fall back to full.
if o.makeCompact || isfile(compactFile)
    if isempty(fieldnames(Compact)) && isfile(compactFile)
        Compact = loadBlockResults(compactFile);
    end
    Results = Compact;
elseif o.makeFull || isfile(fullFile)
    if isempty(fieldnames(Full)) && isfile(fullFile)
        Full = loadBlockResults(fullFile);
    end
    Results = Full;
else
    error('No %s cache exists. Enable makeCompactData or makeFullData.',blockName);
end

for aa = 1:numel(animalIDs)
    assert(isfield(Results,animalIDs{aa}),'Missing saved %s for %s',blockName,animalIDs{aa});
end
end

function [backupFull,backupCompact] = writeCaches(o,fullFile,compactFile,Full,Compact, ...
    fullDirty,compactDirty,backupFull,backupCompact)
% Backups are made only on the first write of a deliberate rebuild.
if o.makeFull && (fullDirty || ~isfile(fullFile))
    SafeSaveVar_CaMKIIa(fullFile,'BlockResults',Full,'-v7.3',backupFull && o.backupOnRemake);
    backupFull = false;
end
if o.makeCompact && (compactDirty || ~isfile(compactFile))
    SafeSaveVar_CaMKIIa(compactFile,'BlockResults',Compact,'-v7',backupCompact && o.backupOnRemake);
    backupCompact = false;
end
end
