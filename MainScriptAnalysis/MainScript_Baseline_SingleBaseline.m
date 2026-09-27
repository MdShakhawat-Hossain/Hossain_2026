function [] = MainScript_Baseline_SingleBaseline()
%%
clear
clc; close all;

%% Animal IDs
FP_animalIDs = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};
% FP_animalIDs = {'NEACh061','NEACh065','NEACh066','NEACh067','NEACh077','NEACh079'};
%{'NEACh009','NEACh011','NEAChGi001','NEAChChR2002','NEACh007'}; 
% FP_animalIDs = {'NEACh015','NEACh088','NEACh089','NEACh090'};
% FP_animalIDs = {'NEAChGi002'};%{'NEACh080','NEACh081'}; % {'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'};
% FP_animalIDs ={'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'};
%% make sure the code repository and data are present in the current directory
firstHrs = "false";
currentFolder = pwd;
addpath(genpath(currentFolder));
fileparts = strsplit(currentFolder,filesep);
if ismac
    rootFolder = fullfile(filesep,fileparts{1:end});
    delim = '/';
else
    rootFolder = fullfile(fileparts{1:end});
    delim = '\';
end

% add root folder to Matlab's working directory
% addpath(genpath(rootFolder))

%% run the data analysis. The progress bars will show the analysis progress
rerunAnalysis = ['y' ...
    ''];
saveFigs = 'y';
if exist('AnalysisResults.mat','file') ~= 2 || strcmp(rerunAnalysis,'y') == true
    [AnalysisResults] = AnalyzeData_SingleBaseline(rootFolder,FP_animalIDs);
    multiWaitbar('CloseAll');
else
    disp('Loading analysis results and generating figures...'); disp(' ')
    load('AnalysisResults.mat')
end

%% main figure panels

%{

% plot the stats
% 'mean' or 'p2p','mean','median','std'
groups = struct();
groups.GFP_NE   = FP_animalIDs;%{'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.GFP_ACh  = FP_animalIDs;%{'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.CBV_NE   = FP_animalIDs;%{'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.CBV_ACh  = FP_animalIDs;%{'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.Pupil    = FP_animalIDs;% {'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.OptoStim = FP_animalIDs;%{'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.CBV_Comb = groups.CBV_NE;

% Fig_EventFeatures_Bars(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'mean',true, ...
%     'baselineMode','BoutBL','plotGFPMode','both','plotCBVMode','combined','groups',groups,'useOptoStim',false);

Fig_EventFeatures_Bars_Stim_Normalized(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'mean',true, ...
    'baselineMode','BoutBL', ...
    'plotGFPMode','both', ...
    'plotCBVMode','combined', ...
    'groups',groups, ...
    'useOptoStim',false, ...
    'makeStimNormalizedCopy',true, ...
    'normalizationEvent','Stim', ...
    'stimNormUseAbs',true, ...
    'normMinDenom',1e-6);
%}

%% plot the sleep transitions
%{
cfg = struct();
cfg.useMedianFilterCBV   = true;
cfg.useMedianFilterGFP   = true;
cfg.useMedianFilterPupil = true;
cfg.medFiltWin           = 15;

% Which figures to generate
cfg.plotMain       = true;
cfg.plotCBVvsPupil = true;
cfg.plotGFPvsPupil = true;

% Modes
cfg.cbvMode = 'combined';     % 'combined' | 'both' | 'ne' | 'ach'
cfg.gfpMode = 'both';     % 'ne' | 'ach' | 'both'

% Legacy toggles
cfg.plotOnlyCBV = false;
cfg.plotOnlyGFP = false;

% Labels
cfg.labels.CBVRH       = 'CBV RH';
cfg.labels.CBVLH       = 'CBV LH';
cfg.labels.CBVCombined = 'CBV';
cfg.labels.NE          = 'NE';
cfg.labels.ACh         = 'ACh';
cfg.labels.Pupil       = 'Pupil';


% Legacy ACh toggle
cfg.plotACh = true;

% ===================== Per-transition yyaxis limits =====================
cfg.ylims = struct();

% cfg.ylims.AWAKEtoNREM.left  = [-0.2 0.4];
% cfg.ylims.AWAKEtoNREM.right = [-3 2];
% 
% cfg.ylims.NREMtoAWAKE.left  = [-0.2 0.4];
% cfg.ylims.NREMtoAWAKE.right = [-3 2];
% 
% cfg.ylims.NREMtoREM.left    = [0 1.4];
% cfg.ylims.NREMtoREM.right   = [-8 2];
% 
% cfg.ylims.REMtoAWAKE.left   = [0 1.4];
% cfg.ylims.REMtoAWAKE.right  = [-8 2];


cfg.ylims.AWAKEtoNREM.left  = [-0.25 0.5];
cfg.ylims.AWAKEtoNREM.right = [-3 3];

cfg.ylims.NREMtoAWAKE.left  = [-0.25 0.5];
cfg.ylims.NREMtoAWAKE.right = [-3 3];

cfg.ylims.NREMtoREM.left    = [-0.25 .7];
cfg.ylims.NREMtoREM.right   = [-3 5];

cfg.ylims.REMtoAWAKE.left   = [-0.25 .7];
cfg.ylims.REMtoAWAKE.right  = [-3 5];

% ===================== OPTIONAL: CBV vs Pupil limits =====================
cfg.ylims_CBV_Pupil = struct();

cfg.ylims_CBV_Pupil.AWAKEtoNREM.left  = [-0.2 0.4];
cfg.ylims_CBV_Pupil.AWAKEtoNREM.right = [-1.5 1.5];

cfg.ylims_CBV_Pupil.NREMtoAWAKE.left  = [-0.2 0.4];
cfg.ylims_CBV_Pupil.NREMtoAWAKE.right = [-1.5 1.5];

cfg.ylims_CBV_Pupil.NREMtoREM.left    = [0 1.4];
cfg.ylims_CBV_Pupil.NREMtoREM.right   = [-1.5 3];

cfg.ylims_CBV_Pupil.REMtoAWAKE.left   = [0 1.4];
cfg.ylims_CBV_Pupil.REMtoAWAKE.right  = [-1.5 3];

% ===================== OPTIONAL: GFP vs Pupil limits =====================
cfg.ylims_GFP_Pupil = struct();

cfg.ylims_GFP_Pupil.AWAKEtoNREM.left  = [-3 2];
cfg.ylims_GFP_Pupil.AWAKEtoNREM.right = [-1.5 2.5];

cfg.ylims_GFP_Pupil.NREMtoAWAKE.left  = [-3 2];
cfg.ylims_GFP_Pupil.NREMtoAWAKE.right = [-1.5 2.5];

cfg.ylims_GFP_Pupil.NREMtoREM.left    = [-8 2];
cfg.ylims_GFP_Pupil.NREMtoREM.right   = [-1.5 3];

cfg.ylims_GFP_Pupil.REMtoAWAKE.left   = [-8 2];
cfg.ylims_GFP_Pupil.REMtoAWAKE.right  = [-1.5 3];

% ================= Legend locations per transition =================
cfg.legend = struct();
cfg.legend.location = struct();
cfg.legend.location.AWAKEtoNREM = 'northwest';
cfg.legend.location.NREMtoAWAKE = 'northeast';
cfg.legend.location.NREMtoREM   = 'northwest';
cfg.legend.location.REMtoAWAKE  = 'northeast';

% animal groups
cfg.groups.NE_GFP   = FP_animalIDs;%{'NEACh080','NEACh081'};
cfg.groups.ACh_GFP  = FP_animalIDs;%{'NEACh080','NEACh081'};
cfg.groups.NE_CBV   = FP_animalIDs;%{'NEACh080','NEACh081'};
cfg.groups.ACh_CBV  = FP_animalIDs;%{'NEACh080','NEACh081'};
cfg.groups.Pupil    = FP_animalIDs;%{'NEACh080','NEACh081'};
cfg.groups.CBV_Comb = cfg.groups.NE_CBV;

% keep your transition plotting call the same
cfg.savePopMeanCI = false;
% Fig4_FP_Transition_GRAB(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'NEACh','cfg',cfg);
% Fig4_FP_Transition_GRAB_withStats(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'CaMKIIa','cfg',cfg);
Fig4_FP_Transition_GRAB_withStats(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'NEACh','cfg',cfg);

%}
%% fin.
disp('MainScript Analysis - Complete'); disp(' ')
end

function [AnalysisResults] = AnalyzeData_SingleBaseline(rootFolder,FP_animalIDs)

saveFigs = 'y';
if exist('AnalysisResults.mat','file') == 2
    tic;
    load('AnalysisResults.mat')
    toc;
else
    AnalysisResults = [];
end
% 
% % these data are not from first hours
firstHrs = "false";

%% Block [0] Build / reuse manual single baseline per day for each animal


overrideSingleBaseline = false;

for aa = 1:length(FP_animalIDs)
    animalID = FP_animalIDs{aa};
    dataLocation = fullfile(rootFolder, animalID, 'CombinedImaging');

    if ~exist(dataLocation,'dir')
        warning('Missing directory: %s', dataLocation);
        continue
    end

    prevDir = pwd;
    cd(dataLocation);

    procFiles = dir('*_ProcData.mat');
    if isempty(procFiles)
        warning('No *_ProcData.mat files found in %s', dataLocation);
        cd(prevDir);
        continue
    end

    procDataFileIDs = char({procFiles.name}');
    SelectManualBaselineWindow_SingleBaseline([], procDataFileIDs, overrideSingleBaseline);

    cd(prevDir);
    multiWaitbar('Selecting single baselines','Value',aa/length(FP_animalIDs));
end
%}
%% Block [1] Analyze the arousal-state probability of trial duration and resting events
runFromStart = 'n';
for aa = 1:length(FP_animalIDs)
    if isfield(AnalysisResults,(FP_animalIDs{1,aa})) == false || ...
       isfield(AnalysisResults.(FP_animalIDs{1,aa}),'SleepProbability') == false || ...
       strcmp(runFromStart,'y') == true
        [AnalysisResults] = AnalyzeAwakeProbability_GRBANE(FP_animalIDs{1,aa},saveFigs,rootFolder,AnalysisResults,firstHrs);
    end
    multiWaitbar('Analyzing sleep probability','Value',aa/length(FP_animalIDs));
end

%% Block [2] Analyze the arousal-state distribution of different behavioral measurements
runFromStart = 'n';
for bb = 1:length(FP_animalIDs)
    if isfield(AnalysisResults,(FP_animalIDs{1,bb})) == false || ...
       isfield(AnalysisResults.(FP_animalIDs{1,bb}),'BehaviorDistributions') == false || ...
       strcmp(runFromStart,'y') == true
        [AnalysisResults] = AnalyzeBehavioralDistributions_GRABNE(FP_animalIDs{1,bb},rootFolder,AnalysisResults,firstHrs);
    end
    multiWaitbar('Analyzing behavioral distributions','Value',bb/length(FP_animalIDs));
end

%% Block [3] Analyze the transitions between different arousal-states using single baseline
runFromStart = 'n';
for dd = 1:length(FP_animalIDs)
    if isfield(AnalysisResults,(FP_animalIDs{1,dd})) == false || ...
       isfield(AnalysisResults.(FP_animalIDs{1,dd}),'Transitions') == false || ...
       strcmp(runFromStart,'y') == true
        [AnalysisResults] = AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline( ...
            FP_animalIDs{1,dd},saveFigs,rootFolder,AnalysisResults,firstHrs);
    end
    multiWaitbar('Analyzing behavioral transitions triggered changes','Value',dd/length(FP_animalIDs));
end

%% Block [4] extract features during arousal and events using single baseline
%{
cfg = struct();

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

runFromStart = false;

for ff = 1:numel(FP_animalIDs)
    sid = FP_animalIDs{ff};
    needRun = runFromStart ...
           || ~isfield(AnalysisResults, sid) ...
           || ~isfield(AnalysisResults.(sid), 'EventFeatures');

    if needRun
        AnalysisResults = AnalyzeEventFeatures_GRABNE_SingleBaseline(sid, rootFolder, AnalysisResults, cfg);
    end
    multiWaitbar('Analyzing arousal state transition triggered mean','Value', ff/numel(FP_animalIDs));
end
%}
%% Block [5] Trial-by-trial Pearson correlation between GFP and CBV
% runTypes', {'stim','optoStim','whisk','movement','sleepTransitions'}

% PearsonCorrelationResults = AnalyzePearsonCorrelationByTrials_SingleBaseline( ...
%     rootFolder, FP_animalIDs, ...
%     'runTypes', {'stim','sleepTransitions'}, ...
%     'hemiMode', 'ne', ...
%     'stimMode', 'contra', ...
%     'optoMode', 'awake', ...
%     'whiskBins', {'all'}, ...
%     'movementBins', {'all'}, ...
%     'stimWindow', [0 3], ...
%     'optoWindow', [2 7], ...
%     'whiskWindow', [0 5], ...
%     'movementWindow', [0 5], ...
%     'sleepPreWindow', [-15 -5], ...
%     'sleepPostWindow', [5 15], ...
%     'filterMode', 'median', ...
%     'filterWinSec', 1, ...
%     'resultsFile', 'PearsonCorrelationResults.mat', ...
%     'saveFigs', true);

% SpearmanCorrelationResults_Stim = AnalyzeSpearmanCorrelation_Stim( ...
%     rootFolder, FP_animalIDs, ...
%     'featureModes', {'mean','peak','auc'}, ...
%     'stimCategory','All', ...
%     'stimModes','contra', ...
%     'corrType','spearman', ...
%     'barHemis', {'ne'}, ...
%     'saveFigs',true);

% W = struct();
% 
% % short whisk: 0.5 to 2 s
% W.Whisk_0p5_to_2.win_NE      = [2 3];
% W.Whisk_0p5_to_2.win_CBV_NE  = [4 5];
% W.Whisk_0p5_to_2.win_ACh     = [0.5 2.5];
% W.Whisk_0p5_to_2.win_CBV_ACh = [0.5 2.5];
% 
% % medium whisk: 2 to 5 s
% W.Whisk_2_to_5.win_NE      = [2 5];
% W.Whisk_2_to_5.win_CBV_NE  = [4 7];
% W.Whisk_2_to_5.win_ACh     = [1 5];
% W.Whisk_2_to_5.win_CBV_ACh = [0.5 2.5];
% 
% % long whisk: >5 s
% W.Whisk_5_to_Inf.win_NE      = [2 8];
% W.Whisk_5_to_Inf.win_CBV_NE  = [4 10];
% W.Whisk_5_to_Inf.win_ACh     = [1 5];
% W.Whisk_5_to_Inf.win_CBV_ACh = [0.5 3];
% 
% SpearmanCorrelationResults_Whisk = AnalyzeSpearmanCorrelation_Whisk( ...
%     rootFolder, FP_animalIDs, ...
%     'whiskBins', {'Whisk_0p5_to_2','Whisk_2_to_5','Whisk_5_to_Inf'}, ...
%     'whiskWindows', W, ...
%     'barHemis', {'ne'});
%% Block [6] Analyze the cross-correlation between neuromodulators and hemodynamics

runFromStart = 'n';
resultsFile = fullfile(rootFolder,'CrossCorrelation_ChunkedSingleBaseline', ...
    'CrossCorrResults_ChunkedSingleBaseline.mat');

if strcmpi(runFromStart,'y')
    CrossCorrResults = struct();

    for nn = 1:length(FP_animalIDs)
        animalID = FP_animalIDs{1,nn};

        if ~isfield(CrossCorrResults,animalID) || strcmpi(runFromStart,'y')
            CrossCorrResults = AnalyzeCrossCorrelation_ChunkedSingleBaseline_fast(animalID, rootFolder, CrossCorrResults, ...
                                                                                'forceRecalc', true, ...
                                                                                'includeRest', true, ...
                                                                                'saveAnimalCache', true);
        end

        multiWaitbar('Analyzing cross correlation','Value',nn/length(FP_animalIDs));
    end

    save(resultsFile, 'CrossCorrResults', '-v7.3');
else
    tmp = load(resultsFile, 'CrossCorrResults');
    CrossCorrResults = tmp.CrossCorrResults;
end
 
% make the plot
PlotCrossCorrelationPopulation_ChunkedSingleBaseline(rootFolder, FP_animalIDs, CrossCorrResults, ...
                                                    'includeRest', true, ...
                                                    'saveFigs', true, ...
                                                    'useCaMKIIaLabels', false, ...
                                                    'splitStates', true, ...
                                                    'splitStatsBars', false, ...
                                                    'showError', true, ...
                                                    'errorType', 'sem', ...
                                                    'smoothErrorWindowSec', 2.0, ...
                                                    'smoothPeakDetection', true, ...
                                                    'smoothPeakWindowSec', 1.0, ...
                                                    'maxLagSearchSec', 5, ...
                                                    'peakSearchMode', 'pairspecific', ...
                                                    'cbvPeakWindowSec', [-5 5], ...
                                                    'pupilPeakWindowSec', [-5 5], ...
                                                    'statsCBVPairs', {'NE_vs_CBV','ACh_vs_CBV','Pupil_vs_CBV'}, ...
                                                    'statsPupilPairs',  {'NE_vs_Pupil'}, ...
                                                    'plotStatsCBV', true, ...
                                                    'plotStatsPupil', true, ...
                                                    'traceYLimMode', 'perPair', ...
                                                    'statsBarYLimMode', 'global', ...
                                                    'showStatsStars', true, ...
                                                    'statsStarFontSize', 20, ...
                                                    'statsStarUseFDR', true, ...
                                                    'statsStarAlpha', 0.05);

% PlotCrossCorrelationPopulation_ChunkedSingleBaseline(rootFolder, FP_animalIDs, CrossCorrResults, ...
%                                                     'includeRest', true, ...
%                                                     'saveFigs', true, ...
%                                                     'useCaMKIIaLabels', false, ...
%                                                     'splitStates', true, ...
%                                                     'showError', true, ...
%                                                     'errorType', 'sem', ...
%                                                     'smoothPeakDetection', true, ...
%                                                     'smoothPeakWindowSec', 1.0, ...
%                                                     'maxLagSearchSec', 5, ...
%                                                     'peakSearchMode', 'pairSpecific', ...
%                                                     'cbvPeakWindowSec', [-5 5], ...
%                                                     'pupilPeakWindowSec', [-5 5], ...
%                                                     'statsCBVPairs', {'NE_vs_CBV','ACh_vs_CBV','Pupil_vs_CBV'}, ...
%                                                     'statsPupilPairs', {'NE_vs_Pupil','ACh_vs_Pupil'}, ...
%                                                     'plotStatsCBV', true, ...
%                                                     'plotStatsPupil', true);


% [PeakTable, StatsTables, StatFigs, PairGroups] = CrossCorrPeakStatsOnly_CustomPeakRules( ...
%     rootFolder, FP_animalIDs, CrossCorrResults, ...
%     'signalMode', 'both', ...
%     'peakSearchWindowSec', [-5 5], ...
%     'testType', 'ttest', ...
%     'doFDR', true, ...
%     'saveFigs', true, ...
%     'saveTables', true); % signalMode = NE, signalMode = ACh signalMode = both

close all

%}
%% Block [7] Analyze the spectral coherence between neuromodulators and hemodynamics

%{
runFromStart = 'y';
doForceRecalc = strcmpi(runFromStart,'y');

resultsFile = fullfile(rootFolder,'PSD_Coherence_ChunkedSingleBaseline', ...
    'SpectralResults_MultiPair.mat');

pairTypes = {'NE_CBV_NE_GFP','ACh_CBV_ACh_GFP','NE_CBV_Pupil','NE_GFP_Pupil','ACh_GFP_Pupil'};
% pairTypes = {'NE_CBV_NE_GFP','NE_CBV_Pupil','NE_GFP_Pupil'};
if doForceRecalc
    SpectralResults = struct();

    for nn = 1:numel(FP_animalIDs)
        animalID = FP_animalIDs{nn};

        if ~isfield(SpectralResults,animalID) || doForceRecalc
            SpectralResults = AnalyzePSDCoherence_ChunkedSingleBaseline_MultiPair(animalID, rootFolder, SpectralResults, ...
                                                                                    'pairTypes', pairTypes, ...
                                                                                    'forceRecalc', true, ...
                                                                                    'includeRest', true, ...
                                                                                    'saveAnimalCache', true, ...
                                                                                    'minSleepMinForAsleep', 8);
        end

        multiWaitbar('Analyzing PSD + coherence','Value',nn/numel(FP_animalIDs));
    end

    save(resultsFile, 'SpectralResults', '-v7.3');
else
    if exist(resultsFile,'file') ~= 2
        error('Saved spectral results file not found: %s', resultsFile);
    end

    tmp = load(resultsFile, 'SpectralResults');
    SpectralResults = tmp.SpectralResults;
end

% make the plot
% PlotPSDCoherence_ChunkedSingleBaseline_MultiPair( rootFolder, FP_animalIDs, SpectralResults, ...
%                                                     'includeRest', true, ...
%                                                     'saveFigs', true, ...
%                                                     'fpass', [5e-3 1], ...
%                                                     'fontName', 'Arial', ...
%                                                     'fontSize', 14, ...
%                                                     'useCaMKIIaNames', false, ...
%                                                     'showError', true, ...
%                                                     'errorMode', 'sem');
close all
%{
% [StatsResults, figBarCBV, figBarPupil] = ...
%     StatsCoherence_ChunkedSingleBaseline_MultiPair( ...
%     rootFolder, FP_animalIDs, SpectralResults, ...
%     'band', [0 0.5], ...
%     'includeRest', false, ...
%     'saveFigs', true, ...
%     'fontName', 'Arial', ...
%     'fontSize', 14);

% [FreqSummaryTable, StatsTable, figPSD, figCoh] = AnalyzePSDCoherence_TargetFrequencies( ...
%     rootFolder, FP_animalIDs, SpectralResults, ...
%     'includeRest', true, ...
%     'saveFigs', true);
% [FreqSummaryTable, StatsTable, figPSD, figCoh] = AnalyzePSDCoherence_TargetFrequencies( ...
%     rootFolder, FP_animalIDs, SpectralResults, ...
%     'includeRest', true, ...
%     'cohPairsToPlot', {'NE_CBV_vs_NE_GFP','ACh_CBV_vs_ACh_GFP'}, ...
%     'saveFigs', true);
% [FreqSummaryTable, StateStatsTable, FreqBandStatsTable, figPSD, figCoh, figFreqPSD, figFreqCoh] = ...
%     AnalyzePSDCoherence_TargetFrequencies(rootFolder, FP_animalIDs, SpectralResults, ...
%     'includeRest', true, ...
%     'saveFigs', true);

% [FreqSummaryTable, StateStatsTable, FreqBandStatsTable, figPSD, figCoh, figFreqPSD, figFreqCoh] = ...
%     AnalyzePSDCoherence_TargetFrequencies(rootFolder, FP_animalIDs, SpectralResults, ...
%     'includeRest', true, ...
%     'cohPairsToPlot', {'NE_CBV_vs_NE_GFP','ACh_CBV_vs_ACh_GFP','NE_CBV_vs_Pupil'}, ...
%     'saveFigs', true);
%}

[TurnerSummaryTable, TurnerStatsTable, figHandles] = PlotCoherence_Turner2023Style( ...
    rootFolder, FP_animalIDs, SpectralResults, ...
    'saveFigs', true, ...
    'useSquaredCoherence', false, ...
    'showConfCLine', true);

[PSDSummaryTable, PSDStatsTable, figPSDHandles] = PlotPSD_Turner2023Style( ...
    rootFolder, FP_animalIDs, SpectralResults, ...
    'saveFigs', true);

% [PSDSummaryTable, PSDStatsTable, figPSDHandles] = PlotPSD_Turner2023Style( ...
%     rootFolder, FP_animalIDs, SpectralResults, ...
%     'psdSignalsToPlot', {'CBV_NE'}, ...
%     'saveFigs', true);

%}
%% fin.
disp('Loading analysis results and generating figures...'); disp(' ')
end