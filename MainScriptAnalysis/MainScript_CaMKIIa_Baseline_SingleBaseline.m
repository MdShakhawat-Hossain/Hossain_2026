function [] = MainScript_CaMKIIa_Baseline_SingleBaseline()
%%
clear
clc; close all;

%% Animal IDs
% FP_animalIDs = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'}; 
% FP_animalIDs = {'NEACh060','NEACh061','NEACh065','NEACh066','NEACh067','NEACh075','NEACh086','NEACh087'}; 
% FP_animalIDs ={'NEACh076','NEACh065','NEACh066','NEACh077'};
FP_animalIDs ={'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh079'} ; %'NEACh078',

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
addpath(genpath(rootFolder))

%% run the data analysis. The progress bars will show the analysis progress
rerunAnalysis = 'n';
saveFigs = 'y';
if exist('AnalysisResults.mat','file') ~= 2 || strcmp(rerunAnalysis,'y') == true
    [AnalysisResults] = AnalyzeData_SingleBaseline(rootFolder,FP_animalIDs);
    multiWaitbar('CloseAll');
else
    disp('Loading analysis results and generating figures...'); disp(' ')
    load('AnalysisResults.mat')
end

%% main figure panels
% 
% PlotCoherence_AnimalAverage_Overlay(AnalysisResults, FP_animalIDs, ...
%     'NE_CBV_NE_GFP', true, rootFolder, delim)

% plot the stats
% 'mean' or 'p2p','mean','median','std'
groups = struct();
groups.GFP_NE   =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;%{'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.GFP_ACh  =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;%{'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.CBV_NE   =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;%{'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.CBV_ACh  =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;%{'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.Pupil    =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;% {'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.OptoStim =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;%{'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080','NEACh081'};
groups.CBV_Comb = groups.CBV_NE;

% keep baselineMode as 'BoutBL' for compatibility with the plotting code;
% the SingleBaseline analysis mirrors its output into the compatibility field.
Fig_EventFeatures_Bars(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'mean',true, ...
    'baselineMode','BoutBL','plotGFPMode','both','plotCBVMode','combined','groups',groups,'useOptoStim',false);

%}

%% plot the sleep transitions
%{
cfg = struct();
cfg.useMedianFilterCBV   = true;
cfg.useMedianFilterGFP   = true;
cfg.useMedianFilterPupil = true;
cfg.medFiltWin           = 15;

% Which figures to generate
cfg.plotMain       = false;
cfg.plotCBVvsPupil = false;
cfg.plotGFPvsPupil = false;

% Modes
cfg.cbvMode = 'ne';     % 'combined' | 'both' | 'ne' | 'ach'
cfg.gfpMode = 'ne';     % 'ne' | 'ach' | 'both'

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

cfg.ylims.AWAKEtoNREM.left  = [-0.3 0.5];
cfg.ylims.AWAKEtoNREM.right = [-3 3];

cfg.ylims.NREMtoAWAKE.left  = [-0.3 0.5];
cfg.ylims.NREMtoAWAKE.right = [-3 3];

cfg.ylims.NREMtoREM.left    = [-0.3 1];
cfg.ylims.NREMtoREM.right   = [-3 6];

cfg.ylims.REMtoAWAKE.left   = [-0.3 1];
cfg.ylims.REMtoAWAKE.right  = [-3 6];

% ===================== OPTIONAL: CBV vs Pupil limits =====================
cfg.ylims_CBV_Pupil = struct();

cfg.ylims_CBV_Pupil.AWAKEtoNREM.left  = [-0.3 0.5];
cfg.ylims_CBV_Pupil.AWAKEtoNREM.right = [-1.5 1.5];

cfg.ylims_CBV_Pupil.NREMtoAWAKE.left  = [-0.3 0.5];
cfg.ylims_CBV_Pupil.NREMtoAWAKE.right = [-1.5 1.5];

cfg.ylims_CBV_Pupil.NREMtoREM.left    = [-0.3 1];
cfg.ylims_CBV_Pupil.NREMtoREM.right   = [-1.5 3];

cfg.ylims_CBV_Pupil.REMtoAWAKE.left   = [-0.3 1];
cfg.ylims_CBV_Pupil.REMtoAWAKE.right  = [-1.5 3];

% ===================== OPTIONAL: GFP vs Pupil limits =====================
cfg.ylims_GFP_Pupil = struct();

cfg.ylims_GFP_Pupil.AWAKEtoNREM.left  = [-3 3];
cfg.ylims_GFP_Pupil.AWAKEtoNREM.right = [-1.5 2.5];

cfg.ylims_GFP_Pupil.NREMtoAWAKE.left  = [-3 3];
cfg.ylims_GFP_Pupil.NREMtoAWAKE.right = [-1.5 2.5];

cfg.ylims_GFP_Pupil.NREMtoREM.left    = [-3 6];
cfg.ylims_GFP_Pupil.NREMtoREM.right   = [-1.5 3];

cfg.ylims_GFP_Pupil.REMtoAWAKE.left   = [-3 6];
cfg.ylims_GFP_Pupil.REMtoAWAKE.right  = [-1.5 3];

% ================= Legend locations per transition =================
cfg.legend = struct();
cfg.legend.location = struct();
cfg.legend.location.AWAKEtoNREM = 'northwest';
cfg.legend.location.NREMtoAWAKE = 'northeast';
cfg.legend.location.NREMtoREM   = 'northwest';
cfg.legend.location.REMtoAWAKE  = 'northeast';

% animal groups
cfg.groups.NE_GFP   =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;%{'NEACh080','NEACh081'};
cfg.groups.ACh_GFP  =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;%{'NEACh080','NEACh081'};
cfg.groups.NE_CBV   =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;%{'NEACh080','NEACh081'};
cfg.groups.ACh_CBV  =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;%{'NEACh080','NEACh081'};
cfg.groups.Pupil    =  FP_animalIDs;%{'NEACh061','NEACh065','NEACh066','NEACh067','NEACh076','NEACh077','NEACh078','NEACh079'} ;%{'NEACh080','NEACh081'};
cfg.groups.CBV_Comb = cfg.groups.NE_CBV;
% cfg.groups.ACh_GFP = {'DUMMY_DOES_NOT_EXIST'}; % to remove LH from stats
% keep your transition plotting call the same
% cfg2 = struct();
cfg.savePopMeanCI = false;
% Fig4_FP_Transition(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'CaMKIIa','cfg',cfg);
Fig4_FP_Transition_stats(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'CaMKIIa','cfg',cfg);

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

% these data are not from first hours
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

%% Block [1] Analyze the arousal-state probability of trial duration and resting events
% runFromStart = 'y';
% for aa = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,aa})) == false || ...
%        isfield(AnalysisResults.(FP_animalIDs{1,aa}),'SleepProbability') == false || ...
%        strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeAwakeProbability_GRBANE(FP_animalIDs{1,aa},saveFigs,rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing sleep probability','Value',aa/length(FP_animalIDs));
% end

%% Block [2] Analyze the arousal-state distribution of different behavioral measurements
% runFromStart = 'y';
% for bb = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,bb})) == false || ...
%        isfield(AnalysisResults.(FP_animalIDs{1,bb}),'BehaviorDistributions') == false || ...
%        strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeBehavioralDistributions_GRABNE(FP_animalIDs{1,bb},rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing behavioral distributions','Value',bb/length(FP_animalIDs));
% end

%% Block [3] Analyze the transitions between different arousal-states using single baseline
% runFromStart = 'y';
% for dd = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,dd})) == false || ...
%        isfield(AnalysisResults.(FP_animalIDs{1,dd}),'Transitions') == false || ...
%        strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline( ...
%             FP_animalIDs{1,dd},saveFigs,rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing behavioral transitions triggered changes','Value',dd/length(FP_animalIDs));
% end

%% Block [4] extract features during arousal and events using single baseline
% cfg = struct();

% % STIM
% cfg.featWin.stim.CBV.P_NE    = [0 3];
% cfg.featWin.stim.CBV.P_ACh   = [0 3];
% cfg.featWin.stim.GFP.P_NE    = [0 3];
% cfg.featWin.stim.GFP.P_ACh   = [0 3];
% cfg.featWin.stim.OTHER.OTHER = [0 5];
% 
% % WHISK
% cfg.featWin.whisk.CBV.P_NE    = [0 3];
% cfg.featWin.whisk.CBV.P_ACh   = [0 3];
% cfg.featWin.whisk.GFP.P_NE    = [0 5];
% cfg.featWin.whisk.GFP.P_ACh   = [0 5];
% cfg.featWin.whisk.OTHER.OTHER = [0 5];
% 
% % MOVEMENT
% cfg.featWin.movement.CBV.P_NE    = [0 2];
% cfg.featWin.movement.CBV.P_ACh   = [0 2];
% cfg.featWin.movement.GFP.P_NE    = [0 5];
% cfg.featWin.movement.GFP.P_ACh   = [0 5];
% cfg.featWin.movement.OTHER.OTHER = [0 5];
% 
% % REST
% cfg.featWin.rest.CBV.P_NE    = [-7 -3];
% cfg.featWin.rest.CBV.P_ACh   = [-7 -3];
% cfg.featWin.rest.GFP.P_NE    = [-7 -3];
% cfg.featWin.rest.GFP.P_ACh   = [-7 -3];
% cfg.featWin.rest.OTHER.OTHER = [-7 -3];
% 
% % OPTOSTIM
% cfg.featWin.optoStim.CBV.P_NE    = [3 7];
% cfg.featWin.optoStim.CBV.P_ACh   = [3 7];
% cfg.featWin.optoStim.GFP.P_NE    = [2 7];
% cfg.featWin.optoStim.GFP.P_ACh   = [2 7];
% cfg.featWin.optoStim.OTHER.OTHER = [2 8];
% 
% runFromStart = false;
% 
% for ff = 1:numel(FP_animalIDs)
%     sid = FP_animalIDs{ff};
%     needRun = runFromStart ...
%            || ~isfield(AnalysisResults, sid) ...
%            || ~isfield(AnalysisResults.(sid), 'EventFeatures');
% 
%     if needRun
%         AnalysisResults = AnalyzeEventFeatures_CaMKIIa_SingleBaseline(sid, rootFolder, AnalysisResults, cfg);
%     end
%     multiWaitbar('Analyzing arousal state transition triggered mean','Value', ff/numel(FP_animalIDs));
% end
%% Block [5] Trial-by-trial Pearson correlation between GFP and CBV
%runTypes', {'stim','optoStim','whisk','movement','sleepTransitions'}
% PearsonCorrelationResults = AnalyzePearsonCorrelationByTrials_SingleBaseline( ...
%     rootFolder, FP_animalIDs, ...
%     'runTypes', {'stim','optoStim','sleepTransitions'}, ...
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
%% Block [6] Analyze the cross-correlation between neural activity and hemodynamics
% runFromStart = 'y';
% for nn = 1:length(FP_animalIDs)
%     animalID = FP_animalIDs{1,nn};
% 
%     if isfield(AnalysisResults,animalID) == false || ...
%        isfield(AnalysisResults.(animalID),'CrossCorrelation') == false || strcmp(runFromStart,'y') == true
% 
%         [AnalysisResults] = AnalyzeCrossCorrelation_ChunkedSingleBaseline(animalID, rootFolder, AnalysisResults);
%     end
% 
%     multiWaitbar('Analyzing cross correlation','Value',nn/length(FP_animalIDs));
% end
%% Block [7] Analyze the spectral coherence between bilateral hemodynamic and neural signals

runFromStart = 'y';
pairType = 'NE_CBV_NE_GFP';   % options:
                              % 'NE_CBV_NE_GFP'    (default)
                              % 'ACh_CBV_ACh_GFP'
                              % 'NE_GFP_Pupil'
                              % 'ACh_GFP_Pupil'

for jj = 1:length(FP_animalIDs)
    animalID = FP_animalIDs{1,jj};

    if isfield(AnalysisResults,animalID) == false || ...
       isfield(AnalysisResults.(animalID),'Coherence') == false || ...
       strcmp(runFromStart,'y') == true

        [AnalysisResults] = AnalyzeCoherence_ChunkedSingleBaseline( ...
            animalID, rootFolder, AnalysisResults, ...
            'pairType', pairType);
    end

    multiWaitbar('Analyzing coherence','Value',jj/length(FP_animalIDs));
end
%% Block [8] Analyze the spectral power of hemodynamic [HbT] and neural signals (IOS)
% runFromStart = 'y';
% 
% powerDataTypes = {'NE_CBV','NE_GFP'};
% % examples:
% % powerDataTypes = {'NE_CBV'};
% % powerDataTypes = {'NE_GFP','ACh_GFP'};
% 
% for kk = 1:length(FP_animalIDs)
%     animalID = FP_animalIDs{1,kk};
% 
%     if isfield(AnalysisResults,animalID) == false || ...
%        isfield(AnalysisResults.(animalID),'PowerSpectrum') == false || ...
%        strcmp(runFromStart,'y') == true
% 
%         [AnalysisResults] = AnalyzePowerSpectrum_ChunkedSingleBaseline( ...
%             animalID, rootFolder, AnalysisResults, ...
%             'dataTypes', powerDataTypes);
%     end
% 
%     multiWaitbar('Analyzing power spectra','Value',kk/length(FP_animalIDs));
% end
%% fin.
disp('Loading analysis results and generating figures...'); disp(' ')
end