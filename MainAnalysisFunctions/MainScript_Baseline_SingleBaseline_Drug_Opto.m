function [] = MainScript_Baseline_SingleBaseline_Drug_Opto()
%%
clear
clc; close all;

%% Animal IDs

FP_animalIDs ={'NEACh065','NEACh066','NEACh076','NEACh077','NEACh081','NEACh083'};%,'NEACh084'};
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
addpath(genpath(rootFolder))
%% fin.

% saveFigs = 'y';
% if exist('AnalysisResults.mat','file') == 2
%     tic;
%     load('AnalysisResults.mat')
%     toc;
% else
    % AnalysisResults = [];
% end
%% Block [0] Build / reuse manual single baseline per day for each animal

%{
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
% runFromStart = 'n';
% for aa = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,aa})) == false || ...
%        isfield(AnalysisResults.(FP_animalIDs{1,aa}),'SleepProbability') == false || ...
%        strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeAwakeProbability_GRBANE(FP_animalIDs{1,aa},saveFigs,rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing sleep probability','Value',aa/length(FP_animalIDs));
% end

%% Block [2] Analyze the arousal-state distribution of different behavioral measurements
% runFromStart = 'n';
% for bb = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,bb})) == false || ...
%        isfield(AnalysisResults.(FP_animalIDs{1,bb}),'BehaviorDistributions') == false || ...
%        strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeBehavioralDistributions_GRABNE(FP_animalIDs{1,bb},rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing behavioral distributions','Value',bb/length(FP_animalIDs));
% end

%% Block [3] Analyze the transitions between different arousal-states using single baseline
% runFromStart = 'n';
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
% 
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
%         AnalysisResults = AnalyzeEventFeatures_GRABNE_SingleBaseline(sid, rootFolder, AnalysisResults, cfg);
%     end
%     multiWaitbar('Analyzing arousal state transition triggered mean','Value', ff/numel(FP_animalIDs));
% end
%% Block [6] Analyze the cross-correlation between neuromodulators and hemodynamics
runFromStart = 'y';
resultsFile = fullfile(rootFolder,'CrossCorrelation_ChunkedSingleBaseline_OptoStim', ...
    'CrossCorrResults_ChunkedSingleBaseline.mat');

if strcmpi(runFromStart,'y')
    CrossCorrResults = struct();

    for nn = 1:length(FP_animalIDs)
        animalID = FP_animalIDs{1,nn};

        if ~isfield(CrossCorrResults,animalID) || strcmpi(runFromStart,'y')
            CrossCorrResults = AnalyzeCrossCorrelation_ChunkedSingleBaseline_OptoStim(animalID, rootFolder, CrossCorrResults, ...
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
PlotCrossCorrelationPopulation_ChunkedSingleBaseline_OptoStim(rootFolder, FP_animalIDs, CrossCorrResults, ...
                                                    'includeRest', true, ...
                                                    'saveFigs', true, ...
                                                    'useCaMKIIaLabels', true, ...
                                                    'showError', true, ...
                                                    'errorType', 'sem');
close all
cd(currentFolder)
%% Block [7] Analyze the spectral coherence between neuromodulators and hemodynamics
runFromStart = 'y';
doForceRecalc = strcmpi(runFromStart,'y');

resultsFile = fullfile(rootFolder,'PSD_Coherence_ChunkedSingleBaseline_OptoStim', ...
    'SpectralResults_MultiPair.mat');

pairTypes = {'NE_CBV_NE_GFP','ACh_CBV_ACh_GFP','NE_CBV_Pupil','NE_GFP_Pupil','ACh_GFP_Pupil'};

if doForceRecalc
    SpectralResults = struct();

    for nn = 1:numel(FP_animalIDs)
        animalID = FP_animalIDs{nn};

        if ~isfield(SpectralResults,animalID) || doForceRecalc
            SpectralResults = AnalyzePSDCoherence_ChunkedSingleBaseline_MultiPair_OptoStim(animalID, rootFolder, SpectralResults, ...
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
PlotPSDCoherence_ChunkedSingleBaseline_MultiPair_OptoStim( rootFolder, FP_animalIDs, SpectralResults, ...
                                                    'includeRest', true, ...
                                                    'saveFigs', true, ...
                                                    'fpass', [5e-3 1], ...
                                                    'fontName', 'Arial', ...
                                                    'fontSize', 14, ...
                                                    'useCaMKIIaNames', true, ...
                                                    'showError', true, ...
                                                    'errorMode', 'sem');
close all
cd(currentFolder)
%% fin.
disp('Loading analysis results and generating figures...'); disp(' ')
end