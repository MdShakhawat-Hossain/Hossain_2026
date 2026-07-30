function [] = MainScript_NEACh()
%%
clear
clc; close all;
%% Animal IDs
% FP_animalIDs = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'}; 
FP_animalIDs = {'NEACh061','NEACh065','NEACh066','NEACh067','NEACh075','NEACh086','NEACh087'}; % 'NEACh056','NEACh059','NEACh065','NEACh056','NEACh059','NEACh065',
% FP_animalIDs = {'NEACh067'};
% FP_animalIDs = {}; 
% FP_animalIDs =    {'NEACh062','NEACh073','NEACh074'};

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
%     multiWaitbar('Analyzing sleep probability',0,'Color','B'); pause(0.25);
    % run analysis and output a structure containing all the analyzed data
    [AnalysisResults] = AnalyzeData(rootFolder,FP_animalIDs);
    multiWaitbar('CloseAll');
else
    disp('Loading analysis results and generating figures...'); disp(' ')
    load('AnalysisResults.mat')
end
%% supplemental figure panels
% [AnalysisResults] = Fig8_S1(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig7_S3(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig7_S2(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig7_S1(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig6_S1(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig5_S1(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig3_S5(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig3_S4(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig3_S3(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig3_S2(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig3_S1(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig2_S2(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig2_S1(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig1_S9(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig1_S8(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig1_S7(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig1_S6(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig1_S5(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig4_S1_GRABNE_Rhodamine(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig4_S1_GCaMP7s(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig4_FP_Bilateral_No_REM_TRITCChAT_movement(rootFolder,saveFigs,delim,AnalysisResults);
% [AnalysisResults] = Fig4_FP_Bilateral_No_REM_TRITCChAT_movement_compare(rootFolder,saveFigs,delim,AnalysisResults);
%% main figure panels

% 'mean' or 'p2p','mean','median','std'
Fig_EventFeatures_Bars(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'peak',false, ...
    'baselineMode','BoutBL', ...
    'plotCBVMode','combined');


cfg = struct();
cfg.useMedianFilterCBV   = false;
cfg.useMedianFilterGFP   = false;
cfg.useMedianFilterPupil = false;   % NEW (optional)
cfg.medFiltWin           = 15;

% Which figures to generate (NEW)
cfg.plotMain       = true;    % CBV vs GFP (original)
cfg.plotCBVvsPupil = true;    % NEW
cfg.plotGFPvsPupil = true;    % NEW

% Modes (UPDATED)
cfg.cbvMode = 'combined';     % 'combined' | 'both' | 'ne' | 'ach'
cfg.gfpMode = 'both';         % 'ne' | 'ach' | 'both'  (NEW)

% Legacy toggles (still supported for MAIN)
cfg.plotOnlyCBV = false;
cfg.plotOnlyGFP = false;

% Labels
cfg.labels.CBVRH       = 'CBV RH';
cfg.labels.CBVLH       = 'CBV LH';
cfg.labels.CBVCombined = 'CBV';
cfg.labels.NE          = 'NE';
cfg.labels.ACh         = 'ACh';
cfg.labels.Pupil       = 'Pupil';   % NEW

% Legacy ACh toggle (still honored if cfg.gfpMode is not set)
cfg.plotACh = true;

% ===================== Per-transition yyaxis limits =====================
% MAIN figure limits (CBV left, GFP right)
cfg.ylims = struct();

% Awake → NREM
cfg.ylims.AWAKEtoNREM.left  = [ -0.5  0.5 ];   % CBV (yyaxis left)
cfg.ylims.AWAKEtoNREM.right = [ -2.5  2   ];   % GFP (yyaxis right)

% NREM → Awake
cfg.ylims.NREMtoAWAKE.left  = [ -0.5  0.5 ];
cfg.ylims.NREMtoAWAKE.right = [ -2.5  2   ];

% NREM → REM
cfg.ylims.NREMtoREM.left    = [ -0.5    1.5 ];
cfg.ylims.NREMtoREM.right   = [ -2.5    4   ];

% REM → Awake
cfg.ylims.REMtoAWAKE.left   = [ -0.5    1.5 ];
cfg.ylims.REMtoAWAKE.right  = [ -2.5    4   ];

% ===================== OPTIONAL: CBV vs Pupil limits =====================
% (CBV left, Pupil right)  -- omit any transition you want to auto-scale
cfg.ylims_CBV_Pupil = struct();

cfg.ylims_CBV_Pupil.AWAKEtoNREM.left  = [ -0.5  0.5 ];
cfg.ylims_CBV_Pupil.AWAKEtoNREM.right = [ -1.5    2.5   ];   % Pupil

cfg.ylims_CBV_Pupil.NREMtoAWAKE.left  = [ -0.5  0.5 ];
cfg.ylims_CBV_Pupil.NREMtoAWAKE.right = [ -1.5    2.5   ];

cfg.ylims_CBV_Pupil.NREMtoREM.left    = [ -0.5    1.5 ];
cfg.ylims_CBV_Pupil.NREMtoREM.right   = [ -1.5    2.5   ];

cfg.ylims_CBV_Pupil.REMtoAWAKE.left   = [ -0.5    1.5 ];
cfg.ylims_CBV_Pupil.REMtoAWAKE.right  = [ -1.5    2.5   ];

% ===================== OPTIONAL: GFP vs Pupil limits =====================
% (GFP left, Pupil right)
cfg.ylims_GFP_Pupil = struct();

cfg.ylims_GFP_Pupil.AWAKEtoNREM.left  = [ -2.5  2   ];   % GFP
cfg.ylims_GFP_Pupil.AWAKEtoNREM.right = [ -1.5    2.5   ];   % Pupil

cfg.ylims_GFP_Pupil.NREMtoAWAKE.left  = [ -2.5  2   ];
cfg.ylims_GFP_Pupil.NREMtoAWAKE.right = [ -1.5    2.5   ];

cfg.ylims_GFP_Pupil.NREMtoREM.left    = [ -2.5    4   ];
cfg.ylims_GFP_Pupil.NREMtoREM.right   = [ -1.5    2.5   ];

cfg.ylims_GFP_Pupil.REMtoAWAKE.left   = [ -2.5    4   ];
cfg.ylims_GFP_Pupil.REMtoAWAKE.right  = [ -1.5    2.5   ];

Fig4_FP_Transition(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'CaMKIIa','cfg',cfg);

%% fin.
disp('MainScript Analysis - Complete'); disp(' ')
end

function [AnalysisResults] = AnalyzeData(rootFolder,FP_animalIDs)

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
%% Block [1] Analyze the arousal-state probability of trial duration and resting events. Hypnogram

runFromStart = 'y';
for aa = 1:length(FP_animalIDs)
    if isfield(AnalysisResults,(FP_animalIDs{1,aa})) == false || isfield(AnalysisResults.(FP_animalIDs{1,aa}),'SleepProbability') == false || strcmp(runFromStart,'y') == true
        [AnalysisResults] = AnalyzeAwakeProbability_GRBANE(FP_animalIDs{1,aa},saveFigs,rootFolder,AnalysisResults,firstHrs);
    end
    multiWaitbar('Analyzing sleep probability','Value',aa/length(FP_animalIDs));
end

%% Block [2] Analyze the arousal-state distribution of different behavioral measurements.Behavior scoring

runFromStart = 'y';
for bb = 1:length(FP_animalIDs)
    if isfield(AnalysisResults,(FP_animalIDs{1,bb})) == false || isfield(AnalysisResults.(FP_animalIDs{1,bb}),'BehaviorDistributions') == false || strcmp(runFromStart,'y') == true
        [AnalysisResults] = AnalyzeBehavioralDistributions_GRABNE(FP_animalIDs{1,bb},rootFolder,AnalysisResults,firstHrs);
    end
    multiWaitbar('Analyzing behavioral distributions','Value',bb/length(FP_animalIDs));
end

%% Block [3] Analyze the transitions between different arousal-states. Sleep transition

runFromStart = 'y';
for dd = 1:length(FP_animalIDs)
    if isfield(AnalysisResults,(FP_animalIDs{1,dd})) == false || isfield(AnalysisResults.(FP_animalIDs{1,dd}),'Transitions') == false || strcmp(runFromStart,'y') == true
          % [AnalysisResults] = AnalyzeTransitionalAverages_FP_Movements_GRABNE(FP_animalIDs{1,dd},saveFigs,rootFolder,AnalysisResults,firstHrs);
                    [AnalysisResults] = AnalyzeTransitionalAverages_FP_GRABNE_baseline(FP_animalIDs{1,dd},saveFigs,rootFolder,AnalysisResults,firstHrs);

    end
    multiWaitbar('Analyzing behavioral transitions triggered changes','Value',dd/length(FP_animalIDs));
end
%% Block [4] extract features during arousal and events

runFromStart = true;  % true/false

for ff = 1:numel(FP_animalIDs)
    sid = FP_animalIDs{ff};
    needRun = runFromStart ...
           || ~isfield(AnalysisResults, sid) ...
           || ~isfield(AnalysisResults.(sid), 'EventFeatures');

    if needRun
        AnalysisResults = AnalyzeEventFeatures_GRABNE(sid, rootFolder, AnalysisResults);
    end
    multiWaitbar('Analyzing arousal state transition triggered mean','Value', ff/numel(FP_animalIDs));
end
%% Block [4] Analyze the hemodynamic signal [HbT] during different arousal states

% runFromStart = 'y';
% for ff = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,ff})) == false || isfield(AnalysisResults.(FP_animalIDs{1,ff}),'MeanCBV') == false || strcmp(runFromStart,'y') == true
%                 [AnalysisResults] = AnalyzeMeanCBV_FP_GRABNE_Sleep(FP_animalIDs{1,ff},rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing behavior evoked CBV','Value',ff/length(FP_animalIDs));
% end

%% Block [5] Analyze the hemodynamic signal GRAB during different arousal states

% runFromStart = 'y';
% for ff = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,ff})) == false || isfield(AnalysisResults.(FP_animalIDs{1,ff}),'MeanGFP') == false || strcmp(runFromStart,'y') == true
%                 [AnalysisResults] = AnalyzeMeanGFP_FP_GRABNE_Sleep(FP_animalIDs{1,ff},rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing behavior evoked GRAB Sensors','Value',ff/length(FP_animalIDs));
% end

%% Block [12] Analyze the Pupil diameter during different arousal states (IOS)

% runFromStart = 'y';
% for ff = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,ff})) == false || isfield(AnalysisResults.(FP_animalIDs{1,ff}),'MeanGFP') == false || strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeMeanPupilDiameter_FP_GRABNE(FP_animalIDs{1,ff},rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing behavioral Pupil Diameter','Value',ff/length(FP_animalIDs));
% end
%}
%% Block [6] Analyze the stimulus-evoked and whisking-evoked neural/hemodynamic responses (IOS) 
% runFromStart = 'y';
% for pp = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,pp})) == false || isfield(AnalysisResults.(FP_animalIDs{1,pp}),'Movement') == false ||isfield(AnalysisResults.(FP_animalIDs{1,pp}),'Whisk') == false || isfield(AnalysisResults.(FP_animalIDs{1,pp}),'Stim') == false ||strcmp(runFromStart,'y') == true
%         % [AnalysisResults] = AnalyzeEvokedResponses_GRABNE(FP_animalIDs{1,pp},rootFolder,AnalysisResults,firstHrs);
%         % [AnalysisResults] = AnalyzeEvokedResponses_GRABNE_Optimized(FP_animalIDs{1,pp},rootFolder,AnalysisResults,firstHrs);
%         % [AnalysisResults] = AnalyzeEvokedResponses_GRABNE_GK(FP_animalIDs{1,pp},rootFolder,AnalysisResults,firstHrs);
%           % [AnalysisResults] = AnalyzeEvokedResponses_GRABNE_GK_Config(FP_animalIDs{1,pp},rootFolder,AnalysisResults,firstHrs);
%           [AnalysisResults] = AnalyzeEvokedResponses_GRABNE_GK_Config_baseline_correct(FP_animalIDs{1,pp},rootFolder,AnalysisResults,firstHrs);
% 
%     end
%     multiWaitbar('Analyzing evoked responses','Value',pp/length(FP_animalIDs));
% end
        % save('AnalysisResults.mat','AnalysisResults','-v7.3')
%% Block [13] Analyze the stimulus-evoked and whisking-evoked neural/hemodynamic responses (IOS)
% runFromStart = 'y';
% for pp = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,pp})) == false || isfield(AnalysisResults.(FP_animalIDs{1,pp}),'OptoStim') == false ||strcmp(runFromStart,'y') == true
%         % [AnalysisResults] = AnalyzeOptoStimEvokedResponses_GRABNE(FP_animalIDs{1,pp},rootFolder,AnalysisResults,firstHrs);
%                 [AnalysisResults] = AnalyzeOptoStimEvokedResponses_GRABNE_Activity(FP_animalIDs{1,pp},rootFolder,AnalysisResults,firstHrs);
%         % [AnalysisResults] = AnalyzeOptoStimEvokedResponses_SleepDetected(FP_animalIDs{1,pp},rootFolder,AnalysisResults,firstHrs);
% 
%     end
%     multiWaitbar('Analyzing opto stim evoked responses','Value',pp/length(FP_animalIDs));
% end
%% Block [7] Analyze the spectral coherence between bilateral hemodynamic [HbT] and neural signals (IOS)

% runFromStart = 'y';
% for jj = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,jj})) == false || isfield(AnalysisResults.(FP_animalIDs{1,jj}),'Coherence') == false || strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeCoherence_DataDivision(FP_animalIDs{1,jj},rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing coherence','Value',jj/length(FP_animalIDs));
% end
%% Block [11] Analyze the cross-correlation between neural activity and hemodynamics [HbT] 
% runFromStart = 'y';
% for nn = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,nn})) == false || isfield(AnalysisResults.(FP_animalIDs{1,nn}),'CrossCorrelation') == false || strcmp(runFromStart,'y') == true
%         % [AnalysisResults] = AnalyzeCrossCorrelation_GRABNE_CBV(FP_animalIDs{1,nn},rootFolder,AnalysisResults,firstHrs);
%         [AnalysisResults] = AnalyzeCrossCorrelation_DataDivision(FP_animalIDs{1,nn},rootFolder,AnalysisResults,firstHrs);
% %         [AnalysisResults] = AnalyzeCrossCorrelation_DataDivision_AChNE(FP_animalIDs{1,nn},rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing cross correlation','Value',nn/length(FP_animalIDs));
% end
%% Block [8] Analyze the spectral coherence between neural-hemodynamic [HbT] signals (IOS)
% runFromStart = 'n';
% for jj = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,jj})) == false || isfield(AnalysisResults.(FP_animalIDs{1,jj}),'NeuralHemoCoherence') == false || strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeNeuralHemoCoherence(FP_animalIDs{1,jj},saveFigs,rootFolder,AnalysisResults);
%     end
%     multiWaitbar('Analyzing neural-hemo coherence','Value',jj/length(FP_animalIDs));
% end
%% Block [9] Analyze the spectral power of hemodynamic [HbT] and neural signals (IOS)
% runFromStart = 'y';
% for kk = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,kk})) == false || isfield(AnalysisResults.(FP_animalIDs{1,kk}),'PowerSpectrum') == false || strcmp(runFromStart,'y') == true
%           % [AnalysisResults] = AnalyzePowerSpectrum(FP_animalIDs{1,kk},rootFolder,AnalysisResults);
%           % [AnalysisResults] = AnalyzePowerSpectrum_Pupil_GRABNE(FP_animalIDs{1,kk},rootFolder,AnalysisResults);
%           [AnalysisResults] = AnalyzePowerSpectrum_DataDivision(FP_animalIDs{1,kk},rootFolder,AnalysisResults);
%     end
%     multiWaitbar('Analyzing power spectra','Value',kk/length(FP_animalIDs));
% end
%% Block [10] Analyze Pearson's correlation coefficient between bilateral hemodynamic [HbT] and neural signals (IOS)
% runFromStart = 'y';
% for mm = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,mm})) == false || isfield(AnalysisResults.(FP_animalIDs{1,mm}),'CorrCoeff') == false || strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeCorrCoeffs(FP_animalIDs{1,mm},rootFolder,AnalysisResults);
%     end
%     multiWaitbar('Analyzing Pearson''s correlation coefficients','Value',mm/length(FP_animalIDs));
% end


%% Block [14] Analyze the relationship between gamma-band power and hemodynamics [HbT] (IOS)
% runFromStart = 'y';
% for qq = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,qq})) == false || isfield(AnalysisResults.(FP_animalIDs{1,qq}),'TRITCvsGamma') == false || strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeCBVGammaRelationship(FP_animalIDs{1,qq},rootFolder,AnalysisResults);
%     end
%     multiWaitbar('Analyzing CBV-Gamma relationship','Value',qq/length(FP_animalIDs));
% end
 %% Block [15] Analyze the relationship between gamma-band power and GCaMP7s
% runFromStart = 'y';
% for qq = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,qq})) == false || isfield(AnalysisResults.(FP_animalIDs{1,qq}),'GCaMP7svsGamma') == false || strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeGCaMP7sGammaRelationship(FP_animalIDs{1,qq},rootFolder,AnalysisResults);
%     end
%     multiWaitbar('Analyzing GCaMP7s-Gamma relationship','Value',qq/length(FP_animalIDs));
% end
%% Block [16] Analyze the relationship between HBT and GCaMP7s
% runFromStart = 'y';
% for qq = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,qq})) == false || isfield(AnalysisResults.(FP_animalIDs{1,qq}),'TRITCvsGCaMP7s') == false || strcmp(runFromStart,'y') == true
%         [AnalysisResults] = AnalyzeHbTGCaMP7sRelationship(FP_animalIDs{1,qq},rootFolder,AnalysisResults);
%     end
%     multiWaitbar('Analyzing CBV-GCaMP7s relationship','Value',qq/length(FP_animalIDs));
% end
%% fin.

disp('Loading analysis results and generating figures...'); disp(' ')

end
