function [] = MainScript_CaMKIIa_splitHr()
%%
clear
clc; close all;
%% Animal IDs
% FP_animalIDs = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'}; 
% FP_animalIDs = {'NEACh060','NEACh061','NEACh065','NEACh066','NEACh067','NEACh075','NEACh086','NEACh087'}; 
% FP_animalIDs = {'NEACh061','NEACh065','NEACh066','NEACh067'};
FP_animalIDs =   {'NEACh065','NEACh066'};% {'NEACh059','NEACh060','NEACh061','NEACh065','NEACh066','NEACh067','NEACh075','NEACh086','NEACh087'};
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
    load('AnalysisResults_splitHr.mat')
end
%% main figure panels
%{
%plot the stats
%'mean' or 'p2p','mean','median','std'
groups = struct();
groups.GFP_NE   = {'NEACh065','NEACh066'};
groups.GFP_ACh  = {'NEACh065','NEACh066'};
groups.CBV_NE   = {'NEACh065','NEACh066'};
groups.CBV_ACh  = {'NEACh065','NEACh066'};
groups.Pupil    = {'NEACh065','NEACh066'}; 
groups.OptoStim = {'NEACh065','NEACh066'};  % only these count for OptoStim

% groups.GFP_NE   = {'NEACh061','NEACh065','NEACh066'};
% groups.GFP_ACh  = {'NEACh059','NEACh061','NEACh065','NEACh066','NEACh067'};
% groups.CBV_NE   = {'NEACh061','NEACh065','NEACh066'};
% groups.CBV_ACh  = {'NEACh059','NEACh061','NEACh065','NEACh066','NEACh067'};
% groups.Pupil    = {'NEACh061','NEACh065','NEACh066'}; 
% groups.OptoStim = {'NEACh061','NEACh065','NEACh066'};  % only these count for OptoStim

groups.CBV_Comb = groups.CBV_NE; 

Fig_EventFeatures_Bars(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'mean',true, ...
    'baselineMode','BoutBL','plotGFPMode','ne','plotCBVMode','ne','groups',groups,'useOptoStim',true);
%}
%% plot the sleep transitions
cfg = struct();
cfg.useMedianFilterCBV   = true;
cfg.useMedianFilterGFP   = true;
cfg.useMedianFilterPupil = true;   % NEW (optional)
cfg.medFiltWin           = 15;

% Which figures to generate (NEW)
cfg.plotMain       = true;    % CBV vs GFP (original)
cfg.plotCBVvsPupil = true;    % NEW
cfg.plotGFPvsPupil = true;    % NEW

% Modes (UPDATED)
cfg.cbvMode = 'combined';     % 'combined' | 'both' | 'ne' | 'ach'
cfg.gfpMode = 'combined';         % 'ne' | 'ach' | 'both'  

% Legacy toggles (still supported for MAIN)
cfg.plotOnlyCBV = false;
cfg.plotOnlyGFP = false;

% Labels
cfg.labels.CBVRH       = 'CBV RH';
cfg.labels.CBVLH       = 'CBV LH';
cfg.labels.CBVCombined = 'CBV';
cfg.labels.NE          = 'CaMKIIa';
cfg.labels.ACh         = 'CaMKIIa LH';
cfg.labels.Pupil       = 'Pupil';   % NEW

% Legacy ACh toggle (still honored if cfg.gfpMode is not set)
cfg.plotACh = false;

% ===================== Per-transition yyaxis limits =====================
% MAIN figure limits (CBV left, GFP right)
cfg.ylims = struct();

% Awake → NREM
cfg.ylims.AWAKEtoNREM.left  = [ -0.3  0.5 ];   % CBV (yyaxis left)
cfg.ylims.AWAKEtoNREM.right = [ -3  3   ];   % GFP (yyaxis right)

% NREM → Awake
cfg.ylims.NREMtoAWAKE.left  = [ -0.3  0.5 ];
cfg.ylims.NREMtoAWAKE.right = [ -3  3   ];

% NREM → REM
cfg.ylims.NREMtoREM.left    = [ -0.3    1 ];
cfg.ylims.NREMtoREM.right   = [ -3    6   ];

% REM → Awake
cfg.ylims.REMtoAWAKE.left   = [ -0.3    1 ];
cfg.ylims.REMtoAWAKE.right  = [ -3    6   ];

% ===================== OPTIONAL: CBV vs Pupil limits =====================
% (CBV left, Pupil right)  -- omit any transition you want to auto-scale
cfg.ylims_CBV_Pupil = struct();

cfg.ylims_CBV_Pupil.AWAKEtoNREM.left  = [ -0.3  0.5 ];
cfg.ylims_CBV_Pupil.AWAKEtoNREM.right = [ -1.5    1.5   ];   % Pupil

cfg.ylims_CBV_Pupil.NREMtoAWAKE.left  = [ -0.3  0.5 ];
cfg.ylims_CBV_Pupil.NREMtoAWAKE.right = [ -1.5    1.5   ];

cfg.ylims_CBV_Pupil.NREMtoREM.left    = [ -0.3    1 ];
cfg.ylims_CBV_Pupil.NREMtoREM.right   = [ -1.5    3   ];

cfg.ylims_CBV_Pupil.REMtoAWAKE.left   = [ -0.3    1 ];
cfg.ylims_CBV_Pupil.REMtoAWAKE.right  = [ -1.5    3   ];

% ===================== OPTIONAL: GFP vs Pupil limits =====================
% (GFP left, Pupil right)
cfg.ylims_GFP_Pupil = struct();

cfg.ylims_GFP_Pupil.AWAKEtoNREM.left  = [ -3  3   ];   % GFP
cfg.ylims_GFP_Pupil.AWAKEtoNREM.right = [ -1.5    2.5   ];   % Pupil

cfg.ylims_GFP_Pupil.NREMtoAWAKE.left  = [ -3  3   ];
cfg.ylims_GFP_Pupil.NREMtoAWAKE.right = [ -1.5    2.5   ];

cfg.ylims_GFP_Pupil.NREMtoREM.left    = [ -3    6   ];
cfg.ylims_GFP_Pupil.NREMtoREM.right   = [ -1.5    3   ];

cfg.ylims_GFP_Pupil.REMtoAWAKE.left   = [ -3    6   ];
cfg.ylims_GFP_Pupil.REMtoAWAKE.right  = [ -1.5    3   ];

% ================= Legend locations per transition =================
cfg.legend = struct();
cfg.legend.location = struct();

cfg.legend.location.AWAKEtoNREM = 'northwest';
cfg.legend.location.NREMtoAWAKE = 'northeast'; 
cfg.legend.location.NREMtoREM   = 'northwest';
cfg.legend.location.REMtoAWAKE  = 'northeast';

% animal groups for each data categories
cfg.groups.NE_GFP  = {'NEACh065','NEACh066'};%{'NEACh059','NEACh061','NEACh065','NEACh066','NEACh067'};
cfg.groups.ACh_GFP = {'NEACh065','NEACh066'};%{'NEACh059','NEACh061','NEACh065','NEACh066','NEACh067'};
cfg.groups.NE_CBV  = {'NEACh065','NEACh066'};%{'NEACh059','NEACh061','NEACh065','NEACh066','NEACh067'};
cfg.groups.ACh_CBV = {'NEACh065','NEACh066'};%{'NEACh059','NEACh061','NEACh065','NEACh066','NEACh067'}; 
cfg.groups.Pupil   = {'NEACh065','NEACh066'};%{'NEACh059','NEACh061','NEACh065','NEACh066','NEACh067','NEACh075','NEACh086','NEACh087'}; 
cfg.groups.CBV_Comb = cfg.groups.NE_CBV; % optional; else union of NE_CBV/ACh_CBV

cfg = struct();
cfg.plotMain = true;

cfg.plotSplitComparisonCBV   = true;
cfg.plotSplitComparisonGFP   = true;
cfg.plotSplitComparisonPupil = true;

cfg.showSplitCI = false;

cfg.cbvMode = 'combined';
cfg.gfpMode = 'ne';

Fig4_FP_Transition_splitHr(rootFolder,'y',filesep,AnalysisResults_splitHr,FP_animalIDs,'CaMKIIa','cfg',cfg);
% Fig4_FP_Transition(rootFolder,'y',filesep,AnalysisResults,FP_animalIDs,'CaMKIIa','cfg',cfg);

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

runFromStart = 'n';
for aa = 1:length(FP_animalIDs)
    if isfield(AnalysisResults,(FP_animalIDs{1,aa})) == false || isfield(AnalysisResults.(FP_animalIDs{1,aa}),'SleepProbability') == false || strcmp(runFromStart,'y') == true
        [AnalysisResults] = AnalyzeAwakeProbability_GRBANE(FP_animalIDs{1,aa},saveFigs,rootFolder,AnalysisResults,firstHrs);
    end
    multiWaitbar('Analyzing sleep probability','Value',aa/length(FP_animalIDs));
end

%% Block [2] Analyze the arousal-state distribution of different behavioral measurements.Behavior scoring

runFromStart = 'n';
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
                    % [AnalysisResults] = AnalyzeTransitionalAverages_FP_GRABNE_baseline(FP_animalIDs{1,dd},saveFigs,rootFolder,AnalysisResults,firstHrs);
                    [AnalysisResults_splitHr] = AnalyzeTransitionalAverages_FP_splitHr(FP_animalIDs{1,dd},saveFigs,rootFolder,AnalysisResults,firstHrs);

    end
    multiWaitbar('Analyzing behavioral transitions triggered changes','Value',dd/length(FP_animalIDs));
end
%}
%% Block [4] extract features during arousal and events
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

% optostim
cfg.featWin.optoStim.CBV.P_NE    = [3 7];
cfg.featWin.optoStim.CBV.P_ACh   = [3 7];
cfg.featWin.optoStim.GFP.P_NE    = [2 7];
cfg.featWin.optoStim.GFP.P_ACh   = [2 7];
cfg.featWin.optoStim.OTHER.OTHER = [2 8];

runFromStart = true;

for ff = 1:numel(FP_animalIDs)
    sid = FP_animalIDs{ff};
    needRun = runFromStart ...
           || ~isfield(AnalysisResults, sid) ...
           || ~isfield(AnalysisResults.(sid), 'EventFeatures');

    if needRun
        AnalysisResults = AnalyzeEventFeatures_CaMKIIa(sid, rootFolder, AnalysisResults, cfg);
    end
    multiWaitbar('Analyzing arousal state transition triggered mean','Value', ff/numel(FP_animalIDs));
end
%}
%% Block [4] Analyze the hemodynamic signal [HbT] during different arousal states

% runFromStart = 'y';
% for ff = 1:length(FP_animalIDs)
%     if isfield(AnalysisResults,(FP_animalIDs{1,ff})) == false || isfield(AnalysisResults.(FP_animalIDs{1,ff}),'MeanCBV') == false || strcmp(runFromStart,'y') == true
%                 [AnalysisResults] = AnalyzeMeanCBV_FP_GRABNE_Sleep(FP_animalIDs{1,ff},rootFolder,AnalysisResults,firstHrs);
%     end
%     multiWaitbar('Analyzing behavior evoked CBV','Value',ff/length(FP_animalIDs));
% end

%% Block [5] Analyze the hemodynamic signal GRAB during different arousal states
% 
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
