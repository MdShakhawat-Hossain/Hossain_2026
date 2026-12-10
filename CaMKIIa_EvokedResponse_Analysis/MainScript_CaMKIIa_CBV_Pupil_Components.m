function Results = MainScript_CaMKIIa_CBV_Pupil_Components()
% Single entry point: NEACH-style CaMKIIa/CBV and separately optional pupil/CBV.
% No pupil-derived response classes and no modeling. Source caches are read only.
clc;
rootFolder = pwd;
analysisFolder = fullfile(rootFolder,'CaMKIIa_Analysis');
cfg = struct();
cfg.animalIDs = {'NEACh065','NEACh066','NEACh067','NEACh077','NEACh079'};
cfg.hemisphereSelection = struct();
cfg.hemisphereSelection.NEACh065 = 'Both';
cfg.hemisphereSelection.NEACh066 = 'Both';
cfg.hemisphereSelection.NEACh067 = 'Both';
cfg.hemisphereSelection.NEACh077 = 'Both';
cfg.hemisphereSelection.NEACh079 = 'Both';
% Add other animal IDs and LH / RH / Both selections here as needed.
cfg.stimFile = fullfile(analysisFolder,'Stim_results_sleep_SingleBaseline_full.mat');
cfg.whiskFile = fullfile(analysisFolder,'Whisk_results_sleep_SingleBaseline_full.mat');
cfg.outputRoot = fullfile(analysisFolder,'CaMKIIa_Pupil_Manuscript_Final');
cfg.runCaMKIIa = true;
cfg.runPupil = true;
cfg.pupilExcludeAnimals = {}; % Exclude from pupil analyses only; CaMKIIa unchanged
cfg.makeOverview = true;
cfg.makeClassFigures = true;
cfg.makeScatter = true;
cfg.makeLowCaMKIIaFigures = true; % Added low-class scatter/slopes and CaMKIIa-CBV xcorr; original figures unchanged.
cfg.makePointwiseScatter = true;
cfg.pointwiseStride = 6;
cfg.maxPointwisePointsPerMouse = 12000;
cfg.makeHeatmaps = true;
cfg.makeXCorr = true;
cfg.makeHemisphereValidation = true;
cfg.makeClassValidation = false;
cfg.makeClassScatter = false; % Intentionally omit within-class restricted-range fits
cfg.makeIndividualSupplement = true;
cfg.saveFigures = true;
cfg.sleepCategory = 'Awake';
cfg.whiskKey = 'Whisk_2_to_5';
cfg.plotWindow = [-5 15];
cfg.heatmapWindow = [-5 15]; % NEACH full peri-event heatmap window
cfg.stimPeriod = [0 1];
% DISPLAY ONLY: smooth CBV lines, never the saved trials or statistics.
cfg.cbvPlotSmoothMethod = 'sgolay'; % 'sgolay', 'median', or 'none'
cfg.cbvPlotSmoothSec = 0.35;       % Savitzky-Golay / median window in seconds
cfg.cbvLimits = [-0.4 0.6];
cfg.caLimits = [-2 7];
cfg.pupilLimits = [-2 2];
cfg.whiskLimits = [0 500];
cfg.individualCaLimits = []; % Auto limits; [] prevents artificial cropping
cfg.individualCBVLimits = [];
cfg.individualPupilLimits = [];
cfg.alignYYZero = true; % TRUE expands secondary limits; FALSE keeps exact requested values
cfg.cbvPeakSearchStim = [0.50 4.00];
cfg.cbvPeakSearchWhisk = [0.75 5.00];
cfg.cbvWindowWidth = 0.65; % Fixed per-side peak-centered window, shared by all trials
cfg.pupilPeakSearch = [0.15 4.00];
cfg.pupilWindowWidth = 0.50; % Peak-centered from side mean, not used for classes
cfg.xcorrWindow = [0 5];
cfg.xcorrLag = [-3 3];
cfg.xcorrSmoothSec = 0.20;
cfg.minOverlapSec = 2;
cfg.minTrialsPerGroup = 3;
cfg.minTrialsPerSide = 8;
cfg.baselineWindow = [-2 -0.20];
cfg.caPeakSearchStim = [0.15 1.20];
cfg.caPeakSearchWhisk = [0.20 4.00];
cfg.caWindowWidth = 0.35;
cfg.caEarliestStart = 0.15;
cfg.componentSmoothSec = 0.20;
cfg.whiskClassWindowStim = [0 1.0];
cfg.whiskClassWindowWhisk = [0 2.5];
cfg.whiskSpeedSmoothSec = 0.20;
cfg.classQuantiles = [1/3 2/3];
cfg.heatmapPercentile = 97;
cfg.hemCorrWindow = [-1 6];
cfg.hemCorrLag = [-3 3];
cfg.pupilQCWindow = [-2 5];
cfg.maxPupilMissingFraction = 0.10;
cfg.excludePupilReview = false; % Revisit technical QC in a future revision
cfg.maxPupilJump = 1.8;
cfg.maxPupilJumpCount = 3;
cfg.pupilFlatlineSec = 3;
assert(isfile(cfg.stimFile) && isfile(cfg.whiskFile),'Missing original FULL event caches.');
if ~isfolder(cfg.outputRoot),mkdir(cfg.outputRoot);end
previous = []; % Always recalculate from FULL event-aligned raw trial matrices.
Results = struct();
Results.config = cfg;
Results.CaMKIIa = Analyze_CaMKIIa_CBV_Components(previous,cfg);
Results.Pupil = [];
if cfg.runPupil
    pcfg = cfg;
    pcfg.outputFolder = fullfile(cfg.outputRoot,'Pupil_CBV');
    if ~isfolder(pcfg.outputFolder), mkdir(pcfg.outputFolder); end
    Results.Pupil = Analyze_Pupil_CBV_Components(Results.CaMKIIa,pcfg);
end
if cfg.runCaMKIIa
    ccfg = cfg;
    ccfg.outputFolder = fullfile(cfg.outputRoot,'CaMKIIa_CBV');
    if ~isfolder(ccfg.outputFolder), mkdir(ccfg.outputFolder); end
    CaMKIIa_CBV_ComponentFigures(Results.CaMKIIa,ccfg,Results.Pupil);
end
if cfg.runPupil
    Pupil_CBV_ComponentFigures(Results.Pupil,cfg);
end
save(fullfile(cfg.outputRoot,'ManuscriptAnalysis_Results.mat'),'Results','-v7.3');
end
