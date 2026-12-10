function Results = MainScript_PupilCBV_QC()
% Standalone pupil z-diameter QC and combined CBV exploratory analysis.
% Does not modify the original NE/ACh code, data files, or AllResults.mat.

clc;
close all;

%% 1. Paths and selected mice
settings.rootFolder = 'D:\NEACh';
settings.outputFolder = fullfile(settings.rootFolder, 'PupilCBV_Analysis', 'QC_v5_EventWindow');
settings.animalIDs = {'NEACh009', 'NEACh010', 'NEACh011', 'NEAChGi001', 'NEAChGi002', 'NEAChChR2002'};
settings.category = 'Awake';

%% 2. Event conditions (explicit source keys)
% LPadSol is the left whisker-pad stimulus and the default sensory example.
% RPadSol can be added later as an independent ipsilateral/control condition.
settings.conditions = {
    'SensoryWhisker', 'stim',  'LPadSol';
    'Auditory',      'stim',  'AudSol';
    'Whisking2to5',  'whisk', 'Whisk_2_to_5'
};

%% 3. Pupil QC v5: event-centered artifact detection
% QC is performed ONLY between -2 and +5 seconds. The stored trial data
% are unchanged, but noise/step/flatline metrics ignore later portions.
settings.timeWindow = [-2 5];
settings.baselineWindow = [-2 -0.2];
settings.responseWindow = [0 5];
settings.minimumFiniteSamples = 60;
settings.maxMissingFraction = 0.05;

% All pupil thresholds use the existing z-diameter units.
% Large smooth dilation/constriction is not itself an exclusion criterion.
settings.jumpReviewThreshold = 0.55;
settings.jumpRejectThreshold = 1.80;
settings.jitterReviewThreshold = 0.07;
settings.jitterRejectThreshold = 0.18;
settings.noiseSmoothSec = 0.33;
settings.flatDifferenceTolerance = 0.002;
settings.longPlateauSec = 0.70;
settings.maxFlatFraction = 0.75;
settings.plateauBoundaryJumpThreshold = 0.40;
settings.maxLargeJumps = 4;

% Flatline tracking failures are distinct from smooth pupil responses.
% These thresholds now operate only in the -2 to +5-second QC window.
% Very low variation for a long duration is flagged, even without a jump.
% Units below are seconds and z-diameter (not raw pixels).
settings.flatlineReviewSec = 1.5;
settings.flatlineRejectSec = 3.0;
settings.flatlineWindowSec = 2.0;
settings.flatlineWindowStepSec = 0.5;
settings.flatlineRangeTolerance = 0.025;
settings.flatlineWindowsForReject = 3;

% Local noise: one-second epochs with 0.5-second stride.
% These thresholds are initial candidates, NOT validated ground truth.
settings.noiseEpochSec = 1.0;
settings.noiseEpochStepSec = 0.5;
settings.noiseWindowReviewThreshold = 0.10;
settings.noiseWindowRejectThreshold = 0.22;
settings.maxNoisyWindows = 3;
settings.residualP95ReviewThreshold = 0.20;
settings.residualP95RejectThreshold = 0.38;
settings.snapbackWindowSec = 0.35;
settings.maxStepPlateaus = 1;
settings.maxSnapbacks = 1;

% 'exclude': review trials do not enter population figures until cleared.
% 'include': review trials contribute while being flagged for inspection.
settings.reviewPolicy = 'exclude';
settings.minAcceptedTrialsForMean = 3;
settings.excludeManualTrials = true;
settings.writeFigures = true;
settings.writePNG = true;
settings.showRejectedTraces = true;
settings.writeReviewContactSheets = true;
settings.maxReviewPages = 3;

%% 4. Run independently of NE/ACh analysis
Results = PupilCBV_TrialQC(settings);
end
