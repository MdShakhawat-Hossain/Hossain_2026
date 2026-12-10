function cfg = ControlComparison_Config()
% All source directories are read-only. Edit outputRoot before running.
cfg.outputRoot = 'D:\ControlComparison_Analysis';
cfg.cohorts = struct('name',{'NEACh','NEAChM','CaMKIIa','GFP'}, ...
    'root',{'D:\NEACh','D:\NEAChM','D:\CaMKIIa','D:\GFP'}, ...
    'ids',{{'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'}, ...
    {'NEAChM002','NEAChM003'}, {'NEACh065','NEACh066','NEACh067','NEACh077','NEACh079'}, ...
    {'NEACh015','NEACh088','NEACh089','NEACh090'}});
cfg.GFPSelection = struct('NEACh015','Both','NEACh088','LH', ...
    'NEACh089','Both','NEACh090','Both'); % Both/LH/RH/Exclude after QC
cfg.binSec = 5;
cfg.forcePhase2 = false;
cfg.phase2Version = 1;
cfg.windowSec = 600; % selected representative windows: 10 minutes
cfg.eventEpoch = [-15 15];
cfg.eventBaseline = [-3 0];
cfg.eventDisplay = [-5 15];
cfg.peakWindow = [0 3];
cfg.whiskBounds = [0.5 2 5 Inf];
cfg.medSamples = 15;
cfg.eventLowpassHz = 1;
% Exclude recordings with optogenetic stimulation from comparisons.
cfg.colors.LH = [0 .447 .741];
cfg.colors.RH = [.466 .674 .188];
cfg.colors.CBV = [0.6350 0.0780 0.1840];
cfg.colors.pupil=[.15 .15 .15];
cfg.colors.states = [0 64 64; 0 174 239; 254 139 0]/255;
cfg.savePNG = true;
% Plot-only options: do not invalidate existing Phase 2 calculation caches.
% Order: NE, NE mutant, ACh, ACh mutant, CaMKIIa, GFP.
cfg.plot.sensorColors = [119 172 48; 92 100 29; 0 114 189; 0 150 136; 126 47 142; 100 116 139]/255;
cfg.plot.meanLineWidth = 2;
cfg.plot.shadeStrength = .14; % opaque pale fills for vector PDF
cfg.plot.representativeStimColors = [176 0 109; 36 58 155; 45 45 45]/255; % contra, ipsi, auditory
cfg.plot.stimDurationSec = 1; % nominal physical stimulus duration
cfg.plot.stimMarkerSec = cfg.plot.stimDurationSec; % nominal stimulus duration, not enlarged
cfg.plot.stimMarkerHeight = .16; % fraction of original fluorescence y-range
cfg.plot.stimMarkerGap = .025; % vertical gap between stimulus rows
cfg.plot.xcorrSearchSec = 10; % primary manuscript extrema search
cfg.plot.xcorrZoomSec = 5; % display zoom only, independent of peak search
cfg.plot.coherenceBands = [.01 .03; .065 .135; .365 .435];

% Processed examples: group, animalID, processed fileID, start minute, hemisphere, context.
% Final manually selected processed examples (file-relative minutes).
cfg.examples = {
    'NEACh',   'NEAChGi002', '231018_13_55_01', 4, 'Both', 'Stim';
    'NEACh',   'NEAChGi002', '231018_17_11_13', 38, 'Both', 'Sleep';
    'NEAChM',  'NEAChM003',  '231121_11_51_18',  5, 'Both', 'Stim';
    'NEAChM',  'NEAChM003',  '231121_15_07_34', 22, 'Both', 'Sleep';
    'CaMKIIa', 'NEACh077',   '260310_12_36_44', 15, 'LH',   'Stim';
    'CaMKIIa', 'NEACh077',   '260310_15_54_27', 42, 'LH',   'Sleep';
    'GFP',     'NEACh090',   '260722_10_38_35', 15, 'LH',   'Stim';
    'GFP',     'NEACh090',   '260722_16_11_59', 42, 'LH',   'Sleep';
};
% Daily screening defaults to functional and mutant NE/ACh cohorts.
cfg.screeningCohorts = {'NEACh','NEAChM'};
cfg.exampleLowpassHz = 1; % display filter, same for P and Z; 0 = off
% Independent native-clock raw examples:
% group, animalID, corresponding processed fileID, RAW start minute,
% hemisphere, context, exact FiberData MAT file path.
% Processed fileID establishes recording identity only, NOT a time mapping.
cfg.rawExamples = cell(0,7);
cfg.rawMaxPoints = 40000; % display-only min/max reduction; Inf retains every sample
cfg.rawColumn = 2; % F465 in original Raw_LH/Raw_RH matrices
% Optional override for existing full feature caches, e.g.
% cfg.featureFiles.GFP = 'D:\GFP\AnalysisResults.mat';
cfg.featureFiles = struct();
cfg.calculateMissingBehavior = true; % use original calculator on missing conditions only
cfg.behaviorREMPolicy = 'legacy'; % legacy LH early/RH late; 'late' or 'early' for both calcium/GFP sides
cfg.plot.showSleepTZeroLine = true;
cfg.plot.showSleepBars = true;
% Spectral module: condition order Rest,NREM,REM,Alert,Asleep,All,Stim.
cfg.spectral.duration=[10 30 60 900 900 900 900];
cfg.spectral.oldTapers=[5 9;3 5;3 5;5 9;5 9;5 9;5 9];
cfg.spectral.newTapers=[1.5 2;1.5 2;2 3;2 3;2 3;2 3;2 3];
cfg.spectral.alertSec=720;
cfg.spectral.asleepSec=480;
cfg.spectral.includeRest=true; % strict ProcData quiet-awake proxy, not legacy RestData
cfg.spectral.bands=[.015 .025;.095 .105;.30 .40];

% Behavior-matched segment inventory (independent of legacy spectral cache).
cfg.availability.endpointToleranceSamples=2; % allow only small endpoint discrepancies
cfg.availability.durations=[30 60 120 180 300 600 900];
cfg.availability.stimGuardSec=10; % before onset and after nominal stimulus end
cfg.availability.stimDurationSec=1;
cfg.availability.occupancyEdges=[0 .01 .05 .10 .20 .40 .60 .80 1+eps];

% Fixed behavior-matched 60-second PSD/coherence/xcorr.
cfg.matched.duration=60;
cfg.matched.whisk=[.01 .05];
cfg.matched.movement=[0 .01];
cfg.matched.tapers=[2 3;1.5 2;3 5];
cfg.matched.primary=1;
cfg.matched.fmin=.05;
cfg.matched.bands=[.05 .15;.15 .30;.30 1];
cfg.matched.maxLag=30;
cfg.matched.peakLag=5;
cfg.matched.sgOrder=3;
cfg.matched.sgFrame=31;
cfg.matched.sensitivityMin=5;
cfg.matched.repeats=100;
cfg.matched.seed=20271208;

end
