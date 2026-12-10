function Results = MainScript_LCOpto_PupilControl()
% CaMKIIa-cohort LC optostimulation: pupil functional positive control.
% Run from same folder as Stage 2. Existing Stage 1 MAT files are READ ONLY.
root = pwd;
cfg = struct();
cfg.inputMAT = {fullfile(root,'LCOpto_Blinded_Analysis_All15','LCOpto_BlindedResults.mat')};
cfg.outputDir = fullfile(root,'LCOpto_Pupil_PositiveControl');
cfg.controlIDs = {'NEACh067','NEACh075','NEACh078','NEACh079'};
cfg.experimentalIDs = {'NEACh061','NEACh065','NEACh066','NEACh076','NEACh077', ...
    'NEACh080','NEACh081','NEACh083','NEACh084','NEACh091','NEACh092'};
cfg.baseline = [-3 0];
cfg.pupilWindow = [0.5 10];
cfg.minFiniteFraction = 0.8;
cfg.minEvents = 3;
% WhiskOccupancy is interpreted as the fraction of the baseline window whisking.
% Review these thresholds against your whisking acquisition/processing method.
cfg.quietOccupancyMax = 0.10;
cfg.activeOccupancyMin = 0.30;
cfg.minWhiskFraction = 0.8;
cfg.makeFigures = true;
Results = Analyze_LCOpto_PupilControl(cfg);
end
