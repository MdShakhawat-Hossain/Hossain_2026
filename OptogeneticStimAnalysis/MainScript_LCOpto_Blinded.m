function Results = MainScript_LCOpto_Blinded()
% BLINDED, READ-ONLY optostimulation screening: right LC / RH cortex P_NE.
% Run from the experiment root containing <mouse>/CombinedImaging.
% Does not read histology, ChR2 status, or targeting outcomes.
% Does not alter EventData, ProcData, or existing manuscript caches.
root = pwd;
% Complete 15-mouse cohort for a future fresh source extraction.
% You do NOT need to rerun extraction just to combine the existing MAT files.
ids = {'NEACh061','NEACh065','NEACh066','NEACh067','NEACh075', ...
       'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080', ...
       'NEACh081','NEACh083','NEACh084','NEACh091','NEACh092'};
out = fullfile(root,'LCOpto_Blinded_Analysis_All15_Fresh');
cfg = struct();
cfg.outputFolder = out;
cfg.stimDurationSec = 5;           % 10 Hz, 8 mW, 50% duty (metadata only)
cfg.plotEpoch = [-5 15];          % display; epoch extracted from EventData
cfg.responseWindows = struct('Pupil',[0.5 10], 'CaMKIIa',[0 5], ...
                             'CBV',[0 10], 'WhiskSpeed',[0 5], 'WhiskOccupancy',[0 5]);
cfg.baselineWindow = [-3 0];
cfg.sleepPreSec = 10;              % stable pre-event state required
cfg.sleepPostSec = 10;             % report subsequent awakening separately
cfg.minFiniteFraction = 0.80;     % technical QC only, not response amplitude QC
cfg.saveFigures = true;
cfg.saveTrialMatrices = true;
cfg.figureDPI = 300;
Results = Analyze_LCOpto_Blinded(root,ids,cfg);
end
