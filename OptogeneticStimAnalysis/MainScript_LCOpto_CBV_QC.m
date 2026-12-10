function Output = MainScript_LCOpto_CBV_QC()
% Technical right-cortical CBV session QC for LC optostimulation.
% Run from dataset root: <root>/<animal>/CombinedImaging/.
% READ-ONLY source data. Does not change prior LC/CaMKIIa/NEACh outputs.
% Does not require genotype, histology, or a stimulation response.
root = pwd;
ids = {'NEACh061','NEACh065','NEACh066','NEACh067','NEACh075', ...
       'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080', ...
       'NEACh081','NEACh083','NEACh084','NEACh091','NEACh092'};
cfg = struct();
cfg.outputFolder = fullfile(root,'LCOpto_CBV_SessionQC_v1');
cfg.baselineWindow = [-10 -1];  % pre-LED only; exclude last 1 s
cfg.earlyBaselineWindow = [-10 -6];
cfg.lateBaselineWindow = [-5 -1];
cfg.plotWindow = [-10 15];
cfg.minBaselineFinite = 0.90;
cfg.minEventsToSummarize = 3;
cfg.medianNoiseRatioFlag = 4;   % review if session median >4x mouse median
cfg.excessSpikeFractionFlag = 0.05;
cfg.stimDuration = 5;          % used only for shading
cfg.makeFigures = true;
cfg.makePerSessionFigures = true;
Output = Analyze_LCOpto_CBV_QC(root,ids,cfg);
end
