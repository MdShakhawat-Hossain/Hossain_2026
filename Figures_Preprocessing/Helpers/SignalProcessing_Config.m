function cfg = SignalProcessing_Config()
% Independent manuscript signal-processing figure configuration.
cfg.sourceRoot = 'D:\GFP';
cfg.originalRoot = 'I:\GFP\NEACh088\NEACh088-260720\Sleep_GRABNE-260720-114345';
cfg.rawDurationMin = 61;
cfg.processedDurationMin = 52;
cfg.displayLowpassHz = 0.2;
cfg.displayFilterOrder = 3;
cfg.hemoDisplayLowpassHz = 0.1; % display only for representative hemodynamic traces
cfg.hemoDisplayFilterOrder = 3;
cfg.outputRoot = 'D:\SignalProcessing_Analysis_Final';
cfg.trimStartSec=270; cfg.trimEndSec=270;
cfg.hemoModelFile='C:\Users\mfh5734\OneDrive - The Pennsylvania State University\Science_Research\FiberPhotometry_SleepAnalysis\CBV_Correction_Data\CBVCorrection_AverageModel_SlowFast.mat';
cfg.animals = {'NEACh088','NEACh090','NEACh015','NEACh089'};
cfg.hemispheres = {{'LH'},{'LH','RH'},{'LH','RH'},{'LH','RH'}};
cfg.visible = 'off';
cfg.displayFs = 10; % full recording plots only
cfg.displayFsZoom = 30; % zoomed recording plots only
cfg.sleepBinSec = 5;
cfg.stimDurationSec = 1; % nominal annotation width, not inferred duration
cfg.colors.before = [0 0.4470 0.7410];
cfg.colors.after = [0.4660 0.6740 0.1880]; % corrected GFP: green
cfg.colors.beforeLight = [0.35 0.65 0.90];
cfg.colors.cbv = [.635 .078 .184];
cfg.colors.correction = [.25 .25 .25];
cfg.colors.sleep = [0 64 64;0 174 239;254 139 0]/255;
cfg.colors.stim = [176 0 109;36 58 155;45 45 45]/255;
% Final GFP examples: minutes on processed clock, Inf = entire recording.
cfg.examples = {'NEACh088','260720_11_37_45','LH','Stim',[0 Inf]; ...
                'NEACh088','260720_11_37_45','LH','StimZoom',[15 25]; ...
                'NEACh088','260720_15_00_48','LH','Sleep',[0 Inf]; ...
                'NEACh088','260720_15_00_48','LH','SleepZoom',[25 35]};
cfg.hemoLagSec = 30;
cfg.hemoLagDisplaySec = 30; % compact representative display only
cfg.densityBins = 80;
% Density limits use the complete cleaned signal range, no percentile exclusion.
% Optional original baseline exports, in an independent output folder.
% Optional *_PreparedInput.mat contains PreparedF465 and Fs on full native grid.
cfg.baselineInputDir = fullfile(cfg.outputRoot,'PhotobleachingCorrection','OriginalBaselineInputs');
% Original frontPadAndFilter setting confirmed by supplied source.
% Replacement preserves length; does not trim the original recording clock.
cfg.frontTransientSec = 15;
cfg.frontTransientMethod = 'nextblock'; % 'nextblock', 'nextsample', or 'none'
cfg.photobleachDisplaySkipSec = 15; % omit initial samples from ALL native photobleaching figure panels; reset display time

end
