function cfg = SignalProcessing_Config()
% Independent manuscript signal-processing figure configuration.
cfg.sourceRoot = 'D:\GFP';
cfg.outputRoot = 'D:\SignalProcessing_Analysis';
cfg.animals = {'NEACh088','NEACh090'};
cfg.hemispheres = {{'LH'},{'LH','RH'}};
cfg.visible = 'off';
cfg.displayFs = 5; % display only; all audit statistics use native ProcData rate
cfg.sleepBinSec = 5;
cfg.stimDurationSec = 1; % nominal annotation width, not inferred duration
cfg.colors.before = [0 0.4470 0.7410];
cfg.colors.after = [100 116 139]/255;
cfg.colors.cbv = [.635 .078 .184];
cfg.colors.correction = [.85 .325 .098];
cfg.colors.sleep = [0 64 64;0 174 239;254 139 0]/255;
cfg.colors.stim = [176 0 109;36 58 155;45 45 45]/255;
end
