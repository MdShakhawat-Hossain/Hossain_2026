function cfg=GFP_FourModel_Config()
% Native FiberData sources and independent outputs.
cfg.sourceRoot='D:\GFP';
cfg.previousRoot='D:\SignalProcessing_Analysis\GFP_FourModel_Final';
cfg.outputRoot='D:\SignalProcessing_Analysis_Final\GFP_FourModel_Comparison';
cfg.hemoModelFile='C:\Users\mfh5734\OneDrive - The Pennsylvania State University\Science_Research\FiberPhotometry_SleepAnalysis\CBV_Correction_Data\CBVCorrection_AverageModel_SlowFast.mat';
cfg.animals={'NEACh088','NEACh090','NEACh015','NEACh089'};
cfg.hemispheres={{'LH'},{'LH','RH'},{'LH','RH'},{'LH','RH'}};
cfg.trimStartSec=270; cfg.trimEndSec=270;
cfg.fitFs=30; cfg.histogramBins=100; cfg.slowWinSec=1;
cfg.readBehavior=true; cfg.sleepBinSec=5; cfg.stimDurationSec=1;
% Display-only settings; never used to fit or apply the models.
cfg.visible='on'; cfg.compareDisplayHz=.5;
cfg.displayFs=10; cfg.displayFsZoom=30;
cfg.hemoLagSec=30; cfg.densityBins=80;
cfg.colors.before=[0 .4470 .7410];
cfg.colors.after=[.4660 .6740 .1880];
cfg.colors.cbv=[.635 .078 .184];
cfg.colors.correction=[.25 .25 .25];
cfg.colors.sleep=[0 64 64;0 174 239;254 139 0]/255;
cfg.colors.stim=[176 0 109;36 58 155;45 45 45]/255;
cfg.examples={'NEACh088','260720_11_37_45','LH','Stim',[0 Inf]; ...
    'NEACh088','260720_11_37_45','LH','StimZoom',[15 25]; ...
    'NEACh088','260720_15_00_48','LH','Sleep',[0 Inf]; ...
    'NEACh088','260720_15_00_48','LH','SleepZoom',[25 35]};
cfg.RebuildData=false; cfg.FitModels=false;
cfg.EvaluateModels=false; cfg.MakeFigures=true;
end
