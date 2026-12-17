function MainScript_PhotobleachingCorrection(O)
if nargin<1,O=Preprocessing_Config();end
[O,out,done]=Preprocessing_Setup(O,1); if done,return;end
cfg=SignalProcessing_Config(); cfg.outputRoot=O.outputRoot; cfg.sourceRoot=O.gfpRoot; cfg.originalRoot=O.originalRoot; cfg.hemoModelFile=O.hemoModelFile; cfg.visible='on';
cache=fullfile(out,'SelectedGFP'); figs=fullfile(out,'Figures');
if ~strcmp(O.mode,'raw'), Preprocessing_Import(fullfile(O.legacyRoot,'PhotobleachingCorrection','SelectedGFP'),cache,{'NEACh088_260720_11_37_45_LH_*.mat','NEACh088_260720_11_37_45_LH_*.fig','NEACh088_260720_11_37_45_LH_*.csv','NEACh088_260720_15_00_48_LH_*.mat','NEACh088_260720_15_00_48_LH_*.fig','NEACh088_260720_15_00_48_LH_*.csv'}); end
ready=true;
for j=1:size(cfg.examples,1)
 role=cfg.examples{j,4}; stem=strjoin(cfg.examples(j,1:3),'_');
 if contains(role,'Zoom'),continue;end
 base=[stem '_' role '_Photobleaching']; ready=ready && isfile(fullfile(cache,[base '_Data.mat'])) && isfile(fullfile(cache,[base '.fig']));
end
if strcmp(O.mode,'raw') || (~ready && strcmp(O.mode,'auto'))
 cfg.hemoDisplayLowpassHz=.5; Audit=SP_GFPFigures(cfg,'bleach');
 assert(all(startsWith(string(Audit.Status),'Completed')),'Native reconstruction failed; inspect audit');
elseif ~ready,error('Missing legacy/native cache for PhotobleachingCorrection; use auto or raw');end
if ~strcmp(O.mode,'raw'), Preprocessing_Import(O.legacyRoot,out,{'SelectedGFP_bleach_Audit.csv'});end
SP_ReplotPhotobleaching(cfg,cache,figs,.5);
if ~strcmp(O.mode,'raw'),Preprocessing_Import(fullfile(O.legacyRoot,'OriginalDecayAudit'),fullfile(out,'OriginalDecayAudit'),{'*.csv','*_OriginalReplay.mat'});end
end
