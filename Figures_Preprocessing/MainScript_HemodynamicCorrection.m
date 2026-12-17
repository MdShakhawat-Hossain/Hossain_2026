function MainScript_HemodynamicCorrection(O)
if nargin<1,O=Preprocessing_Config();end
[O,out,done]=Preprocessing_Setup(O,2); if done,return;end
cfg=SignalProcessing_Config(); cfg.outputRoot=O.outputRoot; cfg.sourceRoot=O.gfpRoot; cfg.originalRoot=O.originalRoot; cfg.hemoModelFile=O.hemoModelFile; cfg.visible='on';
cache=fullfile(out,'SelectedGFP'); figs=fullfile(out,'Figures');
if ~strcmp(O.mode,'raw'), Preprocessing_Import(fullfile(O.legacyRoot,'HemodynamicCorrection','SelectedGFP'),cache,{'NEACh088_260720_11_37_45_LH_*.mat','NEACh088_260720_11_37_45_LH_*.fig','NEACh088_260720_11_37_45_LH_*.csv','NEACh088_260720_15_00_48_LH_*.mat','NEACh088_260720_15_00_48_LH_*.fig','NEACh088_260720_15_00_48_LH_*.csv'}); end
ready=true;
for j=1:size(cfg.examples,1)
 role=cfg.examples{j,4}; stem=strjoin(cfg.examples(j,1:3),'_');
 base=[stem '_' role '_HemodynamicCorrection']; ready=ready && isfile(fullfile(cache,[base '.fig'])); if ~contains(role,'Zoom'),ready=ready && isfile(fullfile(cache,[base '_PlotData.mat']));end
end
if strcmp(O.mode,'raw') || (~ready && strcmp(O.mode,'auto'))
 cfg.hemoDisplayLowpassHz=.5; Audit=SP_GFPFigures(cfg,'hemo');
 assert(all(startsWith(string(Audit.Status),'Completed')),'Native reconstruction failed; inspect audit');
elseif ~ready,error('Missing legacy/native cache for HemodynamicCorrection; use auto or raw');end
if ~strcmp(O.mode,'raw'), Preprocessing_Import(O.legacyRoot,out,{'SelectedGFP_hemo_Audit.csv'});end
SP_ReplotHemodynamics(cfg,cache,figs,.5);
% Historical model is also cached locally when available.
localModel=fullfile(out,'HistoricalSlowFastModel.mat');
if ~isfile(localModel) || strcmp(O.mode,'raw')
 if isfile(cfg.hemoModelFile)
  Q=load(cfg.hemoModelFile,'CBVCorrection'); CBVCorrection=Q.CBVCorrection; save(localModel,'CBVCorrection');
 elseif ~strcmp(O.mode,'raw')
  prev=fullfile(O.legacyRoot,'GFP_FourModel_Final','HistoricalModel.mat');
  if isfile(prev)
   Q=load(prev,'historical'); if isfield(Q.historical,'CBVCorrection'), CBVCorrection=Q.historical.CBVCorrection; else, CBVCorrection=Q.historical;end
   if isstruct(CBVCorrection)&&isfield(CBVCorrection,'HemoParams'),save(localModel,'CBVCorrection');end
  end
 end
end
if isfile(localModel),cfg.hemoModelFile=localModel;end
if isfolder(fullfile(O.outputRoot,'PhotobleachingCorrection','SelectedGFP')) && isfile(cfg.hemoModelFile)
 SP_SlowFastDiagnostics(cfg);
elseif ~strcmp(O.mode,'raw')
 Preprocessing_Import(fullfile(O.legacyRoot,'HemodynamicCorrection','SlowFastDiagnostics'),fullfile(out,'SlowFastDiagnostics'),{'*.mat','*.csv'});
 Preprocessing_Import(fullfile(O.legacyRoot,'HemodynamicCorrection','SlowFastDiagnostics'),figs,{'*.fig','*.pdf'});
 warning('Decomposition regenerated only when the photobleaching cache and historical model are available. Existing decomposition files, if available, were imported.');
else,warning('Slow-fast decomposition requires the photobleaching cache; run analysis 1 first.');end
end
