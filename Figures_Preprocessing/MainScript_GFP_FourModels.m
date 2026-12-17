function MainScript_GFP_FourModels(O)
if nargin<1,O=Preprocessing_Config();end
[O,out,done]=Preprocessing_Setup(O,3);if done,return;end
cfg=GFP_FourModel_Config();cfg.sourceRoot=O.gfpRoot;cfg.outputRoot=out;cfg.hemoModelFile=O.hemoModelFile;
prior=fullfile(O.legacyRoot,'GFP_FourModel_Final');cfg.previousRoot=prior;
if ~strcmp(O.mode,'raw')
 Preprocessing_Import(prior,out,{'Index.mat','Models.mat','HistoricalModel.mat','*.csv','Results'});
 if isfile(fullfile(out,'Index.mat'))
  Q=load(fullfile(out,'Index.mat')); index=Q.index;cacheSettings=Q.cacheSettings;
  cache=fullfile(out,'NativeCache');
  old=Q.cache; if ~isfolder(old) || strcmpi(old,cache),old=fullfile(prior,'NativeCache');end
  if isfolder(old) && ~strcmpi(old,cache),Preprocessing_Import(old,cache,{'*.mat'});end
  if isfolder(cache),save(fullfile(out,'Index.mat'),'index','cacheSettings','cache');end
 end
end
ready=isfile(fullfile(out,'Index.mat')) && isfile(fullfile(out,'Models.mat')) && isfile(fullfile(out,'MethodComparison.csv')) && isfolder(fullfile(out,'NativeCache'));
if ready
 Q=load(fullfile(out,'Index.mat'),'index'); for j=1:height(Q.index),ready=ready && isfile(fullfile(out,'NativeCache',[char(Q.index.Stem(j)) '.mat']));end
end
rebuild=strcmp(O.mode,'raw') || (~ready && strcmp(O.mode,'auto'));
assert(rebuild||ready,'Missing final four-model cache; use auto or raw');
cfg.RebuildData=rebuild;cfg.FitModels=rebuild;cfg.EvaluateModels=rebuild;cfg.MakeFigures=true;
GFP_FourModels(cfg);
end
