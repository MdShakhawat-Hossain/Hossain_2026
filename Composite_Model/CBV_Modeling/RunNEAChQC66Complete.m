function RunNEAChQC66Complete()
% One runner: filtered stim/whisk/movement + four sleep transitions +
% isolated sequential 15-model CBV sensitivity fit.
% Source root unchanged. Requires original transition ANALYZER on MATLAB path.
% Important: original transition analyzer implementation is not bundled.
% It MUST recalculate Transitions from retained session-level inputs.
codeDir=fileparts(mfilename('fullpath'));
addpath(codeDir,'-begin');
workRoot='D:\NEACh_SixSessionSensitivity';
modelRoot='D:\NEACh_QC66_Model';
camRoot='D:\CaMKIIa';
ids={'NEACh009','NEACh010','NEACh011','NEAChChR2002','NEAChGi001','NEAChGi002'};
assert(isfolder(workRoot) && isfolder(camRoot),'Missing NEACh QC66 or CaMKIIa data folder.');
assert(~strcmpi(workRoot,'D:\NEACh'),'Refusing to modify original NEACh data.');
assert(~strcmpi(modelRoot,'D:\'),'Model output root must be isolated.');
assert(exist('AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline','file')==2, ...
 'Required ORIGINAL transition extractor is not on MATLAB path.');
assert(exist('BuildCombinedModelData','file')==2 && ...
 strcmpi(which('BuildCombinedModelData'),fullfile(codeDir,'BuildCombinedModelData.m')), ...
 'QC66 BuildCombinedModelData must be first on path.');
assert(strcmpi(which('FitCombinedCBVZeroDelay_QC66'), ...
 fullfile(codeDir,'FitCombinedCBVZeroDelay_QC66.m')), ...
 'QC66 fitter not first on path.');
manifest=QC66_ValidateWorkingSet('D:\NEACh',workRoot,ids); %#ok<NASGU>
fprintf('\n=== PHASE 1/3: STIM / WHISK / MOVEMENT ===\n');
RunNEAChQC66Rebuild; % patched analyzer + exportOnly plots
fprintf('\n=== PHASE 2/3: SLEEP TRANSITIONS ===\n');
% Do not load old AnalysisResults.mat. Begin empty and explicitly recompute.
AnalysisResults=struct();
old=pwd; restore=onCleanup(@()cd(old)); %#ok<NASGU>
cd(workRoot);
for i=1:numel(ids)
 id=ids{i};
 fprintf('Recalculating transition trials from retained files: %s\n',id);
 % IMPORTANT: this is the research pipeline's pre-existing function.
 AnalysisResults=AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline( ...
     id,'n',workRoot,AnalysisResults,'false');
 assert(isfield(AnalysisResults,id) && isfield(AnalysisResults.(id),'Transitions'), ...
    'Missing recomputed Transitions for %s. STOP; no model fit.',id);
end
% Audit supplied raw trial fields; plot exporter requires this schema.
trList={'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
fieldList={'AChGFPRaw','NEGFPRaw','AChCBVRaw','NECBVRaw','PupilRaw'};
for j=1:numel(trList)
 tot=0;
 for i=1:numel(ids)
  T=AnalysisResults.(ids{i}).Transitions;
  if ~isfield(T,trList{j}),continue;end
  S=T.(trList{j});
  for k=1:numel(fieldList)
   if isfield(S,fieldList{k}) && ~isempty(S.(fieldList{k}))
    assert(size(S.(fieldList{k}),2)==1800, ...
      'Unexpected transition width %s.%s.%s',ids{i},trList{j},fieldList{k});
    tot=tot+size(S.(fieldList{k}),1);
   end
  end
 end
 assert(tot>0,'No recomputed trial rows for %s',trList{j});
 fprintf('%s: %d signal-trial rows (all five channels combined).\n',trList{j},tot);
end
% Save separately for traceable inspection, but never load earlier results.
save(fullfile(workRoot,'AnalysisResults_QC66_Transitions.mat'),'AnalysisResults','-v7.3');
cfg=struct();cfg.savePopMeanCI=true;cfg.exportOnly=true;
cfg.useMedianFilterCBV=true;cfg.useMedianFilterGFP=true;
cfg.useMedianFilterPupil=true;cfg.medFiltWin=15;
cfg.cbvMode='combined';cfg.gfpMode='both';
Fig4_FP_Transition_GRAB_withStats(workRoot,'n',filesep,AnalysisResults,ids,'NEACh','cfg',cfg);
out=fullfile(workRoot,'Summary Figures and Structures');
need={'stim_PopulationMeanCI_Awake.mat','whisk_PopulationMeanCI_Awake.mat', ...
 'movement_PopulationMeanCI_Awake.mat','NEACh_PopulationMeanCI_Transition.mat'};
for i=1:numel(need)
 p=fullfile(out,need{i});assert(isfile(p),'Missing model input: %s',p);
 fprintf('READY: %s\n',p);
end
% Enforce all four exact transition panels in fresh export.
T=load(fullfile(out,need{4}),'PopTransitionStats');
assert(isfield(T,'PopTransitionStats'),'No PopTransitionStats in transition export.');
for j=1:numel(trList)
 assert(isfield(T.PopTransitionStats.transitions,trList{j}), ...
   'Missing transition export: %s',trList{j});
end
fprintf('\n=== PHASE 3/3: QC66 ISOLATED MODEL REFIT ===\n');
assert(~strcmpi(modelRoot,'D:\') && ~strcmpi(modelRoot,workRoot));
if ~isfolder(modelRoot),mkdir(modelRoot);end
% Fitter reads QC66 exports from workRoot, original CaMKIIa from camRoot.
% ModelRoot is separate from original D:\CombinedModel.
R=FitCombinedCBVZeroDelay_QC66(modelRoot,'sequential', ...
 {'CaMKIIa','NE','ACh','Pupil'},15,'residual',true);
assert(numel(R.models)==15,'Expected 15 CBV models.');
fprintf('\nQC66 COMPLETED. New model: %s\n', ...
 fullfile(modelRoot,'CombinedModel','Results','Sequential_K15_residual_ZeroDelay'));
end
