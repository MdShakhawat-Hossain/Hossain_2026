function Test_CC_Inventory()
% Optional synthetic smoke test; no experimental data touched.
root=tempname; mkdir(root); cleaner=onCleanup(@()rmdir(root,'s')); %#ok<NASGU>
cfg=ControlComparison_Config(); cfg.outputRoot=fullfile(root,'out');
for g=1:numel(cfg.cohorts), cfg.cohorts(g).root=fullfile(root,cfg.cohorts(g).name); end
C=cfg.cohorts(4); id=C.ids{1}; d=fullfile(C.root,id,'CombinedImaging'); mkdir(d);
Fs=30; n=900*Fs; t=(0:n-1)'/Fs;
ProcData.notes.dsFs=Fs; ProcData.notes.trialDuration_sec=900;
ProcData.data.GFP.P_ACh=sin(t); ProcData.data.GFP.P_NE=cos(t);
ProcData.data.GFP.Z_ACh=sin(t); ProcData.data.GFP.Z_NE=cos(t);
ProcData.data.CBV.P_ACh=cos(t); ProcData.data.CBV.P_NE=sin(t);
ProcData.data.stimulations=struct('LPadSol',20,'RPadSol',40,'AudSol',60,'OptoStim',[]);
ProcData.sleep.logicals.Manual=struct('awakeLogical',true(180,1),'nremLogical',false(180,1),'remLogical',false(180,1));
save(fullfile(d,[id '_20260101_12_00_00_ProcData.mat']),'ProcData');
MainScript_ControlComparison('inventory',cfg);
T=readtable(fullfile(cfg.outputRoot,'Inventory','RecordingInventory.csv')); assert(height(T)==2); assert(all(T.AwakeSec==900));
T=readtable(fullfile(cfg.outputRoot,'Inventory','RepresentativeCandidates.csv')); assert(height(T)==1); assert(T.LHFinite&&T.RHFinite);
ProcData.data.stimulations.OptoStim=100;
save(fullfile(d,[id '_20260102_12_00_00_ProcData.mat']),'ProcData');
MainScript_ControlComparison('inventory',cfg);
T=readtable(fullfile(cfg.outputRoot,'Inventory','RepresentativeCandidates.csv')); assert(height(T)==1);
fprintf('Synthetic inventory test passed.\n');
end
