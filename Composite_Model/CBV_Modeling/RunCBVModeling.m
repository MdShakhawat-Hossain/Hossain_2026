%% Standalone CBV modeling and paper figures. Does not run NE/ACh->pupil fitting.
clearvars;clc;
parentFolder='D:\';
refitCBVModels=false;       % Set false to regenerate figures from saved model.
rebuildCBVInputs=false;     % Reconstruct input cache from sources when refitting.
refitJointComparison=false; % Required for joint/sequential sensitivity S6.
makeMainFigures=true;
makeSupplementFigures=true;
runNumericalAudit=true;
referenceCBVResults=''; % Optional full path to an earlier separate Results .mat

addpath(fileparts(mfilename('fullpath')));
root=fullfile(parentFolder,'CombinedModel','Results');
mainDir=fullfile(root,'Sequential_K15_residual_ZeroDelay');
jointDir=fullfile(root,'Joint_K15_residual_ZeroDelay');
order={'CaMKIIa','NE','ACh','Pupil'};
if refitCBVModels
 R=FitCombinedCBVZeroDelay(parentFolder,'sequential',order,15,'residual',rebuildCBVInputs);
else
 A=load(fullfile(mainDir,'CombinedCBVResults.mat'),'Results');R=A.Results;
end
assert(R.zeroDelay && strcmpi(R.cfg.fitMode,'sequential') && strcmpi(R.cfg.sequentialMethod,'residual'),'Expected selected 15-s zero-delay sequential residual model.');
Joint=[];
if refitJointComparison
 Joint=FitCombinedCBVZeroDelay(parentFolder,'joint',order,15,'residual',false);
elseif isfile(fullfile(jointDir,'CombinedCBVResults.mat'))
 A=load(fullfile(jointDir,'CombinedCBVResults.mat'),'Results');Joint=A.Results;
end
if runNumericalAudit
 AuditCBVReproducibility(R,mainDir,referenceCBVResults);
 AuditCBVStoredPredictions(R,mainDir);
end
if makeMainFigures,MakeCBVMainFigures(R,fullfile(mainDir,'MainFigures'));end
if makeSupplementFigures,MakeCBVSupplementFigures(R,fullfile(mainDir,'SupplementFigures'),Joint);end
fprintf('CBV model and figure workflow complete: %s\n',mainDir);
