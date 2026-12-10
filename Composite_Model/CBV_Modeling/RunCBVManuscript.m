%% CBV-only manuscript: load validated sequential model and export figures.
% Edit ONLY parentFolder if your data live on another drive.
clearvars; clc;
parentFolder = 'D:\';
refitSequential = false;  % DO NOT change unless intentionally replacing fit.
rebuildInputCache = false;
makeMain = true;
makeSupplement = true;
runAudit = true;

addpath(fileparts(mfilename('fullpath')));
resultDir = fullfile(parentFolder,'CombinedModel','Results','Sequential_K15_residual_ZeroDelay');
if refitSequential
    R = FitCombinedCBVZeroDelay(parentFolder,'sequential',{'CaMKIIa','NE','ACh','Pupil'},15,'residual',rebuildInputCache);
else
    resultFile = fullfile(resultDir,'CombinedCBVResults.mat');
    assert(isfile(resultFile),'Saved model missing: %s',resultFile);
    S = load(resultFile,'Results'); R = S.Results;
end
assert(R.zeroDelay && strcmpi(R.cfg.fitMode,'sequential') && ...
    strcmpi(R.cfg.sequentialMethod,'residual') && R.cfg.kernelLengthSec==15, ...
    'Wrong saved model: expected sequential-residual, K15, zero delay.');
assert(isequal(R.cfg.sequentialOrder,{'CaMKIIa','NE','ACh','Pupil'}), ...
    'Saved model has different sequential fitting priority.');
figureRoot = fullfile(resultDir,'Manuscript');
if runAudit
    auditDir = fullfile(figureRoot,'Tables');
    AuditCBVStoredPredictions(R,auditDir);
    AuditCBVKernelBoundaries(R,auditDir);
end
if makeMain,MakeCBVMainFigures(R,fullfile(figureRoot,'Main'));end
if makeSupplement,MakeCBVSupplementFigures(R,fullfile(figureRoot,'Supplement'));end
fprintf('CBV figures exported to: %s\n',figureRoot);
