%% Compare old sequential, current sequential and joint CBV kernels.
% Standalone comparison caller; does not fit any pupil-explanation models.
% Keep this file in the SAME folder as FitCombinedCBVZeroDelay.m.
clearvars; clc;
parentFolder='D:\';
oldSequentialResults=''; % Optional ABSOLUTE path to archived CombinedCBVResults.mat
oldZeroDelayCSV='';      % Optional path to historical TrainingComparison.csv
runJointFit=true;       % true fits JOINT only, never changes sequential result
rebuildInputs=false;    % MUST remain false for fixed-data comparison

addpath(fileparts(mfilename('fullpath')));
root=fullfile(parentFolder,'CombinedModel','Results');
seqFile=fullfile(root,'Sequential_K15_residual_ZeroDelay','CombinedCBVResults.mat');
jointFile=fullfile(root,'Joint_K15_residual_ZeroDelay','CombinedCBVResults.mat');
out=fullfile(root,'CBV_ThreeWay_Comparison_K15');
assert(isfile(seqFile),'Current sequential model not found: %s',seqFile);
s=load(seqFile,'Results');Sequential=s.Results;
assert(Sequential.zeroDelay && Sequential.cfg.kernelLengthSec==15 && ...
    strcmpi(Sequential.cfg.fitMode,'sequential') && ...
    strcmpi(Sequential.cfg.sequentialMethod,'residual'),'Unexpected sequential model');
assert(~rebuildInputs,'Input rebuilding is prohibited for this comparison.');
if runJointFit
    fprintf('JOINT ONLY fit: fixed cached data, 15-s gamma kernels, zero delay.\n');
    Joint=FitCombinedCBVZeroDelay(parentFolder,'joint', ...
        {'CaMKIIa','NE','ACh','Pupil'},15,'residual',false);
else
    assert(isfile(jointFile),'Joint saved result missing: %s',jointFile);
    s=load(jointFile,'Results');Joint=s.Results;
end
Old=[];
if ~isempty(oldSequentialResults)
    assert(isfile(oldSequentialResults),'Archived model not found: %s',oldSequentialResults);
    s=load(oldSequentialResults,'Results');Old=s.Results;
end
if isempty(oldZeroDelayCSV)
    candidates={fullfile(parentFolder,'TrainingComparison.csv'), ...
        fullfile(root,'TrainingComparison.csv')};
    for i=1:numel(candidates)
        if isfile(candidates{i}),oldZeroDelayCSV=candidates{i};break;end
    end
end
CompareCBVThreeWay(Old,Sequential,Joint,out,oldZeroDelayCSV);
fprintf('\nComparison files: %s\n',out);
