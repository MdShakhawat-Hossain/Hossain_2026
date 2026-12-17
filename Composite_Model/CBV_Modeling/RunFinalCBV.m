clear; clc;

parentFolder = 'D:\';

rebuildData = false;
runModel    = false;
makeFigures = true;

addpath(fileparts(mfilename('fullpath')));
resultDir = fullfile(parentFolder,'CombinedModel','Results', ...
    'Sequential_ZeroDelay');
resultFile = fullfile(resultDir,'CombinedCBVResults.mat');

if rebuildData
    BuildFinalCBVCache(parentFolder);
end

if runModel
    R = FitCombinedCBVZeroDelay(parentFolder,'sequential', ...
    {'CaMKIIa','NE','ACh','Pupil'},15,'residual',false,resultDir);
elseif makeFigures
    assert(isfile(resultFile), ...
        'No saved model found. Set runModel = true before making figures.');
    S = load(resultFile,'Results');
    R = S.Results;
end

if makeFigures
    assert(R.zeroDelay && strcmpi(R.cfg.fitMode,'sequential') && ...
        strcmpi(R.cfg.sequentialMethod,'residual') && ...
        R.cfg.kernelLengthSec==15 && ...
        isequal(R.cfg.sequentialOrder,{'CaMKIIa','NE','ACh','Pupil'}), ...
        'The saved results do not match the final model settings.');
    MakeFinalCBVFigures(R,fullfile(resultDir,'Final_Figures'));
end

fprintf('Final CBV workflow complete.\n');
