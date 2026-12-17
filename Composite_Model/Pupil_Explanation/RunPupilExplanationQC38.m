%% Pupil explanation from NE and ACh — 38 Good recordings
clearvars; clc;

sourceRoot  = 'D:\NEACh';
workRoot    = 'D:\NEACh\PupilExplanation_QC38';
qcFile      = fullfile(sourceRoot,'PupilTracking_ManualQC.csv');

rebuildData = true;
resumeEvents = true;  % true ONLY after completed event exports
runModel    = false;
makeFigures = false;

% Rebuild first, inspect ConditionEventCounts.csv, then enable runModel.
codeDir=fileparts(mfilename('fullpath'));
addpath(codeDir,'-begin');
assert(~strcmpi(sourceRoot,workRoot),'Working folder must differ from source folder.');
if ~isfolder(workRoot),mkdir(workRoot);end

cacheFile=fullfile(workRoot,'Data','PupilInputs_QC38.mat');
modelDir=fullfile(workRoot,'Models');
figureDir=fullfile(workRoot,'Figures');

if rebuildData
    BuildPupilQC38Data(sourceRoot,workRoot,qcFile,resumeEvents);
end

if runModel || makeFigures
    assert(isfile(cacheFile),'Missing QC38 data. Run rebuildData=true first.');
    S=load(cacheFile,'R');R=S.R;
end

if runModel
    if ~isfolder(modelDir),mkdir(modelDir);end
    P=FitPupilByCondition(R,modelDir,15);
elseif makeFigures
    modelFile=fullfile(modelDir,'PupilConditionModels.mat');
    assert(isfile(modelFile),'Missing saved QC38 pupil model. Set runModel=true.');
    S=load(modelFile,'P');P=S.P;
end

if makeFigures
    if ~isfolder(figureDir),mkdir(figureDir);end
    MakePupilExplanatoryFigures(R,P,figureDir,'Main');
    MakePupilValidationFigures(P,figureDir);
end

fprintf('\nQC38 pupil workflow complete.\n');
