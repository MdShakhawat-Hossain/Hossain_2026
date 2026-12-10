%% Standalone NE+ACh -> pupil modeling and paper figures.
clearvars;clc;
parentFolder='D:\';
rebuildPupilInputs=true;     % Re-read NEACh source exports.
refitPupilModels=true;      % Set false for figures-only rerun.
makePupilMainFigures=true;
makePupilSuppFigures=true;
makeKernelValidationFigures=true;

pupilKernelLengthSec=15;
compareDurations=true;
durations=[3 5 10 15];
minGammaSD=0;        % PRIMARY: no minimum-width floor (CBV shape/scale bounds)
peakEndMargin=0;      % PRIMARY: no additional peak-end restriction
nStarts=10;
runConstrainedReference=true;  % 0.60 s width floor/0.50 s margin: sensitivity ONLY

addpath(fileparts(mfilename('fullpath')));
root=fullfile(parentFolder,'PupilExplanation');
cacheFile=fullfile(root,'Cache','PupilExplanationInputs.mat');
resultsFolder=fullfile(root,'Results','ConditionSpecific');
if ~isfolder(resultsFolder),mkdir(resultsFolder);end
if rebuildPupilInputs
 Data=BuildPupilExplanationData(parentFolder,30);
 if ~isfolder(fileparts(cacheFile)),mkdir(fileparts(cacheFile));end
 save(cacheFile,'Data','-v7.3');
else
 S=load(cacheFile,'Data');Data=S.Data;
end
if refitPupilModels
 opts=struct('compareDurations',compareDurations,'durations',durations,'minGammaSD',minGammaSD,'peakEndMargin',peakEndMargin,'nStarts',nStarts,'runConstrainedReference',runConstrainedReference);
 P=FitPupilByCondition(Data,resultsFolder,pupilKernelLengthSec,opts);
else
 S=load(fullfile(resultsFolder,'PupilConditionModels.mat'),'P');P=S.P;
 assert(P.kernelLengthSec==pupilKernelLengthSec,'Saved pupil kernel duration mismatch.');
 assert(isfield(P,'contraPredictions') && isfield(P.sensitivity,'crossConditionR'),'Saved pupil results predate split-workflow metrics; refit pupil once.');
 assert(isfield(P,'fitMode') && contains(P.fitMode,'CBV-bounds'),'Saved pupil results have previous constrained bounds; refit pupil once.');
end
if makePupilMainFigures,MakePupilExplanatoryFigures(Data,P,fullfile(resultsFolder,'MainFigures'),'Main');end
if makePupilSuppFigures,MakePupilExplanatoryFigures(Data,P,fullfile(resultsFolder,'SupplementFigures'),'Supplement');end
if makeKernelValidationFigures,MakePupilValidationFigures(P,fullfile(resultsFolder,'KernelValidationFigures'));end
fprintf('Independent NE+ACh pupil workflow complete: %s\n',resultsFolder);
