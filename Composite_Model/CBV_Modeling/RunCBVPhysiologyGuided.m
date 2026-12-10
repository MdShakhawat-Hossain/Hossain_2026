%% PHYSIOLOGY-GUIDED CBV MODEL (NEW results; original untouched)
% Requires Optimization Toolbox for fitting. No pupil-explanation model.
clearvars; clc;
parentFolder = 'D:\';
referenceMat=fullfile(parentFolder,'CombinedModel','Results', ...
    'Sequential_K15_residual_ZeroDelay','CombinedCBVResults.mat');
outputFolder=fullfile(parentFolder,'CombinedModel','Results','PhysiologyGuided_K15_ZeroDelay');

% These are EDITABLE working assumptions about plausible gamma timing.
% Do not describe them as experimentally validated physiological bounds.
opt=struct();
opt.peakBounds=[0.15 8.0];   % seconds after predictor activity
opt.widthBounds=[0.35 3.5]; % gamma standard deviation, seconds
opt.maxPeakToWidth=6.0;     % prevents pathologically narrow late peaks
opt.priorFraction=0.025;    % weak preference for interior timing values
opt.starts=4;               % increase to 10 for a final repeatability check

thisFolder=fileparts(mfilename('fullpath'));addpath(thisFolder);
R=FitCBVPhysiologyGuided(referenceMat,outputFolder,opt);
AuditCBVStoredPredictions(R,fullfile(outputFolder,'Tables'));
MakeCBVMainFigures(R,fullfile(outputFolder,'Manuscript','Main'));
MakeCBVSupplementFigures(R,fullfile(outputFolder,'Manuscript','Supplement'));
fprintf('Generated model and figures in %s\n',outputFolder);
