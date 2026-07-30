function Run_AnalyzeAndPlot(mouseIDs, varargin)
% Run analysis and/or plotting for Stim, Whisk, Movement, OptoStim categories.
% - Root folder is pwd (project root that contains each AnimalID folder)
% - Skips re-running if results already exist (unless rerunAll=true)
% - plotOnly=true skips all analysis and only plots existing results
%
% Usage:
%   Run_AnalyzeAndPlot({'NEACh056','NEACh059','NEACh065','NEACh066'}, ...
%       'rerunAll', false, ...
%       'plotOnly', false, ...
%       'doStim', true, ...
%       'doWhisk', true, ...
%       'doMovement', true, ...
%       'doOpto', true, ...
%       'poolAcrossMice', true);

% ---- Options
p = inputParser;
addParameter(p,'rerunAll',false,@islogical);
addParameter(p,'plotOnly',false,@islogical);
addParameter(p,'doStim',true,@islogical);
addParameter(p,'doWhisk',true,@islogical);
addParameter(p,'doMovement',true,@islogical);
addParameter(p,'doOpto',true,@islogical);
addParameter(p,'poolAcrossMice',true,@islogical);
addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));  % optional, if your analyzers use it
parse(p,varargin{:});

rerunAll       = p.Results.rerunAll;
plotOnly       = p.Results.plotOnly;
doStim         = p.Results.doStim;
doWhisk        = p.Results.doWhisk;
doMovement     = p.Results.doMovement;
doOpto         = p.Results.doOpto;
poolAcrossMice = p.Results.poolAcrossMice;
% saveFigs     = char(p.Results.saveFigs);  % available if analyzers accept it

rootFolder = pwd;
fprintf('\nRoot folder: %s\n', rootFolder);

% ---------- ANALYSIS ----------
if ~plotOnly
    for m = 1:numel(mouseIDs)
        animalID    = mouseIDs{m};
        combinedDir = fullfile(rootFolder, animalID, 'CombinedImaging');

        fprintf('\n=== [%s] ===\n', animalID);
        if ~isfolder(combinedDir)
            fprintf('  ✗ Missing directory: %s\n', combinedDir);
            continue;
        end

        % ----- STIM (LPadSol / RPadSol / AudSol only) -----
        if doStim
            stimMat = fullfile(combinedDir, 'Stim_results.mat');
            if rerunAll || ~isfile(stimMat)
                safeCall(@() Analyze_Stim_Save(animalID, combinedDir), 'Analyze_Stim_Save', animalID);
            else
                fprintf('  ✓ Stim_results.mat exists — skipping (use rerunAll=true to force)\n');
            end
        end

        % ----- WHISK -----
        if doWhisk
            whiskMat = fullfile(combinedDir, 'Whisk_results.mat');
            if rerunAll || ~isfile(whiskMat)
                safeCall(@() Analyze_Whisk_Save(animalID, combinedDir), 'Analyze_Whisk_Save', animalID);
            else
                fprintf('  ✓ Whisk_results.mat exists — skipping (use rerunAll=true to force)\n');
            end
        end

        % ----- MOVEMENT -----
        if doMovement
            moveMat = fullfile(combinedDir, 'Movement_results.mat');
            if rerunAll || ~isfile(moveMat)
                safeCall(@() Analyze_Movement_Save(animalID, combinedDir), 'Analyze_Movement_Save', animalID);
            else
                fprintf('  ✓ Movement_results.mat exists — skipping (use rerunAll=true to force)\n');
            end
        end

        % ----- OPTO (All + 4 categories) -----
        if doOpto
            optoMat = fullfile(combinedDir, 'OptoStim_results.mat');
            if rerunAll || ~isfile(optoMat)
                % Analyzer should save: AllOptostim, PreActive, PreInactive, InactiveToActive, Inactive
                safeCall(@() Analyze_OptoStim_Save(animalID, combinedDir, 'categorize', true), ...
                         'Analyze_OptoStim_Save', animalID);
            else
                fprintf('  ✓ OptoStim_results.mat exists — skipping (use rerunAll=true to force)\n');
            end
        end
    end
end

% ---------- PLOTTING ----------
if doStim
    try
        Plot_StimResults_Separated(mouseIDs, rootFolder, 'poolAcrossMice', poolAcrossMice);
    catch ME
        warnPlot('Plot_StimResults_Separated', ME);
    end
end

if doWhisk
    try
        Plot_WhiskResults(mouseIDs, rootFolder, 'poolAcrossMice', poolAcrossMice);
    catch ME
        warnPlot('Plot_WhiskResults', ME);
    end
end

if doMovement
    try
        Plot_MovementResults(mouseIDs, rootFolder, 'poolAcrossMice', poolAcrossMice);
    catch ME
        warnPlot('Plot_MovementResults', ME);
    end
end

if doOpto
    try
        Plot_OptoResults(mouseIDs, rootFolder, 'poolAcrossMice', poolAcrossMice);
    catch ME
        warnPlot('Plot_OptoResults', ME);
    end
end

fprintf('\nDone.\n');

% -------- local helpers ----------
function safeCall(fh, name, id)
    try
        fprintf('  ▶ %s for %s ...\n', name, id);
        fh();  % no cd; analyzers get combinedDir directly
        fprintf('  ✓ %s finished\n', name);
    catch MEi
        fprintf('  ✗ %s failed for %s: %s\n', name, id, MEi.message);
    end
end

function warnPlot(name, MEi)
    fprintf('  ✗ Plotting failed in %s: %s\n', name, MEi.message);
end
end
