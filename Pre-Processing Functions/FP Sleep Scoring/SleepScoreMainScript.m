function SleepScoreMainScript(opts)
%SLEEPSCOREMAINSCRIPT  End-to-end manual sleep scoring pipeline for a dataset.
%
%   SleepScoreMainScript() runs the standard pipeline in the current folder:
%     1) Loads *RestingBaselines.mat*
%     2) Finds all *_ProcData.mat files and derives NBins from the first file
%     3) Adds sleep parameters per file
%     4) Builds feature tables for scoring (ModelData)
%     5) Launches manual scoring to create TrainingData
%     6) Updates TrainingData after any parameter changes
%     7) Predicts behavior events (Manual model) and applies sleep logicals
%     8) Builds SleepData.mat
%     9) Exports per-file sleep figures (unilateral by default)
%
%   SleepScoreMainScript(OPT) allows overriding defaults via fields in a struct:
%       OPT.BaselineType      - char/string, default: 'manualSelection'
%       OPT.BinSizeSeconds    - scalar, seconds per bin, default: 5
%       OPT.TrialFolder       - folder with *_ProcData.mat (default: pwd)
%       OPT.BaselineFolder    - folder with *_RestingBaselines.mat (default: pwd)
%       OPT.SaveFigures       - 'y' or 'n' (default: 'y')
%       OPT.BilateralECoG     - 'y' or 'n' (default: 'n')  % figure flavor only
%       OPT.ModelNames        - cellstr, default: {'Manual'}
%       OPT.NREM_MinDur_s     - scalar, default: 30
%       OPT.REM_MinDur_s      - scalar, default: 60
%
%   I/O CONTRACT
%     INPUT FILES (expected in BaselineFolder / TrialFolder):
%       - *_RestingBaselines.mat
%       - *_ProcData.mat               (one or more)
%       - *_ModelData.mat              (will be (re)generated)
%     OUTPUT FILES:
%       - *_TrainingData.mat           (one per ProcData file)
%       - <animalID>_SleepData.mat     (summary container)
%       - Sleep score figures (PDF/FIG) per file
%
%   DEPENDENCIES (must be on MATLAB path)
%       AddSleepParameters_FP_GRABNE_SingleFiber
%       CreateModelDataSet_FP_GRABNE_SingleFiber
%       CreateTrainingDataSet_SleepScore
%       UpdateTrainingDataSets_FP
%       GetAnimalID
%       PredictBehaviorEvents_FP_GRABNE
%       ApplySleepLogical_FP
%       CreateSleepData_FP_GRABNE_Auto
%       Generate_Sleep_Figures
%       Generate_Sleep_Figures_Bilateral
%
%   EXAMPLE
%       opts = struct( ...
%           'BaselineType',   'manualSelection', ...
%           'BinSizeSeconds', 5, ...
%           'SaveFigures',    'y', ...
%           'BilateralECoG',  'n');
%       SleepScoreMainScript(opts);
%
%   NOTES
%       • NBins is derived from the first *_ProcData.mat using TrialDuration/BinSize.
%         A warning is shown if the duration is not an exact multiple of BinSize.
%       • The function is defensive: it checks folders, files, and sizes to avoid
%         hard-to-trace runtime errors, and restores the original working directory.
%
%   See also the individual helpers listed under DEPENDENCIES.
%
%   © <Md Shakhawat Hossain/DrewLab>, <2025>. All rights reserved.
clc; clear; close all;
%% ───────────────────────────── OPTIONS ─────────────────────────────
if nargin < 1 || isempty(opts), opts = struct; end
opts = fillDefaults(opts, struct( ...
    'BaselineType',   'manualSelection', ...
    'BinSizeSeconds', 5, ...
    'TrialFolder',    pwd, ...
    'BaselineFolder', pwd, ...
    'SaveFigures',    'y', ...
    'BilateralECoG',  'n', ...
    'ModelNames',     {{'Manual'}}, ...
    'NREM_MinDur_s',  30, ...
    'REM_MinDur_s',   60));

validateOptions(opts);

%% ───────────────────── ENV / PATH MANAGEMENT ──────────────────────
startDir = pwd;
c = onCleanup(@() safeCd(startDir));
fprintf('\nSleepScoreMainScript: starting in %s\n', startDir);

%% ────────────────── DISCOVER BASELINES & PROC FILES ────────────────
% Baselines
cd(opts.BaselineFolder);
baseFile = findSingleFile('*_RestingBaselines.mat', 'RestingBaselines.mat');
Sbase = load(baseFile);   % struct with RestingBaselines
assert(isfield(Sbase,'RestingBaselines'), 'RestingBaselines not found in %s', baseFile);
RestingBaselines = Sbase.RestingBaselines;

% ProcData files
cd(opts.TrialFolder);
procList = dir('*_ProcData.mat');
assert(~isempty(procList), 'No *_ProcData.mat files found in %s', opts.TrialFolder);
procDataFileIDs = char({procList.name}');

% Derive NBins from the FIRST file
tmp = load(procDataFileIDs(1,:));
trialDur = getfield_if_exists(tmp,'ProcData','notes','trialDuration_sec'); %#ok<GFLD>
assert(~isempty(trialDur) && isnumeric(trialDur), ...
    'Could not read ProcData.notes.trialDuration_sec from %s', procDataFileIDs(1,:));

NBins = trialDur/opts.BinSizeSeconds;
if abs(NBins - round(NBins)) > 1e-6
    warning('Trial duration (%.3f s) is not a multiple of BinSize (%d s). Rounding NBins to nearest integer.', ...
        trialDur, opts.BinSizeSeconds);
end
NBins = round(NBins);

fprintf('Found %d ProcData files. BinSize=%d s → NBins=%d\n', size(procDataFileIDs,1), opts.BinSizeSeconds, NBins);

%% ─────────────── ADD PARAMETERS & BUILD FEATURE TABLES ─────────────
% Add per-file sleep parameters
AddSleepParameters(procDataFileIDs, RestingBaselines, opts.BaselineType, NBins,'forceRecompute',true);
                % AddSleepParameters(procDataFileIDs,RestingBaselines,baselineType,NBins,'forceRecompute',true)
    
% Build ModelData (features)
CreateModelDataSet_FP_GRABNE_SingleFiber(procDataFileIDs, NBins,'forceRecompute',true);
                % CreateModelDataSet_FP_GRABNE_SingleFiber(procDataFileIDs,NBins,'forceRecompute',true)
%% ─────────────────────── MANUAL TRAINING LABELS ────────────────────
% (Opens interactive GUI unless TrainingData already exists per file)
% CreateTrainingDataSet_SleepScore(procDataFileIDs, NBins);
CreateTrainingDataSet_ShowScore(procDataFileIDs, NBins);

% Reconcile TrainingData with any parameter changes
UpdateTrainingDataSets_FP(procDataFileIDs);

%% ────────────────────────── SCORING & SLEEPDATA ────────────────────
% Animal ID inferred (your helper)
animalID = GetAnimalID();

% Make sure we can still see baselines for downstream steps
cd(opts.BaselineFolder);
Sbase2 = load(baseFile); %#ok<NASGU>

% Gather ModelData files (created by previous steps)
cd(opts.TrialFolder);
modelList = dir('*_ModelData.mat');
modelDataFileIDs = char({modelList.name}');

% Predict and apply logicals per requested model(s)
SleepData = [];
for i = 1:numel(opts.ModelNames)
    modelName = opts.ModelNames{i};
    ScoringResults = PredictBehaviorEvents_FP_GRABNE( ...
        animalID, startDir, opts.BaselineFolder, modelDataFileIDs, modelName);

    ApplySleepLogical_FP(startDir, opts.TrialFolder, opts.BaselineFolder, modelName, ScoringResults);

    SleepData = CreateSleepData(startDir, opts.TrialFolder, opts.BaselineFolder, ...
        opts.NREM_MinDur_s, opts.REM_MinDur_s, modelName, SleepData);
end

% Save SleepData
cd(opts.BaselineFolder);
save([animalID '_SleepData.mat'], 'SleepData');
fprintf('Saved %s\n', fullfile(opts.BaselineFolder, [animalID '_SleepData.mat']));

%% ────────────────────────── EXPORT FIGURES ─────────────────────────
cd(opts.TrialFolder);
exportSleepFigures(procDataFileIDs, opts);
% 
fprintf('\nSleepScoreMainScript: completed successfully.\n');

end

%% ===================================================================
%                              HELPERS
% ===================================================================

function opts = fillDefaults(opts, defaults)
f = fieldnames(defaults);
for k = 1:numel(f)
    if ~isfield(opts, f{k}) || isempty(opts.(f{k}))
        opts.(f{k}) = defaults.(f{k});
    end
end
end

function validateOptions(o)
validateattributes(o.BaselineType,   {'char','string'}, {'nonempty'});
validateattributes(o.BinSizeSeconds, {'numeric'}, {'scalar','finite','positive'});
validateattributes(o.TrialFolder,    {'char','string'}, {'nonempty'});
validateattributes(o.BaselineFolder, {'char','string'}, {'nonempty'});
assert(ischar(o.SaveFigures) || isstring(o.SaveFigures), 'SaveFigures must be ''y'' or ''n''.');
assert(any(strcmpi(o.SaveFigures, {'y','n'})), 'SaveFigures must be ''y'' or ''n''.');
assert(any(strcmpi(o.BilateralECoG, {'y','n'})), 'BilateralECoG must be ''y'' or ''n''.');
if ~iscell(o.ModelNames), o.ModelNames = {o.ModelNames}; end
end

function safeCd(target)
try
    cd(target);
catch
    % last resort: ignore if session closed
end
end

function fname = findSingleFile(pattern, humanName)
d = dir(pattern);
assert(~isempty(d), 'Could not find %s (pattern: %s) in %s', humanName, pattern, pwd);
assert(numel(d) == 1, 'Expected exactly one %s; found %d matches.', humanName, numel(d));
fname = d(1).name;
end

function val = getfield_if_exists(S, varargin)
% safe nested get: getfield_if_exists(S,'a','b','c') => S.a.b.c or []
val = [];
try
    tmp = S;
    for k = 1:numel(varargin)
        key = varargin{k};
        if isfield(tmp, key)
            tmp = tmp.(key);
        else
            return
        end
    end
    val = tmp;
catch
    val = [];
end
end

function exportSleepFigures(procDataFileIDs, opts)
% Generate per-file sleep scoring figures (unilateral or bilateral)
assert(~isempty(procDataFileIDs), 'No ProcData files provided to exportSleepFigures.');

isBilateral = strcmpi(opts.BilateralECoG, 'y');
saveFigs    = lower(opts.SaveFigures);

for i = 1:size(procDataFileIDs,1)
    procDataID = strtrim(procDataFileIDs(i,:));
    if ~isfile(procDataID)
        warning('File missing (skipping figure): %s', procDataID);
        continue
    end
    fprintf('Generating sleep score figure for %s ...\n', procDataID);
    try
        if isBilateral
            % returns [~,~,~,~,~,~,~] — keep call signature identical to your API
            [~,~,~,~,~,~,~] = Generate_Sleep_Figures_Bilateral(procDataID, saveFigs); %#ok<ASGLU>
        else
            [~,~,~,~,~,~,~] = Generate_Sleep_Figures(procDataID, saveFigs);           %#ok<ASGLU>
        end
    catch ME
        warning('Figure generation failed for %s: %s', procDataID, ME.message);
    end
end

fprintf('Figure export complete (mode: %s, save=%s).\n', ...
    tern(isBilateral,'bilateral','unilateral'), saveFigs);
end

function out = tern(cond, a, b), if cond, out = a; else, out = b; end, end
