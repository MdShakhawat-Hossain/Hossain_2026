%% TrainingData_sorting.m
% Run from ROOT folder (contains AnimalID folders)
% Copies *_TrainingData.mat from AnimalID\CombinedImaging\** into ROOT\SleepStats (flat)
% Flags whether each file should be included based on ProcData.flags.stim.eventTime
% Saves: SleepStats_FileIndex.mat + .csv + per-animal summary

clear; close all; clc;

%% ---------- USER INPUT ----------
% animalIDs = {'NEACh001','NEACh007','NEACh008','NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002','NEACh062','NEACh073','NEACh074'}; 
animalIDs = {'NEACh057','NEACh059','NEACh060','NEACh061','NEACh065','NEACh066','NEACh067','NEACh075','NEACh086','NEACh087'};  

combinedImagingFolderName = 'CombinedImaging';
sleepStatsFolderName      = 'SleepStats';

% If ProcData missing for a session:
% true  -> exclude that TrainingData from final stats
% false -> include it
excludeIfProcMissing = true;
%% --------------------------------

rootDir = pwd;
sleepStatsDir = fullfile(rootDir, sleepStatsFolderName);
if ~exist(sleepStatsDir, 'dir')
    mkdir(sleepStatsDir);
end

if isempty(animalIDs)
    error('animalIDs is empty. Paste your AnimalIDs into the cell array at the top.');
end

% ---- IMPORTANT FIX ----
% Build rows in a struct array (not a table that grows row-by-row).
% This eliminates the MATLAB warning about partially assigned table rows.
rows = struct( ...
    'AnimalID',          {}, ...
    'TrainingDataSrc',   {}, ...
    'TrainingDataDest',  {}, ...
    'ProcDataSrc',       {}, ...
    'HasProcData',       {}, ...
    'HasStim',           {}, ...
    'IncludeForStats',   {}, ...
    'SessionFolder',     {}, ...
    'SessionPrefix',     {}, ...
    'FileDateNum',       {} );

r = 0;

for a = 1:numel(animalIDs)
    animalID = string(animalIDs{a});
    animalCIDir = fullfile(rootDir, animalID, combinedImagingFolderName);

    if ~exist(animalCIDir,'dir')
        warning('Missing folder: %s (skipping %s)', animalCIDir, animalID);
        continue;
    end

    tdList = dir(fullfile(animalCIDir, '**', '*_TrainingData.mat'));
    fprintf('%s: found %d TrainingData files\n', animalID, numel(tdList));

    for i = 1:numel(tdList)
        tdSrc = fullfile(tdList(i).folder, tdList(i).name);

        % TrainingData prefix used to match ProcData
        prefix = erase(tdList(i).name, "_TrainingData.mat");

        % ProcData expected in SAME session folder
        pdSrc = fullfile(tdList(i).folder, prefix + "_ProcData.mat");
        hasProc = exist(pdSrc,'file') == 2;

        if hasProc
            hasStim = procHasStim_EventTime(pdSrc);
            includeForStats = ~hasStim;
        else
            hasStim = NaN; % unknown
            includeForStats = ~excludeIfProcMissing;
        end

        % Copy TrainingData to SleepStats (NO extra AnimalID prefix)
        destName = makeUniqueDestName(sleepStatsDir, tdList(i).name);
        tdDest   = fullfile(sleepStatsDir, destName);
        copyfile(tdSrc, tdDest);

        % Append row to struct array
        r = r + 1;
        rows(r).AnimalID         = animalID;
        rows(r).TrainingDataSrc  = string(tdSrc);
        rows(r).TrainingDataDest = string(tdDest);
        rows(r).ProcDataSrc      = string(pdSrc);
        rows(r).HasProcData      = hasProc;
        rows(r).HasStim          = hasStim;
        rows(r).IncludeForStats  = includeForStats;
        rows(r).SessionFolder    = string(tdList(i).folder);
        rows(r).SessionPrefix    = string(prefix);
        rows(r).FileDateNum      = tdList(i).datenum;
    end
end

% Convert to table once (no row-growth warning)
if isempty(rows)
    warning('No TrainingData files found/copied. Index table is empty.');
    Index = table();
else
    Index = struct2table(rows);

    % Sort for readability
    Index = sortrows(Index, {'AnimalID','FileDateNum','SessionPrefix'});
end

% Save index + summaries
save(fullfile(sleepStatsDir,'SleepStats_FileIndex.mat'), 'Index');
writetable(Index, fullfile(sleepStatsDir,'SleepStats_FileIndex.csv'));

if ~isempty(Index)
    Summary = groupsummary(Index, "AnimalID", "sum", ["IncludeForStats","HasProcData"]);
else
    Summary = table();
end
writetable(Summary, fullfile(sleepStatsDir,'SleepStats_SummaryByAnimal.csv'));

fprintf('\nDONE.\nCopied TrainingData into:\n  %s\nSaved index:\n  %s\n  %s\n', ...
    sleepStatsDir, ...
    fullfile(sleepStatsDir,'SleepStats_FileIndex.mat'), ...
    fullfile(sleepStatsDir,'SleepStats_FileIndex.csv'));

%% ================= Helper functions =================

function hasStim = procHasStim_EventTime(procFile)
% EXACT rule:
% Stim exists iff ProcData.flags.stim.eventTime exists AND is non-empty
    hasStim = false;

    try
        S = load(procFile);
    catch
        warning('Could not load %s -> treating as stim-present (exclude)', procFile);
        hasStim = true;
        return;
    end

    % Get ProcData struct reliably
    if isfield(S,'ProcData')
        ProcData = S.ProcData;
    else
        f = fieldnames(S);
        ProcData = S.(f{1});
    end

    if isfield(ProcData,'flags') && ...
       isfield(ProcData.flags,'stim') && ...
       isfield(ProcData.flags.stim,'eventTime') && ...
       ~isempty(ProcData.flags.stim.eventTime)
        hasStim = true;
    end
end

function destName = makeUniqueDestName(destDir, originalName)
% Keep original filename. If collision, append _vN before extension.
    destName = originalName;

    if ~exist(fullfile(destDir, destName), 'file')
        return;
    end

    [~, base, ext] = fileparts(originalName);
    for k = 2:9999
        candidate = sprintf('%s_v%d%s', base, k, ext);
        if ~exist(fullfile(destDir, candidate), 'file')
            destName = candidate;
            return;
        end
    end
    error('Could not create unique filename for %s', originalName);
end
