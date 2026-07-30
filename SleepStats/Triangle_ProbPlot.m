%% Ternary_ActualTime_PerAnimal_And_PerDay_ProgressPurple_ExcludeFirstHour_SelectedMice.m
% Three clean ternary plots (corner labels only), EXCLUDING the first hour of each day,
% using the SAME selection logic as your SleepProb_Plot.m:
%   - Day reference = TRUE first file start time (even if later dropped)
%   - dropFirstFileOfDay = true  -> removes the first session file entirely
%   - keep last N files after dropping first
%
% Panels:
%   (1) Per-animal average (each point = one animal; totals across selected time only)
%   (2) Per-day average   (each point = one animal-day; totals across selected time only)
%   (3) Per-day average with within-animal day progression in purple (light->dark)
%
% NEW:
%   - Run on selected mice (include/exclude by AnimalID)
%
% Run from SleepStats folder (SleepStats_FileIndex.mat must exist)

clear; close all; clc;

%% ================= USER SETTINGS =================
binSec = 5;                 % sleep-score bin duration (seconds)

% Exclude first hour of day using your SleepProb logic:
dropFirstFileOfDay  = true; % remove the first session file entirely (this is your "exclude 1st hr")
useLastNFilesPerDay = 3;    % keep last N files AFTER dropping first

minTotalMin_animal = 10;    % exclude animals with < this many minutes total (after exclusion)
minTotalMin_day    = 5;     % exclude animal-days with < this many minutes total (after exclusion)

% Dominant-state colors (plots 1 & 2)
colAwake = [0 0 0];         % black
colNREM  = [0 0.75 0.90];   % cyan-blue
colREM   = [1 0 0];         % red

% Purple gradient for progression plot (plot 3)
purpleLight = [0.86 0.78 0.95];  % lighter purple
purpleDark  = [0.35 0.00 0.55];  % darker purple

% Marker appearance
alphaVal   = 0.90;
sizeByTotalTime_animal = true;
sizeByTotalTime_day    = true;
baseMarkerSize_animal  = 25;
baseMarkerSize_day     = 25;

showDominantLegend = false; % optional legend in panels 1 & 2

% --- Mouse selection (NEW) ---
% "all"      -> use every AnimalID in SleepStats_FileIndex
% "include"  -> ONLY use AnimalIDs in selectedMice
% "exclude"  -> use everything EXCEPT AnimalIDs in selectedMice
mouseSelectMode = "include";   % "all" | "include" | "exclude"
selectedMice = { ...
    'NEACh007','NEACh008','NEAChGi001','NEAChGi002','NEAChChR2002'
};
%% ================================================

%% Load Index
idxFile = fullfile(pwd,'SleepStats_FileIndex.mat');
if ~exist(idxFile,'file')
    error('Missing SleepStats_FileIndex.mat');
end
S = load(idxFile);
Index = S.Index;

% Keep only existing TrainingData files
keep = false(height(Index),1);
for i = 1:height(Index)
    keep(i) = exist(Index.TrainingDataDest{i},'file')==2;
end
Index = Index(keep,:);
if isempty(Index), error('No TrainingDataDest files found.'); end

%% Parse AnimalID_YYMMDD_HH_MM_SS from filename
Index.AnimalID = strings(height(Index),1);
Index.DayKey   = strings(height(Index),1);
Index.DayNum   = nan(height(Index),1);
Index.StartSec = nan(height(Index),1);

bad = false(height(Index),1);
for i = 1:height(Index)
    [~,nm] = fileparts(Index.TrainingDataDest{i});
    nm = erase(nm,'_TrainingData');

    tok = regexp(nm,...
        '^(?<animal>.+)_(?<date>\d{6})_(?<hh>\d{2})_(?<mm>\d{2})_(?<ss>\d{2})$',...
        'names');
    if isempty(tok), bad(i)=true; continue; end

    Index.AnimalID(i) = string(tok.animal);
    Index.DayKey(i)   = string(tok.animal) + "_" + string(tok.date);
    Index.DayNum(i)   = str2double(tok.date);
    Index.StartSec(i) = str2double(tok.hh)*3600 + str2double(tok.mm)*60 + str2double(tok.ss);
end
Index(bad,:) = [];
if isempty(Index), error('No parsable filenames.'); end

%% ========= Filter by selected mice (NEW) =========
switch lower(string(mouseSelectMode))
    case "all"
        IndexUse = Index;

    case "include"
        if isempty(selectedMice)
            error('mouseSelectMode="include" but selectedMice is empty.');
        end
        selM = ismember(Index.AnimalID, string(selectedMice));
        IndexUse = Index(selM,:);

    case "exclude"
        selM = ~ismember(Index.AnimalID, string(selectedMice));
        IndexUse = Index(selM,:);

    otherwise
        error('mouseSelectMode must be "all", "include", or "exclude".');
end

if isempty(IndexUse)
    error('No files left after filtering. Check selectedMice / mouseSelectMode.');
end

animals = unique(IndexUse.AnimalID);

%% =========================
% PASS 0: Apply "exclude first hour" selection per animal-day (like SleepProb_Plot)
% Build a filtered IndexSel containing ONLY selected sessions:
%   - For each animal-day: sort by StartSec
%   - drop first file (exclude first hour block)
%   - keep last N files
%% =========================
selRows = false(height(IndexUse),1);

for a = 1:numel(animals)
    animal = animals(a);
    idxA = find(IndexUse.AnimalID == animal);
    days = unique(IndexUse.DayKey(idxA));

    for d = 1:numel(days)
        idxD_all = idxA(IndexUse.DayKey(idxA) == days(d));
        [~,ord]  = sort(IndexUse.StartSec(idxD_all));
        idxD_all = idxD_all(ord);

        if isempty(idxD_all)
            continue;
        end

        idxD = idxD_all;

        if dropFirstFileOfDay && numel(idxD) >= 1
            idxD = idxD(2:end);  % EXCLUDE FIRST HOUR via dropping first file
        end

        if numel(idxD) > useLastNFilesPerDay
            idxD = idxD(end-useLastNFilesPerDay+1:end);
        end

        if isempty(idxD)
            continue;
        end

        selRows(idxD) = true;
    end
end

IndexSel = IndexUse(selRows,:);
if isempty(IndexSel)
    error('Selection removed all sessions. Check dropFirstFileOfDay/useLastNFilesPerDay and mouse filtering.');
end

%% =========================
% PASS 1: Per-animal totals (after exclusion)
%% =========================
animals_keptCandidates = unique(IndexSel.AnimalID);

A_bins_an = zeros(numel(animals_keptCandidates),1);
N_bins_an = zeros(numel(animals_keptCandidates),1);
R_bins_an = zeros(numel(animals_keptCandidates),1);
V_bins_an = zeros(numel(animals_keptCandidates),1);

for a = 1:numel(animals_keptCandidates)
    animal = animals_keptCandidates(a);
    idxA = find(IndexSel.AnimalID == animal);

    for j = 1:numel(idxA)
        T = load(IndexSel.TrainingDataDest{idxA(j)});
        if ~isfield(T,'trainingTable') || ~ismember('behavState', T.trainingTable.Properties.VariableNames)
            continue;
        end

        st = string(T.trainingTable.behavState);
        isA = (st=="Not Sleep");
        isN = (st=="NREM Sleep");
        isR = (st=="REM Sleep");
        valid = isA | isN | isR;

        A_bins_an(a) = A_bins_an(a) + sum(isA);
        N_bins_an(a) = N_bins_an(a) + sum(isN);
        R_bins_an(a) = R_bins_an(a) + sum(isR);
        V_bins_an(a) = V_bins_an(a) + sum(valid);
    end
end

A_hr_an = A_bins_an * binSec / 3600;
N_hr_an = N_bins_an * binSec / 3600;
R_hr_an = R_bins_an * binSec / 3600;
T_hr_an = V_bins_an * binSec / 3600;

% Drop animals with too little total data
keepAnimal = (T_hr_an * 60) >= minTotalMin_animal;
animals_kept = animals_keptCandidates(keepAnimal);

A_hr_an = A_hr_an(keepAnimal);
N_hr_an = N_hr_an(keepAnimal);
R_hr_an = R_hr_an(keepAnimal);
T_hr_an = T_hr_an(keepAnimal);

if isempty(animals_kept)
    error('No animals passed minTotalMin_animal = %g minutes (after exclusion).', minTotalMin_animal);
end

% Restrict IndexSel to animals that passed minTotalMin_animal
IndexSel = IndexSel(ismember(IndexSel.AnimalID, animals_kept), :);

% Ternary coords per animal
[fA_an,fN_an,fR_an] = fractionsSafe(A_hr_an,N_hr_an,R_hr_an);
[x_an,y_an] = ternaryToXY(fA_an,fN_an,fR_an);

% Dominant color per animal (by HOURS)
C_an = dominantColor(A_hr_an,N_hr_an,R_hr_an,colAwake,colNREM,colREM);

% Marker size per animal
if sizeByTotalTime_animal
    s_an = baseMarkerSize_animal * (0.6 + 1.4*(T_hr_an / max(T_hr_an)));
else
    s_an = baseMarkerSize_animal * ones(size(T_hr_an));
end

%% ===================================
% PASS 2: Per animal-day totals (after exclusion)
%% ===================================
dayKeys = unique(IndexSel.DayKey);

DayAnimal = strings(numel(dayKeys),1);
DayKey    = strings(numel(dayKeys),1);
DayNum    = nan(numel(dayKeys),1);

A_bins_day = zeros(numel(dayKeys),1);
N_bins_day = zeros(numel(dayKeys),1);
R_bins_day = zeros(numel(dayKeys),1);
V_bins_day = zeros(numel(dayKeys),1);

for d = 1:numel(dayKeys)
    dk = dayKeys(d);
    idxD = find(IndexSel.DayKey == dk);

    if isempty(idxD)
        continue;
    end

    DayKey(d)    = dk;
    DayAnimal(d) = IndexSel.AnimalID(idxD(1));
    DayNum(d)    = IndexSel.DayNum(idxD(1));

    for j = 1:numel(idxD)
        T = load(IndexSel.TrainingDataDest{idxD(j)});
        if ~isfield(T,'trainingTable') || ~ismember('behavState', T.trainingTable.Properties.VariableNames)
            continue;
        end

        st = string(T.trainingTable.behavState);
        isA = (st=="Not Sleep");
        isN = (st=="NREM Sleep");
        isR = (st=="REM Sleep");
        valid = isA | isN | isR;

        A_bins_day(d) = A_bins_day(d) + sum(isA);
        N_bins_day(d) = N_bins_day(d) + sum(isN);
        R_bins_day(d) = R_bins_day(d) + sum(isR);
        V_bins_day(d) = V_bins_day(d) + sum(valid);
    end
end

A_hr_day = A_bins_day * binSec / 3600;
N_hr_day = N_bins_day * binSec / 3600;
R_hr_day = R_bins_day * binSec / 3600;
T_hr_day = V_bins_day * binSec / 3600;

% Keep only animal-days with enough minutes
keepDay = (T_hr_day*60) >= minTotalMin_day & strlength(DayAnimal)>0;
DayAnimal = DayAnimal(keepDay);
DayKey    = DayKey(keepDay);
DayNum    = DayNum(keepDay);

A_hr_day = A_hr_day(keepDay);
N_hr_day = N_hr_day(keepDay);
R_hr_day = R_hr_day(keepDay);
T_hr_day = T_hr_day(keepDay);

if isempty(DayKey)
    error('No animal-days passed minTotalMin_day = %g minutes (after exclusion).', minTotalMin_day);
end

% Ternary coords per day
[fA_day,fN_day,fR_day] = fractionsSafe(A_hr_day,N_hr_day,R_hr_day);
[x_day,y_day] = ternaryToXY(fA_day,fN_day,fR_day);

% Dominant color per day
C_day = dominantColor(A_hr_day,N_hr_day,R_hr_day,colAwake,colNREM,colREM);

% Marker size per day
if sizeByTotalTime_day
    s_day = baseMarkerSize_day * (0.6 + 1.4*(T_hr_day / max(T_hr_day)));
else
    s_day = baseMarkerSize_day * ones(size(T_hr_day));
end

%% ===========================================
% PASS 3: Within-animal day progression colors
%% ===========================================
C_prog = nan(numel(DayKey),3);

uniqAnimalsDays = unique(DayAnimal);
for a = 1:numel(uniqAnimalsDays)
    an = uniqAnimalsDays(a);
    idx = find(DayAnimal == an);

    [~,ord] = sort(DayNum(idx));  % earliest -> latest
    idx = idx(ord);

    nD = numel(idx);
    if nD == 1
        C_prog(idx,:) = interpColor(purpleLight, purpleDark, 1);
    else
        for k = 1:nD
            t = (k-1)/(nD-1); % 0..1
            C_prog(idx(k),:) = interpColor(purpleLight, purpleDark, t);
        end
    end
end

%% =========================
% PLOTS (2x2 with 3 panels: 221 222 223)
%% =========================
figure('Color','w');

% 221: per-animal average
ax1 = subplot(2,2,1); hold(ax1,'on');
plotTriangleFrame(ax1);
scatter(ax1, x_an, y_an, s_an, C_an, 'filled', ...
    'MarkerFaceAlpha', alphaVal, 'MarkerEdgeAlpha', 0);
cornerLabels(ax1);
axis(ax1,'equal'); axis(ax1,'off'); axis(ax1,'square');
title(ax1, sprintf('Per-animal average (exclude first hr; keep last %d)', useLastNFilesPerDay));

if showDominantLegend
    h1 = scatter(ax1,nan,nan,baseMarkerSize_animal,colAwake,'filled');
    h2 = scatter(ax1,nan,nan,baseMarkerSize_animal,colNREM,'filled');
    h3 = scatter(ax1,nan,nan,baseMarkerSize_animal,colREM,'filled');
    legend(ax1,[h1 h2 h3], {'Awake-dominant','NREM-dominant','REM-dominant'}, ...
        'Location','bestoutside'); legend(ax1,'boxoff');
end

% 222: per-day average (dominant)
ax2 = subplot(2,2,2); hold(ax2,'on');
plotTriangleFrame(ax2);
scatter(ax2, x_day, y_day, s_day, C_day, 'filled', ...
    'MarkerFaceAlpha', alphaVal, 'MarkerEdgeAlpha', 0);
cornerLabels(ax2);
axis(ax2,'equal'); axis(ax2,'off'); axis(ax2,'square');
title(ax2, 'Per-day average (dominant state)');

if showDominantLegend
    h1 = scatter(ax2,nan,nan,baseMarkerSize_day,colAwake,'filled');
    h2 = scatter(ax2,nan,nan,baseMarkerSize_day,colNREM,'filled');
    h3 = scatter(ax2,nan,nan,baseMarkerSize_day,colREM,'filled');
    legend(ax2,[h1 h2 h3], {'Awake-dominant','NREM-dominant','REM-dominant'}, ...
        'Location','bestoutside'); legend(ax2,'boxoff');
end

% 223: per-day progression (purple light->dark within each animal)
ax3 = subplot(2,2,3); hold(ax3,'on');
plotTriangleFrame(ax3);
scatter(ax3, x_day, y_day, s_day, C_prog, 'filled', ...
    'MarkerFaceAlpha', alphaVal, 'MarkerEdgeAlpha', 0);
cornerLabels(ax3);
axis(ax3,'equal'); axis(ax3,'off'); axis(ax3,'square');
title(ax3, 'Per-day progression (within-animal)');

text(ax3, 0.02, -0.08, 'Light = early day, Dark = late day (within each animal)', ...
    'Units','normalized','FontSize',10);

%% ----- Save figure as vector PDF (painters) -----
set(gcf,'Renderer','painters');
set(gcf,'PaperPositionMode','auto');

outDir = fullfile(pwd,'Figures');
if ~exist(outDir,'dir')
    mkdir(outDir);
end

outName = fullfile(outDir,'Triangle_SleepAwake.pdf');
% Note: gca is the last axis (ax3); keep as in your original:
set(gca,'LooseInset',max(get(gca,'TightInset'), 0.02));
print(gcf, outName, '-dpdf', '-painters');
close all

%% ================= FUNCTIONS =================

function [fA,fN,fR] = fractionsSafe(A_hr,N_hr,R_hr)
    Ssum = A_hr + N_hr + R_hr;
    Ssum(Ssum==0) = NaN;
    fA = A_hr ./ Ssum;
    fN = N_hr ./ Ssum;
    fR = R_hr ./ Ssum;
end

function [x,y] = ternaryToXY(fA,fN,fR)
    x = fN + 0.5*fR;
    y = (sqrt(3)/2) * fR;
end

function C = dominantColor(A_hr,N_hr,R_hr,colAwake,colNREM,colREM)
    [~,dom] = max([A_hr N_hr R_hr],[],2);
    C = zeros(numel(dom),3);
    C(dom==1,:) = repmat(colAwake, sum(dom==1), 1);
    C(dom==2,:) = repmat(colNREM,  sum(dom==2), 1);
    C(dom==3,:) = repmat(colREM,   sum(dom==3), 1);
end

function plotTriangleFrame(ax)
    V = [0 0; 1 0; 0.5 sqrt(3)/2; 0 0];
    plot(ax, V(:,1), V(:,2), 'k-', 'LineWidth', 2);
end

function cornerLabels(ax)
    text(ax, 0,   0,           '  Awake', 'HorizontalAlignment','left',  'VerticalAlignment','top',    'FontSize',12);
    text(ax, 1,   0,           'NREM  ',  'HorizontalAlignment','right', 'VerticalAlignment','top',    'FontSize',12);
    text(ax, 0.5, sqrt(3)/2,   'REM',     'HorizontalAlignment','center','VerticalAlignment','bottom', 'FontSize',12);
end

function c = interpColor(c1,c2,t)
    t = max(0,min(1,t));
    c = (1-t).*c1 + t.*c2;
end