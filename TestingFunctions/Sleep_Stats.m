clear all
close all
clc

%% ================= USER SETTINGS =================
binSec = 5;                     % scoring bin size (sec)
useAbsoluteTimeAxis = false;    % false: 0..(L-1)*binSec, true: 1..L*binSec (old style)
saveDPI = 300;                  % PNG resolution
outDir = pwd;                   % where to save figures
%% ================================================

%% Find TrainingData files
trainingDataFileStruct = dir('*_TrainingData.mat');
trainingDataFile = {trainingDataFileStruct.name}';
if isempty(trainingDataFile)
    error('No *_TrainingData.mat files found in this folder.');
end

%% Build an index by parsing: AnimalID_YYMMDD_HH_MM_SS_TrainingData.mat
N = numel(trainingDataFile);
AnimalID = strings(N,1);
DayKey   = strings(N,1);
StartSec = nan(N,1);
Good     = false(N,1);

for i = 1:N
    fn = trainingDataFile{i};
    [~,nm] = fileparts(fn);
    nm = erase(nm,'_TrainingData'); % remove suffix

    tok = regexp(nm, '^(?<animal>.+)_(?<date>\d{6})_(?<hh>\d{2})_(?<mm>\d{2})_(?<ss>\d{2})$', 'names');
    if isempty(tok)
        fprintf('Skipping (bad name): %s\n', fn);
        continue;
    end

    AnimalID(i) = string(tok.animal);
    DayKey(i)   = string(tok.animal) + "_" + string(tok.date);
    StartSec(i) = str2double(tok.hh)*3600 + str2double(tok.mm)*60 + str2double(tok.ss);
    Good(i)     = true;
end

trainingDataFile = trainingDataFile(Good);
AnimalID = AnimalID(Good);
DayKey   = DayKey(Good);
StartSec = StartSec(Good);

if isempty(trainingDataFile)
    error('No parsable *_TrainingData.mat files found.');
end

%% ================= SELECT FILES: DROP FIRST FILE PER DAY =================
keepMask = true(numel(trainingDataFile),1);

allDays = unique(DayKey);
for d = 1:numel(allDays)
    idxD = find(DayKey == allDays(d));
    if isempty(idxD), continue; end

    % sort by start time
    [~,ord] = sort(StartSec(idxD));
    idxD = idxD(ord);

    % drop FIRST file of the day (equivalent to excluding first 52 min)
    keepMask(idxD(1)) = false;
end

keptFiles = trainingDataFile(keepMask);

if isempty(keptFiles)
    error('After dropping the first file of each day, no files remain.');
end

fprintf('Total files found: %d\n', numel(trainingDataFile));
fprintf('Files kept after dropping first-per-day: %d\n', numel(keptFiles));

%% ================= PASS 1: PIE (fractions per file, then mean across files) =================
AwakeFrac = [];
NREMFrac  = [];
REMFrac   = [];

minLen = inf;

% First pass: find a common length (in case a file is shorter)
for i = 1:numel(keptFiles)
    S = load(keptFiles{i});
    if ~isfield(S,'trainingTable') || ~ismember('behavState', S.trainingTable.Properties.VariableNames)
        fprintf('Skipping (no trainingTable.behavState): %s\n', keptFiles{i});
        continue;
    end
    L = numel(S.trainingTable.behavState);
    minLen = min(minLen, L);
end

if isinf(minLen) || minLen < 1
    error('No usable behavState vectors found in kept files.');
end

% Second pass: compute fractions per file using truncated length
for i = 1:numel(keptFiles)
    S = load(keptFiles{i});
    if ~isfield(S,'trainingTable') || ~ismember('behavState', S.trainingTable.Properties.VariableNames)
        continue;
    end

    ArousalState = S.trainingTable.behavState;
    ArousalState = ArousalState(1:minLen);

    Awake = (ArousalState == "Not Sleep");
    NREM  = (ArousalState == "NREM Sleep");
    REM   = (ArousalState == "REM Sleep");

    AwakeFrac(end+1,1) = sum(Awake) / minLen; %#ok<AGROW>
    NREMFrac(end+1,1)  = sum(NREM)  / minLen; %#ok<AGROW>
    REMFrac(end+1,1)   = sum(REM)   / minLen; %#ok<AGROW>
end

if isempty(AwakeFrac)
    error('No valid files remained after filtering for behavState.');
end

% Mean ± SD across sessions (files)
Awake_mean = mean(AwakeFrac);
NREM_mean  = mean(NREMFrac);
REM_mean   = mean(REMFrac);

Awake_std = std(AwakeFrac);
NREM_std  = std(NREMFrac);
REM_std   = std(REMFrac);

% ---------- Command window output ----------
fprintf('\n========================================\n');
fprintf('Sleep state fractions (mean ± SD)\n');
fprintf('Computed after excluding FIRST file per day\n');
fprintf('----------------------------------------\n');
fprintf('Awake : %.3f ± %.3f\n', Awake_mean, Awake_std);
fprintf('NREM  : %.3f ± %.3f\n', NREM_mean,  NREM_std);
fprintf('REM   : %.3f ± %.3f\n', REM_mean,   REM_std);
fprintf('Nfiles used: %d\n', numel(AwakeFrac));
fprintf('========================================\n\n');

%% ---------- Pie chart (FIXED labels: always correct slice) ----------
A_Mean = [Awake_mean, NREM_mean, REM_mean];

figPie = figure('Color','w','Name','SleepState_Pie_MeanSD');
p = piechart(A_Mean);
p.Names = ["Awake","NREM","REM"];     % keep names clean
p.ColorOrder = [0 0 0; 0 0 1; 1 0 0];
title('Sleep state fractions (mean ± SD)');

% Make sure the chart is rendered so we can place labels
drawnow;

% Robust label placement using wedge angles
vals   = A_Mean(:);
fracs  = vals ./ sum(vals);
edges  = [0; cumsum(fracs)] * 2*pi;     % wedge boundaries in radians
mids   = (edges(1:end-1) + edges(2:end)) / 2;  % mid-angle per wedge

labels = { ...
    sprintf('Awake: %.3f \\pm %.3f', Awake_mean, Awake_std), ...
    sprintf('NREM:  %.3f \\pm %.3f', NREM_mean,  NREM_std), ...
    sprintf('REM:   %.3f \\pm %.3f', REM_mean,   REM_std) ...
    };

% Place labels slightly outside the pie
ax = gca;
hold(ax,'on');
r = 1.15; % radius multiplier for text placement

for k = 1:3
    x = r * cos(mids(k));
    y = r * sin(mids(k));
    text(ax, x, y, labels{k}, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'FontSize', 10);
end

% Save PNG (do NOT close)
piePNG = fullfile(outDir, 'SleepState_Pie_MeanSD.png');
print(figPie, piePNG, '-dpng', sprintf('-r%d', saveDPI));
fprintf('Saved pie chart PNG: %s\n', piePNG);


%% ================= PASS 2: HYPNOGRAM (1 FIGURE PER MOUSE) =================
animals = unique(AnimalID);
for a = 1:numel(animals)

    animal = animals(a);

    % indices into FULL arrays (trainingDataFile/AnimalID/DayKey/StartSec)
    idxA_kept = find(AnimalID == animal & keepMask);

    if isempty(idxA_kept)
        fprintf('Mouse %s: no kept files.\n', animal);
        continue;
    end

    % Sort sessions for this mouse by start time
    [~,ord] = sort(StartSec(idxA_kept));
    idxA_kept = idxA_kept(ord);

    % Determine common length for this mouse (safety)
    minLenA = inf;
    goodSess = true(numel(idxA_kept),1);

    for s = 1:numel(idxA_kept)
        S = load(trainingDataFile{idxA_kept(s)});
        if ~isfield(S,'trainingTable') || ~ismember('behavState', S.trainingTable.Properties.VariableNames)
            goodSess(s) = false;
            continue;
        end
        minLenA = min(minLenA, numel(S.trainingTable.behavState));
    end

    idxA_kept = idxA_kept(goodSess);
    if isempty(idxA_kept) || isinf(minLenA) || minLenA < 1
        fprintf('Mouse %s: no usable sessions.\n', animal);
        continue;
    end

    nSess = numel(idxA_kept);
    L = minLenA;

    AwakeMat = nan(L, nSess);
    NREMMat  = nan(L, nSess);
    REMMat   = nan(L, nSess);

    for s = 1:nSess
        S = load(trainingDataFile{idxA_kept(s)});
        st = S.trainingTable.behavState(1:L);

        Awake = nan(L,1);
        NREM  = nan(L,1);
        REM   = nan(L,1);

        Awake(st == "Not Sleep")   = 1;
        NREM(st  == "NREM Sleep")  = 1;
        REM(st   == "REM Sleep")   = 1;

        AwakeMat(:,s) = Awake;
        NREMMat(:,s)  = NREM;
        REMMat(:,s)   = REM;
    end

    % X axis
    if useAbsoluteTimeAxis
        SleepDummy = (1:L) * binSec;
    else
        SleepDummy = (0:L-1) * binSec;
    end

    % ---------- Plot: ONE FIGURE PER MOUSE ----------
    figH = figure('Color','w','Name',sprintf('Hypnogram_%s', animal));
    for s = 1:nSess
        subplot(nSess,1,s); hold on

        scatter(SleepDummy', AwakeMat(:,s), 's','filled', 'MarkerFaceColor','k','MarkerEdgeColor','k');
        scatter(SleepDummy', NREMMat(:,s),  's',         'MarkerFaceColor','b','MarkerEdgeColor','b');
        scatter(SleepDummy', REMMat(:,s),   's',         'MarkerFaceColor','r','MarkerEdgeColor','r');

        xlim([SleepDummy(1) SleepDummy(end)]);
        ylim([0.99 1.01]);

        yticks([]);
        set(gca,'TickLength',[0,0]);

        if s ~= nSess
            xticks([]);
        else
            xlabel('Time (s) within file (first file/day excluded)');
        end
    end

    sgtitle(sprintf('Hypnogram – %s (first file/day removed)', animal), 'FontWeight','bold');

    % Save PNG (do NOT close)
    hypPNG = fullfile(outDir, sprintf('Hypnogram_%s.png', animal));
    print(figH, hypPNG, '-dpng', sprintf('-r%d', saveDPI));
    fprintf('Saved hypnogram PNG: %s\n', hypPNG);
end
