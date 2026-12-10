function RunAChExactCohortQC_MultiDay(rootDir, outputDir)
% RunAChExactCohortQC_MultiDay
%
% Exact-cohort ACh QC reviewer.
% - One figure per animal
% - Multiple days combined in one figure using tiledlayout
% - One subplot/tile per day
% - All sessions from the same day concatenated in time order
% - Plots only P_ACh and Z_ACh
% - Excludes animals outside the exact cohort list
%
% Example:
%   RunAChExactCohortQC_MultiDay
%   RunAChExactCohortQC_MultiDay('D:\NEACh','D:\ACh_CohortQC')
%
% Expected file pattern inside each animal folder:
%   <Animal>\CombinedImaging\<Animal>_YYMMDD_HH_MM_SS_ProcData.mat

%% ------------------------ defaults ------------------------
if nargin < 1 || isempty(rootDir)
    rootDir = 'D:\NEACh';
end
if nargin < 2 || isempty(outputDir)
    outputDir = 'D:\ACh_ExactCohort_QC_MultiDay';
end
if ~exist(outputDir,'dir')
    mkdir(outputDir);
end

% Exact cohort only
cohortAnimals = { ...
    'NEACh009', ...
    'NEACh010', ...
    'NEACh011', ...
    'NEAChChR2002', ...
    'NEAChGi001', ...
    'NEAChGi002'};

% plotting/layout settings
cfg.daysPerPage = 6;        % 6 days per page => 3 x 2
cfg.nRows = 3;
cfg.nCols = 2;
cfg.gapSamples = 500;       % NaN gap inserted between sessions
cfg.maxPointsPerTrace = 25000; % decimate if too long
cfg.lineWidth = 0.6;
cfg.fontSize = 9;
cfg.figureUnits = 'inches';
cfg.figurePos = [0.5 0.5 11 8.5]; % letter landscape
cfg.pColor = [0.00 0.35 0.90];    % blue
cfg.zColor = [0.85 0.00 0.60];    % magenta
cfg.backgroundColor = [1 1 1];

fprintf('Running exact-cohort ACh QC from: %s\n', rootDir);
fprintf('Saving outputs to: %s\n', outputDir);

%% ------------------------ collect files ------------------------
allSessionRows = table();

for a = 1:numel(cohortAnimals)
    animalID = cohortAnimals{a};
    fprintf('Collecting sessions for %s...\n', animalID);

    animalDir = fullfile(rootDir, animalID, 'CombinedImaging');
    if ~exist(animalDir,'dir')
        warning('Missing CombinedImaging folder for %s: %s', animalID, animalDir);
        continue;
    end

    files = dir(fullfile(animalDir, [animalID '*_ProcData.mat']));
    if isempty(files)
        warning('No ProcData files found for %s.', animalID);
        continue;
    end

    T = buildSessionTable(animalID, animalDir, files);
    allSessionRows = [allSessionRows; T]; %#ok<AGROW>
end

if isempty(allSessionRows)
    error('No exact-cohort ProcData files were found.');
end

% sort
allSessionRows = sortrows(allSessionRows, {'Animal','DateNum','DateStr','TimeStr'});

% save inventory
inventoryFile = fullfile(outputDir, 'ACh_ExactCohort_SessionInventory.csv');
writetable(allSessionRows, inventoryFile);
fprintf('Saved session inventory: %s\n', inventoryFile);

%% ------------------------ make review template ------------------------
reviewT = allSessionRows(:, {'Animal','DateStr','TimeStr','FileName','FilePath'});
reviewT.DayDecision = repmat({''}, height(reviewT), 1);
reviewT.SessionDecision = repmat({''}, height(reviewT), 1);
reviewT.Reason = repmat({''}, height(reviewT), 1);
reviewT.Notes = repmat({''}, height(reviewT), 1);

reviewFile = fullfile(outputDir, 'ACh_ExactCohort_ManualReviewTemplate.csv');
writetable(reviewT, reviewFile);
fprintf('Saved manual review template: %s\n', reviewFile);

%% ------------------------ make figures ------------------------
animalsPresent = unique(allSessionRows.Animal, 'stable');

for a = 1:numel(animalsPresent)
    animalID = animalsPresent{a};
    Ta = allSessionRows(strcmp(allSessionRows.Animal, animalID), :);
    dayList = unique(Ta.DateStr, 'stable');

    if isempty(dayList)
        continue;
    end

    fprintf('Plotting %s (%d days)...\n', animalID, numel(dayList));

    nPages = ceil(numel(dayList) / cfg.daysPerPage);

    for p = 1:nPages
        dayIdx1 = (p-1)*cfg.daysPerPage + 1;
        dayIdx2 = min(p*cfg.daysPerPage, numel(dayList));
        theseDays = dayList(dayIdx1:dayIdx2);

        fig = figure('Color', cfg.backgroundColor, ...
            'Units', cfg.figureUnits, ...
            'Position', cfg.figurePos, ...
            'Visible', 'on', ...
            'Renderer', 'painters');

        tl = tiledlayout(cfg.nRows, cfg.nCols, ...
            'TileSpacing', 'compact', ...
            'Padding', 'compact');

        title(tl, sprintf('%s   |   ACh QC review   |   page %d of %d', animalID, p, nPages), ...
            'FontWeight', 'bold', 'FontSize', 12, 'Interpreter', 'none');

        for d = 1:numel(theseDays)
            dayStr = theseDays{d};
            Td = Ta(strcmp(Ta.DateStr, dayStr), :);

            nexttile(tl);
            plotOneDayTile(Td, cfg);
        end

        outBase = fullfile(outputDir, sprintf('%s_AChQC_Page%02d', animalID, p));
        saveFigureBoth(fig, outBase);
        close(fig);
    end
end

fprintf('Done.\n');
fprintf('Output folder: %s\n', outputDir);

end

%% =====================================================================
function T = buildSessionTable(animalID, animalDir, files)

n = numel(files);

Animal   = cell(n,1);
DateStr  = cell(n,1);
TimeStr  = cell(n,1);
DateNum  = zeros(n,1);
FileName = cell(n,1);
FilePath = cell(n,1);

for i = 1:n
    Animal{i}   = animalID;
    FileName{i} = files(i).name;
    FilePath{i} = fullfile(animalDir, files(i).name);

    [dateStr, timeStr, dateNum] = parseProcDataName(files(i).name);
    DateStr{i} = dateStr;
    TimeStr{i} = timeStr;
    DateNum(i) = dateNum;
end

T = table(Animal, DateStr, TimeStr, DateNum, FileName, FilePath);

end

%% =====================================================================
function [dateStr, timeStr, dateNum] = parseProcDataName(fname)
% Expected examples:
% NEACh009_231128_11_38_39_ProcData.mat
% NEAChGi001_231130_12_15_00_ProcData.mat

dateStr = 'UnknownDate';
timeStr = 'UnknownTime';
dateNum = nan;

expr = '_(\d{6})_(\d{2})_(\d{2})_(\d{2})_ProcData\.mat$';
tok = regexp(fname, expr, 'tokens', 'once');

if isempty(tok)
    return;
end

rawDate = tok{1}; % YYMMDD
hh = tok{2};
mm = tok{3};
ss = tok{4};

dateStr = rawDate;
timeStr = sprintf('%s:%s:%s', hh, mm, ss);

yy = str2double(rawDate(1:2));
mo = str2double(rawDate(3:4));
dd = str2double(rawDate(5:6));
dateNum = datenum(2000+yy, mo, dd);

end

%% =====================================================================
function plotOneDayTile(Td, cfg)

hold on;

[xP, yP, xZ, yZ, sessionBoundaries, notesTxt] = buildDayConcatenation(Td, cfg);

if isempty(yP) && isempty(yZ)
    text(0.5, 0.5, 'No valid P_ACh or Z_ACh found', ...
        'HorizontalAlignment','center', ...
        'FontWeight','bold', ...
        'Units','normalized');
    axis off;
    return;
end

ax = gca;
ax.FontSize = cfg.fontSize;
ax.Box = 'on';
ax.LineWidth = 0.75;

% left axis: P_ACh
yyaxis left
if ~isempty(yP)
    plot(xP, yP, '-', 'Color', cfg.pColor, 'LineWidth', cfg.lineWidth);
    ylabel('P\_ACh', 'Interpreter', 'none');
end

% right axis: Z_ACh
yyaxis right
if ~isempty(yZ)
    plot(xZ, yZ, '-', 'Color', cfg.zColor, 'LineWidth', cfg.lineWidth);
    ylabel('Z\_ACh', 'Interpreter', 'none');
end

% draw session boundaries
yyaxis left
yl = ylim;
for k = 1:numel(sessionBoundaries)
    xline(sessionBoundaries(k), ':', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.75);
end
ylim(yl);

xlabel('Concatenated samples');
xlim tight
grid on

dayStr = Td.DateStr{1};
title(sprintf('%s   |   %d sessions', dayStr, height(Td)), ...
    'Interpreter','none', 'FontWeight','bold');

% small annotation
text(0.01, 0.98, notesTxt, ...
    'Units','normalized', ...
    'VerticalAlignment','top', ...
    'HorizontalAlignment','left', ...
    'FontSize', cfg.fontSize-1, ...
    'Interpreter','none', ...
    'BackgroundColor','w', ...
    'Margin', 1);

end

%% =====================================================================
function [xP, yP, xZ, yZ, boundaries, notesTxt] = buildDayConcatenation(Td, cfg)

xP = [];
yP = [];
xZ = [];
yZ = [];
boundaries = [];

sessionNames = Td.FileName;
nSessions = height(Td);

missingP = 0;
missingZ = 0;
badFiles = 0;

currentStart = 1;

for i = 1:nSessions
    fp = Td.FilePath{i};

    try
        S = load(fp, 'ProcData');
    catch
        badFiles = badFiles + 1;
        continue;
    end

    if ~isfield(S, 'ProcData') || ~isfield(S.ProcData, 'data') || ~isfield(S.ProcData.data, 'GFP')
        badFiles = badFiles + 1;
        continue;
    end

    GFP = S.ProcData.data.GFP;

    p = [];
    z = [];

    if isfield(GFP, 'P_ACh') && ~isempty(GFP.P_ACh)
        p = double(GFP.P_ACh(:)');
    else
        missingP = missingP + 1;
    end

    if isfield(GFP, 'Z_ACh') && ~isempty(GFP.Z_ACh)
        z = double(GFP.Z_ACh(:)');
    else
        missingZ = missingZ + 1;
    end

    % choose session length from whichever exists
    L = max([numel(p), numel(z), 0]);
    if L == 0
        badFiles = badFiles + 1;
        continue;
    end

    if ~isempty(p) && numel(p) ~= L
        p = padOrTrim(p, L);
    end
    if ~isempty(z) && numel(z) ~= L
        z = padOrTrim(z, L);
    end

    % decimate very long sessions for display
    if L > cfg.maxPointsPerTrace
        step = ceil(L / cfg.maxPointsPerTrace);
        idx = 1:step:L;
        if ~isempty(p), p = p(idx); end
        if ~isempty(z), z = z(idx); end
        L = numel(idx);
    end

    xLocal = currentStart:(currentStart+L-1);

    if ~isempty(p)
        if isempty(yP)
            xP = xLocal;
            yP = p;
        else
            xP = [xP, nan, xLocal]; %#ok<AGROW>
            yP = [yP, nan, p]; %#ok<AGROW>
        end
    end

    if ~isempty(z)
        if isempty(yZ)
            xZ = xLocal;
            yZ = z;
        else
            xZ = [xZ, nan, xLocal]; %#ok<AGROW>
            yZ = [yZ, nan, z]; %#ok<AGROW>
        end
    end

    boundaries(end+1) = currentStart + L; %#ok<AGROW>
    currentStart = currentStart + L + cfg.gapSamples;
end

if ~isempty(boundaries)
    boundaries(end) = [];
end

notesTxt = sprintf('sessions=%d | missing P=%d | missing Z=%d | bad files=%d', ...
    nSessions, missingP, missingZ, badFiles);

% keep only a short session list in tooltip-like form
if nSessions <= 3
    notesTxt = sprintf('%s\n%s', notesTxt, strjoin(sessionNames', ' | '));
end

end

%% =====================================================================
function y = padOrTrim(y, L)
y = y(:)';
if numel(y) < L
    y = [y, nan(1, L-numel(y))];
elseif numel(y) > L
    y = y(1:L);
end
end

%% =====================================================================
function saveFigureBoth(fig, outBase)

% save FIG
savefig(fig, [outBase '.fig']);

% save PNG
try
    exportgraphics(fig, [outBase '.png'], 'Resolution', 200);
catch
    saveas(fig, [outBase '.png']);
end

% save PDF
try
    exportgraphics(fig, [outBase '.pdf'], 'ContentType', 'vector');
catch
    try
        print(fig, [outBase '.pdf'], '-dpdf', '-painters');
    catch
        warning('Could not save PDF for %s', outBase);
    end
end

end