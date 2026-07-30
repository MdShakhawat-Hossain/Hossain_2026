%% HypnogramBars_PerMouse_FixedHeight_ExcludeFirstHour_SelectedMice.m
% RUN FROM SleepStats FOLDER
%
% FEATURES:
% - OPTIONAL: run on selected mice (include/exclude by AnimalID)
% - Excludes first hour of each day by DROPPING first file (optional)
% - Hypnogram can use a different number of files/day than stats
% - One hypnogram per mouse
% - ONE axes per mouse (one horizontal bar per day)
% - Slim bars, fixed height PER DAY across mice
% - Vector PDF export (painters)
% - Per-mouse pie charts
% - Population pie with mean ± std
% - Per-mouse state occupancy (%) by retained hour
% - Population state occupancy (%) by retained hour

clear; close all; clc;

%% ================= USER SETTINGS =================
binSec = 5;

% --- Mouse selection ---
mouseSelectMode = "include";   % "all" | "include" | "exclude"
selectedMice = { ...
    'NEACh007','NEACh008','NEAChGi001','NEAChGi002','NEACh001','NEACh009','NEACh010','NEACh011','NEAChChR2002'};

% --- File selection logic ---
dropFirstFileOfDay        = false;

% Hypnogram / hourly occupancy use this many files per day
useLastNFilesPerDay_Hyp   = 4;

% Pie/stat calculations use this many files per day
useLastNFilesPerDay_Stats = 3;

% --- Visual-only gaps between sessions ---
insertGapForPlot = true;
gapMinPlot       = 10;   % minutes

% --- Colors ---
colAwake = [0 64 64]/255;
colNREM  = [0 174 239]/255;
colREM   = [254 139 0]/255;

% --- Hypnogram appearance ---
barHeight = 0.55;

% --- Hourly state occupancy plot appearance ---
hourlyLineWidth = 1.8;
hourlyMarkerSize = 7;
hourlyYLim = [0 100];

% --- FIXED FIGURE SIZE ---
figWidthIn     = 8.0;
dayHeightIn    = 0.35;
minFigHeightIn = 1.5;
maxFigHeightIn = 6.0;

% --- Save ---
outDir = fullfile(pwd,'Figures','Hypnograms');
if ~exist(outDir,'dir'), mkdir(outDir); end

%% Load Index
S = load(fullfile(pwd,'SleepStats_FileIndex.mat'));
Index = S.Index;

% Keep only existing files
keep = arrayfun(@(i) exist(Index.TrainingDataDest{i},'file')==2, 1:height(Index))';
Index = Index(keep,:);

%% Parse filenames
Index.AnimalID = strings(height(Index),1);
Index.DayKey   = strings(height(Index),1);
Index.DayNum   = nan(height(Index),1);
Index.StartSec = nan(height(Index),1);

for i = 1:height(Index)
    [~,nm] = fileparts(Index.TrainingDataDest{i});
    nm = erase(nm,'_TrainingData');
    tok = regexp(nm,'^(?<a>.+)_(?<d>\d{6})_(?<h>\d{2})_(?<m>\d{2})_(?<s>\d{2})$','names');
    if isempty(tok)
        error('Filename did not match expected pattern: %s', nm);
    end
    Index.AnimalID(i) = string(tok.a);
    Index.DayKey(i)   = string(tok.a) + "_" + string(tok.d);
    Index.DayNum(i)   = str2double(tok.d);
    Index.StartSec(i) = str2double(tok.h)*3600 + str2double(tok.m)*60 + str2double(tok.s);
end

%% ========= Filter by selected mice =========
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

animals = unique(IndexUse.AnimalID);
if isempty(animals)
    error('No animals left after filtering. Check selectedMice / mouseSelectMode.');
end

%% ===== Build TWO selection masks =====
selHyp   = false(height(IndexUse),1);
selStats = false(height(IndexUse),1);

for a = 1:numel(animals)
    idxA = find(IndexUse.AnimalID == animals(a));
    days = unique(IndexUse.DayKey(idxA));

    for d = 1:numel(days)
        idxD = idxA(IndexUse.DayKey(idxA) == days(d));
        [~,ord] = sort(IndexUse.StartSec(idxD));
        idxD = idxD(ord);

        if dropFirstFileOfDay && numel(idxD) >= 1
            idxD = idxD(2:end);
        end

        % Hypnogram/hourly occupancy selection
        idxHyp = idxD;
        if numel(idxHyp) > useLastNFilesPerDay_Hyp
            idxHyp = idxHyp(end-useLastNFilesPerDay_Hyp+1:end);
        end
        selHyp(idxHyp) = true;

        % Pie/stat selection
        idxStats = idxD;
        if numel(idxStats) > useLastNFilesPerDay_Stats
            idxStats = idxStats(end-useLastNFilesPerDay_Stats+1:end);
        end
        selStats(idxStats) = true;
    end
end

IndexHyp   = IndexUse(selHyp,:);
IndexStats = IndexUse(selStats,:);

%% ===== Population stats storage =====
mouseFrac = [];          % rows = mice, cols = [Awake NREM REM]
mouseIDs  = strings(0,1);

% Hourly occupancy by retained file position
nHoursHyp = useLastNFilesPerDay_Hyp;
allHourlyAwake = nan(numel(animals), nHoursHyp);
allHourlyNREM  = nan(numel(animals), nHoursHyp);
allHourlyREM   = nan(numel(animals), nHoursHyp);

%% ================= PER-MOUSE FIGURES =================
for a = 1:numel(animals)
    animal = animals(a);

    idxAHyp   = find(IndexHyp.AnimalID   == animal);
    idxAStats = find(IndexStats.AnimalID == animal);

    if isempty(idxAHyp)
        continue;
    end

    days = unique(IndexHyp.DayKey(idxAHyp));
    dayNums = nan(numel(days),1);
    for d = 1:numel(days)
        ii = find(IndexHyp.DayKey == days(d), 1, 'first');
        dayNums(d) = IndexHyp.DayNum(ii);
    end
    [~,ord] = sort(dayNums);
    days = days(ord);

    nDays = numel(days);

    %% ---------- HYPNOGRAM ----------
    figHeightIn = max(minFigHeightIn, min(dayHeightIn*nDays, maxFigHeightIn));
    f = figure('Units','inches','Position',[1 1 figWidthIn figHeightIn],'Color','w');
    ax = axes(f); hold(ax,'on');

    xMax = 0;

    for d = 1:nDays
        idxD = idxAHyp(IndexHyp.DayKey(idxAHyp) == days(d));
        [~,ord] = sort(IndexHyp.StartSec(idxD));
        idxD = idxD(ord);

        sVec = [];
        for j = 1:numel(idxD)
            T = load(IndexHyp.TrainingDataDest{idxD(j)});
            st = string(T.trainingTable.behavState);

            s = nan(numel(st),1);
            s(st=="REM Sleep")  = 1;
            s(st=="NREM Sleep") = 2;
            s(st=="Not Sleep")  = 3;
            sVec = [sVec; s];

            if insertGapForPlot && j < numel(idxD)
                sVec = [sVec; nan(round(gapMinPlot*60/binSec),1)];
            end
        end

        tEdges = (0:numel(sVec))' * (binSec/3600);
        xMax = max(xMax, tEdges(end));
        yRow = nDays - d + 1;

        drawBars(ax, tEdges, sVec, yRow, barHeight, colAwake, colNREM, colREM);
    end

    xlim(ax,[0 xMax]);
    ylim(ax,[0.5 nDays+0.5]);
    yticks(ax,1:nDays);
    yticklabels(extractAfter(days(end:-1:1),"_"));
    xlabel(ax,'Time (hr)');
    title(ax, sprintf('%s hypnograms (4 hr shown)', animal), 'Interpreter','none');
    box(ax,'off');
    set(ax,'TickDir','out');

    set(f,'Renderer','painters','PaperPositionMode','auto');
    set(ax,'LooseInset',max(get(ax,'TightInset'),0.02));
    print(f, fullfile(outDir,sprintf('%s_Hypnogram.pdf',animal)), '-dpdf','-painters');
    close(f);

    %% ---------- PIE / TOTAL SLEEP COMPOSITION USING STATS SELECTION ----------
    mouseA = 0; mouseN = 0; mouseR = 0; mouseV = 0;

    if ~isempty(idxAStats)
        daysStats = unique(IndexStats.DayKey(idxAStats));
        for d = 1:numel(daysStats)
            idxD = idxAStats(IndexStats.DayKey(idxAStats) == daysStats(d));
            [~,ord] = sort(IndexStats.StartSec(idxD));
            idxD = idxD(ord);

            for j = 1:numel(idxD)
                T = load(IndexStats.TrainingDataDest{idxD(j)});
                st = string(T.trainingTable.behavState);

                s = nan(numel(st),1);
                s(st=="REM Sleep")  = 1;
                s(st=="NREM Sleep") = 2;
                s(st=="Not Sleep")  = 3;

                mouseA = mouseA + sum(s==3);
                mouseN = mouseN + sum(s==2);
                mouseR = mouseR + sum(s==1);
                mouseV = mouseV + sum(~isnan(s));
            end
        end
    end

    if mouseV == 0
        warning('No valid stats bins for %s. Skipping pie/stat storage.', animal);
        thisFrac = [nan nan nan];
    else
        thisFrac = [mouseA mouseN mouseR] / mouseV;
        mouseFrac(end+1,:) = thisFrac;
        mouseIDs(end+1,1)  = animal;
    end

    if all(~isnan(thisFrac))
        pf = figure('Color','w','Units','inches','Position',[1 1 4 4]);
        p = pie(thisFrac, {'Awake','NREM','REM'});

        patches = findobj(p,'Type','Patch');
        if numel(patches) >= 3
            patches(1).FaceColor = colAwake;
            patches(2).FaceColor = colNREM;
            patches(3).FaceColor = colREM;
        end
        axis square

        title(sprintf(['%s sleep composition\n',...
                       'Awake %.1f%% | NREM %.1f%% | REM %.1f%%'], ...
                       animal, 100*thisFrac(1), 100*thisFrac(2), 100*thisFrac(3)), ...
                       'Interpreter','none');

        set(pf,'Renderer','painters','PaperPositionMode','auto');
        print(pf, fullfile(outDir, sprintf('%s_Pie.pdf', animal)), '-dpdf','-painters');
        close(pf);
    end

    %% ---------- STATE OCCUPANCY (%) BY RETAINED HOUR ----------
    % Each retained file position within a day is treated as hour 1..nHoursHyp.
    % Values are averaged across days for that mouse.

    perDayAwake = nan(nDays, nHoursHyp);
    perDayNREM  = nan(nDays, nHoursHyp);
    perDayREM   = nan(nDays, nHoursHyp);

    for d = 1:nDays
        idxD = idxAHyp(IndexHyp.DayKey(idxAHyp) == days(d));
        [~,ord] = sort(IndexHyp.StartSec(idxD));
        idxD = idxD(ord);

        for h = 1:min(numel(idxD), nHoursHyp)
            T = load(IndexHyp.TrainingDataDest{idxD(h)});
            st = string(T.trainingTable.behavState);

            s = nan(numel(st),1);
            s(st=="REM Sleep")  = 1;
            s(st=="NREM Sleep") = 2;
            s(st=="Not Sleep")  = 3;

            valid = ~isnan(s);
            nValid = sum(valid);
            if nValid == 0
                continue;
            end

            perDayAwake(d,h) = 100 * (sum(s==3) / nValid);
            perDayNREM(d,h)  = 100 * (sum(s==2) / nValid);
            perDayREM(d,h)   = 100 * (sum(s==1) / nValid);
        end
    end

    hourlyAwake = mean(perDayAwake, 1, 'omitnan');
    hourlyNREM  = mean(perDayNREM,  1, 'omitnan');
    hourlyREM   = mean(perDayREM,   1, 'omitnan');

    allHourlyAwake(a,:) = hourlyAwake;
    allHourlyNREM(a,:)  = hourlyNREM;
    allHourlyREM(a,:)   = hourlyREM;

    hf = figure('Color','w','Units','inches','Position',[1 1 5.2 4]);
    axh = axes(hf); hold(axh,'on');

    x = 1:nHoursHyp;

    plot(axh, x, hourlyAwake, '-o', 'Color', colAwake, ...
        'LineWidth', hourlyLineWidth, 'MarkerSize', hourlyMarkerSize, ...
        'MarkerFaceColor', colAwake);
    plot(axh, x, hourlyNREM, '-o', 'Color', colNREM, ...
        'LineWidth', hourlyLineWidth, 'MarkerSize', hourlyMarkerSize, ...
        'MarkerFaceColor', colNREM);
    plot(axh, x, hourlyREM, '-o', 'Color', colREM, ...
        'LineWidth', hourlyLineWidth, 'MarkerSize', hourlyMarkerSize, ...
        'MarkerFaceColor', colREM);

    xlim(axh,[1 nHoursHyp]);
    ylim(axh,hourlyYLim);
    xticks(axh,1:nHoursHyp);
    xlabel(axh,'Retained hour');
    ylabel(axh,'State occupancy (%)');
    title(axh, sprintf('%s state occupancy by hour', animal), 'Interpreter','none');
    legend(axh,{'Awake','NREM','REM'},'Location','best','Box','off');
    box(axh,'off');
    set(axh,'TickDir','out');

    set(hf,'Renderer','painters','PaperPositionMode','auto');
    print(hf, fullfile(outDir, sprintf('%s_StateOccupancyByHour.pdf', animal)), ...
        '-dpdf','-painters');
    close(hf);
end

%% ================= POPULATION PIE (MEAN ± STD) =================
if isempty(mouseFrac)
    error('No mouseFrac computed. Check that IndexStats is not empty after filtering.');
end

meanFrac = mean(mouseFrac,1,'omitnan');
stdFrac  = std(mouseFrac,0,1,'omitnan');

pfPie = figure('Color','w');
p = pie(meanFrac,{'Awake','NREM','REM'});
patches = findobj(p,'Type','Patch');
if numel(patches) >= 3
    patches(1).FaceColor = colAwake;
    patches(2).FaceColor = colNREM;
    patches(3).FaceColor = colREM;
end
axis square

title(sprintf(['Population mean sleep composition (n=%d mice)\n',...
               'Awake %.1f±%.1f%% | NREM %.1f±%.1f%% | REM %.1f±%.1f%%'],...
               size(mouseFrac,1), ...
               100*meanFrac(1),100*stdFrac(1),...
               100*meanFrac(2),100*stdFrac(2),...
               100*meanFrac(3),100*stdFrac(3)));

set(pfPie,'Renderer','painters','PaperPositionMode','auto');
print(pfPie, fullfile(outDir,'Population_Pie_MeanStd.pdf'), '-dpdf','-painters');
close(pfPie);

%% ================= POPULATION STATE OCCUPANCY (%) BY HOUR =================
meanHourlyAwake = mean(allHourlyAwake,1,'omitnan');
meanHourlyNREM  = mean(allHourlyNREM, 1,'omitnan');
meanHourlyREM   = mean(allHourlyREM,  1,'omitnan');

stdHourlyAwake = std(allHourlyAwake,0,1,'omitnan');
stdHourlyNREM  = std(allHourlyNREM, 0,1,'omitnan');
stdHourlyREM   = std(allHourlyREM,  0,1,'omitnan');

nAwake = sum(~isnan(allHourlyAwake),1);
nNREM  = sum(~isnan(allHourlyNREM), 1);
nREM   = sum(~isnan(allHourlyREM),  1);

semHourlyAwake = stdHourlyAwake ./ sqrt(max(nAwake,1));
semHourlyNREM  = stdHourlyNREM  ./ sqrt(max(nNREM,1));
semHourlyREM   = stdHourlyREM   ./ sqrt(max(nREM,1));

pf = figure('Color','w','Units','inches','Position',[1 1 5.5 4.3]);
axp = axes(pf); hold(axp,'on');

x = 1:nHoursHyp;

errorbar(axp, x, meanHourlyAwake, semHourlyAwake, '-o', ...
    'Color', colAwake, 'LineWidth', hourlyLineWidth, ...
    'MarkerSize', hourlyMarkerSize, 'MarkerFaceColor', colAwake, 'CapSize', 0);
errorbar(axp, x, meanHourlyNREM, semHourlyNREM, '-o', ...
    'Color', colNREM, 'LineWidth', hourlyLineWidth, ...
    'MarkerSize', hourlyMarkerSize, 'MarkerFaceColor', colNREM, 'CapSize', 0);
errorbar(axp, x, meanHourlyREM, semHourlyREM, '-o', ...
    'Color', colREM, 'LineWidth', hourlyLineWidth, ...
    'MarkerSize', hourlyMarkerSize, 'MarkerFaceColor', colREM, 'CapSize', 0);

xlim(axp,[1 nHoursHyp]);
ylim(axp,hourlyYLim);
xticks(axp,1:nHoursHyp);
xlabel(axp,'Retained hour');
ylabel(axp,'State occupancy (%)');
title(axp, sprintf('Population state occupancy by hour (n=%d mice)', size(mouseFrac,1)));
legend(axp,{'Awake','NREM','REM'},'Location','best','Box','off');
box(axp,'off');
set(axp,'TickDir','out');

set(pf,'Renderer','painters','PaperPositionMode','auto');
print(pf, fullfile(outDir,'Population_StateOccupancyByHour.pdf'), '-dpdf','-painters');
close(pf);

close all

%% ================= FUNCTIONS =================
function drawBars(ax,tEdges,sVec,yRow,h,colA,colN,colR)
    y1 = yRow - h/2;
    y2 = yRow + h/2;
    draw(3,colA);
    draw(2,colN);
    draw(1,colR);

    function draw(code,col)
        m = sVec==code;
        d = diff([false; m; false]);
        s = find(d==1);
        e = find(d==-1)-1;
        for k = 1:numel(s)
            patch(ax, ...
                [tEdges(s(k)) tEdges(e(k)+1) tEdges(e(k)+1) tEdges(s(k))], ...
                [y1 y1 y2 y2], col, 'EdgeColor', 'none');
        end
    end
end