%% HypnogramBars_PerMouse_FixedHeight_ExcludeFirstHour_SelectedMice.m
% RUN FROM SleepStats FOLDER
%
% FEATURES:
% - OPTIONAL: run on selected mice (include/exclude by AnimalID)
% - Excludes first hour of each day by DROPPING first file
% - Keeps last N files per day
% - One hypnogram per mouse
% - ONE axes per mouse (one horizontal bar per day)
% - Slim bars, fixed height PER DAY across mice
% - Vector PDF export (painters)
% - Per-mouse pie charts
% - Population pie with mean ± std (2-line title)

clear; close all; clc;

%% ================= USER SETTINGS =================
binSec = 5;

% --- Mouse selection ---
% "all"      -> use every AnimalID in SleepStats_FileIndex
% "include"  -> ONLY use AnimalIDs in selectedMice
% "exclude"  -> use everything EXCEPT AnimalIDs in selectedMice
mouseSelectMode = "include";   % "all" | "include" | "exclude"
selectedMice = { ...
    'NEACh007','NEACh008','NEAChGi001','NEAChGi002','NEAChChR2002','NEACh073','NEACh074'
};
%{'NEACh057','NEACh059','NEACh060','NEACh061','NEACh064','NEACh065','NEACh066','NEACh067','NEACh075','NEACh086','NEACh087'
% 'NEACh007','NEACh008','NEAChGi001','NEAChGi002','NEAChChR2002','NEACh062','NEACh073','NEACh074'
% --- Drop-first-hour logic (MATCHES SleepProb_Plot.m) ---
dropFirstFileOfDay  = false;
useLastNFilesPerDay = 3;

% --- Visual-only gaps between sessions ---
insertGapForPlot = true;
gapMinPlot       = 14;   % minutes

% --- Colors ---
colAwake = [0 0 0];   % black
colNREM  = [82 188 235]/255;   % blue
colREM   = [234 36 39]/255;   % red

% --- Hypnogram appearance ---
barHeight = 0.55;     % SLIM bars

% --- FIXED FIGURE SIZE (KEY PART) ---
figWidthIn     = 8.0;   % fixed width
dayHeightIn    = 0.35;  % inches PER DAY (controls tallness)
minFigHeightIn = 1.5;
maxFigHeightIn = 6.0;

% --- Save ---
outDir = fullfile(pwd,'Figures','Hypnograms');
if ~exist(outDir,'dir'), mkdir(outDir); end
%% ================================================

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
    Index.DayKey(i)   = string(tok.a)+"_"+string(tok.d);
    Index.DayNum(i)   = str2double(tok.d);
    Index.StartSec(i) = str2double(tok.h)*3600 + str2double(tok.m)*60 + str2double(tok.s);
end

%% ========= Filter by selected mice (NEW) =========
animalsAll = unique(Index.AnimalID);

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

%% ===== Build selection mask (DROP FIRST FILE OF DAY) =====
sel = false(height(IndexUse),1);

for a = 1:numel(animals)
    idxA = find(IndexUse.AnimalID==animals(a));
    days = unique(IndexUse.DayKey(idxA));

    for d = 1:numel(days)
        idxD = idxA(IndexUse.DayKey(idxA)==days(d));
        [~,ord] = sort(IndexUse.StartSec(idxD));
        idxD = idxD(ord);

        if dropFirstFileOfDay && numel(idxD)>=1
            idxD = idxD(2:end);
        end
        if numel(idxD) > useLastNFilesPerDay
            idxD = idxD(end-useLastNFilesPerDay+1:end);
        end
        sel(idxD) = true;
    end
end

IndexSel = IndexUse(sel,:);

%% ===== Population stats storage =====
mouseFrac = [];          % rows = mice, cols = [Awake NREM REM]
mouseIDs  = strings(0,1);

%% ================= PER-MOUSE HYPNOGRAMS =================
for a = 1:numel(animals)
    animal = animals(a);
    idxA = find(IndexSel.AnimalID==animal);
    if isempty(idxA), continue; end

    days = unique(IndexSel.DayKey(idxA));
    dayNums = arrayfun(@(d) IndexSel.DayNum(find(IndexSel.DayKey==days(d),1)),1:numel(days));
    [~,ord] = sort(dayNums);
    days = days(ord);

    nDays = numel(days);

    % ---- FIXED FIGURE HEIGHT ----
    figHeightIn = max(minFigHeightIn, min(dayHeightIn*nDays, maxFigHeightIn));
    f = figure('Units','inches','Position',[1 1 figWidthIn figHeightIn],'Color','w');
    ax = axes(f); hold(ax,'on');

    mouseA=0; mouseN=0; mouseR=0; mouseV=0;
    xMax = 0;

    for d = 1:nDays
        idxD = idxA(IndexSel.DayKey(idxA)==days(d));
        [~,ord] = sort(IndexSel.StartSec(idxD));
        idxD = idxD(ord);

        sVec = [];
        for j = 1:numel(idxD)
            T = load(IndexSel.TrainingDataDest{idxD(j)});
            st = string(T.trainingTable.behavState);

            s = nan(numel(st),1);
            s(st=="REM Sleep")  = 1;
            s(st=="NREM Sleep") = 2;
            s(st=="Not Sleep")  = 3;
            sVec = [sVec; s];

            if insertGapForPlot && j<numel(idxD)
                sVec = [sVec; nan(round(gapMinPlot*60/binSec),1)];
            end
        end

        tEdges = (0:numel(sVec))' * (binSec/3600);
        xMax = max(xMax, tEdges(end));
        yRow = nDays-d+1;

        drawBars(ax,tEdges,sVec,yRow,barHeight,colAwake,colNREM,colREM);

        mouseA = mouseA + sum(sVec==3);
        mouseN = mouseN + sum(sVec==2);
        mouseR = mouseR + sum(sVec==1);
        mouseV = mouseV + sum(~isnan(sVec));
    end

    % ---- store per-mouse fractions (Awake, NREM, REM) ----
    thisFrac = [mouseA mouseN mouseR] / mouseV;
    mouseFrac(end+1,:) = thisFrac;
    mouseIDs(end+1,1)  = animal;

    % ---- hypnogram formatting ----
    xlim(ax,[0 xMax]);
    ylim(ax,[0.5 nDays+0.5]);
    yticks(ax,1:nDays);
    yticklabels(extractAfter(days(end:-1:1),"_"));
    xlabel(ax,'Time (hr)');
    title(ax,sprintf('%s hypnograms (drop 1st hr)',animal),'Interpreter','none');
    box(ax,'off'); set(ax,'TickDir','out');

    % ----- SAVE HYPNOGRAM -----
    set(f,'Renderer','painters','PaperPositionMode','auto');
    set(ax,'LooseInset',max(get(ax,'TightInset'),0.02));
    print(f, fullfile(outDir,sprintf('%s_Hypnogram.pdf',animal)), '-dpdf','-painters');
    close(f);

    %% ----- PER-MOUSE PIE -----
    pf = figure('Color','w','Units','inches','Position',[1 1 4 4]);
    p = pie(thisFrac, {'Awake','NREM','REM'});

    patches = findobj(p,'Type','Patch');
    % Typically in data order, but we protect ordering by setting the first 3 we find:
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

%% ================= POPULATION PIE (MEAN ± STD) =================
if isempty(mouseFrac)
    error('No mouseFrac computed. Check that IndexSel is not empty after filtering + drop-first-file logic.');
end

meanFrac = mean(mouseFrac,1);
stdFrac  = std(mouseFrac,0,1);

figure('Color','w');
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

set(gcf,'Renderer','painters','PaperPositionMode','auto');
print(gcf, fullfile(outDir,'Population_Pie_MeanStd.pdf'), '-dpdf','-painters');
close all

%% ================= FUNCTIONS =================
function drawBars(ax,tEdges,sVec,yRow,h,colA,colN,colR)
    y1=yRow-h/2; y2=yRow+h/2;
    draw(3,colA); draw(2,colN); draw(1,colR);
    function draw(code,col)
        m = sVec==code;
        d = diff([false; m; false]);
        s = find(d==1); e = find(d==-1)-1;
        for k=1:numel(s)
            patch(ax,[tEdges(s(k)) tEdges(e(k)+1) tEdges(e(k)+1) tEdges(s(k))],...
                     [y1 y1 y2 y2],col,'EdgeColor','none');
        end
    end
end