%% SleepProb_Plot_SelectedMice.m
% RUN FROM SleepStats FOLDER
%
% 2-panel plot (vertical):
%   (1) Population mean
%   (2) Per-animal means
%
% NEW:
%   - Run on selected mice (include/exclude by AnimalID)

clear; close all; clc;

%% ================= USER SETTINGS =================
analysisHours = 4.5;
plotStartHr  = 0;

binSec       = 5;
probWinMin   = 5;

trimSec       = 270;
sessionRecMin = 61;

insertGapForPlot = true;
gapMinPlot       = 14;

dropFirstFileOfDay  = true;
useLastNFilesPerDay = 3;

minValidFrac   = 0.85;
blankKeptEdges = true;


colAwake = [0 64 64]/255;
colNREM  = [0 174 239]/255;
colREM   = [254 139 0]/255;%[190 30 45]/255;
% --- Mouse selection (NEW) ---
% "all"      -> use every AnimalID in SleepStats_FileIndex
% "include"  -> ONLY use AnimalIDs in selectedMice
% "exclude"  -> use everything EXCEPT AnimalIDs in selectedMice
mouseSelectMode = "include";   % "all" | "include" | "exclude"
selectedMice = { ...
    'NEACh007','NEACh008','NEAChGi001','NEAChGi002','NEAChChR2002','NEACh073','NEACh074'
};
%% ================================================

%% Load Index
idxFile = fullfile(pwd,'SleepStats_FileIndex.mat');
if ~exist(idxFile,'file'), error('Missing SleepStats_FileIndex.mat'); end
S = load(idxFile);
Index = S.Index;

keep = false(height(Index),1);
for i = 1:height(Index)
    keep(i) = exist(Index.TrainingDataDest{i},'file')==2;
end
Index = Index(keep,:);
if isempty(Index), error('No TrainingDataDest files found.'); end

%% Parse filenames
Index.AnimalID = strings(height(Index),1);
Index.DayKey   = strings(height(Index),1);
Index.StartSec = nan(height(Index),1);

bad = false(height(Index),1);
for i = 1:height(Index)
    [~,nm] = fileparts(Index.TrainingDataDest{i});
    nm = erase(nm,'_TrainingData');
    tok = regexp(nm,'^(?<animal>.+)_(?<date>\d{6})_(?<hh>\d{2})_(?<mm>\d{2})_(?<ss>\d{2})$','names');
    if isempty(tok), bad(i)=true; continue; end
    Index.AnimalID(i) = string(tok.animal);
    Index.DayKey(i)   = string(tok.animal) + "_" + string(tok.date);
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

%% Sizes
nBinsPlot       = round((analysisHours*3600)/binSec);
sessionRecBins  = round((sessionRecMin*60)/binSec);
trimBins        = round(trimSec/binSec);
keptBinsSession = sessionRecBins - 2*trimBins;

winBins = round((probWinMin*60)/binSec);
halfWin = floor(winBins/2);

animals = unique(IndexUse.AnimalID);

mouseMeanA = {};
mouseMeanN = {};
mouseMeanR = {};

%% ================= MAIN LOOP =================
for a = 1:numel(animals)
    animal = animals(a);
    idxA = find(IndexUse.AnimalID == animal);
    days = unique(IndexUse.DayKey(idxA));

    dayTracesA = [];
    dayTracesN = [];
    dayTracesR = [];

    for d = 1:numel(days)
        idxD_all = idxA(IndexUse.DayKey(idxA) == days(d));
        [~,ord] = sort(IndexUse.StartSec(idxD_all));
        idxD_all = idxD_all(ord);
        if isempty(idxD_all), continue; end

        idxD = idxD_all;
        if dropFirstFileOfDay && numel(idxD)>=1
            idxD = idxD(2:end);
        end
        if numel(idxD) > useLastNFilesPerDay
            idxD = idxD(end-useLastNFilesPerDay+1:end);
        end
        if isempty(idxD), continue; end

        keptA=[]; keptN=[]; keptR=[];
        for j = 1:numel(idxD)
            T = load(IndexUse.TrainingDataDest{idxD(j)});
            if ~isfield(T,'trainingTable'), continue; end
            st = string(T.trainingTable.behavState);
            keptA=[keptA; double(st=="Not Sleep")];
            keptN=[keptN; double(st=="NREM Sleep")];
            keptR=[keptR; double(st=="REM Sleep")];
        end
        if isempty(keptA), continue; end

        [pA,pN,pR] = probSliding_MinValid(keptA,keptN,keptR,halfWin,minValidFrac);

        if blankKeptEdges
            pA([1:halfWin,end-halfWin+1:end])=NaN;
            pN([1:halfWin,end-halfWin+1:end])=NaN;
            pR([1:halfWin,end-halfWin+1:end])=NaN;
        end

        if insertGapForPlot && numel(idxD)>=2
            gapBins = round((gapMinPlot*60)/binSec);
            pDayA=[]; pDayN=[]; pDayR=[];
            cur=1;
            for j=1:numel(idxD)
                seg = cur:cur+keptBinsSession-1;
                pDayA=[pDayA; pA(seg)];
                pDayN=[pDayN; pN(seg)];
                pDayR=[pDayR; pR(seg)];
                cur=cur+keptBinsSession;
                if j<numel(idxD)
                    pDayA=[pDayA; nan(gapBins,1)];
                    pDayN=[pDayN; nan(gapBins,1)];
                    pDayR=[pDayR; nan(gapBins,1)];
                end
            end
        else
            pDayA=pA; pDayN=pN; pDayR=pR;
        end

        pDayA(end+1:nBinsPlot)=NaN;
        pDayN(end+1:nBinsPlot)=NaN;
        pDayR(end+1:nBinsPlot)=NaN;

        dayTracesA=[dayTracesA pDayA];
        dayTracesN=[dayTracesN pDayN];
        dayTracesR=[dayTracesR pDayR];
    end

    if isempty(dayTracesA), continue; end
    mouseMeanA{end+1}=mean(dayTracesA,2,'omitnan'); %#ok<AGROW>
    mouseMeanN{end+1}=mean(dayTracesN,2,'omitnan');
    mouseMeanR{end+1}=mean(dayTracesR,2,'omitnan');
end

%% ================= 2×1 PLOT =================
if isempty(mouseMeanA)
    error('No per-mouse means were computed. Check filtering + drop-first-file logic.');
end

AwakeMat=cat(2,mouseMeanA{:});
NREMMat =cat(2,mouseMeanN{:});
REMMat  =cat(2,mouseMeanR{:});

meanA=mean(AwakeMat,2,'omitnan');
meanN=mean(NREMMat,2,'omitnan');
meanR=mean(REMMat,2,'omitnan');

tHr=(0:nBinsPlot-1)'*(binSec/3600)+1;
lite=@(c)0.65*c+0.35*[1 1 1];

figure('Color','w');

% -------- Population mean --------
ax1=subplot(2,1,1); hold(ax1,'on');
plot(tHr,meanA,'Color',colAwake,'LineWidth',3);
plot(tHr,meanN,'Color',colNREM,'LineWidth',3);
plot(tHr,meanR,'Color',colREM,'LineWidth',3);
xlim([plotStartHr 4.01]); ylim([0 1]);
xlabel('Recording duration (hr)');
ylabel('Mean probability');
title('Population mean');
leg=legend({'Awake','NREM','REM'},'Location','northwest');
leg.ItemTokenSize=[8 8]; legend boxoff

% -------- Per-animal mean --------
ax2=subplot(2,1,2); hold(ax2,'on');
for i=1:numel(mouseMeanA)
    plot(tHr,mouseMeanA{i},'Color',lite(colAwake),'LineWidth',1,'HandleVisibility','off');
    plot(tHr,mouseMeanN{i},'Color',lite(colNREM),'LineWidth',1,'HandleVisibility','off');
    plot(tHr,mouseMeanR{i},'Color',lite(colREM),'LineWidth',1,'HandleVisibility','off');
end
plot(tHr,meanA,'Color',colAwake,'LineWidth',3);
plot(tHr,meanN,'Color',colNREM,'LineWidth',3);
plot(tHr,meanR,'Color',colREM,'LineWidth',3);
xlim([plotStartHr 4.01]); ylim([0 1]);
xlabel('Recording duration (hr)');
ylabel('Probability');
title('Per-animal means');
leg=legend({'Awake','NREM','REM'},'Location','northwest');
leg.ItemTokenSize=[8 8]; legend boxoff

%% ----- Save figure as vector PDF + PNG (painters) -----
set(gcf,'Renderer','painters');
set(gcf,'PaperPositionMode','auto');

outDir = fullfile(pwd,'Figures');
if ~exist(outDir,'dir'); mkdir(outDir); end

baseName = fullfile(outDir,'SleepProbability');  % no extension

% --- PDF (vector) ---
print(gcf, [baseName '.pdf'], '-dpdf', '-painters');

% --- PNG (raster) ---
print(gcf, [baseName '.png'], '-dpng', '-r300');   % 300 dpi

% optional: close after saving
close(gcf);

%% ================= FUNCTION =================
function [pA,pN,pR]=probSliding_MinValid(A,N,R,halfWin,minValidFrac)
L=numel(A); pA=nan(L,1); pN=pA; pR=pA;
fullWin=2*halfWin+1;
minValid=ceil(minValidFrac*fullWin);
for t=1:L
    i1=max(1,t-halfWin); i2=min(L,t+halfWin);
    g=~isnan(A(i1:i2));
    if sum(g)<minValid, continue; end
    pA(t)=mean(A(i1:i2)==1,'omitnan');
    pN(t)=mean(N(i1:i2)==1,'omitnan');
    pR(t)=mean(R(i1:i2)==1,'omitnan');
end
end