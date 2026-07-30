%% SleepProb_Simple_PostInjectMissing.m
% RUN FROM SleepStats FOLDER
%
% SIMPLE + CORRECT:
%   1) Compute probability on concatenated KEPT data only (52-min chunks),
%      exactly like injectMissingTime == false.
%   2) AFTER probability is computed, inject missing time (trim + gaps) ONLY
%      for plotting by mapping each session’s kept-probability back into a
%      61-min timeline with NaNs at trims and gaps.
%
% MODS (your request):
%   - Remove the FIRST FILE of each day completely (skip for everything).
%   - From remaining files, keep ONLY the LAST 3 files of the day.
%   - Plot starts at 1 hr (xlim [1 ...]) to show we are not using first-hr data.

clear; close all; clc;

%% ================= USER SETTINGS =================
analysisHours = 4;          % total timeline duration from day onset (hours)
plotStartHr  = 0;          % show plot starting at 1 hr (not 0)

binSec       = 5;          % sleep scoring bin size (seconds)
probWinMin   = 5;          % probability window (minutes)

trimSec       = 270;       % trimmed off start AND end of each session (seconds)
sessionRecMin = 61;        % original recording length per session (minutes)
maskPadSec    = 0;         % optional padding around stim times (seconds)

% IMPORTANT:
% If you want the plot to reflect true time (including trims+gaps), keep this true.
injectMissingTime = false;  % true: plot with trims+gaps as NaN; false: plot concatenated kept only

% Selection rules (NEW)
dropFirstFileOfDay   = true;  % remove the first session file entirely
useLastNFilesPerDay  = 3;     % keep last 3 files AFTER dropping first

% Sliding probability settings
minValidFrac   = 0.85;     % require >= this fraction of full window valid (handles stim-masked NaNs)
blankKeptEdges = true;     % blank +/- halfWin at very start/end of each DAY-kept stream

% Colors
colAwake = [0 0 0];
colNREM  = [0 0.75 0.90];
colREM   = [1 0 0];
%% ================================================

%% Load Index
idxFile = fullfile(pwd,'SleepStats_FileIndex.mat');
if ~exist(idxFile,'file'), error('Missing SleepStats_FileIndex.mat'); end
S = load(idxFile);
Index = S.Index;

% Keep only files that exist
keep = false(height(Index),1);
for i = 1:height(Index)
    keep(i) = exist(Index.TrainingDataDest{i},'file')==2;
end
Index = Index(keep,:);
if isempty(Index), error('No TrainingDataDest files found.'); end

%% Parse filenames: AnimalID_YYMMDD_HH_MM_SS_TrainingData.mat
Index.AnimalID = strings(height(Index),1);
Index.DayKey   = strings(height(Index),1);
Index.StartSec = nan(height(Index),1);

bad = false(height(Index),1);
for i = 1:height(Index)
    [~,nm] = fileparts(Index.TrainingDataDest{i});
    nm = erase(nm,'_TrainingData');

    tok = regexp(nm, '^(?<animal>.+)_(?<date>\d{6})_(?<hh>\d{2})_(?<mm>\d{2})_(?<ss>\d{2})$', 'names');
    if isempty(tok), bad(i)=true; continue; end

    Index.AnimalID(i) = string(tok.animal);
    Index.DayKey(i)   = string(tok.animal) + "_" + string(tok.date);
    Index.StartSec(i) = str2double(tok.hh)*3600 + str2double(tok.mm)*60 + str2double(tok.ss);
end
Index(bad,:) = [];
if isempty(Index), error('No parsable filenames.'); end

%% Sizes
nBinsPlot       = round((analysisHours*3600)/binSec);
sessionRecBins  = round((sessionRecMin*60)/binSec);   % 61 min bins
trimBins        = round(trimSec/binSec);              % 270s trim bins
keptBinsSession = sessionRecBins - 2*trimBins;        % kept portion per session (52 min)

winBins  = max(1, round((probWinMin*60)/binSec));
halfWin  = floor(winBins/2);

animals = unique(Index.AnimalID);

mouseMeanA = {};
mouseMeanN = {};
mouseMeanR = {};

%% ================= MAIN LOOP =================
for a = 1:numel(animals)
    animal = animals(a);
    idxA = find(Index.AnimalID == animal);
    days = unique(Index.DayKey(idxA));

    dayTracesA = [];
    dayTracesN = [];
    dayTracesR = [];

    for d = 1:numel(days)

        % All sessions of the day for THIS animal
        idxD_all = idxA(Index.DayKey(idxA) == days(d));
        [~,ord]  = sort(Index.StartSec(idxD_all));
        idxD_all = idxD_all(ord);

        if isempty(idxD_all)
            continue;
        end

        % Day reference = TRUE first file start time (even if we later drop it)
        day0 = Index.StartSec(idxD_all(1));

        % ---- Apply selection rules: drop first file, then keep last 3 ----
        idxD = idxD_all;

        if dropFirstFileOfDay && numel(idxD) >= 1
            idxD = idxD(2:end);
        end

        if numel(idxD) > useLastNFilesPerDay
            idxD = idxD(end-useLastNFilesPerDay+1:end);
        end

        if isempty(idxD)
            continue;
        end

        % ---------- PASS 1: build one continuous KEPT stream for the day ----------
        keptA = [];
        keptN = [];
        keptR = [];

        usedIdxD = [];  % which sessions actually appended (in order)

        for j = 1:numel(idxD)
            tdFile = Index.TrainingDataDest{idxD(j)};
            T = load(tdFile);

            if ~isfield(T,'trainingTable') || ~ismember('behavState', T.trainingTable.Properties.VariableNames)
                fprintf('Missing behavState in %s (skip)\n', tdFile);
                continue;
            end

            st = string(T.trainingTable.behavState);

            % 0/1 vectors for the kept segment (52 min)
            A = double(st == "Not Sleep");
            N = double(st == "NREM Sleep");
            R = double(st == "REM Sleep");

            % Mask stim bins INSIDE the kept stream only
            pdFile = "";
            if ismember('ProcDataSrc', Index.Properties.VariableNames)
                pdFile = Index.ProcDataSrc{idxD(j)};
            end
            if ~isempty(pdFile) && strlength(string(pdFile))>0 && exist(pdFile,'file')==2
                stimTimes = getStimTimes(pdFile);
                if ~isempty(stimTimes)
                    stimTimes = stimTimes(:);
                    for k = 1:numel(stimTimes)
                        tKept = stimTimes(k) - trimSec; % time into kept segment
                        if tKept < 0 || tKept > numel(A)*binSec
                            continue;
                        end
                        t1 = tKept - maskPadSec;
                        t2 = tKept + maskPadSec;
                        b1 = max(1, floor(t1/binSec)+1);
                        b2 = min(numel(A), ceil(t2/binSec)+1);
                        A(b1:b2) = NaN; N(b1:b2) = NaN; R(b1:b2) = NaN;
                    end
                end
            end

            % Append kept data (no injected missing time here)
            keptA = [keptA; A(:)];
            keptN = [keptN; N(:)];
            keptR = [keptR; R(:)];

            usedIdxD(end+1,1) = idxD(j); %#ok<AGROW>
        end

        if isempty(keptA)
            continue;
        end

        % ---------- PASS 2: compute probability on the KEPT stream ----------
        [pKeptA,pKeptN,pKeptR] = probSliding_MinValid(keptA, keptN, keptR, halfWin, minValidFrac);

        % Optional: blank edges of the day-kept stream
        if blankKeptEdges
            Lk = numel(pKeptA);
            pKeptA(1:min(halfWin,Lk)) = NaN;  pKeptN(1:min(halfWin,Lk)) = NaN;  pKeptR(1:min(halfWin,Lk)) = NaN;
            pKeptA(max(1,Lk-halfWin+1):Lk) = NaN;
            pKeptN(max(1,Lk-halfWin+1):Lk) = NaN;
            pKeptR(max(1,Lk-halfWin+1):Lk) = NaN;
        end

        % ---------- PASS 3: build day vectors for plotting ----------
        if injectMissingTime
            % Full day timeline (NaNs hold trims+gaps)
            pDayA = nan(nBinsPlot,1);
            pDayN = nan(nBinsPlot,1);
            pDayR = nan(nBinsPlot,1);

            keptCursor = 1; % cursor into pKept*

            for j = 1:numel(usedIdxD)
                if keptCursor > numel(pKeptA)
                    break;
                end

                % We appended full kept chunk for each used session
                nUse = min(keptBinsSession, numel(pKeptA) - keptCursor + 1);

                % Session start in full 61-min timeline, relative to TRUE day0
                relStartSec  = Index.StartSec(usedIdxD(j)) - day0;
                startBinFull = floor(relStartSec/binSec) + 1;  % 1st bin of 61-min block
                keptStartBin = startBinFull + trimBins;        % kept begins after trim
                keptEndBin   = keptStartBin + nUse - 1;

                % Clip to analysis window
                clip1 = max(1, keptStartBin);
                clip2 = min(nBinsPlot, keptEndBin);
                if clip2 >= clip1
                    src1 = keptCursor + (clip1 - keptStartBin);
                    src2 = keptCursor + (clip2 - keptStartBin);

                    pDayA(clip1:clip2) = pKeptA(src1:src2);
                    pDayN(clip1:clip2) = pKeptN(src1:src2);
                    pDayR(clip1:clip2) = pKeptR(src1:src2);
                end

                keptCursor = keptCursor + keptBinsSession;
            end

        else
            % Concatenated kept only (no time gaps). NOTE: x-axis is "kept time".
            pDayA = pKeptA(:);
            pDayN = pKeptN(:);
            pDayR = pKeptR(:);

            % Clip/pad to plot window length
            if numel(pDayA) >= nBinsPlot
                pDayA = pDayA(1:nBinsPlot);
                pDayN = pDayN(1:nBinsPlot);
                pDayR = pDayR(1:nBinsPlot);
            else
                pDayA(end+1:nBinsPlot,1) = NaN;
                pDayN(end+1:nBinsPlot,1) = NaN;
                pDayR(end+1:nBinsPlot,1) = NaN;
            end
        end

        % Store day traces for this animal
        dayTracesA = [dayTracesA pDayA];
        dayTracesN = [dayTracesN pDayN];
        dayTracesR = [dayTracesR pDayR];
    end

    if isempty(dayTracesA)
        fprintf('Mouse %s: no usable days.\n', animal);
        continue;
    end

    mouseMeanA{end+1,1} = mean(dayTracesA,2,'omitnan'); %#ok<AGROW>
    mouseMeanN{end+1,1} = mean(dayTracesN,2,'omitnan');
    mouseMeanR{end+1,1} = mean(dayTracesR,2,'omitnan');
end

if isempty(mouseMeanA), error('No usable mice.'); end

%% Population mean plot
AwakeMat = cat(2, mouseMeanA{:});
NREMMat  = cat(2, mouseMeanN{:});
REMMat   = cat(2, mouseMeanR{:});

meanA = mean(AwakeMat,2,'omitnan');
meanN = mean(NREMMat,2,'omitnan');
meanR = mean(REMMat,2,'omitnan');

tHr = ((((0:nBinsPlot-1)'*binSec)/60) + 60)/60 ; % 71.5 minutes padded for the 1st hr

figure('Color','w'); 
hold on;
plot(tHr, meanA, 'Color', colAwake, 'LineWidth', 3);
plot(tHr, meanN, 'Color', colNREM,  'LineWidth', 3);
plot(tHr, meanR, 'Color', colREM,   'LineWidth', 3);

xlim([plotStartHr analysisHours]); ylim([0 1]);
xlabel('Time from recording onset (hr)');
ylabel('mean probability');
title('Sleep probability');
axis square
legend({'Awake','NREM','REM'},'Location','northwest');legend('boxoff')
% box off; set(gca,'TickDir','out');
%% ================= FUNCTIONS =================

function stimTimes = getStimTimes(procFile)
    stimTimes = [];
    try
        S = load(procFile);
    catch
        return;
    end
    if isfield(S,'ProcData')
        P = S.ProcData;
    else
        fn = fieldnames(S);
        P = S.(fn{1});
    end
    if isfield(P,'flags') && isfield(P.flags,'stim') && ...
       isfield(P.flags.stim,'eventTime') && ~isempty(P.flags.stim.eventTime)
        stimTimes = P.flags.stim.eventTime;
        if iscell(stimTimes), stimTimes = cell2mat(stimTimes); end
        stimTimes = stimTimes(:);
    end
end

function [pA,pN,pR] = probSliding_MinValid(A,N,R,halfWin,minValidFrac)
% Sliding probability with NaNs allowed (for stim masks), requiring enough valid bins.

    if nargin < 5 || isempty(minValidFrac)
        minValidFrac = 0.8;
    end

    L = numel(A);
    pA = nan(L,1); pN = nan(L,1); pR = nan(L,1);

    fullWin  = 2*halfWin + 1;
    minValid = max(1, ceil(minValidFrac * fullWin));

    for t = 1:L
        i1 = max(1,t-halfWin);
        i2 = min(L,t+halfWin);

        aSeg = A(i1:i2);
        nSeg = N(i1:i2);
        rSeg = R(i1:i2);

        good = ~isnan(aSeg);
        if sum(good) < minValid
            continue;
        end

        aSeg = aSeg(good);
        nSeg = nSeg(good);
        rSeg = rSeg(good);

        pA(t) = mean(aSeg==1);
        pN(t) = mean(nSeg==1);
        pR(t) = mean(rSeg==1);
    end
end
