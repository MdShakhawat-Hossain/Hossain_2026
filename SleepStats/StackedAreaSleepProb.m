%% StackedAreaSleepProb_OneDay_FromTrainingData.m
% One-day stacked area plot (Awake=black, NREM=cyan, REM=red)
%
% Computes prob from kept TrainingData, then maps into day timeline and averages days.
% Uses ONLY real-valued bins for plotting (drops NaNs at each time bin).
%
% Run from SleepStats folder (SleepStats_FileIndex.mat present)

clear; close all; clc;

%% ================= USER SETTINGS =================
analysisHours = 4;      % how many hours from day onset to plot
binSec       = 5;      % TrainingData bin size (sec)
probWinMin   = 5;      % sliding probability window (min)

trimSec       = 270;   % trimmed off start AND end of each session (sec) - for plotting gaps
sessionRecMin = 61;    % original session duration (min) - for plotting gaps

blankSessionEdges = true;  % blank first/last halfWin in each session's prob

% Optional stim masking (needs ProcDataSrc)
doMaskStim  = false;
maskPadSec  = 0;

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

% Keep only existing TrainingData files
keep = false(height(Index),1);
for i = 1:height(Index)
    keep(i) = exist(Index.TrainingDataDest{i},'file')==2;
end
Index = Index(keep,:);
if isempty(Index), error('No TrainingData files found'); end

%% Parse filenames for day grouping: AnimalID_YYMMDD_HH_MM_SS_TrainingData.mat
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

%% Sizes
nBinsPlot      = round((analysisHours*3600)/binSec);
sessionRecBins = round((sessionRecMin*60)/binSec);
trimBins       = round(trimSec/binSec);

winBins  = max(1, round((probWinMin*60)/binSec));
halfWin  = floor(winBins/2);

animals = unique(Index.AnimalID);

%% Collect per-day traces (each day -> [nBinsPlot x 1])
dayMeansA = {};
dayMeansN = {};
dayMeansR = {};

%% ================= MAIN LOOP =================
for a = 1:numel(animals)
    animal = animals(a);
    idxA = find(Index.AnimalID == animal);
    days = unique(Index.DayKey(idxA));

    for d = 1:numel(days)
        idxD = idxA(Index.DayKey(idxA) == days(d));
        [~,ord] = sort(Index.StartSec(idxD));
        idxD = idxD(ord);

        day0 = Index.StartSec(idxD(1));

        % Day timeline vectors (with NaNs where no data)
        pDayA = nan(nBinsPlot,1);
        pDayN = nan(nBinsPlot,1);
        pDayR = nan(nBinsPlot,1);

        for j = 1:numel(idxD)
            % ----- load TrainingData -----
            tdFile = Index.TrainingDataDest{idxD(j)};
            T = load(tdFile);
            if ~isfield(T,'trainingTable') || ~ismember('behavState', T.trainingTable.Properties.VariableNames)
                continue;
            end
            st = string(T.trainingTable.behavState);

            A = double(st=="Not Sleep");
            N = double(st=="NREM Sleep");
            R = double(st=="REM Sleep");

            % Optional stim masking
            if doMaskStim && ismember('ProcDataSrc', Index.Properties.VariableNames)
                pdFile = Index.ProcDataSrc{idxD(j)};
                if ~isempty(pdFile) && exist(pdFile,'file')==2
                    stimTimes = getStimTimes(pdFile);
                    if ~isempty(stimTimes)
                        stimTimes = stimTimes(:);
                        for k = 1:numel(stimTimes)
                            tKept = stimTimes(k) - trimSec;
                            if tKept < 0 || tKept > numel(A)*binSec, continue; end
                            t1 = tKept - maskPadSec;
                            t2 = tKept + maskPadSec;
                            b1 = max(1, floor(t1/binSec)+1);
                            b2 = min(numel(A), ceil(t2/binSec)+1);
                            A(b1:b2)=NaN; N(b1:b2)=NaN; R(b1:b2)=NaN;
                        end
                    end
                end
            end

            % ----- probability on kept data (no missing-time injected here) -----
            [pA,pN,pR] = probSliding_NoNaNs(A,N,R,halfWin);

            % Optional session edge blanking
            if blankSessionEdges
                L = numel(pA);
                pA(1:min(halfWin,L)) = NaN;  pN(1:min(halfWin,L)) = NaN;  pR(1:min(halfWin,L)) = NaN;
                pA(max(1,L-halfWin+1):L) = NaN;
                pN(max(1,L-halfWin+1):L) = NaN;
                pR(max(1,L-halfWin+1):L) = NaN;
            end

            % ----- inject missing time AFTER probability by mapping into day timeline -----
            % TrainingData length corresponds to KEPT portion (≈52 min).
            L = numel(pA);

            relStartSec = Index.StartSec(idxD(j)) - day0;
            startBinFull = floor(relStartSec/binSec) + 1;    % start of 61-min block
            keptStartBin = startBinFull + trimBins;          % start of kept portion within that block
            keptEndBin   = keptStartBin + L - 1;

            % clip to plot window
            clip1 = max(1, keptStartBin);
            clip2 = min(nBinsPlot, keptEndBin);
            if clip2 < clip1, continue; end

            src1 = 1 + (clip1 - keptStartBin);
            src2 = L  - (keptEndBin - clip2);

            % fill only into NaN slots (don’t overwrite)
            segA = pDayA(clip1:clip2);  addA = pA(src1:src2);
            segN = pDayN(clip1:clip2);  addN = pN(src1:src2);
            segR = pDayR(clip1:clip2);  addR = pR(src1:src2);

            m = isnan(segA); segA(m) = addA(m);
            m = isnan(segN); segN(m) = addN(m);
            m = isnan(segR); segR(m) = addR(m);

            pDayA(clip1:clip2) = segA;
            pDayN(clip1:clip2) = segN;
            pDayR(clip1:clip2) = segR;
        end

        % Store this day trace (still has NaNs where missing)
        dayMeansA{end+1,1} = pDayA; %#ok<AGROW>
        dayMeansN{end+1,1} = pDayN; %#ok<AGROW>
        dayMeansR{end+1,1} = pDayR; %#ok<AGROW>
    end
end

if isempty(dayMeansA), error('No usable days found.'); end

%% Population mean across days (omit NaNs)
AwakeMat = cat(2, dayMeansA{:});
NREMMat  = cat(2, dayMeansN{:});
REMMat   = cat(2, dayMeansR{:});

meanA = mean(AwakeMat,2,'omitnan');
meanN = mean(NREMMat,2,'omitnan');
meanR = mean(REMMat,2,'omitnan');

%% ONLY REAL BINS: keep bins where all three are finite
good = isfinite(meanA) & isfinite(meanN) & isfinite(meanR);
t = ((0:nBinsPlot-1)'*binSec)/60; % minutes
t = t(good);
meanA = meanA(good);
meanN = meanN(good);
meanR = meanR(good);

% Renormalize so stack sums to 1 exactly
Ssum = meanA + meanN + meanR;
meanA = meanA ./ Ssum;
meanN = meanN ./ Ssum;
meanR = meanR ./ Ssum;

%% Plot stacked area (day length)
figure('Color','w');
h = area(t, [meanA meanN meanR]);
h(1).FaceColor = colAwake;
h(2).FaceColor = colNREM;
h(3).FaceColor = colREM;
set(h,'EdgeColor','none');

ylim([0 1]);
xlabel('Time from day onset (min)');
ylabel('Probability');
title(sprintf('Day-aligned stacked sleep probability (%.1f hr)', analysisHours));
legend({'Awake','NREM','REM'},'Location','best');
box off; set(gca,'TickDir','out');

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
    if isfield(P,'flags') && isfield(P.flags,'stim') && isfield(P.flags.stim,'eventTime') ...
            && ~isempty(P.flags.stim.eventTime)
        stimTimes = P.flags.stim.eventTime;
        if iscell(stimTimes), stimTimes = cell2mat(stimTimes); end
        stimTimes = stimTimes(:);
    end
end

function [pA,pN,pR] = probSliding_NoNaNs(A,N,R,halfWin)
    L = numel(A);
    pA = nan(L,1); pN = nan(L,1); pR = nan(L,1);
    for t = 1:L
        i1 = max(1,t-halfWin);
        i2 = min(L,t+halfWin);
        a = A(i1:i2); n = N(i1:i2); r = R(i1:i2);
        good = ~isnan(a);
        if ~any(good), continue; end
        a = a(good); n = n(good); r = r(good);
        pA(t) = mean(a==1);
        pN(t) = mean(n==1);
        pR(t) = mean(r==1);
    end
end
