%% TernarySleepProb_Cloud_FromTrainingData.m
% Standalone: reads TrainingData files, computes sliding-window sleep-state probabilities,
% then makes a ternary (triangle) cloud plot.
%
% Triangle corners:
%   Awake = 1   -> (0,0)
%   NREM  = 1   -> (1,0)
%   REM   = 1   -> (0.5, sqrt(3)/2)
% Opposite edge of each corner = that state's probability is 0.
%
% REQUIREMENTS:
%   - Run from your SleepStats folder (where SleepStats_FileIndex.mat lives)
%   - Index must contain TrainingDataDest (and optionally ProcDataSrc for stim masking)

clear; close all; clc;

%% ================= USER SETTINGS =================
binSec     = 5;      % scoring bin size in TrainingData (sec)
probWinMin = 5;      % sliding probability window (minutes)

% If you trimmed sessions before scoring, your trainingTable is already "kept".
% If not sure, leave these OFF; ternary cloud does NOT need missing-time injection.
blankSessionEdges = true;   % set first/last halfWin bins of each session probability to NaN

% Optional stim masking (only if Index has ProcDataSrc and ProcData has flags.stim.eventTime)
doMaskStim  = true;
trimSec     = 270;   % only used to convert stim times -> kept time (same as your pipeline)
maskPadSec  = 0;     % pad around stim time (sec)

% Plot controls
maxPoints   = 200000;   % downsample for speed/visibility (set Inf to keep all)
markerSize  = 8;
alphaVal    = 0.08;     % point transparency
% ================================================

%% Load Index
idxFile = fullfile(pwd,'SleepStats_FileIndex.mat');
if ~exist(idxFile,'file'), error('Missing SleepStats_FileIndex.mat'); end
S = load(idxFile);
Index = S.Index;

% Keep only TrainingData files that exist
keep = false(height(Index),1);
for i = 1:height(Index)
    keep(i) = exist(Index.TrainingDataDest{i},'file')==2;
end
Index = Index(keep,:);
if isempty(Index), error('No TrainingDataDest files found.'); end

%% Sliding window params
winBins = max(1, round((probWinMin*60)/binSec));
halfWin = floor(winBins/2);

%% Collect probability triplets across ALL sessions
allPA = [];
allPN = [];
allPR = [];

for i = 1:height(Index)
    tdFile = Index.TrainingDataDest{i};
    T = load(tdFile);

    if ~isfield(T,'trainingTable') || ~ismember('behavState', T.trainingTable.Properties.VariableNames)
        fprintf('Skip (missing behavState): %s\n', tdFile);
        continue;
    end

    st = string(T.trainingTable.behavState);

    % 0/1 vectors (NaNs only for stim masks, if enabled)
    A = double(st == "Not Sleep");
    N = double(st == "NREM Sleep");
    R = double(st == "REM Sleep");

    % Optional: mask stim bins
    if doMaskStim && ismember('ProcDataSrc', Index.Properties.VariableNames)
        pdFile = Index.ProcDataSrc{i};
        if ~isempty(pdFile) && exist(pdFile,'file')==2
            stimTimes = getStimTimes(pdFile);
            if ~isempty(stimTimes)
                stimTimes = stimTimes(:);
                for k = 1:numel(stimTimes)
                    tKept = stimTimes(k) - trimSec; % map stim time into kept segment time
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
    end

    % Sliding probabilities (ignore NaNs in window; denominator = #valid bins in window)
    [pA,pN,pR] = probSliding_NoNaNs(A,N,R,halfWin);

    % Optional: blank each session's edges so window never straddles session boundary
    if blankSessionEdges
        L = numel(pA);
        pA(1:min(halfWin,L)) = NaN;   pN(1:min(halfWin,L)) = NaN;   pR(1:min(halfWin,L)) = NaN;
        pA(max(1,L-halfWin+1):L) = NaN;
        pN(max(1,L-halfWin+1):L) = NaN;
        pR(max(1,L-halfWin+1):L) = NaN;
    end

    allPA = [allPA; pA(:)];
    allPN = [allPN; pN(:)];
    allPR = [allPR; pR(:)];
end

if isempty(allPA)
    error('No probability points collected. Check TrainingData files / behavState labels.');
end

%% Clean + renormalize to sum=1
good = isfinite(allPA) & isfinite(allPN) & isfinite(allPR) & ...
       (allPA>=0) & (allPN>=0) & (allPR>=0) & (allPA+allPN+allPR>0);
pA = allPA(good);
pN = allPN(good);
pR = allPR(good);

Ssum = pA + pN + pR;
pA = pA ./ Ssum;
pN = pN ./ Ssum;
pR = pR ./ Ssum;

%% Optional downsample for plotting
n = numel(pA);
if isfinite(maxPoints) && n > maxPoints
    idx = randperm(n, maxPoints);
    pA = pA(idx); pN = pN(idx); pR = pR(idx);
end

%% Map to ternary XY
x = pN + 0.5*pR;
y = (sqrt(3)/2)*pR;

%% Plot ternary cloud
figure('Color','w'); hold on;

% Triangle outline
V = [0 0; 1 0; 0.5 sqrt(3)/2; 0 0];
plot(V(:,1), V(:,2), 'k-', 'LineWidth', 1.5);

% Point cloud
scatter(x, y, markerSize, 'filled', ...
    'MarkerFaceAlpha', alphaVal, ...
    'MarkerEdgeAlpha', 0);

% Labels
text(0,0,'  Awake (p_A=1)','HorizontalAlignment','left','VerticalAlignment','top','FontSize',12);
text(1,0,'NREM (p_N=1)  ','HorizontalAlignment','right','VerticalAlignment','top','FontSize',12);
text(0.5,sqrt(3)/2,'REM (p_R=1)','HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',12);

axis equal off;
title(sprintf('Ternary cloud (probWin=%g min, bins=%ds, points=%d)', probWinMin, binSec, numel(pA)));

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

function [pA,pN,pR] = probSliding_NoNaNs(A,N,R,halfWin)
% Sliding probability; NaNs are removed from the window.
% Denominator = # valid bins in the window.
    L = numel(A);
    pA = nan(L,1); pN = nan(L,1); pR = nan(L,1);

    for t = 1:L
        i1 = max(1,t-halfWin);
        i2 = min(L,t+halfWin);

        aSeg = A(i1:i2);
        nSeg = N(i1:i2);
        rSeg = R(i1:i2);

        good = ~isnan(aSeg);    % A/N/R NaNs are synchronized in this pipeline
        if ~any(good), continue; end

        aSeg = aSeg(good);
        nSeg = nSeg(good);
        rSeg = rSeg(good);

        nValid = numel(aSeg);
        pA(t) = sum(aSeg==1)/nValid;
        pN(t) = sum(nSeg==1)/nValid;
        pR(t) = sum(rSeg==1)/nValid;
    end
end
