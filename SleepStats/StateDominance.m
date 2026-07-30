%% StateDominance_FromTrainingData_ColorCoded.m
% High-contrast state-dominance plot
%   Awake = black
%   NREM  = cyan
%   REM   = red

clear; close all; clc;

%% ================= USER SETTINGS =================
binSec     = 5;      % scoring bin size (sec)
probWinMin = 5;      % probability window (min)

blankSessionEdges = true;

maxPoints  = 250000;   % downsample for plotting (Inf = keep all)
markerSize = 10;
alphaVal   = 0.25;
%% ================================================

%% Load Index
idxFile = fullfile(pwd,'SleepStats_FileIndex.mat');
S = load(idxFile);
Index = S.Index;

% Keep only valid TrainingData files
keep = false(height(Index),1);
for i = 1:height(Index)
    keep(i) = exist(Index.TrainingDataDest{i},'file')==2;
end
Index = Index(keep,:);
if isempty(Index), error('No TrainingData files found'); end

%% Sliding window params
winBins = max(1, round((probWinMin*60)/binSec));
halfWin = floor(winBins/2);

%% Collect probabilities
allPA = [];
allPN = [];
allPR = [];

for i = 1:height(Index)
    T = load(Index.TrainingDataDest{i});
    if ~isfield(T,'trainingTable'), continue; end

    st = string(T.trainingTable.behavState);

    A = double(st=="Not Sleep");
    N = double(st=="NREM Sleep");
    R = double(st=="REM Sleep");

    [pA,pN,pR] = probSliding_NoNaNs(A,N,R,halfWin);

    if blankSessionEdges
        L = numel(pA);
        pA(1:halfWin) = NaN;  pN(1:halfWin) = NaN;  pR(1:halfWin) = NaN;
        pA(end-halfWin+1:end) = NaN;
        pN(end-halfWin+1:end) = NaN;
        pR(end-halfWin+1:end) = NaN;
    end

    allPA = [allPA; pA(:)];
    allPN = [allPN; pN(:)];
    allPR = [allPR; pR(:)];
end

%% Clean & renormalize
P = [allPA allPN allPR];
good = all(isfinite(P),2) & all(P>=0,2) & sum(P,2)>0;
P = P(good,:);
P = P ./ sum(P,2);

pA = P(:,1);
pN = P(:,2);
pR = P(:,3);

%% Dominance coordinates
x = pN - pA;
y = pR - pA;

%% Dominant state per point
[~,dom] = max([pA pN pR],[],2);  
% 1 = Awake, 2 = NREM, 3 = REM

%% Downsample for plotting
n = numel(x);
if isfinite(maxPoints) && n > maxPoints
    idx = randperm(n,maxPoints);
    x = x(idx); y = y(idx); dom = dom(idx);
end

%% Colors (high contrast)
colAwake = [0 0 0];        % black
colNREM  = [0 0.75 0.90];  % cyan/blue
colREM   = [1 0 0];        % red

%% Plot
figure('Color','w'); hold on;

scatter(x(dom==1), y(dom==1), markerSize, colAwake, ...
    'filled','MarkerFaceAlpha',alphaVal,'MarkerEdgeAlpha',0);
scatter(x(dom==2), y(dom==2), markerSize, colNREM, ...
    'filled','MarkerFaceAlpha',alphaVal,'MarkerEdgeAlpha',0);
scatter(x(dom==3), y(dom==3), markerSize, colREM, ...
    'filled','MarkerFaceAlpha',alphaVal,'MarkerEdgeAlpha',0);

xline(0,'k-'); yline(0,'k-');

% Theoretical bounds
plot([-1 1 0 -1],[-1 0 1 -1],'k--','LineWidth',1);

xlabel('p(NREM) − p(Awake)');
ylabel('p(REM) − p(Awake)');
title('Sleep-state dominance (high-contrast)');

legend({'Awake-dominated','NREM-dominated','REM-dominated'}, ...
       'Location','northwest');

axis square;
xlim([-1 1]); ylim([-1 1]);
box off; set(gca,'TickDir','out');

%% ================= FUNCTION =================
function [pA,pN,pR] = probSliding_NoNaNs(A,N,R,halfWin)
    L = numel(A);
    pA = nan(L,1); pN = nan(L,1); pR = nan(L,1);
    for t = 1:L
        i1 = max(1,t-halfWin);
        i2 = min(L,t+halfWin);
        a = A(i1:i2); n = N(i1:i2); r = R(i1:i2);
        good = ~isnan(a);
        if ~any(good), continue; end
        a=a(good); n=n(good); r=r(good);
        pA(t) = mean(a==1);
        pN(t) = mean(n==1);
        pR(t) = mean(r==1);
    end
end
