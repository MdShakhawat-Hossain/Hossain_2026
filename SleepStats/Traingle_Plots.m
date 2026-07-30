%% Triangle_Idea3_TransitionType_FromTrainingData.m
% FULL standalone code
%
% Triangle (ternary) plot using TrainingData sleep-score labels ONLY.
% Each point = local state composition within a sliding window:
%   fA = fraction Awake bins in window
%   fN = fraction NREM  bins in window
%   fR = fraction REM   bins in window
% (fA+fN+fR=1)
%
% Color encodes DOMINANT TRANSITION TYPE in that window:
%   1: Awake -> NREM
%   2: NREM  -> REM
%   3: REM   -> Awake
%   4: NREM  -> Awake
%   5: REM   -> NREM
%   6: Awake -> REM
%
% Windows with NO transitions are optionally plotted as "Stable" (gray).
%
% Run from SleepStats folder (SleepStats_FileIndex.mat must exist)

clear; close all; clc;

%% ================= USER SETTINGS =================
binSec = 5;            % TrainingData bin size (sec)
winMin = 5;            % sliding window length (minutes)
minValidFrac = 0.80;   % require this fraction of bins valid in window

% Plot appearance
markerSize = 40;       % BIG dots
alphaVal   = 0.85;
maxPoints  = 250000;   % downsample for speed (Inf = keep all)

% Include stable windows (no transitions)?
plotStable = true;
stableColor = [0.65 0.65 0.65];  % light gray

% Transition colors (high contrast, chosen to be distinct)
% 1 A->N : blue
% 2 N->R : red
% 3 R->A : purple
% 4 N->A : black/gray
% 5 R->N : teal
% 6 A->R : orange
trColors = [
    0.20 0.55 1.00;   % 1 Awake->NREM
    1.00 0.05 0.05;   % 2 NREM->REM
    0.55 0.00 0.70;   % 3 REM->Awake
    0.10 0.10 0.10;   % 4 NREM->Awake
    0.00 0.70 0.70;   % 5 REM->NREM
    1.00 0.55 0.00;   % 6 Awake->REM
];

% Legend labels
trLabels = {'Awake→NREM','NREM→REM','REM→Awake','NREM→Awake','REM→NREM','Awake→REM'};
%% ================================================

%% Load Index
idxFile = fullfile(pwd,'SleepStats_FileIndex.mat');
if ~exist(idxFile,'file')
    error('Missing SleepStats_FileIndex.mat (run from SleepStats folder).');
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

%% Sliding window params
winBins = max(1, round((winMin*60)/binSec));
halfWin = floor(winBins/2);
fprintf('Window = %g min (%d bins), minValidFrac=%g\n', winMin, winBins, minValidFrac);

%% Collect composition + dominant transition type
allF   = [];   % [fA fN fR]
allDom = [];   % dominant transition code (1-6), or 0 for stable/no transitions
allTR  = [];   % transition rate (optional, for debugging)

for i = 1:height(Index)
    tdFile = Index.TrainingDataDest{i};
    T = load(tdFile);

    if ~isfield(T,'trainingTable') || ~ismember('behavState', T.trainingTable.Properties.VariableNames)
        continue;
    end

    st = string(T.trainingTable.behavState);

    % Encode labels: 1=Awake, 2=NREM, 3=REM
    lab = nan(numel(st),1);
    lab(st=="Not Sleep")  = 1;
    lab(st=="NREM Sleep") = 2;
    lab(st=="REM Sleep")  = 3;

    if all(isnan(lab))
        continue;
    end

    [fA,fN,fR,trRate,domTr] = slidingCompositionAndDomTransition(lab, halfWin, minValidFrac);

    F = [fA fN fR];
    good = all(isfinite(F),2) & isfinite(trRate) & isfinite(domTr);

    allF   = [allF;   F(good,:)]; %#ok<AGROW>
    allDom = [allDom; domTr(good)]; %#ok<AGROW>
    allTR  = [allTR;  trRate(good)]; %#ok<AGROW>
end

if isempty(allF)
    error('No valid windows collected. Try lowering minValidFrac or winMin.');
end

%% Optional downsample (keep label distribution roughly)
if isfinite(maxPoints) && size(allF,1) > maxPoints
    idx = randperm(size(allF,1), maxPoints);
    allF   = allF(idx,:);
    allDom = allDom(idx,:);
    allTR  = allTR(idx,:);
end

%% Map to triangle coordinates
% Awake corner = (0,0), NREM corner = (1,0), REM corner = (0.5, sqrt(3)/2)
x = allF(:,2) + 0.5*allF(:,3);
y = (sqrt(3)/2) * allF(:,3);

%% Plot
figure('Color','w'); hold on;

plotTernaryFrame();

% Plot stable (dom=0) first so colored transitions sit on top
if plotStable
    idx0 = (allDom==0);
    if any(idx0)
        scatter(x(idx0), y(idx0), markerSize, stableColor, 'filled', ...
            'MarkerFaceAlpha', alphaVal*0.6, 'MarkerEdgeAlpha', 0);
    end
end

% Plot each transition type
hSc = gobjects(6,1);
for k = 1:6
    idxk = (allDom==k);
    if any(idxk)
        hSc(k) = scatter(x(idxk), y(idxk), markerSize, trColors(k,:), 'filled', ...
            'MarkerFaceAlpha', alphaVal, 'MarkerEdgeAlpha', 0);
    else
        hSc(k) = scatter(nan, nan, markerSize, trColors(k,:), 'filled'); %#ok<NASGU>
    end
end

% Legend
if plotStable
    hStable = scatter(nan,nan,markerSize,stableColor,'filled');
    legend([hStable; hSc(:)], [{'Stable (no transitions)'}; trLabels(:)], ...
        'Location','bestoutside');
else
    legend(hSc(:), trLabels(:), 'Location','bestoutside');
end

title(sprintf('Triangle: local composition colored by dominant transition (%g min window)', winMin));

%% ================= FUNCTIONS =================

function plotTernaryFrame()
    V = [0 0; 1 0; 0.5 sqrt(3)/2; 0 0];
    plot(V(:,1), V(:,2), 'k-', 'LineWidth', 2);

    text(0,0,'  Awake','HorizontalAlignment','left','VerticalAlignment','top','FontSize',12);
    text(1,0,'NREM  ','HorizontalAlignment','right','VerticalAlignment','top','FontSize',12);
    text(0.5,sqrt(3)/2,'REM','HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',12);

    axis equal off;
end

function [fA,fN,fR,trRate,domTr] = slidingCompositionAndDomTransition(lab, halfWin, minValidFrac)
% Computes:
%   - fA,fN,fR: composition fractions in window (sum=1)
%   - trRate: transition rate in window (#changes/(valid-1))
%   - domTr: dominant transition code (1-6), or 0 if no transitions
%
% lab: vector with 1=Awake,2=NREM,3=REM, NaN=invalid

    L = numel(lab);
    fA = nan(L,1); fN = nan(L,1); fR = nan(L,1);
    trRate = nan(L,1);
    domTr  = nan(L,1);

    fullWin = 2*halfWin + 1;
    minValid = max(1, ceil(minValidFrac * fullWin));

    % Transition code map (rows=from, cols=to), A=1,N=2,R=3
    % codes:
    % 1 A->N, 2 N->R, 3 R->A, 4 N->A, 5 R->N, 6 A->R
    trMap = [0 1 6;
             4 0 2;
             3 5 0];

    for t = 1:L
        i1 = max(1, t-halfWin);
        i2 = min(L, t+halfWin);

        seg = lab(i1:i2);
        seg = seg(isfinite(seg));

        if numel(seg) < minValid
            continue;
        end

        % Composition
        fA(t) = mean(seg==1);
        fN(t) = mean(seg==2);
        fR(t) = mean(seg==3);

        Ssum = fA(t)+fN(t)+fR(t);
        if Ssum <= 0, continue; end
        fA(t)=fA(t)/Ssum; fN(t)=fN(t)/Ssum; fR(t)=fR(t)/Ssum;

        % Transitions
        if numel(seg) < 2
            trRate(t) = 0;
            domTr(t) = 0;
            continue;
        end

        chg = find(diff(seg)~=0);
        trRate(t) = numel(chg) / max(1, numel(seg)-1);

        if isempty(chg)
            domTr(t) = 0; % stable
            continue;
        end

        % Count each transition type
        counts = zeros(6,1);
        for k = 1:numel(chg)
            from = seg(chg(k));
            to   = seg(chg(k)+1);
            code = trMap(from,to);
            if code>0
                counts(code) = counts(code) + 1;
            end
        end

        [mxCount, mxCode] = max(counts);
        if mxCount > 0
            domTr(t) = mxCode;
        else
            domTr(t) = 0;
        end
    end
end
