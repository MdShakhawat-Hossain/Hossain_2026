%% Ternary_TimeFractions_FromTrainingData.m
% Triangular plot where each vertex corresponds to fraction of time
% spent in Awake / NREM / REM.
%
% From TrainingData sleep scoring labels (behavState):
%   Awake = "Not Sleep"
%   NREM  = "NREM Sleep"
%   REM   = "REM Sleep"
%
% Outputs:
%   (1) Ternary: one point per session
%   (2) Ternary: one point per day (sessions merged)
%
% Run from SleepStats folder (SleepStats_FileIndex.mat must exist)

clear; close all; clc;

%% ================= USER SETTINGS =================
binSec = 5;                 % TrainingData bin size (sec)
minTotalMin = 5;            % exclude sessions/days with < this many minutes of scored data
maxPointsSession = 5000;    % downsample session points for readability (Inf = keep all)
%% ================================================

%% Load Index
idxFile = fullfile(pwd,'SleepStats_FileIndex.mat');
if ~exist(idxFile,'file'), error('Missing SleepStats_FileIndex.mat'); end
S = load(idxFile);
Index = S.Index;

% Keep only valid TrainingData files
keep = false(height(Index),1);
for i = 1:height(Index)
    keep(i) = exist(Index.TrainingDataDest{i},'file')==2;
end
Index = Index(keep,:);
if isempty(Index), error('No TrainingData files found'); end

%% Parse filenames to get AnimalID and DayKey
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

%% ------------------- 1) SESSION-LEVEL FRACTIONS -------------------
F_sess = [];   % [fA fN fR]
sessInfo = strings(0,1);

for i = 1:height(Index)
    T = load(Index.TrainingDataDest{i});
    if ~isfield(T,'trainingTable') || ~ismember('behavState', T.trainingTable.Properties.VariableNames)
        continue;
    end
    st = string(T.trainingTable.behavState);

    % valid bins = those that match one of the 3 labels
    isA = (st=="Not Sleep");
    isN = (st=="NREM Sleep");
    isR = (st=="REM Sleep");
    valid = isA | isN | isR;

    nValid = sum(valid);
    if nValid * binSec < minTotalMin*60
        continue;
    end

    fA = sum(isA) / nValid;
    fN = sum(isN) / nValid;
    fR = sum(isR) / nValid;

    % normalize safety
    Ssum = fA+fN+fR;
    if Ssum<=0, continue; end
    F_sess(end+1,:) = [fA fN fR] ./ Ssum; %#ok<AGROW>
    sessInfo(end+1,1) = Index.DayKey(i); %#ok<AGROW>
end

if isempty(F_sess)
    error('No sessions passed the minimum data threshold.');
end

% optional downsample for readability
if isfinite(maxPointsSession) && size(F_sess,1) > maxPointsSession
    idx = randperm(size(F_sess,1), maxPointsSession);
    F_sess = F_sess(idx,:);
    sessInfo = sessInfo(idx,:);
end

%% ------------------- 2) DAY-LEVEL FRACTIONS -------------------
dayKeys = unique(Index.DayKey);
F_day = nan(numel(dayKeys),3);

for d = 1:numel(dayKeys)
    dk = dayKeys(d);

    % collect labels for all sessions of this day
    isA_all = 0; isN_all = 0; isR_all = 0; nValid_all = 0;

    idxD = find(Index.DayKey == dk);
    for j = 1:numel(idxD)
        T = load(Index.TrainingDataDest{idxD(j)});
        if ~isfield(T,'trainingTable') || ~ismember('behavState', T.trainingTable.Properties.VariableNames)
            continue;
        end
        st = string(T.trainingTable.behavState);

        isA = (st=="Not Sleep");
        isN = (st=="NREM Sleep");
        isR = (st=="REM Sleep");
        valid = isA | isN | isR;

        isA_all = isA_all + sum(isA);
        isN_all = isN_all + sum(isN);
        isR_all = isR_all + sum(isR);
        nValid_all = nValid_all + sum(valid);
    end

    if nValid_all * binSec < minTotalMin*60
        continue;
    end

    fA = isA_all / nValid_all;
    fN = isN_all / nValid_all;
    fR = isR_all / nValid_all;

    Ssum = fA+fN+fR;
    if Ssum<=0, continue; end
    F_day(d,:) = [fA fN fR] ./ Ssum;
end

F_day = F_day(all(isfinite(F_day),2),:);
if isempty(F_day)
    warning('No days passed the minimum data threshold (day plot will be empty).');
end

%% ------------------- Plot both -------------------
figure('Color','w');

% subplot(1,2,1);
% plotTernaryTimeFractions(F_sess, 'Session-level composition');

% subplot(1,2,2);
plotTernaryTimeFractions(F_day, ' ');
axis square

%% ================= FUNCTIONS =================

function plotTernaryTimeFractions(F, ttl)
% F = [fA fN fR], rows sum to 1
% Map to XY in equilateral triangle
    if isempty(F)
        axis off;
        title([ttl ' (no data)']);
        return;
    end

    fA = F(:,1); fN = F(:,2); fR = F(:,3);

    x = fN + 0.5*fR;
    y = (sqrt(3)/2) * fR;

    hold on;
    V = [0 0; 1 0; 0.5 sqrt(3)/2; 0 0];
    plot(V(:,1),V(:,2),'k-','LineWidth',2);

    scatter(x,y,35,'filled','MarkerFaceAlpha',0.55,'MarkerEdgeAlpha',0);

    text(0,0,'  Awake','HorizontalAlignment','left','VerticalAlignment','top','FontSize',12);
    text(1,0,'NREM  ','HorizontalAlignment','right','VerticalAlignment','top','FontSize',12);
    text(0.5,sqrt(3)/2,'REM','HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',12);

    axis equal off;
    title(ttl);
end
