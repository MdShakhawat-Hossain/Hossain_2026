%% Ternary_ActualTimePerAnimal_CornersOnly.m
% Clean triangular plot:
%   - One point per animal
%   - Corner labels ONLY (Awake / NREM / REM)
%   - No text inside the triangle
%
% Color = dominant state by total time
%
% Run from SleepStats folder (SleepStats_FileIndex.mat must exist)

clear; close all; clc;

%% ================= USER SETTINGS =================
binSec = 5;                 % sleep-score bin duration (seconds)
minTotalMin = 10;           % exclude animals with < this many minutes total

% Colors (same convention you asked for)
colAwake = [0 0 0];         % black
colNREM  = [0 0.75 0.90];   % cyan-blue
colREM   = [1 0 0];         % red

% Marker appearance
markerSize = 120;
alphaVal   = 0.90;
sizeByTotalTime = true;
baseMarkerSize = 90;
%% ================================================

%% Load Index
idxFile = fullfile(pwd,'SleepStats_FileIndex.mat');
if ~exist(idxFile,'file')
    error('Missing SleepStats_FileIndex.mat');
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

%% Parse AnimalID from filename
Index.AnimalID = strings(height(Index),1);
bad = false(height(Index),1);

for i = 1:height(Index)
    [~,nm] = fileparts(Index.TrainingDataDest{i});
    nm = erase(nm,'_TrainingData');
    tok = regexp(nm,...
        '^(?<animal>.+)_(?<date>\d{6})_(?<hh>\d{2})_(?<mm>\d{2})_(?<ss>\d{2})$',...
        'names');
    if isempty(tok), bad(i)=true; continue; end
    Index.AnimalID(i) = string(tok.animal);
end
Index(bad,:) = [];
if isempty(Index), error('No parsable filenames.'); end

animals = unique(Index.AnimalID);

%% Accumulate per-animal bin counts
A_bins = zeros(numel(animals),1);
N_bins = zeros(numel(animals),1);
R_bins = zeros(numel(animals),1);
V_bins = zeros(numel(animals),1);

for a = 1:numel(animals)
    idxA = find(Index.AnimalID == animals(a));
    for j = 1:numel(idxA)
        T = load(Index.TrainingDataDest{idxA(j)});
        if ~isfield(T,'trainingTable') || ...
           ~ismember('behavState', T.trainingTable.Properties.VariableNames)
            continue;
        end

        st = string(T.trainingTable.behavState);
        isA = (st=="Not Sleep");
        isN = (st=="NREM Sleep");
        isR = (st=="REM Sleep");
        valid = isA | isN | isR;

        A_bins(a) = A_bins(a) + sum(isA);
        N_bins(a) = N_bins(a) + sum(isN);
        R_bins(a) = R_bins(a) + sum(isR);
        V_bins(a) = V_bins(a) + sum(valid);
    end
end

% Convert to hours
A_hr = A_bins * binSec / 3600;
N_hr = N_bins * binSec / 3600;
R_hr = R_bins * binSec / 3600;
T_hr = V_bins * binSec / 3600;

% Drop animals with too little data
keepA = (T_hr * 60) >= minTotalMin;
animals = animals(keepA);
A_hr = A_hr(keepA);
N_hr = N_hr(keepA);
R_hr = R_hr(keepA);
T_hr = T_hr(keepA);

if isempty(animals)
    error('No animals passed minTotalMin = %g minutes.', minTotalMin);
end

%% Fractions for ternary geometry
Ssum = A_hr + N_hr + R_hr;
fA = A_hr ./ Ssum;
fN = N_hr ./ Ssum;
fR = R_hr ./ Ssum;

% Map to triangle coordinates
x = fN + 0.5*fR;
y = (sqrt(3)/2) * fR;

%% Color by dominant state
[~,dom] = max([A_hr N_hr R_hr],[],2);
C = zeros(numel(dom),3);
C(dom==1,:) = repmat(colAwake, sum(dom==1), 1);
C(dom==2,:) = repmat(colNREM,  sum(dom==2), 1);
C(dom==3,:) = repmat(colREM,   sum(dom==3), 1);

%% Marker sizes
if sizeByTotalTime
    s = baseMarkerSize * (0.6 + 1.4*(T_hr / max(T_hr)));
else
    s = markerSize * ones(size(T_hr));
end

%% Plot
figure('Color','w'); hold on;

% Triangle frame
V = [0 0; 1 0; 0.5 sqrt(3)/2; 0 0];
plot(V(:,1),V(:,2),'k-','LineWidth',2);

% Scatter points
scatter(x, y, s, C, 'filled', ...
    'MarkerFaceAlpha', alphaVal, 'MarkerEdgeAlpha', 0);

% Corner labels ONLY
text(0,0,'  Awake','HorizontalAlignment','left','VerticalAlignment','top','FontSize',12);
text(1,0,'NREM  ','HorizontalAlignment','right','VerticalAlignment','top','FontSize',12);
text(0.5,sqrt(3)/2,'REM','HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',12);

axis equal off;
% title('Per-animal sleep composition');

% Optional legend (comment out if undesired)
h1 = scatter(nan,nan,baseMarkerSize,colAwake,'filled');
h2 = scatter(nan,nan,baseMarkerSize,colNREM,'filled');
h3 = scatter(nan,nan,baseMarkerSize,colREM,'filled');
% legend([h1 h2 h3], {'Awake-dominant','NREM-dominant','REM-dominant'}, ...
%        'Location','bestoutside');
