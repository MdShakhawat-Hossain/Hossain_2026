function Plot_NE_CBV_Pupil_Whisk_Stim(animalIDs, saveDir, sleepCat, varargin)

%% ======================= INPUTS =======================
if nargin < 2 || isempty(saveDir)
    saveDir = pwd;
end



% Create subfolder for this plot set
outDir = fullfile(saveDir, ['NE_CBV_Pupil_Whisk']);

if ~exist(outDir, 'dir')
    mkdir(outDir);
end


if nargin < 3 || isempty(sleepCat)
    sleepCat = 'All';
end

p = inputParser;
addParameter(p,'rootDir',pwd,@(s)ischar(s)||isstring(s));
addParameter(p,'preWin',[-5 -1],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'postWin',[0 5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'xLims',[-5 15],@(x)isnumeric(x)&&numel(x)==2);

addParameter(p,'stimLeftYLim',[],@(x)isnumeric(x)&&numel(x)==2 || isempty(x));
addParameter(p,'stimRightYLim',[],@(x)isnumeric(x)&&numel(x)==2 || isempty(x));
addParameter(p,'whiskLeftYLim',[],@(x)isnumeric(x)&&numel(x)==2 || isempty(x));
addParameter(p,'whiskRightYLim',[],@(x)isnumeric(x)&&numel(x)==2 || isempty(x));
addParameter(p,'fracYLim',[0 1],@(x)isnumeric(x)&&numel(x)==2 || isempty(x));

addParameter(p,'whiskMoveZThreshold',1,@isnumeric);
% Optional low-pass filter for plotted analog signals
addParameter(p,'useLPF',false,@islogical);
addParameter(p,'lpCutoff',1,@isnumeric);
addParameter(p,'lpOrder',3,@isnumeric);
addParameter(p,'Fs',30,@isnumeric);

parse(p,varargin{:});

rootDir = char(p.Results.rootDir);
preWin  = p.Results.preWin;
postWin = p.Results.postWin;
xLims   = p.Results.xLims;

stimLeftYLim   = p.Results.stimLeftYLim;
stimRightYLim  = p.Results.stimRightYLim;
whiskLeftYLim  = p.Results.whiskLeftYLim;
whiskRightYLim = p.Results.whiskRightYLim;
fracYLim       = p.Results.fracYLim;
whiskMoveZThreshold = p.Results.whiskMoveZThreshold;
useLPF   = p.Results.useLPF;
lpCutoff = p.Results.lpCutoff;
lpOrder  = p.Results.lpOrder;
Fs       = p.Results.Fs;

if useLPF
    [bLP,aLP] = butter(lpOrder, lpCutoff/(Fs/2), 'low');
else
    bLP = [];
    aLP = [];
end

animalIDs = cellstr(string(animalIDs));
sleepCat  = char(string(sleepCat));

if ~exist(saveDir,'dir')
    mkdir(saveDir);
end

validCats = {'All','Awake','NREM','REM','NREM_nW','REM_nW','NREM_W','REM_W'};
if ~ismember(sleepCat, validCats)
    error('sleepCat must be one of: %s', strjoin(validCats, ', '));
end

%% ======================= STYLE =======================
fontName      = 'Arial';
fontSizeAx    = 16;
fontSizeLab   = 18;
fontSizeTitle = 18;
fontSizeLeg   = 14;

colCBV   = [0.85 0.10 0.10];
colNE    = [0.4660 0.6740 0.1880];
colPupil = [0 0 0];
colWhisk = [0 0 0];

lineW = 2;

%% ======================= LOAD RESULTS =======================
whiskFile = fullfile(rootDir,'Whisk_results_sleep_SingleBaseline.mat');
stimFile  = fullfile(rootDir,'Stim_results_sleep_SingleBaseline.mat');

if exist(whiskFile,'file') ~= 2
    error('Could not find %s', whiskFile);
end
if exist(stimFile,'file') ~= 2
    error('Could not find %s', stimFile);
end

load(whiskFile,'Whisk_results');
load(stimFile,'Stim_results');

%% ======================= LABELS =======================
whiskBins = {'Whisk_0p5_to_2','Whisk_2_to_5','Whisk_5_to_Inf'};
whiskTitles = {'0.5 to 2 s whisk','2 to 5 s whisk','Whisking longer than 5 s'};

stimFields = {'LPadSol','RPadSol','AudSol'};
stimTitles = {'Ipsilateral stimulation','Contralateral stimulation','Auditory control stimulation'};

safeCat = matlab.lang.makeValidName(sleepCat);

%% ======================================================
%% =============== 1. WHISKING RESPONSE =================
%% ======================================================
figH = figure('Color','w','Position',[100 100 850 950]);
tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

sgtitle(tlo, sprintf('Whisking evoked response (%s)', sleepCat), ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

for b = 1:numel(whiskBins)
    ax = nexttile(tlo); hold(ax,'on');

    CBV_all = [];
    NE_all = [];
    Pupil_all = [];
    t = [];

    for m = 1:numel(animalIDs)
        M = animalIDs{m};

        if ~hasResult(Whisk_results, M, whiskBins{b}, sleepCat)
            continue
        end

        D = Whisk_results.(M).(whiskBins{b}).(sleepCat);

        if isempty(t)
            t = getTimeVector(D);
        end
        if isempty(t)
            continue
        end

        CBV_all   = appendRows(CBV_all, getPooledCBV(D,t));
        NE_all    = appendRows(NE_all, getRaw(D,'GFP_P_NE',t));
        Pupil_all = appendRows(Pupil_all, getRaw(D,'Pupil_zDiameter',t));
    end

    if isempty(t) || isempty(CBV_all)
        title(ax, sprintf('%s: no data', whiskTitles{b}), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
        continue
    end

    CBV_all   = maybeLPF_eventsBySamples(CBV_all,   useLPF, bLP, aLP);
    NE_all    = maybeLPF_eventsBySamples(NE_all,    useLPF, bLP, aLP);
    Pupil_all = maybeLPF_eventsBySamples(Pupil_all, useLPF, bLP, aLP);
    
    mCBV = mean(CBV_all,1,'omitnan');
    mNE  = mean(NE_all,1,'omitnan');
    mP   = mean(Pupil_all,1,'omitnan');

    yyaxis(ax,'left')
    hCBV = plot(ax,t,mCBV,'-','Color',colCBV,'LineWidth',lineW);
    ylabel(ax,'CBV pooled \DeltaF/F (%)','FontName',fontName,'FontSize',fontSizeLab);
    ax.YAxis(1).Color = colCBV;

    yyaxis(ax,'right')
    hNE = plot(ax,t,mNE,'-','Color',colNE,'LineWidth',lineW); hold(ax,'on');
    hP  = plot(ax,t,mP,'-','Color',colPupil,'LineWidth',lineW);
    ylabel(ax,'NE / Pupil zDiameter','FontName',fontName,'FontSize',fontSizeLab);
    ax.YAxis(2).Color = colNE;

    xlim(ax,xLims);
    xlabel(ax,'Time (s)','FontName',fontName,'FontSize',fontSizeLab);
    title(ax,whiskTitles{b},'FontName',fontName,'FontSize',fontSizeTitle);

    box(ax,'off');
    grid(ax,'off');
    axis(ax,'square');
    set(ax,'FontName',fontName,'FontSize',fontSizeAx);

    applyYYLimits(ax, whiskLeftYLim, whiskRightYLim);

    if b == 1
        L = legend(ax,[hCBV hNE hP],{'CBV pooled','NE','Pupil'},'Location','best');
        set(L,'Box','off','FontName',fontName,'FontSize',fontSizeLeg);
    end
end

stub = sprintf('Whisk_NE_CBV_Pupil_%s', safeCat);
print(figH, fullfile(outDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
savefig(figH, fullfile(outDir,[stub '.fig']));

%% ======================================================
%% =============== 2. STIM RESPONSE =====================
%% ======================================================
figH = figure('Color','w','Position',[100 100 850 950]);
tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

sgtitle(tlo, sprintf('Stimulation evoked response (%s)', sleepCat), ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

for c = 1:numel(stimFields)
    ax = nexttile(tlo); hold(ax,'on');

    CBV_all = [];
    NE_all = [];
    Pupil_all = [];
    t = [];

    for m = 1:numel(animalIDs)
        M = animalIDs{m};

        if ~hasResult(Stim_results, M, stimFields{c}, sleepCat)
            continue
        end

        D = Stim_results.(M).(stimFields{c}).(sleepCat);

        if isempty(t)
            t = getTimeVector(D);
        end
        if isempty(t)
            continue
        end

        CBV_all   = appendRows(CBV_all, getPooledCBV(D,t));
        NE_all    = appendRows(NE_all, getRaw(D,'GFP_P_NE',t));
        Pupil_all = appendRows(Pupil_all, getRaw(D,'Pupil_zDiameter',t));
    end

    if isempty(t) || isempty(CBV_all)
        title(ax, sprintf('%s: no data', stimTitles{c}), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
        continue
    end

    CBV_all   = maybeLPF_eventsBySamples(CBV_all,   useLPF, bLP, aLP);
    NE_all    = maybeLPF_eventsBySamples(NE_all,    useLPF, bLP, aLP);
    Pupil_all = maybeLPF_eventsBySamples(Pupil_all, useLPF, bLP, aLP);
    
    mCBV = mean(CBV_all,1,'omitnan');
    mNE  = mean(NE_all,1,'omitnan');
    mP   = mean(Pupil_all,1,'omitnan');

    yyaxis(ax,'left')
    hCBV = plot(ax,t,mCBV,'-','Color',colCBV,'LineWidth',lineW);
    ylabel(ax,'CBV pooled \DeltaF/F (%)','FontName',fontName,'FontSize',fontSizeLab);
    ax.YAxis(1).Color = colCBV;

    yyaxis(ax,'right')
    hNE = plot(ax,t,mNE,'-','Color',colNE,'LineWidth',lineW); hold(ax,'on');
    hP  = plot(ax,t,mP,'-','Color',colPupil,'LineWidth',lineW);
    ylabel(ax,'NE / Pupil zDiameter','FontName',fontName,'FontSize',fontSizeLab);
    ax.YAxis(2).Color = colNE;

    xlim(ax,xLims);
    xlabel(ax,'Time (s)','FontName',fontName,'FontSize',fontSizeLab);
    title(ax,stimTitles{c},'FontName',fontName,'FontSize',fontSizeTitle);

    box(ax,'off');
    grid(ax,'off');
    axis(ax,'square');
    set(ax,'FontName',fontName,'FontSize',fontSizeAx);

    applyYYLimits(ax, stimLeftYLim, stimRightYLim);

    if c == 1
        L = legend(ax,[hCBV hNE hP],{'CBV pooled','NE','Pupil'},'Location','best');
        set(L,'Box','off','FontName',fontName,'FontSize',fontSizeLeg);
    end
end

stub = sprintf('Stim_NE_CBV_Pupil_%s', safeCat);
print(figH, fullfile(outDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
savefig(figH, fullfile(outDir,[stub '.fig']));

%% ======================================================
%% ===== 3. STIM-TRIGGERED FRACTION WHISKING TRACE ======
%% ======================================================
figH = figure('Color','w','Position',[100 100 850 950]);
tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

sgtitle(tlo, sprintf('Stim-triggered whisker movement probability (%s)', sleepCat), ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

postProb_mouse  = nan(numel(animalIDs), numel(stimFields));
preProb_mouse   = nan(numel(animalIDs), numel(stimFields));
deltaProb_mouse = nan(numel(animalIDs), numel(stimFields));

for c = 1:numel(stimFields)
    ax = nexttile(tlo); hold(ax,'on');

    BW_all = [];
    t = [];

    for m = 1:numel(animalIDs)
        M = animalIDs{m};

        if ~hasResult(Stim_results, M, stimFields{c}, sleepCat)
            continue
        end

        D = Stim_results.(M).(stimFields{c}).(sleepCat);

        if isempty(t)
            t = getTimeVector(D);
        end
        if isempty(t)
            continue
        end

        % Use actual whisker angle, not binWhiskerAngle
        WA = getRaw(D,'whiskerAngle',t);
        if isempty(WA)
            continue
        end

        preIdx  = t >= preWin(1)  & t <  preWin(2);
        postIdx = t >= postWin(1) & t <= postWin(2);

        if ~any(preIdx)
            warning('No baseline window found for %s %s.', M, stimFields{c});
            continue
        end

        % Frame-to-frame whisker movement
        dWA = [zeros(size(WA,1),1), abs(diff(WA,1,2))];

        % Per-trial baseline movement statistics
        baseMean = mean(dWA(:,preIdx),2,'omitnan');
        baseStd  = std(dWA(:,preIdx),0,2,'omitnan');

        baseStd(baseStd == 0 | isnan(baseStd)) = NaN;

        % Movement z-score relative to each trial baseline
        moveZ = (dWA - baseMean) ./ baseStd;

        % Binary movement detection
        BW = moveZ > whiskMoveZThreshold;

        BW_all = appendRows(BW_all,BW);

        if any(preIdx)
            preProb_mouse(m,c) = mean(BW(:,preIdx),'all','omitnan');
        end
        if any(postIdx)
            postProb_mouse(m,c) = mean(BW(:,postIdx),'all','omitnan');
        end

        deltaProb_mouse(m,c) = postProb_mouse(m,c) - preProb_mouse(m,c);
    end

    if isempty(t) || isempty(BW_all)
        title(ax, sprintf('%s: no data', stimTitles{c}), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
        continue
    end

    frac = mean(BW_all,1,'omitnan');

    plot(ax,t,frac,'-','Color',colWhisk,'LineWidth',lineW);

    xlim(ax,xLims);
    if ~isempty(fracYLim)
        ylim(ax,fracYLim);
    end

    ylabel(ax,'Fraction moving','FontName',fontName,'FontSize',fontSizeLab);
    xlabel(ax,'Time (s)','FontName',fontName,'FontSize',fontSizeLab);
    title(ax,stimTitles{c},'FontName',fontName,'FontSize',fontSizeTitle);

    box(ax,'off');
    grid(ax,'off');
    axis(ax,'square');
    set(ax,'FontName',fontName,'FontSize',fontSizeAx);
end

stub = sprintf('Stim_WhiskerMovementProbability_Trace_%s', safeCat);
print(figH, fullfile(outDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
savefig(figH, fullfile(outDir,[stub '.fig']));
%% ======================================================
%% ===== 4. POST-STIM WHISK PROBABILITY SUMMARY =========
%% ======================================================
figH = figure('Color','w','Position',[100 100 650 650]);

vals = postProb_mouse;
means = mean(vals,1,'omitnan');
sems  = std(vals,0,1,'omitnan') ./ sqrt(sum(~isnan(vals),1));

bar(1:numel(stimFields), means, ...
    'FaceColor',[0.75 0.75 0.75], ...
    'EdgeColor','k', ...
    'LineWidth',1.2);
hold on

errorbar(1:numel(stimFields), means, sems, ...
    'k', ...
    'LineStyle','none', ...
    'LineWidth',1.5);

rng(1);
for c = 1:numel(stimFields)
    x = c + (rand(size(vals,1),1)-0.5)*0.12;
    scatter(x, vals(:,c), 45, 'k', 'filled', 'MarkerFaceAlpha',0.65);
end

set(gca,'XTick',1:numel(stimFields),'XTickLabel',{'Ipsi','Contra','Auditory'});
ylabel(sprintf('Post-stim whisk probability %.1f to %.1f s', postWin(1), postWin(2)), ...
    'FontName',fontName,'FontSize',fontSizeLab);
title(sprintf('Post-stim whisk probability (%s)', sleepCat), ...
    'FontName',fontName,'FontSize',fontSizeTitle);

ylim([0 1]);
box off
grid off
axis square
set(gca,'FontName',fontName,'FontSize',fontSizeAx);

stub = sprintf('Stim_PostWhiskProbability_%s', safeCat);
print(figH, fullfile(outDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
savefig(figH, fullfile(outDir,[stub '.fig']));

%% Save stats data
WhiskProbabilitySummary = struct();
WhiskProbabilitySummary.sleepCat = sleepCat;
WhiskProbabilitySummary.preWin = preWin;
WhiskProbabilitySummary.postWin = postWin;
WhiskProbabilitySummary.stimFields = stimFields;
WhiskProbabilitySummary.stimLabels = {'Ipsi','Contra','Auditory'};
WhiskProbabilitySummary.animalIDs = animalIDs;
WhiskProbabilitySummary.preProb_mouse = preProb_mouse;
WhiskProbabilitySummary.postProb_mouse = postProb_mouse;
WhiskProbabilitySummary.deltaProb_mouse = deltaProb_mouse;
WhiskProbabilitySummary.source = 'whiskerAngle';
WhiskProbabilitySummary.metric = 'abs(diff(whiskerAngle))';
WhiskProbabilitySummary.thresholdType = 'per-trial baseline movement z-score';
WhiskProbabilitySummary.whiskMoveZThreshold = whiskMoveZThreshold;

save(fullfile(saveDir, sprintf('Stim_WhiskProbabilitySummary_%s.mat', safeCat)), ...
    'WhiskProbabilitySummary');

end

%% ======================= HELPERS =======================

function tf = hasResult(R, mouseID, eventField, sleepCat)
tf = isfield(R, mouseID) && ...
     isfield(R.(mouseID), eventField) && ...
     isfield(R.(mouseID).(eventField), sleepCat);
end

function t = getTimeVector(D)
t = [];
if isfield(D,'timeVector') && ~isempty(D.timeVector)
    t = double(D.timeVector(:)');
end
end

function X = getPooledCBV(D,t)
X_NE  = getRaw(D,'CBV_P_NE',t);
X_ACh = getRaw(D,'CBV_P_ACh',t);

X = [];

if ~isempty(X_NE)
    X = appendRows(X,X_NE);
end
if ~isempty(X_ACh)
    X = appendRows(X,X_ACh);
end
end

function X = getRaw(D, fieldName, t)
X = [];

try
    if ~isfield(D,fieldName)
        return
    end

    S = D.(fieldName);

    if isstruct(S)
        if isfield(S,'Raw')
            X = S.Raw;
        elseif isfield(S,'raw')
            X = S.raw;
        elseif isfield(S,'data')
            X = S.data;
        elseif isfield(S,'Mean')
            X = S.Mean;
        elseif isfield(S,'mean')
            X = S.mean;
        end
    elseif isnumeric(S)
        X = S;
    end

    if isempty(X)
        return
    end

    X = double(X);
    nT = numel(t);

    if isvector(X)
        X = X(:)';
    end

    if size(X,2) == nT
        % correct
    elseif size(X,1) == nT
        X = X';
    else
        warning('Skipping %s. Signal size = %d x %d, timeVector length = %d.', ...
            fieldName, size(X,1), size(X,2), nT);
        X = [];
        return
    end

catch ME
    warning('Could not extract %s: %s', fieldName, ME.message);
    X = [];
end
end

function A = appendRows(A,B)
if isempty(B)
    return
end

if isempty(A)
    A = B;
    return
end

if size(A,2) ~= size(B,2)
    warning('Skipping signal because width mismatch: existing = %d, new = %d.', ...
        size(A,2), size(B,2));
    return
end

A = [A; B];
end

function applyYYLimits(ax,leftLim,rightLim)
if ~isempty(leftLim)
    yyaxis(ax,'left');
    ylim(ax,leftLim);
end

if ~isempty(rightLim)
    yyaxis(ax,'right');
    ylim(ax,rightLim);
end
end

function X = maybeLPF_eventsBySamples(X, useLPF, bLP, aLP)
% Applies zero-phase low-pass filter to event x time matrices

if isempty(X) || ~useLPF
    return
end

if isvector(X)
    X = X(:)';
end

minLen = 3 * max(length(aLP), length(bLP));
if size(X,2) <= minLen
    warning('Skipping LPF: signal length too short for filtfilt.');
    return
end

X = filtfilt(bLP, aLP, X')';
end