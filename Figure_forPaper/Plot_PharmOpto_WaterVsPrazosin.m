function Plot_PharmOpto_WaterVsPrazosin(varargin)
% Plot_PharmOpto_WaterVsPrazosin
%
% Runs from:
%   H:\CaMKIIa_Pharmacology
%
% Expects result files inside:
%   H:\CaMKIIa_Pharmacology\Water
%   H:\CaMKIIa_Pharmacology\Prazosin
%
% Makes 2 figures:
%   1) OptoStim  : CBV + GFP on yyaxis
%   2) OptoPupil : pupil only
%
% 4 subplots in each figure:
%   All | Awake | NREM_W | NREM_nW
%
% Saves figures directly in:
%   H:\CaMKIIa_Pharmacology
%
% Example:
%   cd('H:\CaMKIIa_Pharmacology')
%   Plot_PharmOpto_WaterVsPrazosin('saveFigs','y');

%% -------------------- inputs --------------------
p = inputParser;
addParameter(p,'saveFigs','y',@(x)ischar(x)||isstring(x));
addParameter(p,'useMedianFilterCBV',true,@islogical);
addParameter(p,'useMedianFilterGFP',true,@islogical);
addParameter(p,'useMedianFilterPupil',false,@islogical);
addParameter(p,'medFiltWin',15,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'xLim',[-5 15],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'optoYLims',struct('left',[-1 0.6],'right',[-1.5 1.5]),@isstruct);
addParameter(p,'pupilYLims',[-2.5 2],@(x)isnumeric(x)&&numel(x)==2);
parse(p,varargin{:});

saveFigs           = char(p.Results.saveFigs);
useMedianFilterCBV = p.Results.useMedianFilterCBV;
useMedianFilterGFP = p.Results.useMedianFilterGFP;
useMedianFilterPupil = p.Results.useMedianFilterPupil;
medFiltWin         = round(p.Results.medFiltWin);
xLim               = p.Results.xLim;
optoYLims          = p.Results.optoYLims;
pupilYLims         = p.Results.pupilYLims;

if mod(medFiltWin,2)==0
    medFiltWin = medFiltWin + 1;
end

rootFolder     = pwd;
waterFolder    = fullfile(rootFolder,'Water');
prazosinFolder = fullfile(rootFolder,'Prazosin');

if ~exist(waterFolder,'dir')
    error('Water folder not found: %s', waterFolder);
end
if ~exist(prazosinFolder,'dir')
    error('Prazosin folder not found: %s', prazosinFolder);
end

%% -------------------- colors --------------------
% high contrast group colors
colWater    = [0.00 0.45 0.74];
colPrazosin = [0.85 0.33 0.10];

% stimulation bar
colRect   = [0.35 0.35 0.35];
alphaRect = 0.22;

%% -------------------- categories --------------------
cats     = {'All','Awake','NREM_W','NREM_nW'};
catNames = {'All','Awake','NREM W','NREM nW'};

%% -------------------- load group data --------------------
W = loadOptoResults(waterFolder);
P = loadOptoResults(prazosinFolder);

%% =========================================================
%                        FIGURE 1: OPTOSTIM
% ==========================================================
f1 = figure('Color','w','Position',[100 100 1100 850]);
tlo1 = tiledlayout(f1,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo1,'OptoStim: Water vs Prazosin');

for i = 1:numel(cats)
    ax = nexttile(tlo1); hold(ax,'on');

    catName = cats{i};

    % collect raw
    W_cbv = collectOptoSleepCategory_oneSignal(W.R, W.mice, catName, 'CBV', 'P_NE');
    W_gfp = collectOptoSleepCategory_oneSignal(W.R, W.mice, catName, 'GFP', 'P_NE');

    P_cbv = collectOptoSleepCategory_oneSignal(P.R, P.mice, catName, 'CBV', 'P_NE');
    P_gfp = collectOptoSleepCategory_oneSignal(P.R, P.mice, catName, 'GFP', 'P_NE');

    % filter
    W_cbv = maybeMedFilt_eventsBySamples(W_cbv, useMedianFilterCBV, medFiltWin);
    W_gfp = maybeMedFilt_eventsBySamples(W_gfp, useMedianFilterGFP, medFiltWin);
    P_cbv = maybeMedFilt_eventsBySamples(P_cbv, useMedianFilterCBV, medFiltWin);
    P_gfp = maybeMedFilt_eventsBySamples(P_gfp, useMedianFilterGFP, medFiltWin);

    t = buildTimeVec30(W_cbv, W_gfp, P_cbv, P_gfp);

    [WmCBV, WciCBV] = meanCI(W_cbv);
    [WmGFP, WciGFP] = meanCI(W_gfp);
    [PmCBV, PciCBV] = meanCI(P_cbv);
    [PmGFP, PciGFP] = meanCI(P_gfp);

    h = gobjects(0);
    labs = {};

    % left axis = CBV
    yyaxis(ax,'left'); hold(ax,'on');
    if ~isempty(WmCBV)
        ciPatch(ax, t, WciCBV, colWater, 0.12);
        h(end+1) = plot(ax, t, WmCBV, '-', 'Color', colWater, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Water CBV'; %#ok<AGROW>
    end
    if ~isempty(PmCBV)
        ciPatch(ax, t, PciCBV, colPrazosin, 0.12);
        h(end+1) = plot(ax, t, PmCBV, '-', 'Color', colPrazosin, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Prazosin CBV'; %#ok<AGROW>
    end
    ylabel(ax,'\DeltaF/F (%) CBV');
    ylim(ax, optoYLims.left);
    ax.YAxis(1).Color = [0 0 0];

    % right axis = GFP
    yyaxis(ax,'right'); hold(ax,'on');
    if ~isempty(WmGFP)
        ciPatch(ax, t, WciGFP, colWater, 0.08);
        h(end+1) = plot(ax, t, WmGFP, '--', 'Color', colWater, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Water GFP'; %#ok<AGROW>
    end
    if ~isempty(PmGFP)
        ciPatch(ax, t, PciGFP, colPrazosin, 0.08);
        h(end+1) = plot(ax, t, PmGFP, '--', 'Color', colPrazosin, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Prazosin GFP'; %#ok<AGROW>
    end
    ylabel(ax,'\DeltaF/F (%) GFP');
    ylim(ax, optoYLims.right);
    ax.YAxis(2).Color = [0 0 0];

    hRect = addRect_yyaxisCombined_freezeY(ax, 0, 5, colRect, alphaRect, 'OptoStim');

    title(ax, catNames{i});
    xlabel(ax,'Time (s)');
    xlim(ax, xLim);
    axis(ax,'square');
    box(ax,'off');

    if i == 1
        hLegend = [h hRect];
        labLegend = [labs {'OptoStim'}];
        L = legend(ax, hLegend, labLegend, 'Location','southwest');
        set(L,'Box','off');
        try, L.ItemTokenSize = [10 10]; catch, end
    end
end

if strcmpi(saveFigs,'y')
    saveFigure3(f1, rootFolder, 'OptoStim_Water_vs_Prazosin_4panel');
end

%% =========================================================
%                     FIGURE 2: OPTO PUPIL
% ==========================================================
f2 = figure('Color','w','Position',[150 120 1100 850]);
tlo2 = tiledlayout(f2,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo2,'OptoPupil: Water vs Prazosin');

for i = 1:numel(cats)
    ax = nexttile(tlo2); hold(ax,'on');

    catName = cats{i};

    W_pupil = collectPupilSleepCategory(W.R, W.mice, catName);
    P_pupil = collectPupilSleepCategory(P.R, P.mice, catName);

    W_pupil = maybeMedFilt_eventsBySamples(W_pupil, useMedianFilterPupil, medFiltWin);
    P_pupil = maybeMedFilt_eventsBySamples(P_pupil, useMedianFilterPupil, medFiltWin);

    t = buildTimeVec30(W_pupil, P_pupil);

    [WmP, WciP] = meanCI(W_pupil);
    [PmP, PciP] = meanCI(P_pupil);

    h = gobjects(0);
    labs = {};

    if ~isempty(WmP)
        ciPatch(ax, t, WciP, colWater, 0.12);
        h(end+1) = plot(ax, t, WmP, '-', 'Color', colWater, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Water Pupil'; %#ok<AGROW>
    end
    if ~isempty(PmP)
        ciPatch(ax, t, PciP, colPrazosin, 0.12);
        h(end+1) = plot(ax, t, PmP, '-', 'Color', colPrazosin, 'LineWidth', 2.2); %#ok<AGROW>
        labs{end+1} = 'Prazosin Pupil'; %#ok<AGROW>
    end

    ylabel(ax,'Pupil (zD)');
    ylim(ax, pupilYLims);

    hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, 'OptoStim');

    title(ax, catNames{i});
    xlabel(ax,'Time (s)');
    xlim(ax, xLim);
    axis(ax,'square');
    box(ax,'off');

    if i == 1
        hLegend = [h hRect];
        labLegend = [labs {'OptoStim'}];
        L = legend(ax, hLegend, labLegend, 'Location','southeast');
        set(L,'Box','off');
        try, L.ItemTokenSize = [10 10]; catch, end
    end
end

if strcmpi(saveFigs,'y')
    saveFigure3(f2, rootFolder, 'OptoPupil_Water_vs_Prazosin_4panel');
end

end

%% =====================================================================
%                           LOAD RESULTS
% ======================================================================
function S = loadOptoResults(groupFolder)

sleepSingle = fullfile(groupFolder,'OptoStim_results_sleep_SingleBaseline.mat');
sleepStd    = fullfile(groupFolder,'OptoStim_results_sleep.mat');

if exist(sleepSingle,'file') == 2
    fileToLoad = sleepSingle;
elseif exist(sleepStd,'file') == 2
    fileToLoad = sleepStd;
else
    error('Could not find opto sleep result file in %s', groupFolder);
end

tmp = load(fileToLoad);

if isfield(tmp,'OptoStim_results')
    R = tmp.OptoStim_results;
else
    fns = fieldnames(tmp);
    found = false;
    for i = 1:numel(fns)
        if isstruct(tmp.(fns{i}))
            R = tmp.(fns{i});
            found = true;
            break
        end
    end
    if ~found
        error('No struct results variable found in %s', fileToLoad);
    end
end

S.R = R;
S.file = fileToLoad;
S.mice = fieldnames(R);
end

%% =====================================================================
%                    COLLECT OPTO SLEEP CATEGORY
% ======================================================================
function M = collectOptoSleepCategory_oneSignal(R, mice, catName, blockName, hemiTag)
% blockName: 'CBV' or 'GFP'
% hemiTag:   'P_NE'
M = [];

for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id), continue; end

    % layout A: R.(mouse).(catName)
    if isfield(R.(id), catName) && isstruct(R.(id).(catName))
        SS = R.(id).(catName);
        if strcmpi(blockName,'CBV')
            X = getMatrixAnyCBV(SS, hemiTag);
        else
            X = getMatrixAnyGFP(SS, hemiTag);
        end
        if ~isempty(X)
            M = [M; X]; %#ok<AGROW>
        end
    end

    % layout B: R.(mouse).(subgroup).(catName)
    fns = fieldnames(R.(id));
    for k = 1:numel(fns)
        sg = fns{k};
        node = R.(id).(sg);
        if ~isstruct(node), continue; end
        if isfield(node, catName) && isstruct(node.(catName))
            SS = node.(catName);
            if strcmpi(blockName,'CBV')
                X = getMatrixAnyCBV(SS, hemiTag);
            else
                X = getMatrixAnyGFP(SS, hemiTag);
            end
            if ~isempty(X)
                M = [M; X]; %#ok<AGROW>
            end
        end
    end
end
end

%% =====================================================================
%                    COLLECT PUPIL SLEEP CATEGORY
% ======================================================================
function M = collectPupilSleepCategory(R, mice, catName)
M = [];

for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id), continue; end

    if isfield(R.(id), catName) && isstruct(R.(id).(catName))
        X = getMatrixAnyPupil(R.(id).(catName));
        if ~isempty(X)
            M = [M; X]; %#ok<AGROW>
        end
    end

    fns = fieldnames(R.(id));
    for k = 1:numel(fns)
        sg = fns{k};
        node = R.(id).(sg);
        if ~isstruct(node), continue; end
        if isfield(node, catName) && isstruct(node.(catName))
            X = getMatrixAnyPupil(node.(catName));
            if ~isempty(X)
                M = [M; X]; %#ok<AGROW>
            end
        end
    end
end
end

%% =====================================================================
%                         ROBUST LEAF GETTERS
% ======================================================================
function M = getMatrixAnyCBV(S, hemiTag)
M = [];
M = tryLeaves(getfield_safe(S, {'CBV', hemiTag})); if ~isempty(M), return; end
flatName = ['CBV_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName)); if ~isempty(M), return; end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'CBV', hemiTag})); if ~isempty(M), return; end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName)); if ~isempty(M), return; end
        end
    end
end
end

function M = getMatrixAnyGFP(S, hemiTag)
M = [];
M = tryLeaves(getfield_safe(S, {'GFP', hemiTag})); if ~isempty(M), return; end
flatName = ['GFP_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName)); if ~isempty(M), return; end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'GFP', hemiTag})); if ~isempty(M), return; end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName)); if ~isempty(M), return; end
        end
    end
end
end

function M = getMatrixAnyPupil(S)
M = [];
if ~isstruct(S), return; end

M = tryLeaves(getfield_safe(S, {'Pupil','zDiameter'})); if ~isempty(M), return; end
M = tryLeaves(getfield_safe(S, {'Pupil','Diameter'}));  if ~isempty(M), return; end

if isfield(S, 'Pupil_zDiameter')
    M = tryLeaves(S.Pupil_zDiameter); if ~isempty(M), return; end
end
if isfield(S, 'Pupil_Diameter')
    M = tryLeaves(S.Pupil_Diameter); if ~isempty(M), return; end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if ~isstruct(val), continue; end

    M = tryLeaves(getfield_safe(val, {'Pupil','zDiameter'})); if ~isempty(M), return; end
    M = tryLeaves(getfield_safe(val, {'Pupil','Diameter'}));  if ~isempty(M), return; end

    if isfield(val, 'Pupil_zDiameter')
        M = tryLeaves(val.Pupil_zDiameter); if ~isempty(M), return; end
    end
    if isfield(val, 'Pupil_Diameter')
        M = tryLeaves(val.Pupil_Diameter); if ~isempty(M), return; end
    end
end
end

function M = tryLeaves(node)
M = [];
if isempty(node) || ~isstruct(node), return; end

order = {'Raw','Mean','Std','StD','NormData','data','normData','raw'};
for k = 1:numel(order)
    fn = order{k};
    if isfield(node, fn) && ~isempty(node.(fn))
        X = node.(fn);
        if isvector(X)
            M = X(:).';
        else
            M = orientEventsBySamples(X);
        end
        return
    end
end
end

function node = getfield_safe(S, path)
node = [];
if ~isstruct(S), return; end
node = S;
for i = 1:numel(path)
    p = path{i};
    if ~isfield(node, p)
        node = [];
        return
    end
    node = node.(p);
end
end

%% =====================================================================
%                         ORIENTATION / FILTER
% ======================================================================
function Xev = orientEventsBySamples(X)
[s1,s2] = size(X);
isSample1 = abs(s1 - 900) <= 6 || abs(s1 - 901) <= 6 || abs(s1 - 899) <= 6;
isSample2 = abs(s2 - 900) <= 6 || abs(s2 - 901) <= 6 || abs(s2 - 899) <= 6;

if isSample1 && ~isSample2
    Xev = X.';
elseif ~isSample1 && isSample2
    Xev = X;
else
    if s1 > s2
        Xev = X.';
    else
        Xev = X;
    end
end
end

function X = maybeMedFilt_eventsBySamples(X, doFilt, win)
if ~doFilt || isempty(X)
    return
end
if isvector(X)
    X = medfilt1(X, win, [], 2, 'truncate');
else
    X = medfilt1(X, win, [], 2, 'truncate');
end
end

%% =====================================================================
%                         TIME / STATS / PATCH
% ======================================================================
function t = buildTimeVec30(varargin)
Fs = 30;
N = 0;
for k = 1:numel(varargin)
    M = varargin{k};
    if ~isempty(M)
        N = size(M,2);
        break
    end
end

if N == 0
    t = [];
else
    t = (0:(N-1))/Fs - 15;
end
end

function [mu, yCI] = meanCI(X)
if isempty(X)
    mu = [];
    yCI = [];
    return
end

if isvector(X)
    X = X(:).';
end

Neff = sum(~isnan(X),1);
mu   = mean(X,1,'omitnan');
sem  = std(X,0,1,'omitnan') ./ sqrt(max(Neff,1));

tcrit = tinv(0.975, max(Neff - 1, 1));
tcrit(Neff < 2) = NaN;

yCI = [mu - tcrit .* sem; mu + tcrit .* sem];
end

function ciPatch(ax, t, yCI, colorRGB, alphaVal)
if isempty(t) || isempty(yCI)
    return
end

patch('Parent',ax, ...
    'XData',[t fliplr(t)], ...
    'YData',[yCI(1,:) fliplr(yCI(2,:))], ...
    'FaceColor',colorRGB, ...
    'FaceAlpha',alphaVal, ...
    'EdgeColor','none', ...
    'HitTest','off', ...
    'PickableParts','none', ...
    'Clipping','on');
end

%% =====================================================================
%                         RECT HELPERS
% ======================================================================
function hRect = addRect_singleAxis_freezeY(ax, x0, x1, faceRGB, alphaVal, dispName)
drawnow;
yl = ylim(ax);

hRect = patch('Parent',ax, ...
    'XData',[x0 x1 x1 x0], ...
    'YData',[yl(1) yl(1) yl(2) yl(2)], ...
    'FaceColor',faceRGB, ...
    'FaceAlpha',alphaVal, ...
    'EdgeColor','none', ...
    'HitTest','off', ...
    'PickableParts','none', ...
    'Clipping','on', ...
    'DisplayName',dispName);

try, uistack(hRect,'bottom'); catch, end
ylim(ax, yl);
ax.YLimMode = 'manual';
end

function hRect = addRect_yyaxisCombined_freezeY(ax, x0, x1, faceRGB, alphaVal, dispName)
yyaxis(ax,'left');  ylL = ylim(ax);
yyaxis(ax,'right'); ylR = ylim(ax);

ymin = min(ylL(1), ylR(1));
ymax = max(ylL(2), ylR(2));

yyaxis(ax,'left');
hRect = patch('Parent',ax, ...
    'XData',[x0 x1 x1 x0], ...
    'YData',[ymin ymin ymax ymax], ...
    'FaceColor',faceRGB, ...
    'FaceAlpha',alphaVal, ...
    'EdgeColor','none', ...
    'HitTest','off', ...
    'PickableParts','none', ...
    'Clipping','on', ...
    'DisplayName',dispName);

try
    ch = ax.Children;
    ch = ch(isgraphics(ch));
    isR = (ch == hRect);
    if any(isR)
        ax.Children = [hRect; ch(~isR)];
    end
catch
end

ax.YAxis(1).Limits = ylL;
ax.YAxis(2).Limits = ylR;
end

%% =====================================================================
%                         SAVE
% ======================================================================
function saveFigure3(f, outDir, baseName)
savefig(f, fullfile(outDir, [baseName '.fig']));

set(f,'Renderer','opengl');
print(f, fullfile(outDir, [baseName '.png']), '-dpng', '-r300');

set(f,'Renderer','painters');
print(f, fullfile(outDir, [baseName '.pdf']), '-dpdf', '-bestfit');
end