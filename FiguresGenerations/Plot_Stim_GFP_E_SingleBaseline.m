function Plot_Stim_GFP_E_SingleBaseline(animalIDs, varargin)
% Plot_Stim_GFP_E_SingleBaseline
%
% Stim-only GFP plotting code.
%
% This version:
%   - Loads only Stim_results files
%   - Plots only GFP signals
%   - Does NOT plot CBV
%   - Supports the "_E" data fields:
%         GFP_P_NE_E
%         GFP_P_ACh_E
%     and nested versions:
%         GFP.P_NE_E
%         GFP.P_ACh_E
%
% Plots:
%   1) Ipsilateral Stimulation
%   2) Contralateral Stimulation
%   3) Auditory Control Stimulation
%
% Usage example:
%
%   animalIDs = {'NEACh001','NEACh002','NEACh003'};
%   Plot_Stim_GFP_E_SingleBaseline(animalIDs,'saveFigs','y');
%
% Optional:
%   Plot_Stim_GFP_E_SingleBaseline(animalIDs, ...
%       'useSleepCats',true, ...
%       'sleepCat','NREM', ...
%       'gfpHemi','both', ...
%       'saveFigs','y');

%% ===================== USER OPTIONS =====================

useMedianFilterGFP = true;
medFiltWin         = 15;   % samples

useLPF_All = true;
lpCutoff   = 1;            % Hz
lpOrder    = 3;
Fs         = 30;

xWin = [-5 15];

% Use [] for automatic y-limits
yLim = [-1.5 2];

% Stim bar
stimStart = 0;
stimEnd   = 1;
stimBarFrac = 0.035;
stimBarColor = [0.75 0.75 0.75];
stimBarAlpha = 0.35;

%% ===================== INPUT PARSER =====================

if nargin < 1
    error('Usage: Plot_Stim_GFP_E_SingleBaseline(animalIDsCell, ...)');
end

p = inputParser;

addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));
addParameter(p,'useSleepCats',false,@islogical);
addParameter(p,'sleepCat','All',@(s)ischar(s)||isstring(s));
addParameter(p,'gfpHemi','both',@(s)ischar(s)||isstring(s)); % 'ne' | 'ach' | 'both'

addParameter(p,'labelNE','NE',@(s)ischar(s)||isstring(s));
addParameter(p,'labelACh','ACh',@(s)ischar(s)||isstring(s));
addParameter(p,'labelStim','Stimulation',@(s)ischar(s)||isstring(s));

addParameter(p,'yLim',yLim,@(x)isnumeric(x) && (isempty(x) || numel(x)==2));
addParameter(p,'xWin',xWin,@(x)isnumeric(x) && numel(x)==2);

addParameter(p,'cfg',struct(),@(x)isstruct(x) || isempty(x));

parse(p,varargin{:});

saveFigs    = char(p.Results.saveFigs);
useSleepCats = p.Results.useSleepCats;
sleepCat    = char(string(p.Results.sleepCat));
gfpHemi     = lower(string(p.Results.gfpHemi));

labNE       = char(string(p.Results.labelNE));
labACh      = char(string(p.Results.labelACh));
labStimRect = char(string(p.Results.labelStim));

yLim = p.Results.yLim;
xWin = p.Results.xWin;

cfg = p.Results.cfg;
if isempty(cfg)
    cfg = struct();
end

if ~any(gfpHemi == ["ne","ach","both"])
    gfpHemi = "both";
end

plotGFP_NE  = gfpHemi == "ne"  || gfpHemi == "both";
plotGFP_ACh = gfpHemi == "ach" || gfpHemi == "both";

animalIDs = cellstr(string(animalIDs));
rootFolder = pwd;

%% ===================== FILTER SETUP =====================

medFiltWin = round(medFiltWin);
if mod(medFiltWin,2)==0
    medFiltWin = medFiltWin + 1;
end

global EVENT_LPF_CFG
EVENT_LPF_CFG = struct();

if useLPF_All
    [bLP,aLP] = butter(lpOrder, lpCutoff/(Fs/2), 'low');
    EVENT_LPF_CFG.use = true;
    EVENT_LPF_CFG.b   = bLP;
    EVENT_LPF_CFG.a   = aLP;
else
    EVENT_LPF_CFG.use = false;
end

%% ===================== COLORS AND STYLE =====================

colNE  = [0.4660 0.6740 0.1880];
colACh = [0 0.4470 0.7410];

fontName      = 'Arial';
fontSizeAx    = 14;
fontSizeLab   = 18;
fontSizeTitle = 18;
fontSizeLeg   = 15;
lineWidth     = 1.5;

legendItemTokenSize = [10 8];

%% ===================== LOAD STIM RESULTS =====================

if useSleepCats
    resPath = fullfile(rootFolder,'Stim_results_sleep_SingleBaseline.mat');
    if exist(resPath,'file') ~= 2
        resPath = fullfile(rootFolder,'Stim_results_sleep.mat');
    end
    resVar = 'Stim_results';
else
    resPath = fullfile(rootFolder,'Stim_results_SingleBaseline.mat');
    if exist(resPath,'file') ~= 2
        resPath = fullfile(rootFolder,'Stim_results.mat');
    end
    resVar = 'Stim_results';
    sleepCat = 'All';
end

[ok,R] = loadResults(resPath, resVar);
if ~ok
    return
end

miceBase = intersect(cellstr(string(animalIDs)), fieldnames(R));
if isempty(miceBase)
    warning('No requested animals found in Stim_results.');
    return
end

%% ===================== OPTIONAL GROUP OVERRIDES =====================
% If cfg.groups.GFP_NE or cfg.groups.GFP_ACh exists, use those mouse lists.
% Otherwise use animalIDs.

miceGFP_NE  = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'GFP_NE');
miceGFP_ACh = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'GFP_ACh');

miceForTitle = unique([miceGFP_NE(:); miceGFP_ACh(:)]);
if isempty(miceForTitle)
    miceForTitle = miceBase;
end

%% ===================== BUILD STIM PANELS =====================

D = buildStim_GFP_E_IpsiContra(R, miceGFP_NE, miceGFP_ACh, sleepCat);

%% ===================== PLOT =====================

f = figure('Color','w','Position',[100 100 700 900]);

tlo = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');

if useSleepCats
    sgtitle(tlo, sprintf('Sensory stimulus evoked GFP response (%s)', sleepCat), ...
        'FontName',fontName,'FontSize',fontSizeTitle);
else
    sgtitle(tlo, 'Sensory stimulus evoked GFP response', ...
        'FontName',fontName,'FontSize',fontSizeTitle);
end

% ---------------- Ipsi ----------------
ax1 = nexttile(tlo);
hold(ax1,'on');

h1 = plotGFPPanelSingleAxis(ax1, D.Ipsi, colNE, colACh, ...
    labNE, labACh, ...
    useMedianFilterGFP, medFiltWin, ...
    plotGFP_NE, plotGFP_ACh, ...
    xWin, yLim, lineWidth);

title(ax1,'Ipsilateral Stimulation', ...
    'FontName',fontName,'FontSize',fontSizeTitle);

xlabel(ax1,'Time (s)', ...
    'FontName',fontName,'FontSize',fontSizeLab);

ylabel(ax1,'\DeltaF/F (%)', ...
    'FontName',fontName,'FontSize',fontSizeLab);

addStimBarAtBottom(ax1, stimStart, stimEnd, stimBarColor, stimBarAlpha, stimBarFrac);

styleAxisSingle(ax1, fontName, fontSizeAx);
addLegendGFP(ax1, h1, labNE, labACh, legendItemTokenSize, fontName, fontSizeLeg);

% ---------------- Contra ----------------
ax2 = nexttile(tlo);
hold(ax2,'on');

h2 = plotGFPPanelSingleAxis(ax2, D.Contra, colNE, colACh, ...
    labNE, labACh, ...
    useMedianFilterGFP, medFiltWin, ...
    plotGFP_NE, plotGFP_ACh, ...
    xWin, yLim, lineWidth);

title(ax2,'Contralateral Stimulation', ...
    'FontName',fontName,'FontSize',fontSizeTitle);

xlabel(ax2,'Time (s)', ...
    'FontName',fontName,'FontSize',fontSizeLab);

ylabel(ax2,'\DeltaF/F (%)', ...
    'FontName',fontName,'FontSize',fontSizeLab);

addStimBarAtBottom(ax2, stimStart, stimEnd, stimBarColor, stimBarAlpha, stimBarFrac);

styleAxisSingle(ax2, fontName, fontSizeAx);
addLegendGFP(ax2, h2, labNE, labACh, legendItemTokenSize, fontName, fontSizeLeg);

% ---------------- Auditory ----------------
ax3 = nexttile(tlo);
hold(ax3,'on');

h3 = plotGFPPanelSingleAxis(ax3, D.Auditory, colNE, colACh, ...
    labNE, labACh, ...
    useMedianFilterGFP, medFiltWin, ...
    plotGFP_NE, plotGFP_ACh, ...
    xWin, yLim, lineWidth);

title(ax3,'Auditory Control Stimulation', ...
    'FontName',fontName,'FontSize',fontSizeTitle);

xlabel(ax3,'Time (s)', ...
    'FontName',fontName,'FontSize',fontSizeLab);

ylabel(ax3,'\DeltaF/F (%)', ...
    'FontName',fontName,'FontSize',fontSizeLab);

addStimBarAtBottom(ax3, stimStart, stimEnd, stimBarColor, stimBarAlpha, stimBarFrac);

styleAxisSingle(ax3, fontName, fontSizeAx);
addLegendGFP(ax3, h3, labNE, labACh, legendItemTokenSize, fontName, fontSizeLeg);

%% ===================== SAVE =====================

tag = 'All';
if useSleepCats
    tag = sleepCat;
end

if strcmpi(saveFigs,'y') || strcmpi(saveFigs,'yes')
    saveDir = fullfile(rootFolder,'Stim_GFP_E_Figures');
    if ~exist(saveDir,'dir')
        mkdir(saveDir);
    end

    fileStub = sprintf('Stim_GFP_E_3panel_%s_%s_GFP%s', ...
        tag, strjoin(miceForTitle,'_'), upper(char(gfpHemi)));

    savefig(f, fullfile(saveDir,[fileStub '.fig']));

    set(f,'Renderer','painters','PaperPositionMode','auto');
    print(f, fullfile(saveDir,[fileStub '.pdf']), '-dpdf','-bestfit');

    set(f,'Renderer','opengl');
    print(f, fullfile(saveDir,[fileStub '.png']), '-dpng','-r300');

    SaveData = struct();
    SaveData.D = D;
    SaveData.animalIDs = animalIDs;
    SaveData.miceGFP_NE = miceGFP_NE;
    SaveData.miceGFP_ACh = miceGFP_ACh;
    SaveData.sleepCat = sleepCat;
    SaveData.useSleepCats = useSleepCats;
    SaveData.gfpHemi = gfpHemi;
    SaveData.resPath = resPath;

    save(fullfile(saveDir,[fileStub '_Data.mat']), 'SaveData', '-v7.3');
end

end

%% =====================================================================
%% LOAD RESULTS
%% =====================================================================

function [ok,R] = loadResults(resPath, resVar)

ok = false;
R = [];

if exist(resPath,'file') ~= 2
    warning('Could not find result file: %s', resPath);
    return
end

S = load(resPath);

if isfield(S,resVar)
    R = S.(resVar);
    ok = true;
    return
end

fns = fieldnames(S);
for i = 1:numel(fns)
    if isstruct(S.(fns{i}))
        R = S.(fns{i});
        ok = true;
        warning('Variable %s not found. Using struct variable %s instead.', resVar, fns{i});
        return
    end
end

warning('No struct variable found in %s.', resPath);

end

%% =====================================================================
%% GROUP RESOLUTION
%% =====================================================================

function mice = resolveMiceByType(cfg, animalIDsDefault, availMouseNames, key)

base = cellstr(string(animalIDsDefault));
want = base;

if isfield(cfg,'groups') && isstruct(cfg.groups) && isfield(cfg.groups,key)
    v = cfg.groups.(key);
    if ~isempty(v)
        want = cellstr(string(v));
    end
end

mice = intersect(want, cellstr(string(availMouseNames)));

end

%% =====================================================================
%% BUILD STIM STRUCTURE
%% =====================================================================

function D = buildStim_GFP_E_IpsiContra(R, miceGFP_NE, miceGFP_ACh, sleepCat)

D.Ipsi     = struct('NE',[],'ACh',[]);
D.Contra   = struct('NE',[],'ACh',[]);
D.Auditory = struct('NE',[],'ACh',[]);

% ------------------------------------------------------------
% Mapping follows the original stim plotting logic:
%
% Ipsilateral:
%   NE  = RPadSol
%   ACh = LPadSol
%
% Contralateral:
%   NE  = LPadSol
%   ACh = RPadSol
%
% Auditory:
%   NE and ACh = AudSol
% ------------------------------------------------------------

% ---------------- NE group ----------------
for i = 1:numel(miceGFP_NE)
    id = miceGFP_NE{i};

    if ~isfield(R,id)
        warning('Mouse %s not found in Stim_results.', id);
        continue
    end

    if isfield(R.(id),'RPadSol')
        NE_i = pullSolGFP_E_OneSignal(R.(id).RPadSol, sleepCat, 'P_NE_E');
        D.Ipsi.NE = stackIfAny(D.Ipsi.NE, NE_i);
    end

    if isfield(R.(id),'LPadSol')
        NE_c = pullSolGFP_E_OneSignal(R.(id).LPadSol, sleepCat, 'P_NE_E');
        D.Contra.NE = stackIfAny(D.Contra.NE, NE_c);
    end

    if isfield(R.(id),'AudSol')
        NE_a = pullSolGFP_E_OneSignal(R.(id).AudSol, sleepCat, 'P_NE_E');
        D.Auditory.NE = stackIfAny(D.Auditory.NE, NE_a);
    end
end

% ---------------- ACh group ----------------
for i = 1:numel(miceGFP_ACh)
    id = miceGFP_ACh{i};

    if ~isfield(R,id)
        warning('Mouse %s not found in Stim_results.', id);
        continue
    end

    if isfield(R.(id),'LPadSol')
        ACh_i = pullSolGFP_E_OneSignal(R.(id).LPadSol, sleepCat, 'P_ACh_E');
        D.Ipsi.ACh = stackIfAny(D.Ipsi.ACh, ACh_i);
    end

    if isfield(R.(id),'RPadSol')
        ACh_c = pullSolGFP_E_OneSignal(R.(id).RPadSol, sleepCat, 'P_ACh_E');
        D.Contra.ACh = stackIfAny(D.Contra.ACh, ACh_c);
    end

    if isfield(R.(id),'AudSol')
        ACh_a = pullSolGFP_E_OneSignal(R.(id).AudSol, sleepCat, 'P_ACh_E');
        D.Auditory.ACh = stackIfAny(D.Auditory.ACh, ACh_a);
    end
end

end

function X = pullSolGFP_E_OneSignal(Ssol, sleepCat, hemiTag)

X = [];

if ~isstruct(Ssol)
    return
end

SS = [];

if isfield(Ssol, sleepCat)
    SS = Ssol.(sleepCat);
elseif isfield(Ssol,'All')
    SS = Ssol.All;
else
    fns = fieldnames(Ssol);
    for k = 1:numel(fns)
        if isstruct(Ssol.(fns{k}))
            SS = Ssol.(fns{k});
            break
        end
    end
end

if isempty(SS) || ~isstruct(SS)
    return
end

X = getMatrixAnyGFP_E(SS, hemiTag);

end

%% =====================================================================
%% GFP FIELD EXTRACTOR FOR _E STRUCTURE
%% =====================================================================

function M = getMatrixAnyGFP_E(S, hemiTag)
% hemiTag should be:
%   'P_NE_E'
%   'P_ACh_E'
%
% This prioritizes _E fields but has fallback support.

M = [];

if ~isstruct(S)
    return
end

% Remove _E to allow fallback
hemiTagNoE = erase(string(hemiTag), "_E");
hemiTagNoE = char(hemiTagNoE);

% ------------------------------------------------------------
% Preferred nested:
%   S.GFP.P_NE_E
%   S.GFP.P_ACh_E
% ------------------------------------------------------------
M = tryLeaves(getfield_safe(S, {'GFP', hemiTag}));
if ~isempty(M)
    return
end

% ------------------------------------------------------------
% Preferred flat:
%   S.GFP_P_NE_E
%   S.GFP_P_ACh_E
% ------------------------------------------------------------
flatName = ['GFP_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName));
    if ~isempty(M)
        return
    end
end

% ------------------------------------------------------------
% Sometimes the root field can be:
%   S.P_NE_E
%   S.P_ACh_E
% ------------------------------------------------------------
if isfield(S, hemiTag)
    M = tryLeaves(S.(hemiTag));
    if ~isempty(M)
        return
    end
end

% ------------------------------------------------------------
% Fallback nested non-E:
%   S.GFP.P_NE
%   S.GFP.P_ACh
% ------------------------------------------------------------
M = tryLeaves(getfield_safe(S, {'GFP', hemiTagNoE}));
if ~isempty(M)
    warning('Using fallback non-E field GFP.%s because GFP.%s was not found.', hemiTagNoE, hemiTag);
    return
end

% ------------------------------------------------------------
% Fallback flat non-E:
%   S.GFP_P_NE
%   S.GFP_P_ACh
% ------------------------------------------------------------
flatNameNoE = ['GFP_' hemiTagNoE];
if isfield(S, flatNameNoE)
    M = tryLeaves(S.(flatNameNoE));
    if ~isempty(M)
        warning('Using fallback non-E field %s because %s was not found.', flatNameNoE, flatName);
        return
    end
end

% ------------------------------------------------------------
% Search one level deeper
% ------------------------------------------------------------
fns = fieldnames(S);

for i = 1:numel(fns)
    val = S.(fns{i});

    if ~isstruct(val)
        continue
    end

    M = tryLeaves(getfield_safe(val, {'GFP', hemiTag}));
    if ~isempty(M)
        return
    end

    if isfield(val, flatName)
        M = tryLeaves(val.(flatName));
        if ~isempty(M)
            return
        end
    end

    if isfield(val, hemiTag)
        M = tryLeaves(val.(hemiTag));
        if ~isempty(M)
            return
        end
    end
end

end

function node = getfield_safe(S, path)

node = [];

if ~isstruct(S)
    return
end

node = S;

for i = 1:numel(path)
    p = path{i};

    if ~isfield(node,p)
        node = [];
        return
    end

    node = node.(p);
end

end

function M = tryLeaves(node)

M = [];

if isempty(node)
    return
end

if isnumeric(node)
    M = orientEventsBySamples(node);
    return
end

if ~isstruct(node)
    return
end

% Common leaf names in saved event result structures
leafOrder = {'Raw','raw','data','Data','NormData','normData','Mean','mean','values','Values'};

for k = 1:numel(leafOrder)
    fn = leafOrder{k};

    if isfield(node,fn) && ~isempty(node.(fn)) && isnumeric(node.(fn))
        M = orientEventsBySamples(node.(fn));
        return
    end
end

% If no known leaf is found, search first numeric child
fns = fieldnames(node);
for k = 1:numel(fns)
    if isnumeric(node.(fns{k})) && ~isempty(node.(fns{k}))
        M = orientEventsBySamples(node.(fns{k}));
        return
    end
end

end

function Xev = orientEventsBySamples(X)

if isempty(X)
    Xev = [];
    return
end

if isvector(X)
    Xev = X(:).';
    return
end

[s1,s2] = size(X);

% Stim traces are usually around 900 or 901 samples: -15 to +15 s at 30 Hz
isSample1 = abs(s1 - 900) <= 6 || abs(s1 - 901) <= 6 || abs(s1 - 899) <= 6;
isSample2 = abs(s2 - 900) <= 6 || abs(s2 - 901) <= 6 || abs(s2 - 899) <= 6;

if isSample1 && ~isSample2
    Xev = X.';
elseif ~isSample1 && isSample2
    Xev = X;
else
    % Fallback: assume longer dimension is time
    if s1 > s2
        Xev = X.';
    else
        Xev = X;
    end
end

end

function out = stackIfAny(out, M)

if isempty(M)
    return
end

if isvector(M)
    M = M(:).';
end

if isempty(out)
    out = M;
    return
end

if size(out,2) == size(M,2)
    out = [out; M]; %#ok<AGROW>
else
    warning('Skipping matrix because sample count does not match existing data.');
end

end

%% =====================================================================
%% PLOTTING
%% =====================================================================

function h = plotGFPPanelSingleAxis(ax, P, colNE, colACh, ...
    labNE, labACh, ...
    useMedianFilterGFP, medFiltWin, ...
    plotGFP_NE, plotGFP_ACh, ...
    xWin, yLim, lineWidth)

h = struct('NE',[],'ACh',[]);

if isempty(P)
    axis(ax,'off');
    return
end

if ~isfield(P,'NE')
    P.NE = [];
end
if ~isfield(P,'ACh')
    P.ACh = [];
end

if ~plotGFP_NE
    P.NE = [];
end
if ~plotGFP_ACh
    P.ACh = [];
end

NEraw  = maybeMedFilt_eventsBySamples(P.NE,  useMedianFilterGFP && plotGFP_NE,  medFiltWin);
AChraw = maybeMedFilt_eventsBySamples(P.ACh, useMedianFilterGFP && plotGFP_ACh, medFiltWin);

t = buildTimeVec30(NEraw, AChraw);

if isempty(t)
    axis(ax,'off');
    return
end

[mNE,  cNE ] = meanCI(NEraw);
[mACh, cACh] = meanCI(AChraw);

hold(ax,'on');

if plotGFP_NE && ~isempty(mNE)
    ciPatch(ax, t, cNE, colNE, 0.15);
    h.NE = plot(ax, t, mNE, '-', ...
        'LineWidth',lineWidth, ...
        'Color',colNE, ...
        'DisplayName',labNE);
end

if plotGFP_ACh && ~isempty(mACh)
    ciPatch(ax, t, cACh, colACh, 0.15);
    h.ACh = plot(ax, t, mACh, '-', ...
        'LineWidth',lineWidth, ...
        'Color',colACh, ...
        'DisplayName',labACh);
end

xlim(ax,xWin);

if ~isempty(yLim)
    ylim(ax,yLim);
else
    yl = ylim(ax);
    if all(isfinite(yl)) && diff(yl) > 0
        pad = 0.08 * diff(yl);
        ylim(ax,[yl(1)-pad yl(2)+pad]);
    end
end

box(ax,'off');
axis(ax,'square');

end

function addLegendGFP(ax, hStruct, labNE, labACh, tokenSize, fontName, fontSizeLeg)

hs = gobjects(0);
labs = {};

if isfield(hStruct,'NE') && ~isempty(hStruct.NE) && isgraphics(hStruct.NE)
    hs(end+1) = hStruct.NE; %#ok<AGROW>
    labs{end+1} = labNE; %#ok<AGROW>
end

if isfield(hStruct,'ACh') && ~isempty(hStruct.ACh) && isgraphics(hStruct.ACh)
    hs(end+1) = hStruct.ACh; %#ok<AGROW>
    labs{end+1} = labACh; %#ok<AGROW>
end

if ~isempty(hs)
    L = legend(ax, hs, labs, 'Location','best');
    set(L,'Box','off','FontName',fontName,'FontSize',fontSizeLeg);
    try
        L.ItemTokenSize = tokenSize;
        L.NumColumns = numel(labs);
    catch
    end
end

end

function addStimBarAtBottom(ax, x0, x1, faceRGB, alphaVal, barFrac)

yl = ylim(ax);

yrange = yl(2) - yl(1);
barHeight = barFrac * yrange;

y0 = yl(1);
y1 = yl(1) + barHeight;

hRect = patch(ax, ...
    [x0 x1 x1 x0], ...
    [y0 y0 y1 y1], ...
    faceRGB, ...
    'EdgeColor','none', ...
    'FaceAlpha',alphaVal, ...
    'Clipping','on', ...
    'HandleVisibility','off');

try
    uistack(hRect,'bottom');
catch
end

ylim(ax,yl);
ax.YLimMode = 'manual';

end

function styleAxisSingle(ax, fontName, fontSizeAx)

set(ax, ...
    'FontName',fontName, ...
    'FontSize',fontSizeAx, ...
    'TickDir','out', ...
    'XColor','k', ...
    'YColor','k');

box(ax,'off');

end

%% =====================================================================
%% MEAN / CI / TIME
%% =====================================================================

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
    mu  = [];
    yCI = [];
    return
end

if isvector(X)
    X = X(:).';
end

X = maybeLPF_eventsBySamples(X);

n  = sum(isfinite(X),1);
mu = mean(X,1,'omitnan');
se = std(X,0,1,'omitnan') ./ sqrt(max(n,1));

try
    tcrit = tinv(0.975, max(n - 1, 1));
    tcrit(n < 2) = NaN;
catch
    tcrit = 1.96 .* ones(size(mu));
    tcrit(n < 2) = NaN;
end

yCI = [mu - tcrit .* se; mu + tcrit .* se];

end

function ciPatch(ax, t, yCI, colorRGB, alphaVal)

if isempty(yCI) || isempty(t)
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
    'HandleVisibility','off', ...
    'Clipping','on');

end

%% =====================================================================
%% FILTERING
%% =====================================================================

function Xf = maybeMedFilt_eventsBySamples(X, useMedFilt, winN)

if isempty(X) || ~useMedFilt
    Xf = X;
    return
end

X = double(X);

if isvector(X)
    X = X(:).';
end

winN = max(1, round(winN));
if mod(winN,2)==0
    winN = winN + 1;
end

Xf = X;

for r = 1:size(X,1)
    xr = X(r,:);

    if all(~isfinite(xr))
        continue
    end

    if any(isnan(xr))
        Xf(r,:) = medfiltFiniteSegments(xr, winN);
    else
        try
            Xf(r,:) = medfilt1(xr, winN, 'omitnan', 'truncate');
        catch
            Xf(r,:) = medfilt1(xr, winN);
        end
    end
end

end

function y = medfiltFiniteSegments(x, winN)

y = x;
good = isfinite(x);

if ~any(good)
    return
end

d = diff([false good false]);
starts = find(d == 1);
ends   = find(d == -1) - 1;

for k = 1:numel(starts)
    idx = starts(k):ends(k);

    if numel(idx) < winN
        continue
    end

    seg = x(idx);

    try
        y(idx) = medfilt1(seg, winN, 'omitnan', 'truncate');
    catch
        y(idx) = medfilt1(seg, winN);
    end
end

end

function Xf = maybeLPF_eventsBySamples(X)

global EVENT_LPF_CFG

if isempty(X)
    Xf = X;
    return
end

if ~isstruct(EVENT_LPF_CFG) || ~isfield(EVENT_LPF_CFG,'use') || ~EVENT_LPF_CFG.use
    Xf = X;
    return
end

X = double(X);

if isvector(X)
    X = X(:).';
end

Xf = X;

for r = 1:size(X,1)
    xr = X(r,:);

    if all(~isfinite(xr))
        continue
    end

    good = isfinite(xr);

    if all(good)
        try
            Xf(r,:) = filtfilt(EVENT_LPF_CFG.b, EVENT_LPF_CFG.a, xr);
        catch
            Xf(r,:) = xr;
        end
    else
        Xf(r,:) = filtfiltFiniteSegments(xr, EVENT_LPF_CFG.b, EVENT_LPF_CFG.a);
    end
end

end

function y = filtfiltFiniteSegments(x, b, a)

y = x;
good = isfinite(x);

if ~any(good)
    return
end

d = diff([false good false]);
starts = find(d == 1);
ends   = find(d == -1) - 1;

minN = 3 * max(numel(a), numel(b));

for k = 1:numel(starts)
    idx = starts(k):ends(k);

    if numel(idx) < minN
        continue
    end

    seg = x(idx);

    try
        y(idx) = filtfilt(b, a, seg);
    catch
        y(idx) = seg;
    end
end

end