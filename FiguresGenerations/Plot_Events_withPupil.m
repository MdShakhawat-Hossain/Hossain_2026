function Plot_Events_withPupil(whichCat, animalIDs, varargin)
% Plot_Events — simple plotting (no axis limit engineering) for stim|whisk|movement|opto
% - Left yyaxis: two CBVs (LH = ACh hemisphere; RH = NE hemisphere)
% - Right yyaxis: GFP NE, GFP ACh; + Pupil (black) for OPTO if present
% - Synthetic time @30 Hz: t = (0:N-1)/30 - 15
% - Shaded bands (stim: 0–1 s; opto: 0–5 s) added AFTER plotting using auto y-limits
% - Legend box off; optional legend naming via 'legendMode' = 'NEACh'|'CaMKIIa'
% - Saves and closes figures when 'saveFigs' = 'y'
%
% Examples:
%   Plot_Events('stim', {'NEACh056','NEACh059'}, 'legendMode','NEACh','saveFigs','y');
%   Plot_Events('opto', {'NEACh056'}, 'legendMode','CaMKIIa');

%% args
if nargin < 2, error('Usage: Plot_Events(whichCat, animalIDsCell, ...)'); end
p = inputParser;
addParameter(p,'legendMode','NEACh',@(s)ischar(s)||isstring(s));
addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));
parse(p,varargin{:});
legendMode = upper(string(p.Results.legendMode));
saveFigs   = char(p.Results.saveFigs);

whichCat  = lower(string(whichCat));
animalIDs = cellstr(string(animalIDs));
rootFolder = pwd;

%% colors
colCBV_LH = [0.85 0.10 0.10];   % CBV LH (ACh hemisphere), deep red
colCBV_RH = [1.00 0.40 0.40];   % CBV RH (NE hemisphere), lighter red
colNE     = [0.4660 0.6740 0.1880];   % NE (right axis color)
colACh    = [0 0.4470 0.7410];        % ACh GFP
colPupil  = [0 0 0];                  % black

%% legend labels for GFP
switch legendMode
    case "CAMKIIA"
        labNE  = 'CaMKIIa RH';
        labACh = 'CaMKIIa LH';
    otherwise
        labNE  = 'NE';
        labACh = 'ACh';
end

switch whichCat
    case "stim"
        [ok,R] = loadResults(fullfile(rootFolder,'Stim_results.mat'), 'Stim_results');
        if ~ok, return; end
        mice = intersect(animalIDs, fieldnames(R));
        if isempty(mice), warning('No requested animals found in Stim_results.'); return; end

        D = buildStim_IpsiContra_nested(R, mice);
        haveAud = hasAnyPanel(D.Auditory);

        f = figure('Color','w','Position',[100 100 1200 450]);
        tlo = tiledlayout(f,1,2+haveAud,'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, sprintf('Stimulus Evoked Response — %s', strjoin(mice,', ')));

        ax1 = nexttile(tlo); hold(ax1,'on');
        plotStimPanel(ax1, D.Ipsi,   'Ipsi',   colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh);

        ax2 = nexttile(tlo); hold(ax2,'on');
        plotStimPanel(ax2, D.Contra, 'Contra', colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh);

        if haveAud
            ax3 = nexttile(tlo); hold(ax3,'on');
            plotStimPanel(ax3, D.Auditory, 'Auditory', colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh);
        end

        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('Stim_IpsiContra_%s', strjoin(mice,'_')));

    case {"whisk","movement","opto"}
        switch whichCat
            case "whisk",    resFile='Whisk_results.mat';    resVar='Whisk_results';    ttl='Whisk';
            case "movement", resFile='Movement_results.mat'; resVar='Movement_results'; ttl='Movement';
            case "opto",     resFile='OptoStim_results.mat'; resVar='OptoStim_results'; ttl='OptoStim';
        end
        [ok,R] = loadResults(fullfile(rootFolder,resFile), resVar);
        if ~ok, return; end

        mice = intersect(animalIDs, fieldnames(R));
        if isempty(mice), warning('No requested animals found in %s.', resVar); return; end

        subgroups = listSubgroupsPresent(R, mice);
        if isempty(subgroups)
            warning('No subgroups with CBV/GFP data were found for the requested animals in %s.', resVar);
            return
        end

        nSG = numel(subgroups);
        nCols = ceil(sqrt(nSG)); nRows = ceil(nSG/nCols);
        f = figure('Color','w','Position',[100 100 1300 900]);
        tlo = tiledlayout(f, nRows, nCols, 'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, sprintf('%s — %s', ttl, strjoin(mice,', ')));

        putLegend = true;
        for i = 1:nSG
            sg = subgroups{i};
            [CBV_NEraw, CBV_AChraw, NEraw, AChraw, Pupilraw] = collectGenericNested(R, mice, sg);
            ax = nexttile(tlo); hold(ax,'on');

            if isempty(CBV_NEraw) && isempty(CBV_AChraw) && isempty(NEraw) && isempty(AChraw) && isempty(Pupilraw)
                axis(ax,'off'); title(ax,[sg ' (no data)'],'Interpreter','none'); continue
            end

            t = buildTimeVec30(CBV_NEraw, CBV_AChraw, NEraw, AChraw, Pupilraw);

            [mCBV_NE,  cCBV_NE ]  = meanCI(CBV_NEraw);
            [mCBV_ACh, cCBV_ACh]  = meanCI(CBV_AChraw);
            [mNE,       cNE     ] = meanCI(NEraw);
            [mACh,      cACh    ] = meanCI(AChraw);
            [mPupil,    cPupil  ] = meanCI(Pupilraw);

            includePupil = strcmp(whichCat,"opto");

            % ---- LEFT axis: CBV LH & RH
            yyaxis(ax,'left');
            hCBV_LH=[]; hCBV_RH=[];
            if ~isempty(mCBV_ACh)
                ciPatch(ax, t, cCBV_ACh, colCBV_LH, 0.20);
                hCBV_LH = plot(ax, t, mCBV_ACh, '-', 'LineWidth',2, 'Color', colCBV_LH, 'Clipping','on');
            end
            if ~isempty(mCBV_NE)
                ciPatch(ax, t, cCBV_NE, colCBV_RH, 0.20);
                hCBV_RH = plot(ax, t, mCBV_NE,  '-', 'LineWidth',2, 'Color', colCBV_RH, 'Clipping','on');
            end
            ylabel(ax,'\DeltaF/F (%) CBV');
            ax.YAxis(1).Color = colCBV_RH;

            % ---- RIGHT axis: GFP (and pupil for opto)
            yyaxis(ax,'right');
            hNE=[]; hACh=[]; hPupil=[];
            if ~isempty(mNE)
                ciPatch(ax, t, cNE, colNE, 0.15);
                hNE = plot(ax, t, mNE, '-', 'LineWidth',2, 'Color', colNE, 'Clipping','on');
            end
            if ~isempty(mACh)
                ciPatch(ax, t, cACh, colACh, 0.15);
                hACh = plot(ax, t, mACh,'-', 'LineWidth',2, 'Color', colACh, 'Clipping','on');
            end
            if includePupil && ~isempty(mPupil)
                ciPatch(ax, t, cPupil, colPupil, 0.12);
                hPupil = plot(ax, t, mPupil, '-', 'LineWidth',2, 'Color', colPupil, 'Clipping','on');
            end
            ylabel(ax,'\DeltaF/F (%) GFP / Pupil');
            ax.YAxis(2).Color = colNE;

            title(ax, sg, 'Interpreter','none');
            box(ax,'off'); set(ax,'TickDir','out'); set(ax,'Clipping','on');

            % shaded band AFTER plotting (use auto y-lims)
            if strcmp(whichCat,"opto")
                drawStimBandUsingCurrent(ax, 0, 5);
            end
            xlim([-5 15])
            axis square
            % legend once per figure
            if putLegend
                labs = {'CBV LH','CBV RH', char(labNE), char(labACh)};
                hs   = [hCBV_LH, hCBV_RH, hNE, hACh];
                if includePupil && ~isempty(hPupil)
                    labs{end+1} = 'Pupil (zD)';
                    hs(end+1)   = hPupil;
                end
                keep = arrayfun(@(h) ~isempty(h) && isgraphics(h), hs);
                hs   = hs(keep); labs = labs(keep);
                if ~isempty(hs)
                    L = legend(ax, hs, labs, 'Location','best'); set(L,'Box','off');
                    putLegend = false;
                end
            end
        end
        
        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('%s_AllSubgroups_%s', ttl, strjoin(mice,'_')));

    otherwise
        error('whichCat must be: stim | whisk | movement | opto');
end
end

%% -------------------- STIM helpers --------------------
function tf = hasAnyPanel(P)
tf = ~isempty(P) && ( ~isempty(P.CBV_ACh) || ~isempty(P.CBV_NE) || ~isempty(P.NE) || ~isempty(P.ACh) );
end

function D = buildStim_IpsiContra_nested(R, mice)
D.Ipsi     = struct('CBV_ACh',[],'CBV_NE',[],'NE',[],'ACh',[]);
D.Contra   = D.Ipsi;
D.Auditory = D.Ipsi;
for i = 1:numel(mice)
    id = mice{i};
    [CBV_ACh_i, CBV_NE_i, NE_i, ACh_i] = collectStimOneSide(R, id, 'LPadSol','RPadSol'); % Ipsi
    D.Ipsi.CBV_ACh = [D.Ipsi.CBV_ACh; CBV_ACh_i];
    D.Ipsi.CBV_NE  = [D.Ipsi.CBV_NE;  CBV_NE_i ];
    D.Ipsi.NE      = [D.Ipsi.NE;      NE_i      ];
    D.Ipsi.ACh     = [D.Ipsi.ACh;     ACh_i     ];

    [CBV_ACh_c, CBV_NE_c, NE_c, ACh_c] = collectStimOneSide(R, id, 'RPadSol','LPadSol'); % Contra
    D.Contra.CBV_ACh = [D.Contra.CBV_ACh; CBV_ACh_c];
    D.Contra.CBV_NE  = [D.Contra.CBV_NE;  CBV_NE_c ];
    D.Contra.NE      = [D.Contra.NE;      NE_c      ];
    D.Contra.ACh     = [D.Contra.ACh;     ACh_c     ];

    if isfield(R,id) && isfield(R.(id),'AudSol')
        [CBV_ACh_a, CBV_NE_a, NE_a, ACh_a] = pullAllNested(R.(id).AudSol);
        D.Auditory.CBV_ACh = [D.Auditory.CBV_ACh; CBV_ACh_a];
        D.Auditory.CBV_NE  = [D.Auditory.CBV_NE;  CBV_NE_a ];
        D.Auditory.NE      = [D.Auditory.NE;      NE_a      ];
        D.Auditory.ACh     = [D.Auditory.ACh;     ACh_a     ];
    end
end
end

function [CBV_ACh, CBV_NE, NEraw, AChraw] = collectStimOneSide(R, id, solACh, solNE)
CBV_ACh=[]; CBV_NE=[]; NEraw=[]; AChraw=[];
if ~isfield(R,id), return; end
if isfield(R.(id), solACh)
    [CBV_ACh_side, ~, ~, ACh_side] = pullAllNested(R.(id).(solACh));
    CBV_ACh = [CBV_ACh; CBV_ACh_side];
    AChraw  = [AChraw;  ACh_side   ];
end
if isfield(R.(id), solNE)
    [~, CBV_NE_side, NE_side, ~] = pullAllNested(R.(id).(solNE));
    CBV_NE = [CBV_NE; CBV_NE_side];
    NEraw  = [NEraw;  NE_side    ];
end
end

function [CBV_ACh, CBV_NE, NEraw, AChraw] = pullAllNested(Ssol)
sg = chooseSubgroup(Ssol);
CBV_ACh=[]; CBV_NE=[]; NEraw=[]; AChraw=[];
if sg == "", return; end
SS = Ssol.(sg);
CBV_ACh = getMatrixAnyCBV(SS,'P_ACh');   % LH
CBV_NE  = getMatrixAnyCBV(SS,'P_NE');    % RH
NEraw   = getMatrixAnyGFP(SS,'P_NE');
AChraw  = getMatrixAnyGFP(SS,'P_ACh');
end

function sg = chooseSubgroup(Ssol)
fns = string(fieldnames(Ssol));
idx = find(strcmpi(fns,'All'),1,'first');
if ~isempty(idx), sg = fns(idx); return; end
for k = 1:numel(fns)
    name = fns{k};
    if hasAnyLeafDeep(Ssol.(name)), sg = name; return; end
end
sg = "";
end

%% ---------- subgroup discovery (generic) ----------
function subgroups = listSubgroupsPresent(R, mice)
keep = string([]);
for i = 1:numel(mice)
    id = mice{i}; if ~isfield(R,id), continue; end
    fns = fieldnames(R.(id));
    for k = 1:numel(fns)
        fn = string(fns{k});
        val = R.(id).(fns{k});
        if isstruct(val) && hasAnyLeafDeep(val)
            keep(end+1) = fn; %#ok<AGROW>
        end
    end
end
bad = lower(string({'timevector','tvec','fs','params','meta','notes','info'}));
subgroups = unique(cellstr(keep(~ismember(lower(keep), bad))));
end

function tf = hasAnyLeafDeep(S)
tf = false;
if ~isstruct(S), return; end
try
    tf = ~isempty(getMatrixAnyCBV(S,'P_NE'))  || ...
         ~isempty(getMatrixAnyCBV(S,'P_ACh')) || ...
         ~isempty(getMatrixAnyGFP(S,'P_NE'))  || ...
         ~isempty(getMatrixAnyGFP(S,'P_ACh')) || ...
         ~isempty(getMatrixAnyPupil(S));
catch
    tf = false;
end
end

%% ---------- collectors (generic) ----------
function [CBV_NEraw, CBV_AChraw, NEraw, AChraw, Pupilraw] = collectGenericNested(R, mice, subgroup)
CBV_NEraw=[]; CBV_AChraw=[]; NEraw=[]; AChraw=[]; Pupilraw=[];
for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    SS = R.(id).(subgroup);
    CBV_NEraw  = stackIfAny(CBV_NEraw,  getMatrixAnyCBV(SS,'P_NE'));
    CBV_AChraw = stackIfAny(CBV_AChraw, getMatrixAnyCBV(SS,'P_ACh'));
    NEraw      = stackIfAny(NEraw,      getMatrixAnyGFP(SS,'P_NE'));
    AChraw     = stackIfAny(AChraw,     getMatrixAnyGFP(SS,'P_ACh'));
    Pupilraw   = stackIfAny(Pupilraw,   getMatrixAnyPupil(SS)); % zDiameter or Diameter; hierarchical or flat
end
end

%% ---------- robust leaf getters (with orientation fix) ----------
function M = getMatrixAnyCBV(S, hemiTag)
M = [];
M = tryLeaves( getfield_safe(S, {'CBV', hemiTag}) ); if ~isempty(M), return; end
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
M = tryLeaves( getfield_safe(S, {'GFP', hemiTag}) ); if ~isempty(M), return; end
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
% Supports hierarchical (Pupil.zDiameter / Pupil.Diameter) and flat (Pupil_zDiameter / Pupil_Diameter)
M = [];
if ~isstruct(S), return; end
% hierarchical
M = tryLeaves(getfield_safe(S, {'Pupil','zDiameter'})); if ~isempty(M), return; end
M = tryLeaves(getfield_safe(S, {'Pupil','Diameter'}));  if ~isempty(M), return; end
% flat
if isfield(S, 'Pupil_zDiameter'), M = tryLeaves(S.Pupil_zDiameter); if ~isempty(M), return; end, end
if isfield(S, 'Pupil_Diameter'),  M = tryLeaves(S.Pupil_Diameter);  if ~isempty(M), return; end, end
% wrappers
fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if ~isstruct(val), continue; end
    M = tryLeaves(getfield_safe(val, {'Pupil','zDiameter'})); if ~isempty(M), return; end
    M = tryLeaves(getfield_safe(val, {'Pupil','Diameter'}));  if ~isempty(M), return; end
    if isfield(val, 'Pupil_zDiameter'), M = tryLeaves(val.Pupil_zDiameter); if ~isempty(M), return; end, end
    if isfield(val, 'Pupil_Diameter'),  M = tryLeaves(val.Pupil_Diameter);  if ~isempty(M), return; end, end
end
end

function M = tryLeaves(node)
% Pull a matrix from common leaf names; normalize to [events x samples]
M = [];
if isempty(node) || ~isstruct(node), return; end
order = {'Zeroed','Raw','Mean','Std','StD','NormData','data','normData','raw'};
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

function Xev = orientEventsBySamples(X)
% Ensure rows = events, cols = samples (~900 @ 30 Hz, 30 s)
[s1,s2] = size(X);
isSample1 = abs(s1 - 900) <= 3 || abs(s1 - 901) <= 3 || abs(s1 - 899) <= 3;
isSample2 = abs(s2 - 900) <= 3 || abs(s2 - 901) <= 3 || abs(s2 - 899) <= 3;
if isSample1 && ~isSample2
    Xev = X.';      % transpose if samples were rows
elseif ~isSample1 && isSample2
    Xev = X;        % already events x samples
else
    % fallback: choose orientation with samples as larger dimension
    if s1 > s2, Xev = X.'; else, Xev = X; end
end
end

function node = getfield_safe(S, path)
node = [];
if ~isstruct(S), return; end
node = S;
for i = 1:numel(path)
    p = path{i};
    if ~isfield(node, p), node = []; return; end
    node = node.(p);
end
end

%% ---------- utils ----------
function out = stackIfAny(out, M)
if isempty(M), return; end
if isvector(M), out = [out; M(:).']; else, out = [out; M]; end %#ok<AGROW>
end

function t = buildTimeVec30(varargin)
Fs = 30; N = 0;
for k = 1:numel(varargin)
    M = varargin{k};
    if ~isempty(M), N = size(M,2); break; end
end
if N==0, t = []; else, t = (0:(N-1))/Fs - 15; end
end

function [ok,R] = loadResults(path, varname)
ok = false; R = struct();
if ~exist(path,'file'), warning('Missing %s', path); return; end
S = load(path);
if isfield(S, varname)
    R = S.(varname); ok = true; return;
end
fns = fieldnames(S);
for i=1:numel(fns)
    v = S.(fns{i});
    if isstruct(v), R = v; ok = true; return; end
end
warning('No struct variable found in %s.', path);
end

function maybeSaveAndClose(f, saveFigs, rootFolder, baseName)
if strcmpi(saveFigs,'y')
    outDir = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
    if ~exist(outDir,'dir'), mkdir(outDir); end
    set(f,'Renderer','opengl');
    base = matlab.lang.makeValidName(baseName);
    savefig(f, fullfile(outDir, [base '.fig']));
    print(f, fullfile(outDir, [base '.pdf']), '-dpdf','-bestfit','-painters');
    close(f);
end
end

%% ---------- plotting core ----------
function plotStimPanel(ax, P, panelName, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh)
if ~hasAnyPanel(P)
    axis(ax,'off'); title(ax,[panelName ' (no data)']); return
end
t = buildTimeVec30(P.CBV_NE, P.CBV_ACh, P.NE, P.ACh);
[mCBV_ACh, cCBV_ACh] = meanCI(P.CBV_ACh);
[mCBV_NE,  cCBV_NE ] = meanCI(P.CBV_NE);
[mNE,        cNE    ] = meanCI(P.NE);
[mACh,       cACh   ] = meanCI(P.ACh);

% LEFT
yyaxis(ax,'left');
hCBV_LH=[]; hCBV_RH=[];
if ~isempty(mCBV_ACh), ciPatch(ax,t,cCBV_ACh,colCBV_LH,0.20); hCBV_LH = plot(ax,t,mCBV_ACh,'-','LineWidth',2,'Color',colCBV_LH,'Clipping','on'); end
if ~isempty(mCBV_NE),  ciPatch(ax,t,cCBV_NE, colCBV_RH,0.20); hCBV_RH = plot(ax,t,mCBV_NE, '-','LineWidth',2,'Color',colCBV_RH, 'Clipping','on'); end
ylabel(ax,'\DeltaF/F (%) CBV'); ax.YAxis(1).Color = colCBV_RH;

% RIGHT
yyaxis(ax,'right');
hNE=[]; hACh=[];
if ~isempty(mNE),  ciPatch(ax,t,cNE, colNE, 0.15);  hNE  = plot(ax,t,mNE, '-','LineWidth',2,'Color',colNE,  'Clipping','on'); end
if ~isempty(mACh), ciPatch(ax,t,cACh,colACh,0.15); hACh = plot(ax,t,mACh,'-','LineWidth',2,'Color',colACh,'Clipping','on'); end
ylabel(ax,'\DeltaF/F (%) GFP'); ax.YAxis(2).Color = colNE;

title(ax, ['Stimulus — ' panelName]);
box(ax,'off'); set(ax,'TickDir','out'); set(ax,'Clipping','on');

% shaded 0–1s using auto y-lims (after plotting)
drawStimBandUsingCurrent(ax, 0, 1);

% one legend for the figure
if isempty(getappdata(ax.Parent,'legendDone'))
    labs = {'CBV LH','CBV RH', char(labNE), char(labACh)};
    hs   = [hCBV_LH, hCBV_RH, hNE, hACh];
    keep = arrayfun(@(h) ~isempty(h) && isgraphics(h), hs);
    hs   = hs(keep); labs = labs(keep);
    if ~isempty(hs), L = legend(ax, hs, labs, 'Location','best'); set(L,'Box','off'); setappdata(ax.Parent,'legendDone',true); end
end
end

%% ---------- stats & patch ----------
function [mu, yCI] = meanCI(X)
if isempty(X), mu=[]; yCI=[]; return; end
mu  = mean(X,1);
sem = std(X,0,1) / max(1,sqrt(size(X,1)));
ci  = tinv([0.025 0.975], max(1,size(X,1)-1));
yCI = [mu + ci(1)*sem; mu + ci(2)*sem];
end

function ciPatch(ax, t, yCI, colorRGB, alphaVal)
if isempty(yCI), return; end
patch('Parent',ax, 'XData',[t fliplr(t)], 'YData',[yCI(1,:) fliplr(yCI(2,:))], ...
      'FaceColor',colorRGB, 'FaceAlpha',alphaVal, 'EdgeColor','none', ...
      'HitTest','off','PickableParts','none', 'Clipping','on');
end

function drawStimBandUsingCurrent(ax, x0, x1)
% Draw a grey band from x0..x1 spanning full combined y-range, using current (auto) limits
yyaxis(ax,'left');  ylL = ylim(ax);
yyaxis(ax,'right'); ylR = ylim(ax);
ymin = min(ylL(1), ylR(1)); ymax = max(ylL(2), ylR(2));
yyaxis(ax,'left');
patch('Parent',ax, 'XData',[x0 x1 x1 x0], 'YData',[ymin ymin ymax ymax], ...
      'FaceColor',[0.6 0.6 0.6], 'FaceAlpha',0.15, 'EdgeColor','none', ...
      'HitTest','off','PickableParts','none', 'Clipping','on');
end
