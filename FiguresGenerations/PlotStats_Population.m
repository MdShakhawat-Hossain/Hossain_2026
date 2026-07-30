function PlotStats_Population(rootFolder, saveFigs, FP_animalIDs, varargin)
% PlotStats_Population
% 2x2 figure: [GFP_NE, GFP_ACh; CBV, Pupil]
% Bars = group mean across mice; jittered dots = each mouse's mean (per event).
% Optional GLME across event types on the same values that are plotted.
%
% Name-Value:
%   'metric'      : 'mean' | 'peak' | 'p2p'                  (default 'mean')
%   'doStats'     : true|false                               (default true)
%   'eventColors' : struct with fields Rest/Whisk/Stim/NREM/REM -> [r g b]
%   'ylab'        : custom y-label (applied to all panels)
%
% Requires Mean_Stats.mat produced by Analyze_evoked_stats.

opts = inputParser;
addParameter(opts,'metric','mean',@(s) any(validatestring(s,{'mean','peak','p2p'})));
addParameter(opts,'doStats',true,@(x)islogical(x) || isnumeric(x));
addParameter(opts,'eventColors',struct(),@(s)isstruct(s));
addParameter(opts,'ylab','',@(s)ischar(s)||isstring(s));
parse(opts,varargin{:});
metric     = string(opts.Results.metric);
doStats    = logical(opts.Results.doStats);
Cmap       = opts.Results.eventColors;
ylabAll    = string(opts.Results.ylab);

% Default event colors if not provided (override by passing 'eventColors', C)
if ~isfield(Cmap,'Rest'),  Cmap.Rest  = [0.75 0.75 0.75]; end
if ~isfield(Cmap,'Whisk'), Cmap.Whisk = [0.20 0.60 1.00]; end
if ~isfield(Cmap,'Stim'),  Cmap.Stim  = [1.00 0.40 0.20]; end
if ~isfield(Cmap,'NREM'),  Cmap.NREM  = [0.35 0.80 0.35]; end
if ~isfield(Cmap,'REM'),   Cmap.REM   = [0.60 0.30 0.90]; end

% Load stats
Sfile = fullfile(rootFolder,'Mean_Stats.mat');
assert(exist(Sfile,'file')==2, 'Mean_Stats.mat not found at %s', Sfile);
tmp = load(Sfile,'-mat');
Mean_Stats = tmp.Mean_Stats;

% Fixed event order
events = {'Rest','Whisk','Stim','NREM','REM'};
nE = numel(events);

% Fixed panel order (2x2 layout)
panels = { ...
   'GFP_NE',   'NE (\DeltaF/F)'; ...
   'GFP_ACh',  'ACh (\DeltaF/F)'; ...
   'CBV',      'CBV (\DeltaCBV/CBV)'; ...
   'Pupil',    'Pupil (z)' ...
};
nP = size(panels,1);

% Prepare per-panel data matrices (mice x events)
mouseLabels = FP_animalIDs(:);
nM = numel(mouseLabels);

% Collect data for each panel
Panel = cell(nP,1);
for p = 1:nP
    sig = panels{p,1};
    [Y, usedMice] = collectPerMouse(Mean_Stats, mouseLabels, sig, events, metric);
    Panel{p}.sigName   = sig;
    Panel{p}.title     = panels{p,2};
    Panel{p}.Y         = Y;           % nM x nE (NaNs where missing)
    Panel{p}.mouseIDs  = usedMice;    % cellstr, nM x 1
end

% ---- Figure (2x2) ----
figW = 8.5; figH = 7.0; % inches
fh = figure('Color','w','Units','inches','Position',[0.5 0.5 figW figH]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

for p = 1:nP
    nexttile; hold on; box off
    PD = Panel{p};
    Y  = PD.Y; % mice x events
    % Group stats
    grpMean = mean(Y,1,'omitnan');
    grpStd  = std(Y,0,1,'omitnan');
    nUsed   = sum(~isnan(Y),1);

    % Bar plot with event-specific colors
    x = 1:nE;
    for e = 1:nE
        be = bar(e, grpMean(e), 0.65, 'EdgeColor','k','LineWidth',0.75);
        set(be,'FaceColor', getColorFor(events{e}, Cmap));
    end
    % Error bars (std)
    errorbar(x, grpMean, grpStd, 'k', 'LineStyle','none', 'LineWidth',0.75, 'CapSize',8);

    % Jittered scatter for each mouse/event
    rng(1);
    for e = 1:nE
        vals = Y(:,e);
        ii   = ~isnan(vals);
        if ~any(ii), continue; end
        jitter = (rand(sum(ii),1)-0.5)*0.22;
        scatter(e + jitter, vals(ii), 28, 'filled', ...
            'MarkerFaceColor',[0 0 0], 'MarkerEdgeColor','none', 'MarkerFaceAlpha',0.85);
    end

    % Axes formatting
    xlim([0.4, nE+0.6]);
    set(gca,'XTick',x,'XTickLabel',events,'FontName','Arial','FontSize',10);
    if ylabAll == ""
        ylabel(defaultYLab(PD.sigName),'FontName','Arial','FontSize',11);
    else
        ylabel(ylabAll,'FontName','Arial','FontSize',11);
    end
    title(PD.title,'FontName','Arial','FontWeight','bold');
    yline(0,'k-','LineWidth',0.5);
    set(gca,'Layer','top');

    % n text
    nAll = sum(any(~isnan(Y),2));
    text(0.02, 1.02, sprintf('n = %d  (%s)', nAll, metric), ...
        'Units','normalized','FontName','Arial','FontSize',9);
end

% Save
if saveFigs
    outDir = fullfile(rootFolder,'PopulationStats');
    if ~exist(outDir,'dir'), mkdir(outDir); end
    outName = sprintf('Population_ALL_%s', upper(metric));
    exportgraphics(fh, fullfile(outDir, [outName '.pdf']), 'ContentType','vector','BackgroundColor','white','Resolution',300);
    exportgraphics(fh, fullfile(outDir, [outName '.png']), 'BackgroundColor','white','Resolution',300);
end

% ---- Stats (GLME) on each panel, if requested) ----
if doStats
    fprintf('\n===== GLME by panel (Response ~ 1 + Event + (1|Mouse)) =====\n');
    for p = 1:nP
        PD = Panel{p};
        fprintf('\n[%s | %s]\n', PD.sigName, metric);
        runGLME(PD.Y, events, PD.mouseIDs);
    end
end

end % main

% ================= helpers =================
function ylab = defaultYLab(sigName)
switch upper(string(sigName))
    case {'GFP_NE','GFP_ACH'}
        ylab = '\DeltaF/F (%)';
    case 'CBV'
        ylab = '\DeltaCBV/CBV (%)';
    case 'PUPIL'
        ylab = 'z (a.u.)';
    otherwise
        ylab = 'Value (a.u.)';
end
end

function c = getColorFor(evt, Cmap)
switch upper(evt)
    case 'REST',  c = Cmap.Rest;
    case 'WHISK', c = Cmap.Whisk;
    case 'STIM',  c = Cmap.Stim;
    case 'NREM',  c = Cmap.NREM;
    case 'REM',   c = Cmap.REM;
    otherwise,    c = [0.5 0.5 0.5];
end
end

function [Y, mouseIDs] = collectPerMouse(Mean_Stats, FP_animalIDs, sigName, events, metric)
% Build mice x events matrix of per-mouse means over trials for the chosen metric
nM = numel(FP_animalIDs);
nE = numel(events);
Y = nan(nM, nE);
mouseIDs = cell(nM,1);

for m = 1:nM
    aid = FP_animalIDs{m};
    mouseIDs{m} = aid;
    if ~isfield(Mean_Stats, aid), continue; end
    S = Mean_Stats.(aid);
    if ~isfield(S, sigName), continue; end
    Sig = S.(sigName);

    for e = 1:nE
        evt = events{e};
        if ~isfield(Sig, evt), continue; end
        if ~isfield(Sig.(evt), char(metric)), continue; end
        vec = Sig.(evt).(char(metric));
        if isempty(vec), val = NaN;
        else
            vec = vec(:);
            vec = vec(~isnan(vec));
            if isempty(vec), val = NaN; else, val = mean(vec,'omitnan'); end
        end
        Y(m,e) = val;
    end
end
end

function runGLME(Y, events, mouseIDs)
% Y: mice x events. Build long/tidy vectors with matching lengths.
[mice, evs] = size(Y);
resp  = [];
evt   = {};
mouse = {};

for m = 1:mice
    for e = 1:evs
        v = Y(m,e);
        if ~isnan(v)
            resp  = [resp; v];                   %#ok<AGROW>
            evt   = [evt;  string(events{e})];   %#ok<AGROW>
            mouse = [mouse; string(mouseIDs{m})];% #ok<AGROW>
        end
    end
end

% If insufficient data, skip
if numel(resp) < 5 || numel(unique(evt)) < 2 || numel(unique(mouse)) < 2
    fprintf('GLME skipped (insufficient data)\n');
    return
end

% Build a proper table with equal-length columns
T = table(resp, categorical(evt), categorical(mouse), ...
    'VariableNames', {'Response','Event','Mouse'});

try
    mdl  = fitglme(T, 'Response ~ 1 + Event + (1|Mouse)');
    anov = anova(mdl);
    disp(anov);
catch ME
    warning('GLME failed: %s', ME.message);
end
end
