function Plot_XcorrFromCache(rootFolder, animalID, varargin)
% Plot_XcorrFromCache
% -------------------------------------------------------------------------
% Loads previously-saved xcorr cache/results (.mat) and makes OVERLAY plots.
% No re-computation of signals or xcorr.
%
% What it does (overlay):
%   - For each (pairName, side) it overlays ALL selected event keys + sleep keys
%     on the SAME axes.
%   - Legend is built ONLY from line handles => accurate.
%   - No peak markers. Thin lines.
%   - Uses a more distinguishable color set (lines(N) + shuffled index).
%
% Expected saved struct layout:
%   Cache.xcorr.events.<eventKey>.<pairName>.<storeSide>.r       [N x L]
%   Cache.xcorr.events.<eventKey>.<pairName>.<storeSide>.lagsSec [L x 1]
%   Cache.xcorr.sleep.<sleepKey>.<pairName>.<storeSide>.r        [N x L]
%   Cache.xcorr.sleep.<sleepKey>.<pairName>.<storeSide>.lagsSec  [L x 1]
%
% USAGE:
%   Plot_XcorrFromCache(rootFolder,'NEACh011')
%   Plot_XcorrFromCache(rootFolder,'NEACh011','onlyPairs',{'GFP_P_NE_vs_CBV_P_NE'})
%   Plot_XcorrFromCache(rootFolder,'NEACh011','onlyKeys',{'StimContra','NREM'})
%   Plot_XcorrFromCache(rootFolder,'NEACh011','saveFigs',true,'closeFigs',true)
%
% OPTIONS (name-value):
%   'cacheFile'   : filename inside CombinedImaging to load (default: '*_XcorrCache.mat' first match)
%   'outDir'      : directory to save figures (default: CombinedImaging/XcorrFigs_FromCache)
%   'makeEvents'  : include events domain (default true)
%   'makeSleep'   : include sleep domain (default true)
%   'onlyKeys'    : cellstr list of keys to include (matches eventKey or sleepKey); empty = all
%   'onlyPairs'   : cellstr list of pairNames to include; empty = all
%   'onlySides'   : cellstr list of storeSide to include; empty = all
%   'showSEM'     : show mean ± SEM shading (default false; easier to read overlays)
%   'lineWidth'   : line width (default 1.0)
%   'alphaSEM'    : SEM alpha (default 0.10)
%   'saveFigs'    : save figures (default true)
%   'figFormats'  : {'png','pdf','fig'} (default {'png','pdf','fig'})
%   'closeFigs'   : close figures after saving (default false)
%   'normalizeLabel' : ylabel label hint (default 'xcorr')
%   'titlePrefix' : optional prefix in figure titles (default '')
%   'colorOrder'  : Nx3 custom color matrix (default: auto)
%   'colorShuffle': logical, shuffle default color order for separation (default true)
%
% Notes:
% - PairName strings created by the builder are already explicit about A vs B,
%   e.g. "GFP_P_NE_vs_CBV_P_NE" so you can tell which leads which.
% - xcorr(a,b): positive lag means "a leads b" (a shifted forward aligns with b).
% -------------------------------------------------------------------------

%% ---------------------- Parse inputs ----------------------
p = inputParser;
p.addRequired('rootFolder', @(x)ischar(x)||isstring(x));
p.addRequired('animalID',   @(x)ischar(x)||isstring(x));

p.addParameter('cacheFile','', @(x)ischar(x)||isstring(x));
p.addParameter('outDir','',    @(x)ischar(x)||isstring(x));

p.addParameter('makeEvents', true,  @(x)islogical(x)&&isscalar(x));
p.addParameter('makeSleep',  true,  @(x)islogical(x)&&isscalar(x));

p.addParameter('onlyKeys',  {}, @(x)iscell(x) || isstring(x));
p.addParameter('onlyPairs', {}, @(x)iscell(x) || isstring(x));
p.addParameter('onlySides', {}, @(x)iscell(x) || isstring(x));

p.addParameter('showSEM', false, @(x)islogical(x)&&isscalar(x));
p.addParameter('alphaSEM', 0.10, @(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
p.addParameter('lineWidth', 1.0, @(x)isnumeric(x)&&isscalar(x)&&x>0);

p.addParameter('saveFigs', true, @(x)islogical(x)&&isscalar(x));
p.addParameter('figFormats', {'png','pdf','fig'}, @(x)iscell(x));
p.addParameter('closeFigs', false, @(x)islogical(x)&&isscalar(x));
p.addParameter('normalizeLabel','xcorr', @(x)ischar(x)||isstring(x));

p.addParameter('titlePrefix','', @(x)ischar(x)||isstring(x));

p.addParameter('colorOrder', [], @(x)isnumeric(x) && (isempty(x) || (size(x,2)==3)));
p.addParameter('colorShuffle', true, @(x)islogical(x)&&isscalar(x));

p.parse(rootFolder, animalID, varargin{:});
opt = p.Results;

opt.onlyKeys  = cellstr(opt.onlyKeys);
opt.onlyPairs = cellstr(opt.onlyPairs);
opt.onlySides = cellstr(opt.onlySides);

%% ---------------------- Locate cache file ----------------------
dataLocation = fullfile(char(opt.rootFolder), char(opt.animalID), 'CombinedImaging');
if ~exist(dataLocation,'dir')
    error('Missing folder: %s', dataLocation);
end

if isempty(opt.cacheFile)
    dd = dir(fullfile(dataLocation, '*_XcorrCache.mat'));
    if isempty(dd)
        dd = dir(fullfile(dataLocation, '*Xcorr*Cache*.mat'));
    end
    if isempty(dd)
        dd = dir(fullfile(dataLocation, '*xcorr*cache*.mat'));
    end
    if isempty(dd)
        error('No cache file found in %s', dataLocation);
    end
    cachePath = fullfile(dataLocation, dd(1).name);
else
    cachePath = fullfile(dataLocation, char(opt.cacheFile));
    if ~exist(cachePath,'file')
        error('cacheFile not found: %s', cachePath);
    end
end

S = load(cachePath, '-mat');

Cache = [];
if isfield(S,'Cache')
    Cache = S.Cache;
elseif isfield(S,'XcorrCache')
    Cache = S.XcorrCache;
elseif isfield(S,'XC')
    Cache = S.XC;
end
if isempty(Cache) || ~isstruct(Cache)
    error('Could not find a Cache-like struct in %s. Fields present: %s', cachePath, strjoin(fieldnames(S),', '));
end
if ~isfield(Cache,'xcorr') || ~isstruct(Cache.xcorr)
    error('Cache.xcorr missing in %s', cachePath);
end

%% ---------------------- Output dir ----------------------
if isempty(opt.outDir)
    outDir = fullfile(dataLocation, 'XcorrFigs_FromCache');
else
    outDir = char(opt.outDir);
end
if opt.saveFigs && ~exist(outDir,'dir')
    mkdir(outDir);
end

fprintf('Loaded cache: %s\n', cachePath);
if opt.saveFigs
    fprintf('Saving figures to: %s\n', outDir);
end

%% ---------------------- Plot overlays (events + sleep) ----------------------
plotOverlay_EventsAndSleep(Cache.xcorr, opt, outDir);

end

%% ======================================================================
%                              Helpers
% ======================================================================

function plotOverlay_EventsAndSleep(xc, opt, outDir)

haveEvents = isfield(xc,'events') && isstruct(xc.events) && opt.makeEvents;
haveSleep  = isfield(xc,'sleep')  && isstruct(xc.sleep)  && opt.makeSleep;

if ~haveEvents && ~haveSleep
    fprintf('No events/sleep domain present to plot.\n');
    return
end

% ---- collect keys ----
evKeys = {};
slKeys = {};
if haveEvents
    evKeys = stripNonDataNames(fieldnames(xc.events));
end
if haveSleep
    slKeys = stripNonDataNames(fieldnames(xc.sleep));
end

% respect onlyKeys (can match either event key or sleep key)
if ~isempty(opt.onlyKeys)
    evKeys = evKeys(ismember(evKeys, opt.onlyKeys));
    slKeys = slKeys(ismember(slKeys, opt.onlyKeys));
end

% ---- collect pairNames across selected domains/keys ----
pairSet = {};
if haveEvents
    pairSet = [pairSet; collectPairsAcrossKeys(xc.events, evKeys)];
end
if haveSleep
    pairSet = [pairSet; collectPairsAcrossKeys(xc.sleep, slKeys)];
end
pairSet = unique(pairSet, 'stable');

if ~isempty(opt.onlyPairs)
    pairSet = pairSet(ismember(pairSet, opt.onlyPairs));
end

if isempty(pairSet)
    fprintf('No pairNames to plot after filtering.\n');
    return
end

% ---- for each pairName, collect sides across domains/keys ----
for ip = 1:numel(pairSet)
    pairName = pairSet{ip};

    allSides = {};
    if haveEvents
        allSides = [allSides; collectSidesForPairAcrossKeys(xc.events, evKeys, pairName)];
    end
    if haveSleep
        allSides = [allSides; collectSidesForPairAcrossKeys(xc.sleep, slKeys, pairName)];
    end
    allSides = unique(allSides, 'stable');

    if ~isempty(opt.onlySides)
        allSides = allSides(ismember(allSides, opt.onlySides));
    end
    if isempty(allSides), continue; end

    for isd = 1:numel(allSides)
        side = allSides{isd};
        makeOverlayFig_EventsAndSleep(xc, evKeys, slKeys, pairName, side, opt, outDir);
    end
end

end

function makeOverlayFig_EventsAndSleep(xc, evKeys, slKeys, pairName, side, opt, outDir)

curves = struct('label',{},'lags',{},'mu',{},'se',{},'n',{},'domain',{},'key',{});

% ---- events curves ----
if isfield(xc,'events') && isstruct(xc.events) && opt.makeEvents
    for iK = 1:numel(evKeys)
        key = evKeys{iK};
        [ok, lags, mu, se, n] = pullCurve(xc.events, key, pairName, side);
        if ~ok, continue; end
        curves(end+1) = struct( ...
            'label', sprintf('events:%s (N=%d)', key, n), ...
            'lags', lags, 'mu', mu, 'se', se, 'n', n, ...
            'domain','events','key',key); %#ok<AGROW>
    end
end

% ---- sleep curves ----
if isfield(xc,'sleep') && isstruct(xc.sleep) && opt.makeSleep
    for iK = 1:numel(slKeys)
        key = slKeys{iK};
        [ok, lags, mu, se, n] = pullCurve(xc.sleep, key, pairName, side);
        if ~ok, continue; end
        curves(end+1) = struct( ...
            'label', sprintf('sleep:%s (N=%d)', key, n), ...
            'lags', lags, 'mu', mu, 'se', se, 'n', n, ...
            'domain','sleep','key',key); %#ok<AGROW>
    end
end

if isempty(curves)
    fprintf('[%s/%s] no curves found.\n', pairName, side);
    return
end

% ---- color selection (distinguishable) ----
nC = numel(curves);
C = getDistinguishableColors(nC, opt);

% ---- plot ----
figName = sprintf('%s_%s__events+sleep', pairName, side);
f = figure('Color','w','Name',figName);

ax = axes(f); hold(ax,'on');

lh = gobjects(0);
lab = {};

for i = 1:numel(curves)
    lags = curves(i).lags;
    mu   = curves(i).mu;
    se   = curves(i).se;

    if opt.showSEM
        % SEM band in same color, but hidden from legend
        fill(ax, [lags; flipud(lags)], [mu-se; flipud(mu+se)], ...
            C(i,:), 'FaceAlpha', opt.alphaSEM, 'EdgeColor','none', 'HandleVisibility','off');
    end

    h = plot(ax, lags, mu, 'LineWidth', opt.lineWidth, 'Color', C(i,:));
    lh(end+1) = h; %#ok<AGROW>
    lab{end+1} = curves(i).label; %#ok<AGROW>
end

xline(ax, 0, '--', 'HandleVisibility','off');
axis square
xlabel(ax, 'Lag (s)');
ylabel(ax, opt.normalizeLabel);

% Title: explicit about A vs B from pairName; also adds a reminder about sign convention
tp = char(opt.titlePrefix);
if ~isempty(tp), tp = [tp ' | ']; end
title(ax, sprintf('%s%s | %s | %s\n(+lag means A leads B; pairName is "A_vs_B")', ...
    tp, pairName, side, 'events+sleep overlay'), 'Interpreter','none');

grid(ax,'on'); axis(ax,'tight');

% Accurate legend: handles + labels
legend(ax, lh, lab, 'Interpreter','none', 'Location','best');

% Save
if opt.saveFigs
    base = fullfile(outDir, figName);
    for ff = 1:numel(opt.figFormats)
        fmt = lower(opt.figFormats{ff});
        switch fmt
            case 'png'
                exportgraphics(f, [base '.png'], 'Resolution', 300);
            case 'pdf'
                exportgraphics(f, [base '.pdf'], 'ContentType','vector');
            case 'fig'
                savefig(f, [base '.fig']);
        end
    end
end

if opt.closeFigs
    close(f);
end

end

function [ok, lags, mu, se, n] = pullCurve(DomainStruct, key, pairName, side)
ok = false; lags = []; mu = []; se = []; n = 0;

if ~isfield(DomainStruct, key), return; end
D = DomainStruct.(key);
if ~isstruct(D) || ~isfield(D, pairName), return; end
P = D.(pairName);
if ~isstruct(P) || ~isfield(P, side), return; end
R = P.(side);

if ~isstruct(R) || ~isfield(R,'r') || isempty(R.r) || ~isfield(R,'lagsSec') || isempty(R.lagsSec)
    return
end

rmat = R.r;          % [N x L]
lags = R.lagsSec(:); % [L x 1]

mu = mean(rmat, 1, 'omitnan'); mu = mu(:);
nEff = sum(isfinite(rmat),1);
se = std(rmat, 0, 1, 'omitnan') ./ max(sqrt(nEff),1); se = se(:);

n = size(rmat,1);
ok = true;
end

function pairs = collectPairsAcrossKeys(DomainStruct, keys)
pairs = {};
for iK = 1:numel(keys)
    key = keys{iK};
    if ~isfield(DomainStruct, key), continue; end
    Dk = DomainStruct.(key);
    if ~isstruct(Dk), continue; end
    pn = stripNonDataNames(fieldnames(Dk));
    pairs = [pairs; pn(:)]; %#ok<AGROW>
end
pairs = unique(pairs, 'stable');
end

function sides = collectSidesForPairAcrossKeys(DomainStruct, keys, pairName)
sides = {};
for iK = 1:numel(keys)
    key = keys{iK};
    if ~isfield(DomainStruct, key), continue; end
    Dk = DomainStruct.(key);
    if ~isstruct(Dk) || ~isfield(Dk, pairName), continue; end
    Pk = Dk.(pairName);
    if ~isstruct(Pk), continue; end
    sn = stripNonDataNames(fieldnames(Pk));
    sides = [sides; sn(:)]; %#ok<AGROW>
end
sides = unique(sides, 'stable');
end

function names = stripNonDataNames(names)
% Remove metadata/helper fields that should not be plotted
if isempty(names), return; end
names = names(~startsWith(names,'_'));      % old style: _meta, _cfg, etc.
names = names(~strcmpi(names,'meta'));      % new style: meta
names = names(~strcmpi(names,'cfg'));       % optional
names = names(~strcmpi(names,'info'));      % optional
end

function C = getDistinguishableColors(n, opt)
% Returns n visually distinct colors using an explicitly defined palette.
% If opt.colorOrder is provided, that takes priority.

% ---- User override ----
if ~isempty(opt.colorOrder)
    base = opt.colorOrder;
    if size(base,1) < n
        k = ceil(n/size(base,1));
        base = repmat(base, k, 1);
    end
    C = base(1:n,:);
    return
end

% ------------------------------------------------------------------
% Explicit high-contrast palette (manually written RGB values)
% Carefully spaced in hue + luminance for better separation
% ------------------------------------------------------------------
base = [ ...
    0.0000    0.4470    0.7410  % Strong Blue
    0.8500    0.3250    0.0980  % Strong Orange
    0.0000    0.6000    0.5000  % Teal
    0.6350    0.0780    0.1840  % Dark Red
    0.4660    0.6740    0.1880  % Green
    0.4940    0.1840    0.5560  % Purple
    0.3010    0.7450    0.9330  % Cyan
    0.9290    0.6940    0.1250  % Yellow
    0.2500    0.2500    0.2500  % Dark Gray
    0.0000    0.0000    0.0000  % Black
    0.9000    0.0000    0.9000  % Magenta
    0.0000    0.8000    0.0000  % Bright Green
];

% Optional shuffle to avoid similar neighbors
if opt.colorShuffle && n > 4
    idx = [1:2:size(base,1), 2:2:size(base,1)];
    base = base(idx,:);
end

% Repeat if more curves than base colors
if n <= size(base,1)
    C = base(1:n,:);
else
    k = ceil(n/size(base,1));
    base = repmat(base, k, 1);
    C = base(1:n,:);
end

end