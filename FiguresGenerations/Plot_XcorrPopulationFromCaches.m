function Out = Plot_XcorrPopulationFromCaches(rootFolder, animalIDs, varargin)
% Plot_XcorrPopulationFromCaches
% -------------------------------------------------------------------------
% Loads per-animal Cache files and makes population (across-animal) overlay
% plots. Recommended aggregation:
%   - For each animal: mean xcorr curve across trials/episodes (within-animal)
%   - Across animals: group mean ± SEM across those animal means
%
% This avoids animals with many events dominating the group curve.
%
% OUTPUT:
%   Out.curves(domain).(pairName).(side) contains:
%       .animalIDs
%       .lagsSec
%       .muAnimal   [nAnimals x L]
%       .muGroup    [1 x L]
%       .seGroup    [1 x L]
%       .nAnimals
%
% USAGE:
%   Plot_XcorrPopulationFromCaches(rootFolder, ["NEACh011","NEACh012"])
%
% OPTIONS (name-value):
%   'cacheFile'   : '' (default: auto first match *Xcorr*Cache*.mat per animal)
%   'outDir'      : '' (default: <rootFolder>/_POP_XcorrFigs)
%   'makeEvents'  : true/false
%   'makeSleep'   : true/false
%   'onlyKeys'    : keys to include (applies to both events keys and sleep keys)
%   'onlyPairs'   : pairNames to include (empty => all)
%   'onlySides'   : sides to include (empty => all)
%   'showSEM'     : true/false
%   'alphaSEM'    : default 0.12
%   'lineWidth'   : default 1.4
%   'saveFigs'    : true/false
%   'figFormats'  : {'png','pdf','fig'}
%   'closeFigs'   : true/false
%   'legendLocation' : 'best'
%
% Notes:
% - The population plots overlay *categories* (event keys + sleep keys)
%   on the same axes, grouped by (pairName, side).
% - If lags differ between animals, we interpolate each animal mean onto a
%   reference lag vector (taken from the first available curve).
% -------------------------------------------------------------------------

%% ---------------- Parse inputs ----------------
p = inputParser;
p.addRequired('rootFolder', @(x)ischar(x)||isstring(x));
p.addRequired('animalIDs',  @(x)ischar(x)||isstring(x)||iscell(x));

p.addParameter('cacheFile','', @(x)ischar(x)||isstring(x));
p.addParameter('outDir','',    @(x)ischar(x)||isstring(x));

p.addParameter('makeEvents', true,  @(x)islogical(x)&&isscalar(x));
p.addParameter('makeSleep',  true,  @(x)islogical(x)&&isscalar(x));

p.addParameter('onlyKeys',  {}, @(x)iscell(x) || isstring(x));
p.addParameter('onlyPairs', {}, @(x)iscell(x) || isstring(x));
p.addParameter('onlySides', {}, @(x)iscell(x) || isstring(x));

p.addParameter('showSEM', true,  @(x)islogical(x)&&isscalar(x));
p.addParameter('alphaSEM', 0.12, @(x)isnumeric(x)&&isscalar(x));
p.addParameter('lineWidth', 1.4, @(x)isnumeric(x)&&isscalar(x));

p.addParameter('saveFigs', true, @(x)islogical(x)&&isscalar(x));
p.addParameter('figFormats', {'png','pdf','fig'}, @(x)iscell(x));
p.addParameter('closeFigs', false, @(x)islogical(x)&&isscalar(x));
p.addParameter('legendLocation','best', @(x)ischar(x)||isstring(x));

p.parse(rootFolder, animalIDs, varargin{:});
opt = p.Results;

opt.onlyKeys  = cellstr(opt.onlyKeys);
opt.onlyPairs = cellstr(opt.onlyPairs);
opt.onlySides = cellstr(opt.onlySides);

animalIDs = cellstr(animalIDs);

%% ---------------- Output dir ----------------
if isempty(opt.outDir)
    outDir = fullfile(char(opt.rootFolder), '_POP_XcorrFigs');
else
    outDir = char(opt.outDir);
end
if opt.saveFigs && ~exist(outDir,'dir')
    mkdir(outDir);
end

%% ---------------- Load all caches ----------------
Caches = cell(numel(animalIDs),1);
have = false(numel(animalIDs),1);

for i = 1:numel(animalIDs)
    id = char(animalIDs{i});
    dataLocation = fullfile(char(opt.rootFolder), id, 'CombinedImaging');
    if ~exist(dataLocation,'dir')
        warning('[%s] Missing folder: %s', id, dataLocation);
        continue
    end

    if isempty(opt.cacheFile)
        dd = dir(fullfile(dataLocation, '*Xcorr*Cache*.mat'));
        if isempty(dd), dd = dir(fullfile(dataLocation, '*xcorr*cache*.mat')); end
        if isempty(dd)
            warning('[%s] No cache file found in %s', id, dataLocation);
            continue
        end
        cachePath = fullfile(dataLocation, dd(1).name);
    else
        cachePath = fullfile(dataLocation, char(opt.cacheFile));
        if ~exist(cachePath,'file')
            warning('[%s] cacheFile not found: %s', id, cachePath);
            continue
        end
    end

    S = load(cachePath,'-mat');

    Cache = [];
    if isfield(S,'Cache'), Cache = S.Cache;
    elseif isfield(S,'XcorrCache'), Cache = S.XcorrCache;
    elseif isfield(S,'XC'), Cache = S.XC;
    end

    if isempty(Cache) || ~isstruct(Cache) || ~isfield(Cache,'xcorr')
        warning('[%s] Cache.xcorr missing in %s', id, cachePath);
        continue
    end

    Caches{i} = Cache;
    have(i) = true;
end

animalIDs = animalIDs(have);
Caches = Caches(have);

if isempty(Caches)
    warning('No valid caches loaded. Nothing to plot.');
    Out = struct();
    return
end

%% ---------------- Determine domain/key sets ----------------
xc0 = Caches{1}.xcorr;

haveEvents = opt.makeEvents && isfield(xc0,'events') && isstruct(xc0.events);
haveSleep  = opt.makeSleep  && isfield(xc0,'sleep')  && isstruct(xc0.sleep);

if ~haveEvents && ~haveSleep
    warning('No events/sleep domains present in caches.');
    Out = struct();
    return
end

% collect all keys across animals (union)
evKeys = {};
slKeys = {};
if haveEvents
    evKeys = collectKeysAcrossAnimals(Caches, 'events');
end
if haveSleep
    slKeys = collectKeysAcrossAnimals(Caches, 'sleep');
end

if ~isempty(opt.onlyKeys)
    evKeys = evKeys(ismember(evKeys, opt.onlyKeys));
    slKeys = slKeys(ismember(slKeys, opt.onlyKeys));
end

% collect pair names across animals/domains/keys
pairSet = {};
if haveEvents
    pairSet = [pairSet; collectPairsAcrossAnimals(Caches, 'events', evKeys)]; %#ok<AGROW>
end
if haveSleep
    pairSet = [pairSet; collectPairsAcrossAnimals(Caches, 'sleep', slKeys)]; %#ok<AGROW>
end
pairSet = unique(pairSet,'stable');

if ~isempty(opt.onlyPairs)
    pairSet = pairSet(ismember(pairSet, opt.onlyPairs));
end
if isempty(pairSet)
    fprintf('No pairNames to plot after filtering.\n');
    Out = struct();
    return
end

%% ---------------- For each (pair, side): overlay categories (keys) ----------------
Out = struct();
Out.animalIDs = animalIDs;

for ip = 1:numel(pairSet)
    pairName = pairSet{ip};

    allSides = {};
    if haveEvents
        allSides = [allSides; collectSidesAcrossAnimals(Caches, 'events', evKeys, pairName)]; %#ok<AGROW>
    end
    if haveSleep
        allSides = [allSides; collectSidesAcrossAnimals(Caches, 'sleep', slKeys, pairName)]; %#ok<AGROW>
    end
    allSides = unique(allSides,'stable');

    if ~isempty(opt.onlySides)
        allSides = allSides(ismember(allSides, opt.onlySides));
    end
    if isempty(allSides), continue; end

    for isd = 1:numel(allSides)
        side = allSides{isd};

        % Build category list: events:<key> and sleep:<key>
        cats = {};
        catDomain = {};
        catKey = {};

        if haveEvents
            for k = 1:numel(evKeys)
                cats{end+1} = sprintf('events:%s', evKeys{k}); %#ok<AGROW>
                catDomain{end+1} = 'events'; %#ok<AGROW>
                catKey{end+1} = evKeys{k}; %#ok<AGROW>
            end
        end
        if haveSleep
            for k = 1:numel(slKeys)
                cats{end+1} = sprintf('sleep:%s', slKeys{k}); %#ok<AGROW>
                catDomain{end+1} = 'sleep'; %#ok<AGROW>
                catKey{end+1} = slKeys{k}; %#ok<AGROW>
            end
        end

        % Pull animal-mean curves per category
        catCurves = cell(numel(cats),1); % each: struct(label,lags,muAnimal,muGroup,seGroup,nAnimals)
        refLags = [];

        for ic = 1:numel(cats)
            dom = catDomain{ic};
            key = catKey{ic};

            [muAnimal, lags] = pullAnimalMeans(Caches, dom, key, pairName, side);

            if isempty(muAnimal)
                catCurves{ic} = [];
                continue
            end

            % choose reference lags from first valid category
            if isempty(refLags)
                refLags = lags(:);
            end

            % interpolate to ref lags if needed
            muAnimal = interpAnimalMeans(muAnimal, lags(:), refLags);

            muGroup = mean(muAnimal, 1, 'omitnan');
            nEff = sum(isfinite(muAnimal),1);
            seGroup = std(muAnimal, 0, 1, 'omitnan') ./ max(sqrt(nEff),1);

            catCurves{ic} = struct( ...
                'label', cats{ic}, ...
                'lagsSec', refLags(:), ...
                'muAnimal', muAnimal, ...
                'muGroup', muGroup(:), ...
                'seGroup', seGroup(:), ...
                'nAnimals', size(muAnimal,1));
        end

        % remove empties
        keep = ~cellfun(@isempty, catCurves);
        catCurves = catCurves(keep);
        if isempty(catCurves)
            continue
        end

        % ---- plot ----
        f = figure('Color','w','Name',sprintf('POP | %s | %s', pairName, side));
        ax = axes(f); hold(ax,'on');

        % Distinguishable colors (fixed numeric values)
        C = getDistinguishableColorsFixed(numel(catCurves));

        lh = gobjects(0);
        lab = {};

        for ic = 1:numel(catCurves)
            cc = catCurves{ic};

            if opt.showSEM
                fill(ax, [cc.lagsSec; flipud(cc.lagsSec)], ...
                    [cc.muGroup-cc.seGroup; flipud(cc.muGroup+cc.seGroup)], ...
                    C(ic,:), 'FaceAlpha', opt.alphaSEM, 'EdgeColor','none', ...
                    'HandleVisibility','off');
            end

            h = plot(ax, cc.lagsSec, cc.muGroup, 'LineWidth', opt.lineWidth, 'Color', C(ic,:));
            lh(end+1) = h; %#ok<AGROW>
            lab{end+1} = sprintf('%s (nAnimals=%d)', cc.label, cc.nAnimals); %#ok<AGROW>
        end

        xline(ax, 0, '--', 'HandleVisibility','off');
        xlabel(ax, 'Lag (s)');
        ylabel(ax, 'xcorr');
        title(ax, sprintf('POP | %s | %s (mouse-mean then group mean)', pairName, side), 'Interpreter','none');
        grid(ax,'on'); axis(ax,'tight');
        legend(ax, lh, lab, 'Interpreter','none', 'Location', char(opt.legendLocation));

        % save
        if opt.saveFigs
            base = fullfile(outDir, sprintf('POP_OVERLAY_%s_%s', pairName, side));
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
        if opt.closeFigs, close(f); end

        % store output (lightweight)
        Out.curves.(pairName).(side) = catCurves;
    end
end

end

%% ======================================================================
% Helpers
% ======================================================================

function keys = collectKeysAcrossAnimals(Caches, domain)
keys = {};
for i = 1:numel(Caches)
    xc = Caches{i}.xcorr;
    if ~isfield(xc, domain) || ~isstruct(xc.(domain)), continue; end
    kk = stripNonDataNames(fieldnames(xc.(domain)));
    keys = [keys; kk(:)]; %#ok<AGROW>
end
keys = unique(keys,'stable');
end

function pairs = collectPairsAcrossAnimals(Caches, domain, keys)
pairs = {};
for i = 1:numel(Caches)
    xc = Caches{i}.xcorr;
    if ~isfield(xc, domain) || ~isstruct(xc.(domain)), continue; end
    Dom = xc.(domain);
    for k = 1:numel(keys)
        key = keys{k};
        if ~isfield(Dom, key), continue; end
        Dk = Dom.(key);
        if ~isstruct(Dk), continue; end
        pn = stripNonDataNames(fieldnames(Dk));
        pairs = [pairs; pn(:)]; %#ok<AGROW>
    end
end
pairs = unique(pairs,'stable');
end

function sides = collectSidesAcrossAnimals(Caches, domain, keys, pairName)
sides = {};
for i = 1:numel(Caches)
    xc = Caches{i}.xcorr;
    if ~isfield(xc, domain) || ~isstruct(xc.(domain)), continue; end
    Dom = xc.(domain);
    for k = 1:numel(keys)
        key = keys{k};
        if ~isfield(Dom, key), continue; end
        Dk = Dom.(key);
        if ~isstruct(Dk) || ~isfield(Dk, pairName), continue; end
        Pk = Dk.(pairName);
        if ~isstruct(Pk), continue; end
        sn = stripNonDataNames(fieldnames(Pk));
        sides = [sides; sn(:)]; %#ok<AGROW>
    end
end
sides = unique(sides,'stable');
end

function [muAnimal, lags] = pullAnimalMeans(Caches, domain, key, pairName, side)
% Returns:
%   muAnimal: [nAnimals x L] (each row is within-animal mean across trials/episodes)
%   lags: [L x 1] (from first valid animal)
muAnimal = [];
lags = [];

for i = 1:numel(Caches)
    xc = Caches{i}.xcorr;

    if ~isfield(xc, domain) || ~isfield(xc.(domain), key), continue; end
    Dk = xc.(domain).(key);
    if ~isstruct(Dk) || ~isfield(Dk, pairName), continue; end
    Pk = Dk.(pairName);
    if ~isstruct(Pk) || ~isfield(Pk, side), continue; end
    R = Pk.(side);
    if ~isstruct(R) || ~isfield(R,'r') || isempty(R.r) || ~isfield(R,'lagsSec') || isempty(R.lagsSec)
        continue
    end

    rmat = R.r; % [N x L]
    mu = mean(rmat, 1, 'omitnan'); % [1 x L]

    if isempty(lags)
        lags = R.lagsSec(:);
    end
    muAnimal = [muAnimal; mu(:).']; %#ok<AGROW>
end

end

function muAnimal2 = interpAnimalMeans(muAnimal, lags, refLags)
% If lags differs from refLags, interpolate each row.
muAnimal2 = muAnimal;

if isempty(muAnimal) || isempty(lags) || isempty(refLags)
    return
end

if numel(lags) == numel(refLags) && all(abs(lags(:) - refLags(:)) < 1e-12)
    return
end

nA = size(muAnimal,1);
Lr = numel(refLags);
muAnimal2 = nan(nA, Lr);

for i = 1:nA
    y = muAnimal(i,:);
    good = isfinite(y) & isfinite(lags(:).');
    if nnz(good) < 3
        continue
    end
    muAnimal2(i,:) = interp1(lags(good), y(good), refLags, 'linear', nan);
end
end

function names = stripNonDataNames(names)
if isempty(names), return; end
names = names(~startsWith(names,'_'));
names = names(~strcmpi(names,'meta'));
names = names(~strcmpi(names,'cfg'));
names = names(~strcmpi(names,'info'));
end

function C = getDistinguishableColorsFixed(n)
% Fixed numeric RGB values (high contrast), repeated if needed.
base = [ ...
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.9290 0.6940 0.1250
    0.4940 0.1840 0.5560
    0.4660 0.6740 0.1880
    0.3010 0.7450 0.9330
    0.6350 0.0780 0.1840
    0.0000 0.0000 0.0000
    0.5000 0.5000 0.5000
    0.7500 0.0000 0.7500
    0.0000 0.6500 0.6500
    0.6500 0.6500 0.0000
    ];
if n <= size(base,1)
    C = base(1:n,:);
else
    k = ceil(n/size(base,1));
    C = repmat(base, k, 1);
    C = C(1:n,:);
end
end