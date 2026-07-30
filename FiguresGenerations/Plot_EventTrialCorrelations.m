function Out = Plot_EventTrialCorrelations(whichCats, animalIDs, cfg, varargin)
% Plot_EventTrialCorrelations
% -------------------------------------------------------------------------
% Trial-by-trial scalar extraction (mean/AUC) in user-defined windows,
% then per-mouse correlation + line fit, then group t-test vs 0.
%
% Robust upgrades (outlier-resistant):
%   - Primary correlation: Spearman (default)
%   - Also computes Pearson (raw + winsorized)
%   - Optional winsorization (default 5-95%) before corr/fit
%   - Robust regression for slope/intercept (fitlm RobustOpts='on')
%
% Categories supported:
%   stim     : Contra + Auditory
%   whisk    : 2–5 s subgroup only
%   movement : 2.5–5 s subgroup only
%   optostim : All, Awake, NREM_nW, NREM_W (sleep results file)
%              + extra sleep-category comparison (Awake vs NREM_nW vs NREM_W)
%                paired t-tests w/ Bonferroni correction
%
% Signals used:
%   CBV_NE, CBV_ACh, GFP_NE, GFP_ACh, Pupil
% Optional derived signals (from cfg.combine):
%   CBV_Combined  = mean(CBV_NE, CBV_ACh) per trial (aligned by min trials)
%   GFP_Combined  = mean(GFP_NE, GFP_ACh) per trial (aligned by min trials)
%
% OUTPUT:
%   Out.(cat).(panel).(combo).perMouse(i) with:
%       .r (primary), .p (primary), .slope/.intercept (robust)
%       plus .pearson_raw/.pearson_win/.spearman_raw/.spearman_win
%   Out.(cat).(panel).(combo).stats.oneSample_r, oneSample_slope
%   Out.optostim.sleepCompare.(combo) with paired tests + bonf p-values
% -------------------------------------------------------------------------

%% -------------------- args --------------------
if nargin < 3 || isempty(cfg) || ~isstruct(cfg)
    error('Usage: Out = Plot_EventTrialCorrelations(whichCats, animalIDs, cfg, ...)');
end

p = inputParser;
addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));
addParameter(p,'rootFolder',pwd,@(s)ischar(s)||isstring(s));
addParameter(p,'Fs',30,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'t0',-15,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'t1',+15,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'verbose',false,@islogical);
parse(p,varargin{:});

saveFigs   = char(p.Results.saveFigs);
rootFolder = char(string(p.Results.rootFolder));
Fs         = double(p.Results.Fs);
t0_store   = double(p.Results.t0);
t1_store   = double(p.Results.t1); %#ok<NASGU>
verbose    = logical(p.Results.verbose);

animalIDs  = cellstr(string(animalIDs));
if ischar(whichCats) || isstring(whichCats)
    whichCats = {char(lower(string(whichCats)))};
else
    whichCats = cellstr(lower(string(whichCats)));
end

cfg = applyCfgDefaults(cfg);

mice = animalIDs(:).';
nM = numel(mice);
mouseColors = lines(max(nM,1));

Out = struct();
Out.meta.Fs = Fs;
Out.meta.t0_store = t0_store;
Out.meta.mice = mice;
Out.meta.cfg = cfg;

%% -------------------- loop categories --------------------
for c = 1:numel(whichCats)
    cat = lower(whichCats{c});

    [R, catInfo] = loadCategoryResults(cat, rootFolder);
    if isempty(fieldnames(R))
        warning('No results loaded for category "%s". Skipping.', cat);
        continue
    end

    eventPanels = getEventPanelsForCategory(cat, R, mice, cfg);

    if isempty(eventPanels)
        warning('No event panels found for category "%s". Skipping.', cat);
        continue
    end

    combos = buildCombos(cfg);

    for ep = 1:numel(eventPanels)
        panelName = char(string(eventPanels(ep).name));
        panelKey  = matlab.lang.makeValidName(panelName);

        for k = 1:numel(combos)
            combo = combos(k);
            comboKey = matlab.lang.makeValidName(combo.name);

            perMouse = repmat(initPerMouseStruct(), 0, 1);

            % ---------- per mouse ----------
            for iM = 1:nM
                id = mice{iM};
                if ~isfield(R,id), continue; end

                S = getSignalsForMousePanel(cat, R, id, eventPanels(ep));
                S = maybeBuildCombinedSignals(S, cfg);

                Xmat = []; Ymat = [];
                if isfield(S, combo.xSignal), Xmat = S.(combo.xSignal); end
                if isfield(S, combo.ySignal), Ymat = S.(combo.ySignal); end

                if isempty(Xmat) || isempty(Ymat)
                    if verbose
                        fprintf('[SKIP empty] %s | %s | %s : X=%s empty=%d, Y=%s empty=%d\n', ...
                            id, panelName, combo.name, combo.xSignal, isempty(Xmat), combo.ySignal, isempty(Ymat));
                    end
                    continue
                end

                xSpec = getMetricSpec(cfg, cat, panelName, combo.xSignal);
                ySpec = getMetricSpec(cfg, cat, panelName, combo.ySignal);

                x = extractTrialScalars(Xmat, Fs, t0_store, xSpec.win, xSpec.metric);
                y = extractTrialScalars(Ymat, Fs, t0_store, ySpec.win, ySpec.metric);
                
                % --- optional: build GFP scalars for trimming (same panel) ---
                gfpNE = []; gfpACh = [];
                if cfg.trimNegGFP
                    if isfield(S,'GFP_NE') && ~isempty(S.GFP_NE)
                        gSpec = getMetricSpec(cfg, cat, panelName, 'GFP_NE');
                        gfpNE = extractTrialScalars(S.GFP_NE, Fs, t0_store, gSpec.win, gSpec.metric);
                    end
                    if isfield(S,'GFP_ACh') && ~isempty(S.GFP_ACh)
                        gSpec = getMetricSpec(cfg, cat, panelName, 'GFP_ACh');
                        gfpACh = extractTrialScalars(S.GFP_ACh, Fs, t0_store, gSpec.win, gSpec.metric);
                    end
                end
                
                % --- align all vectors to common trial count ---
                lens = [numel(x), numel(y)];
                if ~isempty(gfpNE),  lens(end+1) = numel(gfpNE);  end
                if ~isempty(gfpACh), lens(end+1) = numel(gfpACh); end
                n = min(lens);
                
                x = x(1:n); y = y(1:n);
                if ~isempty(gfpNE),  gfpNE  = gfpNE(1:n);  end
                if ~isempty(gfpACh), gfpACh = gfpACh(1:n); end
                
                % --- build good mask ---
                good = isfinite(x) & isfinite(y);
                
                % also require GFP finite if present
                if ~isempty(gfpNE),  good = good & isfinite(gfpNE);  end
                if ~isempty(gfpACh), good = good & isfinite(gfpACh); end
                
                % --- drop negative GFP trials ---
                if cfg.trimNegGFP
                    thr = cfg.trimNegGFP_threshold;
                
                    negNE  = false(n,1);
                    negACh = false(n,1);
                    if ~isempty(gfpNE),  negNE  = (gfpNE  < thr); end
                    if ~isempty(gfpACh), negACh = (gfpACh < thr); end
                
                    switch lower(string(cfg.trimNegGFP_mode))
                        case "either"
                            badNeg = negNE | negACh;
                        case "both"
                            % only bad if BOTH exist and are negative; if one missing, don't trigger
                            badNeg = false(n,1);
                            if ~isempty(gfpNE) && ~isempty(gfpACh)
                                badNeg = negNE & negACh;
                            end
                        otherwise
                            error('cfg.trimNegGFP_mode must be "either" or "both".');
                    end
                
                    good = good & ~badNeg;
                end
                % --- optional verbose: report drops (only if any were dropped) ---
                if verbose
                    n0 = n;                 % total aligned trials
                    nGood = sum(good);
                    nDrop = n0 - nGood;
                
                    if nDrop > 0
                        pctDrop = 100 * nDrop / n0;
                
                        % count how many were negative-GFP specifically
                        nNegDrop = 0;
                        if cfg.trimNegGFP
                            thr = cfg.trimNegGFP_threshold;
                            negNE  = false(n,1);
                            negACh = false(n,1);
                
                            if ~isempty(gfpNE),  negNE  = (gfpNE  < thr); end
                            if ~isempty(gfpACh), negACh = (gfpACh < thr); end
                
                            switch lower(string(cfg.trimNegGFP_mode))
                                case "either"
                                    badNeg = negNE | negACh;
                                case "both"
                                    badNeg = false(n,1);
                                    if ~isempty(gfpNE) && ~isempty(gfpACh)
                                        badNeg = negNE & negACh;
                                    end
                            end
                
                            nNegDrop = sum(badNeg);
                        end
                
                        fprintf('[TRIM] %s | %s | %s : dropped %d/%d (%.1f%%)  | negGFP=%d\n', ...
                            id, panelName, combo.name, nDrop, n0, pctDrop, nNegDrop);
                    end
                end
                xg = x(good); yg = y(good);

                if numel(xg) < cfg.minTrialsForMouse
                    if verbose
                        fprintf('[SKIP few trials] %s | %s | %s : nGood=%d (min=%d)\n', ...
                            id, panelName, combo.name, numel(xg), cfg.minTrialsForMouse);
                    end
                    continue
                end

                % ---------- robust prep (winsorize optionally) ----------
                if cfg.stats.useWinsorize
                    [xw, yw] = winsorizePair(xg, yg, cfg.stats.winsorPrct);
                else
                    xw = xg; yw = yg;
                end

                % ---------- correlations (raw + winsor) ----------
                [pear_raw, ppr_raw] = corr(xg, yg, 'Type','Pearson',  'Rows','complete');
                [spear_raw, psr_raw]= corr(xg, yg, 'Type','Spearman', 'Rows','complete');

                [pear_win, ppr_win] = corr(xw, yw, 'Type','Pearson',  'Rows','complete');
                [spear_win, psr_win]= corr(xw, yw, 'Type','Spearman', 'Rows','complete');

                % ---------- choose primary correlation ----------
                % primary uses winsorized if enabled
                if cfg.stats.useWinsorize
                    xCorr = xw; yCorr = yw;
                    pear_use = pear_win; ppr_use = ppr_win;
                    spear_use= spear_win; psr_use = psr_win;
                else
                    xCorr = xg; yCorr = yg;
                    pear_use = pear_raw; ppr_use = ppr_raw;
                    spear_use= spear_raw; psr_use = psr_raw;
                end

                switch lower(string(cfg.stats.primaryCorr))
                    case "spearman"
                        rVal = spear_use; pVal = psr_use;
                        corrLabel = "Spearman";
                    case "pearson"
                        rVal = pear_use;  pVal = ppr_use;
                        corrLabel = "Pearson";
                    otherwise
                        error('cfg.stats.primaryCorr must be "spearman" or "pearson".');
                end

                % ---------- fit line (robust regression by default) ----------
                if cfg.stats.useRobustFit
                    mdl = fitlm(xCorr, yCorr, 'linear', 'RobustOpts','on');
                    intercept = mdl.Coefficients.Estimate(1);
                    slope     = mdl.Coefficients.Estimate(2);
                else
                    P = polyfit(xCorr, yCorr, 1);
                    slope = P(1); intercept = P(2);
                end

                pm = initPerMouseStruct();
                pm.animalID  = id;
                pm.mouseIdx  = iM;
                pm.x         = xCorr(:);     % what was used for corr/fit/plots
                pm.y         = yCorr(:);
                pm.nTrials   = numel(xCorr);

                % primary
                pm.r         = rVal;
                pm.p         = pVal;
                pm.corrType  = char(corrLabel);
                pm.usedWinsor= cfg.stats.useWinsorize;
                pm.winsorPrct= cfg.stats.winsorPrct;

                % extras
                pm.pearson_raw   = pear_raw;
                pm.pearson_win   = pear_win;
                pm.spearman_raw  = spear_raw;
                pm.spearman_win  = spear_win;

                pm.slope     = slope;
                pm.intercept = intercept;

                perMouse(end+1,1) = pm; %#ok<AGROW>
            end

            if isempty(perMouse), continue; end

            % ---------- group stats ----------
            rAll     = [perMouse.r].';
            slopeAll = [perMouse.slope].';

            stats = struct();
            stats.oneSample_r     = oneSampleTTestVs0(rAll);
            stats.oneSample_slope = oneSampleTTestVs0(slopeAll);
            stats.primaryCorr     = cfg.stats.primaryCorr;
            stats.useWinsorize    = cfg.stats.useWinsorize;
            stats.winsorPrct      = cfg.stats.winsorPrct;
            stats.useRobustFit    = cfg.stats.useRobustFit;

            if ~isfield(Out, cat), Out.(cat) = struct(); end
            if ~isfield(Out.(cat), panelKey), Out.(cat).(panelKey) = struct(); end
            Out.(cat).(panelKey).(comboKey).combo    = combo;
            Out.(cat).(panelKey).(comboKey).catInfo  = catInfo;
            Out.(cat).(panelKey).(comboKey).perMouse = perMouse;
            Out.(cat).(panelKey).(comboKey).stats    = stats;

            % ---------- figure ----------
            figName = sprintf('%s_%s_%s', upper(cat), panelName, combo.name);
            f = makeComboFigure(figName, cat, panelName, combo, perMouse, rAll, stats, mouseColors);
            maybeSaveFigure(f, saveFigs, rootFolder, figName);
        end
    end

    if strcmpi(cat,'optostim')
        try
            Out = makeOptoSleepComparison(Out, cfg, rootFolder, saveFigs, mouseColors);
        catch ME
            warning('Optostim sleep comparison failed: %s', ME.message);
        end
    end
end

end

%% ===================== defaults =====================
function cfg = applyCfgDefaults(cfg)
if ~isfield(cfg,'combine'), cfg.combine = struct(); end
if ~isfield(cfg.combine,'useCombinedCBV'), cfg.combine.useCombinedCBV = false; end
if ~isfield(cfg.combine,'useCombinedGFP'), cfg.combine.useCombinedGFP = false; end

if ~isfield(cfg,'minTrialsForMouse'), cfg.minTrialsForMouse = 5; end

if ~isfield(cfg,'defaults'), cfg.defaults = struct(); end
if ~isfield(cfg.defaults,'win'), cfg.defaults.win = [0 5]; end
if ~isfield(cfg.defaults,'metric'), cfg.defaults.metric = "mean"; end

if ~isfield(cfg,'metrics'), cfg.metrics = struct(); end

% ---- robust stats defaults ----
if ~isfield(cfg,'stats'), cfg.stats = struct(); end
if ~isfield(cfg.stats,'primaryCorr'), cfg.stats.primaryCorr = "spearman"; end % "spearman" | "pearson"
if ~isfield(cfg.stats,'useRobustFit'), cfg.stats.useRobustFit = true; end
if ~isfield(cfg.stats,'useWinsorize'), cfg.stats.useWinsorize = true; end
if ~isfield(cfg.stats,'winsorPrct'),   cfg.stats.winsorPrct = 5; end % 5 => 5th-95th

% ---- stim panel selection ----
if ~isfield(cfg,'stim'), cfg.stim = struct(); end
% If empty -> keep all stim panels; otherwise e.g. {'Contra'} or {'Ipsi','Contra'}
if ~isfield(cfg.stim,'onlyPanels'), cfg.stim.onlyPanels = {}; end

% ---- trim negative GFP trials ----
if ~isfield(cfg,'trimNegGFP'), cfg.trimNegGFP = true; end
if ~isfield(cfg,'trimNegGFP_threshold'), cfg.trimNegGFP_threshold = 0; end
% Mode: "either" => drop if GFP_NE OR GFP_ACh is negative; "both" => drop only if both negative
if ~isfield(cfg,'trimNegGFP_mode'), cfg.trimNegGFP_mode = "either"; end

end

function spec = getMetricSpec(cfg, cat, panelName, signalName)
spec = struct('win', cfg.defaults.win, 'metric', string(cfg.defaults.metric));

catKey   = matlab.lang.makeValidName(lower(string(cat)));
panelKey = matlab.lang.makeValidName(string(panelName));
sigKey   = matlab.lang.makeValidName(string(signalName));

if isfield(cfg.metrics, catKey)
    M = cfg.metrics.(catKey);

    if isfield(M, panelKey) && isfield(M.(panelKey), sigKey)
        node = M.(panelKey).(sigKey);
        if isfield(node,'win'),    spec.win = node.win; end
        if isfield(node,'metric'), spec.metric = string(node.metric); end
        return
    end

    if isfield(M, sigKey)
        node = M.(sigKey);
        if isfield(node,'win'),    spec.win = node.win; end
        if isfield(node,'metric'), spec.metric = string(node.metric); end
        return
    end
end
end

%% ===================== winsor =====================
function [xw, yw] = winsorizePair(x, y, prc)
x = x(:); y = y(:);
if isempty(x) || isempty(y) || numel(x) ~= numel(y)
    xw = x; yw = y; return
end
prc = double(prc);
prc = max(0, min(49.9, prc)); % keep sane
lo = prc; hi = 100-prc;

loX = prctile(x, lo); hiX = prctile(x, hi);
loY = prctile(y, lo); hiY = prctile(y, hi);

xw = min(max(x, loX), hiX);
yw = min(max(y, loY), hiY);
end

%% ===================== load category =====================
function [R, catInfo] = loadCategoryResults(cat, rootFolder)
R = struct();
catInfo = struct('cat',cat,'file','','var','');

cat = lower(string(cat));
switch cat
    case "stim"
        catInfo.file = fullfile(rootFolder,'Stim_results_sleep.mat');
        catInfo.var  = 'Stim_results';
    case "whisk"
        catInfo.file = fullfile(rootFolder,'Whisk_results_sleep.mat');
        catInfo.var  = 'Whisk_results';
    case "movement"
        catInfo.file = fullfile(rootFolder,'Movement_results_sleep.mat');
        catInfo.var  = 'Movement_results';
    case "optostim"
        catInfo.file = fullfile(rootFolder,'OptoStim_results_sleep.mat');
        catInfo.var  = 'OptoStim_results';
    otherwise
        warning('Unknown category "%s".', cat);
        return
end

if ~exist(catInfo.file,'file')
    warning('Missing results file: %s', catInfo.file);
    return
end

S = load(catInfo.file);
if isfield(S, catInfo.var)
    R = S.(catInfo.var);
else
    fns = fieldnames(S);
    for i = 1:numel(fns)
        if isstruct(S.(fns{i}))
            R = S.(fns{i});
            break
        end
    end
end
if ~isstruct(R), R = struct(); end
end

function eventPanels = getEventPanelsForCategory(cat, R, mice, cfg)
eventPanels = struct('name',{},'type',{},'subgroup',{},'stimMode',{},'sleepCat',{});
cat = lower(string(cat));

switch cat
    case "stim"
        eventPanels(end+1) = struct('name',"Ipsi",'type',"stim",'subgroup',"",'stimMode',"Ipsi",'sleepCat',"");
        eventPanels(end+1) = struct('name',"Contra",'type',"stim",'subgroup',"",'stimMode',"Contra",'sleepCat',"");
        eventPanels(end+1) = struct('name',"Auditory",'type',"stim",'subgroup',"",'stimMode',"Auditory",'sleepCat',"");
                % Optional: only keep selected stim panels
        if nargin >= 4 && isfield(cfg,'stim') && isfield(cfg.stim,'onlyPanels') && ~isempty(cfg.stim.onlyPanels)
            keep = cellstr(string(cfg.stim.onlyPanels));
            keep = unique(keep,'stable');
            names = string({eventPanels.name});
            tf = ismember(lower(names), lower(string(keep)));
            eventPanels = eventPanels(tf);
        end

    case "whisk"
        sg = findBestSubgroup(listSubgroupsPresent(R,mice), ...
            ["2_to_5","2to5","2_5"], ["0p5_to_2","5_to_Inf"]);
        if sg == "", return; end
        eventPanels(end+1) = struct('name',"Whisk_2to5",'type',"whisk",'subgroup',string(sg),'stimMode',"",'sleepCat',"");

    case "movement"
        sg = findBestSubgroup(listSubgroupsPresent(R,mice), ...
            ["2p5_to_5","2.5_to_5","2p5","2_5"], ["5_to_10","10_to_Inf"]);
        if sg == "", return; end
        eventPanels(end+1) = struct('name',"Move_2p5to5",'type',"movement",'subgroup',string(sg),'stimMode',"",'sleepCat',"");

    case "optostim"
        eventPanels(end+1) = struct('name',"All",'type',"optostim",'subgroup',"",'stimMode',"",'sleepCat',"All");
        eventPanels(end+1) = struct('name',"Awake",'type',"optostim",'subgroup',"",'stimMode',"",'sleepCat',"Awake");
        eventPanels(end+1) = struct('name',"NREM_nW",'type',"optostim",'subgroup',"",'stimMode',"",'sleepCat',"NREM_nW");
        eventPanels(end+1) = struct('name',"NREM_W",'type',"optostim",'subgroup',"",'stimMode',"",'sleepCat',"NREM_W");
end
end

%% ===================== combos =====================
function combos = buildCombos(cfg)
combos = struct('name',{},'xSignal',{},'ySignal',{});

combos(end+1) = mkCombo("CBV_NE_vs_GFP_NE",     "CBV_NE",  "GFP_NE");
combos(end+1) = mkCombo("CBV_ACh_vs_GFP_ACh",   "CBV_ACh", "GFP_ACh");

combos(end+1) = mkCombo("Pupil_vs_CBV_NE",      "Pupil",   "CBV_NE");
combos(end+1) = mkCombo("Pupil_vs_CBV_ACh",     "Pupil",   "CBV_ACh");
combos(end+1) = mkCombo("Pupil_vs_GFP_NE",      "Pupil",   "GFP_NE");
combos(end+1) = mkCombo("Pupil_vs_GFP_ACh",     "Pupil",   "GFP_ACh");

if isfield(cfg,'combine') && isfield(cfg.combine,'useCombinedCBV') && cfg.combine.useCombinedCBV
    combos(end+1) = mkCombo("CBV_Combined_vs_GFP_NE",  "CBV_Combined","GFP_NE");
    combos(end+1) = mkCombo("CBV_Combined_vs_GFP_ACh", "CBV_Combined","GFP_ACh");
    combos(end+1) = mkCombo("Pupil_vs_CBV_Combined",   "Pupil","CBV_Combined");
end

if isfield(cfg,'combine') && isfield(cfg.combine,'useCombinedGFP') && cfg.combine.useCombinedGFP
    combos(end+1) = mkCombo("Pupil_vs_GFP_Combined",   "Pupil","GFP_Combined");
end

if isfield(cfg,'combine') && isfield(cfg.combine,'useCombinedCBV') && cfg.combine.useCombinedCBV && ...
   isfield(cfg.combine,'useCombinedGFP') && cfg.combine.useCombinedGFP
    combos(end+1) = mkCombo("CBV_Combined_vs_GFP_Combined", "CBV_Combined","GFP_Combined");
end
end

function combo = mkCombo(name, xSignal, ySignal)
combo = struct();
combo.name    = char(string(name));
combo.xSignal = char(string(xSignal));
combo.ySignal = char(string(ySignal));
end

function S = maybeBuildCombinedSignals(S, cfg)
if cfg.combine.useCombinedCBV
    if isfield(S,'CBV_NE') && isfield(S,'CBV_ACh') && ~isempty(S.CBV_NE) && ~isempty(S.CBV_ACh)
        n = min(size(S.CBV_NE,1), size(S.CBV_ACh,1));
        A = S.CBV_NE(1:n,:); B = S.CBV_ACh(1:n,:);
        S.CBV_Combined = mean(cat(3,A,B),3,'omitnan');
    end
end
if cfg.combine.useCombinedGFP
    if isfield(S,'GFP_NE') && isfield(S,'GFP_ACh') && ~isempty(S.GFP_NE) && ~isempty(S.GFP_ACh)
        n = min(size(S.GFP_NE,1), size(S.GFP_ACh,1));
        A = S.GFP_NE(1:n,:); B = S.GFP_ACh(1:n,:);
        S.GFP_Combined = mean(cat(3,A,B),3,'omitnan');
    end
end
end

%% ===================== per-mouse signal extraction =====================
function S = getSignalsForMousePanel(cat, R, id, panel)
S = struct('CBV_NE',[],'CBV_ACh',[],'GFP_NE',[],'GFP_ACh',[],'Pupil',[], ...
           'CBV_Combined',[],'GFP_Combined',[]);

cat = lower(string(cat));
switch cat
    case "stim"
        if ~isfield(R,id), return; end
        if strcmpi(panel.stimMode,"Contra")
            [cbvA, cbvN, gfpN, gfpA, pup] = collectStimMouseContra(R.(id));
        elseif strcmpi(panel.stimMode,"Ipsi")
            [cbvA, cbvN, gfpN, gfpA, pup] = collectStimMouseIpsi(R.(id));
        else % Auditory
            [cbvA, cbvN, gfpN, gfpA, pup] = collectMouseFromLeaf(R.(id), "AudSol", "All");
        end
        S.CBV_ACh = cbvA; S.CBV_NE = cbvN; S.GFP_NE = gfpN; S.GFP_ACh = gfpA; S.Pupil = pup;

    case {"whisk","movement"}
        if ~isfield(R,id), return; end
        sg = char(panel.subgroup);
        if ~isfield(R.(id), sg), return; end
        [cbvA, cbvN, gfpN, gfpA, pup] = pullLeaf(R.(id).(sg));
        S.CBV_ACh = cbvA; S.CBV_NE = cbvN; S.GFP_NE = gfpN; S.GFP_ACh = gfpA; S.Pupil = pup;

    case "optostim"
        if ~isfield(R,id), return; end
        catName = char(panel.sleepCat);
        if ~isfield(R.(id), catName), return; end
        [cbvA, cbvN, gfpN, gfpA, pup] = pullLeaf(R.(id).(catName));
        S.CBV_ACh = cbvA; S.CBV_NE = cbvN; S.GFP_NE = gfpN; S.GFP_ACh = gfpA; S.Pupil = pup;
end
end

function [cbvA, cbvN, gfpN, gfpA, pup] = collectStimMouseContra(Rmouse)
cbvA=[]; cbvN=[]; gfpN=[]; gfpA=[]; pup=[];

% NOTE: this is your original logic: ACh from RPadSol, NE from LPadSol
if isfield(Rmouse,'RPadSol')
    [cbvA_side, ~, ~, gfpA_side, pup_side] = collectMouseFromLeaf(Rmouse, "RPadSol", "All");
    cbvA = cbvA_side; gfpA = gfpA_side; pup = pup_side;
end
if isfield(Rmouse,'LPadSol')
    [~, cbvN_side, gfpN_side, ~, pup_side] = collectMouseFromLeaf(Rmouse, "LPadSol", "All");
    cbvN = cbvN_side; gfpN = gfpN_side;
    if isempty(pup), pup = pup_side; end
end
end

function [cbvA, cbvN, gfpN, gfpA, pup] = collectStimMouseIpsi(Rmouse)
cbvA=[]; cbvN=[]; gfpN=[]; gfpA=[]; pup=[];

% IPSI: ACh from LPadSol, NE from RPadSol  (matches your old plotting convention)
if isfield(Rmouse,'LPadSol')
    [cbvA_side, ~, ~, gfpA_side, pup_side] = collectMouseFromLeaf(Rmouse, "LPadSol", "All");
    cbvA = cbvA_side; gfpA = gfpA_side; pup = pup_side;
end
if isfield(Rmouse,'RPadSol')
    [~, cbvN_side, gfpN_side, ~, pup_side] = collectMouseFromLeaf(Rmouse, "RPadSol", "All");
    cbvN = cbvN_side; gfpN = gfpN_side;
    if isempty(pup), pup = pup_side; end
end
end

function [cbvA, cbvN, gfpN, gfpA, pup] = collectMouseFromLeaf(Rmouse, leafName, catName)
cbvA=[]; cbvN=[]; gfpN=[]; gfpA=[]; pup=[];
if ~isfield(Rmouse, leafName), return; end
leaf = Rmouse.(leafName);
if isstruct(leaf) && isfield(leaf, catName) && isstruct(leaf.(catName))
    leaf = leaf.(catName);
end
[cbvA, cbvN, gfpN, gfpA, pup] = pullLeaf(leaf);
end

function [cbvA, cbvN, gfpN, gfpA, pup] = pullLeaf(SS)
cbvA = getMatrixAnyCBV(SS,'P_ACh');
cbvN = getMatrixAnyCBV(SS,'P_NE');
gfpN = getMatrixAnyGFP(SS,'P_NE');
gfpA = getMatrixAnyGFP(SS,'P_ACh');
pup  = getMatrixAnyPupil(SS);
end

%% ===================== scalar extraction =====================
function v = extractTrialScalars(M, Fs, t0_store, winSec, metric)
v = [];
if isempty(M), return; end
if numel(winSec) ~= 2, error('Window must be [t0 t1].'); end
tStart = winSec(1); tEnd = winSec(2);
if tEnd <= tStart, error('Window end must be > start.'); end

N = size(M,2);
t = t0_store + (0:(N-1))/Fs;

tStart = max(tStart, t(1));
tEnd   = min(tEnd,   t(end));

idx = find(t >= tStart & t <= tEnd);
if isempty(idx)
    v = nan(size(M,1),1);
    return
end
Xw = M(:,idx);

metric = lower(string(metric));
switch metric
    case "mean"
        v = mean(Xw,2,'omitnan');
    case "auc"
        v = trapz(t(idx), Xw, 2);
    otherwise
        error('Unknown metric "%s".', metric);
end
end

%% ===================== stats =====================
function S = oneSampleTTestVs0(x)
x = x(:);
x = x(isfinite(x));
S = struct('n',numel(x),'mean',mean(x,'omitnan'),'sem',nan,'tstat',nan,'df',nan,'p',nan);
if numel(x) < 2, return; end
S.sem = std(x,0,1)/sqrt(numel(x));
[~,p,~,st] = ttest(x,0);
S.p = p; S.tstat = st.tstat; S.df = st.df;
end

function p_adj = bonferroniAdjust(p_raw)
p_raw = p_raw(:);
p_adj = min(1, p_raw*numel(p_raw));
end

%% ===================== figures =====================
function f = makeComboFigure(figTitle, cat, panelName, combo, perMouse, rAll, stats, mouseColors)
f = figure('Color','w','Position',[100 100 1100 900]);
tlo = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');

sgtitle(tlo, sprintf('%s | %s | %s | %s%s | robustFit=%d', ...
    upper(string(cat)), string(panelName), string(combo.name), ...
    upper(string(stats.primaryCorr)), ...
    ternary(stats.useWinsorize, sprintf(' winsor(%g-%g)', stats.winsorPrct, 100-stats.winsorPrct), ''), ...
    stats.useRobustFit), 'Interpreter','none');

% (1) scatter
ax1 = nexttile(tlo,1); hold(ax1,'on'); box(ax1,'off'); axis(ax1,'square');
title(ax1,'Trial points (colored by mouse)','Interpreter','none');
for i = 1:numel(perMouse)
    c = mouseColors(perMouse(i).mouseIdx,:);
    scatter(ax1, perMouse(i).x, perMouse(i).y, 18, 'filled', ...
        'MarkerFaceColor', c, 'MarkerFaceAlpha',0.6, 'MarkerEdgeColor','none');
end
xlabel(ax1, combo.xSignal,'Interpreter','none');
ylabel(ax1, combo.ySignal,'Interpreter','none');

% (2) fitted lines
ax2 = nexttile(tlo,2); hold(ax2,'on'); box(ax2,'off'); axis(ax2,'square');
title(ax2,'Fitted line per mouse (robust)','Interpreter','none');
allx = vertcat(perMouse.x);
xMin = min(allx); xMax = max(allx);
if ~isfinite(xMin) || ~isfinite(xMax) || xMax<=xMin, xMin=0; xMax=1; end
xLine = linspace(xMin,xMax,50);

hL = gobjects(0);
labs = {};
for i = 1:numel(perMouse)
    c = mouseColors(perMouse(i).mouseIdx,:);
    yLine = perMouse(i).slope*xLine + perMouse(i).intercept;
    hL(i) = plot(ax2, xLine, yLine, '-', 'LineWidth',2, 'Color', c, ...
        'DisplayName', perMouse(i).animalID);
    labs{i} = perMouse(i).animalID; %#ok<AGROW>
end
if ~isempty(hL)
    L = legend(ax2, hL, labs, 'Location','best');
    set(L,'Box','off');
end
xlabel(ax2, combo.xSignal,'Interpreter','none');
ylabel(ax2, combo.ySignal,'Interpreter','none');

% (3) distribution of r (NO boxplot in tiledlayout -> avoids warning)
ax3 = nexttile(tlo,3); hold(ax3,'on'); box(ax3,'off'); axis(ax3,'square');
title(ax3, sprintf('Per-mouse r (n=%d)', numel(rAll)), 'Interpreter','none');
yline(ax3, 0, '--', 'LineWidth',1);

% Use boxchart if available; otherwise simple median+IQR visualization
try
    boxchart(ax3, ones(size(rAll)), rAll);
    ax3.XTick = 1; ax3.XTickLabel = {'r'};
catch
    % fallback: manual summary (median + IQR + points)
    med = median(rAll,'omitnan');
    q1 = prctile(rAll,25);
    q3 = prctile(rAll,75);
    plot(ax3, [0.9 1.1], [med med], 'k-', 'LineWidth',2);
    plot(ax3, [1 1], [q1 q3], 'k-', 'LineWidth',2);
    ax3.XLim = [0.5 1.5];
    ax3.XTick = 1; ax3.XTickLabel = {'r'};
end
xj = 1 + 0.06*(rand(size(rAll))-0.5);
scatter(ax3, xj, rAll, 30, 'filled', 'MarkerFaceAlpha',0.85, 'MarkerEdgeColor','none');

% (4) bar mean±SEM with p vs 0
ax4 = nexttile(tlo,4); hold(ax4,'on'); box(ax4,'off'); axis(ax4,'square');
title(ax4, sprintf('r vs 0: p=%.3g (t=%.2f, df=%d)', stats.oneSample_r.p, stats.oneSample_r.tstat, stats.oneSample_r.df), ...
    'Interpreter','none');
mu = stats.oneSample_r.mean;
se = stats.oneSample_r.sem;
bar(ax4, 1, mu);
errorbar(ax4, 1, mu, se, 'k.', 'LineWidth',1.5);
yline(ax4, 0, '--', 'LineWidth',1);
xlim(ax4,[0.5 1.5]);
set(ax4,'XTick',1,'XTickLabel',{'r'});
ylabel(ax4,'Mean r ± SEM');
end

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end

function maybeSaveFigure(f, saveFigs, rootFolder, baseName)
if ~strcmpi(saveFigs,'y'), return; end
outDir = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
if ~exist(outDir,'dir'), mkdir(outDir); end
base = matlab.lang.makeValidName(baseName);

savefig(f, fullfile(outDir, [base '.fig']));
set(f,'Renderer','opengl');   print(f, fullfile(outDir,[base '.png']), '-dpng','-r300');
set(f,'Renderer','painters'); print(f, fullfile(outDir,[base '.pdf']), '-dpdf','-bestfit');
close(f);
end

%% ===================== optostim sleep comparison =====================
function Out = makeOptoSleepComparison(Out, cfg, rootFolder, saveFigs, mouseColors)
if ~isfield(Out,'optostim'), return; end %#ok<NASGU>

opt = Out.optostim;
cats = {'Awake','NREM_nW','NREM_W'};
panelKeys = cellfun(@matlab.lang.makeValidName, cats, 'UniformOutput', false);

refPanel = matlab.lang.makeValidName('All');
if ~isfield(opt, refPanel)
    fns = fieldnames(opt);
    if isempty(fns), return; end
    refPanel = fns{1};
end
comboKeys = fieldnames(opt.(refPanel));
if isempty(comboKeys), return; end

if ~isfield(Out.optostim,'sleepCompare')
    Out.optostim.sleepCompare = struct();
end

for k = 1:numel(comboKeys)
    ck = comboKeys{k};

    [commonIDs, rMat] = collectRBySleepCats(opt, panelKeys, ck);
    if isempty(commonIDs) || size(rMat,1) < 2, continue; end

    p_raw = nan(3,1);
    p_raw(1) = pairedT(rMat(:,1), rMat(:,2)); % Awake vs NREM_nW
    p_raw(2) = pairedT(rMat(:,1), rMat(:,3)); % Awake vs NREM_W
    p_raw(3) = pairedT(rMat(:,2), rMat(:,3)); % NREM_nW vs NREM_W
    p_bonf = bonferroniAdjust(p_raw);

    stats = struct('commonIDs',{commonIDs}, 'p_raw',p_raw, 'p_bonf',p_bonf);
    Out.optostim.sleepCompare.(ck).rMat = rMat;
    Out.optostim.sleepCompare.(ck).stats = stats;

    % figure (avoid boxplot warnings: use boxchart)
    figName = sprintf('OPTOSTIM_SleepCompare_%s', ck);
    f = figure('Color','w','Position',[100 100 900 650]);
    ax = axes(f); hold(ax,'on'); box(ax,'off'); axis(ax,'square');

    yline(ax,0,'--','LineWidth',1);

    % boxchart per category
    try
        for j = 1:3
            boxchart(ax, j*ones(size(rMat,1),1), rMat(:,j));
        end
        ax.XTick = 1:3;
        ax.XTickLabel = cats;
        ax.XLim = [0.5 3.5];
    catch
        % fallback: jitter scatter only
        for j = 1:3
            xj = j + 0.06*(rand(size(rMat,1),1)-0.5);
            scatter(ax, xj, rMat(:,j), 30, 'filled', 'MarkerFaceAlpha',0.75, 'MarkerEdgeColor','none');
        end
        ax.XTick = 1:3;
        ax.XTickLabel = cats;
        ax.XLim = [0.5 3.5];
    end

    title(ax, sprintf('%s | Bonf p: A~nW=%.3g, A~W=%.3g, nW~W=%.3g', ck, p_bonf(1), p_bonf(2), p_bonf(3)), 'Interpreter','none');
    ylabel(ax, sprintf('%s r', upper(string(cfg.stats.primaryCorr))));

    % connect each mouse across categories
    for i = 1:numel(commonIDs)
        ccol = [0.2 0.2 0.2];
        idx = find(strcmp(Out.meta.mice, commonIDs{i}), 1);
        if ~isempty(idx), ccol = mouseColors(idx,:); end
        plot(ax, 1:3, rMat(i,:), '-', 'Color', ccol, 'LineWidth',1.5);
        scatter(ax, 1:3, rMat(i,:), 35, 'filled', 'MarkerFaceColor', ccol, ...
            'MarkerFaceAlpha',0.85, 'MarkerEdgeColor','none');
    end

    maybeSaveFigure(f, saveFigs, rootFolder, figName);
end
end

function p = pairedT(x,y)
x=x(:); y=y(:);
good = isfinite(x)&isfinite(y);
x=x(good); y=y(good);
if numel(x)<2, p=nan; return; end
[~,p] = ttest(x,y);
end

function [commonIDs, rMat] = collectRBySleepCats(optStruct, panelKeys, comboKey)
idsPer = cell(1,3);
rPer   = cell(1,3);
for j = 1:3
    pk = panelKeys{j};
    if ~isfield(optStruct, pk) || ~isfield(optStruct.(pk), comboKey)
        idsPer{j} = {};
        rPer{j} = [];
        continue
    end
    perMouse = optStruct.(pk).(comboKey).perMouse;
    idsPer{j} = {perMouse.animalID};
    rPer{j} = [perMouse.r].';
end

commonIDs = idsPer{1};
for j = 2:3
    commonIDs = intersect(commonIDs, idsPer{j}, 'stable');
end
if isempty(commonIDs), rMat=[]; return; end

rMat = nan(numel(commonIDs),3);
for i = 1:numel(commonIDs)
    id = commonIDs{i};
    for j = 1:3
        idx = find(strcmp(idsPer{j}, id), 1);
        if ~isempty(idx), rMat(i,j) = rPer{j}(idx); end
    end
end
end

%% ===================== leaf getters =====================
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

function sg = findBestSubgroup(subgroups, includeHints, excludeHints)
sg = "";
if isempty(subgroups), return; end
names = lower(string(subgroups));
score = zeros(size(names));
for i = 1:numel(names)
    nm = names(i);
    for h = includeHints
        if contains(nm, lower(h)), score(i) = score(i) + 2; end
    end
    for h = excludeHints
        if contains(nm, lower(h)), score(i) = score(i) - 2; end
    end
end
[best, idx] = max(score);
if best <= 0
    sg = string(subgroups{1});
else
    sg = string(subgroups{idx});
end
end

function M = getMatrixAnyCBV(S, hemiTag)
M = [];
M = tryLeaves( getfield_safe(S, {'CBV', hemiTag}) ); if ~isempty(M), return; end
flatName = ['CBV_' hemiTag];
if isfield(S, flatName), M = tryLeaves(S.(flatName)); if ~isempty(M), return; end, end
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
if isfield(S, flatName), M = tryLeaves(S.(flatName)); if ~isempty(M), return; end, end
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
if isfield(S,'Pupil_zDiameter'), M = tryLeaves(S.Pupil_zDiameter); if ~isempty(M), return; end, end
if isfield(S,'Pupil_Diameter'),  M = tryLeaves(S.Pupil_Diameter);  if ~isempty(M), return; end, end
fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if ~isstruct(val), continue; end
    M = tryLeaves(getfield_safe(val, {'Pupil','zDiameter'})); if ~isempty(M), return; end
    M = tryLeaves(getfield_safe(val, {'Pupil','Diameter'}));  if ~isempty(M), return; end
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

function Xev = orientEventsBySamples(X)
[s1,s2] = size(X);
isSample1 = abs(s1 - 900) <= 6 || abs(s1 - 901) <= 6 || abs(s1 - 899) <= 6;
isSample2 = abs(s2 - 900) <= 6 || abs(s2 - 901) <= 6 || abs(s2 - 899) <= 6;
if isSample1 && ~isSample2
    Xev = X.';
elseif ~isSample1 && isSample2
    Xev = X;
else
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

%% ===================== small struct =====================
function pm = initPerMouseStruct()
pm = struct('animalID','', 'mouseIdx',nan, 'x',[], 'y',[], 'nTrials',0, ...
            'r',nan, 'p',nan, 'corrType','', 'usedWinsor',false,'winsorPrct',nan, ...
            'pearson_raw',nan,'pearson_win',nan,'spearman_raw',nan,'spearman_win',nan, ...
            'slope',nan, 'intercept',nan);
end