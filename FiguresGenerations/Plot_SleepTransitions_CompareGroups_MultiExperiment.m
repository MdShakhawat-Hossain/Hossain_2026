function Plot_SleepTransitions_CompareGroups_MultiExperiment(experiments, varargin)
% Plot_SleepTransitions_CompareGroups
% Compare sleep-transition responses between experiment groups using:
%   - NE-CBV (NECBVRaw) on yyaxis LEFT (dark red axis color)
%   - NE-GFP (NEGFPRaw) on yyaxis RIGHT (dark green axis color)
%
% Sleep bar logic is EXACTLY copied from Fig4_FP_Transition_GRABNE_consolidated_CI:
%   * Zero-aligned symmetric limits per axis from mean±CI
%   * Headroom added only on TOP
%   * Sleep bar drawn on LEFT axis at top using those limits
%
% Loads each group's AnalysisResults.mat from: ROOT/<experiment>/AnalysisResults.mat
% Transitions: AWAKEtoNREM, NREMtoAWAKE, NREMtoREM, REMtoAWAKE

if nargin < 1
    error('Usage: Plot_SleepTransitions_CompareGroups({''Group1'',''Group2'' ...}, ...)');
end

p = inputParser;
addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));
parse(p,varargin{:});
saveFigs = char(p.Results.saveFigs);

rootFolder  = pwd;
experiments = cellstr(string(experiments));

% --------------------- Tunables (match your reference) ---------------------
HEADROOM = 0.05;   % extra space for the state bar (computed on CBV axis)

% --------------------- Distinct color palettes -----------------------------
axisColorLeft  = [0.40 0.00 0.00];   % tick/label color (CBV axis)
axisColorRight = [0.00 0.40 0.00];   % tick/label color (GFP axis)

Nexp = max(1, numel(experiments));
cbvCols = cbvDistinct(Nexp);                                   % distinct reds
neCols  = familyPalette(0.33, Nexp, [0.60 1.00], [0.55 0.98], 0.22);  % distinct greens

% Sleep-state colors
stateColors.AWAKE = [0 0 0];
stateColors.NREM  = [0.3216 0.7373 0.9216];
stateColors.REM   = [0.9176 0.1412 0.1529];

transitionOrder = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
transitionTitles = {'Awake \rightarrow NREM','NREM \rightarrow Awake','NREM \rightarrow REM','REM \rightarrow Awake'};
transitionStatePairs = { {'AWAKE','NREM'}; {'NREM','AWAKE'}; {'NREM','REM'}; {'REM','AWAKE'} };

% Time base: 60 s @ 30 Hz
Fs = 30; winSec = 60;
T = (1/Fs:1/Fs:winSec) - winSec/2; % -30..+30 s
Tmax = max(abs(T(:)));

% ===== Load per experiment and collect trials per transition =====
E = cell(numel(experiments),1);
for e = 1:numel(experiments)
    expDir = fullfile(rootFolder, experiments{e});
    matPath = fullfile(expDir, 'AnalysisResults.mat');
    if ~exist(matPath,'file'), error('Missing %s', matPath); end
    S = load(matPath);
    if isfield(S,'AnalysisResults')
        AR = S.AnalysisResults;
    else
        fns = fieldnames(S); got = false; AR = struct();
        for k = 1:numel(fns)
            if isstruct(S.(fns{k})), AR = S.(fns{k}); got = true; break, end
        end
        if ~got, error('No struct named AnalysisResults (or equivalent) in %s', matPath); end
    end

    D = struct();
    for t = 1:numel(transitionOrder)
        tr = transitionOrder{t};
        D.(tr).NECBV_trials = [];
        D.(tr).NEGFP_trials = [];
        D.(tr).MouseIDs_CBV = string([]);
        D.(tr).MouseIDs_NE  = string([]);
    end

    animals = fieldnames(AR);
    for a = 1:numel(animals)
        id = animals{a};
        if ~isfield(AR.(id),'Transitions'), continue; end
        TRS = AR.(id).Transitions;
        for t = 1:numel(transitionOrder)
            tr = transitionOrder{t};
            if ~isfield(TRS,tr), continue; end
            TT = TRS.(tr);

            cbvNE = getIfField(TT, 'NECBVRaw');
            neRaw = getIfField(TT, 'NEGFPRaw');

            if ~isempty(cbvNE) && size(cbvNE,2) ~= numel(T), cbvNE = []; end
            if ~isempty(neRaw) &&  size(neRaw,2) ~= numel(T), neRaw = []; end

            if ~isempty(cbvNE)
                D.(tr).NECBV_trials = [D.(tr).NECBV_trials; cbvNE]; %#ok<AGROW>
                D.(tr).MouseIDs_CBV = [D.(tr).MouseIDs_CBV; repmat(string(id), size(cbvNE,1), 1)]; %#ok<AGROW>
            end
            if ~isempty(neRaw)
                D.(tr).NEGFP_trials = [D.(tr).NEGFP_trials; neRaw]; %#ok<AGROW>
                D.(tr).MouseIDs_NE  = [D.(tr).MouseIDs_NE;  repmat(string(id), size(neRaw,1), 1)]; %#ok<AGROW>
            end
        end
    end
    E{e} = D;
end

% ===== Plot 2x2 figure =====
f = figure('Color','w','Position',[80 80 1200 900]);
tlo = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo, sprintf('Sleep Transitions — NE-CBV (left) & NE-GFP (right) | %s', strjoin(experiments,' vs ')));

legendPlaced = false;

for i = 1:4
    tr = transitionOrder{i};
    ax = nexttile(tlo); hold(ax,'on');
    anyPlot = false;

    % Means & CIs (cell arrays per experiment)
    mCBV_all = cell(1,numel(experiments));
    cCBV_all = cell(1,numel(experiments));
    mNE_all  = cell(1,numel(experiments));
    cNE_all  = cell(1,numel(experiments));

    for e = 1:numel(experiments)
        D = E{e}.(tr);
        [mCBV, cCBV] = meanCI(D.NECBV_trials);
        [mNE,  cNE ] = meanCI(D.NEGFP_trials);
        mCBV_all{e} = mCBV; cCBV_all{e} = cCBV;
        mNE_all{e}  = mNE;  cNE_all{e}  = cNE;
    end

    % LEFT: CBV (CI then mean)
    yyaxis(ax,'left');
    leftLines = gobjects(0); leftLabs = {};
    for e = 1:numel(experiments)
        mCBV = mCBV_all{e}; cCBV = cCBV_all{e};
        if ~isempty(mCBV)
            ciPatch(ax, T, cCBV, cbvCols(e,:), 0.20);
            h = plot(ax, T, mCBV, '-', 'LineWidth',2, 'Color', cbvCols(e,:));
            leftLines(end+1) = h; %#ok<AGROW>
            leftLabs{end+1}  = sprintf('CBV (P_{NE}) — %s', experiments{e}); %#ok<AGROW>
            anyPlot = true;
        end
    end
    ylabel(ax,'\DeltaF/F CBV (%)');
    ax.YAxis(1).Color = axisColorLeft;

    % RIGHT: NE-GFP (CI then mean)
    yyaxis(ax,'right');
    rightLines = gobjects(0); rightLabs = {};
    for e = 1:numel(experiments)
        mNE = mNE_all{e}; cNE = cNE_all{e};
        if ~isempty(mNE)
            ciPatch(ax, T, cNE, neCols(e,:), 0.15);
            h = plot(ax, T, mNE, '-', 'LineWidth',2, 'Color', neCols(e,:));
            rightLines(end+1) = h; %#ok<AGROW>
            rightLabs{end+1}  = sprintf('NE-GFP — %s', experiments{e}); %#ok<AGROW>
            anyPlot = true;
        end
    end
    ylabel(ax,'\DeltaF/F GFP (%)');
    ax.YAxis(2).Color = axisColorRight;

    if anyPlot
        xlim(ax, [-Tmax Tmax]);
        box(ax,'off'); set(ax,'TickDir','out');

        % ======= EXACT sleep-bar logic from your reference (zero-align + headroom) =======
        % Compute consolidated bounds from ALL experiments (mean±CI)
        [cbv_lo, cbv_hi] = boundsFromCI_cells(mCBV_all, cCBV_all);
        [gfp_lo, gfp_hi] = boundsFromCI_cells(mNE_all,  cNE_all);

        % Symmetric limits around zero
        [yl_l, yl_u] = symmetricFromBounds(cbv_lo, cbv_hi);   % left base
        [yr_l, yr_u] = symmetricFromBounds(gfp_lo, gfp_hi);   % right base (fallback handled inside)

        % Add HEADROOM on top for both axes (keep zeros aligned)
        spanL = yl_u - yl_l;  addL = HEADROOM * spanL;
        spanR = yr_u - yr_l;  addR = HEADROOM * spanR;
        yl = [yl_l, yl_u + 2*addL];
        yr = [yr_l, yr_u + 2*addR];

        % Apply limits (LEFT first, then RIGHT), square on LEFT
        yyaxis(ax,'left');  ylim(ax, yl); axis(ax,'square');
        % ---- dynamic ylimint (left) ----
        ylimint = niceTickStep(diff(yl));   % <- computed from span
        ytickL = unique(sort([0, fliplr(-ylimint:-ylimint:yl(1)), ylimint:ylimint:yl(2)]));
        set(ax, 'YTick', ytickL);

        yyaxis(ax,'right'); ylim(ax, yr);
        % ---- dynamic ylimint (right) ----
        ylimint = niceTickStep(diff(yr));   % <- computed from span
        ytickR = unique(sort([0, fliplr(-ylimint:-ylimint:yr(1)), ylimint:ylimint:yr(2)]));
        set(ax, 'YTick', ytickR);

        % Sleep bar at top of LEFT axis using the same y placement as reference:
        % y_bottom = yl_u + addL ; y_top = yl_u + 2*addL
        yyaxis(ax,'left');
        y_bottom = yl_u + addL;
        y_top    = yl_u + 2*addL;
        preCol   = stateColors.(transitionStatePairs{i}{1});
        postCol  = stateColors.(transitionStatePairs{i}{2});
        patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], preCol, ...
              'EdgeColor','none','HandleVisibility','off','PickableParts','none','Clipping','on', ...
              'YLimInclude','off','XLimInclude','off');
        patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], postCol, ...
              'EdgeColor','none','HandleVisibility','off','PickableParts','none','Clipping','on', ...
              'YLimInclude','off','XLimInclude','off');
        % =============================================================================

        % Single combined legend in first subplot
        if ~legendPlaced
            Lh = [leftLines(:); rightLines(:)];
            Ll = [leftLabs(:);  rightLabs(:)];
            keep = arrayfun(@(h) ~isempty(h) && isgraphics(h), Lh);
            Lh = Lh(keep); Ll = Ll(keep);
            if ~isempty(Lh)
                Lg = legend(ax, Lh, Ll, 'Location','northeast', 'AutoUpdate','off');
                set(Lg,'Box','off');
                legendPlaced = true;
            end
        end

        title(ax, transitionTitles{i});
    else
        axis(ax,'off'); title(ax, [transitionTitles{i} ' (no data)']);
    end
end

saveCloseFigure(f, rootFolder, experiments, 'SleepTransitions', saveFigs);

% ===== Stats: |AUC| (0..10 s) =====
for i = 1:numel(transitionOrder)
    tr = transitionOrder{i};
    Tstats = table();
    for e = 1:numel(experiments)
        D = E{e}.(tr);
        idx = find(T >= 0 & T <= 10);

        if ~isempty(D.NECBV_trials)
            [nRows, aucAbs] = computeAUC(D.NECBV_trials, idx, Fs);
            Tstats = addAUCrows(Tstats, experiments{e}, D.MouseIDs_CBV, 'CBV_NE', nRows, aucAbs);
        end
        if ~isempty(D.NEGFP_trials)
            [nRows, aucAbs] = computeAUC(D.NEGFP_trials, idx, Fs);
            Tstats = addAUCrows(Tstats, experiments{e}, D.MouseIDs_NE,  'NE_GFP', nRows, aucAbs);
        end
    end
    if ~isempty(Tstats)
        runGLME_AUC(Tstats, 'SLEEP', tr, rootFolder, experiments);
    end
end

end

%% ====================== helpers ======================
function X = getIfField(S, fname)
if isfield(S, fname) && ~isempty(S.(fname))
    X = S.(fname);
    if isvector(X), X = X(:)'; end
else
    X = [];
end
end

function [mu, yCI] = meanCI(X)
% NaN-robust mean and 95% CI (ABSOLUTE [lower; upper]) per column
if isempty(X), mu=[]; yCI=[]; return; end
if isvector(X), X = X(:)'; end
Neff = sum(~isnan(X), 1);
mu   = mean(X, 1, 'omitnan');
sem  = std(X, 0, 1, 'omitnan') ./ max(1, sqrt(Neff));
df   = max(Neff - 1, 1);
tcrit = tinv(0.975, df); tcrit(Neff < 2) = NaN;
yCI = [mu - tcrit .* sem;  mu + tcrit .* sem];
end

function ciPatch(ax, t, yCI, colorRGB, alphaVal)
if isempty(yCI) || isempty(t), return; end
n = min(numel(t), size(yCI,2));
if n < 2, return; end
t = t(1:n); yCI = yCI(:,1:n);
patch('Parent',ax, ...
      'XData',[t fliplr(t)], ...
      'YData',[yCI(1,:) fliplr(yCI(2,:))], ...
      'FaceColor',colorRGB, 'FaceAlpha',alphaVal, 'EdgeColor','none', ...
      'HitTest','off','PickableParts','none', 'Clipping','on');
end

function [lo, hi] = boundsFromCI_cells(mAll, cAll)
% Consolidated bounds (lo,hi) from cell arrays of mean & CI
vals = [];
for k = 1:numel(mAll)
    m = mAll{k}; c = cAll{k};
    if ~isempty(m), vals = [vals, m(:)']; end %#ok<AGROW>
    if ~isempty(c), vals = [vals, c(1,:), c(2,:)]; end %#ok<AGROW>
end
vals = vals(isfinite(vals));
if isempty(vals), lo = NaN; hi = NaN; else, lo = min(vals); hi = max(vals); end
end

function [loSym, hiSym] = symmetricFromBounds(lo, hi)
% Make symmetric limits around zero from given bounds; default to [-1 1]
if isempty(lo) || isempty(hi) || ~isfinite(lo) || ~isfinite(hi)
    loSym = -1; hiSym = 1; return
end
span = max(abs(lo), abs(hi));
if span == 0, span = 1; end
loSym = -span; hiSym =  span;
end

function saveCloseFigure(f, rootFolder, experiments, baseTag, saveFigs)
outDir = fullfile(rootFolder, 'comparison figures');
if ~exist(outDir,'dir'), mkdir(outDir); end %#ok<*JMP>
base = sprintf('%s_Compare_%s', baseTag, strjoin(experiments,'_vs_'));
set(f,'Renderer','opengl');
if strcmpi(saveFigs,'y')
    savefig(f, fullfile(outDir, [base '.fig']));
    print(f, fullfile(outDir, [base '.pdf']), '-dpdf','-bestfit','-painters');
end
close(f);
end

function [nRows, aucAbs] = computeAUC(X, idx, Fs)
nRows = size(X,1);
if isempty(X) || isempty(idx), aucAbs = zeros(0,1); return; end
dt = 1/max(1,Fs);
Xw = X(:, idx);
aucAbs = trapz(abs(Xw),2) * dt;
end

function T = addAUCrows(T, conditionName, mouseIDs, signalName, nRows, aucVals)
cond = repmat(string(conditionName), nRows, 1);
sig  = repmat(string(signalName),  nRows, 1);
if isempty(mouseIDs)
    mouseIDs = repmat("unknown", nRows, 1);
else
    mouseIDs = string(mouseIDs(:));
    if numel(mouseIDs) == 1, mouseIDs = repmat(mouseIDs, nRows, 1); end
end
T = [T; table(cond, mouseIDs, sig, repmat("AUC",nRows,1), double(aucVals(:)), ...
    'VariableNames', {'Condition','Mouse','Signal','Metric','Value'})];
end

function runGLME_AUC(Tall, whichCat, subgroupName, rootFolder, experiments)
outDir = fullfile(rootFolder, 'comparison figures');
if ~exist(outDir,'dir'), mkdir(outDir); end
Tall = Tall(strcmp(Tall.Metric,"AUC"),:);
Tall.Condition = categorical(Tall.Condition, experiments);
Tall.Mouse     = categorical(Tall.Mouse);
sigCats = categories(categorical(Tall.Signal));
txtOut = fullfile(outDir, sprintf('GLME_%s_%s.txt', char(whichCat), matlab.lang.makeValidName(subgroupName)));
fid = fopen(txtOut,'w');
fprintf(fid,'GLME results for %s — %s (AUC only)\n', upper(char(whichCat)), subgroupName);
for s = 1:numel(sigCats)
    sig = sigCats{s};
    Ts = Tall(strcmp(Tall.Signal,sig), :);
    if height(Ts) < 3
        fprintf(fid,'\n[%s] Not enough data for GLME.\n', sig);
        continue
    end
    try
        mdl = fitglme(Ts, 'Value ~ 1 + Condition + (1|Mouse)', ...
                      'Distribution','Normal','Link','Identity');
        fprintf(fid,'\nSignal: %s\n', sig);
        fprintf(fid,'%s\n', evalc('disp(anova(mdl))'));
        fprintf(fid,'%s\n', evalc('disp(mdl.Coefficients)'));
    catch ME
        fprintf(fid,'\nSignal: %s — GLME failed: %s\n', sig, ME.message);
    end
end
fclose(fid);
fprintf('Saved GLME summary: %s\n', txtOut);
end

%% ======= Color palette helpers =======
function cols = cbvDistinct(N)
base = [
    0.55 0.00 0.00;  % maroon
    0.95 0.30 0.30;  % coral red
    0.70 0.00 0.40;  % wine
    0.98 0.45 0.10;  % orange-red
    0.60 0.15 0.10;  % brick
    0.88 0.12 0.12;  % crimson
    0.65 0.00 0.25;  % claret
    0.80 0.35 0.00;  % burnt orange
    0.75 0.25 0.25;  % rosewood
    0.90 0.20 0.10;  % vermilion
];
order = [1 2 3 4 5 6 7 8 9 10];
M = numel(order);
if N <= M
    cols = base(order(1:N), :);
    return
end
cols = zeros(N,3);
k = 0; cyc = 0;
while k < N
    remaining = N - k;
    take = min(M, remaining);
    idx = circshift(order, cyc);
    cols(k+(1:take), :) = base(idx(1:take), :);
    k = k + take;
    cyc = cyc + 1;
end
end

function cols = familyPalette(h0, N, satRange, valRange, jitter)
if N <= 0, cols = zeros(0,3); return, end
hSpan = 0.10;
H = mod(h0 + linspace(-hSpan/2, hSpan/2, N), 1);
if jitter > 0, H = mod(H + (rand(1,N)-0.5)*jitter, 1); end
S = linspace(satRange(1), satRange(2), N);
V = linspace(valRange(1), valRange(2), N);
cols = zeros(N,3);
for i = 1:N
    cols(i,:) = hsv2rgb([H(i), S(i), V(i)]);
end
cols = max(0, min(1, cols));
end

%% ======= Tick helper (dynamic ylimint) =======
function step = niceTickStep(span)
% Choose a "nice" step given the span, targeting ~6–8 ticks.
if ~isfinite(span) || span<=0, step = 1; return; end
target = span / 7;                    % ~7 ticks across
pow10  = 10.^floor(log10(target));    % decade
cands  = [1, 2, 2.5, 5, 10] .* pow10; % nice steps
[~,i] = min(abs(cands - target));
step = cands(i);
end
