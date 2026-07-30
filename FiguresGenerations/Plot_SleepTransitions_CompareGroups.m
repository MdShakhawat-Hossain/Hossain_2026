function Plot_SleepTransitions_CompareGroups(experiments, varargin)
% Plot_SleepTransitions_CompareGroups
% Compare sleep-transition responses between experiment groups using:
%   - NE-CBV (NECBVRaw) on yyaxis LEFT (dark red axis color)
%   - NE-GFP (NEGFPRaw) on yyaxis RIGHT (dark green axis color)
%
% Loads each group's AnalysisResults.mat from: ROOT/<experiment>/AnalysisResults.mat
% Transitions: AWAKEtoNREM, NREMtoAWAKE, NREMtoREM, REMtoAWAKE
%
% Plotting:
%   * Fully dynamic left y-limits; CI bands influence limits.
%   * Axes are SQUARE.
%   * Right y-limits are tightened to the actual NE-GFP mean/CI bounds (with small padding)
%     AFTER axis square to prevent exaggerated ranges.
%   * Sleep-state bar is drawn at the top of each subplot using the final left limits,
%     and does not affect axis limits.
%   * Legend appears inside the first subplot (top-right, no box).

if nargin < 1
    error('Usage: Plot_SleepTransitions_CompareGroups({''Group1'',''Group2''}, ...)');
end

p = inputParser;
addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));
parse(p,varargin{:});
saveFigs = char(p.Results.saveFigs);

rootFolder  = pwd;
experiments = cellstr(string(experiments));

% Colors
cbv_red_dark   = [0.65 0.00 0.00];
cbv_red_bright = [1.00 0.35 0.35];
ne_grn_dark    = [0.00 0.50 0.00];
ne_grn_bright  = [0.55 0.80 0.30];

cbvCols = repmat(cbv_red_bright, numel(experiments),1);
neCols  = repmat(ne_grn_bright,  numel(experiments),1);
if ~isempty(experiments)
    cbvCols(1,:) = cbv_red_dark;
    neCols(1,:)  = ne_grn_dark;
end
axisColorLeft  = cbv_red_dark;
axisColorRight = ne_grn_dark;

% Sleep-state colors (pre, post)
stateColors.AWAKE = [0 0 0];
stateColors.NREM  = [0.3216 0.7373 0.9216];
stateColors.REM   = [0.9176 0.1412 0.1529];

transitionOrder = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
transitionTitles = {'Awake \rightarrow NREM','NREM \rightarrow Awake','NREM \rightarrow REM','REM \rightarrow Awake'};
transitionStatePairs = { {'AWAKE','NREM'}; {'NREM','AWAKE'}; {'NREM','REM'}; {'REM','AWAKE'} };

% Time base: 60 s @ 30 Hz
Fs = 30; winSec = 60;
T = (1/Fs:1/Fs:winSec) - winSec/2; % -30..+30 s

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

BAR_THICKNESS = 0.04;   % thickness as fraction of left-axis span
legendPlaced = false;

for i = 1:4
    tr = transitionOrder{i};
    ax = nexttile(tlo); hold(ax,'on');
    anyPlot = false;

    % Means & CIs
    mCBV_all = {}; cCBV_all = {}; mNE_all = {}; cNE_all = {};
    for e = 1:numel(experiments)
        D = E{e}.(tr);
        [mCBV, cCBV] = meanCI(D.NECBV_trials);
        [mNE,  cNE ] = meanCI(D.NEGFP_trials);
        mCBV_all{e} = mCBV; cCBV_all{e} = cCBV;
        mNE_all{e}  = mNE;  cNE_all{e}  = cNE;
    end

    % LEFT: CBV (plot CI first so it sets limits), then mean
    yyaxis(ax,'left');
    leftLines = gobjects(0); leftLabs = {};
    for e = 1:numel(experiments)
        mCBV = mCBV_all{e}; cCBV = cCBV_all{e};
        if ~isempty(mCBV)
            ciPatch(ax, T, cCBV, cbvCols(e,:), 0.20);           % CI contributes to limits
            h = plot(ax, T, mCBV, '-', 'LineWidth',2, 'Color', cbvCols(e,:));
            leftLines(end+1) = h; %#ok<AGROW>
            leftLabs{end+1}  = sprintf('CBV (P_{NE}) — %s', experiments{e}); %#ok<AGROW>
            anyPlot = true;
        end
    end
    ylabel(ax,'\DeltaF/F CBV (%)');
    ax.YAxis(1).Color = axisColorLeft;

    % RIGHT: NE-GFP
    yyaxis(ax,'right');
    rightLines = gobjects(0); rightLabs = {};
    for e = 1:numel(experiments)
        mNE = mNE_all{e}; cNE = cNE_all{e};
        if ~isempty(mNE)
            ciPatch(ax, T, cNE, neCols(e,:), 0.15);             % CI contributes to limits
            h = plot(ax, T, mNE, '-', 'LineWidth',2, 'Color', neCols(e,:));
            rightLines(end+1) = h; %#ok<AGROW>
            rightLabs{end+1}  = sprintf('NE-GFP — %s', experiments{e}); %#ok<AGROW>
            anyPlot = true;
        end
    end
    ylabel(ax,'\DeltaF/F GFP (%)');
    ax.YAxis(2).Color = axisColorRight;

    if anyPlot
        xlim(ax, [-30 30]);
        box(ax,'off'); set(ax,'TickDir','out');

        % Make axes square first (on the LEFT axis to set geometry)
        yyaxis(ax,'left');
        axis(ax,'square');

        % --- Tighten RIGHT y-limits to data/CI bounds (prevents overexpansion) ---
        [yRlo, yRhi] = tightBoundsFromCIandMean(mNE_all, cNE_all);
        if ~isnan(yRlo)
            pad = 0.05 * max(eps, (yRhi - yRlo));   % 5% padding
            if yRhi - yRlo < eps, pad = 0.05 * max(1,abs(yRhi)); end
            yyaxis(ax,'right');
            ylim([yRlo - pad, yRhi + pad]);         % lock to realistic span
        end

        % Use final LEFT limits (post-square) for sleep bar placement
        yyaxis(ax,'left');
        ylL = ylim(ax);
        spanL = max(eps, ylL(2) - ylL(1));
        y_top    = ylL(2) - 0.02*spanL;            % just under top
        y_bottom = y_top - BAR_THICKNESS*spanL;

        preState  = transitionStatePairs{i}{1};
        postState = transitionStatePairs{i}{2};
        preCol  = stateColors.(preState);
        postCol = stateColors.(postState);

        pb = patch('Parent',ax,'XData',[-30 0 0 -30], ...
                   'YData',[y_bottom y_bottom y_top y_top], ...
                   'FaceColor',preCol, 'EdgeColor','none', ...
                   'HandleVisibility','off', 'PickableParts','none', 'Clipping','on');
        set(pb,'YLimInclude','off','XLimInclude','off');   % bar does not affect limits

        pa = patch('Parent',ax,'XData',[0 30 30 0], ...
                   'YData',[y_bottom y_bottom y_top y_top], ...
                   'FaceColor',postCol,'EdgeColor','none', ...
                   'HandleVisibility','off', 'PickableParts','none', 'Clipping','on');
        set(pa,'YLimInclude','off','XLimInclude','off');   % bar does not affect limits

        % Single combined legend inside first subplot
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

        % Title last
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
% CI band uses ABSOLUTE bounds in yCI and contributes to limits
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

function [lo, hi] = tightBoundsFromCIandMean(mAll, cAll)
% Compute tight [lo, hi] from all groups' mean & CI arrays (cell arrays).
vals = [];
for k = 1:numel(mAll)
    m = mAll{k}; c = cAll{k};
    if ~isempty(m)
        vals = [vals, m(:)']; %#ok<AGROW>
    end
    if ~isempty(c)
        vals = [vals, c(1,:), c(2,:)]; %#ok<AGROW>
    end
end
vals = vals(isfinite(vals));
if isempty(vals)
    lo = NaN; hi = NaN;
else
    lo = min(vals); hi = max(vals);
    if ~isfinite(lo) || ~isfinite(hi), lo = NaN; hi = NaN; end
end
end

function saveCloseFigure(f, rootFolder, experiments, baseTag, saveFigs)
outDir = fullfile(rootFolder, 'comparison figures');
if ~exist(outDir,'dir'), mkdir(outDir); end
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
