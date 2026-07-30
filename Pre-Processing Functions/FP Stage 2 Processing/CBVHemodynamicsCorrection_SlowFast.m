function [Model, Diagnostics] = CBVHemodynamicsCorrection_SlowFast(Data, ForceT, Params, ScoringType, Channel, HemoParams)
% CBVHemodynamicsCorrection_SlowFast (MODEL-ONLY, memory-lean)
%
% Trains slow+fast hemo correction factors and returns ONLY the model params
% needed to apply later (Slope/Inter + HemoParams). No corrected arrays
% are returned or stored.
%
% IMPORTANT:
% - Still computes slow/fast decomposition internally (needed for fitting).
% - Avoids huge allocations (NO diag(w), NO big tables).
% - Diagnostics contains only small scalars + output figure path.
%
% Required:
%   Data.F560, Data.F465
%   Params.DataFs, Params.savepath
%
% Outputs (MATCH your Apply code):
%   Model.Slow.Slope / Model.Slow.Inter
%   Model.Fast.Slope / Model.Fast.Inter   (if hp.useFast)
%   Model.HemoParams (so Apply uses identical settings)
%   Diagnostics (small)

Fs = Params.DataFs;

%% ---------------- defaults ----------------
if ~isfield(Params,'forceMask'); Params.forceMask = struct(); end
if ~isfield(Params.forceMask,'padSec');        Params.forceMask.padSec = 2.0; end
if ~isfield(Params.forceMask,'forceRerun');    Params.forceMask.forceRerun = false; end
if ~isfield(Params.forceMask,'verifyEachRun'); Params.forceMask.verifyEachRun = false; end

if nargin < 6 || isempty(HemoParams), HemoParams = struct(); end
hp = HemoParams;

% decomposition
if ~isfield(hp,'slowWinSec');      hp.slowWinSec = 5; end
if ~isfield(hp,'slowMethod');      hp.slowMethod = 'movmedian'; end

% OUTLIER-ONLY trimming (NEW for pooled fit)
if ~isfield(hp,'outLoPct');        hp.outLoPct = 0.5; end
if ~isfield(hp,'outHiPct');        hp.outHiPct = 99.5; end
hp.outLoPct = max(0, min(49.9, hp.outLoPct));
hp.outHiPct = max(50.1, min(100, hp.outHiPct));

% model rate / downsample
if ~isfield(hp,'modelFs');         hp.modelFs = 30; end
if ~isfield(hp,'dsMethod');        hp.dsMethod = 'median'; end

% fits
if ~isfield(hp,'useFast');         hp.useFast = true; end
if ~isfield(hp,'slowNoIntercept'); hp.slowNoIntercept = true; end
if ~isfield(hp,'fastNoIntercept'); hp.fastNoIntercept = true; end
if ~isfield(hp,'robust');          hp.robust = true; end

% penalized slow options
if ~isfield(hp,'slowFitMode');     hp.slowFitMode = 'penalized'; end  % 'penalized'|'median'
if ~isfield(hp,'asymK');           hp.asymK = 4; end
if ~isfield(hp,'penIter');         hp.penIter = 12; end

% OPTIONAL: training weights by movement (still ONE final model; no gating in Apply)
if ~isfield(hp,'wQuiet');          hp.wQuiet = 1; end
if ~isfield(hp,'wMove');           hp.wMove  = 1; end
hp.wQuiet = max(0, hp.wQuiet);
hp.wMove  = max(0, hp.wMove);

% plotting / density
if ~isfield(hp,'densityBins');     hp.densityBins = 80; end
if ~isfield(hp,'midWinMin');       hp.midWinMin = 10; end

% plotting: 560 overlay (lowpass)
if ~isfield(hp,'plot560LowpassHz'); hp.plot560LowpassHz = 1; end   % Hz (0.1–0.5 is typical)
hp.plot560LowpassHz = max(0, hp.plot560LowpassHz);

% safety
hp.modelFs     = max(1, hp.modelFs);
hp.densityBins = max(10, round(hp.densityBins));
hp.asymK       = max(1, hp.asymK);
hp.penIter     = max(3, round(hp.penIter));

%% ---------------- signals ----------------
x = double(Data.F560(:));
y = double(Data.F465(:));
N = numel(x);
if numel(y) ~= N
    error('Data.F560 and Data.F465 must have the same length.');
end
tMin = (0:N-1)'/Fs/60;
finiteMask = isfinite(x) & isfinite(y);

%% ---------------- movement mask (cached threshold) ----------------
saveStem = char(string(Params.savepath));
saveStem = strrep(saveStem,' ','');

corrDir  = '../Figures/Corrections/';
thrFile  = fullfile(pwd, [saveStem '_ForceThreshold.mat']);

moveMask = false(N,1);
usedForce = false;
forceThreshold = NaN;
forceInfo = struct('excludedFraction',0,'loadedFromFile',false,'saveFile',thrFile,'padSec',Params.forceMask.padSec,'padN',NaN);

if nargin >= 2 && ~isempty(ForceT)
    ForceT = double(ForceT(:));
    if numel(ForceT) ~= N
        error('ForceT length (%d) must match Data length (%d).', numel(ForceT), N);
    end
    usedForce = true;
    [moveMask, forceThreshold, forceInfo] = BuildForceMovementMask_User( ...
        ForceT, Fs, thrFile, ...
        Params.forceMask.padSec, Params.forceMask.forceRerun, Params.forceMask.verifyEachRun);
end

% training weights (pooled fit; no gating at apply)
w = ones(N,1);
if usedForce
    w(~moveMask) = hp.wQuiet;
    w(moveMask)  = hp.wMove;
end

%% ---------------- slow/fast decomposition (FULL RATE) ----------------
slowWinN = max(3, round(hp.slowWinSec * Fs));
if mod(slowWinN,2) == 0, slowWinN = slowWinN + 1; end

switch lower(string(hp.slowMethod))
    case "movmedian"
        xSlow = movmedian(x, slowWinN, 'omitnan');
        ySlow = movmedian(y, slowWinN, 'omitnan');
    case "movmean"
        xSlow = movmean(x, slowWinN, 'omitnan');
        ySlow = movmean(y, slowWinN, 'omitnan');
    otherwise
        error('HemoParams.slowMethod must be ''movmedian'' or ''movmean''.');
end

xFast = x - xSlow;
yFast = y - ySlow;

%% ---------------- fit mask (FULL RATE) ----------------
% POOLED fit: DO NOT exclude movement
goodBase = finiteMask & isfinite(xSlow) & isfinite(ySlow) & isfinite(xFast) & isfinite(yFast) & isfinite(w) & (w > 0);
if nnz(goodBase) < 2000
    error('Not enough samples after finite masking to fit hemo correction.');
end

% exclude only outliers (bottom/top percentiles) based on xSlow
xTrimSrc = xSlow(goodBase);
lo = prctile(xTrimSrc, hp.outLoPct);
hi = prctile(xTrimSrc, hp.outHiPct);

fitMask = goodBase & (xSlow >= lo) & (xSlow <= hi);
if nnz(fitMask) < 2000
    error('Not enough samples after outlier trimming to fit hemo correction.');
end

%% ---------------- build modelFs series (NO interpolation) ----------------
ds = max(1, round(Fs / hp.modelFs));
[xSlow_m, ySlow_m, xFast_m, yFast_m, x_m, y_m, w_m, fitMask_m] = block_downsample_for_model( ...
    xSlow, ySlow, xFast, yFast, x, y, w, fitMask, ds, hp.dsMethod);

% Never fall back to full-rate fitting; force coarser ds
if nnz(fitMask_m) < 200
    warning('Too few samples at modelFs after downsampling. Forcing coarser downsample (no full-rate fallback).');
    targetK = 2000;
    ds2 = max(ds, floor(nnz(fitMask)/targetK));
    ds2 = max(ds2, 2);
    [xSlow_m, ySlow_m, xFast_m, yFast_m, x_m, y_m, w_m, fitMask_m] = block_downsample_for_model( ...
        xSlow, ySlow, xFast, yFast, x, y, w, fitMask, ds2, hp.dsMethod);
    ds = ds2;
end

if nnz(fitMask_m) < 200
    error('Still too few downsampled fit points (%d). Try lower modelFs or relax outlier trim.', nnz(fitMask_m));
end

%% ---------------- SLOW fit: penalized or linear (WEIGHTED) ----------------
slowMode = lower(string(hp.slowFitMode));
switch slowMode
    case "median"
        ModelSlow_m = fit_linear_model_points_lowmem_w( ...
            xSlow_m(fitMask_m), ySlow_m(fitMask_m), w_m(fitMask_m), hp.slowNoIntercept, hp.robust);
        ModelSlow_m.fitMode = 'median';
        ModelSlow_m.asymK = NaN;

    case "penalized"
        ModelSlow_m = fit_asym_weighted_line_points_lowmem_w( ...
            xSlow_m(fitMask_m), ySlow_m(fitMask_m), w_m(fitMask_m), hp.slowNoIntercept, hp.asymK, hp.penIter);
        ModelSlow_m.fitMode = 'penalized';
        ModelSlow_m.asymK = hp.asymK;

    otherwise
        error('HemoParams.slowFitMode must be ''median'' or ''penalized''.');
end

%% ---------------- FAST fit: standard linear (WEIGHTED) ----------------
if hp.useFast
    ModelFast_m = fit_linear_model_points_lowmem_w( ...
        xFast_m(fitMask_m), yFast_m(fitMask_m), w_m(fitMask_m), hp.fastNoIntercept, hp.robust);
    ModelFast_m.fitMode = 'linear';
else
    ModelFast_m = struct('slope',0,'intercept',0,'noIntercept',true,'robust',false,'fitMode','disabled');
end

%% ---------------- OUTPUT MODEL (MATCH APPLY EXPECTATIONS) ----------------
Model = struct();

% REQUIRED naming for your Apply code:
Model.Slow = struct();
Model.Slow.Slope = ModelSlow_m.slope;
Model.Slow.Inter = ModelSlow_m.intercept;
Model.Slow.NoIntercept = logical(hp.slowNoIntercept);
Model.Slow.FitMode = ModelSlow_m.fitMode;

Model.Fast = struct();
Model.Fast.Slope = ModelFast_m.slope;
Model.Fast.Inter = ModelFast_m.intercept;
Model.Fast.NoIntercept = logical(hp.fastNoIntercept);
Model.Fast.FitMode = ModelFast_m.fitMode;

% keep these (harmless + useful)
Model.HemoParams = hp;                 % Apply uses same settings
Model.modelFs    = hp.modelFs;
Model.ds         = ds;
Model.dsMethod   = char(string(hp.dsMethod));

Model.usedForce = usedForce;
Model.forceThresholdFile = thrFile;
Model.forceThreshold = forceThreshold;
Model.forceExcludedFrac = forceInfo.excludedFraction;

Model.fitMaskN_full  = nnz(fitMask);
Model.fitMaskN_model = nnz(fitMask_m);
Model.outLo = lo;
Model.outHi = hi;

% Optional backward-compat / debug fields (won't affect Apply)
Model.slow = ModelSlow_m;
Model.fast = ModelFast_m;

%% ---------------- Diagnostics (SMALL ONLY) ----------------
Diagnostics = struct();
Diagnostics.slowWinSec  = hp.slowWinSec;
Diagnostics.slowWinN    = slowWinN;
Diagnostics.slowMethod  = char(string(hp.slowMethod));
Diagnostics.outLoPct    = hp.outLoPct;
Diagnostics.outHiPct    = hp.outHiPct;
Diagnostics.outLoVal    = lo;
Diagnostics.outHiVal    = hi;
Diagnostics.modelFs     = hp.modelFs;
Diagnostics.ds          = ds;
Diagnostics.dsMethod    = char(string(hp.dsMethod));
Diagnostics.nFit_full   = nnz(fitMask);
Diagnostics.nFit_model  = nnz(fitMask_m);
Diagnostics.usedForce   = usedForce;
Diagnostics.forceExcludedFrac = forceInfo.excludedFraction;
Diagnostics.wQuiet      = hp.wQuiet;
Diagnostics.wMove       = hp.wMove;

% Correlations (temporary vector only)
mFull = fitMask & isfinite(x) & isfinite(y) & isfinite(xSlow);
Diagnostics.nCorrMask_full = nnz(mFull);
Diagnostics.corr_xSlow_raw = corr_safe(xSlow(mFull), y(mFull));
Diagnostics.corr_xRaw_raw  = corr_safe(x(mFull), y(mFull));

yCorr_tmp = y(mFull) - (ModelSlow_m.intercept + ModelSlow_m.slope .* xSlow(mFull)) ...
                    - (ModelFast_m.intercept + ModelFast_m.slope .* xFast(mFull));
Diagnostics.corr_xSlow_corr = corr_safe(xSlow(mFull), yCorr_tmp);
Diagnostics.corr_xRaw_corr  = corr_safe(x(mFull), yCorr_tmp);
clear yCorr_tmp

%% ---------------- figure: 3x2 layout (lightweight) ----------------
if ~exist(corrDir,'dir'), mkdir(corrDir); end
Fig = figure('Color','w');
Fig.WindowState = 'maximized';

midIdx = middle_window_indices(N, Fs, hp.midWinMin);
dsPlot = max(1, round(Fs/30));
idxP = midIdx(1):dsPlot:midIdx(end);

% ---- 560 lowpass for overlay (plot window only) ----
xPlot = x(idxP);

% NEW: show "measured 560" (raw) as a thin line + LP as red overlay
xPlotRaw = xPlot;

if hp.plot560LowpassHz > 0 && numel(xPlot) > 10
    FsPlot = Fs/dsPlot;
    Wn = hp.plot560LowpassHz / (FsPlot/2);
    Wn = min(max(Wn, 0), 0.999);
    if Wn <= 0
        xPlotLP = xPlotRaw;
    else
        [bLP,aLP] = butter(2, Wn, 'low');
        xPlotLP = filtfilt(bLP,aLP, double(xPlotRaw));
    end
else
    xPlotLP = xPlotRaw;
end

% ---- colors ----
cBlue   = [0 0 1];
cRed    = [1 0 0];
cArmy   = [0.29 0.33 0.13];
cGold   = [0.85 0.65 0.13];
cViolet = [0.55 0.30 0.75];
cGray   = [0.4 0.4 0.4];

axL = gobjects(3,1);

% (1,1) Force
axL(1) = subplot(3,2,1);
if usedForce && ~isempty(ForceT)
    plot(tMin(idxP), ForceT(idxP), 'k-', 'LineWidth', 1);
    ylabel('Force (raw)'); title('Force sensor');
else
    plot(tMin(idxP), zeros(size(idxP)), 'k-', 'LineWidth', 1);
    ylabel('Force'); title('Force sensor (not provided)');
end
xlabel('Time (min)');
xlim([tMin(midIdx(1)) tMin(midIdx(end))]);

% textbox
txt = {
    sprintf('%s %s %s', saveStem, ScoringType, Channel)
    sprintf('SlowWin: %.2fs | %s', hp.slowWinSec, Diagnostics.slowMethod)
    sprintf('Fit: ds=%d @ %.1fHz | out %.2f-%.2f%%', ds, hp.modelFs, hp.outLoPct, hp.outHiPct)
    sprintf('wQuiet=%.2g  wMove=%.2g', hp.wQuiet, hp.wMove)
    sprintf('Slow m=%.3g  b=%.3g', ModelSlow_m.slope, ModelSlow_m.intercept)
    sprintf('Fast m=%.3g  b=%.3g', ModelFast_m.slope, ModelFast_m.intercept)
    sprintf('xRaw corr: %.2f -> %.2f', Diagnostics.corr_xRaw_raw, Diagnostics.corr_xRaw_corr)
    };
annotation(Fig,'textbox', [0.47 0.72 0.32 0.25], ...
    'String', txt, 'FitBoxToText','off', 'LineStyle','none', ...
    'FontName','Consolas', 'FontSize', 9, 'VerticalAlignment','top');

% Precompute hats and corrected signals (plot-window only)
slowHat_win = (ModelSlow_m.intercept + ModelSlow_m.slope .* xSlow(idxP));
fastHat_win = (ModelFast_m.intercept + ModelFast_m.slope .* xFast(idxP));
yFinalCorr_win = y(idxP) - slowHat_win - fastHat_win;
ySlowCorr_win  = y(idxP) - slowHat_win;
yFastCorr_win  = y(idxP) - fastHat_win;

% (2,1) raw+final + 560
axL(2) = subplot(3,2,3);
yyaxis left
plot(tMin(idxP), y(idxP),        '-', 'LineWidth', 1.0, 'Color', cBlue); hold on
plot(tMin(idxP), yFinalCorr_win, '-', 'LineWidth', 1.2, 'Color', cArmy);
ylabel('465'); axL(2).YAxis(1).Color = cArmy;
title('465 raw & corrected + measured 560');

yyaxis right
% plot(tMin(idxP), xPlotRaw, 'LineWidth', 0.8, 'Color', cGray); hold on
plot(tMin(idxP), xPlotLP,  '-', 'LineWidth', 1.0, 'Color', cRed);
ylabel('560 (measured)'); axL(2).YAxis(2).Color = cRed;

legend({'465 raw','465 corrected','560 LPF'}, 'Location','best'); legend boxoff
xlabel('Time (min)');
xlim([tMin(midIdx(1)) tMin(midIdx(end))]);

% (3,1) components
axL(3) = subplot(3,2,5);
plot(tMin(idxP), ySlowCorr_win,  '-', 'LineWidth', 1.0, 'Color', cGold); hold on
plot(tMin(idxP), yFastCorr_win,  '-', 'LineWidth', 1.0, 'Color', cViolet);
plot(tMin(idxP), yFinalCorr_win, '-', 'LineWidth', 1.2, 'Color', cArmy);
ylabel('465 (corrected)');
title('Slow-only, Fast-only, and Final corrected');
legend({'465 - slowHat','465 - fastHat','465 - (slowHat+fastHat)'}, 'Location','best'); legend boxoff
axL(3).YAxis.Color = cArmy;
xlabel('Time (min)');
xlim([tMin(midIdx(1)) tMin(midIdx(end))]);

linkaxes(axL,'x');

% RIGHT histograms
xloPlot = prctile(xSlow(fitMask), 1);
xhiPlot = prctile(xSlow(fitMask), 99);
xf = xFast(fitMask);
xfLo = prctile(xf, 1);
xfHi = prctile(xf, 99);
xRawLo = prctile(x(fitMask), 1);
xRawHi = prctile(x(fitMask), 99);

subplot(3,2,2);
safe_hist2(xSlow(fitMask), ySlow(fitMask), hp.densityBins);
axis xy; axis square
xlabel('xSlow (560)'); ylabel('ySlow (465)');
title('Slow space (before)');
xlim([xloPlot xhiPlot]); hold on
plot_binned_stat(xSlow(fitMask), ySlow(fitMask), 30, 200, 'median');
xLine = linspace(xloPlot, xhiPlot, 200);
plot(xLine, ModelSlow_m.intercept + ModelSlow_m.slope .* xLine, 'k', 'LineWidth', 2);

subplot(3,2,4);
safe_hist2(xFast(fitMask), yFast(fitMask), hp.densityBins);
axis xy; axis square
xlabel('xFast (560)'); ylabel('yFast (465)');
title('Fast space (before)');
xlim([xfLo xfHi]); hold on
plot_binned_stat(xFast(fitMask), yFast(fitMask), 30, 200, 'median');
xLineF = linspace(xfLo, xfHi, 200);
plot(xLineF, ModelFast_m.intercept + ModelFast_m.slope .* xLineF, 'k', 'LineWidth', 2);

subplot(3,2,6);
yCorr_sc = y(fitMask) - (ModelSlow_m.intercept + ModelSlow_m.slope .* xSlow(fitMask)) ...
                    - (ModelFast_m.intercept + ModelFast_m.slope .* xFast(fitMask));
safe_hist2(x(fitMask), yCorr_sc, hp.densityBins);
clear yCorr_sc
axis xy; axis square
xlabel('x (560 raw)'); ylabel('yCorrected (slow+fast)');
title('x560 vs corrected 465');
xlim([xRawLo xRawHi]);

outPng = fullfile(corrDir, ...
    [saveStem ScoringType '_' Channel '_465vs560_HemoGlobal_OutlierTrim.png']);

drawnow; pause(0.05);
set(Fig,'PaperPositionMode','auto');
print(Fig, outPng, '-dpng', '-r300');
close(Fig);

Diagnostics.outputFigure = outPng;

end

%% =========================== helpers ===========================

function [xSlow_m, ySlow_m, xFast_m, yFast_m, x_m, y_m, w_m, fitMask_m] = block_downsample_for_model(xSlow, ySlow, xFast, yFast, x, y, w, fitMask, ds, dsMethod)
N = numel(xSlow);
K = floor(N/ds);
if K < 10
    xSlow_m = xSlow; ySlow_m = ySlow; xFast_m = xFast; yFast_m = yFast;
    x_m = x; y_m = y;
    w_m = w;
    fitMask_m = fitMask;
    return
end

xSlow_m = nan(K,1); ySlow_m = nan(K,1); xFast_m = nan(K,1); yFast_m = nan(K,1);
x_m     = nan(K,1); y_m     = nan(K,1);
w_m     = nan(K,1);
fitMask_m = false(K,1);

for k = 1:K
    idx = (k-1)*ds + (1:ds);
    if mean(fitMask(idx)) < 0.5
        continue
    end
    fitMask_m(k) = true;

    switch lower(string(dsMethod))
        case "median"
            xSlow_m(k) = median(xSlow(idx),'omitnan');
            ySlow_m(k) = median(ySlow(idx),'omitnan');
            xFast_m(k) = median(xFast(idx),'omitnan');
            yFast_m(k) = median(yFast(idx),'omitnan');
            x_m(k)     = median(x(idx),'omitnan');
            y_m(k)     = median(y(idx),'omitnan');
            w_m(k)     = mean(w(idx),'omitnan');
        case "mean"
            xSlow_m(k) = mean(xSlow(idx),'omitnan');
            ySlow_m(k) = mean(ySlow(idx),'omitnan');
            xFast_m(k) = mean(xFast(idx),'omitnan');
            yFast_m(k) = mean(yFast(idx),'omitnan');
            x_m(k)     = mean(x(idx),'omitnan');
            y_m(k)     = mean(y(idx),'omitnan');
            w_m(k)     = mean(w(idx),'omitnan');
        otherwise
            xSlow_m(k) = median(xSlow(idx),'omitnan');
            ySlow_m(k) = median(ySlow(idx),'omitnan');
            xFast_m(k) = median(xFast(idx),'omitnan');
            yFast_m(k) = median(yFast(idx),'omitnan');
            x_m(k)     = median(x(idx),'omitnan');
            y_m(k)     = median(y(idx),'omitnan');
            w_m(k)     = mean(w(idx),'omitnan');
    end
end

m = fitMask_m & isfinite(xSlow_m) & isfinite(ySlow_m) & isfinite(xFast_m) & isfinite(yFast_m) & isfinite(x_m) & isfinite(y_m) & isfinite(w_m) & (w_m > 0);
fitMask_m = m;
end

function safe_hist2(x, y, nb)
x = double(x(:)); y = double(y(:));
m = isfinite(x) & isfinite(y);
x = x(m); y = y(m);
if numel(x) < 10 || (max(x)-min(x)) < eps || (max(y)-min(y)) < eps
    plot(x,y,'.','MarkerSize',3); return
end
histogram2(x, y, 'NumBins', [nb nb], 'DisplayStyle','tile', 'ShowEmptyBins','off');
end

function M = fit_linear_model_points_lowmem_w(xPts, yPts, wPts, noIntercept, robustOn)
xPts = double(xPts(:)); yPts = double(yPts(:)); wPts = double(wPts(:));
m = isfinite(xPts) & isfinite(yPts) & isfinite(wPts) & (wPts > 0);
xPts = xPts(m); yPts = yPts(m); wPts = wPts(m);

if isempty(xPts)
    M = struct('slope',NaN,'intercept',NaN,'noIntercept',logical(noIntercept),'robust',logical(robustOn));
    return
end

if ~robustOn
    if noIntercept
        b = sum(wPts.*xPts.*yPts) / max(sum(wPts.*xPts.*xPts), eps);
        a = 0;
    else
        sw   = sum(wPts);
        swx  = sum(wPts .* xPts);
        swy  = sum(wPts .* yPts);
        swxx = sum(wPts .* xPts .* xPts);
        swxy = sum(wPts .* xPts .* yPts);
        denom = max(sw*swxx - swx*swx, eps);
        b = (sw*swxy - swx*swy) / denom;
        a = (swy - b*swx) / max(sw, eps);
    end
else
    [a,b] = huber_irls_line_weighted(xPts, yPts, wPts, noIntercept, 20);
end

M = struct();
M.slope = b;
M.intercept = a;
M.noIntercept = logical(noIntercept);
M.robust = logical(robustOn);
end

function M = fit_asym_weighted_line_points_lowmem_w(xPts, yPts, wBase, noIntercept, kAsym, nIter)
xPts = double(xPts(:)); yPts = double(yPts(:)); wBase = double(wBase(:));
m = isfinite(xPts) & isfinite(yPts) & isfinite(wBase) & (wBase > 0);
xPts = xPts(m); yPts = yPts(m); wBase = wBase(m);

% init with weighted LS
if noIntercept
    b = sum(wBase.*xPts.*yPts) / max(sum(wBase.*xPts.*xPts), eps);
    a = 0;
else
    sw   = sum(wBase);
    swx  = sum(wBase .* xPts);
    swy  = sum(wBase .* yPts);
    swxx = sum(wBase .* xPts .* xPts);
    swxy = sum(wBase .* xPts .* yPts);
    denom = max(sw*swxx - swx*swx, eps);
    b = (sw*swxy - swx*swy) / denom;
    a = (swy - b*swx) / max(sw, eps);
end

for it = 1:nIter
    r = yPts - (a + b.*xPts);

    wAsym = ones(size(r));
    wAsym(r < 0) = kAsym;

    w = wBase .* wAsym;

    if noIntercept
        b = sum(w .* xPts .* yPts) / max(sum(w .* xPts .* xPts), eps);
        a = 0;
    else
        sw   = sum(w);
        swx  = sum(w .* xPts);
        swy  = sum(w .* yPts);
        swxx = sum(w .* xPts .* xPts);
        swxy = sum(w .* xPts .* yPts);

        denom = max(sw*swxx - swx*swx, eps);
        b = (sw*swxy - swx*swy) / denom;
        a = (swy - b*swx) / max(sw, eps);
    end
end

M = struct();
M.slope = b;
M.intercept = a;
M.noIntercept = logical(noIntercept);
M.robust = false;
M.asymK = kAsym;
end

function [a,b] = huber_irls_line_weighted(x, y, w0, noIntercept, nIter)
x = double(x(:)); y = double(y(:)); w0 = double(w0(:));

% init with weighted LS
if noIntercept
    b = sum(w0.*x.*y) / max(sum(w0.*x.*x), eps);
    a = 0;
else
    sw   = sum(w0);
    swx  = sum(w0 .* x);
    swy  = sum(w0 .* y);
    swxx = sum(w0 .* x .* x);
    swxy = sum(w0 .* x .* y);
    denom = max(sw*swxx - swx*swx, eps);
    b = (sw*swxy - swx*swy) / denom;
    a = (swy - b*swx) / max(sw, eps);
end

c = 1.345;
for it = 1:nIter
    r = y - (a + b.*x);
    s = 1.4826*median(abs(r - median(r,'omitnan')),'omitnan');
    if ~isfinite(s) || s < eps, break; end
    u = r ./ (c*s);

    wh = ones(size(u));
    big = abs(u) > 1;
    wh(big) = 1 ./ abs(u(big));

    w = w0 .* wh;

    if noIntercept
        b = sum(w.*x.*y) / max(sum(w.*x.*x), eps);
        a = 0;
    else
        sw   = sum(w);
        swx  = sum(w .* x);
        swy  = sum(w .* y);
        swxx = sum(w .* x .* x);
        swxy = sum(w .* x .* y);
        denom = max(sw*swxx - swx*swx, eps);
        b = (sw*swxy - swx*swy) / denom;
        a = (swy - b*swx) / max(sw, eps);
    end
end
end

function plot_binned_stat(x, y, nbins, minPerBin, statType)
x = double(x(:)); y = double(y(:));
m = isfinite(x) & isfinite(y);
x = x(m); y = y(m);
edges = linspace(prctile(x,1), prctile(x,99), nbins+1);
xc = 0.5*(edges(1:end-1) + edges(2:end));
ys = nan(size(xc));
for b = 1:nbins
    inb = x >= edges(b) & x < edges(b+1);
    if nnz(inb) >= minPerBin
        switch lower(statType)
            case 'median'
                ys(b) = median(y(inb),'omitnan');
            case 'mean'
                ys(b) = mean(y(inb),'omitnan');
            otherwise
                ys(b) = median(y(inb),'omitnan');
        end
    end
end
plot(xc, ys, 'w.', 'MarkerSize', 14);
end

function s = corr_safe(a,b)
a = double(a(:)); b = double(b(:));
m = isfinite(a) & isfinite(b);
if nnz(m) < 10, s = NaN; return; end
s = corr(a(m), b(m));
end

function midIdx = middle_window_indices(N, Fs, midWinMin)
midDurSamp = round(midWinMin*60*Fs);
lateFrac   = 0.60;
lateCenter = round(lateFrac * N);
i0 = lateCenter - floor(midDurSamp/2);
i1 = i0 + midDurSamp - 1;
i0 = max(1, min(i0, N - midDurSamp + 1));
i1 = i0 + midDurSamp - 1;
midIdx = [i0 i1];
end

function [moveMask, forceThreshold, info] = BuildForceMovementMask_User(force, Fs, saveFile, padSec, forceRerun, verifyEachRun)
if nargin < 6 || isempty(verifyEachRun), verifyEachRun = false; end

force = double(force(:));
N = numel(force);
padN = max(1, round(padSec*Fs));

saveDir = fileparts(saveFile);
if ~isempty(saveDir) && ~exist(saveDir,'dir')
    mkdir(saveDir);
end

forceThreshold = [];
loaded = false;
if exist(saveFile,'file') && ~forceRerun
    S = load(saveFile);
    if isfield(S,'forceThreshold') && isfinite(S.forceThreshold)
        forceThreshold = S.forceThreshold;
        loaded = true;
    end
end

if loaded && ~verifyEachRun
    moveMask = conv(double(force > forceThreshold), ones(padN,1), 'same') > 0;
    info.excludedFraction = mean(moveMask);
    info.loadedFromFile = true;
    info.saveFile = saveFile;
    info.padSec = padSec;
    info.padN = padN;
    return
end

accepted = false;
while ~accepted
    plotFs = 20;
    step   = max(1, round(Fs/plotFs));
    tMin   = (0:step:N-1)'/Fs/60;

    h = figure('Color','w','Name','Force threshold selection');
    plot(tMin, force(1:step:end),'k'); hold on
    xlabel('Time (min)'); ylabel('Force (raw units)'); grid on

    if ~isempty(forceThreshold)
        yline(forceThreshold,'r','LineWidth',2);
        title({'Loaded threshold from file (red line)'; 'Accept (y) or redo (n)'});
    else
        fMed = median(force,'omitnan');
        fMAD = 1.4826*median(abs(force - fMed),'omitnan');
        guess = fMed + 4*fMAD;

        forceThreshold = input(sprintf('Enter FORCE threshold (raw units, suggested ~ %.3f): ', guess));
        if isempty(forceThreshold) || ~isfinite(forceThreshold)
            close(h); forceThreshold = []; continue
        end
        yline(forceThreshold,'r','LineWidth',2);
        title('Red line = movement threshold');
    end
    drawnow

    moveMaskTmp = conv(double(force > forceThreshold), ones(padN,1), 'same') > 0;
    fprintf('Excluded fraction (after %.2f s padding): %.2f %%\n', padSec, 100*mean(moveMaskTmp));

    resp = input('Accept this threshold? (y/n): ','s');
    accepted = strcmpi(resp,'y');

    if ~accepted
        forceThreshold = [];
        close(h);
    end
end
close(h);

moveMask = conv(double(force > forceThreshold), ones(padN,1), 'same') > 0;

forceThreshold = double(forceThreshold); %#ok<NASGU>
savedOn = datestr(now); %#ok<NASGU>
save(saveFile,'forceThreshold','savedOn','padSec','Fs');

info.excludedFraction = mean(moveMask);
info.loadedFromFile = loaded;
info.saveFile = saveFile;
info.padSec = padSec;
info.padN = padN;
end
