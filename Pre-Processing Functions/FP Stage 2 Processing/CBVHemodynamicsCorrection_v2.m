function [CorrectSlope, CorrectInt, bestLagSec, Diagnostics, Corrected_F465] = CBVHemodynamicsCorrection_v2(Data, ForceT, Params, ScoringType, Channel)
% CBVHemodynamicsCorrection_Full
%
% Hemodynamic (CBV/560) contamination correction for 465 (GFP/GRAB/etc).
% Built for your pipeline:
%   - Inputs are %dFF0 or z-scored (either is fine)
%   - Uses your cached force-threshold movement mask convention:
%       ../Figures/Corrections/<Params.savepath>_ForceThreshold.mat
%   - Adaptive trimming via quantiles (no fixed BinEdges)
%   - Robust regression options + optional lag search
%   - Adds binned-median overlay so you can see if fit matches the central tendency
%   - Saves diagnostics PNGs in ../Figures/Corrections/
%
% INPUTS
%   Data.F560     [N x 1] CBV proxy (560)
%   Data.F465     [N x 1] signal to correct (465)
%   ForceT        [N x 1] force sensor (trimmed to same N) OR [] to skip movement masking
%   Params        must include: Params.DataFs, Params.savepath
%   ScoringType   e.g. 'Percent' or 'Z'
%   Channel       e.g. 'LH' or 'RH'
%
% OUTPUTS
%   CorrectSlope, CorrectInt : best model parameters
%   bestLagSec               : chosen lag (sec). 0 if lag search disabled
%   Diagnostics              : struct w/ details
%   Corrected_F465            : corrected 465 vector
%
% NOTES
%   Default behavior is geared for your case:
%     - Prefer NO-INTERCEPT (since %dFF0 or z are ~0-mean), but will optionally compare
%     - Movement mask ON if ForceT provided
%     - Lag search OFF by default (enable if you want)
%
% To enable lag search (recommended only if diagnostics suggest it):
%   Params.hemoCorr.useLagSearch = true;
%   Params.hemoCorr.lagRangeSec  = 1.0;
%   Params.hemoCorr.lagStepSec   = 0.1;

Fs = Params.DataFs;

%% ------------------------------------------------------------
% 0) Defaults
%% ------------------------------------------------------------
if ~isfield(Params,'forceMask'); Params.forceMask = struct(); end
if ~isfield(Params.forceMask,'padSec');        Params.forceMask.padSec = 2.0; end
if ~isfield(Params.forceMask,'forceRerun');    Params.forceMask.forceRerun = false; end
if ~isfield(Params.forceMask,'verifyEachRun'); Params.forceMask.verifyEachRun = false; end

if ~isfield(Params,'hemoCorr'); Params.hemoCorr = struct(); end
hc = Params.hemoCorr;

% Adaptive trimming on x
if ~isfield(hc,'trimLoPct'); hc.trimLoPct = 5; end
if ~isfield(hc,'trimHiPct'); hc.trimHiPct = 95; end

% Model options
if ~isfield(hc,'preferNoIntercept'); hc.preferNoIntercept = true; end
if ~isfield(hc,'alsoTryWithIntercept'); hc.alsoTryWithIntercept = true; end % compare and choose best by test score
if ~isfield(hc,'robust'); hc.robust = true; end

% Lag search
if ~isfield(hc,'useLagSearch'); hc.useLagSearch = false; end
if ~isfield(hc,'lagRangeSec');  hc.lagRangeSec  = 1.0; end
if ~isfield(hc,'lagStepSec');   hc.lagStepSec   = 0.1; end

% Train/test split
if ~isfield(hc,'trainFrac'); hc.trainFrac = 0.5; end
if ~isfield(hc,'minFitN');   hc.minFitN   = 2000; end

% Diagnostics
if ~isfield(hc,'slideCorrWinSec'); hc.slideCorrWinSec = 30; end
if ~isfield(hc,'binMedianNBins');  hc.binMedianNBins  = 30; end
if ~isfield(hc,'minPerBin');       hc.minPerBin       = 200; end

Params.hemoCorr = hc; %#ok<NASGU>

%% ------------------------------------------------------------
% 1) Prepare data vectors
%% ------------------------------------------------------------
xFull = double(Data.F560(:));
yFull = double(Data.F465(:));
N = numel(xFull);
if numel(yFull) ~= N
    error('Data.F560 and Data.F465 must have the same length.');
end
tMin = (0:N-1)'/Fs/60;

Diagnostics = struct();
Diagnostics.N = N;

finiteMask = isfinite(xFull) & isfinite(yFull);

%% ------------------------------------------------------------
% 2) Movement mask via cached force threshold (if ForceT provided)
%% ------------------------------------------------------------
saveStem = char(string(Params.savepath));
saveStem = strrep(saveStem,' ',''); % remove spaces
corrDir  = '../Figures/Corrections/';
thrFile  = fullfile(corrDir, [saveStem '_ForceThreshold.mat']);

moveMask = false(N,1);
forceThreshold = NaN;
forceInfo = struct('excludedFraction',0,'loadedFromFile',false);
usedForce = false;

if nargin >= 2 && ~isempty(ForceT)
    ForceT = double(ForceT(:));
    if numel(ForceT) ~= N
        error('ForceT length (%d) must match Data.F560/F465 length (%d).', numel(ForceT), N);
    end
    usedForce = true;
    [moveMask, forceThreshold, forceInfo] = BuildForceMovementMask_User( ...
        ForceT, Fs, thrFile, ...
        Params.forceMask.padSec, Params.forceMask.forceRerun, Params.forceMask.verifyEachRun);
end

Diagnostics.usedForce = usedForce;
Diagnostics.forceThresholdFile = thrFile;
Diagnostics.forceThreshold = forceThreshold;
Diagnostics.forceExcludedFrac = forceInfo.excludedFraction;

%% ------------------------------------------------------------
% 3) Adaptive trimming on x (quantiles), applied on good samples
%% ------------------------------------------------------------
goodBase = finiteMask & ~moveMask;
if nnz(goodBase) < hc.minFitN
    error('Not enough samples after finite+movement masking to fit hemo correction.');
end

xGood = xFull(goodBase);
lo = prctile(xGood, hc.trimLoPct);
hi = prctile(xGood, hc.trimHiPct);

trimMask = (xFull >= lo) & (xFull <= hi);
fitMaskAll = goodBase & trimMask;

Diagnostics.trimLoPct = hc.trimLoPct;
Diagnostics.trimHiPct = hc.trimHiPct;
Diagnostics.trimLoVal = lo;
Diagnostics.trimHiVal = hi;
Diagnostics.fitMaskFrac = mean(fitMaskAll);

if nnz(fitMaskAll) < hc.minFitN
    error('Not enough samples after quantile trimming to fit hemo correction.');
end

%% ------------------------------------------------------------
% 4) Train/test split on fitMaskAll
%% ------------------------------------------------------------
idxFit = find(fitMaskAll);
nFit = numel(idxFit);
nTrain = max(1, floor(hc.trainFrac * nFit));
idxTrain = idxFit(1:nTrain);
idxTest  = idxFit(nTrain+1:end);

% Fallback if test is too small
if numel(idxTest) < 200
    idxTrain = idxFit(1:2:end);
    idxTest  = idxFit(2:2:end);
end

Diagnostics.nFit = nFit;
Diagnostics.nTrain = numel(idxTrain);
Diagnostics.nTest = numel(idxTest);

%% ------------------------------------------------------------
% 5) Lag list
%% ------------------------------------------------------------
if ~hc.useLagSearch
    lagList = 0;
else
    lagList = -hc.lagRangeSec : hc.lagStepSec : hc.lagRangeSec;
end

%% ------------------------------------------------------------
% 6) Model selection (lag + intercept choice) by test score
%% ------------------------------------------------------------
best = struct('score',Inf,'lagSec',0,'modelName','','slope',NaN,'int',NaN,'mdl',[]);

allTrials = struct('lagSec',{},'modelName',{},'score',{},'slope',{},'intercept',{}, ...
                   'corrTestBefore',{},'corrTestAfter',{});
trialK = 0;

for lagSec = lagList
    lagSamp = round(lagSec * Fs);
    xLag = shift_with_nan(xFull, lagSamp);

    finiteLag = isfinite(xLag) & isfinite(yFull);
    fitMaskLag = fitMaskAll & finiteLag;

    idxTrainLag = idxTrain(isfinite(xLag(idxTrain)));
    idxTestLag  = idxTest(isfinite(xLag(idxTest)));

    if numel(idxTrainLag) < 500 || numel(idxTestLag) < 200
        idxFitLag = find(fitMaskLag);
        if numel(idxFitLag) < hc.minFitN
            continue
        end
        idxTrainLag = idxFitLag(1:2:end);
        idxTestLag  = idxFitLag(2:2:end);
        if numel(idxTrainLag) < 500 || numel(idxTestLag) < 200
            continue
        end
    end

    % ----- Candidate set: no-intercept (preferred)
    if hc.preferNoIntercept
        trialK = trialK + 1;
        [score, slope, intcpt, mdl, cTb, cTa] = fit_and_score(xLag, yFull, idxTrainLag, idxTestLag, false, hc.robust);
        allTrials(trialK) = pack_trial(lagSec, 'noIntercept', score, slope, intcpt, cTb, cTa); %#ok<AGROW>
        if score < best.score
            best = update_best(best, score, lagSec, 'noIntercept', slope, intcpt, mdl);
        end
    end

    % ----- Candidate set: with-intercept (optional compare)
    if hc.alsoTryWithIntercept
        trialK = trialK + 1;
        [score, slope, intcpt, mdl, cTb, cTa] = fit_and_score(xLag, yFull, idxTrainLag, idxTestLag, true, hc.robust);
        allTrials(trialK) = pack_trial(lagSec, 'withIntercept', score, slope, intcpt, cTb, cTa); %#ok<AGROW>
        if score < best.score
            best = update_best(best, score, lagSec, 'withIntercept', slope, intcpt, mdl);
        end
    end
end

if ~isfinite(best.score)
    error('No valid hemo-correction model could be fit (check masking/lag settings).');
end

CorrectSlope = best.slope;
CorrectInt   = best.int;
bestLagSec   = best.lagSec;

Diagnostics.selectedModel = best.modelName;
Diagnostics.selectedLagSec = bestLagSec;
Diagnostics.selectedScore = best.score;
Diagnostics.trials = allTrials;

%% ------------------------------------------------------------
% 7) Apply correction
%% ------------------------------------------------------------
xUsed = shift_with_nan(xFull, round(bestLagSec*Fs));
pred = CorrectInt + CorrectSlope .* xUsed;
Corrected_F465 = yFull - pred;

Diagnostics.corr_before_full = corr_safe(xFull, yFull);
Diagnostics.corr_after_full  = corr_safe(xFull, Corrected_F465);
Diagnostics.corr_before_fit  = corr_safe(xFull(fitMaskAll), yFull(fitMaskAll));
Diagnostics.corr_after_fit   = corr_safe(xFull(fitMaskAll), Corrected_F465(fitMaskAll));

%% ------------------------------------------------------------
% 8) Diagnostics plot (density + fit + binned medians)
%% ------------------------------------------------------------
if ~exist(corrDir,'dir'), mkdir(corrDir); end

fig = figure('Color','w');
fig.WindowState = 'minimized';

% ---- Panel 1: BEFORE density + fit + binned medians/means
subplot(3,2,1);
histogram2(xFull(fitMaskAll), yFull(fitMaskAll), 'DisplayStyle','tile','ShowEmptyBins','off');
axis xy
xlabel('\Delta CBV (560)'); ylabel('\Delta 465');
title('Fit data density (before)');
hold on

xLine = linspace(prctile(xFull(fitMaskAll),1), prctile(xFull(fitMaskAll),99), 200);
yLine = CorrectInt + CorrectSlope .* xLine;
plot(xLine, yLine, 'k', 'LineWidth', 2);

% Binned median overlay (white) + mean overlay (cyan)
nbins = hc.binMedianNBins;
minPerBin = hc.minPerBin;

xFit = xFull(fitMaskAll);
yFit = yFull(fitMaskAll);
edges = linspace(prctile(xFit,1), prctile(xFit,99), nbins+1);
xc = 0.5*(edges(1:end-1) + edges(2:end));
yMed = nan(size(xc));
yMean = nan(size(xc));
nBin = zeros(size(xc));

for b = 1:nbins
    inb = xFit >= edges(b) & xFit < edges(b+1);
    nBin(b) = nnz(inb);
    if nBin(b) >= minPerBin
        yMed(b)  = median(yFit(inb),'omitnan');
        yMean(b) = mean(yFit(inb),'omitnan');
    end
end
plot(xc, yMed,  'w.', 'MarkerSize', 14);
plot(xc, yMean, 'c.', 'MarkerSize', 10);

axis square
% ---- Panel 2: AFTER density (x vs corrected)
subplot(3,2,2);
histogram2(xFull(fitMaskAll), Corrected_F465(fitMaskAll), 'DisplayStyle','tile','ShowEmptyBins','off');
axis xy
xlabel('\Delta CBV (560)'); ylabel('Corrected 465');
title('Fit data density (after)');
axis square
% ---- Panel 3: 465 raw vs corrected (time)
ds = max(1, round(Fs/5)); % ~5 Hz display
subplot(3,2,3);
plot(tMin(1:ds:end), yFull(1:ds:end)); hold on
plot(tMin(1:ds:end), Corrected_F465(1:ds:end));
legend('465 raw','465 corrected'); legend boxoff
xlabel('Time (min)'); ylabel('\DeltaF/F (or z)');
title('Time series (465)');
axis square
% ---- Panel 4: 560 (time)
subplot(3,2,4);
plot(tMin(1:ds:end), xFull(1:ds:end));
xlabel('Time (min)'); ylabel('\Delta CBV (560)');
title('Time series (560)');

% ---- Panel 5: sliding corr before/after
winN = max(50, round(hc.slideCorrWinSec * Fs));
[cBefore, cAfter, tC] = sliding_corr(xFull, yFull, Corrected_F465, winN, Fs);

subplot(3,2,5);
plot(tC/60, cBefore); hold on
plot(tC/60, cAfter);
legend('corr(560,465)','corr(560,465corr)'); legend boxoff
xlabel('Time (min)'); ylabel('Sliding corr');
title(sprintf('Sliding corr (win=%gs)', hc.slideCorrWinSec));
ylim([-1 1]); grid on
axis square

% ---- Panel 6: text summary
subplot(3,2,6); axis off
txt = {
    sprintf('Model: %s', Diagnostics.selectedModel)
    sprintf('Lag: %.3f s', Diagnostics.selectedLagSec)
    sprintf('Slope: %.6g', CorrectSlope)
    sprintf('Intercept: %.6g', CorrectInt)
    sprintf('Trim: %g-%g%% (lo=%.4g, hi=%.4g)', hc.trimLoPct, hc.trimHiPct, lo, hi)
    sprintf('Force used: %d (excluded %.2f%%)', Diagnostics.usedForce, 100*Diagnostics.forceExcludedFrac)
    sprintf('Corr full: before %.3f, after %.3f', Diagnostics.corr_before_full, Diagnostics.corr_after_full)
    sprintf('Corr fit:  before %.3f, after %.3f', Diagnostics.corr_before_fit, Diagnostics.corr_after_fit)
    sprintf('Binned overlay: med=white, mean=cyan (min/bin=%d)', minPerBin)
    };
text(0, 1, txt, 'VerticalAlignment','top', 'FontName','Consolas');

outPng = fullfile(corrDir, [saveStem ScoringType '_' Channel '_465vs560_HemoCorr.png']);
saveas(fig, outPng, 'png');
% close(fig);

% Optional time check plot (simple)
PlotCheck = figure('Color','w');
PlotCheck.WindowState = 'minimized';
plot(tMin, yFull); hold on
plot(tMin, Corrected_F465);
legend('465 raw','465 corrected'); legend boxoff
xlabel('Time (min)'); ylabel('\DeltaF/F (or z)');
title('Corrected 465 signal');
outPng2 = fullfile(corrDir, [saveStem ScoringType '_' Channel '_465_TimeCheck.png']);
saveas(PlotCheck, outPng2, 'png');
% close(PlotCheck);

end

%% ======================= local helpers =======================

function [score, slope, intcpt, mdl, corrTestBefore, corrTestAfter] = fit_and_score(x, y, idxTrain, idxTest, useIntercept, useRobust)
xTr = x(idxTrain); yTr = y(idxTrain);
xTe = x(idxTest);  yTe = y(idxTest);

mTr = isfinite(xTr) & isfinite(yTr);
mTe = isfinite(xTe) & isfinite(yTe);
xTr = xTr(mTr); yTr = yTr(mTr);
xTe = xTe(mTe); yTe = yTe(mTe);

if numel(xTr) < 200 || numel(xTe) < 200
    score = Inf; slope = NaN; intcpt = NaN; mdl = [];
    corrTestBefore = NaN; corrTestAfter = NaN;
    return
end

corrTestBefore = corr_safe(xTe, yTe);

tblTr = table(xTr, yTr, 'VariableNames', {'x','y'});

if useIntercept
    if useRobust
        mdl = fitlm(tblTr, 'y ~ x', 'RobustOpts','on');
    else
        mdl = fitlm(tblTr, 'y ~ x');
    end
    intcpt = mdl.Coefficients.Estimate(1);
    slope  = mdl.Coefficients.Estimate(2);
else
    if useRobust
        mdl = fitlm(tblTr, 'y ~ x - 1', 'RobustOpts','on');
    else
        mdl = fitlm(tblTr, 'y ~ x - 1');
    end
    intcpt = 0;
    slope  = mdl.Coefficients.Estimate(1);
end

yHat = intcpt + slope .* xTe;

% correlation after correction (on test set)
yCorrTe = yTe - yHat;
corrTestAfter = corr_safe(xTe, yCorrTe);

% Score: normalized MSE on test (smaller is better)
den = var(yTe, 1);
if den <= 0 || ~isfinite(den), den = 1; end
score = mean((yTe - yHat).^2) / den;
end

function s = corr_safe(a,b)
a = double(a(:)); b = double(b(:));
m = isfinite(a) & isfinite(b);
if nnz(m) < 10, s = NaN; return; end
s = corr(a(m), b(m));
end

function xShift = shift_with_nan(x, shiftSamp)
% xShift(t) = x(t - shiftSamp)
x = double(x(:));
N = numel(x);
xShift = nan(N,1);
if shiftSamp == 0
    xShift = x;
elseif shiftSamp > 0
    xShift((shiftSamp+1):end) = x(1:(end-shiftSamp));
else
    k = -shiftSamp;
    xShift(1:(end-k)) = x((k+1):end);
end
end

function [cBefore, cAfter, tC] = sliding_corr(x, y, yCorr, winN, Fs)
x = double(x(:)); y = double(y(:)); yCorr = double(yCorr(:));
N = numel(x);
step = max(1, round(winN/5));
centers = (1+floor(winN/2)) : step : (N-floor(winN/2));
cBefore = nan(numel(centers),1);
cAfter  = nan(numel(centers),1);
for i = 1:numel(centers)
    c = centers(i);
    idx = (c-floor(winN/2)):(c+ceil(winN/2)-1);
    idx = idx(idx>=1 & idx<=N);
    cBefore(i) = corr_safe(x(idx), y(idx));
    cAfter(i)  = corr_safe(x(idx), yCorr(idx));
end
tC = (centers(:)-1)/Fs;
end

function trial = pack_trial(lagSec, modelName, score, slope, intcpt, corrTb, corrTa)
trial = struct();
trial.lagSec = lagSec;
trial.modelName = modelName;
trial.score = score;
trial.slope = slope;
trial.intercept = intcpt;
trial.corrTestBefore = corrTb;
trial.corrTestAfter  = corrTa;
end

function best = update_best(best, score, lagSec, modelName, slope, intcpt, mdl)
best.score = score;
best.lagSec = lagSec;
best.modelName = modelName;
best.slope = slope;
best.int = intcpt;
best.mdl = mdl;
end

function [moveMask, forceThreshold, info] = BuildForceMovementMask_User(force, Fs, saveFile, padSec, forceRerun, verifyEachRun)
% BuildForceMovementMask_User
% - loads saved threshold from saveFile if exists and not forceRerun
% - if loaded and ~verifyEachRun: no prompt
% - otherwise, plot + user accept loop
% - ALWAYS saves accepted threshold to saveFile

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
