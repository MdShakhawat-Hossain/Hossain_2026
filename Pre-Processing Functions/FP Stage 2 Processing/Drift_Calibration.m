%% PREVIEW: time-varying offset correction p_corr(t)=p(t+dt(t)) using LPF-xcorr anchors
% No saving, no RawData modification.

clc;

analogFs = RawData.notes.analogSamplingRate;   % 20000
tdtFs    = RawData.notes.TDT.DataFs;           % ~1017

forceA = RawData.data.forceSensor(:);          % LV, trimmed
pressT = RawData.data.pressureSensor(:);       % TDT, trimmed

% Resample pressure -> analogFs for lag estimation
pressA = resample(pressT, analogFs, tdtFs);

L = min(numel(forceA), numel(pressA));
forceA = forceA(1:L);
pressA = pressA(1:L);
tA     = (0:L-1).'/analogFs;

%% Tunables
winDur_sec   = 30;      % try 30–60 if needed
step_sec     = 300;     % gives ~10–12 windows over ~3120 s
maxLag_sec   = 8;

lpfOrder     = 3;
lpfCutoff_Hz = 2;       % try 2–5 if needed
useZscore    = true;

% Window quality gates
jitter_sec   = 1.0;     % stability test at t±1s
agree_ms     = 50;      % allow more tolerance than before
keep_rMax_prct      = 20;
keep_peakRatio_prct = 20;

% dt(t) smoothing strength (larger -> smoother)
smoothSpan_sec = 600;   % ~10 minutes smoothing of dt(t)

% Plots
segShow_sec = 8;

%% Derived
winDur_samp = round(winDur_sec*analogFs);
step_samp   = round(step_sec*analogFs);
maxLag      = round(maxLag_sec*analogFs);
jitter_samp = round(jitter_sec*analogFs);
agree_samp  = round((agree_ms/1000)*analogFs);
excl        = round(0.25*analogFs);

centers = (1+winDur_samp) : step_samp : (L-winDur_samp);
nW = numel(centers);

t_mid = nan(nW,1);
lag_s = nan(nW,1);
rMax  = nan(nW,1);
pRat  = nan(nW,1);
stable = false(nW,1);

fprintf('Measuring lag at %d windows...\n', nW);

for ii = 1:nW
    c = centers(ii);
    t_mid(ii) = tA(c);

    c3 = [c-jitter_samp, c, c+jitter_samp];
    lag3 = nan(3,1); r3 = nan(3,1); pr3 = nan(3,1);

    for kk = 1:3
        ck = c3(kk);
        idx = (ck-floor(winDur_samp/2)):(ck+floor(winDur_samp/2));
        if idx(1) < 1 || idx(end) > L, continue; end

        [lagSamp, rMaxTmp, prTmp] = lag_lpf_xcorr(forceA(idx), pressA(idx), analogFs, maxLag, ...
            lpfOrder, lpfCutoff_Hz, useZscore, excl);

        lag3(kk) = lagSamp;
        r3(kk)   = rMaxTmp;
        pr3(kk)  = prTmp;
    end

    if any(isnan(lag3)) || any(isnan(r3)) || any(isnan(pr3))
        continue
    end

    if (max(lag3)-min(lag3)) <= agree_samp
        stable(ii) = true;
        lag_s(ii)  = lag3(2)/analogFs;   % seconds
        rMax(ii)   = r3(2);
        pRat(ii)   = pr3(2);
    end
end

ok = stable & isfinite(lag_s) & isfinite(rMax) & isfinite(pRat);
if nnz(ok) < 4
    error('Too few stable windows. Increase winDur_sec or lpfCutoff_Hz, or loosen agree_ms.');
end

% Adaptive keep thresholds
rThr = prctile(rMax(ok), keep_rMax_prct);
pThr = prctile(pRat(ok), keep_peakRatio_prct);
good = ok & (rMax>=rThr) & (pRat>=pThr);

fprintf('Stable: %d/%d. Kept: %d (rMax>=%.3f, pRat>=%.3f)\n', nnz(ok), nW, nnz(good), rThr, pThr);
if nnz(good) < 4
    error('Too few kept windows. Lower percentiles or increase winDur_sec/cutoff.');
end

%% Build dt(t) from kept windows
% Interpretation: lag from xcorr(force,pressure) tells how much pressure must be time-shifted vs force.
% We will NOT assume sign. We'll solve sign by testing early+late improvement automatically.

tK  = t_mid(good);
dtK = lag_s(good);   % candidate dt(t) in seconds (one sign)

% Smooth dtK vs tK robustly:
% Use robust local regression (rloess) on kept points, then interpolate to full t grid.
dtFit = smooth(tK, dtK, max(3, round(smoothSpan_sec/step_sec)), 'rloess'); % robust smoothing on kept points

% Create dt(t) on full analog time vector using pchip (shape-preserving)
dt_full_pos = interp1(tK, dtFit, tA, 'pchip', 'extrap');
dt_full_neg = -dt_full_pos;

%% Apply both dt signs to TDT pressure and pick which improves BOTH early & late
pressT_corr_pos = timevarying_shift_TDT(pressT, tdtFs, tA, dt_full_pos, analogFs);
pressT_corr_neg = timevarying_shift_TDT(pressT, tdtFs, tA, dt_full_neg, analogFs);

% Evaluate residual lag at two diagnostic windows: earliest kept + latest kept
tEarly = min(tK); tLate = max(tK);

score_pos = eval_twoPoint_residual(forceA, pressT_corr_pos, analogFs, tdtFs, tEarly, tLate, winDur_samp, maxLag, lpfOrder, lpfCutoff_Hz, useZscore, excl);
score_neg = eval_twoPoint_residual(forceA, pressT_corr_neg, analogFs, tdtFs, tEarly, tLate, winDur_samp, maxLag, lpfOrder, lpfCutoff_Hz, useZscore, excl);

if score_neg < score_pos
    pressT_corr = pressT_corr_neg;
    dt_full = dt_full_neg;
    signPick = 'NEG';
else
    pressT_corr = pressT_corr_pos;
    dt_full = dt_full_pos;
    signPick = 'POS';
end

fprintf('Picked dt(t) sign: %s (lower early+late residual)\n', signPick);

% For plotting at analogFs
pressA_corr = resample(pressT_corr, analogFs, tdtFs);
pressA_corr = pressA_corr(1:L);

%% Plot dt(t) and kept points
figure('Color','w'); hold on
plot(tK, dtK*1000, 'ko', 'MarkerFaceColor','k');
plot(tA, dt_full*1000, 'r-', 'LineWidth',2);
xlabel('Time after trim (s)');
ylabel('dt(t) (ms)');
title(sprintf('Time-varying offset dt(t) from kept windows | LPF %.2f Hz | win=%ds', lpfCutoff_Hz, winDur_sec));
axis square
grid on

%% 2x2 overlays (these SHOULD now look closer across the whole hour)
tShow = [0.10, 0.40, 0.70, 0.95] * tA(end);
segHalf = round((segShow_sec/2)*analogFs);

figure('Color','w'); 
for kk = 1:4
    tm = tShow(kk);
    c  = round(tm*analogFs)+1;
    i1 = max(1, c-segHalf);
    i2 = min(L, c+segHalf);

    fseg = forceA(i1:i2);
    useg = pressA(i1:i2);
    cseg = pressA_corr(i1:i2);
    tt   = tA(i1:i2);

    subplot(2,2,kk);
    plot(tt, zscore_local(fseg), 'k'); hold on
    plot(tt, zscore_local(useg), 'g');
    plot(tt, zscore_local(cseg), 'r');
    xlabel('Time (s)'); ylabel('z');
    title(sprintf('t=%.0f s', tm));
    legend('Force','Press U','Press corr','Location','best');
    axis square
end
sgtitle('2x2 preview: time-varying shift correction (no saving)');

%% ---------------- helpers ----------------
function [lagSamp, rMax, peakRatio] = lag_lpf_xcorr(f, p, Fs, maxLag, ord, fc, doZ, excl)
    f = detrend(double(f(:)),'constant');
    p = detrend(double(p(:)),'constant');

    f = lowpass_filtfilt(f, Fs, ord, fc);
    p = lowpass_filtfilt(p, Fs, ord, fc);

    if doZ
        f = zscore_local(f); 
        p = zscore_local(p);
    end

    [r,lags] = xcorr(f, p, maxLag, 'coeff');
    [rMax, ix] = max(r);
    lagSamp = lags(ix);

    mask = true(size(r));
    mask(max(1,ix-excl):min(numel(r),ix+excl)) = false;
    secondMax = max(r(mask));
    peakRatio = rMax / max(secondMax, eps);
end

function y = lowpass_filtfilt(x, Fs, ord, fc)
    Wn = fc/(Fs/2);
    Wn = min(max(Wn, 1e-6), 0.999);
    [b,a] = butter(ord, Wn, 'low');
    y = filtfilt(b,a,x);
end

function z = zscore_local(x)
    x = double(x(:));
    s = std(x);
    if s<=0 || ~isfinite(s)
        z = x*0;
    else
        z = (x-mean(x))/s;
    end
end

function pressT_corr = timevarying_shift_TDT(pressT, tdtFs, tA, dt_full, analogFs)
    % Build corrected TDT signal by evaluating pressT at times (t + dt(t))
    % tA: analog time vector; dt_full: seconds at analog grid
    pressT = double(pressT(:));
    Nt = numel(pressT);
    tT = (0:Nt-1).'/tdtFs;

    % We'll create pressure on analog grid first, then resample back to TDT grid
    % (keeps everything continuous; no padding gaps)
    tqA = tA + dt_full(:);  % desired source time in TDT signal
    pressA_corr = interp1(tT, pressT, tqA, 'linear', 'extrap');

    % Now map back to TDT grid for output
    tOut = tT; % same length as original
    % Evaluate corrected analog-grid pressure at TDT times
    tA2 = (0:numel(pressA_corr)-1).'/analogFs;  %#ok<NASGU>
    pressT_corr = interp1(tA, pressA_corr, tOut, 'linear', 'extrap');
end

function score = eval_twoPoint_residual(forceA, pressT_corr, analogFs, tdtFs, tEarly, tLate, winDur_samp, maxLag, ord, fc, doZ, excl)
    % Lower is better: sum of absolute residual lags at early and late windows
    pressA_corr = resample(pressT_corr, analogFs, tdtFs);
    Lc = min(numel(forceA), numel(pressA_corr));
    forceA = forceA(1:Lc);
    pressA_corr = pressA_corr(1:Lc);

    score = abs(residual_at_t(forceA, pressA_corr, analogFs, tEarly, winDur_samp, maxLag, ord, fc, doZ, excl)) + ...
            abs(residual_at_t(forceA, pressA_corr, analogFs, tLate,  winDur_samp, maxLag, ord, fc, doZ, excl));
end

function lagSec = residual_at_t(forceA, pressA, Fs, tm, winDur_samp, maxLag, ord, fc, doZ, excl)
    c = round(tm*Fs)+1;
    i1 = max(1, c-floor(winDur_samp/2));
    i2 = min(numel(forceA), c+floor(winDur_samp/2));
    idx = i1:i2;

    [lagSamp] = lag_lpf_xcorr(forceA(idx), pressA(idx), Fs, maxLag, ord, fc, doZ, excl);
    lagSec = lagSamp/Fs;
end
