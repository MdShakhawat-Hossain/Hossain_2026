%% ===============================================================
% Five-minute hemodynamic correction (simple & safe)
% Inputs in workspace:
%   Data.F560 -> CBV
%   Data.F465 -> GFP
%   (optional) Data.F405 -> isosbestic 405 channel
%   Params.DataFs -> sampling rate (Hz)
% Outputs created:
%   Corrected_F465_5min, pred_artifact_5min, win_info (struct)
% Figures only (no saving). GFP is NEVER shifted; only CBV predictor is.
% ===============================================================

assert(isfield(Data,'F560') && isfield(Data,'F465'), 'Need Data.F560 (CBV) and Data.F465 (GFP).');
assert(isfield(Params,'DataFs'), 'Need Params.DataFs (Hz).');

hasISO = isfield(Data,'F405');
CBV_all = Data.F560(:);
GFP_all = Data.F465(:);
if hasISO, ISO_all = Data.F405(:); end

fs  = Params.DataFs;
N   = min([numel(CBV_all), numel(GFP_all), hasISO*numel(hasISO && ~isempty(Data.F405))*1e12 + (~hasISO)*1e12]); % keep CBV/GFP common length
N   = min(N, numel(CBV_all)); N = min(N, numel(GFP_all)); if hasISO, N = min(N, numel(ISO_all)); end
CBV_all = CBV_all(1:N); GFP_all = GFP_all(1:N); if hasISO, ISO_all = ISO_all(1:N); end

%% ---------- Pick a single 5-minute window (max CBV variance) ----------
win_sec = 300; winSamp = max(1, round(win_sec*fs));
if N <= winSamp
    s0 = 1; e0 = N;
else
    step = max(1, round(10*fs)); % check every ~10 s
    best_v = -Inf; s0 = 1;
    for s = 1:step:(N - winSamp + 1)
        v = std(CBV_all(s:s+winSamp-1));
        if v > best_v, best_v = v; s0 = s; end
    end
    e0 = s0 + winSamp - 1;
end
CBV = CBV_all(s0:e0);
GFP = GFP_all(s0:e0);
if hasISO, ISO = ISO_all(s0:e0); end
L = numel(GFP);
t = (0:L-1)'/fs; tmin = t/60;

%% ---------- Find lag inside this 5-min window (±5 s) ----------
x = (CBV - mean(CBV)) / max(std(CBV), eps);
y = (GFP - mean(GFP)) / max(std(GFP), eps);
maxLag = round(5*fs);
[cc, lags] = xcorr(x, y, maxLag, 'coeff');
[~, imax]  = max(cc);
bestLag = lags(imax);
lag_sec = bestLag/fs;
fprintf('5-min window %4.1f–%4.1f min | CBV->GFP lag: %+0.3f s (%d samples)\n', ...
        (s0-1)/(fs*60), (e0-1)/(fs*60), lag_sec, bestLag);

%% ---------- Shift ONLY CBV predictor by lag; never move GFP ----------
CBV_shift = nan(size(CBV));
if bestLag >= 0
    CBV_shift(1+bestLag:end) = CBV(1:end-bestLag);
else
    k = -bestLag;
    CBV_shift(1:end-k) = CBV(1+k:end);
end

%% ---------- Build tiny design matrix (with gentle derivatives) ----------
dwin = max(3, round(0.10*fs));             % ~100 ms for stable derivative
CBV_s = movmean(CBV_shift, dwin, 'omitnan');
dCBV  = [0; diff(CBV_s)] * fs;

if hasISO
    ISO_s = movmean(ISO, dwin, 'omitnan');
    dISO  = [0; diff(ISO_s)] * fs;
end

% Valid rows (due to lag margins)
valid = isfinite(CBV_shift) & isfinite(dCBV) & isfinite(GFP);
if hasISO, valid = valid & isfinite(ISO) & isfinite(dISO); end

if ~any(valid)
    warning('No valid samples in 5-min window after lag shift; returning uncorrected.');
    Corrected_F465_5min = GFP;
    pred_artifact_5min  = zeros(size(GFP));
else
    % Choose columns: if ISO exists, use both; else CBV-only
    if hasISO
        X = [CBV_shift(valid), dCBV(valid), ISO(valid), dISO(valid)];
    else
        X = [CBV_shift(valid), dCBV(valid)];
    end
    yfit = GFP(valid);

    % Standardize columns for stable fit
    mu = mean(X,1); sg = max(std(X,[],1), eps);
    Z  = (X - mu) ./ sg;

    % Robust fit with fallback to OLS if needed
    b = [];
    try
        b = robustfit(Z, yfit);    % [b0; w...]
    catch
        % OLS with intercept
        b = [ones(sum(valid),1), Z] \ yfit;
    end

    % Predict artifact over the whole 5-min window with SAME mu/std
    if hasISO
        Xfull = [CBV_shift, dCBV, ISO, dISO];
    else
        Xfull = [CBV_shift, dCBV];
    end
    Zfull = (Xfull - mu) ./ sg;
    pred  = b(1) + nansum(Zfull .* b(2:end).', 2);
    pred(~isfinite(pred)) = 0;

    pred_artifact_5min  = pred;
    Corrected_F465_5min = GFP - pred_artifact_5min;
end

%% ---------- Plot (single axis, overlay; no saving) ----------
figure('Name','5-min GFP correction','Color','w');
hold on; axis square;
plot(tmin, GFP,                 'Color',[0.3 0.3 0.3], 'LineWidth',1.0);
plot(tmin, Corrected_F465_5min, 'k',                  'LineWidth',1.8);
plot(tmin, pred_artifact_5min,  'k--',                'LineWidth',1.0);
xlabel('Time (min)'); ylabel('\Delta F/F (% change)');
lgd = {'Uncorrected','Corrected','Predicted artifact'};
title(sprintf('5-min window | lag %+.2f s | %s', lag_sec, tern(hasISO,'CBV+dCBV+405+d405','CBV+dCBV')));
legend(lgd, 'Location','best'); grid on;

%% ---------- Outputs ----------
win_info = struct('fs',fs,'start_index',s0,'end_index',e0,'lag_samples',bestLag,'lag_seconds',lag_sec);

function s = tern(c,a,b), if c, s=a; else, s=b; end
