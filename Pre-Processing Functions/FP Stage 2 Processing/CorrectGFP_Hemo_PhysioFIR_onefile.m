function FiberData = CorrectGFP_Hemo_PhysioFIR_onefile(FiberData)
% CorrectGFP_Hemo_PhysioFIR_onefile
% Robust hemodynamic correction for GFP using CBV with REST gating.
% Interactive RAW-pressure threshold (top: raw+±thr, bottom: mask).
% Stable FIR ridge model is fit on band-limited REST data; subtraction on RAW.
%
% Call:
%   FiberData = CorrectGFP_Hemo_PhysioFIR_onefile(FiberData);
%
% Required fields in FiberData:
%   FiberData.ACh.expCorrected.ZScored.F465
%   FiberData.ACh.expCorrected.ZScored.F560
%   FiberData.params.DataFs
%   FiberData.pressureSensor
%
% Writes:
%   FiberData.ACh.hemoCorrected_FIR: gfp_corr, gfp_corr_z, pred_hemo, restMask, kernel, params

%% -------------------- Tunables --------------------
hemo_band_Hz   = [0.02 0.5];   % band for FITTING only (subtraction uses RAW)
lags_sec       = 0:0.25:10;    % FIR lags (sec)
use_dCBV       = false;        % include derivative-of-CBV regressors
ridge_lambdas  = logspace(-4, 3, 20);
num_cv_folds   = 5;
min_train_rows = 200;

% Rest mask params (RAW pressure)
init_percentile = 30;          % initial |pressure| percentile
smooth_mask_sec = 1.0;         % smoothing for mask (s)
mask_logic_thr  = 0.8;         % after smoothing, >thr = rest
min_rest_sec    = 2.0;         % drop rest runs shorter than this (s)
%% --------------------------------------------------

% ------- Pull & align -------
Fs    = FiberData.params.DataFs;
gfp0  = FiberData.ACh.expCorrected.ZScored.F465(:);
cbv0  = FiberData.ACh.expCorrected.ZScored.F560(:);
press = FiberData.pressureSensor(:);

L = min([numel(gfp0), numel(cbv0), numel(press)]);
gfp0  = gfp0(1:L);
cbv0  = cbv0(1:L);
press = press(1:L);
tmin  = (0:L-1)/Fs/60;

% ------- Interactive RAW-pressure threshold (±thr) -------
restMask = pick_rest_threshold_raw(press, Fs, init_percentile, ...
                                   smooth_mask_sec, mask_logic_thr, min_rest_sec);

% ------- Stable band-limited fit (FIR ridge) -------
[gfp_bp, fir_b] = bandpass_stable(gfp0, hemo_band_Hz, Fs);
cbv_bp          = filtfilt(fir_b, 1, cbv0);
if use_dCBV
    dcbv0   = gradient(cbv0) * Fs;
    dcbv_bp = filtfilt(fir_b, 1, dcbv0);
end

lags_samp = round(lags_sec * Fs);
X_cbv = build_lagged(cbv_bp, lags_samp);
if use_dCBV
    X_dcbv = build_lagged(dcbv_bp, lags_samp);
    X = [X_cbv, X_dcbv];
else
    X = X_cbv;
end
Y = gfp_bp;

valid_rows = all(isfinite(X),2) & isfinite(Y);
train_rows = valid_rows & restMask(:);

% Fallbacks to keep enough training rows
if nnz(train_rows) < min_train_rows
    maxLag = max(lags_samp);
    if maxLag >= 1 && maxLag < L
        rest_shift = [false(maxLag,1); restMask(1:end-maxLag)];
        train_rows = valid_rows & rest_shift;
    end
end
if nnz(train_rows) < min_train_rows
    rad = max(1, round(2*Fs)); % ±2 s dilation
    rest_dil = conv(double(restMask), ones(rad*2+1,1), 'same') > 0;
    train_rows = valid_rows & rest_dil;
end
if nnz(train_rows) < min_train_rows
    warning('Few REST samples after fallbacks (%d). Using all valid rows.', nnz(train_rows));
    train_rows = valid_rows;
end

% Z-score on training rows
[Xz, muX, sdX] = zscore_cols(X, train_rows);
[Yz, muY, sdY] = zscore_vec(Y, train_rows);

% Ridge with CV
[w_z, lambda_best, cv_curve] = ridge_cv(Xz(train_rows,:), Yz(train_rows), ridge_lambdas, num_cv_folds);

% Unnormalize weights to original band-limited domain
w_z = w_z(:);
sdX = sdX(:);
w   = (sdY ./ sdX) .* w_z;      % p×1
b0  = muY - dot(muX(:), w);     % scalar intercept

% Split kernels for display
nL    = numel(lags_samp);
w_cbv = w(1:nL);     w_cbv = w_cbv(:);
if use_dCBV
    w_dcbv = w(nL+1:end); w_dcbv = w_dcbv(:);
else
    w_dcbv = [];
end

% ------- Predict hemo component in RAW domain -------
X_cbv_raw = build_lagged(cbv0, lags_samp);
if use_dCBV
    dcbv_raw   = gradient(cbv0) * Fs;
    X_dcbv_raw = build_lagged(dcbv_raw, lags_samp);
    X_raw = [X_cbv_raw, X_dcbv_raw];
else
    X_raw = X_cbv_raw;
end
assert(size(X_raw,2) == numel(w), 'X_raw vs w size mismatch.');

valid_raw = all(isfinite(X_raw),2);
pred_hemo = nan(L,1);
yhat      = X_raw(valid_raw,:) * w;
yhat      = b0 + yhat;
pred_hemo(valid_raw) = yhat;

% Subtract from RAW GFP
gfp_corr = gfp0 - pred_hemo;

% z-score corrected relative to REST
if any(restMask)
    mu_rest = mean(gfp_corr(restMask),'omitnan');
    sd_rest = std(gfp_corr(restMask),'omitnan'); if sd_rest==0 || isnan(sd_rest), sd_rest=1; end
else
    mu_rest = mean(gfp_corr,'omitnan');
    sd_rest = std(gfp_corr,[],'omitnan'); if sd_rest==0 || isnan(sd_rest), sd_rest=1;
end
gfp_corr_z = (gfp_corr - mu_rest) ./ sd_rest;

% ------- Diagnostics -------
figure('Color','w','Position',[80 80 1200 900]);
subplot(4,1,1);
plot(tmin, gfp0, 'g'); hold on; plot(tmin, cbv0, 'r');
ylabel('z'); title('Raw GFP & CBV'); legend({'GFP','CBV'}); box off

subplot(4,1,2);
plot(tmin, pred_hemo, 'k'); ylabel('z'); title('Predicted hemodynamic component (FIR ridge)'); box off

subplot(4,1,3);
plot(tmin, gfp0 - mean(gfp0(restMask),'omitnan'), 'g'); hold on
plot(tmin, gfp_corr, 'Color',[0 0.6 0]);
ylabel('z'); title('Raw GFP (demeaned REST) vs Corrected'); 
legend({'GFP raw (demeaned REST)','Corrected'}); box off

subplot(4,1,4);
plot(tmin, gfp_corr_z, 'Color',[0 0.6 0]); hold on
plot(tmin, double(restMask) * max(gfp_corr_z)*0.9, 'k');
xlabel('time (min)'); ylabel('z'); 
title('Corrected (z on REST) + Rest overlay'); 
legend({'Corrected (z-REST)','Rest mask scaled'}); box off

% CV curve (optional)
figure('Color','w','Position',[80 80 750 400]);
semilogx(ridge_lambdas, cv_curve, '-o','LineWidth',1.5); grid on; box off
xlabel('\lambda'); ylabel('CV MSE (REST)');
title('Ridge CV curve (lower is better)');

% REST goodness-of-fit (band-limited domain)
Yhat_bp = b0 + X * w;
R2 = 1 - nansum((Y(train_rows) - Yhat_bp(train_rows)).^2) / nansum((Y(train_rows) - nanmean(Y(train_rows))).^2);
fprintf('[FIR] REST band-limited R^2 = %.3f (lambda=%.3g)\n', R2, lambda_best);

% ------- Save back to FiberData -------
FiberData.ACh.hemoCorrected_FIR = struct( ...
    'method','rest_bandlimited_FIR_ridge', ...
    'gfp_corr', gfp_corr, ...
    'gfp_corr_z', gfp_corr_z, ...
    'pred_hemo', pred_hemo, ...
    'restMask', logical(restMask), ...
    'kernel', struct('lags_sec', lags_sec, 'w_cbv', w_cbv, 'w_dcbv', w_dcbv, 'lambda', lambda_best), ...
    'params', struct( ...
        'hemo_band_Hz', hemo_band_Hz, ...
        'use_dCBV', use_dCBV, ...
        'ridge_lambdas', ridge_lambdas, ...
        'num_cv_folds', num_cv_folds, ...
        'press_metric', 'raw_abs', ...
        'press_init_percentile', init_percentile, ...
        'smooth_mask_sec', smooth_mask_sec, ...
        'mask_logic_thr', mask_logic_thr, ...
        'min_rest_sec', min_rest_sec, ...
        'Fs', Fs, ...
        'notes', 'One-function: RAW-pressure threshold; stable FIR; RAW-domain subtraction'));

disp('[CorrectGFP_Hemo_PhysioFIR_onefile] Done.');
end
end
% ======================= Local subfunctions =======================
function restMask = pick_rest_threshold_raw(press, Fs, init_pct, smooth_sec, logic_thr, min_rest_sec)
    % RAW pressure thresholding using |press| < thr (interactive).
    tmin = (0:numel(press)-1)/Fs/60;
    thr = prctile(abs(press), init_pct);
    accepted = false;
    while ~accepted
        rest0 = abs(press) < thr;
        % Smooth & logic
        win_sm = max(1, round(Fs*smooth_sec));
        rest_sm = movmean(double(rest0), win_sm);
        restMask = rest_sm > logic_thr;
        % Drop short runs
        min_len = max(1, round(Fs*min_rest_sec));
        restMask = drop_short_runs(restMask, min_len);

        % Plot 2x1
        figure('Color','w','Position',[100 100 1200 600]);
        subplot(2,1,1);
        plot(tmin, press, 'k'); hold on
        yline(+thr, 'r--','LineWidth',1.5);
        yline(-thr, 'r--','LineWidth',1.5);
        xlabel('time (min)'); ylabel('pressure'); 
        title(sprintf('RAW pressure with ±threshold (thr=%.4g, init pct=%d)', thr, init_pct)); box off

        subplot(2,1,2);
        plot(tmin, double(restMask), 'LineWidth',1.2); ylim([-0.1 1.1]);
        xlabel('time (min)'); ylabel('restMask (1=rest)'); title('Thresholded binary rest mask'); box off
        drawnow;

        resp = input('Accept this RAW-pressure threshold? [y/N] (or enter ABS numeric): ', 's');
        if isempty(resp), resp = 'N'; end
        if any(strcmpi(resp, {'y','yes'}))
            accepted = true;
        else
            val = str2double(resp);
            if ~isnan(val)
                thr = val;
            else
                val2 = input('Enter ABS threshold for |pressure|: ');
                if ~isempty(val2) && isscalar(val2) && isfinite(val2)
                    thr = val2;
                else
                    fprintf('Invalid input; keeping previous threshold %.6g.\n', thr);
                end
            end
        end
        close(gcf); % tidy up
    end
end

function [y_bp, b] = bandpass_stable(y, band, Fs)
    % Stable zero-phase FIR bandpass (Hamming window).
    y = y(:);
    lo = max(band(1), 0.005);        % avoid DC
    hi = min(band(2), (Fs/2)*0.95);  % avoid Nyquist
    if hi <= lo
        hi = max(lo*2, 0.05); lo = hi/2;
    end
    Wn = [lo hi] / (Fs/2);
    trans = max(0.01, 0.25*(Wn(2)-Wn(1))); % normalized transition
    ord = min(max(ceil(3/trans), 101), max(1001, floor(numel(y)/3)*2-1));
    if mod(ord,2)==0, ord = ord+1; end
    b = fir1(ord, Wn, 'bandpass', hamming(ord+1));
    y_bp = filtfilt(b, 1, y);
end

function X = build_lagged(x, lags_samp)
    x = x(:); N = numel(x);
    nL = numel(lags_samp);
    X = nan(N, nL);
    for i = 1:nL
        lag = lags_samp(i);
        if lag >= 0
            X((lag+1):end, i) = x(1:end-lag);
        else
            lagp = -lag;
            X(1:end-lagp, i) = x((lagp+1):end);
        end
    end
end

function [Xz, mu, sd] = zscore_cols(X, rows)
    mu = mean(X(rows,:), 1, 'omitnan');
    sd = std(X(rows,:), 0, 1, 'omitnan'); 
    sd(sd==0 | isnan(sd)) = 1;
    Xz = (X - mu) ./ sd;
end

function [Yz, mu, sd] = zscore_vec(Y, rows)
    mu = mean(Y(rows), 'omitnan');
    sd = std(Y(rows), 0, 'omitnan'); 
    if sd==0 || isnan(sd), sd = 1; end
    Yz = (Y - mu) ./ sd;
end

function [w, best_lambda, cv_mse] = ridge_cv(X, y, lambdas, K)
    % Ridge regression with contiguous K-fold CV (in z-scored space).
    good = all(isfinite([X y]),2);
    Xg = X(good,:); yg = y(good);
    Ng = numel(yg);
    K = max(2, min(K, max(2, floor(Ng/10)))); % keep folds sane
    edges = round(linspace(0, Ng, K+1));
    cv_mse = zeros(size(lambdas));
    for li = 1:numel(lambdas)
        lam = lambdas(li);
        se = zeros(K,1);
        for k = 1:K
            te_idx = (edges(k)+1):edges(k+1);
            tr_idx = setdiff(1:Ng, te_idx);
            Xt = Xg(tr_idx,:); yt = yg(tr_idx);
            Xv = Xg(te_idx,:);  yv = yg(te_idx);
            wk = (Xt.'*Xt + lam*eye(size(Xt,2))) \ (Xt.'*yt);
            yvp = Xv*wk;
            se(k) = mean((yv - yvp).^2, 'omitnan');
        end
        cv_mse(li) = mean(se);
    end
    [~, iBest] = min(cv_mse);
    best_lambda = lambdas(iBest);
    w = (Xg.'*Xg + best_lambda*eye(size(Xg,2))) \ (Xg.'*yg);
end
function mask_out = drop_short_runs(mask_in, min_len)
    % Remove contiguous TRUE runs shorter than min_len samples.
    mask_in = logical(mask_in(:));
    [s,e] = contiguous_runs(mask_in);
    mask_out = mask_in;
    for k = 1:numel(s)
        if (e(k) - s(k) + 1) < min_len
            mask_out(s(k):e(k)) = false;
        end
    end
end

function [s,e] = contiguous_runs(mask)
    % Start/end indices of contiguous TRUE runs in a logical vector.
    mask = logical(mask(:));
    d = diff([false; mask; false]);
    s = find(d == 1);
    e = find(d == -1) - 1;
end
