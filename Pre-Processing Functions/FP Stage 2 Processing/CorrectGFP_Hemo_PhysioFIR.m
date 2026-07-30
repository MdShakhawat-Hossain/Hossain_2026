%% Run_HemoCorrection_ScriptOnly
% Script-only implementation: NO local functions, just run it.
% Uses FiberData in your workspace and (optionally) an existing restMask.
% If restMask doesn't exist or is the wrong size, you'll get the interactive
% RAW-pressure threshold picker (top: raw pressure + ±thr; bottom: mask).

%% ---------------- Tunables ----------------
hemo_band_Hz   = [0.02 0.5];   % band for FITTING ONLY (subtraction uses RAW)
lags_sec       = 0:0.25:10;    % FIR lags (sec)
use_dCBV       = false;        % add derivative-of-CBV predictors
ridge_lambdas  = logspace(-4,3,20);
num_cv_folds   = 5;            % contiguous-fold CV
min_train_rows = 200;          % minimum training samples
init_percentile = 30;          % starting |pressure| percentile for threshold
smooth_mask_sec = 1.0;         % smooth mask window (s)
mask_logic_thr  = 0.8;         % after smoothing, >thr => rest
min_rest_sec    = 2.0;         % drop rest runs < this (s)
%% ------------------------------------------

% ---------- Pull & align signals ----------
Fs    = FiberData.params.DataFs;
gfp0  = FiberData.ACh.expCorrected.ZScored.F465(:);
cbv0  = FiberData.ACh.expCorrected.ZScored.F560(:);
press = FiberData.pressureSensor(:);

L = min([numel(gfp0), numel(cbv0), numel(press)]);
gfp0  = gfp0(1:L);
cbv0  = cbv0(1:L);
press = press(1:L);
tmin  = (0:L-1)/Fs/60;

fprintf('Data length: %d samples (%.1f min at %.1f Hz)\n', L, L/Fs/60, Fs);

% ---------- REST mask (use existing or pick interactively) ----------
use_existing_rest = (exist('restMask','var')==1) && islogical(restMask) && numel(restMask)==L;
if use_existing_rest
    restMask = restMask(:);
    fprintf('Using existing restMask from workspace.\n');
else
    fprintf('No usable restMask found. Launching RAW-pressure threshold picker…\n');
    thr = prctile(abs(press), init_percentile);
    accepted = false;
    while ~accepted
        % Base mask by threshold on |press|
        rest0 = abs(press) < thr;
        % Smooth mask by moving mean
        win_sm = max(1, round(Fs*smooth_mask_sec));
        rest_sm = movmean(double(rest0), win_sm);
        restMask = rest_sm > mask_logic_thr;
        % Drop short TRUE runs (inline, no functions)
        min_len = max(1, round(Fs*min_rest_sec));
        d = diff([false; restMask; false]);
        s = find(d==1); e = find(d==-1)-1;
        for k=1:numel(s)
            if (e(k)-s(k)+1) < min_len
                restMask(s(k):e(k)) = false;
            end
        end

        % Plots (2×1)
        figure('Color','w','Position',[100 100 1200 600]);
        subplot(2,1,1);
        plot(tmin, press, 'k'); hold on
        yline(+thr,'r--','LineWidth',1.5);
        yline(-thr,'r--','LineWidth',1.5);
        xlabel('time (min)'); ylabel('pressure');
        title(sprintf('RAW pressure with ±threshold (thr=%.4g, init pct=%d)', thr, init_percentile));
        box off

        subplot(2,1,2);
        plot(tmin, double(restMask), 'LineWidth',1.2);
        ylim([-0.1 1.1]); xlabel('time (min)'); ylabel('restMask (1=rest)');
        title('Thresholded binary rest mask'); box off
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
                val2 = input('Enter ABS threshold for |pressure| (same units as pressure): ');
                if ~isempty(val2) && isscalar(val2) && isfinite(val2)
                    thr = val2;
                else
                    fprintf('Invalid input; keeping previous threshold %.6g.\n', thr);
                end
            end
        end
        close(gcf);
    end
    assignin('base','restMask',restMask); % drop into workspace for reuse
    fprintf('restMask accepted. nnz(restMask) = %d (%.1f%% of samples)\n', nnz(restMask), 100*nnz(restMask)/L);
end

% ---------- Stable band-limited FIT (FIR ridge) ----------
% FIR bandpass design (Hamming), zero-phase via filtfilt.
lo = max(hemo_band_Hz(1), 0.005);
hi = min(hemo_band_Hz(2), 0.95*(Fs/2));
if hi <= lo
    hi = max(lo*2, 0.05); lo = hi/2;
end
Wn = [lo hi]/(Fs/2);
trans = max(0.01, 0.25*(Wn(2)-Wn(1)));
ord = min(max(ceil(3/trans),101), max(1001, floor(L/3)*2-1));
if mod(ord,2)==0, ord = ord+1; end
fir_b = fir1(ord, Wn, 'bandpass', hamming(ord+1));

gfp_bp = filtfilt(fir_b,1,gfp0);
cbv_bp = filtfilt(fir_b,1,cbv0);
if use_dCBV
    dcbv0  = gradient(cbv0)*Fs;
    dcbv_bp = filtfilt(fir_b,1,dcbv0);
end

% Build lagged design
lags_samp = round(lags_sec*Fs);
nL = numel(lags_samp);
X_cbv = nan(L, nL);
for i=1:nL
    lag = lags_samp(i);
    if lag>=0
        X_cbv((lag+1):end,i) = cbv_bp(1:end-lag);
    else
        lagp = -lag;
        X_cbv(1:end-lagp,i) = cbv_bp((lagp+1):end);
    end
end
if use_dCBV
    X_dcbv = nan(L, nL);
    for i=1:nL
        lag = lags_samp(i);
        if lag>=0
            X_dcbv((lag+1):end,i) = dcbv_bp(1:end-lag);
        else
            lagp = -lag;
            X_dcbv(1:end-lagp,i) = dcbv_bp((lagp+1):end);
        end
    end
    X = [X_cbv, X_dcbv];
else
    X = X_cbv;
end
Y = gfp_bp;

valid_rows = all(isfinite(X),2) & isfinite(Y);
train_rows = valid_rows & restMask(:);

% Fallbacks for tiny training sets
if nnz(train_rows) < min_train_rows
    maxLag = max(lags_samp);
    if maxLag>=1 && maxLag<L
        rest_shift = [false(maxLag,1); restMask(1:end-maxLag)];
        train_rows = valid_rows & rest_shift;
    end
end
if nnz(train_rows) < min_train_rows
    rad = max(1, round(2*Fs));
    rest_dil = conv(double(restMask), ones(rad*2+1,1), 'same') > 0;
    train_rows = valid_rows & rest_dil;
end
if nnz(train_rows) < min_train_rows
    warning('Few REST samples after fallbacks (%d). Using all valid rows.', nnz(train_rows));
    train_rows = valid_rows;
end
fprintf('Training rows: %d (%.1f%% of valid rows)\n', nnz(train_rows), 100*nnz(train_rows)/nnz(valid_rows));

% Z-score on training rows
muX = mean(X(train_rows,:),1,'omitnan');
sdX = std(X(train_rows,:),0,1,'omitnan'); sdX(sdX==0|isnan(sdX)) = 1;
Xz = (X - muX) ./ sdX;

muY = mean(Y(train_rows),'omitnan');
sdY = std(Y(train_rows),0,'omitnan'); if sdY==0 || isnan(sdY), sdY = 1; end
Yz = (Y - muY) ./ sdY;

% Ridge with contiguous K-fold CV
good = all(isfinite([Xz Yz]),2);
Xg = Xz(good,:); yg = Yz(good);
Ng = numel(yg);
K = max(2, min(num_cv_folds, max(2, floor(Ng/10))));
edges = round(linspace(0, Ng, K+1));
cv_mse = zeros(size(ridge_lambdas));
for li = 1:numel(ridge_lambdas)
    lam = ridge_lambdas(li);
    se = zeros(K,1);
    for k=1:K
        te_idx = (edges(k)+1):edges(k+1);
        tr_idx = setdiff(1:Ng, te_idx);
        Xt = Xg(tr_idx,:); yt = yg(tr_idx);
        Xv = Xg(te_idx,:);  yv = yg(te_idx);
        wk = (Xt.'*Xt + lam*eye(size(Xt,2))) \ (Xt.'*yt);
        yvp = Xv*wk;
        se(k) = mean((yv - yvp).^2,'omitnan');
    end
    cv_mse(li) = mean(se);
end
[~, iBest] = min(cv_mse);
lambda_best = ridge_lambdas(iBest);
w_z = (Xg.'*Xg + lambda_best*eye(size(Xg,2))) \ (Xg.'*yg);

% Unnormalize weights to original band-limited domain
w_z = w_z(:);
sdX = sdX(:);
w   = (sdY ./ sdX) .* w_z;    % p×1
b0  = muY - (muX * w);        % scalar

% Split kernels (for plotting)
w_cbv = w(1:nL);
if use_dCBV
    w_dcbv = w(nL+1:end);
else
    w_dcbv = [];
end

% ---------- Predict hemo component in RAW domain ----------
% Build lagged raw predictors
X_cbv_raw = nan(L, nL);
for i=1:nL
    lag = lags_samp(i);
    if lag>=0
        X_cbv_raw((lag+1):end,i) = cbv0(1:end-lag);
    else
        lagp = -lag;
        X_cbv_raw(1:end-lagp,i) = cbv0((lagp+1):end);
    end
end
if use_dCBV
    dcbv_raw = gradient(cbv0)*Fs;
    X_dcbv_raw = nan(L, nL);
    for i=1:nL
        lag = lags_samp(i);
        if lag>=0
            X_dcbv_raw((lag+1):end,i) = dcbv_raw(1:end-lag);
        else
            lagp = -lag;
            X_dcbv_raw(1:end-lagp,i) = dcbv_raw((lagp+1):end);
        end
    end
    X_raw = [X_cbv_raw, X_dcbv_raw];
else
    X_raw = X_cbv_raw;
end
assert(size(X_raw,2) == numel(w), 'X_raw vs w size mismatch.');

valid_raw = all(isfinite(X_raw),2);
pred_hemo = nan(L,1);
yhat = X_raw(valid_raw,:)*w;
yhat = b0 + yhat;
pred_hemo(valid_raw) = yhat;

% Subtract from RAW GFP
gfp_corr = gfp0 - pred_hemo;

% z-score corrected relative to REST (for convenience)
if any(restMask)
    mu_rest = mean(gfp_corr(restMask),'omitnan');
    sd_rest = std(gfp_corr(restMask),'omitnan'); if sd_rest==0 || isnan(sd_rest), sd_rest=1; end
else
    mu_rest = mean(gfp_corr,'omitnan');
    sd_rest = std(gfp_corr,[],'omitnan'); if sd_rest==0 || isnan(sd_rest), sd_rest=1;
end
gfp_corr_z = (gfp_corr - mu_rest) ./ sd_rest;

% --------- Plots ----------
figure('Color','w','Position',[80 80 1200 900]);
subplot(4,1,1);
plot(tmin, gfp0, 'g'); hold on; plot(tmin, cbv0, 'r');
ylabel('z'); title('Raw GFP & CBV'); legend({'GFP','CBV'}); box off

subplot(4,1,2);
plot(tmin, pred_hemo, 'k'); ylabel('z');
title('Predicted hemodynamic component (FIR ridge)'); box off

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

% CV curve
figure('Color','w','Position',[80 80 750 400]);
semilogx(ridge_lambdas, cv_mse, '-o','LineWidth',1.5); grid on; box off
xlabel('\lambda'); ylabel('CV MSE (REST)');
title(sprintf('Ridge CV (best \\lambda = %.3g)', lambda_best));

% REST goodness-of-fit (band-limited)
Yhat_bp = b0 + X*w;
R2 = 1 - nansum((Y(train_rows) - Yhat_bp(train_rows)).^2) / nansum((Y(train_rows) - nanmean(Y(train_rows))).^2);
fprintf('[FIR] REST band-limited R^2 = %.3f (lambda=%.3g)\n', R2, lambda_best);

% --------- Save back to FiberData ----------
FiberData.ACh.hemoCorrected_FIR = struct( ...
    'method','rest_bandlimited_FIR_ridge_script', ...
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
        'notes', 'Script-only: RAW-pressure threshold; stable FIR; RAW-domain subtraction'));

assignin('base','FiberData',FiberData);
disp('[Run_HemoCorrection_ScriptOnly] Done.');
