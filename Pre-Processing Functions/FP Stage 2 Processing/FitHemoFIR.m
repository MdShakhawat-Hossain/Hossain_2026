function out = FitHemoFIR(gfp, cbv, Fs, restMask, varargin)
% FitHemoFIR
% Rest-gated, band-limited FIR ridge regression to remove hemodynamic contamination.
% Model is fit on band-limited signals within REST; subtraction occurs on RAW domain.
%
% Usage:
%   out = FitHemoFIR(gfp, cbv, Fs, restMask, 'HemoBand',[0.02 0.5], 'LagsSec', 0:0.25:10, 'UseDCBV', false);
%
% Returns struct 'out' with fields:
%   .gfp_corr, .gfp_corr_z, .pred_hemo, .restMask
%   .kernel (lags_sec, w_cbv, w_dcbv, lambda)
%   .params (Fs, hemo band, etc.)
%
% Name-Value:
%   'HemoBand'  (default [0.02 0.5])  % Hz, for fitting only
%   'LagsSec'   (default 0:0.25:10)
%   'UseDCBV'   (default false)       % include derivative of CBV
%   'RidgeGrid' (default logspace(-4,3,20))
%   'NumFolds'  (default 5)           % contiguous K-fold CV
%   'MinTrain'  (default 200)         % min REST rows to proceed
%   'MakePlots' (default true)

p = inputParser;
p.addParameter('HemoBand', [0.02 0.5]);
p.addParameter('LagsSec',  0:0.25:10);
p.addParameter('UseDCBV',  false, @(x)islogical(x)||ismember(x,[0 1]));
p.addParameter('RidgeGrid', logspace(-4,3,20));
p.addParameter('NumFolds',  5, @isscalar);
p.addParameter('MinTrain',  200, @isscalar);
p.addParameter('MakePlots', true, @(x)islogical(x)||ismember(x,[0 1]));
p.parse(varargin{:});
band       = p.Results.HemoBand;
lags_sec   = p.Results.LagsSec;
use_dCBV   = p.Results.UseDCBV;
lambdas    = p.Results.RidgeGrid;
K          = p.Results.NumFolds;
minTrain   = p.Results.MinTrain;
makePlots  = p.Results.MakePlots;

gfp = gfp(:); cbv = cbv(:); restMask = logical(restMask(:));
L = min([numel(gfp), numel(cbv), numel(restMask)]);
gfp = gfp(1:L); cbv = cbv(1:L); restMask = restMask(1:L);
tmin = (0:L-1)/Fs/60;

% --- band-limit for fitting only ---
[gfp_bp, fir_b] = BandpassStable(gfp, band, Fs);
cbv_bp          = filtfilt(fir_b, 1, cbv);
if use_dCBV
    dcbv   = gradient(cbv) * Fs;
    dcbv_bp = filtfilt(fir_b, 1, dcbv);
end

% --- build lagged design for fitting ---
lags_samp = round(lags_sec * Fs);
X_cbv = BuildLagged(cbv_bp, lags_samp);
if use_dCBV
    X_dcbv = BuildLagged(dcbv_bp, lags_samp);
    X = [X_cbv, X_dcbv];
else
    X = X_cbv;
end
Y = gfp_bp;

valid_rows = all(isfinite(X),2) & isfinite(Y);
train_rows = valid_rows & restMask;

% fallbacks if training too small
if nnz(train_rows) < minTrain
    maxLag = max(lags_samp);
    if maxLag >= 1 && maxLag < L
        rest_shift = [false(maxLag,1); restMask(1:end-maxLag)];
        train_rows = valid_rows & rest_shift;
    end
end
if nnz(train_rows) < minTrain
    % dilate rest by ±2 s
    rad = max(1, round(2*Fs));
    rest_dil = conv(double(restMask), ones(rad*2+1,1), 'same') > 0;
    train_rows = valid_rows & rest_dil;
end
if nnz(train_rows) < minTrain
    warning('Few REST samples after fallbacks (%d). Using all valid rows.', nnz(train_rows));
    train_rows = valid_rows;
end

% --- z-score on training rows ---
muX = mean(X(train_rows,:), 1, 'omitnan');
sdX = std(X(train_rows,:),  0, 1, 'omitnan'); sdX(sdX==0 | isnan(sdX)) = 1;
Xz  = (X - muX) ./ sdX;

muY = mean(Y(train_rows), 'omitnan');
sdY = std(Y(train_rows), 0, 'omitnan'); if sdY==0 || isnan(sdY), sdY = 1; end
Yz  = (Y - muY) ./ sdY;

% --- ridge with contiguous K-fold CV ---
[w_z, lambda_best, cv_mse] = RidgeCV(Xz(train_rows,:), Yz(train_rows), lambdas, K);

% --- unnormalize weights to original band-limited domain ---
w_z = w_z(:); sdX = sdX(:);
w   = (sdY ./ sdX) .* w_z;       % p×1
b0  = muY - dot(muX(:), w);      % scalar

% split kernels
nL = numel(lags_samp);
w_cbv = w(1:nL);
if use_dCBV
    w_dcbv = w(nL+1:end);
else
    w_dcbv = [];
end

% --- predict hemo component in RAW domain ---
X_cbv_raw = BuildLagged(cbv, lags_samp);
if use_dCBV
    dcbv_raw   = gradient(cbv) * Fs;
    X_dcbv_raw = BuildLagged(dcbv_raw, lags_samp);
    X_raw = [X_cbv_raw, X_dcbv_raw];
else
    X_raw = X_cbv_raw;
end
assert(size(X_raw,2) == numel(w), 'X_raw vs w size mismatch.');
valid_raw = all(isfinite(X_raw),2);
pred_hemo = nan(L,1);
yh = X_raw(valid_raw,:) * w;
pred_hemo(valid_raw) = b0 + yh;

% --- subtract from RAW GFP ---
gfp_corr = gfp - pred_hemo;

% --- z on REST for convenience ---
if any(restMask)
    mu_rest = mean(gfp_corr(restMask),'omitnan');
    sd_rest = std(gfp_corr(restMask),'omitnan'); if sd_rest==0 || isnan(sd_rest), sd_rest=1; end
else
    mu_rest = mean(gfp_corr,'omitnan');
    sd_rest = std(gfp_corr,[],'omitnan'); if sd_rest==0 || isnan(sd_rest), sd_rest=1; end
end
gfp_corr_z = (gfp_corr - mu_rest) ./ sd_rest;

% --- diagnostics (optional) ---
if makePlots
    figure('Color','w','Position',[80 80 1200 900]);
    subplot(4,1,1);
    plot(tmin, gfp, 'g'); hold on; plot(tmin, cbv, 'r');
    ylabel('z'); title('Raw GFP & CBV'); legend({'GFP','CBV'}); box off

    subplot(4,1,2);
    plot(tmin, pred_hemo, 'k'); ylabel('z');
    title('Predicted hemodynamic component'); box off

    subplot(4,1,3);
    plot(tmin, gfp - mean(gfp(restMask),'omitnan'), 'g'); hold on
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
    semilogx(lambdas, cv_mse, '-o','LineWidth',1.5); grid on; box off
    xlabel('\lambda'); ylabel('CV MSE (REST)');
    title(sprintf('Ridge CV (best \\lambda = %.3g)', lambda_best));

    % REST R^2 in band-limited domain
    Yhat_bp = b0 + X * w;
    R2 = 1 - nansum((Y(train_rows) - Yhat_bp(train_rows)).^2) / nansum((Y(train_rows) - nanmean(Y(train_rows))).^2);
    fprintf('[FitHemoFIR] REST band-limited R^2 = %.3f (lambda=%.3g)\n', R2, lambda_best);
end

% --- package output ---
out = struct();
out.method = 'rest_bandlimited_FIR_ridge';
out.gfp_corr = gfp_corr;
out.gfp_corr_z = gfp_corr_z;
out.pred_hemo = pred_hemo;
out.restMask = logical(restMask);
out.kernel = struct('lags_sec', lags_sec, 'w_cbv', w_cbv, 'w_dcbv', w_dcbv, 'lambda', lambda_best);
out.params = struct('Fs', Fs, 'hemo_band_Hz', band, 'use_dCBV', use_dCBV, ...
                    'ridge_grid', lambdas, 'num_folds', K, 'min_train', minTrain);
end
