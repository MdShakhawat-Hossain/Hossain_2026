function out = FitHemoFIR_Slow(gfp, cbv, Fs, restMask, varargin)
% FitHemoFIR_Slow
% Slow-focused hemodynamic correction:
%   - LOW-PASS (Fc) gfp & cbv to keep very slow contamination
%   - Long FIR lags (default 0:1:60 s)
%   - Train on REST only; predict from LOW-PASSED CBV; subtract from RAW GFP
%
% Usage:
%   out = FitHemoFIR_Slow(gfp, cbv, Fs, restMask, ...
%          'Fc', 0.2, 'LagsSec', 0:1:60, 'RidgeGrid', logspace(-4,3,20), ...
%          'NumFolds', 5, 'MinTrain', 200, 'MakePlots', true);
%
% Requires: LowpassStable.m, BuildLagged.m, RidgeCV.m

p = inputParser;
p.addParameter('Fc',        0.2, @isscalar);          % Hz low-pass cutoff
p.addParameter('LagsSec',   0:1:60);                  % long lags for slow coupling
p.addParameter('RidgeGrid', logspace(-4,3,20));
p.addParameter('NumFolds',  5, @isscalar);
p.addParameter('MinTrain',  200, @isscalar);
p.addParameter('MakePlots', true, @(x)islogical(x)||ismember(x,[0 1]));
p.parse(varargin{:});
Fc        = p.Results.Fc;
lags_sec  = p.Results.LagsSec;
lambdas   = p.Results.RidgeGrid;
K         = p.Results.NumFolds;
minTrain  = p.Results.MinTrain;
makePlots = p.Results.MakePlots;

% --- shape & align ---
gfp = gfp(:); cbv = cbv(:); restMask = logical(restMask(:));
L = min([numel(gfp), numel(cbv), numel(restMask)]);
gfp = gfp(1:L); cbv = cbv(1:L); restMask = restMask(1:L);
tmin = (0:L-1)/Fs/60;

% --- SLOW focus: low-pass for fitting ---
[gfp_lp, lp_b] = LowpassStable(gfp, Fc, Fs);
cbv_lp         = filtfilt(lp_b, 1, cbv);

% --- FIR design (long lags) on LOW-PASSED signals for fitting ---
lags_samp = round(lags_sec * Fs);
X = BuildLagged(cbv_lp, lags_samp);     % [L x nLags]
Y = gfp_lp;

valid_rows = all(isfinite(X),2) & isfinite(Y);
train_rows = valid_rows & restMask;

% --- fallbacks if REST too small ---
if nnz(train_rows) < minTrain
    maxLag = max(lags_samp);
    if maxLag >= 1 && maxLag < L
        rest_shift = [false(maxLag,1); restMask(1:end-maxLag)];
        train_rows = valid_rows & rest_shift;
    end
end
if nnz(train_rows) < minTrain
    rad = max(1, round(2*Fs)); % ±2 s dilation
    rest_dil = conv(double(restMask), ones(rad*2+1,1), 'same') > 0;
    train_rows = valid_rows & rest_dil;
end
if nnz(train_rows) < minTrain
    warning('Few REST samples after fallbacks (%d). Using all valid rows.', nnz(train_rows));
    train_rows = valid_rows;
end

% --- z-score on TRAIN rows ---
muX = mean(X(train_rows,:), 1, 'omitnan');
sdX = std(X(train_rows,:),  0, 1, 'omitnan'); sdX(sdX==0 | isnan(sdX)) = 1;
Xz  = (X - muX) ./ sdX;

muY = mean(Y(train_rows), 'omitnan');
sdY = std(Y(train_rows), 0, 'omitnan'); if sdY==0 || isnan(sdY), sdY = 1; end
Yz  = (Y - muY) ./ sdY;

% --- ridge with contiguous K-fold CV ---
[w_z, lambda_best, cv_mse] = RidgeCV(Xz(train_rows,:), Yz(train_rows), lambdas, K);

% --- unnormalize weights back to LOW-PASSED domain ---
w_z = w_z(:); sdX = sdX(:);
w   = (sdY ./ sdX) .* w_z;       % p×1
b0  = muY - dot(muX(:), w);      % scalar
nL  = numel(lags_samp);
w_cbv = w(1:nL);

% --- predict slow hemo component on RAW GFP using LOW-PASSED CBV design ---
% build lagged LOW-PASSED CBV for the whole recording
X_raw = BuildLagged(cbv_lp, lags_samp);
valid_raw = all(isfinite(X_raw),2);
pred_hemo_slow = nan(L,1);
yh = X_raw(valid_raw,:) * w_cbv;
pred_hemo_slow(valid_raw) = b0 + yh;

% --- subtract ONLY the slow hemo component from RAW GFP ---
gfp_corr = gfp - pred_hemo_slow;

% --- z on REST for convenience ---
if any(restMask)
    mu_rest = mean(gfp_corr(restMask),'omitnan');
    sd_rest = std(gfp_corr(restMask),'omitnan'); if sd_rest==0 || isnan(sd_rest), sd_rest=1; end
else
    mu_rest = mean(gfp_corr,'omitnan');
    sd_rest = std(gfp_corr,[],'omitnan'); if sd_rest==0 || isnan(sd_rest), sd_rest=1; end
end
gfp_corr_z = (gfp_corr - mu_rest) ./ sd_rest;

% --- plots (optional) ---
if makePlots
    figure('Color','w','Position',[80 80 1200 960]);
    tiledlayout(4,1,'TileSpacing','compact','Padding','compact');

    nexttile
    plot(tmin, gfp, 'g'); hold on; plot(tmin, cbv, 'r');
    ylabel('z'); title('Raw GFP & CBV'); legend({'GFP','CBV'}); box off

    nexttile
    plot(tmin, pred_hemo_slow, 'k','LineWidth',1.2);
    ylabel('z'); title(sprintf('Predicted SLOW hemodynamic component (Fc=%.3g Hz; lags 0–%ds)', Fc, max(lags_sec))); 
    box off

    nexttile
    plot(tmin, gfp - mean(gfp(restMask),'omitnan'), 'g'); hold on
    plot(tmin, gfp_corr, 'Color',[0 0.6 0],'LineWidth',1.1);
    ylabel('z'); title('Raw GFP (demeaned on REST) vs Slow-corrected'); 
    legend({'GFP raw (demeaned REST)','Corrected (slow-hemo removed)'}); box off

    nexttile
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
end

% --- package output ---
out = struct();
out.method = 'slow_lowpass_FIR_ridge';
out.gfp_corr = gfp_corr;
out.gfp_corr_z = gfp_corr_z;
out.pred_hemo = pred_hemo_slow;
out.restMask  = logical(restMask);
out.kernel    = struct('lags_sec', lags_sec, 'w_cbv', w_cbv, 'lambda', lambda_best);
out.params    = struct('Fs', Fs, 'Fc', Fc, 'ridge_grid', lambdas, 'num_folds', K, ...
                       'min_train', minTrain, 'notes', 'Low-pass fit; long lags; RAW-domain subtraction of slow component');
end
