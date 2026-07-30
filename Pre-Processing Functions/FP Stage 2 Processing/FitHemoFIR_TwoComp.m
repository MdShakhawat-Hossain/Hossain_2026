function out = FitHemoFIR_TwoComp(gfp, cbv, Fs, restMask, varargin)
% FitHemoFIR_TwoComp
% Two-component hemodynamic correction:
%   - Split CBV into venous (slow, low-pass) and arterial (fast, high-pass) at FcSplit
%   - Fit two separate FIR ridge models on REST:
%         gfp_slow  ~ FIR(cbv_slow;  long lags)
%         gfp_fast  ~ FIR(cbv_fast;  short lags)
%   - Predict on full data, sum predictions, and subtract from RAW GFP
%   - Enforce zero-mean residual (over REST or ALL)
%
% Requires: LowpassStable.m, HighpassStable.m, BuildLagged.m, RidgeCV.m
%
% Usage:
% out = FitHemoFIR_TwoComp(gfp, cbv, Fs, restMask, ...
%     'FcSplit', 0.2, 'LagsSlow', 0:1:60, 'LagsFast', 0:0.25:5, ...
%     'RidgeGrid', logspace(-4,3,20), 'NumFolds', 5, 'MinTrain', 200, ...
%     'ZeroMeanOn', 'rest', 'MakePlots', true);

p = inputParser;
p.addParameter('FcSplit',  0.2, @isscalar);            % Hz: split between slow/fast
p.addParameter('LagsSlow', 0:1:60);                    % venous kernel lags (s)
p.addParameter('LagsFast', 0:0.25:5);                  % arterial kernel lags (s)
p.addParameter('RidgeGrid', logspace(-4,3,20));
p.addParameter('NumFolds',  5, @isscalar);
p.addParameter('MinTrain',  200, @isscalar);
p.addParameter('ZeroMeanOn','rest', @(s) any(strcmpi(s,{'rest','all'})));
p.addParameter('MakePlots', true, @(x)islogical(x)||ismember(x,[0 1]));
p.parse(varargin{:});
FcSplit    = p.Results.FcSplit;
lagsSlow   = p.Results.LagsSlow;
lagsFast   = p.Results.LagsFast;
lambdas    = p.Results.RidgeGrid;
K          = p.Results.NumFolds;
minTrain   = p.Results.MinTrain;
zeroOn     = lower(p.Results.ZeroMeanOn);
makePlots  = p.Results.MakePlots;

% --- shape & align ---
gfp = gfp(:); cbv = cbv(:); restMask = logical(restMask(:));
L = min([numel(gfp), numel(cbv), numel(restMask)]);
gfp = gfp(1:L); cbv = cbv(1:L); restMask = restMask(1:L);
tmin = (0:L-1)/Fs/60;

% --- frequency split of CBV ---
[cbv_slow, lp_b] = LowpassStable(cbv, FcSplit, Fs);
cbv_fast          = HighpassStable(cbv, FcSplit, Fs);  % complementary fast path

% --- Design matrices for REST-domain fitting (use split signals directly) ---
lags_slow_samp = round(lagsSlow * Fs);
lags_fast_samp = round(lagsFast * Fs);
Xs = BuildLagged(cbv_slow, lags_slow_samp);   % slow design
Xf = BuildLagged(cbv_fast, lags_fast_samp);   % fast design
Y  = gfp;                                     % NOTE: fit directly to raw GFP (keeps DC)

valid_rows = all(isfinite([Xs Xf]),2) & isfinite(Y);
train_rows = valid_rows & restMask;

% Fallbacks if REST too small
if nnz(train_rows) < minTrain
    maxLag = max([0, lags_slow_samp, lags_fast_samp]);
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

% --- Z-score each design and target on TRAIN rows (separately for slow/fast) ---
% Slow block
muXs = mean(Xs(train_rows,:), 1, 'omitnan');
sdXs = std(Xs(train_rows,:),  0, 1, 'omitnan'); sdXs(sdXs==0 | isnan(sdXs)) = 1;
Xsz  = (Xs - muXs) ./ sdXs;
% Fast block
muXf = mean(Xf(train_rows,:), 1, 'omitnan');
sdXf = std(Xf(train_rows,:),  0, 1, 'omitnan'); sdXf(sdXf==0 | isnan(sdXf)) = 1;
Xfz  = (Xf - muXf) ./ sdXf;
% Target
muY  = mean(Y(train_rows), 'omitnan');
sdY  = std(Y(train_rows), 0, 'omitnan'); if sdY==0 || isnan(sdY), sdY = 1; end
Yz   = (Y - muY) ./ sdY;

% --- Fit slow and fast ridge models independently (on REST) ---
[ws_z, lam_s, cv_s] = RidgeCV(Xsz(train_rows,:), Yz(train_rows), lambdas, K);
[wf_z, lam_f, cv_f] = RidgeCV(Xfz(train_rows,:), Yz(train_rows), lambdas, K);

% Unnormalize weights back to RAW domain for each block
ws = (sdY ./ sdXs(:)) .* ws_z(:);   % p_slow × 1
wf = (sdY ./ sdXf(:)) .* wf_z(:);   % p_fast × 1

% --- Combined prediction on FULL data (RAW domain) ---
yh_s = Xs * ws;     % slow prediction (no intercept yet)
yh_f = Xf * wf;     % fast prediction (no intercept yet)
yh   = yh_s + yh_f;

% --- Enforce zero-mean residual (constraint) ---
switch zeroOn
    case 'rest'
        target_idx = restMask;
    case 'all'
        target_idx = true(L,1);
end
b_total = mean(Y(target_idx),'omitnan') - mean(yh(target_idx),'omitnan');
pred_hemo = b_total + yh;     % total predicted hemo contaminant
gfp_corr  = gfp - pred_hemo;  % corrected GFP (RAW domain)

% --- z-score corrected relative to REST for convenience ---
if any(restMask)
    mu_rest = mean(gfp_corr(restMask),'omitnan');
    sd_rest = std(gfp_corr(restMask),'omitnan'); if sd_rest==0 || isnan(sd_rest), sd_rest=1; end
else
    mu_rest = mean(gfp_corr,'omitnan');
    sd_rest = std(gfp_corr,[],'omitnan'); if sd_rest==0 || isnan(sd_rest), sd_rest=1; end
end
gfp_corr_z = (gfp_corr - mu_rest) ./ sd_rest;

% --- Plots (optional) ---
if makePlots
    figure('Color','w','Position',[80 60 1300 980]);
    tiledlayout(5,1,'TileSpacing','compact','Padding','compact');

    nexttile
    plot(tmin, gfp, 'g'); hold on; plot(tmin, cbv, 'r');
    ylabel('z'); title('Raw GFP & CBV'); legend({'GFP','CBV'}); box off

    nexttile
    plot(tmin, yh_s, 'b'); ylabel('z');
    title(sprintf('Predicted venous (slow) component (Fc\\_split=%.3g Hz; lags %gs–%gs)', FcSplit, min(lagsSlow), max(lagsSlow)));
    box off

    nexttile
    plot(tmin, yh_f, 'm'); ylabel('z');
    title(sprintf('Predicted arterial (fast) component (Fc\\_split=%.3g Hz; lags %gs–%gs)', FcSplit, min(lagsFast), max(lagsFast)));
    box off

    nexttile
    plot(tmin, pred_hemo, 'k'); ylabel('z');
    title('Total predicted hemodynamic contamination (slow+fast+bias)'); box off

    nexttile
    plot(tmin, gfp - mean(gfp(restMask),'omitnan'), 'g'); hold on
    plot(tmin, gfp_corr, 'Color',[0 0.6 0]);
    plot(tmin, double(restMask) * max(gfp_corr)*0.9, 'k');
    xlabel('time (min)'); ylabel('z'); 
    title(sprintf('Raw GFP (demeaned REST) vs Corrected   |   Zero-mean enforced on: %s', upper(zeroOn)));
    legend({'GFP raw (demeaned REST)','Corrected','Rest mask scaled'}); box off

    % CV curves
    figure('Color','w','Position',[80 60 900 400]);
    semilogx(lambdas, cv_s, '-o','LineWidth',1.5); hold on
    semilogx(lambdas, cv_f, '-o','LineWidth',1.5);
    grid on; box off
    xlabel('\lambda'); ylabel('CV MSE (REST)');
    title('Ridge CV curves');
    legend({'Slow model','Fast model'});
end

% --- Band-limited fit R^2 on REST (diagnostic) ---
train_idx = train_rows;
Yhat_train = yh(train_idx) + b_total;
R2_rest = 1 - nansum((Y(train_idx)-Yhat_train).^2) / nansum((Y(train_idx)-nanmean(Y(train_idx))).^2);

fprintf('[TwoComp] REST R^2 = %.3f | best \\lambda_slow = %.3g | best \\lambda_fast = %.3g | zeroOn=%s\n', ...
        R2_rest, lam_s, lam_f, zeroOn);

% --- package output ---
out = struct();
out.method     = 'two_component_split_fir_ridge';
out.gfp_corr   = gfp_corr;
out.gfp_corr_z = gfp_corr_z;
out.pred_hemo  = pred_hemo;
out.pred_slow  = yh_s + mean(Y(target_idx))-mean(yh_s(target_idx)); % for reference (bias split equally not essential)
out.pred_fast  = yh_f;
out.bias       = b_total;
out.restMask   = logical(restMask);
out.kernels    = struct( ...
    'FcSplit', FcSplit, ...
    'lags_slow_sec', lagsSlow, 'w_slow', ws, 'lambda_slow', lam_s, ...
    'lags_fast_sec', lagsFast, 'w_fast', wf, 'lambda_fast', lam_f);
out.params     = struct( ...
    'Fs', Fs, 'ridge_grid', lambdas, 'num_folds', K, 'min_train', minTrain, ...
    'zero_mean_on', zeroOn, ...
    'notes', 'Two-component (low-pass venous + high-pass arterial) FIR ridge on REST; RAW-domain subtraction; mean residual constrained');
end
