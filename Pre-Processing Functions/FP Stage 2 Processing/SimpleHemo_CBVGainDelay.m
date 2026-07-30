function out = SimpleHemo_CBVGainDelay(gfp, cbv, Fs, restMask, varargin)
% SimpleHemo_CBVGainDelay
% CBV-focused hemo correction using only gain + integer delay.
% Splits CBV into slow (low-pass) and fast (complement), fits (beta, lag)
% on REST via brute-force lag search + least-squares gain, then subtracts.
%
% Name-Value:
%   'TwoPath'       (default true)    : slow + fast paths
%   'FcSplit'       (default 0.2)     : Hz cutoff between slow/fast
%   'MaxLagSlowSec' (default 60)      : ± lag search window for slow (s)
%   'MaxLagFastSec' (default 5)       : ± lag search window for fast (s)
%   'ZeroMeanOn'    (default 'rest')  : 'rest' or 'all'
%   'MakePlots'     (default true)

p = inputParser;
p.addParameter('TwoPath', true, @(x)islogical(x)||ismember(x,[0 1]));
p.addParameter('FcSplit', 0.2, @isscalar);
p.addParameter('MaxLagSlowSec', 60, @isscalar);
p.addParameter('MaxLagFastSec', 5, @isscalar);
p.addParameter('ZeroMeanOn', 'rest', @(s)any(strcmpi(s,{'rest','all'})));
p.addParameter('MakePlots', true, @(x)islogical(x)||ismember(x,[0 1]));
p.parse(varargin{:});
TwoPath       = p.Results.TwoPath;
Fc            = p.Results.FcSplit;
MaxLagSlowSec = p.Results.MaxLagSlowSec;
MaxLagFastSec = p.Results.MaxLagFastSec;
zeroOn        = lower(p.Results.ZeroMeanOn);
makePlots     = p.Results.MakePlots;

% shape & align
gfp = gfp(:); cbv = cbv(:); restMask = logical(restMask(:));
L = min([numel(gfp), numel(cbv), numel(restMask)]);
gfp = gfp(1:L); cbv = cbv(1:L); restMask = restMask(1:L);
tmin = (0:L-1)/Fs/60;

% split CBV
[cbv_slow, b_lp] = LowpassStable(cbv, Fc, Fs);
if TwoPath
    cbv_fast = cbv - filtfilt(b_lp, 1, cbv);
else
    cbv_fast = [];
end

% fit slow (beta, lag) on REST
[beta_s, lag_s, mse_s] = FitGainDelay(cbv_slow, gfp, restMask, round(MaxLagSlowSec*Fs));

% fit fast (beta, lag) on REST (optional)
if TwoPath
    [beta_f, lag_f, mse_f] = FitGainDelay(cbv_fast, gfp, restMask, round(MaxLagFastSec*Fs));
else
    beta_f = 0; lag_f = 0; mse_f = NaN;
end

% predict contamination on FULL trace
pred_slow = beta_s * ShiftSignal(cbv_slow, lag_s);
if TwoPath
    pred_fast = beta_f * ShiftSignal(cbv_fast, lag_f);
else
    pred_fast = zeros(L,1);
end
pred_hemo = pred_slow + pred_fast;

% enforce zero-mean corrected GFP
switch zeroOn
    case 'rest', idx = restMask;
    case 'all',  idx = true(L,1);
end
bias = mean(gfp(idx),'omitnan') - mean(pred_hemo(idx),'omitnan');
pred_hemo = pred_hemo + bias;

% subtract
gfp_corr = gfp - pred_hemo;

% z-score corrected on REST for convenience
if any(restMask)
    mu_r = mean(gfp_corr(restMask),'omitnan');
    sd_r = std(gfp_corr(restMask),0,'omitnan'); if sd_r==0||isnan(sd_r), sd_r=1; end
else
    mu_r = mean(gfp_corr,'omitnan'); sd_r = std(gfp_corr,0,'omitnan'); if sd_r==0||isnan(sd_r), sd_r=1; end
end
gfp_corr_z = (gfp_corr - mu_r) ./ sd_r;

% plots
if makePlots
    figure('Color','w','Position',[80 60 1300 980]);
    tiledlayout(5,1,'TileSpacing','compact','Padding','compact');

    nexttile
    plot(tmin, gfp, 'g'); hold on; plot(tmin, cbv, 'r');
    ylabel('z'); title('Raw GFP & CBV'); legend({'GFP','CBV'}); box off

    nexttile
    plot(tmin, pred_slow, 'b'); ylabel('z');
    title(sprintf('Slow path: \\beta=%.3g, lag=%d samp (%.2fs), Fc=%.3g Hz, MSE=%.3g', ...
        beta_s, lag_s, lag_s/Fs, Fc, mse_s)); box off

    nexttile
    if TwoPath
        plot(tmin, pred_fast, 'm'); ylabel('z');
        title(sprintf('Fast path: \\beta=%.3g, lag=%d samp (%.2fs), MSE=%.3g', ...
            beta_f, lag_f, lag_f/Fs, mse_f));
    else
        plot(tmin, zeros(size(tmin))); ylabel('z'); title('Fast path disabled');
    end
    box off

    nexttile
    plot(tmin, pred_hemo, 'k'); ylabel('z'); title('Total predicted hemodynamic contamination'); box off

    nexttile
    plot(tmin, gfp - mean(gfp(restMask),'omitnan'), 'g'); hold on
    plot(tmin, gfp_corr, 'Color',[0 0.6 0]);
    plot(tmin, double(restMask) * max(gfp_corr)*0.9, 'k');
    xlabel('time (min)'); ylabel('z'); 
    title(sprintf('Raw GFP (demeaned REST) vs Corrected | zero-mean on: %s', upper(zeroOn)));
    legend({'GFP raw (demeaned REST)','Corrected','Rest mask scaled'}); box off
end

% package
out = struct();
out.method     = 'gain_delay_two_path';
out.gfp_corr   = gfp_corr;
out.gfp_corr_z = gfp_corr_z;
out.pred_hemo  = pred_hemo;
out.pred_slow  = pred_slow;
out.pred_fast  = pred_fast;
out.bias       = bias;
out.restMask   = logical(restMask);
out.params     = struct('Fs',Fs,'FcSplit',Fc,'TwoPath',TwoPath, ...
                        'lag_samp_slow',lag_s,'beta_slow',beta_s,'mse_slow',mse_s, ...
                        'lag_samp_fast',lag_f,'beta_fast',beta_f,'mse_fast',mse_f, ...
                        'ZeroMeanOn',zeroOn);
end
