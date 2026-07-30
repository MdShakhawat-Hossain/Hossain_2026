function out = FitHemo_FromSources(gfp, C, Fs, restMask, varargin)
% FitHemo_FromSources
% Predict GFP contamination from lagged source components C (T x K) using
% robust regression ON REST, then subtract from RAW GFP.
%
% Name-Value:
%   'LagsSec'   (default 0:1:30)
%   'ZeroMeanOn'(default 'rest')   % 'rest' or 'all'
%   'MakePlots' (default true)

p = inputParser;
p.addParameter('LagsSec',   0:1:30);
p.addParameter('ZeroMeanOn','rest', @(s)any(strcmpi(s,{'rest','all'})));
p.addParameter('MakePlots', true, @(x)islogical(x)||ismember(x,[0 1]));
p.parse(varargin{:});
lags_sec  = p.Results.LagsSec;
zeroOn    = lower(p.Results.ZeroMeanOn);
makePlots = p.Results.MakePlots;

gfp = gfp(:); C = C; restMask = logical(restMask(:));
T = min([numel(gfp), size(C,1), numel(restMask)]);
gfp = gfp(1:T); C = C(1:T,:); restMask = restMask(1:T);
tmin = (0:T-1)/Fs/60;

% Build lagged design from components
lags_samp = round(lags_sec*Fs);
K = size(C,2);
X = [];
for k = 1:K
    Xk = BuildLagged(C(:,k), lags_samp); % [T x nL]
    X  = [X, Xk]; %#ok<AGROW>
end
valid = all(isfinite(X),2) & isfinite(gfp);
train = valid & restMask;

if nnz(train) < 100
    warning('Very few REST samples (%d). Using all valid rows.', nnz(train));
    train = valid;
end

% Robust regression with intercept (fallback to OLS if robustfit absent)
Xtr = X(train,:);
Ytr = gfp(train);

haveRobust = exist('robustfit','file')==2;
if haveRobust
    % robustfit expects a column of ones inside its function
    b = robustfit(Xtr, Ytr, 'bisquare', [], 'off'); % 'off' => no automatic intercept
else
    b = (Xtr.'*Xtr) \ (Xtr.'*Ytr);  % OLS
end

% Predict full trace (no bias yet)
yhat = nan(T,1);
yhat(valid) = X(valid,:) * b;

% Enforce zero-mean residual
switch zeroOn
    case 'rest'
        idx = restMask & valid;
    case 'all'
        idx = valid;
end
bias = mean(gfp(idx),'omitnan') - mean(yhat(idx),'omitnan');
pred_hemo = bias + yhat;
gfp_corr  = gfp - pred_hemo;

% z-score corrected relative to REST for convenience
if any(restMask)
    mu_r = mean(gfp_corr(restMask),'omitnan');
    sd_r = std(gfp_corr(restMask),0,'omitnan'); if sd_r==0||isnan(sd_r), sd_r=1; end
else
    mu_r = mean(gfp_corr,'omitnan'); sd_r = std(gfp_corr,0,'omitnan'); if sd_r==0||isnan(sd_r), sd_r=1; end
end
gfp_corr_z = (gfp_corr - mu_r) ./ sd_r;

% Diagnostics
if makePlots
    figure('Color','w','Position',[80 60 1300 980]);
    tiledlayout(5,1,'TileSpacing','compact','Padding','compact');

    nexttile
    plot(tmin, gfp, 'g'); ylabel('z'); title('Raw GFP'); box off

    nexttile
    plot(tmin, pred_hemo, 'k'); ylabel('z'); title('Predicted contamination from sources'); box off

    nexttile
    plot(tmin, gfp - mean(gfp(restMask),'omitnan'), 'g'); hold on
    plot(tmin, gfp_corr, 'Color',[0 0.6 0]);
    ylabel('z'); title('Raw GFP (demeaned REST) vs Corrected'); 
    legend({'GFP raw (demeaned REST)','Corrected'}); box off

    nexttile
    plot(tmin, gfp_corr_z, 'Color',[0 0.6 0]); hold on
    plot(tmin, double(restMask)*max(gfp_corr_z)*0.9, 'k');
    ylabel('z'); title(sprintf('Corrected (z on REST) | Zero-mean on: %s', upper(zeroOn))); box off

    nexttile
    imagesc(reshape(b, numel(lags_samp), K)); axis tight
    xlabel('Component #'); ylabel('Lag index'); colorbar
    title('Lag weights (rows: lags, cols: components)');
end

% Package
out = struct();
out.method     = 'source_sep_PCA_varimax + lagged regression';
out.gfp_corr   = gfp_corr;
out.gfp_corr_z = gfp_corr_z;
out.pred_hemo  = pred_hemo;
out.restMask   = logical(restMask);
out.coefs      = struct('lags_sec', lags_sec, 'beta', b, 'bias', bias, ...
                        'K', K, 'note','beta reshaped as [numel(lags) x K]');
end
