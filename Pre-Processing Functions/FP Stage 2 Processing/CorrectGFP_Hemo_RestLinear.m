%% CorrectGFP_Hemo_RestLinear  (fixed: length-trim & aligned time)
estimate_lag          = true;      % cross-correlation lag learn (on REST)
max_lag_sec           = 5;         % search lag up to +/- this many seconds
save_figs             = true;      % save PDFs
out_tag               = 'ACh_restLinear'; % used in filenames

Fs   = FiberData.params.DataFs;

% Pull raw signals
gfp_raw   = FiberData.ACh.expCorrected.ZScored.F465(:);
cbv_raw   = FiberData.ACh.expCorrected.ZScored.F560(:);
press_raw = FiberData.pressureSensor(:);

% ---------- NEW: make all signals the same length ----------
L = min([numel(gfp_raw), numel(cbv_raw), numel(press_raw)]);
gfp  = gfp_raw(1:L);
cbv  = cbv_raw(1:L);
press= press_raw(1:L);

% Build a trimmed struct for the interactive selector so restMask lines up
FiberData_trim = FiberData;
FiberData_trim.ACh.expCorrected.ZScored.F465 = gfp;
FiberData_trim.ACh.expCorrected.ZScored.F560 = cbv;
FiberData_trim.pressureSensor                = press;

N    = numel(gfp);
tmin = (0:N-1)/Fs/60;

% 1) Select rest mask interactively (now on trimmed data)
sel = SelectRestThreshold_Pressure(FiberData_trim, ...
    'InitPercentile', 30, ...
    'StdWindowSec', 1.0, ...
    'SmoothMaskSec', 1.0, ...
    'MaskLogicThr', 0.8, ...
    'MinRestSec', 2.0);
restMask = sel.restMask;                 % length N
press_std = sel.press_std;               % length N

% 2) (Optional) Estimate lag between GFP and CBV on REST only
if estimate_lag
    [seg_start, seg_end] = contiguous_runs(restMask);
    if isempty(seg_start)
        warning('No rest segments found. Setting lag=0.');
        bestLag = 0;
    else
        [~, kmax] = max(seg_end - seg_start + 1);
        idxSeg = seg_start(kmax):seg_end(kmax);
        maxLag = round(max_lag_sec*Fs);
        [xc,lags] = xcorr(zscore(gfp(idxSeg)), zscore(cbv(idxSeg)), maxLag, 'coeff');
        [~, iMax] = max(xc);
        bestLag = lags(iMax); % samples
    end
else
    bestLag = 0;
end
cbv_shifted = circshift(cbv, bestLag);

% 3) Fit robust linear model on REST ONLY: gfp = b0 + b1*cbv_shifted
rest_idx = find(restMask);
X = cbv_shifted(rest_idx);
Y = gfp(rest_idx);

if numel(rest_idx) < 50
    warning('Only %d rest samples — model may be noisy.', numel(rest_idx));
end

good = ~isnan(X) & ~isnan(Y);
X = X(good); Y = Y(good);

b = robustfit(X, Y);                 % b(1)=intercept, b(2)=slope
gfp_pred = b(1) + b(2)*cbv_shifted;  % hemo-predicted GFP
gfp_corr = gfp - gfp_pred;

% z-score corrected relative to REST baseline
mu_rest = mean(gfp_corr(rest_idx), 'omitnan');
sd_rest = std(gfp_corr(rest_idx), 'omitnan');
gfp_corr_z = (gfp_corr - mu_rest) / sd_rest;

% 4) Store outputs back in original FiberData (unaltered length fields preserved)
FiberData.ACh.hemoCorrected.method = 'rest_robust_linear';
FiberData.ACh.hemoCorrected.gfp_corr_z = gfp_corr_z;
FiberData.ACh.hemoCorrected.gfp_pred   = gfp_pred;
FiberData.ACh.hemoCorrected.restMask   = logical(restMask);
FiberData.ACh.hemoCorrected.params = struct( ...
    'threshold_value', sel.threshold_value, ...
    'threshold_origin', sel.threshold_origin, ...
    'std_window_sec', sel.std_window_sec, ...
    'rest_mask_smooth_sec', sel.rest_mask_smooth_sec, ...
    'rest_mask_logic_thr', sel.rest_mask_logic_thr, ...
    'min_rest_sec', sel.min_rest_sec, ...
    'estimate_lag', estimate_lag, ...
    'bestLag_samples', bestLag, ...
    'bestLag_sec', bestLag/Fs, ...
    'max_lag_sec', max_lag_sec, ...
    'slope_b1', b(2), ...
    'intercept_b0', b(1), ...
    'mu_rest_for_z', mu_rest, ...
    'sd_rest_for_z', sd_rest, ...
    'out_tag', out_tag, ...
    'trimmed_length_N', N);

% 5) Diagnostics and figures — all use the aligned time vector tmin
% (a) Pressure & rest mask
f1 = figure('Color','w','Position',[100 100 1200 550]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

nexttile
plot(tmin, press, 'k'); hold on
yyaxis right
plot(tmin, press_std, 'LineWidth',1);
yline(sel.threshold_value,'r--','LineWidth',1.5);
ylabel('press std'); yyaxis left
ylabel('pressure'); xlabel('time (min)');
title(sprintf('Pressure & std (thr=%s=%.4g)', sel.threshold_origin, sel.threshold_value));
legend({'pressure','press std',['thr ' num2str(sel.threshold_value)]},'Location','best'); box off

nexttile
plot(tmin, double(restMask), 'LineWidth',1.2); ylim([-0.1 1.1]); 
xlabel('time (min)'); ylabel('restMask');
title('Rest mask (1=rest)'); box off

if save_figs
    set(f1,'Renderer','painters'); print(f1, ['Diag_Pressure_',out_tag,'.pdf'],'-dpdf','-painters');
end

% (b) Model & corrected signal
f2 = figure('Color','w','Position',[100 100 1200 900]);
tiledlayout(4,1,'TileSpacing','compact','Padding','compact');

nexttile
plot(tmin, gfp, 'g'); hold on
plot(tmin, cbv, 'r');
plot(tmin, cbv_shifted, 'Color',[0.5 0 0], 'LineStyle','-');
ylabel('z-score'); title('Raw GFP & CBV (shifted shown)'); 
legend({'GFP (F465)','CBV (F560)','CBV shifted'},'Location','best'); box off

nexttile
plot(tmin, gfp_pred, 'k'); 
ylabel('z-score'); title('Predicted hemo component (from CBV)'); box off

nexttile
plot(tmin, gfp - mean(gfp(rest_idx),'omitnan'), 'g'); hold on
plot(tmin, gfp_corr, 'Color',[0 0.6 0]); 
ylabel('z-score'); title('Raw GFP (demeaned on rest) vs Corrected GFP'); 
legend({'GFP raw (demeaned on rest)','GFP corrected'},'Location','best'); box off

nexttile
plot(tmin, gfp_corr_z, 'Color',[0 0.6 0]); hold on
plot(tmin, double(restMask)*max(gfp_corr_z)*0.9, 'k');
xlabel('time (min)'); ylabel('z-score'); 
title('Corrected GFP (z on rest) + Rest overlay'); 
legend({'GFP corrected (z-rest)','Rest mask scaled'},'Location','best'); box off

if save_figs
    set(f2,'Renderer','painters'); print(f2, ['Diag_Correction_',out_tag,'.pdf'],'-dpdf','-painters');
end

% (c) Scatter on REST + fit line
f3 = figure('Color','w','Position',[100 100 650 550]);
Xr = cbv_shifted(rest_idx); Yr = gfp(rest_idx);
scatter(Xr, Yr, 8, 'filled'); hold on
xx = linspace(min(Xr), max(Xr), 100);
plot(xx, b(1)+b(2)*xx, 'r-', 'LineWidth',1.5);
xlabel('CBV shifted (z)'); ylabel('GFP (z)');
title('REST: GFP vs CBV + robust fit');
grid on; axis square; box off
Yr_hat = b(1)+b(2)*Xr;
SS_res = nansum((Yr - Yr_hat).^2);
SS_tot = nansum((Yr - nanmean(Yr)).^2);
R2 = 1 - SS_res/SS_tot;
text(0.05, 0.95, sprintf('slope=%.3f, R^2=%.3f', b(2), R2), 'Units','normalized');

if save_figs
    set(f3,'Renderer','painters'); print(f3, ['Diag_Scatter_',out_tag,'.pdf'],'-dpdf','-painters');
end

disp('[hemo-correction] Done. Review PDFs and proceed.');

%% ------------------------ Helper functions ------------------------------
function [s,e] = contiguous_runs(mask)
    mask = logical(mask(:));
    d = diff([false; mask; false]);
    s = find(d==1);
    e = find(d==-1)-1;
end
