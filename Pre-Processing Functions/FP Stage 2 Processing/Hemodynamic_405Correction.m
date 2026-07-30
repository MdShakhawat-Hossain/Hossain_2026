clc; close all;

%% ========= CONFIG =========
useRobust     = true;          % robustfit if available; else polyfit
doSmooth      = false;         % optional smoothing before fitting
smoothWin     = 5;             % window (samples) for movmean if doSmooth=true
plotUnits     = 'minutes';     % 'minutes' or 'seconds'
time_win_min  = [35 50];       % display window in minutes (xlim on time-series)

% Region names for plot titles (edit to taste)
regionName_NE  = 'PFC';
regionName_ACh = 'Barrel Cortex';

% ---- Colors (as requested) ----
COL_405        = [0.5 0 0.5];  % purple
COL_465_RAW    = [0.00 0.55 0.90];  % blue
COL_465_CORR   = [0.40 0.80 0.40];  % greenish
COL_FITLINE    = [0 0 0];           % black fit line on histograms

%% ========= Pull signals from your struct =========
Fs = FiberData.params.DataFs;   % sampling rate in Hz

% NE channel
[f405_NE,  f465_NE ] = pick_signals(FiberData.NE);
% ACh channel
[f405_ACh, f465_ACh] = pick_signals(FiberData.ACh);

% Time bases
[t_NE,  xlab] = make_time(min(numel(f405_NE),  numel(f465_NE)),  Fs, plotUnits);
[t_ACh, ~   ] = make_time(min(numel(f405_ACh), numel(f465_ACh)), Fs, plotUnits);

%% ========= Run 405 isosbestic correction =========
C_NE  = iso405_correct(f405_NE,  f465_NE,  useRobust, doSmooth, smoothWin);
C_ACh = iso405_correct(f405_ACh, f465_ACh, useRobust, doSmooth, smoothWin);

%% ========= TIME-SERIES PLOTS (405, 465 raw, 465 corrected) =========
figure('Color','w','Name','Time series: 405, 465 raw, 465 corrected');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

% ---- NE panel ----
nexttile;
plot(t_NE,  zsc_local(f405_NE(1:numel(t_NE))),  'Color', COL_405,      'LineWidth', 1); hold on;
plot(t_NE,  zsc_local(f465_NE(1:numel(t_NE))),  'Color', COL_465_RAW,  'LineWidth', 1);
plot(t_NE,  C_NE.zResidual,                     'Color', COL_465_CORR, 'LineWidth', 1.5);
xlabel(xlab); ylabel('Z-score');
title(regionName_NE, 'FontWeight','bold');
legend({'405 nm','465 nm raw','465 nm corrected'}, 'Box','off', 'Location','best');
xlim(time_win_min);

% ---- ACh panel ----
nexttile;
plot(t_ACh, zsc_local(f405_ACh(1:numel(t_ACh))), 'Color', COL_405,      'LineWidth', 1); hold on;
plot(t_ACh, zsc_local(f465_ACh(1:numel(t_ACh))), 'Color', COL_465_RAW,  'LineWidth', 1);
plot(t_ACh, C_ACh.zResidual,                     'Color', COL_465_CORR, 'LineWidth', 1.5);
xlabel(xlab); ylabel('Z-score');
title(regionName_ACh, 'FontWeight','bold');
legend({'405 nm','465 nm raw','465 nm corrected'}, 'Box','off', 'Location','best');
xlim(time_win_min);

sgtitle('405 nm Isosbestic Correction (465 \rightarrow corrected)', 'FontWeight','bold');

%% ========= SEPARATE FIGURE: 2D HISTOGRAM FITS =========
figure('Color','w','Name','405–465 Linear Fit (2D histograms)');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

% NE histogram
nexttile;
make_fitplot(f405_NE,  f465_NE,  sprintf('%s', regionName_NE),  COL_FITLINE);

% ACh histogram
nexttile;
make_fitplot(f405_ACh, f465_ACh, sprintf('%s', regionName_ACh), COL_FITLINE);

%% ======================= Local functions =======================

function [t, unitLabel] = make_time(n, fs, plotUnits)
    if strcmpi(plotUnits,'minutes')
        t = (0:n-1)'/(fs*60);
        unitLabel = 'Time (min)';
    else
        t = (0:n-1)'/fs;
        unitLabel = 'Time (s)';
    end
end

function x = to_col(x), x = x(:); end

function z = zsc_local(x)
    x = x(:);
    good = isfinite(x);
    mu = mean(x(good));
    sd = std(x(good));
    if sd==0 || ~isfinite(sd), z = x*0; else, z = (x - mu)/sd; end
end

function [f405, f465] = pick_signals(S)
    % Prefer exponential-corrected non-z if present; else fall back to ZScored
    if isfield(S,'expCorrected')
        if isfield(S.expCorrected,'F405') && isfield(S.expCorrected,'F465')
            f405 = to_col(S.expCorrected.F405);
            f465 = to_col(S.expCorrected.F465);
            return;
        end
        if isfield(S.expCorrected,'ZScored') && ...
           isfield(S.expCorrected.ZScored,'F405') && isfield(S.expCorrected.ZScored,'F465')
            f405 = to_col(S.expCorrected.ZScored.F405);
            f465 = to_col(S.expCorrected.ZScored.F465);
            return;
        end
    end
    error('Could not find F405/F465 in expCorrected or expCorrected.ZScored.');
end

function out = iso405_correct(f405, f465, useRobust, doSmooth, smoothWin)
    f405 = to_col(f405); f465 = to_col(f465);
    L    = min([numel(f405), numel(f465)]);
    f405 = f405(1:L);    f465 = f465(1:L);

    good = isfinite(f405) & isfinite(f465);
    f405 = f405(good);   f465 = f465(good);

    if doSmooth
        f405 = movmean(f405, max(1,smoothWin));
        f465 = movmean(f465, max(1,smoothWin));
    end

    % 465 ~ beta0 + beta1 * 405
    tryRobust = useRobust && exist('robustfit','file')==2;
    if tryRobust
        b = robustfit(f405, f465);     % returns [beta0; beta1]
        beta0 = b(1); beta1 = b(2); method = 'robustfit';
    else
        p = polyfit(f405, f465, 1);    % 465 ~ p1*405 + p2
        beta1 = p(1); beta0 = p(2); method = 'polyfit';
    end

    yhat      = beta0 + beta1.*f405;
    residual  = f465 - yhat;
    zResidual = zsc_local(residual);   % for plotting

    out = struct('beta0',beta0,'beta1',beta1,'method',method, ...
                 'yhat',yhat,'residual',residual,'zResidual',zResidual);
end

function make_fitplot(x, y, titleStr, lineColor)
    % 2D histogram of z-scored 405 vs 465 raw with regression line and stats
    msk = isfinite(x) & isfinite(y);
    x   = zscore(double(x(msk)));
    y   = zscore(double(y(msk)));

    nbins = 80;
    [N, Xedges, Yedges] = histcounts2(x, y, nbins);
    Xc = (Xedges(1:end-1)+Xedges(2:end))/2;
    Yc = (Yedges(1:end-1)+Yedges(2:end))/2;

    imagesc(Xc, Yc, N'); axis xy; axis tight; axis equal;
    colormap(parula); colorbar off; hold on;

    % Fit and overlay line
    p    = polyfit(x, y, 1);           % y = p1*x + p2
    yfit = polyval(p, Xc);
    plot(Xc, yfit, '-', 'Color', lineColor, 'LineWidth', 2);

    % Stats text
    rsq = max(0, corr(x, y, 'rows','complete')^2);
    txt = sprintf('Linear fit y=%.5fx%+.5f  R^2=%.5f', p(1), p(2), rsq);
    tx  = min(Xc) + 0.08*(max(Xc)-min(Xc));
    ty  = max(Yc) - 0.10*(max(Yc)-min(Yc));
    text(tx, ty, txt, 'Color','w', 'FontSize',10, 'FontWeight','bold');

    xlabel('\Delta405 (Z-score)');
    ylabel('\Delta465 (Z-score)');
    title(titleStr, 'FontWeight','bold');
    xlim([-3 3]); ylim([-3 3]);
end
