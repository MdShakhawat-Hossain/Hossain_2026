function [gfp_corr, slope, intercept, out] = hemo_correct_simple(gfp, cbv, fs, varargin)
% Minimal, toolbox-free hemodynamic correction.
% Inputs:
%   gfp, cbv : column or row vectors, same length
%   fs       : sampling rate (Hz)
% Name-Value:
%   'strategy'          : 'pca' (default) or 'lag'
%   'trimPct'           : [lo hi] joint keep range (default [2 98])
%   'winsorPct'         : [lo hi] clamp extremes for fit (default [1 99])
%   'forceZeroIntercept': true/false (default true)
%   'maxLagSec'         : lag search window for 'lag' (default 3)
%   'showPlots'         : true/false (default true)
%
% Outputs:
%   gfp_corr : corrected GFP = gfp - (intercept + slope * regressor)
%   slope, intercept
%   out : struct with diagnostics

    p = inputParser;
    addParameter(p,'strategy','pca');
    addParameter(p,'trimPct',[2 98]);
    addParameter(p,'winsorPct',[1 99]);
    addParameter(p,'forceZeroIntercept',true);
    addParameter(p,'maxLagSec',3);
    addParameter(p,'showPlots',true);
    parse(p,varargin{:});
    S = p.Results;

    % ensure column vectors & clean
    gfp = double(gfp(:)); cbv = double(cbv(:));
    good = isfinite(gfp) & isfinite(cbv);
    gfp = gfp(good); cbv = cbv(good);
    N = numel(gfp);
    assert(N>50,'Need >50 valid samples.');

    % choose regressor for fitting
    switch lower(S.strategy)
        case 'pca'
            Xfit = cbv; Yfit = gfp;
            lagSamples = 0;
        case 'lag'
            maxLag = round(S.maxLagSec*fs);
            [xc,lags] = xcorr(gfp-mean(gfp,'omitnan'), cbv-mean(cbv,'omitnan'), maxLag, 'coeff');
            [~,iMax] = max(xc);
            lagSamples = lags(iMax);
            if lagSamples>0
                Xfit = cbv(1+lagSamples:end);
                Yfit = gfp(1:end-lagSamples);
            elseif lagSamples<0
                Xfit = cbv(1:end+lagSamples);
                Yfit = gfp(1-lagSamples:end);
            else
                Xfit = cbv; Yfit = gfp;
            end
        otherwise
            error('Unknown strategy: %s', S.strategy);
    end

    % joint percentile trim
    [Xr,Yr,maskKeep] = joint_trim_mask(Xfit, Yfit, S.trimPct);
    % winsorize for fit stability
    Xr = winsorize(Xr, S.winsorPct);
    Yr = winsorize(Yr, S.winsorPct);

    % estimate slope/intercept
    switch lower(S.strategy)
        case 'pca'   % total least squares (orthogonal regression)
            mx = mean(Xr,'omitnan'); my = mean(Yr,'omitnan');
            C  = cov([Xr-mx, Yr-my],'omitrows');
            [V,D] = eig(C);
            [~,imax] = max(diag(D));
            v = V(:,imax);
            if abs(v(1))<eps, slopeTLS = 0; else, slopeTLS = v(2)/v(1); end
            if S.forceZeroIntercept
                slope = slopeTLS; intercept = 0;
            else
                slope = slopeTLS; intercept = my - slope*mx;
            end
            pred = intercept + slope*cbv; % apply to full, original cbv
        case 'lag'
            % robust through-origin if requested
            if S.forceZeroIntercept
                b = robustfit_local(Xr, Yr, 'off'); % simple bisquare-like
                slope = b; intercept = 0;
            else
                b = robustfit_local([ones(size(Xr)), Xr], Yr, 'on');
                intercept = b(1); slope = b(2);
            end
            % make prediction on lagged axis, then unlag
            yhat_fit = intercept + slope*Xfit;
            pred = unalign_with_lag(yhat_fit, N, lagSamples);
    end

    gfp_corr = gfp - pred;

    % diagnostics & plots
    out.strategy   = S.strategy;
    out.lagSamples = exist('lagSamples','var')*lagSamples;
    out.r2         = rsq(gfp, pred);
    out.trimPct    = S.trimPct;
    out.winsorPct  = S.winsorPct;

    if S.showPlots
        figure; 
        subplot(1,2,1);
        histogram2(cbv, gfp, -3:0.1:3, -3:0.1:3, 'DisplayStyle','tile','ShowEmptyBins','on'); axis xy;
        hold on; xg = linspace(min(cbv),max(cbv),200);
        plot(xg, intercept + slope*xg, 'k','LineWidth',2);
        xlabel('\Delta CBV (%)'); ylabel('\Delta GFP (%)'); title('Scatter + fit'); box on;

        subplot(1,2,2);
        t = (0:N-1)/(fs*60);
        plot(t, gfp, 'DisplayName','GFP'); hold on;
        plot(t, gfp_corr, 'DisplayName','GFP corrected');
        grid on; legend('Location','best');
        xlabel('Time (min)'); ylabel('\Delta F/F (%)');
        title(sprintf('R^2 (fit vs GFP) = %.3f', out.r2));
    end
end

% ---------- helpers ----------
function [Xr,Yr,keep] = joint_trim_mask(X,Y,pr)
    loX = prctile(X,pr(1)); hiX = prctile(X,pr(2));
    loY = prctile(Y,pr(1)); hiY = prctile(Y,pr(2));
    keep = X>=loX & X<=hiX & Y>=loY & Y<=hiY;
    Xr = X(keep); Yr = Y(keep);
end
function xw = winsorize(x,pct)
    lo = prctile(x,pct(1)); hi = prctile(x,pct(2));
    xw = x; xw(x<lo)=lo; xw(x>hi)=hi;
end
function r2 = rsq(y,yhat)
    m = mean(y,'omitnan');
    ssres = nansum((y - yhat).^2);
    sstot = nansum((y - m).^2);
    if sstot<=0, r2 = NaN; else, r2 = 1 - ssres/sstot; end
end
function y = unalign_with_lag(y_fit, N, lag)
    if lag>0, y = [repmat(y_fit(1),lag,1); y_fit]; y = y(1:N);
    elseif lag<0, y = [y_fit; repmat(y_fit(end),-lag,1)]; y = y(1:N);
    else, y = y_fit; end
end

% very small robust fit (bisquare-ish) without toolboxes
function b = robustfit_local(X, y, mode)
    % mode 'off' = through origin; 'on' = with intercept (X already has ones col)
    if strcmp(mode,'off'), Xuse = X(:); Xmat = Xuse; else, Xmat = X; end
    b = (Xmat'*Xmat)\(Xmat'*y);              % init OLS
    for it=1:10
        r = y - Xmat*b; s = 1.4826*mad(r,1); % robust scale
        if s==0, break; end
        u = r./(4.685*s); w = (abs(u)<1).*(1 - u.^2).^2; % bisquare
        W = spdiags(w,0,length(w),length(w));
        b = (Xmat'*W*Xmat)\(Xmat'*W*y);
    end
    if strcmp(mode,'off'), b = b(1); end
end
