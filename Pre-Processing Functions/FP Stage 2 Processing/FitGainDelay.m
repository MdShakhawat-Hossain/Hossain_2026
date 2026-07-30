function [beta_best, lag_best, mse_best] = FitGainDelay(x, y, restMask, maxLag)
% FitGainDelay
% Search integer lag in [-maxLag, +maxLag] and fit scalar gain beta by LS
% using REST samples. Returns the lag & beta minimizing MSE on REST.

x = x(:); y = y(:); restMask = logical(restMask(:));
L = min([numel(x), numel(y), numel(restMask)]);
x = x(1:L); y = y(1:L); restMask = restMask(1:L);

lags = -maxLag:maxLag;
beta_best = 0; lag_best = 0; mse_best = inf;

for lag = lags
    xs = ShiftSignal(x, lag);
    idx = restMask & isfinite(xs) & isfinite(y);
    n = nnz(idx);
    if n < 100, continue; end
    denom = sum(xs(idx).^2);
    if denom <= 0, continue; end
    beta = sum(xs(idx).*y(idx)) / denom;
    mse  = mean( (y(idx) - beta*xs(idx)).^2 );
    if mse < mse_best
        mse_best  = mse;
        beta_best = beta;
        lag_best  = lag;
    end
end

% fallback if none found (tiny rest)
if ~isfinite(mse_best)
    lag_best = 0;
    xs = ShiftSignal(x, lag_best);
    idx = restMask & isfinite(xs) & isfinite(y);
    if nnz(idx) < 5, idx = isfinite(xs) & isfinite(y); end
    if nnz(idx) >= 5
        beta_best = sum(xs(idx).*y(idx)) / sum(xs(idx).^2);
        mse_best  = mean( (y(idx) - beta_best*xs(idx)).^2 );
    else
        beta_best = 0; mse_best = NaN;
    end
end
end
