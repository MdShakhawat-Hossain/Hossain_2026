function X = BuildLagged(x, lags_samp)
% Create lagged copies of x at integer sample lags (positive = past).
x = x(:); N = numel(x);
nL = numel(lags_samp);
X = nan(N, nL);
for i = 1:nL
    lag = lags_samp(i);
    if lag >= 0
        X((lag+1):end, i) = x(1:end-lag);
    else
        lagp = -lag;
        X(1:end-lagp, i) = x((lagp+1):end);
    end
end
end
