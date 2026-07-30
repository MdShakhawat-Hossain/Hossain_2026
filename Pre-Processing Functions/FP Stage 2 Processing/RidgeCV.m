function [w, best_lambda, cv_mse] = RidgeCV(X, y, lambdas, K)
% Contiguous-fold ridge regression with CV.
good = all(isfinite([X y]),2);
X = X(good,:); y = y(good);
N = numel(y);
K = max(2, min(K, max(2, floor(N/10))));
edges = round(linspace(0, N, K+1));

cv_mse = zeros(size(lambdas));
for li = 1:numel(lambdas)
    lam = lambdas(li);
    se  = zeros(K,1);
    for k = 1:K
        te_idx = (edges(k)+1):edges(k+1);
        tr_idx = setdiff(1:N, te_idx);
        Xt = X(tr_idx,:); yt = y(tr_idx);
        Xv = X(te_idx,:);  yv = y(te_idx);
        wk = (Xt.'*Xt + lam*eye(size(Xt,2))) \ (Xt.'*yt);
        yvp = Xv*wk;
        se(k) = mean((yv - yvp).^2, 'omitnan');
    end
    cv_mse(li) = mean(se);
end
[~, iBest] = min(cv_mse);
best_lambda = lambdas(iBest);
w = (X.'*X + best_lambda*eye(size(X,2))) \ (X.'*y);
end
