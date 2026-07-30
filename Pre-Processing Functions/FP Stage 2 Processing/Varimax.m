function [Lrot, R] = Varimax(L, varargin)
% Varimax rotation (orthogonal). L is loadings (p x m). Returns rotated loadings.
% Optional 'gamma' (default 1.0) and 'maxiter' (default 1000), 'tol' (1e-6).
p = inputParser;
p.addParameter('gamma', 1.0, @isscalar);
p.addParameter('maxiter', 1000, @isscalar);
p.addParameter('tol', 1e-6, @isscalar);
p.parse(varargin{:});
gamma = p.Results.gamma; maxiter = p.Results.maxiter; tol = p.Results.tol;

[pdim, m] = size(L);
R = eye(m);
d = 0; 
for i = 1:maxiter
    Lr = L * R;
    u = Lr.^3 - (gamma/pdim) * (Lr .* sum(Lr.^2,1));
    [U, ~, V] = svd(Lr.'*u, 'econ');
    Rnew = U*V.';
    dnew = sum(sum((Lr*Rnew - Lr).^2));
    R = R*Rnew;
    if abs(dnew - d) < tol * dnew, break; end
    d = dnew;
end
Lrot = L * R;
end
