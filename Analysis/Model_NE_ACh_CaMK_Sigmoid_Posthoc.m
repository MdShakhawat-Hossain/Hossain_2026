%% ============================================================
%  NE + CaMK joint model with LEAKY saturation on NE (identity-preserving)
%  - Learns NE/CaMK gamma kernels + (mu, alpha) for NE saturator
%  - Upweights high-NE segments; mild penalty on CaMK amplitude
%  - Plots kernels, nonlinearity, fits, residuals
% ============================================================
clear; close all; clc;

%% ---------------- Settings ----------------
fs = 30;                % Hz
kernel_length = 10;     % s
CBV_min = -1;         % physiological constriction floor (%)

% Emphasize NE-heavy segments so optimizer uses NE (not just CaMK)
ne_weight_thr = 1.5;    % |NE| above this gets higher weight
w_lo = 1.0;             % base weight
w_hi = 5.0;             % weight when |NE| exceeds threshold

% Mild L2 on CaMK amplitude to prevent it from absorbing everything
lambda_camk_amp = 1e-4;

%% ---------------- Load training data ----------------
if ~isfile('modelData.mat'), error('modelData.mat not found.'); end
load('modelData.mat','modelData');

time_segment = ((0*fs)+1):(13*fs);
NE   = modelData.train_NE(time_segment);    NE   = NE(:);
CaMK = modelData.train_CaMk(time_segment);  CaMK = CaMK(:);
CBV  = modelData.train_CBV(time_segment);   CBV  = CBV(:);
CI95 = modelData.train_CBV_CI95(time_segment); CI95 = CI95(:);

N = numel(CBV);
t = (1:N)/fs - 1;

% Weights for loss (push model to explain high-NE regions with NE)
w = w_lo*ones(N,1);
w(abs(NE) > ne_weight_thr) = w_hi;

%% ---------------- Colors ----------------
COL_NE   = [0 1 0];
COL_CaMK = [0.6 0.2 0.8];
COL_CBV  = [1 0 0];
COL_PRED = [0 0 0];
COL_G    = [0 0.6 1];
COL_RES  = [0.3 0.3 0.3];

%% ---------------- Gamma kernels ----------------
t_kernel = (0:1/fs:kernel_length).';
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t./b)) ./ (b.^a .* gamma(a));
kfun_NE   = @(p) -p(1) * gamma_fun(max(t_kernel - p(4),0), p(2), p(3));  % NE constrictive
kfun_CaMK = @(p)  p(1) * gamma_fun(max(t_kernel - p(4),0), p(2), p(3));  % CaMK dilatory

%% ---------------- Leaky clamp (identity-preserving) ----------------
% g(x; mu, alpha):
%   if x >= mu: g = x
%   if x <  mu: g = mu + alpha*(x - mu)
% then clamp to CBV_min: g = max(g, CBV_min)
g_leaky = @(x,mu,alpha) max( mu + alpha*(x - mu) .* (x < mu) + x .* (x >= mu), CBV_min );

%% ---------------- Initials & bounds ----------------
% Kernels [amp, a, b, delay]
p0_NE   = [0.003, 3.0, 0.5, 0.10];
p0_CaMK = [0.002, 2.0, 0.3, 0.10];
lb_NE   = [1e-6,  0.25, 1e-3, 0.00];   ub_NE   = [5, 5, 5, 2.0];
lb_CaMK = [1e-6,  0.25, 1e-3, 0.00];   ub_CaMK = [5, 5, 5, 2.0];

% Nonlinearity params
p0_mu    = -0.08;      % knee near slightly negative CBV
p0_alpha = 0.7;        % slope below mu (keeps NE effect)
lb_mu    = -0.2;  ub_mu    = -0.02;
lb_alpha =  0.5;  ub_alpha = 3.00;

% Pack: [NE(4), CaMK(4), mu, alpha]
p0 = [p0_NE, p0_CaMK, p0_mu, p0_alpha];
lb = [lb_NE, lb_CaMK, lb_mu, lb_alpha];
ub = [ub_NE, ub_CaMK, ub_mu, ub_alpha];

%% ---------------- Objective (joint) ----------------
opts = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...
    'Display','iter-detailed', ...
    'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5, ...
    'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

objective = @(p) obj_fun(p, NE, CaMK, CBV, w, kfun_NE, kfun_CaMK, g_leaky, lambda_camk_amp);

fprintf('\n--- Fitting joint NE+CaMK with leaky NE saturation ---\n');
p_fit = fmincon(objective, p0, [], [], [], [], lb, ub, [], opts);

% Unpack
pNE   = p_fit(1:4);
pCaMK = p_fit(5:8);
mu    = p_fit(9);
alpha = p_fit(10);

% Components
hNE   = kfun_NE(pNE);
hC    = kfun_CaMK(pCaMK);
NE_lin   = filter(hNE, 1, NE);
CaMK_lin = filter(hC,  1, CaMK);
NE_nl    = g_leaky(NE_lin, mu, alpha);
CBV_lin  = NE_lin + CaMK_lin;        % pre-nonlinearity
CBV_nl   = NE_nl  + CaMK_lin;        % post-nonlinearity

% Metrics
r_lin = corr(CBV_lin, CBV);
r_nl  = corr(CBV_nl,  CBV);

fprintf('\n==== Learned parameters ====\n');
fprintf('NE   : amp=%.4f, a=%.2f, b=%.2f, delay=%.2f\n', pNE);
fprintf('CaMK : amp=%.4f, a=%.2f, b=%.2f, delay=%.2f\n', pCaMK);
fprintf('Leaky: mu=%.3f, alpha=%.2f   (CBV_{min}=%.2f)\n', mu, alpha, CBV_min);
fprintf('Corr : pre-nonlinearity r=%.3f | post-nonlinearity r=%.3f\n', r_lin, r_nl);
fprintf('NE_lin range: [%.3f, %.3f]\n', min(NE_lin), max(NE_lin));

%% ---------------- Plots ----------------
% (1) Kernels
figure('Name','Fitted Kernels','NumberTitle','off');
subplot(1,2,1);
plot(t_kernel, hNE,   '-', 'Color',COL_NE,   'LineWidth',2); hold on;
plot(t_kernel, hC,    '-', 'Color',COL_CaMK, 'LineWidth',2);
xlabel('Lag (s)'); ylabel('Kernel amplitude'); axis square; grid on;
title('Temporal kernels'); legend('NE','CaMKIIa'); legend boxoff;

% (2) Nonlinearity curve g
subplot(1,2,2);
xx = linspace(min(NE_lin), max(NE_lin), 400);
gg = g_leaky(xx, mu, alpha);
plot(xx, xx, '--', 'Color',[0.7 0.7 0.7]); hold on;
plot(xx, gg, '-', 'Color',COL_G, 'LineWidth',2);
yline(CBV_min,'--r');
xlabel('NE linear output'); ylabel('After g (NE saturated)');
title(sprintf('Leaky saturation g(x): \\mu=%.3f, \\alpha=%.2f', mu, alpha));
axis square; grid on;

% (3) Time series: actual vs predicted
figure('Name','Predicted vs Actual CBV','NumberTitle','off');
subplot(2,1,1);
plot(t, CBV,     '-', 'Color',COL_CBV, 'LineWidth',1.5); hold on;
plot(t, CBV_lin, '--', 'Color',[0 0 0], 'LineWidth',1.2);
plot(t, CBV_nl,  '-',  'Color',COL_PRED,'LineWidth',1.5);
fill([t fliplr(t)], [CBV+CI95; flipud(CBV-CI95)]', COL_CBV, ...
     'EdgeColor','none','FaceAlpha',0.2,'HandleVisibility','off');
xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); axis tight; axis square; grid on;
title(sprintf('Time series: linear r=%.2f | leaky-nonlinear r=%.2f', r_lin, r_nl));
legend('CBV','Linear (NE+CaMK)','Leaky g(NE)+CaMK','Location','best'); legend boxoff;

% (4) Residuals comparison
subplot(2,1,2);
res_lin = CBV - CBV_lin;
res_nl  = CBV - CBV_nl;
plot(t, res_lin, 'Color',[0.6 0.6 0.6]); hold on;
plot(t, res_nl,  'Color',COL_RES, 'LineWidth',1.2);
yline(0,'--k'); xlabel('Time (s)'); ylabel('Residual'); axis tight; axis square; grid on;
legend('Linear resid','Leaky-nonlinear resid','Location','best'); legend boxoff;

%% ---------------- Objective function ----------------
function f = obj_fun(p, NE, CaMK, CBV, w, kfun_NE, kfun_CaMK, g_leaky, lambda_camk_amp)
    pNE   = p(1:4);
    pCaMK = p(5:8);
    mu    = p(9);
    alpha = p(10);

    hNE = kfun_NE(pNE);
    hC  = kfun_CaMK(pCaMK);

    yNE   = filter(hNE, 1, NE);
    yC    = filter(hC,  1, CaMK);
    yNEg  = g_leaky(yNE, mu, alpha);
    yhat  = yNEg + yC;

    resid = CBV - yhat;
    SSEw  = sum( w .* (resid.^2) );

    % Gentle regularization: discourage giant CaMK amplitude
    reg = lambda_camk_amp * (pCaMK(1)^2);

    % Optional: keep mu not too positive by a soft penalty (safeguard)
    % reg_mu = 1e-4 * max(0, mu - 0.01)^2;

    f = SSEw + reg; % + reg_mu;
end
