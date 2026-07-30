%% ============================================================
%  NE + ACh + CaMK model with smooth leaky saturation on NE
%  Modes: 'joint' (single optimization) or 'combined' (2-stage)
%  - ACh constrained positive (dilatory)
%  - Symmetric edge padding for all filtering
%  - Plots training + sleep transitions with linear vs leaky
% ============================================================
clear; close all; clc;

%% ---------------- User options ----------------
fit_mode    = 'combined';          % 'joint' or 'combined'
fs          = 30;               % Hz
kernel_len  = 10;               % seconds
CBV_min     = -.5;             % physiological floor for constriction (percent)
k_smooth    = 15;               % smoothness of NE saturator transition (5..25)
ne_weight_thr = 1.5;            % upweight |NE| > this
w_lo = 1.0;  w_hi = 5;        % loss weights
lambda_amp = 1e-4;              % tiny L2 penalty on ACh & CaMK amplitudes

%% ---------------- Load training data ----------------
if ~isfile('modelData.mat'), error('modelData.mat not found.'); end
load('modelData.mat','modelData');
time_segment = ((0*fs)+1):(13*fs);

NE   = modelData.train_NE(time_segment);       NE   = NE(:);
ACh  = modelData.train_ACh(time_segment);      ACh  = ACh(:);
CaMK = modelData.train_CaMk(time_segment);     CaMK = CaMK(:);
CBV  = modelData.train_CBV(time_segment);      CBV  = CBV(:);
CI95 = modelData.train_CBV_CI95(time_segment); CI95 = CI95(:);

t = (1:numel(CBV))/fs - 1;
N = numel(CBV);

% per-sample weights: encourage fitting where NE is strong
w = w_lo*ones(N,1);  w(abs(NE)>ne_weight_thr) = w_hi;

%% ---------------- Colors ----------------
COL_NE   = [0 1 0];
COL_ACh  = [0 0 1];
COL_CaMK = [0.6 0.2 0.8];
COL_CBV  = [1 0 0];
COL_LIN  = [0.35 0.35 0.35];
COL_PRED = [0 0 0];

%% ---------------- Kernels & helpers ----------------
t_kernel = (0:1/fs:kernel_len).';
pad_len  = length(t_kernel);     % pad this many samples on each side

gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t./b)) ./ (b.^a .* gamma(a));
k_NE   = @(p) -p(1) * gamma_fun(max(t_kernel - p(4),0), p(2), p(3));   % constrictive
k_ACh  = @(p)  p(1) * gamma_fun(max(t_kernel - p(4),0), p(2), p(3));   % dilatory (amp>0)
k_CaMK = @(p)  p(1) * gamma_fun(max(t_kernel - p(4),0), p(2), p(3));   % dilatory (amp>0)

pad = @(x) [flipud(x(1:pad_len)); x; flipud(x(end-pad_len+1:end))];
filtp = @(h,x) filter(h,1,pad(x));
trim  = @(y) y(pad_len+1:end-pad_len);

% Smooth leaky saturator for NE (identity above μ, leaky slope α below μ)
sigmoid = @(x) 1./(1+exp(-x));
g_smooth = @(x,mu,alpha,k) max( mu + (x - mu) ...
                  - (1 - alpha)*(x - mu).*sigmoid(-k*(x - mu)), CBV_min );

%% ---------------- Inits / bounds ----------------
% [amp, a(shape), b(scale), delay]
p0_NE   = [0.003, 3.0, 0.5, 0.10];
p0_ACh  = [0.020, 2.5, 0.4, 0.10];
p0_CaMK = [0.002, 2.0, 0.3, 0.10];

% Keep amps positive for ACh and CaMK; NE amp can vary but is negative via k_NE
lb_NE   = [1e-6, 0.25, 1e-3, 0.00];   ub_NE   = [5, 5, 5, 2.0];
lb_ACh  = [1e-4, 0.25, 1e-3, 0.00];   ub_ACh  = [5, 3, 5, 2.0];
lb_CaMK = [1e-6, 0.25, 1e-3, 0.00];   ub_CaMK = [5, 5, 5, 2.0];

% NE nonlinearity params
p0_mu    = -0.15;   p0_alpha = 0.7;
lb_mu    = -0.25;   ub_mu    = -0.02;
lb_alpha =  0.60;   ub_alpha = 3.00;

opts = optimoptions('fmincon','Algorithm','interior-point','Display','iter-detailed', ...
    'MaxIterations',5000,'MaxFunctionEvaluations',2e5, ...
    'OptimalityTolerance',1e-9,'StepTolerance',1e-12);

%% ---------------- Fit ----------------
switch lower(fit_mode)
    case 'joint'
        % Optimize all kernels + NE nonlinearity together
        p0 = [p0_NE, p0_ACh, p0_CaMK, p0_mu, p0_alpha];
        lb = [lb_NE, lb_ACh, lb_CaMK, lb_mu, lb_alpha];
        ub = [ub_NE, ub_ACh, ub_CaMK, ub_mu, ub_alpha];

        objective = @(p) obj_joint(p, NE, ACh, CaMK, CBV, w, ...
                                   k_NE, k_ACh, k_CaMK, g_smooth, ...
                                   lambda_amp, k_smooth, filtp, trim);

        fprintf('\n--- Joint fitting NE + ACh + CaMK with NE smooth leaky ---\n');
        p_fit = fmincon(objective, p0, [], [], [], [], lb, ub, [], opts);

        pNE   = p_fit(1:4);
        pACh  = p_fit(5:8);
        pCaMK = p_fit(9:12);
        mu    = p_fit(13);
        alpha = p_fit(14);

        % Components (padded filter -> trim)
        hNE   = k_NE(pNE);   hACh = k_ACh(pACh);   hC = k_CaMK(pCaMK);
        NE_lin   = trim(filtp(hNE, NE));
        ACh_lin  = trim(filtp(hACh,ACh));
        CaMK_lin = trim(filtp(hC, CaMK));
        NE_nl    = g_smooth(NE_lin, mu, alpha, k_smooth);

        CBV_pred_lin  = NE_lin + ACh_lin + CaMK_lin;
        CBV_pred_leak = NE_nl + ACh_lin + CaMK_lin;

    case 'combined'
        % Stage 1: fit NE + CaMK + (mu,alpha)
        p0_1 = [p0_NE, p0_CaMK, p0_mu, p0_alpha];
        lb_1 = [lb_NE, lb_CaMK, lb_mu, lb_alpha];
        ub_1 = [ub_NE, ub_CaMK, ub_mu, ub_alpha];

        objective1 = @(p) obj_ne_camk(p, NE, CaMK, CBV, w, ...
                                      k_NE, k_CaMK, g_smooth, ...
                                      lambda_amp, k_smooth, filtp, trim);

        fprintf('\n--- Stage 1: Fit NE + CaMK with NE smooth leaky ---\n');
        p_fit_1 = fmincon(objective1, p0_1, [], [], [], [], lb_1, ub_1, [], opts);

        pNE   = p_fit_1(1:4);
        pCaMK = p_fit_1(5:8);
        mu    = p_fit_1(9);
        alpha = p_fit_1(10);

        hNE   = k_NE(pNE);   hC    = k_CaMK(pCaMK);
        NE_lin   = trim(filtp(hNE, NE));
        CaMK_lin = trim(filtp(hC,  CaMK));
        NE_nl    = g_smooth(NE_lin, mu, alpha, k_smooth);

        % Residual for ACh
        resid = CBV - (NE_nl + CaMK_lin);

        % Stage 2: fit ACh (positive amp)
        p0_ach = p0_ACh;  lb_ach = lb_ACh;  ub_ach = ub_ACh;
        objective2 = @(p) norm(trim(filtp(k_ACh(p),ACh)) - resid, 2);
        fprintf('\n--- Stage 2: Fit ACh on residual ---\n');
        pACh = fmincon(objective2, p0_ach, [], [], [], [], lb_ach, ub_ach, [], opts);

        hACh  = k_ACh(pACh);
        ACh_lin = trim(filtp(hACh,ACh));

        CBV_pred_lin  = NE_lin + ACh_lin + CaMK_lin;
        CBV_pred_leak = NE_nl + ACh_lin + CaMK_lin;

    otherwise
        error('fit_mode must be ''joint'' or ''combined''.');
end

% Metrics
r_lin  = corr(CBV, CBV_pred_lin, 'rows','complete');
r_leak = corr(CBV, CBV_pred_leak,'rows','complete');

%% ---------------- Print learned parameters ----------------
fprintf('\n==== Learned parameters (%s) ====\n', fit_mode);
fprintf('NE   : amp=%.4f, a=%.2f, b=%.2f, delay=%.2f\n', pNE);
fprintf('ACh  : amp=%.4f, a=%.2f, b=%.2f, delay=%.2f\n', pACh);
fprintf('CaMK : amp=%.4f, a=%.2f, b=%.2f, delay=%.2f\n', pCaMK);
fprintf('NE nl: mu=%.3f, alpha=%.2f (CBV_min=%.2f)\n', mu, alpha, CBV_min);
fprintf('r_linear=%.3f | r_leaky=%.3f\n', r_lin, r_leak);

%% ---------------- Diagnostics: kernels & NE nonlinearity ----------------
figure('Name','Kernels & NE Nonlinearity','NumberTitle','off');
subplot(1,2,1);
plot(t_kernel, k_NE(pNE),  '-', 'Color',COL_NE,   'LineWidth',2); hold on;
plot(t_kernel, k_ACh(pACh),'-', 'Color',COL_ACh,  'LineWidth',2);
plot(t_kernel, k_CaMK(pCaMK),'-','Color',COL_CaMK,'LineWidth',2);
xlabel('Lag (s)'); ylabel('Amplitude'); axis square; grid on;
title('Fitted temporal kernels');
legend('NE','ACh','CaMKIIa','Location','northeast'); legend boxoff;

subplot(1,2,2);
xx = linspace(min(NE_lin), max(NE_lin), 400);
yy = g_smooth(xx, mu, alpha, k_smooth);
plot(xx, xx, '--', 'Color', [0.6 0.6 0.6]); hold on;
plot(xx, yy, '-', 'Color', [0 0.6 1], 'LineWidth',2);
yline(CBV_min,'--r');
xlabel('NE linear output'); ylabel('g(NE_{lin})');
title('Smooth leaky NE nonlinearity');
axis square; grid on;

%% ---------------- Training: combined plot ----------------
figure('Name','Training: Actual vs Predicted (Linear & Leaky) + Components','NumberTitle','off');
fill([t fliplr(t)], [CBV+CI95; flipud(CBV-CI95)]', COL_CBV, ...
     'EdgeColor','none','FaceAlpha',0.2,'HandleVisibility','off'); hold on;
plot(t, CBV,            '-',  'Color',COL_CBV, 'LineWidth',1.4);
plot(t, CBV_pred_lin,   '--', 'Color',COL_LIN, 'LineWidth',1.2);
plot(t, CBV_pred_leak,  '-',  'Color',COL_PRED,'LineWidth',1.5);
plot(t, NE_nl,          '-',  'Color',COL_NE,  'LineWidth',1.0);
plot(t, ACh_lin,        '-',  'Color',COL_ACh, 'LineWidth',1.0);
plot(t, CaMK_lin,       '-',  'Color',COL_CaMK,'LineWidth',1.0);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
title(sprintf('Training fit (%s): r_{lin}=%.2f, r_{leaky}=%.2f', fit_mode, r_lin, r_leak));
legend('CBV true','Pred Linear','Pred Leaky','NE comp','ACh comp','CaMK comp', ...
       'Location','best'); legend boxoff;
axis tight; axis square; grid on;

%% ============================================================
%  Sleep transitions (subplots): show linear & leaky + components
% ============================================================
if isfile('testData.mat')
    load('testData.mat','testData');
    trans_types = fieldnames(testData);

    figure('Name','Sleep Transitions: Linear vs Leaky + Components','NumberTitle','off');
    for i = 1:min(numel(trans_types),4)
        trans = trans_types{i};
        NE_sig   = testData.(trans).NE(:);
        ACh_sig  = testData.(trans).ACh(:);
        CaMK_sig = testData.(trans).CaMK(:);
        CBV_true = testData.(trans).CBV(:);
        CI95_t   = testData.(trans).CBV_CI95(:);

        t_test = (1:numel(CBV_true))/fs - 30;

        % Components with padding
        NE_lin_t   = trim(filtp(k_NE(pNE),   NE_sig));
        ACh_lin_t  = trim(filtp(k_ACh(pACh),  ACh_sig));
        CaMK_lin_t = trim(filtp(k_CaMK(pCaMK),CaMK_sig));
        NE_nl_t    = g_smooth(NE_lin_t, mu, alpha, k_smooth);

        CBV_lin_t   = NE_lin_t + ACh_lin_t + CaMK_lin_t;
        CBV_leak_t  = NE_nl_t  + ACh_lin_t + CaMK_lin_t;

        r_lin_t  = corr(CBV_true, CBV_lin_t,  'rows','complete');
        r_leak_t = corr(CBV_true, CBV_leak_t, 'rows','complete');

        subplot(2,2,i);
        % CI shading
        fill([t_test fliplr(t_test)], [CBV_true+CI95_t; flipud(CBV_true-CI95_t)]', ...
             COL_CBV, 'EdgeColor','none','FaceAlpha',0.2,'HandleVisibility','off'); hold on;
        plot(t_test, CBV_true,    '-',  'Color',COL_CBV, 'LineWidth',1.4);
        plot(t_test, CBV_lin_t,   '--', 'Color',COL_LIN, 'LineWidth',1.2);
        plot(t_test, CBV_leak_t,  '-',  'Color',COL_PRED,'LineWidth',1.5);
        plot(t_test, NE_nl_t,     '-',  'Color',COL_NE,  'LineWidth',1.0);
        plot(t_test, ACh_lin_t,   '-',  'Color',COL_ACh, 'LineWidth',1.0);
        plot(t_test, CaMK_lin_t,  '-',  'Color',COL_CaMK,'LineWidth',1.0);
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); axis tight; axis square; grid on;
        title(sprintf('%s: r_{lin}=%.2f | r_{leaky}=%.2f', trans, r_lin_t, r_leak_t));
        if i==1
            legend('CBV true','Pred Linear','Pred Leaky', ...
                   'NE comp','ACh comp','CaMK comp','Location','best'); legend boxoff;
        end
    end
end

%% ====================== Objective functions ======================
function f = obj_joint(p, NE, ACh, CaMK, CBV, w, k_NE, k_ACh, k_CaMK, g_smooth, ...
                       lambda_amp, k, filtp, trim)
    pNE   = p(1:4);
    pACh  = p(5:8);
    pCaMK = p(9:12);
    mu    = p(13);
    alpha = p(14);

    NE_lin   = trim(filtp(k_NE(pNE),   NE));
    ACh_lin  = trim(filtp(k_ACh(pACh),  ACh));
    CaMK_lin = trim(filtp(k_CaMK(pCaMK),CaMK));

    NE_nl = g_smooth(NE_lin, mu, alpha, k);
    yhat  = NE_nl + ACh_lin + CaMK_lin;

    resid = CBV - yhat;
    SSEw  = sum(w .* (resid.^2));
    reg   = lambda_amp * (pACh(1)^2 + pCaMK(1)^2);
    f = SSEw + reg;
end

function f = obj_ne_camk(p, NE, CaMK, CBV, w, k_NE, k_CaMK, g_smooth, ...
                         lambda_amp, k, filtp, trim)
    pNE   = p(1:4);
    pCaMK = p(5:8);
    mu    = p(9);
    alpha = p(10);

    NE_lin   = trim(filtp(k_NE(pNE),   NE));
    CaMK_lin = trim(filtp(k_CaMK(pCaMK),CaMK));
    NE_nl    = g_smooth(NE_lin, mu, alpha, k);
    yhat     = NE_nl + CaMK_lin;

    resid = CBV - yhat;
    SSEw  = sum(w .* (resid.^2));
    reg   = lambda_amp * (pCaMK(1)^2);
    f = SSEw + reg;
end
