%% ============================================================
%  Model_NE_ACh_CaMK_SigmoidNE_Safe.m
%  Predict CBV using NE (sigmoid saturation), ACh, and CaMKIIa
%  NaN-safe kernels & cost, joint/combined modes
%  No normalization or z-scoring
% ============================================================
clear; close all; clc;

%% ---------------- User options ----------------
fit_mode = 'joint';          % 'joint' or 'combined'
kernel_length = 10;          % seconds
fs = 30;                     % Hz

%% ---------------- Load training data ----------------
if exist('modelData.mat','file') ~= 2
    error('modelData.mat not found. Please prepare training data first.');
end
load('modelData.mat','modelData');

time_segment = ((0*fs)+1):(13*fs);
train_NE   = modelData.train_NE(time_segment);
train_ACh  = modelData.train_ACh(time_segment);
train_CaMK = modelData.train_CaMk(time_segment);
train_CBV  = modelData.train_CBV(time_segment);
train_CBV_CI95  = modelData.train_CBV_CI95(time_segment);

% columnize
train_NE   = train_NE(:);
train_ACh  = train_ACh(:);
train_CaMK = train_CaMK(:);
train_CBV  = train_CBV(:);
train_CBV_CI95 = train_CBV_CI95(:);

%% ---------------- Colors ----------------
COL_ACh  = [0.000 0 1];
COL_NE   = [0 1 0];
COL_CaMK = [0.600 0.200 0.800];
COL_CBV  = [1.000 0.000 0.000];
COL_PRED = [0.000 0.000 0.000];

%% ---------------- NaN-safe Kernels ----------------
gamma_fun_safe = @(t,a,b) ...
    ((t>0) .* (t.^max(a-1,0)) .* exp(-t./max(b,eps))) ./ ...
    (max(b,eps).^max(a,1) .* gamma(max(a,1)));

kernel_fun_NE   = @(p,t) -abs(p(1)) .* gamma_fun_safe(max(t-p(4),0), max(p(2),eps), max(p(3),eps));
kernel_fun_ACh  = @(p,t)  abs(p(1)) .* gamma_fun_safe(max(t-p(4),0), max(p(2),eps), max(p(3),eps));
kernel_fun_CaMK = @(p,t)  abs(p(1)) .* gamma_fun_safe(max(t-p(4),0), max(p(2),eps), max(p(3),eps));
t_kernel = (0:1/fs:kernel_length)';

%% ---------------- Sigmoid Saturation (bounded, asymmetric) ----------------
% Parameters: [Emax, k, mu]
sat_NE_sigmoid = @(x,p) p(1) ./ (1 + exp(-p(2)*(x - p(3))));

%% ---------------- Initial parameters & bounds ----------------
p0_NE   = [0.003, 1, 0.1, 0.1];
p0_ACh  = [0.0232, 1, 0.96, 0.1];
p0_CaMK = [0.0017, 1, 0.2, 0.1];

lb_NE   = [0.0001, 0.25, 0, 0];
ub_NE   = [3, 3, 2, 2];

lb_ACh  = [0.0001, 0, 0, 0];  ub_ACh  = [5, 3, 2, 2];
lb_CaMK = [0.0001, 0, 0, 0];  ub_CaMK = [5, 5, 5, 2];

% --- NE sigmoid params ---
% NE_conv_init = filter(kernel_fun_NE(p0_NE, t_kernel), 1, train_NE);
% rng_CBV = max(train_CBV)-min(train_CBV); if rng_CBV<=0, rng_CBV=1; end
% rng_NEc = max(NE_conv_init)-min(NE_conv_init); if rng_NEc<=0, rng_NEc=1; end

p0_NE_sig = [0.2, 0.5, 1];
lb_NE_sig = [-2, 0.001,  0.1];
ub_NE_sig = [2, 5.0,  3];
%% ---------------- Optimizer options ----------------
opts = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...
    'Display','iter-detailed', ...
    'MaxIterations',5000, ...
    'MaxFunctionEvaluations',1e5, ...
    'OptimalityTolerance',1e-8, ...
    'StepTolerance',1e-9);

%% ---------------- Safe cost helper ----------------
safeNorm = @(x) x(isfinite(x));
safeCost = @(yhat,y) norm(safeNorm(yhat - y),2);

%% ---------------- Fit ----------------
switch lower(fit_mode)
    case 'joint'
        p0_joint = [p0_NE, p0_NE_sig, p0_ACh, p0_CaMK];
        lb_joint = [lb_NE, lb_NE_sig, lb_ACh, lb_CaMK];
        ub_joint = [ub_NE, ub_NE_sig, ub_ACh, ub_CaMK];

        model_fun_joint = @(p) ...
            sat_NE_sigmoid(filter(kernel_fun_NE(p(1:4),t_kernel),1,train_NE), p(5:7)) + ...
            filter(kernel_fun_ACh(p(8:11),t_kernel),1,train_ACh) + ...
            filter(kernel_fun_CaMK(p(12:15),t_kernel),1,train_CaMK);

        cost_fun_joint = @(p) ...
            safeCost(model_fun_joint(p), train_CBV) + ...
            0.01 * std( sat_NE_sigmoid(filter(kernel_fun_NE(p(1:4),t_kernel),1,train_NE), p(5:7)) );

        p_fit_joint = fmincon(cost_fun_joint, p0_joint, [], [], [], [], ...
                              lb_joint, ub_joint, [], opts);

        p_fit_NE       = p_fit_joint(1:4);
        p_fit_NE_sig   = p_fit_joint(5:7);
        p_fit_ACh      = p_fit_joint(8:11);
        p_fit_CaMK     = p_fit_joint(12:15);

        NE_conv        = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
        CBV_pred_NE    = sat_NE_sigmoid(NE_conv, p_fit_NE_sig);
        CBV_pred_ACh   = filter(kernel_fun_ACh( p_fit_ACh, t_kernel),1,train_ACh);
        CBV_pred_CaMK  = filter(kernel_fun_CaMK(p_fit_CaMK,t_kernel),1,train_CaMK);
        CBV_pred       = CBV_pred_NE + CBV_pred_ACh + CBV_pred_CaMK;
        k_full = 15;

    case 'combined'
        p0_stage1 = [p0_NE, p0_NE_sig, p0_CaMK];
        lb_stage1 = [lb_NE, lb_NE_sig, lb_CaMK];
        ub_stage1 = [ub_NE, ub_NE_sig, ub_CaMK];

        predict_NE_CaMK = @(p) ...
            sat_NE_sigmoid(filter(kernel_fun_NE(p(1:4),t_kernel),1,train_NE), p(5:7)) + ...
            filter(kernel_fun_CaMK(p(8:11),t_kernel),1,train_CaMK);

        cost_stage1 = @(p) ...
            safeCost(predict_NE_CaMK(p), train_CBV) + ...
            0.01 * std( sat_NE_sigmoid(filter(kernel_fun_NE(p(1:4),t_kernel),1,train_NE), p(5:7)) );

        p_fit_stage1 = fmincon(cost_stage1, p0_stage1, [], [], [], [], ...
                               lb_stage1, ub_stage1, [], opts);

        p_fit_NE      = p_fit_stage1(1:4);
        p_fit_NE_sig  = p_fit_stage1(5:7);
        p_fit_CaMK    = p_fit_stage1(8:11);

        NE_conv        = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
        CBV_pred_NE    = sat_NE_sigmoid(NE_conv, p_fit_NE_sig);
        CBV_pred_CaMK  = filter(kernel_fun_CaMK(p_fit_CaMK,t_kernel),1,train_CaMK);
        resid1         = train_CBV - (CBV_pred_NE + CBV_pred_CaMK);

        predict_ACh = @(p) filter(kernel_fun_ACh(p,t_kernel),1,train_ACh);
        cost_ACh = @(p) safeCost(predict_ACh(p), resid1);
        p_fit_ACh = fmincon(cost_ACh, p0_ACh, [], [], [], [], lb_ACh, ub_ACh, [], opts);
        CBV_pred_ACh = predict_ACh(p_fit_ACh);

        CBV_pred = CBV_pred_NE + CBV_pred_ACh + CBV_pred_CaMK;
        k_full = 15;

    otherwise
        error('fit_mode must be "joint" or "combined"');
end

%% ---------------- Metrics ----------------
fprintf('\n==== Fit Parameters ====\n');
fprintf('NE kernel: amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_NE);
fprintf('NE sigmoid: Emax = %.4f, k = %.4f, mu = %.4f\n', p_fit_NE_sig);
fprintf('ACh:  amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_ACh);
fprintf('CaMK: amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_CaMK);
fprintf('\n');

time_seg = ((2*fs)+1):(12*fs);
abs_area_NE   = trapz(time_seg, abs(CBV_pred_NE(time_seg)));
abs_area_CaMK = trapz(time_seg, abs(CBV_pred_CaMK(time_seg)));
NE_over_CaMK  = abs_area_NE / max(eps,abs_area_CaMK);

r_total = corr(CBV_pred, train_CBV);
r_NE    = corr(CBV_pred_NE,  train_CBV);
r_ACh   = corr(CBV_pred_ACh, train_CBV);
r_CaMK  = corr(CBV_pred_CaMK,train_CBV);

n = length(train_CBV);
SSE_full = sum((train_CBV - CBV_pred).^2);
AIC_full = n * log(SSE_full / n) + 2 * k_full;
R2_full = 1 - SSE_full / sum((train_CBV - mean(train_CBV)).^2);

%% ---------------- Save structure ----------------
Model_NE_ACh_CaMK = struct();
Model_NE_ACh_CaMK.FitMode = fit_mode;
Model_NE_ACh_CaMK.TransformNE = 'sigmoid-safe';
Model_NE_ACh_CaMK.Fit.p_fit_NE      = p_fit_NE;
Model_NE_ACh_CaMK.Fit.p_fit_NE_sig  = p_fit_NE_sig;
Model_NE_ACh_CaMK.Fit.p_fit_ACh     = p_fit_ACh;
Model_NE_ACh_CaMK.Fit.p_fit_CaMK    = p_fit_CaMK;
Model_NE_ACh_CaMK.Metrics.Training.r_total = r_total;
Model_NE_ACh_CaMK.Metrics.Training.r_NE    = r_NE;
Model_NE_ACh_CaMK.Metrics.Training.r_ACh   = r_ACh;
Model_NE_ACh_CaMK.Metrics.Training.r_CaMK  = r_CaMK;
Model_NE_ACh_CaMK.Metrics.Training.NE_over_CaMK = NE_over_CaMK;
Model_NE_ACh_CaMK.Metrics.Training.AIC     = AIC_full;
Model_NE_ACh_CaMK.Metrics.Training.R2      = R2_full;

%% ---------------- Plot kernels & fit ----------------
f_model = figure('Name','Model Fit (sigmoid NE)','NumberTitle','off');
subplot(1,2,1);
plot(t_kernel, kernel_fun_NE(p_fit_NE,t_kernel),  '-', 'Color',COL_NE,   'LineWidth',2); hold on;
plot(t_kernel, kernel_fun_ACh(p_fit_ACh,t_kernel),'-', 'Color',COL_ACh,  'LineWidth',2);
plot(t_kernel, kernel_fun_CaMK(p_fit_CaMK,t_kernel),'-','Color',COL_CaMK,'LineWidth',2);
xlim([0 kernel_length]); axis square;
title('Fitted kernels');
legend('NE','ACh','CaMKIIa','Location','northeast'); legend('boxoff');

subplot(1,2,2);
timevec = ((1:length(train_CBV))/fs)-1;
plot(timevec, train_CBV, '-', 'Color',COL_CBV, 'LineWidth',1.5); hold on
plot(timevec, CBV_pred,  '-', 'Color',COL_PRED,'LineWidth',1.5);
plot(timevec, CBV_pred_NE,  '-', 'Color',COL_NE,   'LineWidth',1.2);
plot(timevec, CBV_pred_ACh, '-', 'Color',COL_ACh,  'LineWidth',1.2);
plot(timevec, CBV_pred_CaMK,'-', 'Color',COL_CaMK,'LineWidth',1.2);
fill([timevec fliplr(timevec)], ...
     [train_CBV+train_CBV_CI95; flipud(train_CBV-train_CBV_CI95)]', ...
     COL_CBV, 'EdgeColor','none','FaceAlpha',0.3,'HandleVisibility','off');
xlabel('Time (s)'); ylabel('CBV (%)'); axis square;
legend('CBV','Pred','NE cont','ACh cont','CaMK cont','Location','northeast'); legend('boxoff');
xlim([timevec(1) timevec(end)]);
print(f_model,'-dpdf','-fillpage','Model_Fit_SigmoidNE_Safe.pdf');
close(f_model);

%% ---------------- Save model ----------------
save('Model_NE_ACh_CaMK_SigmoidNE_Safe.mat','Model_NE_ACh_CaMK');
fprintf(' Model saved as Model_NE_ACh_CaMK_SigmoidNE_Safe.mat\n');
