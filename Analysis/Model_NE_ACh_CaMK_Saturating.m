%% ============================================================
%  Model_NE_ACh_CaMK_SaturatingNE.m
%  CBV prediction using NE (with Emax/Hill saturation), ACh, and CaMKIIa
%  Author: Drew Lab adaptation (GPT-5, 2025)
% ============================================================
clear; close all; clc;

%% ---------------- User options ----------------
fit_mode = 'combined';     % 'joint' or 'sequential' or 'combined'
kernel_length = 10;        % seconds
fs = 30;                   % Hz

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
train_CBV_CI95 = modelData.train_CBV_CI95(time_segment);

% columnize
train_NE   = train_NE(:);
train_ACh  = train_ACh(:);
train_CaMK = train_CaMK(:);
train_CBV  = train_CBV(:);
train_CBV_CI95 = train_CBV_CI95(:);

%% ---------------- Colors ----------------
COL_ACh  = [0.000 0 1];          % blue
COL_NE   = [0 1 0];              % green
COL_CaMK = [0.600 0.200 0.800];  % bright purple
COL_CBV  = [1.000 0.000 0.000];  % red
COL_PRED = [0.000 0.000 0.000];  % black

%% ---------------- Kernels ----------------
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));
kernel_fun_NE   = @(p,t) -p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));  % negative
kernel_fun_ACh  = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));  % positive
kernel_fun_CaMK = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));  % positive

t_kernel = (0:1/fs:kernel_length)';

%% ---------------- Saturation model (Emax / Hill) ----------------
% Physiological saturation for NE after convolution
% Parameters: [Emax, EC50, h]
% saturate_NE = @(x, p) p(1) * (x.^p(3)) ./ (p(2)^p(3) + x.^p(3));
saturate_NE = @(x,p) ...
    sign(x) .* (p(1) * (abs(x).^p(3)) ./ (p(2)^p(3) + abs(x).^p(3)));

%% ---------------- Inits / bounds / solver ----------------
p0_NE   = [0.003, 1, 0.46, 0];
p0_ACh  = [0.0232, 1, 2,0];
p0_CaMK = [0.0017, 1, 0.01, 0.80];

lb_NE   = [0.0001, 0, 0, 0];   ub_NE   = [5, 5, 5, 2];
lb_ACh  = [0.0001, 0, 0, 0];   ub_ACh  = [5, 5, 5, 1];
lb_CaMK = [0.0001, 0, 0, 0];   ub_CaMK = [5, 5, 5, 1];

opts = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...
    'Display','iter-detailed', ...
    'MaxIterations',5000, ...
    'MaxFunctionEvaluations',1e5, ...
    'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

%% ---------------- Fit ----------------
switch lower(fit_mode)
    case 'combined'
        %% Stage 1: NE (with saturation) + CaMK jointly
        % Parameters: NE kernel (4) + saturation (3) + CaMK kernel (4) = 11
        p0_joint = [p0_NE, 0.25, 0.25, 1.0, p0_CaMK];   % add Emax, EC50, h
        lb_joint = [lb_NE,  0,   0,   0.1, lb_CaMK];
        ub_joint = [ub_NE, 10,  10,   5,   ub_CaMK];

        predict_NE_CaMK = @(p) ...
            saturate_NE( ...
                filter(kernel_fun_NE(p(1:4), t_kernel), 1, train_NE), ...
                p(5:7)) + ...
            filter(kernel_fun_CaMK(p(8:11), t_kernel), 1, train_CaMK);

        cost_fun_NE_CaMK = @(p) norm(predict_NE_CaMK(p) - train_CBV, 2);
        p_fit_joint = fmincon(cost_fun_NE_CaMK, p0_joint, [], [], [], [], ...
                              lb_joint, ub_joint, [], opts);

        p_fit_NE       = p_fit_joint(1:4);
        p_fit_NE_sat   = p_fit_joint(5:7);   % [Emax, EC50, h]
        p_fit_CaMK     = p_fit_joint(8:11);

        % Predictions for NE and CaMK
        NE_conv        = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
        CBV_pred_NE    = saturate_NE(NE_conv, p_fit_NE_sat);
        CBV_pred_CaMK  = filter(kernel_fun_CaMK(p_fit_CaMK,t_kernel),1,train_CaMK);
        pred_NE_CaMK   = CBV_pred_NE + CBV_pred_CaMK;

        resid1 = train_CBV - pred_NE_CaMK;

        %% Stage 2: ACh on residual
        predict_ACh = @(p) filter(kernel_fun_ACh(p, t_kernel), 1, train_ACh);
        cost_fun_ACh = @(p) norm(predict_ACh(p) - resid1, 2);
        p_fit_ACh   = fmincon(cost_fun_ACh, p0_ACh, [], [], [], [], lb_ACh, ub_ACh, [], opts);
        CBV_pred_ACh = predict_ACh(p_fit_ACh);

        %% Final prediction
        CBV_pred = CBV_pred_NE + CBV_pred_ACh + CBV_pred_CaMK;

    otherwise
        error('This script implements only the "combined" mode for now.');
end

%% ---------------- Print learned parameters ----------------
fprintf('\n==== Fit Parameters ====\n');
fprintf('NE kernel: amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_NE);
fprintf('NE saturation: Emax = %.4f, EC50 = %.4f, h = %.2f\n', p_fit_NE_sat);
fprintf('ACh:  amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_ACh);
fprintf('CaMK: amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_CaMK);
fprintf('\n');

%% ---------------- Training metrics ----------------
time_seg = ((2*fs)+1):(12*fs);
abs_area_NE   = trapz(time_seg, abs(CBV_pred_NE(time_seg)));
abs_area_CaMK = trapz(time_seg, abs(CBV_pred_CaMK(time_seg)));
NE_over_CaMK  = abs_area_NE / max(eps,abs_area_CaMK);

r_total = corr(CBV_pred, train_CBV);
r_NE    = corr(CBV_pred_NE,  train_CBV);
r_ACh   = corr(CBV_pred_ACh, train_CBV);
r_CaMK  = corr(CBV_pred_CaMK,train_CBV);

n = length(train_CBV);
k_full = 11 + 4; % NE (4+3) + ACh (4) + CaMK (4)
SSE_full = sum((train_CBV - CBV_pred).^2);
AIC_full = n * log(SSE_full / n) + 2 * k_full;
R2_full = 1 - SSE_full / sum((train_CBV - mean(train_CBV)).^2)

%% ---------------- Save model structure ----------------
Model_NE_ACh_CaMK = struct();
Model_NE_ACh_CaMK.FitMode = fit_mode;
Model_NE_ACh_CaMK.Fit.p_fit_NE   = p_fit_NE;
Model_NE_ACh_CaMK.Fit.p_fit_NE_sat = p_fit_NE_sat;
Model_NE_ACh_CaMK.Fit.p_fit_ACh  = p_fit_ACh;
Model_NE_ACh_CaMK.Fit.p_fit_CaMK = p_fit_CaMK;
Model_NE_ACh_CaMK.Metrics.Training.r_total = r_total;
Model_NE_ACh_CaMK.Metrics.Training.r_NE    = r_NE;
Model_NE_ACh_CaMK.Metrics.Training.r_ACh   = r_ACh;
Model_NE_ACh_CaMK.Metrics.Training.r_CaMK  = r_CaMK;
Model_NE_ACh_CaMK.Metrics.Training.NE_over_CaMK = NE_over_CaMK;
Model_NE_ACh_CaMK.Metrics.Training.AIC     = AIC_full;
Model_NE_ACh_CaMK.Metrics.Training.R2      = R2_full;

%% ---------------- Plot kernels & fit ----------------
f_model = figure('Name','Model Fit','NumberTitle','off');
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
legend('CBV','Pred','NE cont','ACh cont','CaMK cont','Location','northeast');
legend('boxoff');
xlim([timevec(1) timevec(end)]);
print(f_model,'-dpdf','-fillpage','Model_Fit_SaturatingNE.pdf');
close(f_model);

%% ---------------- Save model ----------------
save('Model_NE_ACh_CaMK_SaturatingNE.mat','Model_NE_ACh_CaMK');
fprintf('Model saved as Model_NE_ACh_CaMK_SaturatingNE.mat\n');
