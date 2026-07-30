%% =======================================================================
%  Double Gamma Model (NE, ACh, CaMK) with FIXED Delays
% ========================================================================

clear; clc;close all

%% ---------------- Load Training Data ----------------
% Assumes: train_NE, train_ACh, train_CaMK, train_CBV
fs = 30;   % sampling frequency (Hz)
    
load('modelData.mat','modelData');
    train_NE   = modelData.train_NE;
    train_ACh  = modelData.train_ACh;
    train_CaMK = modelData.train_CaMk;
    train_CBV  = modelData.train_CBV;
% Z-score signals
train_NE   = zscore(train_NE);
train_ACh  = zscore(train_ACh);
train_CaMK = zscore(train_CaMK);
train_CBV  = zscore(train_CBV);

%% ---------------- Fixed delays (seconds) ----------------
delay_NE   = 1.4;   % NE is fast
delay_ACh  = 1.4;   % ACh slower
delay_CaMK = 2.5;   % CaMK slower

%% ---------------- Gamma kernel ----------------
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));

% NE kernel (negative)
kernel_fun_NE   = @(p,t) -p(1) * gamma_fun(max(t-delay_NE,0),   p(2), p(3));

% ACh kernel (positive)
kernel_fun_ACh  = @(p,t)  p(1) * gamma_fun(max(t-delay_ACh,0),  p(2), p(3));

% CaMK kernel (positive)
kernel_fun_CaMK = @(p,t)  p(1) * gamma_fun(max(t-delay_CaMK,0), p(2), p(3));

t_kernel = (0:1/fs:15)';

%% ---------------- Initial guesses ----------------
p0_NE   = [0.5, 5, 1];
p0_ACh  = [0.5, 5, 1];
p0_CaMK = [0.5, 5, 1];

%% ---------------- Bounds ----------------
lb_NE   = [0.01, 0.1, 0.1];   ub_NE   = [5, 5, 5];
lb_ACh  = [0.01, 0.1, 0.1];   ub_ACh  = [5, 5, 5];
lb_CaMK = [0.01, 0.1, 0.1];   ub_CaMK = [5, 8, 5];

%% ---------------- Optimization ----------------
opts = optimoptions('fmincon','Display','iter','MaxFunEvals',5e3,'MaxIter',5e3);

% Joint model
model_fun_joint = @(p) conv(train_NE,   kernel_fun_NE(p(1:3),   t_kernel), 'same') + ...
                       conv(train_ACh,  kernel_fun_ACh(p(4:6),  t_kernel), 'same') + ...
                       conv(train_CaMK, kernel_fun_CaMK(p(7:9), t_kernel), 'same');

% Cost
cost_fun_joint = @(p) norm(model_fun_joint(p) - train_CBV);

% Pack parameters
p0_joint = [p0_NE, p0_ACh, p0_CaMK];
lb_joint = [lb_NE, lb_ACh, lb_CaMK];
ub_joint = [ub_NE, ub_ACh, ub_CaMK];

% Run optimizer
[p_fit_joint, fval] = fmincon(cost_fun_joint, p0_joint, [], [], [], [], lb_joint, ub_joint, [], opts);

% Predictions
CBV_pred = model_fun_joint(p_fit_joint);

% Unpack
p_fit_NE   = p_fit_joint(1:3);
p_fit_ACh  = p_fit_joint(4:6);
p_fit_CaMK = p_fit_joint(7:9);

%% ---------------- Metrics ----------------
rval = corr(CBV_pred, train_CBV);
R2   = 1 - sum((CBV_pred-train_CBV).^2) / sum((train_CBV-mean(train_CBV)).^2);

fprintf('\n==== Joint Fit Results ====\n');
fprintf('r = %.3f,   R^2 = %.3f\n', rval, R2);

%% ---------------- Plot kernels ----------------
figure('Name','Kernel Functions','Color','w');
plot(t_kernel, kernel_fun_NE(p_fit_NE,t_kernel),'g-','LineWidth',2); hold on
plot(t_kernel, kernel_fun_CaMK(p_fit_CaMK,t_kernel),'k-','LineWidth',2);

plot(t_kernel, kernel_fun_ACh(p_fit_ACh,t_kernel),'b-','LineWidth',2);
title('Fitted Kernels (fixed delays)','FontSize',12);
xlabel('Time (s)'); ylabel('Amplitude');
legend('NE','CaMKIIa','ACh','Location','best'); axis square;

%% ---------------- Plot training fit ----------------
figure('Name','Model Fit','Color','w');
plot(train_CBV,'m','LineWidth',2); hold on;
plot(CBV_pred,'r','LineWidth',2);
title(sprintf('Training Prediction: r=%.2f, R^2=%.2f',rval,R2),'FontSize',12);
xlabel('Time (samples)'); ylabel('Z-scored CBV');
legend('Actual CBV','Predicted CBV','Location','best');
axis square;

% %% ---------------- Save fitted parameters ----------------
% save('FittedParams.mat','p_fit_joint','p_fit_NE','p_fit_ACh','p_fit_CaMK',...
%      'delay_NE','delay_ACh','delay_CaMK','fs','t_kernel');
