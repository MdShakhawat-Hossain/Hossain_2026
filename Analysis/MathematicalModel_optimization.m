clear; close all; clc;

%% Example data loading
load('modelData.mat','modelData');
fs = 30;  % Sampling frequency (Hz)

% Training signals
train_NE   = modelData.train_NE(:);
train_ACh  = modelData.train_ACh(:);
train_CaMK = modelData.train_CaMk(:);
train_CBV  = modelData.train_CBV(:);
time       = (1:length(train_NE))/fs;

%% Optimization setup
% Initial guess: [beta_NE, beta_ACh, beta_CaMK, alpha, lag(sec)]
p0 = [-0.3, 0.05, 0.1, 1.0, 1.0];

% Bounds
lb = [-1, 0, 0, 0,   0];   % lag >= 0
ub = [ 0,  1,  1, 5,  10];   % allow up to 10 s lag

% Objective function: SSE between predicted and actual CBV
cost_fun = @(p) objective_fun(p, train_NE, train_ACh, train_CaMK, train_CBV, fs);

opts = optimoptions('fmincon','Display','iter','MaxIterations',2000,...
    'MaxFunctionEvaluations',5000);

p_fit = fmincon(cost_fun, p0, [], [], [], [], lb, ub, [], opts);

% Extract fitted parameters
beta_NE   = p_fit(1);
beta_ACh  = p_fit(2);
beta_CaMK = p_fit(3);
alpha     = p_fit(4);
lag_sec   = p_fit(5);

fprintf('\nOptimized parameters:\n');
fprintf('Beta_NE   = %.3f\n', beta_NE);
fprintf('Beta_ACh  = %.3f\n', beta_ACh);
fprintf('Beta_CaMK = %.3f\n', beta_CaMK);
fprintf('Alpha     = %.3f\n', alpha);
fprintf('Lag       = %.2f s\n', lag_sec);

%% Predicted CBV with optimized parameters
[~, CBV_pred] = cost_fun(p_fit);

% Goodness of fit
rval = corr(CBV_pred, train_CBV,'rows','complete');
R2   = 1 - nansum((train_CBV - CBV_pred).^2)/nansum((train_CBV - mean(train_CBV)).^2);
fprintf('Fit: r = %.3f, R² = %.3f\n', rval, R2);

%% Plot results
figure;
plot(time, train_CBV,'r','LineWidth',1.5); hold on
plot(time, CBV_pred,'m','LineWidth',1.5);
legend('Actual CBV','Predicted CBV');
xlabel('Time (s)'); ylabel('CBV (%)');
title(sprintf('Fit: r=%.2f, R²=%.2f', rval, R2));
axis square; grid on;
%% -------- Helper function --------
function [err, CBV_pred] = objective_fun(p, NE, ACh, CaMK, CBV, fs)
    beta_NE   = p(1);
    beta_ACh  = p(2);
    beta_CaMK = p(3);
    alpha     = p(4);
    lag_sec   = p(5);

    lag = round(lag_sec*fs); % convert lag to samples
    
    % Shift predictors by lag (pad with NaN)
    NE_shift   = [nan(lag,1);   NE(1:end-lag)];
    ACh_shift  = [nan(lag,1);  ACh(1:end-lag)];
    CaMK_shift = [nan(lag,1); CaMK(1:end-lag)];

    % Linear model
    CBV_pred = alpha * (beta_NE*NE_shift + beta_ACh*ACh_shift + beta_CaMK*CaMK_shift);

    % Exclude NaNs from cost
    valid_idx = ~isnan(CBV_pred) & ~isnan(CBV);
    err = nansum((CBV(valid_idx) - CBV_pred(valid_idx)).^2);
end
