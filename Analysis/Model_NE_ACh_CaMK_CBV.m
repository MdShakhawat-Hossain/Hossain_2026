clear; close all; clc;
%% ---------------- User options ----------------
fs = 30;                     % Hz
%% ---------------- Load training data ----------------
if exist('modelData.mat','file') ~= 2
    error('modelData.mat not found. Please prepare training data first.');
end
load('modelData.mat','modelData');

time_segment = ((0*fs)+1):(13*fs);
train_NE   = modelData.train_NE(time_segment);
train_CaMK = modelData.train_CaMk(time_segment);
train_CBV  = modelData.train_CBV(time_segment);
train_CBV_CI95  = modelData.train_CBV_CI95(time_segment);
train_ACh  = modelData.train_ACh(time_segment);

% columnize
NE   = train_NE(:);
CaMK = train_CaMK(:);
CBV  = train_CBV(:);
ACh  = train_ACh(:);
CBV_CI95 = train_CBV_CI95(:);

% Build predictor matrix
X = [NE, ACh, CaMK];
y = CBV;
%% ---------------- 1. Polynomial Regression ----------------
% Create polynomial terms up to degree 2 with interactions
X_poly = [X, X.^2, NE.*ACh, NE.*CaMK, ACh.*CaMK];

% Add intercept term
X_poly = [ones(size(X_poly,1),1), X_poly];

% Fit using least squares
beta = regress(y, X_poly);

% Predict
yhat_poly = X_poly * beta;

% Metrics
r_poly = corr(yhat_poly,y);
R2_poly = 1 - sum((yhat_poly-y).^2)/sum((y-mean(y)).^2);
fprintf('Polynomial regression: r=%.3f, R2=%.3f\n', r_poly, R2_poly);
%% ---------------- 2. Generalized Additive Model (GAM) ----------------
% Requires Statistics and Machine Learning Toolbox
% Fit Generalized Additive Model (nonlinear static)
tbl = table(NE, ACh, CaMK, y);

% Simple default GAM (no manual formula syntax)
gamModel = fitrgam(tbl, 'y');

% Predict
yhat_gam = predict(gamModel, tbl);

% Metrics
r_gam = corr(yhat_gam, y);
R2_gam = 1 - sum((yhat_gam - y).^2) / sum((y - mean(y)).^2);

fprintf('GAM (auto predictors): r=%.3f, R2=%.3f\n', r_gam, R2_gam);

%% ---------------- Plots ----------------
t = (1:length(y))/fs;

figure;
subplot(2,1,1);
plot(t, (y),'k','LineWidth',2); hold on;
plot(t, (yhat_poly),'r','LineWidth',1.5);
legend('Actual CBV','Poly prediction');
title(sprintf('Polynomial: r=%.2f, R2=%.2f', r_poly, R2_poly));
xlabel('Time (s)'); ylabel('CBV (z-score)'); axis square;

subplot(2,1,2);
plot(t, zscore(y),'k','LineWidth',2); hold on;
plot(t, zscore(yhat_gam),'b','LineWidth',1.5);
legend('Actual CBV','GAM prediction');
title(sprintf('GAM: r=%.2f, R2=%.2f', r_gam, R2_gam));
xlabel('Time (s)'); ylabel('CBV (z-score)'); axis square;
