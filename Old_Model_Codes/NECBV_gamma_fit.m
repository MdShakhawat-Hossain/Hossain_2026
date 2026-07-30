% function NE_to_CBV_gamma_fit(train_NE, train_CBV, test_NE, test_CBV, fs)
clearvars -EXCEPT AnalysisResults;
close all; 
clc;

% load('AnalysisResults.mat')
fs = 30;                  % sampling rate [Hz]
time_segment = ((10*fs)+1) : (25*fs);

NEStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP;
CBVStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV;

NEStimL = AnalysisResults.NEACh009.Stim.P_NE.LPadSol.GFP.GFP;
CBVStimL = AnalysisResults.NEACh009.Stim.P_NE.LPadSol.CBV.CBV;


train_NE = NEStimR(time_segment);
train_NE = train_NE(:);

train_CBV= CBVStimR(time_segment);
train_CBV = train_CBV(:);

test_NE = NEStimR(time_segment); test_NE = test_NE(:);
test_CBV = CBVStimR(time_segment);test_CBV = test_CBV(:);
%% === Step 1: Cross-correlation to find lag (first trial) ===
[maxLag_s, ~] = xcorr(train_NE, train_CBV, 'coeff');
lags = (-length(train_NE)+1:length(train_NE)-1)/fs;
[~, idx] = max(abs(maxLag_s)); 
opt_lag_sec = lags(idx);
opt_lag = round(opt_lag_sec * fs);
fprintf('Optimal lag (s): %.2f\n', opt_lag_sec);

% Shift NE by lag
if opt_lag > 0
    train_NE_shifted = [nan(opt_lag,1); train_NE(1:end-opt_lag)];
    test_NE_shifted  = [nan(opt_lag,1); test_NE(1:end-opt_lag)];
elseif opt_lag < 0
    lagp = abs(opt_lag);
    train_NE_shifted = [train_NE(lagp+1:end); nan(lagp,1)];
    test_NE_shifted  = [test_NE(lagp+1:end); nan(lagp,1)];
else
    train_NE_shifted = train_NE;
    test_NE_shifted = test_NE;
end

validTrain = ~isnan(train_NE_shifted) & ~isnan(train_CBV);
train_NE_shifted = train_NE_shifted(validTrain);
train_CBV = train_CBV(validTrain);

%% === Step 2: Fit gamma kernel ===
% Gamma kernel model
gamma_fun = @(p,t) p(1) * ((t./p(2)).^(p(3)) .* exp(-t./p(2)));
HRFdur = 10; % seconds
t = (0:1/fs:HRFdur)';



% Initial guess: [amp, tau, shape]
p0 = [1, 1*fs, 2];
lb = [-5, 0.1*fs, 0.5];
ub = [5, 5*fs, 10];

opts = optimset('MaxFunEvals',1e4,'MaxIter',1e4);

% Fit gamma kernel by minimizing squared error
p_fit = lsqcurvefit(@(p,x) model_cut(p, x, length(train_CBV), t, gamma_fun), ...
    p0, train_NE_shifted, train_CBV, lb, ub, opts);

fprintf('Fitted gamma params: amp=%.3f, tau=%.3f s, shape=%.3f\n', ...
    p_fit(1), p_fit(2)/fs, p_fit(3));



%% === Step 3: Predict on train and test ===
HRF_fit = gamma_fun(p_fit, t);
yhat_train = conv(train_NE_shifted, HRF_fit, 'full');
yhat_train = yhat_train(1:length(train_CBV));

% Test
validTest = ~isnan(test_NE_shifted) & ~isnan(test_CBV);
test_NE_shifted = test_NE_shifted(validTest);
test_CBV = test_CBV(validTest);

yhat_test = conv(test_NE_shifted, HRF_fit, 'full');
yhat_test = yhat_test(1:length(test_CBV));

%% === Step 4: Metrics ===
R2_train = 1 - sum((train_CBV-yhat_train).^2)/sum((train_CBV-mean(train_CBV)).^2);
r_train = corr(train_CBV, yhat_train);

R2_test = 1 - sum((test_CBV-yhat_test).^2)/sum((test_CBV-mean(test_CBV)).^2);
r_test = corr(test_CBV, yhat_test);

fprintf('Train: R²=%.3f, r=%.3f | Test: R²=%.3f, r=%.3f\n', ...
    R2_train, r_train, R2_test, r_test);

%% === Step 5: Plots ===
figure;
subplot(3,1,1);
plot((0:length(train_CBV)-1)/fs, train_CBV, 'k', 'LineWidth', 1.5); hold on;
plot((0:length(train_CBV)-1)/fs, yhat_train, 'r--', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('CBV');
legend('True','Predicted'); title('Training');

subplot(3,1,2);
plot((0:length(test_CBV)-1)/fs, test_CBV, 'k', 'LineWidth', 1.5); hold on;
plot((0:length(test_CBV)-1)/fs, yhat_test, 'b--', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('CBV');
legend('True','Predicted'); title('Testing');

subplot(3,1,3);
plot(t, HRF_fit, 'm','LineWidth',2);
xlabel('Time (s)'); ylabel('Kernel');
title('Fitted Gamma Kernel');
%% Helper function to trim convolution
function y = model_cut(p, NE, N, t, gamma_fun)
    y_full = conv(NE, gamma_fun(p,t), 'full');
    y = y_full(1:N); % trim to match CBV length
end
