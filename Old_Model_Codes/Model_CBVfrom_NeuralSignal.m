% MATLAB Code for Modeling CBV Prediction with Delays (Fixed)
% Author: Grok
% Date: August 26, 2025
% Description: Loads ModelData.mat, estimates delays using user's xcorr,
% pads inputs with NaN, fits three linear models: Model 1 (NE), Model 2 (NE+ACh),
% Model 3 (GCaMP). Trains on WhiskerStim, predicts on full-length unaligned data,
% tests on sleep transitions and OptoStim (Model 3 only). Assumes fs=30 Hz.
clc; clear all; close all
%% Step 0: Load Data and Set Parameters
load('ModelData.mat');
fs = 30;  % Sampling rate (Hz)
maxlag_time = 5;  % Max lag in seconds
maxlag = round(maxlag_time * fs);  % e.g., 300 samples

%% Step 1: Extract Data for Condition 1 (Training - WhiskerStim)
NE = ModelData.NEACh.WhiskerStim.NE_GFP(:);
CBV_NE = ModelData.NEACh.WhiskerStim.NE_CBV(:);
ACh = ModelData.NEACh.WhiskerStim.ACh_GFP(:);
CBV_ACh = ModelData.NEACh.WhiskerStim.ACh_CBV(:);
CBV_avg = (CBV_NE + CBV_ACh) / 2;
CBV_avg = CBV_avg(:);

GCaMP = ModelData.CaMKIIa.WhiskerStim.LH_GCaMP(:);
CBV_GCaMP = ModelData.CaMKIIa.WhiskerStim.LH_CBV(:);
%% Step 2: Estimate Delays using Cross-Correlation (User's Version)
% Detrend signals
CBV_NE_dt = detrend(CBV_NE);
NE_dt = detrend(NE);
CBV_ACh_dt = detrend(CBV_ACh);
ACh_dt = detrend(ACh);
CBV_GCaMP_dt = detrend(CBV_GCaMP);
GCaMP_dt = detrend(GCaMP);

% Delay for NE (user's line)
[r_NE, lags_NE] = xcorr(NE_dt, CBV_NE_dt, maxlag, 'coeff');
[~, idx_NE] = max(r_NE);
d_NE = lags_NE(idx_NE);
n_NE = length(NE);
d_NE = max(min(d_NE, n_NE-1), -(n_NE-1));  % Clamp to valid range

% Delay for ACh (user's line)
[r_ACh, lags_ACh] = xcorr(ACh_dt, CBV_ACh_dt, maxlag, 'coeff');
[~, idx_ACh] = max(r_ACh);
d_ACh = lags_ACh(idx_ACh);
n_ACh = length(ACh);
d_ACh = max(min(d_ACh, n_ACh-1), -(n_ACh-1));

% Delay for GCaMP (user's line)
[r_GCaMP, lags_GCaMP] = xcorr(GCaMP_dt, CBV_GCaMP_dt, maxlag, 'coeff');
[~, idx_GCaMP] = max(r_GCaMP);
d_GCaMP = lags_GCaMP(idx_GCaMP);
n_GCaMP = length(GCaMP);
d_GCaMP = max(min(d_GCaMP, n_GCaMP-1), -(n_GCaMP-1));

% Display delays
disp(['Delay NE: ' num2str(d_NE) ' samples (' num2str(d_NE/fs) ' sec)']);
disp(['Delay ACh: ' num2str(d_ACh) ' samples (' num2str(d_ACh/fs) ' sec)']);
disp(['Delay GCaMP: ' num2str(d_GCaMP) ' samples (' num2str(d_GCaMP/fs) ' sec)']);
%% estimate delay using HRF function

[hrf_est, delay_est] = estimate_hrf(GCaMP_dt, CBV_GCaMP_dt, fs);
fprintf('Estimated delay: %.2f seconds\n', delay_est);
figure; plot(hrf_est);

[hrf_est, delay_est] = estimate_hrf(GCaMP_dt, CBV_GCaMP_dt, fs);
fprintf('Estimated delay: %.2f seconds\n', delay_est);
figure; plot(hrf_est);


%% Plot cross-correlations
figure(4);
plot(lags_NE / fs, r_NE, 'b'); hold on;
plot(lags_ACh / fs, r_ACh, 'g');
plot(lags_GCaMP / fs, r_GCaMP, 'r');
title('Normalized Cross-Correlations (Detrended Signals)');
xlabel('Time Lag (seconds)'); ylabel('Correlation Coefficient');
legend('CBV vs NE', 'CBV vs ACh', 'CBV vs GCaMP');
grid on;

%% Step 3: Train and Compare Models on Condition 1
% Model 1: CBV_avg ~ NE
NE_shifted = shift_pad(NE, d_NE);
mdl1 = fitlm(NE_shifted, CBV_avg);
pred1 = predict(mdl1, NE_shifted);
idx1 = ~isnan(pred1) & ~isnan(CBV_avg);
MSE1 = mean((CBV_avg(idx1) - pred1(idx1)).^2);
R2_1 = 1 - sum((CBV_avg(idx1) - pred1(idx1)).^2) / sum((CBV_avg(idx1) - mean(CBV_avg(idx1))).^2);

% Plot for Model 1
figure(1); plot(1:length(CBV_avg), CBV_avg, 'b'); hold on;
plot(1:length(pred1), pred1, 'r--');
text(100,max(CBV_avg),['R Squared =' num2str(R2_1)]);

title('Model 1: Original vs Predicted CBV (Training - NEACh)');
legend('Original CBV', 'Predicted'); xlabel('Samples'); ylabel('Signal'); hold off;

% Model 2: CBV_avg ~ NE + ACh
NE_shifted2 = shift_pad(NE, d_NE);
ACh_shifted = shift_pad(ACh, d_ACh);
X2 = [NE_shifted2, ACh_shifted];
mdl2 = fitlm(X2, CBV_avg);
pred2 = predict(mdl2, X2);
idx2 = ~isnan(pred2) & ~isnan(CBV_avg);
MSE2 = mean((CBV_avg(idx2) - pred2(idx2)).^2);
R2_2 = 1 - sum((CBV_avg(idx2) - pred2(idx2)).^2) / sum((CBV_avg(idx2) - mean(CBV_avg(idx2))).^2);
% pval2 = mdl2.ModelFitVsNullModel.PValue;

% Plot for Model 2
figure(2); plot(1:length(CBV_avg), CBV_avg, 'b'); hold on;
plot(1:length(pred2), pred2, 'r--');
text(100,max(CBV_avg),['R Squared =' num2str(R2_2)]);

title('Model 2: Original vs Predicted CBV (Training - NEACh)');
legend('Original CBV', 'Predicted'); xlabel('Samples'); ylabel('Signal'); hold off;

% Model 3: CBV_GCaMP ~ GCaMP
GCaMP_shifted = shift_pad(GCaMP, d_GCaMP);
mdl3 = fitlm(GCaMP_shifted, CBV_GCaMP);
pred3 = predict(mdl3, GCaMP_shifted);
idx3 = ~isnan(pred3) & ~isnan(CBV_GCaMP);
MSE3 = mean((CBV_GCaMP(idx3) - pred3(idx3)).^2);
R2_3 = 1 - sum((CBV_GCaMP(idx3) - pred3(idx3)).^2) / sum((CBV_GCaMP(idx3) - mean(CBV_GCaMP(idx3))).^2);
% pval3 = mdl3.ModelFitVsNullModel.PValue;

% Plot for Model 3
figure(3); plot(1:length(CBV_GCaMP), CBV_GCaMP, 'b'); hold on;
plot(1:length(pred3), pred3, 'r--');
text(100,max(CBV_GCaMP),['R Squared =' num2str(R2_3)]);

title('Model 3: Original vs Predicted CBV (Training - CaMKIIa)');
legend('Original CBV', 'Predicted'); xlabel('Samples'); ylabel('Signal'); hold off;

% Compare Models
disp('Training Performance (NEACh - Models 1 and 2):');
disp(['Model 1: MSE=' num2str(MSE1) ', R2=' num2str(R2_1)]);
disp(['Model 2: MSE=' num2str(MSE2) ', R2=' num2str(R2_2)]);

% Nested comparison for Models 1 vs 2
% mdl1_refit = fitlm(NE_shifted2, CBV_avg);
% anova_comp12 = anova(mdl1_refit, mdl2);
% disp(['Model 1 vs 2 p-value (anova): ' num2str(anova_comp12.pValue(2))]);

disp('Training Performance (CaMKIIa - Model 3):');
disp(['Model 3: MSE=' num2str(MSE3) ', R2=' num2str(R2_3)]);

%% Step 4: Test on Condition 2 (Sleep Transitions)
transitions = {'AWAKEtoNREM', 'NREMtoAWAKE', 'NREMtoREM', 'REMtoAWAKE'};
for i = 1:length(transitions)
    trans = transitions{i};
    
    % NEACh sleep data
    NE_test = eval(['ModelData.NEACh.Sleep.' trans '.NE_GFP']);
    NE_test = NE_test(:);
    CBV_NE_test = eval(['ModelData.NEACh.Sleep.' trans '.NE_CBV']);
    CBV_NE_test = CBV_NE_test(:);
    ACh_test = eval(['ModelData.NEACh.Sleep.' trans '.ACh_GFP']);
    ACh_test = ACh_test(:);
    CBV_ACh_test = eval(['ModelData.NEACh.Sleep.' trans '.ACh_CBV']);
    CBV_ACh_test = CBV_ACh_test(:);
    CBV_avg_test = (CBV_NE_test + CBV_ACh_test) / 2;
    CBV_avg_test = CBV_avg_test(:);
    
    % Test Model 1
    NE_test_shifted = shift_pad(NE_test, d_NE);
    pred_test1 = predict(mdl1, NE_test_shifted);
    idx_test1 = ~isnan(pred_test1) & ~isnan(CBV_avg_test);
    MSE_test1 = mean((CBV_avg_test(idx_test1) - pred_test1(idx_test1)).^2);
    R2_test1 = 1 - sum((CBV_avg_test(idx_test1) - pred_test1(idx_test1)).^2) / sum((CBV_avg_test(idx_test1) - mean(CBV_avg_test(idx_test1))).^2);
    
    figure(4 + i); subplot(3,1,1); plot(1:length(CBV_avg_test), CBV_avg_test, 'b'); hold on;
    plot(1:length(pred_test1), pred_test1, 'r--'); hold off;
    title(['Model 1: ' trans ' (Test - NEACh)']); legend('Original', 'Predicted');
    
    % Test Model 2
    NE_test_shifted2 = shift_pad(NE_test, d_NE);
    ACh_test_shifted = shift_pad(ACh_test, d_ACh);
    X_test2 = [NE_test_shifted2, ACh_test_shifted];
    pred_test2 = predict(mdl2, X_test2);
    idx_test2 = ~isnan(pred_test2) & ~isnan(CBV_avg_test);
    MSE_test2 = mean((CBV_avg_test(idx_test2) - pred_test2(idx_test2)).^2);
    R2_test2 = 1 - sum((CBV_avg_test(idx_test2) - pred_test2(idx_test2)).^2) / sum((CBV_avg_test(idx_test2) - mean(CBV_avg_test(idx_test2))).^2);
    
    subplot(3,1,2); plot(1:length(CBV_avg_test), CBV_avg_test, 'b'); hold on;
    plot(1:length(pred_test2), pred_test2, 'r--'); hold off;
    title(['Model 2: ' trans ' (Test - NEACh)']); legend('Original', 'Predicted');
    
    % CaMKIIa sleep data
    GCaMP_test = eval(['ModelData.CaMKIIa.Sleep.' trans '.RH_GCaMP']);
    GCaMP_test = GCaMP_test(:);
    CBV_GCaMP_test = eval(['ModelData.CaMKIIa.Sleep.' trans '.RH_CBV']);
    CBV_GCaMP_test = CBV_GCaMP_test(:);
    
    % Test Model 3
    GCaMP_test_shifted = shift_pad(GCaMP_test, d_GCaMP);
    pred_test3 = predict(mdl3, GCaMP_test_shifted);
    idx_test3 = ~isnan(pred_test3) & ~isnan(CBV_GCaMP_test);
    MSE_test3 = mean((CBV_GCaMP_test(idx_test3) - pred_test3(idx_test3)).^2);
    R2_test3 = 1 - sum((CBV_GCaMP_test(idx_test3) - pred_test3(idx_test3)).^2) / sum((CBV_GCaMP_test(idx_test3) - mean(CBV_GCaMP_test(idx_test3))).^2);
    
    subplot(3,1,3); plot(1:length(CBV_GCaMP_test), CBV_GCaMP_test, 'b'); hold on;
    plot(1:length(pred_test3), pred_test3, 'r--'); hold off;
    title(['Model 3: ' trans ' (Test - CaMKIIa)']); legend('Original', 'Predicted');
    
    % Display test performance
    disp(['Test on ' trans ' (NEACh - Models 1 and 2):']);
    disp(['Model 1: MSE=' num2str(MSE_test1) ', R2=' num2str(R2_test1)]);
    disp(['Model 2: MSE=' num2str(MSE_test2) ', R2=' num2str(R2_test2)]);
    disp(['Test on ' trans ' (CaMKIIa - Model 3):']);
    disp(['Model 3: MSE=' num2str(MSE_test3) ', R2=' num2str(R2_test3)]);
end

%% Step 5: Test on Condition 3 (Optogenetic Stimulation - Only Model 3)
GCaMP_opto = ModelData.CaMKIIa.OptoStim.RH_GCaMP(:);
CBV_opto = ModelData.CaMKIIa.OptoStim.RH_CBV(:);

% Test Model 3
GCaMP_opto_shifted = shift_pad(GCaMP_opto, d_GCaMP);
pred_opto = predict(mdl3, GCaMP_opto_shifted);
idx_opto = ~isnan(pred_opto) & ~isnan(CBV_opto);
MSE_opto = mean((CBV_opto(idx_opto) - pred_opto(idx_opto)).^2);
R2_opto = 1 - sum((CBV_opto(idx_opto) - pred_opto(idx_opto)).^2) / sum((CBV_opto(idx_opto) - mean(CBV_opto(idx_opto))).^2);

% Plot for Model 3
figure(9); plot(1:length(CBV_opto), CBV_opto, 'b'); hold on;
plot(1:length(pred_opto), pred_opto, 'r--'); hold off;
title('Model 3: Original vs Predicted CBV (OptoStim Test - CaMKIIa)');
legend('Original CBV', 'Predicted'); xlabel('Samples'); ylabel('Signal');

% Display Opto test performance
disp('Test on OptoStim (CaMKIIa - Model 3):');
disp(['Model 3: MSE=' num2str(MSE_opto) ', R2=' num2str(R2_opto)]);

%% Helper Function
function shifted = shift_pad(signal, d)
    signal = signal(:);  % Ensure column vector
    n = length(signal);
    shifted = NaN(n, 1);  % Initialize with NaN
    if d >= 0  % CBV lags: shift input forward
        shifted(d+1:end) = signal(1:n-d);
    else  % Input lags: shift input backward
        k = -d;
        shifted(1:n-k) = signal(k+1:end);
    end
end
% End of script. Run in MATLAB.