clc; close all;clear all
load('ModelData.mat')

% --- Input signals ---
% Replace with your own signals
% NE and CBV must be column vectors of same length
NE  = ModelData.NEACh.WhiskerStim.NE_GFP  ;   % example NE signal (30 sec @ 30Hz)
CBV = ModelData.NEACh.WhiskerStim.NE_CBV; % example CBV with ~0.5s delay

Fs = 30; % sampling frequency (Hz)
%% Step 1: Compute delay using cross-correlation
[xc,lags] = xcorr(detrend(CBV,'constant'), detrend(NE,'constant'), 'coeff'); 
[~,I] = max(xc);       % index of max correlation
bestLag = lags(I);            % lag in samples
delay_sec = bestLag/Fs;       % convert to seconds

fprintf('Estimated delay: %d samples = %.3f seconds\n', bestLag, delay_sec);
%% Plot cross-correlation
figure;
plot(lags/Fs, xc, 'k', 'LineWidth', 1.5);
hold on;
xline(delay_sec,'r')
xlabel('Lag (s)');
ylabel('Correlation');
title('Cross-correlation between CBV and NE');
text(-20,0,['Delay is ' num2str(delay_sec)])
% grid on;
%% Step 2: Shift NE by delay
NE_delayed = circshift(NE, bestLag);

% To avoid edge effects, set wrapped values to NaN
if bestLag > 0
    NE_delayed(1:bestLag) = NaN;
elseif bestLag < 0
    NE_delayed(end+bestLag+1:end) = NaN;
end

%% Step 3: Linear model CBV ~ alpha + beta*NE_delayed
validIdx = ~isnan(NE_delayed);

tbl = table(NE_delayed(validIdx), CBV(validIdx), ...
            'VariableNames', {'NE_delayed','CBV'});

mdl = fitlm(tbl, 'CBV ~ NE_delayed');  % regression model

% Prediction
CBV_pred = NaN(size(CBV));
CBV_pred(validIdx) = predict(mdl, tbl);

% disp(mdl)  % prints alpha (Intercept) and beta

alpha = mdl.Coefficients.Estimate(1);   % Intercept
beta  = mdl.Coefficients.Estimate(2);   % Slope for NE_delayed

% (Optional) 95% CIs and p-values
alpha_CI = coefCI(mdl);
beta_CI  = coefCI(mdl);
alpha_p  = mdl.Coefficients.pValue(1);
beta_p   = mdl.Coefficients.pValue(2);

%% Step 4: Plot predicted vs actual CBV
figure;
plot((1:length(CBV))/Fs, CBV, 'b', 'LineWidth', 1.5); hold on;
plot((1:length(CBV))/Fs, CBV_pred, 'r--', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Signal');
legend('Actual CBV', 'Predicted CBV');
title('CBV Prediction from Delayed NE');
grid on;

%% Step 5: Compute prediction error
mse = mean((CBV(validIdx) - CBV_pred(validIdx)).^2);
fprintf('Mean Squared Prediction Error = %.4f\n', mse);

