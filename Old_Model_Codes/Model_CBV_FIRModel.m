%%
clc; close all;
clearvars -except ModelData

Fs = 30; % sampling frequency (Hz)
StartIdx =  10*Fs + 1;
EndIdx =  30*Fs;

NE  = ModelData.NEACh.WhiskerStim.NE_GFP (StartIdx:  EndIdx) ;   % example NE signal (30 sec @ 30Hz)
% CBV = mean(cat(1,ModelData.NEACh.WhiskerStim.Combined_CBV (StartIdx:  EndIdx), ModelData.CaMKIIa.WhiskerStim.Combined_CBV (StartIdx:  EndIdx))) ; 
CBV = ModelData.NEACh.WhiskerStim.Combined_CBV (StartIdx:  EndIdx); 

GCaMP = ModelData.CaMKIIa.WhiskerStim.RH_GCaMP (StartIdx:  EndIdx) ;
%% Ensure column vectors
NE = NE(:);   % N x 1
CBV = CBV(:); % N x 1
GCaMP = GCaMP(:);
%%

N = length(CBV);  % number of time points
%% --- Calculate optimal lag between predictor and CBV ---
max_lag = 5*Fs; % maximum lag to test (in samples)

% --- NE lag calculation ---
[c_ne, lags_ne] = xcorr(CBV - nanmean(CBV), NE - nanmean(NE), max_lag, 'coeff');
[~, idx_max] = max(c_ne);
optimal_lag_NE = lags_ne(idx_max);
fprintf('Optimal NE lag: %d samples\n', optimal_lag_NE);

% Shift NE according to lag
if optimal_lag_NE > 0
    NE_shifted = [nan(optimal_lag_NE,1); NE(1:end-optimal_lag_NE)];
elseif optimal_lag_NE < 0
    NE_shifted = [NE(-optimal_lag_NE+1:end); nan(-optimal_lag_NE,1)];
else
    NE_shifted = NE;
end

% --- GCaMP lag calculation ---
[c_gcamp, lags_gcamp] = xcorr(CBV - nanmean(CBV), GCaMP - nanmean(GCaMP), max_lag, 'coeff');
[~, idx_max] = max(c_gcamp);
optimal_lag_GCaMP = optimal_lag_NE;% lags_gcamp(idx_max);
fprintf('Optimal GCaMP lag: %d samples\n', optimal_lag_GCaMP);

% Shift GCaMP according to lag
if optimal_lag_GCaMP > 0
    GCaMP_shifted = [nan(optimal_lag_GCaMP,1); GCaMP(1:end-optimal_lag_GCaMP)];
elseif optimal_lag_GCaMP < 0
    GCaMP_shifted = [GCaMP(-optimal_lag_GCaMP+1:end); nan(-optimal_lag_GCaMP,1)];
else
    GCaMP_shifted = GCaMP;
end


%% Combine predictors and add intercept
X = [ones(N,1), NE_shifted, GCaMP_shifted];

%% Remove rows with NaNs (due to lagging)
valid_idx = all(~isnan(X),2) & ~isnan(CBV);
X_clean = X(valid_idx,:);
CBV_clean = CBV(valid_idx);

%% Fit linear regression
theta = X_clean\CBV_clean;  % theta(1) = intercept

%% Extract FIR weights
% beta_NE = theta(2:1+max_lag_NE);
% gamma_GCaMP = theta(2+max_lag_NE:end);

%% Predict CBV using fitted model
CBV_pred = X_clean * theta;

%% Calculate prediction error metrics
residuals = CBV_clean - CBV_pred;
RMSE = sqrt(mean(residuals.^2));
R2 = 1 - sum(residuals.^2)/sum((CBV_clean - mean(CBV_clean)).^2);

fprintf('Prediction RMSE: %.4f\n', RMSE);
fprintf('Prediction R²: %.4f\n', R2);

%% Plot FIR kernels
% figure;
% subplot(2,1,1);
% plot(0:max_lag_NE-1, beta_NE, 'r', 'LineWidth', 2);
% xlabel('Lag'); ylabel('Beta NE'); title('NE FIR kernel');
% 
% subplot(2,1,2);
% plot(0:max_lag_GCaMP-1, gamma_GCaMP, 'b', 'LineWidth', 2);
% xlabel('Lag'); ylabel('Gamma GCaMP'); title('GCaMP FIR kernel');

%% Plot predicted vs actual CBV
figure;
plot(CBV_clean, 'k', 'LineWidth', 1.5); hold on;
plot(CBV_pred, 'r', 'LineWidth', 1.5);
legend('Actual CBV','Predicted CBV'); xlabel('Time'); ylabel('CBV');
title(sprintf('CBV Prediction (R^2=%.2f, RMSE=%.2f)', R2, RMSE));
