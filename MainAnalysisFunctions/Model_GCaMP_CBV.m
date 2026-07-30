clc; close all

%% === PHASE 1: ESTIMATE BEST LAG FROM STIMULATION DATA ===
GCaMP_stim = AnalysisResults.NEACh061.Stim.P_NE.LPadSol.GFP.GFP;
CBV_stim   = AnalysisResults.NEACh061.Stim.P_NE.LPadSol.CBV.CBV;

GCaMP_stim = GCaMP_stim(:);
CBV_stim = CBV_stim(:);
T_stim = length(CBV_stim);

assert(isequal(length(GCaMP_stim), T_stim), 'GCaMP and CBV must be the same length');

maxLag = 300;  % adjust as needed based on sampling rate
[xcorr_vals, lags] = xcorr(GCaMP_stim, CBV_stim, maxLag, 'coeff');
[~, max_idx] = max(abs(xcorr_vals));
best_lag = lags(max_idx);

fprintf('Max cross-correlation at lag = %d samples\n', best_lag);

% Optional: Plot cross-correlation
figure;
plot(lags, xcorr_vals, 'k');
xlabel('Lag (samples)'); ylabel('Cross-correlation');
title('GCaMP vs CBV (Stimulation)'); grid on;
line([best_lag best_lag], ylim, 'Color', 'r', 'LineStyle', '--');
text(best_lag, xcorr_vals(max_idx), sprintf(' max = %.2f', xcorr_vals(max_idx)), 'Color', 'r');

%% === PHASE 2: APPLY LAGGED MODEL TO DIFFERENT DATA (TRANSITIONS) ===
GCaMP = AnalysisResults.NEACh061.Transitions.NREMtoAWAKE.GRAB_NE;
CBV   = AnalysisResults.NEACh061.Transitions.NREMtoAWAKE.NE_CBV;

GCaMP = GCaMP(:);
CBV = CBV(:);
T = length(CBV);

assert(isequal(length(GCaMP), T), 'GCaMP and CBV must be the same length');

% Use only non-negative lags (for prediction)
L = abs(best_lag);  % Don't use negative lag (non-causal)
fprintf('Using L = %d non-negative lags\n', L);

valid_start = L + 1;
Y = CBV(valid_start:end);  % Response variable

% Build lagged design matrix
X = zeros(T - L, L + 1);
for lag = 0:L
    X(:, lag + 1) = GCaMP(valid_start - lag : T - lag);
end

% Add intercept
X_with_intercept = [X, ones(size(X,1),1)];

% Check rank and handle safely
r = rank(X_with_intercept);
if r < size(X_with_intercept, 2)
    warning('Design matrix is rank deficient. Using pseudoinverse for stable solution.');
end

% Fit model using pseudoinverse
beta = pinv(X_with_intercept) * Y;
Y_pred = X_with_intercept * beta;

% R² calculation
R2 = 1 - sum((Y - Y_pred).^2) / sum((Y - mean(Y)).^2);
fprintf('GCaMP-based CBV prediction: R² = %.4f\n', R2);

% Plot actual vs predicted
figure;
plot(Y, 'k', 'DisplayName', 'Actual CBV'); hold on;
plot(Y_pred, 'r', 'DisplayName', 'Predicted CBV');
xlabel('Time'); ylabel('CBV');
legend; title(sprintf('CBV Predicted from Lagged GCaMP (L = %d)', L));

% Plot impulse response
lags_used = 0:L;
impulse_response = beta(1:end-1);  % exclude intercept
figure;
stem(lags_used, impulse_response, 'filled');
xlabel('Lag (samples)'); ylabel('Weight');
title('Impulse Response: GCaMP → CBV');
grid on;
