% SCRIPT to correct for hemodynamic artifacts in fiber photometry data
%
% This script uses a regularized multiple linear regression model (Ridge)
% to learn a robust temporal filter from a control fluorescent signal (GFP) 
% and a cerebral blood volume (CBV) signal. It then uses this filter to 
% remove artifacts from a GCaMP signal.
%
% CHANGES:
% - Replaced 'circshift' with a proper NaN-padded method for creating lagged
%   regressors to prevent wrap-around artifacts.
% - Switched to Ridge Regression ('ridge') instead of the standard backslash
%   operator to create a more robust and less over-fit model.

%% 1. Load Data
% Make sure the .mat files are in your MATLAB path.
try
    load('Whisk_GFP_Data.mat');  
    load('WhiskData.mat');     
    disp('Data loaded successfully.');
catch ME
    error('Could not load the .mat files. Please ensure Whisk_GFP_Data.mat and WhiskData.mat are in the MATLAB path.');
end

% Extract data into column vectors
GFP       = Whisk_GFP_Data.ShortWhisks.GFP.GFP(:);
CBV_GFP   = Whisk_GFP_Data.ShortWhisks.CBV.CBV(:);
GCaMP     = WhiskData.Whisk_CaMk(:);
CBV_GCaMP = WhiskData.Whisk_CBV(:);

% Ensure all vectors are the same length, trimming if necessary
minLength = min([length(GFP), length(CBV_GFP), length(GCaMP), length(CBV_GCaMP)]);
GFP = GFP(1:minLength);
CBV_GFP = CBV_GFP(1:minLength);
GCaMP = GCaMP(1:minLength);
CBV_GCaMP = CBV_GCaMP(1:minLength);

%% 2. Find Central Time Lag
% We use cross-correlation to find the central point of the hemodynamic
% response to build our analysis window around.
maxLagSamples = 100; 
[c, lags] = xcorr(GFP, CBV_GFP, maxLagSamples, 'coeff');
[~, I] = max(abs(c));
centralLag = lags(I);
fprintf('Central lag found: %d samples\n', centralLag);

%% 3. Build a Multiple Linear Regression Model (Improved Method)

% Define a window of lags around the central lag (e.g., +/- 30 samples)
% A slightly wider window might capture dynamics better.
lagWindow = -30:30;
lagsToTest = centralLag + lagWindow;

% --- Create a properly lagged design matrix for GFP ---
% This function creates a matrix where each column is a shifted version of
% the input signal, padded with NaNs to avoid wrap-around artifacts.
[X_gfp, valid_rows_gfp] = create_lag_matrix(CBV_GFP, lagsToTest);
y_gfp_valid = GFP(valid_rows_gfp);

% --- Use Ridge Regression to find a robust filter ---
% Ridge regression is better than standard regression when regressors
% (the lagged signals) are correlated, and it prevents overfitting.
% A small non-zero value for k adds regularization.
k = 0.5; 
b = ridge(y_gfp_valid, X_gfp, k);

% The learned filter is the set of coefficients for the lagged regressors
% The first coefficient in 'b' from ridge() is the intercept.
intercept = b(1);
learned_filter = b(2:end);

%% 4. Predict the Hemodynamic Artifact in the GCaMP Channel
% Create the same design matrix using the CBV_GCaMP signal
[X_gcamp, ~] = create_lag_matrix(CBV_GCaMP, lagsToTest);

% Predict the artifact by applying the learned filter.
% Note: The prediction will have NaNs at the edges, which is expected.
gcamp_artifact_predicted = X_gcamp * learned_filter + intercept;

%% 5. Correct the GCaMP Signal
% Subtract the predicted artifact from the original GCaMP signal.
gcamp_corrected = GCaMP - gcamp_artifact_predicted;

%% 6. Visualize the Results

time = (1:length(GCaMP))'; 
figure('Name', 'Hemodynamic Artifact Correction Results (Ridge MLR Model)', 'NumberTitle', 'off', 'Color', 'w', 'Position', [100 100 800 1000]);

% Subplot 1: Show the learned temporal filter (Hemodynamic Response)
subplot(4, 1, 1);
plot(lagWindow, learned_filter, '-o', 'MarkerFaceColor', 'b');
title('Step 1: Learned Hemodynamic Response Filter (Ridge)');
xlabel('Lag relative to central lag (samples)');
ylabel('Weight');
grid on;
xline(0, 'r--', 'DisplayName', 'Central Lag');

% Subplot 2: Show the quality of the model fit on the GFP data
subplot(4, 1, 2);
gfp_artifact_predicted = X_gfp * learned_filter + intercept;
plot(time(valid_rows_gfp), y_gfp_valid, 'Color', [0.5 0.5 0.5], 'DisplayName', 'Original GFP');
hold on;
plot(time(valid_rows_gfp), gfp_artifact_predicted, 'r', 'DisplayName', 'Predicted Artifact');
title('Step 2: Model Fit on GFP Data');
xlabel('Time (samples)');
ylabel('Signal');
legend show;
grid on;

% Subplot 3: Show the original GCaMP and the new predicted artifact
subplot(4, 1, 3);
plot(time, GCaMP, 'b', 'DisplayName', 'Original GCaMP');
hold on;
plot(time, gcamp_artifact_predicted, 'r', 'DisplayName', 'Predicted Artifact (Ridge Model)');
title('Step 3: Predicted Artifact in GCaMP Channel');
xlabel('Time (samples)');
ylabel('Signal');
legend show;
grid on;

% Subplot 4: Compare the Original and Corrected GCaMP signals
subplot(4, 1, 4);
plot(time, GCaMP, 'b', 'DisplayName', 'Original GCaMP');
hold on;
plot(time, gcamp_corrected, 'g', 'LineWidth', 1.5, 'DisplayName', 'Corrected GCaMP');
title('Step 4: Final Corrected GCaMP Signal');
xlabel('Time (samples)');
ylabel('Signal');
legend show;
grid on;

%% Helper Function
function [X, valid_rows] = create_lag_matrix(signal_vector, lags)
    % Creates a design matrix X from a signal vector for multiple regression.
    % Each column of X is a time-shifted version of the signal.
    % Shifting is done by padding with NaNs, not circular shifting.
    
    numSamples = length(signal_vector);
    numLags = length(lags);
    X_uncleaned = NaN(numSamples, numLags);

    for i = 1:numLags
        lag = lags(i);
        shifted_signal = NaN(size(signal_vector));
        if lag >= 0
            % Positive lag: shift signal forward (down)
            shifted_signal(lag+1:end) = signal_vector(1:end-lag);
        else
            % Negative lag: shift signal backward (up)
            shifted_signal(1:end+lag) = signal_vector(1-lag:end);
        end
        X_uncleaned(:, i) = shifted_signal;
    end
    
    % Find rows that have no NaNs (i.e., where the full lag window fits)
    valid_rows_mask = all(~isnan(X_uncleaned), 2);
    X = X_uncleaned(valid_rows_mask, :);
    valid_rows = find(valid_rows_mask);
end

