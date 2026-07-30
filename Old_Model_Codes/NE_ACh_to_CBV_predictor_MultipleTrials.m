%% NE + ACh -> CBV prediction with ridge regression
% Ready-to-run version (multi-trial training + arbitrary test trial)
% Author: ChatGPT

clearvars -EXCEPT AnalysisResults;
close all; clc;
%% Prepare training Data

NEStim = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP(1:900);
CBVStim = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV(1:900);

AWAKEtoNREM_CBV = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.NE_CBV;
AWAKEtoNREM_NE = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_NE;

NREMtoAWAKE_CBV = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
NREMtoAWAKE_NE = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;

NREMtoREM_CBV = AnalysisResults.NEACh009.Transitions.NREMtoREM.NE_CBV;
NREMtoREM_NE = AnalysisResults.NEACh009.Transitions.NREMtoREM.GRAB_NE;

REMtoAWAKE_CBV = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
REMtoAWAKE_NE = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;


AChStim = AnalysisResults.NEACh009.Stim.P_ACh.RPadSol.GFP.GFP(1:900);

AWAKEtoNREM_ACh = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_ACh;

NREMtoAWAKE_ACh = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_ACh;

NREMtoREM_ACh = AnalysisResults.NEACh009.Transitions.NREMtoREM.GRAB_ACh;

REMtoAWAKE_ACh = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_ACh;

train_NE = cell(1,5);
train_NE{1} = NEStim;
train_NE{2} = AWAKEtoNREM_NE;
train_NE{3} = NREMtoAWAKE_NE;
train_NE{4} = NREMtoREM_NE;
train_NE{5} = REMtoAWAKE_NE;

train_ACh = cell(1,5);
train_ACh{1} = AChStim;
train_ACh{2} = AWAKEtoNREM_ACh;
train_ACh{3} = NREMtoAWAKE_ACh;
train_ACh{4} = NREMtoREM_ACh;
train_ACh{5} = REMtoAWAKE_ACh;

train_CBV = cell(1,5);
train_CBV{1} = CBVStim;
train_CBV{2} = AWAKEtoNREM_CBV;
train_CBV{3} = NREMtoAWAKE_CBV;
train_CBV{4} = NREMtoREM_CBV;
train_CBV{5} = REMtoAWAKE_CBV;

NEStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP;
AChStim_L = AnalysisResults.NEACh009.Stim.P_ACh.RPadSol.GFP.GFP;
CBVStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV;

REMtoAWAKE_CBV_Test = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
REMtoAWAKE_NE_Test = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;
REMtoAWAKE_ACh_Test = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_ACh;

% test_NE = REMtoAWAKE_NE_Test;
% test_CBV = REMtoAWAKE_CBV_Test;
% test_ACh = REMtoAWAKE_ACh_Test;

test_NE = NEStim_L;
test_CBV = CBVStim_L;
test_ACh = AChStim_L;
%% ---------------- USER INPUTS ----------------
fs = 30;                    % sampling rate (Hz)
maxLag_sec = 10;            % max lag to consider for cross-corr
lag_window_before_peak = 2; % sec before peak lag
lag_window_after_peak  = 8; % sec after peak lag
force_causal = true;        % enforce nonnegative lags
kfolds = 5;                 % cross-validation folds
%% ---------------- STEP 1: CROSS-CORR (NE vs CBV, trial 1 with fallback) ----------------
[cc_vec, lags_samples] = xcorr(train_NE{1}-nanmean(train_NE{1}), train_CBV{1}-nanmean(train_CBV{1}), ...
    round(maxLag_sec*fs), 'coeff');
lags_sec = lags_samples / fs;
[~, peak_idx] = max(abs(cc_vec));
peak_lag_samples = lags_samples(peak_idx);
peak_lag_sec = peak_lag_samples / fs;
fprintf('Peak lag from trial 1 = %.3f s\n', peak_lag_sec);

lag_start_sec = peak_lag_sec - lag_window_before_peak;
lag_end_sec   = peak_lag_sec + lag_window_after_peak;
if force_causal
    lag_start_sec = max(0, lag_start_sec);
end
lag_seconds_vec = (round(lag_start_sec*fs):round(lag_end_sec*fs)) ./ fs;
lag_samples_vec = round(lag_seconds_vec*fs);

%% ---------------- STEP 2: BUILD TRAINING DESIGN MATRIX ----------------
X_train = [];
y_train = [];

for tr = 1:numel(train_NE)
    NEsig  = train_NE{tr};
    AChsig = train_ACh{tr};
    CBVsig = train_CBV{tr};
    N = length(CBVsig);

    % build lagged predictors
    X_NE  = lag_matrix(NEsig, lag_samples_vec);
    X_ACh = lag_matrix(AChsig, lag_samples_vec);

    % concatenate predictors (columns = lags*2)
    X = [X_NE X_ACh];
    y = CBVsig;

    % remove rows with NaNs
    validRows = all(~isnan(X),2) & ~isnan(y);
    X = X(validRows,:);
    y = y(validRows);

    X_train = [X_train; X];
    y_train = [y_train; y];
end

%% ---------------- STEP 3: CROSS-VALIDATED RIDGE REGRESSION ----------------
lambda_grid = logspace(-4, 2, 40);
MSE = zeros(size(lambda_grid));

cv = cvpartition(length(y_train), 'KFold', kfolds);

for i = 1:numel(lambda_grid)
    lam = lambda_grid(i);
    mse_fold = zeros(cv.NumTestSets,1);
    for k = 1:cv.NumTestSets
        trIdx = training(cv,k); teIdx = test(cv,k);
        Xtr = zscore(X_train(trIdx,:),0,1);
        ytr = y_train(trIdx) - mean(y_train(trIdx));
        Xte = (X_train(teIdx,:) - mean(X_train(trIdx,:))) ./ std(X_train(trIdx,:),0,1);
        yte = y_train(teIdx) - mean(y_train(trIdx));
        % ridge closed form
        B = (Xtr' * Xtr + lam * eye(size(Xtr,2))) \ (Xtr' * ytr);
        yhat = Xte * B;
        mse_fold(k) = mean((yte - yhat).^2);
    end
    MSE(i) = mean(mse_fold);
end

[~, best_idx] = min(MSE);
lambda = lambda_grid(best_idx);
fprintf('Best lambda = %.5f\n', lambda);

% retrain on all training data
Xz = zscore(X_train,0,1);
yz = y_train - mean(y_train);
B = (Xz' * Xz + lambda * eye(size(Xz,2))) \ (Xz' * yz);

%% ---------------- STEP 4: TEST PREDICTION ----------------
Xtest_NE  = lag_matrix(test_NE, lag_samples_vec);
Xtest_ACh = lag_matrix(test_ACh, lag_samples_vec);
Xtest = [Xtest_NE Xtest_ACh];
validRows = all(~isnan(Xtest),2) & ~isnan(test_CBV);
Xtest = Xtest(validRows,:);
ytest = test_CBV(validRows);

% apply same scaling as training
Xtest = (Xtest - mean(X_train)) ./ std(X_train,0,1);
ytest_z = ytest - mean(y_train);

yhat = Xtest * B;

% metrics
SS_res = sum((ytest_z - yhat).^2);
SS_tot = sum((ytest_z - mean(ytest_z)).^2);
R2 = 1 - SS_res/SS_tot;
r = corr(yhat, ytest_z);
fprintf('Test R^2 = %.3f, corr = %.3f\n', R2, r);

%% ---------------- STEP 5: PLOTS ----------------
% Actual vs predicted
figure;
plot(ytest_z,'k','LineWidth',1.5); hold on;
plot(yhat,'r','LineWidth',1.5);
xlabel('Samples'); ylabel('CBV (z-scored)');
legend('Actual','Predicted');
title(sprintf('Prediction (R^2=%.3f, r=%.3f)', R2, r));

% Impulse responses (NE and ACh)
nLags = numel(lag_samples_vec);
B_NE  = B(1:nLags);
B_ACh = B(nLags+1:end);

figure;
subplot(2,1,1);
plot(lag_seconds_vec,B_NE,'b','LineWidth',2);
xlabel('Lag (s)'); ylabel('Weight');
title('Impulse Response: NE -> CBV');
subplot(2,1,2);
plot(lag_seconds_vec,B_ACh,'g','LineWidth',2);
xlabel('Lag (s)'); ylabel('Weight');
title('Impulse Response: ACh -> CBV');

%% ---------------- STEP 6: RIDGE PATH HEATMAPS ----------------
% recompute ridge paths for visualization
lambda_grid = logspace(-4,2,40);
B_path = zeros(length(B),numel(lambda_grid));
Xz = zscore(X_train,0,1); yz = y_train - mean(y_train);

for i = 1:numel(lambda_grid)
    lam = lambda_grid(i);
    B_path(:,i) = (Xz' * Xz + lam * eye(size(Xz,2))) \ (Xz' * yz);
end

B_NE_path  = B_path(1:nLags,:);
B_ACh_path = B_path(nLags+1:end,:);

figure;
subplot(1,2,1);
imagesc(log10(lambda_grid), lag_seconds_vec, B_NE_path);
colorbar; set(gca,'YDir','normal');
xlabel('log_{10}(\lambda)'); ylabel('Lag (s)');
title('Ridge Path: NE Weights');
hold on; plot(log10(lambda)*[1 1],[lag_seconds_vec(1) lag_seconds_vec(end)],'r--','LineWidth',2);

subplot(1,2,2);
imagesc(log10(lambda_grid), lag_seconds_vec, B_ACh_path);
colorbar; set(gca,'YDir','normal');
xlabel('log_{10}(\lambda)'); ylabel('Lag (s)');
title('Ridge Path: ACh Weights');
hold on; plot(log10(lambda)*[1 1],[lag_seconds_vec(1) lag_seconds_vec(end)],'r--','LineWidth',2);

%% ---------------- HELPER: LAG MATRIX ----------------
function X = lag_matrix(x, lag_samples_vec)
    N = length(x);
    nLags = numel(lag_samples_vec);
    X = nan(N, nLags);
    for i = 1:nLags
        lag = lag_samples_vec(i);
        if lag >= 0
            X(1+lag:end,i) = x(1:end-lag);
        else
            X(1:end+lag,i) = x(1-lag:end);
        end
    end
end
