clearvars -EXCEPT AnalysisResults;
close all; 
clc;

%% Prepare training Data
fs = 5;
[z2,p2,k2] = butter(4,1/(fs/2),'low');
[sos2,g2] = zp2sos(z2,p2,k2);


AWAKEtoNREM_CBV = filtfilt(sos2,g2,AnalysisResults.W107.Transitions.AWAKEtoNREM.normVesselDiameter.allTraces.mean);
AWAKEtoNREM_NE = filtfilt(sos2,g2,AnalysisResults.W107.Transitions.AWAKEtoNREM.GRABNE.F.allTraces.mean);

NREMtoAWAKE_CBV = filtfilt(sos2,g2,AnalysisResults.W106.Transitions.NREMtoAwake.normVesselDiameter.allTraces.mean);
NREMtoAWAKE_NE = filtfilt(sos2,g2,AnalysisResults.W106.Transitions.NREMtoAwake.GRABNE.F.allTraces.mean);

NREMtoREM_CBV = filtfilt(sos2,g2,AnalysisResults.W110.Transitions.NREMtoREM.normVesselDiameter.allTraces.mean);
NREMtoREM_NE = filtfilt(sos2,g2,AnalysisResults.W110.Transitions.NREMtoREM.GRABNE.F.allTraces.mean);

REMtoAWAKE_CBV = filtfilt(sos2,g2,AnalysisResults.W079.Transitions.REMtoAwake.normVesselDiameter.allTraces.mean);
REMtoAWAKE_NE = filtfilt(sos2,g2,AnalysisResults.W079.Transitions.REMtoAwake.GRABNE.F.allTraces.mean);

train_NE = cell(1,3);
train_NE{1} = AWAKEtoNREM_NE;
train_NE{2} = NREMtoAWAKE_NE;
train_NE{2} = NREMtoREM_NE;
train_NE{3} = REMtoAWAKE_NE;

train_CBV = cell(1,3);
train_CBV{1} = AWAKEtoNREM_CBV;
train_CBV{2} = NREMtoAWAKE_CBV;
train_CBV{2} = NREMtoREM_CBV;
train_CBV{3} = REMtoAWAKE_CBV;

REMtoAWAKE_CBV_Test = filtfilt(sos2,g2,AnalysisResults.W082.Transitions.REMtoAwake.normVesselDiameter.allTraces.mean);
REMtoAWAKE_NE_Test = filtfilt(sos2,g2,AnalysisResults.W082.Transitions.REMtoAwake.GRABNE.F.allTraces.mean);

test_NE = REMtoAWAKE_NE_Test;
test_CBV = REMtoAWAKE_CBV_Test;

%% Fiberphotometry Data

%{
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

train_NE = cell(1,4);
train_NE{1} = NEStim;
train_NE{2} = AWAKEtoNREM_NE;
train_NE{3} = NREMtoAWAKE_NE;
train_NE{4} = NREMtoREM_NE;
% train_NE{5} = REMtoAWAKE_NE;

train_ACh = cell(1,4);
train_ACh{1} = AChStim;
train_ACh{2} = AWAKEtoNREM_ACh;
train_ACh{3} = NREMtoAWAKE_ACh;
train_ACh{4} = NREMtoREM_ACh;
% train_ACh{5} = REMtoAWAKE_ACh;

train_CBV = cell(1,4);
train_CBV{1} = CBVStim;
train_CBV{2} = AWAKEtoNREM_CBV;
train_CBV{3} = NREMtoAWAKE_CBV;
train_CBV{4} = NREMtoREM_CBV;
% train_CBV{5} = REMtoAWAKE_CBV;

% NEStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP;
% AChStim_L = AnalysisResults.NEACh009.Stim.P_ACh.RPadSol.GFP.GFP;
% CBVStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV;
% 
% REMtoAWAKE_CBV_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
% REMtoAWAKE_NE_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;
% REMtoAWAKE_ACh_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_ACh;
% 
% test_NE = REMtoAWAKE_NE_Test;
% test_CBV = REMtoAWAKE_CBV_Test;
% test_ACh = REMtoAWAKE_ACh_Test;

% test_NE = NEStim_L;
% test_CBV = CBVStim_L;
% test_ACh = AChStim_L;
%}
% clear AnalysisResults

%% NE -> CBV predictor with scaling of both NE and CBV

% fs = 5;                     % sampling rate
% maxLag_sec = 10;             % max lag for cross-correlation
% lambda = 0.01;               % ridge regularization
% init_sec = 10;               % first 10 seconds for scaling
% init_samples = init_sec * fs;
%% NE -> CBV predictor with smoothness penalty + weighted least squares
% clear; clc; close all;

%% ---------------- USER SETTINGS ----------------
fs = 5;                  % sampling rate (Hz)
maxLag_sec = 10;          % max lag for cross-correlation (s)
init_sec = 10;            % seconds from first trial for scaling
lambda0 = 0.01;           % baseline ridge penalty
lambda_s =1e6;           % smoothness penalty (increase for smoother kernels)
use_weights = true;       % whether to upweight transitions
transition_boost = 100;     % weight multiplier for transition samples
transition_window_s = 5; % window in seconds around transition to upweight
%% ---------------- ASSUMED DATA ----------------
% Provide these in the workspace before running:
% train_NE (cell array, each cell is a column vector)
% train_CBV (cell array)
% test_NE  (column vector)
% test_CBV (column vector)
% Example names used later: train_NE, train_CBV, test_NE, test_CBV

%% ---------------- Step 0: Compute scaling from first 10 s of first trial
init_samples = round(init_sec * fs);
if length(train_NE{1}) < init_samples
    error('First training trial is shorter than init_sec (%d samples).', init_samples);
end

NE_init  = train_NE{1}(1:init_samples);
CBV_init = train_CBV{1}(1:init_samples);

mean_NE = mean(NE_init);
std_NE  = std(NE_init);
mean_CBV = mean(CBV_init);
std_CBV  = std(CBV_init);

%% ---------------- Step 1: Cross-correlation & average lag (using scaled signals)
maxLag_samples = round(maxLag_sec * fs);
lags_vec = -maxLag_samples:maxLag_samples;

NE0  = (train_NE{1}(:) - mean_NE) / std_NE;
CBV0 = (train_CBV{1}(:) - mean_CBV) / std_CBV;

[cc_NE, lags_NE] = xcorr(NE0 - mean(NE0), CBV0 - mean(CBV0), maxLag_samples, 'coeff');
[~, idx_NE] = max(abs(cc_NE));
avg_lag = lags_NE(idx_NE);
fprintf('Average lag = %d samples (%.3f s)\n', avg_lag, avg_lag/fs);

%% ---------------- Step 2: Determine lag window from half-max width
width_NE = halfmax_width(cc_NE);
lag_window_before = round(width_NE/2);
lag_window_after  = round(width_NE/2);
fprintf('Lag window (samples): before=%d, after=%d  (%.2f s, %.2f s)\n', ...
    lag_window_before, lag_window_after, lag_window_before/fs, lag_window_after/fs);

lag_samples_vec = (avg_lag - lag_window_before):(avg_lag + lag_window_after);
nLags = numel(lag_samples_vec);

%% ---------------- Step 3: Build training lagged matrix (scaled NE, scaled CBV)
X_train = [];
y_train = [];

for tr = 1:numel(train_NE)
    NE_tr = (train_NE{tr}(:) - mean_NE) / std_NE;   % scaled NE
    CBV_tr = (train_CBV{tr}(:) - mean_CBV) / std_CBV; % scaled CBV
    
    X_NE = build_lag_matrix(NE_tr, lag_samples_vec); % N x nLags
    
    minLen = min([size(X_NE,1), length(CBV_tr)]);
    X_temp = X_NE(1:minLen, :);
    y_temp = CBV_tr(1:minLen);
    
    validRows = all(~isnan(X_temp),2);
    X_train = [X_train; X_temp(validRows,:)];
    y_train = [y_train; y_temp(validRows)];
end

Ntrain = size(X_train,1);
P = size(X_train,2); % equals nLags for NE-only

if Ntrain < P
    warning('Fewer training rows (%d) than predictors (%d). Consider reducing lag window.', Ntrain, P);
end

%% ---------------- Step 4: Build smoothness operator D (first-difference) block-diagonal
% first-difference operator (nLags-1) x nLags
Dsingle = zeros(nLags-1, nLags);
for i = 1:(nLags-1)
    Dsingle(i,i)   = -1;
    Dsingle(i,i+1) =  1;
end
Dbig = Dsingle;  % for NE-only case
%% ---------------- Step 5: Build sample weights W to emphasize transitions (optional)
W_vec = ones(Ntrain,1);
if use_weights
    % compute absolute derivative of y_train (scaled CBV)
    ygrad = abs([0; diff(y_train)]);
    thr = prctile(ygrad, 80); % top 20% magnitude = transitions
    high_idx = find(ygrad >= thr);
    window_samples = round(transition_window_s * fs);
    mask = false(Ntrain,1);
    for k = 1:numel(high_idx)
        idx0 = high_idx(k);
        lo = max(1, idx0 - window_samples);
        hi = min(Ntrain, idx0 + window_samples);
        mask(lo:hi) = true;
    end
    W_vec(mask) = transition_boost;
end
W = spdiags(W_vec,0,Ntrain,Ntrain); % sparse diagonal weights

%% ---------------- Step 6: Solve weighted + smooth ridge analytically
% Regularization matrices
Reg = lambda0 * speye(P);
if ~isempty(Dbig)
    Reg = Reg + lambda_s * (Dbig' * Dbig);
end

A = X_train' * W * X_train + Reg;
b = X_train' * W * y_train;

% Solve safely (backslash)
beta = A \ b;  % P x 1

% diagnostics
fprintf('Training: ||beta|| = %.4g, ||D beta|| = %.4g\n', norm(beta), isempty(Dbig) && 0 || norm(Dbig*beta));

%% ---------------- Step 7: Build test lagged matrix (scaled) and predict
% for Some data scalling needs to be independent
NE_init = test_NE(1:init_samples);
CBV_init = test_CBV(1:init_samples);

mean_train_NE = mean(NE_init);
std_train_NE  = std(NE_init);

mean_train_CBV = mean(CBV_init);
std_train_CBV  = std(CBV_init);


NE_test_s = (test_NE(:) - mean_NE) / std_NE;
CBV_test_s = (test_CBV(:) - mean_CBV) / std_CBV;

X_NE_test = build_lag_matrix(NE_test_s, lag_samples_vec);
minLen = min([size(X_NE_test,1), length(CBV_test_s)]);
X_test = X_NE_test(1:minLen,:);
y_test = CBV_test_s(1:minLen);

validRows = all(~isnan(X_test),2);
X_test = X_test(validRows,:);
y_test = y_test(validRows);

yhat_scaled = X_test * beta;

% rescale to original CBV units
yhat = yhat_scaled * std_CBV + mean_CBV;
y_test_orig = y_test * std_CBV + mean_CBV;

R2 = 1 - sum((y_test_orig - yhat).^2)/sum((y_test_orig - mean(y_test_orig)).^2);
r = corr(yhat, y_test_orig);
fprintf('Test results: R^2 = %.4f, corr = %.4f\n', R2, r);

%% ---------------- Step 8: Plots
figure('Name','Prediction'); 
plot(y_test_orig,'k','LineWidth',1.5); hold on;
plot(yhat,'r','LineWidth',1.5);
xlabel('Sample'); ylabel('CBV (original units)'); legend('Actual','Predicted');
title(sprintf('Prediction (R^2=%.3f, corr=%.3f)', R2, r));

% impulse response: convert beta back to original units
% beta is for scaled NE -> scaled CBV: to get response in original units:
% IR = beta * (std_CBV / std_NE)
if std_NE == 0
    IR = beta * std_CBV; % avoid divide by zero
else
    IR = beta * (std_CBV / std_NE);
end

figure('Name','Impulse Response');
plot(lag_samples_vec / fs, IR, 'b','LineWidth',2);
xlabel('Lag (s)'); ylabel('Weight (CBV units per NE unit)');
title('Impulse Response (NE -> CBV)');


%%
eigvals = eig(X_train'*X_train);
max_eig = max(eigvals);
fprintf('Largest eigenvalue of X''X is %.3e\n', max_eig);

%% ---------------- Helper functions ----------------
function X = build_lag_matrix(x, lag_samples_vec)
    N = length(x);
    nL = numel(lag_samples_vec);
    X = nan(N, nL);
    x = x(:);
    for ii = 1:nL
        lag = lag_samples_vec(ii);
        if lag >= 0
            idx_src = 1:min(N, N - lag);
            idx_tgt = (1+lag):(lag + numel(idx_src));
        else
            lag2 = -lag;
            idx_src = (1+lag2):N;
            idx_tgt = 1:numel(idx_src);
        end
        if ~isempty(idx_src) && ~isempty(idx_tgt)
            X(idx_tgt, ii) = x(idx_src);
        end
    end
end

function w = halfmax_width(cc)
    max_cc = max(cc);
    half_cc = max_cc / 2;
    idx = find(cc >= half_cc);
    if isempty(idx)
        w = 1;
    else
        w = idx(end) - idx(1) + 1;
    end
end
