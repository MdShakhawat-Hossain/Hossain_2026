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

train_NE = cell(1,4);
train_NE{1} = AWAKEtoNREM_NE;
train_NE{2} = NREMtoAWAKE_NE;
train_NE{3} = NREMtoREM_NE;
train_NE{4} = REMtoAWAKE_NE;

train_CBV = cell(1,4);
train_CBV{1} = AWAKEtoNREM_CBV;
train_CBV{2} = NREMtoAWAKE_CBV;
train_CBV{3} = NREMtoREM_CBV;
train_CBV{4} = REMtoAWAKE_CBV;

REMtoAWAKE_CBV_Test = filtfilt(sos2,g2,AnalysisResults.W107.Transitions.REMtoAwake.normVesselDiameter.allTraces.mean);
REMtoAWAKE_NE_Test = filtfilt(sos2,g2,AnalysisResults.W107.Transitions.REMtoAwake.GRABNE.F.allTraces.mean);

test_NE = REMtoAWAKE_NE_Test;
test_CBV = REMtoAWAKE_CBV_Test;

%% ---------------- USER SETTINGS ----------------
fs = 5;                  % sampling rate (Hz)
maxLag_sec = 10;           % max lag for cross-correlation
init_sec = 10;            % first 10s for scaling
lambda0 = 1e-3;           % ridge baseline
lambda_s = 1e-2;          % smoothness penalty
lag_window_s = 0.5;      % +/- seconds around avg lag

%% ---------------- INPUT ----------------
% train_NE, train_CBV: cell arrays of same length
% test_NE, test_CBV: vectors
if ~exist('train_NE','var') || ~exist('train_CBV','var')
    error('train_NE and train_CBV must exist as cell arrays');
end
if ~exist('test_NE','var') || ~exist('test_CBV','var')
    error('test_NE and test_CBV must exist as vectors');
end
if numel(train_NE) ~= numel(train_CBV)
    error('train_NE and train_CBV must have same number of trials');
end

%% ---------------- Step 0: scale NE and CBV based on first 10s ----------------
nInit = round(init_sec*fs);
NE_init = train_NE{1}(1:nInit);
CBV_init = train_CBV{1}(1:nInit);
mu_NE = mean(NE_init); sd_NE = std(NE_init);
mu_CBV = mean(CBV_init); sd_CBV = std(CBV_init);

%% ---------------- Step 1: compute lag from first trial ----------------
maxLag_samples = round(maxLag_sec*fs);
lags = -maxLag_samples:maxLag_samples;

x = (train_NE{1}-mu_NE)/sd_NE;
y = (train_CBV{1}-mu_CBV)/sd_CBV;
cc = xcorr(x-mean(x), y-mean(y), maxLag_samples,'coeff');

[~, idx_peak] = max(abs(cc));
avg_lag = lags(idx_peak);
fprintf('Average lag = %d samples (%.3f s)\n', avg_lag, avg_lag/fs);

%% ---------------- Step 2: mini-lag vector around avg lag ----------------
lag_window_samples = round(lag_window_s*fs);
lag_vec = (avg_lag - lag_window_samples):(avg_lag + lag_window_samples);
nLags = length(lag_vec);

%% ---------------- Step 3: build training matrix ----------------
X_train = [];
y_train = [];

for tr = 1:numel(train_NE)
    NE_tr = (train_NE{tr}-mu_NE)/sd_NE;
    CBV_tr = (train_CBV{tr}-mu_CBV)/sd_CBV;
    
    % build mini-lag matrix (n_samples x nLags)
    Xtmp = zeros(length(NE_tr), nLags);
    for k = 1:nLags
        Xtmp(:,k) = shift_signal(NE_tr, lag_vec(k));
    end
    
    % truncate to same length and remove NaNs
    minLen = min(size(Xtmp,1), length(CBV_tr));
    valid = ~any(isnan(Xtmp(1:minLen,:)),2);
    
    X_train = [X_train; Xtmp(1:minLen,:)];          % n_samples x nLags
    y_train = [y_train; CBV_tr(1:minLen)];         % n_samples x 1
end

y_train = y_train(:);  % FORCE column vector

%% ---------------- Step 4: smoothness operator ----------------
Dbig = zeros(nLags-1, nLags);
for ii=1:(nLags-1)
    Dbig(ii,ii) = -1; Dbig(ii,ii+1) = 1;
end

%% ---------------- Step 5: ridge + smoothness ----------------
Reg = lambda0*eye(nLags) + lambda_s*(Dbig'*Dbig);
beta = (X_train'*X_train + Reg) \ (X_train'*y_train);

%% ---------------- Step 6: test prediction ----------------
NE_test_s = (test_NE - mu_NE)/sd_NE;

% Build test lagged matrix
X_test = zeros(length(NE_test_s), nLags);
for k=1:nLags
    X_test(:,k) = shift_signal(NE_test_s, lag_vec(k));
end

% Find valid rows (no NaNs) and truncate y_test to match
valid = ~any(isnan(X_test),2);
X_test = X_test(valid,:);
y_test = test_CBV(valid);  % truncate y_test
y_test_s = (y_test - mu_CBV)/sd_CBV;

% Prediction
yhat_scaled = X_test*beta;
yhat_orig = yhat_scaled*sd_CBV + mu_CBV;
y_test_orig = y_test_s*sd_CBV + mu_CBV;  % now same length

% scaled NE for visualization
NE_test_orig = NE_test_s*sd_CBV + mu_CBV;
NE_test_orig = NE_test_orig(valid);  % match length

%% ---------------- Step 7: metrics ----------------
R2 = 1 - sum((y_test_orig - yhat_orig).^2)/sum((y_test_orig - mean(y_test_orig)).^2);
rval = corr(yhat_orig, y_test_orig);

fprintf('Test R2 = %.4f, corr = %.4f\n', R2, rval);

%% ---------------- Step 8: plots ----------------
figure('Name','Prediction'); hold on;
plot(y_test_orig,'k','LineWidth',1.2);
plot(yhat_orig,'r','LineWidth',1.2);
plot(NE_test_orig,'b--','LineWidth',1);
legend('Actual CBV','Predicted CBV','Scaled NE');
xlabel('Sample'); ylabel('CBV (scaled)'); title('NE -> CBV Prediction');

figure('Name','Impulse Response'); 
lags_sec = lag_vec/fs;
plot(lags_sec, beta*sd_CBV/sd_NE,'b-o','LineWidth',2);
xlabel('Lag (s)'); ylabel('Impulse Response (CBV units per NE unit)');
title('Impulse Response (with smoothness penalty)');

%% ---------------- Helper function ----------------
function x_shift = shift_signal(x, lag)
    N = length(x); x_shift = nan(size(x));
    if lag>=0
        idx_src = 1:(N-lag); idx_tgt = (1+lag):N;
    else
        lag2=-lag; idx_src=(1+lag2):N; idx_tgt=1:(N-lag2);
    end
    x_shift(idx_tgt) = x(idx_src);
end

