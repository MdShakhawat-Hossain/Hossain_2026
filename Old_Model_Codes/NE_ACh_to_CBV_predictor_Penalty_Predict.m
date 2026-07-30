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

REMtoAWAKE_CBV_Test = filtfilt(sos2,g2,AnalysisResults.W107.Transitions.NREMtoAwake.normVesselDiameter.allTraces.mean);
REMtoAWAKE_NE_Test = filtfilt(sos2,g2,AnalysisResults.W107.Transitions.NREMtoAwake.GRABNE.F.allTraces.mean);

test_NE = REMtoAWAKE_NE_Test;
test_CBV = REMtoAWAKE_CBV_Test;

%% Multi-trial NE -> CBV predictor (column-standardized + Frobenius lambda scaling)
% Requires: train_NE (cell array), train_CBV (cell array), test_NE (vector), test_CBV (vector)


%% ---------------- USER SETTINGS ----------------
fs = 5;                   % sampling rate (Hz)
maxLag_sec = 10;           % used for xcorr (s)
init_sec = 10;             % first 10 s of first trial for scaling
use_lowpass_slow_regressor = false; % set true to include slow NE regressor
lowpass_cutoff_hz = 0.5;   % lowpass cutoff if above is true

% Regularization relative strengths (these are small relative numbers)
rel_lambda0 = 1e-3;        % baseline ridge relative to norm(X'X,'fro')
rel_lambdaS = 1e-7;        % smoothness relative to norm(X'X,'fro')

use_weights = true;        % upweight transitions
transition_boost = 20;     % larger than before to have visible effect
transition_window_s = 0.5;

use_first_trial_for_xcorr = true; % if false, average xcorr across trials

%% ---------------- Input check ----------------
if ~exist('train_NE','var') || ~exist('train_CBV','var')
    error('train_NE and train_CBV must exist as cell arrays');
end
if ~exist('test_NE','var') || ~exist('test_CBV','var')
    error('test_NE and test_CBV must exist as vectors');
end
if numel(train_NE) ~= numel(train_CBV)
    error('train_NE and train_CBV must have same number of trials');
end

%% ---------------- Step 0: scaling (first 10s of first trial) ----------------
nInit = round(init_sec * fs);
if length(train_NE{1}) < nInit
    error('First training trial shorter than init_sec');
end
NE_init = train_NE{1}(1:nInit);
CBV_init = train_CBV{1}(1:nInit);

mu_NE = mean(NE_init);
sd_NE = std(NE_init);
mu_CBV = mean(CBV_init);
sd_CBV = std(CBV_init);

if sd_NE == 0 || sd_CBV == 0
    error('Zero std in init segment');
end

%% ---------------- Step 1: cross-correlation average lag ----------------
maxLag_samples = round(maxLag_sec * fs);
lags = -maxLag_samples:maxLag_samples;
ccs = zeros(length(lags), numel(train_NE));

for tr = 1:numel(train_NE)
    x = (train_NE{tr}(:) - mu_NE) / sd_NE;
    y = (train_CBV{tr}(:) - mu_CBV) / sd_CBV;
    cc = xcorr(x - mean(x), y - mean(y), maxLag_samples, 'coeff');
    ccs(:,tr) = cc;
end
if use_first_trial_for_xcorr
    cc_avg = ccs(:,1);
else
    cc_avg = mean(ccs,2,'omitnan');
end

[~, idx_peak] = max(abs(cc_avg));
avg_lag = lags(idx_peak);
fprintf('avg_lag = %d samples (%.3f s)\n', avg_lag, avg_lag/fs);

% half-max width:
max_cc = max(cc_avg);
idxAbove = find(cc_avg >= max_cc/2);
if isempty(idxAbove)
    width = 1;
else
    width = idxAbove(end) - idxAbove(1) + 1;
end
lag_before = round(width/2);
lag_after  = round(width/2);
fprintf('lag window before=%d after=%d (s: %.2f, %.2f)\n', lag_before, lag_after, lag_before/fs, lag_after/fs);
lag_samples_vec = (avg_lag - lag_before):(avg_lag + lag_after);
nLags = numel(lag_samples_vec);

%% ---------------- Step 2: build multi-trial X_train & y_train (using scaled NE/CBV) --------------
X_train = [];
y_train = [];
for tr = 1:numel(train_NE)
    NE_tr = (train_NE{tr}(:) - mu_NE) / sd_NE;
    CBV_tr = (train_CBV{tr}(:) - mu_CBV) / sd_CBV;
    X_NE = build_lag_matrix(NE_tr, lag_samples_vec); % N x nLags
    minLen = min([size(X_NE,1), length(CBV_tr)]);
    X_tmp = X_NE(1:minLen, :);
    y_tmp = CBV_tr(1:minLen);
    valid = all(~isnan(X_tmp),2);
    X_train = [X_train; X_tmp(valid,:)];
    y_train = [y_train; y_tmp(valid)];
end
Ntrain = size(X_train,1);
P = size(X_train,2);

fprintf('Ntrain = %d, P = %d\n', Ntrain, P);

%% Optionally add slow lowpass NE regressor (as columns appended)
if use_lowpass_slow_regressor
    % compute slow regressor from first training trial (apply same filter to all trials)
    % design: one extra column which is lowpass of NE (no lagging) or we can include lagged slow too.
    % Here: include one lowpass NE (no lags) appended to X_train (repeat per row)
    % NOTE: we must rebuild X_train consistently per trial; for simplicity, here we
    % create X_train_slow by recomputing across trials:
    X_train_slow = [];
    idx_row = 0;
    for tr = 1:numel(train_NE)
        NE_tr = (train_NE{tr}(:) - mu_NE) / sd_NE;
        % simple lowpass via moving average (no toolbox)
        win = round(fs / lowpass_cutoff_hz); if win < 1, win = 1; end
        NE_lp = movmean(NE_tr, win);
        X_NE = build_lag_matrix(NE_tr, lag_samples_vec);
        minLen = min([size(X_NE,1), length(NE_lp)]);
        Xtmp_slow = NE_lp(1:minLen);
        valid = all(~isnan(X_NE(1:minLen,:)),2);
        X_train_slow = [X_train_slow; Xtmp_slow(valid)];
    end
    X_train = [X_train, X_train_slow];
    P = size(X_train,2);
    fprintf('Added slow regressor. New P = %d\n', P);
end

%% ---------------- Step 3: Column-standardize X_train (zero-mean, unit-std) ----------------
col_mean = mean(X_train,1);
col_std  = std(X_train,0,1);
% protect against zero-std columns
col_std(col_std==0) = 1;

Xc = (X_train - col_mean) ./ col_std; % standardized design matrix
% y_train is already scaled (CBV scaled by sd_CBV)
yc = y_train; % keep as scaled CBV

% print some diagnostics
fprintf('Column std (first 10): '); fprintf('%.3g ', col_std(1:min(10,end))); fprintf('\n');

%% ---------------- Step 4: Build smoothness operator Dbig (on original lag blocks) --------------
% Dbig should match beta ordering. Since we standardized columns, Dbig remains same shape,
% but when converting IR back to original units we'll account for col_std.
if nLags > 1
    Dsingle = zeros(nLags-1, nLags);
    for ii = 1:(nLags-1)
        Dsingle(ii,ii) = -1;
        Dsingle(ii,ii+1) = 1;
    end
    if use_lowpass_slow_regressor
        % if we appended one slow regressor (single column), Dbig becomes block diag with a zero block
        Dbig = blkdiag(Dsingle, zeros(1,1)); % last column has no diffs
    else
        Dbig = Dsingle;
    end
else
    Dbig = zeros(0,P);
end

%% ---------------- Step 5: optional WLS to emphasize transitions ----------------
Wvec = ones(Ntrain,1);
if use_weights
    ygrad = abs([0; diff(yc)]); % yc is scaled CBV
    thr = prctile(ygrad, 80);
    idx_high = find(ygrad >= thr);
    window_samps = round(transition_window_s * fs);
    mask = false(Ntrain,1);
    for k = 1:numel(idx_high)
        lo = max(1, idx_high(k)-window_samps);
        hi = min(Ntrain, idx_high(k)+window_samps);
        mask(lo:hi) = true;
    end
    Wvec(mask) = transition_boost;
end
W = spdiags(Wvec,0,Ntrain,Ntrain);

%% ---------------- Step 6: Auto-scale lambdas using Frobenius norm ----------------
XtX = Xc' * Xc;
normXtX = norm(XtX,'fro');
fprintf('norm(X''X,''fro'') = %.3e\n', normXtX);

lambda0 = rel_lambda0 * normXtX;
lambda_s = rel_lambdaS * normXtX;

% scale Dbig to have comparable D'D frobenius norm (optional)
if ~isempty(Dbig)
    normDD = norm(Dbig' * Dbig,'fro');
    if normDD <= 0
        scaleD = 1;
    else
        scaleD = sqrt(normXtX / (normDD + eps));
    end
    Dbig_s = Dbig * scaleD;
else
    Dbig_s = Dbig;
end

fprintf('lambda0=%.3e, lambda_s=%.3e, D scale=%.3e\n', lambda0, lambda_s, exist('scaleD','var')*scaleD);

Reg = lambda0 * speye(P);
if ~isempty(Dbig_s)
    Reg = Reg + lambda_s * (Dbig_s' * Dbig_s);
end

%% ---------------- Step 7: Solve standardized weighted + smooth ridge ----------------
A = Xc' * W * Xc + Reg;
b = Xc' * W * yc;
beta_c = A \ b;   % coefficients for standardized columns

%% ---------------- Step 8: Convert coefficients back to NE-scaled columns ----------------
% beta_orig_on_NEscaled = beta_c ./ col_std'  (elementwise)
beta_NEscaled = beta_c ./ (col_std(:)); % P x 1

% Now convert to impulse response in original CBV per original NE units:
% IR = beta_NEscaled * (sd_CBV / sd_NE)
IR = beta_NEscaled * (sd_CBV / sd_NE);  % P x 1, units: CBV_unit per NE_unit

%% ---------------- Step 9: Test matrix (column-corrected) and predict ----------------
% Build test lagged matrix using NE test scaled by mu_NE/sd_NE
NE_test_s = (test_NE(:) - mu_NE) / sd_NE;
X_NE_test = build_lag_matrix(NE_test_s, lag_samples_vec);

if use_lowpass_slow_regressor
    % build slow regressor for test and append
    win = round(fs / max(0.1, lowpass_cutoff_hz));
    NE_lp_test = movmean(NE_test_s, win);
    X_test = [X_NE_test, NE_lp_test(1:size(X_NE_test,1))];
else
    X_test = X_NE_test;
end

minLen = min([size(X_test,1), length(test_CBV(:))]);
X_test = X_test(1:minLen,:);
y_test = (test_CBV(1:minLen) - mu_CBV) / sd_CBV;  % scaled CBV

valid = all(~isnan(X_test),2);
X_test = X_test(valid,:);
y_test = y_test(valid);

% standardize test columns using training col_mean/col_std
Xc_test = (X_test - col_mean) ./ col_std;

yhat_scaled = Xc_test * beta_c;          % predicted scaled CBV
yhat_orig = yhat_scaled * sd_CBV + mu_CBV;

y_test_orig = y_test * sd_CBV + mu_CBV;

% ensure same length before computing R² and corr
L = min(length(yhat_orig), length(y_test_orig));
yhat_orig = yhat_orig(:);
y_test_orig = y_test_orig(:);

R2 = 1 - sum((y_test_orig - yhat_orig).^2) / sum((y_test_orig - mean(y_test_orig)).^2);
rval = corr(yhat_orig, y_test_orig);
fprintf('Test R2 = %.4f, corr = %.4f\n', R2, rval);

%% ---------------- Step 10: Plots and diagnostics ----------------
figure('Name','Prediction');
plot(y_test_orig,'k','LineWidth',1.2); yyaxis right
plot(yhat_orig,'r','LineWidth',1.2);
legend('Actual','Predicted'); title(sprintf('Prediction (R2=%.3f, corr=%.3f)',R2,rval));
xlabel('Sample'); ylabel('CBV (orig units)');

% plot impulse response (IR) split into lag columns (and slow if present)
figure('Name','Impulse Response');
lags_s = lag_samples_vec / fs;
plot(lags_s, IR(1:nLags), 'b','LineWidth',2); hold on;
if use_lowpass_slow_regressor
    plot(lags_s, IR(nLags+1:end), 'g','LineWidth',2);
end
xlabel('Lag (s)'); ylabel('IR (CBV units per NE unit)');
title('Impulse Response (converted to original units)');
grid on;

% also plot beta_c (standardized) to inspect shape before unscaling
figure('Name','Beta (standardized)');
plot(lags_s, beta_c(1:nLags), 'k','LineWidth',2);
xlabel('Lag (s)'); ylabel('Beta (std columns units)');
title('Beta on standardized columns');

%% ---------------- Helper functions ----------------
function X = build_lag_matrix(x, lag_samples_vec)
    N = length(x); nL = numel(lag_samples_vec); X = nan(N,nL);
    for jj = 1:nL
        lag = lag_samples_vec(jj);
        if lag >= 0
            idx_src = 1:min(N, N - lag);
            idx_tgt = (1+lag):(lag + numel(idx_src));
        else
            lag2 = -lag;
            idx_src = (1+lag2):N;
            idx_tgt = 1:numel(idx_src);
        end
        if ~isempty(idx_src) && ~isempty(idx_tgt)
            X(idx_tgt,jj) = x(idx_src);
        end
    end
end
