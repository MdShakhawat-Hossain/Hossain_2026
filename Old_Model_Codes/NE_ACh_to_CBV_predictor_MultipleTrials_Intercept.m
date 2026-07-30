clearvars -EXCEPT AnalysisResults;
% close all; 
clc;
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

train_NE = cell(1,3);
train_NE{1} = NEStim;
train_NE{2} = AWAKEtoNREM_NE;
% train_NE{3} = NREMtoAWAKE_NE;
train_NE{3} = NREMtoREM_NE;
% train_NE{5} = REMtoAWAKE_NE;

train_ACh = cell(1,3);
train_ACh{1} = AChStim;
train_ACh{2} = AWAKEtoNREM_ACh;
% train_ACh{3} = NREMtoAWAKE_ACh;
train_ACh{3} = NREMtoREM_ACh;
% train_ACh{5} = REMtoAWAKE_ACh;

train_CBV = cell(1,3);
train_CBV{1} = CBVStim;
train_CBV{2} = AWAKEtoNREM_CBV;
% train_CBV{3} = NREMtoAWAKE_CBV;
train_CBV{3} = NREMtoREM_CBV;
% train_CBV{5} = REMtoAWAKE_CBV;

NEStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP;
AChStim_L = AnalysisResults.NEACh009.Stim.P_ACh.RPadSol.GFP.GFP;
CBVStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV;

REMtoAWAKE_CBV_Test = AnalysisResults.NEACh010.Transitions.NREMtoAWAKE.NE_CBV;
REMtoAWAKE_NE_Test = AnalysisResults.NEACh010.Transitions.NREMtoAWAKE.GRAB_NE;
REMtoAWAKE_ACh_Test = AnalysisResults.NEACh010.Transitions.NREMtoAWAKE.GRAB_ACh;

test_NE = REMtoAWAKE_NE_Test;
test_CBV = REMtoAWAKE_CBV_Test;
test_ACh = REMtoAWAKE_ACh_Test;

% test_NE = NEStim_L;
% test_CBV = CBVStim_L;
% test_ACh = AChStim_L;
fs = 30;                     % sampling rate
maxLag_sec = 10;             % max lag for cross-correlation
lambda = 0.01;               % ridge regularization
init_sec = 10;               % first 10 seconds for scaling
init_samples = init_sec * fs;

% --- Assume these exist ---
% train_NE{1}, train_ACh{1}, train_CBV{1}
% test_NE, test_ACh, test_CBV

%% --- Step 0: Compute mean/std from first 10 seconds of first trial
NE_init = train_NE{1}(1:init_samples);
ACh_init = train_ACh{1}(1:init_samples);
CBV_init = train_CBV{1}(1:init_samples);

mean_NE  = mean(NE_init);  std_NE  = std(NE_init);
mean_ACh = mean(ACh_init); std_ACh = std(ACh_init);
mean_CBV = mean(CBV_init); std_CBV = std(CBV_init);

%% --- Step 1: Compute cross-correlation to determine lag (average NE and ACh)
NE_scaled  = (train_NE{1}(:) - mean_NE)/std_NE;
ACh_scaled = (train_ACh{1}(:) - mean_ACh)/std_ACh;
CBV_scaled = (train_CBV{1}(:) - mean_CBV)/std_CBV;

maxLag_samples = round(maxLag_sec*fs);

[cc_NE, lags_NE]   = xcorr(NE_scaled-mean(NE_scaled), CBV_scaled, maxLag_samples, 'coeff');
[cc_ACh, lags_ACh] = xcorr(ACh_scaled-mean(ACh_scaled), CBV_scaled, maxLag_samples, 'coeff');

[~, idx_NE] = max(abs(cc_NE));
[~, idx_ACh] = max(abs(cc_ACh));

avg_lag = round((lags_NE(idx_NE) + lags_ACh(idx_ACh))/2);
fprintf('Average lag = %d samples (%.3f s)\n', avg_lag, avg_lag/fs);

%% --- Step 2: Determine lag window using half-max width (average)
width_NE  = halfmax_width(cc_NE);
width_ACh = halfmax_width(cc_ACh);
avg_width = round((width_NE + width_ACh)/2);

lag_window_before = 2*fs; %round(avg_width/2);
lag_window_after  =0*fs; %round(avg_width/2);

fprintf('Lag window before = %d samples, after = %d samples\n', lag_window_before, lag_window_after);

lag_samples_vec = (avg_lag - lag_window_before):(avg_lag + lag_window_after);

%% --- Step 3: Plot cross-correlation
figure;
plot(lags_NE/fs, cc_NE,'b','LineWidth',2); hold on;
plot(lags_ACh/fs, cc_ACh,'g','LineWidth',2);
xline(avg_lag/fs,'r--','LineWidth',1.5);
xlabel('Lag (s)'); ylabel('Cross-correlation');
legend('NE->CBV','ACh->CBV','Average lag');
title('Cross-correlation with CBV'); grid on;

%% --- Step 4: Build training lagged matrix
X_train = [];
y_train = [];
for tr = 1:numel(train_NE)
    NE_tr  = (train_NE{tr}(:) - mean_NE)/std_NE;
    ACh_tr = (train_ACh{tr}(:) - mean_ACh)/std_ACh;
    CBV_tr = (train_CBV{tr}(:) - mean_CBV)/std_CBV;

    X_NE  = build_lag_matrix(NE_tr, lag_samples_vec);
    X_ACh = build_lag_matrix(ACh_tr, lag_samples_vec);

    minLen = min([size(X_NE,1), size(X_ACh,1), length(CBV_tr)]);
    X_temp = [X_NE(1:minLen,:), X_ACh(1:minLen,:)];
    y_temp = CBV_tr(1:minLen);

    validRows = all(~isnan(X_temp),2);
    X_train = [X_train; X_temp(validRows,:)];
    y_train = [y_train; y_temp(validRows)];
end

%% --- Step 5: Train ridge regression
B = (X_train'*X_train + lambda*eye(size(X_train,2))) \ (X_train'*y_train);

%% --- Step 6: Build test lagged matrix
NE_test  = (test_NE(:) - mean_NE)/std_NE;
ACh_test = (test_ACh(:) - mean_ACh)/std_ACh;
CBV_test = (test_CBV(:) - mean_CBV)/std_CBV;

X_NE_test  = build_lag_matrix(NE_test, lag_samples_vec);
X_ACh_test = build_lag_matrix(ACh_test, lag_samples_vec);
minLen = min([size(X_NE_test,1), size(X_ACh_test,1), length(CBV_test)]);
X_test = [X_NE_test(1:minLen,:), X_ACh_test(1:minLen,:)];
y_test = CBV_test(1:minLen);

validRows = all(~isnan(X_test),2);
X_test = X_test(validRows,:);
y_test = y_test(validRows);

%% --- Step 7: Predict (scaled) and rescale to original CBV
yhat_scaled = X_test * B;
yhat = yhat_scaled * std_CBV + mean_CBV;
y_test_orig = y_test * std_CBV + mean_CBV;

R2 = 1 - sum((y_test_orig - yhat).^2)/sum((y_test_orig - mean(y_test_orig)).^2);
r  = corr(yhat, y_test_orig);
fprintf('Test R^2 = %.3f, corr = %.3f\n', R2, r);

%% --- Step 8: Plot prediction
figure;
plot(y_test_orig,'k','LineWidth',1.5); hold on;
plot(yhat,'r','LineWidth',1.5);

yyaxis right
plot(-test_NE,'b-','LineWidth',1.5); hold on
plot(-test_ACh,'g-','LineWidth',1.5)
xlabel('Samples'); ylabel('CBV'); legend('Actual','Predicted','NE','ACh');
title(sprintf('Prediction (R^2=%.3f, corr=%.3f)', R2,r));

%% --- Step 9: Impulse response for NE and ACh
B_NE  = B(1:length(lag_samples_vec)) * std_CBV / std_NE;
B_ACh = B(length(lag_samples_vec)+1:end) * std_CBV / std_ACh;

figure;
plot(lag_samples_vec/fs,B_NE,'b','LineWidth',2); hold on;
plot(lag_samples_vec/fs,B_ACh,'g','LineWidth',2);
xlabel('Lag (s)'); ylabel('Weight'); legend('NE','ACh');
title('Impulse Response: NE + ACh -> CBV');

%% --- Helper function: build lagged matrix
function X = build_lag_matrix(x, lag_samples_vec)
    N = length(x);
    nLags = numel(lag_samples_vec);
    X = nan(N,nLags);
    x = x(:);
    for i = 1:nLags
        lag = lag_samples_vec(i);
        if lag >=0
            idx_source = 1:min(N,N-lag);
            idx_target = (1+lag):(lag+numel(idx_source));
        else
            lag2 = -lag;
            idx_source = (1+lag2):N;
            idx_target = 1:numel(idx_source);
        end
        if ~isempty(idx_source) && ~isempty(idx_target)
            X(idx_target,i) = x(idx_source);
        end
    end
end

%% --- Helper function: robust half-max width
function w = halfmax_width(cc)
    max_cc = max(cc);
    half_cc = max_cc/2;
    idx = find(cc >= half_cc);
    if isempty(idx)
        w = 1;
    else
        w = idx(end) - idx(1) + 1;
    end
end
