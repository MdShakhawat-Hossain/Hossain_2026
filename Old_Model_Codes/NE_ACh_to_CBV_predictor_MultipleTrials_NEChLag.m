%% NE + ACh -> CBV predictor (single test trial)
clearvars -EXCEPT AnalysisResults;
close all; 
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

train_NE = cell(1,4);
train_NE{1} = NEStim;
train_NE{2} = AWAKEtoNREM_NE;
% train_NE{3} = NREMtoAWAKE_NE;
train_NE{4} = NREMtoREM_NE;
train_NE{5} = REMtoAWAKE_NE;

train_ACh = cell(1,4);
train_ACh{1} = AChStim;
train_ACh{2} = AWAKEtoNREM_ACh;
% train_ACh{3} = NREMtoAWAKE_ACh;
train_ACh{4} = NREMtoREM_ACh;
train_ACh{5} = REMtoAWAKE_ACh;

train_CBV = cell(1,4);
train_CBV{1} = CBVStim;
train_CBV{2} = AWAKEtoNREM_CBV;
% train_CBV{3} = NREMtoAWAKE_CBV;
train_CBV{4} = NREMtoREM_CBV;
train_CBV{5} = REMtoAWAKE_CBV;

NEStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP;
AChStim_L = AnalysisResults.NEACh009.Stim.P_ACh.RPadSol.GFP.GFP;
CBVStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV;

REMtoAWAKE_CBV_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
REMtoAWAKE_NE_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;
REMtoAWAKE_ACh_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_ACh;

test_NE = REMtoAWAKE_NE_Test;
test_CBV = REMtoAWAKE_CBV_Test;
test_ACh = REMtoAWAKE_ACh_Test;

% test_NE = NEStim_L;
% test_CBV = CBVStim_L;
% test_ACh = AChStim_L;
%% NE + ACh -> CBV predictor (raw data, single trial)

fs = 30;                     % sampling rate
lag_window_before = 2;       % seconds before avg lag
lag_window_after  = 5;       % seconds after avg lag
lambda = 0.01;               % ridge regularization
%% --- Step 1: Average lag from first training trial
maxLag_sec = 10;
maxLag_samples = round(maxLag_sec*fs);
lags = -maxLag_samples:maxLag_samples;

cc_NE = xcorr(train_NE{1}-mean(train_NE{1}), train_CBV{1}-mean(train_CBV{1}), maxLag_samples, 'coeff');
[~, idx_NE] = max(abs(cc_NE));
lag_NE = lags(idx_NE);

cc_ACh = xcorr(train_ACh{1}-mean(train_ACh{1}), train_CBV{1}-mean(train_CBV{1}), maxLag_samples, 'coeff');
[~, idx_ACh] = max(abs(cc_ACh));
lag_ACh = lags(idx_ACh);

avg_lag = round((lag_NE + lag_ACh)/2);
fprintf('Average lag = %d samples (%.3f s)\n', avg_lag, avg_lag/fs);

lag_start = avg_lag - round(lag_window_before*fs);
lag_end   = avg_lag + round(lag_window_after*fs);
lag_samples_vec = lag_start:lag_end;

%% --- Step 2: Build training lagged matrix
X_train = [];
y_train = [];
for tr = 1:numel(train_NE)
    NE = train_NE{tr}(:);
    ACh = train_ACh{tr}(:);
    CBV = train_CBV{tr}(:);
    
    X_NE  = build_lag_matrix(NE, lag_samples_vec);
    X_ACh = build_lag_matrix(ACh, lag_samples_vec);
    
    minLen = min([size(X_NE,1), size(X_ACh,1), length(CBV)]);
    X_temp = [X_NE(1:minLen,:) X_ACh(1:minLen,:)];
    y_temp = CBV(1:minLen);
    
    validRows = all(~isnan(X_temp),2);
    X_train = [X_train; X_temp(validRows,:)];
    y_train = [y_train; y_temp(validRows)];
end

%% --- Step 3: Train ridge regression (raw data)
B = (X_train'*X_train + lambda*eye(size(X_train,2))) \ (X_train'*y_train);

%% --- Step 4: Build test matrix
NE_test = test_NE(:);
ACh_test = test_ACh(:);
CBV_test = test_CBV(:);

X_NE_test  = build_lag_matrix(NE_test, lag_samples_vec);
X_ACh_test = build_lag_matrix(ACh_test, lag_samples_vec);

minLen = min([size(X_NE_test,1), size(X_ACh_test,1), length(CBV_test)]);
X_test = [X_NE_test(1:minLen,:) X_ACh_test(1:minLen,:)];
y_test = CBV_test(1:minLen);

validRows = all(~isnan(X_test),2);
X_test = X_test(validRows,:);
y_test = y_test(validRows);

%% --- Step 5: Predict
yhat = X_test * B;

R2 = 1 - sum((y_test - yhat).^2)/sum((y_test - mean(y_test)).^2);
r  = corr(yhat, y_test);
fprintf('Test R^2 = %.3f, corr = %.3f\n', R2, r);

%% --- Step 6: Plots
figure;
plot(y_test,'k','LineWidth',1.5); hold on;
plot(yhat,'r','LineWidth',1.5);
xlabel('Samples'); ylabel('CBV'); legend('Actual','Predicted');
title(sprintf('Prediction (R^2=%.3f, corr=%.3f)', R2,r));

% Impulse responses
nLags = numel(lag_samples_vec);
B_NE  = B(1:nLags);
B_ACh = B(nLags+1:end);

figure;
subplot(3,1,1); plot(lag_samples_vec/fs,B_NE,'g','LineWidth',2);
xlabel('Lag (s)'); ylabel('Weight'); title('Impulse Response: NE -> CBV');
subplot(3,1,2); plot(lag_samples_vec/fs,B_ACh,'b','LineWidth',2);
xlabel('Lag (s)'); ylabel('Weight'); title('Impulse Response: ACh -> CBV');
subplot(3,1,3); plot(lag_samples_vec/fs,B_ACh,'b','LineWidth',2); hold on; plot(lag_samples_vec/fs,B_NE,'g','LineWidth',2);
xlabel('Lag (s)'); ylabel('Weight'); title('Impulse Response: NE & ACh -> CBV');
legend('ACh','NE')

%% --- Helper: build lagged matrix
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
