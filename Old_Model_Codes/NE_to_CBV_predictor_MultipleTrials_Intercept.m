clearvars -EXCEPT AnalysisResults;
close all; 
clc;
% load('AnalysisResults.mat')

%% Prepare training Data

fs = 5;
[z2,p2,k2] = butter(4,1/(fs/2),'low');
[sos2,g2] = zp2sos(z2,p2,k2);

[z3,p3,k3] = butter(4,0.1/(fs/2),'low');
[sos3,g3] = zp2sos(z3,p3,k3);


AWAKEtoNREM_CBV = filtfilt(sos2,g2,AnalysisResults.W107.Transitions.AWAKEtoNREM.normVesselDiameter.allTraces.mean);
AWAKEtoNREM_NE = filtfilt(sos2,g2,AnalysisResults.W107.Transitions.AWAKEtoNREM.GRABNE.F.allTraces.mean);


AWAKEtoNREM_CBV_LP = filtfilt(sos3,g3,AnalysisResults.W107.Transitions.AWAKEtoNREM.normVesselDiameter.allTraces.mean);
AWAKEtoNREM_NE_LP = filtfilt(sos3,g3,AnalysisResults.W107.Transitions.AWAKEtoNREM.GRABNE.F.allTraces.mean);


figure; plot(AWAKEtoNREM_NE_LP); hold on; plot(AWAKEtoNREM_NE);

NREMtoAWAKE_CBV = filtfilt(sos2,g2,AnalysisResults.W106.Transitions.NREMtoAwake.normVesselDiameter.allTraces.mean);
NREMtoAWAKE_NE = filtfilt(sos2,g2,AnalysisResults.W106.Transitions.NREMtoAwake.GRABNE.F.allTraces.mean);

NREMtoREM_CBV = filtfilt(sos2,g2,AnalysisResults.W110.Transitions.NREMtoREM.normVesselDiameter.allTraces.mean);
NREMtoREM_NE = filtfilt(sos2,g2,AnalysisResults.W110.Transitions.NREMtoREM.GRABNE.F.allTraces.mean);

REMtoAWAKE_CBV = filtfilt(sos2,g2,AnalysisResults.W079.Transitions.REMtoAwake.normVesselDiameter.allTraces.mean);
REMtoAWAKE_NE = filtfilt(sos2,g2,AnalysisResults.W079.Transitions.REMtoAwake.GRABNE.F.allTraces.mean);

train_NE = cell(1,4);
train_NE{1} = AWAKEtoNREM_NE;
% train_NE{2} = NREMtoAWAKE_NE;
train_NE{2} = NREMtoREM_NE;
train_NE{3} = REMtoAWAKE_NE;
% train_NE{4} = AWAKEtoNREM_NE_LP;

train_CBV = cell(1,4);
train_CBV{1} = AWAKEtoNREM_CBV;
% train_CBV{2} = NREMtoAWAKE_CBV;
train_CBV{2} = NREMtoREM_CBV;
train_CBV{3} = REMtoAWAKE_CBV;
% train_CBV{4} = AWAKEtoNREM_CBV_LP;

REMtoAWAKE_CBV_Test = filtfilt(sos2,g2,AnalysisResults.W082.Transitions.AWAKEtoNREM.normVesselDiameter.allTraces.mean);
REMtoAWAKE_NE_Test = filtfilt(sos2,g2,AnalysisResults.W082.Transitions.AWAKEtoNREM.GRABNE.F.allTraces.mean);


test_NE = REMtoAWAKE_NE_Test;
test_CBV = REMtoAWAKE_CBV_Test;

%}

%% Fiberphotometry Data
%{
fs = 30;                     % sampling rate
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
REMtoAWAKE_CBV_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
REMtoAWAKE_NE_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;
REMtoAWAKE_ACh_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_ACh;

test_NE = REMtoAWAKE_NE_Test;
test_CBV = REMtoAWAKE_CBV_Test;
test_ACh = REMtoAWAKE_ACh_Test;

% test_NE = NEStim_L;
% test_CBV = CBVStim_L;
% test_ACh = AChStim_L;
%}
% clear AnalysisResults
%% Test Data
% load('AnalysisResults_ArteriesVW.mat')
% REMtoAWAKE_CBV_Test = AnalysisResults.W106.Transitions.REMtoAwake.normVesselDiameter.allTraces.mean;
% REMtoAWAKE_NE_Test = AnalysisResults.W106.Transitions.REMtoAwake.GRABNE.F.allTraces.mean;
% 
% test_NE = REMtoAWAKE_NE_Test;
% test_CBV = REMtoAWAKE_CBV_Test;
%% NE -> CBV predictor with scaling of both NE and CBV


maxLag_sec = 10;             % max lag for cross-correlation
lambda = 0.01;               % ridge regularization
init_sec = 10;               % first 10 seconds for scaling
init_samples = init_sec * fs;
%% --- Step 0: Compute mean/std from first 10 seconds of first trial
NE_init = train_NE{1}(1:init_samples);
CBV_init = train_CBV{1}(1:init_samples);

mean_train_NE = mean(NE_init);
std_train_NE  = std(NE_init);

mean_train_CBV = mean(CBV_init);
std_train_CBV  = std(CBV_init);

%% --- Step 1: Compute cross-correlation (scaled NE)
NE = (train_NE{1}(:) - mean_train_NE)/std_train_NE;
CBV = (train_CBV{1}(:) - mean_train_CBV)/std_train_CBV;

maxLag_samples = round(maxLag_sec*fs);
lags = -maxLag_samples:maxLag_samples;

[cc_NE, lags_NE] = xcorr(NE-mean(NE), CBV-mean(CBV), maxLag_samples, 'coeff');
[~, idx_NE] = max(abs(cc_NE));
avg_lag = lags_NE(idx_NE);
fprintf('Average lag = %d samples (%.3f s)\n', avg_lag, avg_lag/fs);

%% --- Step 2: Determine lag window using robust half-max width
width_NE = halfmax_width(cc_NE);
lag_window_before = 2*fs; % round(width_NE/2);
lag_window_after  = 4*fs; % round(width_NE/2);

fprintf('Suggested lag_window_before = %d samples (%.2f s)\n', lag_window_before, lag_window_before/fs);
fprintf('Suggested lag_window_after  = %d samples (%.2f s)\n', lag_window_after, lag_window_after/fs);

lag_samples_vec = (avg_lag - lag_window_before):(avg_lag + lag_window_after);

%% --- Step 3: Plot cross-correlation
figure;
plot(lags_NE/fs, cc_NE,'b','LineWidth',2); hold on;
xline(avg_lag/fs,'r--','LineWidth',1.5);
xline((avg_lag - lag_window_before)/fs,'k--','LineWidth',1);
xline((avg_lag + lag_window_after)/fs,'k--','LineWidth',1);
xlabel('Lag (s)'); ylabel('Cross-correlation');
legend('NE → CBV','Average lag','Lag start/end');
title('Cross-correlation with CBV'); grid on;

%% --- Step 4: Build training lagged matrix
X_train = [];
y_train = [];
for tr = 1:numel(train_NE)
    NE_tr = (train_NE{tr}(:) - mean_train_NE)/std_train_NE; % scaled
    CBV_tr = (train_CBV{tr}(:) - mean_train_CBV)/std_train_CBV; % scaled
    
    X_NE  = build_lag_matrix(NE_tr, lag_samples_vec);
    
    minLen = min([size(X_NE,1), length(CBV_tr)]);
    X_temp = X_NE(1:minLen,:);
    y_temp = CBV_tr(1:minLen);
    
    validRows = all(~isnan(X_temp),2);
    X_train = [X_train; X_temp(validRows,:)];
    y_train = [y_train; y_temp(validRows)];
end



%% --- Step 5: Train ridge regression (scaled)
B = (X_train'*X_train + lambda*eye(size(X_train,2))) \ (X_train'*y_train);

%% --- Step 6: Build test lagged matrix (scaled)

% for Some data scalling needs to be independent
NE_init = test_NE(1:init_samples);
CBV_init = test_CBV(1:init_samples);

mean_train_NE = mean(NE_init);
std_train_NE  = std(NE_init);

mean_train_CBV = mean(CBV_init);
std_train_CBV  = std(CBV_init);

NE_test =  (test_NE(:) - mean_train_NE)/std_train_NE;
CBV_test =  (test_CBV(:) - mean_train_CBV)/std_train_CBV;

X_test = build_lag_matrix(NE_test, lag_samples_vec);
minLen = min([size(X_test,1), length(CBV_test)]);
X_test = X_test(1:minLen,:);
y_test = CBV_test(1:minLen);

validRows = all(~isnan(X_test),2);
X_test = X_test(validRows,:);
y_test = y_test(validRows);
%% --- Step 7: Predict (scaled)
yhat_scaled = X_test * B;

% Rescale prediction to original CBV units
yhat = yhat_scaled  * std_train_CBV + mean_train_CBV;
y_test_orig = y_test * std_train_CBV + mean_train_CBV;

R2 = 1 - sum((y_test_orig - yhat).^2)/sum((y_test_orig - mean(y_test_orig)).^2);
r  = corr(yhat, y_test_orig);
fprintf('Test R^2 = %.3f, corr = %.3f\n', R2, r);

%% --- Step 8: Plot prediction
figure;
plot(y_test_orig,'k','LineWidth',1.5); hold on;
plot(yhat,'r','LineWidth',1.5);
yyaxis right
plot(test_NE(length(test_NE)-length(yhat)+1:end),'g','LineWidth',1.5)
xlabel('Samples'); ylabel('CBV'); legend('Actual','Predicted','NE');
title(sprintf('Prediction (R^2=%.3f, corr=%.3f)', R2,r));
axis square
%% --- Step 9: Impulse response (scaled)
B_NE = B * std_train_CBV / std_train_NE; % convert weights back to original scale
figure;
plot(lag_samples_vec/fs,B_NE,'b','LineWidth',2);
xlabel('Lag (s)'); ylabel('Weight'); title('Impulse Response: NE -> CBV');
axis square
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
