clearvars -EXCEPT AnalysisResults;
close all; 
clc;
% load('AnalysisResults.mat')

NEStimR = AnalysisResults.NEACh009.Stim.P_NE.LPadSol.GFP.GFP(1:900);
CBVStimR = AnalysisResults.NEACh009.Stim.P_NE.LPadSol.CBV.CBV(1:900);

NEStimL = AnalysisResults.NEACh010.Stim.P_NE.LPadSol.GFP.GFP(1:900);
CBVStimL = AnalysisResults.NEACh010.Stim.P_NE.LPadSol.CBV.CBV(1:900);

AWAKEtoNREM_CBV = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.NE_CBV;
AWAKEtoNREM_NE = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_NE;

NREMtoAWAKE_CBV = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
NREMtoAWAKE_NE = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;

NREMtoREM_CBV = AnalysisResults.NEACh009.Transitions.NREMtoREM.NE_CBV;
NREMtoREM_NE = AnalysisResults.NEACh009.Transitions.NREMtoREM.GRAB_NE;

REMtoAWAKE_CBV = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
REMtoAWAKE_NE = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;

AWAKEtoNREM_CBV2 = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.NE_CBV;
AWAKEtoNREM_NE2 = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_NE;

NREMtoAWAKE_CBV2 = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
NREMtoAWAKE_NE2 = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;

NREMtoREM_CBV2 = AnalysisResults.NEACh009.Transitions.NREMtoREM.NE_CBV;
NREMtoREM_NE2 = AnalysisResults.NEACh009.Transitions.NREMtoREM.GRAB_NE;

REMtoAWAKE_CBV2 = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
REMtoAWAKE_NE2 = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;


train_NE = cell(1,5);
train_NE{1} = NEStimL;
train_NE{2} = NEStimR;
train_NE{3} = AWAKEtoNREM_NE;
train_NE{4} = NREMtoAWAKE_NE;
train_NE{5} = NREMtoREM_NE;
% train_NE{6} = REMtoAWAKE_NE;

train_CBV = cell(1,5);
train_CBV{1} = CBVStimL;
train_CBV{2} = CBVStimR;
train_CBV{3} = AWAKEtoNREM_CBV;
train_CBV{4} = NREMtoAWAKE_CBV;
train_CBV{5} = NREMtoREM_CBV;
% train_CBV{6} = REMtoAWAKE_CBV;

% NEStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP;
% CBVStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV;

REMtoAWAKE_CBV_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
REMtoAWAKE_NE_Test = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;

test_NE = REMtoAWAKE_NE_Test;
test_CBV = REMtoAWAKE_CBV_Test;

% test_NE = NEStim_L;
% test_CBV = CBVStim_L;
%}

%% ---------------- USER SETTINGS ----------------
fs = 30;                  % sampling rate (Hz)
maxLag_sec = 10;           % max lag to search in Xcorr (s)
lag_window_s = 2;      % +/- window around average lag (s)
init_sec = 10;            % initial segment for scaling
lambda0 = 0.1;           % ridge regularization

%% ---------------- INPUT ----------------
% train_NE, train_CBV: cell arrays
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

%% ---------------- Step 0: scaling ----------------
nInit = round(init_sec*fs);
NE_init = train_NE{1}(1:nInit);
CBV_init = train_CBV{1}(1:nInit);
mu_NE = mean(NE_init); sd_NE = std(NE_init);
mu_CBV = mean(CBV_init); sd_CBV = std(CBV_init);

%% ---------------- Step 1: compute average lag (first trial) ----------------
maxLag_samples = round(maxLag_sec*fs);
lags_xcorr = -maxLag_samples:maxLag_samples;

x = (train_NE{1}-mu_NE)/sd_NE;
y = (train_CBV{1}-mu_CBV)/sd_CBV;
cc = xcorr(x-mean(x), y-mean(y), maxLag_samples,'coeff');

[~, idx_peak] = max(cc);
avg_lag = lags_xcorr(idx_peak);
fprintf('Average lag = %d samples (%.3f s)\n', avg_lag, avg_lag/fs);

%% ---------------- Step 2: build causal lag vector ----------------
lag_window_samples = round(lag_window_s*fs);
lags = (avg_lag - lag_window_samples):avg_lag;  % only past NE
nLags = length(lags);

%% ---------------- Step 3: build training matrix ----------------
X_train = [];
y_train = [];

for tr = 1:numel(train_NE)
    NE_tr = (train_NE{tr}-mu_NE)/sd_NE;
    CBV_tr = (train_CBV{tr}-mu_CBV)/sd_CBV;
    
    N = length(NE_tr);
    Xtmp = nan(N, nLags);
    for k = 1:nLags
        lag = lags(k);
        if lag>=0
            Xtmp((1+lag):N,k) = NE_tr(1:(N-lag));
        else
            lag2 = -lag;
            Xtmp(1:(N-lag2), k) = NE_tr((1+lag2):N);
        end
    end
    
    % remove initial rows with NaN due to lag
    valid = all(~isnan(Xtmp),2);
    X_train = [X_train; Xtmp(valid,:)];
    CBV_tr_valid = CBV_tr(valid);
    CBV_tr_valid = CBV_tr_valid(:);
    y_train = [y_train; CBV_tr_valid];
end

y_train = y_train(:);  % ensure column vector

%% ---------------- Step 4: ridge regression ----------------
Reg = lambda0*eye(nLags);
beta = (X_train'*X_train + Reg) \ (X_train'*y_train);

%% ---------------- Step 5: build test matrix ----------------
NE_test_s = (test_NE - mu_NE)/sd_NE;
Ntest = length(NE_test_s);
X_test = nan(Ntest, nLags);

for k = 1:nLags
    lag = lags(k);
    if lag>=0
        X_test((1+lag):Ntest,k) = NE_test_s(1:(Ntest-lag));
    else
        lag2 = -lag;
        X_test(1:(Ntest-lag2), k) = NE_test_s((1+lag2):Ntest);
    end
end

valid = all(~isnan(X_test),2);
X_test = X_test(valid,:);
% X_test =  X_test(:);
y_test = (test_CBV(valid)-mu_CBV)/sd_CBV;

%% ---------------- Step 6: predict ----------------
yhat_scaled = X_test*beta;
yhat_scaled = yhat_scaled(:);
yhat_orig = yhat_scaled*sd_CBV + mu_CBV;
y_test_orig = y_test*sd_CBV + mu_CBV;
y_test_orig = y_test_orig(:);
% scaled NE for visualization
NE_test_orig = NE_test_s(valid)*sd_CBV + mu_CBV;
NE_test_orig = NE_test_orig(:);
%% ---------------- Step 7: metrics ----------------
R2 = 1 - sum((y_test_orig - yhat_orig).^2)/sum((y_test_orig - mean(y_test_orig)).^2);
rval = corr(yhat_orig, y_test_orig);

fprintf('Test R2 = %.4f, corr = %.4f\n', R2, rval);

%% ---------------- Step 8: plots ----------------
figure('Name','Prediction'); hold on;
plot(y_test_orig,'k','LineWidth',1.2);
plot(yhat_orig,'r','LineWidth',1.2);
yyaxis right
plot(NE_test_orig,'b','LineWidth',1.2);
legend('Actual CBV','Predicted CBV','NE');
xlabel('Sample'); ylabel('CBV (scaled)'); title(sprintf('Prediction (R^2=%.3f, corr=%.3f)', R2,rval));
axis square

figure('Name','Impulse Response');
plot(lags/fs, beta*sd_CBV/sd_NE,'b','LineWidth',2);
xlabel('Lag (s)'); ylabel('Impulse Response (CBV units per NE unit)');
title('Causal Impulse Response');
axis square
%% ---------------- Helper function ----------------
function x_shift = shift_signal(x, lag)
    N = length(x); x_shift = nan(size(x));
    if lag>=0
        x_shift((1+lag):N) = x(1:(N-lag));
    else
        lag2 = -lag;
        x_shift(1:(N-lag2)) = x((1+lag2):N);
    end
end
