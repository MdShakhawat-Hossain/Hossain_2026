clearvars -EXCEPT AnalysisResults;
close all; 
clc;
% load('AnalysisResults.mat')

NEStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP(1:900);
CBVStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV(1:900);

NEStimL = AnalysisResults.NEACh009.Stim.P_NE.LPadSol.GFP.GFP(1:900);
CBVStimL = AnalysisResults.NEACh009.Stim.P_NE.LPadSol.CBV.CBV(1:900);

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

REMtoAWAKE_CBV_Test = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
REMtoAWAKE_NE_Test = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;

test_NE = REMtoAWAKE_NE_Test;
test_CBV = REMtoAWAKE_CBV_Test;

% test_NE = NEStim_L;
% test_CBV = CBVStim_L;
%}
%% NE -> CBV prediction with LASSO (cell arrays, causal lag matrix, no scaling)
NE = train_NE;
CBV =  train_CBV;
nTrials = numel(NE);
% --------- PARAMETERS ---------
fs = 30;                       % Sampling rate (Hz)
lag_before = 2;                  % Maximum causal lag (seconds)
maxLag = round(10 * fs); % Max lag in samples
lambdaVal = 0.01;              % Regularization strength (tune this)

% --------- Use 1st trial to compute lag (xcorr) ---------
[acor, lags] = xcorr(detrend(NE{2},'constant'), detrend(CBV{2},'constant'), maxLag, 'coeff');
[~, I] = max(abs(acor));
optLag = lags(I);
fprintf('Optimal lag (seconds) = %d\n', optLag/fs);

figure;
plot(lags/fs, acor, 'k','LineWidth',1.5); hold on;
xlabel('Lag (s)');
ylabel('Cross-correlation');
title('Cross-correlation between NE and CBV (first trial)');

% Ensure causal: if lag < 0, set to 0
max_causal_lag = max(0, -optLag);

if max_causal_lag == 0
    effective_lag = lag_before*fs;
    fprintf('Cross Correlation shows positive lag. Lag used (seconds) = %d\n', lag_before);
else
    effective_lag = max_causal_lag;
end

%%
% effective_lag = 2*fs;
lags_use = 0 : effective_lag;  
% --------- Build lagged NE predictor matrix (causal only) ---------
X_all = [];
y_all = [];

for tr = 1:nTrials
    NE_tr = NE{tr}(:);   % column vector
    CBV_tr = CBV{tr}(:); % column vector
    Ntrain = numel(NE_tr);
    % Construct lagged predictors: 0 to maxLag samples in the past
    Xmat = nan(Ntrain, length(lags_use));
    for k = 0:effective_lag
        NE_shifted = circshift(NE_tr, k);
        NE_shifted(1:k) = NaN; % remove wrapped values
        Xmat(:,k+1) = NE_shifted;
    end
    
    % Valid points
    valid = all(~isnan(Xmat),2) & ~isnan(CBV_tr);
    
    X_all = [X_all; Xmat(valid,:)];
    y_all = [y_all; CBV_tr(valid)];
end

%% Step 4: Train LASSO regression
[B, FitInfo] = lasso(X_all, y_all, 'Alpha', 1.0, 'CV', 5);
idxLambda1SE = FitInfo.Index1SE;
beta = B(:, idxLambda1SE);
fprintf('Selected %d nonzero predictors\n', sum(beta~=0));

%% Step 5: Build test matrix

test_NE = test_NE(:);
test_CBV = test_CBV(:);

Ntest = length(test_NE);
Xtest = nan(Ntest, length(lags_use));

for li = 1:length(lags_use)
    lag = lags_use(li);
    if lag == 0
        Xtest(:,li) = test_NE;
    elseif lag < Ntest
        Xtest(:,li) = [nan(lag,1); test_NE(1:Ntest-lag)];
    else
        Xtest(:,li) = nan(Ntest,1);  % not enough samples
    end
end
validT = all(~isnan(Xtest),2) & ~isnan(test_CBV);
yhat = Xtest(validT,:) * beta;  % safe multiplication
y_true = test_CBV(validT);

%% Step 6: Metrics
y_true = test_CBV(validT);
R2 = 1 - sum((y_true - yhat).^2)/sum((y_true-mean(y_true)).^2);
rval = corr(y_true, yhat);

fprintf('Test R^2 = %.3f, corr = %.3f\n', R2, rval);

%% Step 7: Plots
figure;
lag_seconds = lags_use / fs;
plot(lag_seconds,beta);
xlabel('Lag (s)');
ylabel('\beta (weight)');
title('Impulse response: contribution of NE lags to CBV prediction');
axis square

figure
tvec = (0:length(y_true)-1)/fs;
plot(tvec, y_true, 'k','LineWidth',1.5); hold on;
plot(tvec, yhat, 'r','LineWidth',1.2);
yyaxis right
plot(tvec,test_NE(length(test_NE)-length(yhat)+1:end),'g','LineWidth',1.5)

legend('Actual','Predicted','NE');
xlabel('Time (s)'); ylabel('CBV');
title(sprintf('Prediction (R^2=%.3f, r=%.3f)', R2, rval));
