%% HRF estimation (NE -> CBV) using deconvolution with smoothness constraint
% Based on Winder et al. (Nat Neurosci 2017)

clearvars -EXCEPT AnalysisResults;
close all; 
clc;
% load('AnalysisResults.mat')
fs = 30;                  % sampling rate [Hz]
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

% AWAKEtoNREM_CBV2 = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.NE_CBV;
% AWAKEtoNREM_NE2 = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_NE;
% 
% NREMtoAWAKE_CBV2 = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
% NREMtoAWAKE_NE2 = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;
% 
% NREMtoREM_CBV2 = AnalysisResults.NEACh009.Transitions.NREMtoREM.NE_CBV;
% NREMtoREM_NE2 = AnalysisResults.NEACh009.Transitions.NREMtoREM.GRAB_NE;
% 
% REMtoAWAKE_CBV2 = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
% REMtoAWAKE_NE2 = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;

% AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFPRaw;
% AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBVRaw;

time_segment = ((5*fs)+1) : (25*fs);
train_NE = cell(1,1);
% train_NE{1} = NEStimL;
train_NE{1} = NEStimR(time_segment);
% train_NE{2} = AWAKEtoNREM_NE;
% train_NE{3} = NREMtoAWAKE_NE;
% train_NE{4} = NREMtoREM_NE;
% train_NE{6} = REMtoAWAKE_NE;

train_CBV = cell(1,1);
% train_CBV{1} = CBVStimL;
train_CBV{1} = CBVStimR(time_segment);
% train_CBV{2} = AWAKEtoNREM_CBV;
% train_CBV{3} = NREMtoAWAKE_CBV;
% train_CBV{4} = NREMtoREM_CBV;
% train_CBV{6} = REMtoAWAKE_CBV;

% NEStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP;
% CBVStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV;

REMtoAWAKE_CBV_Test = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
REMtoAWAKE_NE_Test = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;

test_NE = NEStimR;%REMtoAWAKE_NE_Test;
test_CBV = CBVStimR;%REMtoAWAKE_CBV_Test;
%% User parameters

maxLag_s = 5;             % maximum HRF length to estimate [s]
lambda_smooth = 1000;      % smoothness penalty strength

% Example input: replace with your real cell arrays
% train_NE = {randn(1800,1), randn(1500,1)};
% train_CBV = {filter(ones(1,30)/30,1,train_NE{1}) + 0.1*randn(1800,1), ...
%              filter(ones(1,30)/30,1,train_NE{2}) + 0.1*randn(1500,1)};
% test_NE = randn(2000,1);
% test_CBV = filter(ones(1,30)/30,1,test_NE) + 0.1*randn(2000,1);

%% Build lagged design matrix across trials
maxLag = round(maxLag_s * fs);
X_all = [];
y_all = [];

for i = 1:numel(train_NE)
    NE = train_NE{i}(:);
    CBV = train_CBV{i}(:);
    N = length(NE);

    % Build lagged NE (causal, only past samples)
    X = nan(N, maxLag);
    for lag = 1:maxLag
        X(lag:end, lag) = NE(1:end-lag+1);
    end

    valid = all(~isnan(X),2) & ~isnan(CBV);
    X_all = [X_all; X(valid,:)];
    y_all = [y_all; CBV(valid)];
end

%% Smoothness penalty matrix (second derivative)
L = maxLag;
e = ones(L,1);
D2 = spdiags([e -2*e e], 0:2, L-2, L);
S = D2'*D2;

%% Estimate HRF kernel (h)
h_est = (X_all' * X_all + lambda_smooth * S) \ (X_all' * y_all);

%% Predict on test data
test_NE = test_NE(:);
test_CBV = test_CBV(:);
Ntest = length(test_NE);

Xtest = nan(Ntest, L);
for lag = 1:L
    Xtest(lag:end, lag) = test_NE(1:end-lag+1);
end
validT = all(~isnan(Xtest),2) & ~isnan(test_CBV);

yhat = Xtest(validT,:) * h_est;

%% Evaluation
y_true = test_CBV(validT);
R2 = 1 - sum((yhat - y_true).^2) / sum((y_true - mean(y_true)).^2);
rval = corr(yhat, y_true);

fprintf('Test R^2 = %.3f, corr = %.3f\n', R2, rval);

%% Plot HRF
t_hrf = (0:L-1)/fs;
figure;
plot(t_hrf, h_est, 'k', 'LineWidth', 2);
xlabel('Lag (s)'); ylabel('HRF amplitude');
title('Estimated HRF (NE -> CBV)');

%% Plot prediction vs actual
t_test = (0:length(y_true)-1)/fs;
figure;
plot(t_test, y_true, 'k', 'LineWidth', 1.5); hold on;
plot(t_test, yhat, 'r', 'LineWidth', 1.5);
yyaxis right
plot(t_test,test_NE(length(test_NE)-length(yhat)+1:end),'g','LineWidth',1.5)
legend({'Actual CBV','Predicted CBV','NE'});
xlabel('Time (s)'); ylabel('CBV');
title(sprintf('Prediction: R^2=%.3f, r=%.3f',R2,rval));
