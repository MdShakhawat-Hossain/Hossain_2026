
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
fs = 30;                   % sampling rate (Hz)
lag_before_sec = 4;         % causal gamma up to 2 seconds
gammaParams = [5,3,1];    % example gamma [a,b,c]
lambda = 0.1;                 % ridge regularization


% train_NE, train_CBV: cell arrays for multi-trial training
% test_NE, test_CBV: vectors for testing
% fs: sampling frequency
% lag_before_sec: max causal lag for gamma
% gammaParams: [a, b, c] for gamma kernel
% lambda: ridge regularization parameter

%% -----------------------
% Step 1: Generate gamma kernel
a = gammaParams(1);
b = gammaParams(2);
c = gammaParams(3);
t_gamma = 0:1/fs:lag_before_sec;
h_gamma = c*(t_gamma.^(a-1).*exp(-t_gamma/b))/(b^a*gamma(a));

figure; plot(t_gamma,h_gamma,'LineWidth',2);
xlabel('Time (s)'); ylabel('Gamma kernel'); title('Causal Gamma Kernel'); grid on;

%% -----------------------
% Step 2: Build training design matrix
X_train = [];
y_train = [];

for i = 1:numel(train_NE)
    NE = train_NE{i}(:);
    CBV = train_CBV{i}(:);
    
    % Gamma-convolved NE (causal)
    NE_gamma = conv(NE,h_gamma,'full');
    NE_gamma = NE_gamma(1:length(NE));
    
    % Build design matrix: [raw NE, gamma-convolved NE]
    % X = [NE, NE_gamma];
    X = NE;
    
    % Remove NaN rows if any
    valid = all(~isnan(X),2) & ~isnan(CBV);
    
    X_train = [X_train; X(valid,:)];
    y_train = [y_train; CBV(valid)];
end

%% -----------------------
% Step 3: Ridge regression
% beta = (X'*X + lambda*I)\(X'*y)
[nSamples,nPred] = size(X_train);
Reg = lambda*eye(nPred);
beta = (X_train'*X_train + Reg) \ (X_train'*y_train);

%% -----------------------
% Step 4: Predict on test trial
NE_test = test_NE(:);
CBV_test = test_CBV(:);

NE_gamma_test = conv(NE_test,h_gamma,'full');
NE_gamma_test = NE_gamma_test(1:length(NE_test));

X_test = [NE_test];
yhat = X_test * beta;

%% -----------------------
% Step 5: Metrics
R2 = 1 - sum((yhat - CBV_test).^2)/sum((CBV_test - mean(CBV_test)).^2);
rval = corr(yhat, CBV_test);
fprintf('Test R^2 = %.3f, corr = %.3f\n', R2, rval);

%% -----------------------
% Step 6: Plot
tvec = (0:length(CBV_test)-1)/fs;
figure; hold on;
plot(tvec, CBV_test,'k','LineWidth',2);
plot(tvec, yhat,'r','LineWidth',1.5); yyaxis right
plot(tvec, NE_test,'b','LineWidth',1);
xlabel('Time (s)'); ylabel('Signal');
legend('True CBV','Predicted CBV','NE');
title(sprintf('Gamma+Ridge Prediction (R^2=%.3f, r=%.3f)',R2,rval));
grid on;


