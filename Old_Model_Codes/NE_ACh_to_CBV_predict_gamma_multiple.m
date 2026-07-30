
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
% function Gamma_NE_to_CBV(train_NE, train_CBV, test_NE, test_CBV, fs, lag_before_sec, nGammas)
% Multi-trial causal NE->CBV predictor using sum of gamma kernels
%
% train_NE, train_CBV: cell arrays of training trials
% test_NE, test_CBV    : single test trial vectors
% fs                   : sampling frequency (Hz)
% lag_before_sec       : maximum causal window in seconds
% nGammas              : number of gamma components to fit (allow pos/neg amplitudes)

%% Step 1: Compute optimal lag from first trial
% --------- PARAMETERS ---------
fs = 30;                       % Sampling rate (Hz)
maxGammas = 1;        % maximum number of gamma components to try

lag_before_sec = 2;                  % Maximum causal lag (seconds)
maxlag_samples_xcorr = round(10 * fs); % Max lag in samples

%% =======================
%% Gamma-based NE -> CBV predictor (multi-trial, causal, gain term, negative gamma)
%% =======================
% function NE_to_CBV_Gamma_MultiTrial(train_NE, train_CBV, test_NE, test_CBV, fs, lag_before_sec, maxGammas)

% Ensure column vectors
for i = 1:numel(train_NE), train_NE{i} = train_NE{i}(:); end
for i = 1:numel(train_CBV), train_CBV{i} = train_CBV{i}(:); end
test_NE = test_NE(:);
test_CBV = test_CBV(:);

%% -----------------------
% Step 1: Cross-correlation on first trial to estimate optimal lag
NE1 = train_NE{1};
CBV1 = train_CBV{1};
maxlag_samples = round(lag_before_sec*fs);
[xc, lags] = xcorr(CBV1-mean(CBV1), NE1-mean(NE1), maxlag_samples, 'coeff');
[~, Imax] = max(abs(xc));
optLag = lags(Imax);
fprintf('Optimal lag (samples) = %d (%.3f s)\n', optLag, optLag/fs);

figure;
plot(lags/fs, xc,'k','LineWidth',1.5); hold on;
plot(optLag/fs, xc(Imax),'ro','MarkerFaceColor','r');
xlabel('Lag (s)'); ylabel('Cross-corr'); title('Cross-correlation NE vs CBV'); grid on;

%% -----------------------
% Step 2: Automatic gamma selection with both positive-only and mixed-sign gammas
[bestParams, bestN, bestGain, cvR2_all, modelType] = AutoGammaSelection_Gain(train_NE, train_CBV, fs, lag_before_sec, maxGammas);

fprintf('Selected %d gamma(s), Model type: %s, CV R2 = %.3f\n', bestN, modelType, max(cvR2_all));

%% -----------------------
% Step 3: Predict on test trial
CBV_pred = conv_sum_gamma_gain(test_NE, bestParams, bestGain, fs, lag_before_sec, bestN);
CBV_pred = CBV_pred(1:length(test_CBV));

% Metrics
R2 = 1 - sum((CBV_pred - test_CBV).^2)/sum((test_CBV - mean(test_CBV)).^2);
rval = corr(CBV_pred, test_CBV);
fprintf('Test R^2 = %.3f, corr = %.3f\n', R2, rval);

%% -----------------------
% Step 4: Plots
tvec = (0:length(test_CBV)-1)/fs;

figure;
plot(tvec, test_CBV,'k','LineWidth',1.5); hold on;
plot(tvec, CBV_pred,'r','LineWidth',1.2); yyaxis right
plot(tvec, test_NE,'b--','LineWidth',1);
xlabel('Time (s)'); ylabel('CBV / NE'); 
legend('True CBV','Predicted CBV','NE signal');
title(sprintf('Gamma prediction (R^2=%.3f, r=%.3f)',R2,rval));

% Plot fitted impulse responses
figure; hold on;
for k = 1:bestN
    a = bestParams((k-1)*3 +1);
    b = bestParams((k-1)*3 +2);
    c = bestParams((k-1)*3 +3);
    tkernel = (0:1/fs:lag_before_sec);
    h = c*(tkernel.^(a-1) .* exp(-tkernel/b))/(b^a * gamma(a));
    if c<0
        plot(tkernel, h,'r','LineWidth',2);
    else
        plot(tkernel, h,'b','LineWidth',2);
    end
end
xlabel('Time (s)'); ylabel('Impulse response'); title('Fitted gamma kernel(s)'); grid on;
legend('Negative gamma','Positive gamma');



%% ========================
%% Supporting functions

function [bestParams, bestN, bestGain, cvR2_all, modelType] = AutoGammaSelection_Gain(train_NE, train_CBV, fs, lag_before_sec, maxGammas)
cvR2_all = nan(maxGammas,2); % col1: positive-only, col2: mixed-sign
bestR2 = -Inf;
bestParams = []; bestN = 0; bestGain = 1; modelType = '';

for nGam = 1:maxGammas
    for model = 1:2
        % 1 = positive-only, 2 = mixed-sign
        R2_perTrial = nan(numel(train_NE),1);
        for holdOut = 1:numel(train_NE)
            % Training data
            NEtrain = train_NE; NEtrain(holdOut) = [];
            CBVtrain = train_CBV; CBVtrain(holdOut) = [];
            NEtest = train_NE{holdOut};
            CBVtest = train_CBV{holdOut};

            if model==1
                c_bounds = [0 5];  % positive only
            else
                c_bounds = [-5 5]; % allow negative
            end

            [params_fit, gain] = FitGammaMultiTrial_Gain(NEtrain, CBVtrain, fs, lag_before_sec, nGam, c_bounds);

            CBV_pred = conv_sum_gamma_gain(NEtest, params_fit, gain, fs, lag_before_sec, nGam);
            CBV_pred = CBV_pred(1:length(CBVtest));
            R2_perTrial(holdOut) = 1 - sum((CBV_pred - CBVtest).^2)/sum((CBVtest - mean(CBVtest)).^2);
        end

        cvR2_all(nGam,model) = mean(R2_perTrial);

        % Update best
        if cvR2_all(nGam,model) > bestR2
            bestR2 = cvR2_all(nGam,model);
            bestN = nGam;
            bestParams = params_fit;
            bestGain = gain;
            modelType = ternary(model==1,'Positive-only','Mixed-sign');
        end
    end
end
end

function [params_fit, gain] = FitGammaMultiTrial_Gain(train_NE, train_CBV, fs, lag_before_sec, nGammas, c_bounds)
% Flatten training data
NE_all = cell2mat(train_NE(:));
CBV_all = cell2mat(train_CBV(:));

% Initial guess and bounds: [a1,b1,c1, ..., gain]
x0 = []; lb = []; ub = [];
for k=1:nGammas
    x0 = [x0, 2, 0.5, 1];
    lb = [lb, 0.5, 0.01, c_bounds(1)];
    ub = [ub, 10, 5, c_bounds(2)];
end
x0 = [x0, 1]; lb = [lb, 0]; ub = [ub, 5];

opts = optimoptions('lsqcurvefit','Display','off','MaxIter',1500);
params_all = lsqcurvefit(@(p,NE) conv_sum_gamma_gain(NE,p(1:end-1),p(end),fs,lag_before_sec,nGammas), x0, NE_all, CBV_all, lb, ub, opts);

params_fit = params_all(1:end-1);
gain = params_all(end);
end

function CBV_pred = conv_sum_gamma_gain(NE, params, gain, fs, lag_before_sec, nGam)
NE = NE(:);
CBV_pred = zeros(size(NE));
for k=1:nGam
    a = params((k-1)*3 +1);
    b = params((k-1)*3 +2);
    c = params((k-1)*3 +3);
    t = 0:1/fs:lag_before_sec;
    h = c*(t.^(a-1).*exp(-t/b))/(b^a*gamma(a));
    tmp = conv(NE,h,'full');
    CBV_pred = CBV_pred + tmp(1:length(NE));
end
CBV_pred = CBV_pred * gain;
end

%% Helper ternary
function out = ternary(cond,valTrue,valFalse)
if cond, out=valTrue; else out=valFalse; end
end

