clearvars -EXCEPT AnalysisResults;
% close all; 
clc;

fs = 30;                  % sampling rate [Hz]
time_segment = ((5*fs)+1) : (30*fs);

%% Example data pulls
NEStimR = AnalysisResults.NEAChGi002.Stim.P_NE.RPadSol.GFP.GFP(time_segment);
CBVStimR = AnalysisResults.NEAChGi002.Stim.P_NE.RPadSol.CBV.CBV(time_segment);
AChStimR = AnalysisResults.NEAChGi002.Stim.P_ACh.LPadSol.GFP.GFP(time_segment);

AWAKEtoNREM_CBV = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.NE_CBV;
AWAKEtoNREM_NE  = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_NE;
AWAKEtoNREM_ACh = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_ACh; % add ACh
%% Training data
train_NE  = {NEStimR};
train_ACh = {AChStimR};
train_CBV = {CBVStimR};
%% Test data
test_NE  = {NEStimR};
test_ACh = {AChStimR};
test_CBV = {CBVStimR};
%% Parameters
HRFDur = 10;              % duration of gamma kernels in seconds
t = (0:1/fs:HRFDur)';     % time vector for kernels
lambda = 1;               % ridge penalty
maxLagSec = 5;            % max lag for xcorr
optimizeGamma = true;     % <-- set false to use hard-coded params
%% Gamma kernel definition
gamma_fun = @(params,t) params(1) * ...
    ((t./params(2)).^(((params(2)/params(3))^2*8*log10(2)))) .* ...
    exp((t-params(2))/(-1*((params(3)^2)/params(2)/8/log10(2))));

% Initial guesses
init1 = [1, 1, 1];    % positive
init2 = [-1, 1, 1];   % negative

%% Optionally optimize gamma params
if optimizeGamma
    fprintf('Optimizing gamma parameters...\n');
    objfun = @(p) gamma_loss(p, train_NE, train_ACh, train_CBV, fs, t, lambda, maxLagSec);
    p0 = [init1, init2]; % [amp1 tau1 scale1 amp2 tau2 scale2]
    opts = optimset('Display','iter','MaxFunEvals',200,'MaxIter',100);
    p_opt = fminsearch(objfun, p0, opts);
    params1 = p_opt(1:3);
    params2 = p_opt(4:6);
else
    params1 = init1;
    params2 = init2;
end

g1 = gamma_fun(params1,t); g1 = g1 / max(abs(g1));
g2 = gamma_fun(params2,t); g2 = g2 / max(abs(g2));

%% === TRAIN ===
X_train = []; y_train = [];
lead_samples = estimate_lead_from_xcorr(train_NE{1}, train_CBV{1}, fs, maxLagSec);
for tr = 1:length(train_NE)
    NE  = train_NE{tr}(:);
    ACh = train_ACh{tr}(:);
    CBV = train_CBV{tr}(:);

    NEs  = shift_signal_lead(NE, lead_samples);
    AChs = shift_signal_lead(ACh, lead_samples);

    % Convolve both NE and ACh with g1/g2
    X_NE1  = conv(NEs,  g1, 'full'); X_NE1  = X_NE1(1:length(NEs));
    X_NE2  = conv(NEs,  g2, 'full'); X_NE2  = X_NE2(1:length(NEs));
    X_ACh1 = conv(AChs, g1, 'full'); X_ACh1 = X_ACh1(1:length(AChs));
    X_ACh2 = conv(AChs, g2, 'full'); X_ACh2 = X_ACh2(1:length(AChs));

    Xtrial = [X_NE1 X_NE2 X_ACh1 X_ACh2];
    valid  = ~isnan(sum(Xtrial,2)) & ~isnan(CBV);
    X_train = [X_train; Xtrial(valid,:)];
    y_train = [y_train; CBV(valid)];
end

% Ridge regression
Reg = lambda * eye(size(X_train,2));
beta = (X_train' * X_train + Reg) \ (X_train' * y_train);

%% === TEST ===
X_test = []; y_test = [];
lead_samples = estimate_lead_from_xcorr(test_NE{1}, test_CBV{1}, fs, maxLagSec);
for tr = 1:length(test_NE)
    NE  = test_NE{tr}(:);
    ACh = test_ACh{tr}(:);
    CBV = test_CBV{tr}(:);

    NEs  = shift_signal_lead(NE, lead_samples);
    AChs = shift_signal_lead(ACh, lead_samples);

    X_NE1  = conv(NEs,  g1, 'full'); X_NE1  = X_NE1(1:length(NEs));
    X_NE2  = conv(NEs,  g2, 'full'); X_NE2  = X_NE2(1:length(NEs));
    X_ACh1 = conv(AChs, g1, 'full'); X_ACh1 = X_ACh1(1:length(AChs));
    X_ACh2 = conv(AChs, g2, 'full'); X_ACh2 = X_ACh2(1:length(AChs));

    Xtrial = [X_NE1 X_NE2 X_ACh1 X_ACh2];
    valid  = ~isnan(sum(Xtrial,2)) & ~isnan(CBV);

    X_test = [X_test; Xtrial(valid,:)];
    y_test = [y_test; CBV(valid)];
end

%% Predict
yhat = X_test * beta;

%% Metrics
rval = corr(yhat, y_test);
SSE = sum((yhat - y_test).^2);
SST = sum((y_test - mean(y_test)).^2);
R2 = 1 - SSE/SST;
fprintf('Double-Gamma Ridge: r=%.3f, R2=%.3f\n', rval, R2);

%% Plot
figure;
subplot(1,2,1);
plot(t,g1,'b','LineWidth',2); hold on;
plot(t,g2,'r','LineWidth',2);
legend('Gamma 1','Gamma 2'); title('Gamma Kernels'); axis square

subplot(1,2,2);
plot_time = (1:length(y_test))/fs;
plot(plot_time,y_test,'m','LineWidth',1.5); hold on
plot(plot_time,yhat,'r-','LineWidth',1.5);
legend('Actual CBV','Predicted');
title(sprintf('Test Prediction (r=%.2f, R^2=%.2f)',rval,R2));
xlabel('Time (s)'); axis square

%% --- Helper functions ---
function loss = gamma_loss(p, train_NE, train_ACh, train_CBV, fs, t, lambda, maxLagSec)
    params1 = p(1:3); params2 = p(4:6);
    gamma_fun = @(params,t) params(1) * ...
        ((t./params(2)).^(((params(2)/params(3))^2*8*log10(2)))) .* ...
        exp((t-params(2))/(-1*((params(3)^2)/params(2)/8/log10(2))));
    g1 = gamma_fun(params1,t); g1 = g1/max(abs(g1));
    g2 = gamma_fun(params2,t); g2 = g2/max(abs(g2));

    X = []; y = [];
    lead_samples = estimate_lead_from_xcorr(train_NE{1}, train_CBV{1}, fs, maxLagSec);
    for tr = 1:length(train_NE)
        NE  = train_NE{tr}(:);
        ACh = train_ACh{tr}(:);
        CBV = train_CBV{tr}(:);

        NE = shift_signal_lead(NE, lead_samples);
        ACh = shift_signal_lead(ACh, lead_samples);

        X_NE1  = conv(NE,  g1,'full'); X_NE1  = X_NE1(1:length(NE));
        X_NE2  = conv(NE,  g2,'full'); X_NE2  = X_NE2(1:length(NE));
        X_ACh1 = conv(ACh, g1,'full'); X_ACh1 = X_ACh1(1:length(ACh));
        X_ACh2 = conv(ACh, g2,'full'); X_ACh2 = X_ACh2(1:length(ACh));

        Xtrial = [X_NE1 X_NE2 X_ACh1 X_ACh2];
        valid  = ~isnan(sum(Xtrial,2)) & ~isnan(CBV);
        X = [X; Xtrial(valid,:)];
        y = [y; CBV(valid)];
    end
    Reg = lambda*eye(size(X,2));
    beta = (X'*X+Reg)\(X'*y);
    yhat = X*beta;
    SSE = sum((yhat-y).^2); SST = sum((y-mean(y)).^2);
    R2 = 1 - SSE/SST;
    loss = -R2; % maximize R2
end

function x_shifted = shift_signal_lead(x, s)
    N = length(x);
    if s >= N || s <= -N
        x_shifted = zeros(N,1);
    elseif s >= 0
        x_shifted = [x(s+1:end); zeros(s,1)];
    else
        s_abs = -s;
        x_shifted = [zeros(s_abs,1); x(1:end-s_abs)];
    end
end

function lead_samples = estimate_lead_from_xcorr(NE, CBV, fs, maxLag_sec)
    NE = NE(:); CBV = CBV(:);
    maxLag = round(maxLag_sec * fs);
    xc = xcorr(CBV, NE, maxLag, 'coeff');
    lags = -maxLag:maxLag;
    [~, idx] = max(abs(xc));
    lag_opt = lags(idx);
    lead_samples = -lag_opt;
    fprintf('Optimal lead: %.3f s (%d samples)\n', lead_samples/fs, lead_samples);
end
