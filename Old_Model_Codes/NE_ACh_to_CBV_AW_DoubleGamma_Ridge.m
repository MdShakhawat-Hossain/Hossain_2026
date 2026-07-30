clearvars -EXCEPT AnalysisResults;
close all; 
clc;


fs = 30;                  % sampling rate [Hz]
time_segment = ((5*fs)+1) : (30*fs);

NEStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP;
CBVStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV;

NEStimL = AnalysisResults.NEAChGi002.Stim.P_NE.RPadSol.GFP.GFP;
CBVStimL = AnalysisResults.NEAChGi002.Stim.P_NE.RPadSol.CBV.CBV;

AWAKEtoNREM_CBV = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.NE_CBV;
AWAKEtoNREM_NE = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_NE;

NREMtoAWAKE_CBV = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
NREMtoAWAKE_NE = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;

NREMtoREM_CBV = AnalysisResults.NEACh009.Transitions.NREMtoREM.NE_CBV;
NREMtoREM_NE = AnalysisResults.NEACh009.Transitions.NREMtoREM.GRAB_NE;

REMtoAWAKE_CBV = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
REMtoAWAKE_NE = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;

train_NE = cell(1,2);
train_NE{1} = AWAKEtoNREM_NE;%NEStimR(time_segment);


train_CBV = cell(1,2);
train_CBV{1} = AWAKEtoNREM_CBV; %CBVStimR(time_segment);

%%
test_NE = cell(1,1);
test_NE{1} = AWAKEtoNREM_NE;%NEStimL(time_segment);

test_CBV = cell(1,1);
test_CBV{1} = AWAKEtoNREM_CBV; %CBVStimL(time_segment);

%% Parameters
HRFDur = 10;              % duration of gamma kernels in seconds
t = (0:1/fs:HRFDur)';     % time vector for kernels
lambda = 1;               % ridge penalty (tune this later)
%% Define two gamma kernels: main + undershoot
% Param format: [amp, tau, scale]
gamma_fun = @(params,t) params(1) * ( (t./params(2)).^( (params(2)/params(3))^2*8*log10(2) ) ) ...
                       .* exp( (t-params(2))/(-1*((params(3)^2)/params(2)/8/log10(2))) );

% Example initial guesses
params1 = [1,1, 1];    % positive peak
params2 = [-1,1,1]; % negative undershoot

g1 = gamma_fun(params1,t);
g2 = gamma_fun(params2,t);

% Normalize for stability
g1 = g1 / max(abs(g1));
g2 = g2 / max(abs(g2));
%% Build design matrix for TRAINING
X_train = [];
y_train = [];
maxLagSec = 5;  % max lag in seconds

% lead_samples = estimate_lead_from_xcorr(train_NE{1}, train_CBV{1}, fs, maxLagSec);
lead_samples = estimate_lead_from_xcorr(NEStimR, CBVStimR, fs, maxLagSec);

lead_samples = 0;
%% --- Helper for safe signal shifting ---
shift_signal_safe = @(x,s) shift_signal_lead(x,s);
for tr = 1:length(train_NE)
    NE = train_NE{tr}(:);
    CBV = train_CBV{tr}(:);
    NEt_shift = shift_signal_safe(NE, lead_samples);

    % Convolve NE with kernels
    X1 = conv(NEt_shift, g1, 'full'); X1 = X1(1:length(NEt_shift));
    X2 = conv(NEt_shift, g2, 'full'); X2 = X2(1:length(NEt_shift));

    Xtrial = [X1 X2];  % two predictors
    valid = ~isnan(sum(Xtrial,2)) & ~isnan(CBV);

    X_train = [X_train; Xtrial(valid,:)];
    y_train = [y_train; CBV(valid)];
end

%% Ridge regression
Reg = lambda * eye(size(X_train,2));
beta = (X_train' * X_train + Reg) \ (X_train' * y_train);

%% Build design matrix for TEST
X_test = [];
y_test = [];
% lead_samples = estimate_lead_from_xcorr(test_NE{1}, test_CBV{1}, fs, maxLagSec);
for tr = 1:length(test_NE)
    NE = test_NE{tr}(:);
    CBV = test_CBV{tr}(:);
    NEt_shift = shift_signal_safe(NE, lead_samples);

    X1 = conv(NEt_shift, g1, 'full'); X1 = X1(1:length(NEt_shift));
    X2 = conv(NEt_shift, g2, 'full'); X2 = X2(1:length(NEt_shift));

    Xtrial = [X1 X2];
    valid = ~isnan(sum(Xtrial,2)) & ~isnan(CBV);

    X_test = [X_test; Xtrial(valid,:)];
    y_test = [y_test; CBV(valid)];
end

%% Predict
yhat = X_test * beta;

%% Performance metrics
rval = corr(yhat, y_test);
SSE = sum((yhat - y_test).^2);
SST = sum((y_test - mean(y_test)).^2);
R2 = 1 - SSE/SST;

fprintf('Double-Gamma Ridge: r=%.3f, R2=%.3f\n', rval, R2);

%% Plot results
figure;
subplot(1,2,1);
plot(t,g1,'b','LineWidth',2); hold on;
plot(t,g2,'r','LineWidth',2);
legend('Gamma 1','Gamma 2');
title('Gamma Kernels');
axis square
subplot(1,2,2);
plot_time = (1:length(y_test))/fs;
plot(plot_time,NE,'g','LineWidth',1.5); hold on; plot(plot_time,NEt_shift,'b-','LineWidth',1.5)
yyaxis right

plot(plot_time,y_test,'m','LineWidth',1.5); hold on
plot(plot_time,yhat,'r-','LineWidth',1.5);

legend('NE','NE Shifted','Actual CBV','Predicted');
title('Test Prediction');
xlabel('Time (s)')
axis square
%% --- Safe shift function ---
function x_shifted = shift_signal_lead(x, s)
% Shift x by s samples so that positive s moves signal earlier (NE leads)
N = length(x);
if s >= N
    x_shifted = zeros(N,1);
elseif s <= -N
    x_shifted = zeros(N,1);
elseif s >= 0
    % Move earlier: remove first s samples, pad zeros at the end
    x_shifted = [x(s+1:end); zeros(s,1)];
else
    % Move later: prepend zeros
    s_abs = -s;
    x_shifted = [zeros(s_abs,1); x(1:end-s_abs)];
end
end

%% --- Estimate lead from cross-correlation ---
function lead_samples = estimate_lead_from_xcorr(NE, CBV, fs, maxLag_sec)
NE = NE(:); CBV = CBV(:);
maxLag = round(maxLag_sec * fs);
xc = xcorr(CBV, NE, maxLag, 'coeff');
lags = -maxLag:maxLag;
[~, idx] = max(abs(xc)); % use absolute peak
lag_opt = lags(idx);
lead_samples = -lag_opt; % negative lag_opt => NE leads
fprintf('Optimal lead from xcorr: %.3f s (%d samples)\n', lead_samples/fs, lead_samples);
end
