% function NE_to_CBV_DoubleGamma_Delay(train_NE, train_CBV, test_NE, test_CBV, fs)

% NE_to_CBV_DoubleGamma_Delay
% Double-gamma + ridge predictor with automatic delay estimated from
% the first training trial. Simple/hard-coded gamma params but you can edit them.
%
% Inputs:
%   train_NE, train_CBV - either cell arrays of trials {trial_i} or column vectors
%   test_NE,  test_CBV  - either cell arrays or column vectors (can be single trial)
%   fs                  - sampling frequency (Hz)
%
% Example:
%   NE_to_CBV_DoubleGamma_Delay(train_NE, train_CBV, test_NE, test_CBV, 30)

clearvars -EXCEPT AnalysisResults;
close all; 
clc;

% load('AnalysisResults.mat')
fs = 30;                  % sampling rate [Hz]
time_segment = ((10*fs)+1) : (25*fs);

NEStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP;
CBVStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV;

NEStimL = AnalysisResults.NEACh009.Stim.P_NE.LPadSol.GFP.GFP;
CBVStimL = AnalysisResults.NEACh009.Stim.P_NE.LPadSol.CBV.CBV;


train_NE = NEStimR(time_segment);
train_NE = train_NE(:);

train_CBV= CBVStimR(time_segment);
train_CBV = train_CBV(:);

test_NE = NEStimR(time_segment); test_NE = test_NE(:);
test_CBV = CBVStimR(time_segment);test_CBV = test_CBV(:);

% function NECBV_doubleGamma_xcorr(train_NE, train_CBV, test_NE, test_CBV, fs)
% NECBV_doubleGamma_xcorr
% Predict CBV from NE using double gamma kernels and ridge regression
% Automatically calculates optimal lead from cross-correlation of first trial
%
% Inputs:
%   train_NE, train_CBV - cell arrays of training trials
%   test_NE, test_CBV   - cell arrays of testing trials
%   fs                  - sampling frequency (Hz)

if ~iscell(train_NE), train_NE = {train_NE(:)}; end
if ~iscell(train_CBV), train_CBV = {train_CBV(:)}; end
if ~iscell(test_NE),  test_NE  = {test_NE(:)};  end
if ~iscell(test_CBV), test_CBV = {test_CBV(:)}; end

nTrain = numel(train_NE);
nTest  = numel(test_NE);

%% --- PARAMETERS ---
HRFdur = 8;             % kernel duration in seconds
t_k = (0:1/fs:HRFdur)'; % kernel time vector
lambda = 1;             % ridge regularization

% Hard-coded double gamma kernels
p1 = [1.0, 3.0, 0.5];   % positive peak
p2 = [-0.6, 6.0, 0.7];  % slower negative undershoot
gamma_kernel = @(p,t) p(1) * ((t+eps).^(p(2)-1) .* exp(-t./p(3)));
g1 = gamma_kernel(p1, t_k); g1 = g1/max(abs(g1));
g2 = gamma_kernel(p2, t_k); g2 = g2/max(abs(g2));

%% --- Estimate lead from first training trial
maxLagSec = 5;  % max lag in seconds
lead_samples = estimate_lead_from_xcorr(train_NE{1}, train_CBV{1}, fs, maxLagSec);

%% --- Helper for safe signal shifting ---
shift_signal_safe = @(x,s) shift_signal_function(x,s);

%% --- Build training matrix ---
X_train = []; y_train = [];
for tr = 1:nTrain
    NE = train_NE{tr}(:);
    CBV = train_CBV{tr}(:);
    NE_shifted = shift_signal_safe(NE, lead_samples);
    c1 = conv(NE_shifted, g1, 'full'); c1 = c1(1:length(NE_shifted));
    c2 = conv(NE_shifted, g2, 'full'); c2 = c2(1:length(NE_shifted));
    Xtr = [c1, c2];
    valid = all(~isnan(Xtr),2) & ~isnan(CBV);
    X_train = [X_train; Xtr(valid,:)];      
    y_train = [y_train; CBV(valid)];        
end

%% --- Ridge regression ---
[nSamp, nPred] = size(X_train);
beta = (X_train' * X_train + lambda*eye(nPred)) \ (X_train' * y_train);

%% --- Predict on test trials ---
y_all_test = []; yhat_all_test = [];
figure('Name','Predictions per test trial','NumberTitle','off');
for tr = 1:nTest
    NEt = test_NE{tr}(:); CBVt = test_CBV{tr}(:);
    NEt_shift = shift_signal_safe(NEt, -lead_samples);
    tc1 = conv(NEt_shift, g1, 'full'); tc1 = tc1(1:length(NEt_shift));
    tc2 = conv(NEt_shift, g2, 'full'); tc2 = tc2(1:length(NEt_shift));
    Xt = [tc1, tc2];
    valid_t = all(~isnan(Xt),2) & ~isnan(CBVt);
    yhat = Xt(valid_t,:) * beta;
    y_true = CBVt(valid_t);
    y_all_test = [y_all_test; y_true];
    yhat_all_test = [yhat_all_test; yhat];

    % Plot
    subplot(nTest,1,tr);
    tvec = (0:length(y_true)-1)/fs;
    plot(tvec, y_true,'k','LineWidth',1.2); hold on;
    plot(tvec, yhat,'r--','LineWidth',1.1);
    title(sprintf('Test trial %d',tr));
    xlabel('Time (s)'); ylabel('CBV'); legend('Actual','Predicted');
end

%% --- Metrics ---
r = corr(y_all_test, yhat_all_test);
R2 = 1 - sum((y_all_test - yhat_all_test).^2) / sum((y_all_test - mean(y_all_test)).^2);
fprintf('Overall Test: r = %.3f, R^2 = %.3f\n', r, R2);

%% --- Plot kernels and example NE ---
figure('Name','Kernels and NE shift','NumberTitle','off');
subplot(3,1,1);
plot(t_k,g1,'b','LineWidth',2); hold on; plot(t_k,g2,'r','LineWidth',2);
xlabel('Time (s)'); ylabel('Kernel'); legend('g1','g2'); title('Double gamma kernels');

if nTest>=1
    subplot(3,1,2);
    NEexample = test_NE{1}(:);
    plot((0:length(NEexample)-1)/fs, NEexample,'k'); hold on;
    plot((0:length(NEexample)-1)/fs, shift_signal_safe(NEexample, lead_samples),'b--');
    legend('NE original','NE shifted');
    title('Example NE (original vs shifted)');
end

subplot(3,1,3);
stem(beta); xlabel('Kernel #'); ylabel('Weight'); title('Learned beta');

% end

%% --- Safe shift function ---
function x_shifted = shift_signal_function(x, s)
N = length(x);
if s >= N
    x_shifted = zeros(N,1);
elseif s <= -N
    x_shifted = zeros(N,1);
elseif s >= 0
    x_shifted = [zeros(s,1); x(1:N-s)];
else
    s_abs = -s;
    x_shifted = [x(s_abs+1:end); zeros(s_abs,1)];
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
