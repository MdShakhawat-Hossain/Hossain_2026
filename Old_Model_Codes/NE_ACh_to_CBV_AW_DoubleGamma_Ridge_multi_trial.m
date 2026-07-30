% function NECBV_MultiTrial_OptimizeGamma(train_NE, train_CBV, test_NE, test_CBV, fs)
% Multi-trial NECBV prediction using optimized double gamma kernels
% train_NE, train_CBV, test_NE, test_CBV are cell arrays
% fs = sampling frequency
clearvars -EXCEPT AnalysisResults;
close all; 
clc;
fs = 30;                  % sampling rate [Hz]
time_segment = ((10*fs)+1) : (25*fs);

NEf_T = AnalysisResults.NEACh011.Stim.P_NE.RPadSol.GFP.GFPRaw(:,time_segment);
NEf_T_Cell = mat2cell(NEf_T,ones(size(NEf_T,1),1));
NEf_T_Cell = cellfun(@(x) x(:), NEf_T_Cell, 'UniformOutput', false);

CBVf_T = AnalysisResults.NEACh011.Stim.P_NE.RPadSol.CBV.CBVRaw(:,time_segment);
CBVf_T_Cell = mat2cell(CBVf_T,ones(size(CBVf_T,1),1));
CBVf_T_Cell = cellfun(@(x) x(:), CBVf_T_Cell, 'UniformOutput', false);

NE_avg = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP(time_segment);
CBV_avg = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV(time_segment);

% train_idx = 1:2;
test_idx = 1:length(NEf_T_Cell);

% train_NE = NEf_T_Cell(train_idx);
train_NE = cell(1,1);
train_NE{1} = NE_avg;
train_CBV =  cell(1,1);
train_CBV{1} = CBV_avg;

% train_CBV = CBVf_T_Cell(train_idx);

test_NE = NEf_T_Cell(test_idx);
test_CBV = CBVf_T_Cell(test_idx);
%% --- Ensure column vectors ---
train_NE  = cellfun(@(x) x(:), train_NE, 'UniformOutput', false);
train_CBV = cellfun(@(x) x(:), train_CBV, 'UniformOutput', false);
test_NE   = cellfun(@(x) x(:), test_NE, 'UniformOutput', false);
test_CBV  = cellfun(@(x) x(:), test_CBV, 'UniformOutput', false);
%% --- Average NE and CBV to estimate lead ---
% NE_avg = mean(cell2mat(cellfun(@(x) pad_trunc(x,length(train_NE{1})), train_NE,'UniformOutput',false)),2);
% CBV_avg = mean(cell2mat(cellfun(@(x) pad_trunc(x,length(train_CBV{1})), train_CBV,'UniformOutput',false)),2);

% Compute lead in samples
maxLagSec = 5;
lead_samples = estimate_lead_from_xcorr(NE_avg, CBV_avg, fs, maxLagSec);
%% --- Optimize gamma parameters ---
% Initial guesses: [amp1, peak1, width1, amp2, peak2, width2]
x0 = [1, 3, 0.5, -0.6, 6, 0.7]; 
lb = [-2, 0.1, 0.1, -2, 0.1, 0.1];
ub = [2, 10, 5, 2, 15, 5];

% Build objective function for all training trials
objfun = @(p) gamma_fit_error_multi(p, train_NE, train_CBV, fs, lead_samples);

options = optimset('MaxFunEvals',5000,'MaxIter',5000,'TolFun',1e-7,'TolX',1e-7);
p_fit = fminsearch(objfun, x0, options);

fprintf('Optimized gamma params: %s\n', mat2str(p_fit,3));

% Generate optimized kernels
t_k = (0:1/fs:10)'; % 10 s max kernel
g1 = p_fit(1)*( (t_k./p_fit(2)).^(p_fit(2)-1).*exp(-t_k/p_fit(3)) );
g2 = p_fit(4)*( (t_k./p_fit(5)).^(p_fit(5)-1).*exp(-t_k/p_fit(6)) );

%% --- Build training matrix ---
X_train = []; y_train = [];
for tr = 1:numel(train_NE)
    NE = shift_signal_lead(train_NE{tr}, lead_samples);
    CBV = train_CBV{tr};
    c1 = conv(NE, g1, 'full'); c1 = c1(1:length(NE));
    c2 = conv(NE, g2, 'full'); c2 = c2(1:length(NE));
    Xtr = [c1, c2];
    valid = all(~isnan(Xtr),2) & ~isnan(CBV);
    X_train = [X_train; Xtr(valid,:)];
    y_train = [y_train; CBV(valid)];
end

%% --- Ridge regression ---
lambda = 0.1; % regularization
[nSamp, nPred] = size(X_train);
beta = (X_train'*X_train + lambda*eye(nPred)) \ (X_train'*y_train);

figure;

plot(t_k,g1,'b','LineWidth',2); hold on;
plot(t_k,g2,'r','LineWidth',2);
legend('Gamma 1','Gamma 2');
title('Gamma Kernels');
axis square
%% --- Predict on test trials with per-trial R2 and r ---
y_all_test = []; yhat_all_test = [];

% figure('Name','Predictions','NumberTitle','off');
for tr = 1:numel(test_NE)
    NEt = shift_signal_lead(test_NE{tr}, lead_samples);
    CBVt = test_CBV{tr};
    tc1 = conv(NEt, g1, 'full'); tc1 = tc1(1:length(NEt));
    tc2 = conv(NEt, g2, 'full'); tc2 = tc2(1:length(NEt));
    Xt = [tc1, tc2];
    valid_t = all(~isnan(Xt),2) & ~isnan(CBVt);
    yhat = Xt(valid_t,:) * beta;
    y_true = CBVt(valid_t);

    y_all_test = [y_all_test; y_true];
    yhat_all_test = [yhat_all_test; yhat];
    % Compute metrics
    r_trial = corr(y_true, yhat);
    R2_trial = 1 - sum((y_true - yhat).^2)/sum((y_true - mean(y_true)).^2);
    fprintf('Test %.3f: r=%.3f, R^2=%.3f\n',tr, r_trial, R2_trial);
    % % Plot
    % subplot(numel(test_NE),1,tr);
    figure(tr)
    tvec = (0:length(y_true)-1)/fs;
    plot(tvec, y_true, 'k','LineWidth',2); hold on;
    plot(tvec, yhat, 'r','LineWidth',2);
    xlabel('Time (s)'); ylabel('CBV');
    title(sprintf('Trial %d: r=%.3f, R^2=%.3f', tr, r_trial, R2_trial));
    legend('Actual','Predicted');
    axis square
    xlim([0 tvec(end)])
end

%% --- Metrics ---
r = corr(y_all_test, yhat_all_test);
R2 = 1 - sum((y_all_test-yhat_all_test).^2)/sum((y_all_test-mean(y_all_test)).^2);
fprintf('Overall Test: r=%.3f, R^2=%.3f\n', r, R2);

figure;

plot(t_k,g1,'b','LineWidth',2); hold on;
plot(t_k,g2,'r','LineWidth',2);
legend('Gamma 1','Gamma 2');
title('Gamma Kernels');
axis square

%% --- Supporting functions ---
function y = pad_trunc(x,N)
x = x(:); y = zeros(N,1); L = min(N,length(x)); y(1:L) = x(1:L); end

function lead_samples = estimate_lead_from_xcorr(NE, CBV, fs, maxLag_sec)
maxLag = round(maxLag_sec*fs);
xc = xcorr(CBV, NE, maxLag,'coeff'); lags=-maxLag:maxLag;
[~, idx] = max(abs(xc));
lag_opt = lags(idx); lead_samples = -lag_opt;
fprintf('Optimal lead: %.3f s (%d samples)\n', lead_samples/fs, lead_samples);
end

function x_shifted = shift_signal_lead(x, s)
N = length(x);
if s >= N, x_shifted=zeros(N,1); elseif s <= -N, x_shifted=zeros(N,1);
elseif s >=0, x_shifted=[x(s+1:end); zeros(s,1)]; else s_abs=-s; x_shifted=[zeros(s_abs,1); x(1:end-s_abs)]; end
end

function err = gamma_fit_error_multi(p, NE_trials, CBV_trials, fs, lead_samples)
t_k = (0:1/fs:10)'; % max kernel 10 s
g1 = p(1)*( (t_k./p(2)).^(p(2)-1).*exp(-t_k/p(3)) );
g2 = p(4)*( (t_k./p(5)).^(p(5)-1).*exp(-t_k/p(6)) );
err_all = [];
for tr=1:numel(NE_trials)
    NE = shift_signal_lead(NE_trials{tr}, lead_samples);
    CBV = CBV_trials{tr};
    c1 = conv(NE, g1,'full'); c1 = c1(1:length(NE));
    c2 = conv(NE, g2,'full'); c2 = c2(1:length(NE));
    Xtr = [c1,c2];
    valid = all(~isnan(Xtr),2) & ~isnan(CBV);
    yhat = Xtr(valid,:) * [1;1]; % simple sum to fit gamma only
    err_all = [err_all; CBV(valid)-yhat];
end
err = sum(err_all.^2);
end
