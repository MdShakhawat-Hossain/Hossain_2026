%% NE + ACh CBV Model
clear; close all; clc;

fs = 30; % Sampling rate [Hz]
time_segment = ((13*fs)+1):(27*fs);

% ---------------- Load training data ----------------
if exist('modelData.mat','file')
    load('modelData.mat','modelData');
    fs = 30;
    time_segment = ((0*fs)+1):(13*fs);
    train_NE   = modelData.train_NE(time_segment);
    train_ACh  = modelData.train_ACh(time_segment);
    train_CBV  = modelData.train_CBV(time_segment);
    fprintf('Loaded train data from modelData.mat\n');
else
    fprintf('modelData.mat not found. Please generate it first.\n');
    return
end

%% ---------------- Reshape and z-score ----------------
train_NE   = zscore(train_NE(:));
train_ACh  = zscore(train_ACh(:));
train_CBV  = zscore(train_CBV(:));
time       = (1:length(train_NE))/fs;

%% ---------------- Kernel Functions ----------------
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));
kernel_fun_NE   = @(p,t) -p(1) * gamma_fun(max(t-p(4),0), p(2), p(3)); % NE: negative
kernel_fun_ACh  = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3)); % ACh: positive

kernel_length = 10; % seconds
t_kernel = (0:1/fs:kernel_length)';

%% ---------------- Initial guesses & bounds ----------------
p0_NE   = [0.5, 2, 1, 0];  lb_NE   = [0.01, 1, 0.1, 0];  ub_NE   = [5, 3, 2, 1];
p0_ACh  = [0.5, 2, 1, 0];  lb_ACh  = [0.01, 1, 0.1, 0];  ub_ACh  = [5, 3, 3, 2];

opts = optimoptions('fmincon','Display','iter','MaxFunctionEvaluations',5000,'MaxIterations',5000);

%% ---------------- Joint Fit ----------------
p0_joint = [p0_NE, p0_ACh];
lb_joint = [lb_NE, lb_ACh];
ub_joint = [ub_NE, ub_ACh];

model_fun_joint = @(p) filter(kernel_fun_NE(p(1:4),t_kernel),1,train_NE) + ...
                       filter(kernel_fun_ACh(p(5:8),t_kernel),1,train_ACh);

cost_fun_joint = @(p) norm(model_fun_joint(p) - train_CBV, 2);

p_fit_joint = fmincon(cost_fun_joint, p0_joint, [], [], [], [], lb_joint, ub_joint, [], opts);

p_fit_NE  = p_fit_joint(1:4);
p_fit_ACh = p_fit_joint(5:8);

CBV_pred = zscore(model_fun_joint(p_fit_joint));

%% ---------------- Metrics ----------------
rval = corr(CBV_pred, zscore(train_CBV));
R2   = 1 - sum((CBV_pred-zscore(train_CBV)).^2)/sum((zscore(train_CBV)-mean(zscore(train_CBV))).^2);
fprintf('NE+ACh fit: r=%.3f, R2=%.3f\n', rval, R2);

%% ---------------- Plot Kernels ----------------
model_CBV = figure;
subplot(1,2,1);
plot(t_kernel, kernel_fun_NE(p_fit_NE,t_kernel),'g-','LineWidth',2); hold on
plot(t_kernel, kernel_fun_ACh(p_fit_ACh,t_kernel),'b-','LineWidth',2);
full_Kernel = kernel_fun_NE(p_fit_NE,t_kernel) + kernel_fun_ACh(p_fit_ACh,t_kernel);
plot(t_kernel, full_Kernel,'r-','LineWidth',2);
title('Fitted Kernels'); legend('NE','ACh','full','Location','northeast');
axis square; grid on

%% ---------------- Print learned parameters ----------------
fprintf('\n==== Learned Parameters (NE + ACh) ====\n');
fprintf('NE:  amp=%.3f, tau=%.3f, scale=%.3f, delay=%.2f\n', p_fit_NE);
fprintf('ACh: amp=%.3f, tau=%.3f, scale=%.3f, delay=%.2f\n', p_fit_ACh);

%% ---------------- Plot Predictions ----------------
subplot(1,2,2);
timevec = (1:length(train_CBV))/fs;
CBV_pred_NE  = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
CBV_pred_ACh = filter(kernel_fun_ACh(p_fit_ACh, t_kernel), 1, train_ACh);

plot(timevec, train_CBV,'r-','LineWidth',1.5); hold on
plot(timevec, CBV_pred,'m-','LineWidth',1.5);
plot(timevec, zscore(CBV_pred_NE),'g-','LineWidth',1.2);
plot(timevec, zscore(CBV_pred_ACh),'b-','LineWidth',1.2);
xlabel('Time (s)'); ylabel('CBV (z-score)');
legend('Actual CBV','Predicted CBV','NE contribution','ACh contribution','Location','northeast');
title(sprintf('NE+ACh: r=%.2f, R2=%.2f',rval,R2));
axis square; grid on
savefig(model_CBV,'Model_Fit_NEACh.fig');
set(model_CBV, 'PaperPositionMode', 'auto');

print(model_CBV,'-dpdf','-fillpage','Model_Fit_NEACh.pdf');
print(model_CBV,'-dpng','-r300','Model_Fit_NEACh.png');
close(model_CBV);

%% ---------------- Test on Transitions ----------------
load('testData.mat');
fs = 30; test_segment = ((0*fs)+1):(60*fs);
trans_types = fieldnames(testData);
results = struct();

for tt = 1:length(trans_types)
    trans = trans_types{tt};
    NE_sig     = zscore(testData.(trans).NE(test_segment));
    ACh_sig    = zscore(testData.(trans).ACh(test_segment));
    CBV_actual = zscore(testData.(trans).CBV_total(test_segment));

    pad_len = length(t_kernel);
    NE_pad  = [flipud(NE_sig(1:pad_len)); NE_sig; flipud(NE_sig(end-pad_len+1:end))];
    ACh_pad = [flipud(ACh_sig(1:pad_len)); ACh_sig; flipud(ACh_sig(end-pad_len+1:end))];

    pred_NE_pad  = filter(kernel_fun_NE(p_fit_NE,t_kernel),1,NE_pad);
    pred_ACh_pad = filter(kernel_fun_ACh(p_fit_ACh,t_kernel),1,ACh_pad);

    start_idx = pad_len+1;
    end_idx   = pad_len+length(NE_sig);
    pred_NE   = pred_NE_pad(start_idx:end_idx);
    pred_ACh  = pred_ACh_pad(start_idx:end_idx);

    CBV_pred_total = zscore(pred_NE + pred_ACh);
    CBV_actual     = zscore(CBV_actual);

    r_total  = corr(CBV_pred_total, CBV_actual);
    R2_total = 1 - sum((CBV_pred_total-CBV_actual).^2) / sum((CBV_actual-mean(CBV_actual)).^2);

    fprintf('%s: NE+ACh r=%.2f, R2=%.2f\n',trans,r_total,R2_total);

    % Plot
    tvec = (1:length(CBV_actual))/fs;
    f = figure('Name',trans,'NumberTitle','off');
    plot(tvec, CBV_actual,'r','LineWidth',1.5); hold on
    plot(tvec, CBV_pred_total,'m','LineWidth',1.5);
    plot(tvec, zscore(pred_NE),'g-','LineWidth',1.2);
    plot(tvec, zscore(pred_ACh),'b-','LineWidth',1.2);
    xlabel('Time (s)'); ylabel('CBV (z-score)');
    legend('Actual CBV','Predicted CBV','NE','ACh','Location','best');
    title(sprintf('%s: NE+ACh r=%.2f, R2=%.2f',trans,r_total,R2_total));
    axis square; grid on
    savefig(f,[trans '_Prediction_NEACh.fig']);
    set(f, 'PaperPositionMode', 'auto');

    print(f,'-dpdf','-fillpage',[trans '_Prediction_NEACh.pdf']);
    print(f,'-dpng','-r300',[trans '_Prediction_NEACh.png']);
    close(f)
end
