%% CaMK-only CBV Model
clear; close all; clc;

fs = 30; % Sampling rate [Hz]
time_segment = ((13*fs)+1):(27*fs);

% ---------------- Load training data ----------------
if exist('modelData.mat','file')
    load('modelData.mat','modelData');
    fs = 30;
    time_segment = ((0*fs)+1):(13*fs);
    train_CaMK = modelData.train_CaMk(time_segment);
    train_CBV  = modelData.train_CBV(time_segment);
    fprintf('Loaded train data from modelData.mat\n');
else
    fprintf('modelData.mat not found. Please generate it first.\n');
    return
end

%% ---------------- Reshape and z-score ----------------
train_CaMK = zscore(train_CaMK(:));
train_CBV  = zscore(train_CBV(:));
time       = (1:length(train_CaMK))/fs;

%% ---------------- Kernel Functions ----------------
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));
kernel_fun_CaMK = @(p,t) p(1) * gamma_fun(max(t-p(4),0), p(2), p(3)); % CaMK positive

kernel_length = 10; % seconds
t_kernel = (0:1/fs:kernel_length)';

%% ---------------- Initial guesses & bounds ----------------
p0_CaMK = [0.5, 2, 1, 0];  
lb_CaMK = [0.01, 1, 0.1, 0];  
ub_CaMK = [5, 5, 5, 1];

opts = optimoptions('fmincon','Display','iter','MaxFunctionEvaluations',5000,'MaxIterations',5000);

%% ---------------- Fit ----------------
model_fun_CaMK = @(p) filter(kernel_fun_CaMK(p,t_kernel),1,train_CaMK);
cost_fun_CaMK  = @(p) norm(model_fun_CaMK(p) - train_CBV, 2);

p_fit_CaMK = fmincon(cost_fun_CaMK, p0_CaMK, [], [], [], [], lb_CaMK, ub_CaMK, [], opts);

CBV_pred = model_fun_CaMK(p_fit_CaMK);

%% ---------------- Metrics ----------------
rval = corr(CBV_pred, train_CBV);
R2   = 1 - sum((CBV_pred-train_CBV).^2)/sum((train_CBV-mean(train_CBV)).^2);
fprintf('CaMK-only fit: r=%.3f, R2=%.3f\n', rval, R2);

%% ---------------- Plot Kernel ----------------
model_CBV = figure;
subplot(1,2,1);
plot(t_kernel, kernel_fun_CaMK(p_fit_CaMK,t_kernel),'k-','LineWidth',2);
title('Fitted CaMK Kernel'); legend('CaMK'); axis square; grid on

%% ---------------- Print learned parameters ----------------
fprintf('\n==== Learned Parameters (CaMK only) ====\n');
fprintf('CaMK: amp=%.3f, tau=%.3f, scale=%.3f, delay=%.2f\n', p_fit_CaMK);

%% ---------------- Plot Predictions ----------------
subplot(1,2,2);
timevec = (1:length(train_CBV))/fs;
CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK,t_kernel),1,train_CaMK);

plot(timevec, train_CBV,'r-','LineWidth',1.5); hold on
plot(timevec, CBV_pred,'m-','LineWidth',1.5);
xlabel('Time (s)'); ylabel('CBV (z-score)');
legend('Actual CBV','Predicted CBV','Location','northeast');
title(sprintf('CaMK-only: r=%.2f, R2=%.2f',rval,R2));
axis square; grid on
savefig(model_CBV,'Model_Fit_CaMKonly.fig');
set(model_CBV, 'PaperPositionMode', 'auto');

print(model_CBV,'-dpdf','-fillpage','Model_Fit_CaMKonly.pdf');
print(model_CBV,'-dpng','-r300','Model_Fit_CaMKonly.png');
close(model_CBV);

%% ---------------- Test on Transitions ----------------
load('testData.mat');
fs = 30; test_segment = ((0*fs)+1):(60*fs);
trans_types = fieldnames(testData);
results = struct();

for tt = 1:length(trans_types)
    trans = trans_types{tt};
    CaMK_sig   = zscore(testData.(trans).CaMK(test_segment));
    CBV_actual = zscore(testData.(trans).CBV_total(test_segment));

    pad_len = length(t_kernel);
    CaMK_pad  = [flipud(CaMK_sig(1:pad_len)); CaMK_sig; flipud(CaMK_sig(end-pad_len+1:end))];

    pred_CaMK_pad = filter(kernel_fun_CaMK(p_fit_CaMK,t_kernel),1,CaMK_pad);

    start_idx = pad_len+1;
    end_idx   = pad_len+length(CaMK_sig);
    pred_CaMK = pred_CaMK_pad(start_idx:end_idx);

    CBV_pred_total = zscore(pred_CaMK);
    CBV_actual     = zscore(CBV_actual);

    r_total  = corr(CBV_pred_total, CBV_actual);
    R2_total = 1 - sum((CBV_pred_total-CBV_actual).^2) / sum((CBV_actual-mean(CBV_actual)).^2);

    fprintf('%s: CaMK-only r=%.2f, R2=%.2f\n',trans,r_total,R2_total);

    % Plot
    tvec = (1:length(CBV_actual))/fs;
    f = figure('Name',trans,'NumberTitle','off');
    plot(tvec, CBV_actual,'r','LineWidth',1.5); hold on
    plot(tvec, CBV_pred_total,'m','LineWidth',1.5);
    xlabel('Time (s)'); ylabel('CBV (z-score)');
    legend('Actual CBV','Predicted CBV','Location','best');
    title(sprintf('%s: CaMK-only r=%.2f, R2=%.2f',trans,r_total,R2_total));
    axis square; grid on
    savefig(f,[trans '_Prediction_CaMKonly.fig']);
    set(f, 'PaperPositionMode', 'auto');

    print(f,'-dpdf','-fillpage',[trans '_Prediction_CaMKonly.pdf']);
    print(f,'-dpng','-r300',[trans '_Prediction_CaMKonly.png']);
    close(f)
end

%% ---------------- Test on OptoData ----------------
load('OptoData.mat'); % contains OptoData.train_CaMk, OptoData.train_CBV
test_segment = ((12*fs)+1):(25*fs);

CaMK_sig   = zscore(OptoData.train_CaMk(test_segment));
CBV_actual = zscore(OptoData.train_CBV(test_segment));

CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK,t_kernel),1,CaMK_sig);
CBV_pred_total= zscore(CBV_pred_CaMK);

r_total  = corr(CBV_pred_total, CBV_actual);
R2_total = 1 - sum((CBV_pred_total-CBV_actual).^2) / sum((CBV_actual-mean(CBV_actual)).^2);

tvec = (1:length(CBV_actual))/fs;
f = figure('Name','OptoData_CaMKonly','NumberTitle','off');
plot(tvec, CBV_actual,'r','LineWidth',1.5); hold on
plot(tvec, CBV_pred_total,'m','LineWidth',1.5);
xlabel('Time (s)'); ylabel('CBV (z-score)');
fprintf('OptoData: CaMK-only r=%.2f, R2=%.2f',r_total,R2_total)
title(sprintf('OptoData: CaMK-only r=%.2f, R2=%.2f',r_total,R2_total));
legend('Actual CBV','Predicted CBV','Location','best');
axis square; grid on
savefig(f,'OptoData_Prediction_CaMKonly.fig');
set(f, 'PaperPositionMode', 'auto');

print(f,'-dpdf','-fillpage','OptoData_Prediction_CaMKonly.pdf');
print(f,'-dpng','-r300','OptoData_Prediction_CaMKonly.png');
close(f);
