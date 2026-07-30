%% NECBV_SingleGammaDelay__NE_CaMK.m
clear; close all; clc;

fs = 30; % Sampling rate [Hz]
time_segment = ((13*fs)+1):(27*fs);

% Check if modelData.mat exists
if exist('modelData.mat','file')
    load('modelData.mat','modelData');
    fs = 30;
    time_segment = ((0*fs)+1):(13*fs);
    train_NE   = modelData.train_NE(time_segment);
    train_CaMK = modelData.train_CaMk(time_segment);
    train_CBV  = modelData.train_CBV(time_segment);
    fprintf('Loaded train data (NE + CaMK) from modelData.mat\n');
else
    % If file does not exist, calculate from raw data
    fprintf('modelData.mat not found. Calculating training data...\n');
    
    %% ---------------- Collect data from multiple mice ----------------
    NE_mice   = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};
    CaMK_mice = {'NEACh056','NEACh059','NEACh061','NEACh065','NEACh066'};

    % Initialize matrices
    NE_all = [];
    CBV_NE_all = [];

    load('AnalysisResults.mat');
    for i = 1:length(NE_mice)
        mouse_name = NE_mice{i};
        NE_all(:,i)     = AnalysisResults.(mouse_name).Stim.P_NE.RPadSol.GFP.GFP(time_segment);
        CBV_NE_all(:,i) = AnalysisResults.(mouse_name).Stim.P_NE.RPadSol.CBV.CBV(time_segment);
    end
    train_NE = mean(NE_all,2);
    CBV_NE   = mean(CBV_NE_all,2);

    load('AnalysisResults_CaMKIIa.mat');
    CaMK_all = [];
    CBV_CaMK_all = [];
    for i = 1:length(CaMK_mice)
        mouse_name = CaMK_mice{i};
        CaMK_all(:,i)     = AnalysisResults.(mouse_name).Stim.P_NE.RPadSol.GFP.GFP(time_segment);
        CBV_CaMK_all(:,i) = AnalysisResults.(mouse_name).Stim.P_NE.RPadSol.CBV.CBV(time_segment);
    end
    train_CaMK = mean(CaMK_all,2);
    CBV_CaMk   = mean(CBV_CaMK_all,2); 

    train_CBV = (CBV_NE + CBV_CaMk)/2;

    % Save the training data
    modelData.train_NE   = train_NE;
    modelData.train_CaMk = train_CaMK;
    modelData.train_CBV  = train_CBV;
    save('modelData.mat','modelData');
    fprintf('Training data calculated and saved to modelData.mat\n');
end

%% ---------------- Reshape and % ----------------
train_NE   = (train_NE(:));
train_CaMK = (train_CaMK(:));
train_CBV  = (train_CBV(:));
time       = (1:length(train_NE))/fs;

%% ---------------- Kernel Functions ----------------
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));
kernel_fun_NE   = @(p,t) -p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));
kernel_fun_CaMK = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));

% Kernel length
kernel_length = 15; % seconds
t_kernel = (0:1/fs:kernel_length)';

%% ---------------- Initial guesses ----------------
p0_NE   = [0.5, 2, 1, 0];
p0_CaMK = [0.5, 2, 1, 0];

%% ---------------- Parameter bounds ----------------
lb_NE   = [0.01, 1, 0.1, 0];   ub_NE   = [3, 3, 2, 1];
% lb_ACh  = [0.01, 1, 0.1, 0];   ub_ACh  = [5, 3, 3, 2];
lb_CaMK = [0.01, 1, 0.1, 0];   ub_CaMK = [3, 3, 3, 2];

opts = optimoptions('fmincon','Display','iter','MaxFunctionEvaluations',5000,'MaxIterations',10000);

%% ---------------- Fit Mode ----------------
fit_mode = 'joint'; % 'joint' or 'sequential'

switch fit_mode
    case 'joint'
        % Joint fitting
        p0_joint = [p0_NE, p0_CaMK];
        lb_joint = [lb_NE, lb_CaMK];
        ub_joint = [ub_NE, ub_CaMK];

        model_fun_joint = @(p) filter(kernel_fun_NE(p(1:4), t_kernel), 1, train_NE) + ...
                               filter(kernel_fun_CaMK(p(5:8), t_kernel), 1, train_CaMK);

        cost_fun_joint = @(p) norm(model_fun_joint(p) - train_CBV, 2);

        p_fit_joint = fmincon(cost_fun_joint, p0_joint, [], [], [], [], lb_joint, ub_joint, [], opts);
        
        % p_fit_NE   = p_fit_joint(1:4);
        % p_fit_CaMK = p_fit_joint(5:8);
        p_fit_NE = [0.029, 1.077, 0.955, 0.53];
        % ACh:  amp = 0.062, tau = 2.048, scale = 2.276, delay = 0.18
        p_fit_CaMK = [0.011, 2.144, 2.439, 0.00];

        % NE:   amp = 0.029, tau = 1.077, scale = 0.955, delay = 0.53
% ACh:  amp = 0.011, tau = 1.379, scale = 0.692, delay = 0.09
% CaMK: amp = 0.011, tau = 2.144, scale = 2.439, delay = 0.00


        CBV_pred_NE   = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
        CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, train_CaMK);

        CBV_pred = CBV_pred_NE + CBV_pred_CaMK;
        % CBV_pred = model_fun_joint(p_fit_joint);

        % Metrics
        r_train = corr(CBV_pred, train_CBV);
        R2_train = 1 - sum((CBV_pred - train_CBV).^2) / sum((train_CBV - mean(train_CBV)).^2);
        fprintf('Training r=%.3f, R2=%.3f\n', r_train, R2_train);

    case 'sequential'
        % Sequential fitting
        cost_fun_NE = @(p) norm(filter(kernel_fun_NE(p, t_kernel), 1, train_NE) - train_CBV);
        p_fit_NE = fmincon(cost_fun_NE, p0_NE, [], [], [], [], lb_NE, ub_NE, [], opts);
        CBV_pred_NE = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
        
        resid1 = train_CBV - CBV_pred_NE;
        
        cost_fun_CaMK = @(p) norm(filter(kernel_fun_CaMK(p, t_kernel), 1, train_CaMK) - resid1);
        p_fit_CaMK = fmincon(cost_fun_CaMK, p0_CaMK, [], [], [], [], lb_CaMK, ub_CaMK, [], opts);
        CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, train_CaMK);
        
        CBV_pred = CBV_pred_NE + CBV_pred_CaMK;
end
%%
% p_fit_NE = [0.571, 2.561, 2.479, 0.70];
% ACh:  amp = 0.062, tau = 2.048, scale = 2.276, delay = 0.18
% p_fit_CaMK = [0.325, 2.458, 2.042, 1.28];
%% ---------------- Metrics ----------------
rval = corr(CBV_pred, train_CBV);
R2   = 1 - sum((CBV_pred-train_CBV).^2)/sum((train_CBV-mean(train_CBV)).^2);
fprintf('%s fit: r=%.3f, R2=%.3f\n', fit_mode, rval, R2);

%% ---------------- Plot Kernels ----------------
model_CBV = figure;
subplot(1,2,1);
plot(t_kernel, kernel_fun_NE(p_fit_NE,t_kernel),'g-','LineWidth',2); hold on
plot(t_kernel, kernel_fun_CaMK(p_fit_CaMK,t_kernel),'k-','LineWidth',2); 
full_Kernel = kernel_fun_NE(p_fit_NE,t_kernel) + kernel_fun_CaMK(p_fit_CaMK,t_kernel);
plot(t_kernel, full_Kernel,'r-','LineWidth',2);
xlim([0 kernel_length])
title('Fitted Kernels'); legend('NE','CaMKIIa','full','Location','northeast'); 
axis square;

%% ---------------- Print learned parameters ----------------
fprintf('\n==== Learned Parameters ====\n');
fprintf('NE:   amp = %.3f, tau = %.3f, scale = %.3f, delay = %.2f\n', p_fit_NE);
fprintf('CaMK: amp = %.3f, tau = %.3f, scale = %.3f, delay = %.2f\n', p_fit_CaMK);
fprintf('\n')

    %%  model AIC
    n = length(train_CBV);
    k_full = 8;  % 4 params per kernel x 2
    SSE_full = sum((train_CBV - CBV_pred).^2);
    AIC_full = n * log(SSE_full / n) + 2 * k_full;
    fprintf('NE+CaMK model AIC: %.2f\n \n', AIC_full)
%% ---------------- Plot Predictions ----------------
subplot(1,2,2);
timevec = (1:length(train_CBV))/fs;

CBV_pred_NE   = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, train_CaMK);

plot(timevec, train_CBV,'r-','LineWidth',1.5); hold on; 
plot(timevec, CBV_pred,'m-','LineWidth',1.5); hold on
plot(timevec, (CBV_pred_NE),'g-','LineWidth',1.2);
plot(timevec, (CBV_pred_CaMK),'k-','LineWidth',1.2);

xlabel('Time (s)'); ylabel('CBV (%)');
legend('Actual CBV','Predicted CBV','NE contribution','CaMK contribution','Location','northeast');
title(sprintf('%s prediction: r=%.2f',fit_mode,rval));
axis square;
savefig(model_CBV, 'Model_Fit_NECaMK.fig');
    set(model_CBV, 'PaperPositionMode', 'auto');

print(model_CBV,'-dpdf','-fillpage','Model_Fit_NECaMK.pdf');
print(model_CBV,'-dpng','-r300','Model_Fit_NECaMK.png'); 
close(model_CBV);

%% ---------------- Test on Transitions ----------------
load('testData.mat'); % Transition data
fs = 30; test_segment = ((0*fs)+1):(60*fs);

trans_types = fieldnames(testData);
results = struct();

for tt = 1:length(trans_types)
    trans = trans_types{tt};
    
    NE_sig = (testData.(trans).NE(test_segment));
    CaMK_sig = (testData.(trans).CaMK(test_segment));
    CBV_actual = (testData.(trans).CBV_total(test_segment));

    pad_len = length(t_kernel);
    NE_pad = [flipud(NE_sig(1:pad_len)); NE_sig; flipud(NE_sig(end-pad_len+1:end))];
    CaMK_pad = [flipud(CaMK_sig(1:pad_len)); CaMK_sig; flipud(CaMK_sig(end-pad_len+1:end))];
    
    CBV_pred_NE_pad   = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, NE_pad);
    CBV_pred_CaMK_pad = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, CaMK_pad);
    
    start_idx = pad_len + 1;
    end_idx = pad_len + length(NE_sig);
    CBV_pred_NE   = CBV_pred_NE_pad(start_idx:end_idx);
    CBV_pred_CaMK = CBV_pred_CaMK_pad(start_idx:end_idx);
    
    CBV_pred = CBV_pred_NE + CBV_pred_CaMK;
    
    CBV_pred = (CBV_pred);
    CBV_pred_NE = (CBV_pred_NE);
    CBV_pred_CaMK = (CBV_pred_CaMK);
    CBV_actual = (CBV_actual);

    r_total = corr(CBV_pred, CBV_actual);
    R2_total = 1 - sum((CBV_pred - CBV_actual).^2) / sum((CBV_actual - mean(CBV_actual)).^2);
    
    results.(trans).CBV_pred_total = CBV_pred;
    results.(trans).CBV_pred_NE = CBV_pred_NE;
    results.(trans).CBV_pred_CaMK = CBV_pred_CaMK;
    results.(trans).CBV_actual = CBV_actual;
    results.(trans).metrics.r = r_total;
    results.(trans).metrics.R2 = R2_total;
    fprintf('%s: NE+CaMK prediction r=%.2f, R2=%.2f\n', trans, r_total, R2_total);

    timevec = (1:length(CBV_actual))/fs;
    f = figure('Name', trans, 'NumberTitle', 'off');
    plot(timevec, CBV_actual, 'r', 'LineWidth', 1.5); yyaxis right
    plot(timevec, CBV_pred, 'm', 'LineWidth', 1.5); hold on
    plot(timevec, (CBV_pred_NE), 'g-', 'LineWidth', 1.2);
    plot(timevec, (CBV_pred_CaMK), 'k-', 'LineWidth', 1.2);

    xlabel('Time (s)'); ylabel('CBV (%)');
    title(sprintf('%s: NE+CaMK prediction r=%.2f', trans, r_total));
    legend('Actual CBV', 'Predicted CBV', 'NE contribution','CaMK contribution','Location','bestoutside');
    axis square; grid on
    
    savefig(f, [trans '_Prediction_NECaMK.fig']);
    set(f, 'PaperPositionMode', 'auto');
    print(f, '-dpdf', '-fillpage', [trans '_Prediction_NECaMK.pdf']);
    print(f, '-dpng', '-r300', [trans '_Prediction_NECaMK.png']);
    close(f)

        %%  model AIC
    n = length(CBV_pred);
    k_full = 8;  % 4 params per kernel x 3
    SSE_full = sum((CBV_actual - CBV_pred).^2);
    AIC_full = n * log(SSE_full / n) + 2 * k_full;
    fprintf('NE+CaMK model AIC: %.2f\n \n', AIC_full)
end
%% optodata 
load('optoData.mat'); % your optogenetic experiment data
fs = 30; 
opto_segment = ((0*fs)+1):(30*fs);

opto_NE   = (OptoData.train_NE(opto_segment));
opto_CaMK = (OptoData.train_CaMk(opto_segment));
opto_CBV  = (OptoData.train_CBV(opto_segment));

pad_len = 5*fs;%length(t_kernel);
opto_NE_pad   = [flipud(opto_NE(1:pad_len));   opto_NE;   flipud(opto_NE(end-pad_len+1:end))];
opto_CaMK_pad = [flipud(opto_CaMK(1:pad_len)); opto_CaMK; flipud(opto_CaMK(end-pad_len+1:end))];

opto_pred_NE_pad   = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, opto_NE_pad);
opto_pred_CaMK_pad = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, opto_CaMK_pad);

start_idx = pad_len + 1;
end_idx   = pad_len + length(opto_NE);
opto_pred_NE   = opto_pred_NE_pad(start_idx:end_idx);
opto_pred_CaMK = opto_pred_CaMK_pad(start_idx:end_idx);

opto_pred_total = (opto_pred_NE + opto_pred_CaMK);
opto_pred_NE    = (opto_pred_NE);
opto_pred_CaMK  = (opto_pred_CaMK);
opto_CBV        = (opto_CBV);
r_opto  = corr(opto_pred_total, opto_CBV);
R2_opto = 1 - sum((opto_pred_total - opto_CBV).^2) / sum((opto_CBV - mean(opto_CBV)).^2);
fprintf('OptoData: NE+CaMK prediction r=%.2f, R2=%.2f\n', r_opto, R2_opto);


tvec = (1:length(opto_CBV))/fs;
f = figure('Name','OptoData','NumberTitle','off');
plot(tvec, opto_CBV,'r-','LineWidth',1.5); yyaxis right
hold on
plot(tvec, opto_pred_total,'m-','LineWidth',1.5);
plot(tvec, opto_pred_NE,'g-','LineWidth',1.2);
plot(tvec, opto_pred_CaMK,'k-','LineWidth',1.2);
xlabel('Time (s)'); ylabel('CBV (%)');
legend('Actual CBV','Predicted CBV','NE contribution','CaMK contribution');
title(sprintf('OptoData NE+CaMK: r=%.2f, R2=%.2f',r_opto,R2_opto));
axis square; grid on
savefig(f,'OptoData_Prediction_NECaMK.fig');
set(f, 'PaperPositionMode', 'auto');
print(f,'-dpdf','-fillpage','OptoData_Prediction_NECaMK.pdf');
print(f,'-dpng','-r300','OptoData_Prediction_NECaMK.png');
close(f);


