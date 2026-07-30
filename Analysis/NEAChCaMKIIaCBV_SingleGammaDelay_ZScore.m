clear; close all; clc;

fs = 30; % Sampling rate [Hz]
time_segment = ((13*fs)+1):(27*fs);

% Check if modelData.mat exists
if exist('modelData.mat','file')
    load('modelData.mat','modelData');
    fs = 30;
    time_segment = ((0*fs)+1):(13*fs);
    train_NE   = modelData.train_NE(time_segment);
    train_ACh  = modelData.train_ACh(time_segment);
    train_CaMK = modelData.train_CaMk(time_segment);
    train_CBV  = modelData.train_CBV(time_segment);
    fprintf('Loaded train data from modelData.mat\n');
else
    % If file does not exist, calculate from raw data
    fprintf('modelData.mat not found. Calculating training data...\n');
    
    %% ---------------- Collect data from multiple mice ----------------
    NE_mice   = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};
    CaMK_mice = {'NEACh056','NEACh059','NEACh061','NEACh065','NEACh066'};

    % Initialize matrices
    NE_all = [];
    ACh_all = [];
    CBV_NE_all = [];
    CBV_ACh_all = [];

    load('AnalysisResults.mat');

    for i = 1:length(NE_mice)
        mouse_name = NE_mice{i};
        NE_all(:,i)  = AnalysisResults.(mouse_name).Stim.P_NE.RPadSol.GFP.GFP(time_segment);
        ACh_all(:,i) = AnalysisResults.(mouse_name).Stim.P_ACh.RPadSol.GFP.GFP(time_segment);
        CBV_NE_all(:,i) = AnalysisResults.(mouse_name).Stim.P_NE.RPadSol.CBV.CBV(time_segment);
        CBV_ACh_all(:,i) = AnalysisResults.(mouse_name).Stim.P_ACh.RPadSol.CBV.CBV(time_segment);
    end

    % Take mean across mice
    train_NE  = mean(NE_all,2);
    train_ACh = mean(ACh_all,2);
    CBV_NE    = mean(CBV_NE_all,2);
    CBV_ACh   = mean(CBV_ACh_all,2); 

    load('AnalysisResults_CaMKIIa.mat');

    % ---------------- CaMKIIa ----------------
    CaMK_all = [];
    CBV_CaMK_all = [];
    for i = 1:length(CaMK_mice)
        mouse_name = CaMK_mice{i};
        CaMK_all(:,i)     = AnalysisResults.(mouse_name).Stim.P_NE.RPadSol.GFP.GFP(time_segment);
        CBV_CaMK_all(:,i) = AnalysisResults.(mouse_name).Stim.P_NE.RPadSol.CBV.CBV(time_segment);
    end
    train_CaMK = mean(CaMK_all,2);
    CBV_CaMk   = mean(CBV_CaMK_all,2); 

    train_CBV = (CBV_NE + CBV_ACh + CBV_CaMk)/3;

    % Save the training data
    modelData.train_NE   = train_NE;
    modelData.train_ACh  = train_ACh;
    modelData.train_CaMk = train_CaMK;
    modelData.train_CBV  = train_CBV;
    save('modelData.mat','modelData');
    fprintf('Training data calculated and saved to modelData.mat\n');
end

%% ---------------- Reshape and z-score ----------------
train_NE   = (train_NE(:));
train_ACh  = (train_ACh(:));
train_CaMK = (train_CaMK(:));
train_CBV  = (train_CBV(:));
time       = (1:length(train_NE))/fs;

%% ---------------- Kernel Functions ----------------
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));

% NE: negative gamma with delay
kernel_fun_NE   = @(p,t) -p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));
% ACh: positive gamma with delay
kernel_fun_ACh  = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));
% CaMKIIa: positive gamma with delay
kernel_fun_CaMK = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));

% Parameterize kernel length (e.g., 7s or 15s)
kernel_length = 10; % seconds (test with 7 or 15)
t_kernel = (0:1/fs:kernel_length)';

%% ---------------- Initial guesses ----------------
p0_NE   = [0.5, 2, 1, 0]; % [amp, tau, scale, delay]
p0_ACh  = [0.5, 2, 1, 0];
p0_CaMK = [0.5, 2, 1, 0];

%% ---------------- Parameter bounds ----------------
lb_NE   = [0.01, 1, 0.1, 0];   ub_NE   = [5, 3, 3, 1];
lb_ACh  = [0.01, 1, 0.1, 0];   ub_ACh  = [5, 3, 3, 2];
lb_CaMK = [0.01, 1, 0.1, 0];   ub_CaMK = [5, 3, 3, 2];



%{
joint fit: r=0.984, R2=0.963

==== Learned Parameters ====
NE:   amp = 0.735, tau = 3.000, scale = 2.000, delay = 0.51
ACh:  amp = 0.020, tau = 3.000, scale = 0.148, delay = 0.80
CaMK: amp = 0.563, tau = 2.112, scale = 1.995, delay = 1.58

AWAKEtoNREM: Combined prediction r=0.93, R2=0.86
NREMtoAWAKE: Combined prediction r=0.96, R2=0.92
NREMtoREM: Combined prediction r=0.91, R2=0.81
REMtoAWAKE: Combined prediction r=0.98, R2=0.95

p0_NE   = [0.5, 2, 1, 0]; % [amp, tau, scale, delay]
p0_ACh  = [0.5, 2, 1, 0];
p0_CaMK = [0.5, 2, 1, 0];

%% ---------------- Parameter bounds ----------------
lb_NE   = [0.01, 1, 0.1, 0];   ub_NE   = [5, 3, 2, 1];
lb_ACh  = [0.01, 1, 0.1, 0];   ub_ACh  = [5, 3, 3, 1];
lb_CaMK = [0.01, 1, 0.1, 0];   ub_CaMK = [5, 3, 3, 3];
%}

opts = optimoptions('fmincon','Display','iter','MaxFunctionEvaluations',5000,'MaxIterations',5000);

%% ---------------- Fit Mode ----------------
fit_mode = 'joint'; % 'joint' or 'sequential'

switch fit_mode
    case 'joint'
        % ---------------- Joint fitting ----------------
        p0_joint = [p0_NE, p0_ACh, p0_CaMK];
        lb_joint = [lb_NE, lb_ACh, lb_CaMK];
        ub_joint = [ub_NE, ub_ACh, ub_CaMK];

        % Joint model function with causal filter
        model_fun_joint = @(p) filter(kernel_fun_NE(p(1:4), t_kernel), 1, train_NE) + ...
                               filter(kernel_fun_ACh(p(5:8), t_kernel), 1, train_ACh) + ...
                               filter(kernel_fun_CaMK(p(9:12), t_kernel), 1, train_CaMK);

        % Cost function: no trimming needed since filter preserves length
        cost_fun_joint = @(p) norm(model_fun_joint(p) - train_CBV, 2);

        % Fit the model
        p_fit_joint = fmincon(cost_fun_joint, p0_joint, [], [], [], [], lb_joint, ub_joint, [], opts);
        
        p_fit_NE = p_fit_joint(1:4);
        p_fit_ACh = p_fit_joint(5:8);
        p_fit_CaMK = p_fit_joint(9:12);

        % Compute prediction
        CBV_pred = model_fun_joint(p_fit_joint);

        % Metrics
        r_train = corr(CBV_pred, train_CBV);
        R2_train = 1 - sum((CBV_pred - train_CBV).^2) / sum((train_CBV - mean(train_CBV)).^2);
        % fprintf('Training r=%.3f, R2=%.3f\n', r_train, R2_train);

    case 'sequential'
        % ---------------- Sequential fitting ----------------
        % Step 1: Fit NE
        cost_fun_NE = @(p) norm(filter(kernel_fun_NE(p, t_kernel), 1, train_NE) - train_CBV);
        p_fit_NE = fmincon(cost_fun_NE, p0_NE, [], [], [], [], lb_NE, ub_NE, [], opts);
        CBV_pred_NE = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
        
        % Residual after NE
        resid1 = train_CBV - CBV_pred_NE;
        
        % Step 2: Fit ACh
        cost_fun_ACh = @(p) norm(filter(kernel_fun_ACh(p, t_kernel), 1, train_ACh) - resid1);
        p_fit_ACh = fmincon(cost_fun_ACh, p0_ACh, [], [], [], [], lb_ACh, ub_ACh, [], opts);
        CBV_pred_ACh = filter(kernel_fun_ACh(p_fit_ACh, t_kernel), 1, train_ACh);
        
        resid2 = resid1 - CBV_pred_ACh;
        
        % Step 3: Fit CaMK
        cost_fun_CaMK = @(p) norm(filter(kernel_fun_CaMK(p, t_kernel), 1, train_CaMK) - resid2);
        p_fit_CaMK = fmincon(cost_fun_CaMK, p0_CaMK, [], [], [], [], lb_CaMK, ub_CaMK, [], opts);
        CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, train_CaMK);
        
        % Combine predictions
        CBV_pred = CBV_pred_NE + CBV_pred_ACh + CBV_pred_CaMK;
end

%% ---------------- Metrics ----------------
rval = corr(CBV_pred, train_CBV);
R2 = 1 - sum((CBV_pred - train_CBV).^2) / sum((train_CBV - mean(train_CBV)).^2);
fprintf('%s fit: r=%.3f, R2=%.3f\n', fit_mode, rval, R2);


%% Full model AIC
n = length(train_CBV);
k_full = 12;  % 4 params per kernel x 3
SSE_full = sum((train_CBV - CBV_pred).^2);
AIC_full = n * log(SSE_full / n) + 2 * k_full;
fprintf('NE+ACh+CaMK model AIC: %.2f\n \n', AIC_full)
%% ---------------- Plot Kernels ----------------
model_CBV = figure;
subplot(1,2,1);
plot(t_kernel, kernel_fun_NE(p_fit_NE,t_kernel),'g-','LineWidth',2); hold on
plot(t_kernel, kernel_fun_CaMK(p_fit_CaMK,t_kernel),'k-','LineWidth',2); 
plot(t_kernel, kernel_fun_ACh(p_fit_ACh,t_kernel),'b-','LineWidth',2);
full_Kernel = kernel_fun_NE(p_fit_NE,t_kernel) + kernel_fun_CaMK(p_fit_CaMK,t_kernel) + kernel_fun_ACh(p_fit_ACh,t_kernel);
[Pval, Ploc] = max(full_Kernel);
t_Loc = Ploc/fs; % Time where kernel peaks
plot(t_kernel, full_Kernel,'r-','LineWidth',2);
xlim([0 kernel_length])
title('Fitted Kernels'); legend('NE','CaMKIIa','ACh','full','Location','northeast'); 
axis square; %grid on; grid minor

%% ---------------- Print learned parameters ----------------
fprintf('\n==== Learned Parameters ====\n');
fprintf('NE:   amp = %.3f, tau = %.3f, scale = %.3f, delay = %.2f\n', p_fit_NE);
fprintf('ACh:  amp = %.3f, tau = %.3f, scale = %.3f, delay = %.2f\n', p_fit_ACh);
fprintf('CaMK: amp = %.3f, tau = %.3f, scale = %.3f, delay = %.2f\n', p_fit_CaMK);
fprintf('\n')

%% ---------------- Plot Predictions ----------------
subplot(1,2,2);
timevec = (1:length(train_CBV))/fs;

% Prediction contributions
CBV_pred_NE = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
CBV_pred_ACh = filter(kernel_fun_ACh(p_fit_ACh, t_kernel), 1, train_ACh);
CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, train_CaMK);

plot(timevec, train_CBV,'r-','LineWidth',1.5); hold on; 
plot(timevec, CBV_pred,'m-','LineWidth',1.5); 
ylabel('CBV');
yyaxis right; hold on
plot(timevec, (CBV_pred_NE),'g-','LineWidth',1.2);
plot(timevec, (CBV_pred_ACh),'b-','LineWidth',1.2);
plot(timevec, (CBV_pred_CaMK),'k-','LineWidth',1.2);

xlabel('Time (s)'); ylabel('CBV');
legend('Actual CBV','Predicted CBV','NE contribution','ACh contribution','CaMK contribution','Location','northeast');
title(sprintf('%s prediction: r=%.2f',fit_mode));
axis square; %grid on; grid minor
savefig(model_CBV, 'Model_Fit_NEAChCaMK.fig');
set(model_CBV, 'PaperPositionMode', 'auto');

print(model_CBV,'-dpdf','-fillpage','Model_Fit_NEAChCaMK.pdf');
print(model_CBV,'-dpng','-r300','Model_Fit_NEAChCaMK.png'); 
close(model_CBV);
%% variance explained by each predictor


% % Variance decomposition
%     var_total = var(CBV_pred); % Total variance of predicted CBV
%     var_NE = var(CBV_pred_NE);
%     var_ACh = var(CBV_pred_ACh);
%     var_CaMK = var(CBV_pred_CaMK);
%     cov_NE_ACh = cov(CBV_pred_NE, CBV_pred_ACh); cov_NE_ACh = cov_NE_ACh(1,2); % Extract off-diagonal
%     cov_NE_CaMK = cov(CBV_pred_NE, CBV_pred_CaMK); cov_NE_CaMK = cov_NE_CaMK(1,2);
%     cov_ACh_CaMK = cov(CBV_pred_ACh, CBV_pred_CaMK); cov_ACh_CaMK = cov_ACh_CaMK(1,2);
% 
%     % Proportion of variance explained
%     prop_NE = (var_NE + cov_NE_ACh + cov_NE_CaMK) / var_total;
%     prop_ACh = (var_ACh + cov_NE_ACh + cov_ACh_CaMK) / var_total;
%     prop_CaMK = (var_CaMK + cov_NE_CaMK + cov_ACh_CaMK) / var_total;
% 
%     % Squared correlation method (for comparison)
%     r2_NE = corr(CBV_pred_NE, CBV_pred)^2;
%     r2_ACh = corr(CBV_pred_ACh, CBV_pred)^2;
%     r2_CaMK = corr(CBV_pred_CaMK, CBV_pred)^2;
% 
%     % Store results
%     % results.(trans).prop_var_NE = prop_NE;
%     % results.(trans).prop_var_ACh = prop_ACh;
%     % results.(trans).prop_var_CaMK = prop_CaMK;
%     % results.(trans).r2_NE = r2_NE;
%     % results.(trans).r2_ACh = r2_ACh;
%     % results.(trans).r2_CaMK = r2_CaMK;
% 
%     % Print results
%     fprintf('Variance explained (decomposition) - NE: %.2f%%, ACh: %.2f%%, CaMK: %.2f%%\n', ...
%              prop_NE*100, prop_ACh*100, prop_CaMK*100);
%     fprintf('Variance explained (r^2) - NE: %.2f%%, ACh: %.2f%%, CaMK: %.2f%%\n', ...
%             r2_NE*100, r2_ACh*100, r2_CaMK*100);

%% ---------------- Load kernels and testData ----------------
load('testData.mat'); % Transition data
fs = 30; test_segment = ((0*fs)+1):(60*fs);

trans_types = fieldnames(testData);
results = struct();

for tt = 1:length(trans_types)
    trans = trans_types{tt};
    
    % Grab and z-score averaged signals
    NE_sig = (testData.(trans).NE(test_segment));
    ACh_sig = (testData.(trans).ACh(test_segment));
    CaMK_sig = (testData.(trans).CaMK(test_segment));
    CBV_actual = (testData.(trans).CBV_total(test_segment));

    % Pad inputs for edge effects (reflection, kernel length)
    pad_len = length(t_kernel);
    NE_pad = [fliplr(NE_sig(1:pad_len)); NE_sig; fliplr(NE_sig(end-pad_len+1:end))];
    ACh_pad = [fliplr(ACh_sig(1:pad_len)); ACh_sig; fliplr(ACh_sig(end-pad_len+1:end))];
    CaMK_pad = [fliplr(CaMK_sig(1:pad_len)); CaMK_sig; fliplr(CaMK_sig(end-pad_len+1:end))];
    
    % Causal/zero-phase prediction on padded signals
    CBV_pred_NE_pad = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, NE_pad);  % Or filtfilt for zero-phase
    CBV_pred_ACh_pad = filter(kernel_fun_ACh(p_fit_ACh, t_kernel), 1, ACh_pad);
    CBV_pred_CaMK_pad = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, CaMK_pad);
    
    % Trim back to original length
    start_idx = pad_len + 1;
    end_idx = pad_len + length(NE_sig);
    CBV_pred_NE = CBV_pred_NE_pad(start_idx:end_idx);
    CBV_pred_ACh = CBV_pred_ACh_pad(start_idx:end_idx);
    CBV_pred_CaMK = CBV_pred_CaMK_pad(start_idx:end_idx);
    
    CBV_pred = CBV_pred_NE + CBV_pred_ACh + CBV_pred_CaMK;
    
    CBV_pred = (CBV_pred);
    CBV_pred_NE = (CBV_pred_NE);
    CBV_pred_ACh = (CBV_pred_ACh);
    CBV_pred_CaMK = (CBV_pred_CaMK);
    CBV_actual = (CBV_actual);
    % Metrics
    r_total = corr(CBV_pred, CBV_actual);
    R2_total = 1 - sum((CBV_pred - CBV_actual).^2) / sum((CBV_actual - mean(CBV_actual)).^2);
    
    results.(trans).CBV_pred_total = CBV_pred;
    results.(trans).CBV_pred_NE = CBV_pred_NE;
    results.(trans).CBV_pred_ACh = CBV_pred_ACh;
    results.(trans).CBV_pred_CaMK = CBV_pred_CaMK;
    results.(trans).CBV_actual = CBV_actual;
    results.(trans).metrics.r = r_total;
    results.(trans).metrics.R2 = R2_total;
    fprintf('%s: Combined prediction r=%.2f, R2=%.2f\n', trans, r_total, R2_total);

    % Plot
    timevec = (1:length(CBV_actual))/fs;
    f = figure('Name', trans, 'NumberTitle', 'off');
    plot(timevec, CBV_actual, 'r', 'LineWidth', 1.5); yyaxis right
    plot(timevec, CBV_pred, 'm', 'LineWidth', 1.5); hold on
    plot(timevec, (CBV_pred_NE), 'g-', 'LineWidth', 1.2);
    plot(timevec, (CBV_pred_ACh), 'b-', 'LineWidth', 1.2);
    plot(timevec, (CBV_pred_CaMK), 'k-', 'LineWidth', 1.2);

    xlabel('Time (s)'); ylabel('CBV');
    title(sprintf('%s: Combined prediction r=%.2f', trans, r_total));
    legend('Actual CBV', 'Predicted CBV', 'NE contribution', 'ACh contribution', 'CaMK contribution','Location','bestoutside');
    axis square; grid on
    
    savefig(f, [trans '_Prediction_NEAChCaMK.fig']);
    set(f, 'PaperPositionMode', 'auto');
    print(f, '-dpdf', '-fillpage', [trans '_Prediction_NEAChCaMK.pdf']);
    print(f, '-dpng', '-r300', [trans '_Prediction_NEAChCaMK.png']);
    close(f)
    %% Full model AIC
    n = length(CBV_pred);
    k_full = 12;  % 4 params per kernel x 3
    SSE_full = sum((CBV_actual - CBV_pred).^2);
    AIC_full = n * log(SSE_full / n) + 2 * k_full;
    fprintf('NE+ACh+CaMK model AIC: %.2f\n \n', AIC_full)
    %%
    % Variance decomposition
    var_total = var(CBV_actual); % Total variance of predicted CBV
    var_NE = var(CBV_pred_NE);
    var_ACh = var(CBV_pred_ACh);
    var_CaMK = var(CBV_pred_CaMK);
    cov_NE_ACh = cov(CBV_pred_NE, CBV_pred_ACh); cov_NE_ACh = cov_NE_ACh(1,2); % Extract off-diagonal
    cov_NE_CaMK = cov(CBV_pred_NE, CBV_pred_CaMK); cov_NE_CaMK = cov_NE_CaMK(1,2);
    cov_ACh_CaMK = cov(CBV_pred_ACh, CBV_pred_CaMK); cov_ACh_CaMK = cov_ACh_CaMK(1,2);
    
    % Proportion of variance explained
    prop_NE = (var_NE + cov_NE_ACh + cov_NE_CaMK) / var_total;
    prop_ACh = (var_ACh + cov_NE_ACh + cov_ACh_CaMK) / var_total;
    prop_CaMK = (var_CaMK + cov_NE_CaMK + cov_ACh_CaMK) / var_total;
    
    % Squared correlation method (for comparison)
    r2_NE = corr(CBV_pred_NE, CBV_actual)^2;
    r2_ACh = corr(CBV_pred_ACh, CBV_actual)^2;
    r2_CaMK = corr(CBV_pred_CaMK, CBV_actual)^2;
    % 
    % % Store results
    % results.(trans).prop_var_NE = prop_NE;
    % results.(trans).prop_var_ACh = prop_ACh;
    % results.(trans).prop_var_CaMK = prop_CaMK;
    % results.(trans).r2_NE = r2_NE;
    % results.(trans).r2_ACh = r2_ACh;
    % results.(trans).r2_CaMK = r2_CaMK;
    
    % Print results
    % fprintf('%s: Variance explained (decomposition) - NE: %.2f%%, ACh: %.2f%%, CaMK: %.2f%%\n', ...
    %         trans, prop_NE*100, prop_ACh*100, prop_CaMK*100);
    % fprintf('%s: Variance explained (r^2) - NE: %.2f%%, ACh: %.2f%%, CaMK: %.2f%%\n', ...
    %         trans, r2_NE*100, r2_ACh*100, r2_CaMK*100);
end