clear; close all; clc;

fs = 30;                  % Sampling rate [Hz]
time_segment = ((12*fs)+1):(27*fs);

% Check if modelData.mat exists
if exist('modelData.mat','file')
    % If file exists, load it
    load('modelData.mat','modelData');
    train_NE  = modelData.train_NE;
    train_ACh = modelData.train_ACh;
    train_CaMK = modelData.train_CaMk;
    train_CBV = modelData.train_CBV;
    fprintf('Loaded train data from modelData.mat\n');
else
    % If file does not exist, calculate from raw data
    fprintf('modelData.mat not found. Calculating training data...\n');
    
    %% ---------------- Collect data from multiple mice ----------------
    NE_mice = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};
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
        CaMK_all(:,i) = AnalysisResults.(mouse_name).Stim.P_NE.RPadSol.GFP.GFP(time_segment);
        CBV_CaMK_all(:,i) = AnalysisResults.(mouse_name).Stim.P_NE.RPadSol.CBV.CBV(time_segment);
    end
    train_CaMK = mean(CaMK_all,2);
    CBV_CaMk = mean(CBV_CaMK_all,2); 

    train_CBV = (CBV_NE + CBV_ACh + CBV_CaMk)/3;

    % Save the training data
    modelData.train_NE = train_NE;
    modelData.train_ACh = train_ACh;
    modelData.train_CaMk = train_CaMK;
    modelData.train_CBV = train_CBV;
    save('modelData.mat','modelData');
    fprintf('Training data calculated and saved to modelData.mat\n');
end
%% ---------------- reshape for safety ----------------
train_NE   = train_NE(:);
train_ACh  = train_ACh(:);
train_CaMK = train_CaMK(:);
train_CBV  = train_CBV(:);
time       = (1:length(train_NE))/fs;

%% ---------------- Kernel setup ----------------
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));
kernel_fun_double = @(p,t) p(1)*gamma_fun(t,p(2),p(3)) - p(4)*gamma_fun(max(t-p(7),0),p(5),p(6));
t_kernel = (0:1/fs:10)';

%% ---------------- Initial guesses ----------------
p0_NE   = [0.8,5,1,0.5,10,1,1];
p0_ACh  = [0.8,5,1,0.5,10,1,1];
p0_CaMK = [0.8,5,1,0.5,10,1,1];

%% ---------------- Bounds (for fmincon) ----------------
lb_NE   = [0,0.1,0,0,0.1,0,0]; ub_NE   = [5,5,5,2,5,5,2];
lb_ACh  = lb_NE;                   ub_ACh  = [5,5,5,2,5,5,2];
lb_CaMK = lb_NE;                   ub_CaMK = [5,5,5,2,5,5,2];

%% ---------------- Conditional optimization flag ----------------
use_bounds = true;  % true=fmincon with bounds, false=fminsearch


%% ---------------- Fit mode ----------------
fit_mode = 'joint'; % 'sequential' or 'joint'

switch fit_mode
    case 'sequential'
        % NE
        model_fun_NE  = @(p) conv(train_NE, kernel_fun_double(p,t_kernel), 'same');
        cost_fun_NE   = @(p) norm(model_fun_NE(p)-train_CBV);
        p_fit_NE      = conditional_opt(cost_fun_NE,p0_NE,lb_NE,ub_NE,use_bounds);
        h_NE_fit      = kernel_fun_double(p_fit_NE,t_kernel);
        CBV_NE        = model_fun_NE(p_fit_NE);

        % ACh
        residual1 = train_CBV - CBV_NE;
        model_fun_ACh = @(p) conv(train_ACh, kernel_fun_double(p,t_kernel), 'same');
        cost_fun_ACh  = @(p) norm(model_fun_ACh(p)-residual1);
        p_fit_ACh     = conditional_opt(cost_fun_ACh,p0_ACh,lb_ACh,ub_ACh,use_bounds);
        h_ACh_fit     = kernel_fun_double(p_fit_ACh,t_kernel);
        CBV_ACh       = model_fun_ACh(p_fit_ACh);

        % CaMKIIa
        residual2 = residual1 - CBV_ACh;
        model_fun_CaMK = @(p) conv(train_CaMK, kernel_fun_double(p,t_kernel), 'same');
        cost_fun_CaMK  = @(p) norm(model_fun_CaMK(p)-residual2);
        p_fit_CaMK     = conditional_opt(cost_fun_CaMK,p0_CaMK,lb_CaMK,ub_CaMK,use_bounds);
        h_CaMK_fit     = kernel_fun_double(p_fit_CaMK,t_kernel);
        CBV_CaMK       = model_fun_CaMK(p_fit_CaMK);

        CBV_pred = CBV_NE + CBV_ACh + CBV_CaMK;

    case 'joint'
        model_fun_joint = @(p) conv(train_NE,kernel_fun_double(p(1:7),t_kernel),'same') + ...
                               conv(train_ACh,kernel_fun_double(p(8:14),t_kernel),'same') + ...
                               conv(train_CaMK,kernel_fun_double(p(15:21),t_kernel),'same');
        cost_fun_joint = @(p) norm(model_fun_joint(p)-train_CBV);
        p0_joint       = [p0_NE,p0_ACh,p0_CaMK];
        lb_joint       = [lb_NE,lb_ACh,lb_CaMK];
        ub_joint       = [ub_NE,ub_ACh,ub_CaMK];
        p_fit_joint    = conditional_opt(cost_fun_joint,p0_joint,lb_joint,ub_joint,use_bounds);

        h_NE_fit   = kernel_fun_double(p_fit_joint(1:7),t_kernel);
        h_ACh_fit  = kernel_fun_double(p_fit_joint(8:14),t_kernel);
        h_CaMK_fit = kernel_fun_double(p_fit_joint(15:21),t_kernel);
        CBV_pred   = model_fun_joint(p_fit_joint);

    otherwise
        error('Unknown fit_mode. Choose sequential or joint.')
end

%% ---------------- Metrics ----------------
rval = corr(CBV_pred, train_CBV);
R2   = 1 - sum((CBV_pred-train_CBV).^2)/sum((train_CBV-mean(train_CBV)).^2);
fprintf('%s fit: r=%.3f, R2=%.3f\n', fit_mode, rval, R2);

%% ---------------- Plot kernels ----------------
model_CBV = figure;
subplot(1,2,1);
plot(t_kernel,h_NE_fit,'g','LineWidth',2); hold on
plot(t_kernel,h_ACh_fit,'b','LineWidth',2); yyaxis right
plot(t_kernel,h_CaMK_fit,'k-','LineWidth',2);
title('Fitted Kernels'); legend('NE','ACh','CaMKIIa'); axis square;

%% ---------------- Plot predictions ----------------
subplot(1,2,2);
timevec = (1:length(train_CBV))/fs;
plot(timevec, train_CBV,'m','LineWidth',1.5); hold on;
plot(timevec, CBV_pred,'r','LineWidth',1.5);
yyaxis right
% plot(timevec, train_NE,'g','LineWidth',1.2);
% plot(timevec, train_ACh,'b','LineWidth',1.2);
% plot(timevec, train_CaMK,'k','LineWidth',1.2);
xlabel('Time (s)'); ylabel('CBV');
legend('Actual CBV','Predicted CBV','NE','ACh','CaMKIIa');
title(sprintf('%s prediction: r=%.2f, R2=%.2f',fit_mode,rval,R2));
axis square;
savefig(model_CBV, 'Model_Fit_double.fig');
set(model_CBV,'PaperPositionMode','auto');
print(model_CBV,'-painters','-dpdf','-fillpage','Model_Fit.pdf');
%% ---------------- Load kernels and testData ----------------
load('testData.mat');  % transition data

fs = 30;               % sampling rate
t_kernel = (0:1/fs:10)'; 

% Kernel functions
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));
kernel_fun_NE   = @(p,t) -p(1)*gamma_fun(max(t-p(4),0), p(2), p(3));
kernel_fun_ACh  = @(p,t)  p(1)*gamma_fun(max(t-p(4),0), p(2), p(3));
kernel_fun_CaMK = @(p,t)  p(1)*gamma_fun(max(t-p(4),0), p(2), p(3));

% List of transition types
trans_types = fieldnames(testData);

% Initialize results structure
results = struct();

for tt = 1:length(trans_types)
    trans = trans_types{tt};
    
    % Grab averaged signals
    NE_sig   = testData.(trans).NE;
    ACh_sig  = testData.(trans).ACh;
    CaMK_sig = testData.(trans).CaMK;
    CBV_actual = testData.(trans).CBV_total;
    
    % ---------------- Combined Prediction ----------------
    % ---- Prediction on transition ----
    CBV_pred_total = conv(NE_sig,  h_NE_fit,   'same') + ...
           conv(ACh_sig, h_ACh_fit,  'same') + ...
           conv(CaMK_sig,h_CaMK_fit, 'same');
    
    % ---------------- Rescale both signals ----------------
    CBV_pred_total_z = zscore(CBV_pred_total);
    CBV_actual_z     = zscore(CBV_actual);
    
    % ---------------- Metrics ----------------
    r_total  = corr(CBV_pred_total_z, CBV_actual_z);
    R2_total = 1 - sum((CBV_pred_total_z - CBV_actual_z).^2) / ...
                   sum((CBV_actual_z - mean(CBV_actual_z)).^2);
    
    % Store results
    results.(trans).CBV_pred_total = CBV_pred_total;
    results.(trans).CBV_actual     = CBV_actual;
    results.(trans).CBV_pred_z     = CBV_pred_total_z;
    results.(trans).CBV_actual_z   = CBV_actual_z;
    results.(trans).metrics.r      = r_total;
    results.(trans).metrics.R2     = R2_total;
    
    %% ---------------- Plot and save ----------------
    timevec = (1:length(CBV_actual))/fs;
    f = figure('Name',trans,'NumberTitle','off');
    plot(timevec, CBV_actual_z,'k','LineWidth',1.5); hold on
    plot(timevec, CBV_pred_total_z,'m','LineWidth',1.5);
    xlabel('Time (s)'); ylabel('CBV (z-score)');
    title(sprintf('%s: Combined prediction r=%.2f, R2=%.2f',trans,r_total,R2_total));
    legend('Actual CBV','Predicted CBV');
    axis square
    
    % Save each transition figure
    savefig(f,[trans '_Prediction.fig']);
    set(f,'PaperPositionMode','auto');
    print(f,'-painters','-dpdf','-fillpage',[trans '_Prediction_double.pdf']);
end



%% ---------------- Optimization function ----------------
function p_fit = conditional_opt(cost_fun, p0, lb, ub, use_bounds)
    if use_bounds
        opts = optimoptions('fmincon','Display','iter','MaxFunctionEvaluations',5000,'MaxIterations',5000);
        p_fit = fmincon(cost_fun,p0,[],[],[],[],lb,ub,[],opts);
    else
        opts = optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000);
        p_fit = fminsearch(cost_fun,p0,opts);
    end
end

