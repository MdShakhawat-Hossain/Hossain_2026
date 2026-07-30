clear; close all; clc;

%% ---------------- User options ----------------
fit_mode = 'combined';     % 'joint' or 'sequential' or 'combined'
kernel_length = 10;          % seconds
fs = 30;                     % Hz

%% ---------------- Load training data ----------------
if exist('modelData.mat','file') ~= 2
    error('modelData.mat not found. Please prepare training data first.');
end
load('modelData.mat','modelData');

time_segment = ((0*fs)+1):(13*fs);
train_NE   = modelData.train_NE(time_segment);
train_ACh  = modelData.train_ACh(time_segment);
train_CaMK = modelData.train_CaMk(time_segment);
train_CBV  = modelData.train_CBV(time_segment);
train_CBV_CI95  = modelData.train_CBV_CI95(time_segment);

% columnize
train_NE   = train_NE(:);
train_ACh  = train_ACh(:);
train_CaMK = train_CaMK(:);
train_CBV  = train_CBV(:);
train_CBV_CI95 = train_CBV_CI95(:);

%% ---------------- Colors ----------------
COL_ACh  = [0.000 0 1];    % blue
COL_NE   = [0 1 0];    % green
COL_CaMK = [0.600 0.200 0.800];    % bright purple
COL_CBV  = [1.000 0.000 0.000];    % red
COL_PRED = [0.000 0.000 0.000];    % black

%% ---------------- Kernels ----------------
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));
kernel_fun_NE   = @(p,t) -p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));  % negative
kernel_fun_ACh  = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));  % positive
kernel_fun_CaMK = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));  % positive

t_kernel = (0:1/fs:kernel_length)';

%% ---------------- Inits / bounds / solver ----------------
p0_NE   = [0.003, 3.46, 0.46, 0];
p0_ACh  = [0.0232, 5.06, 3.96, 1.34];
p0_CaMK = [0.0017, 1.85, 0.01, 0.80];

lb_NE   = [0.0001, 0, 0, 0];   ub_NE   = [5, 4, 5, 2];
lb_ACh  = [0.0001, 0, 0, 0];   ub_ACh  = [5, 5, 5, 2];
lb_CaMK = [0.0001, 0, 0, 0];   ub_CaMK = [5, 5, 5, 2];

% opts = optimoptions('fmincon', ...
%     'Display','iter', 'MaxFunctionEvaluations',50000, 'MaxIterations',50000);
opts = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...  % or 'sqp'
    'Display','iter-detailed', ...
    'MaxIterations',5000, ...
    'MaxFunctionEvaluations',1e5, ...
    'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

%% ---------------- Fit ----------------
switch lower(fit_mode)
    case 'joint'
        p0_joint = [p0_NE, p0_ACh, p0_CaMK];
        lb_joint = [lb_NE, lb_ACh, lb_CaMK];
        ub_joint = [ub_NE, ub_ACh, ub_CaMK];

        model_fun_joint = @(p) ...
            filter(kernel_fun_NE(p(1:4),   t_kernel),1,train_NE) + ...
            filter(kernel_fun_ACh(p(5:8),  t_kernel),1,train_ACh) + ...
            filter(kernel_fun_CaMK(p(9:12),t_kernel),1,train_CaMK);

        cost_fun_joint = @(p) norm(model_fun_joint(p) - train_CBV, 2);
        p_fit_joint = fmincon(cost_fun_joint, p0_joint, [], [], [], [], lb_joint, ub_joint, [], opts);

        p_fit_NE   = p_fit_joint(1:4);
        p_fit_ACh  = p_fit_joint(5:8);
        p_fit_CaMK = p_fit_joint(9:12);

    case 'sequential'
        % Step 1: CaMK
        cost_fun_CaMK = @(p) norm(filter(kernel_fun_CaMK(p,t_kernel),1,train_CaMK) - train_CBV);
        p_fit_CaMK = fmincon(cost_fun_CaMK, p0_CaMK, [], [], [], [], lb_CaMK, ub_CaMK, [], opts);
        pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK,t_kernel),1,train_CaMK);
        resid1 = train_CBV - pred_CaMK;

        % Step 2: NE
        cost_fun_NE = @(p) norm(filter(kernel_fun_NE(p,t_kernel),1,train_NE) - resid1);
        p_fit_NE = fmincon(cost_fun_NE, p0_NE, [], [], [], [], lb_NE, ub_NE, [], opts);
        pred_NE = filter(kernel_fun_NE(p_fit_NE,t_kernel),1,train_NE);
        resid2 = resid1 - pred_NE;

        % Step 3: ACh
        cost_fun_ACh = @(p) norm(filter(kernel_fun_ACh(p,t_kernel),1,train_ACh) - resid2);
        p_fit_ACh = fmincon(cost_fun_ACh, p0_ACh, [], [], [], [], lb_ACh, ub_ACh, [], opts);
        pred_ACh = filter(kernel_fun_ACh(p_fit_ACh,t_kernel),1,train_ACh);
        resid3 = resid2 - pred_ACh;
    case 'combined'
        %% ---------------- Fit NE+CaMK jointly, then ACh ----------------

        % ---------- Stage 1: NE + CaMK jointly ----------
        p0_joint = [p0_NE, p0_CaMK];
        lb_joint = [lb_NE, lb_CaMK];
        ub_joint = [ub_NE, ub_CaMK];
        
        predict_NE_CaMK = @(p) ...
            filter(kernel_fun_NE(  p(1:4), t_kernel), 1, train_NE) + ...
            filter(kernel_fun_CaMK(p(5:8), t_kernel), 1, train_CaMK);
        
        cost_fun_NE_CaMK = @(p) norm(predict_NE_CaMK(p) - train_CBV);
        
        p_fit_joint = fmincon(cost_fun_NE_CaMK, p0_joint, [], [], [], [], lb_joint, ub_joint, [], opts);
        p_fit_NE    = p_fit_joint(1:4);
        p_fit_CaMK  = p_fit_joint(5:8);
        
        pred_NE_CaMK = predict_NE_CaMK(p_fit_joint);
        resid1       = train_CBV - pred_NE_CaMK;

        % ---------- Stage 2: ACh on residual ----------
        predict_ACh = @(p) filter(kernel_fun_ACh(p, t_kernel), 1, train_ACh);
        
        cost_fun_ACh = @(p) norm(predict_ACh(p) - resid1);
        
        p_fit_ACh   = fmincon(cost_fun_ACh, p0_ACh, [], [], [], [], lb_ACh, ub_ACh, [], opts);
        pred_ACh    = predict_ACh(p_fit_ACh);
        
        % % ---------- Final prediction ----------
        % pred_total = pred_NE_CaMK + pred_ACh;
        % 
        % % ---------- Metrics ----------
        % RSS_joint = sum((pred_NE_CaMK - train_CBV).^2);
        % TSS_joint = sum((train_CBV - mean(train_CBV)).^2);
        % R2_joint  = 1 - RSS_joint / TSS_joint;
        % 
        % RSS_total = sum((pred_total - train_CBV).^2);
        % TSS_total = sum((train_CBV - mean(train_CBV)).^2);
        % R2_total  = 1 - RSS_total / TSS_total;
        % 
        % fprintf('[Stage1] NE+CaMK fit: R^2 = %.3f\n', R2_joint);
        % fprintf('[Final ] NE+CaMK then ACh: R^2 = %.3f\n', R2_total);
    otherwise
        error('fit_mode must be "joint" or "sequential"');
end
%% ---------------- Print learned parameters ----------------
fprintf('\n==== Fit Parameters ====\n');
fprintf('NE:   amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_NE);
fprintf('ACh:  amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_ACh);
fprintf('CaMK: amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_CaMK);
fprintf('\n')
%% ---------------- Training predictions & metrics ----------------
CBV_pred_NE   = filter(kernel_fun_NE(p_fit_NE, t_kernel),1,train_NE);
CBV_pred_ACh  = filter(kernel_fun_ACh(p_fit_ACh, t_kernel),1,train_ACh);
CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel),1,train_CaMK);
CBV_pred      = CBV_pred_NE + CBV_pred_ACh + CBV_pred_CaMK;

% Contribution windows
time_seg = ((2*fs)+1):(12*fs);
abs_area_NE   = trapz(time_seg, abs(CBV_pred_NE(time_seg)));
abs_area_CaMK = trapz(time_seg, abs(CBV_pred_CaMK(time_seg)));

NE_over_CaMK = abs_area_NE / max(eps,abs_area_CaMK);

% r-values
r_total = corr(CBV_pred, train_CBV);
r_NE    = corr(CBV_pred_NE,  train_CBV);
r_ACh   = corr(CBV_pred_ACh, train_CBV);
r_CaMK  = corr(CBV_pred_CaMK,train_CBV);

% AIC (12 params)
n = length(train_CBV);
k_full = 12;
SSE_full = sum((train_CBV - CBV_pred).^2);
AIC_full = n * log(SSE_full / n) + 2 * k_full;

% R^2 (coefficient of determination)
SS_res = SSE_full;
SS_tot = sum((train_CBV - mean(train_CBV)).^2);
R2_full = 1 - SS_res/SS_tot;

% fprintf('\n==== Training metrics ====\n');
% fprintf('r_total=%.3f | r_NE=%.3f | r_ACh=%.3f | r_CaMK=%.3f | AIC=%.2f\n', ...
%     r_total, r_NE, r_ACh, r_CaMK, AIC_full);
% fprintf('NE/CaMK ratio = %.3f (window 2–12 s)\n\n', NE_over_CaMK);
%% ---------------- Save structure ----------------
Model_NE_ACh_CaMK = struct();
Model_NE_ACh_CaMK.FitMode = fit_mode;
Model_NE_ACh_CaMK.Fit.p_fit_NE   = p_fit_NE;
Model_NE_ACh_CaMK.Fit.p_fit_ACh  = p_fit_ACh;
Model_NE_ACh_CaMK.Fit.p_fit_CaMK = p_fit_CaMK;
Model_NE_ACh_CaMK.Metrics.Training.r_total = r_total;
Model_NE_ACh_CaMK.Metrics.Training.r_NE    = r_NE;
Model_NE_ACh_CaMK.Metrics.Training.r_ACh   = r_ACh;
Model_NE_ACh_CaMK.Metrics.Training.r_CaMK  = r_CaMK;
Model_NE_ACh_CaMK.Metrics.Training.NE_over_CaMK = NE_over_CaMK;
Model_NE_ACh_CaMK.Metrics.Training.AIC     = AIC_full;
Model_NE_ACh_CaMK.Metrics.Training.R2 = R2_full;
%% ---------------- Plot: kernels & training fit ----------------
f_model = figure('Name','Model Fit','NumberTitle','off');

subplot(1,2,1);
plot(t_kernel, kernel_fun_NE(p_fit_NE,t_kernel),  '-', 'Color',COL_NE,   'LineWidth',2); hold on;
plot(t_kernel, kernel_fun_ACh(p_fit_ACh,t_kernel),'-', 'Color',COL_ACh,  'LineWidth',2);
plot(t_kernel, kernel_fun_CaMK(p_fit_CaMK,t_kernel),'-','Color',COL_CaMK,'LineWidth',2);
xlim([0 kernel_length]); axis square;
title('Fitted kernels');
legend('NE','ACh','CaMKIIa','Location','northeast'); legend('boxoff');

subplot(1,2,2);
timevec = ((1:length(train_CBV))/fs)-1;
pr = plot(timevec, train_CBV, '-', 'Color',COL_CBV, 'LineWidth',1.5); hold on
pp = plot(timevec, CBV_pred,  '-', 'Color',COL_PRED,'LineWidth',1.5);
pn = plot(timevec, CBV_pred_NE,  '-', 'Color',COL_NE,   'LineWidth',1.2);
pa = plot(timevec, CBV_pred_ACh, '-', 'Color',COL_ACh,  'LineWidth',1.2);
pc = plot(timevec, CBV_pred_CaMK,'-', 'Color',COL_CaMK,'LineWidth',1.2);
fill([timevec fliplr(timevec)], ...
     [train_CBV+train_CBV_CI95; flipud(train_CBV-train_CBV_CI95)]', ...
     COL_CBV, 'EdgeColor','none','FaceAlpha',0.3,'HandleVisibility','off');
xlabel('Time (s)'); ylabel('CBV (%)'); axis square;
% title(sprintf('Training fit (r = %.2f)', r_total));
legend([pr,pp,pn,pa,pc], 'CBV','CBV pred','NE cont','ACh cont','CaMKIIa cont', ...
       'Location','northeast'); legend('boxoff');
xlim([timevec(1) timevec(end)])
savefig(f_model,'Model_Fit_NE_ACh_CaMK.fig');
print(f_model,'-dpdf','-fillpage','Model_Fit_NE_ACh_CaMK.pdf');
print(f_model,'-dpng','-r300','Model_Fit_NE_ACh_CaMK.png');
close(f_model);
%% ---------------- Sleep transition predictions ----------------
if exist('testData.mat','file') == 2
    load('testData.mat'); 
    trans_types = fieldnames(testData);

    % Manual y-lims per transition
    ylims.AWAKEtoNREM = [-0.2 0.2];
    ylims.NREMtoAWAKE = [-0.25 0.25];
    ylims.NREMtoREM   = [-0.35 0.35];
    ylims.REMtoAWAKE  = [-0.5 0.5];

    timevec = (1:(60*fs))/fs - 30;  
    summaryFigure = figure('Name','Sleep Transitions','NumberTitle','off');
    % sgtitle(sprintf('Predictions (%s fit)',fit_mode));

    for tt = 1:length(trans_types)
        trans = trans_types{tt};

        NE_sig    = testData.(trans).NE(:);
        ACh_sig   = testData.(trans).ACh(:);
        CaMK_sig  = testData.(trans).CaMK(:);
        CBV_true  = testData.(trans).CBV(:);
        CBV_CI95t = testData.(trans).CBV_CI95(:);

        % Pad to reduce edge artifacts
        pad_len = length(t_kernel);
        pad = @(x) [flipud(x(1:pad_len)); x; flipud(x(end-pad_len+1:end))];

        pred_NE   = filter(kernel_fun_NE(p_fit_NE,   t_kernel),1,pad(NE_sig));
        pred_ACh  = filter(kernel_fun_ACh(p_fit_ACh, t_kernel),1,pad(ACh_sig));
        pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK,t_kernel),1,pad(CaMK_sig));

        % Trim padding
        pred_NE   = pred_NE(pad_len+1:pad_len+length(NE_sig));
        pred_ACh  = pred_ACh(pad_len+1:pad_len+length(ACh_sig));
        pred_CaMK = pred_CaMK(pad_len+1:pad_len+length(CaMK_sig));
        pred_total = pred_NE + pred_ACh + pred_CaMK;

        % Metrics
        r_test = corr(pred_total, CBV_true);
        Model_NE_ACh_CaMK.Metrics.Transitions.(trans).r_total = r_test;
        Model_NE_ACh_CaMK.Metrics.Transitions.(trans).NE_over_CaMK = ...
            trapz(timevec, abs(pred_NE)) / max(eps,trapz(timevec, abs(pred_CaMK)));

        % ----- Compute and save AIC for this transition -----
        n_trans = length(CBV_true);
        k_full  = 12;   % number of params (NE + ACh + CaMK, 4 each)
        SSE_trans = sum((CBV_true - pred_total).^2);
        AIC_trans = n_trans * log(SSE_trans / n_trans) + 2 * k_full;
        
        Model_NE_ACh_CaMK.Metrics.Transitions.(trans).AIC = AIC_trans;

        % R^2 for this transition
        SS_res_t = SSE_trans;
        SS_tot_t = sum((CBV_true - mean(CBV_true)).^2);
        R2_trans = 1 - SS_res_t/SS_tot_t;       
        Model_NE_ACh_CaMK.Metrics.Transitions.(trans).R2 = R2_trans;

        % Subplot map
        switch trans
            case 'AWAKEtoNREM', ax = subplot(2,2,1);
            case 'NREMtoAWAKE', ax = subplot(2,2,2);
            case 'NREMtoREM',   ax = subplot(2,2,3);
            case 'REMtoAWAKE',  ax = subplot(2,2,4);
        end

        axes(ax); hold on
        pr = plot(timevec, CBV_true,'-','Color',COL_CBV, 'LineWidth',1.5);
        fill([timevec fliplr(timevec)], ...
             [CBV_true+CBV_CI95t; flipud(CBV_true-CBV_CI95t)]', ...
             COL_CBV,'EdgeColor','none','FaceAlpha',0.3,'HandleVisibility','off');
        pp = plot(timevec, pred_total,'-','Color',COL_PRED,'LineWidth',1.5);
        pn = plot(timevec, pred_NE,  '-','Color',COL_NE,   'LineWidth',1.2);
        pa = plot(timevec, pred_ACh, '-','Color',COL_ACh,  'LineWidth',1.2);
        pc = plot(timevec, pred_CaMK,'-','Color',COL_CaMK,'LineWidth',1.2);

        xlabel('Time (s)'); ylabel('\DeltaF/F CBV (%)'); axis square;
        xlim([-30 30]); 
        % ylim(ylims.(trans));
        % title(sprintf('%s, r=%.2f', trans, r_test));

        % ---- Transition color bar ----
        yl = ylim; y_max = yl(2);
        bar_height = 0.05*(yl(2)-yl(1));
        yb = y_max + bar_height; yt = y_max + 2*bar_height;
        x1 = [-30,0,0,-30]; y1 = [yb yb yt yt];
        x2 = [0,30,30,0];   y2 = [yb yb yt yt];
        switch trans
            case 'AWAKEtoNREM'
                patch(x1,y1,[0 0 0],'EdgeColor','none'); 
                patch(x2,y2,[0.3216 0.7373 0.9216],'EdgeColor','none');
            case 'NREMtoAWAKE'
                patch(x1,y1,[0.3216 0.7373 0.9216],'EdgeColor','none'); 
                patch(x2,y2,[0 0 0],'EdgeColor','none');
            case 'NREMtoREM'
                patch(x1,y1,[0.3216 0.7373 0.9216],'EdgeColor','none'); 
                patch(x2,y2,[0.9176 0.1412 0.1529],'EdgeColor','none');
            case 'REMtoAWAKE'
                patch(x1,y1,[0.9176 0.1412 0.1529],'EdgeColor','none'); 
                patch(x2,y2,[0 0 0],'EdgeColor','none');
        end
        ylim([yl(1) yt]);  % extend ylim for bar

        % Legend
        if mod(tt,2)==0
            L = legend([pr,pp,pn,pa,pc], 'CBV','CBV pred','NE cont','ACh cont','CaMKIIa cont', ...
                'Location','southwest');
        else
            L = legend([pr,pp,pn,pa,pc], 'CBV','CBV pred','NE cont','ACh cont','CaMKIIa cont', ...
                'Location','southeast');
        end
        legend('boxoff'); set(L,'AutoUpdate','off');
    end

    savefig(summaryFigure,'Transitions_NE_ACh_CaMK.fig');
    print(summaryFigure,'-dpdf','-fillpage','Transitions_NE_ACh_CaMK.pdf');
    print(summaryFigure,'-dpng','-r300','Transitions_NE_ACh_CaMK.png');
    close(summaryFigure);
end
%% ---------------- WhiskData predictions (NE + ACh + CaMK) ----------------
if exist('WhiskData.mat','file') == 2
    load('WhiskData.mat');

    whisk_NE   = WhiskData.Whisk_NE(:);
    whisk_ACh  = WhiskData.Whisk_ACh(:);
    whisk_CaMK = WhiskData.Whisk_CaMk(:);
    whisk_CBV  = WhiskData.Whisk_CBV(:);
    whisk_CI95 = WhiskData.Whisk_CBV_CI95(:);

    % Pad
    pad_len = 5*fs;
    pad = @(x) [flipud(x(1:pad_len)); x; flipud(x(end-pad_len+1:end))];
    whisk_pred_NE   = filter(kernel_fun_NE(p_fit_NE, t_kernel),1,pad(whisk_NE));
    whisk_pred_ACh  = filter(kernel_fun_ACh(p_fit_ACh,t_kernel),1,pad(whisk_ACh));
    whisk_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK,t_kernel),1,pad(whisk_CaMK));

    % Trim
    whisk_pred_NE   = whisk_pred_NE(pad_len+1:pad_len+length(whisk_NE));
    whisk_pred_ACh  = whisk_pred_ACh(pad_len+1:pad_len+length(whisk_ACh));
    whisk_pred_CaMK = whisk_pred_CaMK(pad_len+1:pad_len+length(whisk_CaMK));
    whisk_pred_total = whisk_pred_NE + whisk_pred_ACh + whisk_pred_CaMK;

    % Metrics
    r_whisk = corr(whisk_pred_total, whisk_CBV);

    SS_res_w = sum((whisk_CBV - whisk_pred_total).^2);
    SS_tot_w = sum((whisk_CBV - mean(whisk_CBV)).^2);
    R2_whisk = 1 - SS_res_w/SS_tot_w;

    n_whisk = length(whisk_CBV);
    k_full = 12;   % number of params (NE + ACh + CaMK, 4 each)
    SSE_whisk = sum((whisk_CBV - whisk_pred_total).^2);
    AIC_whisk = n_whisk * log(SSE_whisk / n_whisk) + 2 * k_full;

    NE_over_CaMK_whisk = trapz(abs(whisk_pred_NE)) / max(eps,trapz(abs(whisk_pred_CaMK)));

    % Save metrics
    Model_NE_ACh_CaMK.Metrics.Whisk.r_total = r_whisk;
    Model_NE_ACh_CaMK.Metrics.Whisk.R2 = R2_whisk;
    Model_NE_ACh_CaMK.Metrics.Whisk.AIC = AIC_whisk;
    Model_NE_ACh_CaMK.Metrics.Whisk.NE_over_CaMK = NE_over_CaMK_whisk;

    % Plot
    tvec = (1:length(whisk_CBV))/fs;
    f = figure('Name','WhiskData','NumberTitle','off');
    subplot(121)
    pr = plot(tvec, whisk_CBV,'r-','LineWidth',1.5); hold on
    fill([tvec fliplr(tvec)], ...
         [whisk_CBV+whisk_CI95; flipud(whisk_CBV-whisk_CI95)]', ...
         COL_CBV,'EdgeColor','none','FaceAlpha',0.3,'HandleVisibility','off');

    pp = plot(tvec, whisk_pred_total,'k-','LineWidth',1.5);
    pn = plot(tvec, whisk_pred_NE,'g-','LineWidth',1.2);
    pa = plot(tvec, whisk_pred_ACh,'b-','LineWidth',1.2);
    pc = plot(tvec, whisk_pred_CaMK,'-','Color',COL_CaMK,'LineWidth',1.2);
    xlabel('Time (s)'); ylabel('CBV (%)'); axis square;
    legend([pr,pp,pn,pa,pc],'CBV','CBV pred','NE cont','ACh cont','CaMKIIa cont','Location','southwest'); legend('boxoff');

    savefig(f,'WhiskData_NE_ACh_CaMK.fig');
    print(f,'-dpdf','-fillpage','WhiskData_NE_ACh_CaMK.pdf');
    print(f,'-dpng','-r300','WhiskData_NE_ACh_CaMK.png');
    close(f);
end
%% ---------------- MovementData predictions (NE + ACh + CaMK) ----------------
if exist('MovementData.mat','file') == 2
    load('MovementData.mat');

    move_NE   = MovementData.Movement_NE(:);
    move_ACh  = MovementData.Movement_ACh(:);
    move_CaMK = MovementData.Movement_CaMk(:);
    move_CBV  = MovementData.Movement_CBV(:);
    move_CI95 = MovementData.Movement_CBV_CI95(:);

    % Pad
    pad_len = 5*fs;
    pad = @(x) [flipud(x(1:pad_len)); x; flipud(x(end-pad_len+1:end))];
    move_pred_NE   = filter(kernel_fun_NE(p_fit_NE, t_kernel),1,pad(move_NE));
    move_pred_ACh  = filter(kernel_fun_ACh(p_fit_ACh,t_kernel),1,pad(move_ACh));
    move_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK,t_kernel),1,pad(move_CaMK));

    % Trim
    move_pred_NE   = move_pred_NE(pad_len+1:pad_len+length(move_NE));
    move_pred_ACh  = move_pred_ACh(pad_len+1:pad_len+length(move_ACh));
    move_pred_CaMK = move_pred_CaMK(pad_len+1:pad_len+length(move_CaMK));
    move_pred_total = move_pred_NE + move_pred_ACh + move_pred_CaMK;

    % Metrics
    r_move = corr(move_pred_total, move_CBV);

    SS_res_m = sum((move_CBV - move_pred_total).^2);
    SS_tot_m = sum((move_CBV - mean(move_CBV)).^2);
    R2_move = 1 - SS_res_m/SS_tot_m;

    n_move = length(move_CBV);
    k_full = 12;   % NE + ACh + CaMK (4 params each)
    SSE_move = sum((move_CBV - move_pred_total).^2);
    AIC_move = n_move * log(SSE_move / n_move) + 2 * k_full;

    NE_over_CaMK_move = trapz(abs(move_pred_NE)) / max(eps,trapz(abs(move_pred_CaMK)));

    % Save metrics
    Model_NE_ACh_CaMK.Metrics.Movement.r_total = r_move;
    Model_NE_ACh_CaMK.Metrics.Movement.R2 = R2_move;
    Model_NE_ACh_CaMK.Metrics.Movement.AIC = AIC_move;
    Model_NE_ACh_CaMK.Metrics.Movement.NE_over_CaMK = NE_over_CaMK_move;

    % Plot
    tvec = (1:length(move_CBV))/fs;
    f = figure('Name','MovementData','NumberTitle','off');
    subplot(121)
    pr = plot(tvec, move_CBV,'r-','LineWidth',1.5); hold on
    fill([tvec fliplr(tvec)], ...
         [move_CBV+move_CI95; flipud(move_CBV-move_CI95)]', ...
         COL_CBV,'EdgeColor','none','FaceAlpha',0.3,'HandleVisibility','off');
    pp = plot(tvec, move_pred_total,'k-','LineWidth',1.5);
    pn = plot(tvec, move_pred_NE,'g-','LineWidth',1.2);
    pa = plot(tvec, move_pred_ACh,'b-','LineWidth',1.2);
    pc = plot(tvec, move_pred_CaMK,'-','Color',COL_CaMK,'LineWidth',1.2);
    xlabel('Time (s)'); ylabel('CBV (%)'); axis square;
    legend([pr,pp,pn,pa,pc],'CBV','CBV pred','NE cont','ACh cont','CaMKIIa cont','Location','southwest'); legend('boxoff');

    savefig(f,'MovementData_NE_ACh_CaMK.fig');
    print(f,'-dpdf','-fillpage','MovementData_NE_ACh_CaMK.pdf');
    print(f,'-dpng','-r300','MovementData_NE_ACh_CaMK.png');
    close(f);
end
%% ---------------- Save model struct ----------------
save('Model_NE_ACh_CaMK.mat','Model_NE_ACh_CaMK');
