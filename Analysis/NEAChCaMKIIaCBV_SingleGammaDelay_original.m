clear; close all; clc;

fs = 30; % Sampling rate [Hz]
time_segment = ((13*fs)+1):(26*fs);

% Check if modelData.mat exists
if exist('modelData.mat','file')
    load('modelData.mat','modelData');
    fs = 30;
    time_segment = ((0*fs)+1):(13*fs);
    train_NE   = modelData.train_NE(time_segment);
    train_ACh  = modelData.train_ACh(time_segment);
    train_CaMK = modelData.train_CaMk(time_segment);
    train_CBV  = modelData.train_CBV(time_segment);
    train_CBV_CI95  = modelData.train_CBV_CI95(time_segment);
    fprintf('Loaded train data from modelData.mat\n');
else
    % If file does not exist, calculate from raw data
    fprintf('modelData.mat not found. Calculating training data...\n');
    %{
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
        NE_all(:,i)  = AnalysisResults.(mouse_name).Stim.P_NE.LPadSol.GFP.GFP(time_segment);
        ACh_all(:,i) = AnalysisResults.(mouse_name).Stim.P_ACh.RPadSol.GFP.GFP(time_segment);
        CBV_NE_all(:,i) = AnalysisResults.(mouse_name).Stim.P_NE.LPadSol.CBV.CBV(time_segment);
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
        CaMK_all(:,i)     = AnalysisResults.(mouse_name).Stim.P_NE.LPadSol.GFP.GFP(time_segment);
        CBV_CaMK_all(:,i) = AnalysisResults.(mouse_name).Stim.P_NE.LPadSol.CBV.CBV(time_segment);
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

    %}
end

%% ---------------- Reshape ----------------
train_NE   = (train_NE(:));
train_ACh  = (train_ACh(:));
train_CaMK = (train_CaMK(:));
train_CBV  = (train_CBV(:));
train_CBV_CI95 = train_CBV_CI95(:);
time       = (1:length(train_NE))/fs;
%% ---------------- Kernel Functions ----------------
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));

% NE: negative gamma with delay
kernel_fun_NE   = @(p,t) -p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));
% ACh: positive gamma with delay
kernel_fun_ACh  = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));
% CaMKIIa: positive gamma with delay
kernel_fun_CaMK = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));

% Parameterize kernel length
kernel_length = 10; % seconds
t_kernel = (0:1/fs:kernel_length)';
%% ---------------- Initial guesses ----------------
p0_NE   = [0, 2.2, 0.7, 0.4]; % Strong negative amp, peak ~1.5 s, early delay
p0_ACh  = [0, 1.8, 0.6, 0.3];  % Medium amp, peak ~1.1 s, early delay
p0_CaMK = [0, 1.2, 0.4, 0.1];  % High amp, peak ~0.5 s, lowest delay
%% ---------------- Parameter bounds ----------------
lb_ACh   = [0.0001, 1, 0, 0];     ub_ACh   = [5, 5, 3, .5]; % 
lb_NE   = [0.0001, 1, 0, 0];      ub_NE   = [5, 5, 2, .5]; % Negative, slow, delay ≥ CaMK
lb_CaMK = [0.0001, 1, 0, 0];      ub_CaMK = [5, 2, 1, 1]; % High amp, fast, lowest delay

%% ---------------- Fit Mode ----------------
opts = optimoptions('fmincon','Display','iter','MaxFunctionEvaluations',5000,'MaxIterations',10000);

fit_mode = 'sequential';

switch fit_mode
    case 'joint'
        p0_joint = [p0_NE, p0_ACh, p0_CaMK];
        lb_joint = [lb_NE, lb_ACh, lb_CaMK];
        ub_joint = [ub_NE, ub_ACh, ub_CaMK];

        % Joint model function with causal filter
        model_fun_joint = @(p) filter(kernel_fun_NE(p(1:4), t_kernel), 1, train_NE) + ...
                               filter(kernel_fun_ACh(p(5:8), t_kernel), 1, train_ACh) + ...
                               filter(kernel_fun_CaMK(p(9:12), t_kernel), 1, train_CaMK);

        % Cost function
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
        fprintf('Training r=%.3f, R2=%.3f\n', r_train, R2_train);

    case 'sequential'
        % Step 2: Fit ACh
        cost_fun_ACh = @(p) norm(filter(kernel_fun_ACh(p, t_kernel), 1, train_ACh) - train_CBV);
        p_fit_ACh = fmincon(cost_fun_ACh, p0_ACh, [], [], [], [], lb_ACh, ub_ACh, [], opts);
        CBV_pred_ACh = filter(kernel_fun_ACh(p_fit_ACh, t_kernel), 1, train_ACh);
        resid1 = train_CBV - CBV_pred_ACh;

        % Step 3: Fit CaMK
        cost_fun_CaMK = @(p) norm(filter(kernel_fun_CaMK(p, t_kernel), 1, train_CaMK) - resid1);
        p_fit_CaMK = fmincon(cost_fun_CaMK, p0_CaMK, [], [], [], [], lb_CaMK, ub_CaMK, [], opts);
        CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, train_CaMK);

        resid2 = resid1 - CBV_pred_CaMK;

        % Step 1: Fit NE
        cost_fun_NE = @(p) norm(filter(kernel_fun_NE(p, t_kernel), 1, train_NE) - resid2);
        p_fit_NE = fmincon(cost_fun_NE, p0_NE, [], [], [], [], lb_NE, ub_NE, [], opts);
        CBV_pred_NE = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE); 
        % CBV_pred = CBV_pred_NE + CBV_pred_ACh + CBV_pred_CaMK;
end
%% ---------------- Print learned parameters ----------------
fprintf('\n==== Fit Parameters ====\n');
fprintf('NE:   amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_NE);
fprintf('ACh:  amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_ACh);
fprintf('CaMK: amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_CaMK);
fprintf('\n')
%% ---------------- Metrics ----------------
CBV_pred_NE = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
CBV_pred_ACh = filter(kernel_fun_ACh(p_fit_ACh, t_kernel), 1, train_ACh);
CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, train_CaMK);

CBV_pred = CBV_pred_NE + CBV_pred_CaMK + CBV_pred_ACh;

% NE contribution relative to CaMK
time_segment = ((2*fs)+1):(12*fs);
abs_area_NE_pred =  trapz(time_segment, abs(CBV_pred_NE(time_segment)));
abs_area_CaMK_pred =  trapz(time_segment, abs(CBV_pred_CaMK(time_segment)));
abs_area_CBV_pred =  trapz(time_segment, abs(CBV_pred(time_segment)));

Contribution_NE =  abs_area_NE_pred/abs_area_CaMK_pred;
fprintf('Stimulus: NE relative contribution compared to CaMKIIa is = %.2f \n \n', Contribution_NE);

rval = corr(CBV_pred, train_CBV);
fprintf('Stimulus: r=%.3f\n', rval);

% Variance explained by each predictor (training)
R2_NE_marginal_train = corr(CBV_pred_NE, train_CBV);
R2_ACh_marginal_train = corr(CBV_pred_ACh, train_CBV);
R2_CaMK_marginal_train = corr(CBV_pred_CaMK, train_CBV);

fprintf('Stimulus: Contribution: r - NE: %.3f, ACh: %.3f, CaMK: %.3f\n', ...
        R2_NE_marginal_train, R2_ACh_marginal_train, R2_CaMK_marginal_train);
%% ---------------- Plot Kernels ----------------
model_CBV = figure('Name', 'Model Fit', 'NumberTitle', 'off');
set(model_CBV, 'WindowState', 'minimized');

subplot(1,2,1);
plot_kernel = (0:1/fs:kernel_length)';
plot(plot_kernel, kernel_fun_NE(p_fit_NE,plot_kernel),'g-','LineWidth',2); hold on
plot(plot_kernel, kernel_fun_CaMK(p_fit_CaMK,plot_kernel),'-','Color',[0.6, 0.2, 0.8],'LineWidth',2); 
plot(plot_kernel, kernel_fun_ACh(p_fit_ACh,plot_kernel),'b-','LineWidth',2);

xlim([plot_kernel(1) plot_kernel(end)])

title('Fitted Kernels', ...
      'FontSize',11, ...
      'FontName', 'Arial', ...
      'FontWeight', 'normal');
legend('NE','CaMKIIa','ACh','Location','northeast');     legend('boxoff'); % Turn off the legend box

axis square;
%% ---------------- Plot Predictions ----------------
subplot(1,2,2);
timevec = ((1:length(train_CBV))/fs)-2;

plot(timevec, CBV_pred_NE,'-','Color',[0 1 0],'LineWidth',1.2); hold on
plot(timevec, CBV_pred_ACh,'-','Color',[0 0 1],'LineWidth',1.2);
plot(timevec, CBV_pred_CaMK,'-','Color',[0.6, 0.2, 0.8],'LineWidth',1.2);
plot(timevec, CBV_pred,'-', 'Color',[0 0 0.0],'LineWidth',1.5);

ylabel('CBV Contributions (%)');
current_ylim = ylim;
    max_abs_val = max(abs(current_ylim));
    ylim([-max_abs_val, max_abs_val]);

plot(timevec, train_CBV,'r-','LineWidth',1.5); hold on
% Shaded confidence interval
fill([timevec fliplr(timevec)], ...
     [train_CBV+train_CBV_CI95; flipud(train_CBV-train_CBV_CI95)]', ...
     [1 0 0], ...
     'EdgeColor','none','FaceAlpha',0.3);

ylim([-0.7 0.7])

ylabel('CBV (%)');

xlabel('Time (s)');
title(sprintf('Prediction: r=%.2f',rval), ...
      'FontSize',11, ...
      'FontName', 'Arial', ...
      'FontWeight', 'normal');
xline(0);
axis square;
xlim([timevec(1) timevec(end)]);

legend('NE cont','ACh cont','CaMKIIa cont', ...
       'CBV pred','CBV','Location','southeast');
legend('boxoff'); % Turn off the legend box

% Save figure
savefig(model_CBV, 'Model_Fit_AChCaMKNE.fig');
set(model_CBV, 'PaperUnits', 'inches', 'PaperSize', [11, 8.5]);
set(model_CBV, 'PaperPositionMode', 'auto');
print(model_CBV,'-dpdf','-fillpage','Model_Fit_AChCaMKNE.pdf');
print(model_CBV,'-dpng','-r300','Model_Fit_AChCaMKNE.png'); 
close(model_CBV);
%% Full model AIC
n = length(train_CBV);
k_full = 12;  % 4 params per kernel x 3
SSE_full = sum((train_CBV - CBV_pred).^2);
AIC_full = n * log(SSE_full / n) + 2 * k_full;
fprintf('NE+ACh+CaMK model AIC: %.2f\n \n', AIC_full)

%% ---------------- Plot all transitions as subplots ----------------
load('testData.mat');
fs = 30;
test_segment = ((0*fs)+1):(60*fs);
timevec = (1:length(test_segment))/fs - 30; % shift to -30..+30

summaryFigure_P = figure('Name','Prediction Subplots');
sgtitle('Predictions (ACh + CaMKIIa + NE)')

Tmax = 30; % half duration
trans_types = fieldnames(testData);
for tt = 1:length(trans_types)
    trans = trans_types{tt};

    % Grab signals
    NE_sig   = (testData.(trans).NE(test_segment));
    ACh_sig  = (testData.(trans).ACh(test_segment));
    CaMK_sig = (testData.(trans).CaMK(test_segment));
    CBV_actual = (testData.(trans).CBV(test_segment));
    CBV_CI95   = (testData.(trans).CBV_CI95(test_segment));

    % Pad inputs
    pad_len = length(t_kernel);
    NE_pad   = [fliplr(NE_sig(1:pad_len)); NE_sig; fliplr(NE_sig(end-pad_len+1:end))];
    ACh_pad  = [fliplr(ACh_sig(1:pad_len)); ACh_sig; fliplr(ACh_sig(end-pad_len+1:end))];
    CaMK_pad = [fliplr(CaMK_sig(1:pad_len)); CaMK_sig; fliplr(CaMK_sig(end-pad_len+1:end))];

    % Predictions
    CBV_pred_NE   = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, NE_pad);
    CBV_pred_ACh  = filter(kernel_fun_ACh(p_fit_ACh, t_kernel), 1, ACh_pad);
    CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, CaMK_pad);

    % Trim back
    start_idx = pad_len + 1;
    end_idx   = pad_len + length(NE_sig);
    CBV_pred_NE   = CBV_pred_NE(start_idx:end_idx);
    CBV_pred_ACh  = CBV_pred_ACh(start_idx:end_idx);
    CBV_pred_CaMK = CBV_pred_CaMK(start_idx:end_idx);
    CBV_pred = CBV_pred_NE + CBV_pred_ACh + CBV_pred_CaMK;

    % -------------------- Stats --------------------
    abs_area_NE_pred   = trapz(timevec, abs(CBV_pred_NE));
    abs_area_ACh_pred  = trapz(timevec, abs(CBV_pred_ACh));
    abs_area_CaMK_pred = trapz(timevec, abs(CBV_pred_CaMK));
    percentage_contribution_NE = abs_area_NE_pred / abs_area_CaMK_pred;

    % Variance explained
    r_total = corr(CBV_actual, CBV_pred);

    % Marginal r
    r_NE   = corr(CBV_pred_NE, CBV_actual);
    r_ACh  = corr(CBV_pred_ACh, CBV_actual);
    r_CaMK = corr(CBV_pred_CaMK, CBV_actual);

    % Print results to console
    fprintf('%s: NE relative contribution compared to CaMKIIa = %.2f\n', ...
            trans, percentage_contribution_NE);
    fprintf('%s: r = %.3f\n', trans, r_total);
    fprintf('%s: r - NE: %.3f, ACh: %.3f, CaMK: %.3f\n\n', trans, r_NE, r_ACh, r_CaMK);

    % -------------------- Subplot --------------------
    switch trans
        case 'AWAKEtoNREM'
            ax = subplot(2,2,1);
        case 'NREMtoAWAKE'
            ax = subplot(2,2,2);
        case 'NREMtoREM'
            ax = subplot(2,2,3);
        case 'REMtoAWAKE'
            ax = subplot(2,2,4);
        otherwise
            continue
    end
    axes(ax); hold on

    % Prediction components
    pp = plot(timevec, CBV_pred, '-', 'Color',[0 0 0], 'LineWidth', 1.5); 
    pn = plot(timevec, CBV_pred_NE, 'g-', 'LineWidth', 1.5);
    pa = plot(timevec, CBV_pred_ACh, '-', 'Color',[0 0 1], 'LineWidth', 1.5);
    pc = plot(timevec, CBV_pred_CaMK, '-', 'Color',[0.6, 0.2, 0.8], 'LineWidth', 1.5);
    pr = plot(timevec, CBV_actual, 'r-', 'LineWidth', 1.5);

    % Confidence interval
    fill([timevec fliplr(timevec)], ...
         [CBV_actual+CBV_CI95; flipud(CBV_actual-CBV_CI95)]', ...
         [1 0 0], 'EdgeColor','none','FaceAlpha',0.3,'HandleVisibility','off');

    xlabel('Time (s)');
    ylabel('\DeltaF/F CBV (%)');

    % ---- Title with stats ----
    % title(sprintf('%s\nr=%.2f | NE/CaMK=%.2f', ...
    %       trans, r_total, percentage_contribution_NE), ...
    %       'FontSize',9,'FontName','Arial','FontWeight','normal');

    axis square;

    % symmetric Y limits
    current_ylim = ylim;
    max_abs_val = max(abs(current_ylim));
    ylim([-max_abs_val, max_abs_val]);

    % ---- Transition color bar ----
    yl = ylim; y_min = yl(1); y_max = yl(2);
    bar_height = 0.03;
    y_top    = y_max + 2*bar_height * (y_max - y_min);
    y_bottom = y_max + bar_height * (y_max - y_min);

    % split at 0s
    x1 = [-30,0,0,-30]; y1 = [y_bottom, y_bottom, y_top, y_top];
    x2 = [0,30,30,0];   y2 = [y_bottom, y_bottom, y_top, y_top];

    switch trans
        case 'AWAKEtoNREM'
            patch(x1,y1,[0 0 0],'EdgeColor','none','HandleVisibility','off');
            patch(x2,y2,[0.3216 0.7373 0.9216],'EdgeColor','none','HandleVisibility','off');
        case 'NREMtoAWAKE'
            patch(x1,y1,[0.3216 0.7373 0.9216],'EdgeColor','none','HandleVisibility','off');
            patch(x2,y2,[0 0 0],'EdgeColor','none','HandleVisibility','off');
        case 'NREMtoREM'
            patch(x1,y1,[0.3216 0.7373 0.9216],'EdgeColor','none','HandleVisibility','off');
            patch(x2,y2,[0.9176 0.1412 0.1529],'EdgeColor','none','HandleVisibility','off');
        case 'REMtoAWAKE'
            patch(x1,y1,[0.9176 0.1412 0.1529],'EdgeColor','none','HandleVisibility','off');
            patch(x2,y2,[0 0 0],'EdgeColor','none','HandleVisibility','off');
    end
    ylim([y_min y_top])

    % ---- Legend ----
    if mod(tt,2) == 0
        L = legend([pp,pn,pa,pc,pr],'CBV pred','NE cont','ACh cont','CaMKIIa cont','CBV', ...
                   'Location','southwest');
    else
        L = legend([pp,pn,pa,pc,pr],'CBV pred','NE cont','ACh cont','CaMKIIa cont','CBV', ...
                   'Location','southeast');
    end
    legend('boxoff'); set(L,'AutoUpdate','off');
end

savefig(summaryFigure_P, 'Prediction_AChCaMKNE.fig');
set(summaryFigure_P, 'PaperUnits', 'inches', 'PaperSize', [11, 8.5]);
set(summaryFigure_P, 'PaperPositionMode', 'auto');
print(summaryFigure_P, '-dpdf', '-fillpage', 'Prediction_AChCaMKNE.pdf');
print(summaryFigure_P, '-dpng', '-r300', 'Prediction_AChCaMKNE.png');
close(summaryFigure_P);
