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

%% ---------------- Reshape and z-score ----------------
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
% CaMKIIa: positive gamma with delay
kernel_fun_CaMK = @(p,t)  p(1) * gamma_fun(max(t-p(4),0), p(2), p(3));

% Parameterize kernel length
kernel_length = 10; % seconds
t_kernel = (0:1/fs:kernel_length)';
%% ---------------- Initial guesses ----------------
p0_NE   = [0, 2.2, 0.7, 0.4]; % Strong negative amp, peak ~1.5 s, early delay
p0_CaMK = [0, 1.2, 0.4, 0.1];  % High amp, peak ~0.5 s, lowest delay
%% ---------------- Parameter bounds ----------------
lb_NE   = [0.0001, 1, 0.2, 0];      ub_NE   = [5, 3, 2, 1]; % Negative, slow, delay ≥ CaMK
lb_CaMK = [0.0001, 1, 0.2, 0];        ub_CaMK = [5, 2, 1, 1]; % High amp, fast, lowest delay

opts = optimoptions('fmincon','Display','iter','MaxFunctionEvaluations',10000,'MaxIterations',10000);

%% ---------------- Fit Mode ----------------
fit_mode = 'sequential';

switch fit_mode
    case 'joint'
        p0_joint = [p0_NE, p0_CaMK];
        lb_joint = [lb_NE, lb_CaMK];
        ub_joint = [ub_NE, ub_CaMK];

        % Joint model function with filter
        model_fun_joint = @(p) filter(kernel_fun_NE(p(1:4), t_kernel), 1, train_NE) + ...
                               filter(kernel_fun_CaMK(p(5:8), t_kernel), 1, train_CaMK);

               % Cost function with penalties
        lambda = 0; % Reduced amplitude penalty
        lambda_ridge = 0; % Ridge penalty for stability
        cost_fun_joint = @(p) norm(model_fun_joint(p) - train_CBV, 2);
        % Fit the model
        p_fit_joint = fmincon(cost_fun_joint, p0_joint, [], [], [], [], lb_joint, ub_joint, [], opts);
        
        p_fit_NE = p_fit_joint(1:4);
        p_fit_CaMK = p_fit_joint(5:8);

    case 'sequential'
        % Step 1: Fit CaMK
        cost_fun_CaMK = @(p) norm(filter(kernel_fun_CaMK(p, t_kernel), 1, train_CaMK) - train_CBV);
        p_fit_CaMK = fmincon(cost_fun_CaMK, p0_CaMK, [], [], [], [], lb_CaMK, ub_CaMK, [], opts);
        CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, train_CaMK);
                
        
        resid1 = train_CBV - CBV_pred_CaMK;
        
        % Step 2: Fit NE


        cost_fun_NE = @(p) norm(filter(kernel_fun_NE(p, t_kernel), 1, train_NE) - resid1);
        p_fit_NE = fmincon(cost_fun_NE, p0_NE, [], [], [], [], lb_NE, ub_NE, [], opts);
        CBV_pred_NE = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);

        CBV_pred = CBV_pred_NE + CBV_pred_CaMK;
end
%% ---------------- Print learned parameters ----------------
fprintf('\n==== Fit Parameters ====\n');
fprintf('NE:   amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_NE);
fprintf('CaMKIIa: amp = %.4f, tau = %.2f, scale = %.2f, delay = %.2f\n', p_fit_CaMK);
fprintf('\n')
%% ---------------- Metrics ----------------
% Variance explained by each predictor (training)
CBV_pred_NE = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, train_NE);
CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, train_CaMK);
CBV_pred = CBV_pred_NE + CBV_pred_CaMK;

% NE contribution relative to CaMK
time_segment = ((2*fs)+1):(12*fs);
abs_area_NE_pred =  trapz(time_segment, abs(CBV_pred_NE(time_segment)));
abs_area_CaMK_pred =  trapz(time_segment, abs(CBV_pred_CaMK(time_segment)));
abs_area_CBV_pred =  trapz(time_segment, abs(CBV_pred(time_segment)));

Contribution_NE =  abs_area_NE_pred/abs_area_CaMK_pred;
fprintf('Stimulus: NE relative contribution compared to CaMKIIa is = %.2f \n \n', Contribution_NE);

% Percentage_Contribution_NE =  (abs_area_NE_pred/abs_area_CBV_pred)*100;
% fprintf('Stimulus: NE contribution is = (%.2f%%) \n \n', Percentage_Contribution_NE);

rval = corr(CBV_pred, train_CBV);
fprintf('Stimulus NE+CaMKIIa: r=%.3f\n', rval);

% Variance explained by each predictor (training)
R2_NE_marginal_train = corr(CBV_pred_NE, train_CBV);
R2_CaMK_marginal_train = corr(CBV_pred_CaMK, train_CBV);

fprintf('Stimulus: Contribution: r - NE: %.3f, CaMK: %.3f\n', ...
        R2_NE_marginal_train, R2_CaMK_marginal_train);
%% ---------------- Plot Kernels ----------------
model_CBV = figure('Name', 'Model Fit', 'NumberTitle', 'off');
set(model_CBV, 'WindowState', 'minimized');

subplot(1,2,1);
plot(t_kernel, kernel_fun_NE(p_fit_NE,t_kernel),'g-','LineWidth',2); hold on; 
ax.YColor = [0 1 0];  % black axis/ticks

% yyaxis right;
plot(t_kernel, kernel_fun_CaMK(p_fit_CaMK,t_kernel),'k-','LineWidth',2); 
xlim([0 kernel_length])
ax.YColor = [0 0 0];  % black axis/ticks
% ax.XColor = [0 0 0];  % Red x-axis/ticks

title('Fitted Kernels', ...
      'FontSize',11, ...
      'FontName', 'Arial', ...
      'FontWeight', 'normal');
axis square;
legend('NE','CaMKIIa','Location','southeast');     legend('boxoff'); % Turn off the legend box
%% ---------------- Plot Predictions ----------------
subplot(1,2,2);
timevec = ((1:length(train_CBV))/fs)-1;

% --- Left axis (contributions, blue axis/ticks) ---
% yyaxis left
plot(timevec, CBV_pred_NE,'g-','LineWidth',1.2); hold on
plot(timevec, CBV_pred_CaMK,'k-','LineWidth',1.2);
plot(timevec, CBV_pred,'m-','LineWidth',1.5);
current_ylim = ylim;
    max_abs_val = max(abs(current_ylim));
    ylim([-max_abs_val, max_abs_val]);
ylabel('CBV Contributions (%)');
ax = gca;
% ax.YColor = [0 0 1];  % Blue axis/ticks

% --- Right axis (predicted vs actual CBV, red axis/ticks) ---
% yyaxis right
plot(timevec, train_CBV,'r-','LineWidth',1.5); hold on

% Shaded confidence interval
fill([timevec fliplr(timevec)], ...
     [train_CBV+train_CBV_CI95; flipud(train_CBV-train_CBV_CI95)]', ...
     [1 0 0], ...
     'EdgeColor','none','FaceAlpha',0.3);

ylim([-0.6 0.6]);
ylabel('CBV (%)');
% ax.YColor = [1 0 0];  % Red axis/ticks
% ax.XColor = [0 0 0];  % Red x-axis/ticks

xlabel('Time (s)');
title(sprintf('Prediction: r=%.2f',rval), ...
      'FontSize',11, ...
      'FontName', 'Arial', ...
      'FontWeight', 'normal');
xline(0);
axis square;
xlim([timevec(1) timevec(end)]);

legend('NE cont','CaMKIIa cont', ...
       'CBV','CBV pred','Location','southeast');     

legend('boxoff'); % Turn off the legend box

% Save figure
savefig(model_CBV, 'Model_Fit_NECaMK_separate_training.fig');
set(model_CBV, 'PaperUnits', 'inches', 'PaperSize', [11, 8.5]);
set(model_CBV, 'PaperPositionMode', 'auto');
print(model_CBV,'-dpdf','-fillpage','Model_Fit_NECaMK_separate_training.pdf');
print(model_CBV,'-dpng','-r300','Model_Fit_NECaMK_separate_training.png'); 
close(model_CBV);
%% ---------------- Plot Raw Signals (Training) ----------------
raw_signals_fig = figure('Name', 'Training Raw Signals', 'NumberTitle', 'off');
set(raw_signals_fig, 'WindowState', 'minimized');
timevec = ((1:length(train_CBV))/fs)-1;
ax = gca;
yyaxis left
ax.YColor = [0 0 1];  % Blue axis/ticks

plot(timevec, train_NE, 'g-', 'LineWidth', 1.2); hold on
plot(timevec, train_CaMK, 'k-', 'LineWidth', 1.2);
ylabel('Signal (%))');
% ylim([-4 4])

yyaxis right

ax.YColor = [1 0 0];  % Red axis/ticks
ax.XColor = [0 0 0];  % Red x-axis/ticks
plot(timevec, train_CBV, 'r-', 'LineWidth', 1.5); hold on
fill([timevec fliplr(timevec)], ...
     [train_CBV+train_CBV_CI95; flipud(train_CBV-train_CBV_CI95)]', ...
     [1 0 0], ...
     'EdgeColor','none','FaceAlpha',0.3);
ylabel('CBV (%)');
% ylim([-.3 0.3])

xlabel('Time (s)');
title('Fitting: Raw Signals and Actual CBV', ...
      'FontSize',11, ...
      'FontName', 'Arial', ...
      'FontWeight', 'normal');
xline(0)
xlim([timevec(1) timevec(end)]);

axis square;

% Save figure
savefig(raw_signals_fig, 'Fitting_Raw_Signals_NE_CAMK.fig');
set(raw_signals_fig, 'PaperUnits', 'inches', 'PaperSize', [11, 8.5]);
set(raw_signals_fig, 'PaperPositionMode', 'auto');
print(raw_signals_fig, '-dpdf', '-fillpage', 'Fitting_Raw_Signals_NE_CAMK.pdf');
print(raw_signals_fig, '-dpng', '-r300', 'Fitting_Raw_Signals_NE_CAMK.png');
close(raw_signals_fig);
%% Full model AIC
n = length(train_CBV);
k_full = 8;  % 4 params per kernel x 2
SSE_full = sum((train_CBV - CBV_pred).^2);
AIC_full = n * log(SSE_full / n) + 2 * k_full;
fprintf('NE+CaMK model AIC: %.2f\n \n', AIC_full)
%% ---------------- Load kernels and testData ----------------
load('testData.mat');
fs = 30; test_segment = ((0*fs)+1):(60*fs);

trans_types = fieldnames(testData);

for tt = 1:length(trans_types)
    trans = trans_types{tt};
    
    % Grab and z-score averaged signals
    NE_sig   = (testData.(trans).NE(test_segment));
    CaMK_sig = (testData.(trans).CaMK(test_segment));
    CBV_actual = (testData.(trans).CBV(test_segment));
    CBV_CI95   = (testData.(trans).CBV_CI95(test_segment));

    % Pad inputs for edge effects
    pad_len = length(t_kernel);
    NE_pad   = [fliplr(NE_sig(1:pad_len)); NE_sig; fliplr(NE_sig(end-pad_len+1:end))];
    CaMK_pad = [fliplr(CaMK_sig(1:pad_len)); CaMK_sig; fliplr(CaMK_sig(end-pad_len+1:end))];
    
    % Causal prediction
    CBV_pred_NE   = filter(kernel_fun_NE(p_fit_NE, t_kernel), 1, NE_pad);
    CBV_pred_CaMK = filter(kernel_fun_CaMK(p_fit_CaMK, t_kernel), 1, CaMK_pad);

    % Trim back to original length
    start_idx = pad_len + 1;
    end_idx   = pad_len + length(NE_sig);
    CBV_pred_NE   = CBV_pred_NE(start_idx:end_idx);
    CBV_pred_CaMK = CBV_pred_CaMK(start_idx:end_idx);
    
    CBV_pred = CBV_pred_NE + CBV_pred_CaMK;
        
    % NE contribution relative to CaMK
    time_segment = ((0*fs)+1):(30*fs);
    abs_area_NE_pred   = trapz(time_segment, abs(CBV_pred_NE(time_segment)));
    abs_area_CaMK_pred = trapz(time_segment, abs(CBV_pred_CaMK(time_segment)));
    
    percentage_contribution_NE = abs_area_NE_pred / abs_area_CaMK_pred;
    fprintf('%s: NE relative contribution compared to CaMKIIa is = %.2f \n \n', trans, percentage_contribution_NE);

    % Variance explained by predictors (actual CBV)
    r_total = corr(CBV_actual, CBV_pred);

    % Marginal r
    r_NE   = corr(CBV_pred_NE, CBV_actual);
    r_CaMK = corr(CBV_pred_CaMK, CBV_actual);
    
    % Print results
    fprintf('%s: r = %.3f\n', trans, r_total);
    fprintf('%s: r - NE: %.3f, CaMK: %.3f\n', ...
            trans, r_NE, r_CaMK);
    fprintf('\n');

    % Plot predicted vs actual CBV
    timevec = (1:length(CBV_actual))/fs;
    f = figure('Name', sprintf('%s Prediction', trans), 'NumberTitle', 'off');
    set(f, 'WindowState', 'minimized');
       
    % subplot(121);
    pp = plot(timevec, CBV_pred, 'm-', 'LineWidth', 1.5); hold on
    pn = plot(timevec, CBV_pred_NE, 'g-', 'LineWidth', 1.2);
    pc = plot(timevec, CBV_pred_CaMK, 'k-', 'LineWidth', 1.2);



    ax = gca;
    % yyaxis right
    pr = plot(timevec, CBV_actual, 'r-', 'LineWidth', 1.5); hold on;
    fill([timevec fliplr(timevec)], ...
         [CBV_actual+CBV_CI95; flipud(CBV_actual-CBV_CI95)]', ...
         [1 0 0], ...
         'EdgeColor','none','FaceAlpha',0.3);

    ylabel('Actual CBV (%)');

    xlabel('Time (s)');
    title(sprintf('%s, r=%.2f', trans,r_total), ...
      'FontSize',11,'FontName','Arial','FontWeight','normal');

    axis square;
    % Force symmetric YLim
    current_ylim = ylim;
    max_abs_val = max(abs(current_ylim));
    ylim([-max_abs_val, max_abs_val]);

    % Patch bar
    yl_left = ylim;
    y_min = yl_left(1);
    y_max = yl_left(2);

    bar_height = 0.03;
    y_top    = y_max + 2*bar_height * (y_max - y_min);
    y_bottom = y_max + bar_height * (y_max - y_min);
    
    x1 = [0,30,30,0]; y1 = [y_bottom, y_bottom, y_top, y_top];
    x2 = [30,60,60,30]; y2 = [y_bottom, y_bottom, y_top, y_top];
    
    % yyaxis left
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
    ylim([y_min y_top])

    if mod(tt,2) == 0
        legend([pp,pn,pc,pr],'CBV pred','NE cont','CaMKIIa cont','CBV','Location','northeast'); legend('boxoff');
    else
        legend([pp,pn,pc,pr],'CBV pred','NE cont','CaMKIIa cont','CBV','Location','northwest'); legend('boxoff');
    end

    % % Plot raw signals vs actual CBV
    % subplot(122)
    % yyaxis left
    % pn = plot(timevec, NE_sig, 'g-', 'LineWidth', 1.2); hold on
    % pc = plot(timevec, CaMK_sig, 'k-', 'LineWidth', 1.2);
    % ylabel('Signal (%)');
    % 
    % switch trans
    %     case 'AWAKEtoNREM'
    %         ylim([-2.5 2.5]);
    %     case 'NREMtoAWAKE'
    %         ylim([-4 4]);
    %     case 'NREMtoREM'
    %         ylim([-3.5 3.5]);
    %     case 'REMtoAWAKE'
    %         ylim([-4 4]);
    % end   
    % 
    % yyaxis right
    % pr = plot(timevec, CBV_actual, 'r-', 'LineWidth', 1.5); hold on
    % fill([timevec fliplr(timevec)], ...
    %      [CBV_actual+CBV_CI95; flipud(CBV_actual-CBV_CI95)]', ...
    %      [1 0 0], ...
    %      'EdgeColor','none','FaceAlpha',0.3);
    % 
    % ylabel('CBV (%)');
    % ax = gca;
    % ax.YColor = [1 0 0];  
    % ax.XColor = [0 0 0];
    % switch trans
    %     case 'AWAKEtoNREM'
    %         ylim([-0.2 0.2]);
    %     case 'NREMtoAWAKE'
    %         ylim([-0.25 0.25]);
    %     case 'NREMtoREM'
    %         ylim([-0.3 0.3]);
    %     case 'REMtoAWAKE'
    %         ylim([-0.6 0.6]);
    % end
    % 
    % xlabel('Time (s)');
    % title(sprintf('%s Signal', trans), ...
    %   'FontSize',11,'FontName','Arial','FontWeight','normal');
    % axis square;
    % 
    % % Patch bar for signals
    % yyaxis left
    % yl_left = ylim;
    % yyaxis right
    % yl_right = ylim;
    % y_min = min([yl_left(1), yl_right(1)]);
    % y_max = max([yl_left(2), yl_right(2)]);
    % 
    % bar_height = 0.03;
    % y_top    = y_max + 2*bar_height * (y_max - y_min);
    % y_bottom = y_max + bar_height * (y_max - y_min);
    % 
    % x1 = [0,30,30,0]; y1 = [y_bottom, y_bottom, y_top, y_top];
    % x2 = [30,60,60,30]; y2 = [y_bottom, y_bottom, y_top, y_top];
    % 
    % yyaxis left
    % switch trans
    %     case 'AWAKEtoNREM'
    %         patch(x1,y1,[0 0 0],'EdgeColor','none');
    %         patch(x2,y2,[0.3216 0.7373 0.9216],'EdgeColor','none');
    %     case 'NREMtoAWAKE'
    %         patch(x1,y1,[0.3216 0.7373 0.9216],'EdgeColor','none');
    %         patch(x2,y2,[0 0 0],'EdgeColor','none');
    %     case 'NREMtoREM'
    %         patch(x1,y1,[0.3216 0.7373 0.9216],'EdgeColor','none');
    %         patch(x2,y2,[0.9176 0.1412 0.1529],'EdgeColor','none');
    %     case 'REMtoAWAKE'
    %         patch(x1,y1,[0.9176 0.1412 0.1529],'EdgeColor','none');
    %         patch(x2,y2,[0 0 0],'EdgeColor','none');
    % end
    % ylim([y_min y_top])
    % 
    % if mod(tt,2) == 0
    %     legend([pn,pc,pr],'NE','CaMKIIa','CBV','Location','northeast'); legend('boxoff');
    % else
    %     legend([pn,pc,pr],'NE','CaMKIIa','CBV','Location','northwest'); legend('boxoff');
    % end

    savefig(f, [trans '_Prediction_NECaMK_separate_training.fig']);
    set(f, 'PaperUnits', 'inches', 'PaperSize', [11, 8.5]);
    set(f, 'PaperPositionMode', 'auto');
    print(f, '-dpdf', '-fillpage', [trans '_Prediction_NECaMK_separate_training.pdf']);
    print(f, '-dpng', '-r300', [trans '_Prediction_NECaMK_separate_training.png']);
    close(f);

    %% Full model AIC
    n = length(CBV_pred);
    k_full = 8;  % 4 params per kernel x 2
    SSE_full = sum((CBV_actual - CBV_pred).^2);
    AIC_full = n * log(SSE_full / n) + 2 * k_full;
    fprintf('NE+CaMK model AIC: %.2f\n \n', AIC_full)
end

%% optodata 
load('optoData.mat'); % optogenetic experiment data
fs = 30; 
opto_segment = ((0*fs)+1):(30*fs);

opto_NE   = (optoData.opto_NE(opto_segment));
opto_CaMK = (optoData.opto_CaMK(opto_segment));
opto_CBV  = (optoData.opto_CBV(opto_segment));
opto_CBV_CI95  = (optoData.opto_CBV_CI95(opto_segment));

pad_len = 15*fs;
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

% NE contribution relative to CaMK
time_segment = ((15*fs)+1):(25*fs);
abs_area_NE_pred   = trapz(time_segment, abs(opto_pred_NE(time_segment)));
abs_area_CaMK_pred = trapz(time_segment, abs(opto_pred_CaMK(time_segment)));

percentage_contribution_NE = abs_area_NE_pred / abs_area_CaMK_pred;
fprintf('Optostim: NE relative contribution compared to CaMKIIa is = %.2f \n \n', percentage_contribution_NE);


r_opto  = corr(opto_pred_total, opto_CBV);
fprintf('OptoData: NE+CaMK prediction : r = %.3f\n',  r_opto);

tvec = (1:length(opto_CBV))/fs;
f = figure('Name','OptoData','NumberTitle','off');

subplot(121)
% yyaxis right
pa = plot(tvec, opto_CBV,'r-','LineWidth',1.5); hold on
    
fill([tvec fliplr(tvec)], ...
         [opto_CBV+opto_CBV_CI95; flipud(opto_CBV-opto_CBV_CI95)]', ...
         [1 0 0], ...
         'EdgeColor','none','FaceAlpha',0.3);

pp = plot(tvec, opto_pred_total,'m-','LineWidth',1.5); hold on
pn = plot(tvec, opto_pred_NE,'g-','LineWidth',1.2);
pc = plot(tvec, opto_pred_CaMK,'k-','LineWidth',1.2);
xlabel('Time (s)'); ylabel('Predicted CBV (%)');

legend([pa,pp,pn,pc],'CBV','CBV pred','NE cont','CaMKIIa cont','Location','southwest'); legend('boxoff');

title(sprintf('OptoData NE+CaMK: r=%.2f',r_opto));
axis square; 

subplot(122)
yyaxis right
pa = plot(tvec, opto_CBV,'r-','LineWidth',1.5); hold on
fill([tvec fliplr(tvec)], ...
         [opto_CBV+opto_CBV_CI95; flipud(opto_CBV-opto_CBV_CI95)]', ...
         [1 0 0], ...
         'EdgeColor','none','FaceAlpha',0.3);
ylim([-0.20 0.20])

ylabel('CBV (%)');
yyaxis left
pn = plot(tvec, opto_NE,'g-','LineWidth',1.5); hold on
pc = plot(tvec, opto_CaMK,'k-','LineWidth',1.5);
xlabel('Time (s)'); ylabel('NE + CaMK (%)');
ylim([-4 4])

legend([pa,pn,pc],'CBV','NE','CaMKIIa','Location','southwest'); legend('boxoff');
title(sprintf('OptoData: r=%.2f',r_opto));
axis square; 

savefig(f,'OptoData_Prediction_NECaMK_separate_training.fig');
set(f, 'PaperPositionMode', 'auto');
print(f,'-dpdf','-fillpage','OptoData_Prediction_NECaMK_separate_training.pdf');
print(f,'-dpng','-r300','OptoData_Prediction_NECaMK_separate_training.png');
close(f);
