clear; close all; clc;

fs = 30; % Sampling rate [Hz]
time_segment = ((10*fs)+1):(25*fs);
%% ---------------- Load or build training data ----------------
if exist('modelData.mat','file')
    load('modelData.mat','modelData');
    fs = 30;
    time_segment = ((0*fs)+1):(15*fs);
    train_NE   = modelData.train_NE(time_segment);
    train_ACh  = modelData.train_ACh(time_segment);
    train_CaMK = modelData.train_CaMk(time_segment);
    train_CBV  = modelData.train_CBV(time_segment);

    fprintf('Loaded train data from modelData.mat\n');
else
    fprintf('modelData.mat not found. Calculating training data...\n');
    NE_mice   = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};
    CaMK_mice = {'NEACh056','NEACh059','NEACh061','NEACh065','NEACh066'};
    NE_all = []; ACh_all = []; CBV_NE_all = []; CBV_ACh_all = [];

    load('AnalysisResults.mat');
    for i = 1:length(NE_mice)
        mouse_name = NE_mice{i};
        NE_all(:,i)  = AnalysisResults.(mouse_name).Stim.P_NE.LPadSol.GFP.GFP(time_segment);
        ACh_all(:,i) = AnalysisResults.(mouse_name).Stim.P_ACh.RPadSol.GFP.GFP(time_segment);
        CBV_NE_all(:,i) = AnalysisResults.(mouse_name).Stim.P_NE.LPadSol.CBV.CBV(time_segment);
        CBV_ACh_all(:,i) = AnalysisResults.(mouse_name).Stim.P_ACh.RPadSol.CBV.CBV(time_segment);
    end
    train_NE  = mean(NE_all,2);
    train_ACh = mean(ACh_all,2);
    CBV_NE    = mean(CBV_NE_all,2);
    CBV_ACh   = mean(CBV_ACh_all,2); 

    load('AnalysisResults_CaMKIIa.mat');
    CaMK_all = []; CBV_CaMK_all = [];
    for i = 1:length(CaMK_mice)
        mouse_name = CaMK_mice{i};
        CaMK_all(:,i)     = AnalysisResults.(mouse_name).Stim.P_NE.LPadSol.GFP.GFP(time_segment);
        CBV_CaMK_all(:,i) = AnalysisResults.(mouse_name).Stim.P_NE.LPadSol.CBV.CBV(time_segment);
    end
    train_CaMK = mean(CaMK_all,2);
    CBV_CaMk   = mean(CBV_CaMK_all,2); 
    train_CBV = (CBV_NE + CBV_ACh + CBV_CaMk)/3;

    modelData.train_NE   = train_NE;
    modelData.train_ACh  = train_ACh;
    modelData.train_CaMk = train_CaMK;
    modelData.train_CBV  = train_CBV;
    save('modelData.mat','modelData');
    fprintf('Training data calculated and saved to modelData.mat\n');
end
%% Optimization setup
% Initial guess: [beta_NE, beta_ACh, beta_CaMK, alpha, lag(sec)]
p0 = [-0.3, 0.005, 0.1, 0.250, 1.0];

% Bounds
lb = [-.6, 0.001, 0.01, 0.001,   0];   % lag >= 0
ub = [ 0,  1,  1, 5,  5];   % allow up to 5 s lag

% Objective function: SSE between predicted and actual CBV
cost_fun = @(p) objective_fun(p, train_NE, train_ACh, train_CaMK, train_CBV, fs);

opts = optimoptions('fmincon','Display','iter','MaxIterations',2000,...
    'MaxFunctionEvaluations',5000);

p_fit = fmincon(cost_fun, p0, [], [], [], [], lb, ub, [], opts);

% Extract fitted parameters
beta_NE   = p_fit(1);
beta_ACh  = p_fit(2);
beta_CaMK = p_fit(3);
alpha     = p_fit(4);
lag_sec   = p_fit(5);

fprintf('\nOptimized parameters:\n');
fprintf('Beta_NE   = %.3f\n', beta_NE);
fprintf('Beta_ACh  = %.3f\n', beta_ACh);
fprintf('Beta_CaMK = %.3f\n', beta_CaMK);
fprintf('Alpha     = %.3f\n', alpha);
fprintf('Lag       = %.2f s\n', lag_sec);
%% Predicted CBV with optimized parameters
% [~, CBV_pred] = cost_fun(p_fit);
lag_samples = floor(lag_sec*fs);
%% ---------------- Shifted Linear Model ----------------
NE_shift   = [nan(lag_samples,1);   train_NE(1:end-lag_samples)];
ACh_shift  = [nan(lag_samples,1);  train_ACh(1:end-lag_samples)];
CaMK_shift = [nan(lag_samples,1); train_CaMK(1:end-lag_samples)];


% Total prediction
CBV_pred = alpha * (beta_NE * NE_shift + beta_ACh * ACh_shift + beta_CaMK * CaMK_shift);


% Predictor contributions
CBV_pred_NE   = alpha *beta_NE * NE_shift; % NE contribution
CBV_pred_ACh  = alpha *beta_ACh * ACh_shift; % ACh contribution
CBV_pred_CaMK = alpha *beta_CaMK * CaMK_shift; % CaMK contribution
% ---------------- Metrics ----------------
valid_idx = ~isnan(CBV_pred);
SST = sum((train_CBV(valid_idx)-mean(train_CBV(valid_idx))).^2);
SSE_full = sum((train_CBV(valid_idx)-CBV_pred(valid_idx)).^2);
R2_total = 1 - SSE_full/SST;
r_total = corr(train_CBV(valid_idx), CBV_pred(valid_idx));

% Partial R²
SSE_wo_NE   = sum((train_CBV(valid_idx)-((CBV_pred_ACh(valid_idx)+CBV_pred_CaMK(valid_idx)))).^2);
SSE_wo_ACh  = sum((train_CBV(valid_idx)-((CBV_pred_NE(valid_idx)+CBV_pred_CaMK(valid_idx)))).^2);
SSE_wo_CaMK = sum((train_CBV(valid_idx)-((CBV_pred_NE(valid_idx)+CBV_pred_ACh(valid_idx)))).^2);

partial_R2_NE   = R2_total - (1 - SSE_wo_NE/SST);
partial_R2_ACh  = R2_total - (1 - SSE_wo_ACh/SST);
partial_R2_CaMK = R2_total - (1 - SSE_wo_CaMK/SST);

% pct_NE   = partial_R2_NE / R2_total * 100;
% pct_ACh  = partial_R2_ACh / R2_total * 100;
% pct_CaMK = partial_R2_CaMK / R2_total * 100;

fprintf('Stimulus: r=%.3f, R²=%.3f\n', r_total, R2_total);
fprintf('Partial R²: NE=%.3f, ACh=%.3f, CaMK=%.3f \n',...
    partial_R2_NE, partial_R2_ACh, partial_R2_CaMK);

% ---------------- Plot Training ----------------
time = (1:length(train_NE))/fs;
f = figure('Name','Stimulus Prediction','NumberTitle','off');
% yyaxis left
plot(time, CBV_pred_NE,'g-'); hold on;
plot(time, CBV_pred_ACh,'c-');
plot(time, CBV_pred_CaMK,'b-');
plot(time, CBV_pred,'m-','LineWidth',1.5);
% ylabel('Predicted contributions');
% yyaxis right
plot_CBV = train_CBV;
plot_CBV(~valid_idx) = nan; 
plot(time, plot_CBV,'r-','LineWidth',1.5);
ylabel('CBV (%)');
legend('NE contrib','ACh contrib','CaMK contrib','Predicted total','Actual CBV');
legend('boxoff'); % Turn off the legend box

title(sprintf('Training Prediction: r=%.2f, R²=%.2f',r_total,R2_total));
axis square; 
xlim([time(1) time(end)]);
savefig(f,'Stimulus_NE_ACh_CaMK_equation.fig');
set(f,'PaperPositionMode','auto');
print(f,'-dpng','-r300','Stimulus_NE_ACh_CaMK_equation.png');
print(f,'-dpdf','-painters','-fillpage','Stimulus_NE_ACh_CaMK_equation.pdf');
close(f);
%% ---------------- Test Data ----------------
load('testData.mat');
test_segment = ((0*fs)+1):(60*fs);
trans_types = fieldnames(testData);

for tt = 1:length(trans_types)
    trans = trans_types{tt};
    NE_sig   = testData.(trans).NE(test_segment);
    ACh_sig  = testData.(trans).ACh(test_segment);
    CaMK_sig = testData.(trans).CaMK(test_segment);
    CBV_actual = testData.(trans).CBV_total(test_segment);

    NE_shift   = [nan(lag_samples,1);   NE_sig(1:end-lag_samples)];
    ACh_shift  = [nan(lag_samples,1);  ACh_sig(1:end-lag_samples)];
    CaMK_shift = [nan(lag_samples,1); CaMK_sig(1:end-lag_samples)];

    % Total prediction
    CBV_pred = alpha * (beta_NE * NE_shift + beta_ACh * ACh_shift + beta_CaMK * CaMK_shift);
    
    
    % Predictor contributions
    CBV_pred_NE   = alpha *beta_NE * NE_shift; % NE contribution
    CBV_pred_ACh  = alpha *beta_ACh * ACh_shift; % ACh contribution
    CBV_pred_CaMK = alpha *beta_CaMK * CaMK_shift; % CaMK contribution

    valid_idx = ~isnan(CBV_pred);
    SST = sum((CBV_actual(valid_idx)-mean(CBV_actual(valid_idx))).^2);
    SSE_full = sum((CBV_actual(valid_idx)-CBV_pred(valid_idx)).^2);
    R2_total = 1 - SSE_full/SST;
    r_total = corr(CBV_actual(valid_idx), CBV_pred(valid_idx));

    % Partial R²
    SSE_wo_NE   = sum((CBV_actual(valid_idx)-((CBV_pred_ACh(valid_idx)+CBV_pred_CaMK(valid_idx)))).^2);
    SSE_wo_ACh  = sum((CBV_actual(valid_idx)-((CBV_pred_NE(valid_idx)+CBV_pred_CaMK(valid_idx)))).^2);
    SSE_wo_CaMK = sum((CBV_actual(valid_idx)-((CBV_pred_NE(valid_idx)+CBV_pred_ACh(valid_idx)))).^2);

    partial_R2_NE   = R2_total - (1 - SSE_wo_NE/SST);
    partial_R2_ACh  = R2_total - (1 - SSE_wo_ACh/SST);
    partial_R2_CaMK = R2_total - (1 - SSE_wo_CaMK/SST);

    % pct_NE   = partial_R2_NE / R2_total * 100;
    % pct_ACh  = partial_R2_ACh / R2_total * 100;
    % pct_CaMK = partial_R2_CaMK / R2_total * 100;

    fprintf('%s: r=%.3f, R²=%.3f\n', trans, r_total, R2_total);
    fprintf('Partial R²: NE=%.3f, ACh=%.3f, CaMK=%.3f \n',...
                partial_R2_NE, partial_R2_ACh, partial_R2_CaMK);

    % Plot
    tvec = (1:length(CBV_actual))/fs;
    f = figure('Name',sprintf('%s Prediction',trans),'NumberTitle','off');
    % yyaxis left
    plot(tvec, CBV_pred_NE,'g-'); hold on;
    plot(tvec, CBV_pred_ACh,'c-');
    plot(tvec, CBV_pred_CaMK,'b-');
    plot(tvec, CBV_pred,'m-','LineWidth',1.5);
    % ylabel('Predicted contributions');
    % yyaxis right
    plot_CBV = CBV_actual;
    plot_CBV(~valid_idx) = nan; 
    plot(tvec, plot_CBV,'r-','LineWidth',1.5);
    ylabel('CBV (%)');
    if mod(tt,2) == 0
    legend('NE contrib','ACh contrib','CaMK contrib','Predicted total','Actual CBV','Location','northeast');
    legend('boxoff'); % Turn off the legend box

    elseif mod(tt,2) == 1
    legend('NE contrib','ACh contrib','CaMK contrib','Predicted total','Actual CBV','Location','northwest');
    legend('boxoff'); % Turn off the legend box

    end
    title(sprintf('%s: r=%.2f, R²=%.2f',trans,r_total,R2_total));
    xlim([tvec(1) tvec(end)]);

    % plot the colored bar on top of the figure for sleep stage
    hold on;

    % Get x-limits of your current axis
    x_limits = xlim;
    
    % Define bar height (thin strip on top of axes)
    bar_height = 0.03; % relative to y-limits, you can adjust
    
    % Get y-limits
    yl = ylim;
    
    % Place the bar just above the top of the plot
    y_top = yl(2)+ bar_height * range(yl);
    y_bottom = yl(2);% - bar_height * range(yl);
    
    % First half
    x1= [0,30,30,0];
    y1 = [y_bottom, y_bottom, y_top, y_top];
    
    % Second half
    x2 = [30,60,60,30];
    y2 = [y_bottom, y_bottom, y_top, y_top];

    switch trans
        case 'AWAKEtoNREM'
                p1 = patch(x1, y1, [0 0 0], 'EdgeColor','none');
                p2 = patch(x2, y2, [0.3216    0.7373    0.9216], 'EdgeColor','none');
        case 'NREMtoAWAKE'
                p1 = patch(x1, y1, [0.3216    0.7373    0.9216], 'EdgeColor','none');
                p2 = patch(x2, y2, [0 0 0], 'EdgeColor','none');
        case 'NREMtoREM'
                p1 = patch(x1, y1, [0 0 0], 'EdgeColor','none');
                p2 = patch(x2, y2, [0.9176    0.1412    0.1529], 'EdgeColor','none');
        case 'REMtoAWAKE'
                p1 = patch(x1, y1, [0.9176    0.1412    0.1529], 'EdgeColor','none');
                p2 = patch(x2, y2, [0 0 0], 'EdgeColor','none');
    end
    ylim([yl(1) y_top]) % adjust the limits
    % Make sure the bar sits on top
    % uistack(p1,'top');
    % uistack(p2,'top');
    xticks([1 10 20 30 40 50 60])
    custom_labels = {'-29', '-20', '10', '0', '10','20','30'};
    xticklabels(custom_labels);
    xlim([1 60]);

    axis square; 
    savefig(f,[trans '_Prediction_NE_ACh_CaMK_equation.fig']);
    set(f,'PaperPositionMode','auto');
    print(f,'-dpng','-r300',[trans '_Prediction_NE_ACh_CaMK_equation.png']);
    print(f,'-dpdf','-painters','-fillpage',[trans '_Prediction_NE_ACh_CaMK_equation.pdf']);
    close(f);
end
%% ---- only NE + CaMK model
NE_shift   = [nan(lag_samples,1);   train_NE(1:end-lag_samples)];
CaMK_shift = [nan(lag_samples,1); train_CaMK(1:end-lag_samples)];

% Total prediction
CBV_pred = alpha * (beta_NE * NE_shift  + beta_CaMK * CaMK_shift);

% Predictor contributions
CBV_pred_NE   = alpha *beta_NE * NE_shift; % NE contribution
CBV_pred_CaMK = alpha *beta_CaMK * CaMK_shift; % CaMK contribution

% ---------------- Metrics ----------------
valid_idx = ~isnan(CBV_pred);
SST = sum((train_CBV(valid_idx)-mean(train_CBV(valid_idx))).^2);
SSE_full = sum((train_CBV(valid_idx)-CBV_pred(valid_idx)).^2);
R2_total = 1 - SSE_full/SST;
r_total = corr(train_CBV(valid_idx), CBV_pred(valid_idx));

% Partial R²
SSE_wo_NE   = sum((train_CBV(valid_idx)-(CBV_pred_CaMK(valid_idx))).^2);
SSE_wo_CaMK = sum((train_CBV(valid_idx)-(CBV_pred_NE(valid_idx))).^2);

partial_R2_NE   = R2_total - (1 - SSE_wo_NE/SST);
partial_R2_CaMK = R2_total - (1 - SSE_wo_CaMK/SST);

% pct_NE   = partial_R2_NE / R2_total * 100;
% pct_CaMK = partial_R2_CaMK / R2_total * 100;

fprintf('Stimulus: r=%.3f, R²=%.3f\n', r_total, R2_total);
fprintf('Partial R²: NE=%.3f, CaMK=%.3f \n',...
    partial_R2_NE, partial_R2_CaMK);

% ---------------- Plot Training ----------------
time = (1:length(train_NE))/fs;
f = figure('Name','Stimulus Prediction','NumberTitle','off');
% yyaxis left
plot(time, CBV_pred_NE,'g-'); hold on;
plot(time, CBV_pred_CaMK,'b-');
plot(time, CBV_pred,'m-','LineWidth',1.5);
% ylabel('Predicted contributions');
% yyaxis right
    plot_CBV = train_CBV;
    plot_CBV(~valid_idx) = nan;
plot(time, plot_CBV,'r-','LineWidth',1.5);
ylabel('CBV(%)');
legend('NE contrib','CaMK contrib','Predicted total','Actual CBV');
legend('boxoff'); % Turn off the legend box

title(sprintf('Training Prediction: r=%.2f, R²=%.2f',r_total,R2_total));
xlim([time(1) time(end)])
axis square; 
savefig(f,'Stimulus_NE_CaMK_equation.fig');
set(f,'PaperPositionMode','auto');
print(f,'-dpng','-r300','Stimulus_NE_CaMK_equation.png');
print(f,'-dpdf','-painters','-fillpage','Stimulus_NE_CaMK_equation.pdf');
close(f);
%% ---------------- Test Data ----------------
load('testData.mat');
test_segment = ((0*fs)+1):(60*fs);
trans_types = fieldnames(testData);

for tt = 1:length(trans_types)
    trans = trans_types{tt};
    NE_sig   = testData.(trans).NE(test_segment);
    CaMK_sig = testData.(trans).CaMK(test_segment);
    CBV_actual = testData.(trans).CBV_total(test_segment);

    NE_shift   = [nan(lag_samples,1);   NE_sig(1:end-lag_samples)];
    CaMK_shift = [nan(lag_samples,1); CaMK_sig(1:end-lag_samples)];


    % Total prediction
    CBV_pred = alpha * (beta_NE * NE_shift  + beta_CaMK * CaMK_shift);
    
    % Predictor contributions
    CBV_pred_NE   = alpha *beta_NE * NE_shift; % NE contribution
    CBV_pred_CaMK = alpha *beta_CaMK * CaMK_shift; % CaMK contribution

    valid_idx = ~isnan(CBV_pred);
    SST = sum((CBV_actual(valid_idx)-mean(CBV_actual(valid_idx))).^2);
    SSE_full = sum((CBV_actual(valid_idx)-CBV_pred(valid_idx)).^2);
    R2_total = 1 - SSE_full/SST;
    r_total = corr(CBV_actual(valid_idx), CBV_pred(valid_idx));

    % Partial R²
    SSE_wo_NE   = sum((CBV_actual(valid_idx)-(CBV_pred_CaMK(valid_idx))).^2);
    SSE_wo_CaMK = sum((CBV_actual(valid_idx)-(CBV_pred_NE(valid_idx))).^2);

    partial_R2_NE   = R2_total - (1 - SSE_wo_NE/SST);
    partial_R2_CaMK = R2_total - (1 - SSE_wo_CaMK/SST);

    % pct_NE   = partial_R2_NE / R2_total * 100;
    % pct_CaMK = partial_R2_CaMK / R2_total * 100;

    fprintf('%s: r=%.3f, R²=%.3f\n', trans, r_total, R2_total);
    fprintf('Partial R²: NE=%.3f, CaMK=%.3f \n',...
        partial_R2_NE, partial_R2_CaMK);

    % Plot
    tvec = (1:length(CBV_actual))/fs;
    f = figure('Name',sprintf('%s Prediction',trans),'NumberTitle','off');
    % yyaxis left
    plot(tvec, CBV_pred_NE,'g-'); hold on;
    plot(tvec, CBV_pred_CaMK,'b-');
    plot(tvec, CBV_pred,'m-','LineWidth',1.5);
    % ylabel('Predicted contributions');
    % yyaxis right
    plot_CBV = CBV_actual;
    plot_CBV(~valid_idx) = nan;
    plot(tvec, plot_CBV,'r-','LineWidth',1.5);
    ylabel('CBV(%)');
    if mod(tt,2) == 0
    legend('NE contrib','CaMK contrib','Predicted total','Actual CBV','Location','northeast');
    legend('boxoff'); % Turn off the legend box

    elseif mod(tt,2) == 1
    legend('NE contrib','CaMK contrib','Predicted total','Actual CBV','Location','northwest');
    legend('boxoff'); % Turn off the legend box

    end
    title(sprintf('%s: r=%.2f, R²=%.2f',trans,r_total,R2_total));
    xlim([tvec(1) tvec(end)]);

    % plot the colored bar on top of the figure for sleep stage
    hold on;

    % Get x-limits of your current axis
    x_limits = xlim;
    
    % Define bar height (thin strip on top of axes)
    bar_height = 0.03; % relative to y-limits, you can adjust
    
    % Get y-limits
    yl = ylim;
    
    % Place the bar just above the top of the plot
    y_top = yl(2)+ bar_height * range(yl);
    y_bottom = yl(2);% - bar_height * range(yl);
    
    % First half
    x1= [0,30,30,0];
    y1 = [y_bottom, y_bottom, y_top, y_top];
    
    % Second half
    x2 = [30,60,60,30];
    y2 = [y_bottom, y_bottom, y_top, y_top];

    switch trans
        case 'AWAKEtoNREM'
                p1 = patch(x1, y1, [0 0 0], 'EdgeColor','none');
                p2 = patch(x2, y2, [0.3216    0.7373    0.9216], 'EdgeColor','none');
        case 'NREMtoAWAKE'
                p1 = patch(x1, y1, [0.3216    0.7373    0.9216], 'EdgeColor','none');
                p2 = patch(x2, y2, [0 0 0], 'EdgeColor','none');
        case 'NREMtoREM'
                p1 = patch(x1, y1, [0 0 0], 'EdgeColor','none');
                p2 = patch(x2, y2, [0.9176    0.1412    0.1529], 'EdgeColor','none');
        case 'REMtoAWAKE'
                p1 = patch(x1, y1, [0.9176    0.1412    0.1529], 'EdgeColor','none');
                p2 = patch(x2, y2, [0 0 0], 'EdgeColor','none');
    end
    ylim([yl(1) y_top]) % adjust the limits
    % Make sure the bar sits on top
    % uistack(p1,'top');
    % uistack(p2,'top');

    xticks([1 10 20 30 40 50 60])
    custom_labels = {'-29', '-20', '10', '0', '10','20','30'};
    xticklabels(custom_labels);
    xlim([1 60]);
    axis square; 
    savefig(f,[trans '_Prediction_NE_CaMK_equation.fig']);
    set(f,'PaperPositionMode','auto');
    print(f,'-dpng','-r300',[trans '_Prediction_NE_CaMK_equation.png']);
    print(f,'-dpdf','-painters','-fillpage',[trans '_Prediction_NE_CaMK_equation.pdf']);
    close(f);
end
%% ---------------- Optogenetic Data ----------------
load('optoData.mat');
opto_segment = ((0*fs)+1):(30*fs);
opto_NE   = optoData.opto_NE(opto_segment);
opto_CaMK = optoData.opto_CaMK(opto_segment);
opto_CBV  = optoData.opto_CBV(opto_segment);

NE_shift   = [nan(lag_samples,1);   opto_NE(1:end-lag_samples)];
CaMK_shift = [nan(lag_samples,1); opto_CaMK(1:end-lag_samples)];

% Total prediction
CBV_pred = alpha * (beta_NE * NE_shift  + beta_CaMK * CaMK_shift);

% Predictor contributions
CBV_pred_NE   = alpha *beta_NE * NE_shift; % NE contribution
CBV_pred_CaMK = alpha *beta_CaMK * CaMK_shift; % CaMK contribution

valid_idx = ~isnan(CBV_pred);
SST = sum((opto_CBV(valid_idx)-mean(opto_CBV(valid_idx))).^2);
SSE_full = sum((opto_CBV(valid_idx)-CBV_pred(valid_idx)).^2);
R2_total = 1 - SSE_full/SST;
r_total = corr(opto_CBV(valid_idx), CBV_pred(valid_idx));

% Partial R²
SSE_wo_NE   = sum((opto_CBV(valid_idx)-((CBV_pred_CaMK(valid_idx)))).^2);
SSE_wo_CaMK = sum((opto_CBV(valid_idx)-((CBV_pred_NE(valid_idx)))).^2);
partial_R2_NE   = R2_total - (1 - SSE_wo_NE/SST);
partial_R2_CaMK = R2_total - (1 - SSE_wo_CaMK/SST);
% pct_NE   = partial_R2_NE / R2_total * 100;
% pct_CaMK = partial_R2_CaMK / R2_total * 100;

fprintf('Opto: r=%.3f, R²=%.3f\n', r_total, R2_total);
fprintf('Partial R²: NE=%.3f, CaMK=%.3f \n',...
    partial_R2_NE, partial_R2_CaMK);

% Plot
tvec = (1:length(opto_CBV))/fs;
f = figure('Name','Opto Prediction','NumberTitle','off');
% yyaxis left
plot(tvec, CBV_pred_NE,'g-'); hold on;
plot(tvec, CBV_pred_CaMK,'b-');
plot(tvec, CBV_pred,'m-','LineWidth',1.5);
ylabel('Predicted contributions');
% yyaxis right
plot_CBV = opto_CBV;
plot_CBV(~valid_idx) = nan;
plot(tvec, plot_CBV,'r-','LineWidth',1.5);
ylabel('CBV (%)');

legend('NE contrib','CaMK contrib','Predicted total','Actual CBV','Location','southwest');
legend('boxoff'); % Turn off the legend box

title(sprintf('Opto: r=%.2f, R²=%.2f',r_total,R2_total));
xlim([tvec(1) tvec(end)]);
axis square; 
savefig(f,'Opto_Prediction_equation.fig');
set(f,'PaperPositionMode','auto');
print(f,'-dpng','-r300','Opto_Prediction_equation.png');
print(f,'-dpdf','-painters','-fillpage','Opto_Prediction_equation.pdf');
close(f);

%% -------- Helper function --------
function [err, CBV_pred] = objective_fun(p, NE, ACh, CaMK, CBV, fs)
    beta_NE   = p(1);
    beta_ACh  = p(2);
    beta_CaMK = p(3);
    alpha     = p(4);
    lag_sec   = p(5);

    lag = round(lag_sec*fs); % convert lag to samples
    
    % Shift predictors by lag (pad with NaN)
    NE_shift   = [nan(lag,1);   NE(1:end-lag)];
    ACh_shift  = [nan(lag,1);  ACh(1:end-lag)];
    CaMK_shift = [nan(lag,1); CaMK(1:end-lag)];

    % Linear model
    CBV_pred = alpha * (beta_NE*NE_shift + beta_ACh*ACh_shift + beta_CaMK*CaMK_shift);

    % Exclude NaNs from cost
    valid_idx = ~isnan(CBV_pred) & ~isnan(CBV);
    err = nansum((CBV(valid_idx) - CBV_pred(valid_idx)).^2);
end