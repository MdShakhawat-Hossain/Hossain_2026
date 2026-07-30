clearvars -EXCEPT AnalysisResults;
close all; 
clc;

fs = 30;                  % sampling rate [Hz]
time_segment = ((5*fs)+1) : (30*fs);

%% Example data pulls
NEStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP(time_segment);
CBVStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV(time_segment);
AChStimR = AnalysisResults.NEACh009.Stim.P_ACh.RPadSol.GFP.GFP(time_segment);


NEStimT = AnalysisResults.NEAChGi002.Stim.P_NE.RPadSol.GFP.GFP(time_segment);
CBVStimT = AnalysisResults.NEAChGi002.Stim.P_NE.RPadSol.CBV.CBV(time_segment);
AChStimT = AnalysisResults.NEAChGi002.Stim.P_ACh.RPadSol.GFP.GFP(time_segment);
%% Training data
train_NE  = NEStimR(:);
train_CBV = CBVStimR(:);
train_ACh = AChStimR(:);
%% Test data
test_NE  = NEStimT(:);
test_CBV = CBVStimT(:);
test_ACh = AChStimT(:);
%% Setup
fs = 30;
time =(1:length(train_NE))/fs;  

% Gamma functions
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));
kernel_fun = @(p,t) ...
    p(1)*gamma_fun(t,p(2),p(3)) - ...
    p(4)*gamma_fun(max(t-p(7),0),p(5),p(6));
t_kernel = (0:1/fs:20)';

% Ground truth
p_NE_true  = [1,6,0.9,0.5,12,0.9,2];
p_ACh_true = [0.8,5,1.0,0.6,10,1.0,1.5];
h_NE_true  = kernel_fun(p_NE_true,t_kernel);
h_ACh_true = kernel_fun(p_ACh_true,t_kernel);
%% --- Step 1: Fit NE → CBV ---
model_fun_NE = @(p) conv(train_NE,kernel_fun(p,t_kernel),'same');
cost_fun_NE  = @(p) norm(model_fun_NE(p)-train_CBV);
p0_NE = [0.8,5,1,0.5,10,1,1]; % init guess
opts = optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000);


p_fit_NE = fminsearch(cost_fun_NE,p0_NE,opts);
h_NE_fit = kernel_fun(p_fit_NE,t_kernel);
CBV_NE   = model_fun_NE(p_fit_NE);
%% --- Step 2: Residual for ACh ---
residual = train_CBV - CBV_NE;
%% --- Step 3: Fit ACh → residual ---
model_fun_ACh = @(p) conv(train_ACh,kernel_fun(p,t_kernel),'same');
cost_fun_ACh  = @(p) norm(model_fun_ACh(p)-residual);
p0_ACh = [0.8,5,1,0.5,10,1,1];

p_fit_ACh = fminsearch(cost_fun_ACh,p0_ACh,opts);
h_ACh_fit = kernel_fun(p_fit_ACh,t_kernel);

CBV_ACh   = model_fun_ACh(p_fit_ACh);
%% --- Step 4: Combine predictions ---
CBV_pred = CBV_NE + CBV_ACh;
%% --- Metrics ---
rval = corr(CBV_pred, train_CBV);
R2 = 1 - sum((CBV_pred-train_CBV).^2)/sum((train_CBV-mean(train_CBV)).^2);

fprintf('Sequential fit: r=%.3f, R2=%.3f\n',rval,R2);
%% --- Plots ---
model_CBV = figure;
subplot(1,2,1);
plot(t_kernel,h_NE_fit,'g','LineWidth',2); yyaxis right
plot(t_kernel,h_ACh_fit,'b','LineWidth',2);
title('kernel'); legend('NE','ACh'); axis square

subplot(1,2,2);
plot(time,train_CBV,'m-','LineWidth',1.5); hold on;
plot(time,CBV_pred,'r-','LineWidth',1.5);
yyaxis right
plot(time, train_NE, 'g-', 'LineWidth', 1.5);
plot(time, train_ACh, 'b-', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('CBV');
legend('Actual CBV','Predicted','NE','ACh');
title(sprintf('Sequential prediction: r=%.2f, R2=%.2f',rval,R2));
axis square

%% save figures
[pathstr,~,~] = fileparts(cd);
dirpath = [pathstr '/ModelFigures/'];
if ~exist(dirpath,'dir')
    mkdir(dirpath);
end

savefig(model_CBV,[dirpath 'NE_ACh_Predict_CBV_Seq_DoubleGamma']); 
set(model_CBV,'PaperPositionMode','auto');
print('-painters','-dpdf','-fillpage',[dirpath 'NE_ACh_Predict_CBV_Seq_DoubleGamma']) 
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
    CBV_pred_total = conv(NE_sig, kernel_fun_NE(p_fit_NE,t_kernel), 'same') + ...
                      conv(ACh_sig, kernel_fun_ACh(p_fit_ACh,t_kernel), 'same') + ...
                      conv(CaMK_sig, kernel_fun_CaMK(p_fit_CaMK,t_kernel), 'same');
    
    % ---------------- Metrics ----------------
    r_total  = corr(CBV_pred_total, CBV_actual);
    R2_total = 1 - sum((CBV_pred_total-CBV_actual).^2)/sum((CBV_actual-mean(CBV_actual)).^2);
    
    % Store results
    results.(trans).CBV_pred_total = CBV_pred_total;
    results.(trans).CBV_actual     = CBV_actual;
    results.(trans).metrics.r      = r_total;
    results.(trans).metrics.R2     = R2_total;
    
    %% ---------------- Optional plotting ----------------
    timevec = (1:length(CBV_actual))/fs;
    figure('Name',trans,'NumberTitle','off');
    plot(timevec, CBV_actual,'k','LineWidth',1.5); hold on;
    plot(timevec, CBV_pred_total,'m','LineWidth',1.5);
    xlabel('Time (s)'); ylabel('CBV');
    title(sprintf('%s: Combined prediction r=%.2f, R2=%.2f',trans,r_total,R2_total));
    legend('Actual CBV','Predicted CBV');
    axis square
end

%% ---------------- Save results ----------------
save('testResults.mat','results');
fprintf('Sleep transition combined predictions saved to testResults.mat\n');




%{
CBV_NE_test  = conv(test_NE, h_NE_fit, 'same');
CBV_ACh_test = conv(test_ACh, h_ACh_fit, 'same');

CBV_pred_test = CBV_NE_test + CBV_ACh_test;

% Metrics
rval_test = corr(CBV_pred_test, test_CBV);
R2_test   = 1 - sum((CBV_pred_test - test_CBV).^2)/sum((test_CBV - mean(test_CBV)).^2);

fprintf('Test data: r=%.3f, R2=%.3f\n', rval_test, R2_test);

% Plot
figure;
time_test = (1:length(test_CBV))/fs;
plot(time_test, test_CBV, 'm', 'LineWidth', 1.5); hold on;
plot(time_test, CBV_pred_test, 'r', 'LineWidth', 1.5);
yyaxis right;
plot(time_test, test_NE, 'g', 'LineWidth', 1.5);
plot(time_test, test_ACh, 'b', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('CBV / NE / ACh');
legend('Actual CBV','Predicted CBV','NE','ACh');
title(sprintf('Sequential prediction on test data: r=%.2f, R2=%.2f', rval_test, R2_test));
axis tight;
%}