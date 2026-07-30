clearvars -EXCEPT AnalysisResults;
close all; 
clc;

fs = 30;                  % sampling rate [Hz]
time_segment = ((5*fs)+1) : (30*fs);

%% Example data pulls
NEStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP(time_segment);
CBVStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV(time_segment);
AChStimR = AnalysisResults.NEACh009.Stim.P_ACh.RPadSol.GFP.GFP(time_segment);


AWAKEtoNREM_CBV = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.NE_CBV;
AWAKEtoNREM_NE  = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_NE;
%% Training data
train_NE  = NEStimR(:);
train_CBV = CBVStimR(:);
train_ACh = AChStimR(:);
%% Test data
test_NE  = NEStimR(:);
test_CBV = CBVStimR(:);
test_ACh = AChStimR(:);
%% Setup
time =(1:length(train_NE))/fs;  

% Define double-gamma with delayed negative lobe
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));
kernel_fun = @(p,t) ...
    p(1)*gamma_fun(t, p(2), p(3)) - ...                  % positive gamma
    p(4)*gamma_fun(max(t - p(7), 0), p(5), p(6));        % delayed negative gamma

t_kernel = (0:1/fs:10)';

% Ground truth params
p_NE_true  = [1.0, 6, 0.9, 0.6, 12, 0.9, 2.5];
p_ACh_true = [0.8, 5, 1.0, 0.5, 10, 1.0, 1.5];

h_NE_true  = kernel_fun(p_NE_true, t_kernel);
h_ACh_true = kernel_fun(p_ACh_true, t_kernel);

%% ----- Fit kernels (NE + ACh simultaneously) -----
% Stack parameters: [p_NE (7), p_ACh (7)]
p0 = [0.8,5,1.0,0.5,10,1.0,1.0,  0.8,5,1.0,0.5,10,1.0,1.0];

model_fun = @(p) ...
    conv(train_NE,  kernel_fun(p(1:7),   t_kernel), 'same') + ...
    conv(train_ACh, kernel_fun(p(8:14), t_kernel), 'same');

cost_fun = @(p) norm(model_fun(p) - train_CBV);

opts = optimset('Display','iter','MaxFunEvals',5000,'MaxIter',5000);
p_fit = fminsearch(cost_fun, p0, opts);

h_NE_fit  = kernel_fun(p_fit(1:7),   t_kernel);
h_ACh_fit = kernel_fun(p_fit(8:14),  t_kernel);

CBV_pred = model_fun(p_fit);

%% ----- Performance metrics -----
rval = corr(CBV_pred, train_CBV);
SSE = sum((CBV_pred - train_CBV).^2);
SST = sum((train_CBV - mean(train_CBV)).^2);
R2 = 1 - SSE/SST;

fprintf('\nRecovered NE params:\n');  disp(p_fit(1:7));
fprintf('Recovered ACh params:\n'); disp(p_fit(8:14));
fprintf('r=%.3f, R2=%.3f\n', rval, R2);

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
title(sprintf('Joint prediction: r=%.2f, R2=%.2f',rval,R2));
axis square

%% save figures
[pathstr,~,~] = fileparts(cd);
dirpath = [pathstr '/ModelFigures/'];
if ~exist(dirpath,'dir')
    mkdir(dirpath);
end

savefig(model_CBV,[dirpath 'NE_ACh_Predict_CBV_joint_DoubleGamma']); 
set(model_CBV,'PaperPositionMode','auto');
print('-painters','-dpdf','-fillpage',[dirpath 'NE_ACh_Predict_CBV_joint_DoubleGamma']) 