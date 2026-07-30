clearvars -EXCEPT AnalysisResults;
% close all; 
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

% Gamma function
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));

% Kernel definitions
kernel_NE = @(p,t) ...
    p(1)*gamma_fun(t,p(2),p(3)) - ...
    p(4)*gamma_fun(max(t-p(7),0),p(5),p(6));

kernel_ACh = @(p,t) ...
    p(1)*gamma_fun(max(t-p(4),0),p(2),p(3));

t_kernel = (0:1/fs:10)';

% --- Ground truth parameters ---
p_NE_true  = [1,6,0.9,0.5,12,0.9,2];    % double gamma
p_ACh_true = [1.6,0.9,1.0,1.5];           % single gamma with delay
h_NE_true  = kernel_NE(p_NE_true,t_kernel);
h_ACh_true = kernel_ACh(p_ACh_true,t_kernel);
%% Choose fitting mode
fitMode = "joint";   % "joint" or "sequential"
opts = optimset('MaxFunEvals',5000,'MaxIter',2000,'Display','iter');

switch fitMode
    case "joint"
        %% --- Joint fitting ---
        model_fun = @(params) ...
            conv(train_NE, kernel_NE(params(1:7),t_kernel),'same') + ...
            conv(train_ACh, kernel_ACh(params(8:11),t_kernel),'same');

        cost_fun = @(params) norm(model_fun(params)-train_CBV);

        % initial guesses
        p0 = [0.8,5,1,0.5,10,1,1, ...   % NE
              2,2,1,1];               % ACh

        p_fit = fminsearch(cost_fun,p0,opts);

        h_NE_fit  = kernel_NE(p_fit(1:7),t_kernel);
        h_ACh_fit = kernel_ACh(p_fit(8:11),t_kernel);
        CBV_pred  = model_fun(p_fit);

    case "sequential"
        %% --- Step 1: Fit NE first ---
        model_fun_NE = @(p) conv(train_NE,kernel_NE(p,t_kernel),'same');
        cost_fun_NE  = @(p) norm(model_fun_NE(p)-train_CBV);

        p0_NE = [0.8,5,1,0.5,10,1,1];
        p_fit_NE = fminsearch(cost_fun_NE,p0_NE,opts);

        h_NE_fit = kernel_NE(p_fit_NE,t_kernel);
        CBV_NE   = model_fun_NE(p_fit_NE);

        % Residual for ACh
        residual = train_CBV - CBV_NE;

        %% --- Step 2: Fit ACh to residual ---
        model_fun_ACh = @(p) conv(train_ACh,kernel_ACh(p,t_kernel),'same');
        cost_fun_ACh  = @(p) norm(model_fun_ACh(p)-residual);

        p0_ACh = [0.8,5,1,1];
        p_fit_ACh = fminsearch(cost_fun_ACh,p0_ACh,opts);

        h_ACh_fit = kernel_ACh(p_fit_ACh,t_kernel);
        CBV_ACh   = model_fun_ACh(p_fit_ACh);

        CBV_pred = CBV_NE + CBV_ACh;
end

%% --- Metrics ---
rval = corr(CBV_pred, train_CBV);
R2 = 1 - sum((CBV_pred-train_CBV).^2)/sum((train_CBV-mean(train_CBV)).^2);
fprintf('%s fit: r=%.3f, R2=%.3f\n',fitMode,rval,R2);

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

switch fitMode
    case "joint"
        savefig(model_CBV,[dirpath 'NE_ACh_Predict_CBV_Joint_DoubleGamma_SingleGamma']); 
        set(model_CBV,'PaperPositionMode','auto');
        print('-painters','-dpdf','-fillpage',[dirpath 'NE_ACh_Predict_CBV_Joint_DoubleGamma_SingleGamma']) 
    case "sequential"
        savefig(model_CBV,[dirpath 'NE_ACh_Predict_CBV_Seq_DoubleGamma_SingleGamma']); 
        set(model_CBV,'PaperPositionMode','auto');
        print('-painters','-dpdf','-fillpage',[dirpath 'NE_ACh_Predict_CBV_Seq_DoubleGamma_SingleGamma']) 
end
