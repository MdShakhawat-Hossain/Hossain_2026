%% --- NE, ACh, CaMKIIa → CBV modeling ---
% clearvars -EXCEPT AnalysisResults;
clear
close all;
clc;

fs = 30;                  % sampling rate [Hz]
time_segment = ((5*fs)+1) : (30*fs);
load('AnalysisResults.mat')
%% --- Load training & test data ---
% Training
train_NE    = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP(time_segment);
train_ACh   = AnalysisResults.NEACh009.Stim.P_ACh.RPadSol.GFP.GFP(time_segment);
train_CBV   = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV(time_segment);

% Test
test_NE     = AnalysisResults.NEAChGi002.Stim.P_NE.RPadSol.GFP.GFP(time_segment);
test_ACh    = AnalysisResults.NEAChGi002.Stim.P_ACh.RPadSol.GFP.GFP(time_segment);
test_CBV    = AnalysisResults.NEAChGi002.Stim.P_NE.RPadSol.CBV.CBV(time_segment);

% CaMKIIa
load('AnalysisResults_CaMKIIa.mat')
train_CaMK  = AnalysisResults.NEACh065.Stim.P_NE.RPadSol.GFP.GFP(time_segment);
test_CaMK   = AnalysisResults.NEACh066.Stim.P_NE.RPadSol.GFP.GFP(time_segment);

train_NE    = train_NE(:);
train_ACh   = train_ACh(:);
train_CaMK  = train_CaMK(:);
train_CBV   = train_CBV(:);

test_NE     = test_NE(:);
test_ACh    = test_ACh(:);
test_CaMK   = test_CaMK(:);
test_CBV    = test_CBV(:);

time = (1:length(train_NE))/fs;

%% --- Kernel definitions ---
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t/b)) ./ (b^a * gamma(a));

% Double gamma: positive + delayed negative
kernel_fun_double = @(p,t) ...
    p(1)*gamma_fun(t,p(2),p(3)) - ...
    p(4)*gamma_fun(max(t-p(7),0),p(5),p(6));

% CaMKIIa: single gamma with delay
kernel_fun_CaMK_delayed = @(p,t) abs(p(1)) * ( (max(t-p(4),0)./p(2)).^((p(2)/p(3))^2*8*log10(2)) ) ...
                                 .* exp((max(t-p(4),0)-p(2))/(-1*((p(3)^2)/p(2)/8/log10(2))));

t_kernel = (0:1/fs:10)';

%% --- Initial guesses ---
p0_NE   = [0.8,5,1,0.5,10,1,1];  % [amp1,tau1,scale1,amp2,tau2,scale2,delay2]
p0_ACh  = [0.8,5,1,0.5,10,1,1];
p0_CaMK_single = [0.8,5,1,1];     % 4 params: [amp,tau,scale,delay]

opts = optimset('MaxFunEvals',5000,'MaxIter',5000);

%% --- Fit mode: 'sequential' or 'joint' ---
fit_mode = 'joint';

switch fit_mode
    case 'sequential'
        % --- Step 1: Fit NE ---
        model_fun_NE  = @(p) conv(train_NE, kernel_fun_double(p,t_kernel), 'same');
        cost_fun_NE   = @(p) norm(model_fun_NE(p)-train_CBV);
        p_fit_NE      = fminsearch(cost_fun_NE, p0_NE, opts);
        h_NE_fit      = kernel_fun_double(p_fit_NE, t_kernel);
        CBV_NE        = model_fun_NE(p_fit_NE);

        % --- Step 2: Residual for ACh ---
        residual1 = train_CBV - CBV_NE;
        model_fun_ACh = @(p) conv(train_ACh, kernel_fun_double(p,t_kernel), 'same');
        cost_fun_ACh  = @(p) norm(model_fun_ACh(p)-residual1);
        p_fit_ACh     = fminsearch(cost_fun_ACh, p0_ACh, opts);
        h_ACh_fit     = kernel_fun_double(p_fit_ACh, t_kernel);
        CBV_ACh       = model_fun_ACh(p_fit_ACh);

        % --- Step 3: Residual for CaMKIIa ---
        residual2 = residual1 - CBV_ACh;
        model_fun_CaMK = @(p) conv(train_CaMK, kernel_fun_CaMK_delayed(p,t_kernel), 'same');
        cost_fun_CaMK  = @(p) norm(model_fun_CaMK(p)-residual2);
        p_fit_CaMK = fminsearch(cost_fun_CaMK, p0_CaMK_single, opts);
        h_CaMK_fit = kernel_fun_CaMK_delayed(p_fit_CaMK,t_kernel);
        CBV_CaMK   = model_fun_CaMK(p_fit_CaMK);

        % Combined prediction
        CBV_pred = CBV_NE + CBV_ACh + CBV_CaMK;

    case 'joint'
        model_fun_joint = @(p) ...
            conv(train_NE, kernel_fun_double(p(1:7), t_kernel), 'same') + ...
            conv(train_ACh, kernel_fun_double(p(8:14), t_kernel), 'same') + ...
            conv(train_CaMK, kernel_fun_CaMK_delayed(p(15:18), t_kernel), 'same');

        cost_fun_joint = @(p) norm(model_fun_joint(p)-train_CBV);
        p0_joint = [p0_NE, p0_ACh, p0_CaMK_single];

        p_fit_joint = fminsearch(cost_fun_joint, p0_joint, opts);

        h_NE_fit   = kernel_fun_double(p_fit_joint(1:7), t_kernel);
        h_ACh_fit  = kernel_fun_double(p_fit_joint(8:14), t_kernel);
        h_CaMK_fit = kernel_fun_CaMK_delayed(p_fit_joint(15:18), t_kernel);
        CBV_pred   = model_fun_joint(p_fit_joint);

    otherwise
        error('Unknown fit_mode. Choose sequential or joint.');
end

%% --- Performance metrics ---
rval = corr(CBV_pred, train_CBV);
R2   = 1 - sum((CBV_pred-train_CBV).^2)/sum((train_CBV-mean(train_CBV)).^2);
fprintf('%s fit: r=%.3f, R2=%.3f\n', fit_mode, rval, R2);

%% --- Plot kernels ---
model_CBV = figure;
subplot(1,2,1);
plot(t_kernel, h_NE_fit,'g-','LineWidth',2); hold on;
plot(t_kernel, h_ACh_fit,'b-','LineWidth',2);
plot(t_kernel, h_CaMK_fit,'k-','LineWidth',2);
title('Fitted Kernels'); legend('NE','ACh','CaMKIIa'); axis square;

%% --- Plot predictions ---
subplot(1,2,2);
timevec = (1:length(train_CBV))/fs;
plot(timevec, train_CBV,'m-','LineWidth',1.5); hold on;
plot(timevec, CBV_pred,'r-','LineWidth',1.5);
yyaxis right
plot(timevec, train_NE,'g-','LineWidth',1.5);
plot(timevec, train_ACh,'b-','LineWidth',1.5);
plot(timevec, train_CaMK,'k-','LineWidth',1.5);
xlabel('Time (s)'); ylabel('CBV');
legend('Actual CBV','Predicted CBV','NE','ACh','CaMKIIa');
title(sprintf('%s prediction: r=%.2f, R2=%.2f',fit_mode,rval,R2));
axis square;

%% save figures
[pathstr,~,~] = fileparts(cd);
dirpath = [pathstr '/ModelFigures/'];
if ~exist(dirpath,'dir')
    mkdir(dirpath);
end


switch fit_mode
    case "joint"
        savefig(model_CBV,[dirpath 'NE_ACh_CaMKIIa_Predict_CBV_Joint_DoubleGamma_SingleGamma']); 
        set(model_CBV,'PaperPositionMode','auto');
        print('-painters','-dpdf','-fillpage',[dirpath 'NE_ACh_CaMKIIa_Predict_CBV_Joint_DoubleGamma_SingleGamma']) 
    case "sequential"
        savefig(model_CBV,[dirpath 'NE_ACh_CaMKIIa_Predict_CBV_Seq_DoubleGamma_SingleGamma']); 
        set(model_CBV,'PaperPositionMode','auto');
        print('-painters','-dpdf','-fillpage',[dirpath 'NE_ACh_CaMKIIa_Predict_CBV_Seq_DoubleGamma_SingleGamma']) 
end
