%% ============================================================
%  Nonlinear CBV model using NE and CaMK
%  - Joint OR sequential fitting
%  - Automatic OR fixed NE threshold
%  - Optional CaMK nonlinearity
%  - Visualization for NE and CaMK nonlinearities
%  - Includes sleep + opto test
% ============================================================
clear; close all; clc;
global use_CaMK_NL optimize_NE_threshold fit_mode

%% ---------------- User Options ----------------
fit_mode = 'joint';                % 'joint' or 'sequential'
use_CaMK_NL = false;                % true = use CaMK nonlinearity
optimize_NE_threshold = false;      % true = learn NE threshold, false = fixed
NE_thresh_fixed = 1;             % used if fixed

fs         = 30;                   % Hz
kernel_len = 10;                   % seconds
drop_win_sec = 1.0;                % CaMK smoothing (s)
sig_kx = 15; sig_kd = 15;          % gating sharpness

%% ---------------- Load training data ----------------
if ~isfile('modelData.mat'), error('modelData.mat not found.'); end
load('modelData.mat','modelData');

time_segment = ((0*fs)+1):(13*fs);
NE    = modelData.train_NE(time_segment);   NE    = NE(:);
CaMK  = modelData.train_CaMk(time_segment); CaMK  = CaMK(:);
CBV   = modelData.train_CBV(time_segment);  CBV   = CBV(:);
CI95  = modelData.train_CBV_CI95(time_segment); CI95 = CI95(:);
t = (1:numel(CBV))/fs - 1;

%% ---------------- Colors ----------------
COL_NE   = [0 0.7 0.0];
COL_CaMK = [0.6 0.2 0.8];
COL_CBV  = [1 0 0];
COL_LIN  = [0.4 0.4 0.4];
COL_PRED = [0 0 0];

%% ---------------- Gamma kernels ----------------
t_kernel = (0:1/fs:kernel_len).';
gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t./b)) ./ (b.^a .* gamma(a));
k_NE   = @(p) -p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));
k_CaMK = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));

pad_len = numel(t_kernel);
pad  = @(x) [flipud(x(1:pad_len)); x; flipud(x(end-pad_len+1:end))];
filtp = @(h,x) filter(h,1,pad(x));
trim  = @(y) y(pad_len+1:end-pad_len);

%% ---------------- Parameter initialization ----------------
p0_NE   = [0.005,3.0,0.6,0.10];
p0_CaMK = [0.003,2.0,0.3,0.10];
lb_NE   = [1e-6,1.01,0.05,0.00];  ub_NE   = [5,5,5,2];
lb_CaMK = [1e-6,1.01,0.05,0.00];  ub_CaMK = [5,5,5,2];

NE_lin0 = trim(filtp(k_NE(p0_NE),NE));
gammaNE0 = max(0.05,0.4*std(NE_lin0));
lb_gammaNE = 1e-3; ub_gammaNE = 2.0;

CaMK_lin0 = trim(filtp(k_CaMK(p0_CaMK),CaMK));
deltaCa0 = max(0.05,0.5*std(abs(CaMK_lin0)));
theta_d0 = 0.01;
lb_deltaCa = 1e-3; ub_deltaCa = 2.0;
lb_theta_d = 0.0;  ub_theta_d = 0.2;

lb_thr = 0.1; ub_thr = 1.5; thr0 = NE_thresh_fixed;

%% Build parameter vector
if optimize_NE_threshold
    if use_CaMK_NL
        p0 = [p0_NE, p0_CaMK, gammaNE0, thr0, deltaCa0, theta_d0];
        lb = [lb_NE, lb_CaMK, lb_gammaNE, lb_thr, lb_deltaCa, lb_theta_d];
        ub = [ub_NE, ub_CaMK, ub_gammaNE, ub_thr, ub_deltaCa, ub_theta_d];
    else
        p0 = [p0_NE, p0_CaMK, gammaNE0, thr0];
        lb = [lb_NE, lb_CaMK, lb_gammaNE, lb_thr];
        ub = [ub_NE, ub_CaMK, ub_gammaNE, ub_thr];
    end
else
    if use_CaMK_NL
        p0 = [p0_NE, p0_CaMK, gammaNE0, deltaCa0, theta_d0];
        lb = [lb_NE, lb_CaMK, lb_gammaNE, lb_deltaCa, lb_theta_d];
        ub = [ub_NE, ub_CaMK, ub_gammaNE, ub_deltaCa, ub_theta_d];
    else
        p0 = [p0_NE, p0_CaMK, gammaNE0];
        lb = [lb_NE, lb_CaMK, lb_gammaNE];
        ub = [ub_NE, ub_CaMK, ub_gammaNE];
    end
end

opts = optimoptions('fmincon','Algorithm','interior-point','Display','iter-detailed',...
    'MaxIterations',4000,'MaxFunctionEvaluations',2e5,'OptimalityTolerance',1e-9,'StepTolerance',1e-12);

%% ---------------- Fit model ----------------
fprintf('\n--- %s fit: kernels + nonlinear params ---\n', upper(fit_mode));

if strcmpi(fit_mode,'joint')
    p_fit = fmincon(@(p)objective_joint_thresh(p,NE,CaMK,CBV,k_NE,k_CaMK,...
        filtp,trim,fs,drop_win_sec,sig_kx,sig_kd,NE_thresh_fixed),...
        p0,[],[],[],[],lb,ub,[],opts);

else
    fprintf('Sequential mode: Step 1 (CaMK)\n');
    objC = @(p) norm(trim(filtp(k_CaMK(p),CaMK)) - CBV);
    p_fitC = fmincon(objC,p0_CaMK,[],[],[],[],lb_CaMK,ub_CaMK,[],opts);
    resid = CBV - trim(filtp(k_CaMK(p_fitC),CaMK));

    fprintf('Sequential mode: Step 2 (NE + NL)\n');
    p0_NE2 = [p0_NE, gammaNE0];
    lb_NE2 = [lb_NE, lb_gammaNE]; ub_NE2 = [ub_NE, ub_gammaNE];
    p_fitN = fmincon(@(p)objective_joint_thresh([p, p_fitC],NE,CaMK,resid,k_NE,k_CaMK,...
        filtp,trim,fs,drop_win_sec,sig_kx,sig_kd,NE_thresh_fixed),...
        p0_NE2,[],[],[],[],lb_NE2,ub_NE2,[],opts);
    p_fit = [p_fitN, p_fitC];
end

%% ---------------- Predictions ----------------
[pred_lin,pred_nl,parts,thrNE] = predict_with_params_thresh(p_fit,NE,CaMK,k_NE,k_CaMK,...
    filtp,trim,fs,drop_win_sec,sig_kx,sig_kd,optimize_NE_threshold,NE_thresh_fixed);

NE_lin = parts.NE_lin; CaMK_lin = parts.CaMK_lin;
NE_nl  = parts.NE_nl;  CaMK_nl  = parts.CaMK_nl;
hNE    = parts.hNE;    hC       = parts.hC;
gammaNE = p_fit(9);

r_lin = corr(pred_lin,CBV,'rows','complete');
r_nl  = corr(pred_nl, CBV,'rows','complete');

%% ---------------- Print parameters ----------------
fprintf('\n==== MODEL SUMMARY ====\n');
fprintf('Fit mode            : %s\n', fit_mode);
fprintf('Optimize threshold  : %d\n', optimize_NE_threshold);
fprintf('Use CaMK nonlinearity: %d\n', use_CaMK_NL);
fprintf('NE γ                : %.3f\n', gammaNE);
fprintf('NE threshold (thrNE): %.3f\n', thrNE);
fprintf('Training R_lin=%.3f | R_nl=%.3f\n', r_lin, r_nl);
fprintf('Total parameters    : %d\n', numel(p_fit));

%% ---------------- Plot kernels ----------------
figure('Name','Kernels');
plot(t_kernel,hNE,'-','Color',COL_NE,'LineWidth',2); hold on;
plot(t_kernel,hC,'-','Color',COL_CaMK,'LineWidth',2);
xlabel('Lag (s)'); ylabel('Kernel amplitude'); axis square; grid on;
legend('NE','CaMK'); title('Fitted gamma kernels');

%% ---------------- Training fit ----------------
figure('Name','Training Fit');
fill([t fliplr(t)],[CBV+CI95;flipud(CBV-CI95)]',COL_CBV,'EdgeColor','none','FaceAlpha',0.25);
hold on;
plot(t,CBV,'-','Color',COL_CBV,'LineWidth',1.5);
plot(t,pred_lin,'--','Color',COL_LIN,'LineWidth',1.2);
plot(t,pred_nl,'-','Color',COL_PRED,'LineWidth',1.5);
plot(t,NE_nl,'-','Color',COL_NE,'LineWidth',1.0);
plot(t,CaMK_nl,'-','Color',COL_CaMK,'LineWidth',1.0);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
title(sprintf('Training (%s fit): r_{lin}=%.2f, r_{nl}=%.2f', fit_mode, r_lin, r_nl));
legend('CBV 95%CI','CBV','Pred Lin','Pred NL','NE comp','CaMK comp','Location','best');
axis square; grid on; xlim([t(1) t(end)]);

%% ---------------- Nonlinearity diagnostics ----------------
% --- NE ---
xrange = linspace(min(NE_lin), max(NE_lin), 200);
y_lin = xrange;
y_nl  = xrange + (xrange > thrNE) .* ...
       (thrNE + gammaNE .* tanh((xrange - thrNE)) - xrange);

figure('Name','NE Nonlinearity');
plot(xrange, y_lin, '--k', 'LineWidth', 1.2); hold on;
plot(xrange, y_nl,  '-', 'Color', COL_NE, 'LineWidth', 2.0);
xline(thrNE, ':r', sprintf('thr=%.2f', thrNE), 'LineWidth', 1.2);
xlabel('Linear NE component'); ylabel('Nonlinear NE output');
title(sprintf('NE Nonlinearity (γ=%.2f, thr=%.2f)', gammaNE, thrNE));
axis square; grid on;

% --- CaMK ---
if use_CaMK_NL
    deltaCa = p_fit(end-1); theta_d = p_fit(end);
    figure('Name','CaMK Nonlinearity');
    xrangeC = linspace(min(CaMK_lin), max(CaMK_lin), 200)';
    dx_s = zeros(size(xrangeC));
    Gneg  = 1 ./ (1 + exp(-sig_kx * (-xrangeC)));
    Gdrop = 1 ./ (1 + exp(-sig_kd * ((-dx_s) - theta_d)));
    CaMK_satneg = -deltaCa .* tanh((-xrangeC) ./ max(deltaCa,1e-6));
    yC_nl = xrangeC + Gneg .* Gdrop .* (CaMK_satneg - xrangeC);
    plot(xrangeC, xrangeC, '--k', 'LineWidth', 1.2); hold on;
    plot(xrangeC, yC_nl, '-', 'Color', COL_CaMK, 'LineWidth', 2.0);
    xlabel('Linear CaMK component'); ylabel('Nonlinear CaMK output');
    title(sprintf('CaMK Nonlinearity (Δ=%.2f, θ_d=%.3f)', deltaCa, theta_d));
    axis square; grid on;
end

%% ---------------- Sleep transitions test ----------------
if isfile('testData.mat')
    load('testData.mat','testData');
    trans_types = fieldnames(testData);
    figure('Name','Sleep Transitions Test','NumberTitle','off');
    for i = 1:min(numel(trans_types),4)
        trans = trans_types{i};
        NE_t = testData.(trans).NE(:);
        CaMK_t = testData.(trans).CaMK(:);
        CBV_t = testData.(trans).CBV(:);
        CI95_t = testData.(trans).CBV_CI95(:);
        t_test = (1:numel(CBV_t))/fs - 30;

        [CBV_lin_t,CBV_nl_t,parts_t] = predict_with_params_thresh(p_fit,NE_t,CaMK_t,...
            k_NE,k_CaMK,filtp,trim,fs,drop_win_sec,sig_kx,sig_kd,optimize_NE_threshold,NE_thresh_fixed);

        r_lin_t = corr(CBV_t,CBV_lin_t,'rows','complete');
        r_nl_t = corr(CBV_t,CBV_nl_t,'rows','complete');

        subplot(2,2,i);
        fill([t_test fliplr(t_test)], [CBV_t+CI95_t; flipud(CBV_t-CI95_t)]',...
            COL_CBV,'EdgeColor','none','FaceAlpha',0.25,'HandleVisibility','off');
        hold on;
        plot(t_test,CBV_t,'-','Color',COL_CBV,'LineWidth',1.5);
        plot(t_test,CBV_lin_t,'--','Color',COL_LIN,'LineWidth',1.2);
        plot(t_test,CBV_nl_t,'-','Color',COL_PRED,'LineWidth',1.5);
        plot(t_test,parts_t.NE_nl,'-','Color',COL_NE,'LineWidth',1.0);
        plot(t_test,parts_t.CaMK_nl,'-','Color',COL_CaMK,'LineWidth',1.0);
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
        title(sprintf('%s: r_{lin}=%.2f | r_{nl}=%.2f', trans, r_lin_t, r_nl_t));
        if i==1
            legend('CBV','Pred Lin','Pred NL','NE','CaMK','Location','best'); legend boxoff;
        end
        axis square; grid on;
    end
end

%% ---------------- Optogenetic test ----------------
if isfile('optoData.mat')
    load('optoData.mat','optoData');
    fprintf('\n--- Optogenetic test data found ---\n');
    opto_segment = ((0*fs)+1):(30*fs);

    opto_NE   = optoData.opto_NE(opto_segment);
    opto_CaMK = optoData.opto_CaMK(opto_segment);
    opto_CBV  = optoData.opto_CBV(opto_segment);
    if isfield(optoData,'opto_CBV_CI95')
        opto_CI95 = optoData.opto_CBV_CI95(opto_segment);
    else
        opto_CI95 = zeros(size(opto_CBV));
    end

    t_opto = (1:numel(opto_CBV))/fs - 5;
    [pred_lin_o,pred_nl_o,parts_o] = predict_with_params_thresh(p_fit,opto_NE,opto_CaMK,...
        k_NE,k_CaMK,filtp,trim,fs,drop_win_sec,sig_kx,sig_kd,optimize_NE_threshold,NE_thresh_fixed);
    r_lin_o = corr(opto_CBV,pred_lin_o,'rows','complete');
    r_nl_o  = corr(opto_CBV,pred_nl_o,'rows','complete');

    figure('Name','Optogenetic Test');
    fill([t_opto fliplr(t_opto)],[opto_CBV+opto_CI95;flipud(opto_CBV-opto_CI95)]',...
         COL_CBV,'EdgeColor','none','FaceAlpha',0.25); hold on;
    plot(t_opto,opto_CBV,'-','Color',COL_CBV,'LineWidth',1.5);
    plot(t_opto,pred_lin_o,'--','Color',COL_LIN,'LineWidth',1.2);
    plot(t_opto,pred_nl_o,'-','Color',COL_PRED,'LineWidth',1.5);
    plot(t_opto,parts_o.NE_nl,'-','Color',COL_NE,'LineWidth',1.0);
    plot(t_opto,parts_o.CaMK_nl,'-','Color',COL_CaMK,'LineWidth',1.0);
    xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
    title(sprintf('Optogenetic: r_{lin}=%.2f | r_{nl}=%.2f',r_lin_o,r_nl_o));
    legend('CBV 95%CI','CBV','Pred Lin','Pred NL','NE','CaMK','Location','best');
    axis square; grid on;
    % patch([0 1 1 0], ylim, [0.9 0.9 0.9],'EdgeColor','none','FaceAlpha',0.3);
    % uistack(findobj(gca,'Type','patch'),'bottom');
end

%% ============================================================
%  Helper functions
% ============================================================
function loss = objective_joint_thresh(p,NE,CaMK,CBV,k_NE,k_CaMK,filtp,trim,fs,...
    drop_win_sec,sig_kx,sig_kd,NE_thresh_fixed)
    [~,pred_nl] = predict_with_params_thresh(p,NE,CaMK,k_NE,k_CaMK,...
        filtp,trim,fs,drop_win_sec,sig_kx,sig_kd,true,NE_thresh_fixed);
    loss = norm(pred_nl - CBV,2);
end

function [pred_lin,pred_nl,parts,thrNE] = predict_with_params_thresh(p,NE,CaMK,...
    k_NE,k_CaMK,filtp,trim,fs,drop_win_sec,sig_kx,sig_kd,optimize_NE_threshold,NE_thresh_fixed)
global use_CaMK_NL

n = numel(p);

% Auto-detect structure
if n == 12
    pNE = p(1:4); pC = p(5:8); gammaNE = p(9); thrNE = p(10);
    deltaCa = p(11); theta_d = p(12);
elseif n == 11
    pNE = p(1:4); pC = p(5:8); gammaNE = p(9); thrNE = p(10);
    deltaCa = p(11); theta_d = 0.05;
elseif n == 10
    pNE = p(1:4); pC = p(5:8); gammaNE = p(9); thrNE = p(10);
    deltaCa = 0; theta_d = 0;
elseif n == 9
    pNE = p(1:4); pC = p(5:8); gammaNE = p(9);
    thrNE = NE_thresh_fixed; deltaCa = 0; theta_d = 0;
elseif n == 8
    pNE = p(1:4); pC = p(5:8);
    gammaNE = 0.2; thrNE = NE_thresh_fixed;
    deltaCa = 0; theta_d = 0;
else
    error('Unexpected parameter vector length (%d)', n);
end

% Kernels
hNE = k_NE(pNE); hC = k_CaMK(pC);
NE_lin = trim(filtp(hNE,NE));
CaMK_lin = trim(filtp(hC,CaMK));
pred_lin = NE_lin + CaMK_lin;

% NE nonlinearity
NE_nl = NE_lin + (NE_lin > thrNE) .* ...
    (thrNE + gammaNE .* tanh((NE_lin - thrNE)) - NE_lin);

% CaMK nonlinearity
if use_CaMK_NL
    dx = [diff(CaMK_lin); 0];
    w = max(1, round(drop_win_sec*fs));
    dx_s = conv(dx, ones(w,1)/w, 'same');
    Gneg  = 1 ./ (1 + exp(-sig_kx * (-CaMK_lin)));
    Gdrop = 1 ./ (1 + exp(-sig_kd * ((-dx_s) - theta_d)));
    CaMK_satneg = -deltaCa .* tanh((-CaMK_lin) ./ max(deltaCa,1e-6));
    CaMK_nl = CaMK_lin + Gneg .* Gdrop .* (CaMK_satneg - CaMK_lin);
else
    CaMK_nl = CaMK_lin;
end

pred_nl = NE_nl + CaMK_nl;
parts = struct('NE_lin',NE_lin,'CaMK_lin',CaMK_lin,...
               'NE_nl',NE_nl,'CaMK_nl',CaMK_nl,...
               'hNE',hNE,'hC',hC);
end
