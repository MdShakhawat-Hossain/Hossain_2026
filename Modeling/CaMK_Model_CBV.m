%% ============================================================
%  CBV model with CaMK only (linear kernel)
%  - No nonlinearities (matches your CaMK linear usage)
%  - Fit modes:
%       * 'joint'     : fit CaMK kernel to CBV
%       * 'sequential': same as joint here (kept for parity)
%  - Plots: kernel, Training (full + pred-only), Sleep tests
%  - Saves: figures with *_CaMK, extracted params as ExtractedParameters_CaMK.mat
% ============================================================
clear; close all; clc;

%% ---------------- Options ----------------
opts.fit_mode           = 'joint';     % 'joint' | 'sequential'
opts.fs                 = 30;          % Hz
opts.kernel_len         = 15;          % seconds (length of gamma kernel)

%% ---------------- Load training data ----------------
if ~isfile('stim_PopulationMeanCI_All.mat'), error('stim_PopulationMeanCI_All.mat not found.'); end
load('stim_PopulationMeanCI_All.mat','PopEventStats');

fs = opts.fs;
time_segment = ((0*fs)+1):(13*fs);

CaMK  = PopEventStats.panels.Contra.GFP_NE.mean;   CaMK  = CaMK(:);
CBV   = PopEventStats.panels.Contra.CBV_NE.mean;    CBV   = CBV(:);
CI95  = PopEventStats.panels.Contra.CBV_NE.ci95(2,:); CI95 = CI95(:);


t     = (1:numel(CBV))/fs - 1;

%% ---------------- Colors ----------------
COL_CaMK = [0.6 0.2 0.8];
COL_CBV  = [1 0 0];
COL_LIN  = [0.4 0.4 0.4];
COL_PRED = [0 0 0];

%% ---------------- Kernel & helpers ----------------
t_kernel = (0:1/fs:opts.kernel_len).';
padK     = 5*fs;  % symmetric pad length for filter edges

gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t./b)) ./ (b.^a .* gamma(a));
k_CaMK    = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));   % [amp,shape,scale,delay]

% generic filtering with explicit pad length
filtp = @(h,x,pN) filter(h,1,sympad(x,pN));
trimf = @(y,pN) y(pN+1:end-pN);

%% ---------------- Initial params & bounds ----------------
% CaMK kernel params: [amp, shape(a), scale(b), delay]
p0_CaMK = [0.004, 1, 0, 0];
lb_CaMK = [1e-6,  .1, 0, 0];
ub_CaMK = [10,   15, 10, 10];

% Pack vectors (simple: only CaMK)
param0 = p0_CaMK; lb = lb_CaMK; ub = ub_CaMK;
idx = struct(); idx.CaMK = 1:4;   % keep index layout consistent with your other scripts

%% ---------------- Optimizer options ----------------
optz = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5, 'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

%% ---------------- Fit ----------------
fprintf('\n--- %s fit: CaMK linear only ---\n', upper(opts.fit_mode));
switch lower(opts.fit_mode)
    case 'joint'
        obj   = @(p) objective_CaMK_only_full(p, CaMK, CBV, k_CaMK, filtp, trimf, padK);
        p_fit = fmincon(obj, param0, [], [], [], [], lb, ub, [], optz);
    case 'sequential'
        % same as joint (kept for parity)
        obj   = @(p) objective_CaMK_only_full(p, CaMK, CBV, k_CaMK, filtp, trimf, padK);
        p_fit = fmincon(obj, param0, [], [], [], [], lb, ub, [], optz);
    otherwise
        error('Unknown fit_mode: %s', opts.fit_mode);
end

%% ---------------- Predictions (train) ----------------
[pred_lin, pred_nl, parts] = predict_CaMK_full(p_fit, CaMK, k_CaMK, filtp, trimf, padK);
CaMK_lin = parts.CaMK_lin;      % equals CaMK_nl (no NL)
hC       = parts.hC;

r_lin = corr(CBV, pred_lin, 'rows','complete');
r_nl  = corr(CBV, pred_nl,  'rows','complete');   % identical to r_lin here

%% ---------------- Print learned parameters ----------------
fprintf('\n==== MODEL SUMMARY (CaMK only) ====\n');
fprintf('Fit mode                 : %s\n', opts.fit_mode);
fprintf('CaMK kernel:  amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.CaMK));
fprintf('Training r_lin=%.3f | r_nl=%.3f\n', r_lin, r_nl);
fprintf('Total free parameters    : %d\n', numel(p_fit));

%% ---------------- Plots ----------------
% Kernel
figure('Name','Kernel (CaMK-only)','NumberTitle','off');
plot(t_kernel, hC, '-', 'Color',COL_CaMK,'LineWidth',2);
xlabel('Lag (s)'); ylabel('Kernel amplitude'); grid on; axis square;
legend('CaMK','Location','northeast'); title('Fitted CaMK kernel');
print_papersafe(gcf,'Kernels_CaMK');

% ---------- TRAINING: full (components) ----------
figT_full = figure('Name','Training (Full, CaMK-only)','NumberTitle','off');
subplot(211)
hold on; axis square;
plot_cbv_ci(gca, t, CBV, CI95, COL_CBV);
pr = plot(t, CBV,      '-',  'Color',COL_CBV,  'LineWidth',1.6); 
pn = plot(t, pred_nl,  '-',  'Color',COL_PRED, 'LineWidth',1.6);
pc = plot(t, CaMK_lin, '-',  'Color',COL_CaMK, 'LineWidth',1.1);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
legend([pr,pn,pc],{'CBV','Predicted CBV','CaMK comp'},'Location','best'); legend boxoff
title(sprintf('Training (CaMK-only): r_{lin}=%.2f | r_{nl}=%.2f', r_lin, r_nl));
print_papersafe(figT_full,'Training_Full_CaMK');

% ---------- TRAINING: predicted-only (CBV vs Pred) ----------
figT_pred = figure('Name','Training (PredOnly, CaMK-only)','NumberTitle','off');
subplot(211)
hold on; axis square;
[~,pr2] = plot_cbv_ci(gca, t, CBV, CI95, COL_CBV);
pn2 = plot(t, pred_nl,  '-', 'Color',COL_PRED, 'LineWidth',1.6);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
legend([pr2,pn2],{'CBV','Predicted CBV'},'Location','best'); legend boxoff
title('Training: CBV vs predictions (CaMK-only)');
print_papersafe(figT_pred,'Training_PredOnly_CaMK');

%% ---------------- Sleep transitions test ----------------
ExtractedParameters_CaMK = struct();  % container
if isfile('testData.mat')
    load('testData.mat','testData');
    trans_types = fieldnames(testData);

    % FULL (components)
    figS_full = figure('Name','Sleep (Full, CaMK-only)','NumberTitle','off'); 
    for i = 1:min(numel(trans_types),4)
        trans = trans_types{i};
        CaMK_t = testData.(trans).CaMK(:);
        CBV_t  = testData.(trans).CBV(:);
        CI95_t = testData.(trans).CBV_CI95(:);
        t_test = (1:numel(CBV_t))/fs - 30;

        [CBV_lin_t, CBV_nl_t, parts_t] = predict_CaMK_full(p_fit, CaMK_t, k_CaMK, filtp, trimf, padK);

        % --- Save Sleep metrics (lin == nl here) ---
        ExtractedParameters_CaMK.Sleep.(trans).r_lin   = corr(CBV_t, CBV_lin_t, 'rows','complete');
        ExtractedParameters_CaMK.Sleep.(trans).r_nl    = corr(CBV_t, CBV_nl_t,  'rows','complete');
        ExtractedParameters_CaMK.Sleep.(trans).R2_lin  = rsq(CBV_t, CBV_lin_t);
        ExtractedParameters_CaMK.Sleep.(trans).R2_nl   = rsq(CBV_t, CBV_nl_t);
        ExtractedParameters_CaMK.Sleep.(trans).AIC_lin = aic_ll(CBV_t, CBV_lin_t, 4);
        ExtractedParameters_CaMK.Sleep.(trans).AIC_nl  = aic_ll(CBV_t, CBV_nl_t,  4);

        subplot(2,2,i);
        plot_cbv_ci(gca, t_test, CBV_t, CI95_t, COL_CBV); hold on;
        pPr = plot(t_test, CBV_nl_t,  '-', 'Color',COL_PRED,'LineWidth',1.5);
        pCt = plot(t_test, parts_t.CaMK_lin, '-', 'Color',COL_CaMK, 'LineWidth',1.0);
        legend([pPr,pCt],{'Pred','CaMK comp'},'Location','best'); legend boxoff;
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
        title(trans);
    end
    print_papersafe(figS_full,'Sleep_Full_CaMK');

    % PREDICTED-ONLY
    figS_pred = figure('Name','Sleep (PredOnly, CaMK-only)','NumberTitle','off'); 
    for i = 1:min(numel(trans_types),4)
        trans = trans_types{i};
        CaMK_t = testData.(trans).CaMK(:);
        CBV_t  = testData.(trans).CBV(:);
        CI95_t = testData.(trans).CBV_CI95(:);
        t_test = (1:numel(CBV_t))/fs - 30;

        [~, CBV_nl_t] = predict_CaMK_full(p_fit, CaMK_t, k_CaMK, filtp, trimf, padK);

        subplot(2,2,i);
        [~, pr] = plot_cbv_ci(gca, t_test, CBV_t, CI95_t, COL_CBV); hold on;
        pN = plot(t_test, CBV_nl_t,  '-', 'Color',COL_PRED,'LineWidth',1.5);
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
        legend([pr,pN],{'CBV','Predicted CBV'},'Location','best'); legend boxoff;
        title(trans);
    end
    print_papersafe(figS_pred,'Sleep_PredOnly_CaMK');
end

%% ---------- container & save ----------
ExtractedParameters_CaMK.Options = opts;
ExtractedParameters_CaMK.Fit.idx = idx;
ExtractedParameters_CaMK.Fit.p_fit = p_fit;
ExtractedParameters_CaMK.Fit.kernels.hCaMK = hC;

% ---------- TRAINING features ----------
ExtractedParameters_CaMK.Training.r_lin   = r_lin;
ExtractedParameters_CaMK.Training.r_nl    = r_nl;
ExtractedParameters_CaMK.Training.R2_lin  = rsq(CBV, pred_lin);
ExtractedParameters_CaMK.Training.R2_nl   = rsq(CBV, pred_nl);

k_for_aic = numel(p_fit);  % free params (4 here)
% keep AIC format consistent with your other scripts
ExtractedParameters_CaMK.Training.AIC_lin = aic_ll(CBV, pred_lin, max(6,k_for_aic));
ExtractedParameters_CaMK.Training.AIC_nl  = aic_ll(CBV, pred_nl,  max(6,k_for_aic));

save('ExtractedParameters_CaMK.mat','ExtractedParameters_CaMK','-v7.3');

%% ============================================================
%  Helper functions
% ============================================================
function y = sympad(x, n)
x = x(:);
if n <= 0, y = x; return; end
y = [flipud(x(1:n)); x; flipud(x(max(end-n+1,1):end))];
end

function s = tern(cond, a, b)
if cond, s = a; else, s = b; end
end

function [hCI,hCBV] = plot_cbv_ci(ax, tvec, cbv, ci95, col, varargin)
if nargin < 5 || isempty(col), col = [1 0 0]; end
if isempty(ax) || ~ishandle(ax), ax = gca; end
axes(ax); hold(ax,'on');
if ~isempty(ci95)
    hCI = fill([tvec(:); flipud(tvec(:))], ...
               [cbv(:)+ci95(:); flipud(cbv(:)-ci95(:))], ...
               col, 'EdgeColor','none','FaceAlpha',0.25, ...
               'HandleVisibility','on');
else
    hCI = gobjects(1);
end
hCBV = plot(ax, tvec, cbv, '-', 'Color',col, 'LineWidth',1.5, varargin{:});
end

function print_papersafe(fig, basename)
set(fig,'Renderer','painters','PaperPositionMode','auto');
print(fig,'-dpdf','-painters','-fillpage',[basename '.pdf']);
print(fig,'-dpng','-r300',[basename '.png']);
end

function val = rsq(y, yhat)
y=y(:); yhat=yhat(:); m=mean(y,'omitnan');
SSres = nansum((y - yhat).^2);
SStot = nansum((y - m   ).^2);
val = 1 - SSres/max(SStot,eps);
end

function a = aic_ll(y, yhat, k)
y=y(:); yhat=yhat(:);
n = numel(y);
SSE = nansum((y - yhat).^2);
a = n*log(max(SSE/n,eps)) + 2*k;
end

%% ============================================================
%  CaMK-only prediction
% ============================================================
function J = objective_CaMK_only_full(p, CaMK, CBV, k_CaMK, filtp, trimf, padK)
[~, pred_nl] = predict_CaMK_full(p, CaMK, k_CaMK, filtp, trimf, padK);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function [pred_lin, pred_nl, parts] = predict_CaMK_full(p, CaMK, k_CaMK, filtp, trimf, padK)
hC       = k_CaMK(p);
CaMK_lin = trimf(filtp(hC, CaMK, padK), padK);

% No NL in CaMK-only version:
pred_lin = CaMK_lin;
pred_nl  = CaMK_lin;

parts = struct('CaMK_lin',CaMK_lin,'hC',hC);
end
