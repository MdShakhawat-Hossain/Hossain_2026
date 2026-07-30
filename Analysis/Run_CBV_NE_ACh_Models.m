%% ============================================================
%  CBV model with NE (+ optional NL) + ACh (linear)
%  - NE optional nonlinearity: 'hill' | 'bilateral_hill' | 'inverse' | 'logistic'
%  - ACh : linear only (no NL)
%  - Fit modes:
%       * 'joint'     : fit NE + ACh simultaneously
%       * 'sequential': ACh (linear) -> NE (incl. NL)
%  - Optional post-sequential refinement:
%       * refine ONLY the ACh kernel (NE kernel & NE-NL frozen)
%  - Plots: kernels, training fit, predicted-only (CBV vs Pred), sleep tests
%  - Saves: figures with *_NEACh, parameters as ExtractedParameters_NEACh.mat
% ============================================================
clear; close all; clc;

%% ---------------- Options ----------------
opts.fit_mode               = 'sequential';   % 'joint' | 'sequential'

% --- NE nonlinearity ---
opts.use_NE_NL              = false;           % NE nonlinearity on/off
opts.NE_NL_shape            = 'bilateral_hill'; % 'hill' | 'bilateral_hill' | 'inverse' | 'logistic'
opts.optimize_NE_threshold  = true;           % learn thrNE if true
opts.NE_thresh_fixed        = 2.0;            % used if optimize_NE_threshold=false

% --- Post-sequential refinement (kernel only) ---
opts.enable_refine_ACh_after_sequential = true; % refine ACh kernel only

% --- sampling / kernels / smoothing ---
opts.fs             = 30;      % Hz
opts.kernel_len     = 15;      % seconds (length of gamma kernels)

%% ---------------- Load training data ----------------
if ~isfile('modelData.mat'), error('modelData.mat not found.'); end
load('modelData_O.mat','modelData');

fs = opts.fs;
time_segment = ((0*fs)+1):(13*fs);

% Required channels
NE   = modelData.train_NE(time_segment);   NE   = NE(:);
CBV  = modelData.train_CBV(time_segment);  CBV  = CBV(:);
CI95 = modelData.train_CBV_CI95(time_segment); CI95 = CI95(:);

% ACh is required for this model
if ~isfield(modelData,'train_ACh')
    error('NE+ACh model requires modelData.train_ACh');
end
ACh  = modelData.train_ACh(time_segment);  ACh = ACh(:);

t = (1:numel(CBV))/fs - 1;

%% ---------------- Colors ----------------
COL_NE   = [0 0.7 0.0];
COL_ACh  = [0 0 1];
COL_CBV  = [1 0 0];
COL_LIN  = [0.4 0.4 0.4];
COL_PRED = [0 0 0];

%% ---------------- Kernels & helpers ----------------
t_kernel = (0:1/fs:opts.kernel_len).';
padK     = 5*fs;  % symmetric pad length for filter edges

gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t./b)) ./ (b.^a .* gamma(a));
k_NE   = @(p) -p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));   % [amp,shape,scale,delay]
k_ACh  = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));   % sign via amp

% generic filtering with explicit pad length
filtp = @(h,x,pN) filter(h,1,sympad(x,pN));
trimf = @(y,pN) y(pN+1:end-pN);

%% ---------------- Initial params & bounds ----------------
% kernels: [amp, shape(a), scale(b), delay]
p0_NE  = [0.005, 1, 0, 0];
p0_ACh = [0.003, 1, 0, 0];

% bounds
lb_NE  = [1e-6,  .1, 0, 0];   ub_NE  = [10, 15, 10, 10];
lb_ACh = [1e-6,  .1, 0, 0];   ub_ACh = [10, 20, 10, 10];

% Rough NE gamma initial (based on linear filtered NE)
NE_lin0   = trimf(filtp(k_NE(p0_NE), NE, padK), padK);
gammaNE0  = max(0.05, 0.4*std(NE_lin0));

% ---- Single-sided defaults (used for 'hill'/'inverse'/'logistic') ----
lb_thr      = get_opt(opts, 'lb_thrNE',     0.1);
ub_thr      = get_opt(opts, 'ub_thrNE',     10);
lb_gammaNE  = get_opt(opts, 'lb_gammaNE',   0.0);
ub_gammaNE  = get_opt(opts, 'ub_gammaNE',   10);

% ---- Bilateral defaults (used only for 'bilateral_hill') ----
opts.lb_thrNE_pos   = get_opt(opts, 'lb_thrNE_pos',   0.1);
opts.ub_thrNE_pos   = get_opt(opts, 'ub_thrNE_pos',   5.0);
opts.lb_gammaNE_pos = get_opt(opts, 'lb_gammaNE_pos', 0.0);
opts.ub_gammaNE_pos = get_opt(opts, 'ub_gammaNE_pos', 5.0);

opts.lb_thrNE_neg   = get_opt(opts, 'lb_thrNE_neg',   0.1);
opts.ub_thrNE_neg   = get_opt(opts, 'ub_thrNE_neg',   5.0);
opts.lb_gammaNE_neg = get_opt(opts, 'lb_gammaNE_neg', 0.0);
opts.ub_gammaNE_neg = get_opt(opts, 'ub_gammaNE_neg', 5.0);

% NE threshold initial value (used when optimize_NE_threshold=true)
thr0 = get_opt(opts, 'NE_thresh_fixed', 2.0);

% ---- Build param space (vector + indices) based on flags ----
[param0, lb, ub, idx] = make_param_space(opts, ...
    p0_NE, p0_ACh, ...
    lb_NE, ub_NE, lb_ACh, ub_ACh, ...
    gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);

%% ---------------- Optimizer options ----------------
optz = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5, 'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

%% ---------------- Fit ----------------
fprintf('\n--- %s fit: ACh linear, NE %s ---\n', upper(opts.fit_mode), ...
    tern(opts.use_NE_NL,'with NL','linear only'));

switch lower(opts.fit_mode)
    case 'joint'
        obj   = @(p) objective_full(p, NE, ACh, CBV, k_NE, k_ACh, filtp, trimf, padK, opts, idx);
        p_fit = fmincon(obj, param0, [], [], [], [], lb, ub, [], optz);

    case 'sequential'
        % Step 1: fit ACh (linear) to CBV
        objA = @(pA) objective_ACh_only(pA, ACh, CBV, k_ACh, filtp, trimf, padK);
        p_fitA = fmincon(objA, p0_ACh, [], [], [], [], lb_ACh, ub_ACh, [], optz);
        A_lin_step = predict_lin_only(p_fitA, ACh, k_ACh, filtp, trimf, padK);
        resid1 = CBV - A_lin_step;

        % Step 2: fit NE (+ NE NL) to residual1
        [paramNE0, lbNE, ubNE, idxNE] = make_param_space_NE_only(opts, ...
            p0_NE, lb_NE, ub_NE, gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);
        objNE = @(pNEpart) objective_NE_only(pNEpart, resid1, NE, k_NE, filtp, trimf, padK, opts, idxNE);
        p_fitNE = fmincon(objNE, paramNE0, [], [], [], [], lbNE, ubNE, [], optz);

        % Merge to full parameter vector
        p_fit = merge_NE_ACh_linear(p_fitNE, p_fitA, opts, idx);

        % ---- Post-sequential refinement: free ONLY ACh kernel ----
        if opts.enable_refine_ACh_after_sequential
            fprintf('\n--- Refining ACh kernel only (NE kernel & NE-NL frozen) ---\n');
            p_fit = refine_AChKernel_only_joint(p_fit, NE, ACh, CBV, ...
                k_NE, k_ACh, filtp, trimf, padK, opts, idx, lb, ub);
        end

    otherwise
        error('Unknown fit_mode: %s', opts.fit_mode);
end

%% ---------------- Predictions & components (train) ----------------
[pred_lin, pred_nl, parts] = predict_full(p_fit, NE, ACh, ...
    k_NE, k_ACh, filtp, trimf, padK, opts, idx);

NE_lin = parts.NE_lin;   ACh_lin = parts.ACh_lin;
NE_nl  = parts.NE_nl;    hNE     = parts.hNE;     hA = parts.hA;

r_lin = corr(CBV, pred_lin, 'rows','complete');
r_nl  = corr(CBV, pred_nl,  'rows','complete');

%% ---------------- Print learned parameters ----------------
fprintf('\n==== MODEL SUMMARY (NE + ACh) ====\n');
fprintf('Fit mode                 : %s\n', opts.fit_mode);
fprintf('NE  kernel:   amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.NE));
fprintf('ACh kernel:   amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.ACh));

switch lower(opts.NE_NL_shape)
    case {'hill','inverse','logistic'}
        if opts.use_NE_NL
            fprintf('NE gamma (slope)         : %.4f\n', p_fit(idx.gammaNE));
            if opts.optimize_NE_threshold
                fprintf('NE threshold (raw NE)    : %.4f\n', p_fit(idx.thrNE));
            else
                fprintf('NE threshold (raw NE)    : %.4f (fixed)\n', opts.NE_thresh_fixed);
            end
        end
    case 'bilateral_hill'
        if opts.use_NE_NL
            fprintf('NE pos  thr=%.4f, gamma=%.4f\n', p_fit(idx.thrNE_pos), p_fit(idx.gammaNE_pos));
            fprintf('NE neg  thr=%.4f, gamma=%.4f\n', p_fit(idx.thrNE_neg), p_fit(idx.gammaNE_neg));
        end
end
fprintf('Training r_lin=%.3f | r_nl=%.3f\n', r_lin, r_nl);
fprintf('Total free parameters    : %d\n', numel(p_fit));

%% --- Visualize NE nonlinearity ---
if opts.use_NE_NL
    figure('Name','NE Nonlinearity','NumberTitle','off');
    NE_vals = linspace(min(NE), max(NE), 400).';
    scale = eval_NE_NL_curve(NE_vals, p_fit, idx, opts);
    plot(NE_vals, scale, 'k', 'LineWidth',2);
    xlabel('Raw NE (a.u.)'); ylabel('Gain scaling'); title('NE NL');
    grid on; axis square;
    print_papersafe(gcf,'NE_NLcurve_NEACh');
end

%% ---------------- Plots ----------------
% Kernels
figure('Name','Kernels','NumberTitle','off');
plot(t_kernel, hNE,'-','Color',COL_NE,'LineWidth',2); hold on;
plot(t_kernel, hA, '-', 'Color',COL_ACh,'LineWidth',2);
xlabel('Lag (s)'); ylabel('Kernel amplitude'); grid on; axis square;
legend('NE','ACh','Location','northeast');
title('Fitted kernels');
print_papersafe(gcf,'Kernels_NEACh');

% ---------- TRAINING: full (components) ----------
figT_full = figure('Name','Training (Full, NL+Lin)','NumberTitle','off');
subplot(211)
hold on; axis square;
plot_cbv_ci(gca, t, CBV, CI95, COL_CBV);
pr = plot(t, CBV,      '-',  'Color',COL_CBV,  'LineWidth',1.6); 
pn = plot(t, pred_nl,  '-',  'Color',COL_PRED, 'LineWidth',1.6);
pne= plot(t, NE_nl,    '-',  'Color',COL_NE,   'LineWidth',1.1);
pa = plot(t, ACh_lin,  '-',  'Color',COL_ACh,  'LineWidth',1.1);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
legend([pr,pn,pne,pa],{'CBV','Predicted CBV','NE comp','ACh comp'},'Location','best'); legend boxoff
title(sprintf('Training (NE+ACh): r_{lin}=%.2f | r_{nl}=%.2f', r_lin, r_nl));
print_papersafe(figT_full,'Training_Full_NEACh');

% ---------- TRAINING: predicted-only (CBV vs Pred) ----------
figT_pred = figure('Name','Training (PredOnly)','NumberTitle','off');
subplot(211)
hold on; axis square;
[~,pr2] = plot_cbv_ci(gca, t, CBV, CI95, COL_CBV);
pn2 = plot(t, pred_nl,  '-', 'Color',COL_PRED, 'LineWidth',1.6);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
legend([pr2,pn2],{'CBV','Predicted CBV'},'Location','best'); legend boxoff
title('Training: CBV vs predictions');
print_papersafe(figT_pred,'Training_PredOnly_NEACh');

%% ---------------- Sleep transitions test ----------------
if isfile('testData.mat')
    load('testData.mat','testData');
    trans_types = fieldnames(testData);

    % FULL (components)
    figS_full = figure('Name','Sleep (Full, NE+ACh)','NumberTitle','off'); 
    for i = 1:min(numel(trans_types),4)
        trans = trans_types{i};
        if ~isfield(testData.(trans),'ACh'), continue; end
        NE_t  = testData.(trans).NE(:);
        ACh_t = testData.(trans).ACh(:);
        CBV_t = testData.(trans).CBV(:);
        CI95_t= testData.(trans).CBV_CI95(:);
        t_test = (1:numel(CBV_t))/fs - 30;

        [CBV_lin_t, CBV_nl_t, parts_t] = predict_full(p_fit, NE_t, ACh_t, ...
            k_NE, k_ACh, filtp, trimf, padK, opts, idx);

        % --- Save Sleep metrics ---
        ExtractedParameters_NEACh.Sleep.(trans).r_lin   = corr(CBV_t, CBV_lin_t, 'rows','complete');
        ExtractedParameters_NEACh.Sleep.(trans).r_nl    = corr(CBV_t, CBV_nl_t,  'rows','complete');
        ExtractedParameters_NEACh.Sleep.(trans).R2_lin  = rsq(CBV_t, CBV_lin_t);
        ExtractedParameters_NEACh.Sleep.(trans).R2_nl   = rsq(CBV_t, CBV_nl_t);
        ExtractedParameters_NEACh.Sleep.(trans).AIC_lin = aic_ll(CBV_t, CBV_lin_t, 8);
        ExtractedParameters_NEACh.Sleep.(trans).AIC_nl  = aic_ll(CBV_t, CBV_nl_t,  8);
        % Contribution ratios (NE vs ACh)
        ExtractedParameters_NEACh.Sleep.(trans).NE_over_ACh_lin = ...
            trapz(abs(parts_t.NE_lin(1:min(numel(parts_t.NE_lin),numel(parts_t.ACh_lin))))) / ...
            max(eps, trapz(abs(parts_t.ACh_lin)));
        ExtractedParameters_NEACh.Sleep.(trans).NE_over_ACh_nl  = ...
            trapz(abs(parts_t.NE_nl(1:min(numel(parts_t.NE_nl),numel(parts_t.ACh_lin))))) / ...
            max(eps, trapz(abs(parts_t.ACh_lin)));

        subplot(2,2,i);
        plot_cbv_ci(gca, t_test, CBV_t, CI95_t, COL_CBV); hold on;
        pPr = plot(t_test, CBV_nl_t,  '-', 'Color',COL_PRED,'LineWidth',1.5);
        pNEt= plot(t_test, parts_t.NE_nl,   '-', 'Color',COL_NE,   'LineWidth',1.0);
        pAt = plot(t_test, parts_t.ACh_lin, '-', 'Color',COL_ACh,  'LineWidth',1.0);
        legend([pPr,pNEt,pAt],{'Pred','NE comp','ACh comp'},'Location','best'); legend boxoff;
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
        title(trans);
    end
    print_papersafe(figS_full,'Sleep_Full_NEACh');

    % PREDICTED-ONLY
    figS_pred = figure('Name','Sleep (PredOnly, NE+ACh)','NumberTitle','off'); 
    for i = 1:min(numel(trans_types),4)
        trans = trans_types{i};
        if ~isfield(testData.(trans),'ACh'), continue; end
        NE_t  = testData.(trans).NE(:);
        ACh_t = testData.(trans).ACh(:);
        CBV_t = testData.(trans).CBV(:);
        CI95_t= testData.(trans).CBV_CI95(:);
        t_test = (1:numel(CBV_t))/fs - 30;

        [~, CBV_nl_t] = predict_full(p_fit, NE_t, ACh_t, ...
            k_NE, k_ACh, filtp, trimf, padK, opts, idx);

        subplot(2,2,i);
        [~, pr] = plot_cbv_ci(gca, t_test, CBV_t, CI95_t, COL_CBV); hold on;
        pN = plot(t_test, CBV_nl_t,  '-', 'Color',COL_PRED,'LineWidth',1.5);
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
        legend([pr,pN],{'CBV','Predicted CBV'},'Location','best'); legend boxoff;
        title(trans);
    end
    print_papersafe(figS_pred,'Sleep_PredOnly_NEACh');
end

%% ---------- container & save ----------
ExtractedParameters_NEACh = struct();
ExtractedParameters_NEACh.Options = opts;
ExtractedParameters_NEACh.Fit.idx = idx;
ExtractedParameters_NEACh.Fit.p_fit = p_fit;
ExtractedParameters_NEACh.Fit.kernels.hNE  = hNE;
ExtractedParameters_NEACh.Fit.kernels.hACh = hA;

% ---------- TRAINING features ----------
ExtractedParameters_NEACh.Training.r_lin   = r_lin;
ExtractedParameters_NEACh.Training.r_nl    = r_nl;
ExtractedParameters_NEACh.Training.R2_lin  = rsq(CBV, pred_lin);
ExtractedParameters_NEACh.Training.R2_nl   = rsq(CBV, pred_nl);
ExtractedParameters_NEACh.Training.AIC_lin = aic_ll(CBV, pred_lin, 8);
ExtractedParameters_NEACh.Training.AIC_nl  = aic_ll(CBV, pred_nl,  8);
% Contribution ratios (match naming style)
ExtractedParameters_NEACh.Training.NE_over_ACh_lin = trapz(abs(NE_lin)) / max(eps, trapz(abs(ACh_lin)));
ExtractedParameters_NEACh.Training.NE_over_ACh_nl  = trapz(abs(NE_nl )) / max(eps, trapz(abs(ACh_lin)));

save('ExtractedParameters_NEACh.mat','ExtractedParameters_NEACh','-v7.3');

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
%  Parameterization & prediction (NE NL + ACh linear)
% ============================================================
function [p0, lb, ub, idx] = make_param_space(opts, ...
    p0_NE, p0_ACh, ...
    lb_NE, ub_NE, lb_ACh, ub_ACh, ...
    gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr)

vec = []; L = []; U = []; idx = struct();

% NE kernel (4)
idx.NE = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_NE]; L = [L, lb_NE]; U = [U, ub_NE];
% ACh kernel (4)
idx.ACh = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_ACh]; L = [L, lb_ACh]; U = [U, ub_ACh];

% NE NL parameters (the ONLY NL)
switch lower(opts.NE_NL_shape)
    case {'inverse','hill','logistic'}
        if opts.use_NE_NL
            idx.gammaNE = numel(vec)+1; vec = [vec, gammaNE0]; L = [L, lb_gammaNE]; U = [U, ub_gammaNE];
            if opts.optimize_NE_threshold
                idx.thrNE = numel(vec)+1; vec = [vec, thr0]; L = [L, lb_thr]; U = [U, ub_thr];
            else
                idx.thrNE = [];
            end
        else
            idx.gammaNE = []; idx.thrNE = [];
        end
    case 'bilateral_hill'
        if opts.use_NE_NL
            lb_gpos = get_opt(opts, 'lb_gammaNE_pos', 0.0);  ub_gpos = get_opt(opts, 'ub_gammaNE_pos', 3.0);
            lb_tpos = get_opt(opts, 'lb_thrNE_pos',   0.1);  ub_tpos = get_opt(opts, 'ub_thrNE_pos',   3.0);
            lb_gneg = get_opt(opts, 'lb_gammaNE_neg', 0.0);  ub_gneg = get_opt(opts, 'ub_gammaNE_neg', 3.0);
            lb_tneg = get_opt(opts, 'lb_thrNE_neg',   0.1);  ub_tneg = get_opt(opts, 'ub_thrNE_neg',   3.0);
            idx.gammaNE_pos = numel(vec)+1; vec = [vec, 1.5]; L = [L, lb_gpos]; U = [U, ub_gpos];
            idx.thrNE_pos   = numel(vec)+1; vec = [vec, 0.8]; L = [L, lb_tpos]; U = [U, ub_tpos];
            idx.gammaNE_neg = numel(vec)+1; vec = [vec, 1.5]; L = [L, lb_gneg]; U = [U, ub_gneg];
            idx.thrNE_neg   = numel(vec)+1; vec = [vec, 0.8]; L = [L, lb_tneg]; U = [U, ub_tneg];
        else
            idx.gammaNE_pos = []; idx.thrNE_pos = []; idx.gammaNE_neg = []; idx.thrNE_neg = [];
        end
    otherwise
        error('Unknown opts.NE_NL_shape: %s', opts.NE_NL_shape);
end

p0 = vec; lb = L; ub = U;
end

function [p0_NE, lb_NE, ub_NE, idxNE] = make_param_space_NE_only(opts, ...
    p0_NE_full, lb_NE_full, ub_NE_full, gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr)
vec = []; L = []; U = []; idxNE = struct();
idxNE.NE = (numel(vec)+1):(numel(vec)+4);
vec = [vec, p0_NE_full]; L = [L, lb_NE_full]; U = [U, ub_NE_full];

switch lower(opts.NE_NL_shape)
    case {'inverse','hill','logistic'}
        if opts.use_NE_NL
            idxNE.gammaNE = numel(vec)+1; vec = [vec, gammaNE0]; L = [L, lb_gammaNE]; U = [U, ub_gammaNE];
            if opts.optimize_NE_threshold
                idxNE.thrNE = numel(vec)+1; vec = [vec, thr0]; L = [L, lb_thr]; U = [U, ub_thr];
            else
                idxNE.thrNE = [];
            end
        else
            idxNE.gammaNE = []; idxNE.thrNE = [];
        end
    case 'bilateral_hill'
        lb_gpos = get_opt(opts, 'lb_gammaNE_pos', 0.0);  ub_gpos = get_opt(opts, 'ub_gammaNE_pos', 3.0);
        lb_tpos = get_opt(opts, 'lb_thrNE_pos',   0.1);  ub_tpos = get_opt(opts, 'ub_thrNE_pos',   3.0);
        lb_gneg = get_opt(opts, 'lb_gammaNE_neg', 0.0);  ub_gneg = get_opt(opts, 'ub_gammaNE_neg', 3.0);
        lb_tneg = get_opt(opts, 'lb_thrNE_neg',   0.1);  ub_tneg = get_opt(opts, 'ub_thrNE_neg',   3.0);
        idxNE.gammaNE_pos = numel(vec)+1; vec=[vec, 1.5]; L=[L, lb_gpos]; U=[U, ub_gpos];
        idxNE.thrNE_pos   = numel(vec)+1; vec=[vec, 0.8]; L=[L, lb_tpos]; U=[U, ub_tpos];
        idxNE.gammaNE_neg = numel(vec)+1; vec=[vec, 1.5]; L=[L, lb_gneg]; U=[U, ub_gneg];
        idxNE.thrNE_neg   = numel(vec)+1; vec=[vec, 0.8]; L=[L, lb_tneg]; U=[U, ub_tneg];
    otherwise
        error('Unknown opts.NE_NL_shape: %s', opts.NE_NL_shape);
end
p0_NE = vec; lb_NE = L; ub_NE = U;
end

%% ---------------- Objectives ----------------
function J = objective_ACh_only(pA, ACh, CBV, k_ACh, filtp, trimf, padK)
hA     = k_ACh(pA);
A_lin  = trimf(filtp(hA, ACh, padK), padK);
res = A_lin - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_NE_only(pNEpart, resid, NE, k_NE, filtp, trimf, padK, opts, idxNE)
[~, pred_nl] = predict_NE_only(pNEpart, NE, k_NE, filtp, trimf, padK, opts, idxNE);
res = pred_nl - resid;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_full(p, NE, ACh, CBV, k_NE, k_ACh, filtp, trimf, padK, opts, idx)
[~, pred_nl] = predict_full(p, NE, ACh, k_NE, k_ACh, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

%% ---------------- Predictors ----------------
function [pred_lin, pred_nl, parts] = predict_full(p, NE, ACh, ...
    k_NE, k_ACh, filtp, trimf, padK, opts, idx)

% --- Unpack kernels ---
pNE = p(idx.NE);   hNE = k_NE(pNE);
pA  = p(idx.ACh);  hA  = k_ACh(pA);

% --- Linear convolution components ---
NE_lin  = trimf(filtp(hNE, NE,  padK), padK);
ACh_lin = trimf(filtp(hA, ACh, padK), padK);

% --- NE Nonlinearity only ---
NE_nl = NE_lin;
if opts.use_NE_NL
    NE_raw = NE(:);
    scale  = apply_NE_scalar_NL(NE_raw, p, idx, opts);
    NE_nl  = NE_lin .* scale;
end

% Combine
pred_lin = NE_lin + ACh_lin;
pred_nl  = NE_nl  + ACh_lin;

% parts
parts = struct('NE_lin',NE_lin,'ACh_lin',ACh_lin,'NE_nl',NE_nl,'hNE',hNE,'hA',hA);
end

function [NE_lin, NE_nl] = predict_NE_only(pNEpart, NE, k_NE, filtp, trimf, padK, opts, idxNE)
pNE = pNEpart(idxNE.NE);
hNE = k_NE(pNE);
NE_lin   = trimf(filtp(hNE, NE, padK), padK);
NE_nl    = NE_lin;
if opts.use_NE_NL
    NE_raw = NE;
    switch lower(opts.NE_NL_shape)
        case 'bilateral_hill'
            gamma_pos = pNEpart(idxNE.gammaNE_pos); thr_pos = pNEpart(idxNE.thrNE_pos);
            gamma_neg = pNEpart(idxNE.gammaNE_neg); thr_neg = pNEpart(idxNE.thrNE_neg);
            NE_pos  = max(NE_raw,0);
            NE_negm = max(-NE_raw,0);
            scale_pos = 1 ./ (1 + (NE_pos ./ max(thr_pos,1e-6)).^gamma_pos);
            scale_neg = 1 ./ (1 + (NE_negm ./ max(thr_neg,1e-6)).^gamma_neg);
            scale = ones(size(NE_raw));
            posix = NE_raw >= 0;
            scale(posix)  = scale_pos(posix);
            scale(~posix) = scale_neg(~posix);
        otherwise
            gammaNE = pNEpart(idxNE.gammaNE);
            thrNE   = tern(opts.optimize_NE_threshold, pNEpart(idxNE.thrNE), opts.NE_thresh_fixed);
            scale   = build_NE_scale(NE_raw, thrNE, gammaNE, opts.NE_NL_shape);
    end
    NE_nl = NE_lin .* scale;
end
end

function y = predict_lin_only(pK, X, k_fun, filtp, trimf, padK)
h  = k_fun(pK);
y  = trimf(filtp(h, X, padK), padK);
end

%% ---------------- NE NL helpers ----------------
function scale = apply_NE_scalar_NL(xraw, p, idx, opts)
switch lower(opts.NE_NL_shape)
    case 'inverse'
        gamma = p(idx.gammaNE);
        thr   = tern(opts.optimize_NE_threshold, p(idx.thrNE), opts.NE_thresh_fixed);
        scale = 1 ./ (1 + gamma .* max(xraw - thr, 0));
    case 'hill'
        gamma = p(idx.gammaNE);
        thr   = tern(opts.optimize_NE_threshold, p(idx.thrNE), opts.NE_thresh_fixed);
        x_pos = max(xraw,0);
        scale = 1 ./ (1 + (x_pos ./ max(thr,1e-6)).^gamma);
    case 'logistic'
        gamma = p(idx.gammaNE);
        thr   = tern(opts.optimize_NE_threshold, p(idx.thrNE), opts.NE_thresh_fixed);
        scale = 1 ./ (1 + exp(gamma * (xraw - thr)));
    case 'bilateral_hill'
        gamma_pos = p(idx.gammaNE_pos); thr_pos = p(idx.thrNE_pos);
        gamma_neg = p(idx.gammaNE_neg); thr_neg = p(idx.thrNE_neg);
        x_pos  = max(xraw,0);
        x_negm = max(-xraw,0);
        scale_pos = 1 ./ (1 + (x_pos  ./ max(thr_pos,1e-6)).^gamma_pos);
        scale_neg = 1 ./ (1 + (x_negm ./ max(thr_neg,1e-6)).^gamma_neg);
        scale = ones(size(xraw));
        mask = (xraw>=0); scale(mask) = scale_pos(mask); scale(~mask) = scale_neg(~mask);
    otherwise
        scale = ones(size(xraw));
end
end

function scale = build_NE_scale(xraw, thr, gamma, shape)
switch lower(shape)
    case 'inverse'
        scale = 1 ./ (1 + gamma .* max(xraw - thr, 0));
    case 'hill'
        x_pos = max(xraw,0);
        scale = 1 ./ (1 + (x_pos ./ max(thr,1e-6)).^gamma);
    case 'logistic'
        scale = 1 ./ (1 + exp(gamma * (xraw - thr)));
    otherwise
        scale = ones(size(xraw));
end
end

function scale = eval_NE_NL_curve(xvals, p_fit, idx, opts)
scale = apply_NE_scalar_NL(xvals, p_fit, idx, opts);
end

%% ---------------- Merge & refinement helpers -------------
function p_full = merge_NE_ACh_linear(pNEpart, pA, opts, idxFull)
% Build full parameter vector by inserting NE block + ACh kernel.
n_full = compute_nfull(idxFull);
p_full = zeros(1, n_full);

% Place ACh kernel
p_full(idxFull.ACh) = pA;

% Map NE-only layout
[~, ~, ~, idxNEonly] = make_param_space_NE_only(opts, zeros(1,4), zeros(1,4), zeros(1,4), 0,0,0, 0,0,0);
p_full(idxFull.NE) = pNEpart(idxNEonly.NE);
if strcmpi(opts.NE_NL_shape,'bilateral_hill') && opts.use_NE_NL
    flds = {'gammaNE_pos','thrNE_pos','gammaNE_neg','thrNE_neg'};
    for ii = 1:numel(flds)
        f = flds{ii};
        if isfield(idxFull,f) && ~isempty(idxFull.(f)) && isfield(idxNEonly,f) && ~isempty(idxNEonly.(f))
            p_full(idxFull.(f)) = pNEpart(idxNEonly.(f));
        end
    end
else
    if opts.use_NE_NL && isfield(idxFull,'gammaNE') && ~isempty(idxFull.gammaNE)
        p_full(idxFull.gammaNE) = pNEpart(idxNEonly.gammaNE);
        if opts.optimize_NE_threshold && isfield(idxFull,'thrNE') && ~isempty(idxFull.thrNE)
            p_full(idxFull.thrNE) = pNEpart(idxNEonly.thrNE);
        end
    end
end
end

function p_fit_out = refine_AChKernel_only_joint(p_in, NE, ACh, CBV, ...
    k_NE, k_ACh, filtp, trimf, padK, opts, idx, lb, ub)
% Post-sequential joint refinement of ACh kernel ONLY (NE & NE-NL fixed)
fprintf('Refining ACh kernel only (freeing 4 parameters)...\n');

nP = numel(p_in);
free_mask = false(1, nP);
free_mask(idx.ACh) = true;  % only ACh kernel

lb_free = lb(free_mask);
ub_free = ub(free_mask);
p0_free = p_in(free_mask);

obj = @(p_free) obj_refine_AChkernel(p_free, p_in, free_mask, NE, ACh, CBV, ...
    k_NE, k_ACh, filtp, trimf, padK, opts, idx);

optz_refine = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',1000, ...
    'MaxFunctionEvaluations',1e5, 'OptimalityTolerance',1e-7, ...
    'StepTolerance',1e-9);

p_free_fit = fmincon(obj, p0_free, [], [], [], [], lb_free, ub_free, [], optz_refine);
p_fit_out = p_in; p_fit_out(free_mask) = p_free_fit;
fprintf('ACh kernel-only refinement done.\n');
end

function J = obj_refine_AChkernel(p_free, p_fixed, free_mask, NE, ACh, CBV, ...
    k_NE, k_ACh, filtp, trimf, padK, opts, idx)
p_full = p_fixed; p_full(free_mask) = p_free;
[~, pred_nl] = predict_full(p_full, NE, ACh, k_NE, k_ACh, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function n_full = compute_nfull(idxFull)
n_full = 0; F = fieldnames(idxFull);
for k = 1:numel(F)
    f = F{k}; if ~isempty(idxFull.(f)), n_full = max(n_full, max(idxFull.(f))); end
end
end

function v = get_opt(s, field, dflt)
if isfield(s, field) && ~isempty(s.(field)), v = s.(field); else, v = dflt; end
end
