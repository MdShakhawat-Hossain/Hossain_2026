%% ============================================================
%  CBV model with NE + ACh + CaMK
%  - NE NL: 'hill' (positive-only) or 'bilateral_hill' (pos/neg), or 'inverse'|'logistic'
%  - ACh: linear (kernel only)
%  - CaMK NL: 'hill_neg' (learn gamma & thr; triggers when raw CaMK<0) or 'softsat'
%  - Fit modes: 'joint' | 'sequential' (CaMK -> ACh -> NE)
%  - Optional post-sequential refinement: refine ONLY CaMK kernel (NE/ACh & CaMK-NL fixed)
%  - Plots: kernels, training fit, NL curves
%  - Tests: sleep (testData.mat), whisker (WhiskData.mat), movement (MovementData.mat)
% ============================================================
clear; close all; clc;

%% ---------------- Options ----------------
opts.fit_mode               = 'joint';   % 'joint' | 'sequential'

% --- NE nonlinearity ---
opts.use_NE_NL              = true;            % NE nonlinearity on/off
opts.NE_NL_shape            = 'bilateral_hill';% 'hill'|'bilateral_hill'|'inverse'|'logistic'
opts.optimize_NE_threshold  = true;            % learn thrNE if true
opts.NE_thresh_fixed        = 2.0;             % used if optimize_NE_threshold=false

% --- ACh (linear only) ---
opts.use_ACh                = true;            % include ACh linear component

% --- CaMK nonlinearity ---
opts.use_CaMK_NL            = true;            % enable CaMK NL
opts.CaMK_NL_shape          = 'hill_neg';      % 'hill_neg' | 'softsat'

% Learned CaMK negative-side Hill params
opts.optimize_CaMK_threshold = true;           % learn thrCa_neg if true
opts.CaMK_thresh_fixed       = 2.0;            % used if optimize_CaMK_threshold=false
opts.CaMK_thr_neg0   = 2.5;   opts.lb_CaMK_thr_neg   = 0.05;  opts.ub_CaMK_thr_neg   = 10.0;
opts.CaMK_gamma_neg0 = 1.5;   opts.lb_CaMK_gamma_neg = 0.0;   opts.ub_CaMK_gamma_neg = 10.0;

% Legacy CaMK softsat
opts.deltaCa0        = 0.2;   opts.lb_deltaCa        = 1e-3;  opts.ub_deltaCa        = 5.0;

% --- Post-sequential refinement (only CaMK kernel) ---
opts.enable_joint_refine_after_sequential = true;

% --- sampling / kernels / smoothing ---
opts.fs             = 30;      % Hz
opts.kernel_len     = 10;      % seconds
opts.mask_smooth_len= 1;       % legacy

%% ---------------- Load training data ----------------
if ~isfile('modelData.mat'), error('modelData.mat not found.'); end
load('modelData.mat','modelData');

fs = opts.fs;
time_segment = ((0*fs)+1):(13*fs);

NE    = modelData.train_NE(time_segment);         NE = NE(:);
CaMK  = modelData.train_CaMk(time_segment);       CaMK = CaMK(:);
CBV   = modelData.train_CBV(time_segment);        CBV = CBV(:);
CI95  = modelData.train_CBV_CI95(time_segment);   CI95 = CI95(:);

if opts.use_ACh
    if isfield(modelData,'train_ACh')
        ACh = modelData.train_ACh(time_segment);  ACh = ACh(:);
    else
        warning('train_ACh not found in modelData; using zeros.');
        ACh = zeros(size(NE));
    end
else
    ACh = zeros(size(NE));
end

t = (1:numel(CBV))/fs - 1;

%% ---------------- Colors ----------------
COL_NE   = [0 0.7 0.0];
COL_ACh  = [0.1 0.6 0.9];
COL_CaMK = [0.6 0.2 0.8];
COL_CBV  = [1 0 0];
COL_LIN  = [0.4 0.4 0.4];
COL_PRED = [0 0 0];

%% ---------------- Kernels & helpers ----------------
t_kernel = (0:1/fs:opts.kernel_len).';
padK     = 5*fs;  % symmetric padding for filtering

gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t./b)) ./ (b.^a .* gamma(a));

% Kernels: [amp, shape(a), scale(b), delay]
k_NE   = @(p) -p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3)); % enforce NE negative sign
k_ACh  = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3)); % ACh sign free via amp bounds
k_CaMK = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3)); % CaMK positive amp by bounds

% Filtering utilities
filtp = @(h,x,pN) filter(h,1,sympad(x,pN));
trimf = @(y,pN) y(pN+1:end-pN);

%% ---------------- Initial params & bounds ----------------
% [amp, shape, scale, delay]
p0_NE   = [0.005, 3.0, 0.6, 0.10];
p0_ACh  = [0.003, 2.5, 0.5, 0.05];
p0_CaMK = [0.004, 3.0, 0.40, 0.05];   % slightly slower init to avoid "instant" rise

% Bounds (make ACh amp sign-flexible; tighten CaMK rise to be finite)
lb_NE   = [1e-6,  1.01, 0.05, 1/opts.fs];  ub_NE   = [5, 10, 5, 2];
lb_ACh  = [1e-6,  1.01, 0.05, 1/opts.fs];  ub_ACh  = [5, 10, 5, 2];  % amp can be +/- 
lb_CaMK = [1e-6,  2.50, 0.10, 1/opts.fs];  ub_CaMK = [5, 15,10, 3];

% NE NL init/bounds
NE_lin0 = trimf(filtp(k_NE(p0_NE), NE, padK), padK);
gammaNE0     = max(0.05, 0.4*std(NE_lin0));
lb_gammaNE   = 0.0;   ub_gammaNE = 5.0;
lb_thr = 0.1; ub_thr = 5.0; thr0 = opts.NE_thresh_fixed;

% Build full parameter vector and indices
[param0, lb, ub, idx] = make_param_space(opts, ...
    p0_NE, p0_ACh, p0_CaMK, lb_NE, ub_NE, lb_ACh, ub_ACh, lb_CaMK, ub_CaMK, ...
    gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);

%% ---------------- Optimizer options ----------------
optz = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5, 'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

%% ---------------- Fit ----------------
fprintf('\n--- %s fit: kernels %s %s ---\n', upper(opts.fit_mode), ...
    tern(opts.use_NE_NL,'+ NE-NL',''), tern(opts.use_CaMK_NL,'+ CaMK-NL',''));

switch lower(opts.fit_mode)
    case 'joint'
        obj = @(p) objective_full(p, NE, ACh, CaMK, CBV, k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx);
        p_fit = fmincon(obj, param0, [], [], [], [], lb, ub, [], optz);

    case 'sequential'
        % Step 1: fit CaMK (incl. NL) to CBV
        [p0_Ca_ext, lb_Ca_ext, ub_Ca_ext] = pack_CaMK_only_vectors(p0_CaMK, lb_CaMK, ub_CaMK, opts);
        objC = @(pC) objective_CaMK_only(pC, CaMK, CBV, k_CaMK, filtp, trimf, padK, opts);
        p_fitC = fmincon(objC, p0_Ca_ext, [], [], [], [], lb_Ca_ext, ub_Ca_ext, [], optz);
        [~, CaMK_nl_step] = predict_CaMK_only(p_fitC, CaMK, k_CaMK, filtp, trimf, padK, opts);
        resid1 = CBV - CaMK_nl_step;

        % Step 2: fit ACh (linear) to residual
        objA  = @(pA) objective_ACh_only(pA, ACh, resid1, k_ACh, filtp, trimf, padK);
        p_fitA = fmincon(objA, p0_ACh, [], [], [], [], lb_ACh, ub_ACh, [], optz);
        ACh_lin_step = trimf(filtp(k_ACh(p_fitA), ACh, padK), padK);
        resid2 = resid1 - ACh_lin_step;

        % Step 3: fit NE (+ NE NL) to residual
        [paramNE0, lbNE, ubNE, idxNE] = make_param_space_NE_only(opts, ...
            p0_NE, lb_NE, ub_NE, gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);
        objNE = @(pNEpart) objective_NE_only(pNEpart, resid2, NE, k_NE, filtp, trimf, padK, opts, idxNE);
        p_fitNE = fmincon(objNE, paramNE0, [], [], [], [], lbNE, ubNE, [], optz);

        % Merge to full parameter vector
        p_fit = merge_NE_ACh_with_CaMK(p_fitNE, p_fitA, p_fitC, opts, idx);

        % Optional: post-sequential refinement of CaMK kernel only
        if opts.enable_joint_refine_after_sequential
            fprintf('\n--- Refining CaMK kernel only (NE/ACh & CaMK-NL frozen) ---\n');
            p_fit = refine_CaMKKERNEL_only_joint(p_fit, NE, ACh, CaMK, CBV, ...
                k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx, lb, ub);
        end

    otherwise
        error('Unknown fit_mode: %s', opts.fit_mode);
end

%% ---------------- Predictions & components (train) ----------------
[pred_lin, pred_nl, parts, thrNE] = predict_full(p_fit, NE, ACh, CaMK, ...
    k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx);

NE_lin   = parts.NE_lin;   ACh_lin = parts.ACh_lin;   CaMK_lin = parts.CaMK_lin;
NE_nl    = parts.NE_nl;    ACh_nl  = parts.ACh_nl;    CaMK_nl  = parts.CaMK_nl;
hNE      = parts.hNE;      hA      = parts.hA;        hC       = parts.hC;

r_lin = corr(CBV, pred_lin, 'rows','complete');
r_nl  = corr(CBV, pred_nl,  'rows','complete');

%% ---------------- Print learned parameters ----------------
fprintf('\n==== MODEL SUMMARY ====\n');
fprintf('Fit mode                 : %s\n', opts.fit_mode);
fprintf('use_NE_NL                : %d\n', opts.use_NE_NL);
fprintf('use_CaMK_NL              : %d\n', opts.use_CaMK_NL);
fprintf('NE   kernel: amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.NE));
fprintf('ACh  kernel: amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.ACh));
fprintf('CaMK kernel: amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.CaMK));

switch lower(opts.NE_NL_shape)
    case {'hill','inverse','logistic'}
        if opts.use_NE_NL
            fprintf('NE gamma (slope)         : %.4f\n', p_fit(idx.gammaNE));
            if opts.optimize_NE_threshold
                fprintf('NE threshold (on raw NE) : %.4f\n', p_fit(idx.thrNE));
            else
                fprintf('NE threshold (on raw NE) : %.4f (fixed)\n', opts.NE_thresh_fixed);
            end
        end
    case 'bilateral_hill'
        if opts.use_NE_NL
            fprintf('NE pos  thr=%.4f, gamma=%.4f\n', p_fit(idx.thrNE_pos), p_fit(idx.gammaNE_pos));
            fprintf('NE neg  thr=%.4f, gamma=%.4f\n', p_fit(idx.thrNE_neg), p_fit(idx.gammaNE_neg));
        end
end

if opts.use_CaMK_NL
    switch lower(opts.CaMK_NL_shape)
        case 'hill_neg'
            thrCa = tern(isfield(idx,'thrCa_neg') && ~isempty(idx.thrCa_neg), p_fit(idx.thrCa_neg), opts.CaMK_thresh_fixed);
            fprintf('CaMK neg-Hill: thr=%.4f, gamma=%.4f\n', thrCa, p_fit(idx.gammaCa_neg));
        case 'softsat'
            fprintf('CaMK softsat delta=%.4f\n', p_fit(idx.deltaCa));
    end
end
fprintf('Training r_lin=%.3f | r_nl=%.3f\n', r_lin, r_nl);
fprintf('Total free parameters    : %d\n', numel(p_fit));

%% --- Visualize NE nonlinearity ---
if opts.use_NE_NL
    figure('Name','NE Nonlinearity','NumberTitle','off');
    NE_vals = linspace(min(NE), max(NE), 400).';
    switch lower(opts.NE_NL_shape)
        case 'hill'
            gammaNE = p_fit(idx.gammaNE);
            thrNEv  = tern(opts.optimize_NE_threshold, p_fit(idx.thrNE), opts.NE_thresh_fixed);
            NE_pos  = max(NE_vals,0);
            scale   = 1 ./ (1 + (NE_pos ./ max(thrNEv,1e-6)).^gammaNE);
            ttl = sprintf('Hill: thr=%.2f, gamma=%.2f', thrNEv, gammaNE);
        case 'bilateral_hill'
            gamma_pos = p_fit(idx.gammaNE_pos); thr_pos = p_fit(idx.thrNE_pos);
            gamma_neg = p_fit(idx.gammaNE_neg); thr_neg = p_fit(idx.thrNE_neg);
            NE_pos  = max(NE_vals,0);
            NE_negm = max(-NE_vals,0);
            scale_pos = 1 ./ (1 + (NE_pos ./ max(thr_pos,1e-6)).^gamma_pos);
            scale_neg = 1 ./ (1 + (NE_negm ./ max(thr_neg,1e-6)).^gamma_neg);
            scale = ones(size(NE_vals));
            posix = NE_vals >= 0;
            scale(posix)  = scale_pos(posix);
            scale(~posix) = scale_neg(~posix);
            ttl = sprintf('Bilateral Hill: thr+ %.2f (\\gamma=%.2f), thr- %.2f (\\gamma=%.2f)', thr_pos, gamma_pos, thr_neg, gamma_neg);
        case 'inverse'
            gammaNE = p_fit(idx.gammaNE);
            thrNEv  = tern(opts.optimize_NE_threshold, p_fit(idx.thrNE), opts.NE_thresh_fixed);
            comp = max(NE_vals - thrNEv, 0);
            scale = 1 ./ (1 + gammaNE .* comp);
            ttl = sprintf('Inverse: thr=%.2f, gamma=%.2f', thrNEv, gammaNE);
        case 'logistic'
            gammaNE = p_fit(idx.gammaNE);
            thrNEv  = tern(opts.optimize_NE_threshold, p_fit(idx.thrNE), opts.NE_thresh_fixed);
            scale   = 1 ./ (1 + exp(gammaNE * (NE_vals - thrNEv)));
            ttl = sprintf('Logistic: thr=%.2f, gamma=%.2f', thrNEv, gammaNE);
        otherwise
            error('Unknown opts.NE_NL_shape');
    end
    plot(NE_vals, scale, 'k', 'LineWidth',2);
    xlabel('Raw NE (a.u.)'); ylabel('Gain scaling'); title(ttl);
    grid on; axis square;
end

%% --- Visualize CaMK negative-side NL (if used) ---
if opts.use_CaMK_NL && strcmpi(opts.CaMK_NL_shape,'hill_neg')
    figure('Name','CaMK Negative-side Nonlinearity','NumberTitle','off');
    Ca_vals = linspace(min(CaMK), max(CaMK), 400).';
    gammaN  = p_fit(idx.gammaCa_neg);
    thrN    = tern(isfield(idx,'thrCa_neg') && ~isempty(idx.thrCa_neg), p_fit(idx.thrCa_neg), opts.CaMK_thresh_fixed);
    negmag  = max(-Ca_vals,0);
    scaleN  = 1 ./ (1 + (negmag ./ max(thrN,1e-6)).^gammaN);
    plot(Ca_vals, scaleN, 'k', 'LineWidth', 2);
    xlabel('Raw CaMK (a.u.)'); ylabel('Gain scaling');
    title(sprintf('CaMK hill-neg: thr=%.2f, gamma=%.2f', thrN, gammaN));
    grid on; axis square;
end

%% ---------------- Plots ----------------
% Kernels
figure('Name','Kernels','NumberTitle','off');
plot(t_kernel, hNE,'-','Color',COL_NE,'LineWidth',2); hold on;
plot(t_kernel, hA, '-', 'Color',COL_ACh,'LineWidth',2);
plot(t_kernel, hC, '-', 'Color',COL_CaMK,'LineWidth',2);
xlabel('Lag (s)'); ylabel('Kernel amplitude'); grid on; axis square;
legend('NE','ACh','CaMK','Location','northeast'); title('Fitted kernels');

% Training fit
figure('Name','Training Fit','NumberTitle','off');
fill([t fliplr(t)],[CBV+CI95; flipud(CBV-CI95)]',COL_CBV,'EdgeColor','none','FaceAlpha',0.25); hold on;
plot(t, CBV,      '-', 'Color',COL_CBV, 'LineWidth',1.5);
plot(t, pred_lin, '--', 'Color',COL_LIN, 'LineWidth',1.2);
plot(t, pred_nl,  '-',  'Color',COL_PRED,'LineWidth',1.5);
plot(t, NE_nl,    '-',  'Color',COL_NE,  'LineWidth',1.0);
plot(t, ACh_lin,  '-',  'Color',COL_ACh, 'LineWidth',1.0);
plot(t, CaMK_nl,  '-',  'Color',COL_CaMK,'LineWidth',1.0);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
title(sprintf('Training (%s): r_{lin}=%.2f, r_{nl}=%.2f', opts.fit_mode, r_lin, r_nl));
legend('CBV 95% CI','CBV','Pred Linear','Pred Nonlinear','NE comp','ACh comp','CaMK comp','Location','best');
grid on; axis square; xlim([t(1) t(end)]);

%% ---------------- Sleep transitions test ----------------
if isfile('testData.mat')
    load('testData.mat','testData');
    trans_types = fieldnames(testData);
    figure('Name','Sleep Transitions','NumberTitle','off');
    for i = 1:min(numel(trans_types),4)
        trans = trans_types{i};
        NE_t   = testData.(trans).NE(:);
        CaMK_t = testData.(trans).CaMK(:);
        CBV_t  = testData.(trans).CBV(:);
        CI95_t = testData.(trans).CBV_CI95(:);
        if isfield(testData.(trans),'ACh')
            ACh_t = testData.(trans).ACh(:);
        else
            ACh_t = zeros(size(NE_t));
        end
        t_test = (1:numel(CBV_t))/fs - 30;

        [CBV_lin_t, CBV_nl_t, parts_t] = predict_full(p_fit, NE_t, ACh_t, CaMK_t, ...
            k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx);

        r_lin_t = corr(CBV_t, CBV_lin_t,'rows','complete');
        r_nl_t  = corr(CBV_t, CBV_nl_t, 'rows','complete');

        subplot(2,2,i);
        fill([t_test fliplr(t_test)], [CBV_t+CI95_t; flipud(CBV_t-CI95_t)]', ...
             COL_CBV, 'EdgeColor','none','FaceAlpha',0.25, 'HandleVisibility','off'); hold on;
        plot(t_test, CBV_t,     '-', 'Color',COL_CBV, 'LineWidth',1.4);
        plot(t_test, CBV_lin_t, '--','Color',COL_LIN, 'LineWidth',1.2);
        plot(t_test, CBV_nl_t,  '-', 'Color',COL_PRED,'LineWidth',1.5);
        plot(t_test, parts_t.NE_nl,   '-', 'Color',COL_NE,   'LineWidth',1.0);
        plot(t_test, parts_t.ACh_lin, '-', 'Color',COL_ACh,  'LineWidth',1.0);
        plot(t_test, parts_t.CaMK_nl, '-', 'Color',COL_CaMK, 'LineWidth',1.0);
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
        title(sprintf('%s: r_{lin}=%.2f | r_{nl}=%.2f', trans, r_lin_t, r_nl_t));
        if i==1
            legend('CBV','Pred Linear','Pred Nonlinear','NE comp','ACh comp','CaMK comp','Location','best'); legend boxoff;
        end
    end
end

%% ---------------- Whisker test ----------------
if isfile('WhiskData.mat')
    load('WhiskData.mat','WhiskData');
    fprintf('\n--- Whisker test ---\n');

    whisk_NE   = WhiskData.Whisk_NE(:);
    whisk_ACh  = WhiskData.Whisk_ACh(:);
    whisk_CaMK = WhiskData.Whisk_CaMk(:);
    whisk_CBV  = WhiskData.Whisk_CBV(:);
    whisk_CI95 = WhiskData.Whisk_CBV_CI95(:);
    t_whisk = (1:numel(whisk_CBV)) / fs - 5;

    [pred_lin_w, pred_nl_w, parts_w] = predict_full(p_fit, whisk_NE, whisk_ACh, whisk_CaMK, ...
        k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx);

    r_lin_w = corr(whisk_CBV, pred_lin_w,'rows','complete');
    r_nl_w  = corr(whisk_CBV, pred_nl_w, 'rows','complete');

    figure('Name','Whisker Test','NumberTitle','off');
    fill([t_whisk fliplr(t_whisk)], ...
         [whisk_CBV+whisk_CI95; flipud(whisk_CBV-whisk_CI95)]', ...
         COL_CBV,'EdgeColor','none','FaceAlpha',0.25); hold on;
    plot(t_whisk, whisk_CBV,   '-',  'Color',COL_CBV, 'LineWidth',1.4);
    plot(t_whisk, pred_lin_w,  '--', 'Color',COL_LIN, 'LineWidth',1.2);
    plot(t_whisk, pred_nl_w,   '-',  'Color',COL_PRED,'LineWidth',1.5);
    plot(t_whisk, parts_w.NE_nl,   '-', 'Color',COL_NE,   'LineWidth',1.0);
    plot(t_whisk, parts_w.ACh_lin, '-', 'Color',COL_ACh,  'LineWidth',1.0);
    plot(t_whisk, parts_w.CaMK_nl, '-', 'Color',COL_CaMK, 'LineWidth',1.0);
    xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
    title(sprintf('Whisker: r_{lin}=%.2f | r_{nl}=%.2f', r_lin_w, r_nl_w));
    legend('CBV 95% CI','CBV','Pred Linear','Pred Nonlinear','NE comp','ACh comp','CaMK comp','Location','best');
end

%% ---------------- Movement test ----------------
if isfile('MovementData.mat')
    load('MovementData.mat','MovementData');
    fprintf('\n--- Movement test ---\n');

    move_NE   = MovementData.Movement_NE(:);
    move_ACh  = MovementData.Movement_ACh(:);
    move_CaMK = MovementData.Movement_CaMk(:);
    move_CBV  = MovementData.Movement_CBV(:);
    move_CI95 = MovementData.Movement_CBV_CI95(:);
    t_move = (1:numel(move_CBV)) / fs - 5;

    [pred_lin_m, pred_nl_m, parts_m] = predict_full(p_fit, move_NE, move_ACh, move_CaMK, ...
        k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx);

    r_lin_m = corr(move_CBV, pred_lin_m,'rows','complete');
    r_nl_m  = corr(move_CBV, pred_nl_m, 'rows','complete');

    figure('Name','Movement Test','NumberTitle','off');
    fill([t_move fliplr(t_move)], ...
         [move_CBV+move_CI95; flipud(move_CBV-move_CI95)]', ...
         COL_CBV,'EdgeColor','none','FaceAlpha',0.25); hold on;
    plot(t_move, move_CBV,   '-',  'Color',COL_CBV, 'LineWidth',1.4);
    plot(t_move, pred_lin_m, '--', 'Color',COL_LIN, 'LineWidth',1.2);
    plot(t_move, pred_nl_m,  '-',  'Color',COL_PRED,'LineWidth',1.5);
    plot(t_move, parts_m.NE_nl,   '-', 'Color',COL_NE,   'LineWidth',1.0);
    plot(t_move, parts_m.ACh_lin, '-', 'Color',COL_ACh,  'LineWidth',1.0);
    plot(t_move, parts_m.CaMK_nl, '-', 'Color',COL_CaMK, 'LineWidth',1.0);
    xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
    title(sprintf('Movement: r_{lin}=%.2f | r_{nl}=%.2f', r_lin_m, r_nl_m));
    legend('CBV 95% CI','CBV','Pred Linear','Pred Nonlinear','NE comp','ACh comp','CaMK comp','Location','best');
end

%% ============================================================
%  Helper functions
% ============================================================
function [p0, lb, ub, idx] = make_param_space(opts, ...
    p0_NE, p0_ACh, p0_Ca, lb_NE, ub_NE, lb_ACh, ub_ACh, lb_Ca, ub_Ca, ...
    gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr)
% Assemble parameter vector and bounds; record indices in idx.*
vec = []; L = []; U = []; idx = struct();

% NE kernel (4)
idx.NE = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_NE];  L = [L, lb_NE];  U = [U, ub_NE];
% ACh kernel (4)
idx.ACh = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_ACh]; L = [L, lb_ACh]; U = [U, ub_ACh];
% CaMK kernel (4)
idx.CaMK = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_Ca];  L = [L, lb_Ca];  U = [U, ub_Ca];

% NE NL parameters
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
            % positive side
            idx.gammaNE_pos = numel(vec)+1; vec = [vec, 1.5]; L = [L, 0.0];  U = [U, 10.0];
            idx.thrNE_pos   = numel(vec)+1; vec = [vec, 2.0]; L = [L, 0.05]; U = [U, 10.0];
            % negative side
            idx.gammaNE_neg = numel(vec)+1; vec = [vec, 2.0]; L = [L, 0.0];  U = [U, 10.0];
            idx.thrNE_neg   = numel(vec)+1; vec = [vec, 3.0]; L = [L, 0.05]; U = [U, 10.0];
        else
            idx.gammaNE_pos = []; idx.thrNE_pos = []; idx.gammaNE_neg = []; idx.thrNE_neg = [];
        end

    otherwise
        error('Unknown opts.NE_NL_shape: %s', opts.NE_NL_shape);
end

% CaMK NL parameters
if opts.use_CaMK_NL
    switch lower(opts.CaMK_NL_shape)
        case 'hill_neg'
            idx.gammaCa_neg = numel(vec)+1; vec = [vec, opts.CaMK_gamma_neg0];
            L = [L, opts.lb_CaMK_gamma_neg]; U = [U, opts.ub_CaMK_gamma_neg];
            if opts.optimize_CaMK_threshold
                idx.thrCa_neg = numel(vec)+1; vec = [vec, opts.CaMK_thr_neg0];
                L = [L, opts.lb_CaMK_thr_neg]; U = [U, opts.ub_CaMK_thr_neg];
            else
                idx.thrCa_neg = [];
            end
            idx.deltaCa = []; % not used in hill_neg mode
        case 'softsat'
            idx.deltaCa = numel(vec)+1; vec = [vec, opts.deltaCa0];
            L = [L, opts.lb_deltaCa]; U = [U, opts.ub_deltaCa];
            idx.gammaCa_neg = []; idx.thrCa_neg = [];
        otherwise
            error('Unknown opts.CaMK_NL_shape: %s', opts.CaMK_NL_shape);
    end
else
    idx.gammaCa_neg = []; idx.thrCa_neg = []; idx.deltaCa = [];
end

p0 = vec; lb = L; ub = U;
end

function [p0_NE, lb_NE, ub_NE, idxNE] = make_param_space_NE_only(opts, ...
    p0_NE_full, lb_NE_full, ub_NE_full, gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr)
% For sequential step 3: only NE kernel (+ optional NE NL) are optimized.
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
        if opts.use_NE_NL
            idxNE.gammaNE_pos = numel(vec)+1; vec=[vec, 1.5]; L=[L, 0.0];  U=[U, 10.0];
            idxNE.thrNE_pos   = numel(vec)+1; vec=[vec, 2.0]; L=[L, 0.05]; U=[U, 10.0];
            idxNE.gammaNE_neg = numel(vec)+1; vec=[vec, 2.0]; L=[L, 0.0];  U=[U, 10.0];
            idxNE.thrNE_neg   = numel(vec)+1; vec=[vec, 3.0]; L=[L, 0.05]; U=[U, 10.0];
        else
            idxNE.gammaNE_pos = []; idxNE.thrNE_pos = []; idxNE.gammaNE_neg = []; idxNE.thrNE_neg = [];
        end
    otherwise
        error('Unknown opts.NE_NL_shape: %s', opts.NE_NL_shape);
end
p0_NE = vec; lb_NE = L; ub_NE = U;
end

function [p0_Ca_ext, lb_Ca_ext, ub_Ca_ext] = pack_CaMK_only_vectors(p0_CaMK, lb_CaMK, ub_CaMK, opts)
% Extend CaMK vectors for CaMK-only optimization to include NL parameters
switch lower(opts.CaMK_NL_shape)
    case 'hill_neg'
        if opts.use_CaMK_NL
            if opts.optimize_CaMK_threshold
                p0_Ca_ext = [p0_CaMK, opts.CaMK_gamma_neg0, opts.CaMK_thr_neg0];
                lb_Ca_ext = [lb_CaMK, opts.lb_CaMK_gamma_neg, opts.lb_CaMK_thr_neg];
                ub_Ca_ext = [ub_CaMK, opts.ub_CaMK_gamma_neg, opts.ub_CaMK_thr_neg];
            else
                p0_Ca_ext = [p0_CaMK, opts.CaMK_gamma_neg0];
                lb_Ca_ext = [lb_CaMK, opts.lb_CaMK_gamma_neg];
                ub_Ca_ext = [ub_CaMK, opts.ub_CaMK_gamma_neg];
            end
        else
            p0_Ca_ext = p0_CaMK; lb_Ca_ext = lb_CaMK; ub_Ca_ext = ub_CaMK;
        end
    case 'softsat'
        if opts.use_CaMK_NL
            p0_Ca_ext = [p0_CaMK, opts.deltaCa0];
            lb_Ca_ext = [lb_CaMK, opts.lb_deltaCa];
            ub_Ca_ext = [ub_CaMK, opts.ub_deltaCa];
        else
            p0_Ca_ext = p0_CaMK; lb_Ca_ext = lb_CaMK; ub_Ca_ext = ub_CaMK;
        end
    otherwise
        p0_Ca_ext = p0_CaMK; lb_Ca_ext = lb_CaMK; ub_Ca_ext = ub_CaMK;
end
end

function J = objective_CaMK_only(pC, CaMK, CBV, k_CaMK, filtp, trimf, padK, opts)
% Fit CaMK (with its NL) directly to CBV (L2)
[~, CaMK_nl] = predict_CaMK_only(pC, CaMK, k_CaMK, filtp, trimf, padK, opts);
res = CaMK_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_ACh_only(pA, ACh, resid, k_ACh, filtp, trimf, padK)
% Fit ACh kernel (linear) to residual
ACh_lin = trimf(filtp(k_ACh(pA), ACh, padK), padK);
res = ACh_lin - resid;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_NE_only(pNEpart, resid, NE, k_NE, filtp, trimf, padK, opts, idxNE)
% Fit NE (+NE NL) to residual
[~, pred_nl] = predict_NE_only(pNEpart, NE, k_NE, filtp, trimf, padK, opts, idxNE);
res = pred_nl - resid;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_full(p, NE, ACh, CaMK, CBV, k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx)
[~, pred_nl] = predict_full(p, NE, ACh, CaMK, k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function [pred_lin, pred_nl, parts, thrNE] = predict_full(p, NE, ACh, CaMK, k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx)
% Compute linear and nonlinear CBV predictions for NE, ACh, CaMK

% --- Unpack kernels ---
pNE = p(idx.NE);   hNE = k_NE(pNE);
pA  = p(idx.ACh);  hA  = k_ACh(pA);
pC  = p(idx.CaMK); hC  = k_CaMK(pC);

% --- Linear convs ---
NE_lin   = trimf(filtp(hNE, NE,   padK), padK);
ACh_lin  = trimf(filtp(hA,  ACh,  padK), padK);
CaMK_lin = trimf(filtp(hC,  CaMK, padK), padK);

% --- Nonlinearities ---
NE_nl   = NE_lin;
ACh_nl  = ACh_lin;  % linear
CaMK_nl = CaMK_lin;

% NE NL
thrNE = NaN;
if opts.use_NE_NL
    NE_raw = NE(:);
    switch lower(opts.NE_NL_shape)
        case 'inverse'
            gammaNE = p(idx.gammaNE);
            thrNE   = tern(opts.optimize_NE_threshold, p(idx.thrNE), opts.NE_thresh_fixed);
            comp    = max(NE_raw - thrNE, 0);
            scale   = 1 ./ (1 + gammaNE .* comp);
        case 'hill'
            gammaNE = p(idx.gammaNE);
            thrNE   = tern(opts.optimize_NE_threshold, p(idx.thrNE), opts.NE_thresh_fixed);
            NE_pos  = max(NE_raw, 0);
            scale   = 1 ./ (1 + (NE_pos ./ max(thrNE,1e-6)).^gammaNE);
        case 'logistic'
            gammaNE = p(idx.gammaNE);
            thrNE   = tern(opts.optimize_NE_threshold, p(idx.thrNE), opts.NE_thresh_fixed);
            scale   = 1 ./ (1 + exp(gammaNE * (NE_raw - thrNE)));
        case 'bilateral_hill'
            gamma_pos = p(idx.gammaNE_pos); thr_pos = p(idx.thrNE_pos);
            gamma_neg = p(idx.gammaNE_neg); thr_neg = p(idx.thrNE_neg);
            NE_pos  = max(NE_raw,0);
            NE_negm = max(-NE_raw,0);
            scale_pos = 1 ./ (1 + (NE_pos ./ max(thr_pos,1e-6)).^gamma_pos);
            scale_neg = 1 ./ (1 + (NE_negm ./ max(thr_neg,1e-6)).^gamma_neg);
            scale = ones(size(NE_raw));
            posix = NE_raw >= 0;
            scale(posix)  = scale_pos(posix);
            scale(~posix) = scale_neg(~posix);
        otherwise
            error('Unknown opts.NE_NL_shape: %s', opts.NE_NL_shape);
    end
    NE_nl = NE_lin .* scale;
end

% CaMK NL
if opts.use_CaMK_NL
    switch lower(opts.CaMK_NL_shape)
        case 'hill_neg'
            Ca_raw   = CaMK(:);
            gammaNeg = p(idx.gammaCa_neg);
            if isfield(idx,'thrCa_neg') && ~isempty(idx.thrCa_neg)
                thrNeg = p(idx.thrCa_neg);
            else
                thrNeg = opts.CaMK_thresh_fixed;
            end
            negmag   = max(-Ca_raw,0);
            scaleNeg = 1 ./ (1 + (negmag ./ max(thrNeg,1e-6)).^gammaNeg);
            scale = ones(size(Ca_raw));
            mask  = (Ca_raw < 0);
            scale(mask) = scaleNeg(mask);
            CaMK_nl = CaMK_lin .* scale;
        case 'softsat'
            deltaCa = p(idx.deltaCa);
            neg = CaMK_lin < 0;
            if any(neg)
                CaMK_nl(neg) = -deltaCa .* tanh( (-CaMK_lin(neg)) / max(deltaCa,1e-6) );
            end
        otherwise
            error('Unknown opts.CaMK_NL_shape: %s', opts.CaMK_NL_shape);
    end
end

% --- Combine ---
pred_lin = NE_lin + ACh_lin + CaMK_lin;
pred_nl  = NE_nl  + ACh_nl  + CaMK_nl;

% --- Parts ---
parts = struct('NE_lin',NE_lin,'ACh_lin',ACh_lin,'CaMK_lin',CaMK_lin,...
               'NE_nl',NE_nl,'ACh_nl',ACh_nl,'CaMK_nl',CaMK_nl,...
               'hNE',hNE,'hA',hA,'hC',hC);
end

function [NE_lin, NE_nl] = predict_NE_only(pNEpart, NE, k_NE, filtp, trimf, padK, opts, idxNE)
pNE = pNEpart(idxNE.NE); hNE = k_NE(pNE);
NE_lin = trimf(filtp(hNE, NE, padK), padK);
NE_nl  = NE_lin;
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
            NE_pos  = max(NE_raw, 0);
            scale   = 1 ./ (1 + (NE_pos ./ max(thrNE,1e-6)).^gammaNE);
    end
    NE_nl = NE_lin .* scale;
end
end

function [CaMK_lin, CaMK_nl] = predict_CaMK_only(pC, CaMK, k_CaMK, filtp, trimf, padK, opts)
hC       = k_CaMK(pC(1:4));
CaMK_lin = trimf(filtp(hC, CaMK, padK), padK);
CaMK_nl  = CaMK_lin;
if opts.use_CaMK_NL
    switch lower(opts.CaMK_NL_shape)
        case 'hill_neg'
            gammaNeg = pC(5);
            if numel(pC) >= 6 && opts.optimize_CaMK_threshold
                thrNeg = pC(6);
            else
                thrNeg = opts.CaMK_thresh_fixed;
            end
            Ca_raw   = CaMK(:);
            negmag   = max(-Ca_raw,0);
            scaleNeg = 1 ./ (1 + (negmag ./ max(thrNeg,1e-6)).^gammaNeg);
            scale = ones(size(Ca_raw));
            mask  = (Ca_raw < 0);
            scale(mask) = scaleNeg(mask);
            CaMK_nl = CaMK_lin .* scale;
        case 'softsat'
            deltaCa = pC(5);
            neg = CaMK_lin < 0;
            if any(neg)
                CaMK_nl(neg) = -deltaCa .* tanh( (-CaMK_lin(neg)) / max(deltaCa,1e-6) );
            end
    end
end
end

function p_full = merge_NE_ACh_with_CaMK(pNEpart, pA, pC_ext, opts, idxFull)
% Build full parameter vector from NE-only piece, ACh kernel, and CaMK (kernel+NL)
n_full = compute_nfull(idxFull);
p_full = zeros(1, n_full);

% CaMK kernel
p_full(idxFull.CaMK) = pC_ext(1:4);
% CaMK NL params
if opts.use_CaMK_NL
    switch lower(opts.CaMK_NL_shape)
        case 'hill_neg'
            if isfield(idxFull,'gammaCa_neg') && ~isempty(idxFull.gammaCa_neg)
                p_full(idxFull.gammaCa_neg) = pC_ext(5);
            end
            if isfield(idxFull,'thrCa_neg') && ~isempty(idxFull.thrCa_neg) && numel(pC_ext) >= 6 && opts.optimize_CaMK_threshold
                p_full(idxFull.thrCa_neg) = pC_ext(6);
            end
        case 'softsat'
            if isfield(idxFull,'deltaCa') && ~isempty(idxFull.deltaCa)
                p_full(idxFull.deltaCa) = pC_ext(5);
            end
    end
end

% ACh kernel
p_full(idxFull.ACh) = pA;

% NE kernel
[~, ~, ~, idxNEonly] = make_param_space_NE_only(opts, zeros(1,4), zeros(1,4), zeros(1,4), 0,0,0, 0,0,0);
p_full(idxFull.NE) = pNEpart(idxNEonly.NE);
% NE NL params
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

function n_full = compute_nfull(idxFull)
n_full = 0; F = fieldnames(idxFull);
for k = 1:numel(F)
    f = F{k}; if ~isempty(idxFull.(f)), n_full = max(n_full, max(idxFull.(f))); end
end
end

function p_fit_out = refine_CaMKKERNEL_only_joint(p_in, NE, ACh, CaMK, CBV, ...
    k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx, lb, ub)
% Post-sequential joint refinement of CaMK kernel ONLY
fprintf('Refining CaMK kernel only (freeing 4 parameters)...\n');
nP = numel(p_in);
free_mask = false(1, nP);
free_mask(idx.CaMK) = true;

lb_free = lb(free_mask);  ub_free = ub(free_mask);  p0_free = p_in(free_mask);
obj = @(p_free) obj_refine_CaMKkernel(p_free, p_in, free_mask, NE, ACh, CaMK, CBV, ...
    k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx);

optz_refine = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',1000, ...
    'MaxFunctionEvaluations',1e5, 'OptimalityTolerance',1e-7, ...
    'StepTolerance',1e-9);

p_free_fit = fmincon(obj, p0_free, [], [], [], [], lb_free, ub_free, [], optz_refine);
p_fit_out = p_in; p_fit_out(free_mask) = p_free_fit;
fprintf('CaMK kernel-only refinement done.\n');
end

function J = obj_refine_CaMKkernel(p_free, p_fixed, free_mask, NE, ACh, CaMK, CBV, ...
    k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx)
p_full = p_fixed; p_full(free_mask) = p_free;
[~, pred_nl] = predict_full(p_full, NE, ACh, CaMK, k_NE, k_ACh, k_CaMK, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function y = sympad(x, n)
x = x(:); if n <= 0, y = x; return; end
y = [flipud(x(1:n)); x; flipud(x(max(end-n+1,1):end))];
end

function s = tern(cond, a, b)
if cond, s = a; else, s = b; end
end
