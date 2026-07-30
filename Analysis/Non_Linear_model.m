%% ============================================================
%  CBV model with NE + CaMK (kernels) and optional NE/CaMK nonlinearities
%  - Flags: use_NE_NL, use_CaMK_NL, optimize_NE_threshold, fit_mode
%  - NE threshold is applied on RAW NE (not on NE_lin)
%  - Robust param packing/unpacking (no globals, no name conflicts)
%  - Plots: kernels, training (CBV + CI95, linear vs nonlinear, comps)
%  - Tests: sleep transitions (testData.mat), opto (optoData.mat) if present
% ============================================================
clear; close all; clc;

%% ---------------- Options ----------------
opts.fit_mode               = 'joint';   % 'joint' or 'sequential'
opts.use_NE_NL              = true;      % NE nonlinearity on/off
opts.optimize_NE_threshold  = true;      % learn thrNE or use fixed
opts.NE_thresh_fixed        = 2;       % used if optimize_NE_threshold=false
opts.use_CaMK_NL            = false;     % CaMK nonlinearity on/off (soft negative saturation)
opts.NE_NL_shape = 'hill';   % 'inverse' | 'hill' | 'logistic'

% sampling / kernels / smoothing
opts.fs             = 30;      % Hz
opts.kernel_len     = 10;      % seconds
opts.mask_smooth_len= 1;       % samples for NE mask smoothing (small box, >=1)

% CaMK NL parameter bounds (only if use_CaMK_NL=true)
opts.deltaCa0   = 0.2;  opts.lb_deltaCa = 1e-3;  opts.ub_deltaCa = 5.0;
%% ---------------- Load training data ----------------
if ~isfile('modelData.mat'), error('modelData.mat not found.'); end
load('modelData.mat','modelData');

fs = opts.fs;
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

%% ---------------- Kernels & helpers ----------------
t_kernel = (0:1/fs:opts.kernel_len).';
padK     = 5*fs;%numel(t_kernel);             % pad length for kernel convs

gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t./b)) ./ (b.^a .* gamma(a));
k_NE   = @(p) -p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));   % [amp,shape,scale,delay]
k_CaMK = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));

% generic filtering with explicit pad length
filtp = @(h,x,pN) filter(h,1,sympad(x,pN));
trimf = @(y,pN) y(pN+1:end-pN);

%% ---------------- Initial params & bounds ----------------
% kernels: [amp, shape(a), scale(b), delay]
p0_NE   = [0.005, 3.0, 0.6, 0.10];
p0_CaMK = [0.003, 2.0, 0.3, 0.10];
lb_NE   = [1e-6,  1.01,0.05,0.00];  ub_NE   = [5, 10, 5, 2];
lb_CaMK = [1e-6,  1.01,0.05,0.00];  ub_CaMK = [5, 10, 5, 2];

% NE slope init from linear NE component scale
NE_lin0 = trimf(filtp(k_NE(p0_NE), NE, padK), padK);

gammaNE0     = max(0.05, 0.4*std(NE_lin0)); %2.5;%


lb_gammaNE   = 0.0;   ub_gammaNE = 10;       % slope >= 0

% NE threshold
lb_thr = 0.1; ub_thr = 10; thr0 = opts.NE_thresh_fixed;

% Build param space (vector + indices) based on flags
[param0, lb, ub, idx] = make_param_space(opts, ...
    p0_NE, p0_CaMK, lb_NE, ub_NE, lb_CaMK, ub_CaMK, ...
    gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);

%% ---------------- Optimizer options ----------------
optz = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5, 'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

%% ---------------- Fit ----------------
fprintf('\n--- %s fit: kernels %s %s ---\n', upper(opts.fit_mode), ...
    tern(opts.use_NE_NL,'+ NE-NL',''), tern(opts.use_CaMK_NL,'+ CaMK-NL',''));

if strcmpi(opts.fit_mode,'joint')
    obj = @(p) objective_full(p, NE, CaMK, CBV, k_NE, k_CaMK, filtp, trimf, padK, opts, idx);
    p_fit = fmincon(obj, param0, [], [], [], [], lb, ub, [], optz);

else  % sequential
    % Step 1: fit CaMK to CBV
    objC = @(pC) objective_CaMK_only(pC, CaMK, CBV, k_CaMK, filtp, trimf, padK);
    p_fitC = fmincon(objC, p0_CaMK, [], [], [], [], lb_CaMK, ub_CaMK, [], optz);
    % Residual
    CaMK_lin_step = trimf(filtp(k_CaMK(p_fitC), CaMK, padK), padK);
    resid = CBV - CaMK_lin_step;

    % Step 2: fit NE (+ NE NL) to residual, with CaMK fixed
    [paramNE0, lbNE, ubNE, idxNE] = make_param_space_NE_only(opts, ...
        p0_NE, lb_NE, ub_NE, gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);
    objNE = @(pNE_part) objective_NE_only(pNE_part, p_fitC, NE, CaMK, resid, ...
        k_NE, k_CaMK, filtp, trimf, padK, opts, idxNE);
    p_fitNEpart = fmincon(objNE, paramNE0, [], [], [], [], lbNE, ubNE, [], optz);

    % Merge to full parameter vector for downstream prediction/plots
    p_fit = merge_NE_with_CaMK(p_fitNEpart, p_fitC, opts, idx);
end

%% ---------------- Predictions & components (train) ----------------
[pred_lin, pred_nl, parts, thrNE] = predict_full(p_fit, NE, CaMK, ...
    k_NE, k_CaMK, filtp, trimf, padK, opts, idx);

NE_lin   = parts.NE_lin;   CaMK_lin = parts.CaMK_lin;
NE_nl    = parts.NE_nl;    CaMK_nl  = parts.CaMK_nl;
hNE      = parts.hNE;      hC       = parts.hC;

r_lin = corr(CBV, pred_lin, 'rows','complete');
r_nl  = corr(CBV, pred_nl,  'rows','complete');
%% ---------------- Print learned parameters ----------------
fprintf('\n==== MODEL SUMMARY ====\n');
fprintf('Fit mode                 : %s\n', opts.fit_mode);
fprintf('use_NE_NL                : %d\n', opts.use_NE_NL);
fprintf('use_CaMK_NL              : %d\n', opts.use_CaMK_NL);
fprintf('optimize_NE_threshold    : %d\n', opts.optimize_NE_threshold);
% Print kernels
fprintf('NE   kernel: amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.NE));
fprintf('CaMK kernel: amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.CaMK));
% NE NL params if used
if opts.use_NE_NL
    fprintf('NE gamma (slope)         : %.4f\n', p_fit(idx.gammaNE));
    if opts.optimize_NE_threshold
        fprintf('NE threshold (on raw NE) : %.4f\n', p_fit(idx.thrNE));
    else
        fprintf('NE threshold (on raw NE) : %.4f (fixed)\n', thrNE);
    end
end
% CaMK NL param if used
if opts.use_CaMK_NL && isfield(idx,'deltaCa') && ~isempty(idx.deltaCa)
    fprintf('CaMK delta (neg sat)     : %.4f\n', p_fit(idx.deltaCa));
end
fprintf('Training r_lin=%.3f | r_nl=%.3f\n', r_lin, r_nl);
fprintf('Total free parameters    : %d\n', numel(p_fit));
%% --- Sanity check: visualize NE Hill nonlinearity ---
if opts.use_NE_NL
    figure('Name','NE Nonlinearity','NumberTitle','off');
    NE_vals = linspace(min(NE), max(NE), 300);
    gammaNE = p_fit(idx.gammaNE);
    if opts.optimize_NE_threshold
        thrNE = p_fit(idx.thrNE);
    else
        thrNE = opts.NE_thresh_fixed;
    end

    % Hill scaling (using absolute to avoid complex)
    scale_hill = 1 ./ (1 + (abs(NE_vals)./max(thrNE,1e-6)).^gammaNE);
    plot(NE_vals, scale_hill, 'k', 'LineWidth', 2);
    xlabel('Raw NE (a.u.)');
    ylabel('Gain scaling');
    title(sprintf('Hill-type NE nonlinearity: thr=%.2f, gamma=%.2f', thrNE, gammaNE));
    grid on; axis square;
end
%% ---------------- Plots ----------------
% Kernels
figure('Name','Kernels','NumberTitle','off');
plot(t_kernel, hNE,'-','Color',COL_NE,'LineWidth',2); hold on;
plot(t_kernel, hC, '-','Color',COL_CaMK,'LineWidth',2);
xlabel('Lag (s)'); ylabel('Kernel amplitude'); grid on; axis square;
legend('NE','CaMK','Location','northeast'); title('Fitted kernels');

% Training fit
figure('Name','Training Fit','NumberTitle','off');
fill([t fliplr(t)],[CBV+CI95; flipud(CBV-CI95)]',COL_CBV,'EdgeColor','none','FaceAlpha',0.25); hold on;
plot(t, CBV,      '-', 'Color',COL_CBV, 'LineWidth',1.5);
plot(t, pred_lin, '--', 'Color',COL_LIN, 'LineWidth',1.2);
plot(t, pred_nl,  '-',  'Color',COL_PRED,'LineWidth',1.5);
plot(t, NE_nl,    '-',  'Color',COL_NE,  'LineWidth',1.0);
plot(t, CaMK_nl,  '-',  'Color',COL_CaMK,'LineWidth',1.0);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
title(sprintf('Training (%s): r_{lin}=%.2f, r_{nl}=%.2f', opts.fit_mode, r_lin, r_nl));
legend('CBV 95% CI','CBV','Pred Linear','Pred Nonlinear','NE comp','CaMK comp','Location','best');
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
        t_test = (1:numel(CBV_t))/fs - 30;

        [CBV_lin_t, CBV_nl_t, parts_t] = predict_full(p_fit, NE_t, CaMK_t, ...
            k_NE, k_CaMK, filtp, trimf, padK, opts, idx);

        r_lin_t = corr(CBV_t, CBV_lin_t,'rows','complete');
        r_nl_t  = corr(CBV_t, CBV_nl_t, 'rows','complete');

        subplot(2,2,i);
        fill([t_test fliplr(t_test)], [CBV_t+CI95_t; flipud(CBV_t-CI95_t)]', ...
             COL_CBV, 'EdgeColor','none','FaceAlpha',0.25, 'HandleVisibility','off'); hold on;
        plot(t_test, CBV_t,     '-', 'Color',COL_CBV, 'LineWidth',1.4);
        plot(t_test, CBV_lin_t, '--','Color',COL_LIN, 'LineWidth',1.2);
        plot(t_test, CBV_nl_t,  '-', 'Color',COL_PRED,'LineWidth',1.5);
        plot(t_test, parts_t.NE_nl,   '-', 'Color',COL_NE,  'LineWidth',1.0);
        plot(t_test, parts_t.CaMK_nl, '-', 'Color',COL_CaMK,'LineWidth',1.0);
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
        title(sprintf('%s: r_{lin}=%.2f | r_{nl}=%.2f', trans, r_lin_t, r_nl_t));
        if i==1
            legend('CBV','Pred Linear','Pred Nonlinear','NE comp','CaMK comp','Location','best'); legend boxoff;
        end
    end
end

%% ---------------- Optogenetic test ----------------
if isfile('optoData.mat')
    load('optoData.mat','optoData');
    fprintf('\n--- Optogenetic test ---\n');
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

    [pred_lin_o, pred_nl_o, parts_o] = predict_full(p_fit, opto_NE, opto_CaMK, ...
        k_NE, k_CaMK, filtp, trimf, padK, opts, idx);

    r_lin_o = corr(opto_CBV, pred_lin_o,'rows','complete');
    r_nl_o  = corr(opto_CBV, pred_nl_o, 'rows','complete');

    figure('Name','Opto Test','NumberTitle','off');
    fill([t_opto fliplr(t_opto)],[opto_CBV+opto_CI95; flipud(opto_CBV-opto_CI95)]', ...
         COL_CBV, 'EdgeColor','none','FaceAlpha',0.25); hold on;
    plot(t_opto, opto_CBV,   '-',  'Color',COL_CBV, 'LineWidth',1.4);
    plot(t_opto, pred_lin_o, '--', 'Color',COL_LIN, 'LineWidth',1.2);
    plot(t_opto, pred_nl_o,  '-',  'Color',COL_PRED,'LineWidth',1.5);
    plot(t_opto, parts_o.NE_nl,    '-', 'Color',COL_NE,  'LineWidth',1.0);
    plot(t_opto, parts_o.CaMK_nl,  '-', 'Color',COL_CaMK,'LineWidth',1.0);
    xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
    title(sprintf('Opto: r_{lin}=%.2f | r_{nl}=%.2f', r_lin_o, r_nl_o));
end

%% ============================================================
%  Helper functions
% ============================================================
function [p0, lb, ub, idx] = make_param_space(opts, ...
    p0_NE, p0_Ca, lb_NE, ub_NE, lb_Ca, ub_Ca, ...
    gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr)
% Assemble parameter vector and bounds; record indices in idx.*
vec = []; L = []; U = []; idx = struct();

% NE kernel (4)
idx.NE = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_NE]; L = [L, lb_NE]; U = [U, ub_NE];
% CaMK kernel (4)
idx.CaMK = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_Ca]; L = [L, lb_Ca]; U = [U, ub_Ca];

% NE NL gamma / threshold (optional)
if opts.use_NE_NL
    idx.gammaNE = numel(vec)+1; vec = [vec, gammaNE0]; L = [L, lb_gammaNE]; U = [U, ub_gammaNE];
    if opts.optimize_NE_threshold
        idx.thrNE = numel(vec)+1; vec = [vec, thr0]; L = [L, lb_thr]; U = [U, ub_thr];
    else
        idx.thrNE = []; % fixed threshold, not a var
    end
else
    idx.gammaNE = []; idx.thrNE = [];
end

% CaMK NL (optional: single amplitude for soft negative saturation)
if opts.use_CaMK_NL
    idx.deltaCa = numel(vec)+1; vec = [vec, opts.deltaCa0]; L = [L, opts.lb_deltaCa]; U = [U, opts.ub_deltaCa];
else
    idx.deltaCa = [];
end

p0 = vec; lb = L; ub = U;
end

function [p0_NE, lb_NE, ub_NE, idxNE] = make_param_space_NE_only(opts, ...
    p0_NE_full, lb_NE_full, ub_NE_full, gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr)
% For sequential step 2: only NE kernel (+ optional NE NL) are optimized.
vec = []; L = []; U = []; idxNE = struct();

idxNE.NE = (numel(vec)+1):(numel(vec)+4);
vec = [vec, p0_NE_full]; L = [L, lb_NE_full]; U = [U, ub_NE_full];

if opts.use_NE_NL
    idxNE.gammaNE = numel(vec)+1; vec = [vec, gammaNE0]; L = [L, lb_gammaNE]; U = [U, ub_gammaNE];
    if opts.optimize_NE_threshold
        idxNE.thrNE = numel(vec)+1; vec = [vec, thr0]; L = [L, lb_thr]; U = [U, ub_thr];
    else
        idxNE.thrNE = []; % fixed
    end
else
    idxNE.gammaNE = []; idxNE.thrNE = [];
end

p0_NE = vec; lb_NE = L; ub_NE = U;
end

function p_full = merge_NE_with_CaMK(pNEpart, pC, opts, idxFull)
% Build a full parameter vector (for prediction) by inserting CaMK params.
n_full = 0; F = fieldnames(idxFull);
for k = 1:numel(F)
    f = F{k}; if ~isempty(idxFull.(f)), n_full = max(n_full, max(idxFull.(f))); end
end
p_full = zeros(1, n_full);
% Place CaMK
p_full(idxFull.CaMK) = pC;
% Map NE-only layout
[~, ~, ~, idxNEonly] = make_param_space_NE_only(opts, zeros(1,4), zeros(1,4), zeros(1,4), 0,0,0, 0,0,0);
% NE kernel
p_full(idxFull.NE) = pNEpart(idxNEonly.NE);
% NE gamma
if opts.use_NE_NL && ~isempty(idxFull.gammaNE) && ~isempty(idxNEonly.gammaNE)
    p_full(idxFull.gammaNE) = pNEpart(idxNEonly.gammaNE);
end
% NE threshold (if present)
if opts.use_NE_NL && opts.optimize_NE_threshold && ~isempty(idxFull.thrNE) && ~isempty(idxNEonly.thrNE)
    p_full(idxFull.thrNE) = pNEpart(idxNEonly.thrNE);
end
end

function J = objective_CaMK_only(pC, CaMK, CBV, k_CaMK, filtp, trimf, padK)
% Fit CaMK kernel to CBV directly (L2)
hC = k_CaMK(pC);
CaMK_lin = trimf(filtp(hC, CaMK, padK), padK);
res = CaMK_lin - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_full(p, NE, CaMK, CBV, k_NE, k_CaMK, filtp, trimf, padK, opts, idx)
[~, pred_nl] = predict_full(p, NE, CaMK, k_NE, k_CaMK, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_NE_only(pNEpart, pC_fixed, NE, CaMK, resid, k_NE, k_CaMK, filtp, trimf, padK, opts, idxNE)
[~, pred_nl] = predict_NE_only(pNEpart, pC_fixed, NE, CaMK, k_NE, k_CaMK, filtp, trimf, padK, opts, idxNE);
res = pred_nl - resid;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function [pred_lin, pred_nl, parts, thrNE] = predict_full(p, NE, CaMK, k_NE, k_CaMK, filtp, trimf, padK, opts, idx)
% ------------------------------------------------------------
% Compute linear and nonlinear CBV predictions
% Includes smooth Hill-type NE nonlinearity (real-valued only)
% ------------------------------------------------------------

% --- Unpack parameters ---
pNE = p(idx.NE);
pC  = p(idx.CaMK);
hNE = k_NE(pNE);
hC  = k_CaMK(pC);

% --- Linear convolution components ---
NE_lin   = trimf(filtp(hNE, NE,   padK), padK);
CaMK_lin = trimf(filtp(hC,  CaMK, padK), padK);

% --- Initialize nonlinear components ---
NE_nl   = NE_lin;
CaMK_nl = CaMK_lin;

% ============================================================
%     NE Nonlinearity (threshold + saturation)
% ============================================================
if opts.use_NE_NL
    gammaNE = p(idx.gammaNE);
    if opts.optimize_NE_threshold
        thrNE = p(idx.thrNE);
    else
        thrNE = opts.NE_thresh_fixed;
    end

    % Define NE_NL type
    if ~isfield(opts,'NE_NL_shape')
        opts.NE_NL_shape = 'hill'; % default to Hill
    end

    % Prepare NE (ensure column)
    NE_raw = NE(:);

    switch lower(opts.NE_NL_shape)
        case 'inverse'
            % Simple inverse linear saturation (older version)
            comp  = max(NE_raw - thrNE, 0);
            scale = 1 ./ (1 + gammaNE .* comp);

        case 'hill'
            % Smooth Hill saturation (real-valued, physiologically realistic)
            NE_pos = max(NE_raw, 0); % ignore negative NE
            scale  = 1 ./ (1 + (NE_pos ./ max(thrNE,1e-6)).^gammaNE);
        case 'logistic'
        % Symmetric smooth sigmoid compression (robust to negative NE)
        scale = 1 ./ (1 + exp(gammaNE * (NE_raw - thrNE)));

        otherwise
            error('Unknown opts.NE_NL_shape: %s', opts.NE_NL_shape);
    end

    % Apply scaling to NE-driven linear component
    NE_nl = NE_lin .* scale;
else
    thrNE = opts.NE_thresh_fixed;
end

% ============================================================
%     CaMK Nonlinearity (optional: soft negative saturation)
% ============================================================
if opts.use_CaMK_NL && isfield(idx,'deltaCa') && ~isempty(idx.deltaCa)
    deltaCa = p(idx.deltaCa);
    CaMK_nl = CaMK_lin;
    neg = CaMK_lin < 0;
    if any(neg)
        CaMK_nl(neg) = -deltaCa .* tanh( (-CaMK_lin(neg)) / max(deltaCa,1e-6) );
    end
end

% --- Combine predictions ---
pred_lin = NE_lin + CaMK_lin;
pred_nl  = NE_nl  + CaMK_nl;

% --- Return struct of components ---
parts = struct('NE_lin',NE_lin,'CaMK_lin',CaMK_lin,...
               'NE_nl',NE_nl,'CaMK_nl',CaMK_nl,...
               'hNE',hNE,'hC',hC);
end


function [pred_lin, pred_nl] = predict_NE_only(pNEpart, pC_fixed, NE, CaMK, k_NE, k_CaMK, filtp, trimf, padK, opts, idxNE)
% NE kernel (from NE-only piece)
pNE = pNEpart(idxNE.NE);
% CaMK fixed
pC  = pC_fixed;

hNE = k_NE(pNE);
hC  = k_CaMK(pC);

NE_lin   = trimf(filtp(hNE, NE,   padK), padK);
CaMK_lin = trimf(filtp(hC,  CaMK, padK), padK);

% NE NL if enabled
if opts.use_NE_NL
    gammaNE = pNEpart(idxNE.gammaNE);
    if opts.optimize_NE_threshold
        thrNE = pNEpart(idxNE.thrNE);
    else
        thrNE = opts.NE_thresh_fixed;
    end
    NE_raw = NE;
    mask0  = (NE_raw > thrNE);
    mask   = smooth_mask(mask0, opts.mask_smooth_len);
    NE_nl  = NE_lin;
    idxm   = find(mask);
    if ~isempty(idxm)
        comp = max( NE_raw(idxm) - thrNE, 0 );
        scale = 1 ./ (1 + gammaNE * comp);
        NE_nl(idxm) = NE_lin(idxm) .* scale;
    end
else
    NE_nl = NE_lin;
end

pred_lin = NE_lin + CaMK_lin;
pred_nl  = NE_nl  + CaMK_lin;
end

function y = sympad(x, n)
% symmetric pad by n samples on each side
y = [flipud(x(1:n)); x; flipud(x(end-n+1:end))];
end

function y = smooth_mask(m, L)
% box smooth boolean mask (returns logical)
L = max(1, round(L));
b = ones(L,1)/L;
y = filter(b,1,sympad(double(m(:)),L));
y = y(L+1:end-L) > 0.5;
end

function s = tern(cond, a, b)
if cond, s = a; else, s = b; end
end
