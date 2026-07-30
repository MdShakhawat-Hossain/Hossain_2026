%% ============================================================
%  CBV model with NE + CaMK (no ACh)
%  - NE optional nonlinearity: 'hill' (positive-only) or 'bilateral_hill'
%  - CaMK optional nonlinearity:
%       * 'hill_neg' (learned gamma & threshold; triggers when raw CaMK < 0)
%       * 'softsat'  (legacy soft negative saturation with deltaCa)
%  - Fit modes:
%       * 'joint'     : fit NE + CaMK simultaneously
%       * 'sequential': CaMK (incl. NL) -> NE (on residual)
%  - Optional post-sequential refinement: refine ONLY CaMK kernel (NE & CaMK-NL frozen)
%  - Plots: kernels, training fit, NE/CaMK NL curves
%  - Tests: sleep transitions (testData.mat), whisker (WhiskData.mat), movement (MovementData.mat)
% ============================================================
clear; close all; clc;

%% ---------------- Options ----------------
opts.fit_mode               = 'sequential';   % 'joint' | 'sequential'

% --- NE nonlinearity ---
opts.use_NE_NL              = false;           % NE nonlinearity on/off
opts.NE_NL_shape            = 'bilateral_hill'; % 'hill' | 'bilateral_hill' | 'inverse' | 'logistic'
opts.optimize_NE_threshold  = true;           % learn thrNE if true
opts.NE_thresh_fixed        = 2.0;            % used if optimize_NE_threshold=false

% --- CaMK nonlinearity ---
opts.use_CaMK_NL            = false;          % enable CaMK NL
opts.CaMK_NL_shape          = 'hill_neg';     % 'hill_neg' | 'softsat'

% Learned CaMK negative-side Hill params
opts.optimize_CaMK_threshold = false;          % learn thrCa_neg if true
opts.CaMK_thresh_fixed       = 2.0;           % used if optimize_CaMK_threshold=false
opts.CaMK_thr_neg0   = 2.5;   opts.lb_CaMK_thr_neg   = 0.05;  opts.ub_CaMK_thr_neg   = 4.0;
opts.CaMK_gamma_neg0 = 1.5;   opts.lb_CaMK_gamma_neg = 0.0;   opts.ub_CaMK_gamma_neg = 4.0;

% Legacy softsat
opts.deltaCa0        = 0.2;   opts.lb_deltaCa        = 1e-3;  opts.ub_deltaCa        = 5.0;

% --- Refinement toggle (after sequential): refine only CaMK kernel ---
opts.enable_joint_refine_after_sequential = true;   % true = run CaMK kernel-only joint fine-tuning

% --- sampling / kernels / smoothing ---
opts.fs             = 30;      % Hz
opts.kernel_len     = 15;       % seconds (length of gamma kernels)

%% ---------------- Load training data ----------------
if ~isfile('stim_PopulationMeanCI_All.mat'), error('stim_PopulationMeanCI_All.mat not found.'); end
load('stim_PopulationMeanCI_All.mat','PopEventStats');

fs = opts.fs;
time_segment = ((0*fs)+1):(13*fs);

CaMK  = PopEventStats.panels.Contra.GFP_NE.mean;   CaMK  = CaMK(:);
% CBV   = PopEventStats.panels.Contra.CBV_NE.mean;    CBV   = CBV(:);
% CI95  = PopEventStats.panels.Contra.CBV_NE.ci95(2,:); CI95 = CI95(:);

if ~isfile('stim_PopulationMeanCI_All_NEACh.mat'), error('stim_PopulationMeanCI_All_NEACh.mat not found.'); end
load('stim_PopulationMeanCI_All_NEACh.mat','PopEventStats');

NE    = PopEventStats.panels.Contra.GFP_NE.mean;   NE    = NE(:);
CBV   = PopEventStats.panels.Contra.CBV_NE.mean;    CBV   = CBV(:);
CI95  = PopEventStats.panels.Contra.CBV_NE.ci95(2,:); CI95 = CI95(:);

t = (1:numel(CBV))/fs - 1;

%% ---------------- Colors ----------------
COL_NE   = [0 0.7 0.0];
COL_CaMK = [0.6 0.2 0.8];
COL_CBV  = [1 0 0];
COL_LIN  = [0.4 0.4 0.4];
COL_PRED = [0 0 0];

%% ---------------- Kernels & helpers ----------------
t_kernel = (0:1/fs:opts.kernel_len).';
padK     = 5*fs;                       % symmetric pad length for filter edges

gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t./b)) ./ (b.^a .* gamma(a));
k_NE   = @(p) -p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));   % [amp,shape,scale,delay]
k_CaMK = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));

% generic filtering with explicit pad length
filtp = @(h,x,pN) filter(h,1,sympad(x,pN));
trimf = @(y,pN) y(pN+1:end-pN);

%% ---------------- Initial params & bounds (user-defined) ----------------
% kernels: [amp, shape(a), scale(b), delay]
p0_NE   = [0.005, 1, 0, 0];
p0_CaMK = [0.004, 1, 0, 0];

% Kernel bounds
lb_NE   = [1e-6,  0.1, 0, 0];   ub_NE   = [10, 15, 10, 10];
lb_CaMK = [1e-6,  .1, 0, 0];   ub_CaMK = [10, 15, 10, 10];

% Rough NE gamma initial
NE_lin0   = trimf(filtp(k_NE(p0_NE), NE, padK), padK);
gammaNE0  = max(0.05, 0.4*std(NE_lin0));

% ---- Single-sided defaults (used for 'hill'/'inverse'/'logistic') ----
lb_thr      = get_opt(opts, 'lb_thrNE',     0.1);
ub_thr      = get_opt(opts, 'ub_thrNE',     10);
lb_gammaNE  = get_opt(opts, 'lb_gammaNE',   0.0);
ub_gammaNE  = get_opt(opts, 'ub_gammaNE',   10);

% ---- Bilateral defaults (used only for 'bilateral_hill') ----
opts.lb_thrNE_pos   = get_opt(opts, 'lb_thrNE_pos',   1);
opts.ub_thrNE_pos   = get_opt(opts, 'ub_thrNE_pos',   3);
opts.lb_gammaNE_pos = get_opt(opts, 'lb_gammaNE_pos', 1);
opts.ub_gammaNE_pos = get_opt(opts, 'ub_gammaNE_pos', 3);

opts.lb_thrNE_neg   = get_opt(opts, 'lb_thrNE_neg',   2.5);
opts.ub_thrNE_neg   = get_opt(opts, 'ub_thrNE_neg',   5);
opts.lb_gammaNE_neg = get_opt(opts, 'lb_gammaNE_neg', .5);
opts.ub_gammaNE_neg = get_opt(opts, 'ub_gammaNE_neg', 3);

% NE threshold initial value (used when optimize_NE_threshold=true)
thr0 = get_opt(opts, 'NE_thresh_fixed', 2.0);

% ---- Build param space (vector + indices) based on flags ----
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

switch lower(opts.fit_mode)
    case 'joint'
        obj = @(p) objective_full(p, NE, CaMK, CBV, k_NE, k_CaMK, filtp, trimf, padK, opts, idx);
        p_fit = fmincon(obj, param0, [], [], [], [], lb, ub, [], optz);

    case 'sequential'
        % Step 1: fit CaMK (incl. NL) to CBV
        [p0_Ca_ext, lb_Ca_ext, ub_Ca_ext] = pack_CaMK_only_vectors(p0_CaMK, lb_CaMK, ub_CaMK, opts);
        objC = @(pC) objective_CaMK_only(pC, CaMK, CBV, k_CaMK, filtp, trimf, padK, opts);
        p_fitC = fmincon(objC, p0_Ca_ext, [], [], [], [], lb_Ca_ext, ub_Ca_ext, [], optz);

        % Residual after CaMK (use CaMK_nl, not linear)
        [~, CaMK_nl_step] = predict_CaMK_only(p_fitC, CaMK, k_CaMK, filtp, trimf, padK, opts);
        resid = CBV - CaMK_nl_step;

        % Step 2: fit NE (+ NE NL) to residual (CaMK fully fixed)
        [paramNE0, lbNE, ubNE, idxNE] = make_param_space_NE_only(opts, ...
            p0_NE, lb_NE, ub_NE, gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);
        objNE = @(pNEpart) objective_NE_only(pNEpart, resid, NE, k_NE, filtp, trimf, padK, opts, idxNE);
        p_fitNE = fmincon(objNE, paramNE0, [], [], [], [], lbNE, ubNE, [], optz);

        if strcmpi(opts.NE_NL_shape,'bilateral_hill') && opts.use_NE_NL
            fprintf('NE-only bounds (pos): gamma [%g %g], thr [%g %g]\n', ...
                lbNE(idxNE.gammaNE_pos), ubNE(idxNE.gammaNE_pos), lbNE(idxNE.thrNE_pos), ubNE(idxNE.thrNE_pos));
            fprintf('NE-only bounds (neg): gamma [%g %g], thr [%g %g]\n', ...
                lbNE(idxNE.gammaNE_neg), ubNE(idxNE.gammaNE_neg), lbNE(idxNE.thrNE_neg), ubNE(idxNE.thrNE_neg));
        end

        % Merge to full parameter vector
        p_fit = merge_NE_with_CaMK(p_fitNE, p_fitC, opts, idx);

        % Optional: Joint refinement (CaMK kernel only; NE & CaMK-NL frozen)
        if opts.enable_joint_refine_after_sequential
            fprintf('\n--- Refining CaMK kernel only (NE & CaMK-NL frozen) ---\n');
            p_fit = refine_CaMKKERNEL_only_joint(p_fit, NE, CaMK, CBV, ...
                k_NE, k_CaMK, filtp, trimf, padK, opts, idx, lb, ub);
        end

    otherwise
        error('Unknown fit_mode: %s', opts.fit_mode);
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
fprintf('NE   kernel: amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.NE));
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

%% --- Visualize NE nonlinearity (FULL SCALE) + save curve ---
if opts.use_NE_NL
    % Build a full-scale NE axis based on the learned threshold(s), not on data range
    shape = lower(opts.NE_NL_shape);
    figNE = figure('Name','NE Nonlinearity (Full Scale)','NumberTitle','off');

    switch shape
        case 'hill'
            gammaNE = p_fit(idx.gammaNE);
            thrNEv  = tern(opts.optimize_NE_threshold, p_fit(idx.thrNE), opts.NE_thresh_fixed);
            xmax    = max(5*thrNEv, 5*max(thrNEv,1e-3));     % ~5× threshold to show saturation
            NE_axis = linspace(0, xmax, 2000).';
            NE_pos  = NE_axis;
            scale   = 1 ./ (1 + (NE_pos ./ max(thrNEv,1e-6)).^gammaNE);
            ttl     = sprintf('Hill: thr=%.3g, \\gamma=%.3g', thrNEv, gammaNE);
            thr_lines = [thrNEv];

        case 'bilateral_hill'
            gamma_pos = p_fit(idx.gammaNE_pos); thr_pos = p_fit(idx.thrNE_pos);
            gamma_neg = p_fit(idx.gammaNE_neg); thr_neg = p_fit(idx.thrNE_neg);
            xneg = max(5*thr_neg, 5*max(thr_neg,1e-3));
            xpos = max(5*thr_pos, 5*max(thr_pos,1e-3));
            NE_axis = linspace(-xneg, xpos, 2400).';
            NE_pos  = max(NE_axis,0);
            NE_negm = max(-NE_axis,0);
            scale_pos = 1 ./ (1 + (NE_pos  ./ max(thr_pos,1e-6)).^gamma_pos);
            scale_neg = 1 ./ (1 + (NE_negm ./ max(thr_neg,1e-6)).^gamma_neg);
            scale = ones(size(NE_axis));
            mpos  = NE_axis >= 0;
            scale(mpos)  = scale_pos(mpos);
            scale(~mpos) = scale_neg(~mpos);
            ttl   = sprintf('Bilateral Hill: thr+ %.3g (\\gamma=%.3g), thr- %.3g (\\gamma=%.3g)', ...
                             thr_pos, gamma_pos, thr_neg, gamma_neg);
            thr_lines = [thr_pos, -thr_neg];

        case 'inverse'
            gammaNE = p_fit(idx.gammaNE);
            thrNEv  = tern(opts.optimize_NE_threshold, p_fit(idx.thrNE), opts.NE_thresh_fixed);
            xmax    = max(5*thrNEv, 5*max(thrNEv,1e-3));
            NE_axis = linspace(0, xmax, 2000).';
            comp  = max(NE_axis - thrNEv, 0);
            scale = 1 ./ (1 + gammaNE .* comp);
            ttl   = sprintf('Inverse: thr=%.3g, \\gamma=%.3g', thrNEv, gammaNE);
            thr_lines = [thrNEv];

        case 'logistic'
            gammaNE = p_fit(idx.gammaNE);
            thrNEv  = tern(opts.optimize_NE_threshold, p_fit(idx.thrNE), opts.NE_thresh_fixed);
            % span several logistic "knee" widths around the threshold
            span   = max(10/max(abs(gammaNE),1e-6), 5*thrNEv);    % robust window
            NE_axis = linspace(thrNEv - span, thrNEv + span, 2000).';
            scale   = 1 ./ (1 + exp(gammaNE * (NE_axis - thrNEv)));
            ttl     = sprintf('Logistic: thr=%.3g, \\gamma=%.3g', thrNEv, gammaNE);
            thr_lines = [thrNEv];

        otherwise
            error('Unknown opts.NE_NL_shape');
    end

    plot(NE_axis, scale, 'k', 'LineWidth', 2); hold on;
    yline(1, ':', 'Color', 0.6*[1 1 1], 'HandleVisibility','off');
    % draw threshold guide(s)
    for v = thr_lines
        if isfinite(v)
            xline(v, '--', 'Color', 0.5*[1 1 1], 'HandleVisibility','off');
        end
    end
    xlabel('Raw NE (a.u.)'); ylabel('Gain scaling'); title(ttl);
    grid on; axis square; ylim([0 1.05]);

    % ------- Save curve data + figure -------
    NL_NE_curve = struct();
    NL_NE_curve.shape   = shape;
    NL_NE_curve.NE_axis = NE_axis;
    NL_NE_curve.scale   = scale;
    switch shape
        case 'hill'
            NL_NE_curve.gamma = gammaNE; NL_NE_curve.thr = thrNEv;
        case 'bilateral_hill'
            NL_NE_curve.gamma_pos = gamma_pos; NL_NE_curve.thr_pos = thr_pos;
            NL_NE_curve.gamma_neg = gamma_neg; NL_NE_curve.thr_neg = thr_neg;
        case 'inverse'
            NL_NE_curve.gamma = gammaNE; NL_NE_curve.thr = thrNEv;
        case 'logistic'
            NL_NE_curve.gamma = gammaNE; NL_NE_curve.thr = thrNEv;
    end

    % attach into your container, if present
    if exist('ExtractedParameters','var')
        ExtractedParameters.NE_Nonlinearity = NL_NE_curve; %#ok<NASGU>
    end

    % % write MAT + CSV
    % save('NE_Nonlinearity_Curve.mat', 'NL_NE_curve');
    % try
    %     T = table(NL_NE_curve.NE_axis, NL_NE_curve.scale, ...
    %               'VariableNames', {'NE_axis','scale'});
    %     writetable(T, 'NE_Nonlinearity_Curve.csv');
    % catch ME
    %     warning('Could not write CSV: %s', ME.message);
    % end

    % save figure (uses your helper if available)
    if exist('print_papersafe','file') == 2
        print_papersafe(figNE,'NE_Nonlinearity_NECaMK');
    else
        set(figNE,'Renderer','painters','PaperPositionMode','auto');
        print(figNE,'-dpdf','-painters','-fillpage','NE_Nonlinearity_NECaMK.pdf');
        print(figNE,'-dpng','-r300','NE_Nonlinearity_NECaMK.png');
    end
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
figK = figure('Name','Kernels','NumberTitle','off');
plot(t_kernel, hNE,'-','Color',COL_NE,'LineWidth',2); hold on;
plot(t_kernel, hC, '-', 'Color',COL_CaMK,'LineWidth',2);
xlabel('Lag (s)'); ylabel('Kernel amplitude'); grid on; axis square;
legend('NE','CaMK','Location','northeast'); title('Fitted kernels');
legend boxoff

print(figK, '-dpdf',  '-painters', '-fillpage', 'Kernels_NECaMK.pdf');
print(figK, '-dpng',  '-r300',                    'Kernels_NECaMK.png');

% Training fit (already includes CI)
figure('Name','Training Fit','NumberTitle','off');
plot_cbv_ci(gca, t, CBV, CI95, COL_CBV); hold on;
% plot(t, pred_lin, '--', 'Color',COL_LIN, 'LineWidth',1.2);
plot(t, pred_nl,  '-',  'Color',COL_PRED,'LineWidth',1.5);
plot(t, NE_nl,    '-',  'Color',COL_NE,  'LineWidth',1.0);
plot(t, CaMK_nl,  '-',  'Color',COL_CaMK,'LineWidth',1.0);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
title(sprintf('Training (%s): r_{lin}=%.2f, r_{nl}=%.2f', opts.fit_mode, r_lin, r_nl));
legend('CBV 95% CI','CBV','Pred','NE comp','CaMK comp','Location','best');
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

        % subplot(2,2,i);
        % plot_cbv_ci(gca, t_test, CBV_t, CI95_t, COL_CBV); hold on;
        % % plot(t_test, CBV_lin_t, '--','Color',COL_LIN, 'LineWidth',1.2);
        % plot(t_test, CBV_nl_t,  '-', 'Color',COL_PRED,'LineWidth',1.5);
        % plot(t_test, parts_t.NE_nl,   '-', 'Color',COL_NE,   'LineWidth',1.0);
        % plot(t_test, parts_t.CaMK_nl, '-', 'Color',COL_CaMK, 'LineWidth',1.0);
        % xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
        % title(sprintf('%s: r_{lin}=%.2f | r_{nl}=%.2f', trans, r_lin_t, r_nl_t));
        % if i==1
        %     legend('CBV 95% CI','CBV','Pred','NE comp','CaMK comp','Location','best'); legend boxoff;
        % end
    end
end

 %% ===================== OptoData test =====================
if isfile('optoData_CaMK_withNE.mat')
    load('optoData_CaMK_withNE.mat','optoData');

    opto_NE   = optoData.PreActive.NE_mean;
    opto_CaMK = optoData.PreActive.CaMK_mean;
    opto_CBV  = optoData.PreActive.CBV_mean;
    if isfield(optoData.PreActive,'opto_CBV_CI95') && ~isempty(optoData.PreActive.opto_CBV_CI95)
        opto_CI95 = optoData.PreActive.opto_CBV_CI95(:);
    elseif isfield(optoData.PreActive,'opto_CI95') && ~isempty(optoData.PreActive.opto_CI95)
        opto_CI95 = optoData.PreActive.opto_CI95(:);
    else
        opto_CI95 = zeros(size(opto_CBV));  % fallback if CI not provided
    end
    % --- Basic length check ---
    nmin = min([numel(opto_NE), numel(opto_CaMK), numel(opto_CBV), numel(opto_CI95)]);
    opto_NE   = opto_NE(1:nmin);
    opto_CaMK = opto_CaMK(1:nmin);
    opto_CBV  = opto_CBV(1:nmin);
    opto_CI95 = opto_CI95(1:nmin);

    fs_opto = opts.fs;
    t_opto  = (1:nmin)/fs_opto;

    % --- Re-learn NE NL on OptoData (optional) ---
    p_opto = refit_NE_NL_on_opto_all_sides(p_fit, opto_NE, opto_CaMK, opto_CBV, ...
        k_NE, k_CaMK, filtp, trimf, padK, opts, idx);

    % --- Predict (keeping p_fit, as in your code) ---
    [pred_lin_o, pred_nl_o, parts_o] = predict_full(p_fit, opto_NE, opto_CaMK, ...
        k_NE, k_CaMK, filtp, trimf, padK, opts, idx);

    NE_lin_o   = parts_o.NE_lin;   CaMK_lin_o = parts_o.CaMK_lin;
    NE_nl_o    = parts_o.NE_nl;    CaMK_nl_o  = parts_o.CaMK_nl;

    r_lin_o  = corr(opto_CBV, pred_lin_o, 'rows','complete');
    r_nl_o   = corr(opto_CBV, pred_nl_o,  'rows','complete');
    rmse_lin = sqrt(mean((opto_CBV - pred_lin_o).^2,'omitnan'));
    rmse_nl  = sqrt(mean((opto_CBV - pred_nl_o ).^2,'omitnan'));

    fprintf('\n--- OptoData ---\n');
    fprintf('r_lin = %.3f, r_nl = %.3f | RMSE_lin = %.3f, RMSE_nl = %.3f\n', ...
            r_lin_o, r_nl_o, rmse_lin, rmse_nl);

    figO_pred = figure('Name','OptoData: CBV model fit','NumberTitle','off','Position',[120 120 980 420]);
    plot_cbv_ci(gca, t_opto, opto_CBV, opto_CI95, COL_CBV); hold on; axis square;
    plot(t_opto, pred_lin_o, '--', 'Color', COL_LIN,  'LineWidth', 1.4);
    plot(t_opto, pred_nl_o,  '-',  'Color', COL_PRED, 'LineWidth', 1.8);
    plot(t_opto, NE_lin_o,   '--', 'Color', COL_NE,   'LineWidth', 1.2); 
    plot(t_opto, NE_nl_o,    '-',  'Color', COL_NE,   'LineWidth', 1.2);
    plot(t_opto, CaMK_nl_o,  '-',  'Color', COL_CaMK, 'LineWidth', 1.2);
    
    xlabel('Time (s)'); ylabel('\DeltaCBV (%))');
    title(sprintf('OptoData fit: r_{lin}=%.2f | r_{nl}=%.2f (RMSE_{nl}=%.3f)', r_lin_o, r_nl_o, rmse_nl));
    legend({'CBV 95% CI','CBV','Pred Linear','Pred Nonlinear','NE comp (lin)','NE comp (NL)','CaMK comp'}, ...
           'Location','best'); legend boxoff
    xlim([t_opto(1) t_opto(end)]);
    print_papersafe(figO_pred,'Opto_Full_NECaMK');

else
    fprintf('OptoData.mat not found — skipping OptoData test.\n');
end

%% ---------- small helpers (plotting only) ----------
trans_bar = @(ax,trans,span) draw_trans_bar(ax,trans,span);
ylims_sleep = struct('AWAKEtoNREM',[-0.15 0.2], 'NREMtoAWAKE',[-0.2 0.2], ...
                     'NREMtoREM',[-0.2 0.3], 'REMtoAWAKE',[-0.4 0.5]);
legend_loc = struct('AWAKEtoNREM','southeast','NREMtoAWAKE','southwest', ...
                    'NREMtoREM','southwest','REMtoAWAKE','southwest');

% ---------- container for outputs ----------
ExtractedParameters = struct();
ExtractedParameters.Options = opts;
ExtractedParameters.Fit.idx = idx;
ExtractedParameters.Fit.p_fit = p_fit;
ExtractedParameters.Fit.kernels.hNE = hNE;
ExtractedParameters.Fit.kernels.hCaMK = hC;

% ---------- TRAINING: full (components) ----------
figT_full = figure('Name','Training (Full, NL+Lin)','NumberTitle','off');
subplot(211)
hold on; axis square;
t_plot = t-1;
plot_cbv_ci(gca, t_plot, CBV, CI95, COL_CBV);

pr     = plot(t_plot, CBV,      '-',  'Color',COL_CBV,  'LineWidth',1.6); 
pl     = plot(t_plot, pred_lin, '--', 'Color',COL_LIN,  'LineWidth',1.3);
pn     = plot(t_plot, pred_nl,  '-',  'Color',COL_PRED, 'LineWidth',1.6);
pne_lin= plot(t_plot, NE_lin,   '--', 'Color',COL_NE,   'LineWidth',1.1);   % <-- NEW (NE linear)
pne_nl = plot(t_plot, NE_nl,    '-',  'Color',COL_NE,   'LineWidth',1.1);   % existing (NE nonlinear)
pc     = plot(t_plot, CaMK_nl,  '-',  'Color',COL_CaMK,'LineWidth',1.1);

xlabel('Time (s)'); ylabel('\DeltaCBV (%)');xlim([t(1) t(end)] )
xlim([t_plot(1) t_plot(end)])
legend([pr,pl,pn,pne_lin,pne_nl,pc], ...
       {'CBV','Pred Linear','Predicted CBV','NE comp (lin)','NE comp (NL)','CaMK comp'}, ...
       'Location','best'); legend boxoff
title(sprintf('Stimulus'));
print_papersafe(figT_full,'Training_Full_NECaMK');


% ---------- TRAINING: predicted-only (Lin vs NL) ----------
figT_pred = figure('Name','Training (PredOnly)','NumberTitle','off');
subplot(211)
hold on; axis square;
[~,pr] = plot_cbv_ci(gca, t_plot, CBV, CI95, COL_CBV);
pn = plot(t_plot, pred_nl,  '-', 'Color',COL_PRED, 'LineWidth',1.6);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');xlim([t(1) t(end)] )
xlim([t_plot(1) t_plot(end)])

legend([pr,pn],{'CBV','Predicted CBV'},'Location','best'); legend boxoff
title(sprintf('Stimulus'));
print_papersafe(figT_pred,'Training_PredOnly_NECaMK');

% ---------- SLEEP: full and pred-only with colored bars ----------
if exist('testData','var') && ~isempty(testData)
    transL = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
    % FULL (components)
 
    % FULL (components)
    figS_full = figure('Name','Sleep (Full)','NumberTitle','off'); 
    for ii=1:numel(transL)
        if ~isfield(testData,transL{ii}), continue; end
        dat = testData.(transL{ii});
        CBVt = dat.CBV(:); CI95t = dat.CBV_CI95(:); NEt = dat.NE(:); CaKt = dat.CaMK(:);
        nt = numel(CBVt);  tvec = (1:nt)/fs - 30;
    
        [pl, pn, parts_t] = predict_full(p_fit, NEt, CaKt, k_NE, k_CaMK, filtp, trimf, padK, opts, idx);
        ax = subplot(2,2,ii); hold(ax,'on'); axis(ax,'square');
        plot_cbv_ci(ax, tvec, CBVt, CI95t, COL_CBV);
    
        pr   = plot(tvec, CBVt, '-',  'Color',COL_CBV,  'LineWidth',1.4);
        % pL  = plot(tvec, pl,   '--', 'Color',COL_LIN,  'LineWidth',1.2);
        pN   = plot(tvec, pn,   '-',  'Color',COL_PRED, 'LineWidth',1.5);
        pEln = plot(tvec, parts_t.NE_lin, '--','Color',COL_NE,   'LineWidth',1.0);  % <-- NEW (NE linear)
        pEnl = plot(tvec, parts_t.NE_nl,  '-', 'Color',COL_NE,   'LineWidth',1.0);  % existing (NE nonlinear)
        pC   = plot(tvec, parts_t.CaMK_nl,'-', 'Color',COL_CaMK, 'LineWidth',1.0);
    
        % ylim(ylims_sleep.(transL[ {ii} ])); 
        xlim([-30 30]); xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
        trans_bar(ax, transL{ii}, [-30 30]);
        L = legend([pr,pN,pEln,pEnl,pC], ...
                   'CBV','Pred','NE comp (lin)','NE comp (NL)','CaMK comp', ...
                   'Location',legend_loc.(transL{ii}));
        legend(ax,'boxoff'); set(L,'AutoUpdate','off');
        title(transL{ii});
    
        % features (NL + LIN) — unchanged
        ExtractedParameters.Sleep.(transL{ii}).r_lin  = corr(CBVt, pl, 'rows','complete');
        ExtractedParameters.Sleep.(transL{ii}).r_nl   = corr(CBVt, pn, 'rows','complete');
        ExtractedParameters.Sleep.(transL{ii}).R2_lin = rsq(CBVt, pl);
        ExtractedParameters.Sleep.(transL{ii}).R2_nl  = rsq(CBVt, pn);
        ExtractedParameters.Sleep.(transL{ii}).AIC_lin= aic_ll(CBVt, pl, 8);
        ExtractedParameters.Sleep.(transL{ii}).AIC_nl = aic_ll(CBVt, pn, 8);
        ExtractedParameters.Sleep.(transL{ii}).NE_over_CaMK_lin = trapz(abs(trim_to_equal(parts_t.NE_lin, parts_t.CaMK_lin))) / max(eps,trapz(abs(parts_t.CaMK_lin)));
        ExtractedParameters.Sleep.(transL{ii}).NE_over_CaMK_nl  = trapz(abs(trim_to_equal(parts_t.NE_nl,  parts_t.CaMK_nl ))) / max(eps,trapz(abs(parts_t.CaMK_nl )));
    end
    print_papersafe(figS_full,'Sleep_Full_NECaMK');

    % PREDICTED-ONLY
    figS_pred = figure('Name','Sleep','NumberTitle','off'); 
    for ii=1:numel(transL)
        if ~isfield(testData,transL{ii}), continue; end
        dat = testData.(transL{ii});
        CBVt  = dat.CBV(:); 
        CI95t = dat.CBV_CI95(:);
        NEt   = dat.NE(:); 
        CaKt  = dat.CaMK(:);
        nt = numel(CBVt);  tvec = (1:nt)/fs - 30;

        [pl, pn] = predict_full(p_fit, NEt, CaKt, k_NE, k_CaMK, filtp, trimf, padK, opts, idx);
        ax = subplot(2,2,ii); hold(ax,'on'); axis(ax,'square');

        [~, pr] = plot_cbv_ci(ax, tvec, CBVt, CI95t, COL_CBV);  % CI + CBV
        % pL = plot(tvec, pl,   '--', 'Color',COL_LIN,  'LineWidth',1.2);
        pN = plot(tvec, pn,   '-',  'Color',COL_PRED, 'LineWidth',1.5);

        ylim(ylims_sleep.(transL{ii})); xlim([-30 30]); xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
        trans_bar(ax, transL{ii}, [-30 30]);
        L = legend([pN,pr],{'CBV','Predicted CBV'}, 'Location',legend_loc.(transL{ii}));
        legend(ax,'boxoff'); set(L,'AutoUpdate','off');
        title([transL{ii}]);
    end
    print_papersafe(figS_pred,'Sleep_PredOnly_NECaMK');
end

% ---------- OPTO / WHISK / MOVE: pred-only duplicates ----------
% If you have separate WhiskData.mat / MovementData.mat, we reuse the same style.

% OPTO pred-only (if available from earlier block)
% if exist('opto_CBV','var')
    figO_pred = figure('Name','Opto (PredOnly)','NumberTitle','off'); hold on; axis square
    plot_cbv_ci(gca, t_opto, opto_CBV, opto_CI95, COL_CBV);
    plot(t_opto, pred_lin_o, '--','Color',COL_LIN,'LineWidth',1.4);
    plot(t_opto, pred_nl_o,  '-', 'Color',COL_PRED,'LineWidth',1.6);
    xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
    legend({'CBV 95% CI','CBV','Pred Linear','Pred Nonlinear'},'Location','best'); legend boxoff
    title('Opto: CBV vs predictions');
    print_papersafe(figO_pred,'Opto_PredOnly_NECaMK');

    % features
    ExtractedParameters.Opto.r_lin  = corr(opto_CBV, pred_lin_o, 'rows','complete');
    ExtractedParameters.Opto.r_nl   = corr(opto_CBV, pred_nl_o,  'rows','complete');
    ExtractedParameters.Opto.R2_lin = rsq(opto_CBV, pred_lin_o);
    ExtractedParameters.Opto.R2_nl  = rsq(opto_CBV, pred_nl_o);
    ExtractedParameters.Opto.AIC_lin= aic_ll(opto_CBV, pred_lin_o, 8);
    ExtractedParameters.Opto.AIC_nl = aic_ll(opto_CBV, pred_nl_o,  8);
% end

% WHISK
% if exist('WhiskData.mat','file')==2
%     load('WhiskData.mat');
%     W_NE=WhiskData.Whisk_NE(:); W_Ca=WhiskData.Whisk_CaMk(:); W_CBV=WhiskData.Whisk_CBV(:); W_CI=WhiskData.Whisk_CBV_CI95(:);
%     nW = numel(W_CBV); tW=(1:nW)/fs;
%     [W_lin, W_nl, W_parts] = predict_full(p_fit, W_NE, W_Ca, k_NE, k_CaMK, filtp, trimf, padK, opts, idx);
%     figW_full = figure('Name','Whisk (Full)','NumberTitle','off'); hold on; axis square
%     if ~isempty(W_CI), plot_cbv_ci(gca, tW, W_CBV, W_CI, COL_CBV); end
%     plot(tW, W_CBV,'-','Color',COL_CBV,'LineWidth',1.5);
%     plot(tW, W_lin,'--','Color',COL_LIN,'LineWidth',1.2);
%     plot(tW, W_nl,'-','Color',COL_PRED,'LineWidth',1.5);
%     plot(tW, W_parts.NE_nl,'-','Color',COL_NE,'LineWidth',1.0);
%     plot(tW, W_parts.CaMK_nl,'-','Color',COL_CaMK,'LineWidth',1.0);
%     xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); legend({'CBV 95% CI','CBV','Pred Linear','Pred Nonlinear','NE comp','CaMK comp'},'Location','best'); legend boxoff
%     print_papersafe(figW_full,'Whisk_Full');
%     figW_pred = figure('Name','Whisk (PredOnly)','NumberTitle','off'); hold on; axis square
%     plot_cbv_ci(gca, tW, W_CBV, tern(exist('W_CI','var')&&~isempty(W_CI), W_CI, []), COL_CBV);
%     plot(tW, W_lin,'--','Color',COL_LIN,'LineWidth',1.2);
%     plot(tW, W_nl,'-','Color',COL_PRED,'LineWidth',1.5);
%     xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); legend({'CBV 95% CI','CBV','Pred Linear','Pred Nonlinear'},'Location','best'); legend boxoff
%     print_papersafe(figW_pred,'Whisk_PredOnly');
%
%     ExtractedParameters.Whisk.r_lin  = corr(W_CBV, W_lin, 'rows','complete');
%     ExtractedParameters.Whisk.r_nl   = corr(W_CBV, W_nl,  'rows','complete');
%     ExtractedParameters.Whisk.R2_lin = rsq(W_CBV, W_lin);
%     ExtractedParameters.Whisk.R2_nl  = rsq(W_CBV, W_nl);
%     ExtractedParameters.Whisk.AIC_lin= aic_ll(W_CBV, W_lin, 8);
%     ExtractedParameters.Whisk.AIC_nl = aic_ll(W_CBV, W_nl,  8);
%     ExtractedParameters.Whisk.NE_over_CaMK_lin = trapz(abs(W_parts.NE_lin))/max(eps,trapz(abs(W_parts.CaMK_lin)));
%     ExtractedParameters.Whisk.NE_over_CaMK_nl  = trapz(abs(W_parts.NE_nl ))/max(eps,trapz(abs(W_parts.CaMK_nl )));
% end

% MOVEMENT
% if exist('MovementData.mat','file')==2
%     load('MovementData.mat');
%     M_NE=MovementData.Movement_NE(:); M_Ca=MovementData.Movement_CaMk(:); M_CBV=MovementData.Movement_CBV(:); M_CI=MovementData.Movement_CBV_CI95(:);
%     nM = numel(M_CBV); tM=(1:nM)/fs;
%     [M_lin, M_nl, M_parts] = predict_full(p_fit, M_NE, M_Ca, k_NE, k_CaMK, filtp, trimf, padK, opts, idx);
%     figM_full = figure('Name','Movement (Full)','NumberTitle','off'); hold on; axis square
%     if ~isempty(M_CI), plot_cbv_ci(gca, tM, M_CBV, M_CI, COL_CBV); end
%     plot(tM, M_CBV,'-','Color',COL_CBV,'LineWidth',1.5);
%     plot(tM, M_lin,'--','Color',COL_LIN,'LineWidth',1.2);
%     plot(tM, M_nl,'-','Color',COL_PRED,'LineWidth',1.5);
%     plot(tM, M_parts.NE_nl,'-','Color',COL_NE,'LineWidth',1.0);
%     plot(tM, M_parts.CaMK_nl,'-','Color',COL_CaMK,'LineWidth',1.0);
%     xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); legend({'CBV 95% CI','CBV','Pred Linear','Pred Nonlinear','NE comp','CaMK comp'},'Location','best'); legend boxoff
%     print_papersafe(figM_full,'Movement_Full');
%     figM_pred = figure('Name','Movement (PredOnly)','NumberTitle','off'); hold on; axis square
%     plot_cbv_ci(gca, tM, M_CBV, tern(exist('M_CI','var')&&~isempty(M_CI), M_CI, []), COL_CBV);
%     plot(tM, M_lin,'--','Color',COL_LIN,'LineWidth',1.2);
%     plot(tM, M_nl,'-','Color',COL_PRED,'LineWidth',1.5);
%     xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); legend({'CBV 95% CI','CBV','Pred Linear','Pred Nonlinear'},'Location','best'); legend boxoff
%     print_papersafe(figM_pred,'Movement_PredOnly');
%
%     ExtractedParameters.Movement.r_lin  = corr(M_CBV, M_lin, 'rows','complete');
%     ExtractedParameters.Movement.r_nl   = corr(M_CBV, M_nl,  'rows','complete');
%     ExtractedParameters.Movement.R2_lin = rsq(M_CBV, M_lin);
%     ExtractedParameters.Movement.R2_nl  = rsq(M_CBV, M_nl);
%     ExtractedParameters.Movement.AIC_lin= aic_ll(M_CBV, M_lin, 8);
%     ExtractedParameters.Movement.AIC_nl = aic_ll(M_CBV, M_nl,  8);
%     ExtractedParameters.Movement.NE_over_CaMK_lin = trapz(abs(M_parts.NE_lin))/max(eps,trapz(abs(M_parts.CaMK_lin)));
%     ExtractedParameters.Movement.NE_over_CaMK_nl  = trapz(abs(M_parts.NE_nl))/max(eps,trapz(abs(M_parts.CaMK_nl)));
% end

% ---------- TRAINING features ----------
ExtractedParameters.Training.r_lin  = r_lin;
ExtractedParameters.Training.r_nl   = r_nl;
ExtractedParameters.Training.R2_lin = rsq(CBV, pred_lin);
ExtractedParameters.Training.R2_nl  = rsq(CBV, pred_nl);
ExtractedParameters.Training.AIC_lin= aic_ll(CBV, pred_lin, 8);
ExtractedParameters.Training.AIC_nl = aic_ll(CBV, pred_nl,  8);
ExtractedParameters.Training.NE_over_CaMK_lin = trapz(abs(NE_lin))/max(eps,trapz(abs(CaMK_lin)));
ExtractedParameters.Training.NE_over_CaMK_nl  = trapz(abs(NE_nl ))/max(eps,trapz(abs(CaMK_nl )));

% ---------- save everything ----------
save('ExtractedParameters.mat','ExtractedParameters','-v7.3');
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

% ---------- Unified CBV + 95% CI plotting helper ----------
function [hCI,hCBV] = plot_cbv_ci(ax, tvec, cbv, ci95, col, varargin)
% Plot CBV shaded 95% CI (if provided) and the CBV line itself.
% Returns handles [hCI, hCBV]; hCI is empty if ci95 is empty.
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
% ========= Added tiny utilities (no model changes) =========
function print_papersafe(fig, basename)
set(fig,'Renderer','painters','PaperPositionMode','auto');
print(fig,'-dpdf','-painters','-fillpage',[basename '.pdf']);
print(fig,'-dpng','-r300',[basename '.png']);
end

function draw_trans_bar(ax, trans, xspan)
axes(ax);
yl = ylim; y_min = yl(1); y_max = yl(2);
bar_h = 0.05*(y_max - y_min);
yb = y_max + bar_h; yt = y_max + 2*bar_h;
x1 = [xspan(1),0,0,xspan(1)]; y1 = [yb yb yt yt];
x2 = [0,xspan(2),xspan(2),0]; y2 = [yb yb yt yt];
switch trans
    case 'AWAKEtoNREM'
        c1=[0 0 0]; c2=[0.3216 0.7373 0.9216];
    case 'NREMtoAWAKE'
        c1=[0.3216 0.7373 0.9216]; c2=[0 0 0];
    case 'NREMtoREM'
        c1=[0.3216 0.7373 0.9216]; c2=[0.9176 0.1412 0.1529];
    case 'REMtoAWAKE'
        c1=[0.9176 0.1412 0.1529]; c2=[0 0 0];
    otherwise
        c1=[0.7 0.7 0.7]; c2=[0.7 0.7 0.7];
end
patch(x1,y1,c1,'EdgeColor','none','HandleVisibility','off');
patch(x2,y2,c2,'EdgeColor','none','HandleVisibility','off');
ylim([y_min yt]);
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

function z = trim_to_equal(a,b)
n = min(numel(a), numel(b));
z = a(1:n); %#ok<NASGU>
end

%% ============================================================
%  Helper functions (parameterization & prediction)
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
            % pull user-defined bounds (falls back to safe defaults)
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
% For sequential step 2: only NE kernel (+ optional NE NL) are optimized.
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
                idxNE.thrNE = []; % fixed
            end
        else
            idxNE.gammaNE = []; idxNE.thrNE = [];
        end

    case 'bilateral_hill'
        if opts.use_NE_NL
            % pull user-defined bounds (falls back to safe defaults)
            lb_gpos = get_opt(opts, 'lb_gammaNE_pos', 0.0);  ub_gpos = get_opt(opts, 'ub_gammaNE_pos', 3.0);
            lb_tpos = get_opt(opts, 'lb_thrNE_pos',   0.1);  ub_tpos = get_opt(opts, 'ub_thrNE_pos',   3.0);
            lb_gneg = get_opt(opts, 'lb_gammaNE_neg', 0.0);  ub_gneg = get_opt(opts, 'ub_gammaNE_neg', 3.0);
            lb_tneg = get_opt(opts, 'lb_thrNE_neg',   0.1);  ub_tneg = get_opt(opts, 'ub_thrNE_neg',   3.0);

            idxNE.gammaNE_pos = numel(vec)+1; vec=[vec, 1.5]; L=[L, lb_gpos]; U=[U, ub_gpos];
            idxNE.thrNE_pos   = numel(vec)+1; vec=[vec, 0.8]; L=[L, lb_tpos]; U=[U, ub_tpos];

            idxNE.gammaNE_neg = numel(vec)+1; vec=[vec, 1.5]; L=[L, lb_gneg]; U=[U, ub_gneg];
            idxNE.thrNE_neg   = numel(vec)+1; vec=[vec, 0.8]; L=[L, lb_tneg]; U=[U, ub_tneg];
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
% pC packs: [CaMK(4), gammaNeg?, thrNeg?] for 'hill_neg' OR [CaMK(4), deltaCa] for 'softsat'
[~, CaMK_nl] = predict_CaMK_only(pC, CaMK, k_CaMK, filtp, trimf, padK, opts);
res = CaMK_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_full(p, NE, CaMK, CBV, k_NE, k_CaMK, filtp, trimf, padK, opts, idx)
[~, pred_nl] = predict_full(p, NE, CaMK, k_NE, k_CaMK, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_NE_only(pNEpart, resid, NE, k_NE, filtp, trimf, padK, opts, idxNE)
% Fit NE (+NE NL) to a residual (no CaMK contribution here)
[~, pred_nl] = predict_NE_only(pNEpart, NE, k_NE, filtp, trimf, padK, opts, idxNE);
res = pred_nl - resid;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function [pred_lin, pred_nl, parts, thrNE] = predict_full(p, NE, CaMK, k_NE, k_CaMK, filtp, trimf, padK, opts, idx)
% Compute linear and nonlinear CBV predictions

% --- Unpack kernels ---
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

% --- NE Nonlinearity ---
thrNE = NaN; % legacy (for hill)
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

% --- CaMK Nonlinearity ---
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
            negmag   = max(-Ca_raw,0);  % |CaMK| when CaMK < 0
            scaleNeg = 1 ./ (1 + (negmag ./ max(thrNeg,1e-6)).^gammaNeg);
            scale = ones(size(Ca_raw));
            mask  = (Ca_raw < 0);
            scale(mask) = scaleNeg(mask);
            CaMK_nl = CaMK_lin .* scale;

        case 'softsat'
            deltaCa = p(idx.deltaCa);
            CaMK_nl = CaMK_lin;
            neg = CaMK_lin < 0;
            if any(neg)
                CaMK_nl(neg) = -deltaCa .* tanh( (-CaMK_lin(neg)) / max(deltaCa,1e-6) );
            end
        otherwise
            error('Unknown opts.CaMK_NL_shape: %s', opts.CaMK_NL_shape);
    end
end

% --- Combine predictions ---
pred_lin = NE_lin + CaMK_lin;
pred_nl  = NE_nl  + CaMK_nl;

% --- Return parts ---
parts = struct('NE_lin',NE_lin,'CaMK_lin',CaMK_lin,...
               'NE_nl',NE_nl,'CaMK_nl',CaMK_nl,...
               'hNE',hNE,'hC',hC);
end

function [NE_lin, NE_nl] = predict_NE_only(pNEpart, NE, k_NE, filtp, trimf, padK, opts, idxNE)
% Predict NE contribution alone using NE-only parameterization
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
            NE_pos  = max(NE_raw, 0);
            scale   = 1 ./ (1 + (NE_pos ./ max(thrNE,1e-6)).^gammaNE);
    end
    NE_nl = NE_lin .* scale;
end
end

function [CaMK_lin, CaMK_nl] = predict_CaMK_only(pC, CaMK, k_CaMK, filtp, trimf, padK, opts)
% pC packs: [CaMK(4), gammaNeg?, thrNeg?] for 'hill_neg' OR [CaMK(4), deltaCa] for 'softsat'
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
                thrNeg =  opts.CaMK_thresh_fixed; % fixed threshold if not optimized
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

function p_full = merge_NE_with_CaMK(pNEpart, pC_ext, opts, idxFull)
% Build a full parameter vector by inserting CaMK (kernel + NL) and NE-only piece.
n_full = compute_nfull(idxFull);
p_full = zeros(1, n_full);

% Place CaMK kernel
p_full(idxFull.CaMK) = pC_ext(1:4);

% Place CaMK NL params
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

% Map NE-only layout
[~, ~, ~, idxNEonly] = make_param_space_NE_only(opts, zeros(1,4), zeros(1,4), zeros(1,4), 0,0,0, 0,0,0);
% NE kernel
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

function p_fit_out = refine_CaMKKERNEL_only_joint(p_in, NE, CaMK, CBV, ...
    k_NE, k_CaMK, filtp, trimf, padK, opts, idx, lb, ub)
% Post-sequential joint refinement of CaMK kernel ONLY (NE and CaMK-NL fixed)
fprintf('Refining CaMK kernel only (freeing 4 parameters)...\n');

nP = numel(p_in);
free_mask = false(1, nP);
free_mask(idx.CaMK) = true;          % only kernel

% Extract bounds and starting point for the kernel params
lb_free = lb(free_mask);
ub_free = ub(free_mask);
p0_free = p_in(free_mask);

% Wrapper objective: rebuild full p with updated CaMK kernel and evaluate full model
obj = @(p_free) obj_refine_CaMKkernel(p_free, p_in, free_mask, NE, CaMK, CBV, ...
    k_NE, k_CaMK, filtp, trimf, padK, opts, idx);

optz_refine = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',1000, ...
    'MaxFunctionEvaluations',1e5, 'OptimalityTolerance',1e-7, ...
    'StepTolerance',1e-9);

p_free_fit = fmincon(obj, p0_free, [], [], [], [], lb_free, ub_free, [], optz_refine);

p_fit_out = p_in;
p_fit_out(free_mask) = p_free_fit;
fprintf('CaMK kernel-only refinement done.\n');
end

function J = obj_refine_CaMKkernel(p_free, p_fixed, free_mask, NE, CaMK, CBV, ...
    k_NE, k_CaMK, filtp, trimf, padK, opts, idx)
p_full = p_fixed;
p_full(free_mask) = p_free;
[~, pred_nl] = predict_full(p_full, NE, CaMK, k_NE, k_CaMK, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function p_out = refit_NE_NL_on_opto_all_sides(p_base, NE_opto, Ca_opto, CBV_opto, ...
    k_NE, k_CaMK, filtp, trimf, padK, opts, idx)
% Refit NE nonlinearity on OptoData.
% 'hill'           -> free [gammaNE, thrNE]
% 'bilateral_hill' -> free [gammaNE_pos, thrNE_pos, gammaNE_neg, thrNE_neg]
% Kernels and CaMK NL remain fixed.

if ~opts.use_NE_NL, p_out = p_base; return; end

p0 = []; lb = []; ub = []; map = struct();

switch lower(opts.NE_NL_shape)
    case 'hill'
        map.gamma = numel(p0)+1; p0(end+1) = p_base(idx.gammaNE); lb(end+1)=0.0;  ub(end+1)=10.0;
        map.thr   = numel(p0)+1;
        % always re-learn thr from opto, regardless of training flag
        p0(end+1) = (isfield(idx,'thrNE') && ~isempty(idx.thrNE)) * p_base(idx.thrNE) + ...
                    (~(isfield(idx,'thrNE') && ~isempty(idx.thrNE))) * max(0.2,median(abs(NE_opto)));
        lb(end+1)=0.001; ub(end+1)=10.0;

    case 'bilateral_hill'
        % Positive side
        map.gamma_pos = numel(p0)+1; p0(end+1) = p_base(idx.gammaNE_pos); lb(end+1)=0.0;  ub(end+1)=10.0;
        map.thr_pos   = numel(p0)+1; p0(end+1) = p_base(idx.thrNE_pos);   lb(end+1)=0.05; ub(end+1)=10.0;
        % Negative side
        map.gamma_neg = numel(p0)+1; p0(end+1) = p_base(idx.gammaNE_neg); lb(end+1)=0.0;  ub(end+1)=10.0;
        map.thr_neg   = numel(p0)+1; p0(end+1) = p_base(idx.thrNE_neg);   lb(end+1)=0.05; ub(end+1)=10.0;

    otherwise
        p_out = p_base; return;
end

obj = @(pv) obj_refit_NE_only_all_sides(pv, p_base, map, NE_opto, Ca_opto, CBV_opto, ...
    k_NE, k_CaMK, filtp, trimf, padK, opts, idx);

optz = optimoptions('fmincon','Algorithm','interior-point','Display','off', ...
    'MaxIterations',1000,'MaxFunctionEvaluations',5e4, ...
    'OptimalityTolerance',1e-8,'StepTolerance',1e-10);

p_fit_local = fmincon(obj, p0, [], [], [], [], lb, ub, [], optz);

% Write back to full vector
p_out = p_base;
switch lower(opts.NE_NL_shape)
    case 'hill'
        p_out(idx.gammaNE) = p_fit_local(map.gamma);
        p_out(idx.thrNE)   = p_fit_local(map.thr);

    case 'bilateral_hill'
        p_out(idx.gammaNE_pos) = p_fit_local(map.gamma_pos);
        p_out(idx.thrNE_pos)   = p_fit_local(map.thr_pos);
        p_out(idx.gammaNE_neg) = p_fit_local(map.gamma_neg);
        p_out(idx.thrNE_neg)   = p_fit_local(map.thr_neg);
end
end

function J = obj_refit_NE_only_all_sides(pv, p_base, map, NE, Ca, CBV, ...
    k_NE, k_CaMK, filtp, trimf, padK, opts, idx)
% Build full p with updated NE-NL subset, score against opto CBV
p = p_base;
switch lower(opts.NE_NL_shape)
    case 'hill'
        p(idx.gammaNE) = pv(map.gamma);
        p(idx.thrNE)   = pv(map.thr);
    case 'bilateral_hill'
        p(idx.gammaNE_pos) = pv(map.gamma_pos);
        p(idx.thrNE_pos)   = pv(map.thr_pos);
        p(idx.gammaNE_neg) = pv(map.gamma_neg);
        p(idx.thrNE_neg)   = pv(map.thr_neg);
end
[~, pred_nl] = predict_full(p, NE, Ca, k_NE, k_CaMK, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function v = get_opt(s, field, dflt)
if isfield(s, field) && ~isempty(s.(field)), v = s.(field); else, v = dflt; end
end
