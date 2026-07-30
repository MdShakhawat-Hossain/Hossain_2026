%% ============================================================
%  CBV model with Pupil + CaMK (no ACh)
%  (Updated: jointly learn NE/Pupil +/- thresholds from model+opto, then freeze)
% ============================================================
clear; close all; clc;

%% ---------------- Options ----------------
opts.fit_mode               = 'sequential';   % 'joint' | 'sequential'

% --- Pupil nonlinearity ---
opts.use_Pupil_NL              = true;
opts.Pupil_NL_shape            = 'bilateral_hill'; % <-- to learn pos & neg thresholds
opts.optimize_Pupil_threshold  = true;     % (for single-sided) still supported
opts.Pupil_thresh_fixed        = 2.0;

% --- CaMK nonlinearity ---
opts.use_CaMK_NL            = false;          % set true if you want CaMK neg-threshold
opts.CaMK_NL_shape          = 'hill_Pupilg';  % neg-side hill if enabled

% Learned CaMK negative-side Hill params
opts.optimize_CaMK_threshold = true;
opts.CaMK_thresh_fixed       = 2.0;
opts.CaMK_thr_Pupilg0   = 2.5;   opts.lb_CaMK_thr_Pupilg   = 0.05;  opts.ub_CaMK_thr_Pupilg   = 4.0;
opts.CaMK_gamma_Pupilg0 = 1.5;   opts.lb_CaMK_gamma_Pupilg = 0.0;   opts.ub_CaMK_gamma_Pupilg = 4.0;

% Legacy softsat
opts.deltaCa0        = 0.2;   opts.lb_deltaCa        = 1e-3;  opts.ub_deltaCa        = 5.0;

% --- Refinement toggle (after sequential)
opts.enable_joint_refiPupil_after_sequential = true;

% --- sampling / kernels / smoothing ---
opts.fs             = 30;      % Hz
opts.kernel_len     = 5;       % seconds
opts.mask_smooth_len= 1;       % samples

%% ---------------- Load training data ----------------
if ~isfile('modelData.mat'), error('modelData.mat not found.'); end
load('modelData.mat','modelData');

fs = opts.fs;
time_segment = ((0*fs)+1):(13*fs);

Pupil    = modelData.train_Pupil(time_segment);   Pupil    = Pupil(:);
CaMK     = modelData.train_CaMk(time_segment);    CaMK     = CaMK(:);
CBV      = modelData.train_CBV(time_segment);     CBV      = CBV(:);
CI95     = modelData.train_CBV_CI95(time_segment);CI95     = CI95(:);
t = (1:numel(CBV))/fs - 1;

%% ---------------- Colors ----------------
COL_Pupil   = [0 0.7 0.0];
COL_CaMK    = [0.6 0.2 0.8];
COL_CBV     = [1 0 0];
COL_LIN     = [0.4 0.4 0.4];
COL_PRED    = [0 0 0];

%% ---------------- Kernels & helpers ----------------
t_kernel = (0:1/fs:opts.kernel_len).';
padK     = 5*fs;

gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t./b)) ./ (b.^a .* gamma(a));
k_Pupil   = @(p) -p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));   % [amp,shape,scale,delay]
k_CaMK    = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));

% --- Inline symmetric padding + filtering (no external helpers) ---
sympadf = @(x,n) [ ...
    flipud(x(1:min(n,numel(x)))); ...
    x(:); ...
    flipud(x(max(numel(x)-min(n,numel(x))+1,1):end)) ];

filtp = @(h,x,pN) filter(h, 1, sympadf(x, pN));
trimf = @(y,pN)   y(pN+1 : end-pN);


%% ---------------- Initial params & bounds ----------------
p0_Pupil = [0.005, 3.0, 0.6, 0.10];
p0_CaMK  = [0.004, 3.0, 0.40, 0.05];

lb_Pupil = [1e-6,  1.01, 0.05, 1/opts.fs];   ub_Pupil = [5, 10, 10, 5];
lb_CaMK  = [1e-6,  2.50, 0.10, 1/opts.fs];   ub_CaMK  = [5, 15, 10, 5];

Pupil_lin0   = trimf(filtp(k_Pupil(p0_Pupil), Pupil, padK), padK);
gammaPupil0  = max(0.05, 0.4*std(Pupil_lin0));

lb_thr           = get_opt(opts, 'lb_thrPupil',     0.1);
ub_thr           = get_opt(opts, 'ub_thrPupil',     3.0);
lb_gammaPupil    = get_opt(opts, 'lb_gammaPupil',   0.0);
ub_gammaPupil    = get_opt(opts, 'ub_gammaPupil',   3.0);

opts.lb_thrPupil_pos   = get_opt(opts, 'lb_thrPupil_pos',   0.1);
opts.ub_thrPupil_pos   = get_opt(opts, 'ub_thrPupil_pos',   5.0);
opts.lb_gammaPupil_pos = get_opt(opts, 'lb_gammaPupil_pos', 0.0);
opts.ub_gammaPupil_pos = get_opt(opts, 'ub_gammaPupil_pos', 5.0);

opts.lb_thrPupil_Pupilg   = get_opt(opts, 'lb_thrPupil_Pupilg',   0.1);
opts.ub_thrPupil_Pupilg   = get_opt(opts, 'ub_thrPupil_Pupilg',   5.0);
opts.lb_gammaPupil_Pupilg = get_opt(opts, 'lb_gammaPupil_Pupilg', 0.0);
opts.ub_gammaPupil_Pupilg = get_opt(opts, 'ub_gammaPupil_Pupilg', 5.0);

thr0 = get_opt(opts, 'Pupil_thresh_fixed', 2.0);

% Build param space ONCE (we will overwrite bounds for thresholds after joint-learning)
[param0, lb, ub, idx] = make_param_space(opts, ...
    p0_Pupil, p0_CaMK, lb_Pupil, ub_Pupil, lb_CaMK, ub_CaMK, ...
    gammaPupil0, lb_gammaPupil, ub_gammaPupil, thr0, lb_thr, ub_thr);

%% [NEW] Load opto early + build joint signals
has_opto = false;
opto_Pupil = []; opto_CaMK = []; opto_CBV = [];
if isfile('optoData_camk.mat')
    S = load('optoData_camk.mat','optoData_camk');
    if isfield(S,'optoData_camk') && isfield(S.optoData_camk,'PreActive')
        opto_Pupil = S.optoData_camk.PreActive.Pupil_mean(:);
        opto_CaMK  = S.optoData_camk.PreActive.CaMK_mean(:);
        opto_CBV   = S.optoData_camk.PreActive.CBV_mean(:);
        nmin = min([numel(opto_Pupil), numel(opto_CaMK), numel(opto_CBV)]);
        if nmin > 10
            opto_Pupil = opto_Pupil(1:nmin);
            opto_CaMK  = opto_CaMK(1:nmin);
            opto_CBV   = opto_CBV(1:nmin);
            has_opto   = true;
        end
    end
end

%% [NEW] Jointly learn thresholds (model + opto), then freeze
% We optimize ONLY thresholds (Pupil +/-; and CaMK neg-thr if used) on concatenated data,
% keeping kernels at p0. Then we FIX those thresholds by setting lb=ub=learned value.
if has_opto
    % Build concatenated training blocks (no NaNs)
    Pupil_joint = [Pupil;  opto_Pupil];
    CaMK_joint  = [CaMK;   opto_CaMK ];
    CBV_joint   = [CBV;    opto_CBV  ];

    % Choose which indices to free (thresholds only)
    free_mask = false(1,numel(param0));

    switch lower(opts.Pupil_NL_shape)
        case 'bilateral_hill'
            if isfield(idx,'thrPupil_pos') && ~isempty(idx.thrPupil_pos), free_mask(idx.thrPupil_pos) = true; end
            if isfield(idx,'thrPupil_Pupilg') && ~isempty(idx.thrPupil_Pupilg), free_mask(idx.thrPupil_Pupilg) = true; end
        otherwise
            if opts.use_Pupil_NL && isfield(idx,'thrPupil') && ~isempty(idx.thrPupil)
                free_mask(idx.thrPupil) = true;
            end
    end

    if opts.use_CaMK_NL && strcmpi(opts.CaMK_NL_shape,'hill_Pupilg') ...
            && opts.optimize_CaMK_threshold && isfield(idx,'thrCa_Pupilg') && ~isempty(idx.thrCa_Pupilg)
        free_mask(idx.thrCa_Pupilg) = true;
    end

    p_fixed = param0;
    p_free0 = p_fixed(free_mask);
    lb_free = lb(free_mask);
    ub_free = ub(free_mask);

    % objective over concatenated data; kernels from p0; only thresholds vary
    obj_thr = @(pfree) local_obj_thresholds_only(pfree, p_fixed, free_mask, ...
        Pupil_joint, CaMK_joint, CBV_joint, k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);

    opt_thr = optimoptions('fmincon','Algorithm','interior-point','Display','iter-detailed', ...
        'MaxIterations',1500,'MaxFunctionEvaluations',8e4,'OptimalityTolerance',1e-9,'StepTolerance',1e-12);

    p_free_fit = fmincon(obj_thr, p_free0, [], [], [], [], lb_free, ub_free, [], opt_thr);

    % Write learned thresholds back and FREEZE them by locking bounds
    param0(free_mask) = p_free_fit;

    % Lock bounds
    lb(free_mask) = p_free_fit;
    ub(free_mask) = p_free_fit;

    fprintf('\n==== JOINT THRESHOLDS (model+opto) ====\n');
    if isfield(idx,'thrPupil_pos') && ~isempty(idx.thrPupil_pos)
        fprintf('Pupil thr+  = %.4f\n', param0(idx.thrPupil_pos));
    end
    if isfield(idx,'thrPupil_Pupilg') && ~isempty(idx.thrPupil_Pupilg)
        fprintf('Pupil thr-  = %.4f\n', param0(idx.thrPupil_Pupilg));
    end
    if isfield(idx,'thrPupil') && ~isempty(idx.thrPupil)
        fprintf('Pupil thr   = %.4f\n', param0(idx.thrPupil));
    end
    if isfield(idx,'thrCa_Pupilg') && ~isempty(idx.thrCa_Pupilg)
        fprintf('CaMK thr-   = %.4f\n', param0(idx.thrCa_Pupilg));
    end
else
    fprintf('optoData_camk.mat not found or unusable — thresholds learned from modelData only.\n');
end

%% ---------------- Optimizer options ----------------
optz = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5, 'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

%% ---------------- Fit (unchanged, but uses frozen thr bounds) ----------------
fprintf('\n--- %s fit: kernels %s %s ---\n', upper(opts.fit_mode), ...
    tern(opts.use_Pupil_NL,'+ Pupil-NL',''), tern(opts.use_CaMK_NL,'+ CaMK-NL',''));

switch lower(opts.fit_mode)
    case 'joint'
        obj = @(p) objective_full(p, Pupil, CaMK, CBV, k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);
        p_fit = fmincon(obj, param0, [], [], [], [], lb, ub, [], optz);

    case 'sequential'
        [p0_Ca_ext, lb_Ca_ext, ub_Ca_ext] = pack_CaMK_only_vectors(p0_CaMK, lb_CaMK, ub_CaMK, opts);
        % Keep CaMK thr frozen if joint-learned
        if opts.use_CaMK_NL && strcmpi(opts.CaMK_NL_shape,'hill_Pupilg') ...
                && isfield(idx,'thrCa_Pupilg') && ~isempty(idx.thrCa_Pupilg)
            % If we locked it earlier (lb==ub), mirror that here if present in p0_Ca_ext
            if opts.optimize_CaMK_threshold && numel(p0_Ca_ext)>=6
                lb_Ca_ext(end) = param0(idx.thrCa_Pupilg);
                ub_Ca_ext(end) = param0(idx.thrCa_Pupilg);
            end
        end
        objC = @(pC) objective_CaMK_only(pC, CaMK, CBV, k_CaMK, filtp, trimf, padK, opts);
        p_fitC = fmincon(objC, p0_Ca_ext, [], [], [], [], lb_Ca_ext, ub_Ca_ext, [], optz);

        [~, CaMK_nl_step] = predict_CaMK_only(p_fitC, CaMK, k_CaMK, filtp, trimf, padK, opts);
        resid = CBV - CaMK_nl_step;

        [paramPupil0, lbPupil, ubPupil, idxPupil] = make_param_space_Pupil_only(opts, ...
            p0_Pupil, lb_Pupil, ub_Pupil, gammaPupil0, lb_gammaPupil, ub_gammaPupil, thr0, lb_thr, ub_thr);

        % Lock Pupil thresholds for Pupil-only step if we learned them jointly
        if strcmpi(opts.Pupil_NL_shape,'bilateral_hill') && opts.use_Pupil_NL
            if isfield(idx,'thrPupil_pos') && ~isempty(idx.thrPupil_pos) && isfield(idxPupil,'thrPupil_pos') && ~isempty(idxPupil.thrPupil_pos)
                lbPupil(idxPupil.thrPupil_pos) = param0(idx.thrPupil_pos);
                ubPupil(idxPupil.thrPupil_pos) = param0(idx.thrPupil_pos);
                paramPupil0(idxPupil.thrPupil_pos) = param0(idx.thrPupil_pos);
            end
            if isfield(idx,'thrPupil_Pupilg') && ~isempty(idx.thrPupil_Pupilg) && isfield(idxPupil,'thrPupil_Pupilg') && ~isempty(idxPupil.thrPupil_Pupilg)
                lbPupil(idxPupil.thrPupil_Pupilg) = param0(idx.thrPupil_Pupilg);
                ubPupil(idxPupil.thrPupil_Pupilg) = param0(idx.thrPupil_Pupilg);
                paramPupil0(idxPupil.thrPupil_Pupilg) = param0(idx.thrPupil_Pupilg);
            end
        else
            if opts.use_Pupil_NL && isfield(idx,'thrPupil') && ~isempty(idx.thrPupil) && isfield(idxPupil,'thrPupil') && ~isempty(idxPupil.thrPupil)
                lbPupil(idxPupil.thrPupil) = param0(idx.thrPupil);
                ubPupil(idxPupil.thrPupil) = param0(idx.thrPupil);
                paramPupil0(idxPupil.thrPupil) = param0(idx.thrPupil);
            end
        end

        objPupil = @(pP) objective_Pupil_only(pP, resid, Pupil, k_Pupil, filtp, trimf, padK, opts, idxPupil);
        p_fitPupil = fmincon(objPupil, paramPupil0, [], [], [], [], lbPupil, ubPupil, [], optz);

        p_fit = merge_Pupil_with_CaMK(p_fitPupil, p_fitC, opts, idx);

        if opts.enable_joint_refiPupil_after_sequential
            fprintf('\n--- Refining CaMK kernel only (Pupil & CaMK-NL frozen) ---\n');
            p_fit = refiPupil_CaMKKERPupilL_only_joint(p_fit, Pupil, CaMK, CBV, ...
                k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx, lb, ub);
        end
    otherwise
        error('Unknown fit_mode: %s', opts.fit_mode);
end

%% ---------------- Predictions & components (train) ----------------
[pred_lin, pred_nl, parts, thrPupil] = predict_full(p_fit, Pupil, CaMK, ...
    k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);

Pupil_lin   = parts.Pupil_lin;   CaMK_lin = parts.CaMK_lin;
Pupil_nl    = parts.Pupil_nl;    CaMK_nl  = parts.CaMK_nl;
hPupil      = parts.hPupil;      hC       = parts.hC;

r_lin = corr(CBV, pred_lin, 'rows','complete');
r_nl  = corr(CBV, pred_nl,  'rows','complete');

%% ---------------- Print learned parameters ----------------
fprintf('\n==== MODEL SUMMARY ====\n');
fprintf('Fit mode                 : %s\n', opts.fit_mode);
fprintf('use_Pupil_NL            : %d\n', opts.use_Pupil_NL);
fprintf('use_CaMK_NL             : %d\n', opts.use_CaMK_NL);
fprintf('Pupil   kernel: amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.Pupil));
fprintf('CaMK kernel  : amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.CaMK));

switch lower(opts.Pupil_NL_shape)
    case {'hill','inverse','logistic'}
        if opts.use_Pupil_NL
            fprintf('Pupil gamma (slope)     : %.4f\n', p_fit(idx.gammaPupil));
            if isfield(idx,'thrPupil') && ~isempty(idx.thrPupil)
                fprintf('Pupil threshold         : %.4f (frozen by joint-learn)\n', p_fit(idx.thrPupil));
            else
                fprintf('Pupil threshold (fixed) : %.4f\n', opts.Pupil_thresh_fixed);
            end
        end
    case 'bilateral_hill'
        if opts.use_Pupil_NL
            fprintf('Pupil pos  thr=%.4f, gamma=%.4f\n', p_fit(idx.thrPupil_pos), p_fit(idx.gammaPupil_pos));
            fprintf('Pupil neg  thr=%.4f, gamma=%.4f\n', p_fit(idx.thrPupil_Pupilg), p_fit(idx.gammaPupil_Pupilg));
        end
end

if opts.use_CaMK_NL
    switch lower(opts.CaMK_NL_shape)
        case 'hill_Pupilg'
            thrCa = tern(isfield(idx,'thrCa_Pupilg') && ~isempty(idx.thrCa_Pupilg), p_fit(idx.thrCa_Pupilg), opts.CaMK_thresh_fixed);
            fprintf('CaMK neg-Hill: thr=%.4f, gamma=%.4f\n', thrCa, p_fit(idx.gammaCa_Pupilg));
        case 'softsat'
            fprintf('CaMK softsat delta=%.4f\n', p_fit(idx.deltaCa));
    end
end
fprintf('Training r_lin=%.3f | r_nl=%.3f\n', r_lin, r_nl);
fprintf('Total free parameters    : %d\n', numel(p_fit));

%% ---------- Kernels (modelData) ----------
figure('Name','Kernels','NumberTitle','off');
plot(t_kernel, parts.hPupil,'-','Color',COL_Pupil,'LineWidth',2); hold on;
plot(t_kernel, parts.hC,    '-','Color',COL_CaMK,'LineWidth',2);
xlabel('Lag (s)'); ylabel('Kernel amplitude'); grid on; axis square;
legend('Pupil','CaMK','Location','northeast'); title('Fitted kernels');

%% ---------- Training fit on modelData ----------
figure('Name','Training Fit (modelData)','NumberTitle','off');
hold on;
if ~isempty(CI95) && any(CI95~=0)
    tt = t(:).';
    fill([tt fliplr(tt)], [(CBV+CI95).' fliplr((CBV-CI95).')], ...
         COL_CBV,'EdgeColor','none','FaceAlpha',0.25);
end
plot(t, CBV,      '-',  'Color',COL_CBV,  'LineWidth',1.6);
plot(t, pred_lin, '--', 'Color',COL_LIN,  'LineWidth',1.2);
plot(t, pred_nl,  '-',  'Color',COL_PRED, 'LineWidth',1.8);
plot(t, parts.Pupil_nl, '-',  'Color',COL_Pupil, 'LineWidth',1.1);
plot(t, parts.CaMK_nl,  '-',  'Color',COL_CaMK,  'LineWidth',1.1);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
title(sprintf('Training: r_{lin}=%.2f, r_{nl}=%.2f', corr(CBV,pred_lin,'rows','complete'), corr(CBV,pred_nl,'rows','complete')));
legend({'CBV 95% CI','CBV','Pred Linear','Pred Nonlinear','Pupil comp','CaMK comp'}, 'Location','best');
grid on; axis square; xlim([t(1) t(end)]);

%% ---------- Pupil nonlinearity curve (if used) ----------
if opts.use_Pupil_NL
    figure('Name','Pupil Nonlinearity','NumberTitle','off');
    Pupil_vals = linspace(min(Pupil), max(Pupil), 400).';
    switch lower(opts.Pupil_NL_shape)
        case 'hill'
            gammaP = p_fit(idx.gammaPupil);
            thrP   = tern(isfield(idx,'thrPupil') && ~isempty(idx.thrPupil), p_fit(idx.thrPupil), opts.Pupil_thresh_fixed);
            Ppos   = max(Pupil_vals,0);
            scale  = 1 ./ (1 + (Ppos ./ max(thrP,1e-6)).^gammaP);
            ttl = sprintf('Hill: thr=%.2f, \\gamma=%.2f', thrP, gammaP);

        case 'bilateral_hill'
            gp = p_fit(idx.gammaPupil_pos); tp = p_fit(idx.thrPupil_pos);
            gn = p_fit(idx.gammaPupil_Pupilg); tn = p_fit(idx.thrPupil_Pupilg);
            Ppos = max(Pupil_vals,0); Pneg = max(-Pupil_vals,0);
            scale_pos = 1 ./ (1 + (Ppos ./ max(tp,1e-6)).^gp);
            scale_neg = 1 ./ (1 + (Pneg ./ max(tn,1e-6)).^gn);
            scale = ones(size(Pupil_vals));
            maskp = Pupil_vals >= 0;
            scale(maskp)  = scale_pos(maskp);
            scale(~maskp) = scale_neg(~maskp);
            ttl = sprintf('Bilateral Hill: thr+ %.2f (\\gamma=%.2f), thr- %.2f (\\gamma=%.2f)', tp, gp, tn, gn);

        case 'inverse'
            gammaP = p_fit(idx.gammaPupil);
            thrP   = tern(isfield(idx,'thrPupil') && ~isempty(idx.thrPupil), p_fit(idx.thrPupil), opts.Pupil_thresh_fixed);
            comp   = max(Pupil_vals - thrP, 0);
            scale  = 1 ./ (1 + gammaP .* comp);
            ttl = sprintf('Inverse: thr=%.2f, \\gamma=%.2f', thrP, gammaP);

        case 'logistic'
            gammaP = p_fit(idx.gammaPupil);
            thrP   = tern(isfield(idx,'thrPupil') && ~isempty(idx.thrPupil), p_fit(idx.thrPupil), opts.Pupil_thresh_fixed);
            scale  = 1 ./ (1 + exp(gammaP*(Pupil_vals - thrP)));
            ttl = sprintf('Logistic: thr=%.2f, \\gamma=%.2f', thrP, gammaP);
        otherwise
            error('Unknown opts.Pupil_NL_shape');
    end
    plot(Pupil_vals, scale, 'k','LineWidth',2);
    xlabel('Raw Pupil (a.u.)'); ylabel('Gain scaling'); title(ttl);
    grid on; axis square;
end

%% ---------- CaMK negative-side NL (if used) ----------
if opts.use_CaMK_NL && strcmpi(opts.CaMK_NL_shape,'hill_Pupilg')
    figure('Name','CaMK Negative-side Nonlinearity','NumberTitle','off');
    Ca_vals = linspace(min(CaMK), max(CaMK), 400).';
    gN  = p_fit(idx.gammaCa_Pupilg);
    tN  = tern(isfield(idx,'thrCa_Pupilg') && ~isempty(idx.thrCa_Pupilg), p_fit(idx.thrCa_Pupilg), opts.CaMK_thresh_fixed);
    negmag = max(-Ca_vals,0);
    scaleN = 1 ./ (1 + (negmag ./ max(tN,1e-6)).^gN);
    plot(Ca_vals, scaleN, 'k','LineWidth',2);
    xlabel('Raw CaMK (a.u.)'); ylabel('Gain scaling');
    title(sprintf('CaMK hill-neg: thr=%.2f, \\gamma=%.2f', tN, gN));
    grid on; axis square;
end

%% ---------- Sleep transitions (testData.mat) ----------
if isfile('testData.mat')
    load('testData.mat','testData');
    trans_types = fieldnames(testData);
    nshow = min(numel(trans_types),4);
    figure('Name','Sleep Transitions','NumberTitle','off');
    for i = 1:nshow
        trans = trans_types{i};
        Pt = testData.(trans).Pupil(:);
        Ct = testData.(trans).CaMK(:);
        Yt = testData.(trans).CBV(:);
        if isfield(testData.(trans),'CBV_CI95') && ~isempty(testData.(trans).CBV_CI95)
            CI = testData.(trans).CBV_CI95(:);
        else
            CI = zeros(size(Yt));
        end

        % Align lengths if needed
        nmin = min([numel(Pt), numel(Ct), numel(Yt), numel(CI)]);
        Pt = Pt(1:nmin); Ct = Ct(1:nmin); Yt = Yt(1:nmin); CI = CI(1:nmin);

        [Ylin, Ynl, parts_t] = predict_full(p_fit, Pt, Ct, k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);
        rlin = corr(Yt, Ylin, 'rows','complete');
        rnl  = corr(Yt, Ynl,  'rows','complete');

        tt = ((1:nmin)/fs) - 30;
        subplot(2,2,i);
        hold on;
        if any(CI~=0)
            fill([tt fliplr(tt)], [(Yt+CI).' fliplr((Yt-CI).')], COL_CBV, 'EdgeColor','none','FaceAlpha',0.25);
        end
        plot(tt, Yt,    '-',  'Color',COL_CBV,  'LineWidth',1.4);
        plot(tt, Ylin,  '--', 'Color',COL_LIN,  'LineWidth',1.2);
        plot(tt, Ynl,   '-',  'Color',COL_PRED, 'LineWidth',1.5);
        plot(tt, parts_t.Pupil_nl, '-', 'Color',COL_Pupil, 'LineWidth',1.0);
        plot(tt, parts_t.CaMK_nl,  '-', 'Color',COL_CaMK,  'LineWidth',1.0);
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); grid on; axis square;
        title(sprintf('%s: r_{lin}=%.2f | r_{nl}=%.2f', strrep(trans,'_','\_'), rlin, rnl));
        if i==1
            legend('CBV 95% CI','CBV','Pred Linear','Pred Nonlinear','Pupil comp','CaMK comp', 'Location','best'); legend boxoff;
        end
    end
end

%% ===================== OptoData test =====================
% [CHANGED] No re-fit. We just evaluate with p_fit (thresholds already learned jointly).
if has_opto
    fs_opto = opts.fs;
    nmin    = min([numel(opto_Pupil), numel(opto_CaMK), numel(opto_CBV)]);
    opto_Pupil = opto_Pupil(1:nmin);
    opto_CaMK  = opto_CaMK(1:nmin);
    opto_CBV   = opto_CBV(1:nmin);
    t_opto  = (1:nmin)/fs_opto;

    [pred_lin_o, pred_nl_o, parts_o] = predict_full(p_fit, opto_Pupil, opto_CaMK, ...
        k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);

    Pupil_nl_o   = parts_o.Pupil_nl;
    CaMK_nl_o    = parts_o.CaMK_nl;
    r_lin_o  = corr(opto_CBV, pred_lin_o, 'rows','complete');
    r_nl_o   = corr(opto_CBV, pred_nl_o,  'rows','complete');
    rmse_lin = sqrt(mean((opto_CBV - pred_lin_o).^2,'omitnan'));
    rmse_nl  = sqrt(mean((opto_CBV - pred_nl_o ).^2,'omitnan'));

    fprintf('\n--- OptoData (no refit; uses joint-learned thresholds) ---\n');
    fprintf('r_lin = %.3f, r_nl = %.3f | RMSE_lin = %.3f, RMSE_nl = %.3f\n', ...
            r_lin_o, r_nl_o, rmse_lin, rmse_nl);

    figure('Name','OptoData: CBV model fit','NumberTitle','off','Position',[120 120 980 420]);
    hold on; axis square;
    plot(t_opto, opto_CBV, '-', 'Color', COL_CBV, 'LineWidth', 1.6);
    plot(t_opto, pred_lin_o, '--', 'Color', COL_LIN,  'LineWidth', 1.4);
    plot(t_opto, pred_nl_o,  '-',  'Color', COL_PRED, 'LineWidth', 1.8);
    plot(t_opto, Pupil_nl_o, '-',  'Color', COL_Pupil, 'LineWidth', 1.2);
    plot(t_opto, CaMK_nl_o,  '-',  'Color', COL_CaMK,  'LineWidth', 1.2);
    xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
    title(sprintf('OptoData (thresholds joint-learned): r_{lin}=%.2f | r_{nl}=%.2f (RMSE_{nl}=%.3f)', r_lin_o, r_nl_o, rmse_nl));
    legend({'CBV','Pred Linear','Pred Nonlinear','Pupil comp','CaMK comp'}, 'Location','best');
    grid on; xlim([t_opto(1) t_opto(end)]);
else
    fprintf('OptoData not available — skipped OptoData evaluation.\n');
end

%% ============================================================
%  Helper functions (NEW local objective + your originals)
% ============================================================
function J = local_obj_thresholds_only(p_free, p_fixed, free_mask, ...
    Pupil, CaMK, CBV, k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx)
% Insert the free thresholds into the full vector (kernels remain at p0)
p = p_fixed;
p(free_mask) = p_free;
[~, pred_nl] = predict_full(p, Pupil, CaMK, k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end
function v = get_opt(s, field, dflt)
% Minimal safe-get for options fields used across helpers.
% Returns s.(field) when it exists and is non-empty; otherwise returns dflt.
    if isfield(s, field) && ~isempty(s.(field))
        v = s.(field);
    else
        v = dflt;
    end
end


function [p0, lb, ub, idx] = make_param_space(opts, ...
    p0_Pupil, p0_Ca, lb_Pupil, ub_Pupil, lb_Ca, ub_Ca, ...
    gammaPupil0, lb_gammaPupil, ub_gammaPupil, thr0, lb_thr, ub_thr)
% Assemble parameter vector and bounds; record indices in idx.*
vec = []; L = []; U = []; idx = struct();

% Pupil kernel (4)
idx.Pupil = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_Pupil]; L = [L, lb_Pupil]; U = [U, ub_Pupil];
% CaMK kernel (4)
idx.CaMK = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_Ca]; L = [L, lb_Ca]; U = [U, ub_Ca];

% Pupil NL parameters
switch lower(opts.Pupil_NL_shape)
    case {'inverse','hill','logistic'}
        if opts.use_Pupil_NL
            idx.gammaPupil = numel(vec)+1; vec = [vec, gammaPupil0]; L = [L, lb_gammaPupil]; U = [U, ub_gammaPupil];
            if opts.optimize_Pupil_threshold
                idx.thrPupil = numel(vec)+1; vec = [vec, thr0]; L = [L, lb_thr]; U = [U, ub_thr];
            else
                idx.thrPupil = [];
            end
        else
            idx.gammaPupil = []; idx.thrPupil = [];
        end

    case 'bilateral_hill'
        if opts.use_Pupil_NL
            % pull user-defined bounds (falls back to safe defaults)
            lb_gpos = get_opt(opts, 'lb_gammaPupil_pos', 0.0);  ub_gpos = get_opt(opts, 'ub_gammaPupil_pos', 3.0);
            lb_tpos = get_opt(opts, 'lb_thrPupil_pos',   0.1);  ub_tpos = get_opt(opts, 'ub_thrPupil_pos',   3.0);
            lb_gneg = get_opt(opts, 'lb_gammaPupil_Pupilg', 0.0);  ub_gneg = get_opt(opts, 'ub_gammaPupil_Pupilg', 3.0);
            lb_tneg = get_opt(opts, 'lb_thrPupil_Pupilg',   0.1);  ub_tneg = get_opt(opts, 'ub_thrPupil_Pupilg',   3.0);

            % >>> FIXED: write these indices into idx (not idxPupil) <<<
            idx.gammaPupil_pos = numel(vec)+1; vec = [vec, 1.5]; L = [L, lb_gpos]; U = [U, ub_gpos];
            idx.thrPupil_pos   = numel(vec)+1; vec = [vec, 0.8]; L = [L, lb_tpos]; U = [U, ub_tpos];

            idx.gammaPupil_Pupilg = numel(vec)+1; vec = [vec, 1.5]; L = [L, lb_gneg]; U = [U, ub_gneg];
            idx.thrPupil_Pupilg   = numel(vec)+1; vec = [vec, 0.8]; L = [L, lb_tneg]; U = [U, ub_tneg];
        else
            idx.gammaPupil_pos = []; idx.thrPupil_pos = []; idx.gammaPupil_Pupilg = []; idx.thrPupil_Pupilg = [];
        end

    otherwise
        error('Unknown opts.Pupil_NL_shape: %s', opts.Pupil_NL_shape);
end

% CaMK NL parameters
if opts.use_CaMK_NL
    switch lower(opts.CaMK_NL_shape)
        case 'hill_Pupilg'
            idx.gammaCa_Pupilg = numel(vec)+1; vec = [vec, opts.CaMK_gamma_Pupilg0];
            L = [L, opts.lb_CaMK_gamma_Pupilg]; U = [U, opts.ub_CaMK_gamma_Pupilg];
            if opts.optimize_CaMK_threshold
                idx.thrCa_Pupilg = numel(vec)+1; vec = [vec, opts.CaMK_thr_Pupilg0];
                L = [L, opts.lb_CaMK_thr_Pupilg]; U = [U, opts.ub_CaMK_thr_Pupilg];
            else
                idx.thrCa_Pupilg = [];
            end
            idx.deltaCa = []; % not used in hill_Pupilg mode

        case 'softsat'
            idx.deltaCa = numel(vec)+1; vec = [vec, opts.deltaCa0];
            L = [L, opts.lb_deltaCa]; U = [U, opts.ub_deltaCa];
            idx.gammaCa_Pupilg = []; idx.thrCa_Pupilg = [];

        otherwise
            error('Unknown opts.CaMK_NL_shape: %s', opts.CaMK_NL_shape);
    end
else
    idx.gammaCa_Pupilg = []; idx.thrCa_Pupilg = []; idx.deltaCa = [];
end

p0 = vec; lb = L; ub = U;
end

function [p0_Pupil, lb_Pupil, ub_Pupil, idxPupil] = make_param_space_Pupil_only(opts, ...
    p0_Pupil_full, lb_Pupil_full, ub_Pupil_full, gammaPupil0, lb_gammaPupil, ub_gammaPupil, thr0, lb_thr, ub_thr)
% For sequential step 2: only Pupil kernel (+ optional Pupil NL) are optimized.
vec = []; L = []; U = []; idxPupil = struct();

idxPupil.Pupil = (numel(vec)+1):(numel(vec)+4);
vec = [vec, p0_Pupil_full]; L = [L, lb_Pupil_full]; U = [U, ub_Pupil_full];

switch lower(opts.Pupil_NL_shape)
    case {'inverse','hill','logistic'}
        if opts.use_Pupil_NL
            idxPupil.gammaPupil = numel(vec)+1; vec = [vec, gammaPupil0]; L = [L, lb_gammaPupil]; U = [U, ub_gammaPupil];
            if opts.optimize_Pupil_threshold
                idxPupil.thrPupil = numel(vec)+1; vec = [vec, thr0]; L = [L, lb_thr]; U = [U, ub_thr];
            else
                idxPupil.thrPupil = []; % fixed
            end
        else
            idxPupil.gammaPupil = []; idxPupil.thrPupil = [];
        end

    case 'bilateral_hill'
        if opts.use_Pupil_NL
            % pull user-defined bounds (falls back to safe defaults)
            lb_gpos = get_opt(opts, 'lb_gammaPupil_pos', 0.0);  ub_gpos = get_opt(opts, 'ub_gammaPupil_pos', 3.0);
            lb_tpos = get_opt(opts, 'lb_thrPupil_pos',   0.1);  ub_tpos = get_opt(opts, 'ub_thrPupil_pos',   3.0);
            lb_gneg = get_opt(opts, 'lb_gammaPupil_Pupilg', 0.0);  ub_gneg = get_opt(opts, 'ub_gammaPupil_Pupilg', 3.0);
            lb_tneg = get_opt(opts, 'lb_thrPupil_Pupilg',   0.1);  ub_tneg = get_opt(opts, 'ub_thrPupil_Pupilg',   3.0);

            idxPupil.gammaPupil_pos = numel(vec)+1; vec=[vec, 1.5]; L=[L, lb_gpos]; U=[U, ub_gpos];
            idxPupil.thrPupil_pos   = numel(vec)+1; vec=[vec, 0.8]; L=[L, lb_tpos]; U=[U, ub_tpos];

            idxPupil.gammaPupil_Pupilg = numel(vec)+1; vec=[vec, 1.5]; L=[L, lb_gneg]; U=[U, ub_gneg];
            idxPupil.thrPupil_Pupilg   = numel(vec)+1; vec=[vec, 0.8]; L=[L, lb_tneg]; U=[U, ub_tneg];
        else
            idxPupil.gammaPupil_pos = []; idxPupil.thrPupil_pos = []; idxPupil.gammaPupil_Pupilg = []; idxPupil.thrPupil_Pupilg = [];
        end

    otherwise
        error('Unknown opts.Pupil_NL_shape: %s', opts.Pupil_NL_shape);
end

p0_Pupil = vec; lb_Pupil = L; ub_Pupil = U;
end

function [p0_Ca_ext, lb_Ca_ext, ub_Ca_ext] = pack_CaMK_only_vectors(p0_CaMK, lb_CaMK, ub_CaMK, opts)
% Extend CaMK vectors for CaMK-only optimization to include NL parameters
switch lower(opts.CaMK_NL_shape)
    case 'hill_Pupilg'
        if opts.use_CaMK_NL
            if opts.optimize_CaMK_threshold
                p0_Ca_ext = [p0_CaMK, opts.CaMK_gamma_Pupilg0, opts.CaMK_thr_Pupilg0];
                lb_Ca_ext = [lb_CaMK, opts.lb_CaMK_gamma_Pupilg, opts.lb_CaMK_thr_Pupilg];
                ub_Ca_ext = [ub_CaMK, opts.ub_CaMK_gamma_Pupilg, opts.ub_CaMK_thr_Pupilg];
            else
                p0_Ca_ext = [p0_CaMK, opts.CaMK_gamma_Pupilg0];
                lb_Ca_ext = [lb_CaMK, opts.lb_CaMK_gamma_Pupilg];
                ub_Ca_ext = [ub_CaMK, opts.ub_CaMK_gamma_Pupilg];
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
% pC packs: [CaMK(4), gammaNeg?, thrNeg?] for 'hill_Pupilg' OR [CaMK(4), deltaCa] for 'softsat'
[~, CaMK_nl] = predict_CaMK_only(pC, CaMK, k_CaMK, filtp, trimf, padK, opts);
res = CaMK_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_full(p, Pupil, CaMK, CBV, k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx)
[~, pred_nl] = predict_full(p, Pupil, CaMK, k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_Pupil_only(pPupilpart, resid, Pupil, k_Pupil, filtp, trimf, padK, opts, idxPupil)
% Fit Pupil (+Pupil NL) to a residual (no CaMK contribution here)
[~, pred_nl] = predict_Pupil_only(pPupilpart, Pupil, k_Pupil, filtp, trimf, padK, opts, idxPupil);
res = pred_nl - resid;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function [pred_lin, pred_nl, parts, thrPupil] = predict_full(p, Pupil, CaMK, k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx)
% Compute linear and nonlinear CBV predictions

% --- Unpack kernels ---
pPupil = p(idx.Pupil);
pC  = p(idx.CaMK);
hPupil = k_Pupil(pPupil);
hC  = k_CaMK(pC);

% --- Linear convolution components ---
Pupil_lin   = trimf(filtp(hPupil, Pupil,   padK), padK);
CaMK_lin = trimf(filtp(hC,  CaMK, padK), padK);

% --- Initialize nonlinear components ---
Pupil_nl   = Pupil_lin;
CaMK_nl = CaMK_lin;

% --- Pupil Nonlinearity ---
thrPupil = NaN; % legacy (for hill)
if opts.use_Pupil_NL
    Pupil_raw = Pupil(:);
    switch lower(opts.Pupil_NL_shape)
        case 'inverse'
            gammaPupil = p(idx.gammaPupil);
            thrPupil   = tern(opts.optimize_Pupil_threshold, p(idx.thrPupil), opts.Pupil_thresh_fixed);
            comp    = max(Pupil_raw - thrPupil, 0);
            scale   = 1 ./ (1 + gammaPupil .* comp);
        case 'hill'
            gammaPupil = p(idx.gammaPupil);
            thrPupil   = tern(opts.optimize_Pupil_threshold, p(idx.thrPupil), opts.Pupil_thresh_fixed);
            Pupil_pos  = max(Pupil_raw, 0);
            scale   = 1 ./ (1 + (Pupil_pos ./ max(thrPupil,1e-6)).^gammaPupil);
        case 'logistic'
            gammaPupil = p(idx.gammaPupil);
            thrPupil   = tern(opts.optimize_Pupil_threshold, p(idx.thrPupil), opts.Pupil_thresh_fixed);
            scale   = 1 ./ (1 + exp(gammaPupil * (Pupil_raw - thrPupil)));
        case 'bilateral_hill'
            gamma_pos = p(idx.gammaPupil_pos); thr_pos = p(idx.thrPupil_pos);
            gamma_Pupilg = p(idx.gammaPupil_Pupilg); thr_Pupilg = p(idx.thrPupil_Pupilg);
            Pupil_pos  = max(Pupil_raw,0);
            Pupil_Pupilgm = max(-Pupil_raw,0);
            scale_pos = 1 ./ (1 + (Pupil_pos ./ max(thr_pos,1e-6)).^gamma_pos);
            scale_Pupilg = 1 ./ (1 + (Pupil_Pupilgm ./ max(thr_Pupilg,1e-6)).^gamma_Pupilg);
            scale = ones(size(Pupil_raw));
            posix = Pupil_raw >= 0;
            scale(posix)  = scale_pos(posix);
            scale(~posix) = scale_Pupilg(~posix);
        otherwise
            error('Unknown opts.Pupil_NL_shape: %s', opts.Pupil_NL_shape);
    end
    Pupil_nl = Pupil_lin .* scale;
end

% --- CaMK Nonlinearity ---
if opts.use_CaMK_NL
    switch lower(opts.CaMK_NL_shape)
        case 'hill_Pupilg'
            Ca_raw   = CaMK(:);
            gammaNeg = p(idx.gammaCa_Pupilg);
            if isfield(idx,'thrCa_Pupilg') && ~isempty(idx.thrCa_Pupilg)
                thrNeg = p(idx.thrCa_Pupilg);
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
pred_lin = Pupil_lin + CaMK_lin;
pred_nl  = Pupil_nl  + CaMK_nl;

% --- Return parts ---
parts = struct('Pupil_lin',Pupil_lin,'CaMK_lin',CaMK_lin,...
               'Pupil_nl',Pupil_nl,'CaMK_nl',CaMK_nl,...
               'hPupil',hPupil,'hC',hC);
end

function [Pupil_lin, Pupil_nl] = predict_Pupil_only(pPupilpart, Pupil, k_Pupil, filtp, trimf, padK, opts, idxPupil)
% Predict Pupil contribution alone using Pupil-only parameterization
pPupil = pPupilpart(idxPupil.Pupil);
hPupil = k_Pupil(pPupil);
Pupil_lin   = trimf(filtp(hPupil, Pupil, padK), padK);
Pupil_nl    = Pupil_lin;

if opts.use_Pupil_NL
    Pupil_raw = Pupil;
    switch lower(opts.Pupil_NL_shape)
        case 'bilateral_hill'
            gamma_pos = pPupilpart(idxPupil.gammaPupil_pos); thr_pos = pPupilpart(idxPupil.thrPupil_pos);
            gamma_Pupilg = pPupilpart(idxPupil.gammaPupil_Pupilg); thr_Pupilg = pPupilpart(idxPupil.thrPupil_Pupilg);
            Pupil_pos  = max(Pupil_raw,0);
            Pupil_Pupilgm = max(-Pupil_raw,0);
            scale_pos = 1 ./ (1 + (Pupil_pos ./ max(thr_pos,1e-6)).^gamma_pos);
            scale_Pupilg = 1 ./ (1 + (Pupil_Pupilgm ./ max(thr_Pupilg,1e-6)).^gamma_Pupilg);
            scale = ones(size(Pupil_raw));
            posix = Pupil_raw >= 0;
            scale(posix)  = scale_pos(posix);
            scale(~posix) = scale_Pupilg(~posix);
        otherwise
            gammaPupil = pPupilpart(idxPupil.gammaPupil);
            thrPupil   = tern(opts.optimize_Pupil_threshold, pPupilpart(idxPupil.thrPupil), opts.Pupil_thresh_fixed);
            Pupil_pos  = max(Pupil_raw, 0);
            scale   = 1 ./ (1 + (Pupil_pos ./ max(thrPupil,1e-6)).^gammaPupil);
    end
    Pupil_nl = Pupil_lin .* scale;
end
end

function [CaMK_lin, CaMK_nl] = predict_CaMK_only(pC, CaMK, k_CaMK, filtp, trimf, padK, opts)
% pC packs: [CaMK(4), gammaNeg?, thrNeg?] for 'hill_Pupilg' OR [CaMK(4), deltaCa] for 'softsat'
hC       = k_CaMK(pC(1:4));
CaMK_lin = trimf(filtp(hC, CaMK, padK), padK);
CaMK_nl  = CaMK_lin;

if opts.use_CaMK_NL
    switch lower(opts.CaMK_NL_shape)
        case 'hill_Pupilg'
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

function p_full = merge_Pupil_with_CaMK(pPupilpart, pC_ext, opts, idxFull)
% Build a full parameter vector by inserting CaMK (kernel + NL) and Pupil-only piece.
n_full = compute_nfull(idxFull);
p_full = zeros(1, n_full);

% Place CaMK kernel
p_full(idxFull.CaMK) = pC_ext(1:4);

% Place CaMK NL params
if opts.use_CaMK_NL
    switch lower(opts.CaMK_NL_shape)
        case 'hill_Pupilg'
            if isfield(idxFull,'gammaCa_Pupilg') && ~isempty(idxFull.gammaCa_Pupilg)
                p_full(idxFull.gammaCa_Pupilg) = pC_ext(5);
            end
            if isfield(idxFull,'thrCa_Pupilg') && ~isempty(idxFull.thrCa_Pupilg) && numel(pC_ext) >= 6 && opts.optimize_CaMK_threshold
                p_full(idxFull.thrCa_Pupilg) = pC_ext(6);
            end
        case 'softsat'
            if isfield(idxFull,'deltaCa') && ~isempty(idxFull.deltaCa)
                p_full(idxFull.deltaCa) = pC_ext(5);
            end
    end
end

% Map Pupil-only layout
[~, ~, ~, idxPupilonly] = make_param_space_Pupil_only(opts, zeros(1,4), zeros(1,4), zeros(1,4), 0,0,0, 0,0,0);
% Pupil kernel
p_full(idxFull.Pupil) = pPupilpart(idxPupilonly.Pupil);
% Pupil NL params
if strcmpi(opts.Pupil_NL_shape,'bilateral_hill') && opts.use_Pupil_NL
    flds = {'gammaPupil_pos','thrPupil_pos','gammaPupil_Pupilg','thrPupil_Pupilg'};
    for ii = 1:numel(flds)
        f = flds{ii};
        if isfield(idxFull,f) && ~isempty(idxFull.(f)) && isfield(idxPupilonly,f) && ~isempty(idxPupilonly.(f))
            p_full(idxFull.(f)) = pPupilpart(idxPupilonly.(f));
        end
    end
else
    if opts.use_Pupil_NL && isfield(idxFull,'gammaPupil') && ~isempty(idxFull.gammaPupil)
        p_full(idxFull.gammaPupil) = pPupilpart(idxPupilonly.gammaPupil);
        if opts.optimize_Pupil_threshold && isfield(idxFull,'thrPupil') && ~isempty(idxFull.thrPupil)
            p_full(idxFull.thrPupil) = pPupilpart(idxPupilonly.thrPupil);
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

function p_fit_out = refiPupil_CaMKKERPupilL_only_joint(p_in, Pupil, CaMK, CBV, ...
    k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx, lb, ub)
% Post-sequential joint refinement of CaMK kernel ONLY (Pupil and CaMK-NL fixed)
fprintf('Refining CaMK kernel only (freeing 4 parameters)...\n');

nP = numel(p_in);
free_mask = false(1, nP);
free_mask(idx.CaMK) = true;          % only kernel

% Extract bounds and starting point for the kernel params
lb_free = lb(free_mask);
ub_free = ub(free_mask);
p0_free = p_in(free_mask);

% Wrapper objective: rebuild full p with updated CaMK kernel and evaluate full model
obj = @(p_free) obj_refiPupil_CaMKkernel(p_free, p_in, free_mask, Pupil, CaMK, CBV, ...
    k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);

optz_refine = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',1000, ...
    'MaxFunctionEvaluations',1e5, 'OptimalityTolerance',1e-7, ...
    'StepTolerance',1e-9);

p_free_fit = fmincon(obj, p0_free, [], [], [], [], lb_free, ub_free, [], optz_refine);

p_fit_out = p_in;
p_fit_out(free_mask) = p_free_fit;
fprintf('CaMK kernel-only refinement done.\n');
end

function J = obj_refiPupil_CaMKkernel(p_free, p_fixed, free_mask, Pupil, CaMK, CBV, ...
    k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx)
p_full = p_fixed;
p_full(free_mask) = p_free;
[~, pred_nl] = predict_full(p_full, Pupil, CaMK, k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function y = sympad(x, n)
% symmetric pad by n samples on each side
x = x(:);
if n <= 0, y = x; return; end
y = [flipud(x(1:n)); x; flipud(x(max(end-n+1,1):end))];
end

function s = tern(cond, a, b)
if cond, s = a; else, s = b; end
end

function p_out = refit_Pupil_NL_on_opto_all_sides(p_base, Pupil_opto, Ca_opto, CBV_opto, ...
    k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx)
% Refit Pupil nonlinearity on OptoData.
% 'hill'           -> free [gammaPupil, thrPupil]
% 'bilateral_hill' -> free [gammaPupil_pos, thrPupil_pos, gammaPupil_Pupilg, thrPupil_Pupilg]
% Kernels and CaMK NL remain fixed.

if ~opts.use_Pupil_NL, p_out = p_base; return; end

p0 = []; lb = []; ub = []; map = struct();

switch lower(opts.Pupil_NL_shape)
    case 'hill'
        map.gamma = numel(p0)+1; p0(end+1) = p_base(idx.gammaPupil); lb(end+1)=0.0;  ub(end+1)=10.0;
        map.thr   = numel(p0)+1;
        % always re-learn thr from opto, regardless of training flag
        p0(end+1) = (isfield(idx,'thrPupil') && ~isempty(idx.thrPupil)) * p_base(idx.thrPupil) + ...
                    (~(isfield(idx,'thrPupil') && ~isempty(idx.thrPupil))) * max(0.2,median(abs(Pupil_opto)));
        lb(end+1)=0.001; ub(end+1)=10.0;

    case 'bilateral_hill'
        % Positive side
        map.gamma_pos = numel(p0)+1; p0(end+1) = p_base(idx.gammaPupil_pos); lb(end+1)=0.0;  ub(end+1)=10.0;
        map.thr_pos   = numel(p0)+1; p0(end+1) = p_base(idx.thrPupil_pos);   lb(end+1)=0.05; ub(end+1)=10.0;
        % Negative side
        map.gamma_Pupilg = numel(p0)+1; p0(end+1) = p_base(idx.gammaPupil_Pupilg); lb(end+1)=0.0;  ub(end+1)=10.0;
        map.thr_Pupilg   = numel(p0)+1; p0(end+1) = p_base(idx.thrPupil_Pupilg);   lb(end+1)=0.05; ub(end+1)=10.0;

    otherwise
        p_out = p_base; return;
end

obj = @(pv) obj_refit_Pupil_only_all_sides(pv, p_base, map, Pupil_opto, Ca_opto, CBV_opto, ...
    k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);

optz = optimoptions('fmincon','Algorithm','interior-point','Display','off', ...
    'MaxIterations',1000,'MaxFunctionEvaluations',5e4, ...
    'OptimalityTolerance',1e-8,'StepTolerance',1e-10);

p_fit_local = fmincon(obj, p0, [], [], [], [], lb, ub, [], optz);

% Write back to full vector
p_out = p_base;
switch lower(opts.Pupil_NL_shape)
    case 'hill'
        p_out(idx.gammaPupil) = p_fit_local(map.gamma);
        p_out(idx.thrPupil)   = p_fit_local(map.thr);

    case 'bilateral_hill'
        p_out(idx.gammaPupil_pos) = p_fit_local(map.gamma_pos);
        p_out(idx.thrPupil_pos)   = p_fit_local(map.thr_pos);
        p_out(idx.gammaPupil_Pupilg) = p_fit_local(map.gamma_Pupilg);
        p_out(idx.thrPupil_Pupilg)   = p_fit_local(map.thr_Pupilg);
end
end

function J = obj_refit_Pupil_only_all_sides(pv, p_base, map, Pupil, Ca, CBV, ...
    k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx)
% Build full p with updated Pupil-NL subset, score against opto CBV
p = p_base;
switch lower(opts.Pupil_NL_shape)
    case 'hill'
        p(idx.gammaPupil) = pv(map.gamma);
        p(idx.thrPupil)   = pv(map.thr);
    case 'bilateral_hill'
        p(idx.gammaPupil_pos) = pv(map.gamma_pos);
        p(idx.thrPupil_pos)   = pv(map.thr_pos);
        p(idx.gammaPupil_Pupilg) = pv(map.gamma_Pupilg);
        p(idx.thrPupil_Pupilg)   = pv(map.thr_Pupilg);
end
[~, pred_nl] = predict_full(p, Pupil, Ca, k_Pupil, k_CaMK, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end
% 
% function v = get_opt(s, field, dflt)
% if isfield(s, field) && ~isempty(s.(field)), v = s.(field); else, v = dflt; end
% end
