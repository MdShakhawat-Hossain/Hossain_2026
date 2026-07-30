%% ============================================================
%  CBV model with NE (+ optional NL) + CaMK (linear) + ACh (linear)
%  - NE optional nonlinearity: 'hill' | 'bilateral_hill' | 'inverse' | 'logistic'
%  - CaMK: linear only (no NL)
%  - ACh : linear only (no NL)
%  - Fit modes:
%       * 'joint'     : fit NE + CaMK + ACh simultaneously
%       * 'sequential': CaMK (linear) -> NE (incl. NL) -> ACh (linear)
%  - Optional post-sequential refinement:
%       * refine ONLY CaMK & ACh kernels jointly (NE kernel & NE-NL frozen)
%  - Plots: kernels, training fit, predicted-only (CBV vs Pred)
%  - Tests: sleep transitions (testData.mat) if present
% ============================================================
clear;  clc; 

%% ---------------- Options ----------------
opts.fit_mode               = 'joint';   % 'joint' | 'sequential'

% --- NE nonlinearity ---
opts.use_NE_NL              = false;           % NE nonlinearity on/off
opts.NE_NL_shape            = 'bilateral_hill'; % 'hill' | 'bilateral_hill' | 'inverse' | 'logistic'
opts.optimize_NE_threshold  = true;           % learn thrNE if true
opts.NE_thresh_fixed        = 2.0;            % used if optimize_NE_threshold=false

% --- Post-sequential refinement (kernels only) ---
opts.enable_joint_refine_after_sequential = true; % refine CaMK & ACh kernels only

% --- sampling / kernels / smoothing ---
opts.fs             = 30;      % Hz
opts.kernel_len     = 15;      % seconds (length of gamma kernels)

%% ---------------- Load training data ----------------
if ~isfile('stim_PopulationMeanCI_All.mat')
    error('stim_PopulationMeanCI_All.mat not found.');
end
S1 = load('stim_PopulationMeanCI_All.mat','PopEventStats');
PopEventStats_CaMK = S1.PopEventStats;

fs = opts.fs;
time_segment = ((0*fs)+1):(13*fs);

% CaMK signal from first file
CaMK = PopEventStats_CaMK.panels.Contra.GFP_NE.mean;
CaMK = CaMK(:);

% --- choose which saved traces to use for combining CBV ---
% Use .raw     -> original unfiltered traces
% Use .rawUsed -> traces actually used for saved mean/CI
CBV1_raw = PopEventStats_CaMK.panels.Contra.CBV_NE.rawUsed;   % [n1 x T]
% CBV1_raw = PopEventStats_CaMK.panels.Contra.CBV_NE.raw;     % alternative

if ~isfile('stim_PopulationMeanCI_All_NEACh.mat')
    error('stim_PopulationMeanCI_All_NEACh.mat not found.');
end
S2 = load('stim_PopulationMeanCI_All_NEACh.mat','PopEventStats');
PopEventStats_NEACh = S2.PopEventStats;

% NE and ACh from second file
NE  = PopEventStats_NEACh.panels.Contra.GFP_NE.mean;
NE  = NE(:);

ACh = PopEventStats_NEACh.panels.Contra.GFP_ACh.mean;
ACh = ACh(:);

% matching CBV from second file
CBV2_raw = PopEventStats_NEACh.panels.Contra.CBV_NE.rawUsed;   % [n2 x T]
% CBV2_raw = PopEventStats_NEACh.panels.Contra.CBV_NE.raw;     % alternative

% ---------------- Combine CBV from both files ----------------
if isempty(CBV1_raw) && isempty(CBV2_raw)
    error('No CBV raw traces found in either file.');
elseif isempty(CBV1_raw)
    CBV_all = CBV2_raw;
elseif isempty(CBV2_raw)
    CBV_all = CBV1_raw;
else
    if size(CBV1_raw,2) ~= size(CBV2_raw,2)
        error('CBV trace lengths do not match between files.');
    end
    CBV_all = [CBV1_raw; CBV2_raw];
end

% recompute mean and CI95 from pooled raw traces
N_per_t = sum(~isnan(CBV_all),1);                 % 1 x T
CBV_mean = mean(CBV_all,1,'omitnan');             % 1 x T
CBV_std  = std(CBV_all,0,1,'omitnan');            % 1 x T
CBV_sem  = CBV_std ./ sqrt(max(N_per_t,1));       % 1 x T

tcrit = tinv(0.975, max(N_per_t - 1, 1));         % 1 x T
tcrit(N_per_t < 2) = NaN;

CBV_ci95 = tcrit .* CBV_sem;                      % half-width, 1 x T

% final column vectors
CBV  = CBV_mean(:);
CI95 = CBV_ci95(:);

% optional full signed CI matrix in your saved format
CI95_full = [-CBV_ci95; CBV_ci95];                % 2 x T

% optional trimmed segment
CaMK_seg = CaMK(time_segment);
CBV_seg  = CBV(time_segment);
CI95_seg = CI95(time_segment);
NE_seg   = NE(time_segment);
ACh_seg  = ACh(time_segment);

opts.include_ACh = false;

t = (1:numel(CBV))/fs - 1;

%% ---------------- Colors ----------------
COL_NE   = [0 0.7 0.0];
COL_CaMK = [0.6 0.2 0.8];
COL_ACh  = [0 0 1];
COL_CBV  = [1 0 0];
COL_LIN  = [0.4 0.4 0.4];
COL_PRED = [0 0 0];

%% ---------------- Kernels & helpers ----------------
t_kernel = (0:1/fs:opts.kernel_len).';
padK     = 5*fs;                       % symmetric pad length for filter edges

gamma_fun = @(t,a,b) (t.^(a-1).*exp(-t./b)) ./ (b.^a .* gamma(a));
k_NE   = @(p) -p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));   % [amp,shape,scale,delay]
k_CaMK = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));
k_ACh  = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));   % sign via amp

% generic filtering with explicit pad length
filtp = @(h,x,pN) filter(h,1,sympad(x,pN));
trimf = @(y,pN) y(pN+1:end-pN);

%% ---------------- Initial params & bounds ----------------
% kernels: [amp, shape(a), scale(b), delay]
p0_NE   = [0.005, 1, 0, 0];
p0_CaMK = [0.004, 1, 0, 0];
p0_ACh  = [0.003, 1, 0, 0];

% Kernel bounds
lb_NE   = [1e-6,  .1, 0, 0];   ub_NE   = [10, 15, 10, 10];
lb_CaMK = [1e-6,  .1, 0, 0];   ub_CaMK = [10, 15, 10, 10];
lb_ACh  = [1e-6,  .1, 0, 0];   ub_ACh  = [10, 20, 10, 10];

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
    p0_NE, p0_CaMK, p0_ACh, ...
    lb_NE, ub_NE, lb_CaMK, ub_CaMK, lb_ACh, ub_ACh, ...
    gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);

%% ---------------- Optimizer options ----------------
optz = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5, 'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

%% ---------------- Fit ----------------
fprintf('\n--- %s fit: CaMK linear, ACh linear, NE %s ---\n', upper(opts.fit_mode), ...
    tern(opts.use_NE_NL,'with NL','linear only'));

switch lower(opts.fit_mode)
    case 'joint'
        obj = @(p) objective_full(p, NE, CaMK, ACh, CBV, ...
                                  k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);
        p_fit = fmincon(obj, param0, [], [], [], [], lb, ub, [], optz);

    case 'sequential'
        % Step 1: fit CaMK (linear) to CBV
        objC = @(pC) objective_CaMK_only(pC, CaMK, CBV, k_CaMK, filtp, trimf, padK);
        p_fitC = fmincon(objC, p0_CaMK, [], [], [], [], lb_CaMK, ub_CaMK, [], optz);
        [CaMK_lin_step] = predict_lin_only(p_fitC, CaMK, k_CaMK, filtp, trimf, padK);
        resid1 = CBV - CaMK_lin_step;

        % Step 2: fit NE (+ NE NL) to residual1
        [paramNE0, lbNE, ubNE, idxNE] = make_param_space_NE_only(opts, ...
            p0_NE, lb_NE, ub_NE, gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);
        objNE = @(pNEpart) objective_NE_only(pNEpart, resid1, NE, k_NE, filtp, trimf, padK, opts, idxNE);
        p_fitNE = fmincon(objNE, paramNE0, [], [], [], [], lbNE, ubNE, [], optz);
        [~, NE_nl_step] = predict_NE_only(p_fitNE, NE, k_NE, filtp, trimf, padK, opts, idxNE);
        resid2 = resid1 - NE_nl_step;

        % Step 3: fit ACh (linear) to residual2 (only if available)
        if opts.include_ACh
            objA = @(pA) objective_ACh_only(pA, resid2, ACh, k_ACh, filtp, trimf, padK);
            p_fitA = fmincon(objA, p0_ACh, [], [], [], [], lb_ACh, ub_ACh, [], optz);
        else
            p_fitA = [];
        end

        % Merge to full parameter vector
        p_fit = merge_NE_CaMK_ACh_linear(p_fitNE, p_fitC, p_fitA, opts, idx);

        % ---- Post-sequential joint refinement: free ONLY CaMK & ACh kernels ----
        if opts.enable_joint_refine_after_sequential
            fprintf('\n--- Refining CaMK & ACh kernels only (NE kernel & NE-NL frozen) ---\n');
            p_fit = refine_Kernels_only_joint(p_fit, NE, CaMK, ACh, CBV, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx, lb, ub);
        end

    otherwise
        error('Unknown fit_mode: %s', opts.fit_mode);
end

%% ---------------- Predictions & components (train) ----------------
[pred_lin, pred_nl, parts, ~] = predict_full(p_fit, NE, CaMK, ACh, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

NE_lin   = parts.NE_lin;    CaMK_lin = parts.CaMK_lin;   ACh_lin = parts.ACh_lin;
NE_nl    = parts.NE_nl;                                  % CaMK & ACh stay linear
hNE      = parts.hNE;       hC       = parts.hC;         hA      = parts.hA;

r_lin = corr(CBV, pred_lin, 'rows','complete');
r_nl  = corr(CBV, pred_nl,  'rows','complete');

%% ---------------- Print learned parameters ----------------
fprintf('\n==== MODEL SUMMARY ====\n');
fprintf('Fit mode                 : %s\n', opts.fit_mode);
fprintf('include_ACh              : %d\n', opts.include_ACh);
fprintf('NE kernel:    amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.NE));
fprintf('CaMK kernel:  amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.CaMK));
if opts.include_ACh
    fprintf('ACh kernel:   amp=%.4f, shape=%.2f, scale=%.2f, delay=%.2f\n', p_fit(idx.ACh));
end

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
        print_papersafe(figNE,'NE_Nonlinearity_NEAChCaMK');
    else
        set(figNE,'Renderer','painters','PaperPositionMode','auto');
        print(figNE,'-dpdf','-painters','-fillpage','NE_Nonlinearity_NEAChCaMK.pdf');
        print(figNE,'-dpng','-r300','NE_Nonlinearity_NEAChCaMK.png');
    end
end

%% ---------------- Plots ----------------
% Kernels
figK = figure('Name','Kernels','NumberTitle','off');
plot(t_kernel, hNE,'-','Color',COL_NE,'LineWidth',2); hold on;
plot(t_kernel, hC, '-', 'Color',COL_CaMK,'LineWidth',2);
if opts.include_ACh, plot(t_kernel, hA, '-', 'Color',COL_ACh,'LineWidth',2); end
xlabel('Lag (s)'); ylabel('Kernel amplitude'); grid on; axis square;
if opts.include_ACh
    legend('NE','CaMK','ACh','Location','northeast'); 
else
    legend('NE','CaMK','Location','northeast');
end
title('Fitted kernels');
print(figK, '-dpdf',  '-painters', '-fillpage', 'Kernels_NEAChCaMK.pdf');
print(figK, '-dpng',  '-r300',                    'Kernels_NEAChCaMK.png');

% ---------- TRAINING: full (components) ----------
figT_full = figure('Name','Training (Full, NL+Lin)','NumberTitle','off');
subplot(211)
hold on; axis square;
plot_cbv_ci(gca, t, CBV, CI95, COL_CBV);
pr = plot(t, CBV,      '-',  'Color',COL_CBV,  'LineWidth',1.6); 
pn = plot(t, pred_nl,  '-',  'Color',COL_PRED, 'LineWidth',1.6);
pne = plot(t, NE_nl,    '-',  'Color',COL_NE,   'LineWidth',1.1);
pc  = plot(t, CaMK_lin, '-',  'Color',COL_CaMK, 'LineWidth',1.1);
if opts.include_ACh
    pa = plot(t, ACh_lin, '-',  'Color',COL_ACh, 'LineWidth',1.1);
    legend([pr,pn,pne,pc,pa],{'CBV','Predicted CBV','NE comp','CaMK comp','ACh comp'},'Location','southwest'); legend boxoff
else
    legend([pr,pn,pne,pc],{'CBV','Predicted CBV','NE comp','CaMK comp'},'Location','southwest'); legend boxoff
end
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
title(sprintf('Training: r_{lin}=%.2f | r_{nl}=%.2f', r_lin, r_nl));
print_papersafe(figT_full,'Training_Full_NEAChCaMK');

% ---------- TRAINING: predicted-only (CBV vs Pred) ----------
figT_pred = figure('Name','Training (PredOnly)','NumberTitle','off');
subplot(211)
hold on; axis square;
[~,pr2] = plot_cbv_ci(gca, t, CBV, CI95, COL_CBV);
pn2 = plot(t, pred_nl,  '-', 'Color',COL_PRED, 'LineWidth',1.6);
xlabel('Time (s)'); ylabel('\DeltaCBV (%)');
legend([pr2,pn2],{'CBV','Predicted CBV'},'Location','southwest'); legend boxoff
title('Training: CBV vs predictions');
print_papersafe(figT_pred,'Training_PredOnly_NEAChCaMK');

%% ---------------- Sleep transitions test ----------------
if isfile('testData.mat')
    load('testData.mat','testData');
    trans_types = fieldnames(testData);

    % FULL (components)
    figS_full = figure('Name','Sleep (Full)','NumberTitle','off'); 
    for i = 1:min(numel(trans_types),4)
        trans = trans_types{i};
        NE_t   = testData.(trans).NE(:);
        CaMK_t = testData.(trans).CaMK(:);
        CBV_t  = testData.(trans).CBV(:);
        CI95_t = testData.(trans).CBV_CI95(:);
        if isfield(testData.(trans),'ACh')
            ACh_t = testData.(trans).ACh(:);
            include_ACh_t = true;
        else
            ACh_t = zeros(size(CBV_t)); include_ACh_t = false;
        end
        t_test = (1:numel(CBV_t))/fs - 30;

        [CBV_lin_t, CBV_nl_t, parts_t] = predict_full(p_fit, NE_t, CaMK_t, ACh_t, ...
            k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);
        % --- Save Sleep metrics (identical names to NE+CaMK script) ---
        ExtractedParameters_NEAChCaMK.Sleep.(trans).r_lin   = corr(CBV_t, CBV_lin_t, 'rows','complete');
        ExtractedParameters_NEAChCaMK.Sleep.(trans).r_nl    = corr(CBV_t, CBV_nl_t,  'rows','complete');
        ExtractedParameters_NEAChCaMK.Sleep.(trans).R2_lin  = rsq(CBV_t, CBV_lin_t);
        ExtractedParameters_NEAChCaMK.Sleep.(trans).R2_nl   = rsq(CBV_t, CBV_nl_t);
        ExtractedParameters_NEAChCaMK.Sleep.(trans).AIC_lin = aic_ll(CBV_t, CBV_lin_t, 8);
        ExtractedParameters_NEAChCaMK.Sleep.(trans).AIC_nl  = aic_ll(CBV_t, CBV_nl_t,  8);
        
        % Contribution ratio (use CaMK_lin; CaMK has no NL in this model)
        ExtractedParameters_NEAChCaMK.Sleep.(trans).NE_over_CaMK_lin = ...
            trapz(abs(parts_t.NE_lin(1:min(numel(parts_t.NE_lin),numel(parts_t.CaMK_lin))))) / ...
            max(eps, trapz(abs(parts_t.CaMK_lin)));
        ExtractedParameters_NEAChCaMK.Sleep.(trans).NE_over_CaMK_nl  = ...
            trapz(abs(parts_t.NE_nl(1:min(numel(parts_t.NE_nl),numel(parts_t.CaMK_lin))))) / ...
            max(eps, trapz(abs(parts_t.CaMK_lin)));

        subplot(2,2,i);
        plot_cbv_ci(gca, t_test, CBV_t, CI95_t, COL_CBV); hold on;
        pPr = plot(t_test, CBV_nl_t,  '-', 'Color',COL_PRED,'LineWidth',1.5);
        pNEt= plot(t_test, parts_t.NE_nl,   '-', 'Color',COL_NE,   'LineWidth',1.0);
        pCt = plot(t_test, parts_t.CaMK_lin, '-', 'Color',COL_CaMK, 'LineWidth',1.0);
        if include_ACh_t
            pAt = plot(t_test, parts_t.ACh_lin, '-', 'Color',COL_ACh, 'LineWidth',1.0);
            legend([pPr,pNEt,pCt,pAt],{'Pred','NE comp','CaMK comp','ACh comp'},'Location','southwest'); legend boxoff;
        else
            legend([pPr,pNEt,pCt],{'Pred','NE comp','CaMK comp'},'Location','southwest'); legend boxoff;
        end
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)'); axis square;
        xlim([-30 30]);                                   % <-- xlim added
        trans_bar(gca, trans, [-30 30]);                  % <-- status bar added
        title(trans);
    end
    print_papersafe(figS_full,'Sleep_Full_NEAChCaMK');

    % PREDICTED-ONLY
    figS_pred = figure('Name','Sleep (PredOnly)','NumberTitle','off'); 
    for i = 1:min(numel(trans_types),4)
        trans = trans_types{i};
        NE_t   = testData.(trans).NE(:);
        CaMK_t = testData.(trans).CaMK(:);
        CBV_t  = testData.(trans).CBV(:);
        CI95_t = testData.(trans).CBV_CI95(:);
        if isfield(testData.(trans),'ACh'), ACh_t = testData.(trans).ACh(:); else, ACh_t = zeros(size(CBV_t)); end
        t_test = (1:numel(CBV_t))/fs - 30;

        [~, CBV_nl_t] = predict_full(p_fit, NE_t, CaMK_t, ACh_t, ...
            k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

        subplot(2,2,i);
        [~, pr] = plot_cbv_ci(gca, t_test, CBV_t, CI95_t, COL_CBV); hold on;
        pN = plot(t_test, CBV_nl_t,  '-', 'Color',COL_PRED,'LineWidth',1.5);
        xlabel('Time (s)'); ylabel('\DeltaCBV (%)');  axis square;
        xlim([-30 30]);                                   % <-- xlim added
        trans_bar(gca, trans, [-30 30]);                  % <-- status bar added
        legend([pr,pN],{'CBV','Predicted CBV'},'Location','southwest'); legend boxoff;
        title(trans);
    end
    print_papersafe(figS_pred,'Sleep_PredOnly_NEAChCaMK');
end

%% ---------- container for outputs ----------
% ExtractedParameters_NEAChCaMK = struct();
ExtractedParameters_NEAChCaMK.Options = opts;
ExtractedParameters_NEAChCaMK.Fit.idx = idx;
ExtractedParameters_NEAChCaMK.Fit.p_fit = p_fit;
ExtractedParameters_NEAChCaMK.Fit.kernels.hNE   = hNE;
ExtractedParameters_NEAChCaMK.Fit.kernels.hCaMK = hC;
if opts.include_ACh
    ExtractedParameters_NEAChCaMK.Fit.kernels.hACh = hA;  % ok to store extra, comparator only needs NE/CaMK
end

%% ---------- TRAINING features (identical set used in NE+CaMK) ----------
ExtractedParameters_NEAChCaMK.Training.r_lin   = r_lin;
ExtractedParameters_NEAChCaMK.Training.r_nl    = r_nl;
ExtractedParameters_NEAChCaMK.Training.R2_lin  = rsq(CBV, pred_lin);
ExtractedParameters_NEAChCaMK.Training.R2_nl   = rsq(CBV, pred_nl);
ExtractedParameters_NEAChCaMK.Training.AIC_lin = aic_ll(CBV, pred_lin, 8);
ExtractedParameters_NEAChCaMK.Training.AIC_nl  = aic_ll(CBV, pred_nl,  8);

% --- Contribution ratio (match NE+CaMK naming) ---
ExtractedParameters_NEAChCaMK.Training.NE_over_CaMK_lin = trapz(abs(NE_lin)) / max(eps, trapz(abs(CaMK_lin)));
ExtractedParameters_NEAChCaMK.Training.NE_over_CaMK_nl  = trapz(abs(NE_nl )) / max(eps, trapz(abs(CaMK_lin)));

% (Optional, harmless extra)
if opts.include_ACh
    ExtractedParameters_NEAChCaMK.Training.ACh_energy_lin = trapz(abs(ACh_lin));
end

%% ---------- save ----------
save('ExtractedParameters_NEAChCaMK.mat','ExtractedParameters_NEAChCaMK','-v7.3');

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
%  Parameterization & prediction (NE NL only; CaMK/ACh linear)
% ============================================================
function [p0, lb, ub, idx] = make_param_space(opts, ...
    p0_NE, p0_Ca, p0_ACh, ...
    lb_NE, ub_NE, lb_Ca, ub_Ca, lb_ACh, ub_ACh, ...
    gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr)

vec = []; L = []; U = []; idx = struct();

% NE kernel (4)
idx.NE = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_NE]; L = [L, lb_NE]; U = [U, ub_NE];
% CaMK kernel (4)
idx.CaMK = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_Ca]; L = [L, lb_Ca]; U = [U, ub_Ca];
% ACh kernel (4) — only if included
if tern(isfield(opts,'include_ACh'),opts.include_ACh,false)
    idx.ACh = (numel(vec)+1):(numel(vec)+4); vec = [vec, p0_ACh]; L = [L, lb_ACh]; U = [U, ub_ACh];
else
    idx.ACh = [];
end

% NE NL parameters (the ONLY NL now)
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

%% ---------------- Objectives (linear CaMK/ACh; NE w/ optional NL) -----------
function J = objective_CaMK_only(pC, CaMK, CBV, k_CaMK, filtp, trimf, padK)
hC       = k_CaMK(pC);
CaMK_lin = trimf(filtp(hC, CaMK, padK), padK);
res = CaMK_lin - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_ACh_only(pA, resid, ACh, k_ACh, filtp, trimf, padK)
hA     = k_ACh(pA);
A_lin  = trimf(filtp(hA, ACh, padK), padK);
res = A_lin - resid;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_NE_only(pNEpart, resid, NE, k_NE, filtp, trimf, padK, opts, idxNE)
[~, pred_nl] = predict_NE_only(pNEpart, NE, k_NE, filtp, trimf, padK, opts, idxNE);
res = pred_nl - resid;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function J = objective_full(p, NE, CaMK, ACh, CBV, k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx)
[~, pred_nl] = predict_full(p, NE, CaMK, ACh, k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

%% ---------------- Predictors ----------------
function [pred_lin, pred_nl, parts, thrNE] = predict_full(p, NE, CaMK, ACh, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx)

% --- Unpack kernels ---
pNE = p(idx.NE);   hNE = k_NE(pNE);
pC  = p(idx.CaMK); hC  = k_CaMK(pC);
if ~isempty(idx.ACh)
    pA  = p(idx.ACh); hA  = k_ACh(pA);
else
    hA = 0;
end

% --- Linear convolution components ---
NE_lin   = trimf(filtp(hNE, NE,   padK), padK);
CaMK_lin = trimf(filtp(hC,  CaMK, padK), padK);
if ~isempty(idx.ACh)
    ACh_lin = trimf(filtp(hA, ACh, padK), padK);
else
    ACh_lin = zeros(size(NE_lin));
end

% --- NE Nonlinearity only ---
NE_nl = NE_lin;
if opts.use_NE_NL
    NE_raw = NE(:);
    scale  = apply_NE_scalar_NL(NE_raw, p, idx, opts);
    NE_nl  = NE_lin .* scale;
end

% Combine
pred_lin = NE_lin + CaMK_lin + ACh_lin;
pred_nl  = NE_nl  + CaMK_lin + ACh_lin;

% parts
parts = struct('NE_lin',NE_lin,'CaMK_lin',CaMK_lin,'ACh_lin',ACh_lin, ...
               'NE_nl',NE_nl,'hNE',hNE,'hC',hC,'hA',hA);
thrNE = NaN;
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

%% ---------------- Merge helpers (sequential) -------------
function p_full = merge_NE_CaMK_ACh_linear(pNEpart, pC, pA, opts, idxFull)
% Build full parameter vector by inserting CaMK kernel, NE block, and ACh kernel.
n_full = compute_nfull(idxFull);
p_full = zeros(1, n_full);

% Place CaMK kernel
p_full(idxFull.CaMK) = pC;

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

% Map ACh kernel if present
if tern(isfield(opts,'include_ACh'),opts.include_ACh,false) && ~isempty(idxFull.ACh) && ~isempty(pA)
    p_full(idxFull.ACh) = pA;
end
end

function n_full = compute_nfull(idxFull)
n_full = 0; F = fieldnames(idxFull);
for k = 1:numel(F)
    f = F{k}; if ~isempty(idxFull.(f)), n_full = max(n_full, max(idxFull.(f))); end
end
end

%% ---------------- Post-sequential refinement (kernels only) -------------
function p_fit_out = refine_Kernels_only_joint(p_in, NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx, lb, ub)
% Refine ONLY CaMK & ACh kernels jointly; NE kernel & NE-NL stay frozen.

fprintf('Refining CaMK & ACh kernels only (freeing 4 or 8 params)...\n');

% Build mask of free params (CaMK kernel; and ACh kernel if present)
nP = numel(p_in);
free_mask = false(1, nP);
free_mask(idx.CaMK) = true;
if opts.include_ACh && ~isempty(idx.ACh)
    free_mask(idx.ACh) = true;
end

% Extract bounds and starting point for the free params
lb_free = lb(free_mask);
ub_free = ub(free_mask);
p0_free = p_in(free_mask);

% Wrapper objective: rebuild full p with updated kernels and evaluate full model
obj = @(p_free) obj_refine_kernels_only(p_free, p_in, free_mask, NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

optz_refine = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',1500, ...
    'MaxFunctionEvaluations',2e5, 'OptimalityTolerance',1e-8, ...
    'StepTolerance',1e-9);

p_free_fit = fmincon(obj, p0_free, [], [], [], [], lb_free, ub_free, [], optz_refine);

p_fit_out = p_in;
p_fit_out(free_mask) = p_free_fit;
fprintf('Kernel-only refinement done.\n');
end

function J = obj_refine_kernels_only(p_free, p_fixed, free_mask, NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx)
p_full = p_fixed;
p_full(free_mask) = p_free;
[~, pred_nl] = predict_full(p_full, NE, CaMK, ACh, k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res)), J = 1e12; else, J = norm(res,2); end
end

function v = get_opt(s, field, dflt)
if isfield(s, field) && ~isempty(s.(field)), v = s.(field); else, v = dflt; end
end

%% ---------------- Sleep transition bar helpers (copied & minimal) ----------
function trans_bar(ax, trans, span)
% Wrapper so we can call trans_bar(ax, trans, span) from the script
% without creating a post-function executable statement.
    draw_trans_bar(ax, trans, span);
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
ylim([y_min yt]); % extend to show bar
end
