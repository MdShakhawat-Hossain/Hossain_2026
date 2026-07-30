%% ============================================================
%  Train on ONE sleep transition, test on:
%    - the other 3 sleep transitions
%    - stim data
%
%  Models compared:
%    1) NE
%    2) NE + ACh
%    3) NE + CaMK
%    4) NE + ACh + CaMK
%
%  Supports:
%    - joint fitting
%    - sequential fitting with user-defined order
%
%  Figure modes:
%    opts.figure_mode = 'all'
%       -> make all figures
%    opts.figure_mode = 'comparison'
%       -> make only 3 figures:
%            1) kernel comparison
%            2) train comparison
%            3) test comparison overlay (all models)
%% ============================================================

clear; clc; close all

%% ---------------- Options ----------------
opts.sleep_train_transition = 'REMtoAWAKE';   % 'AWAKEtoNREM' | 'NREMtoAWAKE' | 'NREMtoREM' | 'REMtoAWAKE'

opts.fit_mode = 'sequential';   % 'joint' | 'sequential'
opts.sequential_order = {'NE','CaMK','ACh'};  % user-defined order

% --- NE nonlinearity ---
opts.use_NE_NL             = false;
opts.NE_NL_shape           = 'bilateral_hill';   % 'hill' | 'bilateral_hill' | 'inverse' | 'logistic'
opts.optimize_NE_threshold = true;
opts.NE_thresh_fixed       = 4.0;

% --- Post-sequential refinement ---
opts.enable_joint_refine_after_sequential = true;

% --- sampling / kernels ---
opts.fs         = 30;
opts.kernel_len = 15;

% --- which saved CBV traces to use when combining stim files ---
opts.cbvField = 'rawUsed';   % 'rawUsed' or 'raw'

% --- save figs ---
opts.saveFigs = true;

% --- figure control ---
% 'all'        -> make every figure
% 'comparison' -> only 3 figures:
%                 kernel comparison, train comparison, test comparison overlay
opts.figure_mode = 'comparison';

%% ---------------- Output naming tags ----------------
trainTag = char(string(opts.sleep_train_transition));
fitTag   = char(string(opts.fit_mode));

if strcmpi(opts.fit_mode,'sequential')
    orderTag = strjoin(cellfun(@char, cellstr(string(opts.sequential_order)), 'UniformOutput', false), '_');
else
    orderTag = 'joint';
end

if opts.use_NE_NL
    nlTag = ['NE_NL_' char(string(opts.NE_NL_shape))];
else
    nlTag = 'NE_NL_off';
end

saveTag = sprintf('Train_%s__Fit_%s__Order_%s__%s', ...
    trainTag, fitTag, orderTag, nlTag);
saveTag = regexprep(saveTag, '[^\w-]', '_');

%% ---------------- Colors ----------------
COL.NE   = [0 0.7 0.0];
COL.CaMK = [0.6 0.2 0.8];
COL.ACh  = [0 0 1];
COL.CBV  = [1 0 0];

COL.pred1 = [0.10 0.10 0.10];   % NE
COL.pred2 = [0.00 0.45 0.74];   % NE+ACh
COL.pred3 = [0.49 0.18 0.56];   % NE+CaMK
COL.pred4 = [0.85 0.33 0.10];   % NE+ACh+CaMK

%% ---------------- Load SLEEP data ----------------
sleepFile = 'SleepData_CombinedTransitionAverages.mat';
if ~isfile(sleepFile)
    error('%s not found.', sleepFile);
end
Ssleep = load(sleepFile,'SleepData');
SleepData = Ssleep.SleepData;

allTransitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

trainTransition = char(string(opts.sleep_train_transition));
if ~ismember(trainTransition, allTransitions)
    error('opts.sleep_train_transition must be one of: %s', strjoin(allTransitions, ', '));
end

sleepTestTransitions = setdiff(allTransitions, {trainTransition}, 'stable');

if ~isfield(SleepData.transitions, trainTransition)
    error('Transition %s not found in SleepData.transitions.', trainTransition);
end

Dtrain = SleepData.transitions.(trainTransition);

if isempty(Dtrain.CBV) || isempty(Dtrain.NE) || isempty(Dtrain.CaMK)
    error('Selected training transition %s has missing required data.', trainTransition);
end

NE_train   = Dtrain.NE(:);
ACh_train  = Dtrain.ACh(:);
CaMK_train = Dtrain.CaMK(:);
CBV_train  = Dtrain.CBV(:);
CI_train   = Dtrain.CBV_CI95(:);

t_train = Dtrain.time(:);
if isempty(t_train)
    t_train = (1:numel(CBV_train))/opts.fs - 30;
end

%% ---------------- Load STIM test data ----------------
fileCaMK_test  = 'stim_PopulationMeanCI_All.mat';
fileNEACh_test = 'stim_PopulationMeanCI_All_NEACh.mat';

if ~isfile(fileCaMK_test)
    error('%s not found.', fileCaMK_test);
end
if ~isfile(fileNEACh_test)
    error('%s not found.', fileNEACh_test);
end

S1 = load(fileCaMK_test,'PopEventStats');
S2 = load(fileNEACh_test,'PopEventStats');

PopEventStats_CaMK  = S1.PopEventStats;
PopEventStats_NEACh = S2.PopEventStats;

CaMK_stim = PopEventStats_CaMK.panels.Contra.GFP_NE.mean;   CaMK_stim = CaMK_stim(:);
NE_stim   = PopEventStats_NEACh.panels.Contra.GFP_NE.mean;  NE_stim   = NE_stim(:);
ACh_stim  = PopEventStats_NEACh.panels.Contra.GFP_ACh.mean; ACh_stim  = ACh_stim(:);

CBV1_raw = PopEventStats_CaMK.panels.Contra.CBV_NE.(opts.cbvField);
CBV2_raw = PopEventStats_NEACh.panels.Contra.CBV_NE.(opts.cbvField);

if isempty(CBV1_raw) && isempty(CBV2_raw)
    error('No stim CBV raw traces found.');
elseif isempty(CBV1_raw)
    CBV_all = CBV2_raw;
elseif isempty(CBV2_raw)
    CBV_all = CBV1_raw;
else
    if size(CBV1_raw,2) ~= size(CBV2_raw,2)
        error('Stim CBV trace lengths do not match.');
    end
    CBV_all = [CBV1_raw; CBV2_raw];
end

N_per_t   = sum(~isnan(CBV_all),1);
CBV_mean  = mean(CBV_all,1,'omitnan');
CBV_std   = std(CBV_all,0,1,'omitnan');
CBV_sem   = CBV_std ./ sqrt(max(N_per_t,1));
tcrit     = tinv(0.975, max(N_per_t - 1, 1));
tcrit(N_per_t < 2) = NaN;
CBV_ci95  = tcrit .* CBV_sem;

CBV_stim = CBV_mean(:);
CI_stim  = CBV_ci95(:);
t_stim = ((1:numel(CBV_stim)) - ceil(numel(CBV_stim)/2)) / opts.fs;

%% ---------------- Kernel helpers ----------------
fs       = opts.fs;
t_kernel = (0:1/fs:opts.kernel_len).';
padK     = 5*fs;

gamma_fun = @(tt,a,b) (tt.^(a-1).*exp(-tt./b)) ./ (b.^a .* gamma(a));
k_NE   = @(p) -p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));
k_CaMK = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));
k_ACh  = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));

filtp = @(h,x,pN) filter(h,1,sympad(x,pN));
trimf = @(y,pN) y(pN+1:end-pN);

%% ---------------- Shared initial params / bounds ----------------
p0_NE   = [0.005, 1, 0.5, 0];
p0_CaMK = [0.004, 1, 0.5, 0];
p0_ACh  = [0.003, 1, 0.5, 0];

lb_NE   = [1e-6, .1, 0, 0];   ub_NE   = [10, 15, 10, 10];
lb_CaMK = [1e-6, .1, 0, 0];   ub_CaMK = [10, 15, 10, 10];
lb_ACh  = [1e-6, .1, 0, 0];   ub_ACh  = [10, 20, 10, 10];

NE_lin0   = trimf(filtp(k_NE(p0_NE), NE_train, padK), padK);
gammaNE0  = max(0.05, 0.4*std(NE_lin0));

lb_thr      = get_opt(opts, 'lb_thrNE',     0.1);
ub_thr      = get_opt(opts, 'ub_thrNE',     10);
lb_gammaNE  = get_opt(opts, 'lb_gammaNE',   0.0);
ub_gammaNE  = get_opt(opts, 'ub_gammaNE',   10);

opts.lb_thrNE_pos   = get_opt(opts, 'lb_thrNE_pos',   1);
opts.ub_thrNE_pos   = get_opt(opts, 'ub_thrNE_pos',   3);
opts.lb_gammaNE_pos = get_opt(opts, 'lb_gammaNE_pos', 1);
opts.ub_gammaNE_pos = get_opt(opts, 'ub_gammaNE_pos', 3);
opts.lb_thrNE_neg   = get_opt(opts, 'lb_thrNE_neg',   2.5);
opts.ub_thrNE_neg   = get_opt(opts, 'ub_thrNE_neg',   5);
opts.lb_gammaNE_neg = get_opt(opts, 'lb_gammaNE_neg', .5);
opts.ub_gammaNE_neg = get_opt(opts, 'ub_gammaNE_neg', 3);

thr0 = get_opt(opts, 'NE_thresh_fixed', 2.0);

optz = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','iter-detailed', 'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5, 'OptimalityTolerance',1e-9, ...
    'StepTolerance',1e-12);

%% ============================================================
%  MODEL DEFINITIONS
%% ============================================================
ModelDefs = struct([]);

ModelDefs(1).name         = 'NE';
ModelDefs(1).include_NE   = true;
ModelDefs(1).include_ACh  = false;
ModelDefs(1).include_CaMK = false;
ModelDefs(1).predColor    = COL.pred1;

ModelDefs(2).name         = 'NE+ACh';
ModelDefs(2).include_NE   = true;
ModelDefs(2).include_ACh  = true;
ModelDefs(2).include_CaMK = false;
ModelDefs(2).predColor    = COL.pred2;

ModelDefs(3).name         = 'NE+CaMK';
ModelDefs(3).include_NE   = true;
ModelDefs(3).include_ACh  = false;
ModelDefs(3).include_CaMK = true;
ModelDefs(3).predColor    = COL.pred3;

ModelDefs(4).name         = 'NE+ACh+CaMK';
ModelDefs(4).include_NE   = true;
ModelDefs(4).include_ACh  = true;
ModelDefs(4).include_CaMK = true;
ModelDefs(4).predColor    = COL.pred4;

Results = struct();

%% ============================================================
%  FIT ALL 4 MODELS ON ONE SLEEP TRANSITION
%% ============================================================
for mm = 1:numel(ModelDefs)
    M = ModelDefs(mm);
    fprintf('\n==================================================\n');
    fprintf('Fitting model %d/%d on SLEEP transition %s: %s\n', ...
        mm, numel(ModelDefs), trainTransition, M.name);
    fprintf('==================================================\n');

    opts_model = opts;
    opts_model.include_ACh  = M.include_ACh;
    opts_model.include_CaMK = M.include_CaMK;
    opts_model.include_NE   = M.include_NE;

    [param0, lb, ub, idx] = make_param_space_compare(opts_model, ...
        p0_NE, p0_CaMK, p0_ACh, ...
        lb_NE, ub_NE, lb_CaMK, ub_CaMK, lb_ACh, ub_ACh, ...
        gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);

    switch lower(opts_model.fit_mode)
        case 'joint'
            obj = @(p) objective_compare(p, NE_train, CaMK_train, ACh_train, CBV_train, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts_model, idx);
            p_fit = fmincon(obj, param0, [], [], [], [], lb, ub, [], optz);

        case 'sequential'
            p_fit = fit_compare_sequential(param0, lb, ub, idx, ...
                NE_train, CaMK_train, ACh_train, CBV_train, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts_model, optz);

        otherwise
            error('Unknown fit_mode: %s', opts_model.fit_mode);
    end

    % training prediction on selected sleep transition
    [pred_lin_train, pred_nl_train, parts_train] = predict_compare(p_fit, NE_train, CaMK_train, ACh_train, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts_model, idx);

    % test prediction on stim
    [pred_lin_stim, pred_nl_stim, parts_stim] = predict_compare(p_fit, NE_stim, CaMK_stim, ACh_stim, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts_model, idx);

    Results(mm).name       = M.name;
    Results(mm).opts       = opts_model;
    Results(mm).idx        = idx;
    Results(mm).p_fit      = p_fit;
    Results(mm).predColor  = M.predColor;
    Results(mm).fit_order  = get_active_fit_order(opts_model);

    Results(mm).sleep_train.pred_lin = pred_lin_train;
    Results(mm).sleep_train.pred_nl  = pred_nl_train;
    Results(mm).sleep_train.parts    = parts_train;
    Results(mm).sleep_train.r_lin    = corr(CBV_train, pred_lin_train, 'rows','complete');
    Results(mm).sleep_train.r_nl     = corr(CBV_train, pred_nl_train,  'rows','complete');
    Results(mm).sleep_train.R2_lin   = rsq(CBV_train, pred_lin_train);
    Results(mm).sleep_train.R2_nl    = rsq(CBV_train, pred_nl_train);
    Results(mm).sleep_train.AIC_lin  = aic_ll(CBV_train, pred_lin_train, numel(p_fit));
    Results(mm).sleep_train.AIC_nl   = aic_ll(CBV_train, pred_nl_train,  numel(p_fit));

    Results(mm).stim_test.pred_lin = pred_lin_stim;
    Results(mm).stim_test.pred_nl  = pred_nl_stim;
    Results(mm).stim_test.parts    = parts_stim;
    Results(mm).stim_test.r_lin    = corr(CBV_stim, pred_lin_stim, 'rows','complete');
    Results(mm).stim_test.r_nl     = corr(CBV_stim, pred_nl_stim,  'rows','complete');
    Results(mm).stim_test.R2_lin   = rsq(CBV_stim, pred_lin_stim);
    Results(mm).stim_test.R2_nl    = rsq(CBV_stim, pred_nl_stim);
    Results(mm).stim_test.AIC_lin  = aic_ll(CBV_stim, pred_lin_stim, numel(p_fit));
    Results(mm).stim_test.AIC_nl   = aic_ll(CBV_stim, pred_nl_stim,  numel(p_fit));
end

%% ============================================================
%  TEST ON THE OTHER 3 SLEEP TRANSITIONS
%% ============================================================
for mm = 1:numel(Results)
    for tt = 1:numel(sleepTestTransitions)
        tr = sleepTestTransitions{tt};
        Dtest = SleepData.transitions.(tr);

        NE_t   = Dtest.NE(:);
        ACh_t  = Dtest.ACh(:);
        CaMK_t = Dtest.CaMK(:);
        CBV_t  = Dtest.CBV(:);
        CI_t   = Dtest.CBV_CI95(:);

        t_t = Dtest.time(:);
        if isempty(t_t)
            t_t = (1:numel(CBV_t))/opts.fs - 30;
        end

        [pred_lin_t, pred_nl_t, parts_t] = predict_compare(Results(mm).p_fit, NE_t, CaMK_t, ACh_t, ...
            k_NE, k_CaMK, k_ACh, filtp, trimf, padK, Results(mm).opts, Results(mm).idx);

        Results(mm).sleep_test.(tr).pred_lin = pred_lin_t;
        Results(mm).sleep_test.(tr).pred_nl  = pred_nl_t;
        Results(mm).sleep_test.(tr).parts    = parts_t;
        Results(mm).sleep_test.(tr).r_lin    = corr(CBV_t, pred_lin_t, 'rows','complete');
        Results(mm).sleep_test.(tr).r_nl     = corr(CBV_t, pred_nl_t,  'rows','complete');
        Results(mm).sleep_test.(tr).R2_lin   = rsq(CBV_t, pred_lin_t);
        Results(mm).sleep_test.(tr).R2_nl    = rsq(CBV_t, pred_nl_t);
        Results(mm).sleep_test.(tr).AIC_lin  = aic_ll(CBV_t, pred_lin_t, numel(Results(mm).p_fit));
        Results(mm).sleep_test.(tr).AIC_nl   = aic_ll(CBV_t, pred_nl_t,  numel(Results(mm).p_fit));
        Results(mm).sleep_test.(tr).t        = t_t;
        Results(mm).sleep_test.(tr).CBV      = CBV_t;
        Results(mm).sleep_test.(tr).CI95     = CI_t;
    end
end

%% ============================================================
%  FIGURE FLAGS
%% ============================================================
makeAllFigures = strcmpi(opts.figure_mode, 'all');
makeComparisonOnly = strcmpi(opts.figure_mode, 'comparison');

if ~(makeAllFigures || makeComparisonOnly)
    error('opts.figure_mode must be ''all'' or ''comparison''.');
end

%% ============================================================
%  FIGURE 1/3: KERNEL COMPARISON
%% ============================================================
figK = figure('Name','Kernels_Comparison','NumberTitle','off','Color','w');
set(figK,'Units','normalized','Position',[0 0 1 1]);
tloK = tiledlayout(figK,2,2,'Padding','compact','TileSpacing','compact');

for mm = 1:numel(Results)
    ax = nexttile(tloK,mm); hold(ax,'on'); axis(ax,'square');

    if ~isempty(Results(mm).sleep_train.parts.hNE)
        plot(ax, t_kernel, Results(mm).sleep_train.parts.hNE, '-', 'Color', COL.NE, 'LineWidth', 2);
    end
    if ~isempty(Results(mm).sleep_train.parts.hC)
        plot(ax, t_kernel, Results(mm).sleep_train.parts.hC, '-', 'Color', COL.CaMK, 'LineWidth', 2);
    end
    if ~isempty(Results(mm).sleep_train.parts.hA)
        plot(ax, t_kernel, Results(mm).sleep_train.parts.hA, '-', 'Color', COL.ACh, 'LineWidth', 2);
    end

    xlabel(ax,'Lag (s)');
    ylabel(ax,'Kernel amp');
    title(ax, sprintf('%s\nOrder: %s', Results(mm).name, strjoin(Results(mm).fit_order,' → ')), ...
        'Interpreter','none');
    legend(ax, kernelLegendStrings(Results(mm).sleep_train.parts), 'Location','southeast');
    legend(ax,'boxoff');
    grid(ax,'on');
end

if opts.saveFigs
    print_papersafe(figK, ['Kernels_Comparison__' saveTag]);
end

%% ============================================================
%  FIGURE 2/3: TRAIN COMPARISON
%% ============================================================
figTrain = figure('Name','Train_Comparison','NumberTitle','off','Color','w');
set(figTrain,'Units','normalized','Position',[0 0 1 1]);
tlo = tiledlayout(figTrain,2,2,'Padding','compact','TileSpacing','compact');

for mm = 1:numel(Results)
    ax = nexttile(tlo,mm); hold(ax,'on'); axis(ax,'square');
    plot_cbv_ci(ax, t_train, CBV_train, CI_train, COL.CBV);
    plot(ax, t_train, Results(mm).sleep_train.pred_nl, '-', 'Color', Results(mm).predColor, 'LineWidth', 1.8);

    title(ax, sprintf('%s | train: %s | r=%.2f | R^2=%.2f', ...
        Results(mm).name, trainTransition, Results(mm).sleep_train.r_nl, Results(mm).sleep_train.R2_nl), ...
        'Interpreter','none');
    xlabel(ax,'Time (s)');
    ylabel(ax,'\DeltaCBV (%)');
    legend(ax, {'CBV CI','CBV','Pred'}, 'Location','southeast'); legend(ax,'boxoff');
end

if opts.saveFigs
    print_papersafe(figTrain, ['Train_Comparison__' saveTag]);
end
%% ============================================================
%  FIGURE: SLEEP TEST COMPARISON OVERLAY (all models)
%  2x2 = 4 transitions
%% ============================================================
figTestOverlay = figure('Name','SleepTest_Comparison_Overlay','NumberTitle','off','Color','w');
set(figTestOverlay,'Units','normalized','Position',[0 0 1 1]);

tloTO = tiledlayout(figTestOverlay,2,2,'Padding','compact','TileSpacing','compact');

for tt = 1:4
    ax = nexttile(tloTO,tt); hold(ax,'on'); axis(ax,'square');

    % if fewer than 4 transitions (should not happen, but safe)
    if tt > numel(sleepTestTransitions)
        axis(ax,'off');
        continue
    end

    tr = sleepTestTransitions{tt};

    if ~isfield(SleepData.transitions, tr) || isempty(SleepData.transitions.(tr).CBV)
        axis(ax,'off');
        title(ax,[tr ' (no data)'],'Interpreter','none');
        continue
    end

    D = SleepData.transitions.(tr);

    t_t   = Results(1).sleep_test.(tr).t;
    CBV_t = D.CBV(:);
    CI_t  = D.CBV_CI95(:);

    % plot CBV + CI
    plot_cbv_ci(ax, t_t, CBV_t, CI_t, COL.CBV);

    % legend handles
    h = gobjects(1,1 + numel(Results));
    labels = cell(1,1 + numel(Results));

    % CBV line
    h(1) = plot(ax, t_t, CBV_t, '-', 'Color', COL.CBV, 'LineWidth', 1.4);
    labels{1} = 'CBV';

    % model predictions
    for mm = 1:numel(Results)
        pred_t = Results(mm).sleep_test.(tr).pred_nl;

        h(mm+1) = plot(ax, t_t, pred_t, '-', ...
            'Color', Results(mm).predColor, 'LineWidth', 1.6);

        labels{mm+1} = Results(mm).name;
    end

    title(ax, tr, 'Interpreter','none');
    xlabel(ax,'Time (s)');
    ylabel(ax,'\DeltaCBV (%)');

    xlim(ax, [min(t_t) max(t_t)]);
    trans_bar(ax, tr, [min(t_t) max(t_t)]);

    legend(ax, h, labels, 'Location','southwest');
    legend(ax,'boxoff');
end

if opts.saveFigs
    print_papersafe(figTestOverlay, ['SleepTest_ComparisonOverlay__' saveTag]);
end
%% ============================================================
%  SEPARATE STIM TEST COMPARISON FIGURE
%  (kept separate from sleep comparison overlay)
%% ============================================================
if makeComparisonOnly
    figStimComparison = figure('Name','StimTest_Comparison_Overlay','NumberTitle','off','Color','w');
    set(figStimComparison,'Units','normalized','Position',[0 0 1 1]);

    ax = axes(figStimComparison); hold(ax,'on'); axis(ax,'square');

    plot_cbv_ci(ax, t_stim, CBV_stim, CI_stim, COL.CBV);

    h = gobjects(1,5);
    labels = cell(1,5);

    h(1) = plot(ax, t_stim, CBV_stim, '-', 'Color', COL.CBV, 'LineWidth', 1.4);
    labels{1} = 'CBV';

    for mm = 1:numel(Results)
        h(mm+1) = plot(ax, t_stim, Results(mm).stim_test.pred_nl, '-', ...
            'Color', Results(mm).predColor, 'LineWidth', 1.6);
        labels{mm+1} = Results(mm).name;
    end

    xlabel(ax,'Stim time (s)');
    ylabel(ax,'\DeltaCBV (%)');
    title(ax, sprintf('Stim test (trained on %s): all model predictions', trainTransition), ...
        'Interpreter','none');
    legend(ax, h, labels, 'Location','southwest');
    legend(ax,'boxoff');

    if opts.saveFigs
        print_papersafe(figStimComparison, ['StimTest_ComparisonOverlay__' saveTag]);
    end
end
%% ============================================================
%  EXTRA FIGURES ONLY IF figure_mode = 'all'
%% ============================================================
if makeAllFigures
    %% ---------- One figure per model for sleep tests ----------
    for mm = 1:numel(Results)
        modelName = Results(mm).name;
        figModel = figure('Name',['SleepTest_' modelName '_PerModel'], ...
            'NumberTitle','off','Color','w');
        set(figModel,'Units','normalized','Position',[0 0 1 1]);
        tloModel = tiledlayout(figModel,2,2,'Padding','compact','TileSpacing','compact');

        for tt = 1:4
            ax = nexttile(tloModel,tt); hold(ax,'on'); axis(ax,'square');

            if tt > numel(sleepTestTransitions)
                axis(ax,'off');
                continue
            end

            tr = sleepTestTransitions{tt};
            CBV_t  = Results(mm).sleep_test.(tr).CBV;
            CI_t   = Results(mm).sleep_test.(tr).CI95;
            t_t    = Results(mm).sleep_test.(tr).t;
            pred_t = Results(mm).sleep_test.(tr).pred_nl;

            plot_cbv_ci(ax, t_t, CBV_t, CI_t, COL.CBV);
            plot(ax, t_t, pred_t, '-', 'Color', Results(mm).predColor, 'LineWidth', 1.8);

            title(ax, sprintf('%s | r=%.2f | R^2=%.2f', ...
                tr, Results(mm).sleep_test.(tr).r_nl, Results(mm).sleep_test.(tr).R2_nl), ...
                'Interpreter','none');
            xlabel(ax,'Time (s)');
            ylabel(ax,'\DeltaCBV (%)');
            xlim(ax, [min(t_t) max(t_t)]);
            trans_bar(ax, tr, [min(t_t) max(t_t)]);
            legend(ax, {'CBV CI','CBV','Pred'}, 'Location','southwest'); legend(ax,'boxoff');
        end

        title(tloModel, sprintf('Sleep test transitions (trained on %s): %s', trainTransition, modelName), ...
            'Interpreter','none');

        if opts.saveFigs
            safeName = regexprep(modelName,'[^\w]','_');
            print_papersafe(figModel, ['SleepTest_Model_' safeName '__' saveTag]);
        end
    end

    %% ---------- Stim test 2x2 figure ----------
    figStimTest = figure('Name','StimTest_2x2_ModelCompare','NumberTitle','off','Color','w');
    set(figStimTest,'Units','normalized','Position',[0 0 1 1]);
    tloS = tiledlayout(figStimTest,2,2,'Padding','compact','TileSpacing','compact');

    for mm = 1:numel(Results)
        ax = nexttile(tloS,mm); hold(ax,'on'); axis(ax,'square');
        plot_cbv_ci(ax, t_stim, CBV_stim, CI_stim, COL.CBV);
        plot(ax, t_stim, Results(mm).stim_test.pred_nl, '-', 'Color', Results(mm).predColor, 'LineWidth', 1.8);

        title(ax, sprintf('%s | stim test r=%.2f | R^2=%.2f', ...
            Results(mm).name, Results(mm).stim_test.r_nl, Results(mm).stim_test.R2_nl), ...
            'Interpreter','none');
        xlabel(ax,'Stim time (s)');
        ylabel(ax,'\DeltaCBV (%)');
        legend(ax, {'CBV CI','CBV','Pred'}, 'Location','southwest'); legend(ax,'boxoff');
    end

    if opts.saveFigs
        print_papersafe(figStimTest, ['StimTest_2x2_ModelCompare__' saveTag]);
    end

    %% ---------- Stim overlay figure ----------
    figStimOverlay = figure('Name','StimTest_Overlay_AllModels','NumberTitle','off','Color','w');
    set(figStimOverlay,'Units','normalized','Position',[0 0 1 1]);
    ax = axes(figStimOverlay); hold(ax,'on'); axis(ax,'square');

    plot_cbv_ci(ax, t_stim, CBV_stim, CI_stim, COL.CBV);
    h = gobjects(1,5);
    labels = cell(1,5);

    h(1) = plot(ax, t_stim, CBV_stim, '-', 'Color', COL.CBV, 'LineWidth', 1.4);
    labels{1} = 'CBV';

    for mm = 1:numel(Results)
        h(mm+1) = plot(ax, t_stim, Results(mm).stim_test.pred_nl, '-', ...
            'Color', Results(mm).predColor, 'LineWidth', 1.6);
        labels{mm+1} = Results(mm).name;
    end

    xlabel(ax,'Stim time (s)');
    ylabel(ax,'\DeltaCBV (%)');
    title(ax, sprintf('Stim test (trained on %s): all model predictions', trainTransition), 'Interpreter','none');
    legend(ax, h, labels, 'Location','southwest'); legend(ax,'boxoff');

    if opts.saveFigs
        print_papersafe(figStimOverlay, ['StimTestOverlay_AllModels__' saveTag]);
    end
end

%% ============================================================
%  SAVE RESULTS
%% ============================================================
ComparisonResults = struct();
ComparisonResults.opts                 = opts;
ComparisonResults.ModelDefs            = ModelDefs;
ComparisonResults.Results              = Results;
ComparisonResults.trainTransition      = trainTransition;
ComparisonResults.sleepTestTransitions = sleepTestTransitions;
ComparisonResults.saveTag              = saveTag;

ComparisonResults.sleep_trainingFile = sleepFile;
ComparisonResults.stim_test_files    = {fileCaMK_test, fileNEACh_test};

ComparisonResults.sleep_train.NE   = NE_train;
ComparisonResults.sleep_train.ACh  = ACh_train;
ComparisonResults.sleep_train.CaMK = CaMK_train;
ComparisonResults.sleep_train.CBV  = CBV_train;
ComparisonResults.sleep_train.CI95 = CI_train;
ComparisonResults.sleep_train.t    = t_train;

ComparisonResults.stim_test.NE   = NE_stim;
ComparisonResults.stim_test.ACh  = ACh_stim;
ComparisonResults.stim_test.CaMK = CaMK_stim;
ComparisonResults.stim_test.CBV  = CBV_stim;
ComparisonResults.stim_test.CI95 = CI_stim;
ComparisonResults.stim_test.t    = t_stim;

save(['ExtractedParameters_SleepTrain_SleepAndStimTest__' saveTag '.mat'], 'ComparisonResults', '-v7.3');

close all
%% ============================================================
%  Helper functions
%% ============================================================
function p_fit = fit_compare_sequential(param0, lb, ub, idx, ...
    NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, optz)

p_fit = param0;
resid = CBV(:);

stepOrder = get_active_fit_order(opts);
fprintf('Sequential order: %s\n', strjoin(stepOrder,' -> '));

for ss = 1:numel(stepOrder)
    stepName = stepOrder{ss};

    switch upper(stepName)
        case 'NE'
            if isempty(idx.NE), continue; end
            free_idx = get_NE_free_indices(idx, opts);
            p0_sub = p_fit(free_idx);
            lb_sub = lb(free_idx);
            ub_sub = ub(free_idx);

            obj = @(p_sub) objective_single_predictor_step('NE', p_sub, free_idx, p_fit, ...
                NE, CaMK, ACh, resid, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

            p_sub_fit = fmincon(obj, p0_sub, [], [], [], [], lb_sub, ub_sub, [], optz);
            p_fit(free_idx) = p_sub_fit;

            comp = predict_one_component('NE', p_fit, NE, CaMK, ACh, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);
            resid = resid - comp;

        case 'CAMK'
            if isempty(idx.CaMK), continue; end
            free_idx = idx.CaMK;
            p0_sub = p_fit(free_idx);
            lb_sub = lb(free_idx);
            ub_sub = ub(free_idx);

            obj = @(p_sub) objective_single_predictor_step('CaMK', p_sub, free_idx, p_fit, ...
                NE, CaMK, ACh, resid, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

            p_sub_fit = fmincon(obj, p0_sub, [], [], [], [], lb_sub, ub_sub, [], optz);
            p_fit(free_idx) = p_sub_fit;

            comp = predict_one_component('CaMK', p_fit, NE, CaMK, ACh, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);
            resid = resid - comp;

        case 'ACH'
            if isempty(idx.ACh), continue; end
            free_idx = idx.ACh;
            p0_sub = p_fit(free_idx);
            lb_sub = lb(free_idx);
            ub_sub = ub(free_idx);

            obj = @(p_sub) objective_single_predictor_step('ACh', p_sub, free_idx, p_fit, ...
                NE, CaMK, ACh, resid, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

            p_sub_fit = fmincon(obj, p0_sub, [], [], [], [], lb_sub, ub_sub, [], optz);
            p_fit(free_idx) = p_sub_fit;

            comp = predict_one_component('ACh', p_fit, NE, CaMK, ACh, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);
            resid = resid - comp;

        otherwise
            error('Unknown sequential step: %s', stepName);
    end
end

if opts.enable_joint_refine_after_sequential
    fprintf('Refining included kernels jointly after sequential fit...\n');
    p_fit = refine_included_kernels_joint(p_fit, lb, ub, idx, ...
        NE, CaMK, ACh, CBV, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, optz);
end
end

function stepOrder = get_active_fit_order(opts)
stepOrder = {};
baseOrder = normalize_step_order(opts.sequential_order);

for i = 1:numel(baseOrder)
    s = upper(baseOrder{i});
    switch s
        case 'NE'
            if opts.include_NE, stepOrder{end+1} = 'NE'; end
        case 'CAMK'
            if opts.include_CaMK, stepOrder{end+1} = 'CaMK'; end
        case 'ACH'
            if opts.include_ACh, stepOrder{end+1} = 'ACh'; end
    end
end

if opts.include_NE   && ~any(strcmpi(stepOrder,'NE')),   stepOrder{end+1} = 'NE';   end
if opts.include_CaMK && ~any(strcmpi(stepOrder,'CaMK')), stepOrder{end+1} = 'CaMK'; end
if opts.include_ACh  && ~any(strcmpi(stepOrder,'ACh')),  stepOrder{end+1} = 'ACh';  end
end

function ord = normalize_step_order(ordIn)
if isempty(ordIn)
    ord = {'CaMK','NE','ACh'};
    return
end
if isstring(ordIn), ordIn = cellstr(ordIn(:)).'; end
if ischar(ordIn),   ordIn = {ordIn}; end
if ~iscell(ordIn)
    error('opts.sequential_order must be cell/char/string.');
end

ord = cell(1,numel(ordIn));
for i = 1:numel(ordIn)
    s = upper(strtrim(char(ordIn{i})));
    switch s
        case {'NE'}
            ord{i} = 'NE';
        case {'CAMK','CA MK','CA_MK'}
            ord{i} = 'CaMK';
        case {'ACH','A CH','A_CH'}
            ord{i} = 'ACh';
        otherwise
            error('Unknown entry in opts.sequential_order: %s', s);
    end
end
end

function free_idx = get_NE_free_indices(idx, opts)
free_idx = idx.NE;
if ~opts.use_NE_NL
    return
end

switch lower(opts.NE_NL_shape)
    case {'inverse','hill','logistic'}
        if isfield(idx,'gammaNE') && ~isempty(idx.gammaNE)
            free_idx = [free_idx, idx.gammaNE];
        end
        if isfield(idx,'thrNE') && ~isempty(idx.thrNE)
            free_idx = [free_idx, idx.thrNE];
        end

    case 'bilateral_hill'
        flds = {'gammaNE_pos','thrNE_pos','gammaNE_neg','thrNE_neg'};
        for i = 1:numel(flds)
            if isfield(idx,flds{i}) && ~isempty(idx.(flds{i}))
                free_idx = [free_idx, idx.(flds{i})];
            end
        end
end

free_idx = unique(free_idx,'stable');
end

function J = objective_single_predictor_step(whichPred, p_sub, free_idx, p_full_base, ...
    NE, CaMK, ACh, residTarget, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx)

p_full = p_full_base;
p_full(free_idx) = p_sub;

comp = predict_one_component(whichPred, p_full, NE, CaMK, ACh, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

res = comp - residTarget;
if any(~isfinite(res))
    J = 1e12;
else
    J = norm(res,2);
end
end

function comp = predict_one_component(whichPred, p, NE, CaMK, ACh, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx)

nOut = numel(NE);
comp = zeros(nOut,1);

switch upper(whichPred)
    case 'NE'
        if isempty(idx.NE), return; end
        hNE = k_NE(p(idx.NE));
        NE_lin = trimf(filtp(hNE, NE, padK), padK);
        comp = NE_lin;
        if opts.use_NE_NL
            scale = apply_NE_scalar_NL(NE(:), p, idx, opts);
            comp = NE_lin .* scale;
        end

    case 'CAMK'
        if isempty(idx.CaMK), return; end
        hC = k_CaMK(p(idx.CaMK));
        comp = trimf(filtp(hC, CaMK, padK), padK);

    case 'ACH'
        if isempty(idx.ACh), return; end
        hA = k_ACh(p(idx.ACh));
        comp = trimf(filtp(hA, ACh, padK), padK);

    otherwise
        error('Unknown predictor: %s', whichPred);
end
end

function p_out = refine_included_kernels_joint(p_in, lb, ub, idx, ...
    NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, optz)

free_mask = false(size(p_in));
if ~isempty(idx.NE),   free_mask(idx.NE)   = true; end
if ~isempty(idx.CaMK), free_mask(idx.CaMK) = true; end
if ~isempty(idx.ACh),  free_mask(idx.ACh)  = true; end

p0_free = p_in(free_mask);
lb_free = lb(free_mask);
ub_free = ub(free_mask);

obj = @(p_free) objective_refine_kernels_only(p_free, p_in, free_mask, ...
    NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

p_free_fit = fmincon(obj, p0_free, [], [], [], [], lb_free, ub_free, [], optz);

p_out = p_in;
p_out(free_mask) = p_free_fit;
end

function J = objective_refine_kernels_only(p_free, p_fixed, free_mask, ...
    NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx)

p_full = p_fixed;
p_full(free_mask) = p_free;
[~, pred_nl] = predict_compare(p_full, NE, CaMK, ACh, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

res = pred_nl - CBV;
if any(~isfinite(res))
    J = 1e12;
else
    J = norm(res,2);
end
end

function [p0, lb, ub, idx] = make_param_space_compare(opts, ...
    p0_NE, p0_Ca, p0_ACh, ...
    lb_NE, ub_NE, lb_Ca, ub_Ca, lb_ACh, ub_ACh, ...
    gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr)

vec = []; L = []; U = []; idx = struct();

if opts.include_NE
    idx.NE = (numel(vec)+1):(numel(vec)+4);
    vec = [vec, p0_NE]; L = [L, lb_NE]; U = [U, ub_NE];
else
    idx.NE = [];
end

if opts.include_CaMK
    idx.CaMK = (numel(vec)+1):(numel(vec)+4);
    vec = [vec, p0_Ca]; L = [L, lb_Ca]; U = [U, ub_Ca];
else
    idx.CaMK = [];
end

if opts.include_ACh
    idx.ACh = (numel(vec)+1):(numel(vec)+4);
    vec = [vec, p0_ACh]; L = [L, lb_ACh]; U = [U, ub_ACh];
else
    idx.ACh = [];
end

switch lower(opts.NE_NL_shape)
    case {'inverse','hill','logistic'}
        if opts.use_NE_NL && opts.include_NE
            idx.gammaNE = numel(vec)+1;
            vec = [vec, gammaNE0]; L = [L, lb_gammaNE]; U = [U, ub_gammaNE];
            if opts.optimize_NE_threshold
                idx.thrNE = numel(vec)+1;
                vec = [vec, thr0]; L = [L, lb_thr]; U = [U, ub_thr];
            else
                idx.thrNE = [];
            end
        else
            idx.gammaNE = []; idx.thrNE = [];
        end

    case 'bilateral_hill'
        if opts.use_NE_NL && opts.include_NE
            idx.gammaNE_pos = numel(vec)+1; vec = [vec, 1.5]; L = [L, opts.lb_gammaNE_pos]; U = [U, opts.ub_gammaNE_pos];
            idx.thrNE_pos   = numel(vec)+1; vec = [vec, 0.8]; L = [L, opts.lb_thrNE_pos];   U = [U, opts.ub_thrNE_pos];
            idx.gammaNE_neg = numel(vec)+1; vec = [vec, 1.5]; L = [L, opts.lb_gammaNE_neg]; U = [U, opts.ub_gammaNE_neg];
            idx.thrNE_neg   = numel(vec)+1; vec = [vec, 0.8]; L = [L, opts.lb_thrNE_neg];   U = [U, opts.ub_thrNE_neg];
        else
            idx.gammaNE_pos = []; idx.thrNE_pos = []; idx.gammaNE_neg = []; idx.thrNE_neg = [];
        end
    otherwise
        error('Unknown opts.NE_NL_shape');
end

p0 = vec; lb = L; ub = U;
end

function J = objective_compare(p, NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx)
[~, pred_nl] = predict_compare(p, NE, CaMK, ACh, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);
res = pred_nl - CBV;
if any(~isfinite(res))
    J = 1e12;
else
    J = norm(res,2);
end
end

function [pred_lin, pred_nl, parts] = predict_compare(p, NE, CaMK, ACh, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx)

nOut = numel(NE);
NE_lin   = zeros(nOut,1);
NE_nl    = zeros(nOut,1);
CaMK_lin = zeros(nOut,1);
ACh_lin  = zeros(nOut,1);
hNE = []; hC = []; hA = [];

if opts.include_NE && ~isempty(idx.NE)
    hNE    = k_NE(p(idx.NE));
    NE_lin = trimf(filtp(hNE, NE, padK), padK);
    NE_nl  = NE_lin;
    if opts.use_NE_NL
        scale = apply_NE_scalar_NL(NE(:), p, idx, opts);
        NE_nl = NE_lin .* scale;
    end
end

if opts.include_CaMK && ~isempty(idx.CaMK)
    hC       = k_CaMK(p(idx.CaMK));
    CaMK_lin = trimf(filtp(hC, CaMK, padK), padK);
end

if opts.include_ACh && ~isempty(idx.ACh)
    hA      = k_ACh(p(idx.ACh));
    ACh_lin = trimf(filtp(hA, ACh, padK), padK);
end

pred_lin = NE_lin + CaMK_lin + ACh_lin;
pred_nl  = NE_nl  + CaMK_lin + ACh_lin;

parts = struct('NE_lin',NE_lin,'NE_nl',NE_nl,'CaMK_lin',CaMK_lin,'ACh_lin',ACh_lin, ...
    'hNE',hNE,'hC',hC,'hA',hA);
end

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
        mask = xraw>=0;
        scale(mask)  = scale_pos(mask);
        scale(~mask) = scale_neg(~mask);

    otherwise
        scale = ones(size(xraw));
end
end

function y = sympad(x, n)
x = x(:);
if n <= 0, y = x; return; end
n = min(n, numel(x)-1);
if n <= 0, y = x; return; end
y = [flipud(x(1:n)); x; flipud(x(end-n+1:end))];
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

oldUnits = fig.Units;
oldPos   = fig.Position;
oldWinState = '';

try
    oldWinState = fig.WindowState;
catch
end

set(fig,'Units','normalized');
fig.Position = [0 0 1 1];
drawnow;

try
    fig.WindowState = 'maximized';
    drawnow;
catch
end

print(fig,'-dpng','-r300',[basename '.png']);

try
    if ~isempty(oldWinState)
        fig.WindowState = oldWinState;
    end
catch
end
set(fig,'Units',oldUnits,'Position',oldPos);
end

function val = rsq(y, yhat)
y = y(:); yhat = yhat(:); m = mean(y,'omitnan');
SSres = nansum((y - yhat).^2);
SStot = nansum((y - m).^2);
val = 1 - SSres/max(SStot,eps);
end

function a = aic_ll(y, yhat, k)
y = y(:); yhat = yhat(:);
n = numel(y);
SSE = nansum((y - yhat).^2);
a = n*log(max(SSE/n,eps)) + 2*k;
end

function v = get_opt(s, field, dflt)
if isfield(s, field) && ~isempty(s.(field))
    v = s.(field);
else
    v = dflt;
end
end

function strs = kernelLegendStrings(parts)
strs = {};
if ~isempty(parts.hNE), strs{end+1} = 'NE'; end
if ~isempty(parts.hC),  strs{end+1} = 'CaMK'; end
if ~isempty(parts.hA),  strs{end+1} = 'ACh'; end
if isempty(strs), strs = {'none'}; end
end

function trans_bar(ax, trans, span)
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
ylim([y_min yt]);
end