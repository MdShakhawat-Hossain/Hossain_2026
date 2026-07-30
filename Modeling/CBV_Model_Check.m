%% ============================================================
%  Compare 4 CBV models:
%    1) NE
%    2) NE + ACh
%    3) NE + CaMK
%    4) NE + ACh + CaMK
%
%  Supports:
%    - joint fitting
%    - sequential fitting with user-defined order
%
%  Training data:
%    - stim_PopulationMeanCI_All.mat
%    - stim_PopulationMeanCI_All_NEACh.mat
%
%  Sleep test data:
%    - SleepData_CombinedTransitionAverages.mat
%
%  Figure modes:
%    - 'all'        : make all figures
%    - 'comparison' : make only 3 figures
%                     1) training comparison
%                     2) kernel comparison
%                     3) sleep overlay comparison
%% ============================================================

clear; clc; close all

%% ---------------- Options ----------------
opts.fit_mode = 'sequential';   % 'joint' | 'sequential'

% For sequential fitting, choose order here:
% examples:
%   {'CaMK','NE','ACh'}
%   {'NE','ACh','CaMK'}
%   {'ACh','NE','CaMK'}
opts.sequential_order = {'NE','CaMK','ACh'};
opts.useDualYAxis_sleep = false;   % true = yyaxis, false = single axis
opts.plotSleepBar = false;   % true = show bar, false = hide
opts.plotAChKernelOnRightAxis = false;   % default


% --- figure generation mode ---
opts.figure_mode = 'comparison';   % 'all' | 'comparison'

% --- NE nonlinearity ---
opts.use_NE_NL             = false;
opts.NE_NL_shape           = 'bilateral_hill';   % 'hill' | 'bilateral_hill' | 'inverse' | 'logistic'
opts.optimize_NE_threshold = true;
opts.NE_thresh_fixed       = 5.0;

% --- Post-sequential refinement ---
opts.enable_joint_refine_after_sequential = true;

% --- sampling / kernels ---
opts.fs         = 30;
opts.kernel_len = 15;

% --- 1 s median filter on all training/test traces ---
opts.useMedianFilter  = false;
opts.medianFilter_sec = 0.25;   % seconds

% --- which saved CBV traces to use when combining stim files ---
opts.cbvField = 'rawUsed';   % 'rawUsed' or 'raw'

% --- save figs ---
opts.saveFigs = true;

% --- optional restricted fitting/evaluation window for event-like data ---
% applies to stim training fit and whisk/movement tests only
% does NOT apply to sleep transitions
opts.useRestrictedEventWindow = true;
opts.eventFitWindow_sec = [-5 15];   % [start end] in seconds
%% ---------------- Figure/File naming tag ----------------
figTag = make_fig_tag(opts);

%% ---------------- Colors ----------------
COL.NE   = [0 0.7 0.0];
COL.CaMK = [0.6 0.2 0.8];
COL.ACh  = [0 0 1];
COL.CBV  = [1 0 0];

COL.pred1 = [0.10 0.70 0.10];        % NE
COL.pred2 = [0.00 0.45 0.74];        % NE+ACh
COL.pred3 = [0.49 0.18 0.56];        % NE+CaMK
COL.pred4 = [0.197, 0.443, 0.467];   % NE+ACh+CaMK

%% ---------------- Load training data ----------------
fileCaMK_train  = 'stim_PopulationMeanCI_All.mat';
fileNEACh_train = 'stim_PopulationMeanCI_All_NEACh.mat';

if ~isfile(fileCaMK_train)
    error('%s not found.', fileCaMK_train);
end
if ~isfile(fileNEACh_train)
    error('%s not found.', fileNEACh_train);
end

S1 = load(fileCaMK_train,'PopEventStats');
S2 = load(fileNEACh_train,'PopEventStats');

PopEventStats_CaMK  = S1.PopEventStats;
PopEventStats_NEACh = S2.PopEventStats;

% --- training predictors ---
CaMK = PopEventStats_CaMK.panels.Contra.GFP_NE.mean;   CaMK = CaMK(:);
NE   = PopEventStats_NEACh.panels.Contra.GFP_NE.mean;  NE   = NE(:);
ACh  = PopEventStats_NEACh.panels.Contra.GFP_ACh.mean; ACh  = ACh(:);

% --- combine training CBV from both files using saved raw traces ---
CBV1_raw = PopEventStats_CaMK.panels.Contra.CBV_NE.(opts.cbvField);
CBV2_raw = PopEventStats_NEACh.panels.Contra.CBV_NE.(opts.cbvField);

if isempty(CBV1_raw) && isempty(CBV2_raw)
    error('No training CBV raw traces found.');
elseif isempty(CBV1_raw)
    CBV_all = CBV2_raw;
elseif isempty(CBV2_raw)
    CBV_all = CBV1_raw;
else
    if size(CBV1_raw,2) ~= size(CBV2_raw,2)
        error('Training CBV trace lengths do not match.');
    end
    CBV_all = [CBV1_raw; CBV2_raw];
end

%% ---------------- Apply 1 s median filter to ALL training data ----------------
medWin = make_median_window(opts.fs, opts.medianFilter_sec);

if opts.useMedianFilter
    NE   = apply_medfilt_vec(NE,   medWin);
    ACh  = apply_medfilt_vec(ACh,  medWin);
    CaMK = apply_medfilt_vec(CaMK, medWin);

    CBV_all = apply_medfilt_rows(CBV_all, medWin);
end

N_per_t   = sum(~isnan(CBV_all),1);
CBV_mean  = mean(CBV_all,1,'omitnan');
CBV_std   = std(CBV_all,0,1,'omitnan');
CBV_sem   = CBV_std ./ sqrt(max(N_per_t,1));
tcrit     = tinv(0.975, max(N_per_t - 1, 1));
tcrit(N_per_t < 2) = NaN;
CBV_ci95  = tcrit .* CBV_sem;

CBV  = CBV_mean(:);
CI95 = CBV_ci95(:);

t = linspace(-15, 15, numel(CBV)).';
%% ---------------- Event fitting/evaluation mask (stim only, not sleep) ----------------
if opts.useRestrictedEventWindow
    trainMask = t >= opts.eventFitWindow_sec(1) & t <= opts.eventFitWindow_sec(2);
else
    trainMask = true(size(t));
end
%% ---------------- Load sleep test data ----------------
sleepFile = 'SleepData_CombinedTransitionAverages.mat';
if ~isfile(sleepFile)
    error('%s not found.', sleepFile);
end
Ssleep = load(sleepFile,'SleepData');
SleepData = Ssleep.SleepData;

transitionList = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

%% ---------------- Kernel helpers ----------------
fs       = opts.fs;
t_kernel = (0:1/fs:opts.kernel_len).';
padK     = 5*fs;

% Improved gamma_fun to prevent division by zero during optimization
gamma_fun = @(tt,a,b) (tt.^(a-1).*exp(-tt./max(b,0.01))) ./ (max(b,0.01).^a .* gamma(a) + eps);

% NE is forced negative (pure vasoconstrictor)
k_NE   = @(p) -p(1)*gamma_fun(max(t_kernel-p(4),0), p(2), p(3)); 
% ACh and CaMK remain vasodilators
k_CaMK = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0), p(2), p(3));
k_ACh  = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0), p(2), p(3));
filtp = @(h,x,pN) filter(h,1,sympad(x,pN));
trimf = @(y,pN) y(pN+1:end-pN);
%% ---------------- Shared initial params / bounds ----------------
% Format: [Amplitude (Gain), Alpha (Shape), Beta (Scale), Delay (s)]


% NE: Needs to be fast and early
p0_NE   = [0.015, 1.5, 0.4, 0.05]; 
lb_NE   = [0.00001, 0, 0.1, 0.010]; 
ub_NE   = [1.60, 3.0, 3.0, 0.50];  

% ACh: Moderate speed, unique variance
p0_ACh  = [0.0020, 1.5, 0.01, 0.10]; 
lb_ACh  = [0.00001, 0.2, 0.2, 0.20]; 
ub_ACh  = [0.1, 5.0, 2.0, 1.50]; 

% CaMK: The 'slow tank'
p0_CaMK = [0.010, 1, .5, 0.240]; 
lb_CaMK = [0.00001, 0.1, 0.2, 0.010]; 
ub_CaMK = [1.80, 5.0, 2.0, 1.00];



NE_lin0   = trimf(filtp(k_NE(p0_NE), NE, padK), padK);
gammaNE0  = max(0.05, 0.4*std(NE_lin0));

lb_thr      = get_opt(opts, 'lb_thrNE',     0.1);
ub_thr      = get_opt(opts, 'ub_thrNE',     10);
lb_gammaNE  = get_opt(opts, 'lb_gammaNE',   0.0);
ub_gammaNE  = get_opt(opts, 'ub_gammaNE',   10);

opts.lb_thrNE_pos   = get_opt(opts, 'lb_thrNE_pos',   0.25);
opts.ub_thrNE_pos   = get_opt(opts, 'ub_thrNE_pos',   3.00);
opts.lb_gammaNE_pos = get_opt(opts, 'lb_gammaNE_pos', 0.75);
opts.ub_gammaNE_pos = get_opt(opts, 'ub_gammaNE_pos', 4.00);

opts.lb_thrNE_neg   = get_opt(opts, 'lb_thrNE_neg',   0.25);
opts.ub_thrNE_neg   = get_opt(opts, 'ub_thrNE_neg',   5.00);
opts.lb_gammaNE_neg = get_opt(opts, 'lb_gammaNE_neg', 0.75);
opts.ub_gammaNE_neg = get_opt(opts, 'ub_gammaNE_neg', 4.00);

thr0 = get_opt(opts, 'NE_thresh_fixed', 2.0);

optz = optimoptions('fmincon', 'Algorithm','interior-point', ...
    'Display','off', 'MaxIterations',5000, ...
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
ModelDefs(1).seqOrder     = {'NE'};

ModelDefs(2).name         = 'NE+ACh';
ModelDefs(2).include_NE   = true;
ModelDefs(2).include_ACh  = true;
ModelDefs(2).include_CaMK = false;
ModelDefs(2).predColor    = COL.pred2;
ModelDefs(2).seqOrder     = {'NE','ACh'};

ModelDefs(3).name         = 'NE+CaMK';
ModelDefs(3).include_NE   = true;
ModelDefs(3).include_ACh  = false;
ModelDefs(3).include_CaMK = true;
ModelDefs(3).predColor    = COL.pred3;
ModelDefs(3).seqOrder     = {'CaMK','NE'};   

ModelDefs(4).name         = 'NE+ACh+CaMK';
ModelDefs(4).include_NE   = true;
ModelDefs(4).include_ACh  = true;
ModelDefs(4).include_CaMK = true;
ModelDefs(4).predColor    = COL.pred4;
ModelDefs(4).seqOrder     = {'CaMK','NE','ACh'};

Results = struct();


%% ---------------- Data Diagnostic ----------------
% Check if your predictors are 'Identifiable'
regressors = [NE, ACh, CaMK];
R = corr(regressors, 'rows', 'complete');
VIF = diag(inv(R)); % Variance Inflation Factor

fprintf('\n--- Data Multi-collinearity Check ---\n');
fprintf('Correlation NE vs ACh: %.3f\n', R(1,2));
if any(VIF > 5)
    fprintf('Warning: High VIF detected (%.2f). Parameters WILL likely latch.\n', max(VIF));
    fprintf('Consider orthogonalizing NE and ACh before fitting.\n');
end
%% ============================================================
%  FIT ALL 4 MODELS
%% ============================================================

for mm = 1:numel(ModelDefs)
    M = ModelDefs(mm);
    fprintf('\n==================================================\n');
    fprintf('Fitting model %d/%d: %s\n', mm, numel(ModelDefs), M.name);
    fprintf('==================================================\n');

    opts_model = opts;
    opts_model.include_ACh  = M.include_ACh;
    opts_model.include_CaMK = M.include_CaMK;
    opts_model.include_NE   = M.include_NE;
    opts_model.sequential_order = M.seqOrder;
    opts_model.fitMask_event = trainMask;

    [param0, lb, ub, idx] = make_param_space_compare(opts_model, ...
        p0_NE, p0_CaMK, p0_ACh, ...
        lb_NE, ub_NE, lb_CaMK, ub_CaMK, lb_ACh, ub_ACh, ...
        gammaNE0, lb_gammaNE, ub_gammaNE, thr0, lb_thr, ub_thr);

    fitInfo = struct();
    fitInfo.method = '';
    fitInfo.bestObjective = NaN;
    fitInfo.exitflag = NaN;
    fitInfo.output = [];
    fitInfo.solutions = [];

    switch lower(opts_model.fit_mode)
        case 'joint'
            obj = @(p) objective_compare(p, NE, CaMK, ACh, CBV, trainMask, ...
                    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts_model, idx);

            problem = createOptimProblem('fmincon', ...
                'objective', obj, ...
                'x0', param0, ...
                'lb', lb, ...
                'ub', ub, ...
                'options', optz);

            ms = MultiStart('UseParallel', true, 'Display', 'off');
            nStarts = 20;

            [p_fit, fval, exitflag, output, solutions] = run(ms, problem, nStarts);

            fitInfo.method        = 'MultiStart_joint';
            fitInfo.bestObjective = fval;
            fitInfo.exitflag      = exitflag;
            fitInfo.output        = output;
            fitInfo.solutions     = solutions;

        case 'sequential'

            [p_fit] = fit_compare_sequential(param0, lb, ub, idx, ...
                NE, CaMK, ACh, CBV, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts_model, optz);
            
            % compute objective after fit
            fval = objective_compare(p_fit, NE, CaMK, ACh, CBV, trainMask, ...
                    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts_model, idx);
            
            exitflag = NaN;
            output   = [];
            solutions = [];
            
            fitInfo.method        = 'Sequential';
            fitInfo.bestObjective = fval;
            fitInfo.exitflag      = exitflag;
            fitInfo.output        = output;
            fitInfo.solutions     = solutions;
            %{
            nStarts = 3;

            [p_fit, fval, exitflag, output, solutions] = ...
                fit_compare_sequential_multistart(param0, lb, ub, idx, ...
                NE, CaMK, ACh, CBV, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts_model, optz, nStarts);

            fitInfo.method        = 'MultiStart_sequential';
            fitInfo.bestObjective = fval;
            fitInfo.exitflag      = exitflag;
            fitInfo.output        = output;
            fitInfo.solutions     = solutions;
            %}

        otherwise
            error('Unknown fit_mode: %s', opts_model.fit_mode);
    end

    [pred_lin, pred_nl, parts] = predict_compare(p_fit, NE, CaMK, ACh, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts_model, idx);

    Results(mm).name       = M.name;
    Results(mm).opts       = opts_model;
    Results(mm).idx        = idx;
    Results(mm).p_fit      = p_fit;
    Results(mm).pred_lin   = pred_lin;
    Results(mm).pred_nl    = pred_nl;
    Results(mm).parts      = parts;

    Results(mm).r_lin      = corr(CBV(trainMask), pred_lin(trainMask), 'rows','complete');
    Results(mm).r_nl       = corr(CBV(trainMask), pred_nl(trainMask),  'rows','complete');
    Results(mm).R2_lin     = rsq(CBV(trainMask), pred_lin(trainMask));
    Results(mm).R2_nl      = rsq(CBV(trainMask), pred_nl(trainMask));
    Results(mm).AIC_lin    = aic_ll(CBV(trainMask), pred_lin(trainMask), numel(p_fit));
    Results(mm).AIC_nl     = aic_ll(CBV(trainMask), pred_nl(trainMask),  numel(p_fit));

    Results(mm).predColor  = M.predColor;
    Results(mm).fit_order  = get_active_fit_order(opts_model);
    Results(mm).paramTable = make_param_table(Results(mm));
    Results(mm).fitInfo    = fitInfo;

    disp(' ');
    disp(['Learned parameters for model: ' Results(mm).name]);
    disp(Results(mm).paramTable);
end

% --- combined learned-parameter table for command window ---
AllParamTables = cell(numel(Results),1);
for mm = 1:numel(Results)
    T = Results(mm).paramTable;
    T.Model = repmat(string(Results(mm).name), height(T), 1);
    T = movevars(T, 'Model', 'before', 'Parameter');
    AllParamTables{mm} = T;
end
LearnedParamsTable = vertcat(AllParamTables{:});

disp(' ');
disp('================ Learned parameters across all models ================');
disp(LearnedParamsTable);


%% ============================================================
%  OPTIONAL FIGURES: only when opts.figure_mode = 'all'
%% ============================================================
if strcmpi(opts.figure_mode, 'all')

    %% ------------------------------------------------------------
    %  STIM ORIGINAL SIGNALS OVERLAY
    %% ------------------------------------------------------------
    figStimSignals = figure('Name',['Stim_OriginalSignals_Overlay_' figTag], ...
        'NumberTitle','off','Color','w');
    axStim = axes(figStimSignals); hold(axStim,'on'); axis(axStim,'square');

    plot(axStim, t, CBV,  '-', 'Color', COL.CBV,  'LineWidth', 1.8);
    plot(axStim, t, NE,   '-', 'Color', COL.NE,   'LineWidth', 1.6);
    plot(axStim, t, ACh,  '-', 'Color', COL.ACh,  'LineWidth', 1.6);
    plot(axStim, t, CaMK, '-', 'Color', COL.CaMK, 'LineWidth', 1.6);

    xlabel(axStim,'Time (s)');
    ylabel(axStim,'Signal (\DeltaCBV (%) )');
    title(axStim,'Stim data: median-filtered CBV, NE, ACh, and CaMKIIa','Interpreter','none');
    legend(axStim, {'CBV','NE','ACh','CaMKIIa'}, 'Location','best');
    legend(axStim,'boxoff');
    grid(axStim,'on');
    xlim(axStim,[min(t) max(t)]);

    if opts.saveFigs
        print_papersafe(figStimSignals, ['Stim_OriginalSignals_Overlay_' figTag]);
    end
end

%% ============================================================
%  TRAINING FIGURE: 2x2, one model per subplot
%  always made
%% ============================================================
figTrain = figure('Name',['Fitting_' figTag], ...
    'NumberTitle','off','Color','w');
tlo = tiledlayout(figTrain,2,2,'Padding','compact','TileSpacing','compact');

for mm = 1:numel(Results)
    ax = nexttile(tlo,mm); hold(ax,'on'); axis(ax,'square');
    plot_cbv_ci(ax, t(trainMask), CBV(trainMask), CI95(trainMask), COL.CBV);
    plot(ax, t(trainMask), Results(mm).pred_nl(trainMask), '-', ...
        'Color', Results(mm).predColor, 'LineWidth', 1.8);
    xlim(ax,[t(find(trainMask,1,'first')) t(find(trainMask,1,'last'))]);

    title(ax, sprintf('%s | r=%.2f | R^2=%.2f', ...
        Results(mm).name, Results(mm).r_nl, Results(mm).R2_nl), 'Interpreter','none');
    xlabel(ax,'Time (s)');
    ylabel(ax,'\DeltaCBV (%)');
    legend(ax, {'CBV CI','CBV','Pred'}, 'Location','northwest'); legend(ax,'boxoff');
end

if opts.saveFigs
    print_papersafe(figTrain, ['Fitting_' figTag]);
end

%% ============================================================
%  KERNEL FIGURE: 2x2, one model per subplot
%  always made
%% ============================================================
figK = figure('Name',['Kernels_' figTag], ...
    'NumberTitle','off','Color','w');
tloK = tiledlayout(figK,2,2,'Padding','compact','TileSpacing','compact');

for mm = 1:numel(Results)
    ax = nexttile(tloK,mm); hold(ax,'on'); axis(ax,'square');

    % --- detect which kernels exist ---
    hasNE = ~isempty(Results(mm).parts.hNE);
    hasC  = ~isempty(Results(mm).parts.hC);
    hasA  = ~isempty(Results(mm).parts.hA);

    % --- full model condition ---
    isFullModel = hasNE && hasC && hasA;

    % ===============================
    % === CONDITIONAL YYAXIS LOGIC ===
    % ===============================
    if isFullModel && isfield(opts,'plotAChKernelOnRightAxis') && opts.plotAChKernelOnRightAxis

        % LEFT AXIS: NE + CaMK
        yyaxis(ax,'left')
        if hasNE
            hNE = plot(ax, t_kernel, Results(mm).parts.hNE, '-', ...
                'Color', COL.NE, 'LineWidth', 2);
        else
            hNE = [];
        end
        if hasC
            hC = plot(ax, t_kernel, Results(mm).parts.hC, '-', ...
                'Color', COL.CaMK, 'LineWidth', 2);
        else
            hC = [];
        end
        ylabel(ax,'NE / CaMK kernel')

        % RIGHT AXIS: ACh
        yyaxis(ax,'right')
        if hasA
            hA = plot(ax, t_kernel, Results(mm).parts.hA, '-', ...
                'Color', COL.ACh, 'LineWidth', 2);
        else
            hA = [];
        end
        ylabel(ax,'ACh kernel')

        % Legend (preserve order)
        legStr = kernelLegendStrings(Results(mm).parts);
        hAll = [hNE, hC, hA];
        hAll = hAll(~cellfun(@isempty, num2cell(hAll)));

        legend(ax, hAll, legStr, 'Location','northeast');
        legend(ax,'boxoff');

    else
        % ===== ORIGINAL BEHAVIOR =====
        if hasNE
            plot(ax, t_kernel, Results(mm).parts.hNE, '-', ...
                'Color', COL.NE, 'LineWidth', 2);
        end
        if hasC
            plot(ax, t_kernel, Results(mm).parts.hC, '-', ...
                'Color', COL.CaMK, 'LineWidth', 2);
        end
        if hasA
            plot(ax, t_kernel, Results(mm).parts.hA, '-', ...
                'Color', COL.ACh, 'LineWidth', 2);
        end

        ylabel(ax,'Kernel amp');
        legend(ax, kernelLegendStrings(Results(mm).parts), ...
            'Location','northeast');
        legend(ax,'boxoff');
    end

    xlabel(ax,'Lag (s)');
    title(ax, sprintf('%s\nOrder: %s', Results(mm).name, ...
        strjoin(Results(mm).fit_order,' -> ')), ...
        'Interpreter','none');
end

if opts.saveFigs
    baseName = ['Kernels_' figTag];

    print_papersafe(figK, baseName);   % existing (PDF + PNG)
    savefig(figK, [baseName '.fig']);  % <-- ADD THIS LINE
end

%% ============================================================
%  SLEEP TESTS
%% ============================================================
SleepResults = struct();

%% ------------------------------------------------------------
%  FORMAT 1: 4 separate figures (one per model)
%  only when opts.figure_mode = 'all'
%% ------------------------------------------------------------
if strcmpi(opts.figure_mode, 'all')
    for mm = 1:numel(Results)
        modelName = Results(mm).name;
        safeModelName = safe_str(modelName);

        figModel = figure('Name',['Sleep_' safeModelName '_Transitions_' figTag], ...
            'NumberTitle','off','Color','w');
        tloModel = tiledlayout(figModel,2,2,'Padding','compact','TileSpacing','compact');

        for tt = 1:numel(transitionList)
            tr = transitionList{tt};
            ax = nexttile(tloModel,tt); hold(ax,'on'); axis(ax,'square');

            if ~isfield(SleepData.transitions, tr) || isempty(SleepData.transitions.(tr).CBV)
                axis(ax,'off');
                title(ax,[tr ' (no data)'],'Interpreter','none');
                continue
            end

            D = SleepData.transitions.(tr);

            t_test = D.time(:);
            if isempty(t_test)
                t_test = (1:numel(D.CBV))/fs - 30;
            end

            NE_t   = D.NE(:);
            ACh_t  = D.ACh(:);
            CaMK_t = D.CaMK(:);
            CBV_t  = D.CBV(:);
            CI_t   = D.CBV_CI95(:);

            if opts.useMedianFilter
                NE_t   = apply_medfilt_vec(NE_t,   medWin);
                ACh_t  = apply_medfilt_vec(ACh_t,  medWin);
                CaMK_t = apply_medfilt_vec(CaMK_t, medWin);
                CBV_t  = apply_medfilt_vec(CBV_t,  medWin);
                CI_t   = apply_medfilt_vec(CI_t,   medWin);
            end

            [pred_lin_t, pred_nl_t, parts_t] = predict_compare(Results(mm).p_fit, NE_t, CaMK_t, ACh_t, ...
                k_NE, k_CaMK, k_ACh, filtp, trimf, padK, Results(mm).opts, Results(mm).idx);

            SleepResults.(tr)(mm).name    = Results(mm).name;
            SleepResults.(tr)(mm).pred    = pred_nl_t;
            SleepResults.(tr)(mm).predlin = pred_lin_t;
            SleepResults.(tr)(mm).r       = corr(CBV_t, pred_nl_t, 'rows','complete');
            SleepResults.(tr)(mm).R2      = rsq(CBV_t, pred_nl_t);
            SleepResults.(tr)(mm).AIC     = aic_ll(CBV_t, pred_nl_t, numel(Results(mm).p_fit));
            SleepResults.(tr)(mm).parts   = parts_t;

            if opts.useDualYAxis_sleep
                yyaxis(ax,'left')
            end
            hPred = plot(ax, t_test, pred_nl_t, '-', ...
                'Color', Results(mm).predColor, 'LineWidth', 1.8);

            if opts.useDualYAxis_sleep
                ylabel(ax,'Predicted CBV (\DeltaCBV %)');
                yyaxis(ax,'right')
            end

            [hCI, hCBV] = plot_cbv_ci(ax, t_test, CBV_t, CI_t, COL.CBV); %#ok<NASGU>

            if opts.useDualYAxis_sleep
                ylabel(ax,'Original CBV (\DeltaCBV %)');
            else
                ylabel(ax,'\DeltaCBV (%)');
            end

            title(ax, sprintf('%s | r=%.2f | R^2=%.2f', ...
                tr, SleepResults.(tr)(mm).r, SleepResults.(tr)(mm).R2), 'Interpreter','none');

            xlabel(ax,'Time (s)');
            xlim(ax, [min(t_test) max(t_test)]);
            if opts.plotSleepBar
                trans_bar(ax, tr, [min(t_test) max(t_test)]);
            end
            legend(ax, [hCBV hPred], {'CBV','Pred'}, 'Location','southwest');
            legend(ax,'boxoff');
        end

        title(tloModel, ['Sleep transitions: ' modelName], 'Interpreter','none');

        if opts.saveFigs
            print_papersafe(figModel, ['Sleep_Model_' safeModelName '_Transitions_' figTag]);
        end
    end
end

%% ------------------------------------------------------------
%  FORMAT 2: one figure, 2x2 by transition,
%  each subplot has original CBV + selected model predictions
%  (exclude NE-only model)
%% ------------------------------------------------------------
figSleepOverlay = figure('Name',['Sleep_Overlay_SelectedModels_' figTag], ...
    'NumberTitle','off','Color','w');
tloSO = tiledlayout(figSleepOverlay,2,2,'Padding','compact','TileSpacing','compact');

% --- keep all models except NE-only ---
keepModel = ~strcmp({Results.name}, 'NE');
ResultsPlot = Results(keepModel);

for tt = 1:numel(transitionList)
    tr = transitionList{tt};
    ax = nexttile(tloSO,tt); hold(ax,'on'); axis(ax,'square');

    if ~isfield(SleepData.transitions, tr) || isempty(SleepData.transitions.(tr).CBV)
        axis(ax,'off');
        title(ax,[tr ' (no data)'],'Interpreter','none');
        continue
    end

    D = SleepData.transitions.(tr);
    t_test = D.time(:);
    if isempty(t_test)
        t_test = (1:numel(D.CBV))/fs - 30;
    end

    NE_t   = D.NE(:);
    ACh_t  = D.ACh(:);
    CaMK_t = D.CaMK(:);
    CBV_t  = D.CBV(:);
    CI_t   = D.CBV_CI95(:);

    if opts.useMedianFilter
        NE_t   = apply_medfilt_vec(NE_t,   medWin);
        ACh_t  = apply_medfilt_vec(ACh_t,  medWin);
        CaMK_t = apply_medfilt_vec(CaMK_t, medWin);
        CBV_t  = apply_medfilt_vec(CBV_t,  medWin);
        CI_t   = apply_medfilt_vec(CI_t,   medWin);
    end

    hPred = gobjects(1,numel(ResultsPlot));

    if opts.useDualYAxis_sleep
        yyaxis(ax,'left')
    end

    for mm = 1:numel(ResultsPlot)
        [~, pred_nl_t] = predict_compare(ResultsPlot(mm).p_fit, NE_t, CaMK_t, ACh_t, ...
            k_NE, k_CaMK, k_ACh, filtp, trimf, padK, ResultsPlot(mm).opts, ResultsPlot(mm).idx);

        SleepResults.(tr)(mm).name    = ResultsPlot(mm).name;
        SleepResults.(tr)(mm).pred    = pred_nl_t;
        SleepResults.(tr)(mm).predlin = [];
        SleepResults.(tr)(mm).r       = corr(CBV_t, pred_nl_t, 'rows','complete');
        SleepResults.(tr)(mm).R2      = rsq(CBV_t, pred_nl_t);
        SleepResults.(tr)(mm).AIC     = aic_ll(CBV_t, pred_nl_t, numel(ResultsPlot(mm).p_fit));
        SleepResults.(tr)(mm).parts   = [];

        hPred(mm) = plot(ax, t_test, pred_nl_t, '-', ...
            'Color', ResultsPlot(mm).predColor, 'LineWidth', 1.6);
    end

    if opts.useDualYAxis_sleep
        ylabel(ax,'Predicted CBV (\DeltaCBV %)');
        yyaxis(ax,'right')
    end

    [hCI, hCBV] = plot_cbv_ci(ax, t_test, CBV_t, CI_t, COL.CBV); %#ok<NASGU>

    if opts.useDualYAxis_sleep
        ylabel(ax,'Original CBV (\DeltaCBV %)');
    else
        ylabel(ax,'\DeltaCBV (%)');
    end

    title(ax, tr, 'Interpreter','none');
    xlabel(ax,'Time (s)');
    xlim(ax, [min(t_test) max(t_test)]);

    if opts.plotSleepBar
        yyaxis(ax,'left')
        trans_bar(ax, tr, [min(t_test) max(t_test)]);
    end

    %% ===== FIX Y-LIMITS HERE =====
    if opts.useDualYAxis_sleep
        % LEFT axis (predictions)
        yyaxis(ax,'left')
        y_pred = [];
        for mm2 = 1:numel(ResultsPlot)
            y_pred = [y_pred; SleepResults.(tr)(mm2).pred]; %#ok<AGROW>
        end
        ylim([min(y_pred,[],'omitnan') max(y_pred,[],'omitnan')])

        % RIGHT axis (CBV)
        yyaxis(ax,'right')
        ylim([min(CBV_t,[],'omitnan') max(CBV_t,[],'omitnan')])
    else
        % single axis
        y_all = CBV_t;
        for mm2 = 1:numel(ResultsPlot)
            y_all = [y_all; SleepResults.(tr)(mm2).pred]; %#ok<AGROW>
        end
        ylim([min(y_all,[],'omitnan') max(y_all,[],'omitnan')])
    end

    labels = [{'CBV'}, {ResultsPlot.name}];
    legend(ax, [hCBV hPred], labels, 'Location','best');
    legend(ax,'boxoff');
end

if opts.saveFigs
    print_papersafe(figSleepOverlay, ['Sleep_Overlay_SelectedModels_' figTag]);
end
%% ============================================================
%  WHISK TEST (uses trained model, same as sleep)
%  plots original + selected models only (exclude NE-only)
%% ============================================================

% -------- load whisk data --------
whiskFile = 'WhiskData_Combined_Whisk2to5.mat';
if ~isfile(whiskFile)
    error('%s not found.', whiskFile);
end

Swhisk = load(whiskFile,'WhiskData');
W = Swhisk.WhiskData.whisk_2_to_5;

t_whisk   = W.time(:);
if opts.useRestrictedEventWindow
    whiskMask = t_whisk >= opts.eventFitWindow_sec(1) & t_whisk <= opts.eventFitWindow_sec(2);
else
    whiskMask = true(size(t_whisk));
end
NE_w      = W.NE(:);
ACh_w     = W.ACh(:);
CaMK_w    = W.CaMK(:);
CBV_w     = W.CBV(:);
CI_w      = W.CBV_CI95(:);

% optional median filter (same as training)
if opts.useMedianFilter
    NE_w   = apply_medfilt_vec(NE_w,   medWin);
    ACh_w  = apply_medfilt_vec(ACh_w,  medWin);
    CaMK_w = apply_medfilt_vec(CaMK_w, medWin);
    CBV_w  = apply_medfilt_vec(CBV_w,  medWin);
    CI_w   = apply_medfilt_vec(CI_w,   medWin);
end

% -------- keep all models except NE-only --------
keepModel = ~strcmp({Results.name}, 'NE');
ResultsPlot = Results(keepModel);

%% -------- figure --------
figWhisk = figure('Name',['Whisk_Test_SelectedModels_' figTag], ...
    'NumberTitle','off','Color','w');

ax = axes(figWhisk); hold(ax,'on'); axis(ax,'square');

hPred = gobjects(1,numel(ResultsPlot));

% -------- predictions --------
if opts.useDualYAxis_sleep
    yyaxis(ax,'left')
end

for mm = 1:numel(ResultsPlot)

    [~, pred_w] = predict_compare(ResultsPlot(mm).p_fit, ...
        NE_w, CaMK_w, ACh_w, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, ...
        ResultsPlot(mm).opts, ResultsPlot(mm).idx);

    hPred(mm) = plot(ax, t_whisk(whiskMask), pred_w(whiskMask), '-', ...
        'Color', ResultsPlot(mm).predColor, 'LineWidth', 1.8);

    % store metrics
    WhiskResults(mm).name = ResultsPlot(mm).name;
    WhiskResults(mm).r    = corr(CBV_w(whiskMask), pred_w(whiskMask), 'rows','complete');
    WhiskResults(mm).R2   = rsq(CBV_w(whiskMask), pred_w(whiskMask));
end

if opts.useDualYAxis_sleep
    ylabel(ax,'Predicted CBV (\DeltaCBV %)');
    yyaxis(ax,'right')
end

% -------- ground truth CBV --------
[hCI, hCBV] = plot_cbv_ci(ax, t_whisk(whiskMask), CBV_w(whiskMask), CI_w(whiskMask), COL.CBV);
if opts.useDualYAxis_sleep
    ylabel(ax,'Original CBV (\DeltaCBV %)');
else
    ylabel(ax,'\DeltaCBV (%)');
end

xlabel(ax,'Time (s)');
title(ax,'Whisk (2–5 s) test','Interpreter','none');
xlim(ax,[min(t_whisk) max(t_whisk)]);

% -------- Y LIMIT FIX (same logic as sleep) --------
if opts.useDualYAxis_sleep
    yyaxis(ax,'left')
    y_pred = [];
    for mm = 1:numel(ResultsPlot)
        [~, pred_w] = predict_compare(ResultsPlot(mm).p_fit, ...
            NE_w, CaMK_w, ACh_w, ...
            k_NE, k_CaMK, k_ACh, filtp, trimf, padK, ...
            ResultsPlot(mm).opts, ResultsPlot(mm).idx);
        y_pred = [y_pred; pred_w]; %#ok<AGROW>
    end
    ylim([min(y_pred,[],'omitnan') max(y_pred,[],'omitnan')])

    yyaxis(ax,'right')
    ylim([min(CBV_w,[],'omitnan') max(CBV_w,[],'omitnan')])
else
    y_all = CBV_w;
    for mm = 1:numel(ResultsPlot)
        [~, pred_w] = predict_compare(ResultsPlot(mm).p_fit, ...
            NE_w, CaMK_w, ACh_w, ...
            k_NE, k_CaMK, k_ACh, filtp, trimf, padK, ...
            ResultsPlot(mm).opts, ResultsPlot(mm).idx);
        y_all = [y_all; pred_w]; %#ok<AGROW>
    end
    ylim([min(y_all,[],'omitnan') max(y_all,[],'omitnan')])
end

% -------- legend --------
labels = [{'CBV'}, {ResultsPlot.name}];
legend(ax, [hCBV hPred], labels, 'Location','best');
legend(ax,'boxoff');

grid(ax,'on');
xlim(ax,[t_whisk(find(whiskMask,1,'first')) t_whisk(find(whiskMask,1,'last'))]);

%% -------- save --------
if opts.saveFigs
    baseName = ['Whisk_Test_SelectedModels_' figTag];
    print_papersafe(figWhisk, baseName);
    savefig(figWhisk, [baseName '.fig']);
end

%% ============================================================
%  MOVEMENT TEST
%  plots original + selected models only (exclude NE-only)
%% ============================================================

% -------- load movement data --------
movementFile = 'MovementData_Combined_Movement2p5to5.mat';
if ~isfile(movementFile)
    error('%s not found.', movementFile);
end

Smove = load(movementFile,'MovementData');
M = Smove.MovementData.movement_2p5_to_5;

t_move   = M.time(:);
if opts.useRestrictedEventWindow
    moveMask = t_move >= opts.eventFitWindow_sec(1) & t_move <= opts.eventFitWindow_sec(2);
else
    moveMask = true(size(t_move));
end

NE_m     = M.NE(:);
ACh_m    = M.ACh(:);
CaMK_m   = M.CaMK(:);
CBV_m    = M.CBV(:);
CI_m     = M.CBV_CI95(:);

% optional median filter (same as training)
if opts.useMedianFilter
    NE_m   = apply_medfilt_vec(NE_m,   medWin);
    ACh_m  = apply_medfilt_vec(ACh_m,  medWin);
    CaMK_m = apply_medfilt_vec(CaMK_m, medWin);
    CBV_m  = apply_medfilt_vec(CBV_m,  medWin);
    CI_m   = apply_medfilt_vec(CI_m,   medWin);
end

% -------- keep all models except NE-only --------
keepModel = ~strcmp({Results.name}, 'NE');
ResultsPlot = Results(keepModel);

%% -------- figure --------
figMove = figure('Name',['Movement_Test_SelectedModels_' figTag], ...
    'NumberTitle','off','Color','w');

ax = axes(figMove); hold(ax,'on'); axis(ax,'square');

hPred = gobjects(1,numel(ResultsPlot));

% -------- predictions --------
if opts.useDualYAxis_sleep
    yyaxis(ax,'left')
end

for mm = 1:numel(ResultsPlot)

    [~, pred_m] = predict_compare(ResultsPlot(mm).p_fit, ...
        NE_m, CaMK_m, ACh_m, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, ...
        ResultsPlot(mm).opts, ResultsPlot(mm).idx);

    hPred(mm) = plot(ax, t_move(moveMask), pred_m(moveMask), '-', ...
        'Color', ResultsPlot(mm).predColor, 'LineWidth', 1.8);
    % store metrics
    MovementResults(mm).name = ResultsPlot(mm).name;
    MovementResults(mm).r    = corr(CBV_m(moveMask), pred_m(moveMask), 'rows','complete');
    MovementResults(mm).R2   = rsq(CBV_m(moveMask), pred_m(moveMask));
end

if opts.useDualYAxis_sleep
    ylabel(ax,'Predicted CBV (\DeltaCBV %)');
    yyaxis(ax,'right')
end

% -------- ground truth CBV --------
[hCI, hCBV] = plot_cbv_ci(ax, t_move(moveMask), CBV_m(moveMask), CI_m(moveMask), COL.CBV);

if opts.useDualYAxis_sleep
    ylabel(ax,'Original CBV (\DeltaCBV %)');
else
    ylabel(ax,'\DeltaCBV (%)');
end

xlabel(ax,'Time (s)');
title(ax,'Movement (2.5–5 s) test','Interpreter','none');
xlim(ax,[min(t_move) max(t_move)]);

% -------- Y LIMIT FIX (same logic as sleep) --------
if opts.useDualYAxis_sleep
    yyaxis(ax,'left')
    y_pred = [];
    for mm = 1:numel(ResultsPlot)
        [~, pred_m] = predict_compare(ResultsPlot(mm).p_fit, ...
            NE_m, CaMK_m, ACh_m, ...
            k_NE, k_CaMK, k_ACh, filtp, trimf, padK, ...
            ResultsPlot(mm).opts, ResultsPlot(mm).idx);
        y_pred = [y_pred; pred_m]; %#ok<AGROW>
    end
    ylim([min(y_pred,[],'omitnan') max(y_pred,[],'omitnan')])

    yyaxis(ax,'right')
    ylim([min(CBV_m,[],'omitnan') max(CBV_m,[],'omitnan')])
else
    y_all = CBV_m;
    for mm = 1:numel(ResultsPlot)
        [~, pred_m] = predict_compare(ResultsPlot(mm).p_fit, ...
            NE_m, CaMK_m, ACh_m, ...
            k_NE, k_CaMK, k_ACh, filtp, trimf, padK, ...
            ResultsPlot(mm).opts, ResultsPlot(mm).idx);
        y_all = [y_all; pred_m]; %#ok<AGROW>
    end
    ylim([min(y_all,[],'omitnan') max(y_all,[],'omitnan')])
end

% -------- legend --------
labels = [{'CBV'}, {ResultsPlot.name}];
legend(ax, [hCBV hPred], labels, 'Location','best');
legend(ax,'boxoff');
xlim(ax,[t_move(find(moveMask,1,'first')) t_move(find(moveMask,1,'last'))]);
% grid(ax,'on');
%% -------- save --------
if opts.saveFigs
    baseName = ['Movement_Test_SelectedModels_' figTag];
    print_papersafe(figMove, baseName);
    savefig(figMove, [baseName '.fig']);
end
%% ------------------------------------------------------------
%  SLEEP ORIGINAL SIGNALS OVERLAY
%  only when opts.figure_mode = 'all'
%% ------------------------------------------------------------
if strcmpi(opts.figure_mode, 'all')
    figSleepSignals = figure('Name',['Sleep_OriginalSignals_Overlay_yyaxis_' figTag], ...
        'NumberTitle','off','Color','w');
    tloSS = tiledlayout(figSleepSignals,2,2,'Padding','compact','TileSpacing','compact');

    for tt = 1:numel(transitionList)
        tr = transitionList{tt};
        ax = nexttile(tloSS,tt);
        hold(ax,'on');
        axis(ax,'square');

        if ~isfield(SleepData.transitions, tr) || isempty(SleepData.transitions.(tr).CBV)
            axis(ax,'off');
            title(ax,[tr ' (no data)'],'Interpreter','none');
            continue
        end

        D = SleepData.transitions.(tr);

        t_test = D.time(:);
        if isempty(t_test)
            t_test = (1:numel(D.CBV))/fs - 30;
        end

        NE_t   = D.NE(:);
        ACh_t  = D.ACh(:);
        CaMK_t = D.CaMK(:);
        CBV_t  = D.CBV(:);

        if opts.useMedianFilter
            NE_t   = apply_medfilt_vec(NE_t,   medWin);
            ACh_t  = apply_medfilt_vec(ACh_t,  medWin);
            CaMK_t = apply_medfilt_vec(CaMK_t, medWin);
            CBV_t  = apply_medfilt_vec(CBV_t,  medWin);
        end

        % -------- Left axis: NE / ACh / CaMK --------
        yyaxis(ax,'left')
        hNE   = plot(ax, t_test, NE_t,   '-', 'Color', COL.NE,   'LineWidth', 1.6);
        hACh  = plot(ax, t_test, ACh_t,  '-', 'Color', COL.ACh,  'LineWidth', 1.6);
        hCaMK = plot(ax, t_test, CaMK_t, '-', 'Color', COL.CaMK, 'LineWidth', 1.6);
        ylabel(ax,'NE / ACh / CaMK (\DeltaCBV (%) )');

        % -------- Right axis: CBV --------
        yyaxis(ax,'right')
        hCBV = plot(ax, t_test, CBV_t, '-', 'Color', COL.CBV, 'LineWidth', 1.8);
        ylabel(ax,'CBV (\DeltaCBV (%) )');

        title(ax, tr, 'Interpreter','none');
        xlabel(ax,'Time (s)');
        xlim(ax, [min(t_test) max(t_test)]);
        if opts.plotSleepBar
            trans_bar(ax, tr, [min(t_test) max(t_test)]);
        end
        legend(ax, [hCBV hNE hACh hCaMK], {'CBV','NE','ACh','CaMKIIa'}, 'Location','best');
        legend(ax,'boxoff');
        grid(ax,'on');
    end

    title(tloSS, 'Sleep transitions: median-filtered CBV, NE, ACh, and CaMKIIa', 'Interpreter','none');

    if opts.saveFigs
        print_papersafe(figSleepSignals, ['Sleep_OriginalSignals_Overlay_yyaxis_' figTag]);
    end
end

%% ============================================================
%  SAVE RESULTS
%% ============================================================
ComparisonResults = struct();
ComparisonResults.opts               = opts;
ComparisonResults.ModelDefs          = ModelDefs;
ComparisonResults.Results            = Results;
ComparisonResults.SleepResults       = SleepResults;
ComparisonResults.LearnedParamsTable = LearnedParamsTable;

ComparisonResults.training.CBV       = CBV;
ComparisonResults.training.CI95      = CI95;
ComparisonResults.training.NE        = NE;
ComparisonResults.training.ACh       = ACh;
ComparisonResults.training.CaMK      = CaMK;
ComparisonResults.training.t         = t;

ComparisonResults.sleepFile          = sleepFile;
ComparisonResults.figTag             = figTag;

ComparisonResults.training.useRestrictedEventWindow = opts.useRestrictedEventWindow;
ComparisonResults.training.eventFitWindow_sec       = opts.eventFitWindow_sec;
ComparisonResults.training.trainMask                = trainMask;

save(['ExtractedParameters_ModelComparison_SleepData_' figTag '.mat'], ...
    'ComparisonResults','-v7.3');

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
    J = nansum(res.^2);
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

if isfield(opts,'fitMask_event') && ~isempty(opts.fitMask_event)
    fitMask_local = opts.fitMask_event;
else
    fitMask_local = true(size(CBV));
end

obj = @(p_free) objective_refine_kernels_only(p_free, p_in, free_mask, ...
    NE, CaMK, ACh, CBV, fitMask_local, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

p_free_fit = fmincon(obj, p0_free, [], [], [], [], lb_free, ub_free, [], optz);

p_out = p_in;
p_out(free_mask) = p_free_fit;
end

function J = objective_refine_kernels_only(p_free, p_fixed, free_mask, ...
    NE, CaMK, ACh, CBV, fitMask, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx)

p_full = p_fixed;
p_full(free_mask) = p_free;
[~, pred_nl] = predict_compare(p_full, NE, CaMK, ACh, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

fitMask = fitMask(:) & isfinite(CBV(:)) & isfinite(pred_nl(:));
res = pred_nl(fitMask) - CBV(fitMask);

if isempty(res) || any(~isfinite(res))
    J = 1e12;
else
    J = nansum(res.^2);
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
            idx.thrNE_pos   = numel(vec)+1; vec = [vec, 1.0]; L = [L, opts.lb_thrNE_pos];   U = [U, opts.ub_thrNE_pos];
            idx.gammaNE_neg = numel(vec)+1; vec = [vec, 1.5]; L = [L, opts.lb_gammaNE_neg]; U = [U, opts.ub_gammaNE_neg];
            idx.thrNE_neg   = numel(vec)+1; vec = [vec, 3.0]; L = [L, opts.lb_thrNE_neg];   U = [U, opts.ub_thrNE_neg];
        else
            idx.gammaNE_pos = []; idx.thrNE_pos = []; idx.gammaNE_neg = []; idx.thrNE_neg = [];
        end
    otherwise
        error('Unknown opts.NE_NL_shape');
end

p0 = vec; lb = L; ub = U;
end

function J = objective_compare(p, NE, CaMK, ACh, CBV, fitMask, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx)

    [~, pred_nl] = predict_compare(p, NE, CaMK, ACh, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

    if nargin < 6 || isempty(fitMask)
        fitMask = true(size(CBV));
    end
    fitMask = fitMask(:) & isfinite(CBV(:)) & isfinite(pred_nl(:));
    
    % --- Standard Residuals ---
    res = pred_nl(fitMask) - CBV(fitMask);
    SSE = nansum(res.^2);
    
    % --- L2 Regularization (The Fix for Latching) ---
    % lambda controls how much you 'punish' extreme values. 
    % Start with 0.01. If it still latches, increase to 0.1.
    lambda = 0.01; 
    penalty = lambda * sum(p.^2); 
    
    J = SSE + penalty;

    if isempty(res) || ~isfinite(J)
        J = 1e12;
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

oldUnits = get(fig,'Units');
oldPos   = get(fig,'Position');

set(fig,'Units','normalized');
set(fig,'OuterPosition',[0 0 1 1]);
drawnow;

try
    set(fig,'WindowState','maximized');
catch
end
drawnow;

exportgraphics(fig,[basename '.png'],'Resolution',300);

try
    set(fig,'WindowState','normal');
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
if ~isempty(parts.hC),  strs{end+1} = 'CaMKIIa'; end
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

function tag = make_fig_tag(opts)

fitMode = safe_str(opts.fit_mode);

if isfield(opts,'sequential_order') && ~isempty(opts.sequential_order)
    ord = opts.sequential_order;
    if ischar(ord)
        ordStr = safe_str(ord);
    elseif isstring(ord)
        ordStr = strjoin(cellstr(ord), '_');
    elseif iscell(ord)
        tmp = cell(1,numel(ord));
        for i = 1:numel(ord)
            tmp{i} = char(string(ord{i}));
        end
        ordStr = strjoin(tmp, '_');
    else
        ordStr = 'unknownOrder';
    end
else
    ordStr = 'defaultOrder';
end
ordStr = safe_str(ordStr);

if isfield(opts,'use_NE_NL') && opts.use_NE_NL
    neNlStr = 'NE_NL_on';
else
    neNlStr = 'NE_NL_off';
end

if isfield(opts,'figure_mode') && ~isempty(opts.figure_mode)
    figModeStr = ['FigMode_' safe_str(opts.figure_mode)];
else
    figModeStr = 'FigMode_unknown';
end

if isfield(opts,'useMedianFilter') && opts.useMedianFilter
    medStr = sprintf('MedFilt_%0p3gsec', opts.medianFilter_sec);
    medStr = strrep(medStr,'.','p');
else
    medStr = 'MedFilt_off';
end
medStr = safe_str(medStr);

tag = sprintf('%s_Order_%s_%s_%s_%s', fitMode, ordStr, neNlStr, figModeStr, medStr);
tag = safe_str(tag);
end

function s = safe_str(x)
s = char(string(x));
s = regexprep(s,'[^\w]','_');
s = regexprep(s,'_+','_');
s = regexprep(s,'^_','');
s = regexprep(s,'_$','');
end

function T = make_param_table(R)

p    = R.p_fit;
idx  = R.idx;
opts = R.opts;

names = {};
vals  = [];

if isfield(idx,'NE') && ~isempty(idx.NE)
    names = [names, {'NE_amp','NE_alpha','NE_beta','NE_delay'}];
    vals  = [vals,  p(idx.NE)];
end

if isfield(idx,'CaMK') && ~isempty(idx.CaMK)
    names = [names, {'CaMK_amp','CaMK_alpha','CaMK_beta','CaMK_delay'}];
    vals  = [vals,  p(idx.CaMK)];
end

if isfield(idx,'ACh') && ~isempty(idx.ACh)
    names = [names, {'ACh_amp','ACh_alpha','ACh_beta','ACh_delay'}];
    vals  = [vals,  p(idx.ACh)];
end

if opts.use_NE_NL
    switch lower(opts.NE_NL_shape)
        case {'inverse','hill','logistic'}
            if isfield(idx,'gammaNE') && ~isempty(idx.gammaNE)
                names = [names, {'NE_gamma'}];
                vals  = [vals,  p(idx.gammaNE)];
            end
            if isfield(idx,'thrNE') && ~isempty(idx.thrNE)
                names = [names, {'NE_thr'}];
                vals  = [vals,  p(idx.thrNE)];
            elseif isfield(opts,'NE_thresh_fixed')
                names = [names, {'NE_thr_fixed'}];
                vals  = [vals,  opts.NE_thresh_fixed];
            end

        case 'bilateral_hill'
            if isfield(idx,'gammaNE_pos') && ~isempty(idx.gammaNE_pos)
                names = [names, {'NE_gamma_pos'}];
                vals  = [vals,  p(idx.gammaNE_pos)];
            end
            if isfield(idx,'thrNE_pos') && ~isempty(idx.thrNE_pos)
                names = [names, {'NE_thr_pos'}];
                vals  = [vals,  p(idx.thrNE_pos)];
            end
            if isfield(idx,'gammaNE_neg') && ~isempty(idx.gammaNE_neg)
                names = [names, {'NE_gamma_neg'}];
                vals  = [vals,  p(idx.gammaNE_neg)];
            end
            if isfield(idx,'thrNE_neg') && ~isempty(idx.thrNE_neg)
                names = [names, {'NE_thr_neg'}];
                vals  = [vals,  p(idx.thrNE_neg)];
            end
    end
end

T = table(names(:), vals(:), 'VariableNames', {'Parameter','Value'});
end

function win = make_median_window(fs, sec)
win = max(1, round(fs*sec));
if mod(win,2) == 0
    win = win + 1;   % prefer odd window
end
end

function y = apply_medfilt_vec(x, win)
x = x(:);
y = movmedian(x, win, 'omitnan', 'Endpoints','shrink');
end

function Y = apply_medfilt_rows(X, win)
Y = X;
if isempty(X)
    return
end
for rr = 1:size(X,1)
    xi = X(rr,:);
    Y(rr,:) = movmedian(xi, win, 2, 'omitnan', 'Endpoints','shrink');
end
end

function [p_best, f_best] = run_fmincon_multistart(obj, p0, lb, ub, optz, nStarts)

nParams = numel(p0);
p_best = p0;
f_best = inf;

for ii = 1:nStarts
    if ii == 1
        p_init = p0(:).';
    else
        % jitter around current guess
        frac = 0.25;
        jitter = frac*(ub - lb).*randn(1,nParams);
        p_init = p0(:).' + jitter;
        p_init = max(lb, min(ub, p_init));
    end

    try
        [p_try, f_try] = fmincon(obj, p_init, [], [], [], [], lb, ub, [], optz);
        if isfinite(f_try) && f_try < f_best
            f_best = f_try;
            p_best = p_try;
        end
    catch
    end
end

end

function [p_fit_best, fval_best, exitflag_best, output_best, solutions] = ...
    fit_compare_sequential_multistart(param0, lb, ub, idx, ...
    NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, optz, nStarts)

if isfield(opts,'fitMask_event') && ~isempty(opts.fitMask_event)
    fitMask_local = opts.fitMask_event;
else
    fitMask_local = true(size(CBV));
end

seq_obj = @(p0start) sequential_objective_from_start(p0start, lb, ub, idx, ...
    NE, CaMK, ACh, CBV, fitMask_local, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, optz);

problem = createOptimProblem('fmincon', ...
    'objective', seq_obj, ...
    'x0', param0, ...
    'lb', lb, ...
    'ub', ub, ...
    'options', optz);

ms = MultiStart('UseParallel', true, 'Display', 'iter');

[p0_best, fval_best, exitflag_best, output_best, solutions] = run(ms, problem, nStarts);

% run sequential one final time from the best MultiStart seed
p_fit_best = fit_compare_sequential(p0_best, lb, ub, idx, ...
    NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, optz);

% recompute final objective using the final fitted parameters
fval_best = objective_compare(p_fit_best, NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

end

function J = sequential_objective_from_start(p0start, lb, ub, idx, ...
    NE, CaMK, ACh, CBV, fitMask, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, optz)

try
    p_fit = fit_compare_sequential(p0start, lb, ub, idx, ...
        NE, CaMK, ACh, CBV, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, optz);

    J = objective_compare(p_fit, NE, CaMK, ACh, CBV, fitMask, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, idx);

    if ~isfinite(J)
        J = 1e12;
    end
catch
    J = 1e12;
end
end