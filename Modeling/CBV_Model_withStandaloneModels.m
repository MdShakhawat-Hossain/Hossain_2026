%% ============================================================
%  Compare 6 CBV models:
%    1) NE
%    2) ACh
%    3) CaMK
%    4) NE + ACh
%    5) NE + CaMK
%    6) NE + ACh + CaMK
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
opts.sequential_order = {'CaMK','NE','ACh'};
opts.useDualYAxis_sleep = false;   % true = yyaxis, false = single axis
opts.plotSleepBar = true;   % true = show bar, false = hide
opts.plotAChKernelOnRightAxis = false;   % default


% --- figure generation mode ---
opts.figure_mode = 'all';   % 'all' | 'comparison'

% --- NE nonlinearity ---
opts.use_NE_NL             = false;
opts.NE_NL_shape           = 'bilateral_hill';   % 'hill' | 'bilateral_hill' | 'inverse' | 'logistic'
opts.optimize_NE_threshold = true;
opts.NE_thresh_fixed       = 5.0;

% --- Post-sequential refinement ---
opts.enable_joint_refine_after_sequential = false;

% --- sampling / kernels ---
opts.fs         = 30;
opts.kernel_len = 5;

% --- 1 s median filter on all training/test traces ---
opts.useMedianFilter  = false;
opts.medianFilter_sec = 0.25;   % seconds

% --- which saved CBV traces to use when combining stim files ---
opts.cbvField = 'rawUsed';   % 'rawUsed' or 'raw'

% --- save figs ---
opts.saveFigs = true;

% --- plotting style ---
opts.fontName = 'Arial';
opts.fontSize = 14;
opts.legendFontSize = 14;
opts.legendTokenSize = [16 10];
opts.stimPlotWindow_sec = [-5 15];
opts.ciAlpha = 0.18;             % transparency for 95% CI shading
opts.sleepBarHeightFrac = 0.035; % sleep-state bar height as fraction of y-range

% --- sleep plotting specific filtering ---
opts.useMedianFilterSleepCBV = true;
opts.sleepCBVMedianFilter_sec = 0.25;

% --- optional restricted fitting/evaluation window for event-like data ---
% applies to stim training fit and whisk/movement tests only
% does NOT apply to sleep transitions
opts.useRestrictedEventWindow = false;
opts.eventFitWindow_sec = [-5 15];   % [start end] in seconds

% --- amplitude relationship constraints ---
opts.useAmplitudeConstraints = false;

% NE amplitude cannot exceed this multiple of CaMK amplitude
opts.max_NE_to_CaMK_amp_ratio = 2.0;

% ACh amplitude cannot exceed NE or CaMK
opts.enforce_ACh_le_NE   = false;
opts.enforce_ACh_le_CaMK = false;
%% ---------------- Figure/File naming tag ----------------
figTag = make_fig_tag(opts);

%% ---------------- Colors ----------------
COL.NE   = [0 0.7 0.0];
COL.CaMKIIa = [0.6 0.2 0.8];
COL.ACh  = [0 0 1];
COL.CBV  = [1 0 0];

COL.pred1 = [0.10 0.70 0.10];        % NE only
COL.pred2 = [0.00 0.45 0.74];        % ACh only
COL.pred3 = [0.60 0.20 0.80];        % CaMKIIa only
COL.pred4 = [0.00 0.55 0.65];        % NE+ACh
COL.pred5 = [0.49 0.18 0.56];        % NE+CaMKIIa
COL.pred6 = [0.197, 0.243, 0.267];   % NE+ACh+CaMKIIa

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

% --- optional 95% CI for original stim traces, if saved in PopEventStats ---
CaMK_CI95 = get_ci95_trace(PopEventStats_CaMK.panels.Contra.GFP_NE, CaMK);
NE_CI95   = get_ci95_trace(PopEventStats_NEACh.panels.Contra.GFP_NE, NE);
ACh_CI95  = get_ci95_trace(PopEventStats_NEACh.panels.Contra.GFP_ACh, ACh);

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

    % Filter the CI traces for display consistency if they exist.
    NE_CI95   = apply_medfilt_vec_optional(NE_CI95,   medWin);
    ACh_CI95  = apply_medfilt_vec_optional(ACh_CI95,  medWin);
    CaMK_CI95 = apply_medfilt_vec_optional(CaMK_CI95, medWin);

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

% plotting-only kernel axis: show 5 s before zero
kernelPlotPre_sec = 0.5;
t_kernel_plot = (-kernelPlotPre_sec:1/fs:opts.kernel_len).';

gamma_fun = @(tt,a,b) (tt.^(a-1).*exp(-tt./b)) ./ (b.^a .* gamma(a));
k_NE   = @(p) -p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));
k_CaMK = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));
k_ACh  = @(p)  p(1)*gamma_fun(max(t_kernel-p(4),0),p(2),p(3));

filtp = @(h,x,pN) filter(h,1,sympad(x,pN));
trimf = @(y,pN) y(pN+1:end-pN);


%% ---------------- Hardened Bounds & Guesses ----------------
% [Amplitude, Alpha (shape), Beta (scale), Delay (s)]
% NE: keep somewhat delayed, but stop it from running to 2 s
p0_NE   = [0.0030, 4.5, 0.16, 1.20];
lb_NE   = [1e-5,   3.0, 0.010, 0.00];
ub_NE   = [0.020,  6.0, 0.80, 4.50];

% CaMK: keep as the main flexible early component
p0_CaMK = [0.0025, 3.6, 0.18, 0.02];
lb_CaMK = [1e-5,   2.2, 0.10, 0.00];
ub_CaMK = [0.020,  5.5, 0.80, 1.12];

% ACh: still free, but cannot collapse into razor-sharp onset spike
p0_ACh  = [0.0003, 4.0, 0.30, 0.03];
lb_ACh  = [1e-6,   0, 0, 0.00];
ub_ACh  = [0.010,  6.0, 0.80, 4.12];

%{
% NE: fixed-ish early-moderate shape
% NE: start near learned solution, give moderate room
p0_NE   = [0.0030, 4.5, 0.22, 0.80];
lb_NE   = [1e-5,   1.5, 0.10, 0.10];
ub_NE   = [0.20,  7.0, 0.45, 3];


% CaMK: close to what is already working
p0_CaMK = [0.0025, 3.2, 0.22, 0.02];
lb_CaMK = [1e-5,   1.8, 0.01, 0.00];
ub_CaMK = [0.20,  6.0, 1.45, 1.12];


% ACh: early start, slower rise, but not ultra-sharp
p0_ACh  = [0.0003, 3.2, 0.30, 0.02];
lb_ACh  = [1e-6,   3, 0.02, 0.005];
ub_ACh  = [0.010,  6.0, 4.60, 1.10];
%}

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

% --- Standalone models ---
ModelDefs(1).name         = 'NE';
ModelDefs(1).include_NE   = true;
ModelDefs(1).include_ACh  = false;
ModelDefs(1).include_CaMK = false;
ModelDefs(1).predColor    = COL.pred1;
ModelDefs(1).seqOrder     = {'NE'};

ModelDefs(2).name         = 'ACh';
ModelDefs(2).include_NE   = false;
ModelDefs(2).include_ACh  = true;
ModelDefs(2).include_CaMK = false;
ModelDefs(2).predColor    = COL.pred2;
ModelDefs(2).seqOrder     = {'ACh'};

ModelDefs(3).name         = 'CaMKIIa';
ModelDefs(3).include_NE   = false;
ModelDefs(3).include_ACh  = false;
ModelDefs(3).include_CaMK = true;
ModelDefs(3).predColor    = COL.pred3;
ModelDefs(3).seqOrder     = {'CaMK'};

% --- Combined models, kept unchanged conceptually ---
ModelDefs(4).name         = 'NE+ACh';
ModelDefs(4).include_NE   = true;
ModelDefs(4).include_ACh  = true;
ModelDefs(4).include_CaMK = false;
ModelDefs(4).predColor    = COL.pred4;
ModelDefs(4).seqOrder     = {'NE','ACh'};

ModelDefs(5).name         = 'NE+CaMKIIa';
ModelDefs(5).include_NE   = true;
ModelDefs(5).include_ACh  = false;
ModelDefs(5).include_CaMK = true;
ModelDefs(5).predColor    = COL.pred5;
ModelDefs(5).seqOrder     = {'CaMK','NE'};

ModelDefs(6).name         = 'NE+ACh+CaMKIIa';
ModelDefs(6).include_NE   = true;
ModelDefs(6).include_ACh  = true;
ModelDefs(6).include_CaMK = true;
ModelDefs(6).predColor    = COL.pred6;
ModelDefs(6).seqOrder     = {'CaMK','NE','ACh'};

Results = struct();

%% ============================================================
%  FIT ALL MODELS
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

    nonlcon_model = [];
    if isfield(opts_model,'useAmplitudeConstraints') && opts_model.useAmplitudeConstraints
        nonlcon_model = @(p) amplitude_constraints_compare(p, idx, opts_model);
    end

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
                    'nonlcon', nonlcon_model, ...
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
                        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts_model, optz, nonlcon_model);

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
%  2x1 figure: top = original traces with 95% CI when available;
%               bottom = intentionally empty placeholder
%% ------------------------------------------------------------
figStimSignals = figure('Name',['Stim_OriginalSignals_Overlay_' figTag], ...
    'NumberTitle','off','Color','w');
style_figure(figStimSignals, opts);
tloStimOrig = tiledlayout(figStimSignals,2,1,'Padding','compact','TileSpacing','compact');

axStim = nexttile(tloStimOrig,1); hold(axStim,'on'); axis(axStim,'square');

% =========================
% LEFT AXIS: NE / ACh / CaMKIIa
% =========================
yyaxis(axStim,'left')
[hNEci,   hNE]   = plot_trace_ci(axStim, t, NE,   NE_CI95,   COL.NE,      1.6, opts); %#ok<NASGU>
[hAChci,  hACh]  = plot_trace_ci(axStim, t, ACh,  ACh_CI95,  COL.ACh,     1.6, opts); %#ok<NASGU>
[hCaMKci, hCaMK] = plot_trace_ci(axStim, t, CaMK, CaMK_CI95, COL.CaMKIIa, 1.6, opts); %#ok<NASGU>
ylabel(axStim,'NE / ACh / CaMKIIa');
ylim(get_ylim_with_ci_multi({NE, ACh, CaMK}, {NE_CI95, ACh_CI95, CaMK_CI95}, 0.08));

% =========================
% RIGHT AXIS: CBV
% =========================
yyaxis(axStim,'right')
[hCBVci, hCBV] = plot_trace_ci(axStim, t, CBV, CI95, COL.CBV, 1.8, opts); %#ok<NASGU>
ylabel(axStim,'\DeltaCBV (%)');
ylim(get_ylim_with_ci(CBV, CI95, [], 0.08));

% =========================
% FINAL FORMATTING
% =========================
xlabel(axStim,'Time (s)');
title(axStim,'Stim original signals','Interpreter','none');
xlim(axStim, opts.stimPlotWindow_sec);

legStim = legend(axStim, [hCBV hNE hACh hCaMK], ...
    {'CBV','NE','ACh','CaMKIIa'}, 'Location','best');
legend(axStim,'boxoff');
style_legend(legStim, opts);
style_axis(axStim, opts);

% Force yyaxis colors
yyaxis(axStim,'left')
axStim.YColor = COL.NE;
yyaxis(axStim,'right')
axStim.YColor = COL.CBV;

% Empty second tile, reserved for later use
axStimEmpty = nexttile(tloStimOrig,2);
axis(axStimEmpty,'off');
title(axStimEmpty,'','Interpreter','none');

if opts.saveFigs
    print_papersafe(figStimSignals, ['Stim_OriginalSignals_Overlay_' figTag]);
end
end

%% ============================================================
%  TRAINING FIGURE: one model per subplot
%  always made
%% ============================================================
figTrain = figure('Name',['Fitting_' figTag], ...
    'NumberTitle','off','Color','w');
style_figure(figTrain, opts);
nColsTrain = 3;
nRowsTrain = ceil(numel(Results)/nColsTrain);
tlo = tiledlayout(figTrain,nRowsTrain,nColsTrain,'Padding','compact','TileSpacing','compact');

for mm = 1:numel(Results)
    ax = nexttile(tlo,mm); hold(ax,'on'); axis(ax,'square');

    % --- plot original CBV first ---
    [hCI, hCBV] = plot_cbv_ci(ax, t(trainMask), CBV(trainMask), CI95(trainMask), COL.CBV); %#ok<NASGU>

    % --- then plot prediction so it stays visible on top ---
    hPred = plot(ax, t(trainMask), Results(mm).pred_nl(trainMask), '-', ...
        'Color', Results(mm).predColor, 'LineWidth', 1.8);

    % keep CBV/CI behind prediction
    uistack(hCBV,'bottom')
    if isgraphics(hCI)
        uistack(hCI,'bottom')
    end

    xlim(ax, opts.stimPlotWindow_sec);

    title(ax, Results(mm).name, 'Interpreter','none');
    xlabel(ax,'Time (s)');
    ylabel(ax,'\DeltaCBV (%)');
    legTrain = legend(ax, {'CBV CI','CBV','Pred'}, 'Location','northwest'); legend(ax,'boxoff'); style_legend(legTrain, opts);
    style_axis(ax, opts);
end

if opts.saveFigs
    print_papersafe(figTrain, ['Fitting_' figTag]);
end

%% ============================================================
%  STANDALONE MODEL COMPARISON FIGURE
%  NE-only, ACh-only, and CaMKIIa-only are plotted together.
%  This is intentionally separate from the NE+CaMKIIa vs full-model figures.
%  Layout: 2x2 subplot, only first subplot populated.
%% ============================================================
standaloneNames = {'NE','ACh','CaMKIIa'};
standaloneIdx = find(ismember({Results.name}, standaloneNames));
[~, standaloneOrder] = ismember(standaloneNames, {Results(standaloneIdx).name});
standaloneIdx = standaloneIdx(standaloneOrder(standaloneOrder > 0));

figStandaloneTrain = figure('Name',['Training_StandaloneModels_Overlay_' figTag], ...
    'NumberTitle','off','Color','w');
style_figure(figStandaloneTrain, opts);

% --- 2x2 layout, populate only subplot 1 ---
axStandalone = subplot(2,2,1);
hold(axStandalone,'on');
axis(axStandalone,'square');

[hCIstand, hCBVstand] = plot_cbv_ci(axStandalone, ...
    t(trainMask), CBV(trainMask), CI95(trainMask), COL.CBV); %#ok<NASGU>

hPredStand = gobjects(1,numel(standaloneIdx));
for ii = 1:numel(standaloneIdx)
    mm = standaloneIdx(ii);
    hPredStand(ii) = plot(axStandalone, ...
        t(trainMask), Results(mm).pred_nl(trainMask), '-', ...
        'Color', Results(mm).predColor, 'LineWidth', 1.9);
end

uistack(hCBVstand,'bottom')
if isgraphics(hCIstand)
    uistack(hCIstand,'bottom')
end

yStandalone = CBV(trainMask);
for ii = 1:numel(standaloneIdx)
    yStandalone = [yStandalone; Results(standaloneIdx(ii)).pred_nl(trainMask)]; %#ok<AGROW>
end

ylim(axStandalone, get_ylim_with_ci(CBV(trainMask), CI95(trainMask), yStandalone, 0.08));
xlim(axStandalone, opts.stimPlotWindow_sec);

xlabel(axStandalone,'Time (s)');
ylabel(axStandalone,'\DeltaCBV (%)');
title(axStandalone,'Standalone model comparison', 'Interpreter','none');

labelsStandalone = [{'CBV'}, {Results(standaloneIdx).name}];

% --- legend inside subplot ---
legStandalone = legend(axStandalone, ...
    [hCBVstand hPredStand], labelsStandalone, ...
    'Location','best');

legend(axStandalone,'boxoff');
style_legend(legStandalone, opts);

style_axis(axStandalone, opts);

% --- create empty subplots 2-4 so figure remains true 2x2 ---
for sp = 2:4
    axEmpty = subplot(2,2,sp);
    axis(axEmpty,'off');
end

if opts.saveFigs
    print_papersafe(figStandaloneTrain, ['Training_StandaloneModels_Overlay_' figTag]);
    savefig(figStandaloneTrain, ['Training_StandaloneModels_Overlay_' figTag '.fig']);
end

%% ============================================================
%  KERNEL FIGURE: one model per subplot
%  always made
%% ============================================================
figK = figure('Name',['Kernels_' figTag], ...
    'NumberTitle','off','Color','w');
style_figure(figK, opts);
nColsK = 3;
nRowsK = ceil(numel(Results)/nColsK);
tloK = tiledlayout(figK,nRowsK,nColsK,'Padding','compact','TileSpacing','compact');

for mm = 1:numel(Results)
    ax = nexttile(tloK,mm); hold(ax,'on'); axis(ax,'square');

    % --- detect which kernels exist ---
    hasNE = ~isempty(Results(mm).parts.hNE);
    hasC  = ~isempty(Results(mm).parts.hC);
    hasA  = ~isempty(Results(mm).parts.hA);

    % --- pad kernels with zeros for plotting from -5 s to end ---
    nKernelPre = round(kernelPlotPre_sec * fs);
    hNE_plot = pad_kernel_for_plot(Results(mm).parts.hNE, nKernelPre);
    hC_plot  = pad_kernel_for_plot(Results(mm).parts.hC,  nKernelPre);
    hA_plot  = pad_kernel_for_plot(Results(mm).parts.hA,  nKernelPre);

    % --- full model condition ---
    isFullModel = hasNE && hasC && hasA;

    % ===============================
    % === CONDITIONAL YYAXIS LOGIC ===
    % ===============================
    if isFullModel && isfield(opts,'plotAChKernelOnRightAxis') && opts.plotAChKernelOnRightAxis

        % LEFT AXIS: NE + CaMK
        yyaxis(ax,'left')
        hNE = gobjects(1);
        hC  = gobjects(1);
        hA  = gobjects(1);

        if hasNE
            hNE = plot(ax, t_kernel_plot, hNE_plot, '-', ...
                'Color', COL.NE, 'LineWidth', 2);
        end
        if hasC
            hC = plot(ax, t_kernel_plot, hC_plot, '-', ...
                'Color', COL.CaMKIIa, 'LineWidth', 2);
        end
        ylabel(ax,'NE / CaMKIIa kernel')
        yyaxis(ax,'left'); ax.YColor = COL.NE;

        % RIGHT AXIS: ACh
        yyaxis(ax,'right')
        if hasA
            hA = plot(ax, t_kernel_plot, hA_plot, '-', ...
                'Color', COL.ACh, 'LineWidth', 2);
        end
        ylabel(ax,'ACh kernel')
        yyaxis(ax,'right'); ax.YColor = COL.ACh;

        % Legend in consistent order
        hAll = [hNE hC hA];
        keep = isgraphics(hAll);
        hAll = hAll(keep);

        legStr = {};
        if hasNE, legStr{end+1} = 'NE'; end
        if hasC,  legStr{end+1} = 'CaMKIIa'; end
        if hasA,  legStr{end+1} = 'ACh'; end

        if ~isempty(hAll)
            legK = legend(ax, hAll, legStr, 'Location','northeast');
            legend(ax,'boxoff');
            style_legend(legK, opts);
        end

    else
        % ===== SINGLE AXIS BEHAVIOR =====
        hList = gobjects(0);
        legStr = {};

        if hasNE
            hTmp = plot(ax, t_kernel_plot, hNE_plot, '-', ...
                'Color', COL.NE, 'LineWidth', 2);
            hList(end+1) = hTmp; %#ok<AGROW>
            legStr{end+1} = 'NE'; %#ok<AGROW>
        end
        if hasC
            hTmp = plot(ax, t_kernel_plot, hC_plot, '-', ...
                'Color', COL.CaMKIIa, 'LineWidth', 2);
            hList(end+1) = hTmp; %#ok<AGROW>
            legStr{end+1} = 'CaMKIIa'; %#ok<AGROW>
        end
        if hasA
            hTmp = plot(ax, t_kernel_plot, hA_plot, '-', ...
                'Color', COL.ACh, 'LineWidth', 2);
            hList(end+1) = hTmp; %#ok<AGROW>
            legStr{end+1} = 'ACh'; %#ok<AGROW>
        end

        ylabel(ax,'Kernel amp');
        if ~isempty(hList)
            legK = legend(ax, hList, legStr, 'Location','northeast');
            legend(ax,'boxoff');
            style_legend(legK, opts);
        end
    end

    xline(ax, 0, 'k:', 'HandleVisibility','off');
    xlim(ax, [t_kernel_plot(1) t_kernel_plot(end)]);

    xlabel(ax,'Lag (s)');
    title(ax, Results(mm).name, 'Interpreter','none');
    style_axis(ax, opts);
end


%% ============================================================
%  TRAINING CONTRIBUTION FIGURE: NE+CaMKIIa and NE+CaMKIIa+ACh
%% ============================================================
figContrib = figure('Name',['Training_PredictorContributions_' figTag], ...
    'NumberTitle','off','Color','w');
style_figure(figContrib, opts);
tloC = tiledlayout(figContrib,1,2,'Padding','compact','TileSpacing','compact');

contribNames = {'NE+CaMKIIa','NE+ACh+CaMKIIa'};
for cc = 1:numel(contribNames)
    mm = find(strcmp({Results.name}, contribNames{cc}), 1, 'first');
    if isempty(mm)
        continue
    end
    ax = nexttile(tloC,cc); hold(ax,'on'); axis(ax,'square');

    [hCIc, hCBVc] = plot_cbv_ci(ax, t(trainMask), CBV(trainMask), CI95(trainMask), COL.CBV); %#ok<NASGU>
    hPredTot = plot(ax, t(trainMask), Results(mm).pred_nl(trainMask), '-', ...
        'Color', Results(mm).predColor, 'LineWidth', 2.0);
    hNEc = plot(ax, t(trainMask), Results(mm).parts.NE_nl(trainMask), '-', ...
        'Color', COL.NE, 'LineWidth', 1.8);
    hCaMKc = plot(ax, t(trainMask), Results(mm).parts.CaMK_lin(trainMask), '-', ...
        'Color', COL.CaMKIIa, 'LineWidth', 1.8);

    hList = [hCBVc hPredTot hNEc hCaMKc];
    labels = {'CBV','Total pred','NE','CaMKIIa'};
    if isfield(Results(mm).parts,'ACh_lin') && any(abs(Results(mm).parts.ACh_lin) > 0)
        hAChc = plot(ax, t(trainMask), Results(mm).parts.ACh_lin(trainMask), '-', ...
            'Color', COL.ACh, 'LineWidth', 1.8);
        hList = [hList hAChc];
        labels{end+1} = 'ACh';
    end

    xlim(ax, opts.stimPlotWindow_sec);
    yContrib = [Results(mm).pred_nl(trainMask); Results(mm).parts.NE_nl(trainMask); ...
                Results(mm).parts.CaMK_lin(trainMask)];
    if isfield(Results(mm).parts,'ACh_lin') && ~isempty(Results(mm).parts.ACh_lin)
        yContrib = [yContrib; Results(mm).parts.ACh_lin(trainMask)];
    end
    ylim(ax, get_ylim_with_ci(CBV(trainMask), CI95(trainMask), yContrib, 0.08));
    xlabel(ax,'Time (s)');
    ylabel(ax,'\DeltaCBV (%)');
    title(ax, contribNames{cc}, 'Interpreter','none');
    legC = legend(ax, hList, labels, 'Location','best');
    style_legend(legC, opts);
    style_axis(ax, opts);
end

if opts.saveFigs
    print_papersafe(figContrib, ['Training_PredictorContributions_' figTag]);
end

if opts.saveFigs
    baseName = ['Kernels_' figTag];
    print_papersafe(figK, baseName);
    savefig(figK, [baseName '.fig']);
end
%% ============================================================
%  SLEEP TESTS
%% ============================================================
SleepResults = struct();
SleepStandaloneResults = struct();

ResultsPlotShared = Results(strcmp({Results.name}, 'NE+CaMKIIa') | strcmp({Results.name}, 'NE+ACh+CaMKIIa'));
sleepPairY_shared = compute_sleep_pair_ylims(SleepData, transitionList, ResultsPlotShared, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, medWin, false);
sleepPairY_cbvOnly = compute_sleep_pair_ylims(SleepData, transitionList, ResultsPlotShared, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, medWin, true);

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
        style_figure(figModel, opts);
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
            CaMK_t = get_CaMK_trace(D);
            CBV_t  = D.CBV(:);
            CI_t   = D.CBV_CI95(:);

            if opts.useMedianFilter
                NE_t      = apply_medfilt_vec(NE_t,      medWin);
                ACh_t     = apply_medfilt_vec(ACh_t,     medWin);
                CaMK_t    = apply_medfilt_vec(CaMK_t,    medWin);
            end
            if isfield(opts,'useMedianFilterSleepCBV') && opts.useMedianFilterSleepCBV
                sleepMedWin = make_median_window(opts.fs, opts.sleepCBVMedianFilter_sec);
                CBV_t = apply_medfilt_vec(CBV_t, sleepMedWin);
            elseif opts.useMedianFilter
                CBV_t = apply_medfilt_vec(CBV_t, medWin);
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

            % --- plot original CBV first, then prediction ---
            pairMap = get_sleep_pair_map();
            pairKey = pairMap.(tr);
            if opts.useDualYAxis_sleep
                yyaxis(ax,'right')
                [hCI, hCBV] = plot_cbv_ci(ax, t_test, CBV_t, CI_t, COL.CBV); %#ok<NASGU>

                yyaxis(ax,'left')
                hPred = plot(ax, t_test, pred_nl_t, '-', ...
                    'Color', Results(mm).predColor, 'LineWidth', 1.8);
                ylabel(ax,'Predicted CBV (\DeltaCBV %)');
                ylim(sleepPairY_shared.(pairKey));

                yyaxis(ax,'right')
                ylim(sleepPairY_cbvOnly.(pairKey));
            else
                [hCI, hCBV] = plot_cbv_ci(ax, t_test, CBV_t, CI_t, COL.CBV); %#ok<NASGU>
                hPred = plot(ax, t_test, pred_nl_t, '-', ...
                    'Color', Results(mm).predColor, 'LineWidth', 1.8);

                uistack(hCBV,'bottom')
                if isgraphics(hCI)
                    uistack(hCI,'bottom')
                end
                ylim(sleepPairY_shared.(pairKey));
            end

            if opts.useDualYAxis_sleep
                yyaxis(ax,'right')
                ylabel(ax,'Original CBV (\DeltaCBV %)');
            else
                ylabel(ax,'\DeltaCBV (%)');
            end

            title(ax, tr, 'Interpreter','none');

            xlabel(ax,'Time (s)');
            xlim(ax, [min(t_test) max(t_test)]);
            if opts.plotSleepBar
                trans_bar(ax, tr, [min(t_test) max(t_test)]);
            end
            legSleep = legend(ax, [hCBV hPred], {'CBV','Pred'}, 'Location','southwest');
            legend(ax,'boxoff');
            style_legend(legSleep, opts);
            style_axis(ax, opts);
        end

        title(tloModel, modelName, 'Interpreter','none');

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
figSleepOverlay = figure('Name',['Sleep_Overlay_NECaMKIIa_and_All_' figTag], ...
    'NumberTitle','off','Color','w');
style_figure(figSleepOverlay, opts);
tloSO = tiledlayout(figSleepOverlay,2,2,'Padding','compact','TileSpacing','compact');

% --- keep only NE+CaMKIIa and NE+ACh+CaMKIIa ---
keepModel = strcmp({Results.name}, 'NE+CaMKIIa') | strcmp({Results.name}, 'NE+ACh+CaMKIIa');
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
    CaMK_t = get_CaMK_trace(D);
    CBV_t  = D.CBV(:);
    CI_t   = D.CBV_CI95(:);

    if opts.useMedianFilter
        NE_t   = apply_medfilt_vec(NE_t,   medWin);
        ACh_t  = apply_medfilt_vec(ACh_t,  medWin);
        CaMK_t = apply_medfilt_vec(CaMK_t, medWin);
    end
    if isfield(opts,'useMedianFilterSleepCBV') && opts.useMedianFilterSleepCBV
        sleepMedWin = make_median_window(opts.fs, opts.sleepCBVMedianFilter_sec);
        CBV_t = apply_medfilt_vec(CBV_t, sleepMedWin);
    elseif opts.useMedianFilter
        CBV_t = apply_medfilt_vec(CBV_t, medWin);
    end

    hPred = gobjects(1,numel(ResultsPlot));

    % --- plot original CBV first, then predicted signals ---
    pairMap = get_sleep_pair_map();
    pairKey = pairMap.(tr);
    if opts.useDualYAxis_sleep
        yyaxis(ax,'right')
        [hCI, hCBV] = plot_cbv_ci(ax, t_test, CBV_t, CI_t, COL.CBV); %#ok<NASGU>

        yyaxis(ax,'left')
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
        ylabel(ax,'Predicted CBV (\DeltaCBV %)');
        ylim(sleepPairY_shared.(pairKey));
        yyaxis(ax,'right')
        ylim(sleepPairY_cbvOnly.(pairKey));
    else
        [hCI, hCBV] = plot_cbv_ci(ax, t_test, CBV_t, CI_t, COL.CBV); %#ok<NASGU>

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

        uistack(hCBV,'bottom')
        if isgraphics(hCI)
            uistack(hCI,'bottom')
        end
        ylim(sleepPairY_shared.(pairKey));
    end

    if opts.useDualYAxis_sleep
        yyaxis(ax,'right')
        ylabel(ax,'Original CBV (\DeltaCBV %)');
    else
        ylabel(ax,'\DeltaCBV (%)');
    end

    title(ax, tr, 'Interpreter','none');
    xlabel(ax,'Time (s)');
    xlim(ax, [min(t_test) max(t_test)]);

    if opts.plotSleepBar
        if opts.useDualYAxis_sleep
            yyaxis(ax,'left')
        end
        trans_bar(ax, tr, [min(t_test) max(t_test)]);
    end

    labels = [{'CBV'}, {ResultsPlot.name}];
    legSO = legend(ax, [hCBV hPred], labels, 'Location','best');
    legend(ax,'boxoff');
    style_legend(legSO, opts);
    style_axis(ax, opts);
end

if opts.saveFigs
    print_papersafe(figSleepOverlay, ['Sleep_Overlay_NECaMKIIa_and_All_' figTag]);
end

%% ------------------------------------------------------------
%  FORMAT 3: standalone-model sleep overlay, kept separate from
%  the NE+CaMKIIa vs NE+ACh+CaMKIIa sleep overlay above.
%% ------------------------------------------------------------
figSleepStandalone = figure('Name',['Sleep_Overlay_StandaloneModels_' figTag], ...
    'NumberTitle','off','Color','w');
style_figure(figSleepStandalone, opts);
tloSStand = tiledlayout(figSleepStandalone,2,2,'Padding','compact','TileSpacing','compact');

standaloneNames = {'NE','ACh','CaMKIIa'};
standaloneIdx = find(ismember({Results.name}, standaloneNames));
[~, standaloneOrder] = ismember(standaloneNames, {Results(standaloneIdx).name});
standaloneIdx = standaloneIdx(standaloneOrder(standaloneOrder > 0));
ResultsPlotStandalone = Results(standaloneIdx);

for tt = 1:numel(transitionList)
    tr = transitionList{tt};
    ax = nexttile(tloSStand,tt); hold(ax,'on'); axis(ax,'square');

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
    CaMK_t = get_CaMK_trace(D);
    CBV_t  = D.CBV(:);
    CI_t   = D.CBV_CI95(:);

    if opts.useMedianFilter
        NE_t   = apply_medfilt_vec(NE_t,   medWin);
        ACh_t  = apply_medfilt_vec(ACh_t,  medWin);
        CaMK_t = apply_medfilt_vec(CaMK_t, medWin);
    end
    if isfield(opts,'useMedianFilterSleepCBV') && opts.useMedianFilterSleepCBV
        sleepMedWin = make_median_window(opts.fs, opts.sleepCBVMedianFilter_sec);
        CBV_t = apply_medfilt_vec(CBV_t, sleepMedWin);
    elseif opts.useMedianFilter
        CBV_t = apply_medfilt_vec(CBV_t, medWin);
    end

    [hCI, hCBV] = plot_cbv_ci(ax, t_test, CBV_t, CI_t, COL.CBV); %#ok<NASGU>
    hPred = gobjects(1,numel(ResultsPlotStandalone));
    y_all = CBV_t;

    for mm = 1:numel(ResultsPlotStandalone)
        [~, pred_nl_t] = predict_compare(ResultsPlotStandalone(mm).p_fit, NE_t, CaMK_t, ACh_t, ...
            k_NE, k_CaMK, k_ACh, filtp, trimf, padK, ResultsPlotStandalone(mm).opts, ResultsPlotStandalone(mm).idx);

        SleepStandaloneResults.(tr)(mm).name    = ResultsPlotStandalone(mm).name; %#ok<SAGROW>
        SleepStandaloneResults.(tr)(mm).pred    = pred_nl_t;
        SleepStandaloneResults.(tr)(mm).r       = corr(CBV_t, pred_nl_t, 'rows','complete');
        SleepStandaloneResults.(tr)(mm).R2      = rsq(CBV_t, pred_nl_t);
        SleepStandaloneResults.(tr)(mm).AIC     = aic_ll(CBV_t, pred_nl_t, numel(ResultsPlotStandalone(mm).p_fit));

        hPred(mm) = plot(ax, t_test, pred_nl_t, '-', ...
            'Color', ResultsPlotStandalone(mm).predColor, 'LineWidth', 1.6);
        y_all = [y_all; pred_nl_t]; %#ok<AGROW>
    end

    uistack(hCBV,'bottom')
    if isgraphics(hCI)
        uistack(hCI,'bottom')
    end

    ylim(ax, get_ylim_with_ci(CBV_t, CI_t, y_all, 0.08));
    xlim(ax, [min(t_test) max(t_test)]);
    xlabel(ax,'Time (s)');
    ylabel(ax,'\DeltaCBV (%)');
    title(ax, tr, 'Interpreter','none');

    if opts.plotSleepBar
        trans_bar(ax, tr, [min(t_test) max(t_test)]);
    end

    labels = [{'CBV'}, {ResultsPlotStandalone.name}];
    legSSM = legend(ax, [hCBV hPred], labels, 'Location','best');
    legend(ax,'boxoff');
    style_legend(legSSM, opts);
    style_axis(ax, opts);
end

if opts.saveFigs
    print_papersafe(figSleepStandalone, ['Sleep_Overlay_StandaloneModels_' figTag]);
    savefig(figSleepStandalone, ['Sleep_Overlay_StandaloneModels_' figTag '.fig']);
end
%% ============================================================
%  WHISK TEST (uses trained model, same as sleep)
%  plots original + selected models only (exclude NE-only)
%% ============================================================
%{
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
    %CI_w   = apply_medfilt_vec(CI_w,   medWin);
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
title(ax,'Whisk','Interpreter','none');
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
%}
%% ============================================================
%  MOVEMENT TEST
%  plots original + selected models only (exclude NE-only)
%% ============================================================
%{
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
    %CI_m   = apply_medfilt_vec(CI_m,   medWin);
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
title(ax,'Movement','Interpreter','none');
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
%}
%% ------------------------------------------------------------
%  SLEEP ORIGINAL SIGNALS OVERLAY
%  plots 95% CI for every trace when that CI is available
%% ------------------------------------------------------------
if strcmpi(opts.figure_mode, 'all')
    figSleepSignals = figure('Name',['Sleep_OriginalSignals_Overlay_yyaxis_' figTag], ...
        'NumberTitle','off','Color','w');
    style_figure(figSleepSignals, opts);
    tloSS = tiledlayout(figSleepSignals,2,2,'Padding','compact','TileSpacing','compact');

    axSleepSignals = gobjects(1,numel(transitionList));
    sleepPlotCache = struct();

    for tt = 1:numel(transitionList)
        tr = transitionList{tt};
        ax = nexttile(tloSS,tt);
        axSleepSignals(tt) = ax;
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
        CaMK_t = get_CaMK_trace(D);
        CBV_t  = D.CBV(:);

        NE_CI_t   = get_sleep_ci95_trace(D, 'NE',      NE_t);
        ACh_CI_t  = get_sleep_ci95_trace(D, 'ACh',     ACh_t);
        CaMK_CI_t = get_sleep_ci95_trace(D, 'CaMKIIa', CaMK_t);
        CBV_CI_t  = get_sleep_ci95_trace(D, 'CBV',     CBV_t);

        if opts.useMedianFilter
            NE_t   = apply_medfilt_vec(NE_t,   medWin);
            ACh_t  = apply_medfilt_vec(ACh_t,  medWin);
            CaMK_t = apply_medfilt_vec(CaMK_t, medWin);

            NE_CI_t   = apply_medfilt_vec_optional(NE_CI_t,   medWin);
            ACh_CI_t  = apply_medfilt_vec_optional(ACh_CI_t,  medWin);
            CaMK_CI_t = apply_medfilt_vec_optional(CaMK_CI_t, medWin);
        end
        if isfield(opts,'useMedianFilterSleepCBV') && opts.useMedianFilterSleepCBV
            sleepMedWin = make_median_window(opts.fs, opts.sleepCBVMedianFilter_sec);
            CBV_t = apply_medfilt_vec(CBV_t, sleepMedWin);
            CBV_CI_t = apply_medfilt_vec_optional(CBV_CI_t, sleepMedWin);
        elseif opts.useMedianFilter
            CBV_t = apply_medfilt_vec(CBV_t, medWin);
            CBV_CI_t = apply_medfilt_vec_optional(CBV_CI_t, medWin);
        end

        sleepPlotCache(tt).tr       = tr;
        sleepPlotCache(tt).t        = t_test;
        sleepPlotCache(tt).NE       = NE_t;
        sleepPlotCache(tt).ACh      = ACh_t;
        sleepPlotCache(tt).CaMKIIa  = CaMK_t;
        sleepPlotCache(tt).CBV      = CBV_t;
        sleepPlotCache(tt).NE_CI    = NE_CI_t;
        sleepPlotCache(tt).ACh_CI   = ACh_CI_t;
        sleepPlotCache(tt).CaMK_CI  = CaMK_CI_t;
        sleepPlotCache(tt).CBV_CI   = CBV_CI_t;

        % -------- Right axis: CBV FIRST --------
        yyaxis(ax,'right')
        [hCBVci, hCBV] = plot_trace_ci(ax, t_test, CBV_t, CBV_CI_t, COL.CBV, 1.8, opts); %#ok<NASGU>
        ylabel(ax,'CBV (\DeltaCBV %)');

        % -------- Left axis: NE / ACh / CaMK SECOND --------
        yyaxis(ax,'left')
        [hNEci,   hNE]   = plot_trace_ci(ax, t_test, NE_t,   NE_CI_t,   COL.NE,      1.6, opts); %#ok<NASGU>
        [hAChci,  hACh]  = plot_trace_ci(ax, t_test, ACh_t,  ACh_CI_t,  COL.ACh,     1.6, opts); %#ok<NASGU>
        [hCaMKci, hCaMK] = plot_trace_ci(ax, t_test, CaMK_t, CaMK_CI_t, COL.CaMKIIa, 1.6, opts); %#ok<NASGU>
        ylabel(ax,'NE / ACh / CaMKIIa');

        title(ax, tr, 'Interpreter','none');
        xlabel(ax,'Time (s)');
        xlim(ax, [min(t_test) max(t_test)]);

        % Force yyaxis colors
        yyaxis(ax,'left')
        ax.YColor = COL.NE;
        yyaxis(ax,'right')
        ax.YColor = COL.CBV;

        % Legend only for 4th tile
        if tt == 4
            legSS = legend(ax, [hCBV hNE hACh hCaMK], ...
                {'CBV','NE','ACh','CaMKIIa'}, 'Location','best');
            legend(ax,'boxoff');
            style_legend(legSS, opts);
        end
    end

    % Match y-limits within each transition pair, accounting for available CI.
    pairMap = get_sleep_pair_map();
    pairNames = {'pair1','pair2'};
    for pp = 1:numel(pairNames)
        pairName = pairNames{pp};
        idxPair = find(cellfun(@(x) strcmp(pairMap.(x), pairName), transitionList));
        yLeftAll = [];
        yRightAll = [];
        for kk = idxPair
            if ~isgraphics(axSleepSignals(kk)) || kk > numel(sleepPlotCache) || ~isfield(sleepPlotCache(kk),'CBV')
                continue
            end
            yLeftAll = [yLeftAll; collect_y_with_ci(sleepPlotCache(kk).NE,      sleepPlotCache(kk).NE_CI); ...
                                  collect_y_with_ci(sleepPlotCache(kk).ACh,     sleepPlotCache(kk).ACh_CI); ...
                                  collect_y_with_ci(sleepPlotCache(kk).CaMKIIa, sleepPlotCache(kk).CaMK_CI)]; %#ok<AGROW>
            yRightAll = [yRightAll; collect_y_with_ci(sleepPlotCache(kk).CBV, sleepPlotCache(kk).CBV_CI)]; %#ok<AGROW>
        end
        ylLeft = get_ylim_with_ci([], [], yLeftAll, 0.08);
        ylRight = get_ylim_with_ci([], [], yRightAll, 0.08);
        for kk = idxPair
            if ~isgraphics(axSleepSignals(kk)), continue; end
            yyaxis(axSleepSignals(kk),'left');  ylim(axSleepSignals(kk), ylLeft);
            yyaxis(axSleepSignals(kk),'right'); ylim(axSleepSignals(kk), ylRight);
        end
    end

    % Draw sleep-state bars last so they stay fixed at the top edge after y-limits are finalized.
    if opts.plotSleepBar
        for tt = 1:numel(transitionList)
            if ~isgraphics(axSleepSignals(tt)), continue; end
            tr = transitionList{tt};
            if ~isfield(sleepPlotCache(tt),'t') || isempty(sleepPlotCache(tt).t), continue; end
            yyaxis(axSleepSignals(tt),'left')
            trans_bar(axSleepSignals(tt), tr, [min(sleepPlotCache(tt).t) max(sleepPlotCache(tt).t)], opts);
        end
    end

    title(tloSS, 'Sleep signals', 'Interpreter','none');

    if opts.saveFigs
        print_papersafe(figSleepSignals, ['Sleep_OriginalSignals_Overlay_yyaxis_' figTag]);
    end
end


%% ============================================================
%  MODEL COMPARISON TABLE + STATS
%  Compares NE+CaMKIIa vs NE+ACh+CaMKIIa across:
%    1) Sensory whisker stimulation training fit
%    2) four sleep transitions
%% ============================================================
[ModelComparisonTable, ModelComparisonStatsTable, ModelComparisonLongTable] = ...
    make_model_comparison_summary(Results, SleepData, transitionList, ...
    CBV, NE, CaMK, ACh, trainMask, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, medWin);

disp(' ');
disp('================ NE+CaMKIIa vs NE+ACh+CaMKIIa model comparison ================');
disp(ModelComparisonTable);

disp(' ');
disp('================ Paired statistics across conditions ================');
disp(ModelComparisonStatsTable);

if opts.saveFigs
    writetable(ModelComparisonTable, ['ModelComparison_NECaMKIIa_vs_NEAChCaMKIIa_' figTag '.csv']);
    writetable(ModelComparisonStatsTable, ['ModelComparison_Stats_NECaMKIIa_vs_NEAChCaMKIIa_' figTag '.csv']);
    writetable(ModelComparisonLongTable, ['ModelComparison_Long_NECaMKIIa_vs_NEAChCaMKIIa_' figTag '.csv']);

    try
        writetable(ModelComparisonTable, ['ModelComparison_NECaMKIIa_vs_NEAChCaMKIIa_' figTag '.xlsx'], 'Sheet','Summary');
        writetable(ModelComparisonStatsTable, ['ModelComparison_NECaMKIIa_vs_NEAChCaMKIIa_' figTag '.xlsx'], 'Sheet','Stats');
        writetable(ModelComparisonLongTable, ['ModelComparison_NECaMKIIa_vs_NEAChCaMKIIa_' figTag '.xlsx'], 'Sheet','Long');
    catch ME
        warning('Could not write XLSX model-comparison table: %s', ME.message);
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
ComparisonResults.SleepStandaloneResults = SleepStandaloneResults;
ComparisonResults.LearnedParamsTable = LearnedParamsTable;
ComparisonResults.ModelComparisonTable = ModelComparisonTable;
ComparisonResults.ModelComparisonStatsTable = ModelComparisonStatsTable;
ComparisonResults.ModelComparisonLongTable = ModelComparisonLongTable;

ComparisonResults.training.CBV       = CBV;
ComparisonResults.training.CI95      = CI95;
ComparisonResults.training.NE        = NE;
ComparisonResults.training.ACh       = ACh;
ComparisonResults.training.CaMKIIa   = CaMK;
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

function [SummaryTable, StatsTable, LongTable] = make_model_comparison_summary(Results, SleepData, transitionList, ...
    CBV_train, NE_train, CaMK_train, ACh_train, trainMask, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, medWin)

modelA = 'NE+CaMKIIa';
modelB = 'NE+ACh+CaMKIIa';
idxA = find(strcmp({Results.name}, modelA), 1, 'first');
idxB = find(strcmp({Results.name}, modelB), 1, 'first');
if isempty(idxA) || isempty(idxB)
    error('Could not find both comparison models: %s and %s.', modelA, modelB);
end

conditionLabels = [{'Sensory Whisker Stimulation'}, pretty_transition_labels(transitionList)];
conditionKeys   = [{'Stim'}, transitionList(:)'];
nCond = numel(conditionLabels);

rA   = nan(nCond,1); R2A  = nan(nCond,1); AICA = nan(nCond,1); nA = nan(nCond,1); kA = nan(nCond,1);
rB   = nan(nCond,1); R2B  = nan(nCond,1); AICB = nan(nCond,1); nB = nan(nCond,1); kB = nan(nCond,1);

% ---------------- training / sensory whisker stimulation ----------------
y = CBV_train(:);
mask = trainMask(:) & isfinite(y) & isfinite(Results(idxA).pred_nl(:)) & isfinite(Results(idxB).pred_nl(:));
[rA(1), R2A(1), AICA(1), nA(1), kA(1)] = model_metric_complete(y, Results(idxA).pred_nl(:), mask, numel(Results(idxA).p_fit));
[rB(1), R2B(1), AICB(1), nB(1), kB(1)] = model_metric_complete(y, Results(idxB).pred_nl(:), mask, numel(Results(idxB).p_fit));

% ---------------- sleep transitions ----------------
for ii = 1:numel(transitionList)
    tr = transitionList{ii};
    row = ii + 1;

    if ~isfield(SleepData.transitions, tr) || isempty(SleepData.transitions.(tr).CBV)
        continue
    end

    D = SleepData.transitions.(tr);
    NE_t   = D.NE(:);
    ACh_t  = D.ACh(:);
    CaMK_t = get_CaMK_trace(D);
    CBV_t  = D.CBV(:);

    if opts.useMedianFilter
        NE_t   = apply_medfilt_vec(NE_t,   medWin);
        ACh_t  = apply_medfilt_vec(ACh_t,  medWin);
        CaMK_t = apply_medfilt_vec(CaMK_t, medWin);
    end
    if isfield(opts,'useMedianFilterSleepCBV') && opts.useMedianFilterSleepCBV
        sleepMedWin = make_median_window(opts.fs, opts.sleepCBVMedianFilter_sec);
        CBV_t = apply_medfilt_vec(CBV_t, sleepMedWin);
    elseif opts.useMedianFilter
        CBV_t = apply_medfilt_vec(CBV_t, medWin);
    end

    [~, predA] = predict_compare(Results(idxA).p_fit, NE_t, CaMK_t, ACh_t, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, Results(idxA).opts, Results(idxA).idx);
    [~, predB] = predict_compare(Results(idxB).p_fit, NE_t, CaMK_t, ACh_t, ...
        k_NE, k_CaMK, k_ACh, filtp, trimf, padK, Results(idxB).opts, Results(idxB).idx);

    mask = isfinite(CBV_t) & isfinite(predA) & isfinite(predB);
    [rA(row), R2A(row), AICA(row), nA(row), kA(row)] = model_metric_complete(CBV_t, predA, mask, numel(Results(idxA).p_fit));
    [rB(row), R2B(row), AICB(row), nB(row), kB(row)] = model_metric_complete(CBV_t, predB, mask, numel(Results(idxB).p_fit));
end

deltaR   = rB - rA;
deltaR2  = R2B - R2A;
deltaAIC = AICB - AICA;   % negative means the larger/full model has lower AIC
favoredModel = strings(nCond,1);
for ii = 1:nCond
    if isnan(deltaAIC(ii))
        favoredModel(ii) = "";
    elseif deltaAIC(ii) < 0
        favoredModel(ii) = string(modelB);
    elseif deltaAIC(ii) > 0
        favoredModel(ii) = string(modelA);
    else
        favoredModel(ii) = "Tie";
    end
end

SummaryTable = table(string(conditionLabels(:)), ...
    rA, R2A, AICA, rB, R2B, AICB, deltaR, deltaR2, deltaAIC, favoredModel, ...
    'VariableNames', {'Condition', ...
    'NE_CaMKIIa_r','NE_CaMKIIa_R2','NE_CaMKIIa_AIC', ...
    'NE_ACh_CaMKIIa_r','NE_ACh_CaMKIIa_R2','NE_ACh_CaMKIIa_AIC', ...
    'Delta_r_FullMinusNECaMK','Delta_R2_FullMinusNECaMK','Delta_AIC_FullMinusNECaMK','AIC_FavoredModel'});

% Long table is easier to export/plot later.
LongTable = table();
LongTable.Condition = [string(conditionLabels(:)); string(conditionLabels(:))];
LongTable.Model = [repmat(string(modelA), nCond, 1); repmat(string(modelB), nCond, 1)];
LongTable.r = [rA; rB];
LongTable.R2 = [R2A; R2B];
LongTable.AIC = [AICA; AICB];
LongTable.N = [nA; nB];
LongTable.NumParameters = [kA; kB];

% Paired stats across the 5 conditions. r is Fisher-z transformed for the test.
metrics = {'r','R2','AIC'};
testInput = {'FisherZ_r','R2','AIC'};
valsA = {atanh(max(min(rA,0.999999),-0.999999)), R2A, AICA};
valsB = {atanh(max(min(rB,0.999999),-0.999999)), R2B, AICB};
displayA = {rA, R2A, AICA};
displayB = {rB, R2B, AICB};

nStats = numel(metrics);
pRaw = nan(nStats,1); hRaw = nan(nStats,1); tStat = nan(nStats,1); df = nan(nStats,1);
meanA = nan(nStats,1); meanB = nan(nStats,1); meanDiff = nan(nStats,1); nPairs = nan(nStats,1);

for mm = 1:nStats
    x = valsA{mm};
    y = valsB{mm};
    ok = isfinite(x) & isfinite(y);
    nPairs(mm) = sum(ok);
    meanA(mm) = mean(displayA{mm}(ok), 'omitnan');
    meanB(mm) = mean(displayB{mm}(ok), 'omitnan');
    meanDiff(mm) = mean(displayB{mm}(ok) - displayA{mm}(ok), 'omitnan');

    if nPairs(mm) >= 2
        [h,p,~,st] = ttest(y(ok), x(ok));  % paired, Full minus NE+CaMKIIa
        hRaw(mm) = h;
        pRaw(mm) = p;
        if isstruct(st)
            tStat(mm) = st.tstat;
            df(mm) = st.df;
        end
    end
end

pFDR = bh_fdr_local(pRaw);
hFDR = pFDR < 0.05;

StatsTable = table(string(metrics(:)), string(testInput(:)), nPairs, meanA, meanB, meanDiff, ...
    tStat, df, pRaw, pFDR, hFDR, ...
    'VariableNames', {'Metric','PairedTestInput','N_Conditions', ...
    'Mean_NE_CaMKIIa','Mean_NE_ACh_CaMKIIa','MeanDiff_FullMinusNECaMK', ...
    'tstat','df','p_raw','p_BH_FDR','Significant_FDR_0p05'});
end

function [rVal, R2Val, AICVal, nVal, kVal] = model_metric_complete(y, yhat, mask, k)
y = y(:);
yhat = yhat(:);
mask = mask(:) & isfinite(y) & isfinite(yhat);
nVal = sum(mask);
kVal = k;
if nVal < 2
    rVal = NaN;
    R2Val = NaN;
    AICVal = NaN;
    return
end
rVal = corr(y(mask), yhat(mask), 'rows','complete');
R2Val = rsq(y(mask), yhat(mask));
AICVal = aic_ll_complete(y(mask), yhat(mask), k);
end

function a = aic_ll_complete(y, yhat, k)
y = y(:);
yhat = yhat(:);
ok = isfinite(y) & isfinite(yhat);
y = y(ok);
yhat = yhat(ok);
n = numel(y);
if n == 0
    a = NaN;
    return
end
SSE = sum((y - yhat).^2);
a = n*log(max(SSE/n,eps)) + 2*k;
end

function q = bh_fdr_local(p)
p = p(:);
q = nan(size(p));
ok = isfinite(p);
p0 = p(ok);
m = numel(p0);
if m == 0
    return
end
[ps, ord] = sort(p0, 'ascend');
qs = ps .* m ./ (1:m)';
for ii = m-1:-1:1
    qs(ii) = min(qs(ii), qs(ii+1));
end
qs = min(qs, 1);
q0 = nan(m,1);
q0(ord) = qs;
q(ok) = q0;
end

function labels = pretty_transition_labels(transitionList)
labels = cell(size(transitionList));
for ii = 1:numel(transitionList)
    switch transitionList{ii}
        case 'AWAKEtoNREM'
            labels{ii} = 'Awake to NREM';
        case 'NREMtoAWAKE'
            labels{ii} = 'NREM to Awake';
        case 'NREMtoREM'
            labels{ii} = 'NREM to REM';
        case 'REMtoAWAKE'
            labels{ii} = 'REM to Awake';
        otherwise
            labels{ii} = transitionList{ii};
    end
end
end


function p_fit = fit_compare_sequential(param0, lb, ub, idx, ...
    NE, CaMK, ACh, CBV, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, optz, nonlcon_full)

if nargin < 15 || isempty(nonlcon_full)
    nonlcon_full = [];
end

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

            nonlcon_sub = [];
            if ~isempty(nonlcon_full)
                nonlcon_sub = @(p_sub) lift_subproblem_nonlcon(p_sub, free_idx, p_fit, nonlcon_full);
            end
            
            p_sub_fit = fmincon(obj, p0_sub, [], [], [], [], lb_sub, ub_sub, nonlcon_sub, optz);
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

            nonlcon_sub = [];
            if ~isempty(nonlcon_full)
                nonlcon_sub = @(p_sub) lift_subproblem_nonlcon(p_sub, free_idx, p_fit, nonlcon_full);
            end
            
            p_sub_fit = fmincon(obj, p0_sub, [], [], [], [], lb_sub, ub_sub, nonlcon_sub, optz);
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

            nonlcon_sub = [];
            if ~isempty(nonlcon_full)
                nonlcon_sub = @(p_sub) lift_subproblem_nonlcon(p_sub, free_idx, p_fit, nonlcon_full);
            end
            
            p_sub_fit = fmincon(obj, p0_sub, [], [], [], [], lb_sub, ub_sub, nonlcon_sub, optz);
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
        case {'CAMK','CA MK','CA_MK','CAMKIIA','CA MKIIA','CA_MKIIA'}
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

nonlcon_free = [];
if isfield(opts,'useAmplitudeConstraints') && opts.useAmplitudeConstraints
    nonlcon_free = @(p_free) refine_nonlcon_wrapper(p_free, p_in, free_mask, idx, opts);
end

p_free_fit = fmincon(obj, p0_free, [], [], [], [], lb_free, ub_free, nonlcon_free, optz);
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
res = pred_nl(fitMask) - CBV(fitMask);

if isempty(res) || any(~isfinite(res))
    J = 1e12;
else
    J = nansum(res.^2);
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


function pairMap = get_sleep_pair_map()
pairMap = struct();
pairMap.AWAKEtoNREM = 'pair1';
pairMap.NREMtoAWAKE = 'pair1';
pairMap.NREMtoREM   = 'pair2';
pairMap.REMtoAWAKE  = 'pair2';
end

function pairY = compute_sleep_pair_ylims(SleepData, transitionList, ResultsPlot, ...
    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, opts, medWin, useCBVOnly)

pairMap = get_sleep_pair_map();
pairNames = {'pair1','pair2'};
pairY = struct();

for pp = 1:numel(pairNames)
    pairY.(pairNames{pp}) = [-1 1];
end

for pp = 1:numel(pairNames)
    pairName = pairNames{pp};
    yPlotAll = [];

    for tt = 1:numel(transitionList)
        tr = transitionList{tt};
        if ~strcmp(pairMap.(tr), pairName)
            continue
        end
        if ~isfield(SleepData.transitions, tr) || isempty(SleepData.transitions.(tr).CBV)
            continue
        end

        D = SleepData.transitions.(tr);
        NE_t   = D.NE(:);
        ACh_t  = D.ACh(:);
        CaMK_t = get_CaMK_trace(D);
        CBV_t  = D.CBV(:);
        CI_t   = D.CBV_CI95(:);

        if opts.useMedianFilter
            NE_t   = apply_medfilt_vec(NE_t,   medWin);
            ACh_t  = apply_medfilt_vec(ACh_t,  medWin);
            CaMK_t = apply_medfilt_vec(CaMK_t, medWin);
        end
        if isfield(opts,'useMedianFilterSleepCBV') && opts.useMedianFilterSleepCBV
            sleepMedWin = make_median_window(opts.fs, opts.sleepCBVMedianFilter_sec);
            CBV_t = apply_medfilt_vec(CBV_t, sleepMedWin);
        elseif opts.useMedianFilter
            CBV_t = apply_medfilt_vec(CBV_t, medWin);
        end

        yPlotAll = [yPlotAll; CBV_t(:) - CI_t(:); CBV_t(:) + CI_t(:)];

        if ~useCBVOnly
            for mm = 1:numel(ResultsPlot)
                [~, pred_t] = predict_compare(ResultsPlot(mm).p_fit, NE_t, CaMK_t, ACh_t, ...
                    k_NE, k_CaMK, k_ACh, filtp, trimf, padK, ResultsPlot(mm).opts, ResultsPlot(mm).idx);
                yPlotAll = [yPlotAll; pred_t(:)];
            end
        end
    end

    pairY.(pairName) = get_ylim_with_ci([], [], yPlotAll, 0.08);
end
end

function CaMK_t = get_CaMK_trace(D)
if isfield(D,'CaMKIIa') && ~isempty(D.CaMKIIa)
    CaMK_t = D.CaMKIIa(:);
elseif isfield(D,'CaMK') && ~isempty(D.CaMK)
    CaMK_t = D.CaMK(:);
else
    error('Could not find CaMK/CaMKIIa field in sleep transition data.');
end
end

function style_figure(fig, opts)
if isempty(fig) || ~ishandle(fig)
    return
end
set(fig, 'Color', 'w', 'DefaultAxesFontName', opts.fontName, ...
    'DefaultTextFontName', opts.fontName, ...
    'DefaultAxesFontSize', opts.fontSize, ...
    'DefaultTextFontSize', opts.fontSize);
end

function style_axis(ax, opts)
if isempty(ax) || ~ishandle(ax)
    return
end
set(ax, 'FontName', opts.fontName, 'FontSize', opts.fontSize, ...
    'LineWidth', 1, 'Box', 'off');
xl = get(get(ax,'XLabel'),'String');
yl = get(get(ax,'YLabel'),'String');
ttl = get(get(ax,'Title'),'String');
set(get(ax,'XLabel'),'FontName', opts.fontName, 'FontSize', opts.fontSize);
set(get(ax,'YLabel'),'FontName', opts.fontName, 'FontSize', opts.fontSize);
set(get(ax,'Title'), 'FontName', opts.fontName, 'FontSize', opts.fontSize);
end

function style_legend(lg, opts)
if isempty(lg) || ~isgraphics(lg)
    return
end
set(lg, 'FontName', opts.fontName, 'FontSize', opts.legendFontSize, 'Box', 'off');
try
    lg.ItemTokenSize = opts.legendTokenSize;
catch
end
end


function [hCI,hLine] = plot_trace_ci(ax, tvec, y, ci95, col, lineWidth, opts)
if nargin < 5 || isempty(col), col = [0 0 0]; end
if nargin < 6 || isempty(lineWidth), lineWidth = 1.6; end
if nargin < 7 || isempty(opts), opts = struct(); end
if isempty(ax) || ~ishandle(ax), ax = gca; end
axes(ax); hold(ax,'on');
ciAlpha = get_opt(opts, 'ciAlpha', 0.18);

validCI = ~isempty(ci95) && numel(ci95) == numel(y) && any(isfinite(ci95(:)) & ci95(:) > 0);
if validCI
    hCI = fill([tvec(:); flipud(tvec(:))], ...
               [y(:)+ci95(:); flipud(y(:)-ci95(:))], ...
               col, 'EdgeColor','none','FaceAlpha',ciAlpha, ...
               'HandleVisibility','off');
else
    hCI = gobjects(1);
end
hLine = plot(ax, tvec, y, '-', 'Color', col, 'LineWidth', lineWidth);
end

function ci95 = get_ci95_trace(S, y)
% Returns a symmetric 95% CI vector when a compatible field is found.
% Supports either direct CI95 vectors or lower/upper bound fields.
ci95 = [];
if nargin < 2 || isempty(y) || ~isstruct(S)
    return
end
y = y(:);

% Direct symmetric CI fields.
directFields = {'CI95','ci95','CI_95','ci_95','meanCI95','MeanCI95','mean_ci95', ...
                'SEM95','sem95','ci','CI'};
for ii = 1:numel(directFields)
    f = directFields{ii};
    if isfield(S,f) && ~isempty(S.(f))
        tmp = S.(f);
        ci95 = parse_ci_field(tmp, y);
        if ~isempty(ci95)
            return
        end
    end
end

% Lower/upper bound field pairs.
lowerFields = {'lowerCI95','LowerCI95','CI95_lower','ci95_lower','lower','Lower','lowerCI','ciLower'};
upperFields = {'upperCI95','UpperCI95','CI95_upper','ci95_upper','upper','Upper','upperCI','ciUpper'};
for ll = 1:numel(lowerFields)
    for uu = 1:numel(upperFields)
        lf = lowerFields{ll}; uf = upperFields{uu};
        if isfield(S,lf) && isfield(S,uf) && ~isempty(S.(lf)) && ~isempty(S.(uf))
            lo = S.(lf); hi = S.(uf);
            ci95 = parse_ci_bounds(lo, hi, y);
            if ~isempty(ci95)
                return
            end
        end
    end
end
end

function ci95 = get_sleep_ci95_trace(D, baseName, y)
% Finds CI fields in sleep transition structs. Examples supported:
% CBV_CI95, NE_CI95, ACh_CI95, CaMKIIa_CI95, CaMK_CI95, etc.
ci95 = [];
if nargin < 3 || isempty(y) || ~isstruct(D)
    return
end
baseName = char(baseName);
nameList = unique([{baseName}, alternate_signal_names(baseName)], 'stable');
for nn = 1:numel(nameList)
    b = nameList{nn};
    candidateFields = { ...
        [b '_CI95'], [b '_ci95'], [b 'CI95'], [b 'ci95'], ...
        [b '_CI_95'], [b '_ci_95'], [b '_SEM95'], [b '_sem95'], ...
        ['CI95_' b], ['ci95_' b], ['CI_' b], ['ci_' b]};
    for ff = 1:numel(candidateFields)
        f = candidateFields{ff};
        if isfield(D,f) && ~isempty(D.(f))
            ci95 = parse_ci_field(D.(f), y(:));
            if ~isempty(ci95)
                return
            end
        end
    end

    lowerFields = {[b '_lowerCI95'], [b '_LowerCI95'], [b '_CI95_lower'], [b '_ci95_lower'], [b '_lower'], [b '_Lower']};
    upperFields = {[b '_upperCI95'], [b '_UpperCI95'], [b '_CI95_upper'], [b '_ci95_upper'], [b '_upper'], [b '_Upper']};
    for ll = 1:numel(lowerFields)
        for uu = 1:numel(upperFields)
            lf = lowerFields{ll}; uf = upperFields{uu};
            if isfield(D,lf) && isfield(D,uf) && ~isempty(D.(lf)) && ~isempty(D.(uf))
                ci95 = parse_ci_bounds(D.(lf), D.(uf), y(:));
                if ~isempty(ci95)
                    return
                end
            end
        end
    end
end
end

function names = alternate_signal_names(baseName)
switch lower(baseName)
    case {'camkiia','camk'}
        names = {'CaMK','CaMKIIa','GFP_CaMK','GFP_NE'};
    case {'ne'}
        names = {'GFP_NE','NE_GFP'};
    case {'ach'}
        names = {'GFP_ACh','ACh_GFP'};
    case {'cbv'}
        names = {'CBV','CBV_NE','CBV_ACh','CBV_Comb','CBVCombined'};
    otherwise
        names = {};
end
end

function ci95 = parse_ci_field(tmp, y)
ci95 = [];
if isempty(tmp), return; end
y = y(:);
tmp = squeeze(tmp);

if isvector(tmp) && numel(tmp) == numel(y)
    ci95 = abs(tmp(:));
    return
end

% Common bound formats: [lower upper], [upper lower], 2 x time, or time x 2.
if ismatrix(tmp)
    if size(tmp,1) == numel(y) && size(tmp,2) == 2
        ci95 = max(abs(tmp(:,1) - y), abs(tmp(:,2) - y));
        return
    elseif size(tmp,2) == numel(y) && size(tmp,1) == 2
        ci95 = max(abs(tmp(1,:).' - y), abs(tmp(2,:).' - y));
        return
    end
end
end

function ci95 = parse_ci_bounds(lo, hi, y)
ci95 = [];
y = y(:);
lo = squeeze(lo); hi = squeeze(hi);
if isvector(lo) && isvector(hi) && numel(lo) == numel(y) && numel(hi) == numel(y)
    ci95 = max(abs(lo(:) - y), abs(hi(:) - y));
end
end

function yAll = collect_y_with_ci(y, ci95)
y = y(:);
yAll = y;
if ~isempty(ci95) && numel(ci95) == numel(y)
    yAll = [y(:)-ci95(:); y(:)+ci95(:)];
end
end

function yl = get_ylim_with_ci_multi(yCell, ciCell, padFrac)
if nargin < 3 || isempty(padFrac), padFrac = 0.08; end
yAll = [];
for ii = 1:numel(yCell)
    y = yCell{ii};
    ci = [];
    if nargin >= 2 && numel(ciCell) >= ii
        ci = ciCell{ii};
    end
    yAll = [yAll; collect_y_with_ci(y, ci)]; %#ok<AGROW>
end
yl = get_ylim_with_ci([], [], yAll, padFrac);
end

function x = apply_medfilt_vec_optional(x, medWin)
if isempty(x)
    return
end
x = apply_medfilt_vec(x, medWin);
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
hCBV = plot(ax, tvec, cbv, '-', 'Color',col, 'LineWidth',1.8, varargin{:});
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

function trans_bar(ax, trans, span, opts)
if nargin < 4 || isempty(opts)
    opts = struct();
end
draw_trans_bar(ax, trans, span, opts);
end

function draw_trans_bar(ax, trans, xspan, opts)
axes(ax); hold(ax,'on');
yl = ylim; y_min = yl(1); y_max = yl(2);
barFrac = get_opt(opts, 'sleepBarHeightFrac', 0.035);
bar_h = barFrac * (y_max - y_min);
margin_h = 0.008 * (y_max - y_min);
yt = y_max - margin_h;
yb = yt - bar_h;

% Keep the bar split at time 0 when 0 is in range; otherwise split midway.
xSplit = 0;
if xSplit <= xspan(1) || xSplit >= xspan(2)
    xSplit = mean(xspan);
end

x1 = [xspan(1),xSplit,xSplit,xspan(1)]; y1 = [yb yb yt yt];
x2 = [xSplit,xspan(2),xspan(2),xSplit]; y2 = [yb yb yt yt];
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
patch(x1,y1,c1,'EdgeColor','none','HandleVisibility','off','Clipping','on');
patch(x2,y2,c2,'EdgeColor','none','HandleVisibility','off','Clipping','on');
ylim([y_min y_max]);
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
    names = [names, {'CaMKIIa_amp','CaMKIIa_alpha','CaMKIIa_beta','CaMKIIa_delay'}];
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

function [c, ceq] = amplitude_constraints_compare(p, idx, opts)
% Nonlinear inequality constraints on ACTUAL KERNEL PEAKS, not just p(1)
%
% Requested rules:
%   1) peakNE   <= ratio * peakCaMK
%   2) peakACh  <= peakNE
%   3) peakACh  <= peakCaMK
%
% c(p) <= 0

c = [];
ceq = [];

% Build kernel time base exactly like main script
fs = opts.fs;
t_kernel = (0:1/fs:opts.kernel_len).';

gamma_fun = @(tt,a,b) (tt.^(a-1).*exp(-tt./b)) ./ (b.^a .* gamma(a));

useNE   = isfield(idx,'NE')   && ~isempty(idx.NE);
useCaMK = isfield(idx,'CaMK') && ~isempty(idx.CaMK);
useACh  = isfield(idx,'ACh')  && ~isempty(idx.ACh);

peakNE   = [];
peakCaMK = [];
peakACh  = [];

if useNE
    pNE = p(idx.NE);
    hNE = -pNE(1) * gamma_fun(max(t_kernel - pNE(4), 0), pNE(2), pNE(3));
    peakNE = max(abs(hNE));
end

if useCaMK
    pC = p(idx.CaMK);
    hC = pC(1) * gamma_fun(max(t_kernel - pC(4), 0), pC(2), pC(3));
    peakCaMK = max(abs(hC));
end

if useACh
    pA = p(idx.ACh);
    hA = pA(1) * gamma_fun(max(t_kernel - pA(4), 0), pA(2), pA(3));
    peakACh = max(abs(hA));
end

% peakNE <= ratio * peakCaMK
if useNE && useCaMK
    ratio = get_opt(opts, 'max_NE_to_CaMK_amp_ratio', 2.0);
    c(end+1,1) = peakNE - ratio*peakCaMK;
end

% peakACh <= peakNE
if useACh && useNE && isfield(opts,'enforce_ACh_le_NE') && opts.enforce_ACh_le_NE
    c(end+1,1) = peakACh - peakNE;
end

% peakACh <= peakCaMK
if useACh && useCaMK && isfield(opts,'enforce_ACh_le_CaMK') && opts.enforce_ACh_le_CaMK
    c(end+1,1) = peakACh - peakCaMK;
end
end
function [c, ceq] = lift_subproblem_nonlcon(p_sub, free_idx, p_full_base, nonlcon_full)
p_full = p_full_base;
p_full(free_idx) = p_sub;
[c, ceq] = nonlcon_full(p_full);
end

function [c, ceq] = refine_nonlcon_wrapper(p_free, p_fixed, free_mask, idx, opts)
p_full = p_fixed;
p_full(free_mask) = p_free;
[c, ceq] = amplitude_constraints_compare(p_full, idx, opts);
end

function hPlot = pad_kernel_for_plot(h, nPre)
if isempty(h)
    hPlot = [];
    return
end
hPlot = [zeros(nPre,1); h(:)];
end

function yl = get_ylim_with_ci(cbv, ci, preds, padFrac)

if nargin < 4 || isempty(padFrac)
    padFrac = 0.08;
end
if nargin < 3 || isempty(preds)
    preds = [];
end

if isempty(ci)
    lo = min([cbv(:); preds(:)],[],'omitnan');
    hi = max([cbv(:); preds(:)],[],'omitnan');
else
    lo = min([cbv(:)-ci(:); preds(:)],[],'omitnan');
    hi = max([cbv(:)+ci(:); preds(:)],[],'omitnan');
end

if ~isfinite(lo) || ~isfinite(hi)
    yl = [-1 1];
    return
end

if lo == hi
    d = max(abs(lo),1)*0.1;
    yl = [lo-d hi+d];
    return
end

pad = padFrac * (hi - lo);
yl = [lo-pad, hi+pad];
end