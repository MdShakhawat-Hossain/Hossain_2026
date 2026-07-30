%% ============================================================
% First-hour LPadSol CaMKIIa-only CBV model:
% Vehicle versus Prazosin
%
% Input files must contain:
%   PopStim.All
%   PopStim.Awake
%   PopStim.Asleep
%
% Choose the category below:
%   sleepCategory = 'All';
%   sleepCategory = 'Awake';
%   sleepCategory = 'Asleep';
%
% Figures retained:
%   Figure 3: Vehicle versus Prazosin comparison
%   Figure 7: Vehicle-kernel comparison and accuracy matrix
%% ============================================================

clear; clc; close all

%% ========================= SETTINGS ================================

fs = 30;
kernel_len = 5;
plotWindow = [-5 15];
saveFigs = true;

% Select one:
sleepCategory = 'Awake';       % 'All' | 'Awake' | 'Asleep'

% Change these paths if the files are stored inside condition folders.
fileWater = 'Water_LPadSol_NE_PopulationMeanCI.mat';

filePrazosin = 'Prazosin_LPadSol_NE_PopulationMeanCI.mat';

% Output names automatically include the selected category.
categoryTag = matlab.lang.makeValidName(sleepCategory);

% Separate signal colors
COL.Water.CaMK    = [0.5300 0.3000 0.6200];
COL.Water.CBV     = [0.6350 0.0780 0.1840];
COL.Prazosin.CaMK = [0.0000 0.4470 0.7410];
COL.Prazosin.CBV  = [0.8500 0.3250 0.0980];

%% ========================== LOAD DATA ==============================

Water = load_condition(fileWater,sleepCategory,fs);
Prazosin = load_condition(filePrazosin,sleepCategory,fs);

%% ====================== KERNEL MODEL SETTINGS ======================

tk = (0:1/fs:kernel_len)';

gamma_fun = @(x,a,b) ...
    (x.^(a-1).*exp(-x./b)) ./ (b.^a .* gamma(a));

kernel_fun = @(p) ...
    p(1).*gamma_fun(max(tk-p(4),0),p(2),p(3));

p0 = [0.0025 3.6 0.18 0.02];
lb = [1e-5  2.2 0.10 0.00];
ub = [0.020 5.5 0.80 1.12];

options = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...
    'Display','iter', ...
    'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5);

%% ======================= FIT BOTH CONDITIONS =======================

Water.Model = fit_camk_model( ...
    Water.CaMK,Water.CBV,kernel_fun, ...
    p0,lb,ub,fs,options);

Prazosin.Model = fit_camk_model( ...
    Prazosin.CaMK,Prazosin.CBV,kernel_fun, ...
    p0,lb,ub,fs,options);

%% ===================== CROSS-CONDITION TESTS =======================

WaterModel_on_Prazosin = test_camk_model( ...
    Prazosin.CaMK, ...
    Prazosin.CBV, ...
    Water.Model.p_fit, ...
    kernel_fun, ...
    fs);

PrazosinModel_on_Water = test_camk_model( ...
    Water.CaMK, ...
    Water.CBV, ...
    Prazosin.Model.p_fit, ...
    kernel_fun, ...
    fs);

%% ========================== PRINT RESULTS ==========================

fprintf('\nSelected category: %s\n',sleepCategory);

print_model_results('Vehicle',Water.Model);
print_model_results('Prazosin',Prazosin.Model);

fprintf('\nVehicle-fitted model tested on Prazosin\n');
fprintf('r:  %.4f\n',WaterModel_on_Prazosin.r);
fprintf('R2: %.4f\n',WaterModel_on_Prazosin.R2);

fprintf('\nPrazosin-fitted model tested on Vehicle\n');
fprintf('r:  %.4f\n',PrazosinModel_on_Water.r);
fprintf('R2: %.4f\n',PrazosinModel_on_Water.R2);

%% ============================= FIGURE 3 =============================
% Vehicle versus Prazosin comparison

figCompare = make_comparison_figure( ...
    Water,Prazosin,COL,tk,plotWindow,sleepCategory);

%% ============================= FIGURE 7 =============================
% Vehicle kernel applied to Vehicle and Prazosin

figVehicleKernel = make_vehicle_kernel_figure( ...
    Water,Prazosin,COL, ...
    WaterModel_on_Prazosin, ...
    tk,plotWindow,sleepCategory);

%% =========================== SAVE RESULTS ==========================

ModelResults = struct();

ModelResults.sleepCategory = sleepCategory;
ModelResults.Water = Water;
ModelResults.Prazosin = Prazosin;
ModelResults.WaterModel_on_Prazosin = WaterModel_on_Prazosin;
ModelResults.PrazosinModel_on_Water = PrazosinModel_on_Water;
ModelResults.fs = fs;
ModelResults.kernelTime = tk;

resultFile = sprintf( ...
    'CaMKIIa_CBV_FirstHour_Vehicle_vs_Prazosin_%s_Results.mat', ...
    categoryTag);

save(resultFile,'ModelResults','-v7.3');

%% =========================== SAVE FIGURES ==========================

if saveFigs
    save_figure(figCompare,sprintf( ...
        'Figure3_Vehicle_vs_Prazosin_%s',categoryTag));

    save_figure(figVehicleKernel,sprintf( ...
        'Figure7_VehicleKernel_%s',categoryTag));
end

%% ============================================================
% Local functions
%% ============================================================

function D = load_condition(fileName,sleepCategory,fs)

    if ~isfile(fileName)
        error('File not found:\n%s',fileName);
    end

    S = load(fileName,'PopStim');

    if ~isfield(S,'PopStim')
        error('%s does not contain PopStim.',fileName);
    end

    if ~isfield(S.PopStim,sleepCategory)
        available = fieldnames(S.PopStim);
        error(['Category "%s" was not found in %s.\n' ...
               'Available PopStim fields include:\n%s'], ...
            sleepCategory,fileName,strjoin(available,', '));
    end

    C = S.PopStim.(sleepCategory);

    if ~isfield(C,'GFP') || ~isfield(C.GFP,'mean')
        error('Missing PopStim.%s.GFP.mean in %s.', ...
            sleepCategory,fileName);
    end

    if ~isfield(C,'CBV') || ~isfield(C.CBV,'mean')
        error('Missing PopStim.%s.CBV.mean in %s.', ...
            sleepCategory,fileName);
    end

    D.CaMK = C.GFP.mean(:);
    D.CBV = C.CBV.mean(:);

    D.CaMK_CI95 = convert_saved_ci(C.GFP,D.CaMK);
    D.CBV_CI95 = convert_saved_ci(C.CBV,D.CBV);

    if isfield(C.CBV,'timeVector') && ~isempty(C.CBV.timeVector)
        D.t = C.CBV.timeVector(:);
    elseif isfield(C.GFP,'timeVector') && ~isempty(C.GFP.timeVector)
        D.t = C.GFP.timeVector(:);
    else
        D.t = linspace(-15,15,numel(D.CBV))';
    end

    if numel(D.CaMK) ~= numel(D.CBV)
        error('GFP and CBV traces have different lengths in %s.',fileName);
    end

    if numel(D.t) ~= numel(D.CBV)
        error('timeVector length does not match the signal length in %s.', ...
            fileName);
    end

    D.fs = fs;
    D.fileName = fileName;
    D.sleepCategory = sleepCategory;

    if isfield(C.GFP,'nAnimals')
        D.nAnimals_GFP = C.GFP.nAnimals;
    else
        D.nAnimals_GFP = NaN;
    end

    if isfield(C.CBV,'nAnimals')
        D.nAnimals_CBV = C.CBV.nAnimals;
    else
        D.nAnimals_CBV = NaN;
    end
end

function ciHalfWidth = convert_saved_ci(signalStruct,meanTrace)
% PopStim saves CI as:
%   row 1 = lower 95% CI
%   row 2 = upper 95% CI
%
% Convert it to a single half-width vector for plotting.

    ciHalfWidth = [];

    if ~isfield(signalStruct,'CI') || isempty(signalStruct.CI)
        return
    end

    CI = signalStruct.CI;

    if size(CI,1) == 2 && size(CI,2) == numel(meanTrace)
        lowerDistance = meanTrace(:)' - CI(1,:);
        upperDistance = CI(2,:) - meanTrace(:)';
        ciHalfWidth = mean([lowerDistance;upperDistance],1,'omitnan')';
    elseif size(CI,2) == 2 && size(CI,1) == numel(meanTrace)
        lowerDistance = meanTrace(:) - CI(:,1);
        upperDistance = CI(:,2) - meanTrace(:);
        ciHalfWidth = mean([lowerDistance upperDistance],2,'omitnan');
    else
        warning('Saved CI size does not match the mean trace.');
        ciHalfWidth = [];
    end

    ciHalfWidth = abs(ciHalfWidth);
end

function M = fit_camk_model( ...
    CaMK,CBV,kernel_fun,p0,lb,ub,fs,options)

    padN = 5*fs;

    predictCBV = @(p) ...
        apply_kernel(CaMK,kernel_fun(p),padN);

    objective = @(p) ...
        sum((CBV-predictCBV(p)).^2,'omitnan');

    M.p_fit = fmincon( ...
        objective,p0,[],[],[],[],lb,ub,[],options);

    M.kernel = kernel_fun(M.p_fit);
    M.predicted_CBV = predictCBV(M.p_fit);

    M.r = corr(CBV,M.predicted_CBV,'rows','complete');
    M.R2 = calculate_r2(CBV,M.predicted_CBV);
end

function T = test_camk_model( ...
    CaMK,CBV,p_fit,kernel_fun,fs)

    padN = 5*fs;

    T.predicted_CBV = apply_kernel( ...
        CaMK,kernel_fun(p_fit),padN);

    T.r = corr(CBV,T.predicted_CBV,'rows','complete');
    T.R2 = calculate_r2(CBV,T.predicted_CBV);
end

function fig = make_comparison_figure( ...
    W,P,COL,tk,plotWindow,sleepCategory)

    fig = figure( ...
        'Color','w', ...
        'Name',['Vehicle vs Prazosin: ' sleepCategory]);

    tlo = tiledlayout(fig,2,2, ...
        'Padding','compact', ...
        'TileSpacing','compact');

    sgtitle(tlo,sprintf( ...
        'Vehicle versus Prazosin: %s',sleepCategory));

    %% Panel 1: original signals
    ax1 = nexttile(tlo,1);
    hold(ax1,'on');

    yyaxis(ax1,'left')

    hWCaMK = plot_ci( ...
        W.t,W.CaMK,W.CaMK_CI95,COL.Water.CaMK);

    hPCaMK = plot_ci( ...
        P.t,P.CaMK,P.CaMK_CI95,COL.Prazosin.CaMK);

    ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
    ax1.YAxis(1).Color = COL.Water.CaMK;

    yyaxis(ax1,'right')

    hWCBV = plot_ci( ...
        W.t,W.CBV,W.CBV_CI95,COL.Water.CBV);

    hPCBV = plot_ci( ...
        P.t,P.CBV,P.CBV_CI95,COL.Prazosin.CBV);

    ylabel(ax1,'CBV \DeltaF/F (%)');
    ax1.YAxis(2).Color = COL.Water.CBV;

    xlabel(ax1,'Time (s)');
    xlim(ax1,plotWindow);
    title(ax1,'Original signals');

    lgd = legend(ax1, ...
        [hWCBV hPCBV hWCaMK hPCaMK], ...
        {'Vehicle CBV','Prazosin CBV', ...
         'Vehicle CaMKIIa','Prazosin CaMKIIa'}, ...
        'Location','southwest', ...
        'Box','off');

    lgd.ItemTokenSize = [12 8];
    format_axis(ax1);

    %% Panel 2: fitted kernels
    ax2 = nexttile(tlo,2);
    hold(ax2,'on');

    plot(ax2,tk,W.Model.kernel, ...
        'Color',COL.Water.CaMK,'LineWidth',2);

    plot(ax2,tk,P.Model.kernel, ...
        'Color',COL.Prazosin.CaMK,'LineWidth',2);

    xlabel(ax2,'Lag (s)');
    ylabel(ax2,'Kernel amplitude');
    title(ax2,'Fitted kernels');

    lgd = legend(ax2, ...
        {'Vehicle','Prazosin'}, ...
        'Location','northeast', ...
        'Box','off');

    lgd.ItemTokenSize = [12 8];
    format_axis(ax2);

    %% Panel 3: observed and predicted CBV
    ax3 = nexttile(tlo,3);
    hold(ax3,'on');

    plot(ax3,W.t,W.CBV, ...
        'Color',COL.Water.CBV,'LineWidth',2);

    plot(ax3,W.t,W.Model.predicted_CBV, ...
        'Color',COL.Water.CaMK,'LineWidth',2);

    plot(ax3,P.t,P.CBV, ...
        'Color',COL.Prazosin.CBV,'LineWidth',2);

    plot(ax3,P.t,P.Model.predicted_CBV, ...
        'Color',COL.Prazosin.CaMK,'LineWidth',2);

    xlim(ax3,plotWindow);
    xlabel(ax3,'Time (s)');
    ylabel(ax3,'CBV \DeltaF/F (%)');
    title(ax3,'Observed and predicted CBV');

    lgd = legend(ax3, ...
        {'Vehicle CBV','Vehicle pred', ...
         'Prazosin CBV','Prazosin pred'}, ...
        'Location','northeast', ...
        'Box','off');

    lgd.ItemTokenSize = [12 8];
    format_axis(ax3);

    %% Panel 4: fitting accuracy
    ax4 = nexttile(tlo,4);
    hold(ax4,'on');

    x = [1 2];

    plot(ax4,x,[W.Model.r P.Model.r], ...
        '-o','LineWidth',2);

    plot(ax4,x,[W.Model.R2 P.Model.R2], ...
        '-o','LineWidth',2);

    xlim(ax4,[0.7 2.3]);
    xticks(ax4,x);
    xticklabels(ax4,{'Vehicle','Prazosin'});

    ylabel(ax4,'Model accuracy');
    title(ax4,'Fitting performance');

    lgd = legend(ax4, ...
        {'r','R^2'}, ...
        'Location','best', ...
        'Box','off');

    lgd.ItemTokenSize = [12 8];
    format_axis(ax4);
end

function fig = make_vehicle_kernel_figure( ...
    Water,Prazosin,COL, ...
    WaterModel_on_Prazosin, ...
    tk,plotWindow,sleepCategory)

    fig = figure( ...
        'Color','w', ...
        'Name',['Vehicle kernel: ' sleepCategory]);

    tlo = tiledlayout(fig,2,2, ...
        'Padding','compact', ...
        'TileSpacing','compact');

    sgtitle(tlo,sprintf( ...
        'Vehicle-trained kernel: %s',sleepCategory));

    %% Panel 1: original signals
    ax1 = nexttile(tlo,1);
    hold(ax1,'on');

    yyaxis(ax1,'left')

    hWCaMK = plot_ci( ...
        Water.t,Water.CaMK, ...
        Water.CaMK_CI95,COL.Water.CaMK);

    hPCaMK = plot_ci( ...
        Prazosin.t,Prazosin.CaMK, ...
        Prazosin.CaMK_CI95,COL.Prazosin.CaMK);

    ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
    ax1.YAxis(1).Color = COL.Water.CaMK;

    yyaxis(ax1,'right')

    hWCBV = plot_ci( ...
        Water.t,Water.CBV, ...
        Water.CBV_CI95,COL.Water.CBV);

    hPCBV = plot_ci( ...
        Prazosin.t,Prazosin.CBV, ...
        Prazosin.CBV_CI95,COL.Prazosin.CBV);

    ylabel(ax1,'CBV \DeltaF/F (%)');
    ax1.YAxis(2).Color = COL.Water.CBV;

    xlabel(ax1,'Time (s)');
    xlim(ax1,plotWindow);
    title(ax1,'Original signals');

    lgd1 = legend(ax1, ...
        [hWCaMK hPCaMK hWCBV hPCBV], ...
        {'Vehicle CaMKIIa','Prazosin CaMKIIa', ...
         'Vehicle CBV','Prazosin CBV'}, ...
        'Location','northeast', ...
        'Box','off');

    lgd1.ItemTokenSize = [12 8];
    format_axis(ax1);

    %% Panel 2: Vehicle kernel only
    ax2 = nexttile(tlo,2);

    plot(ax2,tk,Water.Model.kernel, ...
        'Color',COL.Water.CaMK, ...
        'LineWidth',2);

    xlabel(ax2,'Lag (s)');
    ylabel(ax2,'Kernel amplitude');
    title(ax2,'Vehicle-trained kernel');

    format_axis(ax2);

    %% Panel 3: Vehicle model predictions
    ax3 = nexttile(tlo,3);
    hold(ax3,'on');

    hWObs = plot(ax3, ...
        Water.t,Water.CBV, ...
        'Color',COL.Water.CBV, ...
        'LineWidth',2);

    hWPred = plot(ax3, ...
        Water.t,Water.Model.predicted_CBV, ...
        'Color',COL.Water.CaMK, ...
        'LineWidth',2);

    hPObs = plot(ax3, ...
        Prazosin.t,Prazosin.CBV, ...
        'Color',COL.Prazosin.CBV, ...
        'LineWidth',2);

    hPPred = plot(ax3, ...
        Prazosin.t, ...
        WaterModel_on_Prazosin.predicted_CBV, ...
        'Color',COL.Prazosin.CaMK, ...
        'LineWidth',2);

    xlabel(ax3,'Time (s)');
    ylabel(ax3,'CBV \DeltaF/F (%)');
    xlim(ax3,plotWindow);
    title(ax3,'Vehicle model predictions');

    lgd3 = legend(ax3, ...
        [hWObs hWPred hPObs hPPred], ...
        {'Vehicle CBV','Vehicle pred', ...
         'Prazosin CBV','Prazosin pred'}, ...
        'Location','northeast', ...
        'Box','off');

    lgd3.ItemTokenSize = [12 8];
    format_axis(ax3);

    %% Panel 4: accuracy matrix
    ax4 = nexttile(tlo,4);

    accuracyMatrix = [ ...
        Water.Model.r,             Water.Model.R2
        WaterModel_on_Prazosin.r,  WaterModel_on_Prazosin.R2
        ];

    imagesc(ax4,accuracyMatrix);
    colorbar(ax4);

    xticks(ax4,1:2);
    xticklabels(ax4,{'r','R^2'});

    yticks(ax4,1:2);
    yticklabels(ax4, ...
        {'Vehicle fit','Prazosin test'});

    title(ax4,'Model accuracy');

    for rr = 1:size(accuracyMatrix,1)
        for cc = 1:size(accuracyMatrix,2)
            text(ax4,cc,rr, ...
                sprintf('%.2f',accuracyMatrix(rr,cc)), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'FontName','Arial', ...
                'FontSize',14, ...
                'FontWeight','bold', ...
                'Color','k');
        end
    end

    set(ax4, ...
        'FontName','Arial', ...
        'FontSize',14, ...
        'Box','off');

    axis(ax4,'square');
end

function y = apply_kernel(x,h,padN)

    x = x(:);

    padN = min(padN,numel(x)-1);

    xpad = [ ...
        flipud(x(1:padN)); ...
        x; ...
        flipud(x(end-padN+1:end)) ...
        ];

    ypad = filter(h,1,xpad);

    y = ypad(padN+1:padN+numel(x));
end

function R2 = calculate_r2(y,yhat)

    R2 = 1-sum((y-yhat).^2,'omitnan') / ...
        sum((y-mean(y,'omitnan')).^2,'omitnan');
end

function h = plot_ci(t,y,ci,color)

    hold on

    if ~isempty(ci)
        fill([t;flipud(t)], ...
            [y-ci;flipud(y+ci)], ...
            color, ...
            'FaceAlpha',0.18, ...
            'EdgeColor','none', ...
            'HandleVisibility','off');
    end

    h = plot(t,y,'-' ,'Color',color, ...
        'LineWidth',2);
end

function format_axis(ax)

    set(ax, ...
        'FontName','Arial', ...
        'FontSize',14, ...
        'Box','off');

    axis(ax,'square');
end

function print_model_results(name,M)

    fprintf('\n%s CaMKIIa-only model\n',name);
    fprintf('Amplitude: %.6f\n',M.p_fit(1));
    fprintf('Shape:     %.4f\n',M.p_fit(2));
    fprintf('Scale:     %.4f\n',M.p_fit(3));
    fprintf('Delay:     %.4f s\n',M.p_fit(4));
    fprintf('r:         %.4f\n',M.r);
    fprintf('R2:        %.4f\n',M.R2);
end

function save_figure(fig,fileBase)

    savefig(fig,[fileBase '.fig']);

    set(fig,'PaperPositionMode','auto');

    print(fig,[fileBase '.pdf'], ...
        '-dpdf','-fillpage');
end
