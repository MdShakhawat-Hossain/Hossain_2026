%% ============================================================
% Compare CaMKIIa-only CBV models between two SelectedData batches
%
% Files:
%   Water_SelectedStimData.mat
%   Prazosin_SelectedStimData.mat
%
% Each file must contain SelectedData created by:
%   Select_StimSide_KeepBothSeparate
%
% Models:
%   1) Fit the Vehicle/Water batch
%   2) Fit the Prazosin batch
%   3) Test the Vehicle-fitted kernel on Prazosin
%   4) Test the Prazosin-fitted kernel on Vehicle
%% ============================================================

clear; clc; close all

%% Settings
fs = 30;
kernel_len = 5;
plotWindow = [-5 15];
saveFigs = true;

fileWater    = 'Water_SelectedStimData.mat';
filePrazosin = 'Prazosin_SelectedStimData.mat';

% Separate signal colors
COL.Water.CaMK    = [0.5300 0.3000 0.6200];
COL.Water.CBV     = [0.6350 0.0780 0.1840];
COL.Prazosin.CaMK = [0.0000 0.4470 0.7410];
COL.Prazosin.CBV  = [0.8500 0.3250 0.0980];

%% Load both conditions
Water = load_selected_condition(fileWater, fs);
Prazosin = load_selected_condition(filePrazosin, fs);

%% Kernel model settings
tk = (0:1/fs:kernel_len)';
gamma_fun = @(x,a,b) (x.^(a-1).*exp(-x./b)) ./ (b.^a .* gamma(a));
kernel_fun = @(p) p(1) .* gamma_fun(max(tk-p(4),0),p(2),p(3));

p0 = [0.0025 3.6 0.18 0.02];
lb = [1e-5  2.2 0.10 0.00];
ub = [0.020 5.5 0.80 5];

options = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...
    'Display','iter', ...
    'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5);

%% Fit each condition separately
Water.Model = fit_camk_model(Water.CaMK, Water.CBV, kernel_fun, ...
    p0, lb, ub, fs, options);

Prazosin.Model = fit_camk_model(Prazosin.CaMK, Prazosin.CBV, kernel_fun, ...
    p0, lb, ub, fs, options);

%% Cross-condition tests
WaterModel_on_Prazosin = test_camk_model( ...
    Prazosin.CaMK, Prazosin.CBV, Water.Model.p_fit, kernel_fun, fs);

PrazosinModel_on_Water = test_camk_model( ...
    Water.CaMK, Water.CBV, Prazosin.Model.p_fit, kernel_fun, fs);

%% Print results
print_model_results('Vehicle', Water.Model);
print_model_results('Prazosin', Prazosin.Model);

fprintf('\nVehicle-fitted model tested on Prazosin\n');
fprintf('r:  %.4f\n', WaterModel_on_Prazosin.r);
fprintf('R2: %.4f\n', WaterModel_on_Prazosin.R2);

fprintf('\nPrazosin-fitted model tested on Vehicle\n');
fprintf('r:  %.4f\n', PrazosinModel_on_Water.r);
fprintf('R2: %.4f\n', PrazosinModel_on_Water.R2);

%% Figure 1: Vehicle model
figWater = make_condition_figure( ...
    Water, 'Vehicle', COL.Water, tk, plotWindow);

%% Figure 2: Prazosin model
figPrazosin = make_condition_figure( ...
    Prazosin, 'Prazosin', COL.Prazosin, tk, plotWindow);

%% Figure 3: Water vs Prazosin overlay
figCompare = make_comparison_figure( ...
    Water, Prazosin, COL, tk, plotWindow);

%% Figure 4: Water-fitted model tested on Prazosin
figWaterTest = make_cross_test_figure( ...
    Water, 'Vehicle fitting', COL.Water, ...
    Prazosin, 'Prazosin test', COL.Prazosin, ...
    WaterModel_on_Prazosin, tk, plotWindow);

%% Figure 5: Prazosin-fitted model tested on Water
figPrazosinTest = make_cross_test_figure( ...
    Prazosin, 'Prazosin fitting', COL.Prazosin, ...
    Water, 'Vehicle test', COL.Water, ...
    PrazosinModel_on_Water, tk, plotWindow);

%% Figure 6: Fitting and cross-condition test comparison
figFitTestCompare = make_fit_test_comparison_figure( ...
    Water, Prazosin, COL, ...
    WaterModel_on_Prazosin, ...
    PrazosinModel_on_Water, ...
    plotWindow);

%% Figure 7: Vehicle-kernel model comparison
figVehicleKernel = make_vehicle_kernel_figure( ...
    Water, Prazosin, COL, ...
    WaterModel_on_Prazosin, ...
    tk, plotWindow);

%% Save results
ModelResults.Water = Water;
ModelResults.Prazosin = Prazosin;
ModelResults.WaterModel_on_Prazosin = WaterModel_on_Prazosin;
ModelResults.PrazosinModel_on_Water = PrazosinModel_on_Water;
ModelResults.fs = fs;
ModelResults.kernelTime = tk;

save('CaMKIIa_CBV_SelectedData_Vehicle_vs_Prazosin_Results.mat', ...
    'ModelResults','-v7.3');

%% Save figures
if saveFigs
    save_figure(figWater, ...
        'SelectedData_CaMKIIa_CBV_Vehicle_Model_2x2');
    save_figure(figPrazosin, ...
        'SelectedData_CaMKIIa_CBV_Prazosin_Model_2x2');
    save_figure(figCompare, ...
        'SelectedData_CaMKIIa_CBV_Vehicle_vs_Prazosin_Comparison_2x2');
    save_figure(figWaterTest, ...
        'SelectedData_Vehicle_Model_Tested_on_Prazosin_2x2');
    save_figure(figPrazosinTest, ...
        'SelectedData_Prazosin_Model_Tested_on_Vehicle_2x2');
    save_figure(figFitTestCompare, ...
        'SelectedData_Vehicle_vs_Prazosin_Fitting_and_Test_Comparison_2x2');
    save_figure(figVehicleKernel, ...
        'SelectedData_Vehicle_Kernel_Vehicle_vs_Prazosin_Comparison_2x2');
end

%% ============================================================
% Local functions
%% ============================================================

function D = load_selected_condition(fileName, fs)

    if ~isfile(fileName)
        error('%s not found.',fileName);
    end

    S = load(fileName,'SelectedData');
    if ~isfield(S,'SelectedData')
        error('%s does not contain SelectedData.',fileName);
    end

    SD = S.SelectedData;
    if ~isfield(SD,'Population') || ...
            ~isfield(SD.Population,'GFP') || ...
            ~isfield(SD.Population,'CBV')
        error('%s is missing SelectedData.Population.GFP or CBV.',fileName);
    end

    G = SD.Population.GFP;
    C = SD.Population.CBV;

    if ~isfield(G,'entryMeans') || isempty(G.entryMeans)
        error('%s has no GFP entryMeans.',fileName);
    end
    if ~isfield(C,'entryMeans') || isempty(C.entryMeans)
        error('%s has no CBV entryMeans.',fileName);
    end

    GFP_entries = double(G.entryMeans);
    CBV_entries = double(C.entryMeans);

    nEntries = min(size(GFP_entries,1),size(CBV_entries,1));
    nSamples = min([size(GFP_entries,2),size(CBV_entries,2), ...
        numel(G.timeVector),numel(C.timeVector)]);

    GFP_entries = GFP_entries(1:nEntries,1:nSamples);
    CBV_entries = CBV_entries(1:nEntries,1:nSamples);

    valid = any(isfinite(GFP_entries),2) & any(isfinite(CBV_entries),2);
    GFP_entries = GFP_entries(valid,:);
    CBV_entries = CBV_entries(valid,:);

    if isempty(GFP_entries)
        error('%s contains no valid paired GFP/CBV entries.',fileName);
    end

    D.CaMK_entries = GFP_entries;
    D.CBV_entries = CBV_entries;

    D.CaMK = mean(GFP_entries,1,'omitnan')';
    D.CBV = mean(CBV_entries,1,'omitnan')';

    D.CaMK_CI95 = calculate_ci95_halfwidth(GFP_entries);
    D.CBV_CI95 = calculate_ci95_halfwidth(CBV_entries);

    D.t = G.timeVector(1:nSamples);
    D.t = D.t(:);
    D.fs = fs;
    D.fileName = fileName;
    D.nEntries = size(GFP_entries,1);

    if isfield(G,'mouseIDs') && numel(G.mouseIDs) >= nEntries
        mouseIDs = G.mouseIDs(1:nEntries);
        mouseIDs = mouseIDs(valid);
        D.mouseIDs = mouseIDs;
        D.nAnimals = numel(unique(mouseIDs));
    elseif isfield(SD,'SelectionTable') && ...
            ismember('animalID',SD.SelectionTable.Properties.VariableNames)
        D.mouseIDs = SD.SelectionTable.animalID;
        D.nAnimals = numel(unique(D.mouseIDs));
    else
        D.mouseIDs = {};
        D.nAnimals = NaN;
    end

    if isfield(G,'entryIDs') && numel(G.entryIDs) >= nEntries
        entryIDs = G.entryIDs(1:nEntries);
        D.entryIDs = entryIDs(valid);
    else
        D.entryIDs = {};
    end

    fprintf('\nLoaded %s\n',fileName);
    fprintf('Selected entries: %d\n',D.nEntries);
    if isfinite(D.nAnimals)
        fprintf('Unique mice:      %d\n',D.nAnimals);
    end
end

function M = fit_camk_model(CaMK, CBV, kernel_fun, p0, lb, ub, fs, options)

    padN = 5*fs;
    predictCBV = @(p) apply_kernel(CaMK,kernel_fun(p),padN);
    objective = @(p) sum((CBV-predictCBV(p)).^2,'omitnan');

    M.p_fit = fmincon(objective,p0,[],[],[],[],lb,ub,[],options);
    M.kernel = kernel_fun(M.p_fit);
    M.predicted_CBV = predictCBV(M.p_fit);

    M.r = corr(CBV,M.predicted_CBV,'rows','complete');
    M.R2 = calculate_r2(CBV,M.predicted_CBV);
end

function T = test_camk_model(CaMK, CBV, p_fit, kernel_fun, fs)

    padN = 5*fs;
    T.predicted_CBV = apply_kernel(CaMK,kernel_fun(p_fit),padN);
    T.r = corr(CBV,T.predicted_CBV,'rows','complete');
    T.R2 = calculate_r2(CBV,T.predicted_CBV);
end

function fig = make_condition_figure(D, conditionName, C, tk, plotWindow)

    fig = figure('Color','w','Name',[conditionName ' CaMKIIa CBV model']);
    tlo = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');

    % Panel 1: original signals
    ax1 = nexttile(tlo,1);
    hold(ax1,'on');

    yyaxis(ax1,'left')
    hCaMK = plot_ci(D.t,D.CaMK,D.CaMK_CI95,C.CaMK);
    ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
    ax1.YAxis(1).Color = C.CaMK;
    ylim([-2 1.5])

    yyaxis(ax1,'right')
    hCBV = plot_ci(D.t,D.CBV,D.CBV_CI95,C.CBV);
    ylabel(ax1,'CBV \DeltaF/F (%)');
    ax1.YAxis(2).Color = C.CBV;
    ylim([-2 1.5])

    xlabel(ax1,'Time (s)');
    xlim(ax1,plotWindow);
    title(ax1,[conditionName ' original signals']);
    lgd = legend(ax1,[hCaMK hCBV],{'CaMKIIa','CBV'}, ...
        'Location','northeast','Box','off');
    lgd.ItemTokenSize = [12 8];
    format_axis(ax1);

    % Panel 2: kernel
    ax2 = nexttile(tlo,2);
    plot(ax2,tk,D.Model.kernel,'Color',C.CaMK,'LineWidth',2);
    xlabel(ax2,'Lag (s)');
    ylabel(ax2,'Kernel amplitude');
    title(ax2,[conditionName ' Fitted kernel']);
    format_axis(ax2);

    % Panel 3: observed and predicted CBV
    ax3 = nexttile(tlo,3);
    hold(ax3,'on');
    plot_ci(D.t,D.CBV,D.CBV_CI95,C.CBV);
    hPred = plot(ax3,D.t,D.Model.predicted_CBV, ...
        'Color',C.CaMK,'LineWidth',2);
    xlim(ax3,plotWindow);
    xlabel(ax3,'Time (s)');
    ylabel(ax3,'CBV \DeltaF/F (%)');
    title(ax3,sprintf('%s fit: r = %.2f, R^2 = %.2f', ...
        conditionName,D.Model.r,D.Model.R2));
    lgd = legend(ax3,{'CBV','Pred CBV'}, ...
        'Location','northeast','Box','off');
    lgd.ItemTokenSize = [12 8];
    uistack(hPred,'top');
    format_axis(ax3);

    % Panel 4: empty
    ax4 = nexttile(tlo,4);
    axis(ax4,'off');
end

function fig = make_comparison_figure(W, P, COL, tk, plotWindow)

    fig = figure('Color','w','Name','Vehicle vs Prazosin comparison');
    tlo = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');

    % Panel 1: original signals overlay
    ax1 = nexttile(tlo,1);
    hold(ax1,'on');

    yyaxis(ax1,'left')
    hWCaMK = plot(ax1,W.t,W.CaMK,'-','Color',COL.Water.CaMK,'LineWidth',2);
    hPCaMK = plot(ax1,P.t,P.CaMK,'-','Color',COL.Prazosin.CaMK,'LineWidth',2);
    ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
    ax1.YAxis(1).Color = COL.Water.CaMK;
    ylim([-2 1.5])

    yyaxis(ax1,'right')
    hWCBV = plot(ax1,W.t,W.CBV,'-','Color',COL.Water.CBV,'LineWidth',2);
    hPCBV = plot(ax1,P.t,P.CBV,'-','Color',COL.Prazosin.CBV,'LineWidth',2);
    ylabel(ax1,'CBV \DeltaF/F (%)');
    ax1.YAxis(2).Color = COL.Water.CBV;
    ylim([-2 1.5])

    xlabel(ax1,'Time (s)');
    xlim(ax1,plotWindow);
    title(ax1,'Original signals');
    lgd = legend(ax1,[hWCBV hPCBV hWCaMK hPCaMK ], ...
        {'Vehicle CBV','Prazosin CBV', ...
         'Vehicle CaMKIIa','Prazosin CaMKIIa'}, ...
        'Location','southwest','Box','off');
    lgd.ItemTokenSize = [12 8];
    format_axis(ax1);

    % Panel 2: kernels overlay
    ax2 = nexttile(tlo,2);
    hold(ax2,'on');
    plot(ax2,tk,W.Model.kernel,'Color',COL.Water.CaMK,'LineWidth',2);
    plot(ax2,tk,P.Model.kernel,'Color',COL.Prazosin.CaMK,'LineWidth',2);
    xlabel(ax2,'Lag (s)');
    ylabel(ax2,'Kernel amplitude');
    title(ax2,'Fitted kernels');
    lgd = legend(ax2,{'Vehicle','Prazosin'},'Location','northeast','Box','off');
    lgd.ItemTokenSize = [12 8];
    format_axis(ax2);

    % Panel 3: observed and predicted CBV overlay
    ax3 = nexttile(tlo,3);
    hold(ax3,'on');
    plot(ax3,W.t,W.CBV,'Color',COL.Water.CBV,'LineWidth',2);
    plot(ax3,W.t,W.Model.predicted_CBV, ...
        'Color',COL.Water.CaMK,'LineWidth',2);
    plot(ax3,P.t,P.CBV,'Color',COL.Prazosin.CBV,'LineWidth',2);
    plot(ax3,P.t,P.Model.predicted_CBV, ...
        'Color',COL.Prazosin.CaMK,'LineWidth',2);
    xlim(ax3,plotWindow);
    xlabel(ax3,'Time (s)');
    ylabel(ax3,'CBV \DeltaF/F (%)');
    title(ax3,'Observed and predicted CBV');
    lgd = legend(ax3,{'Vehicle CBV','Vehicle pred', ...
        'Prazosin CBV','Prazosin pred'}, ...
        'Location','northeast','Box','off');
    lgd.ItemTokenSize = [12 8];
    format_axis(ax3);

    % Panel 4: model accuracy
    ax4 = nexttile(tlo,4);
    hold(ax4,'on');
    x = [1 2];
    plot(ax4,x,[W.Model.r P.Model.r],'-o','LineWidth',2);
    plot(ax4,x,[W.Model.R2 P.Model.R2],'-o','LineWidth',2);
    xlim(ax4,[0.7 2.3]);
    xticks(ax4,x);
    xticklabels(ax4,{'Vehicle','Prazosin'});
    ylabel(ax4,'Model accuracy');
    title(ax4,'fitting performance');
    lgd = legend(ax4,{'r','R^2'},'Location','best','Box','off');
    lgd.ItemTokenSize = [12 8];
    format_axis(ax4);
end

function fig = make_cross_test_figure(TrainD, trainName, TrainC, ...
    TestD, testName, TestC, TestResult, tk, plotWindow)

    fig = figure('Color','w','Name',[trainName ' tested on ' testName]);
    tlo = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');

    % Panel 1: fitting signals
    ax1 = nexttile(tlo,1);
    hold(ax1,'on');

    yyaxis(ax1,'left')
    hCaMK = plot_ci(TrainD.t,TrainD.CaMK,TrainD.CaMK_CI95,TrainC.CaMK);
    ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
    ax1.YAxis(1).Color = TrainC.CaMK;
    ylim([-2 1.5])

    yyaxis(ax1,'right')
    hCBV = plot_ci(TrainD.t,TrainD.CBV,TrainD.CBV_CI95,TrainC.CBV);
    ylabel(ax1,'CBV \DeltaF/F (%)');
    ax1.YAxis(2).Color = TrainC.CBV;
    ylim([-2 1.5])

    xlabel(ax1,'Time (s)');
    xlim(ax1,plotWindow);
    title(ax1,[trainName ' signals']);
    lgd = legend(ax1,[hCaMK hCBV],{'CaMKIIa','CBV'}, ...
        'Location','northeast','Box','off');
    lgd.ItemTokenSize = [12 8];
    format_axis(ax1);

    % Panel 2: fitted kernel
    ax2 = nexttile(tlo,2);
    plot(ax2,tk,TrainD.Model.kernel,'Color',TrainC.CaMK,'LineWidth',2);
    xlabel(ax2,'Lag (s)');
    ylabel(ax2,'Kernel amplitude');
    title(ax2,[trainName ' kernel']);
    format_axis(ax2);

    % Panel 3: fitting fit
    ax3 = nexttile(tlo,3);
    hold(ax3,'on');
    plot_ci(TrainD.t,TrainD.CBV,TrainD.CBV_CI95,TrainC.CBV);
    plot(ax3,TrainD.t,TrainD.Model.predicted_CBV, ...
        'Color',TrainC.CaMK,'LineWidth',2);
    xlim(ax3,plotWindow);
    xlabel(ax3,'Time (s)');
    ylabel(ax3,'CBV \DeltaF/F (%)');
    title(ax3,sprintf('fitting fit: r = %.2f, R^2 = %.2f', ...
        TrainD.Model.r,TrainD.Model.R2));
    lgd = legend(ax3,{'CBV','Pred CBV'}, ...
        'Location','northeast','Box','off');
    lgd.ItemTokenSize = [12 8];
    format_axis(ax3);

    % Panel 4: cross-condition test
    ax4 = nexttile(tlo,4);
    hold(ax4,'on');
    plot_ci(TestD.t,TestD.CBV,TestD.CBV_CI95,TestC.CBV);
    plot(ax4,TestD.t,TestResult.predicted_CBV, ...
        'Color',TrainC.CaMK,'LineWidth',2);
    xlim(ax4,plotWindow);
    xlabel(ax4,'Time (s)');
    ylabel(ax4,'CBV \DeltaF/F (%)');
    title(ax4,sprintf('%s: r = %.2f, R^2 = %.2f', ...
        testName,TestResult.r,TestResult.R2));
    lgd = legend(ax4,{'CBV','Pred CBV'}, ...
        'Location','best','Box','off');
    lgd.ItemTokenSize = [12 8];
    format_axis(ax4);
end

function fig = make_fit_test_comparison_figure( ...
    Water, Prazosin, COL, ...
    WaterModel_on_Prazosin, ...
    PrazosinModel_on_Water, ...
    plotWindow)

    fig = figure( ...
        'Color','w', ...
        'Name','Fitting and cross-condition test comparison');

    tlo = tiledlayout(fig,2,2, ...
        'Padding','compact', ...
        'TileSpacing','compact');

    %% Panel 1: Water model fitted to Water
    ax1 = nexttile(tlo,1);
    hold(ax1,'on');

    hObs1 = plot_ci( ...
        Water.t, ...
        Water.CBV, ...
        Water.CBV_CI95, ...
        COL.Water.CBV);

    hPred1 = plot(ax1, ...
        Water.t, ...
        Water.Model.predicted_CBV, ...
        'Color',COL.Water.CaMK, ...
        'LineWidth',2);

    xlim(ax1,plotWindow);
    xlabel(ax1,'Time (s)');
    ylabel(ax1,'CBV \DeltaF/F (%)');

    title(ax1,sprintf( ...
        'Vehicle fit: r = %.2f, R^2 = %.2f', ...
        Water.Model.r,Water.Model.R2));

    lgd1 = legend(ax1,[hObs1 hPred1], ...
        {'Vehicle CBV','Vehicle pred'}, ...
        'Location','northeast','Box','off');
    lgd1.ItemTokenSize = [12 8];

    format_axis(ax1);

    %% Panel 2: Water model tested on Prazosin
    ax2 = nexttile(tlo,2);
    hold(ax2,'on');

    hObs2 = plot_ci( ...
        Prazosin.t, ...
        Prazosin.CBV, ...
        Prazosin.CBV_CI95, ...
        COL.Prazosin.CBV);

    hPred2 = plot(ax2, ...
        Prazosin.t, ...
        WaterModel_on_Prazosin.predicted_CBV, ...
        'Color',COL.Water.CaMK, ...
        'LineWidth',2);

    xlim(ax2,plotWindow);
    xlabel(ax2,'Time (s)');
    ylabel(ax2,'CBV \DeltaF/F (%)');

    title(ax2,sprintf( ...
        'Vehicle on Prazosin: r = %.2f, R^2 = %.2f', ...
        WaterModel_on_Prazosin.r, ...
        WaterModel_on_Prazosin.R2));

    lgd2 = legend(ax2,[hObs2 hPred2], ...
        {'Prazosin CBV','Vehicle pred'}, ...
        'Location','northeast','Box','off');
    lgd2.ItemTokenSize = [12 8];

    format_axis(ax2);

    %% Panel 3: Prazosin model fitted to Prazosin
    ax3 = nexttile(tlo,3);
    hold(ax3,'on');

    hObs3 = plot_ci( ...
        Prazosin.t, ...
        Prazosin.CBV, ...
        Prazosin.CBV_CI95, ...
        COL.Prazosin.CBV);

    hPred3 = plot(ax3, ...
        Prazosin.t, ...
        Prazosin.Model.predicted_CBV, ...
        'Color',COL.Prazosin.CaMK, ...
        'LineWidth',2);

    xlim(ax3,plotWindow);
    xlabel(ax3,'Time (s)');
    ylabel(ax3,'CBV \DeltaF/F (%)');

    title(ax3,sprintf( ...
        'Prazosin fit: r = %.2f, R^2 = %.2f', ...
        Prazosin.Model.r,Prazosin.Model.R2));

    lgd3 = legend(ax3,[hObs3 hPred3], ...
        {'Prazosin CBV','Prazosin pred'}, ...
        'Location','northeast','Box','off');
    lgd3.ItemTokenSize = [12 8];

    format_axis(ax3);

    %% Panel 4: Prazosin model tested on Vehicle
    ax4 = nexttile(tlo,4);
    hold(ax4,'on');

    hObs4 = plot_ci( ...
        Water.t, ...
        Water.CBV, ...
        Water.CBV_CI95, ...
        COL.Water.CBV);

    hPred4 = plot(ax4, ...
        Water.t, ...
        PrazosinModel_on_Water.predicted_CBV, ...
        'Color',COL.Prazosin.CaMK, ...
        'LineWidth',2);

    xlim(ax4,plotWindow);
    xlabel(ax4,'Time (s)');
    ylabel(ax4,'CBV \DeltaF/F (%)');

    title(ax4,sprintf( ...
        'Prazosin on Vehicle: r = %.2f, R^2 = %.2f', ...
        PrazosinModel_on_Water.r, ...
        PrazosinModel_on_Water.R2));

    lgd4 = legend(ax4,[hObs4 hPred4], ...
        {'Vehicle CBV','Prazosin pred'}, ...
        'Location','northeast','Box','off');
    lgd4.ItemTokenSize = [12 8];

    format_axis(ax4);
end

function fig = make_vehicle_kernel_figure( ...
    Water, Prazosin, COL, ...
    WaterModel_on_Prazosin, ...
    tk, plotWindow)

    fig = figure( ...
        'Color','w', ...
        'Name','Water kernel: Water versus Prazosin');

    tlo = tiledlayout(fig,2,2, ...
        'Padding','compact', ...
        'TileSpacing','compact');

    %% Panel 1: Original signals from both conditions
    ax1 = nexttile(tlo,1);
    hold(ax1,'on');

    yyaxis(ax1,'left')

    hWCaMK = plot(ax1,Water.t,Water.CaMK, ...
        'LineStyle','-','Color',COL.Water.CaMK,'LineWidth',2);

    hPCaMK = plot(ax1,Prazosin.t,Prazosin.CaMK, ...
        'LineStyle','-','Color',COL.Prazosin.CaMK,'LineWidth',2);

    ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
    ax1.YAxis(1).Color = COL.Water.CaMK;

    yyaxis(ax1,'right')

    hWCBV = plot(ax1,Water.t,Water.CBV, ...
        'LineStyle','-','Color',COL.Water.CBV,'LineWidth',2);

    hPCBV = plot(ax1,Prazosin.t,Prazosin.CBV, ...
        'LineStyle','-','Color',COL.Prazosin.CBV,'LineWidth',2);

    ylabel(ax1,'CBV \DeltaF/F (%)');
    ax1.YAxis(2).Color = COL.Water.CBV;

    xlabel(ax1,'Time (s)');
    xlim(ax1,plotWindow);
    title(ax1,'Original signals');

    lgd1 = legend(ax1, ...
        [hWCaMK hPCaMK hWCBV hPCBV], ...
        {'Water CaMKIIa','Prazosin CaMKIIa', ...
         'Water CBV','Prazosin CBV'}, ...
        'Location','northeast','Box','off');

    lgd1.ItemTokenSize = [12 8];

    format_axis(ax1);

    %% Panel 2: Water kernel only
    ax2 = nexttile(tlo,2);

    plot(ax2,tk,Water.Model.kernel, ...
        'Color',COL.Water.CaMK, ...
        'LineWidth',2);

    xlabel(ax2,'Lag (s)');
    ylabel(ax2,'Kernel amplitude');
    title(ax2,'Water-trained kernel');

    format_axis(ax2);

    %% Panel 3: Water model predictions on both conditions
    ax3 = nexttile(tlo,3);
    hold(ax3,'on');

    hWObs = plot(ax3,Water.t,Water.CBV, ...
        'Color',COL.Water.CBV, ...
         'LineStyle','-','LineWidth',2);



    hPObs = plot(ax3,Prazosin.t,Prazosin.CBV, ...
        'Color',COL.Prazosin.CBV, ...
         'LineStyle','-','LineWidth',2);

        
    ylabel(ax3,'CBV \DeltaF/F (%)');
    xlim(ax3,plotWindow);

    yyaxis right

    hWPred = plot(ax3,Water.t,Water.Model.predicted_CBV, ...
        'Color',COL.Water.CaMK, ...
         'LineStyle','-','LineWidth',2);

    hPPred = plot(ax3,Prazosin.t, ...
        WaterModel_on_Prazosin.predicted_CBV, ...
        'Color',COL.Prazosin.CaMK, ...
         'LineStyle','-','LineWidth',2);

    xlabel(ax3,'Time (s)');

    ylabel(ax3,'CBV Predicted \DeltaF/F (%)');
    xlim(ax3,plotWindow);

    title(ax3,'Water model predictions');

    lgd3 = legend(ax3, ...
        [hWObs hWPred hPObs hPPred], ...
        {'Vehicle CBV','Vehicle pred', ...
         'Prazosin CBV','Prazosin pred'}, ...
        'Location','northeast','Box','off');

    lgd3.ItemTokenSize = [12 8];

    format_axis(ax3);

    %% Panel 4: Accuracy matrix
    ax4 = nexttile(tlo,4);

    accuracyMatrix = [
        Water.Model.r,              Water.Model.R2
        WaterModel_on_Prazosin.r,   WaterModel_on_Prazosin.R2
        ];

    imagesc(ax4,accuracyMatrix);
    colorbar(ax4);

    xticks(ax4,1:2);
    xticklabels(ax4,{'r','R^2'});

    yticks(ax4,1:2);
    yticklabels(ax4,{'Vehicle fit','Prazosin test'});

    title(ax4,'Model accuracy');

    % Add values inside cells
    for rr = 1:size(accuracyMatrix,1)
        for cc = 1:size(accuracyMatrix,2)

            value = accuracyMatrix(rr,cc);

            text(ax4,cc,rr,sprintf('%.2f',value), ...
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
    xpad = [flipud(x(1:padN)); x; flipud(x(end-padN+1:end))];
    ypad = filter(h,1,xpad);
    y = ypad(padN+1:padN+numel(x));
end

function R2 = calculate_r2(y,yhat)
    R2 = 1 - sum((y-yhat).^2,'omitnan') / ...
        sum((y-mean(y,'omitnan')).^2,'omitnan');
end

function ci = get_ci95(S,meanTrace)
    ci = [];

    if isfield(S,'CI95') && ~isempty(S.CI95)
        ci = S.CI95;
    elseif isfield(S,'ci95') && ~isempty(S.ci95)
        ci = S.ci95;
    end

    if isempty(ci)
        return
    end

    if size(ci,1) == 2
        ci = mean(abs(ci),1)';
    else
        ci = ci(:);
    end

    if numel(ci) ~= numel(meanTrace)
        ci = [];
    end
end

function h = plot_ci(t,y,ci,color)
    hold on

    if ~isempty(ci)
        fill([t;flipud(t)], ...
            [y-ci;flipud(y+ci)], ...
            color,'FaceAlpha',0.18, ...
            'EdgeColor','none', ...
            'HandleVisibility','off');
    end

    h = plot(t,y,'Color',color,'LineWidth',2);
end

function format_axis(ax)
    set(ax,'FontName','Arial','FontSize',14,'Box','off');
    axis(ax,'square');
end

function ci = calculate_ci95_halfwidth(X)
    n = sum(isfinite(X),1);
    sem = std(X,0,1,'omitnan') ./ sqrt(max(n,1));
    tcrit = nan(size(n));
    valid = n >= 2;
    tcrit(valid) = tinv(0.975,n(valid)-1);
    ci = (tcrit .* sem)';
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
    print(fig,[fileBase '.pdf'],'-dpdf','-fillpage');
end
