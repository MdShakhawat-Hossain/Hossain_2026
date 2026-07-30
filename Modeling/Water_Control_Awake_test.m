WaterAll   = load_condition('Prazosin_stim_PopulationMeanCI_All.mat', ...
                            cbvField, fs);

WaterAwake = load_condition('Prazosin_stim_PopulationMeanCI_Awake.mat', ...
                            cbvField, fs);

figure('Color','w');

%% CaMKIIa
subplot(2,2,1);
hold on;
plot(WaterAll.t,WaterAll.CaMK,'LineWidth',2);
plot(WaterAwake.t,WaterAwake.CaMK,'LineWidth',2);
xlim(plotWindow);
title('Water CaMKIIa');
legend('All','Awake','Box','off');
axis square;

%% CBV
subplot(2,2,2);
hold on;
plot(WaterAll.t,WaterAll.CBV,'LineWidth',2);
plot(WaterAwake.t,WaterAwake.CBV,'LineWidth',2);
xlim(plotWindow);
title('Water CBV');
legend('All','Awake','Box','off');
axis square;

%% Cross-correlation
maxLag = 5*fs;

[xcAll,lags] = xcorr( ...
    zscore(WaterAll.CaMK), ...
    zscore(WaterAll.CBV), ...
    maxLag,'coeff');

[xcAwake,~] = xcorr( ...
    zscore(WaterAwake.CaMK), ...
    zscore(WaterAwake.CBV), ...
    maxLag,'coeff');

subplot(2,2,3);
hold on;
plot(lags/fs,xcAll,'LineWidth',2);
plot(lags/fs,xcAwake,'LineWidth',2);
xline(0,'k:');
xlabel('Lag (s)');
ylabel('Correlation');
title('CaMKIIa-CBV cross-correlation');
legend('All','Awake','Box','off');
axis square;

%% Trial counts
subplot(2,2,4);
bar([size(WaterAll.CBV_raw,1), size(WaterAwake.CBV_raw,1)]);
xticklabels({'All','Awake'});
ylabel('CBV trials');
title('Number of accepted trials');
axis square;


function D = load_condition(fileName, cbvField, fs)

    if ~isfile(fileName)
        error('%s not found.', fileName);
    end

    S = load(fileName,'PopEventStats');
    panel = S.PopEventStats.panels.Contra;

    D.CaMK = panel.GFP_NE.mean(:);
    D.CaMK_CI95 = get_ci95(panel.GFP_NE, D.CaMK);

    D.CBV_raw = panel.CBV_NE.(cbvField);
    D.CBV = mean(D.CBV_raw,1,'omitnan')';

    N = sum(~isnan(D.CBV_raw),1);
    SEM = std(D.CBV_raw,0,1,'omitnan') ./ sqrt(max(N,1));
    tcrit = tinv(0.975,max(N-1,1));
    tcrit(N < 2) = NaN;
    D.CBV_CI95 = (tcrit .* SEM)';

    D.t = linspace(-15,15,numel(D.CBV))';
    D.fs = fs;
    D.fileName = fileName;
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

    yyaxis(ax1,'right')
    hCBV = plot_ci(D.t,D.CBV,D.CBV_CI95,C.CBV);
    ylabel(ax1,'CBV \DeltaF/F (%)');
    ax1.YAxis(2).Color = C.CBV;

    xlabel(ax1,'Time (s)');
    xlim(ax1,plotWindow);
    title(ax1,[conditionName ' original signals']);
    legend(ax1,[hCaMK hCBV],{'CaMKIIa','CBV'}, ...
        'Location','best','Box','off');
    format_axis(ax1);

    % Panel 2: kernel
    ax2 = nexttile(tlo,2);
    plot(ax2,tk,D.Model.kernel,'Color',C.CaMK,'LineWidth',2);
    xlabel(ax2,'Lag (s)');
    ylabel(ax2,'Kernel amplitude');
    title(ax2,[conditionName ' learned kernel']);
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
    legend(ax3,{'CBV','Predicted CBV'}, ...
        'Location','best','Box','off');
    uistack(hPred,'top');
    format_axis(ax3);

    % Panel 4: empty
    ax4 = nexttile(tlo,4);
    axis(ax4,'off');
end

function fig = make_comparison_figure(W, P, COL, tk, plotWindow)

    fig = figure('Color','w','Name','Water vs Prazosin comparison');
    tlo = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');

    % Panel 1: original signals overlay
    ax1 = nexttile(tlo,1);
    hold(ax1,'on');

    yyaxis(ax1,'left')
    hWCaMK = plot(ax1,W.t,W.CaMK,'Color',COL.Water.CaMK,'LineWidth',2);
    hPCaMK = plot(ax1,P.t,P.CaMK,'Color',COL.Prazosin.CaMK,'LineWidth',2);
    ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
    ax1.YAxis(1).Color = COL.Water.CaMK;

    yyaxis(ax1,'right')
    hWCBV = plot(ax1,W.t,W.CBV,'Color',COL.Water.CBV,'LineWidth',2);
    hPCBV = plot(ax1,P.t,P.CBV,'Color',COL.Prazosin.CBV,'LineWidth',2);
    ylabel(ax1,'CBV \DeltaF/F (%)');
    ax1.YAxis(2).Color = COL.Water.CBV;

    xlabel(ax1,'Time (s)');
    xlim(ax1,plotWindow);
    title(ax1,'Original signals');
    legend(ax1,[hWCaMK hPCaMK hWCBV hPCBV], ...
        {'Water CaMKIIa','Prazosin CaMKIIa', ...
         'Water CBV','Prazosin CBV'}, ...
        'Location','best','Box','off');
    format_axis(ax1);

    % Panel 2: kernels overlay
    ax2 = nexttile(tlo,2);
    hold(ax2,'on');
    plot(ax2,tk,W.Model.kernel,'Color',COL.Water.CaMK,'LineWidth',2);
    plot(ax2,tk,P.Model.kernel,'Color',COL.Prazosin.CaMK,'LineWidth',2);
    xlabel(ax2,'Lag (s)');
    ylabel(ax2,'Kernel amplitude');
    title(ax2,'Learned kernels');
    legend(ax2,{'Water','Prazosin'},'Location','best','Box','off');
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
    legend(ax3,{'Water CBV','Water prediction', ...
        'Prazosin CBV','Prazosin prediction'}, ...
        'Location','best','Box','off');
    format_axis(ax3);

    % Panel 4: model accuracy
    ax4 = nexttile(tlo,4);
    hold(ax4,'on');
    x = [1 2];
    plot(ax4,x,[W.Model.r P.Model.r],'-o','LineWidth',2);
    plot(ax4,x,[W.Model.R2 P.Model.R2],'-o','LineWidth',2);
    xlim(ax4,[0.7 2.3]);
    xticks(ax4,x);
    xticklabels(ax4,{'Water','Prazosin'});
    ylabel(ax4,'Model accuracy');
    title(ax4,'Training performance');
    legend(ax4,{'r','R^2'},'Location','best','Box','off');
    format_axis(ax4);
end

function fig = make_cross_test_figure(TrainD, trainName, TrainC, ...
    TestD, testName, TestC, TestResult, tk, plotWindow)

    fig = figure('Color','w','Name',[trainName ' tested on ' testName]);
    tlo = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');

    % Panel 1: training signals
    ax1 = nexttile(tlo,1);
    hold(ax1,'on');

    yyaxis(ax1,'left')
    hCaMK = plot_ci(TrainD.t,TrainD.CaMK,TrainD.CaMK_CI95,TrainC.CaMK);
    ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
    ax1.YAxis(1).Color = TrainC.CaMK;

    yyaxis(ax1,'right')
    hCBV = plot_ci(TrainD.t,TrainD.CBV,TrainD.CBV_CI95,TrainC.CBV);
    ylabel(ax1,'CBV \DeltaF/F (%)');
    ax1.YAxis(2).Color = TrainC.CBV;

    xlabel(ax1,'Time (s)');
    xlim(ax1,plotWindow);
    title(ax1,[trainName ' signals']);
    legend(ax1,[hCaMK hCBV],{'CaMKIIa','CBV'}, ...
        'Location','best','Box','off');
    format_axis(ax1);

    % Panel 2: trained kernel
    ax2 = nexttile(tlo,2);
    plot(ax2,tk,TrainD.Model.kernel,'Color',TrainC.CaMK,'LineWidth',2);
    xlabel(ax2,'Lag (s)');
    ylabel(ax2,'Kernel amplitude');
    title(ax2,[trainName ' kernel']);
    format_axis(ax2);

    % Panel 3: training fit
    ax3 = nexttile(tlo,3);
    hold(ax3,'on');
    plot_ci(TrainD.t,TrainD.CBV,TrainD.CBV_CI95,TrainC.CBV);
    plot(ax3,TrainD.t,TrainD.Model.predicted_CBV, ...
        'Color',TrainC.CaMK,'LineWidth',2);
    xlim(ax3,plotWindow);
    xlabel(ax3,'Time (s)');
    ylabel(ax3,'CBV \DeltaF/F (%)');
    title(ax3,sprintf('Training fit: r = %.2f, R^2 = %.2f', ...
        TrainD.Model.r,TrainD.Model.R2));
    legend(ax3,{'CBV','Predicted CBV'}, ...
        'Location','best','Box','off');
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
    legend(ax4,{'Observed CBV','Predicted CBV'}, ...
        'Location','best','Box','off');
    format_axis(ax4);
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
