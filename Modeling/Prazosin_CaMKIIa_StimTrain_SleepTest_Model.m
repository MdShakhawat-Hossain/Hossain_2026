%% ============================================================
% Prazosin CaMKIIa-only model:
% Train on stimulus data and test on sleep transitions
%% ============================================================

clear; clc;
close all

%% Settings
fs = 30;
kernel_len = 5;
cbvField = 'rawUsed';
plotWindow = [-5 15];
sleepPlotWindow = [-30 30];
saveFigs = true;

stimFile  = 'Prazosin_stim_PopulationMeanCI_All.mat';
sleepFile = 'Prazosin_PopulationMeanCI_Transition.mat';

transitionList = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

COL.CaMK = [0.5300 0.3000 0.6200];
COL.CBV  = [0.6350 0.0780 0.1840];

%% Load stimulus training data
S = load(stimFile,'PopEventStats');
panel = S.PopEventStats.panels.Contra;

CaMK = panel.GFP_NE.mean(:);
CaMK_CI95 = get_ci95(panel.GFP_NE,CaMK);

CBV_raw = panel.CBV_NE.(cbvField);
CBV = mean(CBV_raw,1,'omitnan')';

N = sum(~isnan(CBV_raw),1);
SEM = std(CBV_raw,0,1,'omitnan') ./ sqrt(max(N,1));
tcrit = tinv(0.975,max(N-1,1));
tcrit(N < 2) = NaN;
CBV_CI95 = (tcrit .* SEM)';

t = linspace(-15,15,numel(CBV))';

%% Fit CaMKIIa kernel on stimulus data
tk = (0:1/fs:kernel_len)';

gamma_fun = @(x,a,b) ...
    (x.^(a-1).*exp(-x./b)) ./ (b.^a .* gamma(a));

kernel_fun = @(p) ...
    p(1) .* gamma_fun(max(tk-p(4),0),p(2),p(3));

p0 = [0.0025 3.6 0.18 0.02];
lb = [1e-5 2.2 0.10 0.00];
ub = [ 0.020 5.5 0.80 1.12];

padN = 5*fs;

predictCBV = @(p) ...
    apply_kernel(CaMK,kernel_fun(p),padN);

objective = @(p) ...
    sum((CBV-predictCBV(p)).^2,'omitnan');

options = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...
    'Display','iter', ...
    'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5);

p_fit = fmincon(objective,p0,[],[],[],[],lb,ub,[],options);

kernel_CaMK = kernel_fun(p_fit);
predicted_CBV = predictCBV(p_fit);

r = corr(CBV,predicted_CBV,'rows','complete');
R2 = calculate_r2(CBV,predicted_CBV);

fprintf('\nPrazosin CaMKIIa-only stimulus model\n');
fprintf('Amplitude: %.6f\n',p_fit(1));
fprintf('Shape:     %.4f\n',p_fit(2));
fprintf('Scale:     %.4f\n',p_fit(3));
fprintf('Delay:     %.4f s\n',p_fit(4));
fprintf('r:         %.4f\n',r);
fprintf('R2:        %.4f\n',R2);

%% Stimulus training figure
fig1 = figure('Color','w','Name','Prazosin CaMKIIa-only CBV model');
tlo = tiledlayout(fig1,2,2,'Padding','compact','TileSpacing','compact');

% Panel 1: original signals
ax1 = nexttile(tlo,1);
hold(ax1,'on');

yyaxis(ax1,'left')
hCaMK = plot_ci(t,CaMK,CaMK_CI95,COL.CaMK);
ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
ax1.YAxis(1).Color = COL.CaMK;

yyaxis(ax1,'right')
hCBV = plot_ci(t,CBV,CBV_CI95,COL.CBV);
ylabel(ax1,'CBV \DeltaF/F (%)');
ax1.YAxis(2).Color = COL.CBV;

xlabel(ax1,'Time (s)');
xlim(ax1,plotWindow);
title(ax1,'Original signals');
legend(ax1,[hCaMK hCBV],{'CaMKIIa','CBV'}, ...
    'Location','best','Box','off');
format_axis(ax1);

% Panel 2: kernel
ax2 = nexttile(tlo,2);
plot(ax2,tk,kernel_CaMK,'Color',COL.CaMK,'LineWidth',2);
xlabel(ax2,'Lag (s)');
ylabel(ax2,'Kernel amplitude');
title(ax2,'Learned CaMKIIa kernel');
format_axis(ax2);

% Panel 3: stimulus fit
ax3 = nexttile(tlo,3);
hold(ax3,'on');

hCBVfit = plot_ci(t,CBV,CBV_CI95,COL.CBV);
hPred = plot(ax3,t,predicted_CBV, ...
    'Color',COL.CaMK,'LineWidth',2);

xlim(ax3,plotWindow);
xlabel(ax3,'Time (s)');
ylabel(ax3,'CBV \DeltaF/F (%)');
title(ax3,sprintf('Stimulus fit: r = %.2f, R^2 = %.2f',r,R2));
legend(ax3,[hCBVfit hPred],{'CBV','Predicted CBV'}, ...
    'Location','best','Box','off');
format_axis(ax3);

% Panel 4: empty
ax4 = nexttile(tlo,4);
axis(ax4,'off');

%% Load Prazosin sleep-transition data
if ~isfile(sleepFile)
    error('%s not found.',sleepFile);
end

Ssleep = load(sleepFile,'PopTransitionStats');
PopTransitionStats = Ssleep.PopTransitionStats;

SleepResults = struct();

%% Sleep-test figure
fig2 = figure('Color','w','Name','Prazosin sleep transition test');
tloSleep = tiledlayout(fig2,2,2, ...
    'Padding','compact','TileSpacing','compact');

for ii = 1:numel(transitionList)

    tr = transitionList{ii};
    D = PopTransitionStats.transitions.(tr);

    sleepCaMK = D.GFP_NE.mean(:);
    sleepCaMK_CI95 = get_ci95(D.GFP_NE,sleepCaMK);

    sleepCBV_raw = D.CBV.(cbvField);
    sleepCBV = mean(sleepCBV_raw,1,'omitnan')';

    nSleep = sum(~isnan(sleepCBV_raw),1);
    sleepSEM = std(sleepCBV_raw,0,1,'omitnan') ./ sqrt(max(nSleep,1));
    sleepTcrit = tinv(0.975,max(nSleep-1,1));
    sleepTcrit(nSleep < 2) = NaN;
    sleepCBV_CI95 = (sleepTcrit .* sleepSEM)';

    if isfield(PopTransitionStats,'time') && ...
            ~isempty(PopTransitionStats.time)
        sleepTime = PopTransitionStats.time(:);
    else
        sleepTime = linspace(-30,30,numel(sleepCBV))';
    end

    sleepPredictedCBV = ...
        apply_kernel(sleepCaMK,kernel_CaMK,padN);

    sleepR = corr(sleepCBV,sleepPredictedCBV, ...
        'rows','complete');

    sleepR2 = calculate_r2( ...
        sleepCBV,sleepPredictedCBV);

    fprintf('\n%s\n',tr);
    fprintf('r:  %.4f\n',sleepR);
    fprintf('R2: %.4f\n',sleepR2);

    SleepResults.(tr).time = sleepTime;
    SleepResults.(tr).CaMKIIa = sleepCaMK;
    SleepResults.(tr).CaMKIIa_CI95 = sleepCaMK_CI95;
    SleepResults.(tr).CBV = sleepCBV;
    SleepResults.(tr).CBV_CI95 = sleepCBV_CI95;
    SleepResults.(tr).CBV_raw = sleepCBV_raw;
    SleepResults.(tr).predicted_CBV = sleepPredictedCBV;
    SleepResults.(tr).r = sleepR;
    SleepResults.(tr).R2 = sleepR2;

    ax = nexttile(tloSleep,ii);
    hold(ax,'on');

    hObs = plot_ci( ...
        sleepTime,sleepCBV,sleepCBV_CI95,COL.CBV);

    hSleepPred = plot(ax,sleepTime,sleepPredictedCBV, ...
        'Color',COL.CaMK,'LineWidth',2);

    xlim(ax,sleepPlotWindow);
    xlabel(ax,'Time (s)');
    ylabel(ax,'CBV \DeltaF/F (%)');
    title(ax,sprintf('%s: r = %.2f, R^2 = %.2f', ...
        tr,sleepR,sleepR2),'Interpreter','none');

    legend(ax,[hObs hSleepPred], ...
        {'CBV','Predicted CBV'}, ...
        'Location','best','Box','off');

    format_axis(ax);
end

%% Save results
ModelResults.p_fit = p_fit;
ModelResults.parameterNames = ...
    {'Amplitude','Shape','Scale','Delay'};

ModelResults.kernel = kernel_CaMK;
ModelResults.kernelTime = tk;
ModelResults.predicted_CBV = predicted_CBV;
ModelResults.r = r;
ModelResults.R2 = R2;

ModelResults.training.time = t;
ModelResults.training.CaMKIIa = CaMK;
ModelResults.training.CaMKIIa_CI95 = CaMK_CI95;
ModelResults.training.CBV = CBV;
ModelResults.training.CBV_CI95 = CBV_CI95;
ModelResults.training.CBV_raw = CBV_raw;

ModelResults.sleep = SleepResults;
ModelResults.fs = fs;
ModelResults.stimFile = stimFile;
ModelResults.sleepFile = sleepFile;

save('Prazosin_CaMKIIa_StimTrain_SleepTest_Results.mat', ...
    'ModelResults','-v7.3');

%% Save figures
if saveFigs
    savefig(fig1,'Prazosin_CaMKIIa_Stim_Model_2x2.fig');
    set(fig1,'PaperPositionMode','auto');
    print(fig1,'Prazosin_CaMKIIa_Stim_Model_2x2.pdf', ...
        '-dpdf','-fillpage');

    savefig(fig2,'Prazosin_CaMKIIa_Sleep_Test_2x2.fig');
    set(fig2,'PaperPositionMode','auto');
    print(fig2,'Prazosin_CaMKIIa_Sleep_Test_2x2.pdf', ...
        '-dpdf','-fillpage');
end

%% Local functions
function y = apply_kernel(x,h,padN)
    x = x(:);
    padN = min(padN,numel(x)-1);

    xpad = [flipud(x(1:padN)); ...
            x; ...
            flipud(x(end-padN+1:end))];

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
            color, ...
            'FaceAlpha',0.18, ...
            'EdgeColor','none', ...
            'HandleVisibility','off');
    end

    h = plot(t,y,'Color',color,'LineWidth',2);
end

function format_axis(ax)
    set(ax,'FontName','Arial', ...
        'FontSize',14, ...
        'Box','off');
    axis(ax,'square');
end
