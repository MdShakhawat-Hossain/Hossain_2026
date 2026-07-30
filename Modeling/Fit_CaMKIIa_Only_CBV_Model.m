%% ============================================================
% CaMKIIa-only model of stimulus-evoked CBV
%
% Input:
%   stim_PopulationMeanCI_All.mat
%
% Uses:
%   CaMKIIa = PopEventStats.panels.Contra.GFP_NE.mean
%   CBV     = PopEventStats.panels.Contra.CBV_NE.rawUsed
%% ============================================================

clear; clc; 
% close all

%% Settings
fs = 30;
kernel_len = 5;
cbvField = 'rawUsed';       % 'rawUsed' or 'raw'
plotWindow = [-5 15];
saveFigs = true;

COL.CaMK = [0.5300 0.3000 0.6200];
COL.CBV  = [0.6350 0.0780 0.1840];

%% Load data
fileName = 'Water_stim_PopulationMeanCI_Awake.mat';
load(fileName,'PopEventStats');

panel = PopEventStats.panels.Contra;

CaMK = panel.GFP_NE.mean(:);
CaMK_CI95 = get_ci95(panel.GFP_NE, CaMK);

CBV_raw = panel.CBV_NE.(cbvField);          % trials x time
CBV = mean(CBV_raw,1,'omitnan')';

N = sum(~isnan(CBV_raw),1);
SEM = std(CBV_raw,0,1,'omitnan') ./ sqrt(max(N,1));
tcrit = tinv(0.975,max(N-1,1));
tcrit(N < 2) = NaN;
CBV_CI95 = (tcrit .* SEM)';

t = linspace(-15,15,numel(CBV))';

%% CaMKIIa kernel model
% Parameters = [amplitude, shape, scale, delay]
tk = (0:1/fs:kernel_len)';
gamma_fun = @(x,a,b) (x.^(a-1).*exp(-x./b)) ./ (b.^a .* gamma(a));
kernel_fun = @(p) p(1) .* gamma_fun(max(tk-p(4),0),p(2),p(3));

p0 = [0.0025 3.6 0.18 0.02];
lb = [1e-5  2.2 0.10 0.00];
ub = [0.020 5.5 0.80 1.12];

padN = 5*fs;
predictCBV = @(p) apply_kernel(CaMK,kernel_fun(p),padN);
objective = @(p) sum((CBV - predictCBV(p)).^2,'omitnan');

options = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...
    'Display','iter', ...
    'MaxIterations',5000, ...
    'MaxFunctionEvaluations',2e5);

p_fit = fmincon(objective,p0,[],[],[],[],lb,ub,[],options);

kernel_CaMK = kernel_fun(p_fit);
predicted_CBV = predictCBV(p_fit);

%% Model accuracy
r = corr(CBV,predicted_CBV,'rows','complete');
R2 = 1 - sum((CBV-predicted_CBV).^2,'omitnan') / ...
         sum((CBV-mean(CBV,'omitnan')).^2,'omitnan');

fprintf('\nCaMKIIa-only model\n');
fprintf('Amplitude: %.6f\n',p_fit(1));
fprintf('Shape:     %.4f\n',p_fit(2));
fprintf('Scale:     %.4f\n',p_fit(3));
fprintf('Delay:     %.4f s\n',p_fit(4));
fprintf('r:         %.4f\n',r);
fprintf('R2:        %.4f\n',R2);

%% Combined 2x2 figure
fig1 = figure('Color','w','Name','CaMKIIa-only CBV model');
tlo = tiledlayout(fig1,2,2,'Padding','compact','TileSpacing','compact');

% Panel 1: Original CaMKIIa and CBV signals
ax1 = nexttile(tlo,1);
hold(ax1,'on');

yyaxis(ax1,'left')
plot_ci(t,CaMK,CaMK_CI95,COL.CaMK);
ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
ax1.YAxis(1).Color = COL.CaMK;
ylim([-1.5 1.5])

yyaxis(ax1,'right')
plot_ci(t,CBV,CBV_CI95,COL.CBV);
ylabel(ax1,'CBV \DeltaF/F (%)');
ax1.YAxis(2).Color = COL.CBV;
ylim([-1.5 1.5])

xlabel(ax1,'Time (s)');
xlim(ax1,plotWindow);
title(ax1,'Original signals');
legend(ax1,{'CaMKIIa','CBV'},'Location','best','Box','off');
set(ax1,'FontName','Arial','FontSize',14,'Box','off');
axis square

% Panel 2: Learned CaMKIIa kernel
ax3 = nexttile(tlo,2);
plot(ax3,tk,kernel_CaMK,'Color',COL.CaMK,'LineWidth',2);
xlabel(ax3,'Lag (s)');
ylabel(ax3,'Kernel amplitude');
title(ax3,'Learned CaMKIIa kernel');
set(ax3,'FontName','Arial','FontSize',14,'Box','off');
axis square

% Panel 3: Observed and predicted CBV
ax2 = nexttile(tlo,3);
hold(ax2,'on');
fill(ax2,[t;flipud(t)], ...
     [CBV-CBV_CI95;flipud(CBV+CBV_CI95)], ...
     COL.CBV,'FaceAlpha',0.18,'EdgeColor','none', ...
     'HandleVisibility','off');
plot(ax2,t,CBV,'Color',COL.CBV,'LineWidth',2);
plot(ax2,t,predicted_CBV,'Color',COL.CaMK,'LineWidth',2);
xlim(ax2,plotWindow);
xlabel(ax2,'Time (s)');
ylabel(ax2,'CBV \DeltaF/F (%)');
title(ax2,sprintf('Model fit: r = %.2f, R^2 = %.2f',r,R2));
legend(ax2,{'CBV','Predicted CBV'},'Location','best','Box','off');
set(ax2,'FontName','Arial','FontSize',14,'Box','off');
ylim([-1.5 1.5])
axis square


% Panel 4: empty
ax4 = nexttile(tlo,4);
axis(ax4,'off');
set(fig1,'PaperPositionMode','auto');
print(fig1,'CaMKIIa_Only_CBV_Model_2x2.pdf','-dpdf','-fillpage');
%% Save results
ModelResults.p_fit = p_fit;
ModelResults.parameterNames = {'Amplitude','Shape','Scale','Delay'};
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
ModelResults.fs = fs;

save('CaMKIIa_Only_CBV_Model_Results.mat','ModelResults','-v7.3');

if saveFigs
    savefig(fig1,'CaMKIIa_Only_CBV_Model_2x2.fig');
end

%% Local functions
function y = apply_kernel(x,h,padN)
    x = x(:);
    xpad = [flipud(x(1:padN)); x; flipud(x(end-padN+1:end))];
    ypad = filter(h,1,xpad);
    y = ypad(padN+1:padN+numel(x));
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

function plot_ci(t,y,ci,color)
    hold on
    if ~isempty(ci)
        fill([t;flipud(t)], [y-ci;flipud(y+ci)], color, ...
            'FaceAlpha',0.18,'EdgeColor','none','HandleVisibility','off');
    end
    plot(t,y,'Color',color,'LineWidth',2);
end
