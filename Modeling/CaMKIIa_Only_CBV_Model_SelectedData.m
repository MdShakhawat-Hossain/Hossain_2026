%% ============================================================
% CaMKIIa-only model of stimulus-evoked CBV
%
% Input:
%   SelectedStimData.mat
%
% Created by:
%   Select_StimSide_KeepBothSeparate
%
% Uses selected side entries as separate population observations:
%   CaMKIIa = SelectedData.Population.GFP.entryMeans
%   CBV     = SelectedData.Population.CBV.entryMeans
%
% If both sides were selected for one mouse, LPadSol and RPadSol remain
% separate rows in entryMeans and therefore separate population entries.
%% ============================================================

clear; clc;
% close all

%% Settings
fileName = 'SelectedStimData.mat';
fs = 30;
kernel_len = 5;
plotWindow = [-5 15];
saveFigs = true;

COL.CaMK = [0.5300 0.3000 0.6200];
COL.CBV  = [0.6350 0.0780 0.1840];

%% Load selected population data
S = load(fileName,'SelectedData');
if ~isfield(S,'SelectedData')
    error('The selected file does not contain SelectedData.');
end
SelectedData = S.SelectedData;

if ~isfield(SelectedData,'Population') || ...
        ~isfield(SelectedData.Population,'GFP') || ...
        ~isfield(SelectedData.Population,'CBV')
    error('SelectedData.Population.GFP or CBV is missing.');
end

GFPpop = SelectedData.Population.GFP;
CBVpop = SelectedData.Population.CBV;

if ~isfield(GFPpop,'entryMeans') || isempty(GFPpop.entryMeans)
    error('SelectedData.Population.GFP.entryMeans is empty.');
end
if ~isfield(CBVpop,'entryMeans') || isempty(CBVpop.entryMeans)
    error('SelectedData.Population.CBV.entryMeans is empty.');
end

% Each row is one selected side entry.
CaMK_entries = double(GFPpop.entryMeans);
CBV_entries  = double(CBVpop.entryMeans);

% Align entry number, sample number, and time vector.
nEntries = min(size(CaMK_entries,1),size(CBV_entries,1));
nSamples = min([size(CaMK_entries,2),size(CBV_entries,2), ...
    numel(GFPpop.timeVector),numel(CBVpop.timeVector)]);

CaMK_entries = CaMK_entries(1:nEntries,1:nSamples);
CBV_entries  = CBV_entries(1:nEntries,1:nSamples);
t = GFPpop.timeVector(1:nSamples);
t = t(:);

% Remove entries that contain no usable GFP or CBV samples.
validEntry = any(isfinite(CaMK_entries),2) & any(isfinite(CBV_entries),2);
CaMK_entries = CaMK_entries(validEntry,:);
CBV_entries  = CBV_entries(validEntry,:);

if isempty(CaMK_entries)
    error('No valid selected entries remain for modeling.');
end

nEntries = size(CaMK_entries,1);

% Population means across selected side entries.
CaMK = mean(CaMK_entries,1,'omitnan')';
CBV  = mean(CBV_entries,1,'omitnan')';

% 95%% CI half-width across selected side entries.
CaMK_CI95 = calculate_ci95_halfwidth(CaMK_entries);
CBV_CI95  = calculate_ci95_halfwidth(CBV_entries);

fprintf('\nLoaded %d selected side entries for modeling.\n',nEntries);
if isfield(SelectedData,'SelectionTable')
    fprintf('Unique mice: %d\n',numel(unique(SelectedData.SelectionTable.animalID)));
end

%% CaMKIIa kernel model
% Parameters = [amplitude, shape, scale, delay]
tk = (0:1/fs:kernel_len)';
gamma_fun = @(x,a,b) (x.^(a-1).*exp(-x./b)) ./ ...
    (b.^a .* gamma(a));
kernel_fun = @(p) p(1) .* gamma_fun(max(tk-p(4),0),p(2),p(3));

p0 = [0.0025 3.6 0.18 0.02];
lb = [1e-5  2.2 0.10 0.00];
ub = [0.020 5.5 0.80 5];

padN = min(5*fs,floor((numel(CaMK)-1)/2));
predictCBV = @(p) apply_kernel(CaMK,kernel_fun(p),padN);
objective = @(p) sum((CBV-predictCBV(p)).^2,'omitnan');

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
R2 = 1-sum((CBV-predicted_CBV).^2,'omitnan') / ...
    sum((CBV-mean(CBV,'omitnan')).^2,'omitnan');

fprintf('\nCaMKIIa-only model: selected-side population\n');
fprintf('Selected entries: %d\n',nEntries);
fprintf('Amplitude: %.6f\n',p_fit(1));
fprintf('Shape:     %.4f\n',p_fit(2));
fprintf('Scale:     %.4f\n',p_fit(3));
fprintf('Delay:     %.4f s\n',p_fit(4));
fprintf('r:         %.4f\n',r);
fprintf('R2:        %.4f\n',R2);

%% Combined 2 x 2 figure
fig1 = figure('Color','w','Name', ...
    'CaMKIIa-only CBV model: selected population');
tlo = tiledlayout(fig1,2,2, ...
    'Padding','compact','TileSpacing','compact');

% Panel 1: Original CaMKIIa and CBV signals
ax1 = nexttile(tlo,1);
hold(ax1,'on');

yyaxis(ax1,'left');
plot_ci(ax1,t,CaMK,CaMK_CI95,COL.CaMK);
ylabel(ax1,'CaMKIIa \DeltaF/F (%)');
ax1.YAxis(1).Color = COL.CaMK;
ylim(ax1,[-1.5 1.5]);

yyaxis(ax1,'right');
plot_ci(ax1,t,CBV,CBV_CI95,COL.CBV);
ylabel(ax1,'CBV \DeltaF/F (%)');
ax1.YAxis(2).Color = COL.CBV;
ylim(ax1,[-1.5 1.5]);

xlabel(ax1,'Time (s)');
xlim(ax1,plotWindow);
title(ax1,sprintf('Original signals | n = %d entries',nEntries));
set(ax1,'FontName','Arial','FontSize',14,'Box','off');
grid(ax1,'off');
axis(ax1,'square');

% Panel 2: Learned CaMKIIa kernel
ax2 = nexttile(tlo,2);
plot(ax2,tk,kernel_CaMK, ...
    'Color',COL.CaMK,'LineWidth',2, ...
    'LineStyle','-','Marker','none');
xlabel(ax2,'Lag (s)');
ylabel(ax2,'Kernel amplitude');
title(ax2,'Learned CaMKIIa kernel');
set(ax2,'FontName','Arial','FontSize',14,'Box','off');
grid(ax2,'off');
axis(ax2,'square');

% Panel 3: Observed and predicted CBV
ax3 = nexttile(tlo,3);
hold(ax3,'on');

fill(ax3,[t;flipud(t)], ...
    [CBV-CBV_CI95;flipud(CBV+CBV_CI95)], ...
    COL.CBV,'FaceAlpha',0.18,'EdgeColor','none', ...
    'HandleVisibility','off');

hCBV = plot(ax3,t,CBV, ...
    'Color',COL.CBV,'LineWidth',2, ...
    'LineStyle','-','Marker','none');

hPred = plot(ax3,t,predicted_CBV, ...
    'Color',COL.CaMK,'LineWidth',2, ...
    'LineStyle','-','Marker','none');

xlim(ax3,plotWindow);
ylim(ax3,[-1.5 1.5]);
xlabel(ax3,'Time (s)');
ylabel(ax3,'CBV \DeltaF/F (%)');
title(ax3,sprintf('Model fit: r = %.2f, R^2 = %.2f',r,R2));
legend(ax3,[hCBV hPred],{'CBV','Predicted CBV'}, ...
    'Location','best','Box','off');
set(ax3,'FontName','Arial','FontSize',14,'Box','off');
grid(ax3,'off');
axis(ax3,'square');

% Panel 4: empty
ax4 = nexttile(tlo,4);
axis(ax4,'off');

%% Save results
ModelResults = struct();
ModelResults.sourceFile = fileName;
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
ModelResults.training.CaMKIIa_entryMeans = CaMK_entries;
ModelResults.training.CBV = CBV;
ModelResults.training.CBV_CI95 = CBV_CI95;
ModelResults.training.CBV_entryMeans = CBV_entries;
ModelResults.training.nEntries = nEntries;
ModelResults.fs = fs;

if isfield(SelectedData,'SelectionTable')
    ModelResults.SelectionTable = SelectedData.SelectionTable;
end

save('CaMKIIa_Only_CBV_Model_SelectedData_Results.mat', ...
    'ModelResults','-v7.3');

if saveFigs
    set(fig1,'PaperPositionMode','auto');
    print(fig1,'CaMKIIa_Only_CBV_Model_SelectedData_2x2.pdf', ...
        '-dpdf','-fillpage');
    savefig(fig1,'CaMKIIa_Only_CBV_Model_SelectedData_2x2.fig');
end

%% Local functions
function y = apply_kernel(x,h,padN)
    x = x(:);

    if padN < 1
        y = filter(h,1,x);
        return
    end

    xpad = [flipud(x(1:padN));x;flipud(x(end-padN+1:end))];
    ypad = filter(h,1,xpad);
    y = ypad(padN+1:padN+numel(x));
end

function ci = calculate_ci95_halfwidth(X)
    % X is entries x time.
    mu = mean(X,1,'omitnan');
    N = sum(isfinite(X),1);
    SEM = std(X,0,1,'omitnan')./sqrt(max(N,1));

    tcrit = nan(size(N));
    valid = N>=2;
    tcrit(valid) = tinv(0.975,N(valid)-1);

    lower = mu-tcrit.*SEM;
    upper = mu+tcrit.*SEM;
    ci = mean([mu-lower;upper-mu],1,'omitnan')';
end

function plot_ci(ax,t,y,ci,color)
    hold(ax,'on');

    if ~isempty(ci)
        fill(ax,[t;flipud(t)], ...
            [y-ci;flipud(y+ci)], ...
            color,'FaceAlpha',0.18, ...
            'EdgeColor','none', ...
            'HandleVisibility','off');
    end

    plot(ax,t,y, ...
        'Color',color, ...
        'LineWidth',2, ...
        'LineStyle','-', ...
        'Marker','none');
end
