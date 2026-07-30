clear all; close all; clc
%% Settings
conds = {'Water','Prazosin'};
nConds = numel(conds);
subjects = {'NEACh056','NEACh065','NEACh059','NEACh066'}
nSubj  = numel(subjects);
fs = 30;   % sampling frequency

% Preallocate storage
CBVall = cell(nConds,nSubj);
CaMKall = cell(nConds,nSubj);

% metrics
CBVunderVals = []; CBVunderTimes = []; CBVAUC = [];
CaMKunderVals = []; CaMKunderTimes = []; CaMKAUC = [];

condLabels = {}; subjLabels = [];

%% Load data & extract features
for c = 1:nConds
    fname = ['AnalysisResults_' conds{c} '.mat'];
    load(fname,'AnalysisResults');

    for s = 1:nSubj
        subjName = subjects{s};

        % Get signals
        CBV  = AnalysisResults.(subjName).OptoStim.Stim.P_NE.OptoStim.CBV.CBV;
        CaMK = AnalysisResults.(subjName).OptoStim.Stim.P_NE.OptoStim.GFP.GFP;

        % Store full traces
        CBVall{c,s} = CBV(:);
        CaMKall{c,s} = CaMK(:);

        % Time vector
        t = (0:length(CBV)-1)/fs;

        % === Feature extraction ===
        % Undershoot window: ~5-10s after stim
        [undCBV, undIdx] = min(CBV(round(15*fs):round(25*fs)));
        undIdx = undIdx + round(0.5*fs)-1;
        CBVunderVals(end+1,1) = undCBV;
        CBVunderTimes(end+1,1) = t(undIdx);

        [undCaMK, undIdxC] = min(CaMK(round(15*fs):round(25*fs)));
        undIdxC = undIdxC + round(0.5*fs)-1;
        CaMKunderVals(end+1,1) = undCaMK;
        CaMKunderTimes(end+1,1) = t(undIdxC);

        % Area under curve (AUC) between 15–25s
        idxAUC = t >= 15 & t <= 23;
        CBVAUC(end+1,1) = trapz(t(idxAUC), CBV(idxAUC));
        CaMKAUC(end+1,1) = trapz(t(idxAUC), CaMK(idxAUC));

        % Labels
        condLabels{end+1,1} = conds{c};
        subjLabels(end+1,1) = s;
    end
end

%% === CBV & CaMK with Water vs Prazosin (95% CI, solid lines, fixed axis colors) ===
yyaxis_plot = figure('Color','w','Position',[200 200 1000 600]); hold on;

% Strongly separated shades (Water = darker, Prazosin = distinct but same family)
col_CBV_water   = [1.00 0.00 0.00];  % pure red
col_CBV_prazo   = [0.85 0.50 0.20];  % red family, clearly different
col_CaMK_water  = [0.00 0.00 1.00];  % pure blue
col_CaMK_prazo  = [0.20 0.60 1.00];  % blue family, clearly different

% Precompute timebase from first series
% (Assumes all traces same length; if not, align/pad before averaging.)
tt = (0:length(CBVall{1,1})-1)/fs;

% --------- Left axis: CBV (red) ----------
yyaxis left
% Water CBV
datamat_CBV_W = cell2mat(cellfun(@(x) x(:)', CBVall(1,:), 'UniformOutput', false)');
meanCBV_W = mean(datamat_CBV_W,1);
ci95_CBV_W = 1.96 .* std(datamat_CBV_W,[],1) ./ sqrt(size(datamat_CBV_W,1));
xCBV = [tt, fliplr(tt)];
yCBV_W = [meanCBV_W+ci95_CBV_W, fliplr(meanCBV_W-ci95_CBV_W)];
patch(xCBV, yCBV_W, col_CBV_water, 'FaceAlpha',0.20, 'EdgeColor','none', 'HandleVisibility','off');
hCBV_W = plot(tt, meanCBV_W, '-', 'Color', col_CBV_water, 'LineWidth', 2, 'DisplayName', [conds{1} ' CBV']);

% Prazosin CBV
datamat_CBV_P = cell2mat(cellfun(@(x) x(:)', CBVall(2,:), 'UniformOutput', false)');
meanCBV_P = mean(datamat_CBV_P,1);
ci95_CBV_P = 1.96 .* std(datamat_CBV_P,[],1) ./ sqrt(size(datamat_CBV_P,1));
yCBV_P = [meanCBV_P+ci95_CBV_P, fliplr(meanCBV_P-ci95_CBV_P)];
patch(xCBV, yCBV_P, col_CBV_prazo, 'FaceAlpha',0.20, 'EdgeColor','none', 'HandleVisibility','off');
hCBV_P = plot(tt, meanCBV_P, '-', 'Color', col_CBV_prazo, 'LineWidth', 2, 'DisplayName', [conds{2} ' CBV']);

% Force left axis color to red
ax = gca; ax.YColor = col_CBV_water;
ylabel('CBV (\DeltaF/F)');

% --------- Right axis: CaMK (blue) ----------
yyaxis right
% Water CaMK
datamat_CaMK_W = cell2mat(cellfun(@(x) x(:)', CaMKall(1,:), 'UniformOutput', false)');
meanCaMK_W = mean(datamat_CaMK_W,1);
ci95_CaMK_W = 1.96 .* std(datamat_CaMK_W,[],1) ./ sqrt(size(datamat_CaMK_W,1));
xCaMK = [tt, fliplr(tt)];
yCaMK_W = [meanCaMK_W+ci95_CaMK_W, fliplr(meanCaMK_W-ci95_CaMK_W)];
patch(xCaMK, yCaMK_W, col_CaMK_water, 'FaceAlpha',0.20, 'EdgeColor','none', 'HandleVisibility','off');
hCaMK_W = plot(tt, meanCaMK_W, '-', 'Color', col_CaMK_water, 'LineWidth', 2, 'DisplayName', [conds{1} ' CaMK']);

% Prazosin CaMK
datamat_CaMK_P = cell2mat(cellfun(@(x) x(:)', CaMKall(2,:), 'UniformOutput', false)');
meanCaMK_P = mean(datamat_CaMK_P,1);
ci95_CaMK_P = 1.96 .* std(datamat_CaMK_P,[],1) ./ sqrt(size(datamat_CaMK_P,1));
yCaMK_P = [meanCaMK_P+ci95_CaMK_P, fliplr(meanCaMK_P-ci95_CaMK_P)];
patch(xCaMK, yCaMK_P, col_CaMK_prazo, 'FaceAlpha',0.20, 'EdgeColor','none', 'HandleVisibility','off');
hCaMK_P = plot(tt, meanCaMK_P, '-', 'Color', col_CaMK_prazo, 'LineWidth', 2, 'DisplayName', [conds{2} ' CaMK']);

% Force right axis color to blue
ax = gca; ax.YColor = col_CaMK_water;
ylabel('CaMK (\DeltaF/F)');

% --------- Final formatting ----------
xlabel('Time (s)');
title('OptoStim CBV vs CaMK (Water vs Prazosin, Mean ± 95% CI)');
legend([hCBV_W, hCBV_P, hCaMK_W, hCaMK_P], 'Location','Best');
xlim([10 30]);set(gca,'XTick',10:5:30); 
axis square; box on;

savefig(yyaxis_plot,'OptoStim_CBVvsCaMK_WaterVsPrazosin_yyaxis');
set(yyaxis_plot,'PaperPositionMode','auto');
print('-painters','-dpdf','-fillpage','OptoStim_CBVvsCaMK_WaterVsPrazosin_yyaxis');
close(yyaxis_plot);
%% === Make table for GLME ===
T = table(categorical(condLabels), subjLabels, ...
    CBVunderVals, CBVunderTimes, CBVAUC, ...
    CaMKunderVals, CaMKunderTimes, CaMKAUC, ...
    'VariableNames',{'Condition','Mouse', ...
    'CBVUnderVal','CBVUnderTime','CBVAUC', ...
    'CaMKUnderVal','CaMKUnderTime','CaMKAUC'});

%% === Bar + Scatter Plots ===
colors = [
    1.0 0.0 0.0;   % Water = red
    0.85 0.50 0.20 % Prazosin = orange-red
];
metrics = {'CBVUnderVal','CBVUnderTime','CBVAUC', ...
           'CaMKUnderVal','CaMKUnderTime','CaMKAUC'};
ylabs   = {'CBV Undershoot Value','CBV Undershoot Time (s)','CBV AUC (15–25s)', ...
           'CaMK Undershoot Value','CaMK Undershoot Time (s)','CaMK AUC (15–25s)'};

compare_plot = figure('Color','w','Position',[200 200 1200 900]);
for m = 1:numel(metrics)
    subplot(2,3,m); hold on;
    metric = metrics{m};

    % Group means & sem
    means = zeros(1,nConds);
    errs  = zeros(1,nConds);
    for c = 1:nConds
        vals = T.(metric)(T.Condition==conds{c});
        means(c) = mean(vals);
        errs(c)  = std(vals)/sqrt(nSubj);
    end

    % Bar plot
    b = bar(1:nConds, means, 'FaceColor','flat');
    for c = 1:nConds
        b.CData(c,:) = colors(c,:);
    end

    % Error bars
    errorbar(1:nConds, means, errs, 'k','linestyle','none','LineWidth',1);

    % Scatter overlay
    jitter = 0.05;
    for c = 1:nConds
        vals = T.(metric)(T.Condition==conds{c});
        x = c + (randn(size(vals))*jitter);
        scatter(x, vals, 50, 'MarkerFaceColor', colors(c,:), ...
            'MarkerEdgeColor',[0 0 0],'MarkerFaceAlpha',0.8,'LineWidth',0.6);
    end

    set(gca,'XTick',1:nConds,'XTickLabel',conds,'XTickLabelRotation',20);
    ylabel(ylabs{m});
    title(metric);
    axis square; box on;
end
sgtitle('OptoStim CBV & CaMK Metrics (Water vs Prazosin)');

savefig(compare_plot,['OptoStim_Metrics_Stats']);
set(compare_plot,'PaperPositionMode','auto');
print('-painters','-dpdf','-fillpage',['OptoStim_Metrics_Stats'])
close(compare_plot)

%% === GLME Stats for CBV and CaMK ===
metrics = {'CBVUnderVal','CBVUnderTime','CBVAUC', ...
           'CaMKUnderVal','CaMKUnderTime','CaMKAUC'};
conds_ref = {'Water','Prazosin'};

% Make sure Condition is categorical with Water baseline
T.Condition = categorical(T.Condition, conds_ref);

for m = 1:numel(metrics)
    metric = metrics{m};
    
    % Fit GLME
    formula = sprintf('%s ~ Condition + (1|Mouse)', metric);
    glme = fitglme(T, formula, ...
        'Distribution','Normal', 'Link','identity');
    
    % Save stats text as string
    coefStr = evalc('disp(glme)');
    
    % Create full-page figure
    fig = figure('Color','w','Name',[metric ' GLME'], ...
        'Units','normalized','OuterPosition',[0 0 1 1]);
    
    % Add title
    annotation('textbox',[0 0.95 1 0.05], ...
        'String',['GLME: ' metric ' across conditions'], ...
        'FontWeight','bold','HorizontalAlignment','center', ...
        'Color','k', 'BackgroundColor',[0.9 0.9 0.9], 'EdgeColor','none');
    
    % Add GLME results text
    annotation('textbox',[0.05 0.05 0.9 0.85], ...
        'String',coefStr, 'Interpreter','none', ...
        'FontName','Consolas', 'FontSize',10, ...
        'HorizontalAlignment','left','VerticalAlignment','top');
    
    % Save
    savefig(fig,[metric '_OptoStim']);
    set(fig,'PaperPositionMode','auto');
    print('-painters','-dpdf','-fillpage',[metric '_OptoStim'])
    close(fig)
end
%% === Individual subject traces in 2×2 subplot (Water vs Prazosin) ===
signals = {'CBV','CaMK'};
all_data = {CBVall, CaMKall};
cmap = lines(nSubj);  % subject-specific colors

indiv_plot = figure('Color','w','Position',[200 200 1200 900]);

for c = 1:nConds
    for sig = 1:2
        % subplot position: row = condition, col = signal
        subplot(2,2,(c-1)*2 + sig); hold on;

        for s = 1:nSubj
            trace = all_data{sig}{c,s};
            t = (0:length(trace)-1)/fs;

            plot(t, trace, 'Color', cmap(s,:), 'LineWidth', 1.5);
        end

        xlabel('Time (s)');
        ylabel([signals{sig} ' (\DeltaF/F)']);
        title([conds{c} ' ' signals{sig} ' Individual Traces']);
        axis square; box on;
    end
end

% Put one shared legend outside the grid
legend(subjects,'Location','southoutside','Orientation','horizontal');

sgtitle('OptoStim Individual Subject Traces: Water vs Prazosin');

savefig(indiv_plot, 'OptoStim_IndividualTraces_2x2');
set(indiv_plot,'PaperPositionMode','auto');
print('-painters','-dpdf','-fillpage','OptoStim_IndividualTraces_2x2')
close(indiv_plot)
