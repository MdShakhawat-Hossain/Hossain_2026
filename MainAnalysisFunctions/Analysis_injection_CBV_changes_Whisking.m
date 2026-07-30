clear all; close all; clc
%% Settings
conds = {'saline','atipamezole','trazodone'};
nConds = numel(conds);
subjects = {'NEACh009','NEACh010','NEACh011'};
nSubj  = numel(subjects);
fs = 30;   % sampling frequency

% Preallocate storage
CBV_all = cell(nConds,nSubj);
peakVals = []; peakTimes = [];
underVals = []; underTimes = [];
condLabels = {}; subjLabels = [];

%% Load data & extract features
for c = 1:nConds
    fname = ['AnalysisResults_' conds{c} '.mat'];
    load(fname,'AnalysisResults');

    for s = 1:nSubj
        subjName = subjects{s};

        % Get NE and ACh CBV
        NE_CBV  = AnalysisResults.(subjName).Whisk.P_NE.IntermediateWhisks.CBV.CBV(1:900);
        ACh_CBV = AnalysisResults.(subjName).Whisk.P_ACh.IntermediateWhisks.CBV.CBV(1:900);

        NE_CBV = NE_CBV(:); % column vector
        ACh_CBV = ACh_CBV(:); % column vector

        % Average LH & RH
        CBV = (NE_CBV + ACh_CBV)/2;
        CBV_all{c,s} = CBV;

        % Time vector
        t = (1:length(CBV))/fs; t = t(:);

        % --- Feature extraction ---
        % Peak (max within 15–20 s after stim onset)
        [pk, pkIdx] = max(CBV(round(15*fs):round(20*fs))); 
        pkIdx = pkIdx + round(15*fs) - 1;
        peakVals(end+1,1) = pk;
        peakTimes(end+1,1) = t(pkIdx);

        % Undershoot (min after peak, e.g., 18–25 s)
        [und, undIdx] = min(CBV(round(18*fs):round(25*fs))); 
        undIdx = round(18*fs) - 1 + undIdx;
        underVals(end+1,1) = und;
        underTimes(end+1,1) = t(undIdx);

        % Labels
        condLabels{end+1,1} = conds{c};
        subjLabels(end+1,1) = s;
    end
end

%% === 1) Plot CBV traces with 95% CI using patch ===
colors = [0 0 0; 0 114 178; 213 94 0]/255;  % black, blue, orange
xlimRange = [10 30];

compare_plot = figure('Color','w','Position',[200 200 1000 600]); hold on;
h_patch = gobjects(nConds,1);
h_line  = gobjects(nConds,1);

for c = 1:nConds
    % Stack subjects as rows (subj × time)
    CBVmat = cat(2, CBV_all{c,:})'; % now subj × time
    meanTrace = mean(CBVmat,1);     % mean across subjects (row vector)
    ci95 = 1.96 .* std(CBVmat,[],1) ./ sqrt(nSubj);

    % restrict to 10–30 s
    idx = t >= xlimRange(1) & t <= xlimRange(2);
    tt = t(idx);
    meanTrace = meanTrace(idx);
    ci95 = ci95(idx);

    % 95% CI patch
    x_patch = [tt; flipud(tt)];
    y_patch = [meanTrace + ci95, fliplr(meanTrace - ci95)];
    h_patch(c) = patch(x_patch(:), y_patch(:), colors(c,:), 'FaceAlpha',0.25, 'EdgeColor','none');

    % Mean trace line
    h_line(c) = plot(tt, meanTrace, 'Color', colors(c,:), 'LineWidth',2);
end

legend(h_line, conds, 'Location','Best');
xlabel('Time (s)'); ylabel('CBV (\DeltaF/F)');
title('Whisker-Evoked CBV Responses (Mean ± 95% CI)');
xlim(xlimRange); set(gca,'XTick',10:5:30);
axis square; box on;

savefig(compare_plot,'Whisking_Evoked_Response');
print('-painters','-dpdf','-fillpage','Whisking_Evoked_Response');
close(compare_plot);

%% Make table for GLME
T = table(categorical(condLabels), subjLabels, peakVals, peakTimes, underVals, underTimes, ...
    'VariableNames',{'Condition','Mouse','PeakVal','PeakTime','UnderVal','UnderTime'});

%% Bar + scatter plots for each metric (95% CI)
metrics = {'PeakVal','PeakTime','UnderVal','UnderTime'};
ylabs   = {'Peak Value','Peak Time (s)','Undershoot Value','Undershoot Time (s)'};

compare_plot = figure('Color','w','Position',[200 200 1200 900]);
for m = 1:numel(metrics)
    subplot(2,2,m); hold on;
    metric = metrics{m};

    % Group mean & 95% CI
    means = zeros(1,nConds); ci = zeros(1,nConds);
    for c = 1:nConds
        vals = T.(metric)(T.Condition==conds{c});
        means(c) = mean(vals);
        ci(c) = 1.96 * std(vals)/sqrt(nSubj);
    end

    % Bar plot
    b = bar(1:nConds, means, 'FaceColor','flat');
    for c = 1:nConds, b.CData(c,:) = colors(c,:); end

    % Error bars (95% CI)
    errorbar(1:nConds, means, ci, 'k','linestyle','none','LineWidth',1);

    % Scatter overlay with jitter
    jitter = 0.05;
    for c = 1:nConds
        vals = T.(metric)(T.Condition==conds{c});
        x = c + (randn(size(vals))*jitter);
        scatter(x, vals, 50, 'MarkerFaceColor', colors(c,:), ...
            'MarkerEdgeColor',[0 0 0],'MarkerFaceAlpha',0.8,'LineWidth',0.6);
    end

    set(gca,'XTick',1:nConds,'XTickLabel',conds,'XTickLabelRotation',20);
    ylabel(ylabs{m}); title(metrics{m});
    axis square; box on;
end
sgtitle('Evoked CBV Response Metrics Across Drug Conditions');

savefig(compare_plot,'Whisking_Evoked_Response_Stats');
print('-painters','-dpdf','-fillpage','Whisking_Evoked_Response_Stats');
close(compare_plot);

%% === GLME Stats for CBV Evoked Responses ===
T.Condition = categorical(T.Condition, conds); % saline as baseline

for m = 1:numel(metrics)
    metric = metrics{m};
    formula = sprintf('%s ~ Condition + (1|Mouse)', metric);
    glme = fitglme(T, formula, 'Distribution','Normal', 'Link','identity');
    coefStr = evalc('disp(glme)');

    % Create full-page figure
    fig = figure('Color','w','Name',[metric ' GLME'], 'Units','normalized','OuterPosition',[0 0 1 1]);

    % Title
    annotation('textbox',[0 0.95 1 0.05], 'String',['GLME: ' metric ' across conditions'], ...
        'FontWeight','bold','HorizontalAlignment','center', 'Color','k', ...
        'BackgroundColor',[0.9 0.9 0.9], 'EdgeColor','none');

    % GLME table
    annotation('textbox',[0.05 0.05 0.9 0.85], 'String',coefStr, 'Interpreter','none', ...
        'FontName','Consolas','FontSize',10,'HorizontalAlignment','left','VerticalAlignment','top');

    savefig(fig,[metric '_WhiskingEvokedResponse']);
    print('-painters','-dpdf','-fillpage',[metric '_WhiskingEvokedResponse']);
    close(fig);
end
