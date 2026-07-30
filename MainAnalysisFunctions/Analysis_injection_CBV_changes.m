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
    % Load file
    fname = ['AnalysisResults_' conds{c} '.mat'];
    load(fname,'AnalysisResults');

    for s = 1:nSubj
        subjName = subjects{s};

        % Get NE and ACh CBV
        NE_CBV  = AnalysisResults.(subjName).Stim.P_NE.RPadSol.CBV.CBV;
        ACh_CBV = AnalysisResults.(subjName).Stim.P_ACh.RPadSol.CBV.CBV;

        % Average LH & RH
        CBV = (NE_CBV + ACh_CBV)/2;
        CBV_all{c,s} = CBV;

        % Time vector
        t = (0:length(CBV)-1)/fs;

        % --- Feature extraction ---
        % Peak (max within 0.5–5s after stim onset)
        [pk, pkIdx] = max(CBV(round(15*fs):round(20*fs))); 
        pkIdx = pkIdx + round(0.5*fs)-1;
        peakVals(end+1,1) = pk;
        peakTimes(end+1,1) = t(pkIdx);

        % Undershoot (min after peak, e.g., 3–20s window)
        [und, undIdx] = min(CBV(round(18*fs):round(25*fs))); 
        undIdx = pkIdx + undIdx - 1;
        underVals(end+1,1) = und;
        underTimes(end+1,1) = t(undIdx);

        % Labels
        condLabels{end+1,1} = conds{c};
        subjLabels(end+1,1) = s;
    end
end
%% === 1) Plot CBV traces with accurate legend (95% CI using patch) ===
%% Define high-contrast colors (colorblind safe)
colors = [0 0 0;           % black  - saline
          0 114 178;       % blue   - atipamezole
          213 94 0] / 255; % orange - trazodone

compare_plot = figure('Color','w','Position',[200 200 1000 600]); hold on;
h_patch = gobjects(nConds,1);
h_line  = gobjects(nConds,1);

xlimRange = [10 30];  % restrict plot window

for c = 1:nConds
    CBVmat = cat(1, CBV_all{c,:});   % subj × time
    meanTrace = mean(CBVmat,1);
    ci95 = 1.96 .* std(CBVmat,[],1) ./ sqrt(nSubj);

    % restrict time + signals
    idx = t >= xlimRange(1) & t <= xlimRange(2);
    tt = t(idx);
    meanTrace = meanTrace(idx);
    ci95 = ci95(idx);

    % 95% CI patch
    x = [tt fliplr(tt)];
    y = [meanTrace+ci95 fliplr(meanTrace-ci95)];
    h_patch(c) = patch(x, y, colors(c,:), 'FaceAlpha',0.25, 'EdgeColor','none');

    % Mean trace line
    h_line(c) = plot(tt, meanTrace, 'Color',colors(c,:), 'LineWidth',2);
end

Cxlabel('Time (s)'); ylabel('CBV (\DeltaF/F)');
title('Whisker-Evoked CBV Responses (Mean ± 95% CI)');
xlim(xlimRange);
set(gca,'XTick',10:5:30);   % ticks at 10,15,20,25,30
axis square; box on;

savefig(compare_plot,['Stimulus Evoked Response']);
set(compare_plot,'PaperPositionMode','auto');
print('-painters','-dpdf','-fillpage',['Stimulus Evoked Response'])
close(compare_plot)
%% Make table for GLME
T = table(categorical(condLabels), subjLabels, peakVals, peakTimes, underVals, underTimes, ...
    'VariableNames',{'Condition','Mouse','PeakVal','PeakTime','UnderVal','UnderTime'});


%% Bar + scatter plots for each metric
metrics = {'PeakVal','PeakTime','UnderVal','UnderTime'};
ylabs   = {'Peak Value','Peak Time (s)','Undershoot Value','Undershoot Time (s)'};

compare_plot = figure('Color','w','Position',[200 200 1200 900]);
for m = 1:numel(metrics)
    subplot(2,2,m); hold on;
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
    title(metrics{m});
    axis square; box on;
end
sgtitle('Evoked CBV Response Metrics Across Drug Conditions');

savefig(compare_plot,['Stimulus Evoked Response Stats']);
set(compare_plot,'PaperPositionMode','auto');
print('-painters','-dpdf','-fillpage',['Stimulus Evoked Response Stats'])
close(compare_plot)

%% === GLME Stats for CBV Evoked Responses ===
metrics = {'PeakVal','PeakTime','UnderVal','UnderTime'};
conds_ref = {'saline','atipamezole','trazodone'};

% Make sure Condition is categorical with saline as baseline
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
        'HorizontalAlignment','left', 'VerticalAlignment','top');
    
    % Save
    savefig(fig,[metric '_StimulusEvokedResponse']);
    set(fig,'PaperPositionMode','auto');
    print('-painters','-dpdf','-fillpage',[metric '_StimulusEvokedResponse'])
    close(fig)
end

