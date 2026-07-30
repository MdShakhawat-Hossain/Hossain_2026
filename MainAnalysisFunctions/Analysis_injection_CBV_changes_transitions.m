clear; clc; close all;

%% ===== SETTINGS =====
conds = {'saline','atipamezole','trazodone'};
subjects = {'NEACh009','NEACh010','NEACh011'};
transitions = {'AWAKEtoNREM','NREMtoAWAKE'};
fs = 30;          % Hz
nConds = numel(conds);
nSubj = numel(subjects);
nTrans = numel(transitions);

% High-contrast colors
colors = [0 0 0; 0 114 178; 213 94 0]/255;

%% ===== PREALLOCATE =====
CBV_diff = zeros(nSubj,nTrans,nConds);  % subject × transition × condition
CBV_all = cell(nSubj,nTrans,nConds);    % store full CBV traces

%% ===== LOAD DATA & CALCULATE DIFFERENCE =====
for c = 1:nConds
    fname = ['AnalysisResults_' conds{c} '.mat'];
    load(fname,'AnalysisResults');

    for s = 1:nSubj
        subjName = subjects{s};
        for t_idx = 1:nTrans
            tr = transitions{t_idx};

            NE_CBV  = AnalysisResults.(subjName).Transitions.(tr).NE_CBV(:);
            ACh_CBV = AnalysisResults.(subjName).Transitions.(tr).ACh_CBV(:);

            CBV = (NE_CBV + ACh_CBV)/2;
            CBV_all{s,t_idx,c} = CBV;

            % Time windows in samples
            idx1 = round(15*fs):round(25*fs);
            idx2 = round(35*fs):round(45*fs);

            mean1 = mean(CBV(idx1));
            mean2 = mean(CBV(idx2));

            CBV_diff(s,t_idx,c) = mean2 - mean1;
        end
    end
end

%% ===== BAR + SCATTER PLOT =====
figure('Color','w','Position',[200 200 900 500]); hold on;

barWidth = 0.2; 
barHandles = gobjects(nConds,1); % for legend

for t = 1:nTrans
    for c = 1:nConds
        m = CBV_diff(:,t,c);           % subjects
        meanVal = mean(m);
        errVal  = std(m)/sqrt(nSubj);

        % x position for bar
        x = t - barWidth + (c-1)*barWidth;
        h = bar(x, meanVal, barWidth, 'FaceColor', colors(c,:), 'EdgeColor','k');
        if t==1
            barHandles(c) = h; % only first set
        end

        % Error bar
        errorbar(x, meanVal, errVal, 'k','LineStyle','none','LineWidth',1);

        % Scatter overlay
        jitter = 0.05;
        for s = 1:nSubj
            scatter(x + (rand-0.5)*2*jitter, m(s), 50, ...
                'MarkerFaceColor', colors(c,:), 'MarkerEdgeColor',[0 0 0], ...
                'MarkerFaceAlpha',0.8,'LineWidth',0.6);
        end
    end
end

set(gca,'XTick',1:nTrans,'XTickLabel',transitions,'XTickLabelRotation',20);
ylabel('\Delta CBV (35–45s minus 15–25s)');
legend(barHandles, conds,'Location','Best');
title('CBV Differences Across Drugs for Each Transition');
axis square; box on;

savefig('CBV_Difference_BarPlot');
print('-painters','-dpdf','-fillpage','CBV_Difference_BarPlot');

%% ===== MEAN CBV TRACES PER TRANSITION =====
figure('Color','w','Position',[200 200 1200 500]);

for t_idx = 1:nTrans
    subplot(1,nTrans,t_idx); hold on;
    lineHandles = gobjects(nConds,1);  % store only mean trace handles for legend
    for c = 1:nConds
        allCBVmat = [];
        for s = 1:nSubj
            CBV = CBV_all{s,t_idx,c};
            allCBVmat(:,s) = CBV;
        end
        meanCBV = mean(allCBVmat,2);
        ci95    = 1.96*std(allCBVmat,0,2)/sqrt(nSubj);
        tVec = (1:length(meanCBV))'/fs;

        % 95% CI patch
        x_patch = [tVec; flipud(tVec)];
        y_patch = [meanCBV+ci95; flipud(meanCBV-ci95)];
        patch(x_patch, y_patch, colors(c,:), 'FaceAlpha',0.25, 'EdgeColor','none');

        % Mean trace (store handle)
        lineHandles(c) = plot(tVec, meanCBV, 'Color', colors(c,:), 'LineWidth',2);
    end
    xlabel('Time (s)'); ylabel('CBV (\DeltaF/F)');
    title(transitions{t_idx});
    axis square; box on;
    xlim([0 60]);

    % Add legend for the first subplot only
    if t_idx == 1
        legend(lineHandles, conds, 'Location','Best');
    end
end
sgtitle('Mean CBV Traces per Transition');


savefig('CBV_MeanTraces_PerTransition');
print('-painters','-dpdf','-fillpage','CBV_MeanTraces_PerTransition');

%% ===== GLME STATS =====
nRows = nSubj*nTrans*nConds;

T = table();
T.Subject    = repmat(subjects', nTrans*nConds,1);          % 3*2*3 rows
T.Transition = repmat(transitions', nSubj*nConds,1);        % 2*3*3 rows
T.Condition  = repmat(conds', nSubj*nTrans,1);              % 3*2*3 rows
T.CBVDiff    = reshape(CBV_diff, nRows,1);

T.Subject    = categorical(T.Subject);
T.Transition = categorical(T.Transition, transitions);
T.Condition  = categorical(T.Condition, conds);

% Fit GLME
glme = fitglme(T,'CBVDiff ~ Condition + Transition + (1|Subject)','Distribution','Normal','Link','identity');

% Save stats figure
coefStr = evalc('disp(glme)');
fig = figure('Color','w','Name','CBV GLME','Units','normalized','OuterPosition',[0 0 1 1]);
annotation('textbox',[0 0.95 1 0.05],'String','GLME: CBV differences across drugs and transitions',...
    'FontWeight','bold','HorizontalAlignment','center','Color','k','BackgroundColor',[0.9 0.9 0.9],'EdgeColor','none');
annotation('textbox',[0.05 0.05 0.9 0.85],'String',coefStr,'Interpreter','none','FontName','Consolas','FontSize',10,...
    'HorizontalAlignment','left','VerticalAlignment','top');
savefig(fig,'CBV_Difference_GLME');
print('-painters','-dpdf','-fillpage','CBV_Difference_GLME');
close(fig);
