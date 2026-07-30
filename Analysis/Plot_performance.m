clear; close all; clc;

%% Load models
load('Model_NE_CaMK.mat','Model_NE_CaMK');
load('Model_NE_ACh_CaMK.mat','Model_NE_ACh_CaMK');

%% Transition types
transitions = {'Stimulus','Whisk','Movement','AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
nCond = numel(transitions);

% Preallocate
rvals_NE_CaMK     = nan(1,nCond);
ratio_NE_CaMK     = nan(1,nCond);
rvals_NE_ACh_CaMK = nan(1,nCond);
AIC_NE_CaMK       = nan(1,nCond);
AIC_NE_ACh_CaMK   = nan(1,nCond);
R2_NE_CaMK        = nan(1,nCond);
R2_NE_ACh_CaMK    = nan(1,nCond);

%% Extract metrics
for i = 1:nCond
    tr = transitions{i};

    % ===== NE+CaMK =====
    if strcmp(tr,'Stimulus')
        rvals_NE_CaMK(i) = Model_NE_CaMK.Metrics.Training.r_total;
        ratio_NE_CaMK(i) = Model_NE_CaMK.Metrics.Training.NE_over_CaMK;
        AIC_NE_CaMK(i)   = Model_NE_CaMK.Metrics.Training.AIC;
        if isfield(Model_NE_CaMK.Metrics.Training,'R2')
            R2_NE_CaMK(i) = Model_NE_CaMK.Metrics.Training.R2;
        end
    elseif isfield(Model_NE_CaMK.Metrics.Transitions,tr)
        rvals_NE_CaMK(i) = Model_NE_CaMK.Metrics.Transitions.(tr).r_total;
        ratio_NE_CaMK(i) = Model_NE_CaMK.Metrics.Transitions.(tr).NE_over_CaMK;
        AIC_NE_CaMK(i)   = Model_NE_CaMK.Metrics.Transitions.(tr).AIC;
        if isfield(Model_NE_CaMK.Metrics.Transitions.(tr),'R2')
            R2_NE_CaMK(i) = Model_NE_CaMK.Metrics.Transitions.(tr).R2;
        end
    elseif isfield(Model_NE_CaMK.Metrics,tr)
        % Whisk or Movement
        rvals_NE_CaMK(i) = Model_NE_CaMK.Metrics.(tr).r_total;
        ratio_NE_CaMK(i) = Model_NE_CaMK.Metrics.(tr).NE_over_CaMK;
        AIC_NE_CaMK(i)   = Model_NE_CaMK.Metrics.(tr).AIC;
        if isfield(Model_NE_CaMK.Metrics.(tr),'R2')
            R2_NE_CaMK(i) = Model_NE_CaMK.Metrics.(tr).R2;
        end
    end

    % ===== NE+ACh+CaMK =====
    if strcmp(tr,'Stimulus')
        rvals_NE_ACh_CaMK(i) = Model_NE_ACh_CaMK.Metrics.Training.r_total;
        AIC_NE_ACh_CaMK(i)   = Model_NE_ACh_CaMK.Metrics.Training.AIC;
        if isfield(Model_NE_ACh_CaMK.Metrics.Training,'R2')
            R2_NE_ACh_CaMK(i) = Model_NE_ACh_CaMK.Metrics.Training.R2;
        end
    elseif isfield(Model_NE_ACh_CaMK.Metrics.Transitions,tr)
        rvals_NE_ACh_CaMK(i) = Model_NE_ACh_CaMK.Metrics.Transitions.(tr).r_total;
        AIC_NE_ACh_CaMK(i)   = Model_NE_ACh_CaMK.Metrics.Transitions.(tr).AIC;
        if isfield(Model_NE_ACh_CaMK.Metrics.Transitions.(tr),'R2')
            R2_NE_ACh_CaMK(i) = Model_NE_ACh_CaMK.Metrics.Transitions.(tr).R2;
        end
    elseif isfield(Model_NE_ACh_CaMK.Metrics,tr)
        % Whisk or Movement
        rvals_NE_ACh_CaMK(i) = Model_NE_ACh_CaMK.Metrics.(tr).r_total;
        AIC_NE_ACh_CaMK(i)   = Model_NE_ACh_CaMK.Metrics.(tr).AIC;
        if isfield(Model_NE_ACh_CaMK.Metrics.(tr),'R2')
            R2_NE_ACh_CaMK(i) = Model_NE_ACh_CaMK.Metrics.(tr).R2;
        end
    end
end

%% Colors (colorblind-friendly palette)
COL_BLUE   = [0.1216 0.4667 0.7059];  % NE+CaMK
COL_ORANGE = [1.0000 0.4980 0.0549];  % NE+ACh+CaMK

%% Plot
figure('Name','Model Comparison','NumberTitle','off');

% --- Spacing setup
offset = 1.5;        % separation between the two models
condSpacing = 8;     % spacing between conditions
startShift = 5;      % push first condition away from y-axis
xpos = (1:nCond) * condSpacing + startShift;  % condition centers

% --- Subplot 1: r-values (both models)
subplot(2,2,1); hold on;
for i = 1:nCond
    scatter(xpos(i)-offset, rvals_NE_CaMK(i), 120, 'o', ...
        'MarkerFaceColor', COL_BLUE, 'MarkerEdgeColor','k');
    scatter(xpos(i)+offset, rvals_NE_ACh_CaMK(i), 120, 'o', ...
        'MarkerFaceColor', COL_ORANGE, 'MarkerEdgeColor','k');
end
xlim([min(xpos)-startShift max(xpos)+startShift]);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('r');
title('r-values comparison');
yl = ylim; ylim([0 yl(2)]);
axis square;
legend({'CaMK+NE','CaMK+NE+ACh'},'Location','south'); legend boxoff;

% --- Subplot 2: NE/CaMK ratio (only NE+CaMK)
subplot(2,2,2); hold on;
for i = 1:nCond
    scatter(xpos(i), ratio_NE_CaMK(i), 120, 'o', ...
        'MarkerFaceColor', COL_BLUE, 'MarkerEdgeColor','k');
end
xlim([min(xpos)-startShift max(xpos)+startShift]);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('NE / CaMK');
title('Contribution ratio');
yl = ylim; ylim([0 yl(2)]);
axis square;
legend({'CaMK+NE'},'Location','southeast'); legend boxoff;

% --- Subplot 3: AIC values (both models)
subplot(2,2,3); hold on;
for i = 1:nCond
    scatter(xpos(i)-offset, AIC_NE_CaMK(i), 120, 'o', ...
        'MarkerFaceColor', COL_BLUE, 'MarkerEdgeColor','k');
    scatter(xpos(i)+offset, AIC_NE_ACh_CaMK(i), 120, 'o', ...
        'MarkerFaceColor', COL_ORANGE, 'MarkerEdgeColor','k');
end
xlim([min(xpos)-startShift max(xpos)+startShift]);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('AIC');
title('AIC comparison');
axis square;
legend({'CaMK+NE','CaMK+NE+ACh'},'Location','northeast'); legend boxoff;

% --- Subplot 4: R^2 values (both models)
subplot(2,2,4); hold on;
for i = 1:nCond
    scatter(xpos(i)-offset, R2_NE_CaMK(i), 120, 'o', ...
        'MarkerFaceColor', COL_BLUE, 'MarkerEdgeColor','k');
    scatter(xpos(i)+offset, R2_NE_ACh_CaMK(i), 120, 'o', ...
        'MarkerFaceColor', COL_ORANGE, 'MarkerEdgeColor','k');
end
xlim([min(xpos)-startShift max(xpos)+startShift]);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('R^2');
title('R^2 comparison');
axis square;
legend({'CaMK+NE','CaMK+NE+ACh'},'Location','southwest'); legend boxoff;

% Save
savefig('Model_Comparison_dots.fig');
print('-dpdf','-fillpage','Model_Comparison_dots.pdf');
print('-dpng','-r300','Model_Comparison_dots.png');
close
