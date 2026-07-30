clear; close all; clc;

%% Load models
load('Model_NE_CaMK.mat','Model_NE_CaMK');
load('Model_NE_ACh_CaMK.mat','Model_NE_ACh_CaMK');

%% Transition types (extended with Whisk & Movement)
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

    % NE+CaMK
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
    elseif isfield(Model_NE_CaMK.Metrics,'Whisk') && strcmp(tr,'Whisk')
        rvals_NE_CaMK(i) = Model_NE_CaMK.Metrics.Whisk.r_total;
        ratio_NE_CaMK(i) = Model_NE_CaMK.Metrics.Whisk.NE_over_CaMK;
        AIC_NE_CaMK(i)   = Model_NE_CaMK.Metrics.Whisk.AIC;
        if isfield(Model_NE_CaMK.Metrics.Whisk,'R2')
            R2_NE_CaMK(i) = Model_NE_CaMK.Metrics.Whisk.R2;
        end
    elseif isfield(Model_NE_CaMK.Metrics,'Movement') && strcmp(tr,'Movement')
        rvals_NE_CaMK(i) = Model_NE_CaMK.Metrics.Movement.r_total;
        ratio_NE_CaMK(i) = Model_NE_CaMK.Metrics.Movement.NE_over_CaMK;
        AIC_NE_CaMK(i)   = Model_NE_CaMK.Metrics.Movement.AIC;
        if isfield(Model_NE_CaMK.Metrics.Movement,'R2')
            R2_NE_CaMK(i) = Model_NE_CaMK.Metrics.Movement.R2;
        end
    end

    % NE+ACh+CaMK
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
    elseif isfield(Model_NE_ACh_CaMK.Metrics,'Whisk') && strcmp(tr,'Whisk')
        rvals_NE_ACh_CaMK(i) = Model_NE_ACh_CaMK.Metrics.Whisk.r_total;
        AIC_NE_ACh_CaMK(i)   = Model_NE_ACh_CaMK.Metrics.Whisk.AIC;
        if isfield(Model_NE_ACh_CaMK.Metrics.Whisk,'R2')
            R2_NE_ACh_CaMK(i) = Model_NE_ACh_CaMK.Metrics.Whisk.R2;
        end
    elseif isfield(Model_NE_ACh_CaMK.Metrics,'Movement') && strcmp(tr,'Movement')
        rvals_NE_ACh_CaMK(i) = Model_NE_ACh_CaMK.Metrics.Movement.r_total;
        AIC_NE_ACh_CaMK(i)   = Model_NE_ACh_CaMK.Metrics.Movement.AIC;
        if isfield(Model_NE_ACh_CaMK.Metrics.Movement,'R2')
            R2_NE_ACh_CaMK(i) = Model_NE_ACh_CaMK.Metrics.Movement.R2;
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

% --- Subplot 1: r-values (both models as bars)
subplot(2,2,1); hold on;
for i = 1:nCond
    plot([xpos(i)-offset xpos(i)-offset], [0 rvals_NE_CaMK(i)], '-', ...
        'Color', COL_BLUE, 'LineWidth',12);
    plot([xpos(i)+offset xpos(i)+offset], [0 rvals_NE_ACh_CaMK(i)], '-', ...
        'Color', COL_ORANGE, 'LineWidth',12);
end
xlim([min(xpos)-startShift max(xpos)+startShift]);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('r');
title('r-values comparison');
axis square;
legend({'CaMK+NE','CaMK+NE+ACh'},'Location','northwest'); legend boxoff;

% --- Subplot 2: NE/CaMK ratio (only NE+CaMK as bars)
subplot(2,2,2); hold on;
for i = 1:nCond
    plot([xpos(i) xpos(i)], [0 ratio_NE_CaMK(i)], '-', ...
        'Color', COL_BLUE, 'LineWidth',12);
end
xlim([min(xpos)-startShift max(xpos)+startShift]);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('NE / CaMK');
title('Contribution ratio');
legend({'CaMK+NE'},'Location','northwest'); legend boxoff;
axis square;

% --- Subplot 3: AIC values (both models as bars)
subplot(2,2,3); hold on;
for i = 1:nCond
    plot([xpos(i)-offset xpos(i)-offset], [0 AIC_NE_CaMK(i)], '-', ...
        'Color', COL_BLUE, 'LineWidth',12);
    plot([xpos(i)+offset xpos(i)+offset], [0 AIC_NE_ACh_CaMK(i)], '-', ...
        'Color', COL_ORANGE, 'LineWidth',12);
end
xlim([min(xpos)-startShift max(xpos)+startShift]);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('AIC');
title('AIC comparison');
axis square;
legend({'CaMK+NE','CaMK+NE+ACh'},'Location','southwest'); legend boxoff;

% --- Subplot 4: R2 values (both models as bars)
subplot(2,2,4); hold on;
for i = 1:nCond
    plot([xpos(i)-offset xpos(i)-offset], [0 R2_NE_CaMK(i)], '-', ...
        'Color', COL_BLUE, 'LineWidth',12);
    plot([xpos(i)+offset xpos(i)+offset], [0 R2_NE_ACh_CaMK(i)], '-', ...
        'Color', COL_ORANGE, 'LineWidth',12);
end
xlim([min(xpos)-startShift max(xpos)+startShift]);
set(gca,'XTick',xpos,'XTickLabel',transitions,'XTickLabelRotation',45);
ylabel('R^2');
title('R^2 comparison');
axis square;
legend({'CaMK+NE','CaMK+NE+ACh'},'Location','southwest'); legend boxoff;

% Save
savefig('Model_Comparison_bars.fig');
print('-dpdf','-fillpage','Model_Comparison_bars.pdf');
print('-dpng','-r300','Model_Comparison_bars.png');
close
