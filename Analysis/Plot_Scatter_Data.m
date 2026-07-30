clear; clc; %close all

load('modelData.mat')
load('testData.mat')

conds = {'Stimulus','AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

% --- Color scheme ---
stimulusColor  = [0 0.7 0];          % bright green
awakeColor     = [0 0 0];            % black
nrem2awakeColor= [0.2 0.6 1];        % light blue
awake2nremColor= [0 0 0.6];          % dark blue
nrem2remColor  = [0 0.3 1];          % mid blue
remColor       = [0.8 0 0];          % red
rem2awakeColor = [0.5 0 0];          % darker red

%% =========================================================
% Figure 1: 2D subplots
% =========================================================
fig1 = figure('Position',[100 100 950 420]);

%% ---------- Subplot 1: NE vs CBV ----------
subplot(1,2,1); hold on;
legendHandles = []; legendLabels = {};

for c = 1:numel(conds)
    cond = conds{c};
    if cond == "Stimulus"
        h = scatter(modelData.train_NE, modelData.train_CBV, ...
            25, stimulusColor, 'filled','o');
        legendHandles(end+1) = h; legendLabels{end+1} = 'Stimulus';
    else
        NE  = testData.(cond).NE;
        CBV = testData.(cond).CBV;

        switch cond
            case 'AWAKEtoNREM'
                h1 = scatter(NE(1:900), CBV(1:900), 25, awakeColor, 'o','filled');
                h2 = scatter(NE(901:end), CBV(901:end), 25, awake2nremColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'AWAKE','NREM (after AWAKE)'}];
            case 'NREMtoAWAKE'
                h1 = scatter(NE(1:900), CBV(1:900), 25, nrem2awakeColor, 'o','filled');
                h2 = scatter(NE(901:end), CBV(901:end), 25, awakeColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'NREM (before AWAKE)','AWAKE'}];
            case 'NREMtoREM'
                h1 = scatter(NE(1:900), CBV(1:900), 25, nrem2remColor, 'o','filled');
                h2 = scatter(NE(901:end), CBV(901:end), 25, remColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'NREM (before REM)','REM (after NREM)'}];
            case 'REMtoAWAKE'
                h1 = scatter(NE(1:900), CBV(1:900), 25, rem2awakeColor, 'o','filled');
                h2 = scatter(NE(901:end), CBV(901:end), 25, awakeColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'REM (before AWAKE)','AWAKE'}];
        end
    end
end
xlabel('NE'); ylabel('CBV'); title('NE vs CBV');
axis square;
[legendHandles, ia] = unique(legendHandles,'stable');
legend(legendHandles, legendLabels(ia),'Location','bestoutside');

%% ---------- Subplot 2: CaMK vs CBV ----------
subplot(1,2,2); hold on;
legendHandles = []; legendLabels = {};

for c = 1:numel(conds)
    cond = conds{c};
    if cond == "Stimulus"
        h = scatter(modelData.train_CaMk, modelData.train_CBV, ...
            25, stimulusColor, 'filled','o');
        legendHandles(end+1) = h; legendLabels{end+1} = 'Stimulus';
    else
        CaMK = testData.(cond).CaMK;
        CBV  = testData.(cond).CBV;

        switch cond
            case 'AWAKEtoNREM'
                h1 = scatter(CaMK(1:900), CBV(1:900), 25, awakeColor, 'o','filled');
                h2 = scatter(CaMK(901:end), CBV(901:end), 25, awake2nremColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'AWAKE','NREM (after AWAKE)'}];
            case 'NREMtoAWAKE'
                h1 = scatter(CaMK(1:900), CBV(1:900), 25, nrem2awakeColor, 'o','filled');
                h2 = scatter(CaMK(901:end), CBV(901:end), 25, awakeColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'NREM (before AWAKE)','AWAKE'}];
            case 'NREMtoREM'
                h1 = scatter(CaMK(1:900), CBV(1:900), 25, nrem2remColor, 'o','filled');
                h2 = scatter(CaMK(901:end), CBV(901:end), 25, remColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'NREM (before REM)','REM (after NREM)'}];
            case 'REMtoAWAKE'
                h1 = scatter(CaMK(1:900), CBV(1:900), 25, rem2awakeColor, 'o','filled');
                h2 = scatter(CaMK(901:end), CBV(901:end), 25, awakeColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'REM (before AWAKE)','AWAKE'}];
        end
    end
end
xlabel('CaMK'); ylabel('CBV'); title('CaMK vs CBV');
axis square;
[legendHandles, ia] = unique(legendHandles,'stable');
legend(legendHandles, legendLabels(ia),'Location','bestoutside');

% Save figure as PNG + PDF
exportgraphics(fig1,'Figure1_2Dscatter.png','Resolution',300);
exportgraphics(fig1,'Figure1_2Dscatter.pdf','ContentType','image','Resolution',300);

%% =========================================================
% Figure 2: 3D Scatter (CBV, CaMK, NE)
% =========================================================
fig2 = figure('Position',[200 200 600 500]); 
hold on; grid on; view(45,30);
legendHandles = []; legendLabels = {};

for c = 1:numel(conds)
    cond = conds{c};
    if cond == "Stimulus"
        h = scatter3(modelData.train_CBV, modelData.train_CaMk, modelData.train_NE, ...
            25, stimulusColor, 'filled','o');
        legendHandles(end+1) = h; legendLabels{end+1} = 'Stimulus';
    else
        NE   = testData.(cond).NE;
        CBV  = testData.(cond).CBV;
        CaMK = testData.(cond).CaMK;

        switch cond
            case 'AWAKEtoNREM'
                h1 = scatter3(CBV(1:900), CaMK(1:900), NE(1:900), 25, awakeColor, 'o','filled');
                h2 = scatter3(CBV(901:end), CaMK(901:end), NE(901:end), 25, awake2nremColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'AWAKE','NREM (after AWAKE)'}];
            case 'NREMtoAWAKE'
                h1 = scatter3(CBV(1:900), CaMK(1:900), NE(1:900), 25, nrem2awakeColor, 'o','filled');
                h2 = scatter3(CBV(901:end), CaMK(901:end), NE(901:end), 25, awakeColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'NREM (before AWAKE)','AWAKE'}];
            case 'NREMtoREM'
                h1 = scatter3(CBV(1:900), CaMK(1:900), NE(1:900), 25, nrem2remColor, 'o','filled');
                h2 = scatter3(CBV(901:end), CaMK(901:end), NE(901:end), 25, remColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'NREM (before REM)','REM (after NREM)'}];
            case 'REMtoAWAKE'
                h1 = scatter3(CBV(1:900), CaMK(1:900), NE(1:900), 25, rem2awakeColor, 'o','filled');
                h2 = scatter3(CBV(901:end), CaMK(901:end), NE(901:end), 25, awakeColor, 'o','filled');
                legendHandles = [legendHandles h1 h2];
                legendLabels  = [legendLabels {'REM (before AWAKE)','AWAKE'}];
        end
    end
end

xlabel('CBV'); ylabel('CaMK'); zlabel('NE');
title('3D Scatter: CBV, CaMK, NE');
axis square;
[legendHandles, ia] = unique(legendHandles,'stable');
legend(legendHandles, legendLabels(ia),'Location','bestoutside');

% Save figure as PNG + PDF
exportgraphics(fig2,'Figure2_3Dscatter.png','Resolution',300);
exportgraphics(fig2,'Figure2_3Dscatter.pdf','ContentType','image','Resolution',300);

