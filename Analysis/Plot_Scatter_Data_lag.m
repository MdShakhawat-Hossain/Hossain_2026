clear; clc;  close all

load('modelData_O.mat')
load('testData.mat')
load('MovementData_O.mat')
load('WhiskData_O.mat')
load('optoData.mat')

conds = {'Stimulus','AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE','Movement','Whisk','Opto'};

% --- Color scheme ---
stimulusColor  = [0 0.7 0];          % bright green
awakeColor     = [0 0 0];            % black
nrem2awakeColor= [0.2 0.6 1];        % light blue
awake2nremColor= [0 0 0.6];          % dark blue
nrem2remColor  = [0 0.3 1];          % mid blue
remColor       = [0.8 0 0];          % red
rem2awakeColor = [0.5 0 0];          % darker red
moveColor      = [0.9 0.6 0];        % orange
whiskColor     = [0.6 0 0.6];        % purple
optoColor      = [0 0.5 0.5];        % teal

% --- Lag settings ---
fs = 30;         
lag_NE_sec = 0;   % 0.5s lag for NE
lag_CaMK_sec = 0; % 1s lag for CaMK
lag_NE   = round(lag_NE_sec*fs);  
lag_CaMK = round(lag_CaMK_sec*fs);   

applyLag = @(x,lag) [nan(lag,1); x(1:end-lag)];

%% =========================================================
% Figure 1: 2D subplots
% =========================================================
fig1 = figure('Position',[100 100 1100 420]);

%% ---------- Subplot 1: NE(lagged) vs CBV ----------
subplot(1,2,1); hold on;
legendHandles = []; legendLabels = {};

for c = 1:numel(conds)
    cond = conds{c};

    switch cond
        case "Stimulus"
            NE_lag = applyLag(modelData.train_NE,lag_NE);
            h = scatter(NE_lag, modelData.train_CBV, ...
                25, stimulusColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Stimulus';

        case 'Movement'
            NE_lag = applyLag(MovementData.Movement_NE(:),lag_NE);
            h = scatter(NE_lag, MovementData.Movement_CBV(:), ...
                25, moveColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Movement';

        case 'Whisk'
            NE_lag = applyLag(WhiskData.Whisk_NE(:),lag_NE);
            h = scatter(NE_lag, WhiskData.Whisk_CBV(:), ...
                25, whiskColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Whisk';

        case 'Opto'
            NE_lag = applyLag(optoData.opto_NE(:),lag_NE);
            h = scatter(NE_lag, optoData.opto_CBV(:), ...
                25, optoColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Opto';

        otherwise
            % Sleep transitions (same as before)
            NE  = testData.(cond).NE;
            CBV = testData.(cond).CBV;
            NE_lag = applyLag(NE,lag_NE);

            switch cond
                case 'AWAKEtoNREM'
                    h1 = scatter(NE_lag(1:900), CBV(1:900), 25, awakeColor, 'o','filled');
                    h2 = scatter(NE_lag(901:end), CBV(901:end), 25, awake2nremColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'AWAKE','NREM (after AWAKE)'}];
                case 'NREMtoAWAKE'
                    h1 = scatter(NE_lag(1:900), CBV(1:900), 25, nrem2awakeColor, 'o','filled');
                    h2 = scatter(NE_lag(901:end), CBV(901:end), 25, awakeColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'NREM (before AWAKE)','AWAKE'}];
                case 'NREMtoREM'
                    h1 = scatter(NE_lag(1:900), CBV(1:900), 25, nrem2remColor, 'o','filled');
                    h2 = scatter(NE_lag(901:end), CBV(901:end), 25, remColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'NREM (before REM)','REM (after NREM)'}];
                case 'REMtoAWAKE'
                    h1 = scatter(NE_lag(1:900), CBV(1:900), 25, rem2awakeColor, 'o','filled');
                    h2 = scatter(NE_lag(901:end), CBV(901:end), 25, awakeColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'REM (before AWAKE)','AWAKE'}];
            end
    end
end
xlabel(sprintf('NE (lagged %.2f s)', lag_NE_sec)); ylabel('CBV'); title('NE vs CBV');
axis square;
[legendHandles, ia] = unique(legendHandles,'stable');
legend(legendHandles, legendLabels(ia),'Location','bestoutside');

%% ---------- Subplot 2: CaMK(lagged) vs CBV ----------
subplot(1,2,2); hold on;
legendHandles = []; legendLabels = {};

for c = 1:numel(conds)
    cond = conds{c};

    switch cond
        case "Stimulus"
            CaMK_lag = applyLag(modelData.train_CaMk,lag_CaMK);
            h = scatter(CaMK_lag, modelData.train_CBV, ...
                25, stimulusColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Stimulus';

        case 'Movement'
            CaMK_lag = applyLag(MovementData.Movement_CaMk(:),lag_CaMK);
            h = scatter(CaMK_lag, MovementData.Movement_CBV(:), ...
                25, moveColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Movement';

        case 'Whisk'
            CaMK_lag = applyLag(WhiskData.Whisk_CaMk(:),lag_CaMK);
            h = scatter(CaMK_lag, WhiskData.Whisk_CBV(:), ...
                25, whiskColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Whisk';

        case 'Opto'
            CaMK_lag = applyLag(optoData.opto_CaMK(:),lag_CaMK);
            h = scatter(CaMK_lag, optoData.opto_CBV(:), ...
                25, optoColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Opto';

        otherwise
            CaMK = testData.(cond).CaMK;
            CBV  = testData.(cond).CBV;
            CaMK_lag = applyLag(CaMK,lag_CaMK);

            switch cond
                case 'AWAKEtoNREM'
                    h1 = scatter(CaMK_lag(1:900), CBV(1:900), 25, awakeColor, 'o','filled');
                    h2 = scatter(CaMK_lag(901:end), CBV(901:end), 25, awake2nremColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'AWAKE','NREM (after AWAKE)'}];
                case 'NREMtoAWAKE'
                    h1 = scatter(CaMK_lag(1:900), CBV(1:900), 25, nrem2awakeColor, 'o','filled');
                    h2 = scatter(CaMK_lag(901:end), CBV(901:end), 25, awakeColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'NREM (before AWAKE)','AWAKE'}];
                case 'NREMtoREM'
                    h1 = scatter(CaMK_lag(1:900), CBV(1:900), 25, nrem2remColor, 'o','filled');
                    h2 = scatter(CaMK_lag(901:end), CBV(901:end), 25, remColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'NREM (before REM)','REM (after NREM)'}];
                case 'REMtoAWAKE'
                    h1 = scatter(CaMK_lag(1:900), CBV(1:900), 25, rem2awakeColor, 'o','filled');
                    h2 = scatter(CaMK_lag(901:end), CBV(901:end), 25, awakeColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'REM (before AWAKE)','AWAKE'}];
            end
    end
end
xlabel(sprintf('CaMKIIa (lagged %.2f s)', lag_CaMK_sec)); ylabel('CBV'); title('CaMK vs CBV');
axis square;
[legendHandles, ia] = unique(legendHandles,'stable');
legend(legendHandles, legendLabels(ia),'Location','bestoutside');

exportgraphics(fig1,'Figure1_2Dscatter_all.png','Resolution',300);

%% =========================================================
% Figure 2: 3D Scatter (X=CBV, Y=CaMK lagged, Z=NE lagged)
% =========================================================
fig2 = figure('Position',[200 200 600 500]); hold on; grid on; view(45,30);
legendHandles = []; legendLabels = {};

for c = 1:numel(conds)
    cond = conds{c};

    switch cond
        case "Stimulus"
            NE_lag   = applyLag(modelData.train_NE,lag_NE);
            CaMK_lag = applyLag(modelData.train_CaMk,lag_CaMK);
            h = scatter3(modelData.train_CBV, CaMK_lag, NE_lag, ...
                25, stimulusColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Stimulus';

        case 'Movement'
            NE_lag   = applyLag(MovementData.Movement_NE(:),lag_NE);
            CaMK_lag = applyLag(MovementData.Movement_CaMk(:),lag_CaMK);
            h = scatter3(MovementData.Movement_CBV(:), CaMK_lag, NE_lag, ...
                25, moveColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Movement';

        case 'Whisk'
            NE_lag   = applyLag(WhiskData.Whisk_NE(:),lag_NE);
            CaMK_lag = applyLag(WhiskData.Whisk_CaMk(:),lag_CaMK);
            h = scatter3(WhiskData.Whisk_CBV(:), CaMK_lag, NE_lag, ...
                25, whiskColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Whisk';

        case 'Opto'
            NE_lag   = applyLag(optoData.opto_NE(:),lag_NE);
            CaMK_lag = applyLag(optoData.opto_CaMK(:),lag_CaMK);
            h = scatter3(optoData.opto_CBV(:), CaMK_lag, NE_lag, ...
                25, optoColor, 'filled','o');
            legendHandles(end+1) = h; legendLabels{end+1} = 'Opto';

        otherwise
            NE   = testData.(cond).NE;
            CBV  = testData.(cond).CBV;
            CaMK = testData.(cond).CaMK;

            NE_lag   = applyLag(NE,lag_NE);
            CaMK_lag = applyLag(CaMK,lag_CaMK);

            switch cond
                case 'AWAKEtoNREM'
                    h1 = scatter3(CBV(1:900), CaMK_lag(1:900), NE_lag(1:900), 25, awakeColor, 'o','filled');
                    h2 = scatter3(CBV(901:end), CaMK_lag(901:end), NE_lag(901:end), 25, awake2nremColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'AWAKE','NREM (after AWAKE)'}];
                case 'NREMtoAWAKE'
                    h1 = scatter3(CBV(1:900), CaMK_lag(1:900), NE_lag(1:900), 25, nrem2awakeColor, 'o','filled');
                    h2 = scatter3(CBV(901:end), CaMK_lag(901:end), NE_lag(901:end), 25, awakeColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'NREM (before AWAKE)','AWAKE'}];
                case 'NREMtoREM'
                    h1 = scatter3(CBV(1:900), CaMK_lag(1:900), NE_lag(1:900), 25, nrem2remColor, 'o','filled');
                    h2 = scatter3(CBV(901:end), CaMK_lag(901:end), NE_lag(901:end), 25, remColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'NREM (before REM)','REM (after NREM)'}];
                case 'REMtoAWAKE'
                    h1 = scatter3(CBV(1:900), CaMK_lag(1:900), NE_lag(1:900), 25, rem2awakeColor, 'o','filled');
                    h2 = scatter3(CBV(901:end), CaMK_lag(901:end), NE_lag(901:end), 25, awakeColor, 'o','filled');
                    legendHandles = [legendHandles h1 h2];
                    legendLabels  = [legendLabels {'REM (before AWAKE)','AWAKE'}];
            end
    end
end

xlabel('CBV'); 
ylabel(sprintf('CaMKIIa (lagged %.2f s)', lag_CaMK_sec)); 
zlabel(sprintf('NE (lagged %.2f s)', lag_NE_sec));
title('3D Scatter: CBV, CaMK lagged, NE lagged');
axis square;
[legendHandles, ia] = unique(legendHandles,'stable');
legend(legendHandles, legendLabels(ia),'Location','bestoutside');

exportgraphics(fig2,'Figure2_3Dscatter_all.png','Resolution',300);
