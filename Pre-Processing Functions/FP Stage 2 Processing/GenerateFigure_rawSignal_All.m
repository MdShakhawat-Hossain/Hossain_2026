clc; close all

% Time in minutes
plotTime = (1:length(FiberData.NE.expCorrected.ZScored.F560)) / (FiberData.params.DataFs*60);

% Colors
COL_CBV  = [1 0 0];       % red        (F560)
COL_ISOS = [0.5 0 0.5];   % purple     (F405)
COL_GFP  = [0 0.6 0];     % green      (F465)

% -------- NE --------
t_ne    = plotTime(:);
cbv_ne  = FiberData.NE.expCorrected.ZScored.F560(:);
isos_ne = FiberData.NE.expCorrected.ZScored.F405(:);
gfp_ne  = FiberData.NE.expCorrected.ZScored.F465(:);

% -------- ACh --------
t_ach    = plotTime(:);   % same length assumed; change if different
cbv_ach  = FiberData.ACh.expCorrected.ZScored.F560(:);
isos_ach = FiberData.ACh.expCorrected.ZScored.F405(:);
gfp_ach  = FiberData.ACh.expCorrected.ZScored.F465(:);

% -------- Figure --------
fig = figure('Color','w','Name','Raw signals (Z)');

subplot(2,1,1); % NE
plot(t_ne, cbv_ne,  '-', 'Color', COL_CBV,  'LineWidth', 1.2); hold on
plot(t_ne, isos_ne, '-', 'Color', COL_ISOS, 'LineWidth', 1.1);
plot(t_ne, gfp_ne,  '-', 'Color', COL_GFP,  'LineWidth', 1.1);
xlabel('Time (min)'); ylabel('Z-score');
title('PFC');
xlim([35 50]);
legend({'CBV (F560)','Isosbestic (F405)','GFP (F465)'}, 'Location','northeast'); legend boxoff
box off

subplot(2,1,2); % ACh
plot(t_ach, cbv_ach,  '-', 'Color', COL_CBV,  'LineWidth', 1.2); hold on
plot(t_ach, isos_ach, '-', 'Color', COL_ISOS, 'LineWidth', 1.1);
plot(t_ach, gfp_ach,  '-', 'Color', COL_GFP,  'LineWidth', 1.1);
xlabel('Time (min)'); ylabel('Z-score');
title('Barrel Cortex');
xlim([35 50]);
legend({'CBV (F560)','Isosbestic (F405)','GFP (F465)'}, 'Location','northeast'); legend boxoff
box off

% -------- Save PDF --------
set(fig,'PaperPositionMode','auto','Renderer','painters');
outDir = fullfile(pwd,'fig_pdfs'); if ~exist(outDir,'dir'); mkdir(outDir); end
print(fig, fullfile(outDir,'NE_ACh_F560_F405_F465'), '-dpdf','-painters','-fillpage','-r600');
