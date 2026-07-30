clc; close all

plotTime = (1:length(FiberData.NE.expCorrected.ZScored.F560))/(FiberData.params.DataFs*60);

% ---------------- Colors ----------------
col_cbv        = [1 0 0];        % red (CBV/TRITC, F560)
col_gfp_raw    = [0.00 0.55 0.90]; % dark green (GFP F465)
col_gfp_corr   = [0.40 0.80 0.40]; % light green (GFP corrected F465)
col_right_axis = [0.00 0.60 0.00]; % yyaxis right color

% ---------------- Helpers ----------------
to_col = @(x) x(:);
align_common = @(t,varargin) deal( ...
    to_col(t(1:min(cellfun(@numel,[{t}, varargin])))), ...
    varargin{1}(1:min(cellfun(@numel,[{t}, varargin]))), ...
    varargin{2}(1:min(cellfun(@numel,[{t}, varargin]))), ...
    varargin{3}(1:min(cellfun(@numel,[{t}, varargin]))));

% If some inputs are row vectors, force column and trim safely later
t_in = to_col(plotTime);

% ========== Align NE panel inputs ==========
cbv_ne_in   = to_col(FiberData.NE.expCorrected.ZScored.F560);
gfp_ne_in   = to_col(FiberData.NE.expCorrected.ZScored.F465);
gfp_nec_in  = to_col(FiberData.NE.dFF0_z.F465);

L_ne = min([numel(t_in), numel(cbv_ne_in), numel(gfp_ne_in), numel(gfp_nec_in)]);
t_ne      = t_in(1:L_ne);
cbv_ne    = cbv_ne_in(1:L_ne);
gfp_ne    = gfp_ne_in(1:L_ne);
gfp_ne_c  = gfp_nec_in(1:L_ne);

% ========== Align ACh panel inputs ==========
cbv_ach_in  = to_col(FiberData.ACh.expCorrected.ZScored.F560);
gfp_ach_in  = to_col(FiberData.ACh.expCorrected.ZScored.F465);
gfp_achc_in = to_col(FiberData.ACh.dFF0_z.F465);

L_ach = min([numel(t_in), numel(cbv_ach_in), numel(gfp_ach_in), numel(gfp_achc_in)]);
t_ach     = t_in(1:L_ach);
cbv_ach   = cbv_ach_in(1:L_ach);
gfp_ach   = gfp_ach_in(1:L_ach);
gfp_ach_c = gfp_achc_in(1:L_ach);

% ---------------- Figure ----------------
fig = figure('Color','w','Name','CBV & GFP (Z-score)');

% -------- NE panel --------
subplot(2,1,1);

yyaxis left
h_cbv_ne = plot(t_ne, cbv_ne, '-', 'Color', col_cbv, 'LineWidth', 1.25); hold on
ylabel('CBV (Z-score)');
ax = gca; ax.YAxis(1).Color = col_cbv;

yyaxis right
h_gfp_ne      = plot(t_ne, gfp_ne,   '-', 'Color', col_gfp_raw,  'LineWidth', 1.25); hold on
h_gfp_ne_corr = plot(t_ne, gfp_ne_c, '-', 'Color', col_gfp_corr, 'LineWidth', 1.25);
ylabel('GFP (Z-score)');
ax.YAxis(2).Color = col_right_axis;
axis xy
set(gca,'Box','off')
xlim([35 50]); 
legend([h_cbv_ne, h_gfp_ne, h_gfp_ne_corr], ...
       {'CBV TRITC (F560)','GFP (F465)','GFP corrected (F465)'}, ...
       'Location','northeast'); legend boxoff
title('PFC')
% -------- ACh panel --------
subplot(2,1,2);

yyaxis left
h_cbv_ach = plot(t_ach, cbv_ach, '-', 'Color', col_cbv, 'LineWidth', 1.25); hold on
ylabel('CBV (Z-score)');
ax = gca; ax.YAxis(1).Color = col_cbv;

yyaxis right
h_gfp_ach      = plot(t_ach, gfp_ach,   '-', 'Color', col_gfp_raw,  'LineWidth', 1.25); hold on
h_gfp_ach_corr = plot(t_ach, gfp_ach_c, '-', 'Color', col_gfp_corr, 'LineWidth', 1.25);
ylabel('GFP (Z-score)');
ax.YAxis(2).Color = col_right_axis;
axis xy
xlabel('Time (min)');
title('Barrel Cortex')
set(gca,'Box','off')



xlim([35 50]); 
legend([h_cbv_ach, h_gfp_ach, h_gfp_ach_corr], ...
       {'CBV TRITC (F560)','GFP (F465)','GFP corrected (F465)'}, ...
       'Location','northeast'); legend boxoff

% ---------------- Export: full-screen, full-page, painters PDF ----------------
set(fig,'PaperPositionMode','auto','Renderer','painters');

outDir = fullfile(pwd,'fig_pdfs');
if ~exist(outDir,'dir'); mkdir(outDir); end

drawnow; % lock layout before print
print(fig, fullfile(outDir,'CBV_GFP_Zscore_fullscreen'), ...
      '-dpdf','-painters','-fillpage','-r600');
