function plot_CBVCorrectedSignal(expCorrectedData,CBVCorrectionData,Params,ScoringType)

figTime = (1:length(CBVCorrectionData.LH.F465)) / (Params.DataFs*60);

%% =================== STYLE ===================
FS = 10;
LW = 1.3;

col465_orig = [0 0 1];      % original 465 (both sides)

col560_RH   = [255 0 60]/255;         % RH 560
col560_LH   = [71 3 6]/255;           % LH 560

colNE       = [0.4660 0.6740 0.1880]; % RH corrected (NE)
colACh      = [0 0.4470 0.7410];      % LH corrected (ACh)

applyAx = @(ax) set(ax,'Box','off','TickDir','in','LineWidth',1,...
    'FontName','Arial','FontSize',FS);

styleLegend = @(lg) set(lg,'Box','off','FontSize',FS-1,'ItemTokenSize',[10 8]);

%% =================== FIGURE ===================
ImageCheck = figure('Color','w','Units','normalized','Position',[0.18 0.18 0.60 0.55], ...
    'PaperPositionMode','auto','Renderer','painters');

tl = tiledlayout(ImageCheck,2,1,'TileSpacing','compact','Padding','compact');

%% =================== RH ===================
ax1 = nexttile(tl,1);

rh465  = filtfilt(Params.sos_plot,Params.g_plot,expCorrectedData.RH.F465);
rh560  = filtfilt(Params.sos_plot,Params.g_plot,expCorrectedData.RH.F560);
rh465C = filtfilt(Params.sos_plot,Params.g_plot,CBVCorrectionData.RH.F465);

yyaxis(ax1,'left')
p1 = plot(figTime,rh465,'-','Color',col465_orig,'LineWidth',LW); hold on
p3 = plot(figTime,rh465C,'-','Color',colNE,'LineWidth',LW);
ylabel('\DeltaF/F (465)')

yyaxis(ax1,'right')
p2 = plot(figTime,rh560,'-','Color',col560_RH,'LineWidth',LW);
ylabel('\DeltaF/F (560)')

% axis colors
ax1.YAxis(1).Color = col465_orig;
ax1.YAxis(2).Color = col560_RH;

title(['Hemodynamic Contamination Correction'],'FontWeight','normal')
xlim([0 figTime(end)])
set(ax1,'XTickLabel',[])

lg1 = legend([p1 p2 p3],{'RH 465','RH 560','NE'},'Location','northwest');
styleLegend(lg1)

applyAx(ax1)

%% =================== LH ===================
ax2 = nexttile(tl,2);

lh465  = filtfilt(Params.sos_plot,Params.g_plot,expCorrectedData.LH.F465);
lh560  = filtfilt(Params.sos_plot,Params.g_plot,expCorrectedData.LH.F560);
lh465C = filtfilt(Params.sos_plot,Params.g_plot,CBVCorrectionData.LH.F465);

yyaxis(ax2,'left')
q1 = plot(figTime,lh465,'-','Color',col465_orig,'LineWidth',LW); hold on
q3 = plot(figTime,lh465C,'-','Color',colACh,'LineWidth',LW);
ylabel('\DeltaF/F (465)')

yyaxis(ax2,'right')
q2 = plot(figTime,lh560,'-','Color',col560_LH,'LineWidth',LW);
ylabel('\DeltaF/F (560)')

% axis colors
ax2.YAxis(1).Color = col465_orig;
ax2.YAxis(2).Color = col560_LH;

title(['Hemodynamic Contamination Correction'],'FontWeight','normal')
xlabel('Time (minutes)')
xlim([0 figTime(end)])

lg2 = legend([q1 q2 q3],{'LH 465','LH 560','ACh'},'Location','northwest');
styleLegend(lg2)

applyAx(ax2)

linkaxes([ax1 ax2],'x')

%% =================== SAVE ===================
outDir = fullfile('..','Figures','Corrections');
if ~isfolder(outDir), mkdir(outDir); end

exportgraphics(ImageCheck, ...
    fullfile(outDir,[Params.savepath ScoringType '_CBVCorrected.png']), ...
    'Resolution',300,'BackgroundColor','white');

close(ImageCheck)

end