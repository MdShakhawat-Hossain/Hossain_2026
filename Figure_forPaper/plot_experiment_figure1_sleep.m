%% plot_experiment_EMG_Whisk_Pupil_ECoG
% Normal script
% Assumes SpecData and ProcData already exist in workspace

clc; close all

%% ==================== USER CONTROLS ====================
saveDir = pwd;

baseName_full = 'experiment_EMG_Whisk_Pupil_ECoG_full';
baseName_zoom = 'experiment_EMG_Whisk_Pupil_ECoG_35to45min';

resample_rate = 5;   % Hz

% Full figure x-range
XLIM_FULL = [0, ProcData.notes.trialDuration_sec/60];

% Zoom figure x-range
XLIM_ZOOM = [35, 45];

% Tick spacing
XTICK_STEP_FULL = 5;
XTICK_STEP_ZOOM = 1;

% Sleep bar thickness
STRIP_FRAC = 0.80;

% Sleep bar toggle
showSleepBarFull = false;   % <-- set true/false for the main figure
showSleepBarZoom = true;   % keep true for the 10-minute figure

%% ==================== COLORS ====================
colEMG   = [0.10 0.10 0.10];
colPupil = [164 0 0]/255;

if exist('colors','file') == 2
    colWhisk = colors('dark pink');
else
    colWhisk = [0.78 0.20 0.51];
end

colAwake = [0 64 64]/255;
colNREM  = [0 174 239]/255;
colREM   = [190 30 45]/255;

%% ==================== FONT / STYLE ====================
fontName      = 'Arial';
fontSizeAx    = 18;
fontSizeLab   = 18;
fontSizeTitle = 18;
fontSizeLeg   = 18;
lwMain        = 1;

%% ==================== RESAMPLE ONLY ====================
FsIn = ProcData.notes.dsFs;

whiskerAngle_rs = resample(ProcData.data.whiskerAngle(:),    resample_rate, FsIn);
pupilZ_rs       = resample(ProcData.data.Pupil.zDiameter(:), resample_rate, FsIn);
emgPower_rs     = resample(ProcData.data.EMG.emg(:),         resample_rate, FsIn);

%% ==================== TIME (minutes) ====================
t = (0:numel(emgPower_rs)-1)./(resample_rate*60);

L = min([numel(t), numel(whiskerAngle_rs), numel(pupilZ_rs), numel(emgPower_rs)]);
t = t(1:L);

whiskerAngle_rs = whiskerAngle_rs(1:L);
pupilZ_rs       = pupilZ_rs(1:L);
emgPower_rs     = emgPower_rs(1:L);

%% ==================== SLEEP (5 s bins) ====================
AwakeStage = double(ProcData.sleep.logicals.Manual.awakeLogical);
NREMStage  = double(ProcData.sleep.logicals.Manual.nremLogical);
REMStage   = double(ProcData.sleep.logicals.Manual.remLogical);

AwakeStage(AwakeStage==0) = nan;
NREMStage(NREMStage==0)   = nan;
REMStage(REMStage==0)     = nan;

SleepDummy   = 1:5:ProcData.notes.trialDuration_sec;
timeVecSleep = SleepDummy/60;     % minutes
binDurMin    = 5/60;

stageVec = nan(size(timeVecSleep));
stageVec(~isnan(AwakeStage)) = 1;
stageVec(~isnan(NREMStage))  = 2;
stageVec(~isnan(REMStage))   = 3;

%% ==================== SPECTROGRAM (PRECOMPUTED) ====================
cortical_LHnormS = SpecData.cortical_LH.normS .* 100;
T = SpecData.cortical_LH.T;   % seconds
F = SpecData.cortical_LH.F;   % Hz

%% ==================== FIGURE 1: FULL RECORDING ====================
if ~isfolder(saveDir)
    mkdir(saveDir);
end

figFull = figure('Color','w');
set(figFull,'Units','normalized','OuterPosition',[0 0 1 1]);   % full screen

tl1 = tiledlayout(figFull,4,1,'TileSpacing','compact','Padding','compact');

xTicksFull = XLIM_FULL(1):XTICK_STEP_FULL:floor(XLIM_FULL(2));
if isempty(xTicksFull)
    xTicksFull = XLIM_FULL;
elseif xTicksFull(end) ~= XLIM_FULL(2)
    xTicksFull = [xTicksFull XLIM_FULL(2)];
end

% EMG
ax1 = nexttile(tl1,1);
h1 = plot(ax1, t, emgPower_rs, 'Color', colEMG, 'LineWidth', lwMain);
ylabel(ax1,'EMG Power','FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax1,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull);
lg1 = legend(ax1,h1,'EMG Power','Location','northeast');
styleLegendSimple(lg1,fontName,fontSizeLeg);
ax1.XTickLabel = [];

% Whisk
ax2 = nexttile(tl1,2);
h2 = plot(ax2, t, whiskerAngle_rs, 'Color', colWhisk, 'LineWidth', lwMain);
ylabel(ax2,'Whisk (deg)','FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax2,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull);
lg2 = legend(ax2,h2,'Whisker Angle','Location','northeast');
styleLegendSimple(lg2,fontName,fontSizeLeg);
ax2.XTickLabel = [];

% Pupil
ax3 = nexttile(tl1,3);
h3 = plot(ax3, t, pupilZ_rs, 'Color', colPupil, 'LineWidth', lwMain);
ylabel(ax3,'Pupil (Z)','FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax3,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull);
lg3 = legend(ax3,h3,'Pupil Diameter','Location','northeast');
styleLegendSimple(lg3,fontName,fontSizeLeg);
ax3.XTickLabel = [];

% Spectrogram
ax4 = nexttile(tl1,4);
if exist('Semilog_ImageSC','file') == 2
    axes(ax4);
    Semilog_ImageSC(T/60, F, cortical_LHnormS, 'y');
    axis(ax4,'xy');
else
    imagesc(ax4, T/60, F, cortical_LHnormS);
    axis(ax4,'xy');
    set(ax4,'YScale','log');
end
colormap(ax4, parula);
caxis(ax4,[-100 100]);
yticks(ax4,[4 8 15 30 100]);
ylim(ax4,[1.5 59]);
ylabel(ax4,'Frequency (Hz)','FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
xlabel(ax4,'Time (minutes)','FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax4,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull);

drawnow;
linkaxes([ax1 ax2 ax3 ax4],'x');

if showSleepBarFull
    drawnow;
    addSleepBarTitleMargin(ax1, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
    addSleepBarTitleMargin(ax2, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
    addSleepBarTitleMargin(ax3, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
    addSleepBarTitleMargin(ax4, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
end

drawnow;
set(findall(figFull,'-property','FaceAlpha'),'FaceAlpha',1);
set(findall(figFull,'-property','EdgeAlpha'),'EdgeAlpha',1);

pngFileFull = fullfile(saveDir, [baseName_full '.png']);
print(figFull,'-dpng','-r300', pngFileFull);

%% ==================== FIGURE 2: ZOOM 35 TO 45 MIN ====================
figZoom = figure('Color','w');
set(figZoom,'Units','normalized','OuterPosition',[0 0 1 1]);   % full screen

tl2 = tiledlayout(figZoom,4,1,'TileSpacing','compact','Padding','compact');

xTicksZoom = XLIM_ZOOM(1):XTICK_STEP_ZOOM:XLIM_ZOOM(2);
xTickLabelsZoom = string(xTicksZoom - XLIM_ZOOM(1));   % start at 0

% EMG
ax1z = nexttile(tl2,1);
h1z = plot(ax1z, t, emgPower_rs, 'Color', colEMG, 'LineWidth', lwMain);
ylabel(ax1z,'EMG Power','FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax1z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom);
xticklabels(ax1z, xTickLabelsZoom);
lg1z = legend(ax1z,h1z,'EMG Power','Location','northeast');
styleLegendSimple(lg1z,fontName,fontSizeLeg);
ax1z.XTickLabel = [];

% Whisk
ax2z = nexttile(tl2,2);
h2z = plot(ax2z, t, whiskerAngle_rs, 'Color', colWhisk, 'LineWidth', lwMain);
ylabel(ax2z,'Whisk (deg)','FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax2z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom);
xticklabels(ax2z, xTickLabelsZoom);
lg2z = legend(ax2z,h2z,'Whisker Angle','Location','northeast');
styleLegendSimple(lg2z,fontName,fontSizeLeg);
ax2z.XTickLabel = [];

% Pupil
ax3z = nexttile(tl2,3);
h3z = plot(ax3z, t, pupilZ_rs, 'Color', colPupil, 'LineWidth', lwMain);
ylabel(ax3z,'Pupil (Z)','FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax3z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom);
xticklabels(ax3z, xTickLabelsZoom);
lg3z = legend(ax3z,h3z,'Pupil Diameter','Location','northeast');
styleLegendSimple(lg3z,fontName,fontSizeLeg);
ax3z.XTickLabel = [];

% Spectrogram
ax4z = nexttile(tl2,4);
if exist('Semilog_ImageSC','file') == 2
    axes(ax4z);
    Semilog_ImageSC(T/60, F, cortical_LHnormS, 'y');
    axis(ax4z,'xy');
else
    imagesc(ax4z, T/60, F, cortical_LHnormS);
    axis(ax4z,'xy');
    set(ax4z,'YScale','log');
end
colormap(ax4z, parula);
caxis(ax4z,[-100 100]);
yticks(ax4z,[4 8 15 30 100]);
ylim(ax4z,[1.5 59]);
ylabel(ax4z,'Frequency (Hz)','FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
xlabel(ax4z,'Time from start (min)','FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax4z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom);
xticklabels(ax4z, xTickLabelsZoom);

drawnow;
linkaxes([ax1z ax2z ax3z ax4z],'x');

if showSleepBarZoom
    drawnow;
    addSleepBarTitleMargin(ax1z, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
    addSleepBarTitleMargin(ax2z, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
    addSleepBarTitleMargin(ax3z, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
    addSleepBarTitleMargin(ax4z, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
end

drawnow;
set(findall(figZoom,'-property','FaceAlpha'),'FaceAlpha',1);
set(findall(figZoom,'-property','EdgeAlpha'),'EdgeAlpha',1);

pngFileZoom = fullfile(saveDir, [baseName_zoom '.png']);
print(figZoom,'-dpng','-r300', pngFileZoom);

%% ==================== LOCAL FUNCTIONS ====================
function styleLegendSimple(lgd,fontName,fontSizeLeg)
    set(lgd,...
        'Box','off',...
        'FontName',fontName,...
        'FontSize',fontSizeLeg,...
        'Orientation','horizontal');
    try
        lgd.NumColumns = numel(lgd.String);
    catch
    end
    try
        lgd.ItemTokenSize = [10,8];
    catch
    end
end

function addSleepBarTitleMargin(axh, fracOfTitleMargin, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM)
    if nargin < 2 || isempty(fracOfTitleMargin)
        fracOfTitleMargin = 0.8;
    end

    fig = ancestor(axh,'figure');
    drawnow;

    oldUnits = axh.Units;
    axh.Units = 'normalized';
    pos   = axh.Position;
    outer = axh.OuterPosition;
    axh.Units = oldUnits;

    posTop   = pos(2) + pos(4);
    outerTop = outer(2) + outer(4);
    topMargin = outerTop - posTop;

    minMargin = 0.012;
    if topMargin < minMargin
        oldUnits = axh.Units;
        axh.Units = 'normalized';
        pos2 = axh.Position;
        shrink = (minMargin - topMargin) + 0.004;
        pos2(4) = max(0.05, pos2(4) - shrink);
        axh.Position = pos2;
        axh.Units = oldUnits;

        drawnow;

        oldUnits = axh.Units;
        axh.Units = 'normalized';
        pos   = axh.Position;
        outer = axh.OuterPosition;
        axh.Units = oldUnits;

        posTop   = pos(2) + pos(4);
        outerTop = outer(2) + outer(4);
        topMargin = max(outerTop - posTop, minMargin);
    end

    barH = max(0.008, min(topMargin * fracOfTitleMargin, 0.03));
    gap  = max(0.001, (topMargin - barH) * 0.5);

    barX = pos(1);
    barY = posTop + gap;
    barW = pos(3);

    tagPrefix = sprintf('SleepBar_%0.6f_', double(axh));
    anns = findall(fig,'Type','annotation');
    for k = 1:numel(anns)
        if isprop(anns(k),'Tag') && startsWith(anns(k).Tag, tagPrefix)
            delete(anns(k));
        end
    end

    xMin = axh.XLim(1);
    xMax = axh.XLim(2);
    if xMax <= xMin
        return
    end

    for ii = 1:numel(stageVec)
        st = stageVec(ii);
        if ~isnan(st)
            switch st
                case 1, c = colAwake;
                case 2, c = colNREM;
                case 3, c = colREM;
                otherwise, continue
            end

            x0 = timeVecSleep(ii);
            x1 = x0 + binDurMin;

            if x1 < xMin || x0 > xMax
                continue
            end
            x0 = max(x0, xMin);
            x1 = min(x1, xMax);

            xn0 = (x0 - xMin) / (xMax - xMin);
            xn1 = (x1 - xMin) / (xMax - xMin);

            rectPos = [barX + barW*xn0, barY, barW*(xn1 - xn0), barH];

            a = annotation(fig,'rectangle', rectPos, ...
                'FaceColor', c, 'EdgeColor','none');
            a.Tag = sprintf('%s%06d', tagPrefix, ii);
        end
    end
end