%% plot_Pupil_CaMKIIa_CBV_Spectrogram_OptoSleep
% Assumes SpecData and ProcData already exist in workspace
%
% Updated:
%   - Searches ONLY for ProcData.data.stimulations.OptoStim
%   - Adds OptoStim START and END vertical lines
%   - END line = START + 5 sec
%   - Keeps original Pupil/CaMKIIa/CBV/Spectrogram/Sleep-bar behavior intact

clc;
close all

%% ==================== USER CONTROLS ====================
saveDir = pwd;

baseName_full = 'experiment_Pupil_CaMKIIa_CBV_Spec_full';
baseName_zoom = 'experiment_Pupil_CaMKIIa_CBV_Spec_10min';

resample_rate = 10;   % Hz

% Zoom figure x-range (minutes)
XLIM_ZOOM = [15 27];

% Tick spacing
XTICK_STEP_FULL = 5;
XTICK_STEP_ZOOM = 1;

% Sleep bar thickness
STRIP_FRAC = 0.80;

% Show sleep bars
showSleepBarFull = true;
showSleepBarZoom = true;

% --------------------------
% Filtering controls
% --------------------------
useLowpassCaMKIIa = true;
useLowpassCBV     = true;

Fc_CaMKIIa = 1;   % Hz
Fc_CBV     = 1;   % Hz
filtOrd    = 3;

% Optional median filter for pupil only
useMedianFilterPupil = false;
medFiltWinSec        = 1;

% --------------------------
% OptoStim start/end line controls
% --------------------------
showOptoStimLines = true;

optoStimDurationSec = 5;          % end line = start + 5 s

colOptoStimStart = [0 0 0];       % magenta start line
colOptoStimEnd   = [0.35 0 0.35]; % darker magenta end line

optoStimLineWidth = 1.0;
optoStimStartStyle = '-';
optoStimEndStyle   = '--';

%% ==================== COLORS ====================
colPupil = [164 0 0]/255;
colNE    = [0.53 0.30 0.62];
colCBV   = [255 0 60]/255;

colAwake = [0 64 64]/255;
colNREM  = [0 174 239]/255;
colREM   = [190 30 45]/255;

%% ==================== FONT / STYLE ====================
fontName    = 'Arial';
fontSizeAx  = 14;
fontSizeLab = 16;
fontSizeLeg = 16;
lwMain      = 0.5;

%% ==================== BASIC INFO ====================
FsIn = ProcData.notes.dsFs;
XLIM_FULL = [0, ProcData.notes.trialDuration_sec/60];

%% ==================== LOAD / RESAMPLE SIGNALS ====================
% ----- Pupil -----
if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
    pupil_raw = ProcData.data.Pupil.zDiameter(:);
elseif isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'Diameter')
    pupil_raw = ProcData.data.Pupil.Diameter(:);
else
    error('Could not find pupil data in ProcData.data.Pupil.zDiameter or Diameter.');
end

% ----- NE GFP, but label as CaMKIIa -----
if isfield(ProcData.data,'GFP') && isfield(ProcData.data.GFP,'P_NE_E')
    gfp_raw = ProcData.data.GFP.P_NE_E(:);
elseif isfield(ProcData.data,'GFP') && isfield(ProcData.data.GFP,'P_NE')
    gfp_raw = ProcData.data.GFP.P_NE(:);
else
    error('Could not find NE GFP data in ProcData.data.GFP.P_NE_E or P_NE.');
end

% ----- CBV NE, label as CBV -----
if isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_NE_E')
    cbv_raw = ProcData.data.CBV.P_NE_E(:);
elseif isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_NE')
    cbv_raw = ProcData.data.CBV.P_NE(:);
else
    error('Could not find CBV NE data in ProcData.data.CBV.P_NE_E or P_NE.');
end

pupil_rs = resample(pupil_raw, resample_rate, FsIn);
gfp_rs   = resample(gfp_raw,   resample_rate, FsIn);
cbv_rs   = resample(cbv_raw,   resample_rate, FsIn);

%% ==================== TIME (minutes) ====================
t = (0:numel(pupil_rs)-1)./(resample_rate*60);

L = min([numel(t), numel(pupil_rs), numel(gfp_rs), numel(cbv_rs)]);
t = t(1:L);
pupil_rs = pupil_rs(1:L);
gfp_rs   = gfp_rs(1:L);
cbv_rs   = cbv_rs(1:L);

%% ==================== FILTERING ====================
% Optional median filter for pupil
if useMedianFilterPupil
    w = round(resample_rate*medFiltWinSec);
    if mod(w,2)==0
        w = w + 1;
    end
    pupil_rs = medfilt1(pupil_rs,w,'omitnan','truncate');
end

% Separate low-pass for CaMKIIa
if useLowpassCaMKIIa
    [bGFP,aGFP] = butter(filtOrd, Fc_CaMKIIa/(resample_rate/2), 'low');
    gfp_rs = filtfilt(bGFP, aGFP, gfp_rs);
end

% Separate low-pass for CBV
if useLowpassCBV
    [bCBV,aCBV] = butter(filtOrd, Fc_CBV/(resample_rate/2), 'low');
    cbv_rs = filtfilt(bCBV, aCBV, cbv_rs);
end

%% ==================== SLEEP (5 s bins) ====================
AwakeStage = double(ProcData.sleep.logicals.Manual.awakeLogical);
NREMStage  = double(ProcData.sleep.logicals.Manual.nremLogical);
REMStage   = double(ProcData.sleep.logicals.Manual.remLogical);

AwakeStage(AwakeStage==0) = nan;
NREMStage(NREMStage==0)   = nan;
REMStage(REMStage==0)     = nan;

SleepDummy   = 1:5:ProcData.notes.trialDuration_sec;
timeVecSleep = SleepDummy/60;   % minutes
binDurMin    = 5/60;

stageVec = nan(size(timeVecSleep));
stageVec(~isnan(AwakeStage)) = 1;
stageVec(~isnan(NREMStage))  = 2;
stageVec(~isnan(REMStage))   = 3;

%% ==================== SPECTROGRAM ====================
if isfield(SpecData,'cortical_LH') && ...
        isfield(SpecData.cortical_LH,'normS') && ...
        isfield(SpecData.cortical_LH,'T') && ...
        isfield(SpecData.cortical_LH,'F')
    cortical_normS = SpecData.cortical_LH.normS .* 100;
    T = SpecData.cortical_LH.T;
    F = SpecData.cortical_LH.F;
elseif isfield(SpecData,'cortical_RH') && ...
        isfield(SpecData.cortical_RH,'normS') && ...
        isfield(SpecData.cortical_RH,'T') && ...
        isfield(SpecData.cortical_RH,'F')
    cortical_normS = SpecData.cortical_RH.normS .* 100;
    T = SpecData.cortical_RH.T;
    F = SpecData.cortical_RH.F;
else
    error('Could not find spectrogram data in SpecData.cortical_LH or cortical_RH.');
end

%% ==================== OPTOSTIM TIMES ====================
% Search ONLY for OptoStim in ProcData.data.stimulations.
OptoStim_sec = [];

if isfield(ProcData.data,'stimulations') && ...
        isfield(ProcData.data.stimulations,'OptoStim')
    OptoStim_sec = ProcData.data.stimulations.OptoStim(:);
    OptoStim_sec = OptoStim_sec(isfinite(OptoStim_sec) & OptoStim_sec >= 0);
    OptoStim_sec = unique(OptoStim_sec);
end

%% ==================== MAKE SAVE DIR ====================
if ~isfolder(saveDir)
    mkdir(saveDir);
end

%% ==================== FIGURE 1: FULL RECORDING ====================
figFull = figure('Color','w');

xTicksFull = XLIM_FULL(1):XTICK_STEP_FULL:floor(XLIM_FULL(2));
if isempty(xTicksFull)
    xTicksFull = XLIM_FULL;
elseif xTicksFull(end) ~= XLIM_FULL(2)
    xTicksFull = [xTicksFull XLIM_FULL(2)];
end

% ----- Pupil -----
ax1 = subplot(4,1,1);
h1 = plot(ax1, t, pupil_rs, 'Color', colPupil, 'LineWidth', lwMain);
hold(ax1,'on')
ylabel(ax1,'Pupil diameter', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax1,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull,...
    'TickLabelInterpreter','none');
ax1.XTickLabelRotation = 0;
lg1 = legend(ax1,h1,'Pupil','Location','northeast');
styleLegendSimple(lg1,fontName,fontSizeLeg);
ax1.XTickLabel = [];
drawnow;

addOptoStimStartEndLines(ax1, OptoStim_sec, optoStimDurationSec, ...
    showOptoStimLines, colOptoStimStart, colOptoStimEnd, ...
    optoStimLineWidth, optoStimStartStyle, optoStimEndStyle);

% ----- CaMKIIa -----
ax2 = subplot(4,1,2);
h2 = plot(ax2, t, gfp_rs, 'Color', colNE, 'LineWidth', lwMain);
hold(ax2,'on')
ylabel(ax2,'CaMKIIa \DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax2,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull,...
    'TickLabelInterpreter','none');
ax2.XTickLabelRotation = 0;
lg2 = legend(ax2,h2,'CaMKIIa','Location','northeast');
styleLegendSimple(lg2,fontName,fontSizeLeg);
ax2.XTickLabel = [];
drawnow;

addOptoStimStartEndLines(ax2, OptoStim_sec, optoStimDurationSec, ...
    showOptoStimLines, colOptoStimStart, colOptoStimEnd, ...
    optoStimLineWidth, optoStimStartStyle, optoStimEndStyle);

% ----- CBV -----
ax3 = subplot(4,1,3);
h3 = plot(ax3, t, cbv_rs, 'Color', colCBV, 'LineWidth', lwMain);
hold(ax3,'on')
ylabel(ax3,'CBV \DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax3,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull,...
    'TickLabelInterpreter','none');
ax3.XTickLabelRotation = 0;
lg3 = legend(ax3,h3,'CBV','Location','northeast');
styleLegendSimple(lg3,fontName,fontSizeLeg);
ax3.XTickLabel = [];
drawnow;

addOptoStimStartEndLines(ax3, OptoStim_sec, optoStimDurationSec, ...
    showOptoStimLines, colOptoStimStart, colOptoStimEnd, ...
    optoStimLineWidth, optoStimStartStyle, optoStimEndStyle);

% ----- Spectrogram -----
ax4 = subplot(4,1,4);
if exist('Semilog_ImageSC','file') == 2
    axes(ax4);
    Semilog_ImageSC(T/60, F, cortical_normS, 'y');
    axis(ax4,'xy');
else
    imagesc(ax4, T/60, F, cortical_normS);
    axis(ax4,'xy');
    set(ax4,'YScale','log');
end
colormap(ax4, parula);
caxis(ax4,[-100 100]);
yticks(ax4,[4 8 15 30 100]);
ylim(ax4,[1.5 59]);
ylabel(ax4,'Freq (Hz)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
xlabel(ax4,'Time (minutes)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax4,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull,...
    'TickLabelInterpreter','none');
ax4.XTickLabelRotation = 0;

drawnow;

addOptoStimStartEndLines(ax4, OptoStim_sec, optoStimDurationSec, ...
    showOptoStimLines, colOptoStimStart, colOptoStimEnd, ...
    optoStimLineWidth, optoStimStartStyle, optoStimEndStyle);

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

%% ==================== FIGURE 2: ZOOM ====================
figZoom = figure('Color','w');

xTicksZoom = XLIM_ZOOM(1):XTICK_STEP_ZOOM:XLIM_ZOOM(2);
xTickLabelsZoom = arrayfun(@num2str, (xTicksZoom - XLIM_ZOOM(1)), 'UniformOutput', false);

% ----- Pupil -----
ax1z = subplot(4,1,1);
h1z = plot(ax1z, t, pupil_rs, 'Color', colPupil, 'LineWidth', lwMain);
hold(ax1z,'on')
ylabel(ax1z,'\Delta Z', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax1z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom,...
    'TickLabelInterpreter','none');
ax1z.XTickLabelRotation = 0;
xticklabels(ax1z, xTickLabelsZoom);
lg1z = legend(ax1z,h1z,'Pupil Diameter','Location','northeast');
styleLegendSimple(lg1z,fontName,fontSizeLeg);
ax1z.XTickLabel = [];
drawnow;

addOptoStimStartEndLines(ax1z, OptoStim_sec, optoStimDurationSec, ...
    showOptoStimLines, colOptoStimStart, colOptoStimEnd, ...
    optoStimLineWidth, optoStimStartStyle, optoStimEndStyle);

% ----- CaMKIIa -----
ax2z = subplot(4,1,2);
h2z = plot(ax2z, t, gfp_rs, 'Color', colNE, 'LineWidth', lwMain);
hold(ax2z,'on')
ylabel(ax2z,'\DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax2z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom,...
    'TickLabelInterpreter','none');
ax2z.XTickLabelRotation = 0;
xticklabels(ax2z, xTickLabelsZoom);
lg2z = legend(ax2z,h2z,'CaMKIIa','Location','northeast');
styleLegendSimple(lg2z,fontName,fontSizeLeg);
ax2z.XTickLabel = [];
drawnow;

addOptoStimStartEndLines(ax2z, OptoStim_sec, optoStimDurationSec, ...
    showOptoStimLines, colOptoStimStart, colOptoStimEnd, ...
    optoStimLineWidth, optoStimStartStyle, optoStimEndStyle);

% ----- CBV -----
ax3z = subplot(4,1,3);
h3z = plot(ax3z, t, cbv_rs, 'Color', colCBV, 'LineWidth', lwMain);
hold(ax3z,'on')
ylabel(ax3z,'\DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax3z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom,...
    'TickLabelInterpreter','none');
ax3z.XTickLabelRotation = 0;
xticklabels(ax3z, xTickLabelsZoom);
lg3z = legend(ax3z,h3z,'CBV','Location','northeast');
styleLegendSimple(lg3z,fontName,fontSizeLeg);
ax3z.XTickLabel = [];
drawnow;

addOptoStimStartEndLines(ax3z, OptoStim_sec, optoStimDurationSec, ...
    showOptoStimLines, colOptoStimStart, colOptoStimEnd, ...
    optoStimLineWidth, optoStimStartStyle, optoStimEndStyle);

%% ----- Spectrogram -----
ax4z = subplot(4,1,4);
if exist('Semilog_ImageSC','file') == 2
    axes(ax4z);
    Semilog_ImageSC(T/60, F, cortical_normS, 'y');
    axis(ax4z,'xy');
else
    imagesc(ax4z, T/60, F, cortical_normS);
    axis(ax4z,'xy');
    set(ax4z,'YScale','log');
end
colormap(ax4z, parula);
caxis(ax4z,[-100 100]);
yticks(ax4z,[4 8 15 30 100]);
ylim(ax4z,[1.5 59]);
ylabel(ax4z,'Frequency (Hz)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
xlabel(ax4z,'Time (minutes)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax4z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom,...
    'TickLabelInterpreter','none');
ax4z.XTickLabelRotation = 0;
xticklabels(ax4z, xTickLabelsZoom);
colorbar;
drawnow;

addOptoStimStartEndLines(ax4z, OptoStim_sec, optoStimDurationSec, ...
    showOptoStimLines, colOptoStimStart, colOptoStimEnd, ...
    optoStimLineWidth, optoStimStartStyle, optoStimEndStyle);

drawnow;
% linkaxes([ax1z ax2z ax3z],'x');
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

function addOptoStimStartEndLines(axh, OptoStim_sec, durationSec, ...
    showLines, colStart, colEnd, lineWidth, startStyle, endStyle)

    if ~showLines || isempty(OptoStim_sec)
        return
    end

    stimSec = OptoStim_sec(:);
    stimSec = stimSec(isfinite(stimSec) & stimSec >= 0);

    if isempty(stimSec)
        return
    end

    stimStartMin = stimSec ./ 60;
    stimEndMin   = (stimSec + durationSec) ./ 60;

    xl = xlim(axh);

    hold(axh,'on')

    for ii = 1:numel(stimStartMin)

        % Start line
        if stimStartMin(ii) >= xl(1) && stimStartMin(ii) <= xl(2)
            xline(axh, stimStartMin(ii), startStyle, ...
                'Color', colStart, ...
                'LineWidth', lineWidth, ...
                'HandleVisibility','off');
        end

        % End line = start + durationSec
        if stimEndMin(ii) >= xl(1) && stimEndMin(ii) <= xl(2)
            xline(axh, stimEndMin(ii), endStyle, ...
                'Color', colEnd, ...
                'LineWidth', lineWidth, ...
                'HandleVisibility','off');
        end
    end
end