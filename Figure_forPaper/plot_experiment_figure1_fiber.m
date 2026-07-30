%% plot_NE_ACh_CBV_only
% Assumes ProcData already exists in workspace

clc; close all
% f = gcf;                 % current figure
% pos = f.Position;        % [left bottom width height]
% 
% scaleFactor = 1.5;       % < 1 shrinks, > 1 enlarges
% 
% f.Position = [pos(1) pos(2) pos(3)*scaleFactor pos(4)*scaleFactor];
%% ==================== USER CONTROLS ====================
saveDir = pwd;

baseName_full = 'experiment_NE_ACh_CBV_full';
baseName_zoom = 'experiment_NE_ACh_CBV_zoom';

resample_rate = 10;   % Hz

% Zoom figure x-range (minutes)
% XLIM_ZOOM = [20, 30];
XLIM_ZOOM = [30, 40];
% XLIM_ZOOM = [5,15];

% Tick spacing
XTICK_STEP_FULL = 5;
XTICK_STEP_ZOOM = 1;

% Sleep bar thickness
STRIP_FRAC = 0.80;

% --------------------------
% Low-pass filter cutoffs
% --------------------------
Fc_NE   = 0.5;   % Hz
Fc_ACh  = 1;   % Hz
Fc_CBV  = 1;   % Hz
filtOrd = 3;

% --------------------------
% Overlay toggles
% --------------------------
showStimBars       = false;
showBinWhiskDots   = false;

% Stim bars are centered at stim times and stim times are in SECONDS
stimBarWidthSec    = 2.0;    % longer horizontal bar
stimBarHeightFrac  = 0.4;   % thickness relative to ORIGINAL data span

% Whisk dots
whiskDotSize       = 14;

% Vertical placement above data
whiskOffsetFrac    = 0.05;   % whisk at max(data) + 5% span
stimOffsetFrac     = 0.10;   % stim  at max(data) + 10% span

% Extend ylim upward enough to fit whisk + stim
ylimPadFracTop     = 0.10;   % 16% extra headroom

%% ==================== COLORS ====================
colNE     = [0.4660 0.6740 0.1880];
% colNE     = [0.53 0.30 0.62];
colACh    = [0 0.4470 0.7410];

colCBV_LH = [71 3 6]/255;
colCBV_RH = [255 0 60]/255;

colAwake = [0 64 64]/255;
colNREM  = [0 174 239]/255;
colREM   = [254 139 0]/255;

% overlays
colWhiskDots = [0 0 0]; 
colStimBar   = [1 0 1];

%% ==================== FONT / STYLE ====================
fontName      = 'Arial';
fontSizeAx    = 14;
fontSizeLab   = 16;
fontSizeLeg   = 16;
lwMain        = 0.5;

%% ==================== RESAMPLE ONLY ====================
FsIn = ProcData.notes.dsFs;

NE_rs     = resample(ProcData.data.GFP.P_NE(:),  resample_rate, FsIn);
ACh_rs    = resample(ProcData.data.GFP.P_ACh(:), resample_rate, FsIn);
CBV_LH_rs = resample(ProcData.data.CBV.P_ACh(:), resample_rate, FsIn);
CBV_RH_rs = resample(ProcData.data.CBV.P_NE(:),  resample_rate, FsIn);

%% ==================== OPTIONAL OVERLAY SOURCES ====================
binWhiskers = [];
LPadSol = [];
RPadSol = [];
AudSol  = [];

if isfield(ProcData.data,'binWhiskerAngle')
    binWhiskers = ProcData.data.binWhiskerAngle(:);
end

if isfield(ProcData.data,'stimulations')
    if isfield(ProcData.data.stimulations,'LPadSol')
        LPadSol = ProcData.data.stimulations.LPadSol(:);
    end
    % if isfield(ProcData.data.stimulations,'RPadSol')
    %     RPadSol = ProcData.data.stimulations.RPadSol(:);
    % end
    % if isfield(ProcData.data.stimulations,'AudSol')
    %     AudSol = ProcData.data.stimulations.AudSol(:);
    % end
end

% resample whisk bins to match plotted time base
binWhiskers_rs = [];
if ~isempty(binWhiskers)
    binWhiskers_rs = resample(double(binWhiskers), resample_rate, FsIn);
    binWhiskers_rs = binWhiskers_rs > 0.5;
end

%% ==================== LOW-PASS FILTERS ====================
[bNE,aNE]     = butter(filtOrd, Fc_NE/(resample_rate/2), 'low');
[bACh,aACh]   = butter(filtOrd, Fc_ACh/(resample_rate/2), 'low');
[bCBV,aCBV]   = butter(filtOrd, Fc_CBV/(resample_rate/2), 'low');
% 
NE_rs     = filtfilt(bNE,  aNE,  NE_rs);
ACh_rs    = filtfilt(bACh, aACh, ACh_rs);
CBV_LH_rs = filtfilt(bCBV, aCBV, CBV_LH_rs);
CBV_RH_rs = filtfilt(bCBV, aCBV, CBV_RH_rs);

%% ==================== TIME (minutes) ====================
t = (0:numel(NE_rs)-1)./(resample_rate*60);

L = min([numel(t), numel(NE_rs), numel(ACh_rs), numel(CBV_LH_rs), numel(CBV_RH_rs)]);
t = t(1:L);

NE_rs     = NE_rs(1:L);
ACh_rs    = ACh_rs(1:L);
CBV_LH_rs = CBV_LH_rs(1:L);
CBV_RH_rs = CBV_RH_rs(1:L);

if ~isempty(binWhiskers_rs)
    binWhiskers_rs = binWhiskers_rs(1:min(numel(binWhiskers_rs),L));
end

%% ==================== FULL FIGURE X-RANGE ====================
XLIM_FULL = [0, ProcData.notes.trialDuration_sec/60];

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

% --- NE ---
ax1 = subplot(3,1,1);
h1 = plot(ax1, t, NE_rs, 'Color', colNE, 'LineWidth', lwMain);
% ylim([-7 6])

hold(ax1,'on')
ylabel(ax1,'\DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax1,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull);
lg1 = legend(ax1,h1,'NE','Location','northwest');
styleLegendSimple(lg1,fontName,fontSizeLeg);
ax1.XTickLabel = [];
drawnow;

addEventOverlays(ax1, t, NE_rs, binWhiskers_rs, LPadSol, RPadSol, AudSol, ...
    showBinWhiskDots, showStimBars, whiskDotSize, ...
    stimBarWidthSec, stimBarHeightFrac, whiskOffsetFrac, stimOffsetFrac, ylimPadFracTop, ...
    colWhiskDots, colStimBar);

% --- ACh ---

ax2 = subplot(3,1,2);
h2 = plot(ax2, t, ACh_rs, 'Color', colACh, 'LineWidth', lwMain);
% ylim([-5 6])
hold(ax2,'on')
ylabel(ax2,'\DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax2,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull);
lg2 = legend(ax2,h2,'ACh','Location','northwest');
styleLegendSimple(lg2,fontName,fontSizeLeg);
ax2.XTickLabel = [];
drawnow;

addEventOverlays(ax2, t, ACh_rs, binWhiskers_rs, LPadSol, RPadSol, AudSol, ...
    showBinWhiskDots, showStimBars, whiskDotSize, ...
    stimBarWidthSec, stimBarHeightFrac, whiskOffsetFrac, stimOffsetFrac, ylimPadFracTop, ...
    colWhiskDots, colStimBar);
%}

% --- CBV ---
ax3 = subplot(3,1,3);
h3a = plot(ax3, t, CBV_LH_rs, 'Color', colCBV_LH, 'LineWidth', lwMain);
hold(ax3,'on')
h3b = plot(ax3, t, CBV_RH_rs, 'Color', colCBV_RH, 'LineWidth', lwMain);
ylabel(ax3,'\DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
xlabel(ax3,'Time (minutes)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax3,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_FULL,'XTick',xTicksFull);
lg3 = legend(ax3,[h3a h3b],{'CBV LH','CBV RH'},'Location','northwest');
styleLegendSimple(lg3,fontName,fontSizeLeg);
drawnow;

CBV_ref = mean([CBV_LH_rs(:),CBV_RH_rs(:)],2,'omitnan');
addEventOverlays(ax3, t, CBV_ref, binWhiskers_rs, LPadSol, RPadSol, AudSol, ...
    showBinWhiskDots, showStimBars, whiskDotSize, ...
    stimBarWidthSec, stimBarHeightFrac, whiskOffsetFrac, stimOffsetFrac, ylimPadFracTop, ...
    colWhiskDots, colStimBar);

drawnow;
linkaxes([ax1 ax2 ax3],'x');

drawnow;
addSleepBarTitleMargin(ax1, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
addSleepBarTitleMargin(ax2, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
addSleepBarTitleMargin(ax3, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);

pngFileFull = fullfile(saveDir, [baseName_full '.png']);
print(figFull,'-dpng','-r300', pngFileFull);

%% ==================== FIGURE 2: ZOOM ====================
figZoom = figure('Color','w');

xTicksZoom = XLIM_ZOOM(1):XTICK_STEP_ZOOM:XLIM_ZOOM(2);
xTickLabelsZoom = string(xTicksZoom - XLIM_ZOOM(1));

% --- NE ---
ax1z = subplot(3,1,1);
h1z = plot(ax1z, t, NE_rs, 'Color', colNE, 'LineWidth', lwMain);
ylim([-8 5])
hold(ax1z,'on')
ylabel(ax1z,'\DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax1z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom);
xticklabels(ax1z, xTickLabelsZoom);
lg1z = legend(ax1z,h1z,'NE','Location','northwest');
styleLegendSimple(lg1z,fontName,fontSizeLeg);
% ax1z.XTickLabel = [];
xticklabels(ax1z, xTickLabelsZoom);
drawnow;

addEventOverlays(ax1z, t, NE_rs, binWhiskers_rs, LPadSol, RPadSol, AudSol, ...
    showBinWhiskDots, showStimBars, whiskDotSize, ...
    stimBarWidthSec, stimBarHeightFrac, whiskOffsetFrac, stimOffsetFrac, ylimPadFracTop, ...
    colWhiskDots, colStimBar);

%--- ACh ---
ax2z = subplot(3,1,2);
h2z = plot(ax2z, t, ACh_rs, 'Color', colACh, 'LineWidth', lwMain);
ylim([-2 4])
hold(ax2z,'on')
ylabel(ax2z,'\DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax2z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom);
xticklabels(ax2z, xTickLabelsZoom);
lg2z = legend(ax2z,h2z,'ACh','Location','northwest');
styleLegendSimple(lg2z,fontName,fontSizeLeg);
% ax2z.XTickLabel = [];
drawnow;

addEventOverlays(ax2z, t, ACh_rs, binWhiskers_rs, LPadSol, RPadSol, AudSol, ...
    showBinWhiskDots, showStimBars, whiskDotSize, ...
    stimBarWidthSec, stimBarHeightFrac, whiskOffsetFrac, stimOffsetFrac, ylimPadFracTop, ...
    colWhiskDots, colStimBar);

% --- CBV ---
ax3z = subplot(3,1,3);
% h3az = plot(ax3z, t, CBV_LH_rs, 'Color', colCBV_LH, 'LineWidth', lwMain);
hold(ax3z,'on')
h3bz = plot(ax3z, t, CBV_RH_rs, 'Color', colCBV_RH, 'LineWidth', lwMain);
ylabel(ax3z,'\DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
xlabel(ax3z,'Time (minutes)', 'FontName',fontName,'FontSize',fontSizeLab,'Color',[0 0 0]);
set(ax3z,'TickDir','in','Box','off','FontName',fontName,'FontSize',fontSizeAx,...
    'LineWidth',1,'XColor',[0 0 0],'YColor',[0 0 0],...
    'XLim',XLIM_ZOOM,'XTick',xTicksZoom);
ylim([-1.1 1.35])
xticklabels(ax3z, xTickLabelsZoom);
% lg3z = legend(ax3z,[h3az h3bz],{'CBV LH','CBV RH'},'Location','northwest');
lg3z = legend(ax3z,[h3bz],{'CBV'},'Location','northwest');

styleLegendSimple(lg3z,fontName,fontSizeLeg);
drawnow;

addEventOverlays(ax3z, t, CBV_ref, binWhiskers_rs, LPadSol, RPadSol, AudSol, ...
    showBinWhiskDots, showStimBars, whiskDotSize, ...
    stimBarWidthSec, stimBarHeightFrac, whiskOffsetFrac, stimOffsetFrac, ylimPadFracTop, ...
    colWhiskDots, colStimBar);

drawnow;
linkaxes([ax1z ax2z ax3z],'x');
% linkaxes([ax1z ax3z],'x');

drawnow;
addSleepBarTitleMargin(ax1z, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
addSleepBarTitleMargin(ax2z, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);
addSleepBarTitleMargin(ax3z, STRIP_FRAC, timeVecSleep, binDurMin, stageVec, colAwake, colNREM, colREM);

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

    barH = 0.018;
    gap  = 0.002;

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

function addEventOverlays(ax, tMin, yData, binWhiskers_rs, LPadSol, RPadSol, AudSol, ...
    showBinWhiskDots, showStimBars, whiskDotSize, ...
    stimBarWidthSec, stimBarHeightFrac, whiskOffsetFrac, stimOffsetFrac, ylimPadFracTop, ...
    colWhiskDots, colStimBar)

    xl = xlim(ax);
    yl0 = ylim(ax);

    if any(~isfinite(yl0)) || diff(yl0) <= 0
        return
    end

    % Use current data span as the reference span
    yMin0 = yl0(1);
    yMax0 = yl0(2);
    ySpan0 = yMax0 - yMin0;

    % Extend ylim upward slightly
    newYMax = yMax0 + ylimPadFracTop * ySpan0;
    ylim(ax,[yMin0,newYMax]);

    % Event vertical positions relative to ORIGINAL data top
    yWhisk = yMax0 + whiskOffsetFrac * ySpan0;
    yStim  = yMax0 + stimOffsetFrac  * ySpan0;

    % Stim dimensions
    stimHalfH = 0.5 * stimBarHeightFrac * ySpan0;
    stimHalfWMin = (stimBarWidthSec/2) / 60;

    %% ---------- whisk dots ----------
    if showBinWhiskDots && ~isempty(binWhiskers_rs)
        nW = min(numel(tMin), numel(binWhiskers_rs));
        whiskMask = logical(binWhiskers_rs(1:nW));
        tWhisk = tMin(1:nW);

        inX = (tWhisk >= xl(1)) & (tWhisk <= xl(2));
        whiskMask = whiskMask(:) & inX(:);

        if any(whiskMask)
            scatter(ax, tWhisk(whiskMask), yWhisk*ones(sum(whiskMask),1), ...
                whiskDotSize, '.', ...
                'MarkerEdgeColor', colWhiskDots, ...
                'HandleVisibility','off', ...
                'Clipping','on');
        end
    end

    %% ---------- stim bars ----------
    if showStimBars
        drawOneStimType(ax, LPadSol, xl, yStim, stimHalfH, stimHalfWMin, colStimBar);
        drawOneStimType(ax, RPadSol, xl, yStim, stimHalfH, stimHalfWMin, colStimBar);
        drawOneStimType(ax, AudSol,  xl, yStim, stimHalfH, stimHalfWMin, colStimBar);
    end
end

function drawOneStimType(ax, stimVec, xl, yStim, stimHalfH, stimHalfWMin, barColor)
    if isempty(stimVec)
        return
    end

    stimVec = stimVec(:);
    stimVec = stimVec(isfinite(stimVec) & stimVec > 0);

    if isempty(stimVec)
        return
    end

    % stimVec is in SECONDS
    stimTimesMin = stimVec / 60;

    % Keep only events inside visible x range
    stimTimesMin = stimTimesMin(stimTimesMin >= xl(1) & stimTimesMin <= xl(2));
    if isempty(stimTimesMin)
        return
    end

    hold(ax,'on')
    for i = 1:numel(stimTimesMin)
        xc = stimTimesMin(i);
        x0 = xc - stimHalfWMin;
        x1 = xc + stimHalfWMin;

        patch(ax, [x0 x1 x1 x0], ...
                  [yStim-stimHalfH yStim-stimHalfH yStim+stimHalfH yStim+stimHalfH], ...
                  barColor, ...
                  'EdgeColor','none', ...
                  'FaceAlpha',1, ...
                  'HandleVisibility','off', ...
                  'Clipping','on');
    end
end