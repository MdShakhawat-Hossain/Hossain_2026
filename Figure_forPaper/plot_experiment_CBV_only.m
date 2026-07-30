%% plot_experiment_CBV_only_simple
% Assumes ProcData already exists in workspace
close all; clc
load('NEACh075_260216_13_35_15_ProcData.mat')
%% ==================== USER CONTROLS ====================
saveDir  = pwd;
baseName = 'experiment_CBV_RH';

XLIM_MIN = 16;   % absolute minutes in recording
XLIM_MAX = 26;   % absolute minutes in recording

XTICK_STEP    = 1;    % 1 minute ticks
resample_rate = 30;   % Hz

% Sleep bar thickness as fraction of available title margin
STRIP_FRAC = .7;    % thicker sleep bar

%% ==================== COLORS ====================
colCBV_RH = [255 0 0]/255;

colAwake = [0 64 64]/255;
colNREM  = [0 174 239]/255;
colREM   = [190 30 45]/255;

%% ==================== FONT / STYLE ====================
fontName      = 'Arial';
fontSizeAx    = 14;
fontSizeLab   = 14;
fontSizeTitle = 14;
fontSizeLeg   = 15;
lwMain        = .5;

%% ==================== RESAMPLE ====================
FsIn = ProcData.notes.dsFs;
CBV_RH_rs = resample(ProcData.data.CBV.P_NE_E(:), resample_rate, FsIn);

%% ==================== LOW-PASS FILTER < 1 Hz ====================
[bLP,aLP] = butter(2, .5/(resample_rate/2), 'low');
CBV_RH_rs = filtfilt(bLP, aLP, CBV_RH_rs);

%% ==================== TIME (minutes) ====================
t = (0:numel(CBV_RH_rs)-1)./(resample_rate*60);

L = min([numel(t), numel(CBV_RH_rs)]);
t = t(1:L);
CBV_RH_rs = CBV_RH_rs(1:L);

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

%% ==================== FIGURE ====================
if ~isfolder(saveDir)
    mkdir(saveDir);
end

figHandle = figure;

ax = subplot(6,1,2:3);
hold(ax,'on')

h1 = plot(ax, t, CBV_RH_rs, 'Color', colCBV_RH, 'LineWidth', lwMain);

xlim(ax, [XLIM_MIN XLIM_MAX])

xlabel(ax, 'Time (min)', ...
    'FontName', fontName, ...
    'FontSize', fontSizeLab, ...
    'Color', [0 0 0]);

ylabel(ax, '\DeltaF/F (%)', ...
    'FontName', fontName, ...
    'FontSize', fontSizeLab, ...
    'Color', [0 0 0]);

set(ax, ...
    'FontName', fontName, ...
    'FontSize', fontSizeAx, ...
    'XColor', [0 0 0], ...
    'YColor', [0 0 0], ...
    'TickDir', 'in', ...
    'Box', 'off');

yl = ylim(ax);
yticks(ax, ceil(yl(1)) : 1 : floor(yl(2)));

xTicks = XLIM_MIN:XTICK_STEP:XLIM_MAX;
set(ax, 'XTick', xTicks);
xticklabels(ax, string(xTicks - XLIM_MIN));

lgd = legend(ax, h1, 'CBV', 'Location', 'northwest');
set(lgd, ...
    'Box','off', ...
    'FontName',fontName, ...
    'FontSize',fontSizeLeg, ...
    'Orientation','horizontal');
try
    lgd.NumColumns = numel(lgd.String);
catch
end
try
    lgd.ItemTokenSize = [10,8];
catch
end

drawnow;

%% ==================== SLEEP BAR ====================
% Draw sleep bar in the title margin above ax using annotations.
% Does not change ylim and does not cover data.

fracOfTitleMargin = STRIP_FRAC;

fig = ancestor(ax,'figure');
drawnow;

oldUnits = ax.Units;
ax.Units = 'normalized';
pos   = ax.Position;
outer = ax.OuterPosition;
ax.Units = oldUnits;

posTop   = pos(2) + pos(4);
outerTop = outer(2) + outer(4);
topMargin = outerTop - posTop;

minMargin = 0.012;
if topMargin < minMargin
    oldUnits = ax.Units;
    ax.Units = 'normalized';
    pos2 = ax.Position;
    shrink = (minMargin - topMargin) + 0.004;
    pos2(4) = max(0.05, pos2(4) - shrink);
    ax.Position = pos2;
    ax.Units = oldUnits;

    drawnow;

    oldUnits = ax.Units;
    ax.Units = 'normalized';
    pos   = ax.Position;
    outer = ax.OuterPosition;
    ax.Units = oldUnits;

    posTop   = pos(2) + pos(4);
    outerTop = outer(2) + outer(4);
    topMargin = max(outerTop - posTop, minMargin);
end

barH = max(0.015, min(topMargin * fracOfTitleMargin, 0.06));
gap  = max(0.001, (topMargin - barH) * 0.5);

barX = pos(1);
barY = posTop + gap;
barW = pos(3);

tagPrefix = sprintf('SleepBar_%0.6f_', double(ax));
anns = findall(fig,'Type','annotation');
for k = 1:numel(anns)
    if isprop(anns(k),'Tag') && startsWith(anns(k).Tag, tagPrefix)
        delete(anns(k));
    end
end

xMin = ax.XLim(1);
xMax = ax.XLim(2);

if xMax > xMin
    for ii = 1:numel(stageVec)
        st = stageVec(ii);
        if ~isnan(st)
            switch st
                case 1
                    c = colAwake;
                case 2
                    c = colNREM;
                case 3
                    c = colREM;
                otherwise
                    continue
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

%% ==================== SAVE ====================
% Uncomment if you want to save
% pngFile = fullfile(saveDir, [baseName '.png']);
% saveas(figHandle, pngFile);

% figure stays open