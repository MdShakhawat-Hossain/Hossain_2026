clc; close all

% --- pull data ---
Params            = FiberData.params;
FsIn              = Params.DataFs;

ForceSensor_filt   = double(FiberData.pressureSensor_filt(:));
RawData_LH         = double(FiberData.RawData.Raw_LH);   % cols assumed: [405 465 560]
RawData_RH         = double(FiberData.RawData.Raw_RH);

FsPlot = 30;          % Hz (plotting resample rate)
trimSec = 15;         % remove first/last 15 seconds (plotting only)

% --- resample for plotting only (anti-aliased) ---
Force30  = resample(ForceSensor_filt, FsPlot, FsIn);

LH405_30 = resample(RawData_LH(:,1), FsPlot, FsIn);
LH465_30 = resample(RawData_LH(:,2), FsPlot, FsIn);
LH560_30 = resample(RawData_LH(:,3), FsPlot, FsIn);

RH405_30 = resample(RawData_RH(:,1), FsPlot, FsIn);
RH465_30 = resample(RawData_RH(:,2), FsPlot, FsIn);
RH560_30 = resample(RawData_RH(:,3), FsPlot, FsIn);

% --- time vectors (minutes) for 30 Hz streams ---
tForce = (0:numel(Force30)-1)./(FsPlot*60);
tM     = (0:numel(LH405_30)-1)./(FsPlot*60);

% --- crop first/last 15 s (0.25 min) based on each stream length ---
trimMin = trimSec/60;

xStartMin = trimMin;
xEndMin   = min([tForce(end), tM(end)]) - trimMin;

% guard (in case very short recordings)
if xEndMin <= xStartMin
    error('Not enough data to trim first/last %d seconds.', trimSec);
end

idxForce = (tForce >= xStartMin) & (tForce <= xEndMin);
idxM     = (tM     >= xStartMin) & (tM     <= xEndMin);

% --- xticks every 5 minutes ---
xTicks = ceil(xStartMin/5)*5 : 5 : floor(xEndMin/5)*5;
if isempty(xTicks)
    xTicks = [xStartMin xEndMin];
end

% --- colors (publication-friendly, non-default) ---
cBlack  = [0 0 0];
cViolet = [0.55 0.20 0.80];   % 405
cGreen  = [0.10 0.60 0.25];   % 465 (not default)
cRed    = [0.80 0.20 0.20];   % 560 (not default)
lw = 1.25;

% --- figure (FULL SCREEN) ---
fig = figure('Color','w');
set(fig,'Units','normalized','OuterPosition',[0 0 1 1]);
set(fig,'Renderer','opengl');

tiled = tiledlayout(fig,7,1,'TileSpacing','compact','Padding','compact');
ax = gobjects(7,1);

fmtAx = @(a) set(a,'TickDir','in','Box','off','FontName','Arial', ...
    'FontSize',10,'LineWidth',1,'XLim',[xStartMin xEndMin],'XTick',xTicks);

% 1) Movement
ax(1) = nexttile(tiled,1);
plot(tForce(idxForce), Force30(idxForce), 'Color', cBlack, 'LineWidth', lw);
ylabel(ax(1),'Movement (V)');
leg = legend(ax(1),'Force Sensor','Location','best');
set(leg,'Box','off','ItemTokenSize',[10 8]);
fmtAx(ax(1));

% 2) LH 405
ax(2) = nexttile(tiled,2);
plot(tM(idxM), LH405_30(idxM), 'Color', cViolet, 'LineWidth', lw);
ylabel(ax(2),'LH 405nm');
leg = legend(ax(2),'LH 405nm','Location','best');
set(leg,'Box','off','ItemTokenSize',[10 8]);
fmtAx(ax(2));

% 3) LH 465
ax(3) = nexttile(tiled,3);
plot(tM(idxM), LH465_30(idxM), 'Color', cGreen, 'LineWidth', lw);
ylabel(ax(3),'LH 465nm');
leg = legend(ax(3),'LH 465nm','Location','best');
set(leg,'Box','off','ItemTokenSize',[10 8]);
fmtAx(ax(3));

% 4) LH 560
ax(4) = nexttile(tiled,4);
plot(tM(idxM), LH560_30(idxM), 'Color', cRed, 'LineWidth', lw);
ylabel(ax(4),'LH 560nm');
leg = legend(ax(4),'LH 560nm','Location','best');
set(leg,'Box','off','ItemTokenSize',[10 8]);
fmtAx(ax(4));

% 5) RH 405
ax(5) = nexttile(tiled,5);
plot(tM(idxM), RH405_30(idxM), 'Color', cViolet, 'LineWidth', lw);
ylabel(ax(5),'RH 405nm');
leg = legend(ax(5),'RH 405nm','Location','best');
set(leg,'Box','off','ItemTokenSize',[10 8]);
fmtAx(ax(5));

% 6) RH 465
ax(6) = nexttile(tiled,6);
plot(tM(idxM), RH465_30(idxM), 'Color', cGreen, 'LineWidth', lw);
ylabel(ax(6),'RH 465nm');
leg = legend(ax(6),'RH 465nm','Location','best');
set(leg,'Box','off','ItemTokenSize',[10 8]);
fmtAx(ax(6));

% 7) RH 560
ax(7) = nexttile(tiled,7);
plot(tM(idxM), RH560_30(idxM), 'Color', cRed, 'LineWidth', lw);
ylabel(ax(7),'RH 560nm');
leg = legend(ax(7),'RH 560nm','Location','best');
set(leg,'Box','off','ItemTokenSize',[10 8]);
fmtAx(ax(7));

% --- title + shared x formatting ---
title(tiled,'Raw fiber photometry recordings','FontWeight','bold');

linkaxes(ax,'x');
for k = 1:6
    ax(k).XTickLabel = [];
end
xlabel(ax(7),'Time (min)');

drawnow;

% --- save PNG ---
outName = fullfile(pwd,'RawSignals_7x1_LH_RH_with405_30Hz_trim15s_xtick5min.png');
exportgraphics(fig, outName, 'Resolution', 300, 'BackgroundColor','white');
