clc; close all

% ===================== user params =====================
Fs = 30;
Fc = 5;
ord = 2;

datatoplot  = 301:751;
baselineIdx = 390:450;

% xcorr window: 2–6 s after stim onset (your indices)
xcIdx = 451:451+300;

% ===================== butter LPF =====================
[b,a] = butter(ord, Fc/(Fs/2), 'low');

% ===================== pick trials =====================
stimLocation = strcmp(EventData.GFP.P_NE.stim.solenoidName,'LPadSol');
ContraLoc = find(stimLocation == 1);

% ===================== time axis ======================
Timeplot = ((1:numel(datatoplot))./Fs) - 5;

% ===================== pull data ======================
NEData  = EventData.GFP.P_NE.stim.NormData(:,ContraLoc);
CBVData = EventData.CBV.P_NE.stim.NormData(:,ContraLoc);

nSamp = size(NEData,1);
nTr   = size(NEData,2);

% safety for indices
baselineIdx = baselineIdx(baselineIdx>=1 & baselineIdx<=nSamp);
xcIdx       = xcIdx(xcIdx>=1 & xcIdx<=nSamp);

% ===================== filter (filtfilt) ==============
NEf  = zeros(size(NEData));
CBVf = zeros(size(CBVData));
for k = 1:nTr
    NEf(:,k)  = filtfilt(b,a,double(NEData(:,k)));
    CBVf(:,k) = filtfilt(b,a,double(CBVData(:,k)));
end

% ===================== baseline normalize =============
for k = 1:nTr
    NEf(:,k)  = NEf(:,k)  - mean(NEf(baselineIdx,k),'omitnan');
    CBVf(:,k) = CBVf(:,k) - mean(CBVf(baselineIdx,k),'omitnan');
end

% ===================== mean traces ====================
NEmean  = mean(NEf(datatoplot,:),  2, 'omitnan');
CBVmean = mean(CBVf(datatoplot,:), 2, 'omitnan');

% ===================== colors =========================
shade = linspace(0.35,1.0,nTr)';   % dark -> lighter (no whites)

% NE: army green shades
baseGreen   = [0.30 0.45 0.15];
greenShades = shade .* baseGreen;

% CBV: red shades
baseRed   = [0.85 0.30 0.10];
redShades = shade .* baseRed;

% XCORR: use the old NE BLUE shades
baseBlue   = [0.000 0.447 0.741];
blueShades = shade .* baseBlue;

% ===================== xcorr per trial (filtered) =====
% "negative max" = most negative correlation = MIN(r)
% NEW: limit cross-correlation to maxlag = 5 sec
maxLagSec = 5;
maxLagSamp = round(maxLagSec*Fs);

rAll  = [];
lagSec = [];
minR = nan(nTr,1);
lagAtNegMax_sec = nan(nTr,1);

for k = 1:nTr
    x = CBVf(xcIdx,k);
    y = NEf(xcIdx,k);

    % de-mean within window
    x = x - mean(x,'omitnan');
    y = y - mean(y,'omitnan');

    % ---- CHANGED: maxlag constraint ----
    [r,lags] = xcorr(x,y,maxLagSamp,'coeff');

    if isempty(rAll)
        rAll  = nan(numel(r), nTr);
        lagSec = lags(:)./Fs;
    end
    rAll(:,k) = r(:);

    [minR(k), iPk] = min(r);           % <-- most negative correlation
    lagAtNegMax_sec(k) = lags(iPk)/Fs; % lag at negative max
end

% ===================== plot 2x2 =======================
f = figure('Color','w');
tlo = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

% ---- NE (top-left) ----
ax1 = nexttile(tlo,1); hold(ax1,'on');
for k = 1:nTr
    plot(ax1, Timeplot, NEf(datatoplot,k), 'LineWidth',0.8, 'Color',greenShades(k,:));
end
% mean line uses DARKEST shade
plot(ax1, Timeplot, NEmean, 'LineWidth',3, 'Color',greenShades(1,:));

axis(ax1,'square');
xlim(ax1,[-2 10]);
xline(ax1,0); xline(ax1,1);

% xticks: ensure 1 is included (plus your typical spacing)
xtNE = unique(sort([ax1.XTick(:); 1]));
set(ax1,'XTick',xtNE);
ylabel(ax1,'NE(%)')
title('Contralateral Sensory Stim')

% ---- CBV (bottom-left) ----
ax2 = nexttile(tlo,3); hold(ax2,'on');
for k = 1:nTr
    plot(ax2, Timeplot, CBVf(datatoplot,k), 'LineWidth',0.8, 'Color',redShades(k,:));
end
% mean line uses DARKEST shade
plot(ax2, Timeplot, CBVmean, 'LineWidth',3, 'Color',redShades(1,:));

axis(ax2,'square');
xlim(ax2,[-2 10]);
xline(ax2,0); xline(ax2,1);
ylabel(ax2,'CBV(%)')
xlabel(ax2,'Time (s)');
title('Contralateral Sensory Stim')

% xticks: ensure 1 is included
xtCBV = unique(sort([ax2.XTick(:); 1]));
set(ax2,'XTick',xtCBV);

% link left x-axes
linkaxes([ax1 ax2],'x');

% ---- XCORR (top-right) ----
ax3 = nexttile(tlo,2); hold(ax3,'on');
for k = 1:nTr
    plot(ax3, lagSec, rAll(:,k), 'LineWidth',0.8, 'Color',blueShades(k,:));
end
% mean xcorr uses DARKEST shade
plot(ax3, lagSec, mean(rAll,2,'omitnan'), 'LineWidth',3, 'Color',blueShades(1,:));

axis(ax3,'square');
xline(ax3,0);
xlabel(ax3,'Lag (s)');
ylabel(ax3,'xcorr coeff');
title(ax3,'XCorr (CBV vs NE)');

% xticks every 0.5 s across current x-limits
xl3 = xlim(ax3);
xStart = ceil(xl3(1)/0.5)*0.5;
xEnd   = floor(xl3(2)/0.5)*0.5;
set(ax3,'XTick',xStart:0.5:xEnd);

% keep the view constrained to ±5 s (matches maxlag)
xlim(ax3,[-maxLagSec maxLagSec]);

% ---- Scatter (bottom-right) ----
ax4 = nexttile(tlo,4); hold(ax4,'on');
scatter(ax4, 1:nTr, lagAtNegMax_sec, 70, minR, 'filled');
axis(ax4,'square');
xlabel(ax4,'Trial #');
ylabel(ax4,'Lag @ most negative corr (s)');
title(ax4,'Lag @ negative max vs Trial');
cb = colorbar(ax4);
ylabel(cb,'Most negative xcorr');

% ===================== SAVE FIGURE: TILEDLAYOUT-SAFE, TIGHT PNG =====================

outName = 'Stim_XCorr_Figure';
outDir  = pwd;

% 1) Make the figure large (wider helps when you use axis square)
set(f,'Units','pixels');
scr = get(0,'ScreenSize');            % [left bottom width height]
W = scr(3);
H = scr(4);
set(f,'Position',[1 1 W H]);          % full screen in pixels

% 2) Keep reasonable spacing (do NOT use 'none' if it breaks your layout)
tlo.Padding     = 'compact';
tlo.TileSpacing = 'compact';

drawnow;

% 3) Export tightly cropped to content (no manual Position edits needed)
exportgraphics(tlo, fullfile(outDir,[outName '.png']), ...
    'Resolution',300, ...
    'BackgroundColor','white');   % or 'none' if you want transparent
