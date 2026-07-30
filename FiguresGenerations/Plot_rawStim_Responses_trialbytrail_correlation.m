clc; close all

% ===================== user params =====================
Fs = 30;
Fc = 5;
ord = 2;

datatoplot  = 301:751;
baselineIdx = 390:450;

% mean window: 2–6 s after stim onset
% xcIdx = 451+60 : 451+60+120;
xcIdx = 451+60 : 451+60+90;

% ===================== butter LPF =====================
[b,a] = butter(ord, Fc/(Fs/2), 'low');

% ===================== pick trials =====================
stimLocation = strcmp(EventData.GFP.P_ACh.stim.solenoidName,'LPadSol');
ContraLoc = find(stimLocation == 1);

% ===================== time axis ======================
Timeplot = ((1:numel(datatoplot))./Fs) - 5;

% ===================== pull data ======================
NEData  = EventData.GFP.P_NE.stim.NormData(:,ContraLoc);
CBVData = EventData.CBV.P_ACh.stim.NormData(:,ContraLoc);

nSamp = size(NEData,1);
nTr   = size(NEData,2);

baselineIdx = baselineIdx(baselineIdx>=1 & baselineIdx<=nSamp);
xcIdx       = xcIdx(xcIdx>=1 & xcIdx<=nSamp);

% ===================== filter =========================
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
NEmean  = mean(NEf(datatoplot,:),2,'omitnan');
CBVmean = mean(CBVf(datatoplot,:),2,'omitnan');

% ===================== colors =========================
shade = linspace(0.35,1.0,nTr)';

baseGreen   = [0.30 0.45 0.15];
greenShades = shade .* baseGreen;

baseRed   = [0.85 0.30 0.10];
redShades = shade .* baseRed;

% ===================== WINDOW MEANS ===================
NEwinMean  = nan(nTr,1);
CBVwinMean = nan(nTr,1);

for k = 1:nTr
    NEwinMean(k)  = mean(NEf(xcIdx,k),'omitnan');
    CBVwinMean(k) = mean(CBVf(xcIdx,k),'omitnan');
end

% ===================== PEARSON CORR + LINE =============
good = isfinite(NEwinMean) & isfinite(CBVwinMean);

% Pearson r and p-value
[rPear, pPear] = corr(NEwinMean(good), CBVwinMean(good), 'Type','Pearson');

% Fit line (least-squares) to plot with the scatter
pLine = polyfit(NEwinMean(good), CBVwinMean(good), 1);
xFit  = linspace(min(NEwinMean(good)), max(NEwinMean(good)), 200);
yFit  = polyval(pLine, xFit);

% ===================== plot 2x2 =======================
f = figure('Color','w');
tlo = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

% ---- NE (top-left) ----
ax1 = nexttile(tlo,1); hold(ax1,'on');
for k = 1:nTr
    plot(ax1, Timeplot, NEf(datatoplot,k), 'LineWidth',0.8, 'Color',greenShades(k,:));
end
plot(ax1, Timeplot, NEmean, 'LineWidth',3, 'Color',greenShades(1,:));
axis(ax1,'square'); xlim(ax1,[-2 10]);
xline(ax1,0); xline(ax1,1); xline(ax1,2); xline(ax1,5);
ylabel(ax1,'NE(%)'); title('Contralateral Sensory Stim');

% ---- CBV (bottom-left) ----
ax2 = nexttile(tlo,3); hold(ax2,'on');
for k = 1:nTr
    plot(ax2, Timeplot, CBVf(datatoplot,k), 'LineWidth',0.8, 'Color',redShades(k,:));
end
plot(ax2, Timeplot, CBVmean, 'LineWidth',3, 'Color',redShades(1,:));
axis(ax2,'square'); xlim(ax2,[-2 10]);
xline(ax2,0); xline(ax2,1); xline(ax2,2); xline(ax2,5);
xlabel(ax2,'Time (s)'); ylabel(ax2,'CBV(%)');
linkaxes([ax1 ax2],'x');

% ---- SCATTER + PEARSON LINE (top-right) ----
ax3 = nexttile(tlo,2); hold(ax3,'on');
scatter(ax3, NEwinMean, CBVwinMean, 70, 'filled');

% plot the (least-squares) line corresponding to the Pearson relationship
plot(ax3, xFit, yFit, 'k-', 'LineWidth', 2);

axis(ax3,'square');
xlabel(ax3,'Mean NE (%)');
ylabel(ax3,'Mean CBV (%)');
title(ax3, sprintf('NE vs CBV (Pearson r=%.3f, p=%.3g)', rPear, pPear));

% ---- SCATTER (bottom-right): same data, trial labels ----
ax4 = nexttile(tlo,4); hold(ax4,'on');
scatter(ax4, NEwinMean, CBVwinMean, 70, (1:nTr), 'filled');
axis(ax4,'square');
xlabel(ax4,'Mean NE (%)');
ylabel(ax4,'Mean CBV (%)');
title(ax4,'Mean NE vs CBV by Trial');
colorbar(ax4);

% ===================== SAVE FIGURE WITH NEW NAME =====================
outName = 'Stim_MeanWindow_Figure';   % <-- new filename
outDir  = pwd;                        % or your desired folder

exportgraphics(tlo, fullfile(outDir,[outName '.png']), ...
    'Resolution',300, ...
    'BackgroundColor','white');
