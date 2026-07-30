close all; clc
% load('NEACh015_240326_12_41_40_FiberData.mat')
%%  Style / save options
savePNG = false;
savePDF = true;
saveFIG = false;   % option to also save .fig

saveDir = fullfile(pwd,'PaperFigures');
if ~exist(saveDir,'dir')
    mkdir(saveDir);
end

%% Color declarations

% Final required colors
clr.GFP_final = [0,30,0]/255; 
clr.CBV_final = [255,0,60]/255; 

% GFP progression
clr.GFP_raw   = [0,114,189]/255;
clr.GFP_drift = [80,220,120]/255;       
clr.GFP_F0    = [0,0,0]/255;

% 405 progression
clr.ISOS_raw   = [40,70,200]/255;
clr.ISOS_drift = clr.GFP_final;% [150,60,220]/255;
clr.ISOS_final = [90,140,255]/255;

% CBV progression
clr.CBV_raw   = [180,40,140]/255;
clr.CBV_drift = clr.CBV_final;%[220,70,10]/255;
clr.CBV_F0    = [0,0,0]/255;

% Misc
clr.fitLine   = [1,1,1];

%% Font styling

fontName      = 'Arial';
fontSizeAx    = 14;
fontSizeLab   = 14;
fontSizeTitle = 14;
fontSizeLeg   = 15;
lwMain        = 1.5;
lwFit         = 2;

%% plot the rawData
Fs = FiberData.params.DataFs;
TrimTime = 15; %seconds
TrimSample = TrimTime*Fs; % trim some samples from the start
GFPData = FiberData.RawData.Raw_LH(TrimSample:end,2);
FigTime =  (0:length(GFPData)-1)./(Fs*60);

fig = figure;
subplot(5,1,2:3)
plot(FigTime,GFPData,'Color',clr.GFP_raw,'LineWidth',lwMain);
xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
ylabel('Fluorescence (mV)')
title('Fluorescence Decay in GFP');
lgd = legend('Raw GFP','Location','southwest');
styleLegend(lgd,fontName,fontSizeLeg);
formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_raw);
saveCurrentFigure(fig,saveDir,'01_GFP_rawData',savePNG,savePDF,saveFIG);

%% Low Pass filter the data 
Fc_pre = 1;  % Hz. actual low pass is done with a 5 hz cutoff
ord_pre = 3; 
[z,p_isos,k] = butter(ord_pre, Fc_pre/(0.5*Fs), 'low');
[sos_Low, g_Low] = zp2sos(z,p_isos,k);

% Pre-LPF
RawGFPData = filtfilt(sos_Low, g_Low, GFPData);

fig = figure;
subplot(5,1,2:3)
plot(FigTime,RawGFPData,'Color',clr.GFP_raw,'LineWidth',lwMain);
xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
ylabel('Raw Fluorescence (mV)')
title('LowPass Filtered Below 5Hz');
lgd = legend('Raw GFP','Location','southwest');
styleLegend(lgd,fontName,fontSizeLeg);
formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_raw);
saveCurrentFigure(fig,saveDir,'02_GFP_lowpass',savePNG,savePDF,saveFIG);

%% remove exponential drift
decay_Freq = FiberData.params.decay_Freq;

[z,p_isos,k] = butter(3, decay_Freq/(0.5*Fs), 'low');
[sos_decay, g_decay] = zp2sos(z,p_isos,k);

% Baseline (F0)
LowPassFitData = filtfilt(sos_decay, g_decay, RawGFPData);

fig = figure;
subplot(5,1,2:3)
plot(FigTime,RawGFPData,'Color',clr.GFP_raw,'LineWidth',lwMain);
hold on
plot(FigTime,LowPassFitData,'Color',clr.GFP_F0,'LineWidth',lwMain);

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
ylabel('Raw Fluorescence (mV)')
title('Fluorescence Decay');
lgd = legend('Raw GFP','F0','Location','southwest');
styleLegend(lgd,fontName,fontSizeLeg);
formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_raw);
saveCurrentFigure(fig,saveDir,'03_GFP_lowpass_and_F0',savePNG,savePDF,saveFIG);

%% DeltaF 
DeltaF = RawGFPData - LowPassFitData;

fig = figure;
subplot(5,1,2:3)
plot(FigTime,DeltaF,'Color',clr.GFP_drift,'LineWidth',lwMain);

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
ylabel('\Delta F')
title('Drift Corrected');
lgd = legend('\Delta F','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);
formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_drift);
saveCurrentFigure(fig,saveDir,'04_GFP_driftCorrected_DeltaF',savePNG,savePDF,saveFIG);

%% dF/F0
dFF_isosCorrected = DeltaF ./ LowPassFitData;
expCorrected_GFP_percentage = 100*dFF_isosCorrected;

fig = figure;
subplot(5,1,2:3)
plot(FigTime,expCorrected_GFP_percentage,'Color',clr.GFP_drift,'LineWidth',lwMain);

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
ylabel('\Delta F/F0 (%)')
title('Percentage Fluorescence Change');
lgd = legend('\Delta F/F0 (%)','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);
formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_drift);
saveCurrentFigure(fig,saveDir,'05_GFP_percentageChange',savePNG,savePDF,saveFIG);

%% plot GFP data 
fig = figure;
subplot(5,1,2:3)
plot(FigTime,RawGFPData,'Color',clr.GFP_raw,'LineWidth',lwMain);
hold on

yyaxis right
plot(FigTime,expCorrected_GFP_percentage,'Color',clr.GFP_drift,'LineWidth',lwMain);
ylim([-8 5])
ylabel('\Delta F/F0 (%)')

yyaxis left
ylabel('Raw Fluorescence (mV)')

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
title('Drift Correction in GFP');
lgd = legend('Raw GFP','\Delta F/F0','Location','southwest');
styleLegend(lgd,fontName,fontSizeLeg);
formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_raw,clr.GFP_drift);
saveCurrentFigure(fig,saveDir,'06_GFP_driftCorrection_overlay',savePNG,savePDF,saveFIG);

%% plot the CBVData
CBVData = FiberData.RawData.Raw_LH(TrimSample:end,3);

% Pre-LPF
RawCBVData = filtfilt(sos_Low, g_Low, CBVData);

% Baseline (F0)
LowPassCBVFitData = filtfilt(sos_decay, g_decay, RawCBVData);

% DeltaF 
DeltaFCBV = RawCBVData - LowPassCBVFitData;

% dF/F0
dFFCBV = DeltaFCBV ./ LowPassCBVFitData;
expCorrected_CBV_percentage = 100*dFFCBV;

fig = figure;
subplot(5,1,2:3)
plot(FigTime,RawCBVData,'Color',clr.CBV_raw,'LineWidth',lwMain);
hold on
% plot(FigTime,LowPassCBVFitData,'Color',clr.CBV_F0,'LineWidth',lwMain);

yyaxis right
plot(FigTime,expCorrected_CBV_percentage,'Color',clr.CBV_drift,'LineWidth',lwMain);
ylim([-8 3])

ylabel('\Delta F/F0 (%)')

yyaxis left
ylabel('Raw Fluorescence (mV)')

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
title('Drift Correction in CBV');
lgd = legend('Raw CBV','\Delta F/F0','Location','southwest');
styleLegend(lgd,fontName,fontSizeLeg);
formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_raw,clr.CBV_drift);
saveCurrentFigure(fig,saveDir,'07_CBV_driftCorrection_overlay',savePNG,savePDF,saveFIG);

%% plot the 405Data
IsosData = FiberData.RawData.Raw_LH(TrimSample:end,1);

% Pre-LPF
RawIsosData = filtfilt(sos_Low, g_Low, IsosData);

% Baseline (F0)
LowPassIsosFitData = filtfilt(sos_decay, g_decay, RawIsosData);

% DeltaF 
DeltaFIsos = RawIsosData - LowPassIsosFitData;

% dF/F0
dFFIsos = DeltaFIsos ./ LowPassIsosFitData;
expCorrected_Isos_percentage = 100*dFFIsos;

fig = figure;
subplot(5,1,2:3)
plot(FigTime,RawIsosData,'Color',clr.ISOS_raw,'LineWidth',lwMain);
hold on
% plot(FigTime,LowPassIsosFitData,'Color',clr.CBV_F0,'LineWidth',lwMain);

yyaxis right
plot(FigTime,expCorrected_Isos_percentage,'Color',clr.ISOS_drift,'LineWidth',lwMain);
ylim([-6 3])
ylabel('\Delta F/F0 (%)')

yyaxis left
ylabel('Raw Fluorescence (mV)')

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
title('Drift Correction');
lgd = legend('Raw 405','\Delta F/F0','Location','southwest');
styleLegend(lgd,fontName,fontSizeLeg);
formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.ISOS_raw,clr.ISOS_drift);
saveCurrentFigure(fig,saveDir,'08_405_driftCorrection_overlay',savePNG,savePDF,saveFIG);

%% Plot CBV vs GFP
fig = figure;
subplot(5,1,2:3)
hold on

yyaxis left
plot(FigTime,expCorrected_CBV_percentage,'Color',clr.CBV_final,'LineWidth',lwMain);
ylabel('CBV \Delta F/F0 (%)')

yyaxis right 
plot(FigTime,expCorrected_GFP_percentage,'Color',clr.GFP_drift,'LineWidth',lwMain);
ylabel('GFP \Delta F/F0 (%)')

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
title('GFP vs CBV');
lgd = legend('CBV','GFP','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);
formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_drift);
saveCurrentFigure(fig,saveDir,'09_CBV_vs_GFP_beforeHemodynamicCorrection',savePNG,savePDF,saveFIG);
%% Plot CBV vs GFP (display-only low-pass < 0.1 Hz)
[bDisp,aDisp] = butter(2, 0.1/(Fs/2), 'low');

CBV_plot = filtfilt(bDisp,aDisp,expCorrected_CBV_percentage);
GFP_plot = filtfilt(bDisp,aDisp,expCorrected_GFP_percentage);

fig = figure;
subplot(5,1,2:3)
hold on

yyaxis left
plot(FigTime,CBV_plot,'Color',clr.CBV_final,'LineWidth',lwMain);
ylabel('CBV \Delta F/F0 (%)')

yyaxis right 
plot(FigTime,GFP_plot,'Color',clr.GFP_drift,'LineWidth',lwMain);
ylabel('GFP \Delta F/F0 (%)')

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
title('GFP vs CBV LPF')

lgd = legend('CBV','GFP','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);

formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_drift);

saveCurrentFigure(fig,saveDir,'09_b_CBV_vs_GFP_beforeHemodynamicCorrection_lowpass0p1Hz',savePNG,savePDF,saveFIG);
%% 405nm Isosbestic correction from Maiken Nedergaard

RawGFPData  = RawGFPData(:);
RawIsosData = RawIsosData(:);

p_isos = polyfit(RawIsosData, RawGFPData, 1);
Ffit_isos = polyval(p_isos, RawIsosData);

dFF_isosCorrected = (RawGFPData - Ffit_isos) ./ Ffit_isos;
dFF_isosCorrected = dFF_isosCorrected * 100;

fig = figure;
subplot(5,1,2:3)
hold on

yyaxis left
plot(FigTime,RawGFPData,'Color',clr.GFP_raw,'LineWidth',lwMain);
ylabel('Raw Fluorescence (mV)')

yyaxis right 
plot(FigTime,dFF_isosCorrected,'Color',clr.GFP_final,'LineWidth',lwMain);
ylabel('GFP \Delta F/F0 (%)')

ylim([-9 4])

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
title('GFP Signal Corrected by Isosbestic Channel');
lgd = legend('Raw','Corrected','Location','southwest');
styleLegend(lgd,fontName,fontSizeLeg);
formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_raw,clr.GFP_final);
saveCurrentFigure(fig,saveDir,'10_GFP_corrected_405Isosbestic',savePNG,savePDF,saveFIG);
close all
%% Hemodynamic Correction in eLife paper

GFPData_C = expCorrected_GFP_percentage(:);
CBVData_C = expCorrected_CBV_percentage(:);

ForceData = FiberData.pressureSensor(TrimSample:end);

CBVData_C = CBVData_C(:);
GFPData_C = GFPData_C(:);
ForceData = ForceData(:);

N = min([numel(CBVData_C), numel(GFPData_C), numel(ForceData)]);
CBVData_C = CBVData_C(1:N);
GFPData_C = GFPData_C(1:N);
ForceData = ForceData(1:N);

FigTime =  (0:length(GFPData_C)-1)./(Fs*60);

% ---------- FORCE / MOVEMENT MASK ----------
forceThreshold = FiberData.params.ArtifactMask.forceThreshold;

moveMask = ForceData > forceThreshold;

padSec = 2;
padN = round(padSec * Fs);
moveMask = conv(double(moveMask), ones(padN,1), 'same') > 0;

postMoveSec = 15;
postMoveN = round(postMoveSec * Fs);
moveMask_post = conv(double(moveMask), [1; zeros(postMoveN,1)], 'same') > 0;

% ----- low-pass < 1 Hz -----
[bLP,aLP] = butter(2, 1/(Fs/2), 'low');

CBV_lp = filtfilt(bLP, aLP, CBVData_C);
GFP_lp = filtfilt(bLP, aLP, GFPData_C);

% ----- linear attenuation fit -----
m = isfinite(CBV_lp) & isfinite(GFP_lp) & ~moveMask_post;

x = CBV_lp(m);
y = GFP_lp(m);

p = polyfit(x, y, 1);

% ----- correction -----
GFP_corrected = GFP_lp - polyval(p, CBV_lp);

%% ----- plot GFP vs corrected -----
fig = figure;
subplot(5,1,2:3)
hold on

yyaxis left
plot(FigTime,CBVData_C,'Color',clr.CBV_final,'LineWidth',lwMain)
ylabel('CBV \Delta F/F0 (%)')

yyaxis right
plot(FigTime,GFP_lp,'-','Color',clr.GFP_raw,'LineWidth',lwMain);
plot(FigTime,GFP_corrected,'-','Color',clr.GFP_final,'LineWidth',lwMain)
ylabel('GFP \Delta F/F0 (%)')

lgd = legend('CBV','Raw GFP','Corrected GFP','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);
title('Hemodynamic Correction')
xlabel('Time (Minutes)')
xlim([FigTime(1) FigTime(end)])
formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_final);
saveCurrentFigure(fig,saveDir,'11_a_GFP_corrected_KyleMethod',savePNG,savePDF,saveFIG);

%% ----- plot GFP vs corrected (display-only low-pass < 1 Hz) -----
LPF_FC = 0.1;
[bDisp,aDisp] = butter(2, LPF_FC/(Fs/2), 'low');

CBV_plot      = filtfilt(bDisp,aDisp,CBVData_C);
GFP_lp_plot   = filtfilt(bDisp,aDisp,GFP_lp);
GFP_corr_plot = filtfilt(bDisp,aDisp,GFP_corrected);

fig = figure;
subplot(5,1,2:3)
hold on

yyaxis left
plot(FigTime,CBV_plot,'Color',clr.CBV_final,'LineWidth',lwMain)
ylabel('CBV \Delta F/F0 (%)')

yyaxis right
plot(FigTime,GFP_lp_plot,'-','Color',clr.GFP_raw,'LineWidth',lwMain);
plot(FigTime,GFP_corr_plot,'-','Color',clr.GFP_final,'LineWidth',lwMain)
ylabel('GFP \Delta F/F0 (%)')

lgd = legend('CBV','Raw GFP','Corrected GFP','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);

title('Hemodynamic Correction Low Pass')
xlabel('Time (Minutes)')
xlim([FigTime(1) FigTime(end)])

formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_final);

saveCurrentFigure(fig,saveDir,'11_b_GFP_corrected_KyleMethod_lowpass',savePNG,savePDF,saveFIG);
%% histogram
% ----- BEFORE histogram -----
fig = figure;
subplot(1,2,1)
histogram2(x, y, 60, 'DisplayStyle','tile','ShowEmptyBins','on')
axis square
xlabel('CBV \Delta F/F0 (%)')
ylabel('GFP \Delta F/F0 (%)')
title('Before correction')
hold on
xLine = linspace(prctile(x,1), prctile(x,99), 200);
yLine = polyval(p, xLine);
plot(xLine, yLine, 'Color', clr.fitLine, 'LineWidth', lwFit)
xlim([-2.5 2.5]); ylim([-3 3]);
formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,[0 0 0]);

% ----- AFTER histogram -----
subplot(1,2,2)
m2 = isfinite(CBV_lp) & isfinite(GFP_corrected);

histogram2(CBV_lp(m2), GFP_corrected(m2), 60, 'DisplayStyle','tile','ShowEmptyBins','on')
axis square
xlabel('CBV \Delta F/F0 (%)')
ylabel('GFP \Delta F/F0 (%)')
title('After correction')
xlim([-2.5 2.5]); ylim([-3 3]);
formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,[0 0 0]);
saveCurrentFigure(fig,saveDir,'12_Histogram_KyleMethod_before_after',savePNG,savePDF,saveFIG);

% %% Hemodynamic Correction for Hossain et al
% GFPData_C = expCorrected_GFP_percentage(:);
% CBVData_C = expCorrected_CBV_percentage(:);
% 
% FigTime =  (0:length(GFPData_C)-1)./(Fs*60);
% 
% ForceData = FiberData.pressureSensor(TrimSample:end);
% 
% % ---------- FORCE MASK ----------
% forceThreshold = FiberData.params.ArtifactMask.forceThreshold;
% 
% padSec = FiberData.params.forceMask.padSec;
% padN = round(padSec * Fs);
% 
% moveMask = conv(double(ForceData > forceThreshold), ones(padN,1), 'same') > 0;
% 
% % weights
% w = ones(size(GFPData_C));
% w(moveMask) = 0.25;
% 
% % ---------- SLOW / FAST ----------
% slowWinSec = 5;
% win = round(slowWinSec * Fs);
% if mod(win,2)==0, win = win+1; end
% 
% CBV_slow = movmedian(CBVData_C, win, 'omitnan');
% GFP_slow = movmedian(GFPData_C, win, 'omitnan');
% 
% CBV_fast = CBVData_C - CBV_slow;
% GFP_fast = GFPData_C - GFP_slow;
% 
% % ---------- FIT MASK ----------
% m = isfinite(CBV_slow) & isfinite(GFP_slow) & isfinite(w);
% 
% x = CBV_slow(m);
% y = GFP_slow(m);
% w_fit = w(m);
% 
% lo = prctile(x,0.5);
% hi = prctile(x,99.5);
% 
% keep = x >= lo & x <= hi;
% 
% x = x(keep);
% y = y(keep);
% w_fit = w_fit(keep);
% 
% % ---------- PENALIZED SLOW FIT ----------
% X = [x ones(size(x))];
% 
% beta = (X' * (w_fit .* X)) \ (X' * (w_fit .* y));
% 
% kAsym = 4;
% nIter = 12;
% 
% for i = 1:nIter
%     yhat = X * beta;
%     r = y - yhat;
% 
%     wAsym = ones(size(r));
%     wAsym(r < 0) = kAsym;
% 
%     wTot = w_fit .* wAsym;
% 
%     beta = (X' * (wTot .* X)) \ (X' * (wTot .* y));
% end
% 
% p_slow = [beta(1) beta(2)];
% 
% GFP_slow_fit = polyval(p_slow, CBV_slow);
% 
% % ---------- FAST FIT ----------
% m2 = isfinite(CBV_fast) & isfinite(GFP_fast);
% 
% p_fast = polyfit(CBV_fast(m2), GFP_fast(m2), 1);
% GFP_fast_fit = polyval(p_fast, CBV_fast);
% 
% % ---------- FINAL CORRECTION ----------
% GFP_corrected = GFPData_C - GFP_slow_fit - GFP_fast_fit;

%% Hemodynamic Correction for Hossain et al
% Version: simple 0-to-1 scaling, no clamping, no scaling back

GFPData_C = expCorrected_GFP_percentage(:);
CBVData_C = expCorrected_CBV_percentage(:);

FigTime = (0:length(GFPData_C)-1)./(Fs*60);

ForceData = FiberData.pressureSensor(TrimSample:end);

% ---------- FORCE MASK ----------
forceThreshold = FiberData.params.ArtifactMask.forceThreshold;

padSec = FiberData.params.forceMask.padSec;
padN = round(padSec * Fs);

moveMask = conv(double(ForceData > forceThreshold), ones(padN,1), 'same') > 0;

% weights
w = ones(size(GFPData_C));
w(moveMask) = 0.25;

%% ============================================================
%  SCALE RAW GFP AND CBV TO 0-1
%% ============================================================

% simple min-max scaling
GFP_min = nanmin(GFPData_C);
GFP_max = nanmax(GFPData_C);
CBV_min = nanmin(CBVData_C);
CBV_max = nanmax(CBVData_C);

GFP_rng = GFP_max - GFP_min;
CBV_rng = CBV_max - CBV_min;

if GFP_rng == 0
    error('GFP range is zero. Cannot scale GFP.');
end

if CBV_rng == 0
    error('CBV range is zero. Cannot scale CBV.');
end

GFP_scaled = (GFPData_C - GFP_min) ./ GFP_rng;
CBV_scaled = (CBVData_C - CBV_min) ./ CBV_rng;

%% ============================================================
%  SLOW / FAST ON SCALED SIGNALS
%% ============================================================

slowWinSec = 5;
win = round(slowWinSec * Fs);
if mod(win,2)==0
    win = win + 1;
end

CBV_slow = movmedian(CBV_scaled, win, 'omitnan');
GFP_slow = movmedian(GFP_scaled, win, 'omitnan');

CBV_fast = CBV_scaled - CBV_slow;
GFP_fast = GFP_scaled - GFP_slow;

%% ============================================================
%  SLOW FIT IN SCALED SPACE
%% ============================================================

m = isfinite(CBV_slow) & isfinite(GFP_slow) & isfinite(w);

x = CBV_slow(m);
y = GFP_slow(m);
w_fit = w(m);

% optional outlier rejection based on scaled CBV
lo = prctile(x, 0.5);
hi = prctile(x, 99.5);

keep = x >= lo & x <= hi;

x = x(keep);
y = y(keep);
w_fit = w_fit(keep);

% weighted linear fit in scaled space
X = [x ones(size(x))];

beta = (X' * (w_fit .* X)) \ (X' * (w_fit .* y));

kAsym = 4;
nIter = 12;

for i = 1:nIter
    yhat = X * beta;
    r = y - yhat;

    wAsym = ones(size(r));
    wAsym(r < 0) = kAsym;

    wTot = w_fit .* wAsym;

    beta = (X' * (wTot .* X)) \ (X' * (wTot .* y));
end

GFP_slow_fit = beta(1) .* CBV_slow + beta(2);

% remove fit offset so you subtract only the CBV-linked fluctuation
GFP_slow_hemo = GFP_slow_fit - nanmedian(GFP_slow_fit);

%% ============================================================
%  FAST FIT IN SCALED SPACE
%% ============================================================

m2 = isfinite(CBV_fast) & isfinite(GFP_fast) & isfinite(w);

xF = CBV_fast(m2);
yF = GFP_fast(m2);
wF = w(m2);

% optional outlier rejection
loF = prctile(xF, 0.5);
hiF = prctile(xF, 99.5);

keepF = xF >= loF & xF <= hiF;

xF = xF(keepF);
yF = yF(keepF);
wF = wF(keepF);

XF = [xF ones(size(xF))];

betaF = (XF' * (wF .* XF)) \ (XF' * (wF .* yF));

GFP_fast_fit = betaF(1) .* CBV_fast + betaF(2);

% remove fit offset
GFP_fast_hemo = GFP_fast_fit - nanmedian(GFP_fast_fit);

%% ============================================================
%  FINAL CORRECTION IN SCALED SPACE
%  This makes corrected GFP the residual after removing CBV-predicted GFP
%% ============================================================

% Full predicted GFP from CBV
GFP_hemo_fit = GFP_slow_fit + GFP_fast_fit;

% Corrected GFP is the residual
GFP_corrected = GFP_scaled - GFP_hemo_fit;

% Optional: center residual around zero
GFP_corrected = GFP_corrected - nanmedian(GFP_corrected);

%% ============================================================
%  STORE OUTPUTS
%% ============================================================

HemoCorrection.GFP_raw = GFPData_C;
HemoCorrection.CBV_raw = CBVData_C;

HemoCorrection.GFP_scaled = GFP_scaled;
HemoCorrection.CBV_scaled = CBV_scaled;

HemoCorrection.CBV_slow = CBV_slow;
HemoCorrection.GFP_slow = GFP_slow;
HemoCorrection.CBV_fast = CBV_fast;
HemoCorrection.GFP_fast = GFP_fast;

HemoCorrection.GFP_slow_fit = GFP_slow_fit;
HemoCorrection.GFP_fast_fit = GFP_fast_fit;
HemoCorrection.GFP_slow_hemo = GFP_slow_hemo;
HemoCorrection.GFP_fast_hemo = GFP_fast_hemo;
HemoCorrection.GFP_hemo_fit = GFP_hemo_fit;

HemoCorrection.GFP_corrected = GFP_corrected;

HemoCorrection.beta_slow = beta;
HemoCorrection.beta_fast = betaF;

HemoCorrection.GFP_min = GFP_min;
HemoCorrection.GFP_max = GFP_max;
HemoCorrection.CBV_min = CBV_min;
HemoCorrection.CBV_max = CBV_max;
%% plot the correction using scaled signals
close all

fig = figure;
subplot(5,1,2:3)
hold on

yyaxis left
plot(FigTime, CBV_scaled, 'Color', clr.CBV_final, 'LineWidth', lwMain)
ylabel('Scaled CBV')

yyaxis right
plot(FigTime, GFP_scaled, '-', 'Color', clr.GFP_drift, 'LineWidth', lwMain);
plot(FigTime, GFP_corrected, '-', 'Color', clr.GFP_final, 'LineWidth', lwMain)
ylabel('Scaled GFP')

lgd = legend('Scaled CBV','Scaled drift-corrected GFP','Scaled hemodynamic-corrected GFP','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);

xlim([FigTime(1) FigTime(end)])
title('Hemodynamic Correction')
xlabel('Time (Minutes)')

formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_final);

saveCurrentFigure(fig,saveDir,'13_a_GFP_corrected_HossainMethod_scaled',savePNG,savePDF,saveFIG);
%{
%% plot the correction
close all
fig = figure;
subplot(5,1,2:3)
hold on

yyaxis left
plot(FigTime,CBVData_C,'Color',clr.CBV_final,'LineWidth',lwMain)
ylabel('CBV \Delta F/F0 (%)')

yyaxis right
plot(FigTime,GFPData_C,'-','Color',clr.GFP_drift,'LineWidth',lwMain);
plot(FigTime,GFP_corrected,'-','Color',clr.GFP_final,'LineWidth',lwMain)
ylabel('GFP \Delta F/F0 (%)')

lgd = legend('CBV','Drift C','Hemodynamic C','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);
xlim([FigTime(1) FigTime(end)])
title('Hemodynamic Correction')
xlabel('Time (Minutes)')
formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_final);
saveCurrentFigure(fig,saveDir,'13_a_GFP_corrected_HossainMethod',savePNG,savePDF,saveFIG);

%% plot the correction (display-only low-pass < 1 Hz)
LPF_FC = 0.1;
[bDisp,aDisp] = butter(2, LPF_FC/(Fs/2), 'low');

CBV_plot = filtfilt(bDisp,aDisp,CBVData_C);
GFP_raw_plot = filtfilt(bDisp,aDisp,GFPData_C);
GFP_corr_plot = filtfilt(bDisp,aDisp,GFP_corrected);

fig = figure;
subplot(5,1,2:3)
hold on

yyaxis left
plot(FigTime,CBV_plot,'Color',clr.CBV_final,'LineWidth',lwMain)
ylabel('CBV \Delta F/F0 (%)')

yyaxis right
plot(FigTime,GFP_raw_plot,'-','Color',clr.GFP_raw,'LineWidth',lwMain);
plot(FigTime,GFP_corr_plot,'-','Color',clr.GFP_final,'LineWidth',lwMain)
ylabel('GFP \Delta F/F0 (%)')

lgd = legend('CBV','Drift C','Hemodynamic C','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);
xlim([FigTime(1) FigTime(end)])
title('Hemodynamic Correction LPF')
xlabel('Time (Minutes)')
formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_final);
saveCurrentFigure(fig,saveDir,'13_GFP_b_corrected_HossainMethod',savePNG,savePDF,saveFIG);
%% plot the histogram
% histogram before
fig = figure;

subplot(1,2,1)
m = isfinite(CBVData_C) & isfinite(GFPData_C);

x = CBVData_C(m);
y = GFPData_C(m);

histogram2(x, y, 60, 'DisplayStyle','tile','ShowEmptyBins','on')
axis square
% xlabel('CBV \Delta F/F0 (%)')
% ylabel('GFP \Delta F/F0 (%)')
% title('Before correction')
hold on
xlim([-2.5 2.5]); ylim([-3 3]);

xLine = linspace(prctile(x,1), prctile(x,99), 200);
plot(xLine, polyval(p_slow,xLine), 'Color', clr.fitLine, 'LineWidth', lwFit)
formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,[0 0 0]);

% histogram after
subplot(1,2,2)
m = isfinite(CBVData_C) & isfinite(GFP_corrected);

histogram2(CBVData_C(m), GFP_corrected(m), 60, 'DisplayStyle','tile','ShowEmptyBins','on')
xlim([-2.5 2.5]); ylim([-3 3]);
axis square
% xlabel('CBV \Delta F/F0 (%)')
% ylabel('GFP \Delta F/F0 (%)')
% title('After correction')
formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,[0 0 0]);
saveCurrentFigure(fig,saveDir,'14_Histogram_HossainMethod_before_after',savePNG,savePDF,saveFIG);
%}
%%

%% ============================================================
% SIMPLE HEMODYNAMIC CORRECTION
% scaled GFP and scaled inverted CBV
%% ============================================================

%% ============================================================
%  SCALE RAW GFP AND CBV TO -1 TO +1
%% ============================================================

GFP_min = nanmin(GFPData_C);
GFP_max = nanmax(GFPData_C);
CBV_min = nanmin(CBVData_C);
CBV_max = nanmax(CBVData_C);

GFP_rng = GFP_max - GFP_min;
CBV_rng = CBV_max - CBV_min;

if GFP_rng == 0
    error('GFP range is zero. Cannot scale GFP.');
end

if CBV_rng == 0
    error('CBV range is zero. Cannot scale CBV.');
end

GFP_scaled = 2 .* ((GFPData_C - GFP_min) ./ GFP_rng) - 1;
CBV_scaled = 2 .* ((CBVData_C - CBV_min) ./ CBV_rng) - 1;

% ---------- INVERT CBV ----------
% Hemodynamic absorption usually makes GFP move opposite to CBV
CBV_hemo = 1 - CBV_scaled;

% ---------- OPTIONAL LOW-PASS FOR FITTING ----------
fitLPF = 0.1;   % try 0.1, 0.2, or 0.5
[bFit,aFit] = butter(2, fitLPF/(Fs/2), 'low');

GFP_fit_signal = filtfilt(bFit,aFit,GFP_scaled);
CBV_fit_signal = filtfilt(bFit,aFit,CBV_hemo);

% ---------- FIT MASK ----------
m = isfinite(GFP_fit_signal) & isfinite(CBV_fit_signal);

x = CBV_fit_signal(m);
y = GFP_fit_signal(m);

% ---------- CENTER BOTH SIGNALS ----------
% This removes baseline and fits only shared fluctuations
x0 = x - nanmean(x);
y0 = y - nanmean(y);

% ---------- FIT GAIN ONLY, NO INTERCEPT ----------
gain = (x0' * y0) / (x0' * x0);

% ---------- PREDICT HEMODYNAMIC GFP ----------
CBV_hemo0 = CBV_hemo - nanmean(CBV_hemo);
GFP_hemo_fit = gain .* CBV_hemo0;

% Put fit around GFP baseline
GFP_hemo_fit = GFP_hemo_fit + nanmean(GFP_scaled);

% ---------- FINAL CORRECTION ----------
GFP_corrected = GFP_scaled - GFP_hemo_fit;

% Center residual around zero
GFP_corrected = GFP_corrected - nanmean(GFP_corrected);

%% ============================================================
% DIAGNOSTIC PLOT
%% ============================================================

fig = figure;
subplot(5,1,2:3)
hold on

plot(FigTime, GFP_scaled, '-', ...
    'Color', clr.GFP_drift, 'LineWidth', lwMain);

plot(FigTime, GFP_hemo_fit, '-', ...
    'Color', clr.CBV_final, 'LineWidth', lwMain);

plot(FigTime, GFP_corrected, '-', ...
    'Color', clr.GFP_final, 'LineWidth', lwMain);

yline(0,'k--')

xlabel('Time (Minutes)')
ylabel('Scaled signal')
title('Hemodynamic Correction Diagnostic')

lgd = legend('Scaled GFP','CBV-predicted hemodynamic GFP','Corrected GFP residual','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);

xlim([FigTime(1) FigTime(end)])

formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,[0 0 0]);

saveCurrentFigure(fig,saveDir,'13_HemoCorrection_Diagnostic_simpleGain',savePNG,savePDF,saveFIG);

%% ============================================================
% LOW-PASS DISPLAY
%% ============================================================

LPF_FC = 0.1;
[bDisp,aDisp] = butter(2, LPF_FC/(Fs/2), 'low');

GFP_scaled_plot = filtfilt(bDisp,aDisp,GFP_scaled);
GFP_fit_plot    = filtfilt(bDisp,aDisp,GFP_hemo_fit);
GFP_corr_plot   = filtfilt(bDisp,aDisp,GFP_corrected);
CBV_hemo_plot   = filtfilt(bDisp,aDisp,CBV_hemo);

fig = figure;
subplot(5,1,2:3)
hold on

plot(FigTime, GFP_scaled_plot, '-', ...
    'Color', clr.GFP_drift, 'LineWidth', lwMain);

plot(FigTime, CBV_hemo_plot, '-', ...
    'Color', clr.CBV_final, 'LineWidth', lwMain);

plot(FigTime, GFP_fit_plot, '-', ...
    'Color', [1 0 1], 'LineWidth', lwMain);

plot(FigTime, GFP_corr_plot, '-', ...
    'Color', clr.GFP_final, 'LineWidth', lwMain);

yline(0,'k--')

xlabel('Time (Minutes)')
ylabel('Scaled signal')
title(sprintf('Hemodynamic Correction Diagnostic, LPF %.2f Hz', LPF_FC))

lgd = legend('Scaled GFP','Inverted scaled CBV','CBV-predicted GFP','Corrected GFP','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);

xlim([FigTime(1) FigTime(end)])

formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,[0 0 0]);

saveCurrentFigure(fig,saveDir,'13_HemoCorrection_Diagnostic_simpleGain_LPF',savePNG,savePDF,saveFIG);
%%
%% ============================================
% Plot final GFP: Isosbestic vs Hossain method
% ============================================

% choose a second color so both corrected GFP traces are visible
clr.GFP_isos = [0,170,255]/255;     % cyan/blue-green for isos corrected
clr.GFP_final = [119,172,48]/255;   % your final green for Hossain corrected

%% -------- Version 1: original traces --------
fig = figure;
subplot(5,1,2:3)
hold on

plot(FigTime, dFF_isosCorrected, '-', 'Color', clr.GFP_isos,  'LineWidth', lwMain);
plot(FigTime, GFP_corrected,    '-', 'Color', clr.GFP_final, 'LineWidth', lwMain);

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
ylabel('GFP \Delta F/F0 (%)')
title('Isosbestic vs CBV')

lgd = legend('Isosbestic corrected','CBV corrected','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);

formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_final);
saveCurrentFigure(fig,saveDir,'15_FinalGFP_Isos_vs_Hossain',savePNG,savePDF,saveFIG);

%% -------- Version 2: display-only low-pass < 1 Hz --------
[bDisp,aDisp] = butter(2, .1/(Fs/2), 'low');

GFP_isos_plot    = filtfilt(bDisp,aDisp,dFF_isosCorrected(:));
GFP_hossain_plot = filtfilt(bDisp,aDisp,GFP_corrected(:));

fig = figure;
subplot(5,1,2:3)
hold on

plot(FigTime, GFP_isos_plot,    '-', 'Color', clr.GFP_isos,  'LineWidth', lwMain);
plot(FigTime, GFP_hossain_plot, '-', 'Color', clr.GFP_final, 'LineWidth', lwMain);

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
ylabel('GFP \Delta F/F0 (%)')
title('Isosbestic vs CBV LPF')

lgd = legend('Isosbestic corrected','CBV corrected','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);

formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_final);
saveCurrentFigure(fig,saveDir,'16_FinalGFP_Isos_vs_Hossain_lowpass1Hz',savePNG,savePDF,saveFIG);

%% ============================================
% Compare Isos vs Drift corrected GFP (LPF only)
% ============================================

% Low-pass filter < 1 Hz (display only)
[bDisp,aDisp] = butter(2, .11/(Fs/2), 'low');

GFP_isos_plot  = filtfilt(bDisp,aDisp,dFF_isosCorrected(:));
GFP_drift_plot = filtfilt(bDisp,aDisp,expCorrected_GFP_percentage(:));

fig = figure;
subplot(5,1,2:3)
hold on

plot(FigTime, GFP_drift_plot, '-', 'Color', clr.GFP_final, 'LineWidth', lwMain);
plot(FigTime, GFP_isos_plot,  '-', 'Color', clr.GFP_isos,  'LineWidth', lwMain);

xlim([FigTime(1) FigTime(end)])
xlabel('Time (Minutes)')
ylabel('GFP \Delta F/F0 (%)')
title('Drift vs Isosbestic Correction LPF')

lgd = legend('Drift corrected','405 corrected','Location','best');
styleLegend(lgd,fontName,fontSizeLeg);

formatCurrentAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_final);

saveCurrentFigure(fig,saveDir,'17_GFP_Drift_vs_Isos_lowpass1Hz',savePNG,savePDF,saveFIG);
%% =========================
%  Local functions
%  =========================
function formatCurrentAxes(ax,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,yColor)
    set(ax,...
        'FontName',fontName,...
        'FontSize',fontSizeAx,...
        'XColor',[0 0 0],...
        'YColor',yColor);

    ax.Title.FontName = fontName;
    ax.Title.FontSize = fontSizeTitle;

    ax.XLabel.FontName = fontName;
    ax.XLabel.FontSize = fontSizeLab;
    ax.XLabel.Color = [0 0 0];

    ax.YLabel.FontName = fontName;
    ax.YLabel.FontSize = fontSizeLab;
    ax.YLabel.Color = yColor;
end

function formatYYAxes(ax,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,leftColor,rightColor)
    set(ax,...
        'FontName',fontName,...
        'FontSize',fontSizeAx,...
        'XColor',[0 0 0]);

    ax.Title.FontName = fontName;
    ax.Title.FontSize = fontSizeTitle;

    ax.XLabel.FontName = fontName;
    ax.XLabel.FontSize = fontSizeLab;
    ax.XLabel.Color = [0 0 0];

    yyaxis(ax,'left');
    ax.YColor = leftColor;
    ax.YLabel.FontName = fontName;
    ax.YLabel.FontSize = fontSizeLab;
    ax.YLabel.Color = leftColor;

    yyaxis(ax,'right');
    ax.YColor = rightColor;
    ax.YLabel.FontName = fontName;
    ax.YLabel.FontSize = fontSizeLab;
    ax.YLabel.Color = rightColor;
end

function styleLegend(lgd,fontName,fontSizeLeg)

    set(lgd,...
        'Box','off',...
        'FontName',fontName,...
        'FontSize',fontSizeLeg,...
        'Orientation','horizontal');   % make it horizontal
    
    % try to force everything into one row
    try
        lgd.NumColumns = numel(lgd.String);
    catch
    end

    lgd.ItemTokenSize = [12,10];   % [length, height]

end

function saveCurrentFigure(figH,saveDir,baseName,savePNG,savePDF,saveFIG)
    if savePNG
        saveas(figH, fullfile(saveDir,[baseName '.png']));
    end
    if savePDF
        saveas(figH, fullfile(saveDir,[baseName '.pdf']));
    end
    if saveFIG
        savefig(figH, fullfile(saveDir,[baseName '.fig']));
    end
end