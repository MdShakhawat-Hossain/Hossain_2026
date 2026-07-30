%% ============================================================
%  STANDALONE HEMODYNAMIC CORRECTION
%  Original Hossain slow/fast method
%
%  Output figure:
%       2 x 1 subplot
%
%       Top:
%           CBV vs GFP before correction using yyaxis
%
%       Bottom:
%           CBV vs GFP before and after hemodynamic correction using yyaxis
%
%  IMPORTANT:
%       This code starts from raw FiberData.
%       It performs your original low-pass, exponential/drift correction,
%       then applies the slow/fast CBV-based hemodynamic correction.
%
%  You can select a shorter time chunk near the beginning.
%% ============================================================

close all; clc

%% ============================================================
%  SAVE OPTIONS
%% ============================================================

savePNG = false;
savePDF = true;
saveFIG = false;

saveDir = fullfile(pwd,'PaperFigures');
if ~exist(saveDir,'dir')
    mkdir(saveDir);
end

%% ============================================================
%  CHOOSE DATA CHUNK TO ANALYZE AND PLOT
%% ============================================================

% Set useChunk = true to analyze only a selected time window.
% Time is in minutes after TrimSample.
%
% Example:
%       chunkStartMin = 10;
%       chunkEndMin   = 20;
%
% Set useChunk = false to use the full recording after TrimSample.

useChunk = true;

% chunkStartMin = 1;
% chunkEndMin   = 60;
chunkStartMin = 20;
chunkEndMin   = 50;
%% ============================================================
%  COLORS
%% ============================================================

clr.GFP_final = [180,0,220]/255;%[0,30,0]/255;
clr.CBV_final = [255,0,60]/255;

clr.GFP_raw   = [40,220,40]/255;
clr.GFP_drift = [40,220,40]/255; 
clr.GFP_F0    = [0,0,0]/255;

clr.CBV_raw   = [180,40,140]/255;
clr.CBV_drift = clr.CBV_final;
clr.CBV_F0    = [0,0,0]/255;

clr.fitLine   = [1,1,1];

%% ============================================================
%  FONT / STYLE
%% ============================================================

fontName      = 'Arial';
fontSizeAx    = 14;
fontSizeLab   = 14;
fontSizeTitle = 14;
fontSizeLeg   = 15;
lwMain        = 1.5;
lwFit         = 2;

%% ============================================================
%  LOAD RAW DATA AND DEFINE VARIABLES
%% ============================================================

Fs = FiberData.params.DataFs;

TrimTime = 15;              % seconds
TrimSample = TrimTime * Fs; % trim samples from start

% Your channel convention
% Raw_LH(:,2) = GFP
% Raw_LH(:,3) = CBV
GFPData_raw = FiberData.RawData.Raw_LH(TrimSample:end,2);
CBVData_raw = FiberData.RawData.Raw_LH(TrimSample:end,3);

ForceData = FiberData.pressureSensor(TrimSample:end);

GFPData_raw = GFPData_raw(:);
CBVData_raw = CBVData_raw(:);
ForceData   = ForceData(:);

N0 = min([numel(GFPData_raw), numel(CBVData_raw), numel(ForceData)]);

GFPData_raw = GFPData_raw(1:N0);
CBVData_raw = CBVData_raw(1:N0);
ForceData   = ForceData(1:N0);

FullTimeMin = (0:N0-1)' ./ (Fs*60);

%% ============================================================
%  APPLY OPTIONAL CHUNK SELECTION
%% ============================================================

if useChunk
    chunkMask = FullTimeMin >= chunkStartMin & FullTimeMin <= chunkEndMin;

    if ~any(chunkMask)
        error('Selected chunk %.2f to %.2f min contains no samples.', ...
            chunkStartMin, chunkEndMin);
    end

    GFPData_raw = GFPData_raw(chunkMask);
    CBVData_raw = CBVData_raw(chunkMask);
    ForceData   = ForceData(chunkMask);

    FigTime = FullTimeMin(chunkMask);

    % Reset x-axis to chunk-relative time if desired.
    % Comment this line if you want absolute time after TrimSample.
    FigTime = FigTime - FigTime(1);

    figTitleSuffix = sprintf('%.1f-%.1f min chunk', chunkStartMin, chunkEndMin);
else
    FigTime = FullTimeMin;
    figTitleSuffix = 'full recording';
end

N = numel(GFPData_raw);

%% ============================================================
%  LOW-PASS RAW GFP AND CBV
%% ============================================================

Fc_pre = 1;  % Hz
ord_pre = 3;

[z,p,k] = butter(ord_pre, Fc_pre/(0.5*Fs), 'low');
[sos_Low, g_Low] = zp2sos(z,p,k);

RawGFPData = filtfilt(sos_Low, g_Low, GFPData_raw);
RawCBVData = filtfilt(sos_Low, g_Low, CBVData_raw);

%% ============================================================
%  REMOVE EXPONENTIAL / SLOW DRIFT
%% ============================================================

decay_Freq = FiberData.params.decay_Freq;

[z,p,k] = butter(3, decay_Freq/(0.5*Fs), 'low');
[sos_decay, g_decay] = zp2sos(z,p,k);

LowPassGFPFitData = filtfilt(sos_decay, g_decay, RawGFPData);
LowPassCBVFitData = filtfilt(sos_decay, g_decay, RawCBVData);

DeltaFGFP = RawGFPData - LowPassGFPFitData;
DeltaFCBV = RawCBVData - LowPassCBVFitData;

expCorrected_GFP_percentage = 100 * (DeltaFGFP ./ LowPassGFPFitData);
expCorrected_CBV_percentage = 100 * (DeltaFCBV ./ LowPassCBVFitData);

GFPData_C = expCorrected_GFP_percentage(:);
CBVData_C = expCorrected_CBV_percentage(:);

%% ============================================================
%  FORCE / MOVEMENT MASK
%% ============================================================

forceThreshold = FiberData.params.ArtifactMask.forceThreshold;

if isfield(FiberData.params,'forceMask') && isfield(FiberData.params.forceMask,'padSec')
    padSec = FiberData.params.forceMask.padSec;
else
    padSec = 2;
end

padN = round(padSec * Fs);

moveMask = conv(double(ForceData > forceThreshold), ones(padN,1), 'same') > 0;

% Original method weights
w = ones(size(GFPData_C));
w(moveMask) = 0.25;

%% ============================================================
%  ORIGINAL HOSSAIN SLOW / FAST HEMODYNAMIC CORRECTION
%% ============================================================

% ---------- SLOW / FAST SPLIT ----------
slowWinSec = 5;
win = round(slowWinSec * Fs);

if mod(win,2) == 0
    win = win + 1;
end

CBV_slow = movmedian(CBVData_C, win, 'omitnan');
GFP_slow = movmedian(GFPData_C, win, 'omitnan');

CBV_fast = CBVData_C - CBV_slow;
GFP_fast = GFPData_C - GFP_slow;

% ---------- SLOW FIT MASK ----------
m = isfinite(CBV_slow) & isfinite(GFP_slow) & isfinite(w);

x = CBV_slow(m);
y = GFP_slow(m);
w_fit = w(m);

lo = prctile(x,0.5);
hi = prctile(x,99.5);

keep = x >= lo & x <= hi;

x = x(keep);
y = y(keep);
w_fit = w_fit(keep);

% ---------- PENALIZED SLOW FIT ----------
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

p_slow = [beta(1) beta(2)];

GFP_slow_fit = polyval(p_slow, CBV_slow);

% ---------- FAST FIT ----------
m2 = isfinite(CBV_fast) & isfinite(GFP_fast);

p_fast = polyfit(CBV_fast(m2), GFP_fast(m2), 1);

GFP_fast_fit = polyval(p_fast, CBV_fast);

% ---------- FINAL CORRECTION ----------
% This is your original slow + fast subtraction method.
GFP_corrected = GFPData_C - GFP_slow_fit - GFP_fast_fit;

% Optional recentering for display
% Comment this out if you want the raw residual without recentering.
GFP_corrected = GFP_corrected - nanmedian(GFP_corrected);

%% ============================================================
%  STORE OUTPUTS
%% ============================================================

HemoCorrection.method = 'Original Hossain slow-fast method';

HemoCorrection.Fs = Fs;
HemoCorrection.TrimTime = TrimTime;
HemoCorrection.TrimSample = TrimSample;
HemoCorrection.useChunk = useChunk;
HemoCorrection.chunkStartMin = chunkStartMin;
HemoCorrection.chunkEndMin = chunkEndMin;

HemoCorrection.FigTime = FigTime;

HemoCorrection.GFP_raw = GFPData_raw;
HemoCorrection.CBV_raw = CBVData_raw;

HemoCorrection.GFP_driftCorrected_percent = GFPData_C;
HemoCorrection.CBV_driftCorrected_percent = CBVData_C;

HemoCorrection.CBV_slow = CBV_slow;
HemoCorrection.GFP_slow = GFP_slow;
HemoCorrection.CBV_fast = CBV_fast;
HemoCorrection.GFP_fast = GFP_fast;

HemoCorrection.p_slow = p_slow;
HemoCorrection.p_fast = p_fast;
HemoCorrection.GFP_slow_fit = GFP_slow_fit;
HemoCorrection.GFP_fast_fit = GFP_fast_fit;

HemoCorrection.GFP_corrected = GFP_corrected;

HemoCorrection.moveMask = moveMask;
HemoCorrection.weights = w;

%% ============================================================
%  PLOT: BEFORE AND AFTER CORRECTION, 2 x 1 SUBPLOT
%% ============================================================

fig = figure('Name','Original slow-fast hemodynamic correction', ...
             'Color','w');

%% ---------- TOP: CBV AND GFP BEFORE CORRECTION ----------
subplot(2,1,1)
hold on

yyaxis left
plot(FigTime, CBVData_C, '-', ...
    'Color', clr.CBV_final, ...
    'LineWidth', lwMain);

ylabel('CBV F/F0(%)')

yyaxis right
plot(FigTime, GFPData_C, '-', ...
    'Color', clr.GFP_drift, ...
    'LineWidth', lwMain);
yticks(floor(-rightMax):2:ceil(rightMax))
ylabel('GFP F/F0(%)')
ax = gca;
alignYYAxisZero(ax, CBVData_C, GFPData_C, 0.08);
xlim([FigTime(1) FigTime(end)])
xlabel('Time (min)')
% title(['Before hemodynamic correction: CBV and GFP, ' figTitleSuffix])

lgd = legend('CBV','Photobleaching-corrected GFP','Location','best'); legend('boxoff')
styleLegend(lgd,fontName,fontSizeLeg);

formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_drift);

%% ---------- BOTTOM: CBV, GFP BEFORE, GFP AFTER ----------
subplot(2,1,2)
hold on

yyaxis left
plot(FigTime, CBVData_C, '-', ...
    'Color', clr.CBV_final, ...
    'LineWidth', lwMain);

ylabel('CBV F/F0(%)')

yyaxis right
plot(FigTime, GFPData_C, '-', ...
    'Color', clr.GFP_raw, ...
    'LineWidth', lwMain);

plot(FigTime, GFP_corrected, '-', ...
    'Color', clr.GFP_final, ...
    'LineWidth', lwMain);
yticks(floor(-rightMax):2:ceil(rightMax))
ylabel('GFP F/F0(%)')
ax = gca;
alignYYAxisZero(ax, CBVData_C, GFPData_C, 0.08);
xlim([FigTime(1) FigTime(end)])
xlabel('Time (min)')
% title('After correction: GFP before and hemodynamic-corrected GFP')

lgd = legend('CBV','Photobleaching-corrected GFP','Hymodynamic-corrected GFP','Location','best');legend('boxoff');
styleLegend(lgd,fontName,fontSizeLeg);

formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_final);

saveCurrentFigure(fig,saveDir,'OriginalSlowFast_HemoCorrection_2x1_before_after',savePNG,savePDF,saveFIG);
%% ============================================================
%  PLOT: BEFORE AND AFTER CORRECTION
%  4 x 1 layout, each panel spans 2 rows
%  LPF DISPLAY VERSION
%  yyaxis zero lines are aligned by symmetric y-limits.
%% ============================================================

LPF_display_Hz = 0.1;   % display-only LPF. Try 0.1, 0.2, or 0.5 Hz.

[bDisp,aDisp] = butter(2, LPF_display_Hz/(Fs/2), 'low');

CBV_plot = filtfilt(bDisp,aDisp,CBVData_C);
GFP_before_plot = filtfilt(bDisp,aDisp,GFPData_C);
GFP_after_plot  = filtfilt(bDisp,aDisp,GFP_corrected);

fig = figure('Name','Original slow-fast hemodynamic correction LPF', ...
             'Color','w');

%% ---------- TOP PANEL: CBV AND GFP BEFORE CORRECTION ----------
subplot(5,1,1:2)
hold on

yyaxis left
plot(FigTime, CBV_plot, '-', ...
    'Color', clr.CBV_final, ...
    'LineWidth', lwMain);
yticks(-2:1:2)
ylabel('CBV F/F0 (%)')

yyaxis right
plot(FigTime, GFP_before_plot, '-', ...
    'Color', clr.GFP_drift, ...
    'LineWidth', lwMain);
yticks(floor(-rightMax):2:ceil(rightMax))
ylabel('GFP F/F0 (%)')
% ---------- align yyaxis zero lines ----------
leftMax = max(abs(CBV_plot),[],'omitnan');
rightMax = max(abs(GFP_before_plot),[],'omitnan');

if ~isfinite(leftMax) || leftMax == 0
    leftMax = 1;
end

if ~isfinite(rightMax) || rightMax == 0
    rightMax = 1;
end

padFrac = 0.08;
leftMax = leftMax * (1 + padFrac);
rightMax = rightMax * (1 + padFrac);

yyaxis left
ylim([-leftMax leftMax])

yyaxis right
ylim([-6 6])
yticks(floor(-rightMax):2:ceil(rightMax))
xlim([FigTime(1) FigTime(end)])
xlabel('Time (min)')

lgd = legend('CBV','Photobleaching-corrected GFP','Location','best');
legend('boxoff')
styleLegend(lgd,fontName,fontSizeLeg);

formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_drift);

% Re-apply y-limits after formatting
yyaxis left
ylim([-leftMax leftMax])

% yyaxis right
% ylim([-rightMax rightMax])


%% ---------- BOTTOM PANEL: CBV, GFP BEFORE, GFP AFTER ----------
subplot(5,1,4:5)
hold on

yyaxis left
plot(FigTime, CBV_plot, '-', ...
    'Color', clr.CBV_final, ...
    'LineWidth', lwMain);
yticks(-2:1:2)
ylabel('CBV F/F0 (%)')

yyaxis right
plot(FigTime, GFP_before_plot, '-', ...
    'Color', clr.GFP_raw, ...
    'LineWidth', lwMain);

plot(FigTime, GFP_after_plot, '-', ...
    'Color', clr.GFP_final, ...
    'LineWidth', lwMain);

ylabel('GFP F/F0 (%)')
ylim([-6 6])
yticks(floor(-rightMax):2:ceil(rightMax))
% ---------- align yyaxis zero lines ----------
leftMax = max(abs(CBV_plot),[],'omitnan');
rightMax = max(abs([GFP_before_plot(:); GFP_after_plot(:)]),[],'omitnan');

if ~isfinite(leftMax) || leftMax == 0
    leftMax = 1;
end

if ~isfinite(rightMax) || rightMax == 0
    rightMax = 1;
end

padFrac = 0.08;
leftMax = leftMax * (1 + padFrac);
rightMax = rightMax * (1 + padFrac);

yyaxis left
ylim([-leftMax leftMax])

yyaxis right
ylim([-6 6])

xlim([FigTime(1) FigTime(end)])
xlabel('Time (min)')

lgd = legend('CBV','Photobleaching-corrected GFP','Hemodynamic-corrected GFP','Location','best');
legend('boxoff')
styleLegend(lgd,fontName,fontSizeLeg);

formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.CBV_final,clr.GFP_final);

% Re-apply y-limits after formatting
yyaxis left
ylim([-leftMax leftMax])

% yyaxis right
% ylim([-rightMax rightMax])
% 
saveCurrentFigure(fig,saveDir,'OriginalSlowFast_HemoCorrection_4x1_before_after_LPF',savePNG,savePDF,saveFIG);
%% ============================================================
%  HISTOGRAMS BEFORE AND AFTER HEMODYNAMIC CORRECTION
%% ============================================================

fig = figure('Name','Slow-fast correction histogram', ...
             'Color','w');

%% ---------- BEFORE CORRECTION ----------
subplot(1,2,1)

m = isfinite(CBVData_C) & isfinite(GFPData_C);

x = CBVData_C(m);
y = GFPData_C(m);

histogram2(x,y,60,...
    'DisplayStyle','tile',...
    'ShowEmptyBins','on');

axis square
hold on

xlabel('CBV F/F0 (%)')
ylabel('Photobleaching-corrected GFP F/F0 (%)')

xLine = linspace(prctile(x,1), prctile(x,99), 200);
plot(xLine, polyval(p_slow,xLine), ...
    'Color', clr.fitLine, ...
    'LineWidth', lwFit)

title('Before correction')

set(gca,...
    'FontName',fontName,...
    'FontSize',fontSizeAx,...
    'XColor',[0 0 0],...
    'YColor',[0 0 0]);

%% ---------- AFTER CORRECTION ----------
subplot(1,2,2)

m = isfinite(CBVData_C) & isfinite(GFP_corrected);

x = CBVData_C(m);
y = GFP_corrected(m);

histogram2(x,y,60,...
    'DisplayStyle','tile',...
    'ShowEmptyBins','on');

axis square
hold on

xlabel('CBV F/F0 (%)')
ylabel('Hemodynamic-corrected GFP F/F0 (%)')

title('After correction')

set(gca,...
    'FontName',fontName,...
    'FontSize',fontSizeAx,...
    'XColor',[0 0 0],...
    'YColor',[0 0 0]);

saveCurrentFigure(fig,...
    saveDir,...
    'OriginalSlowFast_HemoCorrection_Histogram_BeforeAfter',...
    savePNG,...
    savePDF,...
    saveFIG);
%% ============================================================
%  FIT / CORRECTION EQUATION AND OVERCORRECTION DIAGNOSTICS
%% ============================================================

% ---------- fitted artifact components ----------
GFP_slow_pred = GFP_slow_fit;
GFP_fast_pred = GFP_fast_fit;
GFP_combined_fit = GFP_slow_pred + GFP_fast_pred;

% ---------- equations ----------
mSlow = p_slow(1);
bSlow = p_slow(2);

mFast = p_fast(1);
bFast = p_fast(2);

bCombined = bSlow + bFast;

fprintf('\n============================================================\n');
fprintf('HEMODYNAMIC CORRECTION EQUATIONS\n');
fprintf('============================================================\n');

fprintf('\nSlow fit:\n');
fprintf('GFP_slow_fit = %.6f * CBV_slow %+ .6f\n', mSlow, bSlow);

fprintf('\nFast fit:\n');
fprintf('GFP_fast_fit = %.6f * CBV_fast %+ .6f\n', mFast, bFast);

fprintf('\nCombined fitted hemodynamic artifact:\n');
fprintf('GFP_hemo_fit = %.6f * CBV_slow %+ .6f * CBV_fast %+ .6f\n', ...
    mSlow, mFast, bCombined);

fprintf('\nFull correction equation:\n');
fprintf('GFP_corrected = GFP - (%.6f * CBV_slow %+ .6f) - (%.6f * CBV_fast %+ .6f)\n', ...
    mSlow, bSlow, mFast, bFast);

fprintf('\nExpanded correction equation:\n');
fprintf('GFP_corrected = GFP %+ .6f * CBV_slow %+ .6f * CBV_fast %+ .6f\n', ...
    -mSlow, -mFast, -bCombined);

fprintf('\nInterpretation per +1%% CBV change:\n');
fprintf('Slow: +1%% CBV_slow predicts %.6f%% GFP_slow artifact\n', mSlow);
fprintf('Fast: +1%% CBV_fast predicts %.6f%% GFP_fast artifact\n', mFast);
fprintf('Correction adds/removes the opposite of these fitted artifacts.\n');

%% ============================================================
%  CORRELATION BEFORE AND AFTER CORRECTION
%% ============================================================

% Full raw relationship
r_full_before = corr(CBVData_C, GFPData_C, 'Rows','complete');
r_full_after  = corr(CBVData_C, GFP_corrected, 'Rows','complete');

% Slow relationship
r_slow_before = corr(CBV_slow, GFP_slow, 'Rows','complete');
r_slow_fit    = corr(CBV_slow, GFP_slow_pred, 'Rows','complete');

% Fast relationship
r_fast_before = corr(CBV_fast, GFP_fast, 'Rows','complete');
r_fast_fit    = corr(CBV_fast, GFP_fast_pred, 'Rows','complete');

% Relationship of CBV with combined fitted artifact
r_artifact_full = corr(CBVData_C, GFP_combined_fit, 'Rows','complete');

% Relationship after correction with slow and fast CBV separately
r_after_slowCBV = corr(CBV_slow, GFP_corrected, 'Rows','complete');
r_after_fastCBV = corr(CBV_fast, GFP_corrected, 'Rows','complete');

fprintf('\n============================================================\n');
fprintf('CORRELATION DIAGNOSTICS\n');
fprintf('============================================================\n');

fprintf('\nFull signal relationship:\n');
fprintf('corr(CBV, GFP before correction)          = %.4f\n', r_full_before);
fprintf('corr(CBV, GFP after correction)           = %.4f\n', r_full_after);

fprintf('\nSlow component relationship:\n');
fprintf('corr(CBV_slow, GFP_slow before correction)= %.4f\n', r_slow_before);
fprintf('corr(CBV_slow, GFP_slow_fit artifact)     = %.4f\n', r_slow_fit);
fprintf('corr(CBV_slow, GFP_corrected after)       = %.4f\n', r_after_slowCBV);

fprintf('\nFast component relationship:\n');
fprintf('corr(CBV_fast, GFP_fast before correction)= %.4f\n', r_fast_before);
fprintf('corr(CBV_fast, GFP_fast_fit artifact)     = %.4f\n', r_fast_fit);
fprintf('corr(CBV_fast, GFP_corrected after)       = %.4f\n', r_after_fastCBV);

fprintf('\nCombined artifact relationship:\n');
fprintf('corr(CBV, combined fitted artifact)        = %.4f\n', r_artifact_full);

%% ============================================================
%  SIMPLE OVERCORRECTION FLAG
%% ============================================================

fprintf('\n============================================================\n');
fprintf('OVERCORRECTION CHECK\n');
fprintf('============================================================\n');

fprintf('\nExpected behavior:\n');
fprintf('If hemodynamic artifact is negative, corr(CBV,GFP) should move toward 0 after correction.\n');
fprintf('If corr flips strongly to the opposite sign after correction, that may indicate overcorrection.\n\n');

if sign(r_full_before) ~= sign(r_full_after) && abs(r_full_after) > 0.20
    fprintf('WARNING: Full CBV-GFP correlation flipped sign and remains sizable after correction.\n');
    fprintf('This may indicate overcorrection.\n');
elseif abs(r_full_after) < abs(r_full_before)
    fprintf('Correction reduced CBV-GFP correlation magnitude. This is generally expected.\n');
else
    fprintf('Correction did not reduce CBV-GFP correlation magnitude. Check fit/correction strength.\n');
end

fprintf('\nBefore |r| = %.4f\n', abs(r_full_before));
fprintf('After  |r| = %.4f\n', abs(r_full_after));
fprintf('Change |r| = %.4f\n\n', abs(r_full_after) - abs(r_full_before));

%% ============================================================
%  STORE DIAGNOSTICS
%% ============================================================

HemoCorrection.GFP_combined_fit = GFP_combined_fit;

HemoCorrection.Equation.slow_slope = mSlow;
HemoCorrection.Equation.slow_intercept = bSlow;
HemoCorrection.Equation.fast_slope = mFast;
HemoCorrection.Equation.fast_intercept = bFast;
HemoCorrection.Equation.combined_intercept = bCombined;

HemoCorrection.Correlation.full_before = r_full_before;
HemoCorrection.Correlation.full_after = r_full_after;
HemoCorrection.Correlation.slow_before = r_slow_before;
HemoCorrection.Correlation.slow_fit = r_slow_fit;
HemoCorrection.Correlation.after_slowCBV = r_after_slowCBV;
HemoCorrection.Correlation.fast_before = r_fast_before;
HemoCorrection.Correlation.fast_fit = r_fast_fit;
HemoCorrection.Correlation.after_fastCBV = r_after_fastCBV;
HemoCorrection.Correlation.artifact_full = r_artifact_full;

%% ============================================================
%  FULL-LENGTH ISOSBESTIC, PHOTOBLEACHING, AND HEMODYNAMIC COMPARISON
%  Uses full-length data after TrimSample.
%  Hemodynamic parameters p_slow and p_fast are NOT recalculated.
%  They are applied from the chunk-based fit.
%% ============================================================

%% ---------- Load full-length raw signals after TrimSample ----------
GFPData_raw_full  = FiberData.RawData.Raw_LH(TrimSample:end,2);
CBVData_raw_full  = FiberData.RawData.Raw_LH(TrimSample:end,3);
IsosData_raw_full = FiberData.RawData.Raw_LH(TrimSample:end,1);

GFPData_raw_full  = GFPData_raw_full(:);
CBVData_raw_full  = CBVData_raw_full(:);
IsosData_raw_full = IsosData_raw_full(:);

Nfull = min([numel(GFPData_raw_full), ...
             numel(CBVData_raw_full), ...
             numel(IsosData_raw_full)]);

GFPData_raw_full  = GFPData_raw_full(1:Nfull);
CBVData_raw_full  = CBVData_raw_full(1:Nfull);
IsosData_raw_full = IsosData_raw_full(1:Nfull);

FigTime_full = (0:Nfull-1)' ./ (Fs*60);

%% ============================================================
%  FULL-LENGTH PHOTOBLEACHING / DRIFT CORRECTION
%% ============================================================

RawGFPData_full  = filtfilt(sos_Low, g_Low, GFPData_raw_full);
RawCBVData_full  = filtfilt(sos_Low, g_Low, CBVData_raw_full);
RawIsosData_full = filtfilt(sos_Low, g_Low, IsosData_raw_full);

LowPassGFPFitData_full  = filtfilt(sos_decay, g_decay, RawGFPData_full);
LowPassCBVFitData_full  = filtfilt(sos_decay, g_decay, RawCBVData_full);
LowPassIsosFitData_full = filtfilt(sos_decay, g_decay, RawIsosData_full);

DeltaFGFP_full  = RawGFPData_full  - LowPassGFPFitData_full;
DeltaFCBV_full  = RawCBVData_full  - LowPassCBVFitData_full;
DeltaFIsos_full = RawIsosData_full - LowPassIsosFitData_full;

GFPData_C_full  = 100 * (DeltaFGFP_full  ./ LowPassGFPFitData_full);
CBVData_C_full  = 100 * (DeltaFCBV_full  ./ LowPassCBVFitData_full);
IsosData_C_full = 100 * (DeltaFIsos_full ./ LowPassIsosFitData_full);

%% ============================================================
%  FULL-LENGTH HEMODYNAMIC CORRECTION
%  Apply chunk-fitted p_slow and p_fast only.
%% ============================================================

CBV_slow_full = movmedian(CBVData_C_full, win, 'omitnan');
GFP_slow_full = movmedian(GFPData_C_full, win, 'omitnan');

CBV_fast_full = CBVData_C_full - CBV_slow_full;
GFP_fast_full = GFPData_C_full - GFP_slow_full;

GFP_slow_fit_full = polyval(p_slow, CBV_slow_full);
GFP_fast_fit_full = polyval(p_fast, CBV_fast_full);

GFP_corrected_full = GFPData_C_full - GFP_slow_fit_full - GFP_fast_fit_full;
GFP_corrected_full = GFP_corrected_full - nanmedian(GFP_corrected_full);

%% ============================================================
%  FULL-LENGTH ISOSBESTIC CORRECTION
%  Uses raw 405 and raw GFP full-length signals.
%% ============================================================

p_isos_full = polyfit(IsosData_raw_full, GFPData_raw_full, 1);
Ffit_isos_full = polyval(p_isos_full, IsosData_raw_full);

dFF_isosCorrected_full = 100 * ((GFPData_raw_full - Ffit_isos_full) ./ Ffit_isos_full);

%% ============================================================
%  DISPLAY FILTERING
%% ============================================================

LPF_iso_Hz = 0.1;
[bIsoDisp,aIsoDisp] = butter(2, LPF_iso_Hz/(Fs/2), 'low');

RawGFP_plot_full    = GFPData_raw_full;
IsoCorr_plot_full   = filtfilt(bIsoDisp,aIsoDisp,dFF_isosCorrected_full);
HemoCorr_plot_full  = filtfilt(bIsoDisp,aIsoDisp,GFP_corrected_full);
PhotoCorr_plot_full = filtfilt(bIsoDisp,aIsoDisp,GFPData_C_full);

%% ============================================================
%  THREE-PANEL COMPARISON FIGURE
%% ============================================================

clr.GFP_isos = [110,170,40]/255;

fig = figure('Name','Full-length isosbestic hemodynamic photobleaching comparison', ...
             'Color','w');

%% ---------- a. Raw GFP vs isosbestic-corrected GFP ----------
subplot(3,1,1)
hold on

yyaxis left
plot(FigTime_full, RawGFP_plot_full, '-', ...
    'Color', clr.GFP_raw, ...
    'LineWidth', lwMain);

ylabel('Raw fluorescence (mV)')

yyaxis right
plot(FigTime_full, IsoCorr_plot_full, '-', ...
    'Color', clr.GFP_isos, ...
    'LineWidth', lwMain);

ylabel('GFP \DeltaF/F0 (%)')

xlim([FigTime_full(1) FigTime_full(end)])
xlabel('Time (min)')

lgd = legend('Raw GFP','Isosbestic corrected','Location','best');
legend('boxoff')
styleLegend(lgd,fontName,fontSizeLeg);

formatYYAxes(gca,fontName,fontSizeAx,fontSizeLab,fontSizeTitle,clr.GFP_raw,clr.GFP_isos);

%% ---------- b. Hemodynamic-corrected vs isosbestic-corrected GFP ----------
subplot(3,1,2)
hold on

plot(FigTime_full, HemoCorr_plot_full, '-', ...
    'Color', clr.GFP_final, ...
    'LineWidth', lwMain);

plot(FigTime_full, IsoCorr_plot_full, '-', ...
    'Color', clr.GFP_isos, ...
    'LineWidth', lwMain);

ylabel('GFP \DeltaF/F0 (%)')
xlim([FigTime_full(1) FigTime_full(end)])
xlabel('Time (min)')

lgd = legend('Hemodynamic corrected','Isosbestic corrected','Location','best');
legend('boxoff')
styleLegend(lgd,fontName,fontSizeLeg);

set(gca,...
    'FontName',fontName,...
    'FontSize',fontSizeAx,...
    'XColor',[0 0 0],...
    'YColor',[0 0 0]);

%% ---------- c. Photobleaching-corrected vs isosbestic-corrected GFP ----------
subplot(3,1,3)
hold on

plot(FigTime_full, PhotoCorr_plot_full, '-', ...
    'Color', clr.GFP_drift, ...
    'LineWidth', lwMain);

plot(FigTime_full, IsoCorr_plot_full, '-', ...
    'Color', clr.GFP_isos, ...
    'LineWidth', lwMain);

ylabel('GFP \DeltaF/F0 (%)')
xlim([FigTime_full(1) FigTime_full(end)])
xlabel('Time (min)')

lgd = legend('Photobleaching corrected','Isosbestic corrected','Location','best');
legend('boxoff')
styleLegend(lgd,fontName,fontSizeLeg);

set(gca,...
    'FontName',fontName,...
    'FontSize',fontSizeAx,...
    'XColor',[0 0 0],...
    'YColor',[0 0 0]);

saveCurrentFigure(fig,...
    saveDir,...
    'FullLength_Isosbestic_Hemodynamic_Photobleaching_Comparison',...
    savePNG,...
    savePDF,...
    saveFIG);

%% ============================================================
%  STORE FULL-LENGTH COMPARISON OUTPUTS
%% ============================================================

HemoCorrection.FullLength.FigTime = FigTime_full;

HemoCorrection.FullLength.GFP_raw = GFPData_raw_full;
HemoCorrection.FullLength.CBV_raw = CBVData_raw_full;
HemoCorrection.FullLength.Isos_raw = IsosData_raw_full;

HemoCorrection.FullLength.GFP_photobleachingCorrected = GFPData_C_full;
HemoCorrection.FullLength.CBV_photobleachingCorrected = CBVData_C_full;
HemoCorrection.FullLength.Isos_photobleachingCorrected = IsosData_C_full;

HemoCorrection.FullLength.GFP_hemodynamicCorrected = GFP_corrected_full;
HemoCorrection.FullLength.GFP_isosbesticCorrected = dFF_isosCorrected_full;

HemoCorrection.FullLength.p_isos = p_isos_full;

HemoCorrection.FullLength.p_slow_fromChunk = p_slow;
HemoCorrection.FullLength.p_fast_fromChunk = p_fast;

fprintf('\nFull-length comparison generated using chunk-fitted hemodynamic parameters.\n');
fprintf('Hemodynamic slow fit from chunk: GFP_slow_fit = %.6f * CBV_slow %+ .6f\n', ...
    p_slow(1), p_slow(2));
fprintf('Hemodynamic fast fit from chunk: GFP_fast_fit = %.6f * CBV_fast %+ .6f\n', ...
    p_fast(1), p_fast(2));
fprintf('Isosbestic fit full-length: GFP_raw_fit = %.6f * Isos_raw %+ .6f\n\n', ...
    p_isos_full(1), p_isos_full(2));
%% ============================================================
%  PRINT SUMMARY
%% ============================================================

r_before = corr(CBVData_C, GFPData_C, 'Rows','complete');
r_after  = corr(CBVData_C, GFP_corrected, 'Rows','complete');

fprintf('\nOriginal slow-fast hemodynamic correction complete.\n');
fprintf('Data chunk used: %s\n', figTitleSuffix);
fprintf('Slow window: %.2f sec\n', slowWinSec);
fprintf('Asymmetric penalty kAsym: %.2f\n', kAsym);
fprintf('Iterations: %d\n', nIter);
fprintf('Slow fit slope: %.6f\n', p_slow(1));
fprintf('Slow fit intercept: %.6f\n', p_slow(2));
fprintf('Fast fit slope: %.6f\n', p_fast(1));
fprintf('Fast fit intercept: %.6f\n', p_fast(2));
fprintf('Before correction corr(CBV, GFP): %.4f\n', r_before);
fprintf('After correction corr(CBV, corrected GFP): %.4f\n\n', r_after);

%% ============================================================
%  LOCAL FUNCTIONS
%% ============================================================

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
        'Orientation','horizontal');

    try
        lgd.NumColumns = numel(lgd.String);
    catch
    end

    lgd.ItemTokenSize = [12,10];
end

function saveCurrentFigure(figH,saveDir,baseName,savePNG,savePDF,saveFIG)

    if ~exist(saveDir,'dir')
        mkdir(saveDir);
    end

    stub = baseName;

    set(figH,'PaperPositionMode','auto');
    set(figH,'Renderer','painters');

    if savePDF
        print(figH, fullfile(saveDir,[stub '.pdf']), ...
            '-dpdf', '-painters');
    end

    if savePNG
        print(figH, fullfile(saveDir,[stub '.png']), ...
            '-dpng', '-r300');
    end

    if saveFIG
        savefig(figH, fullfile(saveDir,[stub '.fig']));
    end
end

function alignYYAxisZero(ax,leftData,rightData,padFrac)

    if nargin < 4
        padFrac = 0.08;
    end

    leftData = leftData(:);
    rightData = rightData(:);

    leftData = leftData(isfinite(leftData));
    rightData = rightData(isfinite(rightData));

    if isempty(leftData)
        leftMax = 1;
    else
        leftMax = max(abs(leftData));
    end

    if isempty(rightData)
        rightMax = 1;
    else
        rightMax = max(abs(rightData));
    end

    if leftMax == 0 || ~isfinite(leftMax)
        leftMax = 1;
    end

    if rightMax == 0 || ~isfinite(rightMax)
        rightMax = 1;
    end

    leftMax = leftMax * (1 + padFrac);
    rightMax = rightMax * (1 + padFrac);

    yyaxis(ax,'left')
    ylim(ax,[-leftMax leftMax])

    yyaxis(ax,'right')
    ylim(ax,[-rightMax rightMax])
end