function [expCorrected_percentage, expCorrected_ZScored, Params, ForceT] = Correct_Exponential_Decay(FiberData, Forcesensor, Params, ChannelName, trimStart, trimEnd)
% Correct_Exponential_Decay
%
% NEW (per your request):
%   - NO movement mask, NO force-threshold caching, NO force-based exclusion
%   - NO high-pass filter
%   - Filter-based decay correction (old method style):
%       1) Optional pre-LPF (Params.sos_Low, Params.g_Low) ~ 5 Hz (you said ~5 Hz)
%       2) Very-low LPF baseline F0 (Params.decay_Freq, default 0.001 Hz)
%       3) DeltaF = RawData - F0
%       4) %dF/F0 = 100 * (DeltaF ./ F0)
%   - Z-score computed EXACTLY like your newer version:
%       z = (percent - mean(percent)) / std(percent)
%
% INPUTS:
%   FiberData  : [N x 3] columns = 405, 465, 560
%   Forcesensor: unused (kept for signature compatibility); returned trimmed as ForceT
%   Params     : must contain Params.DataFs, and ideally Params.sos_Low/Params.g_Low
%   ChannelName: string for filenames
%   trimStart, trimEnd: seconds to remove from start/end
%
% OUTPUTS:
%   expCorrected_percentage: struct with fields F405/F465/F560 (%dF/F0)
%   expCorrected_ZScored   : struct with fields F405/F465/F560 (z-scored %dF/F0)
%   Params                 : updated with decay filter params used
%   ForceT                 : trimmed force sensor (if provided), otherwise []

Fs = Params.DataFs;

%% ------------------------------------------------------------
% 0) Basic checks + defaults
% ------------------------------------------------------------
if nargin < 6
    error('Not enough inputs.');
end
if isempty(FiberData) || size(FiberData,2) < 3
    error('FiberData must be [N x 3] with columns [405 465 560].');
end

% Make sure Params.savepath is a char for filenames
if ~isfield(Params,'savepath') || isempty(Params.savepath)
    Params.savepath = '';
end
saveStem = char(string(Params.savepath));
saveStem = strrep(saveStem,' ',''); % avoid spaces

% Decay LPF cutoff (Hz) to estimate F0
Params.decay_Freq = 0.001; 


% pre-LPF make a sensible default at 5 Hz

Fc_pre = 5;  % Hz
ord_pre = 3; 
[z,p,k] = butter(ord_pre, Fc_pre/(0.5*Fs), 'low');
[Params.sos_Low, Params.g_Low] = zp2sos(z,p,k);


%% ------------------------------------------------------------
% 1) TRIM FIRST (same workflow style as your newer version)
% ------------------------------------------------------------
FiberDataFull   = double(FiberData);
ForcesensorFull = Forcesensor;

Nfull = size(FiberDataFull,1);

sampleStart = max(0, floor(trimStart*Fs));
sampleEnd   = max(0, floor(trimEnd*Fs));
if sampleStart + sampleEnd >= Nfull-1
    error('trimStart+trimEnd removes too much data.');
end

idxKeepFull = (sampleStart+1):(Nfull-sampleEnd);

FiberDataT = FiberDataFull(idxKeepFull,:);
if ~isempty(ForcesensorFull)
    ForceT = double(ForcesensorFull(idxKeepFull,:));
else
    ForceT = [];
end

Nt = size(FiberDataT,1);

%% ------------------------------------------------------------
% 2) FILTER-BASED DECAY CORRECTION (NO HIGHPASS)
%    RawData (5 Hz LPF) -> F0 (very low LPF) -> DeltaF = RawData - F0
% ------------------------------------------------------------
% Pre-LPF (typically ~5 Hz)
RawData = filtfilt(Params.sos_Low, Params.g_Low, FiberDataT);

% Build very-low LPF for baseline F0
[z,p,k] = butter(3, Params.decay_Freq/(0.5*Fs), 'low');
[Params.sos_decay, Params.g_decay] = zp2sos(z,p,k);

% Baseline (F0)
LowPassFitData = filtfilt(Params.sos_decay, Params.g_decay, RawData);

% DeltaF (no high-pass)
DeltaF = RawData - LowPassFitData;

% %dF/F0
dFF = DeltaF ./ LowPassFitData;

expCorrected_percentage.F405 = 100*dFF(:,1);
expCorrected_percentage.F465 = 100*dFF(:,2);
expCorrected_percentage.F560 = 100*dFF(:,3);

% Store some info (kept light, no movement mask fields)
Params.DecayFit = struct();
Params.DecayFit(1).Method = 'LPFbaseline_subtraction';
Params.DecayFit(1).preLPF_Hz = 'Params.sos_Low/Params.g_Low';
Params.DecayFit(1).decay_Freq_Hz = Params.decay_Freq;
Params.DecayFit(1).Fs = Fs;

%% ------------------------------------------------------------
% 3) Plotting (kept similar to your newer version; no force panel needed)
% ------------------------------------------------------------
figTime = (1:Nt)'/(Fs*60); % minutes

% Output folder for plots
outDir = '../Figures/Corrections/';
if ~exist(outDir,'dir'), mkdir(outDir); end

%% =================== GLOBAL STYLE ===================
FS = 10;
LW = 1.2;

applyAx = @(ax) set(ax,'Box','off','TickDir','in','LineWidth',1,...
    'FontName','Arial','FontSize',FS);

%% ========================= 405 =========================
PercentImage405 = figure('Color','w','Units','normalized','Position',[0.2 0.1 0.45 0.7]);
tl = tiledlayout(4,1,'TileSpacing','compact','Padding','compact');

ax(1) = nexttile;
p1 = plot(figTime, RawData(:,1),'LineWidth',LW); hold on
p2 = plot(figTime, LowPassFitData(:,1),'LineWidth',LW);
ylabel('Fluorescence')
title('405nm: Decay correction','FontWeight','normal')
legend([p1 p2],{'Raw','F0'},'Location','best','Box','off')
set(gca,'XTickLabel',[])
applyAx(gca)

ax(2) = nexttile;
p3 = plot(figTime, DeltaF(:,1),'LineWidth',LW);
ylabel('\DeltaF')
title('405nm: \DeltaF = RawData - F0','FontWeight','normal')
legend(p3,'\DeltaF','Location','best','Box','off')
set(gca,'XTickLabel',[])
applyAx(gca)

ax(3) = nexttile([2 1]);
p4 = plot(figTime, expCorrected_percentage.F405,'LineWidth',LW);
xlabel('Time (minutes)')
ylabel('\DeltaF/F (%)')
title('405nm: %\DeltaF/F0','FontWeight','normal')
legend(p4,'\DeltaF/F (%)','Location','best','Box','off')
applyAx(gca)

linkaxes(ax,'x')
xlim([figTime(1) figTime(end)])

exportgraphics(gcf,fullfile(outDir,[saveStem 'expcorrected_percentage' ChannelName '405.png']),'Resolution',300)
close(PercentImage405)

%% ========================= 465 =========================
PercentImage465 = figure('Color','w','Units','normalized','Position',[0.2 0.1 0.45 0.7]);
tl = tiledlayout(4,1,'TileSpacing','compact','Padding','compact');

ax2(1) = nexttile;
p1 = plot(figTime, RawData(:,2),'LineWidth',LW); hold on
p2 = plot(figTime, LowPassFitData(:,2),'LineWidth',LW);
ylabel('Fluorescence')
title('465nm: Decay correction','FontWeight','normal')
legend([p1 p2],{'RawData','F0'},'Location','best','Box','off')
set(gca,'XTickLabel',[])
applyAx(gca)

ax2(2) = nexttile;
p3 = plot(figTime, DeltaF(:,2),'LineWidth',LW);
ylabel('\DeltaF')
title('465nm: \DeltaF = RawData - F0','FontWeight','normal')
legend(p3,'\DeltaF','Location','best','Box','off')
set(gca,'XTickLabel',[])
applyAx(gca)

ax2(3) = nexttile([2 1]);
p4 = plot(figTime, expCorrected_percentage.F465,'LineWidth',LW);
xlabel('Time (minutes)')
ylabel('\DeltaF/F (%)')
title('465nm: %\DeltaF/F0','FontWeight','normal')
legend(p4,'\DeltaF/F (%)','Location','best','Box','off')
applyAx(gca)

linkaxes(ax2,'x')
xlim([figTime(1) figTime(end)])

exportgraphics(gcf,fullfile(outDir,[saveStem 'expcorrected_percentage' ChannelName '465.png']),'Resolution',300)
close(PercentImage465)

%% ========================= 560 =========================
PercentImage560 = figure('Color','w','Units','normalized','Position',[0.2 0.1 0.45 0.7]);
tl = tiledlayout(4,1,'TileSpacing','compact','Padding','compact');

ax3(1) = nexttile;
p1 = plot(figTime, RawData(:,3),'LineWidth',LW); hold on
p2 = plot(figTime, LowPassFitData(:,3),'LineWidth',LW);
ylabel('Fluorescence')
title('560nm: Decay correction','FontWeight','normal')
legend([p1 p2],{'RawData','F0'},'Location','best','Box','off')
set(gca,'XTickLabel',[])
applyAx(gca)

ax3(2) = nexttile;
p3 = plot(figTime, DeltaF(:,3),'LineWidth',LW);
ylabel('\DeltaF')
title('560nm: \DeltaF = RawData - F0','FontWeight','normal')
legend(p3,'\DeltaF','Location','best','Box','off')
set(gca,'XTickLabel',[])
applyAx(gca)

ax3(3) = nexttile([2 1]);
p4 = plot(figTime, expCorrected_percentage.F560,'LineWidth',LW);
xlabel('Time (minutes)')
ylabel('\DeltaF/F (%)')
title('560nm: %\DeltaF/F0','FontWeight','normal')
legend(p4,'\DeltaF/F (%)','Location','best','Box','off')
applyAx(gca)

linkaxes(ax3,'x')
xlim([figTime(1) figTime(end)])

exportgraphics(gcf,fullfile(outDir,[saveStem 'expcorrected_percentage' ChannelName '560.png']),'Resolution',300)
close(PercentImage560)
%% Figure 4: middle 10 minutes only, linked subplots (same idea as your newer version)
midDurMin  = 10;
midDurSamp = round(midDurMin*60*Fs);

N = numel(figTime);
midCenter = round(N/2);
idxMid = (midCenter - floor(midDurSamp/2)) : (midCenter + ceil(midDurSamp/2) - 1);
idxMid = idxMid(idxMid >= 1 & idxMid <= N);

Fig4 = figure;

ax4(1) = subplot(2,1,1);
h465 = plot(figTime(idxMid), expCorrected_percentage.F465(idxMid), 'LineWidth', 1);
h465.Color = [0.29 0.33 0.13];
ylabel('\DeltaF/F (%) 465');
title('dF/F (465) – middle 10 min');
grid on
set(gca,'XTickLabel',[])

ax4(2) = subplot(2,1,2);
h560 = plot(figTime(idxMid), expCorrected_percentage.F560(idxMid), 'LineWidth', 1);
h560.Color = [0.64 0.00 0.00];
ylabel('\DeltaF/F (%) 560');
xlabel('Time (minutes)');
title('dF/F (560) – middle 10 min');
grid on

linkaxes(ax4,'x');
xlim([figTime(idxMid(1)) figTime(idxMid(end))]);

Fig4.WindowState = 'minimized';
drawnow;

saveas(gcf, fullfile(outDir, [saveStem 'expcorrected_percentage' ChannelName '465_560_middle10min.png']), 'png');
close(Fig4);

%% ------------------------------------------------------------
% 4) Z-score (NEW VERSION STYLE: z-score the PERCENT signal)
% ------------------------------------------------------------
expCorrected_ZScored = struct();
expCorrected_ZScored.F405 = (expCorrected_percentage.F405 - mean(expCorrected_percentage.F405,'omitnan')) ./ std(expCorrected_percentage.F405,0,'omitnan');
expCorrected_ZScored.F465 = (expCorrected_percentage.F465 - mean(expCorrected_percentage.F465,'omitnan')) ./ std(expCorrected_percentage.F465,0,'omitnan');
expCorrected_ZScored.F560 = (expCorrected_percentage.F560 - mean(expCorrected_percentage.F560,'omitnan')) ./ std(expCorrected_percentage.F560,0,'omitnan');

end
