function plot_experiment_figure1(SpecData,ProcData)
% plot_experiment_figure1
% -------------------------------------------------------------------------
% Rules implemented:
%   - NO filters (no butter/filtfilt, no medfilt1, no sgolayfilt, no hampel)
%   - Only RESAMPLE for plotting
%   - Sleep bar drawn ON EVERY subplot (no dedicated sleep subplot)
%   - Sleep bar is drawn in the "TITLE MARGIN" using FIGURE ANNOTATIONS:
%       -> does NOT change ylim, does NOT cover data
%   - Legends in NORTHEAST, no box, smaller token
%   - Plot FULL signal by default; change XLIM_MIN / XLIM_MAX in USER CONTROLS
%   - GFP and CBV use ONE y-axis (no yyaxis)
%   - Pupil color = dark candy apple red
%   - Spectrogram uses PRECOMPUTED SpecData (cortical_LH.normS, T, F)
%   - Publication ready: tiledlayout compact, ticks inward, xticks every 5 min
%   - Saves PNG + FIG in current folder (currently commented per your code)
% -------------------------------------------------------------------------

clc; close all

%% ==================== USER CONTROLS ====================
saveDir   = pwd;
baseName  = 'experiment_figure1_zoomed';

% Plot full by default:
XLIM_MIN = 0;                                   % minutes
XLIM_MAX = ProcData.notes.trialDuration_sec/60; % minutes

XTICK_STEP    = 5;   % minutes
resample_rate = 5;   % Hz

% Sleep bar thickness as FRACTION OF AVAILABLE TITLE MARGIN (0..1)
% (this does NOT affect ylim, and will NOT cover data)
STRIP_FRAC_LINE = 0.80;
STRIP_FRAC_GFP  = 0.80;
STRIP_FRAC_SPEC = 0.80;

%% ==================== COLORS (keep yours + requested pupil color) ====================
% colNE      = [0.4660 0.6740 0.1880]; % NE
colNE      = [0.53    0.3   0.62]; %CaMKIIa RH
% colACh     = [0 0.4470 0.7410]; % ACh
colACh     = [1.00 0.75 0.20];% CaMKII LH
colCBV_LH  = [71 3 6]/255;
colCBV_RH  = [255 0 60]/255;
colEMG     = [0.10 0.10 0.10];

% Pupil: dark candy apple red
colPupil   = [164 0 0]/255;

if exist('colors','file') == 2
    colWhisk = colors('dark pink');
else
    colWhisk = [0.78 0.20 0.51];
end

colAwake = [0 64 64]/255;
colNREM  = [0 174 239]/255;
colREM   = [190 30 45]/255;

lw = 1.1;

%% ==================== RESAMPLE ONLY (NO FILTERS) ====================
FsIn = ProcData.notes.dsFs;

whiskerAngle_rs = resample( ProcData.data.whiskerAngle(:), resample_rate, FsIn);
pupilZ_rs       = resample( ProcData.data.Pupil.zDiameter(:), resample_rate, FsIn);
emgPower_rs     = resample( ProcData.data.EMG.emg(:), resample_rate, FsIn);

NE_GFP_rs       = resample(ProcData.data.GFP.P_NE_E(:),  resample_rate, FsIn);
ACh_GFP_rs      = resample(ProcData.data.GFP.P_ACh_E(:), resample_rate, FsIn);

CBV_LH_rs       = resample(ProcData.data.CBV.P_ACh_E(:), resample_rate, FsIn);
CBV_RH_rs       = resample(ProcData.data.CBV.P_NE_E(:),  resample_rate, FsIn);

%% ==================== TIME (minutes) ====================
t = (0:numel(emgPower_rs)-1)./(resample_rate*60);

L = min([numel(t), numel(whiskerAngle_rs), numel(pupilZ_rs), numel(emgPower_rs), ...
         numel(NE_GFP_rs), numel(ACh_GFP_rs), numel(CBV_LH_rs), numel(CBV_RH_rs)]);
t = t(1:L);

whiskerAngle_rs = whiskerAngle_rs(1:L);
pupilZ_rs       = pupilZ_rs(1:L);
emgPower_rs     = emgPower_rs(1:L);
NE_GFP_rs       = NE_GFP_rs(1:L);
ACh_GFP_rs      = ACh_GFP_rs(1:L);
CBV_LH_rs       = CBV_LH_rs(1:L);
CBV_RH_rs       = CBV_RH_rs(1:L);

%% ===== Median filter CBV (1 second window) =====
cbvMedWin = round(resample_rate*1); % 1 s window
if mod(cbvMedWin,2)==0
    cbvMedWin = cbvMedWin + 1;      % make odd
end

CBV_LH_rs = medfilt1(CBV_LH_rs, cbvMedWin, 'omitnan', 'truncate');
CBV_RH_rs = medfilt1(CBV_RH_rs, cbvMedWin, 'omitnan', 'truncate');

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

%% ==================== FIGURE ====================
if ~isfolder(saveDir), mkdir(saveDir); end

figHandle = figure('Color','w');
set(figHandle,'Units','normalized','OuterPosition',[0 0 1 1]);
set(figHandle,'Renderer','opengl');


% figHandle = figure('Color','w');
% set(figHandle,'Units','pixels');
% figHandle.Position = get(0,'DefaultFigurePosition');



% Rows: EMG(1), Whisk(1), Pupil(1), GFP(2), CBV(2), Spec(2) => 9 rows
tl = tiledlayout(figHandle,9,1,'TileSpacing','compact','Padding','compact');

% xticks every 5 minutes
xTicks = (ceil(XLIM_MIN/XTICK_STEP)*XTICK_STEP):XTICK_STEP:(floor(XLIM_MAX/XTICK_STEP)*XTICK_STEP);
if isempty(xTicks), xTicks = [XLIM_MIN XLIM_MAX]; end

applyPub = @(a) set(a,'TickDir','in','Box','off','FontName','Arial','FontSize',10,'LineWidth',1, ...
    'XLim',[XLIM_MIN XLIM_MAX],'XTick',xTicks);

legendNE = @(lg) set(lg,'Box','off','Location','northeast','ItemTokenSize',[10 8]);

%% ==================== PLOTS ====================
ax1 = nexttile(tl,1);
h1 = plot(t, emgPower_rs, 'Color', colEMG, 'LineWidth', lw);
ylabel('EMG Power'); applyPub(ax1);
lg = legend(ax1, h1, 'EMG Power','Location','northeast'); legendNE(lg);
ax1.XTickLabel = [];

ax2 = nexttile(tl,2);
h2 = plot(t, whiskerAngle_rs, 'Color', colWhisk, 'LineWidth', lw);
ylabel('Whisk (deg)'); applyPub(ax2);
lg = legend(ax2, h2, 'Whisker Angle','Location','northeast'); legendNE(lg);
ax2.XTickLabel = [];

ax3 = nexttile(tl,3);
h3 = plot(t, pupilZ_rs, 'Color', colPupil, 'LineWidth', lw);
ylabel('Pupil (Z)'); applyPub(ax3);
lg = legend(ax3, h3, 'Pupil Diameter','Location','northeast'); legendNE(lg);
ax3.XTickLabel = [];

ax4 = nexttile(tl,[2 1]);
% h4a = plot(t, NE_GFP_rs,  'Color', colNE,  'LineWidth', lw); hold on
h4b = plot(t, ACh_GFP_rs, 'Color', colACh, 'LineWidth', lw); hold on
h4a = plot(t, NE_GFP_rs,  'Color', colNE,  'LineWidth', lw); hold off

% ylabel('GFP \DeltaF/F (%)'); applyPub(ax4);
% ylim([-10 15]);
ylabel('CaMKIIa \DeltaF/F (%)'); applyPub(ax4);

lg = legend(ax4, [h4a h4b], {'RH','LH'}); legendNE(lg);
ax4.XTickLabel = [];

ax5 = nexttile(tl,[2 1]);
h5a = plot(t, CBV_LH_rs, 'Color', colCBV_LH, 'LineWidth', lw); hold on
h5b = plot(t, CBV_RH_rs, 'Color', colCBV_RH, 'LineWidth', lw); hold off
ylabel('CBV \DeltaF/F (%)'); 
% ylim([-2 2]); 
applyPub(ax5);
lg = legend(ax5, [h5a h5b], {'CBV LH','CBV RH'}); legendNE(lg);
ax5.XTickLabel = [];

ax6 = nexttile(tl,[2 1]);

if exist('Semilog_ImageSC','file') == 2
    Semilog_ImageSC(T/60, F, cortical_LHnormS, 'y');
    axis xy
else
    imagesc(T/60, F, cortical_LHnormS);
    axis xy
    set(ax6,'YScale','log');
end

colormap(ax6, parula);
c6 = colorbar(ax6);

ylabel(c6,'\DeltaP/P (%)');
caxis(ax6,[-100 100]);
yticks(ax6,[4 8 15 30 100]);
ylim(ax6,[1.5 59]);
ylabel(ax6,'Frequency (Hz)');
xlabel(ax6,'Time (minutes)');

applyPub(ax6);      
drawnow;             

ax1Pos = get(ax1,'Position');
ax6Pos = get(ax6,'Position');
ax6Pos(3) = ax1Pos(3);
ax6Pos(4) = ax1Pos(4);
set(ax6,'Position',ax6Pos);

drawnow;              

linkaxes([ax1 ax2 ax3 ax4 ax5 ax6],'x');
ax6.XTickLabelMode = 'auto';
ax1.XTickLabel = []; ax2.XTickLabel = []; ax3.XTickLabel = []; ax4.XTickLabel = []; ax5.XTickLabel = [];

%% ==================== SLEEP BARS (TITLE MARGIN via ANNOTATIONS) ====================
% Call after layout is finalized:
drawnow;

addSleepBarTitleMargin(ax1, STRIP_FRAC_LINE);
addSleepBarTitleMargin(ax2, STRIP_FRAC_LINE);
addSleepBarTitleMargin(ax3, STRIP_FRAC_LINE);
addSleepBarTitleMargin(ax4, STRIP_FRAC_GFP);
addSleepBarTitleMargin(ax5, STRIP_FRAC_LINE);
addSleepBarTitleMargin(ax6, STRIP_FRAC_SPEC);
%% ===== SURGICAL: zoom to minutes 5–15 right before save =====
% drawnow;
% set([ax1 ax2 ax3 ax4 ax5 ax6], 'XLim', [40 45]);  % minutes
% drawnow;

%% ===== Reset figure to MATLAB default size so zoomed view fills figure =====
% set(figHandle,'Units','pixels');
% % figHandle.Position = get(0,'DefaultFigurePosition');
% drawnow;

%% ===== Draw sleep bars for the new xlim window =====
% addSleepBarTitleMargin(ax1, STRIP_FRAC_LINE);
% addSleepBarTitleMargin(ax2, STRIP_FRAC_LINE);
% addSleepBarTitleMargin(ax3, STRIP_FRAC_LINE);
% addSleepBarTitleMargin(ax4, STRIP_FRAC_GFP);
% addSleepBarTitleMargin(ax5, STRIP_FRAC_LINE);
% addSleepBarTitleMargin(ax6, STRIP_FRAC_SPEC);
% drawnow;
%% ==================== SAVE ====================
set(findall(figHandle,'-property','FaceAlpha'),'FaceAlpha',1);
set(findall(figHandle,'-property','EdgeAlpha'),'EdgeAlpha',1);

pngFile = fullfile(saveDir, [baseName '.png']);
print(figHandle,'-dpng','-r300', pngFile);
%
% figFile = fullfile(saveDir, [baseName '.fig']);
% savefig(figHandle, figFile);

%% ==================== LOCAL HELPER: ANNOTATION SLEEP BAR ====================
    function addSleepBarTitleMargin(axh, fracOfTitleMargin)
        % Draw sleep bar in the title margin above axh using annotations.
        % Never changes ylim and never covers data.

        if nargin < 2 || isempty(fracOfTitleMargin)
            fracOfTitleMargin = 0.8; % 0..1 of the available title margin
        end

        fig = ancestor(axh,'figure');

        % Ensure positions are finalized
        drawnow;

        % Work in normalized coordinates
        oldUnits = axh.Units;
        axh.Units = 'normalized';
        pos   = axh.Position;        % inner plot box
        outer = axh.OuterPosition;   % includes label/title area
        axh.Units = oldUnits;

        posTop   = pos(2) + pos(4);
        outerTop = outer(2) + outer(4);
        topMargin = outerTop - posTop;

        % If tiledlayout gives almost no top margin, create a tiny one by shrinking axis a bit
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

        % Bar geometry in normalized figure units
        barH = max(0.008, min(topMargin * fracOfTitleMargin, 0.03)); % cap height
        gap  = max(0.001, (topMargin - barH) * 0.5);

        barX = pos(1);
        barY = posTop + gap;
        barW = pos(3);

        % Remove existing annotations for this axis (avoid stacking on rerun)
        tagPrefix = sprintf('SleepBar_%0.6f_', double(axh));
        anns = findall(fig,'Type','annotation');
        for k = 1:numel(anns)
            if isprop(anns(k),'Tag') && startsWith(anns(k).Tag, tagPrefix)
                delete(anns(k));
            end
        end

        % Map time to bar coordinates using current xlim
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
                end

                x0 = timeVecSleep(ii);
                x1 = x0 + binDurMin;

                % clip to current xlim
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

end
