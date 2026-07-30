function plot_experiment_figure1_stimSleepOverlay(SpecData,ProcData)
% plot_experiment_figure1_OptoStimOverlayData
% -------------------------------------------------------------------------
% Paper-style figure with:
%   - NO whisk
%   - NO EMG
%   - NO CBV LH (ACh)
%   - NO GFP LH (ACh)
%   - keeps only:
%       1) Pupil
%       2) GFP RH
%       3) CBV RH
%       4) Spectrogram
%   - sleep bar in title margin for every subplot
%   - OptoStim onset lines plotted OVER THE DATA
%   - another dashed line 5 s after each onset
%
% Assumes ProcData.data.stimulations.OptoStim is in SECONDS
% -------------------------------------------------------------------------

clc; 
% close all

%% ==================== USER CONTROLS ====================
saveDir   = pwd;
baseName  = 'experiment_figure1_OptoStimOverlayData';

XLIM_MIN = 15.5;%0;                                   % minutes
XLIM_MAX = 21.5;%ProcData.notes.trialDuration_sec/60; % minutes

XTICK_STEP    = 2;   % minutes
resample_rate = 30;   % Hz

STRIP_FRAC_LINE = 0.80;
STRIP_FRAC_GFP  = 0.80;
STRIP_FRAC_SPEC = 0.80;

useMedianFilterCBV = true;
cbvMedWinSec = 1;

% stim line appearance
stimColorOnset  = [0 0 0];
stimColorPlus5  = [0.35 0.35 0.35];
stimLineWidth   = 0.9;
stimLineStyle1  = '-';
stimLineStyle2  = '--';

%% ==================== COLORS ====================
colNE      = [0.53 0.3 0.62];
colCBV_RH  = [255 0 60]/255;
colPupil   = [164 0 0]/255;

colAwake = [0 0 0];
colNREM  = [0.3010 0.7450 0.9330];
colREM   = [1 0 0];

lw = 1.1;

%% ==================== RESAMPLE ONLY ====================
FsIn = ProcData.notes.dsFs;

% Pupil
if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
    pupil_rs = resample(ProcData.data.Pupil.zDiameter(:), resample_rate, FsIn);
elseif isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'Diameter')
    pupil_rs = resample(ProcData.data.Pupil.Diameter(:), resample_rate, FsIn);
else
    error('Could not find pupil data in ProcData.data.Pupil.zDiameter or Diameter.');
end

% GFP RH
if isfield(ProcData.data,'GFP') && isfield(ProcData.data.GFP,'P_NE_E')
    GFP_RH_rs = resample(ProcData.data.GFP.P_NE_E(:), resample_rate, FsIn);
elseif isfield(ProcData.data,'GFP') && isfield(ProcData.data.GFP,'P_NE')
    GFP_RH_rs = resample(ProcData.data.GFP.P_NE(:), resample_rate, FsIn);
else
    error('Could not find RH GFP data in ProcData.data.GFP.P_NE_E or P_NE.');
end

% CBV RH
if isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_NE_E')
    CBV_RH_rs = resample(ProcData.data.CBV.P_NE_E(:), resample_rate, FsIn);
elseif isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_NE')
    CBV_RH_rs = resample(ProcData.data.CBV.P_NE(:), resample_rate, FsIn);
else
    error('Could not find RH CBV data in ProcData.data.CBV.P_NE_E or P_NE.');
end

%% ==================== TIME (minutes) ====================
t = (0:numel(pupil_rs)-1)./(resample_rate*60);

L = min([numel(t), numel(pupil_rs), numel(GFP_RH_rs), numel(CBV_RH_rs)]);
t = t(1:L);

pupil_rs  = pupil_rs(1:L);
GFP_RH_rs = GFP_RH_rs(1:L);
CBV_RH_rs = CBV_RH_rs(1:L);

%% ==================== OPTIONAL MEDIAN FILTER FOR CBV ====================
if useMedianFilterCBV
    cbvMedWin = round(resample_rate * cbvMedWinSec);
    if mod(cbvMedWin,2)==0
        cbvMedWin = cbvMedWin + 1;
    end
    CBV_RH_rs = medfilt1(CBV_RH_rs, cbvMedWin, 'omitnan', 'truncate');
end

%% ==================== SLEEP (5 s bins) ====================
AwakeStage = double(ProcData.sleep.logicals.Manual.awakeLogical);
NREMStage  = double(ProcData.sleep.logicals.Manual.nremLogical);
REMStage   = double(ProcData.sleep.logicals.Manual.remLogical);

AwakeStage(AwakeStage==0) = nan;
NREMStage(NREMStage==0)   = nan;
REMStage(REMStage==0)     = nan;

SleepDummy   = 1:5:ProcData.notes.trialDuration_sec;
timeVecSleep = SleepDummy/60;
binDurMin    = 5/60;

stageVec = nan(size(timeVecSleep));
stageVec(~isnan(AwakeStage)) = 1;
stageVec(~isnan(NREMStage))  = 2;
stageVec(~isnan(REMStage))   = 3;

%% ==================== SPECTROGRAM ====================
if ~isfield(SpecData,'cortical_LH') || ...
   ~isfield(SpecData.cortical_LH,'normS') || ...
   ~isfield(SpecData.cortical_LH,'T') || ...
   ~isfield(SpecData.cortical_LH,'F')
    error('SpecData.cortical_LH.normS, T, or F is missing.');
end

cortical_LHnormS = SpecData.cortical_LH.normS .* 100;
T = SpecData.cortical_LH.T;
F = SpecData.cortical_LH.F;

%% ==================== OPTOSTIM TIMES ====================
if ~isfield(ProcData.data,'stimulations') || ~isfield(ProcData.data.stimulations,'OptoStim')
    error('Could not find ProcData.data.stimulations.OptoStim');
end

OptoStim_sec = ProcData.data.stimulations.OptoStim(:);
OptoStim_sec = OptoStim_sec(~isnan(OptoStim_sec));
OptoStim_sec = unique(OptoStim_sec);
OptoStim_sec = OptoStim_sec(OptoStim_sec >= 0 & OptoStim_sec <= ProcData.notes.trialDuration_sec);

OptoStim_min      = OptoStim_sec / 60;
OptoStimPlus5_min = (OptoStim_sec + 5) / 60;
OptoStimPlus5_min = OptoStimPlus5_min(OptoStimPlus5_min <= XLIM_MAX);

%% ==================== FIGURE ====================
if ~isfolder(saveDir)
    mkdir(saveDir);
end

figHandle = figure('Color','w');
set(figHandle,'Units','normalized','OuterPosition',[0 0 1 1]);
set(figHandle,'Renderer','opengl');

tl = tiledlayout(figHandle,7,1,'TileSpacing','compact','Padding','compact');

xTicks = (ceil(XLIM_MIN/XTICK_STEP)*XTICK_STEP):XTICK_STEP:(floor(XLIM_MAX/XTICK_STEP)*XTICK_STEP);
if isempty(xTicks)
    xTicks = [XLIM_MIN XLIM_MAX];
end

applyPub = @(a) set(a, ...
    'TickDir','in', ...
    'Box','off', ...
    'FontName','Arial', ...
    'FontSize',10, ...
    'LineWidth',1, ...
    'XLim',[XLIM_MIN XLIM_MAX], ...
    'XTick',xTicks);

legendNE = @(lg) set(lg,'Box','off','Location','northeast','ItemTokenSize',[10 8]);

%% ==================== PLOTS ====================

% -------- Pupil --------
ax1 = nexttile(tl,1);
h1 = plot(t, pupil_rs, 'Color', colPupil, 'LineWidth', lw);
ylabel('Pupil (Z)');
applyPub(ax1);
lg = legend(ax1, h1, 'Pupil Diameter');
legendNE(lg);
ax1.XTickLabel = [];

% -------- GFP RH --------
ax2 = nexttile(tl,[2 1]);
h2 = plot(t, GFP_RH_rs, 'Color', colNE, 'LineWidth', lw);
ylabel('CaMKIIa \DeltaF/F (%)');
applyPub(ax2);
lg = legend(ax2, h2, 'RH');
legendNE(lg);
ax2.XTickLabel = [];

% -------- CBV RH --------
ax3 = nexttile(tl,[2 1]);
h3 = plot(t, CBV_RH_rs, 'Color', colCBV_RH, 'LineWidth', lw);
ylabel('CBV \DeltaF/F (%)');
applyPub(ax3);
lg = legend(ax3, h3, 'CBV RH');
legendNE(lg);
ax3.XTickLabel = [];

% -------- Spectrogram --------
ax4 = nexttile(tl,[2 1]);
if exist('Semilog_ImageSC','file') == 2
    Semilog_ImageSC(T/60, F, cortical_LHnormS, 'y');
    axis xy
else
    imagesc(T/60, F, cortical_LHnormS);
    axis xy
    set(ax4,'YScale','log');
end

colormap(ax4, parula);
c4 = colorbar(ax4);
ylabel(c4,'\DeltaP/P (%)');
caxis(ax4,[-100 100]);
yticks(ax4,[4 8 15 30 100]);
ylim(ax4,[1.5 59]);
ylabel(ax4,'Frequency (Hz)');
xlabel(ax4,'Time (minutes)');
applyPub(ax4);

drawnow;

ax1Pos = get(ax1,'Position');
ax4Pos = get(ax4,'Position');
ax4Pos(3) = ax1Pos(3);
ax4Pos(4) = ax1Pos(4);
set(ax4,'Position',ax4Pos);

drawnow;

linkaxes([ax1 ax2 ax3 ax4],'x');
ax4.XTickLabelMode = 'auto';
ax1.XTickLabel = [];
ax2.XTickLabel = [];
ax3.XTickLabel = [];

%% ==================== ADD STIM LINES OVER DATA ====================
addStimLinesToAxis(ax1, OptoStim_min, OptoStimPlus5_min, stimColorOnset, stimColorPlus5, stimLineWidth, stimLineStyle1, stimLineStyle2);
addStimLinesToAxis(ax2, OptoStim_min, OptoStimPlus5_min, stimColorOnset, stimColorPlus5, stimLineWidth, stimLineStyle1, stimLineStyle2);
addStimLinesToAxis(ax3, OptoStim_min, OptoStimPlus5_min, stimColorOnset, stimColorPlus5, stimLineWidth, stimLineStyle1, stimLineStyle2);
addStimLinesToAxis(ax4, OptoStim_min, OptoStimPlus5_min, stimColorOnset, stimColorPlus5, stimLineWidth, stimLineStyle1, stimLineStyle2);

%% ==================== SLEEP BARS ====================
drawnow;
addSleepBarTitleMargin(ax1, STRIP_FRAC_LINE);
addSleepBarTitleMargin(ax2, STRIP_FRAC_GFP);
addSleepBarTitleMargin(ax3, STRIP_FRAC_LINE);
addSleepBarTitleMargin(ax4, STRIP_FRAC_SPEC);

%% ==================== SAVE ====================
set(findall(figHandle,'-property','FaceAlpha'),'FaceAlpha',1);
set(findall(figHandle,'-property','EdgeAlpha'),'EdgeAlpha',1);

pngFile = fullfile(saveDir, [baseName '.png']);
print(figHandle,'-dpng','-r300', pngFile);

figFile = fullfile(saveDir, [baseName '.fig']);
savefig(figHandle, figFile);

set(figHandle,'Renderer','painters');
pdfFile = fullfile(saveDir, [baseName '.pdf']);
print(figHandle,'-dpdf','-bestfit', pdfFile);

%% ==================== LOCAL: STIM LINES OVER DATA ====================
    function addStimLinesToAxis(axh, stimOnMin, stimPlus5Min, c1, c2, lwStim, ls1, ls2)
        axes(axh); hold(axh,'on');

        for ii = 1:numel(stimOnMin)
            if stimOnMin(ii) >= axh.XLim(1) && stimOnMin(ii) <= axh.XLim(2)
                xline(axh, stimOnMin(ii), ls1, ...
                    'Color', c1, ...
                    'LineWidth', lwStim, ...
                    'HandleVisibility','off');
            end
        end

        for ii = 1:numel(stimPlus5Min)
            if stimPlus5Min(ii) >= axh.XLim(1) && stimPlus5Min(ii) <= axh.XLim(2)
                xline(axh, stimPlus5Min(ii), ls2, ...
                    'Color', c2, ...
                    'LineWidth', lwStim, ...
                    'HandleVisibility','off');
            end
        end

        hold(axh,'off');
    end

%% ==================== LOCAL: SLEEP BAR IN TITLE MARGIN ====================
    function addSleepBarTitleMargin(axh, fracOfTitleMargin)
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
                    case 1
                        c = colAwake;
                    case 2
                        c = colNREM;
                    case 3
                        c = colREM;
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

end