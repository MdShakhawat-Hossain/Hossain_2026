%% ========================================================================
% Volitional whisking EventData analysis: whisking, pupil, CBV
%
% Uses:
%   EventData.whiskerAngle.whisk.data
%   EventData.whiskerAngle.whisk.duration
%   EventData.Pupil.zDiameter.whisk.data
%   EventData.CBV.<CBV_HEMI>.whisk.data
%
% Outputs:
%   1) 3x1 raw traces:
%        whisking movement, pupil diameter, CBV
%
%   2) 3x1 rasters:
%        whisking movement, pupil diameter, CBV
%
%   3) Cross-correlation figure for each pair:
%        top    = all trial xcorr traces + mean ± SEM
%        middle = trial peak lag vs trial peak correlation
%        bottom = sorted xcorr heatmap
%
%   4) Combined mean xcorr figure for all pairs
%
%   5) Spearman correlations:
%        whisk count vs pupil/CBV peak
%        whisk strength vs pupil/CBV peak
%        whisk fraction vs pupil/CBV peak
%        pupil peak vs CBV peak
%        duration vs pupil/CBV peak
%
% Notes:
%   - EventData matrices are assumed to be time x trials.
%   - Script converts to trials x time internally.
%   - Positive xcorr lag means the SECOND signal leads the FIRST signal,
%     because xcorr(signal1, signal2) is used.
% ========================================================================

clc;
close all;

%% ========================== USER SETTINGS ==============================

if ~exist('EventData','var')
    error('EventData is not loaded in the workspace.');
end

% ---------------- General ----------------
Fs = 30;
saveDir = pwd;
animalLabel = 'SingleMouse';

% Set this based on your whisk-event epoch.
% Example:
%   If whisk event epochs are -5 to +10 s, use eventTimeZeroSec = 5.
%   If whisk event epochs are -15 to +15 s, use eventTimeZeroSec = 15.
eventTimeZeroSec = 15;

xWin = [-5 10];

% ---------------- Event duration selection ----------------
% For short, similar-duration events:
minDurationSec = 2;
maxDurationSec = 4;

% For all events longer than 1 s, use:
% maxDurationSec = Inf;

topNPlot = 30;
sortDirection = 'descend';

% ---------------- Data paths inside EventData ----------------
whiskPath = {'whiskerAngle','whisk'};
pupilPath = {'Pupil','zDiameter','whisk'};

% Change this if your CBV is stored somewhere else.
% Examples:
%   {'CBV','P_NE','whisk'}
%   {'CBV','P_ACh','whisk'}
%   {'CBV','P_NE_E','whisk'}
cbvPath = {'CBV','P_NE','whisk'};

% ---------------- Labels ----------------
whiskLabel = 'Whisking';
pupilLabel = 'Pupil diameter';
cbvLabel   = 'CBV';

% ---------------- Baseline correction ----------------
baselineWin = [-4 -1];

% ---------------- Whisking signal ----------------
% true  = use abs(diff(whisker angle))*Fs as whisking movement
% false = use baseline-corrected whisker angle directly
useAbsWhiskMovement = true;

% ---------------- Filtering ----------------
% Pupil and CBV are filtered after baseline subtraction.
% Whisking movement is not filtered.
filterMode = 'lowpass';      % 'none' | 'lowpass' | 'median'
lowpassCutoffHz = 1;
lowpassOrder = 3;
medianWinSec = 0.5;

% ---------------- Raster color limits ----------------
whiskCLim = [];          % [] = automatic
pupilCLim = [-2 2];
cbvCLim   = [-0.5 0.5];

% ---------------- Cross-correlation ----------------
xcorrWin = [-2 8];
maxLagSec = 10;

% Peak mode:
%   'maxabs' = largest absolute correlation
%   'max'    = largest positive correlation
%   'min'    = most negative correlation
xcorrPeakMode.whisk_pupil = 'max';
xcorrPeakMode.whisk_cbv   = 'max';
xcorrPeakMode.pupil_cbv   = 'max';

showIndividualXcorrTraces = true;

% ---------------- Spearman feature windows ----------------
% For pupil and CBV features
featMode = struct();
featMode.pupil = 'peak';      % 'mean' | 'auc' | 'peak' | 'trough' | 'peakabs' | 'peakabs_mag'
featMode.cbv   = 'peak';   % use 'peak', 'trough', or 'peakabs'

featureWin.whisk = [0 4.0];
featureWin.pupil = [0 4.0];
featureWin.cbv   = [0 2.0];

% ---------------- Threshold-bin whisking feature ----------------
% This uses whiskMat = abs(diff(whiskerAngle))*Fs.
% Outputs:
%   whiskCount    = number of bins above threshold
%   whiskStrength = sum of movement in bins above threshold
%   whiskFraction = fraction of bins above threshold
whiskThreshMode = 'zscore';      % 'zscore' or 'absolute'
whiskThreshZ = 1;                % used if zscore mode
whiskThreshAbs = 5;              % used if absolute mode
whiskThreshBaseWin = [-4 -1];

% ---------------- Plot styling ----------------
fontName = 'Arial';
fontSizeAx = 16;
fontSizeLab = 18;
fontSizeTitle = 18;
fontSizeSG = 18;
meanLW = 3;

% Main signal colors
colWhisk = [0 0 0];                  % black
colPupil = [0.9290 0.6940 0.1250];   % golden
colCBV   = [255 0 60]/255;           % red

% Raw trace colors
rawWhiskColor = [0.65 0.65 0.65];
rawPupilColor = lightenColor(colPupil,0.65);
rawCBVColor   = lightenColor(colCBV,0.70);

% Cross-correlation pair colors
% Avoid using red for both whisk-CBV and pupil-CBV.
pairColor_whisk_pupil = colPupil;    % pupil comparison = golden
pairColor_whisk_cbv   = colCBV;      % CBV comparison = red
pairColor_pupil_cbv   = colPupil;    % pupil-CBV shown in golden to avoid duplicate red

allTrialTraceColor = [0.78 0.78 0.78];

cmapWhisk = gray(256);
cmapPupil = makeSignalColormap(colPupil);
cmapCBV   = makeSignalColormap(colCBV);

%% ======================== LOAD EVENTDATA NODES =========================

assertEventDataPath(EventData, whiskPath);
assertEventDataPath(EventData, pupilPath);
assertEventDataPath(EventData, cbvPath);

whiskNode = getEventDataNode(EventData, whiskPath);
pupilNode = getEventDataNode(EventData, pupilPath);
cbvNode   = getEventDataNode(EventData, cbvPath);

if ~isfield(whiskNode,'duration')
    error('EventData.whiskerAngle.whisk.duration was not found.');
end

duration = whiskNode.duration(:);

%% ======================== EXTRACT MATRICES =============================

[whiskRaw, tWhisk] = extractAllTrialsFromEventData(whiskNode.data, Fs, eventTimeZeroSec);
[pupilRaw, tPupil] = extractAllTrialsFromEventData(pupilNode.data, Fs, eventTimeZeroSec);
[cbvRaw,   tCBV]   = extractAllTrialsFromEventData(cbvNode.data,   Fs, eventTimeZeroSec);

% Align trial count
nTrials = min([size(whiskRaw,1), size(pupilRaw,1), size(cbvRaw,1), numel(duration)]);
whiskRaw = whiskRaw(1:nTrials,:);
pupilRaw = pupilRaw(1:nTrials,:);
cbvRaw   = cbvRaw(1:nTrials,:);
duration = duration(1:nTrials);

% Align sample count
nSamp = min([size(whiskRaw,2), size(pupilRaw,2), size(cbvRaw,2), ...
             numel(tWhisk), numel(tPupil), numel(tCBV)]);

whiskRaw = whiskRaw(:,1:nSamp);
pupilRaw = pupilRaw(:,1:nSamp);
cbvRaw   = cbvRaw(:,1:nSamp);
tVec = tWhisk(1:nSamp);

% Baseline correct raw signals
whiskRaw = baselineCorrectTrialMatrix(whiskRaw, tVec, baselineWin);
pupilRaw = baselineCorrectTrialMatrix(pupilRaw, tVec, baselineWin);
cbvRaw   = baselineCorrectTrialMatrix(cbvRaw,   tVec, baselineWin);

% Convert whisker angle to movement
if useAbsWhiskMovement
    whiskMat = [zeros(size(whiskRaw,1),1), abs(diff(whiskRaw,1,2))] .* Fs;
else
    whiskMat = whiskRaw;
end

% Filter pupil and CBV
pupilMat = filterTrialMatrixStandalone(pupilRaw, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);
cbvMat   = filterTrialMatrixStandalone(cbvRaw,   Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

%% ===================== SELECT WHISKING EVENTS ==========================

keepDuration = duration >= minDurationSec & duration <= maxDurationSec;

if ~any(keepDuration)
    error('No whisking events between %.2f and %.2f s were found.', ...
        minDurationSec,maxDurationSec);
end

validIdx = find(keepDuration);

[~, sortOrder] = sort(duration(validIdx), sortDirection);
validIdxSorted = validIdx(sortOrder);

nPlot = min(topNPlot, numel(validIdxSorted));
plotIdx = validIdxSorted(1:nPlot);

% Full selected set for analysis
whiskSel = whiskMat(validIdxSorted,:);
pupilSel = pupilMat(validIdxSorted,:);
cbvSel   = cbvMat(validIdxSorted,:);
durationSel = duration(validIdxSorted);

% Top N for raw/raster plots
whiskPlot = whiskMat(plotIdx,:);
pupilPlot = pupilMat(plotIdx,:);
cbvPlot   = cbvMat(plotIdx,:);
durationPlot = duration(plotIdx); %#ok<NASGU>

fprintf('Selected %d events with duration %.2f to %.2f s.\n', ...
    numel(validIdxSorted),minDurationSec,maxDurationSec);
fprintf('Plotting top %d events.\n', nPlot);

%% ========================== RAW TRACE PLOT =============================

figH = figure('Color','w','Position',[100 100 900 1050]);
tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

keepT = tVec >= xWin(1) & tVec <= xWin(2);

% ---------------- Whisking ----------------
ax = nexttile(tlo); hold(ax,'on');

plot(ax,tVec(keepT),whiskPlot(:,keepT)', ...
    'Color',rawWhiskColor, ...
    'LineWidth',0.75, ...
    'HandleVisibility','off');

plot(ax,tVec(keepT),mean(whiskPlot(:,keepT),1,'omitnan'), ...
    'Color',colWhisk, ...
    'LineWidth',meanLW, ...
    'DisplayName',sprintf('mean, n = %d',size(whiskPlot,1)));

xlim(ax,xWin);
ylabel(ax,whiskLabel,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
title(ax,'Whisking raw traces', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
legend(ax,'Location','best','Box','off');
box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax,fontName,fontSizeAx);

% ---------------- Pupil ----------------
ax = nexttile(tlo); hold(ax,'on');

plot(ax,tVec(keepT),pupilPlot(:,keepT)', ...
    'Color',rawPupilColor, ...
    'LineWidth',0.75, ...
    'HandleVisibility','off');

plot(ax,tVec(keepT),mean(pupilPlot(:,keepT),1,'omitnan'), ...
    'Color',colPupil, ...
    'LineWidth',meanLW, ...
    'DisplayName',sprintf('mean, n = %d',size(pupilPlot,1)));

xlim(ax,xWin);
ylabel(ax,pupilLabel,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
title(ax,'Pupil raw traces', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
legend(ax,'Location','best','Box','off');
box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax,fontName,fontSizeAx);

% ---------------- CBV ----------------
ax = nexttile(tlo); hold(ax,'on');

plot(ax,tVec(keepT),cbvPlot(:,keepT)', ...
    'Color',rawCBVColor, ...
    'LineWidth',0.75, ...
    'HandleVisibility','off');

plot(ax,tVec(keepT),mean(cbvPlot(:,keepT),1,'omitnan'), ...
    'Color',colCBV, ...
    'LineWidth',meanLW, ...
    'DisplayName',sprintf('mean, n = %d',size(cbvPlot,1)));

xlim(ax,xWin);
xlabel(ax,'Time from whisking onset (s)','FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
ylabel(ax,cbvLabel,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
title(ax,'CBV raw traces', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
legend(ax,'Location','best','Box','off');
box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax,fontName,fontSizeAx);

sgtitle(tlo,sprintf('%s | Volitional whisking | n = %d | duration %.2f to %.2f s', ...
    animalLabel,nPlot,minDurationSec,maxDurationSec), ...
    'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

stub = matlab.lang.makeValidName(sprintf('%s_WhiskEvents_Top%d_RawTraces', animalLabel,nPlot));
print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
savefig(figH,fullfile(saveDir,[stub '.fig']));

%% ============================= RASTER PLOT =============================

figH = figure('Color','w','Position',[100 100 900 1050]);
tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

% ---------------- Whisking raster ----------------
ax = nexttile(tlo); hold(ax,'on');

imagesc(ax,tVec(keepT),1:size(whiskPlot,1),whiskPlot(:,keepT));
set(ax,'YDir','normal');
colormap(ax,cmapWhisk);
if ~isempty(whiskCLim)
    clim(ax,whiskCLim);
end
cb = colorbar(ax);
cb.Label.String = whiskLabel;
cb.Label.FontName = fontName;
cb.Label.FontSize = fontSizeLab;

xlim(ax,xWin);
ylabel(ax,'Event number','FontName',fontName,'FontSize',fontSizeLab);
title(ax,'Whisking raster', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax,fontName,fontSizeAx);

% ---------------- Pupil raster ----------------
ax = nexttile(tlo); hold(ax,'on');

imagesc(ax,tVec(keepT),1:size(pupilPlot,1),pupilPlot(:,keepT));
set(ax,'YDir','normal');
colormap(ax,cmapPupil);
if ~isempty(pupilCLim)
    clim(ax,pupilCLim);
end
cb = colorbar(ax);
cb.Label.String = pupilLabel;
cb.Label.FontName = fontName;
cb.Label.FontSize = fontSizeLab;

xlim(ax,xWin);
ylabel(ax,'Event number','FontName',fontName,'FontSize',fontSizeLab);
title(ax,'Pupil raster', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax,fontName,fontSizeAx);

% ---------------- CBV raster ----------------
ax = nexttile(tlo); hold(ax,'on');

imagesc(ax,tVec(keepT),1:size(cbvPlot,1),cbvPlot(:,keepT));
set(ax,'YDir','normal');
colormap(ax,cmapCBV);
if ~isempty(cbvCLim)
    clim(ax,cbvCLim);
end
cb = colorbar(ax);
cb.Label.String = cbvLabel;
cb.Label.FontName = fontName;
cb.Label.FontSize = fontSizeLab;

xlim(ax,xWin);
xlabel(ax,'Time from whisking onset (s)','FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
ylabel(ax,'Event number','FontName',fontName,'FontSize',fontSizeLab);
title(ax,'CBV raster', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax,fontName,fontSizeAx);

sgtitle(tlo,sprintf('%s | Volitional whisking rasters | Top %d events', ...
    animalLabel,nPlot), ...
    'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

stub = matlab.lang.makeValidName(sprintf('%s_WhiskEvents_Top%d_Rasters', animalLabel,nPlot));
print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
savefig(figH,fullfile(saveDir,[stub '.fig']));

%% ========================= CROSS-CORRELATIONS ==========================

pairs = {
    'whisk_pupil', whiskSel, pupilSel, whiskLabel, pupilLabel, pairColor_whisk_pupil, xcorrPeakMode.whisk_pupil
    'whisk_cbv',   whiskSel, cbvSel,   whiskLabel, cbvLabel,   pairColor_whisk_cbv,   xcorrPeakMode.whisk_cbv
    'pupil_cbv',   pupilSel, cbvSel,   pupilLabel, cbvLabel,   pairColor_pupil_cbv,   xcorrPeakMode.pupil_cbv
    };

XCorrResults = struct();

for pp = 1:size(pairs,1)

    pairName = pairs{pp,1};
    X = pairs{pp,2};
    Y = pairs{pp,3};
    xLabel = pairs{pp,4};
    yLabel = pairs{pp,5};
    pairColor = pairs{pp,6};
    peakModeThis = pairs{pp,7};

    result = runTrialByTrialXcorr(X, Y, tVec, Fs, xcorrWin, maxLagSec, peakModeThis);

    XCorrResults.(pairName) = result;
    XCorrResults.(pairName).xLabel = xLabel;
    XCorrResults.(pairName).yLabel = yLabel;
    XCorrResults.(pairName).peakMode = peakModeThis;

    % -------- One 3x1 xcorr figure per pair --------
    figH = figure('Color','w','Position',[100 100 950 1300]);
    tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

    % ================= Top: all trial xcorr traces ======================
    ax = nexttile(tlo); hold(ax,'on');

    if result.nTrialsUsed > 0

        if showIndividualXcorrTraces
            for ii = 1:size(result.xcTrial,1)
                plot(ax,result.lagSec,result.xcTrial(ii,:), ...
                    'Color',allTrialTraceColor, ...
                    'LineWidth',0.65, ...
                    'HandleVisibility','off');
            end
        end

        xFill = [result.lagSec fliplr(result.lagSec)];
        yFill = [result.meanXC + result.semXC fliplr(result.meanXC - result.semXC)];

        fill(ax,xFill,yFill,pairColor, ...
            'FaceAlpha',0.22, ...
            'EdgeColor','none', ...
            'HandleVisibility','off');

        plot(ax,result.lagSec,result.meanXC, ...
            'Color',pairColor, ...
            'LineWidth',3.0, ...
            'DisplayName','Mean xcorr');

        scatter(ax,result.groupPeakLagSec,result.groupPeakCorr,110,'filled', ...
            'MarkerFaceColor',pairColor, ...
            'MarkerEdgeColor','k', ...
            'DisplayName',sprintf('group peak r = %.3f, lag = %.2f s', ...
            result.groupPeakCorr,result.groupPeakLagSec));

        plot(ax,nan,nan,'Color',allTrialTraceColor,'LineWidth',1.5, ...
            'DisplayName',sprintf('individual events, n = %d',result.nTrialsUsed));
    else
        plot(ax,nan,nan,'k','DisplayName','No valid events');
    end

    xline(ax,0,'--k','LineWidth',1,'HandleVisibility','off');
    yline(ax,0,'--k','LineWidth',1,'HandleVisibility','off');

    xlim(ax,[-maxLagSec maxLagSec]);
    xlabel(ax,sprintf('Lag (s): positive = %s leads %s',yLabel,xLabel), ...
        'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    ylabel(ax,'Cross-correlation', ...
        'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    title(ax,sprintf('All trial xcorr traces: %s vs %s',xLabel,yLabel), ...
        'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

    legend(ax,'Location','best','Box','off');
    box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Middle: trial peak lag vs correlation ============
    ax = nexttile(tlo); hold(ax,'on');

    if result.nTrialsUsed > 0
        posIdx = result.trialPeakCorr >= 0;
        negIdx = result.trialPeakCorr < 0;

        scatter(ax,result.trialPeakLagSec(posIdx),result.trialPeakCorr(posIdx),70,'filled', ...
            'MarkerFaceColor',pairColor, ...
            'MarkerEdgeColor','none', ...
            'MarkerFaceAlpha',0.75, ...
            'DisplayName',sprintf('positive peak, n = %d',sum(posIdx)));

        scatter(ax,result.trialPeakLagSec(negIdx),result.trialPeakCorr(negIdx),70, ...
            'MarkerFaceColor','none', ...
            'MarkerEdgeColor',pairColor, ...
            'LineWidth',1.4, ...
            'DisplayName',sprintf('negative peak, n = %d',sum(negIdx)));
    end

    xline(ax,0,'--k','LineWidth',1,'HandleVisibility','off');
    yline(ax,0,'--k','LineWidth',1,'HandleVisibility','off');

    xlim(ax,[-maxLagSec maxLagSec]);
    ylim(ax,[-1 1]);

    xlabel(ax,sprintf('Lag at trial peak (s): positive = %s leads %s',yLabel,xLabel), ...
        'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    ylabel(ax,'Trial peak correlation', ...
        'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    title(ax,'Lag vs peak cross-correlation for each event', ...
        'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

    legend(ax,'Location','best','Box','off');
    box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Bottom: sorted heatmap ===========================
    ax = nexttile(tlo); hold(ax,'on');

    if result.nTrialsUsed > 0
        [~,ord] = sort(result.trialPeakCorr,'descend');
        imagesc(ax,result.lagSec,1:result.nTrialsUsed,result.xcTrial(ord,:));
        set(ax,'YDir','normal');
        colormap(ax,redbluecmap(256));
        clim(ax,[-1 1]);

        cb = colorbar(ax);
        cb.Label.String = 'Cross-correlation';
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        xline(ax,0,'--k','LineWidth',1.2,'HandleVisibility','off');

        xlim(ax,[-maxLagSec maxLagSec]);
        xlabel(ax,sprintf('Lag (s): positive = %s leads %s',yLabel,xLabel), ...
            'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        ylabel(ax,'Events sorted by peak correlation', ...
            'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        title(ax,'Trial xcorr heatmap sorted by peak correlation', ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
    else
        title(ax,'No valid events','FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    end

    box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    applyArialFont(ax,fontName,fontSizeAx);

    sgtitle(tlo,sprintf('%s | Cross-correlation | %s vs %s', ...
        animalLabel,xLabel,yLabel), ...
        'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

    stub = matlab.lang.makeValidName(sprintf('%s_XCorr_%s_3x1_AllTraceScatterHeatmap', ...
        animalLabel,pairName));
    print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
    print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
    savefig(figH,fullfile(saveDir,[stub '.fig']));
end

%% ================== COMBINED CROSS-CORRELATION FIGURE ==================

figH = figure('Color','w','Position',[100 100 950 850]);
ax = axes(figH); hold(ax,'on');

for pp = 1:size(pairs,1)

    pairName = pairs{pp,1};
    xLabel = pairs{pp,4};
    yLabel = pairs{pp,5};
    pairColor = pairs{pp,6};

    result = XCorrResults.(pairName);

    if result.nTrialsUsed > 0
        plot(ax,result.lagSec,result.meanXC, ...
            'Color',pairColor, ...
            'LineWidth',2.8, ...
            'DisplayName',sprintf('%s vs %s',xLabel,yLabel));
    end
end

xline(ax,0,'--k','LineWidth',1,'HandleVisibility','off');
yline(ax,0,'--k','LineWidth',1,'HandleVisibility','off');

xlim(ax,[-maxLagSec maxLagSec]);
xlabel(ax,'Lag (s)', ...
    'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
ylabel(ax,'Cross-correlation', ...
    'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
title(ax,'Mean cross-correlations across whisking events', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

legend(ax,'Location','best','Box','off');
box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax,fontName,fontSizeAx);

stub = matlab.lang.makeValidName(sprintf('%s_XCorr_AllPairs_CombinedMeanOnly', animalLabel));
print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
savefig(figH,fullfile(saveDir,[stub '.fig']));

%% ======================== SPEARMAN CORRELATIONS ========================

% Pupil and CBV peak features
pupilFeat = calculateTrialWindowFeature(pupilSel, tVec, featureWin.pupil, featMode.pupil);
cbvFeat   = calculateTrialWindowFeature(cbvSel,   tVec, featureWin.cbv,   featMode.cbv);

% Threshold-bin whisking features
[whiskCountFeat, whiskStrengthFeat, whiskFracFeat] = calculateWhiskThresholdFeatures( ...
    whiskSel, tVec, featureWin.whisk, whiskThreshBaseWin, ...
    whiskThreshMode, whiskThreshZ, whiskThreshAbs);

SpearmanResults = table();

SpearmanResults = addSpearmanRow(SpearmanResults, ...
    'WhiskCount_vs_PupilPeak', ...
    whiskCountFeat, pupilFeat, ...
    sprintf('count_vs_%s',featMode.pupil), ...
    featureWin.whisk, featureWin.pupil);

SpearmanResults = addSpearmanRow(SpearmanResults, ...
    'WhiskCount_vs_CBVPeak', ...
    whiskCountFeat, cbvFeat, ...
    sprintf('count_vs_%s',featMode.cbv), ...
    featureWin.whisk, featureWin.cbv);

SpearmanResults = addSpearmanRow(SpearmanResults, ...
    'WhiskStrength_vs_PupilPeak', ...
    whiskStrengthFeat, pupilFeat, ...
    sprintf('strength_vs_%s',featMode.pupil), ...
    featureWin.whisk, featureWin.pupil);

SpearmanResults = addSpearmanRow(SpearmanResults, ...
    'WhiskStrength_vs_CBVPeak', ...
    whiskStrengthFeat, cbvFeat, ...
    sprintf('strength_vs_%s',featMode.cbv), ...
    featureWin.whisk, featureWin.cbv);

SpearmanResults = addSpearmanRow(SpearmanResults, ...
    'WhiskFraction_vs_PupilPeak', ...
    whiskFracFeat, pupilFeat, ...
    sprintf('fraction_vs_%s',featMode.pupil), ...
    featureWin.whisk, featureWin.pupil);

SpearmanResults = addSpearmanRow(SpearmanResults, ...
    'WhiskFraction_vs_CBVPeak', ...
    whiskFracFeat, cbvFeat, ...
    sprintf('fraction_vs_%s',featMode.cbv), ...
    featureWin.whisk, featureWin.cbv);

SpearmanResults = addSpearmanRow(SpearmanResults, ...
    'PupilPeak_vs_CBVPeak', ...
    pupilFeat, cbvFeat, ...
    sprintf('%s_vs_%s',featMode.pupil,featMode.cbv), ...
    featureWin.pupil, featureWin.cbv);

SpearmanResults = addSpearmanRow(SpearmanResults, ...
    'Duration_vs_PupilPeak', ...
    durationSel, pupilFeat, ...
    sprintf('duration_vs_%s',featMode.pupil), ...
    [NaN NaN], featureWin.pupil);

SpearmanResults = addSpearmanRow(SpearmanResults, ...
    'Duration_vs_CBVPeak', ...
    durationSel, cbvFeat, ...
    sprintf('duration_vs_%s',featMode.cbv), ...
    [NaN NaN], featureWin.cbv);

disp(SpearmanResults);

%% ====================== SPEARMAN SCATTER FIGURES =======================

scatterList = {
    'WhiskCount_vs_PupilPeak', ...
        whiskCountFeat, pupilFeat, ...
        'Detected whisking bins', ...
        sprintf('%s %s',pupilLabel,featMode.pupil), ...
        colPupil, featureWin.whisk, featureWin.pupil

    'WhiskCount_vs_CBVPeak', ...
        whiskCountFeat, cbvFeat, ...
        'Detected whisking bins', ...
        sprintf('%s %s',cbvLabel,featMode.cbv), ...
        colCBV, featureWin.whisk, featureWin.cbv

    'WhiskStrength_vs_PupilPeak', ...
        whiskStrengthFeat, pupilFeat, ...
        'Detected whisking strength', ...
        sprintf('%s %s',pupilLabel,featMode.pupil), ...
        colPupil, featureWin.whisk, featureWin.pupil

    'WhiskStrength_vs_CBVPeak', ...
        whiskStrengthFeat, cbvFeat, ...
        'Detected whisking strength', ...
        sprintf('%s %s',cbvLabel,featMode.cbv), ...
        colCBV, featureWin.whisk, featureWin.cbv

    'WhiskFraction_vs_PupilPeak', ...
        whiskFracFeat, pupilFeat, ...
        'Fraction of detected whisking bins', ...
        sprintf('%s %s',pupilLabel,featMode.pupil), ...
        colPupil, featureWin.whisk, featureWin.pupil

    'WhiskFraction_vs_CBVPeak', ...
        whiskFracFeat, cbvFeat, ...
        'Fraction of detected whisking bins', ...
        sprintf('%s %s',cbvLabel,featMode.cbv), ...
        colCBV, featureWin.whisk, featureWin.cbv

    'PupilPeak_vs_CBVPeak', ...
        pupilFeat, cbvFeat, ...
        sprintf('%s %s',pupilLabel,featMode.pupil), ...
        sprintf('%s %s',cbvLabel,featMode.cbv), ...
        colPupil, featureWin.pupil, featureWin.cbv

    'Duration_vs_PupilPeak', ...
        durationSel, pupilFeat, ...
        'Whisk duration', ...
        sprintf('%s %s',pupilLabel,featMode.pupil), ...
        colPupil, [NaN NaN], featureWin.pupil

    'Duration_vs_CBVPeak', ...
        durationSel, cbvFeat, ...
        'Whisk duration', ...
        sprintf('%s %s',cbvLabel,featMode.cbv), ...
        colCBV, [NaN NaN], featureWin.cbv
    };

for ss = 1:size(scatterList,1)

    scatterName = scatterList{ss,1};
    xDat = scatterList{ss,2};
    yDat = scatterList{ss,3};
    xLab = scatterList{ss,4};
    yLab = scatterList{ss,5};
    scatterColor = scatterList{ss,6};
    xFeatureWin = scatterList{ss,7};
    yFeatureWin = scatterList{ss,8};

    [stats, xGood, yGood] = calculateSpearmanPairStats(xDat, yDat);

    figH = figure('Color','w','Position',[100 100 750 700]);
    ax = axes(figH); hold(ax,'on');

    scatter(ax,xGood,yGood,70,'filled', ...
        'MarkerFaceColor',scatterColor, ...
        'MarkerEdgeColor','none', ...
        'MarkerFaceAlpha',0.75, ...
        'HandleVisibility','off');

    plotLinearFitIfPossible(ax,xGood,yGood);

    if all(isfinite(xFeatureWin))
        xlabelText = sprintf('%s [%g to %g s]', ...
            xLab,xFeatureWin(1),xFeatureWin(2));
    else
        xlabelText = xLab;
    end

    ylabelText = sprintf('%s [%g to %g s]', ...
        yLab,yFeatureWin(1),yFeatureWin(2));

    xlabel(ax,xlabelText, ...
        'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

    ylabel(ax,ylabelText, ...
        'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

    title(ax,strrep(scatterName,'_',' '), ...
        'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

    plot(ax,nan,nan,'w','DisplayName',sprintf('n = %d\nr = %.3f\np = %.3g', ...
        stats.nTrials,stats.r,stats.p));

    legend(ax,'Location','northwest','Box','off');
    box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    applyArialFont(ax,fontName,fontSizeAx);

    stub = matlab.lang.makeValidName(sprintf('%s_Spearman_%s', animalLabel,scatterName));
    print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
    print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
    savefig(figH,fullfile(saveDir,[stub '.fig']));
end

%% ============================= SAVE RESULTS ============================

Results = struct();
Results.settings.Fs = Fs;
Results.settings.eventTimeZeroSec = eventTimeZeroSec;
Results.settings.minDurationSec = minDurationSec;
Results.settings.maxDurationSec = maxDurationSec;
Results.settings.topNPlot = topNPlot;
Results.settings.xWin = xWin;
Results.settings.baselineWin = baselineWin;
Results.settings.xcorrWin = xcorrWin;
Results.settings.maxLagSec = maxLagSec;
Results.settings.featureWin = featureWin;
Results.settings.featMode = featMode;
Results.settings.whiskThreshMode = whiskThreshMode;
Results.settings.whiskThreshZ = whiskThreshZ;
Results.settings.whiskThreshAbs = whiskThreshAbs;
Results.settings.whiskThreshBaseWin = whiskThreshBaseWin;
Results.settings.cbvPath = cbvPath;

Results.selectedEventIdx = validIdxSorted;
Results.plotEventIdx = plotIdx;
Results.durationSel = durationSel;

Results.whiskCountFeat = whiskCountFeat;
Results.whiskStrengthFeat = whiskStrengthFeat;
Results.whiskFracFeat = whiskFracFeat;
Results.pupilFeat = pupilFeat;
Results.cbvFeat = cbvFeat;

Results.XCorrResults = XCorrResults;
Results.SpearmanResults = SpearmanResults;

save(fullfile(saveDir,matlab.lang.makeValidName(sprintf('%s_WhiskingEvoked_Pupil_CBV_Results.mat',animalLabel))), ...
    'Results','-v7.3');

writetable(SpearmanResults, ...
    fullfile(saveDir,matlab.lang.makeValidName(sprintf('%s_WhiskingEvoked_SpearmanResults.csv',animalLabel))));

fprintf('Done. Results saved in: %s\n', saveDir);

%% ========================================================================
% LOCAL FUNCTIONS
% ========================================================================

function assertEventDataPath(S, pathCell)
for ii = 1:numel(pathCell)
    fieldName = pathCell{ii};
    if ~isfield(S,fieldName)
        error('Missing EventData path field: %s', strjoin(pathCell(1:ii),'.'));
    end
    S = S.(fieldName);
end
end

function node = getEventDataNode(S, pathCell)
node = S;
for ii = 1:numel(pathCell)
    node = node.(pathCell{ii});
end
end

function [X, t] = extractAllTrialsFromEventData(dataMat, Fs, eventTimeZeroSec)
% Converts EventData time x trials into trials x time.

if isempty(dataMat) || ~isnumeric(dataMat)
    error('Input dataMat is empty or not numeric.');
end

X = dataMat';
nT = size(X,2);
t = (0:nT-1)./Fs - eventTimeZeroSec;
end

function Xbc = baselineCorrectTrialMatrix(X, t, baselineWin)

Xbc = X;

if isempty(X) || isempty(t)
    return
end

nSamp = min(size(Xbc,2),numel(t));
Xbc = Xbc(:,1:nSamp);
t = t(1:nSamp);

baseIdx = t >= baselineWin(1) & t <= baselineWin(2);

if ~any(baseIdx)
    error('baselineWin [%g %g] does not overlap the event time vector.', ...
        baselineWin(1),baselineWin(2));
end

baseVal = mean(Xbc(:,baseIdx),2,'omitnan');
Xbc = Xbc - baseVal;
end

function Xf = filterTrialMatrixStandalone(X, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec)

Xf = X;

if isempty(X)
    return
end

switch lower(char(filterMode))

    case 'none'
        return

    case 'lowpass'
        Wn = lowpassCutoffHz/(Fs/2);

        if Wn <= 0 || Wn >= 1
            error('lowpassCutoffHz must be between 0 and Nyquist.');
        end

        [b,a] = butter(lowpassOrder,Wn,'low');

        for ii = 1:size(X,1)
            x = X(ii,:);
            good = isfinite(x);

            if nnz(good) > 3*max(numel(a),numel(b))
                xFill = fillmissing(x,'linear','EndValues','nearest');
                Xf(ii,:) = filtfilt(b,a,xFill);
                Xf(ii,~good) = NaN;
            end
        end

    case 'median'
        winSamp = max(1,round(medianWinSec*Fs));

        for ii = 1:size(X,1)
            Xf(ii,:) = movmedian(X(ii,:),winSamp,2,'omitnan');
        end

    otherwise
        error('Unknown filterMode: %s',filterMode);
end
end

function feat = calculateTrialWindowFeature(X, tVec, win, featModeThis)

feat = [];

if isempty(X) || isempty(tVec)
    return
end

nSamp = min(size(X,2),numel(tVec));
X = X(:,1:nSamp);
tVec = tVec(1:nSamp);

mask = tVec >= win(1) & tVec <= win(2);

if ~any(mask)
    error('Feature window [%g %g] does not overlap the time vector.',win(1),win(2));
end

Xwin = X(:,mask);
tWin = tVec(mask);

switch lower(char(featModeThis))

    case 'mean'
        feat = mean(Xwin,2,'omitnan');

    case 'auc'
        feat = trapz(tWin,Xwin,2);

    case 'peak'
        feat = max(Xwin,[],2,'omitnan');

    case 'trough'
        feat = min(Xwin,[],2,'omitnan');

    case 'peakabs'
        feat = nan(size(Xwin,1),1);

        for ii = 1:size(Xwin,1)
            x = Xwin(ii,:);

            if all(~isfinite(x))
                feat(ii) = NaN;
                continue
            end

            [~,idx] = max(abs(x));
            feat(ii) = x(idx);
        end

    case 'peakabs_mag'
        feat = max(abs(Xwin),[],2,'omitnan');

    otherwise
        error('Unknown feature mode: %s',featModeThis);
end
end

function [whiskCount, whiskStrength, whiskFraction] = calculateWhiskThresholdFeatures( ...
    whiskMat, tVec, featureWin, baseWin, threshMode, threshZ, threshAbs)

% whiskMat should be trials x time.
% Usually whiskMat = abs(diff(whiskerAngle))*Fs.
%
% Outputs:
%   whiskCount    = number of bins above threshold in feature window
%   whiskStrength = sum of whisk movement in bins above threshold
%   whiskFraction = fraction of bins above threshold

nSamp = min(size(whiskMat,2),numel(tVec));
whiskMat = whiskMat(:,1:nSamp);
tVec = tVec(1:nSamp);

featIdx = tVec >= featureWin(1) & tVec <= featureWin(2);
baseIdx = tVec >= baseWin(1) & tVec <= baseWin(2);

if ~any(featIdx)
    error('featureWin [%g %g] does not overlap tVec.',featureWin(1),featureWin(2));
end

if ~any(baseIdx) && strcmpi(threshMode,'zscore')
    error('baseWin [%g %g] does not overlap tVec.',baseWin(1),baseWin(2));
end

switch lower(char(threshMode))

    case 'zscore'
        baseMean = mean(whiskMat(:,baseIdx),2,'omitnan');
        baseStd  = std(whiskMat(:,baseIdx),0,2,'omitnan');

        baseStd(baseStd == 0 | ~isfinite(baseStd)) = NaN;

        whiskZ = (whiskMat - baseMean) ./ baseStd;
        aboveThresh = whiskZ > threshZ;

    case 'absolute'
        aboveThresh = whiskMat > threshAbs;

    otherwise
        error('Unknown threshMode: %s. Use zscore or absolute.',threshMode);
end

whiskFeatWindow = whiskMat(:,featIdx);
aboveFeatWindow = aboveThresh(:,featIdx);

whiskCount = sum(aboveFeatWindow,2,'omitnan');
whiskFraction = mean(aboveFeatWindow,2,'omitnan');
whiskStrength = sum(whiskFeatWindow .* aboveFeatWindow,2,'omitnan');
end

function [stats, xGood, yGood] = calculateSpearmanPairStats(x, y)

stats = struct('r',NaN,'p',NaN,'nTrials',0);

x = x(:);
y = y(:);

n = min(numel(x),numel(y));
x = x(1:n);
y = y(1:n);

good = isfinite(x) & isfinite(y);

xGood = x(good);
yGood = y(good);

stats.nTrials = numel(xGood);

if stats.nTrials >= 2
    [r,p] = corr(xGood,yGood,'Type','Spearman','Rows','complete');
    stats.r = r;
    stats.p = p;
end
end

function T = addSpearmanRow(T, pairName, x, y, featModeThis, xWin, yWin)

[stats,~,~] = calculateSpearmanPairStats(x,y);

newRow = table( ...
    string(pairName), ...
    string(featModeThis), ...
    xWin(1), xWin(2), ...
    yWin(1), yWin(2), ...
    stats.nTrials, stats.r, stats.p, ...
    'VariableNames',{'Pair','FeatureMode','XWinStart','XWinEnd','YWinStart','YWinEnd','N','SpearmanR','PValue'});

T = [T; newRow];
end

function plotLinearFitIfPossible(ax,x,y)

good = isfinite(x) & isfinite(y);

if nnz(good) >= 2 && range(x(good)) > 0
    pFit = polyfit(x(good),y(good),1);
    xx = linspace(min(x(good)),max(x(good)),100);
    yy = polyval(pFit,xx);
    plot(ax,xx,yy,'k','LineWidth',2,'HandleVisibility','off');
end
end

function result = runTrialByTrialXcorr(X, Y, tVec, Fs, xcorrWin, maxLagSec, peakMode)

result = struct();
result.lagSec = [];
result.xcTrial = [];
result.meanXC = [];
result.semXC = [];
result.trialPeakCorr = [];
result.trialPeakLagSec = [];
result.groupPeakCorr = NaN;
result.groupPeakLagSec = NaN;
result.nTrialsUsed = 0;

nTrials = min(size(X,1),size(Y,1));
nSamp = min([size(X,2),size(Y,2),numel(tVec)]);

X = X(1:nTrials,1:nSamp);
Y = Y(1:nTrials,1:nSamp);
tVec = tVec(1:nSamp);

keepT = tVec >= xcorrWin(1) & tVec <= xcorrWin(2);

if ~any(keepT)
    error('xcorrWin does not overlap the time vector.');
end

X = X(:,keepT);
Y = Y(:,keepT);

maxLagSamples = round(maxLagSec*Fs);
maxLagSamples = min(maxLagSamples,size(X,2)-1);

xcTrial = [];
trialPeakCorr = [];
trialPeakLagSec = [];
lagSec = [];

for tt = 1:nTrials

    x = X(tt,:);
    y = Y(tt,:);

    good = isfinite(x) & isfinite(y);
    x = x(good);
    y = y(good);

    if numel(x) < 5 || numel(y) < 5
        continue
    end

    x = x - mean(x,'omitnan');
    y = y - mean(y,'omitnan');

    if std(x,0,'omitnan') == 0 || std(y,0,'omitnan') == 0
        continue
    end

    [xcThis, lagSamples] = xcorr(x,y,maxLagSamples,'coeff');

    if isempty(lagSec)
        lagSec = lagSamples ./ Fs;
    end

    peakIdx = detectXcorrPeakIndex(xcThis, peakMode);

    xcTrial(end+1,:) = xcThis; %#ok<AGROW>
    trialPeakCorr(end+1,1) = xcThis(peakIdx); %#ok<AGROW>
    trialPeakLagSec(end+1,1) = lagSec(peakIdx); %#ok<AGROW>
end

if isempty(xcTrial)
    return
end

meanXC = mean(xcTrial,1,'omitnan');
semXC = std(xcTrial,0,1,'omitnan') ./ sqrt(sum(isfinite(xcTrial),1));

groupPeakIdx = detectXcorrPeakIndex(meanXC, peakMode);

result.lagSec = lagSec;
result.xcTrial = xcTrial;
result.meanXC = meanXC;
result.semXC = semXC;
result.trialPeakCorr = trialPeakCorr;
result.trialPeakLagSec = trialPeakLagSec;
result.groupPeakCorr = meanXC(groupPeakIdx);
result.groupPeakLagSec = lagSec(groupPeakIdx);
result.nTrialsUsed = size(xcTrial,1);
end

function peakIdx = detectXcorrPeakIndex(xc, peakMode)

switch lower(char(peakMode))

    case 'max'
        [~,peakIdx] = max(xc);

    case 'min'
        [~,peakIdx] = min(xc);

    case 'maxabs'
        [~,peakIdx] = max(abs(xc));

    otherwise
        error('Unknown xcorr peak mode: %s',peakMode);
end
end

function cmap = makeSignalColormap(baseColor)

baseColor = baseColor(:)';

n = 256;
whitePoint = [1 1 1];

negColor = [0.10 0.10 0.10];
posColor = baseColor;

nHalf = round(n/2);

negMap = [linspace(negColor(1),whitePoint(1),nHalf)', ...
          linspace(negColor(2),whitePoint(2),nHalf)', ...
          linspace(negColor(3),whitePoint(3),nHalf)'];

posMap = [linspace(whitePoint(1),posColor(1),n-nHalf)', ...
          linspace(whitePoint(2),posColor(2),n-nHalf)', ...
          linspace(whitePoint(3),posColor(3),n-nHalf)'];

cmap = [negMap; posMap];
cmap = max(min(cmap,1),0);
end

function cmap = redbluecmap(n)

if nargin < 1
    n = 256;
end

nHalf = round(n/2);

blue = [0.10 0.20 0.80];
white = [1 1 1];
red = [0.85 0.10 0.10];

cmap1 = [linspace(blue(1),white(1),nHalf)', ...
         linspace(blue(2),white(2),nHalf)', ...
         linspace(blue(3),white(3),nHalf)'];

cmap2 = [linspace(white(1),red(1),n-nHalf)', ...
         linspace(white(2),red(2),n-nHalf)', ...
         linspace(white(3),red(3),n-nHalf)'];

cmap = [cmap1; cmap2];
cmap = max(min(cmap,1),0);
end

function cLight = lightenColor(c,amount)
% amount = 0 means original color
% amount = 1 means white
c = c(:)';
cLight = c + amount*(1 - c);
cLight = max(min(cLight,1),0);
end

function applyArialFont(ax,fontName,fontSizeAx)
set(ax,'FontName',fontName,'FontSize',fontSizeAx,'LineWidth',1.2,'TickDir','out');
end