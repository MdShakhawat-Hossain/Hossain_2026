%% ========================================================================
% Single-animal EventData raster + signal/CBV Spearman correlation
%
% Uses ONLY EventData.
%
% Outputs:
%   1) 3x1 raster plot:
%        top    = detected whisker movement dot raster
%        middle = signal imagesc raster
%        bottom = CBV imagesc raster
%
%      Two raster versions can be generated:
%        A) one selected day
%        B) whole file / all days
%
%   2) 2x1 Spearman correlation plot for whole file:
%        top    = signal mean vs CBV mean
%        bottom = signal AUC vs CBV AUC
%
%   3) 3x1 raw trace plot:
%        top    = raw whisker angle trials + mean
%        middle = signal trials + mean
%        bottom = CBV trials + mean
%
%   4) Optional 3x2 combined figure:
%        left column  = raw traces + mean
%        right column = raster/imagesc
%
% Notes:
%   - EventData matrices are assumed to be time x trials.
%   - Script converts them to trials x time internally.
%   - Designed for one animal file loaded in workspace.
% ========================================================================

clc; 
% close all;

%% ========================== USER SETTINGS ==============================

% -------- General --------
Fs = 30;
saveDir = pwd;

animalLabel = 'SingleMouse';     % used only for figure titles/file names

% -------- Stimulation selection --------
stimName  = 'RPadSol';           % 'LPadSol' | 'RPadSol' | 'AudSol'
stimTitle = 'Sensory Stimulation';

% -------- Data paths inside EventData --------
% Change these if you want to use CaMKIIa, ACh, another GFP channel, etc.
signalPath = {'GFP','P_ACh','stim'};
cbvPath    = {'CBV','P_ACh','stim'};
whiskPath  = {'whiskerAngle','stim'};

% -------- Label switches --------
% Use these to switch names across the whole code.
% Examples:
  signalLabelShort = 'ACh';
  signalLabelLong  = 'ACh';
%
%   signalLabelShort = 'CaMKIIa';
%   signalLabelLong  = 'CaMKIIa GCaMP';
%
%   signalLabelShort = 'ACh';
%   signalLabelLong  = 'GRAB-ACh';
% signalLabelShort = 'CaMKIIa';
% signalLabelLong  = 'CaMKIIa';

cbvLabelShort = 'CBV';
cbvLabelLong  = 'CBV';

whiskLabelShort = 'Whisker';
whiskLabelLong  = 'Whisker angle';

% -------- Day selection for single-day raster --------
singleDayName = 'Dec04';         % example: 'Mar04'

makeRasterSingleDay = false;
makeRasterAllDays   = true;

makeRawTracePlotAllDays = true;
makeRawTracePlotSingleDay = false;

% Optional 3x2 figure: left = raw traces, right = rasters
makeCombinedRawRasterFigure = true;           % all days
makeCombinedRawRasterFigureSingleDay = false;  % selected single day

% -------- Time windows --------
xWin = [-5 10];                  % plot window
eventTimeZeroSec = 15;           % 30 s epoch with stim at 15 s

% -------- Whisker detection --------
preWinWhisk = [-5 -1];           % baseline for whisker movement z-score
whiskThresh = 2;                 % movement z-score threshold

% -------- Optional filtering for signal and CBV rasters/features --------
filterMode = 'lowpass';          % 'none' | 'lowpass' | 'median'
lowpassCutoffHz = 1;             % Hz
lowpassOrder = 3;
medianWinSec = 0.5;              % only used if filterMode = 'median'

% -------- Raster color limits --------
signalCLim = [-1 3];
cbvCLim    = [-1 1];
CBVYlim = [-1 1.5];
% -------- Spearman feature windows --------
% These can be different if desired.
% featureWin_signal_mean = [0.4 1.4];
% featureWin_CBV_mean    = [0.9 1.9];

% featureWin_signal_mean = [2.4 3.4];
% featureWin_CBV_mean    = [4.4 5.4];

featureWin_signal_mean = [0.2 1.2];
featureWin_CBV_mean    = [0.4 1.4];

featureWin_signal_auc  = [2.4 4.4];
featureWin_CBV_auc     = [4.4 6.4];

% -------- Plot styling --------
fontName = 'Arial';
fontSizeAx = 16;
fontSizeLab = 18;
fontSizeTitle = 20;
fontSizeSG = 22;

% colWhisk = [237 184 32]/255;
colWhisk = [0 0 0];   % black

% colSignal = [0.4660 0.6740 0.1880];
% colSignal = [0.53 0.30 0.62];
colSignal      = [0 0.4470 0.7410];
colCBV = [255 0 60]/255;

% Lighter colors for raw individual traces
rawWhiskColor = [0.65 0.65 0.65];   % gray raw traces
% rawWhiskColor = [0.85 0.72 0.30];
rawSignalColor = colSignal + 0.70*(1 - colSignal);
rawCBVColor = colCBV + 0.70*(1 - colCBV);

meanLW = 3;

%% ======================== CHECK EVENTDATA ==============================

if ~exist('EventData','var')
    error('EventData is not loaded in the workspace.');
end

assertEventDataPath(EventData, whiskPath);
assertEventDataPath(EventData, signalPath);
assertEventDataPath(EventData, cbvPath);

whiskNode  = getEventDataNode(EventData, whiskPath);
signalNode = getEventDataNode(EventData, signalPath);
cbvNode    = getEventDataNode(EventData, cbvPath);

%% ======================= RASTER: SINGLE DAY ============================

if makeRasterSingleDay

    whiskIdxSingle  = getStimTrialIdxFromEventData(whiskNode, stimName, singleDayName);
    signalIdxSingle = getStimTrialIdxFromEventData(signalNode, stimName, singleDayName);
    cbvIdxSingle    = getStimTrialIdxFromEventData(cbvNode, stimName, singleDayName);

    figH = figure('Color','w','Position',[100 100 900 1050]);
    tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

    % ---------------- Top: whisker dot raster ----------------
    ax = nexttile(tlo); hold(ax,'on');

    [BW, tWhisk] = calculateWhiskerRasterFromEventData( ...
        whiskNode.data, whiskIdxSingle, Fs, eventTimeZeroSec, preWinWhisk, whiskThresh);

    if isempty(BW)
        title(ax,'No whisker data','FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        [trialIdx, timeIdx] = find(BW);
        tEvents = tWhisk(timeIdx);
        trialEvents = trialIdx;

        keep = tEvents >= xWin(1) & tEvents <= xWin(2);
        tEvents = tEvents(keep);
        trialEvents = trialEvents(keep);

        scatter(ax,tEvents,trialEvents,9,colWhisk,'filled', ...
            'MarkerFaceAlpha',0.85,'MarkerEdgeAlpha',0.85);

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[1 size(BW,1)]);
        xticks(ax,xWin(1):5:xWin(2));
        ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,'Detected whisker movement','FontName',fontName,'FontSize',fontSizeTitle);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ---------------- Middle: signal imagesc raster ----------------
    ax = nexttile(tlo); hold(ax,'on');

    [signalMat, tSignal] = extractTrialMatrixFromEventData( ...
        signalNode.data, signalIdxSingle, Fs, eventTimeZeroSec);

    signalMat = filterTrialMatrixStandalone(signalMat, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

    if isempty(signalMat)
        title(ax,sprintf('No %s data',signalLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tSignal >= xWin(1) & tSignal <= xWin(2);

        imagesc(ax,tSignal(keepT),[1 size(signalMat,1)],signalMat(:,keepT));
        set(ax,'YDir','normal');
        clim(ax,signalCLim);
        colormap(ax,'parula');
        cb = colorbar(ax);
        cb.Label.String = signalLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[1 size(signalMat,1)]);
        xticks(ax,xWin(1):5:xWin(2));
        ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,sprintf('%s trial-by-trial response',signalLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ---------------- Bottom: CBV imagesc raster ----------------
    ax = nexttile(tlo); hold(ax,'on');

    [CBV, tCBV] = extractTrialMatrixFromEventData( ...
        cbvNode.data, cbvIdxSingle, Fs, eventTimeZeroSec);

    CBV = filterTrialMatrixStandalone(CBV, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

    if isempty(CBV)
        title(ax,sprintf('No %s data',cbvLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tCBV >= xWin(1) & tCBV <= xWin(2);

        imagesc(ax,tCBV(keepT),[1 size(CBV,1)],CBV(:,keepT));
        set(ax,'YDir','normal');
        clim(ax,cbvCLim);
        colormap(ax,'parula');
        cb = colorbar(ax);
        cb.Label.String = cbvLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[1 size(CBV,1)]);
        xticks(ax,xWin(1):5:xWin(2));
        xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab);
        ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,sprintf('%s trial-by-trial response',cbvLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    sgtitle(tlo,sprintf('%s | %s | %s',animalLabel,stimTitle,singleDayName), ...
        'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

    stub = matlab.lang.makeValidName(sprintf('%s_%s_%s_Whisk_%s_%s_Raster', ...
        animalLabel,stimName,singleDayName,signalLabelShort,cbvLabelShort));

    print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
    print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
    savefig(figH,fullfile(saveDir,[stub '.fig']));
end

%% ======================= RASTER: WHOLE FILE ============================

if makeRasterAllDays

    whiskIdxAll  = getStimTrialIdxFromEventData(whiskNode, stimName, 'all');
    signalIdxAll = getStimTrialIdxFromEventData(signalNode, stimName, 'all');
    cbvIdxAll    = getStimTrialIdxFromEventData(cbvNode, stimName, 'all');

    figH = figure('Color','w','Position',[100 100 900 1050]);
    tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

    % ---------------- Top: whisker dot raster ----------------
    ax = nexttile(tlo); hold(ax,'on');

    [BW, tWhisk] = calculateWhiskerRasterFromEventData( ...
        whiskNode.data, whiskIdxAll, Fs, eventTimeZeroSec, preWinWhisk, whiskThresh);

    if isempty(BW)
        title(ax,'No whisker data','FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        [trialIdx, timeIdx] = find(BW);
        tEvents = tWhisk(timeIdx);
        trialEvents = trialIdx;

        keep = tEvents >= xWin(1) & tEvents <= xWin(2);
        tEvents = tEvents(keep);
        trialEvents = trialEvents(keep);

        scatter(ax,tEvents,trialEvents,9,colWhisk,'filled', ...
            'MarkerFaceAlpha',0.85,'MarkerEdgeAlpha',0.85);

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[1 size(BW,1)]);
        xticks(ax,xWin(1):5:xWin(2));
        ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,'Detected whisker movement','FontName',fontName,'FontSize',fontSizeTitle);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ---------------- Middle: signal imagesc raster ----------------
    ax = nexttile(tlo); hold(ax,'on');

    [signalMat, tSignal] = extractTrialMatrixFromEventData( ...
        signalNode.data, signalIdxAll, Fs, eventTimeZeroSec);

    signalMat = filterTrialMatrixStandalone(signalMat, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

    if isempty(signalMat)
        title(ax,sprintf('No %s data',signalLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tSignal >= xWin(1) & tSignal <= xWin(2);

        imagesc(ax,tSignal(keepT),[1 size(signalMat,1)],signalMat(:,keepT));
        set(ax,'YDir','normal');
        clim(ax,signalCLim);
        colormap(ax,'parula');
        cb = colorbar(ax);
        cb.Label.String = signalLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[1 size(signalMat,1)]);
        xticks(ax,xWin(1):5:xWin(2));
        ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,sprintf('%s trial-by-trial response',signalLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ---------------- Bottom: CBV imagesc raster ----------------
    ax = nexttile(tlo); hold(ax,'on');

    [CBV, tCBV] = extractTrialMatrixFromEventData( ...
        cbvNode.data, cbvIdxAll, Fs, eventTimeZeroSec);

    CBV = filterTrialMatrixStandalone(CBV, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

    if isempty(CBV)
        title(ax,sprintf('No %s data',cbvLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tCBV >= xWin(1) & tCBV <= xWin(2);

        imagesc(ax,tCBV(keepT),[1 size(CBV,1)],CBV(:,keepT));
        set(ax,'YDir','normal');
        clim(ax,cbvCLim);
        colormap(ax,'parula');
        cb = colorbar(ax);
        cb.Label.String = cbvLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[1 size(CBV,1)]);
        xticks(ax,xWin(1):5:xWin(2));
        xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab);
        ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,sprintf('%s trial-by-trial response',cbvLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    sgtitle(tlo,sprintf('%s | %s | All days',animalLabel,stimTitle), ...
        'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

    stub = matlab.lang.makeValidName(sprintf('%s_%s_AllDays_Whisk_%s_%s_Raster', ...
        animalLabel,stimName,signalLabelShort,cbvLabelShort));

    print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
    print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
    savefig(figH,fullfile(saveDir,[stub '.fig']));
end

%% =================== EXTRACT WHOLE-FILE MATRICES =======================

whiskIdxAll  = getStimTrialIdxFromEventData(whiskNode, stimName, 'all');
signalIdxAll = getStimTrialIdxFromEventData(signalNode, stimName, 'all');
cbvIdxAll    = getStimTrialIdxFromEventData(cbvNode, stimName, 'all');

[whiskAll, tWhiskAll] = extractTrialMatrixFromEventData( ...
    whiskNode.data, whiskIdxAll, Fs, eventTimeZeroSec);

[signalAll, tSignalAll] = extractTrialMatrixFromEventData( ...
    signalNode.data, signalIdxAll, Fs, eventTimeZeroSec);

[CBV_all, tCBV_all] = extractTrialMatrixFromEventData( ...
    cbvNode.data, cbvIdxAll, Fs, eventTimeZeroSec);

% Align signal and CBV by trial count/sample count for correlation.
nTrials = min(size(signalAll,1),size(CBV_all,1));
nSamp   = min(size(signalAll,2),size(CBV_all,2));

signalAll = signalAll(1:nTrials,1:nSamp);
CBV_all   = CBV_all(1:nTrials,1:nSamp);
tVec      = tSignalAll(1:nSamp);

signalAll = filterTrialMatrixStandalone(signalAll, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);
CBV_all   = filterTrialMatrixStandalone(CBV_all,   Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

%% =================== SPEARMAN CORRELATION: WHOLE FILE ==================

% -------- Mean features --------
[signalMean, cbvMean, meanStats] = calculateSignalCBVSpearmanFeatures( ...
    signalAll, CBV_all, tVec, featureWin_signal_mean, featureWin_CBV_mean, 'mean');

% -------- AUC features --------
[signalAUC, cbvAUC, aucStats] = calculateSignalCBVSpearmanFeatures( ...
    signalAll, CBV_all, tVec, featureWin_signal_auc, featureWin_CBV_auc, 'auc');
%% ========== CROSS-CORRELATION FULL FILE + SPEARMAN PLOT ================

% Cross-correlation settings
xcorrWin = xWin;          % time window used for cross-correlation
maxLagSec = 5;            % max lag shown/tested, in seconds
xcorrPeakMode = 'absmax'; % 'absmax' | 'max' | 'min'

% ================= Extract FULL-FILE data for cross-correlation ==========
signalIdxXcorr = getStimTrialIdxFromEventData(signalNode, stimName, 'all');
cbvIdxXcorr    = getStimTrialIdxFromEventData(cbvNode,    stimName, 'all');

[signalXcorr, tSignalXcorr] = extractTrialMatrixFromEventData( ...
    signalNode.data, signalIdxXcorr, Fs, eventTimeZeroSec);

[CBV_xcorr, ~] = extractTrialMatrixFromEventData( ...
    cbvNode.data, cbvIdxXcorr, Fs, eventTimeZeroSec);

% Align selected-day signal and CBV
nTrialsXcorr = min(size(signalXcorr,1),size(CBV_xcorr,1));
nSampXcorr   = min(size(signalXcorr,2),size(CBV_xcorr,2));

signalXcorr = signalXcorr(1:nTrialsXcorr,1:nSampXcorr);
CBV_xcorr   = CBV_xcorr(1:nTrialsXcorr,1:nSampXcorr);
tXcorr      = tSignalXcorr(1:nSampXcorr);

% Filter selected-day signal and CBV
signalXcorr = filterTrialMatrixStandalone(signalXcorr, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);
CBV_xcorr   = filterTrialMatrixStandalone(CBV_xcorr,   Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

% Use trial-by-trial cross-correlation, then plot mean ± SEM
keepX = tXcorr >= xcorrWin(1) & tXcorr <= xcorrWin(2);

signalX = signalXcorr(:,keepX);
cbvX    = CBV_xcorr(:,keepX);

maxLagSamples = round(maxLagSec*Fs);

xcTrial = [];
lagSec = [];

for tt = 1:size(signalX,1)

    sigTrace = signalX(tt,:);
    cbvTrace = cbvX(tt,:);

    goodX = isfinite(sigTrace) & isfinite(cbvTrace);

    sigTrace = sigTrace(goodX);
    cbvTrace = cbvTrace(goodX);

    if numel(sigTrace) < 3 || numel(cbvTrace) < 3
        continue
    end

    % Mean-center each trial
    sigTrace = sigTrace - mean(sigTrace,'omitnan');
    cbvTrace = cbvTrace - mean(cbvTrace,'omitnan');

    % IMPORTANT:
    % xcorr(signal, CBV): positive lag means CBV leads signal.
    [xcThis, lagSamples] = xcorr(sigTrace, cbvTrace, maxLagSamples, 'coeff');

    if isempty(lagSec)
        lagSec = lagSamples ./ Fs;
    end

    xcTrial(end+1,:) = xcThis; %#ok<SAGROW>
end

if ~isempty(xcTrial)

    xcMean = mean(xcTrial,1,'omitnan');
    xcSEM  = std(xcTrial,0,1,'omitnan') ./ sqrt(sum(isfinite(xcTrial),1));

    switch lower(xcorrPeakMode)
        case 'absmax'
            [~,peakIdx] = max(abs(xcMean));
        case 'max'
            [~,peakIdx] = max(xcMean);
        case 'min'
            [~,peakIdx] = min(xcMean);
        otherwise
            error('Unknown xcorrPeakMode: %s',xcorrPeakMode);
    end

    peakXCorr = xcMean(peakIdx);
    peakLagSec = lagSec(peakIdx);
    nTrialsXcorrUsed = size(xcTrial,1);

else
    xcMean = NaN;
    xcSEM = NaN;
    lagSec = NaN;
    peakXCorr = NaN;
    peakLagSec = NaN;
    nTrialsXcorrUsed = 0;
end
% ========================== 3x1 plot ====================================
figH = figure('Color','w','Position',[100 100 850 1200]);
tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

% ====================== Top: cross-correlation ==========================
ax = nexttile(tlo); hold(ax,'on');

if nTrialsXcorrUsed > 0

    % Mean ± SEM shading
    xFill = [lagSec fliplr(lagSec)];
    yFill = [xcMean + xcSEM fliplr(xcMean - xcSEM)];

    fill(ax,xFill,yFill,colSignal, ...
        'FaceAlpha',0.20, ...
        'EdgeColor','none', ...
        'HandleVisibility','off');

    plot(ax,lagSec,xcMean, ...
        'Color',colSignal, ...
        'LineWidth',2.5, ...
        'HandleVisibility','off');

    scatter(ax,peakLagSec,peakXCorr,85,'filled', ...
        'MarkerFaceColor',colSignal, ...
        'MarkerEdgeColor','k', ...
        'DisplayName',sprintf('peak r = %.3f\nlag = %.2f s\nn = %d trials', ...
        peakXCorr,peakLagSec,nTrialsXcorrUsed));

else
    plot(ax,nan,nan,'k','LineWidth',2.5, ...
        'DisplayName','No valid trials');
end

% xline(ax,0,'--k','LineWidth',1.2,'HandleVisibility','off');
% yline(ax,0,'--k','LineWidth',1.0,'HandleVisibility','off');

xlim(ax,[-maxLagSec maxLagSec]);

xlabel(ax,sprintf('Lag (s): positive = %s leads %s',cbvLabelShort,signalLabelShort), ...
    'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

ylabel(ax,'Cross-correlation', ...
    'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

title(ax,sprintf('Cross-correlation: %s vs %s | All days', ...
    signalLabelShort,cbvLabelShort), ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

legend(ax,'Location','northwest', ...
    'Box','off', ...
    'FontName',fontName, ...
    'FontSize',fontSizeAx);

box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax,fontName,fontSizeAx);

% ====================== Middle: mean correlation ========================
ax = nexttile(tlo); hold(ax,'on');

scatter(ax,signalMean,cbvMean,65,'filled', ...
    'MarkerFaceColor',colSignal, ...
    'MarkerEdgeColor','none', ...
    'MarkerFaceAlpha',0.75, ...
    'HandleVisibility','off');

good = isfinite(signalMean) & isfinite(cbvMean);
if nnz(good) >= 2
    pFit = polyfit(signalMean(good),cbvMean(good),1);
    xx = linspace(min(signalMean(good)),max(signalMean(good)),100);
    yy = polyval(pFit,xx);
    plot(ax,xx,yy,'k','LineWidth',2,'HandleVisibility','off');
end

xlabel(ax,sprintf('%s mean [%g to %g s]', ...
    signalLabelShort,featureWin_signal_mean(1),featureWin_signal_mean(2)), ...
    'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

ylabel(ax,sprintf('%s mean [%g to %g s]', ...
    cbvLabelShort,featureWin_CBV_mean(1),featureWin_CBV_mean(2)), ...
    'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

title(ax,'Spearman correlation: mean response', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

legendText = {
    sprintf('n = %d trials',meanStats.nTrials)
    sprintf('r = %.3f',meanStats.r)
    sprintf('p = %.3g',meanStats.p)
    };

plot(ax,nan,nan,'w','DisplayName',sprintf('%s\n%s\n%s',legendText{:}));

legend(ax,'Location','northwest', ...
    'Box','off', ...
    'FontName',fontName, ...
    'FontSize',fontSizeAx);

box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax,fontName,fontSizeAx);

% ====================== Bottom: AUC correlation =========================
ax = nexttile(tlo); hold(ax,'on');

scatter(ax,signalAUC,cbvAUC,65,'filled', ...
    'MarkerFaceColor',colCBV, ...
    'MarkerEdgeColor','none', ...
    'MarkerFaceAlpha',0.75, ...
    'HandleVisibility','off');

good = isfinite(signalAUC) & isfinite(cbvAUC);
if nnz(good) >= 2
    pFit = polyfit(signalAUC(good),cbvAUC(good),1);
    xx = linspace(min(signalAUC(good)),max(signalAUC(good)),100);
    yy = polyval(pFit,xx);
    plot(ax,xx,yy,'k','LineWidth',2,'HandleVisibility','off');
end

xlabel(ax,sprintf('%s AUC [%g to %g s]', ...
    signalLabelShort,featureWin_signal_auc(1),featureWin_signal_auc(2)), ...
    'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

ylabel(ax,sprintf('%s AUC [%g to %g s]', ...
    cbvLabelShort,featureWin_CBV_auc(1),featureWin_CBV_auc(2)), ...
    'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

title(ax,'Spearman correlation: AUC response', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

legendText = {
    sprintf('n = %d trials',aucStats.nTrials)
    sprintf('r = %.3f',aucStats.r)
    sprintf('p = %.3g',aucStats.p)
    };

plot(ax,nan,nan,'w','DisplayName',sprintf('%s\n%s\n%s',legendText{:}));

legend(ax,'Location','northwest', ...
    'Box','off', ...
    'FontName',fontName, ...
    'FontSize',fontSizeAx);

box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax,fontName,fontSizeAx);

sgtitle(tlo,sprintf('%s | %s | %s vs %s | Cross-correlation + Spearman', ...
    animalLabel,stimTitle,signalLabelShort,cbvLabelShort), ...
    'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

stub = matlab.lang.makeValidName(sprintf('%s_%s_AllDays_%s_%s_XCorr_Spearman_Mean_AUC', ...
    animalLabel,stimName,signalLabelShort,cbvLabelShort));

print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
savefig(figH,fullfile(saveDir,[stub '.fig']));


%% ================= RAW TRACES + MEAN: 3x1 ==============================

if makeRawTracePlotAllDays

    figH = figure('Color','w','Position',[100 100 900 1050]);
    tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

    % ========================= Whisker angle =============================
    ax = nexttile(tlo); hold(ax,'on');

    keepT = tWhiskAll >= xWin(1) & tWhiskAll <= xWin(2);

    if isempty(whiskAll)
        title(ax,'No whisker angle data','FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        plot(ax,tWhiskAll(keepT),whiskAll(:,keepT)', ...
            'Color',rawWhiskColor, ...
            'LineWidth',0.75, ...
            'HandleVisibility','off');

        whiskMeanTrace = mean(whiskAll(:,keepT),1,'omitnan');
        plot(ax,tWhiskAll(keepT),whiskMeanTrace, ...
            'Color',colWhisk, ...
            'LineWidth',meanLW, ...
            'DisplayName',sprintf('%s mean, n = %d',whiskLabelShort,size(whiskAll,1)));

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylabel(ax,whiskLabelLong,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        title(ax,sprintf('%s raw trials and mean',whiskLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ============================= Signal ================================
    ax = nexttile(tlo); hold(ax,'on');

    keepT = tVec >= xWin(1) & tVec <= xWin(2);

    plot(ax,tVec(keepT),signalAll(:,keepT)', ...
        'Color',rawSignalColor, ...
        'LineWidth',0.75, ...
        'HandleVisibility','off');

    signalMeanTrace = mean(signalAll(:,keepT),1,'omitnan');
    plot(ax,tVec(keepT),signalMeanTrace, ...
        'Color',colSignal, ...
        'LineWidth',meanLW, ...
        'DisplayName',sprintf('%s mean, n = %d',signalLabelShort,size(signalAll,1)));

    % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

    xlim(ax,xWin);
    ylabel(ax,signalLabelShort,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    title(ax,sprintf('%s raw trials and mean',signalLabelLong), ...
        'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

    legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
    box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    applyArialFont(ax,fontName,fontSizeAx);

    % ============================= CBV ==================================
    ax = nexttile(tlo); hold(ax,'on');

    plot(ax,tVec(keepT),CBV_all(:,keepT)', ...
        'Color',rawCBVColor, ...
        'LineWidth',0.75, ...
        'HandleVisibility','off');

    cbvMeanTrace = mean(CBV_all(:,keepT),1,'omitnan');
    plot(ax,tVec(keepT),cbvMeanTrace, ...
        'Color',colCBV, ...
        'LineWidth',meanLW, ...
        'DisplayName',sprintf('%s mean, n = %d',cbvLabelShort,size(CBV_all,1)));

    % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');
    ylim(CBVYlim);
    xlim(ax,xWin);
    xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    ylabel(ax,cbvLabelShort,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    title(ax,sprintf('%s raw trials and mean',cbvLabelLong), ...
        'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

    legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
    box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    applyArialFont(ax,fontName,fontSizeAx);

    sgtitle(tlo,sprintf('%s | %s | Raw trials and mean | All days',animalLabel,stimTitle), ...
        'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

    stub = matlab.lang.makeValidName(sprintf('%s_%s_AllDays_Whisk_%s_%s_RawTracesMean', ...
        animalLabel,stimName,signalLabelShort,cbvLabelShort));

    print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
    print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
    savefig(figH,fullfile(saveDir,[stub '.fig']));
end

%% ================= RAW TRACES + MEAN: 3x1 SINGLE DAY ===================

if makeRawTracePlotSingleDay

    % Get selected-day trial indices
    whiskIdxSingle  = getStimTrialIdxFromEventData(whiskNode,  stimName, singleDayName);
    signalIdxSingle = getStimTrialIdxFromEventData(signalNode, stimName, singleDayName);
    cbvIdxSingle    = getStimTrialIdxFromEventData(cbvNode,    stimName, singleDayName);

    % Extract selected-day trial matrices
    [whiskSingle, tWhiskSingle] = extractTrialMatrixFromEventData( ...
        whiskNode.data, whiskIdxSingle, Fs, eventTimeZeroSec);

    [signalSingle, tSignalSingle] = extractTrialMatrixFromEventData( ...
        signalNode.data, signalIdxSingle, Fs, eventTimeZeroSec);

    [CBV_single, tCBVSingle] = extractTrialMatrixFromEventData( ...
        cbvNode.data, cbvIdxSingle, Fs, eventTimeZeroSec);

    % Align selected-day signal and CBV by trial/sample count
    nTrialsSingle = min(size(signalSingle,1),size(CBV_single,1));
    nSampSingle   = min(size(signalSingle,2),size(CBV_single,2));

    if nTrialsSingle > 0 && nSampSingle > 0
        signalSingle = signalSingle(1:nTrialsSingle,1:nSampSingle);
        CBV_single   = CBV_single(1:nTrialsSingle,1:nSampSingle);
        tSingle      = tSignalSingle(1:nSampSingle);
    else
        tSingle = [];
    end

    % Filter signal and CBV only
    signalSingle = filterTrialMatrixStandalone(signalSingle, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);
    CBV_single   = filterTrialMatrixStandalone(CBV_single,   Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

    figH = figure('Color','w','Position',[100 100 900 1050]);
    tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

    % ========================= Whisker angle =============================
    ax = nexttile(tlo); hold(ax,'on');

    if isempty(whiskSingle)
        title(ax,'No whisker angle data','FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tWhiskSingle >= xWin(1) & tWhiskSingle <= xWin(2);

        plot(ax,tWhiskSingle(keepT),whiskSingle(:,keepT)', ...
            'Color',rawWhiskColor, ...
            'LineWidth',0.75, ...
            'HandleVisibility','off');

        whiskMeanTrace = mean(whiskSingle(:,keepT),1,'omitnan');
        plot(ax,tWhiskSingle(keepT),whiskMeanTrace, ...
            'Color',colWhisk, ...
            'LineWidth',meanLW, ...
            'DisplayName',sprintf('%s mean, n = %d',whiskLabelShort,size(whiskSingle,1)));

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylabel(ax,whiskLabelLong,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        title(ax,sprintf('%s raw trials and mean',whiskLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ============================= Signal ================================
    ax = nexttile(tlo); hold(ax,'on');

    if isempty(signalSingle) || isempty(tSingle)
        title(ax,sprintf('No %s raw data',signalLabelShort), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tSingle >= xWin(1) & tSingle <= xWin(2);

        plot(ax,tSingle(keepT),signalSingle(:,keepT)', ...
            'Color',rawSignalColor, ...
            'LineWidth',0.75, ...
            'HandleVisibility','off');

        signalMeanTrace = mean(signalSingle(:,keepT),1,'omitnan');
        plot(ax,tSingle(keepT),signalMeanTrace, ...
            'Color',colSignal, ...
            'LineWidth',meanLW, ...
            'DisplayName',sprintf('%s mean, n = %d',signalLabelShort,size(signalSingle,1)));

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylabel(ax,signalLabelShort,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        title(ax,sprintf('%s raw trials and mean',signalLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ============================= CBV ==================================
    ax = nexttile(tlo); hold(ax,'on');

    if isempty(CBV_single) || isempty(tSingle)
        title(ax,sprintf('No %s raw data',cbvLabelShort), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tSingle >= xWin(1) & tSingle <= xWin(2);

        plot(ax,tSingle(keepT),CBV_single(:,keepT)', ...
            'Color',rawCBVColor, ...
            'LineWidth',0.75, ...
            'HandleVisibility','off');

        cbvMeanTrace = mean(CBV_single(:,keepT),1,'omitnan');
        plot(ax,tSingle(keepT),cbvMeanTrace, ...
            'Color',colCBV, ...
            'LineWidth',meanLW, ...
            'DisplayName',sprintf('%s mean, n = %d',cbvLabelShort,size(CBV_single,1)));

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(CBVYlim);
        xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        ylabel(ax,cbvLabelShort,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        title(ax,sprintf('%s raw trials and mean',cbvLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    sgtitle(tlo,sprintf('%s | %s | Raw trials and mean | %s', ...
        animalLabel,stimTitle,singleDayName), ...
        'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

    stub = matlab.lang.makeValidName(sprintf('%s_%s_%s_Whisk_%s_%s_RawTracesMean', ...
        animalLabel,stimName,singleDayName,signalLabelShort,cbvLabelShort));

    print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
    print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
    savefig(figH,fullfile(saveDir,[stub '.fig']));
end

%% ================= OPTIONAL 3x2 RAW + RASTER FIGURE ====================

if makeCombinedRawRasterFigure

    [BW_all, tBW_all] = calculateWhiskerRasterFromEventData( ...
        whiskNode.data, whiskIdxAll, Fs, eventTimeZeroSec, preWinWhisk, whiskThresh);

    figH = figure('Color','w','Position',[100 100 1350 1050]);
    tlo = tiledlayout(figH,3,2,'TileSpacing','compact','Padding','compact');

    % ================= Row 1, Col 1: raw whisker angle ===================
    ax = nexttile(tlo,1); hold(ax,'on');

    keepT = tWhiskAll >= xWin(1) & tWhiskAll <= xWin(2);

    if ~isempty(whiskAll)
        plot(ax,tWhiskAll(keepT),whiskAll(:,keepT)', ...
            'Color',rawWhiskColor, ...
            'LineWidth',0.65, ...
            'HandleVisibility','off');

        whiskMeanTrace = mean(whiskAll(:,keepT),1,'omitnan');
        plot(ax,tWhiskAll(keepT),whiskMeanTrace, ...
            'Color',colWhisk, ...
            'LineWidth',meanLW, ...
            'DisplayName',sprintf('mean, n = %d',size(whiskAll,1)));

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');
        xlim(ax,xWin);
        ylabel(ax,whiskLabelLong,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        title(ax,sprintf('%s raw traces',whiskLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
        legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
        box(ax,'off'); grid(ax,'off');
        axis square
    else
        title(ax,'No whisker angle data','FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 1, Col 2: whisker raster ======================
    ax = nexttile(tlo,2); hold(ax,'on');

    if ~isempty(BW_all)
        [trialIdx, timeIdx] = find(BW_all);
        tEvents = tBW_all(timeIdx);
        trialEvents = trialIdx;

        keep = tEvents >= xWin(1) & tEvents <= xWin(2);
        tEvents = tEvents(keep);
        trialEvents = trialEvents(keep);

        scatter(ax,tEvents,trialEvents,8,colWhisk,'filled', ...
            'MarkerFaceAlpha',0.85,'MarkerEdgeAlpha',0.85);

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');
        xlim(ax,xWin);
        ylim(ax,[1 size(BW_all,1)]);
        ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,'Detected whisker movement raster', ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
        box(ax,'off'); grid(ax,'off');
        axis square
    else
        title(ax,'No whisker raster data','FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 2, Col 1: raw signal ==========================
    ax = nexttile(tlo,3); hold(ax,'on');

    keepT = tVec >= xWin(1) & tVec <= xWin(2);

    plot(ax,tVec(keepT),signalAll(:,keepT)', ...
        'Color',rawSignalColor, ...
        'LineWidth',0.65, ...
        'HandleVisibility','off');

    signalMeanTrace = mean(signalAll(:,keepT),1,'omitnan');
    plot(ax,tVec(keepT),signalMeanTrace, ...
        'Color',colSignal, ...
        'LineWidth',meanLW, ...
        'DisplayName',sprintf('mean, n = %d',size(signalAll,1)));

    % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');
    xlim(ax,xWin);
    ylabel(ax,signalLabelShort,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    title(ax,sprintf('%s raw traces',signalLabelLong), ...
        'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
    legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
    box(ax,'off'); grid(ax,'off');
    axis square
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 2, Col 2: signal raster =======================
    ax = nexttile(tlo,4); hold(ax,'on');

    keepT = tVec >= xWin(1) & tVec <= xWin(2);

    imagesc(ax,tVec(keepT),[1 size(signalAll,1)],signalAll(:,keepT));
    set(ax,'YDir','normal');
    clim(ax,signalCLim);
    colormap(ax,'parula');
    cb = colorbar(ax);
    cb.Label.String = signalLabelShort;
    cb.Label.FontName = fontName;
    cb.Label.FontSize = fontSizeLab;

    % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');
    xlim(ax,xWin);
    ylim(ax,[1 size(signalAll,1)]);
    ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
    title(ax,sprintf('%s raster',signalLabelLong), ...
        'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
    box(ax,'off'); grid(ax,'off');
    axis square
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 3, Col 1: raw CBV =============================
    ax = nexttile(tlo,5); hold(ax,'on');

    plot(ax,tVec(keepT),CBV_all(:,keepT)', ...
        'Color',rawCBVColor, ...
        'LineWidth',0.65, ...
        'HandleVisibility','off');

    cbvMeanTrace = mean(CBV_all(:,keepT),1,'omitnan');
    plot(ax,tVec(keepT),cbvMeanTrace, ...
        'Color',colCBV, ...
        'LineWidth',meanLW, ...
        'DisplayName',sprintf('mean, n = %d',size(CBV_all,1)));

    % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');
    xlim(ax,xWin);
    xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    ylabel(ax,cbvLabelShort,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    title(ax,sprintf('%s raw traces',cbvLabelLong), ...
        'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
    legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
    box(ax,'off'); grid(ax,'off');
    axis square
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 3, Col 2: CBV raster ==========================
    ax = nexttile(tlo,6); hold(ax,'on');

    imagesc(ax,tVec(keepT),[1 size(CBV_all,1)],CBV_all(:,keepT));
    set(ax,'YDir','normal');
    clim(ax,cbvCLim);
    colormap(ax,'parula');
    cb = colorbar(ax);
    cb.Label.String = cbvLabelShort;
    cb.Label.FontName = fontName;
    cb.Label.FontSize = fontSizeLab;

    % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');
    xlim(ax,xWin);
    ylim(ax,[1 size(CBV_all,1)]);
    xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
    ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
    title(ax,sprintf('%s raster',cbvLabelLong), ...
        'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');
    box(ax,'off'); grid(ax,'off');
    axis square
    applyArialFont(ax,fontName,fontSizeAx);

    sgtitle(tlo,sprintf('%s | %s | Raw traces and rasters | All days',animalLabel,stimTitle), ...
        'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

    stub = matlab.lang.makeValidName(sprintf('%s_%s_AllDays_3x2_RawAndRaster_%s_%s', ...
        animalLabel,stimName,signalLabelShort,cbvLabelShort));

    print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
    print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
    savefig(figH,fullfile(saveDir,[stub '.fig']));
end

%% =========== OPTIONAL 3x2 RAW + RASTER FIGURE: SINGLE DAY ==============

if makeCombinedRawRasterFigureSingleDay

    % Get selected-day trial indices
    whiskIdxSingle  = getStimTrialIdxFromEventData(whiskNode,  stimName, singleDayName);
    signalIdxSingle = getStimTrialIdxFromEventData(signalNode, stimName, singleDayName);
    cbvIdxSingle    = getStimTrialIdxFromEventData(cbvNode,    stimName, singleDayName);

    % Extract selected-day raw trial matrices
    [whiskSingle, tWhiskSingle] = extractTrialMatrixFromEventData( ...
        whiskNode.data, whiskIdxSingle, Fs, eventTimeZeroSec);

    [signalSingle, tSignalSingle] = extractTrialMatrixFromEventData( ...
        signalNode.data, signalIdxSingle, Fs, eventTimeZeroSec);

    [CBV_single, tCBVSingle] = extractTrialMatrixFromEventData( ...
        cbvNode.data, cbvIdxSingle, Fs, eventTimeZeroSec);

    % Align selected-day signal and CBV by trial/sample count for display
    nTrialsSingle = min(size(signalSingle,1),size(CBV_single,1));
    nSampSingle   = min(size(signalSingle,2),size(CBV_single,2));

    if nTrialsSingle > 0 && nSampSingle > 0
        signalSingle = signalSingle(1:nTrialsSingle,1:nSampSingle);
        CBV_single   = CBV_single(1:nTrialsSingle,1:nSampSingle);
        tSingle      = tSignalSingle(1:nSampSingle);
    else
        tSingle = [];
    end

    % Filter selected-day signal and CBV
    signalSingle = filterTrialMatrixStandalone(signalSingle, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);
    CBV_single   = filterTrialMatrixStandalone(CBV_single,   Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

    % Calculate selected-day whisker raster
    [BW_single, tBW_single] = calculateWhiskerRasterFromEventData( ...
        whiskNode.data, whiskIdxSingle, Fs, eventTimeZeroSec, preWinWhisk, whiskThresh);

    figH = figure('Color','w','Position',[100 100 1350 1050]);
    tlo = tiledlayout(figH,3,2,'TileSpacing','compact','Padding','compact');

    % ================= Row 1, Col 1: raw whisker angle ===================
    ax = nexttile(tlo,1); hold(ax,'on');

    if ~isempty(whiskSingle)
        keepT = tWhiskSingle >= xWin(1) & tWhiskSingle <= xWin(2);

        plot(ax,tWhiskSingle(keepT),whiskSingle(:,keepT)', ...
            'Color',rawWhiskColor, ...
            'LineWidth',0.65, ...
            'HandleVisibility','off');

        whiskMeanTrace = mean(whiskSingle(:,keepT),1,'omitnan');
        plot(ax,tWhiskSingle(keepT),whiskMeanTrace, ...
            'Color',colWhisk, ...
            'LineWidth',meanLW, ...
            'DisplayName',sprintf('mean, n = %d',size(whiskSingle,1)));

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylabel(ax,whiskLabelLong,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        title(ax,sprintf('%s raw traces',whiskLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
        box(ax,'off'); grid(ax,'off');
        axis square
    else
        title(ax,'No whisker angle data','FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 1, Col 2: whisker raster ======================
    ax = nexttile(tlo,2); hold(ax,'on');

    if ~isempty(BW_single)
        [trialIdx, timeIdx] = find(BW_single);
        tEvents = tBW_single(timeIdx);
        trialEvents = trialIdx;

        keep = tEvents >= xWin(1) & tEvents <= xWin(2);
        tEvents = tEvents(keep);
        trialEvents = trialEvents(keep);

        scatter(ax,tEvents,trialEvents,8,colWhisk,'filled', ...
            'MarkerFaceAlpha',0.85,'MarkerEdgeAlpha',0.85);

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[1 size(BW_single,1)]);
        ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,'Detected whisker movement raster', ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        box(ax,'off'); grid(ax,'off');
        axis square
    else
        title(ax,'No whisker raster data','FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 2, Col 1: raw signal ==========================
    ax = nexttile(tlo,3); hold(ax,'on');

    if ~isempty(signalSingle) && ~isempty(tSingle)
        keepT = tSingle >= xWin(1) & tSingle <= xWin(2);

        plot(ax,tSingle(keepT),signalSingle(:,keepT)', ...
            'Color',rawSignalColor, ...
            'LineWidth',0.65, ...
            'HandleVisibility','off');

        signalMeanTrace = mean(signalSingle(:,keepT),1,'omitnan');
        plot(ax,tSingle(keepT),signalMeanTrace, ...
            'Color',colSignal, ...
            'LineWidth',meanLW, ...
            'DisplayName',sprintf('mean, n = %d',size(signalSingle,1)));

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylabel(ax,signalLabelShort,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        title(ax,sprintf('%s raw traces',signalLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
        box(ax,'off'); grid(ax,'off');
        axis square
    else
        title(ax,sprintf('No %s raw data',signalLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 2, Col 2: signal raster =======================
    ax = nexttile(tlo,4); hold(ax,'on');

    if ~isempty(signalSingle) && ~isempty(tSingle)
        keepT = tSingle >= xWin(1) & tSingle <= xWin(2);

        imagesc(ax,tSingle(keepT),[1 size(signalSingle,1)],signalSingle(:,keepT));
        set(ax,'YDir','normal');
        clim(ax,signalCLim);
        colormap(ax,'parula');
        cb = colorbar(ax);
        cb.Label.String = signalLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[1 size(signalSingle,1)]);
        ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,sprintf('%s raster',signalLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        box(ax,'off'); grid(ax,'off');
        axis square
    else
        title(ax,sprintf('No %s raster data',signalLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 3, Col 1: raw CBV =============================
    ax = nexttile(tlo,5); hold(ax,'on');

    if ~isempty(CBV_single) && ~isempty(tSingle)
        keepT = tSingle >= xWin(1) & tSingle <= xWin(2);

        plot(ax,tSingle(keepT),CBV_single(:,keepT)', ...
            'Color',rawCBVColor, ...
            'LineWidth',0.65, ...
            'HandleVisibility','off');

        cbvMeanTrace = mean(CBV_single(:,keepT),1,'omitnan');
        plot(ax,tSingle(keepT),cbvMeanTrace, ...
            'Color',colCBV, ...
            'LineWidth',meanLW, ...
            'DisplayName',sprintf('mean, n = %d',size(CBV_single,1)));

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        ylabel(ax,cbvLabelShort,'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        title(ax,sprintf('%s raw traces',cbvLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
        box(ax,'off'); grid(ax,'off');
        axis square
    else
        title(ax,sprintf('No %s raw data',cbvLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 3, Col 2: CBV raster ==========================
    ax = nexttile(tlo,6); hold(ax,'on');

    if ~isempty(CBV_single) && ~isempty(tSingle)
        keepT = tSingle >= xWin(1) & tSingle <= xWin(2);

        imagesc(ax,tSingle(keepT),[1 size(CBV_single,1)],CBV_single(:,keepT));
        set(ax,'YDir','normal');
        clim(ax,cbvCLim);
        colormap(ax,'parula');
        cb = colorbar(ax);
        cb.Label.String = cbvLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[1 size(CBV_single,1)]);
        xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');
        ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,sprintf('%s raster',cbvLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        box(ax,'off'); grid(ax,'off');
        axis square
    else
        title(ax,sprintf('No %s raster data',cbvLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    end
    applyArialFont(ax,fontName,fontSizeAx);

    sgtitle(tlo,sprintf('%s | %s | Raw traces and rasters | %s', ...
        animalLabel,stimTitle,singleDayName), ...
        'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

    stub = matlab.lang.makeValidName(sprintf('%s_%s_%s_3x2_RawAndRaster_%s_%s', ...
        animalLabel,stimName,singleDayName,signalLabelShort,cbvLabelShort));

    print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
    print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
    savefig(figH,fullfile(saveDir,[stub '.fig']));
end

%% ========================== SAVE RESULTS ===============================

Spearman_Signal_CBV_EventData = struct();

Spearman_Signal_CBV_EventData.animalLabel = animalLabel;
Spearman_Signal_CBV_EventData.stimName = stimName;
Spearman_Signal_CBV_EventData.stimTitle = stimTitle;
Spearman_Signal_CBV_EventData.Fs = Fs;
Spearman_Signal_CBV_EventData.filterMode = filterMode;

Spearman_Signal_CBV_EventData.signalLabelShort = signalLabelShort;
Spearman_Signal_CBV_EventData.signalLabelLong = signalLabelLong;
Spearman_Signal_CBV_EventData.cbvLabelShort = cbvLabelShort;
Spearman_Signal_CBV_EventData.cbvLabelLong = cbvLabelLong;

Spearman_Signal_CBV_EventData.mean.featureMode = 'mean';
Spearman_Signal_CBV_EventData.mean.win_signal = featureWin_signal_mean;
Spearman_Signal_CBV_EventData.mean.win_CBV = featureWin_CBV_mean;
Spearman_Signal_CBV_EventData.mean.signal = signalMean;
Spearman_Signal_CBV_EventData.mean.CBV = cbvMean;
Spearman_Signal_CBV_EventData.mean.stats = meanStats;

Spearman_Signal_CBV_EventData.auc.featureMode = 'auc';
Spearman_Signal_CBV_EventData.auc.win_signal = featureWin_signal_auc;
Spearman_Signal_CBV_EventData.auc.win_CBV = featureWin_CBV_auc;
Spearman_Signal_CBV_EventData.auc.signal = signalAUC;
Spearman_Signal_CBV_EventData.auc.CBV = cbvAUC;
Spearman_Signal_CBV_EventData.auc.stats = aucStats;

stubResults = matlab.lang.makeValidName(sprintf('%s_%s_AllDays_%s_%s_SpearmanResults', ...
    animalLabel,stimName,signalLabelShort,cbvLabelShort));

save(fullfile(saveDir,[stubResults '.mat']),'Spearman_Signal_CBV_EventData');

fprintf('\nDone.\n');
fprintf('Saved figures and results in:\n%s\n',saveDir);

%% ========================================================================
%                              HELPERS
% ========================================================================

function assertEventDataPath(S,pathParts)
tmp = S;
for ii = 1:numel(pathParts)
    if ~isfield(tmp,pathParts{ii})
        error('Missing EventData path: %s',strjoin(pathParts,'.'));
    end
    tmp = tmp.(pathParts{ii});
end
if ~isfield(tmp,'data')
    error('Missing .data field at EventData.%s',strjoin(pathParts,'.'));
end
end

function node = getEventDataNode(S,pathParts)
node = S;
for ii = 1:numel(pathParts)
    node = node.(pathParts{ii});
end
end

function trialIdx = getStimTrialIdxFromEventData(stimStruct, stimName, dayName)
% Returns trial indices for one stim type.
% dayName:
%   'all' or ''  -> all days
%   otherwise    -> specific fileDates entry, e.g. 'Mar04'

if ~isfield(stimStruct,'solenoidName')
    error('EventData stim structure is missing solenoidName.');
end

solNames = stimStruct.solenoidName;

if isstring(solNames)
    solNames = cellstr(solNames);
end

stimMask = strcmp(solNames,stimName);

if nargin < 3 || isempty(dayName) || strcmpi(dayName,'all')
    dayMask = true(size(stimMask));
else
    if ~isfield(stimStruct,'fileDates')
        error('EventData stim structure is missing fileDates, needed for single-day selection.');
    end

    fileDates = stimStruct.fileDates;

    if isstring(fileDates)
        fileDates = cellstr(fileDates);
    end

    dayMask = strcmp(fileDates,dayName);
end

trialIdx = find(stimMask & dayMask);
end

function [X, t] = extractTrialMatrixFromEventData(dataMat, trialIdx, Fs, eventTimeZeroSec)
% Converts EventData time x trials into trials x time.

X = [];
t = [];

if isempty(trialIdx)
    return
end

if isempty(dataMat) || ~isnumeric(dataMat)
    return
end

nTotalTrials = size(dataMat,2);
trialIdx = trialIdx(trialIdx >= 1 & trialIdx <= nTotalTrials);

if isempty(trialIdx)
    return
end

X = dataMat(:,trialIdx)';  % trials x time

nT = size(X,2);
t = (0:nT-1)/Fs - eventTimeZeroSec;
end

function [BW, t] = calculateWhiskerRasterFromEventData(dataMat, trialIdx, Fs, eventTimeZeroSec, preWin, thresh)
% Detects whisker movement as z-scored frame-to-frame angle change.

[WA, t] = extractTrialMatrixFromEventData(dataMat, trialIdx, Fs, eventTimeZeroSec);
BW = [];

if isempty(WA)
    return
end

preIdx = t >= preWin(1) & t < preWin(2);

if ~any(preIdx)
    error('preWin does not overlap the event time vector.');
end

% Frame-to-frame absolute movement
dWA = [zeros(size(WA,1),1), abs(diff(WA,1,2))];

% Trial-wise baseline
baseMean = mean(dWA(:,preIdx),2,'omitnan');
baseStd  = std(dWA(:,preIdx),0,2,'omitnan');

baseStd(baseStd == 0 | isnan(baseStd)) = NaN;

moveZ = (dWA - baseMean) ./ baseStd;

BW = moveZ > thresh;
BW(isnan(BW)) = false;
end

function Xf = filterTrialMatrixStandalone(X, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec)
% Filters trials x time matrix.

Xf = X;

if isempty(X)
    return
end

switch lower(char(filterMode))
    case 'none'
        return

    case 'lowpass'
        [b,a] = butter(lowpassOrder,lowpassCutoffHz/(Fs/2),'low');

        for ii = 1:size(X,1)
            row = X(ii,:);
            good = isfinite(row);

            if nnz(good) < 5
                Xf(ii,:) = row;
                continue
            end

            row2 = row;

            if any(~good)
                row2(~good) = interp1(find(good),row(good),find(~good),'linear','extrap');
            end

            Xf(ii,:) = filtfilt(b,a,row2);
        end

    case 'median'
        w = max(1,round(medianWinSec*Fs));

        if mod(w,2) == 0
            w = w + 1;
        end

        for ii = 1:size(X,1)
            row = X(ii,:);

            if exist('medfilt1','file') == 2
                Xf(ii,:) = medfilt1(row,w,'omitnan','truncate');
            else
                Xf(ii,:) = movmedian(row,w,2,'omitnan');
            end
        end

    otherwise
        error('Unknown filterMode: %s',filterMode);
end
end

function [signalFeat, cbvFeat, stats] = calculateSignalCBVSpearmanFeatures(signalMat, CBV, tVec, winSignal, winCBV, featureMode)
% Calculates trial-wise signal and CBV features and Spearman correlation.

signalFeat = [];
cbvFeat = [];

stats = struct();
stats.r = NaN;
stats.p = NaN;
stats.nTrials = 0;
stats.featureMode = featureMode;
stats.winSignal = winSignal;
stats.winCBV = winCBV;

if isempty(signalMat) || isempty(CBV)
    return
end

nTrials = min(size(signalMat,1),size(CBV,1));
nSamp   = min(size(signalMat,2),size(CBV,2));

signalMat = signalMat(1:nTrials,1:nSamp);
CBV = CBV(1:nTrials,1:nSamp);
tVec = tVec(1:nSamp);

maskSignal = tVec >= winSignal(1) & tVec <= winSignal(2);
maskCBV    = tVec >= winCBV(1)    & tVec <= winCBV(2);

if ~any(maskSignal)
    error('Signal feature window does not overlap the time vector.');
end

if ~any(maskCBV)
    error('CBV feature window does not overlap the time vector.');
end

switch lower(char(featureMode))
    case 'mean'
        signalFeat = mean(signalMat(:,maskSignal),2,'omitnan');
        cbvFeat    = mean(CBV(:,maskCBV),2,'omitnan');

    case 'auc'
        signalFeat = trapz(tVec(maskSignal),signalMat(:,maskSignal),2);
        cbvFeat    = trapz(tVec(maskCBV),CBV(:,maskCBV),2);

    otherwise
        error('Unknown featureMode: %s',featureMode);
end

good = isfinite(signalFeat) & isfinite(cbvFeat);

signalFeat = signalFeat(good);
cbvFeat = cbvFeat(good);

stats.nTrials = numel(signalFeat);

if stats.nTrials >= 2
    [r,p] = corr(signalFeat(:),cbvFeat(:),'Type','Spearman','Rows','complete');
    stats.r = r;
    stats.p = p;
end
end

function applyArialFont(ax,fontName,fontSizeAx)
set(ax,'FontName',fontName, ...
    'FontSize',fontSizeAx, ...
    'TickDir','out', ...
    'LineWidth',1);

ax.XAxis.TickLabelRotation = 0;
end