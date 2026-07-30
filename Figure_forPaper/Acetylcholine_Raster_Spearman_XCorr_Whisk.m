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
close all;

%% ========================== USER SETTINGS ==============================
colWhisk = [0 0 0];   % black

colSignal = [0 0.4470 0.7410];
colCBV    = [255 0 60]/255;

% -------- Raster color limits --------
signalCLim = [-1 4];
cbvCLim    = [-0.5 0.5];

% Make asymmetric colormaps where 0 is locked to white
cmapSignal = makeSignalColormap(colSignal, signalCLim);
cmapCBV    = makeSignalColormap(colCBV, cbvCLim);

CBVYlim = [-1 1];

% Lighter colors for raw individual traces
rawWhiskColor = [0.65 0.65 0.65];   % gray raw traces
rawSignalColor = colSignal + 0.70*(1 - colSignal);
rawCBVColor = colCBV + 0.70*(1 - colCBV);

% -------- General --------
Fs = 30;
saveDir = pwd;

animalLabel = 'SingleMouse';     % used only for figure titles/file names

% -------- Stimulation selection --------
stimName  = 'RPadSol';           % 'LPadSol' | 'RPadSol' | 'AudSol'
stimTitle = 'Sensory Stimulation';

% -------- Data paths inside EventData --------
signalPath = {'GFP','P_ACh_E','stim'};
cbvPath    = {'CBV','P_ACh_E','stim'};
whiskPath  = {'whiskerAngle','stim'};

% -------- Label switches --------

signalLabelShort = 'ACh';
signalLabelLong  = 'ACh';

cbvLabelShort = 'CBV';
cbvLabelLong  = 'CBV';

whiskLabelShort = 'Whisker';
whiskLabelLong  = 'Whisker angle';

% -------- Day selection for single-day raster --------
singleDayName = 'Feb08';         % example: 'Mar04'

makeRasterSingleDay = true;
makeRasterAllDays   = true;

makeRawTracePlotAllDays = true;
makeRawTracePlotSingleDay = true;

% Optional 3x2 figure: left = raw traces, right = rasters
makeCombinedRawRasterFigure = true;           % all days
makeCombinedRawRasterFigureSingleDay = true;  % selected single day

% -------- Time windows --------
xWin = [-5 10];                  % plot window
eventTimeZeroSec = 15;           % 30 s epoch with stim at 15 s

% -------- Whisker detection --------
preWinWhisk = [-5 -1];           % baseline for whisker movement z-score
whiskThresh = 2;                 % movement z-score threshold

% -------- Baseline correction --------
% All raw trial matrices are corrected by subtracting each trial's mean
% pre-event baseline before filtering, plotting, and feature analysis.
baselineWinRaw = [-3 -1];        % subtract this baseline from whisker, signal, and CBV

% -------- Whisk-ranked raster --------
makeRankedRasterAllDays = true;  % separate all-days raster sorted by whisking amount
rankWhiskWin = [0 5];            % window used to rank events by whisking amount
rankDirection = 'descend';       % 'descend' = strongest whisking at top after YDir normal

% -------- Whisking-vs-signal/CBV Spearman features --------
makeWhiskSignalCBVCorrelationFigure = true;
featureWin_whisk_mean  = [0 1];  % mean whisking magnitude window
featureWin_whiskSignal = [0.2 1.2];
featureWin_whiskCBV    = [0.4 1.4];

% -------- Optional filtering for signal and CBV rasters/features --------
filterMode = 'lowpass';          % 'none' | 'lowpass' | 'median'
lowpassCutoffHz = 1;             % Hz
lowpassOrder = 3;
medianWinSec = 0.5;              % only used if filterMode = 'median'


% -------- Spearman feature windows --------

featureWin_signal_mean = [0.2 1.2];
featureWin_CBV_mean    = [0.7 1.7];

featureWin_signal_auc  = [2.4 4.4];
featureWin_CBV_auc     = [4.4 6.4];

% -------- Plot styling --------
fontName = 'Arial';
fontSizeAx = 16;
fontSizeLab = 18;
fontSizeTitle = 20;
fontSizeSG = 22;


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
        ylim(ax,[0.5 size(BW,1)+0.5]);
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

    signalMat = baselineCorrectTrialMatrix(signalMat, tSignal, baselineWinRaw);
    signalMat = filterTrialMatrixStandalone(signalMat, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

    if isempty(signalMat)
        title(ax,sprintf('No %s data',signalLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tSignal >= xWin(1) & tSignal <= xWin(2);

        imagesc(ax,tSignal(keepT),[1 size(signalMat,1)],signalMat(:,keepT));
        set(ax,'YDir','normal');
        clim(ax,signalCLim);
        colormap(ax,cmapSignal);
        cb = colorbar(ax);
        cb.Label.String = signalLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[0.5 size(signalMat,1)+0.5]);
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

    CBV = baselineCorrectTrialMatrix(CBV, tCBV, baselineWinRaw);
    CBV = filterTrialMatrixStandalone(CBV, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

    if isempty(CBV)
        title(ax,sprintf('No %s data',cbvLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tCBV >= xWin(1) & tCBV <= xWin(2);

        imagesc(ax,tCBV(keepT),[1 size(CBV,1)],CBV(:,keepT));
        set(ax,'YDir','normal');
        clim(ax,cbvCLim);
        colormap(ax,cmapCBV);
        cb = colorbar(ax);
        cb.Label.String = cbvLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[0.5 size(CBV,1)+0.5]);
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
        ylim(ax,[0.5 size(BW,1)+0.5]);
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

    signalMat = baselineCorrectTrialMatrix(signalMat, tSignal, baselineWinRaw);
    signalMat = filterTrialMatrixStandalone(signalMat, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

    if isempty(signalMat)
        title(ax,sprintf('No %s data',signalLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tSignal >= xWin(1) & tSignal <= xWin(2);

        imagesc(ax,tSignal(keepT),[1 size(signalMat,1)],signalMat(:,keepT));
        set(ax,'YDir','normal');
        clim(ax,signalCLim);
        colormap(ax,cmapSignal);
        cb = colorbar(ax);
        cb.Label.String = signalLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[0.5 size(signalMat,1)+0.5]);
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

    CBV = baselineCorrectTrialMatrix(CBV, tCBV, baselineWinRaw);
    CBV = filterTrialMatrixStandalone(CBV, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

    if isempty(CBV)
        title(ax,sprintf('No %s data',cbvLabelShort),'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
    else
        keepT = tCBV >= xWin(1) & tCBV <= xWin(2);

        imagesc(ax,tCBV(keepT),[1 size(CBV,1)],CBV(:,keepT));
        set(ax,'YDir','normal');
        clim(ax,cbvCLim);
        colormap(ax,cmapCBV);
        cb = colorbar(ax);
        cb.Label.String = cbvLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[0.5 size(CBV,1)+0.5]);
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
whiskAll = baselineCorrectTrialMatrix(whiskAll, tWhiskAll, baselineWinRaw);

[signalAll, tSignalAll] = extractTrialMatrixFromEventData( ...
    signalNode.data, signalIdxAll, Fs, eventTimeZeroSec);
signalAll = baselineCorrectTrialMatrix(signalAll, tSignalAll, baselineWinRaw);

[CBV_all, tCBV_all] = extractTrialMatrixFromEventData( ...
    cbvNode.data, cbvIdxAll, Fs, eventTimeZeroSec);
CBV_all = baselineCorrectTrialMatrix(CBV_all, tCBV_all, baselineWinRaw);

% Align signal and CBV by trial count/sample count for correlation.
nTrials = min(size(signalAll,1),size(CBV_all,1));
nSamp   = min(size(signalAll,2),size(CBV_all,2));

signalAll = signalAll(1:nTrials,1:nSamp);
CBV_all   = CBV_all(1:nTrials,1:nSamp);
tVec      = tSignalAll(1:nSamp);

signalAll = filterTrialMatrixStandalone(signalAll, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);
CBV_all   = filterTrialMatrixStandalone(CBV_all,   Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec);

%% =============== RANKED RASTER: WHOLE FILE BY WHISKING =================

if makeRankedRasterAllDays

    [BW_rank, tBW_rank] = calculateWhiskerRasterFromEventData( ...
        whiskNode.data, whiskIdxAll, Fs, eventTimeZeroSec, preWinWhisk, whiskThresh);

    % Align whisk/signal/CBV/BW so the same trial rank is used across panels.
    nRankTrials = min([size(whiskAll,1), size(signalAll,1), size(CBV_all,1), size(BW_rank,1)]);
    nRankSamp   = min([size(signalAll,2), size(CBV_all,2)]);

    if nRankTrials > 0 && nRankSamp > 0
        whiskRankMat  = whiskAll(1:nRankTrials,:);
        signalRankMat = signalAll(1:nRankTrials,1:nRankSamp);
        cbvRankMat    = CBV_all(1:nRankTrials,1:nRankSamp);
        BW_rank       = BW_rank(1:nRankTrials,:);
        tRank         = tVec(1:nRankSamp);

        whiskRankAmount = calculateWhiskingMeanFeature(whiskRankMat, tWhiskAll, rankWhiskWin, Fs);
        sortVals = whiskRankAmount;
        sortVals(~isfinite(sortVals)) = -Inf;
        [~,rankOrder] = sort(sortVals,rankDirection);

        BW_rank_sorted       = BW_rank(rankOrder,:);
        signalRankMat_sorted = signalRankMat(rankOrder,:);
        cbvRankMat_sorted    = cbvRankMat(rankOrder,:);

        figH = figure('Color','w','Position',[100 100 900 1050]);
        tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

        % ---------------- Top: whisker dot raster, ranked --------------
        ax = nexttile(tlo); hold(ax,'on');
        [trialIdx, timeIdx] = find(BW_rank_sorted);
        tEvents = tBW_rank(timeIdx);
        trialEvents = trialIdx;
        keep = tEvents >= xWin(1) & tEvents <= xWin(2);
        scatter(ax,tEvents(keep),trialEvents(keep),9,colWhisk,'filled', ...
            'MarkerFaceAlpha',0.85,'MarkerEdgeAlpha',0.85);
        xlim(ax,xWin); ylim(ax,[0.5 size(BW_rank_sorted,1)+0.5]);
        xticks(ax,xWin(1):5:xWin(2));
        ylabel(ax,'Ranked event number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,sprintf('Detected whisker movement ranked by mean whisking [%g to %g s]', ...
            rankWhiskWin(1),rankWhiskWin(2)), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
        applyArialFont(ax,fontName,fontSizeAx);

        % ---------------- Middle: signal raster, ranked ----------------
        ax = nexttile(tlo); hold(ax,'on');
        keepT = tRank >= xWin(1) & tRank <= xWin(2);
        imagesc(ax,tRank(keepT),[1 size(signalRankMat_sorted,1)],signalRankMat_sorted(:,keepT));
        set(ax,'YDir','normal'); clim(ax,signalCLim); colormap(ax,cmapSignal);
        cb = colorbar(ax); cb.Label.String = signalLabelShort;
        cb.Label.FontName = fontName; cb.Label.FontSize = fontSizeLab;
        xlim(ax,xWin); ylim(ax,[0.5 size(signalRankMat_sorted,1)+0.5]);
        xticks(ax,xWin(1):5:xWin(2));
        ylabel(ax,'Ranked event number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,sprintf('%s raster ranked by whisking',signalLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
        applyArialFont(ax,fontName,fontSizeAx);

        % ---------------- Bottom: CBV raster, ranked -------------------
        ax = nexttile(tlo); hold(ax,'on');
        imagesc(ax,tRank(keepT),[1 size(cbvRankMat_sorted,1)],cbvRankMat_sorted(:,keepT));
        set(ax,'YDir','normal'); clim(ax,cbvCLim); colormap(ax,cmapCBV);
        cb = colorbar(ax); cb.Label.String = cbvLabelShort;
        cb.Label.FontName = fontName; cb.Label.FontSize = fontSizeLab;
        xlim(ax,xWin); ylim(ax,[0.5 size(cbvRankMat_sorted,1)+0.5]);
        xticks(ax,xWin(1):5:xWin(2));
        xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab);
        ylabel(ax,'Ranked event number','FontName',fontName,'FontSize',fontSizeLab);
        title(ax,sprintf('%s raster ranked by whisking',cbvLabelLong), ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
        applyArialFont(ax,fontName,fontSizeAx);

        sgtitle(tlo,sprintf('%s | %s | All days | Ranked by whisking',animalLabel,stimTitle), ...
            'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

        stub = matlab.lang.makeValidName(sprintf('%s_%s_AllDays_RankedByWhisking_%s_%s_Raster', ...
            animalLabel,stimName,signalLabelShort,cbvLabelShort));

        print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
        print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
        savefig(figH,fullfile(saveDir,[stub '.fig']));
    end
end

%% =================== SPEARMAN CORRELATION: WHOLE FILE ==================

% -------- Mean features --------
[signalMean, cbvMean, meanStats] = calculateSignalCBVSpearmanFeatures( ...
    signalAll, CBV_all, tVec, featureWin_signal_mean, featureWin_CBV_mean, 'mean');

% -------- AUC features --------
[signalAUC, cbvAUC, aucStats] = calculateSignalCBVSpearmanFeatures( ...
    signalAll, CBV_all, tVec, featureWin_signal_auc, featureWin_CBV_auc, 'auc');

%% ========== WHISKING VS SIGNAL/CBV SPEARMAN: WHOLE FILE ================

if makeWhiskSignalCBVCorrelationFigure

    % -------------------------------------------------------------
    % Calculate detected whisking from thresholded whisking raster
    % BW = trials x time logical matrix
    % meanWhisk = number of detected whisking bins surviving threshold
    % -------------------------------------------------------------
    [BW_whiskCorr, tBW_whiskCorr] = calculateWhiskerRasterFromEventData( ...
        whiskNode.data, whiskIdxAll, Fs, eventTimeZeroSec, preWinWhisk, whiskThresh);

    if isempty(BW_whiskCorr)
        warning('No detected whisking data found. Skipping whisking correlation figure.');
    else

        % Align trial counts
        nTrialsW = min([size(BW_whiskCorr,1), size(signalAll,1), size(CBV_all,1)]);

        BW_whiskCorr = BW_whiskCorr(1:nTrialsW,:);
        signalForCorr = signalAll(1:nTrialsW,:);
        cbvForCorr    = CBV_all(1:nTrialsW,:);

        % -------------------------------------------------------------
        % Whisking feature = count of threshold-surviving bins
        % -------------------------------------------------------------
        whiskWinIdx = tBW_whiskCorr >= featureWin_whisk_mean(1) & ...
                      tBW_whiskCorr <= featureWin_whisk_mean(2);

        if ~any(whiskWinIdx)
            error('featureWin_whisk_mean does not overlap the whisking time vector.');
        end

        meanWhisk = sum(BW_whiskCorr(:,whiskWinIdx),2,'omitnan');

        % Optional alternative:
        % fraction of bins detected instead of count
        % meanWhisk = mean(BW_whiskCorr(:,whiskWinIdx),2,'omitnan');

        % -------------------------------------------------------------
        % Signal and CBV mean features
        % -------------------------------------------------------------
        signalMeanForWhisk = calculateTrialWindowFeature( ...
            signalForCorr, tVec, featureWin_whiskSignal, 'mean');

        cbvMeanForWhisk = calculateTrialWindowFeature( ...
            cbvForCorr, tVec, featureWin_whiskCBV, 'mean');

        % -------------------------------------------------------------
        % Spearman: detected whisking bins vs signal
        % -------------------------------------------------------------
        [whiskSignalStats, whiskMean_signal, signalMeanForWhisk] = ...
            calculateSpearmanPairStats(meanWhisk, signalMeanForWhisk);

        % -------------------------------------------------------------
        % Spearman: detected whisking bins vs CBV
        % -------------------------------------------------------------
        [whiskCBVStats, whiskMean_cbv, cbvMeanForWhisk] = ...
            calculateSpearmanPairStats(meanWhisk, cbvMeanForWhisk);

        % -------------------------------------------------------------
        % Plot
        % -------------------------------------------------------------
        figH = figure('Color','w','Position',[100 100 850 900]);
        tlo = tiledlayout(figH,2,1,'TileSpacing','compact','Padding','compact');

        % ================= Whisking vs signal =================
        ax = nexttile(tlo); hold(ax,'on');

        scatter(ax,whiskMean_signal,signalMeanForWhisk,65,'filled', ...
            'MarkerFaceColor',colSignal, ...
            'MarkerEdgeColor','none', ...
            'MarkerFaceAlpha',0.75, ...
            'HandleVisibility','off');

        plotLinearFitIfPossible(ax,whiskMean_signal,signalMeanForWhisk);

        xlabel(ax,sprintf('Detected whisking bins [%g to %g s]', ...
            featureWin_whisk_mean(1),featureWin_whisk_mean(2)), ...
            'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

        ylabel(ax,sprintf('%s mean [%g to %g s]', ...
            signalLabelShort,featureWin_whiskSignal(1),featureWin_whiskSignal(2)), ...
            'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

        title(ax,sprintf('Detected whisking vs %s',signalLabelShort), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        plot(ax,nan,nan,'w','DisplayName',sprintf('n = %d trials\nr = %.3f\np = %.3g', ...
            whiskSignalStats.nTrials,whiskSignalStats.r,whiskSignalStats.p));

        legend(ax,'Location','northwest','Box','off', ...
            'FontName',fontName,'FontSize',fontSizeAx);

        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
        applyArialFont(ax,fontName,fontSizeAx);

        % ================= Whisking vs CBV =================
        ax = nexttile(tlo); hold(ax,'on');

        scatter(ax,whiskMean_cbv,cbvMeanForWhisk,65,'filled', ...
            'MarkerFaceColor',colCBV, ...
            'MarkerEdgeColor','none', ...
            'MarkerFaceAlpha',0.75, ...
            'HandleVisibility','off');

        plotLinearFitIfPossible(ax,whiskMean_cbv,cbvMeanForWhisk);

        xlabel(ax,sprintf('Detected whisking bins [%g to %g s]', ...
            featureWin_whisk_mean(1),featureWin_whisk_mean(2)), ...
            'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

        ylabel(ax,sprintf('%s mean [%g to %g s]', ...
            cbvLabelShort,featureWin_whiskCBV(1),featureWin_whiskCBV(2)), ...
            'FontName',fontName,'FontSize',fontSizeLab,'FontWeight','bold');

        title(ax,sprintf('Detected whisking vs %s',cbvLabelShort), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        plot(ax,nan,nan,'w','DisplayName',sprintf('n = %d trials\nr = %.3f\np = %.3g', ...
            whiskCBVStats.nTrials,whiskCBVStats.r,whiskCBVStats.p));

        legend(ax,'Location','northwest','Box','off', ...
            'FontName',fontName,'FontSize',fontSizeAx);

        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
        applyArialFont(ax,fontName,fontSizeAx);

        sgtitle(tlo,sprintf('%s | %s | Detected whisking correlations | All days', ...
            animalLabel,stimTitle), ...
            'FontName',fontName,'FontSize',fontSizeSG,'FontWeight','bold');

        stub = matlab.lang.makeValidName(sprintf('%s_%s_AllDays_DetectedWhisking_vs_%s_%s_Spearman', ...
            animalLabel,stimName,signalLabelShort,cbvLabelShort));

        print(figH,fullfile(saveDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
        print(figH,fullfile(saveDir,[stub '.png']),'-dpng','-r300');
        savefig(figH,fullfile(saveDir,[stub '.fig']));
    end
end
%% ========== CROSS-CORRELATION FULL FILE + SPEARMAN PLOT ================

% Cross-correlation settings
xcorrWin = xWin;          % time window used for cross-correlation
maxLagSec = 10;            % max lag shown/tested, in seconds
xcorrPeakMode = 'max';    % 'min' for NE-CBV; use 'max' for ACh/CaMK-CBV

% Broad cross-correlation peaks can make the peak lag unstable.
% This option removes a slow/broad trend ONLY for peak detection.
% The plotted cross-correlation mean ± SEM remains the regular xcorr curve.
xcorrUseSharpenedPeak = false; % keep false; detection uses light smoothing only
xcorrBroadTrendSec = 1.0;        % kept only for function-call compatibility

% ================= Extract FULL-FILE data for cross-correlation ==========
signalIdxXcorr = getStimTrialIdxFromEventData(signalNode, stimName, 'all');
cbvIdxXcorr    = getStimTrialIdxFromEventData(cbvNode,    stimName, 'all');

[signalXcorr, tSignalXcorr] = extractTrialMatrixFromEventData( ...
    signalNode.data, signalIdxXcorr, Fs, eventTimeZeroSec);
signalXcorr = baselineCorrectTrialMatrix(signalXcorr, tSignalXcorr, baselineWinRaw);

[CBV_xcorr, tCBVXcorr] = extractTrialMatrixFromEventData( ...
    cbvNode.data, cbvIdxXcorr, Fs, eventTimeZeroSec);
CBV_xcorr = baselineCorrectTrialMatrix(CBV_xcorr, tCBVXcorr, baselineWinRaw);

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

    [peakIdx, xcPeakDetectTrace] = detectSharperXcorrPeak( ...
        xcMean, lagSec, Fs, xcorrPeakMode, xcorrUseSharpenedPeak, xcorrBroadTrendSec);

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

    if xcorrUseSharpenedPeak && exist('xcPeakDetectTrace','var') && numel(xcPeakDetectTrace) == numel(lagSec)
        plot(ax,lagSec,xcPeakDetectTrace, ...
            'Color',[0.35 0.35 0.35], ...
            'LineWidth',1.25, ...
            'LineStyle','--', ...
            'HandleVisibility','off');
    end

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
    whiskSingle = baselineCorrectTrialMatrix(whiskSingle, tWhiskSingle, baselineWinRaw);

    [signalSingle, tSignalSingle] = extractTrialMatrixFromEventData( ...
        signalNode.data, signalIdxSingle, Fs, eventTimeZeroSec);
    signalSingle = baselineCorrectTrialMatrix(signalSingle, tSignalSingle, baselineWinRaw);

    [CBV_single, tCBVSingle] = extractTrialMatrixFromEventData( ...
        cbvNode.data, cbvIdxSingle, Fs, eventTimeZeroSec);
    CBV_single = baselineCorrectTrialMatrix(CBV_single, tCBVSingle, baselineWinRaw);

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
        % legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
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
        ylim(ax,[0.5 size(BW_all,1)+0.5]);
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
    % legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
    box(ax,'off'); grid(ax,'off');
    axis square
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 2, Col 2: signal raster =======================
    ax = nexttile(tlo,4); hold(ax,'on');

    keepT = tVec >= xWin(1) & tVec <= xWin(2);

    imagesc(ax,tVec(keepT),[1 size(signalAll,1)],signalAll(:,keepT));
    set(ax,'YDir','normal');
    clim(ax,signalCLim);
    colormap(ax,cmapSignal);
    cb = colorbar(ax);
    cb.Label.String = signalLabelShort;
    cb.Label.FontName = fontName;
    cb.Label.FontSize = fontSizeLab;

    % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');
    xlim(ax,xWin);
    ylim(ax,[0.5 size(signalAll,1)+0.5]);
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
    % legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeAx);
    box(ax,'off'); grid(ax,'off');
    axis square
    applyArialFont(ax,fontName,fontSizeAx);

    % ================= Row 3, Col 2: CBV raster ==========================
    ax = nexttile(tlo,6); hold(ax,'on');

    imagesc(ax,tVec(keepT),[1 size(CBV_all,1)],CBV_all(:,keepT));
    set(ax,'YDir','normal');
    clim(ax,cbvCLim);
    colormap(ax,cmapCBV);
    cb = colorbar(ax);
    cb.Label.String = cbvLabelShort;
    cb.Label.FontName = fontName;
    cb.Label.FontSize = fontSizeLab;

    % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');
    xlim(ax,xWin);
    ylim(ax,[0.5 size(CBV_all,1)+0.5]);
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
    whiskSingle = baselineCorrectTrialMatrix(whiskSingle, tWhiskSingle, baselineWinRaw);

    [signalSingle, tSignalSingle] = extractTrialMatrixFromEventData( ...
        signalNode.data, signalIdxSingle, Fs, eventTimeZeroSec);
    signalSingle = baselineCorrectTrialMatrix(signalSingle, tSignalSingle, baselineWinRaw);

    [CBV_single, tCBVSingle] = extractTrialMatrixFromEventData( ...
        cbvNode.data, cbvIdxSingle, Fs, eventTimeZeroSec);
    CBV_single = baselineCorrectTrialMatrix(CBV_single, tCBVSingle, baselineWinRaw);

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
        ylim(ax,[0.5 size(BW_single,1)+0.5]);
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
        colormap(ax,cmapSignal);
        cb = colorbar(ax);
        cb.Label.String = signalLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[0.5 size(signalSingle,1)+0.5]);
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
        colormap(ax,cmapCBV);
        cb = colorbar(ax);
        cb.Label.String = cbvLabelShort;
        cb.Label.FontName = fontName;
        cb.Label.FontSize = fontSizeLab;

        % xline(ax,0,'w','LineWidth',1,'HandleVisibility','off');

        xlim(ax,xWin);
        ylim(ax,[0.5 size(CBV_single,1)+0.5]);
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

if exist('meanWhisk','var')
    Spearman_Signal_CBV_EventData.whisk.featureMode = 'detected_thresholded_bins';
    Spearman_Signal_CBV_EventData.whisk.featureWin_whisk = featureWin_whisk_mean;
    Spearman_Signal_CBV_EventData.whisk.featureWin_signal = featureWin_whiskSignal;
    Spearman_Signal_CBV_EventData.whisk.featureWin_CBV = featureWin_whiskCBV;
    Spearman_Signal_CBV_EventData.whisk.whiskThresh = whiskThresh;
    Spearman_Signal_CBV_EventData.whisk.preWinWhisk = preWinWhisk;

    Spearman_Signal_CBV_EventData.whisk.meanWhisk_allTrials = meanWhisk;

    Spearman_Signal_CBV_EventData.whisk.meanWhisking_signalValid = whiskMean_signal;
    Spearman_Signal_CBV_EventData.whisk.meanSignal = signalMeanForWhisk;
    Spearman_Signal_CBV_EventData.whisk.signalStats = whiskSignalStats;

    Spearman_Signal_CBV_EventData.whisk.meanWhisking_cbvValid = whiskMean_cbv;
    Spearman_Signal_CBV_EventData.whisk.meanCBV = cbvMeanForWhisk;
    Spearman_Signal_CBV_EventData.whisk.cbvStats = whiskCBVStats;
end

if exist('rankOrder','var')
    Spearman_Signal_CBV_EventData.rankedRaster.rankWhiskWin = rankWhiskWin;
    Spearman_Signal_CBV_EventData.rankedRaster.rankDirection = rankDirection;
    Spearman_Signal_CBV_EventData.rankedRaster.rankOrder = rankOrder;
    Spearman_Signal_CBV_EventData.rankedRaster.whiskRankAmount = whiskRankAmount;
end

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

function Xbc = baselineCorrectTrialMatrix(X, t, baselineWin)
% Subtracts each trial's mean pre-event baseline from the full trial.

Xbc = X;

if isempty(X) || isempty(t)
    return
end

nSamp = min(size(Xbc,2),numel(t));
Xbc = Xbc(:,1:nSamp);
t = t(1:nSamp);

baseIdx = t >= baselineWin(1) & t <= baselineWin(2);

if ~any(baseIdx)
    error('baselineWin [%g %g] does not overlap the event time vector.',baselineWin(1),baselineWin(2));
end

baseVal = mean(Xbc(:,baseIdx),2,'omitnan');
Xbc = Xbc - baseVal;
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

function whiskFeat = calculateWhiskingMeanFeature(whiskMat, tVec, win, Fs)
% Calculates trial-wise mean whisking as mean absolute frame-to-frame movement.

whiskFeat = [];

if isempty(whiskMat) || isempty(tVec)
    return
end

nSamp = min(size(whiskMat,2),numel(tVec));
whiskMat = whiskMat(:,1:nSamp);
tVec = tVec(1:nSamp);

mask = tVec >= win(1) & tVec <= win(2);

if ~any(mask)
    error('Whisking feature window does not overlap the time vector.');
end

dWhisk = [zeros(size(whiskMat,1),1), abs(diff(whiskMat,1,2))] .* Fs;
whiskFeat = mean(dWhisk(:,mask),2,'omitnan');
end

function feat = calculateTrialWindowFeature(X, tVec, win, featureMode)
% Calculates trial-wise window features.

feat = [];

if isempty(X) || isempty(tVec)
    return
end

nSamp = min(size(X,2),numel(tVec));
X = X(:,1:nSamp);
tVec = tVec(1:nSamp);

mask = tVec >= win(1) & tVec <= win(2);

if ~any(mask)
    error('Feature window does not overlap the time vector.');
end

switch lower(char(featureMode))
    case 'mean'
        feat = mean(X(:,mask),2,'omitnan');
    case 'auc'
        feat = trapz(tVec(mask),X(:,mask),2);
    otherwise
        error('Unknown featureMode: %s',featureMode);
end
end

function [stats, xGood, yGood] = calculateSpearmanPairStats(x, y)
% Keeps complete rows and calculates Spearman correlation.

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

function plotLinearFitIfPossible(ax,x,y)
% Adds a simple visual linear fit line to scatter plots.

good = isfinite(x) & isfinite(y);

if nnz(good) >= 2 && range(x(good)) > 0
    pFit = polyfit(x(good),y(good),1);
    xx = linspace(min(x(good)),max(x(good)),100);
    yy = polyval(pFit,xx);
    plot(ax,xx,yy,'k','LineWidth',2,'HandleVisibility','off');
end
end

function [peakIdx, detectTrace] = detectSharperXcorrPeak(xcMean, lagSec, Fs, peakMode, useSharpenedPeak, broadTrendSec)
% Simple robust xcorr peak detection.
% Uses light smoothing for detection only.
% Does not detrend or sharpen.
%
% IMPORTANT:
%   Use peakMode = 'min' for NE-CBV if NE increase is associated with CBV drop.
%   Use peakMode = 'max' for ACh/CaMK-CBV if both increase together.
%
% Positive lag means CBV leads signal because the main code uses:
%   xcorr(signal, CBV)

% Inputs kept for compatibility with older calls.
% useSharpenedPeak and broadTrendSec are intentionally not used.

if isempty(xcMean) || isempty(lagSec)
    peakIdx = 1;
    detectTrace = xcMean;
    return
end

xcMean = xcMean(:)';
lagSec = lagSec(:)';

% Detection settings
searchWinSec = [-5 5];   % only search near zero lag
smoothWinSec = 0.30;         % light smoothing for detection only

% Smooth the xcorr curve for detection only
smoothWin = max(3, round(smoothWinSec * Fs));
if mod(smoothWin,2) == 0
    smoothWin = smoothWin + 1;
end

detectTrace = movmean(xcMean, smoothWin, 'omitnan');

% Restrict peak detection to the central lag window
valid = isfinite(detectTrace) & isfinite(lagSec) & ...
        lagSec >= searchWinSec(1) & lagSec <= searchWinSec(2);

if ~any(valid)
    valid = isfinite(detectTrace) & isfinite(lagSec);
end

if ~any(valid)
    peakIdx = 1;
    return
end

score = detectTrace;
score(~valid) = NaN;

switch lower(char(peakMode))
    case 'max'
        [~,peakIdx] = max(score);

    case 'min'
        [~,peakIdx] = min(score);

    case 'absmax'
        error('Do not use absmax here. Use xcorrPeakMode = ''min'' or ''max''.');

    otherwise
        error('Unknown xcorrPeakMode: %s',peakMode);
end
end

function applyArialFont(ax,fontName,fontSizeAx)
set(ax,'FontName',fontName, ...
    'FontSize',fontSizeAx, ...
    'TickDir','out', ...
    'LineWidth',1);

ax.XAxis.TickLabelRotation = 0;
end
function cmap = makeSignalColormap(posColor, climVals, n)
% makeSignalColormap
%
% Creates an asymmetric diverging colormap where:
%
%   climVals(1)  -> gray / blue-gray
%   0            -> white
%   climVals(2)  -> user-provided positive color
%
% This allows zero to remain white even when CLim is asymmetric.
%
% Example:
%   signalCLim = [-1 4];
%   cmapSignal = makeSignalColormap([0 0.4470 0.7410], signalCLim);
%   imagesc(data)
%   clim(signalCLim)
%   colormap(cmapSignal)

if nargin < 3 || isempty(n)
    n = 256;
end

if nargin < 2 || isempty(climVals)
    error('You must provide climVals, e.g. [-1 4], so zero can be locked to white.');
end

cMin = climVals(1);
cMax = climVals(2);

if cMin >= cMax
    error('climVals must be [min max].');
end

if cMin >= 0 || cMax <= 0
    error('climVals must span zero, e.g. [-1 4].');
end

% ------------------------------------------------------------------------
% Colors
% ------------------------------------------------------------------------
negColor  = [0.45 0.45 0.45];   % gray for negative values
zeroColor = [1 1 1];            % white at zero

% Optional darker blue-gray:
% negColor = [0.20 0.25 0.35];

negColor = negColor(:)';
posColor = posColor(:)';

% ------------------------------------------------------------------------
% Find where zero sits inside the asymmetric color range
%
% Example:
%   climVals = [-1 4]
%   zeroFrac = (0 - -1) / (4 - -1) = 0.2
%   Therefore, white should be 20% into the colormap, not 50%.
% ------------------------------------------------------------------------
zeroFrac = (0 - cMin) / (cMax - cMin);

zeroIdx = round(1 + zeroFrac * (n - 1));
zeroIdx = max(2, min(n-1, zeroIdx));

nNeg = zeroIdx - 1;
nPos = n - zeroIdx;

% ------------------------------------------------------------------------
% Negative side: negColor -> white
% ------------------------------------------------------------------------
negMap = [ ...
    linspace(negColor(1), zeroColor(1), nNeg)', ...
    linspace(negColor(2), zeroColor(2), nNeg)', ...
    linspace(negColor(3), zeroColor(3), nNeg)' ];

% ------------------------------------------------------------------------
% Positive side: white -> posColor
% ------------------------------------------------------------------------
posMap = [ ...
    linspace(zeroColor(1), posColor(1), nPos)', ...
    linspace(zeroColor(2), posColor(2), nPos)', ...
    linspace(zeroColor(3), posColor(3), nPos)' ];

% Final colormap
cmap = [negMap; zeroColor; posMap];

% Make sure output length is exactly n
if size(cmap,1) > n
    cmap = cmap(1:n,:);
elseif size(cmap,1) < n
    cmap = [cmap; repmat(posColor, n-size(cmap,1), 1)];
end

end