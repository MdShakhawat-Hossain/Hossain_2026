%% ========================================================================
% Batch EventData NE/ACh cross-correlation + Spearman analysis
%
% Parent folder:
%   D:\NEACh
%
% Expected file structure:
%   D:\NEACh\AnimalID\CombinedImaging\AnimalID_EventData.mat
%
% For each animal and signal type:
%   NE:
%       EventData.GFP.P_NE.stim
%       EventData.CBV.P_NE.stim
%
%   ACh:
%       EventData.GFP.P_ACh.stim
%       EventData.CBV.P_ACh.stim
%
%   Whisking:
%       EventData.whiskerAngle.stim
%
% Saves in each animal CombinedImaging folder:
%   1) Per-animal .mat results
%   2) Per-animal .csv table
%   3) Per-animal cross-correlation + Spearman figure
%
% Saves in parent folder:
%   1) Batch summary .mat
%   2) Batch summary .csv
%   3) Batch stats .csv
%   4) Population 2x3 figure:
%        Row 1 = NE
%        Row 2 = ACh
%        Col 1 = cross-correlation peak
%        Col 2 = lag at peak
%        Col 3 = Spearman r
%
% Optional:
%   Saves a separate whisking-evoked Spearman 2x2 summary figure if enabled.
%
% Notes:
%   - EventData matrices are assumed to be time x trials.
%   - This script converts them to trials x time internally.
%   - Cross-correlation is trial-by-trial, then averaged across trials.
%   - xcorr(signal, CBV): positive lag means CBV leads signal.
% ========================================================================

clc;
close all;

%% ========================== USER SETTINGS ==============================

cfg = struct();

% -------- Parent folder --------
cfg.parentFolder = 'D:\NEACh';

cfg.runMode = 'analyze';  
% 'analyze' = rerun each animal from EventData
% 'load'    = load saved per-animal results and only rerun population tables/figures
% -------- Animal list --------
% Add all animals here.
animalIDs = {'NEACh009','NEACh010', 'NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'} ;

% -------- Stimulation names --------
% Use one stim for each signal, matching your old single-animal scripts.
% NE code used LPadSol; ACh code used RPadSol.
cfg.NE.stimName  = 'LPadSol';
cfg.ACh.stimName = 'RPadSol';

% -------- Sampling / event timing --------
cfg.Fs = 30;
cfg.eventTimeZeroSec = 15;     % 30 s event window, stim at 15 s

% -------- Analysis windows --------
cfg.xWin = [-5 10];            % window used for xcorr and plotting
cfg.maxLagSec = 10;

% Baseline correction before filtering/features
cfg.baselineWinRaw = [-3 -1];

% Spearman feature windows
cfg.NE.featureWin_signal_mean = [2 3];
cfg.NE.featureWin_CBV_mean    = [3 4];   % from your NE code

cfg.ACh.featureWin_signal_mean = [0.2 1.2];
cfg.ACh.featureWin_CBV_mean    = [0.7 1.7];  % from your ACh code

cfg.NE.featureWin_signal_auc = [2.4 4.4];
cfg.NE.featureWin_CBV_auc    = [4.4 6.4];

cfg.ACh.featureWin_signal_auc = [2.4 4.4];
cfg.ACh.featureWin_CBV_auc    = [4.4 6.4];

% Which Spearman r should appear in the main 2x3 population figure?
% Options: 'mean' or 'auc'
cfg.spearmanFeatureForSummary = 'mean';

% -------- Whisking detection and whisking-evoked Spearman --------
cfg.preWinWhisk = [-5 -1];
cfg.whiskThresh = 2;

cfg.featureWin_whisk_mean  = [0 1];      % detected whisking bins
cfg.featureWin_whiskSignal = [0.2 1.2];  % signal response window
cfg.featureWin_whiskCBV    = [0.4 1.4];  % CBV response window

% Save whisking-evoked stats per animal either way.
% Plot separate population figure only if true.
cfg.makeWhiskSummaryFigure = false;

% -------- Filtering --------
cfg.filterMode = 'lowpass';    % 'none' | 'lowpass' | 'median'
cfg.lowpassCutoffHz = 1;
cfg.lowpassOrder = 3;
cfg.medianWinSec = 0.5;

% -------- Cross-correlation peak direction --------
% For NE-CBV, the biologically expected relationship is often negative,
% so this uses the most negative correlation.
% For ACh-CBV, this uses the maximum positive correlation.
cfg.NE.xcorrPeakMode  = 'min';     % 'max' | 'min' | 'maxabs'
cfg.ACh.xcorrPeakMode = 'max';     % 'max' | 'min' | 'maxabs'

% -------- Cross-correlation lag settings --------
cfg.maxLagSec = 10;   % full xcorr range calculated/plotted

% Search window for peak detection only
% xcorr(signal, CBV): positive lag means CBV leads signal
cfg.NE.xcorrSearchLagWin  = [-3 0];
cfg.ACh.xcorrSearchLagWin = [-3 0];

% -------- Colors --------
cfg.colors.NE  = [0.4660 0.6740 0.1880];
cfg.colors.ACh = [0 0.4470 0.7410];
cfg.colors.CBV = [255 0 60]/255;

% -------- Plot styling --------
cfg.fontName = 'Arial';
cfg.fontSizeAx = 14;
cfg.fontSizeLab = 16;
cfg.fontSizeTitle = 18;
cfg.fontSizeSG = 20;
cfg.meanLW = 3;

% -------- Saving --------
cfg.savePNG = true;
cfg.savePDF = true;
cfg.saveFIG = true;

%% ========================== RUN OR LOAD BATCH ===========================

allRows = table();
allPerAnimal = struct();

switch lower(cfg.runMode)

    case 'analyze'
        % ================================================================
        % Full analysis mode:
        % Load EventData for each animal, run NE/ACh analysis, save results
        % ================================================================
        for aa = 1:numel(animalIDs)

            animalID = animalIDs{aa};

            combinedDir = fullfile(cfg.parentFolder, animalID, 'CombinedImaging');
            eventFile = fullfile(combinedDir, [animalID '_EventData.mat']);

            fprintf('\n============================================================\n');
            fprintf('Animal %d/%d: %s\n', aa, numel(animalIDs), animalID);
            fprintf('Loading: %s\n', eventFile);

            if ~exist(eventFile, 'file')
                warning('Missing EventData file: %s. Skipping animal.', eventFile);
                continue
            end

            S = load(eventFile, 'EventData');

            if ~isfield(S, 'EventData')
                warning('File does not contain EventData: %s. Skipping animal.', eventFile);
                continue
            end

            EventData = S.EventData;

            animalResults = struct();

            % ---------------- NE ----------------
            try
                animalResults.NE = runOneAnimalOneSignal(EventData, animalID, combinedDir, 'NE', cfg);
                allRows = [allRows; animalResults.NE.summaryRow]; %#ok<AGROW>
            catch ME
                warning('NE failed for %s: %s', animalID, ME.message);
            end

            % ---------------- ACh ----------------
            try
                animalResults.ACh = runOneAnimalOneSignal(EventData, animalID, combinedDir, 'ACh', cfg);
                allRows = [allRows; animalResults.ACh.summaryRow]; %#ok<AGROW>
            catch ME
                warning('ACh failed for %s: %s', animalID, ME.message);
            end

            allPerAnimal.(matlab.lang.makeValidName(animalID)) = animalResults;
        end


    case 'load'
        % ================================================================
        % Load-only mode:
        % Do NOT load EventData.
        % Do NOT rerun xcorr/Spearman analysis.
        % Only load saved per-animal result files and rebuild population
        % tables/statistics/figures.
        % ================================================================
        fprintf('\nLoading saved per-animal results only...\n');

        for aa = 1:numel(animalIDs)

            animalID = animalIDs{aa};
            combinedDir = fullfile(cfg.parentFolder, animalID, 'CombinedImaging');

            fprintf('\n============================================================\n');
            fprintf('Animal %d/%d: %s\n', aa, numel(animalIDs), animalID);

            animalResults = struct();

            % ---------------- NE ----------------
            neStub = matlab.lang.makeValidName(sprintf('%s_%s_%s_Xcorr_Spearman_Results', ...
                animalID, 'NE', cfg.NE.stimName));

            neFile = fullfile(combinedDir, [neStub '.mat']);

            if exist(neFile, 'file')
                S = load(neFile, 'out');
                animalResults.NE = S.out;
                allRows = [allRows; S.out.summaryRow]; %#ok<AGROW>
                fprintf('Loaded NE: %s\n', neFile);
            else
                warning('Missing saved NE result: %s', neFile);
            end

            % ---------------- ACh ----------------
            achStub = matlab.lang.makeValidName(sprintf('%s_%s_%s_Xcorr_Spearman_Results', ...
                animalID, 'ACh', cfg.ACh.stimName));

            achFile = fullfile(combinedDir, [achStub '.mat']);

            if exist(achFile, 'file')
                S = load(achFile, 'out');
                animalResults.ACh = S.out;
                allRows = [allRows; S.out.summaryRow]; %#ok<AGROW>
                fprintf('Loaded ACh: %s\n', achFile);
            else
                warning('Missing saved ACh result: %s', achFile);
            end

            allPerAnimal.(matlab.lang.makeValidName(animalID)) = animalResults;
        end

    otherwise
        error('Unknown cfg.runMode: %s. Use ''analyze'' or ''load''.', cfg.runMode);
end
%% ===================== SAVE BATCH SUMMARY TABLES =======================

if isempty(allRows)
    error('No valid animal/signal results were generated.');
end

summaryCSV = fullfile(cfg.parentFolder, 'Batch_NE_ACh_Xcorr_Spearman_Summary.csv');
writetable(allRows, summaryCSV);

summaryMAT = fullfile(cfg.parentFolder, 'Batch_NE_ACh_Xcorr_Spearman_Summary.mat');
save(summaryMAT, 'allRows', 'allPerAnimal', 'cfg', 'animalIDs');

fprintf('\nSaved batch summary:\n%s\n%s\n', summaryCSV, summaryMAT);

%% ===================== POPULATION STATS ================================

statsTable = makePopulationStatsTable(allRows);
statsCSV = fullfile(cfg.parentFolder, 'Batch_NE_ACh_Xcorr_Spearman_Stats.csv');
writetable(statsTable, statsCSV);

fprintf('Saved batch stats:\n%s\n', statsCSV);

%% ===================== POPULATION MAIN FIGURE ==========================

figH = plotPopulationMain2x3(allRows, statsTable, cfg);

stub = 'Batch_NE_ACh_Xcorr_Spearman_2x3';
saveFigureStandard(figH, cfg.parentFolder, stub, cfg);

%% ===================== OPTIONAL WHISKING SUMMARY FIGURE ================

if cfg.makeWhiskSummaryFigure
    figW = plotPopulationWhiskSummary(allRows, cfg);
    stub = 'Batch_NE_ACh_WhiskingEvoked_Spearman';
    saveFigureStandard(figW, cfg.parentFolder, stub, cfg);
end

fprintf('\nDone.\n');
fprintf('Parent outputs saved in:\n%s\n', cfg.parentFolder);


%% ========================================================================
%                              MAIN WORKER
% ========================================================================

function out = runOneAnimalOneSignal(EventData, animalID, saveDir, signalName, cfg)

fprintf('Running %s for %s...\n', signalName, animalID);

switch signalName
    case 'NE'
        signalPath = {'GFP','P_NE','stim'};
        cbvPath    = {'CBV','P_NE','stim'};
        stimName   = cfg.NE.stimName;
        colSignal  = cfg.colors.NE;
        xcorrPeakMode = cfg.NE.xcorrPeakMode;
        xcorrSearchLagWin = cfg.NE.xcorrSearchLagWin;

        featureWin_signal_mean = cfg.NE.featureWin_signal_mean;
        featureWin_CBV_mean    = cfg.NE.featureWin_CBV_mean;
        featureWin_signal_auc  = cfg.NE.featureWin_signal_auc;
        featureWin_CBV_auc     = cfg.NE.featureWin_CBV_auc;

    case 'ACh'
        signalPath = {'GFP','P_ACh','stim'};
        cbvPath    = {'CBV','P_ACh','stim'};
        stimName   = cfg.ACh.stimName;
        colSignal  = cfg.colors.ACh;
        xcorrPeakMode = cfg.ACh.xcorrPeakMode;
        xcorrSearchLagWin = cfg.ACh.xcorrSearchLagWin;

        featureWin_signal_mean = cfg.ACh.featureWin_signal_mean;
        featureWin_CBV_mean    = cfg.ACh.featureWin_CBV_mean;
        featureWin_signal_auc  = cfg.ACh.featureWin_signal_auc;
        featureWin_CBV_auc     = cfg.ACh.featureWin_CBV_auc;

    otherwise
        error('Unknown signalName: %s', signalName);
end

whiskPath = {'whiskerAngle','stim'};

assertEventDataPath(EventData, signalPath);
assertEventDataPath(EventData, cbvPath);
assertEventDataPath(EventData, whiskPath);

signalNode = getEventDataNode(EventData, signalPath);
cbvNode    = getEventDataNode(EventData, cbvPath);
whiskNode  = getEventDataNode(EventData, whiskPath);

% -------- Trial indices --------
signalIdxAll = getStimTrialIdxFromEventData(signalNode, stimName, 'all');
cbvIdxAll    = getStimTrialIdxFromEventData(cbvNode,    stimName, 'all');
whiskIdxAll  = getStimTrialIdxFromEventData(whiskNode,  stimName, 'all');

% -------- Extract signal and CBV --------
[signalAll, tSignal] = extractTrialMatrixFromEventData( ...
    signalNode.data, signalIdxAll, cfg.Fs, cfg.eventTimeZeroSec);
signalAll = baselineCorrectTrialMatrix(signalAll, tSignal, cfg.baselineWinRaw);

[CBV_all, tCBV] = extractTrialMatrixFromEventData( ...
    cbvNode.data, cbvIdxAll, cfg.Fs, cfg.eventTimeZeroSec);
CBV_all = baselineCorrectTrialMatrix(CBV_all, tCBV, cfg.baselineWinRaw);

% Align signal and CBV
nTrials = min(size(signalAll,1), size(CBV_all,1));
nSamp   = min(size(signalAll,2), size(CBV_all,2));

if nTrials < 3 || nSamp < 3
    error('Not enough trials/samples for %s %s.', animalID, signalName);
end

signalAll = signalAll(1:nTrials, 1:nSamp);
CBV_all   = CBV_all(1:nTrials, 1:nSamp);
tVec      = tSignal(1:nSamp);

% Filter
signalAll = filterTrialMatrixStandalone(signalAll, cfg.Fs, cfg.filterMode, ...
    cfg.lowpassCutoffHz, cfg.lowpassOrder, cfg.medianWinSec);

CBV_all = filterTrialMatrixStandalone(CBV_all, cfg.Fs, cfg.filterMode, ...
    cfg.lowpassCutoffHz, cfg.lowpassOrder, cfg.medianWinSec);

% -------- Cross-correlation --------
xcorrOut = calculateTrialwiseXcorr(signalAll, CBV_all, tVec, cfg.xWin, ...
    cfg.maxLagSec, cfg.Fs, xcorrPeakMode, xcorrSearchLagWin);

% -------- Spearman signal vs CBV --------
[signalMean, cbvMean, meanStats] = calculateSignalCBVSpearmanFeatures( ...
    signalAll, CBV_all, tVec, featureWin_signal_mean, featureWin_CBV_mean, 'mean');

[signalAUC, cbvAUC, aucStats] = calculateSignalCBVSpearmanFeatures( ...
    signalAll, CBV_all, tVec, featureWin_signal_auc, featureWin_CBV_auc, 'auc');

% -------- Whisking-evoked Spearman --------
whiskStats = calculateWhiskingEvokedSpearman( ...
    whiskNode, whiskIdxAll, signalAll, CBV_all, tVec, cfg);

% -------- Per-animal figure --------
figH = plotPerAnimalFigure( ...
    animalID, signalName, stimName, xcorrOut, ...
    signalMean, cbvMean, meanStats, ...
    signalAUC, cbvAUC, aucStats, ...
    colSignal, cfg.colors.CBV, cfg);

stubFig = matlab.lang.makeValidName(sprintf('%s_%s_%s_Xcorr_Spearman', ...
    animalID, signalName, stimName));

saveFigureStandard(figH, saveDir, stubFig, cfg);

% -------- Build output struct --------
out = struct();
out.animalID = animalID;
out.signalName = signalName;
out.stimName = stimName;
out.signalPath = signalPath;
out.cbvPath = cbvPath;
out.whiskPath = whiskPath;
out.nTrials = nTrials;
out.tVec = tVec;

out.xcorr = xcorrOut;

out.spearman.mean.signalFeature = signalMean;
out.spearman.mean.cbvFeature = cbvMean;
out.spearman.mean.stats = meanStats;
out.spearman.mean.featureWin_signal = featureWin_signal_mean;
out.spearman.mean.featureWin_CBV = featureWin_CBV_mean;

out.spearman.auc.signalFeature = signalAUC;
out.spearman.auc.cbvFeature = cbvAUC;
out.spearman.auc.stats = aucStats;
out.spearman.auc.featureWin_signal = featureWin_signal_auc;
out.spearman.auc.featureWin_CBV = featureWin_CBV_auc;

out.whisking = whiskStats;

% -------- Summary row --------
summaryRow = table();

summaryRow.AnimalID = string(animalID);
summaryRow.Signal = string(signalName);
summaryRow.StimName = string(stimName);
summaryRow.NTrials = nTrials;

summaryRow.XcorrPeakMode = string(xcorrPeakMode);
summaryRow.XcorrSearchLagStartSec = xcorrSearchLagWin(1);
summaryRow.XcorrSearchLagEndSec   = xcorrSearchLagWin(2);
summaryRow.XcorrPeakR = xcorrOut.peakR;
summaryRow.XcorrPeakLagSec = xcorrOut.peakLagSec;
summaryRow.XcorrNTrials = xcorrOut.nTrials;

summaryRow.SpearmanMean_R = meanStats.r;
summaryRow.SpearmanMean_P = meanStats.p;
summaryRow.SpearmanMean_NTrials = meanStats.nTrials;

summaryRow.SpearmanAUC_R = aucStats.r;
summaryRow.SpearmanAUC_P = aucStats.p;
summaryRow.SpearmanAUC_NTrials = aucStats.nTrials;

summaryRow.WhiskSignal_R = whiskStats.whiskSignal.r;
summaryRow.WhiskSignal_P = whiskStats.whiskSignal.p;
summaryRow.WhiskSignal_NTrials = whiskStats.whiskSignal.nTrials;

summaryRow.WhiskCBV_R = whiskStats.whiskCBV.r;
summaryRow.WhiskCBV_P = whiskStats.whiskCBV.p;
summaryRow.WhiskCBV_NTrials = whiskStats.whiskCBV.nTrials;

out.summaryRow = summaryRow;

% -------- Save per-animal results --------
stubResults = matlab.lang.makeValidName(sprintf('%s_%s_%s_Xcorr_Spearman_Results', ...
    animalID, signalName, stimName));

save(fullfile(saveDir, [stubResults '.mat']), 'out', 'cfg');
writetable(summaryRow, fullfile(saveDir, [stubResults '.csv']));

fprintf('Saved %s results for %s in %s\n', signalName, animalID, saveDir);

end


%% ========================================================================
%                              ANALYSIS HELPERS
% ========================================================================

function xcorrOut = calculateTrialwiseXcorr(signalAll, CBV_all, tVec, xcorrWin, ...
    maxLagSec, Fs, peakMode, searchLagWin)

if nargin < 8 || isempty(searchLagWin)
    searchLagWin = [-maxLagSec maxLagSec];
end

keepX = tVec >= xcorrWin(1) & tVec <= xcorrWin(2);

signalX = signalAll(:, keepX);
cbvX    = CBV_all(:, keepX);

maxLagSamples = round(maxLagSec * Fs);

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

    sigTrace = sigTrace - mean(sigTrace, 'omitnan');
    cbvTrace = cbvTrace - mean(cbvTrace, 'omitnan');

    if std(sigTrace, 0, 'omitnan') == 0 || std(cbvTrace, 0, 'omitnan') == 0
        continue
    end

    % xcorr(signal, CBV): positive lag means CBV leads signal.
    [xcThis, lagSamples] = xcorr(sigTrace, cbvTrace, maxLagSamples, 'coeff');

    if isempty(lagSec)
        lagSec = lagSamples ./ Fs;
    end

    xcTrial = [xcTrial; xcThis(:)']; %#ok<AGROW>
end

if isempty(xcTrial)
    error('No valid trials for cross-correlation.');
end

xcMean = mean(xcTrial, 1, 'omitnan');
xcSEM  = std(xcTrial, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(xcTrial),1));

% ---------------------------------------------------------------------
% Peak search is restricted to searchLagWin only.
% The full lag range is still stored/plotted.
% ---------------------------------------------------------------------
searchIdx = lagSec >= searchLagWin(1) & lagSec <= searchLagWin(2);

if ~any(searchIdx)
    error('xcorrSearchLagWin [%g %g] does not overlap calculated lag range [%g %g].', ...
        searchLagWin(1), searchLagWin(2), min(lagSec), max(lagSec));
end

xcSearch = xcMean(searchIdx);
lagSearch = lagSec(searchIdx);

switch lower(peakMode)
    case 'max'
        [peakR, peakIdxLocal] = max(xcSearch);

    case 'min'
        [peakR, peakIdxLocal] = min(xcSearch);

    case 'maxabs'
        [~, peakIdxLocal] = max(abs(xcSearch));
        peakR = xcSearch(peakIdxLocal);

    otherwise
        error('Unknown xcorr peakMode: %s', peakMode);
end

peakLagSec = lagSearch(peakIdxLocal);

xcorrOut = struct();
xcorrOut.lagSec = lagSec;
xcorrOut.xcTrial = xcTrial;
xcorrOut.xcMean = xcMean;
xcorrOut.xcSEM = xcSEM;

xcorrOut.peakMode = peakMode;
xcorrOut.searchLagWin = searchLagWin;
xcorrOut.peakR = peakR;
xcorrOut.peakLagSec = peakLagSec;
xcorrOut.nTrials = size(xcTrial,1);

end


function [signalFeature, cbvFeature, stats] = calculateSignalCBVSpearmanFeatures( ...
    signalAll, CBV_all, tVec, signalWin, cbvWin, featureMode)

signalFeature = calculateTrialWindowFeature(signalAll, tVec, signalWin, featureMode);
cbvFeature    = calculateTrialWindowFeature(CBV_all,   tVec, cbvWin,    featureMode);

[stats, signalFeature, cbvFeature] = calculateSpearmanPairStats(signalFeature, cbvFeature);

end


function feat = calculateTrialWindowFeature(X, tVec, win, featureMode)

feat = nan(size(X,1),1);

if isempty(X) || isempty(tVec)
    return
end

nSamp = min(size(X,2), numel(tVec));
X = X(:,1:nSamp);
tVec = tVec(1:nSamp);

idx = tVec >= win(1) & tVec <= win(2);

if ~any(idx)
    error('Window [%g %g] does not overlap time vector.', win(1), win(2));
end

switch lower(featureMode)
    case 'mean'
        feat = mean(X(:,idx), 2, 'omitnan');

    case 'auc'
        feat = trapz(tVec(idx), X(:,idx), 2);

    otherwise
        error('Unknown featureMode: %s', featureMode);
end

end


function [stats, xGood, yGood] = calculateSpearmanPairStats(x, y)

x = x(:);
y = y(:);

good = isfinite(x) & isfinite(y);

xGood = x(good);
yGood = y(good);

stats = struct();
stats.nTrials = numel(xGood);

if numel(xGood) < 3 || numel(unique(xGood)) < 2 || numel(unique(yGood)) < 2
    stats.r = NaN;
    stats.p = NaN;
    return
end

[stats.r, stats.p] = corr(xGood, yGood, 'Type', 'Spearman', 'Rows', 'complete');

end


function whiskStats = calculateWhiskingEvokedSpearman( ...
    whiskNode, whiskIdxAll, signalAll, CBV_all, tVec, cfg)

whiskStats = struct();

whiskStats.whiskSignal = emptyStats();
whiskStats.whiskCBV    = emptyStats();

try
    [BW_whiskCorr, tBW_whiskCorr] = calculateWhiskerRasterFromEventData( ...
        whiskNode.data, whiskIdxAll, cfg.Fs, cfg.eventTimeZeroSec, ...
        cfg.preWinWhisk, cfg.whiskThresh);

    if isempty(BW_whiskCorr)
        return
    end

    nTrialsW = min([size(BW_whiskCorr,1), size(signalAll,1), size(CBV_all,1)]);

    BW_whiskCorr = BW_whiskCorr(1:nTrialsW,:);
    signalForCorr = signalAll(1:nTrialsW,:);
    cbvForCorr    = CBV_all(1:nTrialsW,:);

    whiskWinIdx = tBW_whiskCorr >= cfg.featureWin_whisk_mean(1) & ...
                  tBW_whiskCorr <= cfg.featureWin_whisk_mean(2);

    if ~any(whiskWinIdx)
        return
    end

    % Whisking feature = count of detected whisking bins.
    detectedWhiskBins = sum(BW_whiskCorr(:,whiskWinIdx), 2, 'omitnan');

    signalMeanForWhisk = calculateTrialWindowFeature( ...
        signalForCorr, tVec, cfg.featureWin_whiskSignal, 'mean');

    cbvMeanForWhisk = calculateTrialWindowFeature( ...
        cbvForCorr, tVec, cfg.featureWin_whiskCBV, 'mean');

    [whiskSignalStats, whiskBins_signal, signalMeanForWhisk] = ...
        calculateSpearmanPairStats(detectedWhiskBins, signalMeanForWhisk);

    [whiskCBVStats, whiskBins_cbv, cbvMeanForWhisk] = ...
        calculateSpearmanPairStats(detectedWhiskBins, cbvMeanForWhisk);

    whiskStats.detectedWhiskBins = detectedWhiskBins;
    whiskStats.whiskSignal = whiskSignalStats;
    whiskStats.whiskCBV = whiskCBVStats;

    whiskStats.whiskBins_signal = whiskBins_signal;
    whiskStats.signalMeanForWhisk = signalMeanForWhisk;

    whiskStats.whiskBins_cbv = whiskBins_cbv;
    whiskStats.cbvMeanForWhisk = cbvMeanForWhisk;

catch ME
    warning('Whisking-evoked Spearman failed: %s', ME.message);
end

end


function s = emptyStats()
s = struct();
s.r = NaN;
s.p = NaN;
s.nTrials = 0;
end


%% ========================================================================
%                              EVENTDATA HELPERS
% ========================================================================

function assertEventDataPath(S, pathParts)

tmp = S;

for ii = 1:numel(pathParts)
    if ~isfield(tmp, pathParts{ii})
        error('Missing EventData path: %s', strjoin(pathParts, '.'));
    end
    tmp = tmp.(pathParts{ii});
end

if ~isfield(tmp, 'data')
    error('Missing .data field at EventData.%s', strjoin(pathParts, '.'));
end

end


function node = getEventDataNode(S, pathParts)

node = S;

for ii = 1:numel(pathParts)
    node = node.(pathParts{ii});
end

end


function trialIdx = getStimTrialIdxFromEventData(stimStruct, stimName, dayName)

if ~isfield(stimStruct, 'solenoidName')
    error('EventData stim structure is missing solenoidName.');
end

solNames = stimStruct.solenoidName;

if isstring(solNames)
    solNames = cellstr(solNames);
end

stimMask = strcmp(solNames, stimName);

if nargin < 3 || isempty(dayName) || strcmpi(dayName, 'all')
    dayMask = true(size(stimMask));
else
    if ~isfield(stimStruct, 'fileDates')
        error('EventData stim structure is missing fileDates, needed for day selection.');
    end

    fileDates = stimStruct.fileDates;

    if isstring(fileDates)
        fileDates = cellstr(fileDates);
    end

    dayMask = strcmp(fileDates, dayName);
end

trialIdx = find(stimMask & dayMask);

end


function [X, t] = extractTrialMatrixFromEventData(dataMat, trialIdx, Fs, eventTimeZeroSec)

X = [];
t = [];

if isempty(trialIdx)
    return
end

if isempty(dataMat) || ~isnumeric(dataMat)
    return
end

nTotalTrials = size(dataMat, 2);
trialIdx = trialIdx(trialIdx >= 1 & trialIdx <= nTotalTrials);

if isempty(trialIdx)
    return
end

X = dataMat(:, trialIdx)';  % trials x time

nT = size(X, 2);
t = (0:nT-1) / Fs - eventTimeZeroSec;

end


function Xbc = baselineCorrectTrialMatrix(X, t, baselineWin)

Xbc = X;

if isempty(X) || isempty(t)
    return
end

nSamp = min(size(Xbc,2), numel(t));
Xbc = Xbc(:,1:nSamp);
t = t(1:nSamp);

baseIdx = t >= baselineWin(1) & t <= baselineWin(2);

if ~any(baseIdx)
    error('baselineWin [%g %g] does not overlap time vector.', ...
        baselineWin(1), baselineWin(2));
end

baseVal = mean(Xbc(:,baseIdx), 2, 'omitnan');
Xbc = Xbc - baseVal;

end


function Xf = filterTrialMatrixStandalone(X, Fs, filterMode, lowpassCutoffHz, lowpassOrder, medianWinSec)

Xf = X;

if isempty(X)
    return
end

switch lower(filterMode)

    case 'none'
        return

    case 'lowpass'
        Wn = lowpassCutoffHz / (Fs/2);

        if Wn <= 0 || Wn >= 1
            error('Invalid lowpass cutoff %.3f Hz for Fs %.3f.', lowpassCutoffHz, Fs);
        end

        [b,a] = butter(lowpassOrder, Wn, 'low');

        for tt = 1:size(X,1)
            thisTrace = X(tt,:);

            if all(~isfinite(thisTrace))
                continue
            end

            thisTrace = fillmissing(thisTrace, 'linear', 'EndValues', 'nearest');
            Xf(tt,:) = filtfilt(b, a, thisTrace);
        end

    case 'median'
        winSamples = round(medianWinSec * Fs);

        if mod(winSamples,2) == 0
            winSamples = winSamples + 1;
        end

        winSamples = max(winSamples, 3);

        for tt = 1:size(X,1)
            Xf(tt,:) = medfilt1(X(tt,:), winSamples, [], 2, 'omitnan', 'truncate');
        end

    otherwise
        error('Unknown filterMode: %s', filterMode);
end

end


function [BW, t] = calculateWhiskerRasterFromEventData(dataMat, trialIdx, Fs, eventTimeZeroSec, preWin, thresh)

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

baseMean = mean(dWA(:,preIdx), 2, 'omitnan');
baseStd  = std(dWA(:,preIdx), 0, 2, 'omitnan');

baseStd(baseStd == 0 | isnan(baseStd)) = NaN;

moveZ = (dWA - baseMean) ./ baseStd;

BW = moveZ > thresh;
BW(isnan(BW)) = false;

end


%% ========================================================================
%                              PLOTTING HELPERS
% ========================================================================

function figH = plotPerAnimalFigure( ...
    animalID, signalName, stimName, xcorrOut, ...
    signalMean, cbvMean, meanStats, ...
    signalAUC, cbvAUC, aucStats, ...
    colSignal, colCBV, cfg)

figH = figure('Color','w','Position',[100 100 900 1150]);
tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

% ---------------- Cross-correlation ----------------
ax = nexttile(tlo);
hold(ax,'on');

x = xcorrOut.lagSec;
y = xcorrOut.xcMean;
e = xcorrOut.xcSEM;

fill(ax, [x fliplr(x)], [y-e fliplr(y+e)], colSignal, ...
    'FaceAlpha',0.20, 'EdgeColor','none', 'HandleVisibility','off');

plot(ax, x, y, 'Color', colSignal, 'LineWidth', cfg.meanLW);

xline(ax, 0, 'k-', 'LineWidth', 1, 'HandleVisibility','off');
plot(ax, xcorrOut.peakLagSec, xcorrOut.peakR, 'ko', ...
    'MarkerFaceColor','k', 'MarkerSize',7);

xlabel(ax, 'Lag (s)');
ylabel(ax, 'xcorr coeff');
title(ax, sprintf('%s-CBV xcorr | peak r = %.3f at %.3f s', ...
    signalName, xcorrOut.peakR, xcorrOut.peakLagSec));

box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax, cfg);

% ---------------- Spearman mean ----------------
ax = nexttile(tlo);
hold(ax,'on');

scatter(ax, signalMean, cbvMean, 70, 'filled', ...
    'MarkerFaceColor', colSignal, ...
    'MarkerEdgeColor','none', ...
    'MarkerFaceAlpha',0.75);

plotLinearFitIfPossible(ax, signalMean, cbvMean);

xlabel(ax, sprintf('%s mean feature', signalName));
ylabel(ax, 'CBV mean feature');
title(ax, sprintf('Mean Spearman: r = %.3f, p = %.3g, n = %d', ...
    meanStats.r, meanStats.p, meanStats.nTrials));

box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax, cfg);

% ---------------- Spearman AUC ----------------
ax = nexttile(tlo);
hold(ax,'on');

scatter(ax, signalAUC, cbvAUC, 70, 'filled', ...
    'MarkerFaceColor', colCBV, ...
    'MarkerEdgeColor','none', ...
    'MarkerFaceAlpha',0.75);

plotLinearFitIfPossible(ax, signalAUC, cbvAUC);

xlabel(ax, sprintf('%s AUC feature', signalName));
ylabel(ax, 'CBV AUC feature');
title(ax, sprintf('AUC Spearman: r = %.3f, p = %.3g, n = %d', ...
    aucStats.r, aucStats.p, aucStats.nTrials));

box(ax,'off'); grid(ax,'off'); axis(ax,'square');
applyArialFont(ax, cfg);

sgtitle(tlo, sprintf('%s | %s | %s | all days', animalID, signalName, stimName), ...
    'FontName',cfg.fontName, 'FontSize',cfg.fontSizeSG, 'FontWeight','bold');

end


function figH = plotPopulationMain2x3(allRows, statsTable, cfg)

figH = figure('Color','w','Position',[100 100 1400 850]);
tlo = tiledlayout(figH,2,3,'TileSpacing','compact','Padding','compact');

signals = {'NE','ACh'};
metrics = {'XcorrPeakR','XcorrPeakLagSec','SpearmanR'};
ylabs = {'xcorr peak r','lag at peak (s)','Spearman r'};
titles = {'Cross-correlation peak','Lag at peak','Signal-CBV Spearman'};

for rr = 1:2

    sig = signals{rr};

    for cc = 1:3

        ax = nexttile(tlo);
        hold(ax,'on');

        T = allRows(allRows.Signal == sig, :);

        switch metrics{cc}
            case 'XcorrPeakR'
                vals = T.XcorrPeakR;
            case 'XcorrPeakLagSec'
                vals = T.XcorrPeakLagSec;
            case 'SpearmanR'
                switch lower(cfg.spearmanFeatureForSummary)
                    case 'mean'
                        vals = T.SpearmanMean_R;
                    case 'auc'
                        vals = T.SpearmanAUC_R;
                    otherwise
                        error('Unknown cfg.spearmanFeatureForSummary.');
                end
        end

        vals = vals(isfinite(vals));

        bar(ax, 1, mean(vals,'omitnan'), ...
            'FaceColor','none', 'EdgeColor','k', 'LineWidth',1.5);

        if ~isempty(vals)
            semVal = std(vals,0,'omitnan') ./ sqrt(sum(isfinite(vals)));
            errorbar(ax, 1, mean(vals,'omitnan'), semVal, ...
                'k', 'LineStyle','none', 'LineWidth',1.5, 'CapSize',10);

            jitter = (rand(size(vals))-0.5) * 0.12;
            scatter(ax, 1+jitter, vals, 70, 'filled', ...
                'MarkerFaceColor', getSignalColor(sig,cfg), ...
                'MarkerEdgeColor','k', ...
                'MarkerFaceAlpha',0.75);
        end

        yline(ax, 0, 'k:', 'HandleVisibility','off');

        pVal = getStatsP(statsTable, sig, metrics{cc});

        xlim(ax, [0.4 1.6]);
        xticks(ax, 1);
        xticklabels(ax, {sig});
        ylabel(ax, ylabs{cc});
        title(ax, sprintf('%s\np = %.3g', titles{cc}, pVal));

        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
        applyArialFont(ax, cfg);
    end
end

sgtitle(tlo, sprintf('NE and ACh population summary | Spearman feature = %s', ...
    cfg.spearmanFeatureForSummary), ...
    'FontName',cfg.fontName, 'FontSize',cfg.fontSizeSG, 'FontWeight','bold');

end


function figH = plotPopulationWhiskSummary(allRows, cfg)

figH = figure('Color','w','Position',[100 100 1000 850]);
tlo = tiledlayout(figH,2,2,'TileSpacing','compact','Padding','compact');

signals = {'NE','ACh'};
metrics = {'WhiskSignal_R','WhiskCBV_R'};
ylabs = {'Whisking vs signal r','Whisking vs CBV r'};
titles = {'Detected whisking vs signal','Detected whisking vs CBV'};

for rr = 1:2

    sig = signals{rr};

    for cc = 1:2

        ax = nexttile(tlo);
        hold(ax,'on');

        T = allRows(allRows.Signal == sig, :);
        vals = T.(metrics{cc});
        vals = vals(isfinite(vals));

        bar(ax, 1, mean(vals,'omitnan'), ...
            'FaceColor','none', 'EdgeColor','k', 'LineWidth',1.5);

        if ~isempty(vals)
            semVal = std(vals,0,'omitnan') ./ sqrt(sum(isfinite(vals)));
            errorbar(ax, 1, mean(vals,'omitnan'), semVal, ...
                'k', 'LineStyle','none', 'LineWidth',1.5, 'CapSize',10);

            jitter = (rand(size(vals))-0.5) * 0.12;
            scatter(ax, 1+jitter, vals, 70, 'filled', ...
                'MarkerFaceColor', getSignalColor(sig,cfg), ...
                'MarkerEdgeColor','k', ...
                'MarkerFaceAlpha',0.75);
        end

        yline(ax, 0, 'k:', 'HandleVisibility','off');

        xlim(ax, [0.4 1.6]);
        xticks(ax, 1);
        xticklabels(ax, {sig});
        ylabel(ax, ylabs{cc});
        title(ax, titles{cc});

        box(ax,'off'); grid(ax,'off'); axis(ax,'square');
        applyArialFont(ax, cfg);
    end
end

sgtitle(tlo, 'Whisking-evoked Spearman correlations', ...
    'FontName',cfg.fontName, 'FontSize',cfg.fontSizeSG, 'FontWeight','bold');

end


function statsTable = makePopulationStatsTable(allRows)

signals = {'NE','ACh'};
metricNames = { ...
    'XcorrPeakR', ...
    'XcorrPeakLagSec', ...
    'SpearmanMean_R', ...
    'SpearmanAUC_R', ...
    'WhiskSignal_R', ...
    'WhiskCBV_R'};

statsTable = table();

for ss = 1:numel(signals)

    sig = signals{ss};
    T = allRows(allRows.Signal == sig, :);

    for mm = 1:numel(metricNames)

        metric = metricNames{mm};
        vals = T.(metric);
        vals = vals(isfinite(vals));

        if numel(vals) >= 2
            [~,p,~,st] = ttest(vals, 0);
            tVal = st.tstat;
            df = st.df;
        else
            p = NaN;
            tVal = NaN;
            df = NaN;
        end

        row = table();
        row.Signal = string(sig);
        row.Metric = string(metric);
        row.N = numel(vals);
        row.Mean = mean(vals,'omitnan');
        row.SEM = std(vals,0,'omitnan') ./ sqrt(sum(isfinite(vals)));
        row.TTestAgainstZero_t = tVal;
        row.TTestAgainstZero_df = df;
        row.TTestAgainstZero_p = p;

        statsTable = [statsTable; row]; %#ok<AGROW>
    end
end

end


function pVal = getStatsP(statsTable, sig, metricForPlot)

switch metricForPlot
    case 'XcorrPeakR'
        metric = 'XcorrPeakR';
    case 'XcorrPeakLagSec'
        metric = 'XcorrPeakLagSec';
    case 'SpearmanR'
        metric = 'SpearmanMean_R';
    otherwise
        metric = metricForPlot;
end

idx = statsTable.Signal == sig & statsTable.Metric == metric;

if any(idx)
    pVal = statsTable.TTestAgainstZero_p(find(idx,1,'first'));
else
    pVal = NaN;
end

end


function col = getSignalColor(sig,cfg)

switch sig
    case 'NE'
        col = cfg.colors.NE;
    case 'ACh'
        col = cfg.colors.ACh;
    otherwise
        col = [0.3 0.3 0.3];
end

end


function plotLinearFitIfPossible(ax, x, y)

x = x(:);
y = y(:);

good = isfinite(x) & isfinite(y);
x = x(good);
y = y(good);

if numel(x) < 3 || numel(unique(x)) < 2
    return
end

p = polyfit(x, y, 1);
xFit = linspace(min(x), max(x), 100);
yFit = polyval(p, xFit);

plot(ax, xFit, yFit, 'k-', 'LineWidth',1.5, 'HandleVisibility','off');

end


function applyArialFont(ax, cfg)

set(ax, ...
    'FontName', cfg.fontName, ...
    'FontSize', cfg.fontSizeAx, ...
    'LineWidth', 1.2, ...
    'TickDir', 'out');

xlabel(ax, ax.XLabel.String, 'FontName',cfg.fontName, 'FontSize',cfg.fontSizeLab);
ylabel(ax, ax.YLabel.String, 'FontName',cfg.fontName, 'FontSize',cfg.fontSizeLab);
title(ax, ax.Title.String, 'FontName',cfg.fontName, 'FontSize',cfg.fontSizeTitle);

end


function saveFigureStandard(figH, saveDir, stub, cfg)

if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

if cfg.savePDF
    print(figH, fullfile(saveDir, [stub '.pdf']), '-dpdf', '-vector', '-bestfit');
end

if cfg.savePNG
    print(figH, fullfile(saveDir, [stub '.png']), '-dpng', '-r300');
end

if cfg.saveFIG
    savefig(figH, fullfile(saveDir, [stub '.fig']));
end

end