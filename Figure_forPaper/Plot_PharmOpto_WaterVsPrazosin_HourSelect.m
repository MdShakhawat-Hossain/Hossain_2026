function StatsOut = Plot_PharmOpto_WaterVsPrazosin_HourSelect(varargin)

clc;

%% -------------------- inputs --------------------
p = inputParser;
addParameter(p,'saveFigs','y');
addParameter(p,'useMedianFilterCBV',true);
addParameter(p,'useMedianFilterGFP',true);
addParameter(p,'useMedianFilterPupil',false);
addParameter(p,'medFiltWin',15);
addParameter(p,'xLim',[-5 15]);
addParameter(p,'optoYLims',struct('left',[-0.5 0.5],'right',[-4 2]));
addParameter(p,'pupilYLims',[-1 2]);
addParameter(p,'hrsToPlot',[]);
addParameter(p,'animalIDs',[]);
addParameter(p,'statsCats',{'Awake','NREM_W','NREM_nW'});
addParameter(p,'statsAlpha',0.05);
addParameter(p,'summarySEM',true);
addParameter(p,'dotJitter',0.06);

% GFP-based trial filter (applied to GFP / CBV / Pupil consistently)
addParameter(p,'applyGFPSlopeFilter',true);
addParameter(p,'gfpSlopeWindow',[1 3]);     % seconds from stim onset
addParameter(p,'gfpSlopeThresh',0);         % keep trials with slope < thresh

% feature windows
featureWins = struct();
featureWins.negPeak      = [2.5 7.0];  % GFP / CBV trough search window
featureWins.gfpAUC_legacy = [2.5 7.0];
featureWins.gfpAUC_new    = [1.5 3.0];
featureWins.cbvAUC_legacy = [2.5 7.0];
featureWins.cbvAUC_new    = [2.5 4.0];
featureWins.pupilPeak     = [3.0 7.0];
featureWins.pupilAUC      = [5.0 10.0];
addParameter(p,'featureWins',featureWins);

parse(p,varargin{:});

saveFigs = char(p.Results.saveFigs);
useMedianFilterCBV   = p.Results.useMedianFilterCBV;
useMedianFilterGFP   = p.Results.useMedianFilterGFP;
useMedianFilterPupil = p.Results.useMedianFilterPupil;
medFiltWin = p.Results.medFiltWin;
xLim = p.Results.xLim; %#ok<NASGU>
optoYLims = p.Results.optoYLims; %#ok<NASGU>
pupilYLims = p.Results.pupilYLims; %#ok<NASGU>
hrsToPlot = p.Results.hrsToPlot;
statsCats = p.Results.statsCats;
statsAlpha = p.Results.statsAlpha;
summarySEM = p.Results.summarySEM;
dotJitter = p.Results.dotJitter;
featureWins = p.Results.featureWins;

filterOpts = struct();
filterOpts.applyGFPSlopeFilter = p.Results.applyGFPSlopeFilter;
filterOpts.gfpSlopeWindow = p.Results.gfpSlopeWindow;
filterOpts.gfpSlopeThresh = p.Results.gfpSlopeThresh;

if isempty(p.Results.animalIDs)
    animalIDs = {};
else
    animalIDs = cellstr(p.Results.animalIDs);
end

if mod(medFiltWin,2)==0
    medFiltWin = medFiltWin + 1;
end

rootFolder = pwd;
waterFolder = fullfile(rootFolder,'Water');
prazosinFolder = fullfile(rootFolder,'Prazosin');

%% -------------------- load --------------------
W = loadOptoResults(waterFolder, animalIDs);
P = loadOptoResults(prazosinFolder, animalIDs);

%% =========================================================
% FEATURE EXTRACTION + STATS
%% =========================================================

StatsOut = struct();

signalList = {'Pupil','GFP','CBV'};

metricNames.Pupil = { ...
    'PeakValue_3to7','AUC_5to10','ValueAt5','ValueAt10'};

metricNames.GFP = { ...
    'TimeToTrough_2p5to7','TroughValue_2p5to7', ...
    'TimeToHalfNeg','HalfWidthNeg', ...
    'AUC_Legacy','AUC_1p5to3','ValueAt3'};

metricNames.CBV = { ...
    'TimeToTrough_2p5to7','TroughValue_2p5to7', ...
    'TimeToHalfNeg','HalfWidthNeg', ...
    'AUC_Legacy','AUC_2p5to4','ValueAt4'};

for s = 1:numel(signalList)

    sigName = signalList{s};

    for c = 1:numel(statsCats)

        catName = statsCats{c};

        W_mouse = extractMouseLevelFeatures_group(W.R, W.mice, catName, sigName, hrsToPlot, ...
            useMedianFilterCBV, useMedianFilterGFP, useMedianFilterPupil, medFiltWin, ...
            featureWins, filterOpts);

        P_mouse = extractMouseLevelFeatures_group(P.R, P.mice, catName, sigName, hrsToPlot, ...
            useMedianFilterCBV, useMedianFilterGFP, useMedianFilterPupil, medFiltWin, ...
            featureWins, filterOpts);

        StatsOut.(sigName).(catName).Water = W_mouse;
        StatsOut.(sigName).(catName).Prazosin = P_mouse;

        curMetricList = metricNames.(sigName);

        for m = 1:numel(curMetricList)

            met = curMetricList{m};

            statsRes = runPairedStatsFromMouseStructs(W_mouse, P_mouse, met, statsAlpha);

            StatsOut.(sigName).(catName).stats.(met) = statsRes;
        end
    end

    StatsOut.(sigName) = applyFDRWithinSignal(StatsOut.(sigName), statsCats, metricNames.(sigName));
end

%% =========================================================
%                 SUMMARY FIGURES WITH MOUSE DOTS
% =========================================================
statsCatNames = prettyCatNames(statsCats);
hrTag = buildHourTag(hrsToPlot);

% summary colors
colWaterFill    = [0.80 0.80 0.80];
colPrazosinFill = [0.95 0.75 0.35];
colWaterEdge    = [0.15 0.15 0.15];
colPrazosinEdge = [0.65 0.35 0.00];

f4 = plotSummaryFigureOneSignal('Pupil', StatsOut.Pupil, statsCats, statsCatNames, ...
    metricNames.Pupil, colWaterFill, colPrazosinFill, colWaterEdge, colPrazosinEdge, dotJitter, summarySEM);
sgtitle(f4, sprintf('Pupil features: Water vs Prazosin%s', hrTag));

if strcmpi(saveFigs,'y')
    saveFigure3(f4, rootFolder, sprintf('Pupil_FeatureSummary_Water_vs_Prazosin%s', hrTagFile(hrsToPlot)));
end

f5 = plotSummaryFigureOneSignal('GFP', StatsOut.GFP, statsCats, statsCatNames, ...
    metricNames.GFP, colWaterFill, colPrazosinFill, colWaterEdge, colPrazosinEdge, dotJitter, summarySEM);
sgtitle(f5, sprintf('CaMKIIa features: Water vs Prazosin%s', hrTag));

if strcmpi(saveFigs,'y')
    saveFigure3(f5, rootFolder, sprintf('CaMKIIa_FeatureSummary_Water_vs_Prazosin%s', hrTagFile(hrsToPlot)));
end

f6 = plotSummaryFigureOneSignal('CBV', StatsOut.CBV, statsCats, statsCatNames, ...
    metricNames.CBV, colWaterFill, colPrazosinFill, colWaterEdge, colPrazosinEdge, dotJitter, summarySEM);
sgtitle(f6, sprintf('CBV features: Water vs Prazosin%s', hrTag));

if strcmpi(saveFigs,'y')
    saveFigure3(f6, rootFolder, sprintf('CBV_FeatureSummary_Water_vs_Prazosin%s', hrTagFile(hrsToPlot)));
end

%% save stats
if strcmpi(saveFigs,'y')
    save(fullfile(rootFolder, ...
        sprintf('OptoStim_FeatureStats_Water_vs_Prazosin%s.mat', hrTagFile(hrsToPlot))), 'StatsOut');
end
end

%% =====================================================================
% FEATURE EXTRACTION
%% =====================================================================

function MouseOut = extractMouseLevelFeatures_group(R, mice, catName, sigName, hrsToPlot, ...
    useMedianFilterCBV, useMedianFilterGFP, useMedianFilterPupil, medFiltWin, ...
    featureWins, filterOpts)

MouseOut = struct();

for i = 1:numel(mice)

    mouseID = mice{i};

    if ~isfield(R, mouseID)
        continue
    end

    validMask = getValidTrialMaskFromGFP(R.(mouseID), catName, hrsToPlot, ...
        useMedianFilterGFP, medFiltWin, filterOpts);

    X = collectSingleMouseSignal(R.(mouseID), catName, sigName, hrsToPlot);

    switch lower(sigName)
        case 'cbv'
            X = maybeMedFilt_eventsBySamples(X, useMedianFilterCBV, medFiltWin);
        case 'gfp'
            X = maybeMedFilt_eventsBySamples(X, useMedianFilterGFP, medFiltWin);
        case 'pupil'
            X = maybeMedFilt_eventsBySamples(X, useMedianFilterPupil, medFiltWin);
    end

    if isempty(X)
        MouseOut.(mouseID) = makeEmptyMouseFeatureStruct(sigName);
        continue
    end

    if ~isempty(validMask)
        nCommon = min(size(X,1), numel(validMask));
        X = X(1:nCommon,:);
        validMask = validMask(1:nCommon);
        X = X(validMask,:);
    end

    if isempty(X)
        tmp = makeEmptyMouseFeatureStruct(sigName);
        tmp.nTrialsKept = 0;
        tmp.nTrialsTotal = numel(validMask);
        MouseOut.(mouseID) = tmp;
        continue
    end

    t = buildTimeVec30(X);
    perTrial = extractPerTrialFeatures(X, t, sigName, featureWins);
    perMouse = collapseTrialFeaturesToMouse(perTrial, sigName);

    perMouse.nTrialsKept = size(X,1);
    if isempty(validMask)
        perMouse.nTrialsTotal = size(X,1);
    else
        perMouse.nTrialsTotal = numel(validMask);
    end

    MouseOut.(mouseID) = perMouse;
end

end

%% =====================================================================
% GFP-BASED TRIAL FILTER
%% =====================================================================

function validMask = getValidTrialMaskFromGFP(Rmouse, catName, hrsToPlot, ...
    useMedianFilterGFP, medFiltWin, filterOpts)

validMask = [];

Xg = collectSingleMouseSignal(Rmouse, catName, 'GFP', hrsToPlot);
Xg = maybeMedFilt_eventsBySamples(Xg, useMedianFilterGFP, medFiltWin);

if isempty(Xg)
    return
end

nTrials = size(Xg,1);
validMask = true(nTrials,1);

if ~filterOpts.applyGFPSlopeFilter
    return
end

t = buildTimeVec30(Xg);
for tr = 1:nTrials
    y = Xg(tr,:);
    slopeVal = localSlopeInWindow(t, y, filterOpts.gfpSlopeWindow(1), filterOpts.gfpSlopeWindow(2));
    validMask(tr) = ~isnan(slopeVal) && (slopeVal < filterOpts.gfpSlopeThresh);
end

end

function slopeVal = localSlopeInWindow(t, y, tStart, tEnd)

slopeVal = NaN;

if isempty(t) || isempty(y) || all(isnan(y))
    return
end

t = t(:);
y = y(:);

idx = t >= tStart & t <= tEnd & ~isnan(y);
tt = t(idx);
yy = y(idx);

if numel(tt) < 2
    return
end

pp = polyfit(tt, yy, 1);
slopeVal = pp(1);

end

%% =====================================================================
% PER TRIAL FEATURES
%% =====================================================================

function perTrial = extractPerTrialFeatures(X, t, sigName, featureWins)

nTrials = size(X,1);

switch lower(sigName)

    case 'pupil'

        perTrial.PeakValue_3to7 = nan(nTrials,1);
        perTrial.AUC_5to10 = nan(nTrials,1);
        perTrial.ValueAt5 = nan(nTrials,1);
        perTrial.ValueAt10 = nan(nTrials,1);

        for tr = 1:nTrials

            y = X(tr,:);
            F = extractPupilFeaturesOneTrial(t, y, featureWins);

            perTrial.PeakValue_3to7(tr) = F.PeakValue_3to7;
            perTrial.AUC_5to10(tr) = F.AUC_5to10;
            perTrial.ValueAt5(tr) = F.ValueAt5;
            perTrial.ValueAt10(tr) = F.ValueAt10;

        end

    case 'gfp'

        perTrial.TimeToTrough_2p5to7 = nan(nTrials,1);
        perTrial.TroughValue_2p5to7 = nan(nTrials,1);
        perTrial.TimeToHalfNeg = nan(nTrials,1);
        perTrial.HalfWidthNeg = nan(nTrials,1);
        perTrial.AUC_Legacy = nan(nTrials,1);
        perTrial.AUC_1p5to3 = nan(nTrials,1);
        perTrial.ValueAt3 = nan(nTrials,1);

        for tr = 1:nTrials

            y = X(tr,:);
            F = extractNegativeSignalFeaturesOneTrial(t, y, 'gfp', featureWins);

            perTrial.TimeToTrough_2p5to7(tr) = F.TimeToTrough_2p5to7;
            perTrial.TroughValue_2p5to7(tr) = F.TroughValue_2p5to7;
            perTrial.TimeToHalfNeg(tr) = F.TimeToHalfNeg;
            perTrial.HalfWidthNeg(tr) = F.HalfWidthNeg;
            perTrial.AUC_Legacy(tr) = F.AUC_Legacy;
            perTrial.AUC_1p5to3(tr) = F.AUC_1p5to3;
            perTrial.ValueAt3(tr) = F.ValueAt3;

        end

    case 'cbv'

        perTrial.TimeToTrough_2p5to7 = nan(nTrials,1);
        perTrial.TroughValue_2p5to7 = nan(nTrials,1);
        perTrial.TimeToHalfNeg = nan(nTrials,1);
        perTrial.HalfWidthNeg = nan(nTrials,1);
        perTrial.AUC_Legacy = nan(nTrials,1);
        perTrial.AUC_2p5to4 = nan(nTrials,1);
        perTrial.ValueAt4 = nan(nTrials,1);

        for tr = 1:nTrials

            y = X(tr,:);
            F = extractNegativeSignalFeaturesOneTrial(t, y, 'cbv', featureWins);

            perTrial.TimeToTrough_2p5to7(tr) = F.TimeToTrough_2p5to7;
            perTrial.TroughValue_2p5to7(tr) = F.TroughValue_2p5to7;
            perTrial.TimeToHalfNeg(tr) = F.TimeToHalfNeg;
            perTrial.HalfWidthNeg(tr) = F.HalfWidthNeg;
            perTrial.AUC_Legacy(tr) = F.AUC_Legacy;
            perTrial.AUC_2p5to4(tr) = F.AUC_2p5to4;
            perTrial.ValueAt4(tr) = F.ValueAt4;

        end

end
end

function F = extractPupilFeaturesOneTrial(t, y, featureWins)

F.PeakValue_3to7 = NaN;
F.AUC_5to10 = NaN;
F.ValueAt5 = NaN;
F.ValueAt10 = NaN;

if isempty(t) || isempty(y) || all(isnan(y))
    return
end

F.PeakValue_3to7 = localPeakInWindow(t, y, featureWins.pupilPeak(1), featureWins.pupilPeak(2));
F.AUC_5to10 = signedAUCInWindow(t, y, featureWins.pupilAUC(1), featureWins.pupilAUC(2));
F.ValueAt5 = interpValueAtTime(t, y, 5);
F.ValueAt10 = interpValueAtTime(t, y, 10);

end

function F = extractNegativeSignalFeaturesOneTrial(t, y, sigTag, featureWins)

F.TimeToTrough_2p5to7 = NaN;
F.TroughValue_2p5to7 = NaN;
F.TimeToHalfNeg = NaN;
F.HalfWidthNeg = NaN;
F.AUC_Legacy = NaN;

switch lower(sigTag)
    case 'gfp'
        F.AUC_1p5to3 = NaN;
        F.ValueAt3 = NaN;
        aucNewWin = featureWins.gfpAUC_new;
        aucLegacyWin = featureWins.gfpAUC_legacy;
        sampleTime = 3;
    case 'cbv'
        F.AUC_2p5to4 = NaN;
        F.ValueAt4 = NaN;
        aucNewWin = featureWins.cbvAUC_new;
        aucLegacyWin = featureWins.cbvAUC_legacy;
        sampleTime = 4;
    otherwise
        error('Unknown sigTag: %s', sigTag);
end

if isempty(t) || isempty(y) || all(isnan(y))
    return
end

[tTrough, troughVal] = localTroughInWindow(t, y, featureWins.negPeak(1), featureWins.negPeak(2));
F.TimeToTrough_2p5to7 = tTrough;
F.TroughValue_2p5to7 = troughVal;

[tHalf1, tHalf2] = halfNegativeCrossings(t, y, tTrough, troughVal);
F.TimeToHalfNeg = tHalf1;
if ~isnan(tHalf1) && ~isnan(tHalf2) && tHalf2 > tHalf1
    F.HalfWidthNeg = tHalf2 - tHalf1;
end

F.AUC_Legacy = signedAUCInWindow(t, y, aucLegacyWin(1), aucLegacyWin(2));

switch lower(sigTag)
    case 'gfp'
        F.AUC_1p5to3 = signedAUCInWindow(t, y, aucNewWin(1), aucNewWin(2));
        F.ValueAt3 = interpValueAtTime(t, y, sampleTime);
    case 'cbv'
        F.AUC_2p5to4 = signedAUCInWindow(t, y, aucNewWin(1), aucNewWin(2));
        F.ValueAt4 = interpValueAtTime(t, y, sampleTime);
end

end

function peakVal = localPeakInWindow(t, y, tStart, tEnd)

peakVal = NaN;

idx = t >= tStart & t <= tEnd & ~isnan(y);
if ~any(idx)
    return
end

yy = y(idx);
peakVal = max(yy);

end

function [tTrough, troughVal] = localTroughInWindow(t, y, tStart, tEnd)

tTrough = NaN;
troughVal = NaN;

idx = t >= tStart & t <= tEnd & ~isnan(y);
if ~any(idx)
    return
end

tt = t(idx);
yy = y(idx);
[troughVal, loc] = min(yy);
tTrough = tt(loc);

end

function aucVal = signedAUCInWindow(t, y, tStart, tEnd)

aucVal = NaN;

idx = t >= tStart & t <= tEnd & ~isnan(y);
if nnz(idx) < 2
    return
end

tt = t(idx);
yy = y(idx);
aucVal = trapz(tt, yy);

end

function v = interpValueAtTime(t, y, tq)

v = NaN;

if isempty(t) || isempty(y)
    return
end

t = t(:);
y = y(:);

idx = ~isnan(y);
tt = t(idx);
yy = y(idx);

if numel(tt) < 2
    return
end

if tq < min(tt) || tq > max(tt)
    return
end

v = interp1(tt, yy, tq, 'linear');

end

function [tHalf1, tHalf2] = halfNegativeCrossings(t, y, tTrough, troughVal)

tHalf1 = NaN;
tHalf2 = NaN;

if isnan(tTrough) || isnan(troughVal)
    return
end

halfLevel = 0.5 * troughVal;   % troughVal is negative

t = t(:);
y = y(:);

idx = ~isnan(y);
tt = t(idx);
yy = y(idx);

if numel(tt) < 2
    return
end

% first crossing: down through half-level before trough
idxPre = find(tt <= tTrough);
if numel(idxPre) >= 2
    for i = 1:numel(idxPre)-1
        i1 = idxPre(i);
        i2 = idxPre(i+1);
        if yy(i1) > halfLevel && yy(i2) <= halfLevel
            tHalf1 = interpThreshold(tt(i1), yy(i1), tt(i2), yy(i2), halfLevel);
            break
        end
    end
end

% second crossing: up through half-level after trough
idxPost = find(tt >= tTrough);
if numel(idxPost) >= 2
    for j = 1:numel(idxPost)-1
        i1 = idxPost(j);
        i2 = idxPost(j+1);
        if yy(i1) < halfLevel && yy(i2) >= halfLevel
            tHalf2 = interpThreshold(tt(i1), yy(i1), tt(i2), yy(i2), halfLevel);
            break
        end
    end
end

end

function tx = interpThreshold(t1, y1, t2, y2, thresh)

if y2 == y1
    tx = mean([t1 t2]);
else
    tx = t1 + (thresh - y1) * (t2 - t1) / (y2 - y1);
end

end

function out = collapseTrialFeaturesToMouse(perTrial, sigName)

out = makeEmptyMouseFeatureStruct(sigName);

fns = fieldnames(perTrial);
for i = 1:numel(fns)
    fn = fns{i};
    out.(fn) = mean(perTrial.(fn), 'omitnan');
end

out.nTrials = numel(perTrial.(fns{1}));
out.trialFeatures = perTrial;

end

function out = makeEmptyMouseFeatureStruct(sigName)

switch lower(sigName)

    case 'pupil'
        out = struct( ...
            'PeakValue_3to7',NaN, ...
            'AUC_5to10',NaN, ...
            'ValueAt5',NaN, ...
            'ValueAt10',NaN, ...
            'nTrials',0, ...
            'nTrialsKept',0, ...
            'nTrialsTotal',0, ...
            'trialFeatures',struct());

    case 'gfp'
        out = struct( ...
            'TimeToTrough_2p5to7',NaN, ...
            'TroughValue_2p5to7',NaN, ...
            'TimeToHalfNeg',NaN, ...
            'HalfWidthNeg',NaN, ...
            'AUC_Legacy',NaN, ...
            'AUC_1p5to3',NaN, ...
            'ValueAt3',NaN, ...
            'nTrials',0, ...
            'nTrialsKept',0, ...
            'nTrialsTotal',0, ...
            'trialFeatures',struct());

    case 'cbv'
        out = struct( ...
            'TimeToTrough_2p5to7',NaN, ...
            'TroughValue_2p5to7',NaN, ...
            'TimeToHalfNeg',NaN, ...
            'HalfWidthNeg',NaN, ...
            'AUC_Legacy',NaN, ...
            'AUC_2p5to4',NaN, ...
            'ValueAt4',NaN, ...
            'nTrials',0, ...
            'nTrialsKept',0, ...
            'nTrialsTotal',0, ...
            'trialFeatures',struct());

    otherwise
        error('Unknown sigName: %s', sigName);
end

end

%% =====================================================================
% STATS
%% =====================================================================

function statsRes = runPairedStatsFromMouseStructs(Sw, Sp, metricName, alphaVal)

statsRes = struct();
statsRes.alpha = alphaVal;
statsRes.metric = metricName;
statsRes.miceUsed = {};
statsRes.nPairs = 0;
statsRes.meanWater = NaN;
statsRes.meanPrazosin = NaN;
statsRes.semWater = NaN;
statsRes.semPrazosin = NaN;
statsRes.sdWater = NaN;
statsRes.sdPrazosin = NaN;
statsRes.meanDiff = NaN;
statsRes.semDiff = NaN;
statsRes.h_ttest = NaN;
statsRes.p_ttest = NaN;
statsRes.ci_ttest = [NaN NaN];
statsRes.tstat = NaN;
statsRes.df = NaN;
statsRes.p_signrank = NaN;
statsRes.signedrank = NaN;
statsRes.p_fdr = NaN;

[wv, pv, miceUsed] = getPairedMetricVectors(Sw, Sp, metricName);

statsRes.miceUsed = miceUsed;
statsRes.nPairs = numel(wv);
statsRes.meanWater = mean(wv,'omitnan');
statsRes.meanPrazosin = mean(pv,'omitnan');
statsRes.semWater = sem_local(wv);
statsRes.semPrazosin = sem_local(pv);
statsRes.sdWater = std(wv,0,'omitnan');
statsRes.sdPrazosin = std(pv,0,'omitnan');

if ~isempty(wv) && ~isempty(pv)
    d = pv - wv;
    statsRes.meanDiff = mean(d,'omitnan');
    statsRes.semDiff = sem_local(d);
end

if numel(wv) >= 2 && numel(pv) >= 2
    [h,p,ci,st] = ttest(wv, pv, 'Alpha', alphaVal);
    statsRes.h_ttest = h;
    statsRes.p_ttest = p;
    statsRes.ci_ttest = ci;
    if isstruct(st)
        if isfield(st,'tstat')
            statsRes.tstat = st.tstat;
        end
        if isfield(st,'df')
            statsRes.df = st.df;
        end
    end

    try
        [pSR,~,stSR] = signrank(wv, pv, 'Alpha', alphaVal);
        statsRes.p_signrank = pSR;
        if isstruct(stSR) && isfield(stSR,'signedrank')
            statsRes.signedrank = stSR.signedrank;
        end
    catch
        statsRes.p_signrank = NaN;
        statsRes.signedrank = NaN;
    end
end

end

function [wv, pv, miceUsed] = getPairedMetricVectors(Sw, Sp, metricName)

wv = [];
pv = [];
miceUsed = {};

if isempty(Sw) || isempty(Sp) || ~isstruct(Sw) || ~isstruct(Sp)
    return
end

miceW = fieldnames(Sw);
miceP = fieldnames(Sp);
miceCommon = intersect(miceW, miceP, 'stable');

tmpW = nan(numel(miceCommon),1);
tmpP = nan(numel(miceCommon),1);
keep = false(numel(miceCommon),1);

for i = 1:numel(miceCommon)
    m = miceCommon{i};
    if isfield(Sw.(m), metricName) && isfield(Sp.(m), metricName)
        a = Sw.(m).(metricName);
        b = Sp.(m).(metricName);
        if ~isnan(a) && ~isnan(b)
            tmpW(i) = a;
            tmpP(i) = b;
            keep(i) = true;
        end
    end
end

wv = tmpW(keep);
pv = tmpP(keep);
miceUsed = miceCommon(keep);

end

function SigStats = applyFDRWithinSignal(SigStats, statsCats, metricList)

pAll = [];
refCat = {};
refMet = {};

for c = 1:numel(statsCats)
    catName = statsCats{c};
    for m = 1:numel(metricList)
        met = metricList{m};
        pVal = SigStats.(catName).stats.(met).p_ttest;
        if ~isnan(pVal)
            pAll(end+1,1) = pVal; %#ok<AGROW>
            refCat{end+1,1} = catName; %#ok<AGROW>
            refMet{end+1,1} = met; %#ok<AGROW>
        end
    end
end

if isempty(pAll)
    SigStats.FDRSummary = struct('nTests',0,'method','BH-FDR','table',table());
    return
end

pAdj = bhFDR_local(pAll);

for i = 1:numel(pAll)
    SigStats.(refCat{i}).stats.(refMet{i}).p_fdr = pAdj(i);
end

SigStats.FDRSummary = table(refCat, refMet, pAll, pAdj, ...
    'VariableNames', {'Category','Metric','p_raw','p_fdr'});
end

function pAdj = bhFDR_local(p)

p = p(:);
m = numel(p);

[ps, idx] = sort(p);
adj = nan(size(ps));

for i = 1:m
    adj(i) = ps(i) * m / i;
end

for i = m-1:-1:1
    adj(i) = min(adj(i), adj(i+1));
end

adj = min(adj, 1);

pAdj = nan(size(p));
pAdj(idx) = adj;

end

function s = sem_local(x)

x = x(~isnan(x));
if isempty(x)
    s = NaN;
else
    s = std(x,0) / sqrt(numel(x));
end

end

%% =====================================================================
% SUMMARY PLOTS
%% =====================================================================

function fig = plotSummaryFigureOneSignal(sigName, SigStats, statsCats, statsCatNames, ...
    metricList, colWaterFill, colPrazosinFill, colWaterEdge, colPrazosinEdge, dotJitter, summarySEM)

[titleList, ylabList] = getMetricLabels(sigName, metricList);

nMetrics = numel(metricList);
nCols = min(3, nMetrics);
nRows = ceil(nMetrics / nCols);

fig = figure('Color','w','Position',[170 110 1500 max(850, 320*nRows)]);
tlo = tiledlayout(fig,nRows,nCols,'Padding','compact','TileSpacing','compact');

for m = 1:nMetrics

    ax = nexttile(tlo,m);
    hold(ax,'on');
    axis(ax,'square');

    met = metricList{m};

    yAll = [];
    xCenters = 1:numel(statsCats);
    xW = xCenters - 0.16;
    xP = xCenters + 0.16;
    barWidth = 0.26;

    for c = 1:numel(statsCats)

        catName = statsCats{c};

        [Wvec, Pvec] = getPairedMetricVectors(SigStats.(catName).Water, SigStats.(catName).Prazosin, met);
        stat = SigStats.(catName).stats.(met);

        if summarySEM
            errW = sem_local(Wvec);
            errP = sem_local(Pvec);
        else
            errW = std(Wvec,0,'omitnan');
            errP = std(Pvec,0,'omitnan');
        end

        muW = mean(Wvec,'omitnan');
        muP = mean(Pvec,'omitnan');

        if ~isnan(muW)
            b1 = bar(ax, xW(c), muW, barWidth, ...
                'FaceColor', colWaterFill, ...
                'EdgeColor', colWaterEdge, ...
                'LineWidth', 1.2);
            b1.ShowBaseLine = 'off';
            errorbar(ax, xW(c), muW, errW, 'k', ...
                'LineStyle','none', 'LineWidth',1.2, 'CapSize',8);
        end

        if ~isnan(muP)
            b2 = bar(ax, xP(c), muP, barWidth, ...
                'FaceColor', colPrazosinFill, ...
                'EdgeColor', colPrazosinEdge, ...
                'LineWidth', 1.2);
            b2.ShowBaseLine = 'off';
            errorbar(ax, xP(c), muP, errP, 'k', ...
                'LineStyle','none', 'LineWidth',1.2, 'CapSize',8);
        end

        if ~isempty(Wvec)
            xj = xW(c) + dotJitter*(rand(size(Wvec)) - 0.5);
            scatter(ax, xj, Wvec, 45, 'o', ...
                'MarkerFaceColor', colWaterEdge, ...
                'MarkerEdgeColor', 'w', ...
                'LineWidth', 0.8);
            yAll = [yAll; Wvec(:)];
        end

        if ~isempty(Pvec)
            xj = xP(c) + dotJitter*(rand(size(Pvec)) - 0.5);
            scatter(ax, xj, Pvec, 45, 'o', ...
                'MarkerFaceColor', colPrazosinEdge, ...
                'MarkerEdgeColor', 'w', ...
                'LineWidth', 0.8);
            yAll = [yAll; Pvec(:)];
        end

        if ~isempty(yAll)
            yTop = max(yAll, [], 'omitnan');
            yBot = min(yAll, [], 'omitnan');

            if isempty(yTop) || isnan(yTop)
                yTop = 1;
            end
            if isempty(yBot) || isnan(yBot)
                yBot = 0;
            end

            yrng = yTop - yBot;
            if yrng == 0
                yrng = max(abs(yTop),1);
            end

            yLine = yTop + 0.10*yrng + 0.12*yrng*(c-1)/max(numel(statsCats),1);
            plot(ax, [xW(c) xP(c)], [yLine yLine], 'k-', 'LineWidth',1.0);
            text(mean([xW(c) xP(c)]), yLine + 0.03*yrng, ...
                sprintf('p=%.3g | q=%.3g', stat.p_ttest, stat.p_fdr), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom', ...
                'FontSize',9);
        end
    end

    set(ax,'XTick',xCenters,'XTickLabel',statsCatNames);
    xlim(ax,[0.5 numel(statsCats)+0.5]);
    ylabel(ax, ylabList{m});
    title(ax, titleList{m});
    box(ax,'off');

    yl = ylim(ax);
    if ~isempty(yAll) && any(~isnan(yAll))
        yTop = max(yAll, [], 'omitnan');
        yBot = min(yAll, [], 'omitnan');
        yrng = yTop - yBot;
        if yrng == 0
            yrng = max(abs(yTop),1);
        end
        ylim(ax,[yl(1), max(yl(2), yTop + 0.35*yrng)]);
    end

    if m == 1
        h1 = plot(ax, nan, nan, 's', ...
            'MarkerFaceColor', colWaterFill, ...
            'MarkerEdgeColor', colWaterEdge, ...
            'LineStyle','none', ...
            'MarkerSize',8);

        h2 = plot(ax, nan, nan, 's', ...
            'MarkerFaceColor', colPrazosinFill, ...
            'MarkerEdgeColor', colPrazosinEdge, ...
            'LineStyle','none', ...
            'MarkerSize',8);

        L = legend(ax,[h1 h2],{'Water','Prazosin'},'Location','best');
        set(L,'Box','off');
    end
end

end

function [titleList, ylabList] = getMetricLabels(sigName, metricList)

titleList = cell(size(metricList));
ylabList = cell(size(metricList));

for i = 1:numel(metricList)
    met = metricList{i};

    switch lower(sigName)
        case 'pupil'
            switch met
                case 'PeakValue_3to7'
                    titleList{i} = 'Peak value (3-7 s)';
                    ylabList{i} = '\Delta zD';
                case 'AUC_5to10'
                    titleList{i} = 'Signed AUC (5-10 s)';
                    ylabList{i} = 'AUC';
                case 'ValueAt5'
                    titleList{i} = 'Value at 5 s';
                    ylabList{i} = '\Delta zD';
                case 'ValueAt10'
                    titleList{i} = 'Value at 10 s';
                    ylabList{i} = '\Delta zD';
            end

        otherwise
            switch met
                case 'TimeToTrough_2p5to7'
                    titleList{i} = 'Time to trough (2.5-7 s)';
                    ylabList{i} = 'Time (s)';
                case 'TroughValue_2p5to7'
                    titleList{i} = 'Trough value (2.5-7 s)';
                    ylabList{i} = '\DeltaF/F';
                case 'TimeToHalfNeg'
                    titleList{i} = 'Time to half-trough';
                    ylabList{i} = 'Time (s)';
                case 'HalfWidthNeg'
                    titleList{i} = 'Half-trough width';
                    ylabList{i} = 'Time (s)';
                case 'AUC_Legacy'
                    titleList{i} = 'Signed AUC (legacy)';
                    ylabList{i} = 'AUC';
                case 'AUC_1p5to3'
                    titleList{i} = 'Signed AUC (1.5-3 s)';
                    ylabList{i} = 'AUC';
                case 'ValueAt3'
                    titleList{i} = 'Value at 3 s';
                    ylabList{i} = '\DeltaF/F';
                case 'AUC_2p5to4'
                    titleList{i} = 'Signed AUC (2.5-4 s)';
                    ylabList{i} = 'AUC';
                case 'ValueAt4'
                    titleList{i} = 'Value at 4 s';
                    ylabList{i} = '\DeltaF/F';
            end
    end
end

end

%% =====================================================================
% DATA ACCESS HELPERS
%% =====================================================================

function S = loadOptoResults(groupFolder, animalIDs)

sleepSingle = fullfile(groupFolder,'OptoStim_results_sleep_SingleBaseline.mat');
sleepStd = fullfile(groupFolder,'OptoStim_results_sleep.mat');

if exist(sleepSingle,'file') == 2
    fileToLoad = sleepSingle;
elseif exist(sleepStd,'file') == 2
    fileToLoad = sleepStd;
else
    error('Could not find opto sleep result file in %s', groupFolder);
end

tmp = load(fileToLoad);

if isfield(tmp,'OptoStim_results')
    R = tmp.OptoStim_results;
else
    fns = fieldnames(tmp);
    found = false;
    for i = 1:numel(fns)
        if isstruct(tmp.(fns{i}))
            R = tmp.(fns{i});
            found = true;
            break
        end
    end
    if ~found
        error('No struct results variable found in %s', fileToLoad);
    end
end

S.R = R;
S.file = fileToLoad;

allMice = fieldnames(R);

if isempty(animalIDs)
    S.mice = allMice;
else
    S.mice = intersect(allMice, animalIDs, 'stable');
    if isempty(S.mice)
        error('None of the requested animalIDs were found in %s', fileToLoad);
    end
end

end

function X = collectSingleMouseSignal(Rmouse, catName, sigName, hrsToPlot)

X = [];

switch lower(sigName)
    case 'cbv'
        X = collectFromNodeByCatAndHours(Rmouse, catName, 'CBV', 'P_NE', hrsToPlot);
    case 'gfp'
        X = collectFromNodeByCatAndHours(Rmouse, catName, 'GFP', 'P_NE', hrsToPlot);
    case 'pupil'
        X = collectPupilFromNodeByCatAndHours(Rmouse, catName, hrsToPlot);
    otherwise
        error('Unknown signal: %s', sigName);
end

end

function M = collectFromNodeByCatAndHours(node, catName, blockName, hemiTag, hrsToPlot)

M = [];

if ~isstruct(node)
    return
end

hourNodes = {};
if isempty(hrsToPlot)
    hourNodes = {node};
else
    hourNodes = findRequestedHourNodes(node, hrsToPlot);
    if isempty(hourNodes)
        hourNodes = {node};
    end
end

for h = 1:numel(hourNodes)

    cur = hourNodes{h};

    if isfield(cur, catName) && isstruct(cur.(catName))
        SS = cur.(catName);
        if strcmpi(blockName,'CBV')
            X = getMatrixAnyCBV(SS, hemiTag);
        else
            X = getMatrixAnyGFP(SS, hemiTag);
        end
        if ~isempty(X)
            M = [M; X];
        end
    end

    fns = fieldnames(cur);
    for k = 1:numel(fns)
        val = cur.(fns{k});
        if ~isstruct(val)
            continue
        end
        if isfield(val, catName) && isstruct(val.(catName))
            SS = val.(catName);
            if strcmpi(blockName,'CBV')
                X = getMatrixAnyCBV(SS, hemiTag);
            else
                X = getMatrixAnyGFP(SS, hemiTag);
            end
            if ~isempty(X)
                M = [M; X];
            end
        end
    end
end

end

function M = collectPupilFromNodeByCatAndHours(node, catName, hrsToPlot)

M = [];

if ~isstruct(node)
    return
end

hourNodes = {};
if isempty(hrsToPlot)
    hourNodes = {node};
else
    hourNodes = findRequestedHourNodes(node, hrsToPlot);
    if isempty(hourNodes)
        hourNodes = {node};
    end
end

for h = 1:numel(hourNodes)

    cur = hourNodes{h};

    if isfield(cur, catName) && isstruct(cur.(catName))
        X = getMatrixAnyPupil(cur.(catName));
        if ~isempty(X)
            M = [M; X];
        end
    end

    fns = fieldnames(cur);
    for k = 1:numel(fns)
        val = cur.(fns{k});
        if ~isstruct(val)
            continue
        end
        if isfield(val, catName) && isstruct(val.(catName))
            X = getMatrixAnyPupil(val.(catName));
            if ~isempty(X)
                M = [M; X];
            end
        end
    end
end

end

function hourNodes = findRequestedHourNodes(node, hrsToPlot)

hourNodes = {};
if ~isstruct(node)
    return
end

fns = fieldnames(node);

for i = 1:numel(fns)
    fn = fns{i};
    val = node.(fn);
    if ~isstruct(val)
        continue
    end

    hrNum = parseHourFieldName(fn);
    if ~isempty(hrNum) && any(hrNum == hrsToPlot)
        hourNodes{end+1} = val; %#ok<AGROW>
    end
end

end

function hrNum = parseHourFieldName(fn)

hrNum = [];
s = lower(fn);

patterns = {
    'hour1',1
    'hour2',2
    'hour3',3
    'hr1',1
    'hr2',2
    'hr3',3
    'firsthr',1
    'secondhr',2
    'thirdhr',3
    '1sthr',1
    '2ndhr',2
    '3rdhr',3
    'hour_1',1
    'hour_2',2
    'hour_3',3
    'hr_1',1
    'hr_2',2
    'hr_3',3
    };

for i = 1:size(patterns,1)
    if contains(s, patterns{i,1})
        hrNum = patterns{i,2};
        return
    end
end

end

function M = getMatrixAnyCBV(S, hemiTag)

M = [];

M = tryLeaves(getfield_safe(S, {'CBV', hemiTag}));
if ~isempty(M)
    return
end

flatName = ['CBV_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName));
    if ~isempty(M)
        return
    end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'CBV', hemiTag}));
        if ~isempty(M)
            return
        end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName));
            if ~isempty(M)
                return
            end
        end
    end
end

end

function M = getMatrixAnyGFP(S, hemiTag)

M = [];

M = tryLeaves(getfield_safe(S, {'GFP', hemiTag}));
if ~isempty(M)
    return
end

flatName = ['GFP_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName));
    if ~isempty(M)
        return
    end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'GFP', hemiTag}));
        if ~isempty(M)
            return
        end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName));
            if ~isempty(M)
                return
            end
        end
    end
end

end

function M = getMatrixAnyPupil(S)

M = [];

if ~isstruct(S)
    return
end

M = tryLeaves(getfield_safe(S, {'Pupil','zDiameter'}));
if ~isempty(M)
    return
end

M = tryLeaves(getfield_safe(S, {'Pupil','Diameter'}));
if ~isempty(M)
    return
end

if isfield(S, 'Pupil_zDiameter')
    M = tryLeaves(S.Pupil_zDiameter);
    if ~isempty(M)
        return
    end
end

if isfield(S, 'Pupil_Diameter')
    M = tryLeaves(S.Pupil_Diameter);
    if ~isempty(M)
        return
    end
end

fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if ~isstruct(val)
        continue
    end

    M = tryLeaves(getfield_safe(val, {'Pupil','zDiameter'}));
    if ~isempty(M)
        return
    end

    M = tryLeaves(getfield_safe(val, {'Pupil','Diameter'}));
    if ~isempty(M)
        return
    end

    if isfield(val, 'Pupil_zDiameter')
        M = tryLeaves(val.Pupil_zDiameter);
        if ~isempty(M)
            return
        end
    end

    if isfield(val, 'Pupil_Diameter')
        M = tryLeaves(val.Pupil_Diameter);
        if ~isempty(M)
            return
        end
    end
end

end

function M = tryLeaves(node)

M = [];
if isempty(node) || ~isstruct(node)
    return
end

order = {'Raw','Mean','Std','StD','NormData','data','normData','raw'};

for k = 1:numel(order)
    fn = order{k};
    if isfield(node, fn) && ~isempty(node.(fn))
        X = node.(fn);
        if isvector(X)
            M = X(:).';
        else
            M = orientEventsBySamples(X);
        end
        return
    end
end

end

function node = getfield_safe(S, path)

node = [];
if ~isstruct(S)
    return
end

node = S;
for i = 1:numel(path)
    p = path{i};
    if ~isfield(node, p)
        node = [];
        return
    end
    node = node.(p);
end

end

function Xev = orientEventsBySamples(X)

[s1,s2] = size(X);
isSample1 = abs(s1 - 900) <= 6 || abs(s1 - 901) <= 6 || abs(s1 - 899) <= 6;
isSample2 = abs(s2 - 900) <= 6 || abs(s2 - 901) <= 6 || abs(s2 - 899) <= 6;

if isSample1 && ~isSample2
    Xev = X.';
elseif ~isSample1 && isSample2
    Xev = X;
else
    if s1 > s2
        Xev = X.';
    else
        Xev = X;
    end
end

end

function X = maybeMedFilt_eventsBySamples(X, doFilt, win)

if ~doFilt || isempty(X)
    return
end

X = medfilt1(X, win, [], 2, 'truncate');

end

function t = buildTimeVec30(varargin)

Fs = 30;
N = 0;

for k = 1:numel(varargin)
    M = varargin{k};
    if ~isempty(M)
        N = size(M,2);
        break
    end
end

if N == 0
    t = [];
else
    t = (0:(N-1))/Fs - 15;
end

end

function tag = buildHourTag(hrsToPlot)
if isempty(hrsToPlot)
    tag = '';
else
    tag = sprintf(' | Hr %s', num2str(hrsToPlot));
end
end

function tag = hrTagFile(hrsToPlot)
if isempty(hrsToPlot)
    tag = '';
else
    s = sprintf('_Hr%s', strjoin(string(hrsToPlot), '_'));
    tag = char(s);
end
end

function namesOut = prettyCatNames(statsCats)

namesOut = statsCats;
for i = 1:numel(namesOut)
    switch upper(strrep(namesOut{i},' ',''))

        case 'NREM_W'
            namesOut{i} = 'NREM W';

        case 'NREM_NW'
            namesOut{i} = 'NREM nW';
    end
end

end

function saveFigure3(f, outDir, baseName)
savefig(f, fullfile(outDir, [baseName '.fig']));
set(f,'Renderer','opengl');
print(f, fullfile(outDir, [baseName '.png']), '-dpng', '-r300');
set(f,'Renderer','painters');
print(f, fullfile(outDir, [baseName '.pdf']), '-dpdf', '-bestfit');
end
