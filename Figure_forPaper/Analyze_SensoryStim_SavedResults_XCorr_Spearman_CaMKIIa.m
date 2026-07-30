function Analyze_SensoryStim_SavedResults_XCorr_Spearman_CaMKIIa(rootFolder, animalIDs, varargin)
% ========================================================================
% Analyze_SensoryStim_SavedResults_XCorr_Spearman
%
% Uses saved Stim_results files.
% DOES NOT use EventData.
%
% Input file:
%   Stim_results_SingleBaseline.mat
%   or Stim_results_sleep_SingleBaseline.mat if useSleepCats = true
%
% NE:
%   - Uses LPadSol only
%   - Signal = NE
%   - CBV    = CBV from P_NE side
%   - XCorr peak = max negative correlation
%
% ACh:
%   - Uses RPadSol only
%   - Signal = ACh
%   - CBV    = CBV from P_ACh side
%   - XCorr peak = max positive correlation
%
% For each animal:
%   - loads saved stimulation trial matrices from Stim_results
%   - calculates trial-by-trial cross-correlation
%   - detects lag at max negative or positive correlation
%   - finds signal peak between 0-10 s
%   - uses 1 s window around signal peak
%   - shifts CBV window by abs(lag)
%   - calculates Spearman rho across trials
%   - saves per-animal result file
%
% Population:
%   - makes one 3x1 NE figure
%   - makes one 3x1 ACh figure
%   - saves population result tables
%   - runs one-sample t-test of animal rho values against 0
% ========================================================================

%% ============================== INPUTS =================================

if nargin < 1 || isempty(rootFolder)
    rootFolder = pwd;
end

if nargin < 2 || isempty(animalIDs)
    error('Provide animalIDs as a cell array.');
end

animalIDs = cellstr(string(animalIDs));

p = inputParser;

addParameter(p,'runAnalysis',true,@islogical);
addParameter(p,'saveFigs',true,@islogical);

addParameter(p,'useSleepCats',false,@islogical);
addParameter(p,'sleepCat','All',@(s)ischar(s)||isstring(s));

addParameter(p,'Fs',30,@isnumeric);
addParameter(p,'eventTimeZeroSec',15,@isnumeric);

addParameter(p,'baselineWin',[-3 -1],@(x)isnumeric(x) && numel(x)==2);
addParameter(p,'plotWin',[-5 15],@(x)isnumeric(x) && numel(x)==2);
addParameter(p,'xcorrWin',[-5 10],@(x)isnumeric(x) && numel(x)==2);
addParameter(p,'maxLagSec',10,@isnumeric);
addParameter(p,'lagSearchWin',[-5 5],@(x)isnumeric(x) && numel(x)==2);
addParameter(p,'signalPeakSearchWin',[0 10],@(x)isnumeric(x) && numel(x)==2);
addParameter(p,'signalFeatureHalfWin',0.5,@isnumeric);

% -------- XCorr peak detection mode --------
% true  = NE peak is the most negative NE-CBV correlation
% false = NE peak is the most positive NE-CBV correlation
addParameter(p,'useNegativePeakForNE',true,@islogical);

addParameter(p,'useLowpass',true,@islogical);
addParameter(p,'lowpassCutoffHz',1,@isnumeric);
addParameter(p,'lowpassOrder',3,@isnumeric);

addParameter(p,'useMedianFilterCBV',true,@islogical);
addParameter(p,'useMedianFilterSignal',true,@islogical);
addParameter(p,'medFiltWin',15,@isnumeric);

addParameter(p,'fontName','Arial',@(s)ischar(s)||isstring(s));
addParameter(p,'fontSizeAx',14,@isnumeric);
addParameter(p,'fontSizeLab',16,@isnumeric);
addParameter(p,'fontSizeTitle',18,@isnumeric);
addParameter(p,'meanLW',3,@isnumeric);

addParameter(p,'smoothTracesForXcorr',true,@islogical);
addParameter(p,'xcorrTraceSmoothSec',0.75,@isnumeric);
addParameter(p,'detrendTracesForXcorr',true,@islogical);
% ---------------- Axis limits ----------------
% Leave as [] to auto-scale.
% Panel 1 uses yyaxis:
%   traceYLimLeft  = CBV axis
%   traceYLimRight = NE or ACh axis
%
% Panel 2 xcorr:
%   xcorrYLim = cross-correlation y-axis
%
% Panel 3 Spearman:
%   spearmanYLim = CBV feature y-axis
%   spearmanXLim = signal feature x-axis

addParameter(p,'traceYLimLeft',[],@(x)isempty(x) || (isnumeric(x) && numel(x)==2));
addParameter(p,'traceYLimRight',[],@(x)isempty(x) || (isnumeric(x) && numel(x)==2));
addParameter(p,'xcorrYLim',[],@(x)isempty(x) || (isnumeric(x) && numel(x)==2));
addParameter(p,'spearmanXLim',[],@(x)isempty(x) || (isnumeric(x) && numel(x)==2));
addParameter(p,'spearmanYLim',[],@(x)isempty(x) || (isnumeric(x) && numel(x)==2));


parse(p,varargin{:});
cfg = p.Results;

cfg.sleepCat = char(string(cfg.sleepCat));
cfg.fontName = char(string(cfg.fontName));

cfg.medFiltWin = round(cfg.medFiltWin);
if mod(cfg.medFiltWin,2) == 0
    cfg.medFiltWin = cfg.medFiltWin + 1;
end

%% ============================== COLORS =================================

colCBV = [255 0 60]/255;
colNE  = [0.4660 0.6740 0.1880]; %[0.53 0.30 0.62];%
colACh = [0 0.4470 0.7410];

colAnimal = [0.65 0.65 0.65];
colMean   = [0 0 0];

%% ============================ LOAD RESULTS =============================

% ------------------------------------------------------------------------
% Load saved stimulation results.
%
% If useSleepCats = false:
%   loads Stim_results_SingleBaseline.mat
%   usually uses category: All
%
% If useSleepCats = true:
%   loads Stim_results_sleep_SingleBaseline.mat
%   uses selected category, for example: Awake, NREM, REM, etc.
% ------------------------------------------------------------------------

if cfg.useSleepCats
    resPath = fullfile(rootFolder,'Stim_results_sleep_SingleBaseline.mat');
    if exist(resPath,'file') ~= 2
        resPath = fullfile(rootFolder,'Stim_results_sleep.mat');
    end
else
    resPath = fullfile(rootFolder,'Stim_results_SingleBaseline.mat');
    if exist(resPath,'file') ~= 2
        resPath = fullfile(rootFolder,'Stim_results.mat');
    end
end

if exist(resPath,'file') ~= 2
    error('Could not find saved stim results file in: %s',rootFolder);
end

S = load(resPath);

if isfield(S,'Stim_results')
    Rstim = S.Stim_results;
else
    fns = fieldnames(S);
    Rstim = S.(fns{1});
    warning('Stim_results variable not found. Using first variable in file: %s',fns{1});
end

fprintf('\nLoaded saved results:\n%s\n',resPath);
fprintf('Using category field: %s\n',cfg.sleepCat);
%% =========================== OUTPUT FOLDERS ============================

summaryDir = fullfile(rootFolder,'Summary Figures and Structures');
figDir = fullfile(summaryDir,'MATLAB Analysis Figures');

if ~exist(summaryDir,'dir'); mkdir(summaryDir); end
if ~exist(figDir,'dir'); mkdir(figDir); end

%% =========================== ANALYSIS SETUP ============================

% ------------------------------------------------------------------------
% Exact saved-result paths used:
%
% NE:
%   Stim_results.(animalID).LPadSol.(sleepCat).CBV_P_NE.Raw
%   Stim_results.(animalID).LPadSol.(sleepCat).GFP_P_NE.Raw
%
% ACh:
%   Stim_results.(animalID).RPadSol.(sleepCat).CBV_P_ACh.Raw
%   Stim_results.(animalID).RPadSol.(sleepCat).GFP_P_ACh.Raw
%
% No fallback. No alternate solenoid.
% ------------------------------------------------------------------------

analysisList = struct([]);

% ------------------------------------------------------------------------
% NE xcorr peak mode
% ------------------------------------------------------------------------
% If cfg.useNegativePeakForNE = true:
%   NE-CBV selected peak = most negative correlation
%
% If cfg.useNegativePeakForNE = false:
%   NE-CBV selected peak = most positive correlation
% ------------------------------------------------------------------------
if cfg.useNegativePeakForNE
    neXcorrMode = 'min';
else
    neXcorrMode = 'max';
end

analysisList(1).label       = 'NE';
analysisList(1).stimName    = 'LPadSol';
analysisList(1).signalField = 'NE';
analysisList(1).cbvField    = 'CBV_NE';
analysisList(1).color       = colNE;
analysisList(1).xcorrMode   = neXcorrMode;

analysisList(2).label       = 'ACh';
analysisList(2).stimName    = 'RPadSol';
analysisList(2).signalField = 'ACh';
analysisList(2).cbvField    = 'CBV_ACh';
analysisList(2).color       = colACh;
analysisList(2).xcorrMode   = 'max';   % max positive ACh-CBV correlation

%% =========================== MAIN LOOP =================================

AllPopulationResults = struct();

for aa = 1:numel(analysisList)

    A = analysisList(aa);
    animalResults = struct([]);
    rr = 0;

    for ii = 1:numel(animalIDs)

        animalID = animalIDs{ii};

        if ~isfield(Rstim,animalID)
            warning('Animal not found in Stim_results: %s',animalID);
            continue
        end

        animalSaveDir = fullfile(rootFolder,animalID,'CombinedImaging');
        if ~exist(animalSaveDir,'dir')
            animalSaveDir = summaryDir;
        end

        resultStub = matlab.lang.makeValidName(sprintf( ...
            '%s_%s_%s_%s_SavedStim_XCorr_Spearman', ...
            animalID,A.label,A.stimName,cfg.sleepCat));

        resultPath = fullfile(animalSaveDir,[resultStub '.mat']);

        if cfg.runAnalysis

            fprintf('\nAnalyzing saved results:\n');
            fprintf('Animal: %s\n',animalID);
            fprintf('Signal: %s\n',A.label);
            fprintf('Stim:   %s\n',A.stimName);
            fprintf('Cat:    %s\n',cfg.sleepCat);

            % -------------------------------------------------------------
            % This uses ONLY the exact requested saved-data path.
            %
            % NE:
            %   Stim_results.(animalID).LPadSol.(cfg.sleepCat).GFP_P_NE.Raw
            %   Stim_results.(animalID).LPadSol.(cfg.sleepCat).CBV_P_NE.Raw
            %
            % ACh:
            %   Stim_results.(animalID).RPadSol.(cfg.sleepCat).GFP_P_ACh.Raw
            %   Stim_results.(animalID).RPadSol.(cfg.sleepCat).CBV_P_ACh.Raw
            % -------------------------------------------------------------
            Rone = analyzeAnimalFromSavedStimResults( ...
                Rstim.(animalID),A,animalID,cfg);

            save(resultPath,'Rone');

        else

            if exist(resultPath,'file') ~= 2
                warning('Saved per-animal result not found: %s',resultPath);
                continue
            end

            tmp = load(resultPath,'Rone');
            Rone = tmp.Rone;
        end

        rr = rr + 1;
        animalResults(rr).animalID = animalID; %#ok<AGROW>
        animalResults(rr).R = Rone; %#ok<AGROW>
        animalResults(rr).stimNameUsed = A.stimName; %#ok<AGROW>
        animalResults(rr).categoryUsed = cfg.sleepCat; %#ok<AGROW>

    end

    if isempty(animalResults)
        warning('No usable animal results for %s.',A.label);
        continue
    end

    Pop = buildPopulationFromAnimalResults(animalResults,A,cfg);

    Pop.stimNameUsedByAnimal = table( ...
        string({animalResults.animalID})', ...
        string({animalResults.stimNameUsed})', ...
        string({animalResults.categoryUsed})', ...
        'VariableNames',{'AnimalID','StimNameUsed','CategoryUsed'});

    popStub = matlab.lang.makeValidName(sprintf( ...
        '%s_%s_%s_SavedStim_XCorr_Spearman_Population', ...
        A.label,A.stimName,cfg.sleepCat));

    save(fullfile(summaryDir,[popStub '.mat']),'Pop','animalResults','A','cfg');
    
    % Save selected lag/window table.
    writetable(Pop.lagWindowTable,fullfile(summaryDir,[popStub '_LagWindowTable.csv']));
    
    % Save full summary table.
    writetable(Pop.summaryTable,fullfile(summaryDir,[popStub '_SummaryTable.csv']));
    
    % Print lag/window table in command window.
    fprintf('\nSelected lag/window table for %s | %s | %s:\n', ...
        A.label,A.stimName,cfg.sleepCat);
    disp(Pop.lagWindowTable);
    
    makePopulationFigure(Pop,A,cfg,colCBV,colAnimal,colMean,figDir);

    AllPopulationResults.(A.label) = Pop;
end

save(fullfile(summaryDir,'SavedStim_XCorr_Spearman_AllPopulationResults.mat'), ...
    'AllPopulationResults','cfg','analysisList');

fprintf('\nDone. Saved outputs in:\n%s\n',summaryDir);
end

%% ========================================================================
%                          ONE ANIMAL ANALYSIS
% ========================================================================

function Rone = analyzeAnimalFromSavedStimResults(Ranimal,A,animalID,cfg)

%% ======================= CHECK REQUESTED SOLENOID =======================

if ~isfield(Ranimal,A.stimName)
    error('%s is missing solenoid field "%s". Available fields are: %s', ...
        animalID,A.stimName,strjoin(fieldnames(Ranimal),', '));
end

Ssol = Ranimal.(A.stimName);

fprintf('Searching exact saved category:\n');
fprintf('Ranimal.%s.%s\n',A.stimName,cfg.sleepCat);

[CBV_ACh, CBV_NE, NEraw, AChraw] = pullSolCategoryLocal(Ssol,cfg.sleepCat);

%% ======================= SELECT SIGNAL AND CBV ==========================

switch A.signalField
    case 'NE'
        signalMat = NEraw;
    case 'ACh'
        signalMat = AChraw;
    otherwise
        error('Unknown signal field: %s',A.signalField);
end

switch A.cbvField
    case 'CBV_NE'
        cbvMat = CBV_NE;
    case 'CBV_ACh'
        cbvMat = CBV_ACh;
    otherwise
        error('Unknown CBV field: %s',A.cbvField);
end

if isempty(signalMat) || isempty(cbvMat)
    error('%s | %s | Missing signal or CBV matrix from saved results.',animalID,A.label);
end

%% ======================= FORMAT MATRICES ================================

signalMat = ensureTrialsByTime(signalMat);
cbvMat    = ensureTrialsByTime(cbvMat);

nTrials = min(size(signalMat,1),size(cbvMat,1));
nSamp   = min(size(signalMat,2),size(cbvMat,2));

signalMat = signalMat(1:nTrials,1:nSamp);
cbvMat    = cbvMat(1:nTrials,1:nSamp);

tVec = buildTimeVec(nSamp,cfg.Fs,cfg.eventTimeZeroSec);

%% ======================= BASELINE CORRECTION ============================

% If saved results are already baseline-subtracted and you do not want
% another baseline correction, set cfg.baselineWin = [] in callback.
if ~isempty(cfg.baselineWin)
    signalMat = baselineCorrect(signalMat,tVec,cfg.baselineWin);
    cbvMat    = baselineCorrect(cbvMat,tVec,cfg.baselineWin);
end

%% ======================= GENERAL FILTERING ==============================

% Recommendation:
%   For xcorr, avoid median filter because it can create step edges/ripples.
%   Set useMedianFilterSignal = false and useMedianFilterCBV = false.
if cfg.useMedianFilterSignal
    signalMat = medfilt1(signalMat,cfg.medFiltWin,[],2,'omitnan','truncate');
end

if cfg.useMedianFilterCBV
    cbvMat = medfilt1(cbvMat,cfg.medFiltWin,[],2,'omitnan','truncate');
end

if cfg.useLowpass
    signalMat = lowpassMatrix(signalMat,cfg.Fs,cfg.lowpassCutoffHz,cfg.lowpassOrder);
    cbvMat    = lowpassMatrix(cbvMat,cfg.Fs,cfg.lowpassCutoffHz,cfg.lowpassOrder);
end

%% ======================= CROSS-CORRELATION ==============================

% calculateTrialXcorr will optionally smooth/detrend the trial traces
% before calculating xcorr, depending on cfg.smoothTracesForXcorr and
% cfg.detrendTracesForXcorr.
[xcTrial,lagSec] = calculateTrialXcorr(signalMat,cbvMat,tVec,cfg);

xcMean = mean(xcTrial,1,'omitnan');
xcCI   = calculateCI(xcTrial);

lagMask = lagSec >= cfg.lagSearchWin(1) & ...
          lagSec <= cfg.lagSearchWin(2) & ...
          isfinite(xcMean);

if ~any(lagMask)
    error('%s | %s | No valid xcorr points inside lagSearchWin = [%g %g].', ...
        animalID,A.label,cfg.lagSearchWin(1),cfg.lagSearchWin(2));
end

% ------------------------------------------------------------------------
% Smooth ONLY the mean xcorr curve used for peak detection.
% This prevents high-frequency ripple from controlling selected lag.
% ------------------------------------------------------------------------
if isfield(cfg,'smoothXcorrForPeak') && cfg.smoothXcorrForPeak
    peakSmoothWin = max(3,round(cfg.xcorrPeakSmoothSec * cfg.Fs));
    if mod(peakSmoothWin,2) == 0
        peakSmoothWin = peakSmoothWin + 1;
    end

    xcForPeak = smoothdata(xcMean,2,'gaussian',peakSmoothWin,'omitnan');
else
    xcForPeak = xcMean;
end

tmp = xcForPeak;
tmp(~lagMask) = NaN;

switch lower(A.xcorrMode)

    case 'min'
        % Most negative correlation
        [peakCorrDetected,peakIdx] = min(tmp);

    case 'max'
        % Most positive correlation
        [peakCorrDetected,peakIdx] = max(tmp);

    case 'absmax'
        % Largest magnitude correlation, positive or negative
        [~,peakIdx] = max(abs(tmp));
        peakCorrDetected = tmp(peakIdx);

    otherwise
        error('Unknown xcorr mode: %s. Use min, max, or absmax.',A.xcorrMode);
end

peakLagSec = lagSec(peakIdx);
peakCorrRaw = xcMean(peakIdx);


fprintf('%s | %s | xcorrMode = %s | selected lag = %.3f s | raw xcorr = %.3f | detected xcorr = %.3f\n', ...
    animalID,A.label,A.xcorrMode,peakLagSec,peakCorrRaw,peakCorrDetected);

%% ======================= FIXED SPEARMAN WINDOWS =========================

% ------------------------------------------------------------------------
% Direct fixed windows for Spearman feature extraction.
% XCorr is still calculated and plotted, but it is NOT used to select
% Spearman windows.
%
% Edit these windows directly here:
%   NE  signal window: fixedNEWin
%   ACh signal window: fixedAChWin
%   CBV window:        fixedCBVWin
% ------------------------------------------------------------------------

% fixedNEWin  = [0.2 1.2];
fixedNEWin  = [2.2 3.2];
fixedAChWin = [0.2 1.2];
fixedCBVWin = [1.2 2.2];

switch A.signalField
    case 'NE'
        signalWin = fixedNEWin;
    case 'ACh'
        signalWin = fixedAChWin;
    otherwise
        error('Unknown signal field for fixed window: %s',A.signalField);
end

cbvWin = fixedCBVWin;

% For table/metadata only
signalPeakTime = mean(signalWin);

CBVWindowShiftSec = NaN;
CBVWindowDirection = 'fixed_window';

fprintf('%s | %s | Fixed Spearman windows\n',animalID,A.label);
fprintf('  Signal window = %.3f to %.3f s\n',signalWin(1),signalWin(2));
fprintf('  CBV window    = %.3f to %.3f s\n',cbvWin(1),cbvWin(2));

signalFeature = calculateWindowMean(signalMat,tVec,signalWin);
cbvFeature    = calculateWindowMean(cbvMat,tVec,cbvWin);

% Mean traces for saving/plotting.
% This is needed because fixed-window mode no longer creates signalMeanTrace
% in the old peak-detection block.
signalMeanTrace = mean(signalMat,1,'omitnan');
cbvMeanTrace    = mean(cbvMat,1,'omitnan');

%% ======================= SPEARMAN CORRELATION ===========================

[rho,pval,nGood,xGood,yGood] = spearmanStats(signalFeature,cbvFeature);

% Linear fit only for visualization.
fitInfo = struct('slope',NaN,'intercept',NaN,'xLine',[],'yLine',[]);

if numel(xGood) >= 2 && range(xGood) > 0
    pf = polyfit(xGood,yGood,1);
    fitInfo.slope = pf(1);
    fitInfo.intercept = pf(2);
    fitInfo.xLine = linspace(min(xGood),max(xGood),100);
    fitInfo.yLine = polyval(pf,fitInfo.xLine);
end

%% ======================= SAVE OUTPUT STRUCTURE ==========================

Rone = struct();

Rone.animalID = animalID;
Rone.signalLabel = A.label;
Rone.stimName = A.stimName;
Rone.sleepCat = cfg.sleepCat;

Rone.Fs = cfg.Fs;
Rone.tVec = tVec;

Rone.signalMat = signalMat;
Rone.cbvMat = cbvMat;

Rone.mean.signal = signalMeanTrace;
Rone.mean.CBV = cbvMeanTrace;

Rone.ci.signal = calculateCI(signalMat);
Rone.ci.CBV = calculateCI(cbvMat);

% ---------------- XCorr output ----------------
Rone.xcorr.trial = xcTrial;
Rone.xcorr.lagSec = lagSec;
Rone.xcorr.mean = xcMean;
Rone.xcorr.ci = xcCI;

Rone.xcorr.meanForPeakDetection = xcForPeak;

Rone.xcorr.mode = A.xcorrMode;
Rone.xcorr.peakLagSec = peakLagSec;

Rone.xcorr.peakCorrRaw = peakCorrRaw;
Rone.xcorr.peakCorrDetected = peakCorrDetected;

% Keep old name for compatibility with older population code.
Rone.xcorr.peakCorr = peakCorrDetected;

Rone.xcorr.lagSearchWin = cfg.lagSearchWin;

if isfield(cfg,'smoothTracesForXcorr')
    Rone.xcorr.smoothTracesForXcorr = cfg.smoothTracesForXcorr;
end
if isfield(cfg,'xcorrTraceSmoothSec')
    Rone.xcorr.xcorrTraceSmoothSec = cfg.xcorrTraceSmoothSec;
end
if isfield(cfg,'detrendTracesForXcorr')
    Rone.xcorr.detrendTracesForXcorr = cfg.detrendTracesForXcorr;
end
if isfield(cfg,'smoothXcorrForPeak')
    Rone.xcorr.smoothXcorrForPeak = cfg.smoothXcorrForPeak;
end
if isfield(cfg,'xcorrPeakSmoothSec')
    Rone.xcorr.xcorrPeakSmoothSec = cfg.xcorrPeakSmoothSec;
end

% ---------------- Spearman output ----------------
Rone.spearman.windowMode = 'fixed';
Rone.spearman.signalPeakTime = signalPeakTime;
Rone.spearman.signalWin = signalWin;
Rone.spearman.CBVWin = cbvWin;

% XCorr lag is still saved, but it is not used for Spearman windows.
Rone.spearman.peakLagSec = peakLagSec;
Rone.spearman.CBVWindowShiftSec = CBVWindowShiftSec;
Rone.spearman.CBVWindowDirection = CBVWindowDirection;
Rone.spearman.signalFeature = signalFeature;
Rone.spearman.CBVFeature = cbvFeature;

Rone.spearman.rho = rho;
Rone.spearman.p = pval;
Rone.spearman.nTrials = nGood;
Rone.spearman.xGood = xGood;
Rone.spearman.yGood = yGood;
Rone.spearman.fit = fitInfo;

end

%% ========================================================================
%                       POPULATION RESULT STRUCTURE
% ========================================================================
function Pop = buildPopulationFromAnimalResults(animalResults,A,cfg)

nA = numel(animalResults);

Pop = struct();
Pop.label = A.label;
Pop.stimName = A.stimName;
Pop.sleepCat = cfg.sleepCat;

Pop.animalIDs = cell(nA,1);
Pop.rho = nan(nA,1);
Pop.pAnimal = nan(nA,1);
Pop.nTrials = nan(nA,1);
Pop.peakLagSec = nan(nA,1);
Pop.peakCorr = nan(nA,1);
Pop.signalPeakTime = nan(nA,1);
Pop.signalWin = nan(nA,2);
Pop.CBVWin = nan(nA,2);
Pop.CBVWindowShiftSec = nan(nA,1);
Pop.CBVWindowDirection = strings(nA,1);

Pop.spearmanFit = struct( ...
    'animalID',cell(nA,1), ...
    'rho',cell(nA,1), ...
    'p',cell(nA,1), ...
    'xGood',cell(nA,1), ...
    'yGood',cell(nA,1), ...
    'xLine',cell(nA,1), ...
    'yLine',cell(nA,1), ...
    'slope',cell(nA,1), ...
    'intercept',cell(nA,1));

signalMeans = [];
cbvMeans = [];
xcMeans = [];

for i = 1:nA

    R = animalResults(i).R;

    Pop.animalIDs{i} = R.animalID;
    Pop.rho(i) = R.spearman.rho;
    Pop.pAnimal(i) = R.spearman.p;
    Pop.nTrials(i) = R.spearman.nTrials;
    Pop.peakLagSec(i) = R.xcorr.peakLagSec;
    Pop.peakCorr(i) = R.xcorr.peakCorr;
    Pop.signalPeakTime(i) = R.spearman.signalPeakTime;
    Pop.signalWin(i,:) = R.spearman.signalWin;
    Pop.CBVWin(i,:) = R.spearman.CBVWin;

    if isfield(R.spearman,'CBVWindowShiftSec')
        Pop.CBVWindowShiftSec(i) = R.spearman.CBVWindowShiftSec;
    else
        Pop.CBVWindowShiftSec(i) = -R.xcorr.peakLagSec;
    end

    if isfield(R.spearman,'CBVWindowDirection')
        Pop.CBVWindowDirection(i) = string(R.spearman.CBVWindowDirection);
    else
        if R.xcorr.peakLagSec < 0
            Pop.CBVWindowDirection(i) = "delayed";
        elseif R.xcorr.peakLagSec > 0
            Pop.CBVWindowDirection(i) = "advanced";
        else
            Pop.CBVWindowDirection(i) = "no_shift";
        end
    end

    Pop.spearmanFit(i).animalID = R.animalID;
    Pop.spearmanFit(i).rho = R.spearman.rho;
    Pop.spearmanFit(i).p = R.spearman.p;

    if isfield(R.spearman,'xGood')
        Pop.spearmanFit(i).xGood = R.spearman.xGood(:);
    else
        Pop.spearmanFit(i).xGood = [];
    end

    if isfield(R.spearman,'yGood')
        Pop.spearmanFit(i).yGood = R.spearman.yGood(:);
    else
        Pop.spearmanFit(i).yGood = [];
    end

    if isfield(R.spearman,'fit') && isfield(R.spearman.fit,'xLine')
        Pop.spearmanFit(i).xLine = R.spearman.fit.xLine(:);
    else
        Pop.spearmanFit(i).xLine = [];
    end

    if isfield(R.spearman,'fit') && isfield(R.spearman.fit,'yLine')
        Pop.spearmanFit(i).yLine = R.spearman.fit.yLine(:);
    else
        Pop.spearmanFit(i).yLine = [];
    end

    if isfield(R.spearman,'fit') && isfield(R.spearman.fit,'slope')
        Pop.spearmanFit(i).slope = R.spearman.fit.slope;
    else
        Pop.spearmanFit(i).slope = NaN;
    end

    if isfield(R.spearman,'fit') && isfield(R.spearman.fit,'intercept')
        Pop.spearmanFit(i).intercept = R.spearman.fit.intercept;
    else
        Pop.spearmanFit(i).intercept = NaN;
    end

    signalMeans = [signalMeans; R.mean.signal]; %#ok<AGROW>
    cbvMeans    = [cbvMeans; R.mean.CBV]; %#ok<AGROW>
    xcMeans     = [xcMeans; R.xcorr.mean]; %#ok<AGROW>
end

Pop.tVec = animalResults(1).R.tVec;
Pop.lagSec = animalResults(1).R.xcorr.lagSec;

Pop.trace.signalAnimalMeans = signalMeans;
Pop.trace.CBVAnimalMeans = cbvMeans;
Pop.trace.xcorrAnimalMeans = xcMeans;

Pop.trace.signalMean = mean(signalMeans,1,'omitnan');
Pop.trace.CBVMean = mean(cbvMeans,1,'omitnan');
Pop.trace.xcorrMean = mean(xcMeans,1,'omitnan');

Pop.trace.signalCI = calculateCI(signalMeans);
Pop.trace.CBVCI = calculateCI(cbvMeans);
Pop.trace.xcorrCI = calculateCI(xcMeans);

good = isfinite(Pop.rho);

if nnz(good) >= 2
    [~,p,ci,stats] = ttest(Pop.rho(good),0);

    Pop.ttestAgainstZero.h = p < 0.05;
    Pop.ttestAgainstZero.p = p;
    Pop.ttestAgainstZero.ci = ci;
    Pop.ttestAgainstZero.tstat = stats.tstat;
    Pop.ttestAgainstZero.df = stats.df;
    Pop.ttestAgainstZero.sd = stats.sd;
else
    Pop.ttestAgainstZero.h = NaN;
    Pop.ttestAgainstZero.p = NaN;
    Pop.ttestAgainstZero.ci = [NaN NaN];
    Pop.ttestAgainstZero.tstat = NaN;
    Pop.ttestAgainstZero.df = NaN;
    Pop.ttestAgainstZero.sd = NaN;
end

Pop.summaryTable = table( ...
    string(Pop.animalIDs), ...
    repmat(string(A.label),nA,1), ...
    repmat(string(A.stimName),nA,1), ...
    repmat(string(cfg.sleepCat),nA,1), ...
    Pop.peakLagSec, ...
    Pop.CBVWindowShiftSec, ...
    Pop.CBVWindowDirection, ...
    Pop.peakCorr, ...
    Pop.signalPeakTime, ...
    Pop.signalWin(:,1), ...
    Pop.signalWin(:,2), ...
    Pop.CBVWin(:,1), ...
    Pop.CBVWin(:,2), ...
    Pop.rho, ...
    Pop.pAnimal, ...
    Pop.nTrials, ...
    'VariableNames', { ...
    'AnimalID', ...
    'Signal', ...
    'StimName', ...
    'Category', ...
    'SelectedLagSec', ...
    'CBVWindowShiftSec', ...
    'CBVWindowDirection', ...
    'SelectedXCorrValue', ...
    'SignalPeakTimeSec', ...
    'SignalWinStartSec', ...
    'SignalWinEndSec', ...
    'CBVWinStartSec', ...
    'CBVWinEndSec', ...
    'SpearmanRho', ...
    'AnimalP', ...
    'NTrials'});

% Separate table just for lag/window selection.
Pop.lagWindowTable = Pop.summaryTable(:,{ ...
    'AnimalID', ...
    'Signal', ...
    'StimName', ...
    'Category', ...
    'SelectedLagSec', ...
    'CBVWindowShiftSec', ...
    'CBVWindowDirection', ...
    'SelectedXCorrValue', ...
    'SignalPeakTimeSec', ...
    'SignalWinStartSec', ...
    'SignalWinEndSec', ...
    'CBVWinStartSec', ...
    'CBVWinEndSec'});

end

%% ========================================================================
%                              FIGURE
% ========================================================================
function makePopulationFigure(Pop,A,cfg,colCBV,colAnimal,colMean,figDir)

figH = figure('Color','w','Position',[100 100 900 1200]);
tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

% ========================================================================
% Panel 1: mean traces
% ========================================================================
ax = nexttile(tlo); hold(ax,'on');

yyaxis(ax,'left');
plotCI(ax,Pop.tVec,Pop.trace.CBVMean,Pop.trace.CBVCI,colCBV,0.16);
hCBV = plot(ax,Pop.tVec,Pop.trace.CBVMean,'-','Color',colCBV, ...
    'LineWidth',cfg.meanLW,'DisplayName','CBV');
ylabel(ax,'CBV \DeltaF/F (%)');
ax.YAxis(1).Color = colCBV;

if ~isempty(cfg.traceYLimLeft)
    ylim(ax,cfg.traceYLimLeft);
end

yyaxis(ax,'right');
plotCI(ax,Pop.tVec,Pop.trace.signalMean,Pop.trace.signalCI,A.color,0.16);
hSig = plot(ax,Pop.tVec,Pop.trace.signalMean,'-','Color',A.color, ...
    'LineWidth',cfg.meanLW,'DisplayName',A.label);
ylabel(ax,sprintf('%s \\DeltaF/F (%%)',A.label));
ax.YAxis(2).Color = A.color;
if ~isempty(cfg.traceYLimRight)
    ylim(ax,cfg.traceYLimRight);
end

xline(ax,0,'k--','HandleVisibility','off');
xlim(ax,cfg.plotWin);
xlabel(ax,'Peri-stimulus time (s)');
title(ax,sprintf('%s %s: mean response ± 95%% CI',A.label,A.stimName));
legend(ax,[hCBV hSig],{'CBV',A.label},'Location','best','Box','off');
styleAxis(ax,cfg);
axis(ax,'square');

% ========================================================================
% Panel 2: cross-correlation
% ========================================================================
ax = nexttile(tlo); hold(ax,'on');

% Smooth only the plotted population xcorr for visualization.
% This does NOT change the saved per-animal peak lag calculations.
if isfield(cfg,'smoothXcorrPlot') && cfg.smoothXcorrPlot
    smoothWin = max(3,round(cfg.smoothXcorrPlotSec * cfg.Fs));
    if mod(smoothWin,2) == 0
        smoothWin = smoothWin + 1;
    end

    xcMeanPlot = movmean(Pop.trace.xcorrMean,smoothWin,'omitnan');
    xcCIPlot   = movmean(Pop.trace.xcorrCI,smoothWin,'omitnan');
else
    xcMeanPlot = Pop.trace.xcorrMean;
    xcCIPlot   = Pop.trace.xcorrCI;
end

% ------------------------------------------------------------------------
% Error shading: lighter than mean line, but not too faint
% ------------------------------------------------------------------------
xcShadeColor = A.color + 0.45*(1 - A.color);

plotCI(ax,Pop.lagSec,xcMeanPlot,xcCIPlot,xcShadeColor,0.45);

hXcorr = plot(ax,Pop.lagSec,xcMeanPlot,'-', ...
    'Color',A.color, ...
    'LineWidth',cfg.meanLW, ...
    'DisplayName',sprintf('%s-CBV mean xcorr',A.label));

% ------------------------------------------------------------------------
% Calculate peak lag from the plotted population mean xcorr curve
% ------------------------------------------------------------------------
lagMaskPop = Pop.lagSec >= cfg.lagSearchWin(1) & ...
             Pop.lagSec <= cfg.lagSearchWin(2) & ...
             isfinite(xcMeanPlot);

tmpPop = xcMeanPlot;
tmpPop(~lagMaskPop) = NaN;

switch lower(A.xcorrMode)

    case 'min'
        [popPeakCorr,popPeakIdx] = min(tmpPop);

    case 'max'
        [popPeakCorr,popPeakIdx] = max(tmpPop);

    case 'absmax'
        [~,popPeakIdx] = max(abs(tmpPop));
        popPeakCorr = tmpPop(popPeakIdx);

    otherwise
        error('Unknown xcorr mode: %s. Use min, max, or absmax.',A.xcorrMode);
end

popPeakLagSec = Pop.lagSec(popPeakIdx);

% ------------------------------------------------------------------------
% Reference lines: solid only, no dashed/dotted lines
% ------------------------------------------------------------------------
xline(ax,0, ...
    'Color','k', ...
    'LineWidth',1.0, ...
    'HandleVisibility','off');

xline(ax,popPeakLagSec, ...
    'Color',[0.3 0.3 0.3], ...
    'LineWidth',1.5, ...
    'HandleVisibility','off');

xlabel(ax,'Lag (s)');
ylabel(ax,'Correlation coefficient');

% ------------------------------------------------------------------------
% X-axis: tick every 1 s, label every 2 s
% ------------------------------------------------------------------------
xlim(ax,[-cfg.maxLagSec cfg.maxLagSec]);

xt = -cfg.maxLagSec:1:cfg.maxLagSec;
xticks(ax,xt);

xtLab = strings(size(xt));
xtLab(mod(xt,2) == 0) = string(xt(mod(xt,2) == 0));
xticklabels(ax,xtLab);

% ------------------------------------------------------------------------
% Y-axis limits and ticks: ticks every 0.1
% ------------------------------------------------------------------------
if ~isempty(cfg.xcorrYLim)
    ylim(ax,cfg.xcorrYLim);
end

yl = ylim(ax);
yt = floor(yl(1)*10)/10 : 0.1 : ceil(yl(2)*10)/10;
yticks(ax,yt);

title(ax,sprintf('%s-CBV population mean xcorr | peak lag = %.2f s | r = %.3f', ...
    A.label,popPeakLagSec,popPeakCorr));

legend(ax,hXcorr,sprintf('%s-CBV mean xcorr',A.label), ...
    'Location','best', ...
    'Box','off');

styleAxis(ax,cfg);
axis(ax,'square');

% ========================================================================
% Panel 3: actual Spearman fit lines across trials
% ========================================================================
ax = nexttile(tlo); hold(ax,'on');

allX = [];
allY = [];

for i = 1:numel(Pop.animalIDs)

    fitInfo = Pop.spearmanFit(i);

    if isfield(fitInfo,'xLine') && ~isempty(fitInfo.xLine) && ...
       isfield(fitInfo,'yLine') && ~isempty(fitInfo.yLine)

        plot(ax,fitInfo.xLine,fitInfo.yLine,'-', ...
            'Color',colAnimal, ...
            'LineWidth',1.5, ...
            'HandleVisibility','off');

        allX = [allX; fitInfo.xGood(:)]; %#ok<AGROW>
        allY = [allY; fitInfo.yGood(:)]; %#ok<AGROW>
    end
end

% Mean fit line using all trial features pooled across animals.
good = isfinite(allX) & isfinite(allY);

if nnz(good) >= 3 && range(allX(good)) > 0
    pFit = polyfit(allX(good),allY(good),1);
    xMeanLine = linspace(min(allX(good)),max(allX(good)),100);
    yMeanLine = polyval(pFit,xMeanLine);

    plot(ax,xMeanLine,yMeanLine,'-', ...
        'Color',colMean, ...
        'LineWidth',cfg.meanLW, ...
        'DisplayName','Mean fit');
end

xlabel(ax,sprintf('%s mean response',A.label));
ylabel(ax,'CBV mean response');
if ~isempty(cfg.spearmanXLim)
    xlim(ax,cfg.spearmanXLim);
end

if ~isempty(cfg.spearmanYLim)
    ylim(ax,cfg.spearmanYLim);
end

title(ax,sprintf('Trial Spearman fits | mean rho = %.3f | t-test vs 0: p = %.3g', ...
    mean(Pop.rho,'omitnan'),Pop.ttestAgainstZero.p));

legend(ax,'Location','best','Box','off');
styleAxis(ax,cfg);
axis(ax,'square');

sgtitle(tlo,sprintf('%s | %s | %s | saved Stim\\_results', ...
    A.label,A.stimName,Pop.sleepCat), ...
    'FontName',cfg.fontName,'FontSize',cfg.fontSizeTitle+2,'FontWeight','bold');

if cfg.saveFigs
    stub = matlab.lang.makeValidName(sprintf( ...
        '%s_%s_%s_SavedStim_XCorr_Spearman_3x1', ...
        A.label,A.stimName,Pop.sleepCat));

    print(figH,fullfile(figDir,[stub '.pdf']),'-dpdf','-vector','-bestfit');
    print(figH,fullfile(figDir,[stub '.png']),'-dpng','-r300');
    savefig(figH,fullfile(figDir,[stub '.fig']));
end

end


%% ========================================================================
%                          SAVED RESULT PULLING
% ========================================================================

function [CBV_ACh, CBV_NE, NEraw, AChraw] = pullSolCategoryLocal(Ssol,catName)

CBV_ACh = [];
CBV_NE  = [];
NEraw   = [];
AChraw  = [];

if ~isstruct(Ssol)
    error('Input Ssol is not a struct.');
end

% ------------------------------------------------------------------------
% Select category exactly.
%
% Examples:
%   Ssol.All
%   Ssol.Awake
%   Ssol.NREM
%   Ssol.REM
%   Ssol.NREM_nW
%   Ssol.REM_nW
%   Ssol.NREM_W
%   Ssol.REM_W
%
% No fallback.
% ------------------------------------------------------------------------
if isfield(Ssol,catName)
    SS = Ssol.(catName);
else
    error('Requested category "%s" not found. Available categories are: %s', ...
        catName,strjoin(fieldnames(Ssol),', '));
end

% ------------------------------------------------------------------------
% Pull exact saved-result fields.
%
% NE path:
%   Ssol.(catName).CBV_P_NE.Raw
%   Ssol.(catName).GFP_P_NE.Raw
%
% ACh path:
%   Ssol.(catName).CBV_P_ACh.Raw
%   Ssol.(catName).GFP_P_ACh.Raw
% ------------------------------------------------------------------------
CBV_NE  = getSavedRawMatrix(SS,'CBV_P_NE');
NEraw   = getSavedRawMatrix(SS,'GFP_P_NE');

CBV_ACh = getSavedRawMatrix(SS,'CBV_P_ACh');
AChraw  = getSavedRawMatrix(SS,'GFP_P_ACh');

end

function X = getSavedRawMatrix(SS,fieldName)

if ~isstruct(SS)
    error('Selected category is not a struct.');
end

if ~isfield(SS,fieldName)
    error('Missing field "%s" inside selected category. Available fields are: %s', ...
        fieldName,strjoin(fieldnames(SS),', '));
end

node = SS.(fieldName);

if isstruct(node)
    if isfield(node,'Raw') && isnumeric(node.Raw)
        X = node.Raw;
        return
    else
        error('Field "%s" exists but does not contain numeric .Raw.',fieldName);
    end
elseif isnumeric(node)
    X = node;
    return
else
    error('Field "%s" exists but is not numeric or struct.',fieldName);
end

end
%% ========================================================================
%                              NUMERIC HELPERS
% ========================================================================

function X = ensureTrialsByTime(X)

if isempty(X)
    return
end

% Expected saved results are usually trials x time.
% If matrix looks time x trials, transpose it.
% 30 s at 30 Hz is around 900 samples, so the time dimension is usually larger.
if size(X,1) > size(X,2)
    X = X';
end

end

function t = buildTimeVec(nSamp,Fs,eventTimeZeroSec)

t = (0:nSamp-1)./Fs - eventTimeZeroSec;

end

function X = baselineCorrect(X,tVec,win)

if isempty(X) || isempty(win)
    return
end

mask = tVec >= win(1) & tVec <= win(2);

if ~any(mask)
    warning('Baseline window does not overlap time vector. Skipping baseline correction.');
    return
end

base = mean(X(:,mask),2,'omitnan');
X = X - base;

end

function X = lowpassMatrix(X,Fs,cutoffHz,order)

if isempty(X)
    return
end

[b,a] = butter(order,cutoffHz/(Fs/2),'low');

for i = 1:size(X,1)
    xi = X(i,:);
    good = isfinite(xi);

    if nnz(good) > 3*max(numel(a),numel(b))
        xiFill = fillmissing(xi,'linear','EndValues','nearest');
        X(i,:) = filtfilt(b,a,xiFill);
    end
end

end

function feat = calculateWindowMean(X,tVec,win)

mask = tVec >= win(1) & tVec <= win(2);

if ~any(mask)
    warning('Feature window %.2f to %.2f s does not overlap tVec.',win(1),win(2));
    feat = nan(size(X,1),1);
    return
end

feat = mean(X(:,mask),2,'omitnan');

end

function [rho,pval,nGood,xGood,yGood] = spearmanStats(x,y)

x = x(:);
y = y(:);

n = min(numel(x),numel(y));
x = x(1:n);
y = y(1:n);

good = isfinite(x) & isfinite(y);
xGood = x(good);
yGood = y(good);

nGood = numel(xGood);

if nGood >= 3
    [rho,pval] = corr(xGood,yGood,'Type','Spearman','Rows','complete');
else
    rho = NaN;
    pval = NaN;
end

end

function [xcTrial,lagSec] = calculateTrialXcorr(signalMat,cbvMat,tVec,cfg)

keepT = tVec >= cfg.xcorrWin(1) & tVec <= cfg.xcorrWin(2);

signalX = signalMat(:,keepT);
cbvX    = cbvMat(:,keepT);

maxLagSamples = round(cfg.maxLagSec*cfg.Fs);

xcTrial = [];
lagSec = [];

% ------------------------------------------------------------------------
% Smooth trial traces before xcorr.
% This removes fast ripple/ringing from ACh-CBV xcorr.
% It does not change the original mean-response trace or Spearman features.
% ------------------------------------------------------------------------
if isfield(cfg,'smoothTracesForXcorr') && cfg.smoothTracesForXcorr
    smoothWin = max(3,round(cfg.xcorrTraceSmoothSec * cfg.Fs));
    if mod(smoothWin,2) == 0
        smoothWin = smoothWin + 1;
    end

    signalX = smoothdata(signalX,2,'gaussian',smoothWin,'omitnan');
    cbvX    = smoothdata(cbvX,2,'gaussian',smoothWin,'omitnan');
end

for tt = 1:size(signalX,1)

    sigTrace = signalX(tt,:);
    cbvTrace = cbvX(tt,:);

    good = isfinite(sigTrace) & isfinite(cbvTrace);

    sigTrace = sigTrace(good);
    cbvTrace = cbvTrace(good);

    if numel(sigTrace) < 5
        continue
    end

    % Remove slow linear drift within the xcorr window.
    if isfield(cfg,'detrendTracesForXcorr') && cfg.detrendTracesForXcorr
        sigTrace = detrend(sigTrace);
        cbvTrace = detrend(cbvTrace);
    else
        sigTrace = sigTrace - mean(sigTrace,'omitnan');
        cbvTrace = cbvTrace - mean(cbvTrace,'omitnan');
    end

    if std(sigTrace,'omitnan') == 0 || std(cbvTrace,'omitnan') == 0
        continue
    end

    % xcorr(signal, CBV)
    % Negative lag usually means CBV is delayed relative to signal.
    [xcThis,lagSamples] = xcorr(sigTrace,cbvTrace,maxLagSamples,'coeff');

    if isempty(lagSec)
        lagSec = lagSamples ./ cfg.Fs;
    end

    xcTrial = [xcTrial; xcThis(:)']; %#ok<AGROW>
end

if isempty(xcTrial)
    xcTrial = nan(1,2*maxLagSamples+1);
    lagSec = (-maxLagSamples:maxLagSamples)./cfg.Fs;
end

end

% function ci = calculateCI(X)
% 
% if isempty(X)
%     ci = [];
%     return
% end
% 
% n = sum(isfinite(X),1);
% sd = std(X,0,1,'omitnan');
% 
% ci = nan(size(sd));
% 
% good = n >= 2;
% tcrit = nan(size(sd));
% tcrit(good) = tinv(0.975,n(good)-1);
% 
% ci(good) = tcrit(good) .* sd(good) ./ sqrt(n(good));
% 
% end
function ci = calculateCI(X)

if isempty(X)
    sem = [];
    return
end

n = sum(isfinite(X),1);
sd = std(X,0,1,'omitnan');

sem = nan(size(sd));
good = n >= 2;

sem(good) = sd(good) ./ sqrt(n(good));
ci= sem;
end
%% ========================================================================
%                              PLOT HELPERS
% ========================================================================

function plotCI(ax,x,m,ci,col,alphaVal)

if isempty(ci)
    return
end

x = x(:)';
m = m(:)';
ci = ci(:)';

lo = m - ci;
hi = m + ci;

good = isfinite(x) & isfinite(lo) & isfinite(hi);

if nnz(good) < 2
    return
end

patch(ax,[x(good) fliplr(x(good))], ...
    [lo(good) fliplr(hi(good))], ...
    col, ...
    'FaceAlpha',alphaVal, ...
    'EdgeColor','none', ...
    'HandleVisibility','off');

end

function styleAxis(ax,cfg)

set(ax,'FontName',cfg.fontName, ...
    'FontSize',cfg.fontSizeAx, ...
    'TickDir','out', ...
    'LineWidth',1);

box(ax,'off');
grid(ax,'off');

end