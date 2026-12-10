function [PSDSummaryTable, PSDStatsTable, figHandles] = PlotPSD_Turner2023Style( ...
    rootFolder, FP_animalIDs, SpectralResults, varargin)
% PlotPSD_Turner2023Style
% -------------------------------------------------------------------------
% Makes Turner-2023-style PSD figures for your data.
%
% Figure layout for each signal:
%   2 x 2 layout
%
%   Panel 1: Full PSD spectrum
%   Panel 2: 0.02 Hz band PSD
%            default states: Alert, Asleep, All, Stim
%            These are the 15-min states.
%
%   Panel 3: 0.10 Hz band PSD
%            default states: Rest, NREM, REM, Alert, Asleep, All, Stim
%
%   Panel 4: 0.35 Hz band PSD
%            default states: Rest, NREM, REM, Alert, Asleep, All, Stim
%
% DEFAULT PSD SIGNALS:
%   NE
%   ACh
%   Pupil
%   CBV_NE
%
% NOTE:
%   CBV_ACh is intentionally not included by default.
%   CBV_NE is taken from S1_mean of NE_CBV_vs_NE_GFP.
%
% STATS:
%   Plots show raw PSD values.
%   Paired t-tests and signrank are run on log10(PSD) by default.
%
% DEFAULT COMPARISONS:
%
% 0.02 Hz band:
%   Asleep vs Alert
%   All    vs Alert
%   Stim   vs Alert
%
% 0.10 Hz band:
%   NREM   vs Rest
%   REM    vs Rest
%   NREM   vs REM
%   Asleep vs Alert
%   All    vs Alert
%   Stim   vs Alert
%
% 0.35 Hz band:
%   NREM   vs Rest
%   REM    vs Rest
%   NREM   vs REM
%   Asleep vs Alert
%   All    vs Alert
%   Stim   vs Alert
%
% OUTPUTS:
%   PSDSummaryTable - animal-level PSD values
%   PSDStatsTable   - paired stats table
%   figHandles      - figure handles, one per PSD signal
%
% Example:
% [PSDSummaryTable, PSDStatsTable, figHandles] = PlotPSD_Turner2023Style( ...
%     rootFolder, FP_animalIDs, SpectralResults, ...
%     'saveFigs', true);
% -------------------------------------------------------------------------

%% Parse inputs
p = inputParser;

addParameter(p,'saveFigs',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'fontName','Arial',@(s)ischar(s)||isstring(s));
addParameter(p,'fontSize',14,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'lineWidth',2,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'dotSize',50,@(x)isnumeric(x)&&isscalar(x));

% PSD signals to plot
addParameter(p,'psdSignalsToPlot',{'NE','ACh','Pupil','CBV_NE'}, ...
    @(x)iscell(x)||isstring(x)||ischar(x));

% Spectrum plotting range
addParameter(p,'fpass',[0.001 1],@(x)isnumeric(x)&&numel(x)==2);

% Frequency bands
addParameter(p,'lowBand',[0.015 0.025],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'midBand',[0.095 0.105],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'highBand',[0.30 0.40],@(x)isnumeric(x)&&numel(x)==2);

addParameter(p,'lowBandLabel','0.01-0.03 Hz',@(s)ischar(s)||isstring(s));
addParameter(p,'midBandLabel','0.08-0.12 Hz',@(s)ischar(s)||isstring(s));
addParameter(p,'highBandLabel','0.30-0.40 Hz',@(s)ischar(s)||isstring(s));

% 15-min states only for 0.02 Hz
addParameter(p,'lowBandStates',{'Alert','Asleep','All','Stim'},@(x)iscell(x)||isstring(x));

% All states for 0.10 Hz
addParameter(p,'midBandStates',{'Rest','NREM','REM','Alert','Asleep','All','Stim'},@(x)iscell(x)||isstring(x));

% All states for 0.35 Hz
addParameter(p,'highBandStates',{'Rest','NREM','REM','Alert','Asleep','All','Stim'},@(x)iscell(x)||isstring(x));

% States shown in spectrum panel
addParameter(p,'spectrumStates',{'Alert','Asleep','All','Stim','Rest','NREM','REM'},@(x)iscell(x)||isstring(x));

defaultLowComparisons = {
    'Asleep','Alert'
    'All',   'Alert'
    'Stim',  'Alert'
    };

defaultMidComparisons = {
    'NREM',  'Rest'
    'REM',   'Rest'
    'NREM',  'REM'
    'Asleep','Alert'
    'All',   'Alert'
    'Stim',  'Alert'
    };

defaultHighComparisons = {
    'NREM',  'Rest'
    'REM',   'Rest'
    'NREM',  'REM'
    'Asleep','Alert'
    'All',   'Alert'
    'Stim',  'Alert'
    };

addParameter(p,'lowBandComparisons',defaultLowComparisons,@(x)iscell(x)&&size(x,2)==2);
addParameter(p,'midBandComparisons',defaultMidComparisons,@(x)iscell(x)&&size(x,2)==2);
addParameter(p,'highBandComparisons',defaultHighComparisons,@(x)iscell(x)&&size(x,2)==2);

% Stats
addParameter(p,'useLogStats',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'minAnimalsForStats',3,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'runSignrank',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'applyFDR',true,@(x)islogical(x)||isnumeric(x));

% Spectrum error
addParameter(p,'showError',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'errorMode','sem',@(s)ischar(s)||isstring(s)); % 'sem' or 'ci95'
addParameter(p,'errorAlpha',0.18,@(x)isnumeric(x)&&isscalar(x));

% Stats stars
addParameter(p,'showStatsStars',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'starPColumn','p_ttest_FDR',@(s)ischar(s)||isstring(s));
addParameter(p,'hideNS',true,@(x)islogical(x)||isnumeric(x));

% Labels
addParameter(p,'useCaMKIIaNames',false,@(x)islogical(x)||isnumeric(x));

parse(p,varargin{:});
opt = p.Results;

if ischar(opt.psdSignalsToPlot) || isstring(opt.psdSignalsToPlot)
    psdSignalsToPlot = cellstr(opt.psdSignalsToPlot);
else
    psdSignalsToPlot = cellstr(opt.psdSignalsToPlot);
end

opt.lowBandStates = cellstr(opt.lowBandStates);
opt.midBandStates = cellstr(opt.midBandStates);
opt.highBandStates = cellstr(opt.highBandStates);
opt.spectrumStates = cellstr(opt.spectrumStates);

opt.lowBandLabel = char(opt.lowBandLabel);
opt.midBandLabel = char(opt.midBandLabel);
opt.highBandLabel = char(opt.highBandLabel);

opt.errorMode = lower(char(opt.errorMode));
opt.starPColumn = char(opt.starPColumn);

signalDefs = getSignalPSDDefs();

saveDir = fullfile(rootFolder,'PSD_Turner2023Style');
if ~exist(saveDir,'dir')
    mkdir(saveDir);
end

stateColor = getStateColors();

%% ------------------------------------------------------------------------
% Build summary table
% -------------------------------------------------------------------------
rows = {};

for ssig = 1:numel(psdSignalsToPlot)
    sigName = psdSignalsToPlot{ssig};

    if ~isfield(signalDefs,sigName)
        warning('PSD signal %s is not defined. Skipping.', sigName);
        continue
    end

    def = signalDefs.(sigName);

    for ss = 1:numel(opt.spectrumStates)
        stateName = opt.spectrumStates{ss};

        for aa = 1:numel(FP_animalIDs)
            animalID = FP_animalIDs{aa};

            [f, psdVal] = getAnimalPSD(SpectralResults, animalID, ...
                def.pairKey, def.whichPSD, stateName);

            if isempty(f) || isempty(psdVal)
                continue
            end

            lowVal  = extractBandMean(f,psdVal,opt.lowBand(1),opt.lowBand(2));
            midVal  = extractBandMean(f,psdVal,opt.midBand(1),opt.midBand(2));
            highVal = extractBandMean(f,psdVal,opt.highBand(1),opt.highBand(2));

            lowStats  = getPSDStatsValue(lowVal,opt.useLogStats);
            midStats  = getPSDStatsValue(midVal,opt.useLogStats);
            highStats = getPSDStatsValue(highVal,opt.useLogStats);

            rows(end+1,:) = {sigName, animalID, stateName, opt.lowBandLabel, ...
                opt.lowBand(1), opt.lowBand(2), lowVal, lowStats}; %#ok<AGROW>

            rows(end+1,:) = {sigName, animalID, stateName, opt.midBandLabel, ...
                opt.midBand(1), opt.midBand(2), midVal, midStats}; %#ok<AGROW>

            rows(end+1,:) = {sigName, animalID, stateName, opt.highBandLabel, ...
                opt.highBand(1), opt.highBand(2), highVal, highStats}; %#ok<AGROW>
        end
    end
end

if isempty(rows)
    PSDSummaryTable = table();
    PSDStatsTable = table();
    figHandles = gobjects(0);
    warning('No PSD values found. Check signal names, states, and SpectralResults.');
    return
end

PSDSummaryTable = cell2table(rows, ...
    'VariableNames', {'Signal','AnimalID','State','FrequencyBand','FreqLow','FreqHigh','ValueRaw','ValueForStats'});

%% ------------------------------------------------------------------------
% Run stats
% -------------------------------------------------------------------------
statRows = {};

for ssig = 1:numel(psdSignalsToPlot)
    sigName = psdSignalsToPlot{ssig};

    % 0.02 Hz band stats
    for cc = 1:size(opt.lowBandComparisons,1)
        state1 = opt.lowBandComparisons{cc,1};
        state2 = opt.lowBandComparisons{cc,2};

        statRows = addOneStatsRow(statRows, PSDSummaryTable, sigName, ...
            opt.lowBandLabel, state1, state2, opt.minAnimalsForStats, opt.runSignrank);
    end

    % 0.10 Hz band stats
    for cc = 1:size(opt.midBandComparisons,1)
        state1 = opt.midBandComparisons{cc,1};
        state2 = opt.midBandComparisons{cc,2};

        statRows = addOneStatsRow(statRows, PSDSummaryTable, sigName, ...
            opt.midBandLabel, state1, state2, opt.minAnimalsForStats, opt.runSignrank);
    end

    % 0.35 Hz band stats
    for cc = 1:size(opt.highBandComparisons,1)
        state1 = opt.highBandComparisons{cc,1};
        state2 = opt.highBandComparisons{cc,2};

        statRows = addOneStatsRow(statRows, PSDSummaryTable, sigName, ...
            opt.highBandLabel, state1, state2, opt.minAnimalsForStats, opt.runSignrank);
    end
end

if isempty(statRows)
    PSDStatsTable = table();
else
    PSDStatsTable = cell2table(statRows, ...
        'VariableNames', { ...
        'Signal','FrequencyBand','State1','State2','N', ...
        'Mean1_Raw','SEM1_Raw','Mean2_Raw','SEM2_Raw', ...
        'MeanDiff_Raw','SEMDiff_Raw','PercentChange_Raw', ...
        'MeanDiff_ForStats','SEMDiff_ForStats','CohenDz_ForStats', ...
        'p_ttest','p_signrank','h_ttest','AnimalIDs'});
end

if logical(opt.applyFDR) && ~isempty(PSDStatsTable)
    PSDStatsTable = addFDRColumns(PSDStatsTable);
end

%% ------------------------------------------------------------------------
% Make figures
% -------------------------------------------------------------------------
figHandles = gobjects(numel(psdSignalsToPlot),1);

for ssig = 1:numel(psdSignalsToPlot)
    sigName = psdSignalsToPlot{ssig};

    if ~isfield(signalDefs,sigName)
        continue
    end

    figHandles(ssig) = figure( ...
        'Name',['Turner2023Style_PSD_' sigName], ...
        'NumberTitle','off','Color','w');

    tlo = tiledlayout(figHandles(ssig),2,2,'Padding','compact','TileSpacing','compact');

    % Panel 1: PSD spectrum
    ax1 = nexttile(tlo,1);
    plotSpectrumPanel(ax1, SpectralResults, FP_animalIDs, sigName, signalDefs, ...
        opt.spectrumStates, opt, stateColor);

    title(ax1, [getSignalLabel(sigName,opt.useCaMKIIaNames) ' PSD'], ...
        'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

    ylabel(ax1,'PSD (a.u.)','FontName',opt.fontName,'FontSize',opt.fontSize);
    xlabel(ax1,'Frequency (Hz)','FontName',opt.fontName,'FontSize',opt.fontSize);

    % Panel 2: low band, 15-min states only
    ax2 = nexttile(tlo,2);
    plotBandBarPanel(ax2, PSDSummaryTable, PSDStatsTable, sigName, ...
        opt.lowBandLabel, opt.lowBandStates, opt, stateColor);

    title(ax2, ['0.02 Hz'], ...
        'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

    % Panel 3: mid band, all states
    ax3 = nexttile(tlo,3);
    plotBandBarPanel(ax3, PSDSummaryTable, PSDStatsTable, sigName, ...
        opt.midBandLabel, opt.midBandStates, opt, stateColor);

    title(ax3, ['0.10 Hz'], ...
        'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

    % Panel 4: high band, all states
    ax4 = nexttile(tlo,4);
    plotBandBarPanel(ax4, PSDSummaryTable, PSDStatsTable, sigName, ...
        opt.highBandLabel, opt.highBandStates, opt, stateColor);

    title(ax4, ['0.35 Hz'], ...
        'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

    ylabel(ax2,'PSD (a.u.)','FontName',opt.fontName,'FontSize',opt.fontSize);
    ylabel(ax3,'PSD (a.u.)','FontName',opt.fontName,'FontSize',opt.fontSize);
    ylabel(ax4,'PSD (a.u.)','FontName',opt.fontName,'FontSize',opt.fontSize);

    set([ax1 ax2 ax3 ax4], ...
        'FontName',opt.fontName, ...
        'FontSize',opt.fontSize, ...
        'LineWidth',1.2, ...
        'Box','off', ...
        'TickDir','out');

    set(ax1,'XScale','log','YScale','log');
    set(ax2,'YScale','log');
    set(ax3,'YScale','log');
    set(ax4,'YScale','log');

    axis(ax1,'square');
    axis(ax2,'square');
    axis(ax3,'square');
    axis(ax4,'square');

    % ax2 log limits are now set inside plotBandBarPanel, before annotations.
    % ax3 log limits are now set inside plotBandBarPanel, before annotations.
    % ax4 log limits are now set inside plotBandBarPanel, before annotations.
    % Keep YScale log but show normal numeric y tick labels
    setLogAxisDecimalTicks(ax2, 'y');
    setLogAxisDecimalTicks(ax3, 'y');
    setLogAxisDecimalTicks(ax4, 'y');
end

%% ------------------------------------------------------------------------
% Save
% -------------------------------------------------------------------------
if logical(opt.saveFigs)
    save(fullfile(saveDir,'Turner2023Style_PSD_Summary.mat'), ...
        'PSDSummaryTable','PSDStatsTable','opt','-v7.3');

    writetable(PSDSummaryTable, fullfile(saveDir,'Turner2023Style_PSD_AnimalValues.csv'));
    writetable(PSDStatsTable,   fullfile(saveDir,'Turner2023Style_PSD_Stats.csv'));

    for ssig = 1:numel(figHandles)
        if isempty(figHandles(ssig)) || ~ishandle(figHandles(ssig))
            continue
        end

        sigName = psdSignalsToPlot{ssig};
        stub = ['Turner2023Style_PSD_' sigName];

        saveFigureSet(figHandles(ssig), saveDir, stub);
    end
end

end

%% =========================================================================
% STATS HELPERS
% =========================================================================

function statRows = addOneStatsRow(statRows, T, sigName, freqBand, state1, state2, minAnimalsForStats, runSignrank)

T1 = T(strcmp(T.Signal,sigName) & strcmp(T.FrequencyBand,freqBand) & strcmp(T.State,state1), :);
T2 = T(strcmp(T.Signal,sigName) & strcmp(T.FrequencyBand,freqBand) & strcmp(T.State,state2), :);

if isempty(T1) || isempty(T2)
    return
end

animals = intersect(T1.AnimalID, T2.AnimalID, 'stable');

x1raw = nan(numel(animals),1);
x2raw = nan(numel(animals),1);
x1stats = nan(numel(animals),1);
x2stats = nan(numel(animals),1);

for aa = 1:numel(animals)
    animalID = animals{aa};

    idx1 = find(strcmp(T1.AnimalID,animalID),1,'first');
    idx2 = find(strcmp(T2.AnimalID,animalID),1,'first');

    x1raw(aa) = T1.ValueRaw(idx1);
    x2raw(aa) = T2.ValueRaw(idx2);

    x1stats(aa) = T1.ValueForStats(idx1);
    x2stats(aa) = T2.ValueForStats(idx2);
end

valid = isfinite(x1raw) & isfinite(x2raw) & isfinite(x1stats) & isfinite(x2stats);

x1raw = x1raw(valid);
x2raw = x2raw(valid);
x1stats = x1stats(valid);
x2stats = x2stats(valid);
animals = animals(valid);

n = numel(x1stats);

p_ttest = nan;
p_signrank = nan;
h_ttest = nan;
cohenDz = nan;
meanDiffStats = nan;
semDiffStats = nan;

if n >= minAnimalsForStats
    try
        [h_ttest,p_ttest] = ttest(x1stats,x2stats);
    catch
        h_ttest = nan;
        p_ttest = nan;
    end

    if logical(runSignrank)
        try
            p_signrank = signrank(x1stats,x2stats);
        catch
            p_signrank = nan;
        end
    end

    dStats = x1stats - x2stats;
    meanDiffStats = mean(dStats,'omitnan');
    semDiffStats = semVector(dStats);

    sd = std(dStats,0,'omitnan');
    if isfinite(sd) && sd > 0
        cohenDz = mean(dStats,'omitnan') ./ sd;
    end
end

dRaw = x1raw - x2raw;

mean1Raw = mean(x1raw,'omitnan');
mean2Raw = mean(x2raw,'omitnan');

if isfinite(mean2Raw) && mean2Raw ~= 0
    pctChangeRaw = 100 * (mean1Raw - mean2Raw) ./ mean2Raw;
else
    pctChangeRaw = nan;
end

statRows(end+1,:) = { ...
    sigName, freqBand, state1, state2, n, ...
    mean1Raw, semVector(x1raw), ...
    mean2Raw, semVector(x2raw), ...
    mean(dRaw,'omitnan'), semVector(dRaw), ...
    pctChangeRaw, ...
    meanDiffStats, semDiffStats, cohenDz, ...
    p_ttest, p_signrank, h_ttest, ...
    strjoin(animals,',')}; %#ok<AGROW>

end

function T = addFDRColumns(T)

T.p_ttest_FDR = nan(height(T),1);
T.p_signrank_FDR = nan(height(T),1);

signals = unique(T.Signal,'stable');

for ss = 1:numel(signals)
    sigName = signals{ss};

    bands = unique(T.FrequencyBand(strcmp(T.Signal,sigName)),'stable');

    for bb = 1:numel(bands)
        bandName = bands{bb};

        idx = strcmp(T.Signal,sigName) & strcmp(T.FrequencyBand,bandName);

        T.p_ttest_FDR(idx) = fdr_bh_vector(T.p_ttest(idx));
        T.p_signrank_FDR(idx) = fdr_bh_vector(T.p_signrank(idx));
    end
end

end

function q = fdr_bh_vector(p)

q = nan(size(p));
valid = isfinite(p);

pv = p(valid);
m = numel(pv);

if m == 0
    return
end

[ps, sortIdx] = sort(pv(:),'ascend');

qs = ps .* m ./ (1:m)';
qs = flipud(cummin(flipud(qs)));
qs(qs > 1) = 1;

qValid = nan(size(pv(:)));
qValid(sortIdx) = qs;

q(valid) = qValid;

end

function valStats = getPSDStatsValue(valRaw,useLogStats)

if ~isfinite(valRaw)
    valStats = nan;
    return
end

if logical(useLogStats)
    if valRaw > 0
        valStats = log10(valRaw);
    else
        valStats = nan;
    end
else
    valStats = valRaw;
end

end

%% =========================================================================
% PLOTTING HELPERS
% =========================================================================

function plotSpectrumPanel(ax, SpectralResults, FP_animalIDs, sigName, signalDefs, states, opt, stateColor)

hold(ax,'on');

legendHandles = gobjects(0);
legendText = {};

def = signalDefs.(sigName);

for ss = 1:numel(states)
    stateName = states{ss};

    [fRef, Smat] = collectPSDMatrix(SpectralResults, FP_animalIDs, ...
        def.pairKey, def.whichPSD, stateName);

    if isempty(fRef) || isempty(Smat)
        continue
    end

    use = fRef >= opt.fpass(1) & fRef <= opt.fpass(2) & fRef > 0;

    if ~any(use)
        continue
    end

    x = fRef(use);
    y = mean(Smat(:,use),1,'omitnan');

    validY = y > 0 & isfinite(y);
    x = x(validY);
    y = y(validY);

    if isempty(x)
        continue
    end

    if strcmpi(opt.errorMode,'ci95')
        errFull = ci95Rows(Smat(:,use));
    else
        errFull = semRows(Smat(:,use));
    end
    err = errFull(validY);

    col = getStateColor(stateName,stateColor);

    if logical(opt.showError) && ~isempty(err)
        lowerY = y(:) - err(:);
        upperY = y(:) + err(:);

        lowerY(lowerY <= 0) = min(y(y > 0)) * 0.5;

        xx = [x(:); flipud(x(:))];
        yy = [lowerY(:); flipud(upperY(:))];

        patch('Parent',ax, ...
            'XData',xx, ...
            'YData',yy, ...
            'FaceColor',col, ...
            'FaceAlpha',opt.errorAlpha, ...
            'EdgeColor','none', ...
            'HandleVisibility','off');
    end

    h = plot(ax,x,y,'-', ...
        'Color',col, ...
        'LineWidth',opt.lineWidth);

    legendHandles(end+1) = h; %#ok<AGROW>
    legendText{end+1} = stateName; %#ok<AGROW>
end

set(ax,'XScale','log','YScale','log');
xlim(ax,opt.fpass);
% Keep log scaling but show normal numeric tick labels
setLogAxisDecimalTicks(ax, 'both');

xline(ax,0.02,'--k','LineWidth',0.75,'HandleVisibility','off');
xline(ax,0.10,'--k','LineWidth',0.75,'HandleVisibility','off');
xline(ax,0.35,'--k','LineWidth',0.75,'HandleVisibility','off');

if ~isempty(legendHandles)
    legend(ax,legendHandles,legendText, ...
        'Location','best','Box','off', ...
        'FontName',opt.fontName,'FontSize',opt.fontSize-1);
end

end

function plotBandBarPanel(ax, T, StatsTable, sigName, freqBand, states, opt, stateColor)

hold(ax,'on');

xPos = 1:numel(states);
barX = containers.Map();

for ss = 1:numel(states)
    stateName = states{ss};
    x = xPos(ss);

    barX(stateName) = x;

    vals = T.ValueRaw(strcmp(T.Signal,sigName) & ...
                      strcmp(T.FrequencyBand,freqBand) & ...
                      strcmp(T.State,stateName));

    vals = vals(isfinite(vals) & vals > 0);

    if isempty(vals)
        continue
    end

    col = getStateColor(stateName,stateColor);

    bar(ax,x,mean(vals,'omitnan'),0.75, ...
        'FaceColor',col, ...
        'EdgeColor','none', ...
        'FaceAlpha',0.78);

    errorbar(ax,x,mean(vals,'omitnan'),semVector(vals), ...
        'k', ...
        'LineStyle','none', ...
        'LineWidth',1.2, ...
        'CapSize',8);

    rng(ss*77);
    jitter = (rand(size(vals)) - 0.5) * 0.25;

    scatter(ax,x + jitter,vals,opt.dotSize, ...
        'MarkerFaceColor',col, ...
        'MarkerEdgeColor','k', ...
        'MarkerFaceAlpha',0.85, ...
        'LineWidth',0.75);
end

set(ax,'XTick',xPos, ...
    'XTickLabel',states, ...
    'TickLabelInterpreter','none');

xtickangle(ax,35);

% Establish final log-data limits before allocating annotation space.
setPSDLogLimits(ax,T,sigName,freqBand);

if logical(opt.showStatsStars)
    addStatsStars(ax, StatsTable, sigName, freqBand, barX, states, T, opt);
end

end

function addStatsStars(ax, StatsTable, sigName, freqBand, barX, states, T, opt)

% Only annotations are changed here: all comparisons and p-values are preserved.
if isempty(StatsTable) || height(StatsTable) == 0
    return
end
pCol = opt.starPColumn;
if ~ismember(pCol,StatsTable.Properties.VariableNames)
    if ismember('p_ttest_FDR',StatsTable.Properties.VariableNames)
        pCol = 'p_ttest_FDR';
    else
        pCol = 'p_ttest';
    end
end

S = StatsTable(strcmp(StatsTable.Signal,sigName) & ...
    strcmp(StatsTable.FrequencyBand,freqBand),:);
if isempty(S), return; end

% Filter out unavailable and nonsignificant comparisons before allocating room.
records = struct('x1',{},'x2',{},'label',{},'level',{});
for rr = 1:height(S)
    if ~isKey(barX,S.State1{rr}) || ~isKey(barX,S.State2{rr})
        continue
    end
    label = pToStars(S.(pCol)(rr));
    if logical(opt.hideNS) && strcmp(label,'n.s.'), continue; end
    a = barX(S.State1{rr});
    b = barX(S.State2{rr});
    records(end+1) = struct('x1',min(a,b),'x2',max(a,b), ...
        'label',label,'level',0); %#ok<AGROW>
end
if isempty(records), return; end

% Shortest comparisons first; reuse levels for disjoint state ranges.
[~,order] = sort([records.x2]-[records.x1]);
records = records(order);
levelEnds = [];
for rr = 1:numel(records)
    assigned = false;
    for lev = 1:numel(levelEnds)
        if records(rr).x1 > levelEnds(lev) + 0.15
            records(rr).level = lev;
            levelEnds(lev) = records(rr).x2;
            assigned = true;
            break
        end
    end
    if ~assigned
        levelEnds(end+1) = records(rr).x2; %#ok<AGROW>
        records(rr).level = numel(levelEnds);
    end
end
nLevels = numel(levelEnds);

% Plot above the highest animal value AND upper bar error, not inside data.
% PSD axes are logarithmic: reserve space multiplicatively.
dataTop = 0;
for ss = 1:numel(states)
    v = T.ValueRaw(strcmp(T.Signal,sigName) & ...
        strcmp(T.FrequencyBand,freqBand) & strcmp(T.State,states{ss}));
    v = v(isfinite(v) & v>0);
    if ~isempty(v)
        upperErr = mean(v)+semVector(v);
        candidates = [dataTop; v(:); upperErr];
        dataTop = max(candidates(isfinite(candidates)));
    end
end
if dataTop<=0, return; end
baseY = dataTop * 1.45;
stepFactor = 1.65;
barFactor = 1.06;
textFactor = 1.13;
neededTop = baseY * stepFactor^(nLevels-1) * 1.55;
currentYL = ylim(ax);
set(ax,'YLim',[currentYL(1) max(currentYL(2),neededTop)]);

for rr = 1:numel(records)
    r = records(rr);
    y = baseY * stepFactor^(r.level-1);
    plot(ax,[r.x1 r.x1 r.x2 r.x2], ...
        [y y*barFactor y*barFactor y],'-k', ...
        'LineWidth',1,'HandleVisibility','off');
    text(ax,(r.x1+r.x2)/2,y*barFactor*textFactor,r.label, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom', ...
        'FontName',opt.fontName,'FontSize',12, ...
        'FontWeight','bold','Clipping','off','HandleVisibility','off');
end

end

function s = pToStars(p)

if ~isfinite(p)
    s = 'n.s.';
elseif p < 0.001
    s = '***';
elseif p < 0.01
    s = '**';
elseif p < 0.05
    s = '*';
else
    s = 'n.s.';
end

end

function setPSDLogLimits(ax, T, sigName, freqBand)

vals = T.ValueRaw(strcmp(T.Signal,sigName) & strcmp(T.FrequencyBand,freqBand));
vals = vals(isfinite(vals) & vals > 0);

if isempty(vals)
    return
end

yMin = min(vals);
yMax = max(vals);

if yMin == yMax
    yMin = yMin / 2;
    yMax = yMax * 2;
else
    yMin = yMin / 2;
    yMax = yMax * 8;
end

ylim(ax,[yMin yMax]);

end

%% =========================================================================
% DATA HELPERS
% =========================================================================

function [f, y] = getAnimalPSD(SpectralResults, animalID, pairKey, whichPSD, stateName)

f = [];
y = [];

if ~isfield(SpectralResults,animalID)
    return
end

if ~isfield(SpectralResults.(animalID),'pairs')
    return
end

if ~isfield(SpectralResults.(animalID).pairs,pairKey)
    return
end

P = SpectralResults.(animalID).pairs.(pairKey);

if ~isfield(P,'states') || ~isfield(P.states,stateName)
    return
end

S = P.states.(stateName);

if ~isfield(S,'f') || isempty(S.f)
    return
end

f = S.f(:);

switch lower(whichPSD)
    case 's1'
        if isfield(S,'S1_mean') && ~isempty(S.S1_mean)
            y = S.S1_mean(:);
        end

    case 's2'
        if isfield(S,'S2_mean') && ~isempty(S.S2_mean)
            y = S.S2_mean(:);
        end

    otherwise
        error('whichPSD must be S1 or S2.');
end

if isempty(y) || numel(y) ~= numel(f)
    f = [];
    y = [];
end

end

function [fRef, Smat] = collectPSDMatrix(SpectralResults, FP_animalIDs, pairKey, whichPSD, stateName)

fRef = [];
Smat = [];

for aa = 1:numel(FP_animalIDs)
    animalID = FP_animalIDs{aa};

    [f,y] = getAnimalPSD(SpectralResults, animalID, pairKey, whichPSD, stateName);

    if isempty(f) || isempty(y)
        continue
    end

    if isempty(fRef)
        fRef = f(:)';
        yVec = y(:)';
    else
        if numel(f) ~= numel(fRef) || any(abs(f(:)' - fRef) > 1e-9)
            yVec = interp1(f,y,fRef,'linear',nan);
        else
            yVec = y(:)';
        end
    end

    Smat(end+1,:) = yVec; %#ok<AGROW>
end

end

function val = extractBandMean(f,y,fLow,fHigh)

val = nan;

if isempty(f) || isempty(y)
    return
end

f = f(:);
y = y(:);

valid = isfinite(f) & isfinite(y);
f = f(valid);
y = y(valid);

use = f >= fLow & f <= fHigh;

if any(use)
    val = mean(y(use),'omitnan');
else
    fCenter = mean([fLow fHigh]);
    [~,idx] = min(abs(f - fCenter));
    if ~isempty(idx)
        val = y(idx);
    end
end

end

%% =========================================================================
% DEFINITIONS / STYLE
% =========================================================================

function defs = getSignalPSDDefs()
defs = struct();

% S1 = first signal in pair.
% S2 = second signal in pair.
%
% Only CBV_NE is included for CBV PSD.
% CBV_ACh is intentionally excluded.

defs.NE.pairKey   = 'NE_CBV_vs_NE_GFP';
defs.NE.whichPSD  = 'S2';

defs.ACh.pairKey  = 'ACh_CBV_vs_ACh_GFP';
defs.ACh.whichPSD = 'S2';

defs.Pupil.pairKey  = 'NE_GFP_vs_Pupil';
defs.Pupil.whichPSD = 'S2';

defs.CBV_NE.pairKey  = 'NE_CBV_vs_NE_GFP';
defs.CBV_NE.whichPSD = 'S1';

end

function lbl = getSignalLabel(sigName, useCaMKIIaNames)

if ~useCaMKIIaNames
    switch sigName
        case 'NE'
            lbl = 'NE';
        case 'ACh'
            lbl = 'ACh';
        case 'Pupil'
            lbl = 'Pupil';
        case 'CBV_NE'
            lbl = 'CBV';
        otherwise
            lbl = sigName;
    end
else
    switch sigName
        case 'NE'
            lbl = 'CaMKIIa RH';
        case 'ACh'
            lbl = 'CaMKIIa LH';
        case 'Pupil'
            lbl = 'Pupil';
        case 'CBV_NE'
            lbl = 'CBV';
        otherwise
            lbl = sigName;
    end
end

end

function c = getStateColors()

c.Alert  = [30 240 30]/255;
c.Asleep = [0.05 0.20 0.55];
c.All    = [0.45 0.45 0.45];
c.Stim   = [1 0 0.8];

c.NREM   = [0 174 239]/255;
c.REM    = [254 139 0]/255;
c.Rest   = [0 64 64]/255;

end

function col = getStateColor(stateName,stateColor)

if isfield(stateColor,stateName)
    col = stateColor.(stateName);
else
    col = [0.5 0.5 0.5];
end

end

function s = semRows(M)

if isempty(M)
    s = [];
elseif size(M,1) > 1
    s = std(M,0,1,'omitnan') ./ sqrt(size(M,1));
else
    s = nan(1,size(M,2));
end

end

function c = ci95Rows(M)

if isempty(M)
    c = [];
elseif size(M,1) > 1
    n = size(M,1);
    sem = std(M,0,1,'omitnan') ./ sqrt(n);
    tcrit = tinv(0.975,n-1);
    c = tcrit .* sem;
else
    c = nan(1,size(M,2));
end

end

function se = semVector(x)

x = x(isfinite(x));

if numel(x) > 1
    se = std(x,0,'omitnan') ./ sqrt(numel(x));
else
    se = nan;
end

end

function saveFigureSet(figH, saveDir, stub)

if isempty(figH) || ~ishandle(figH)
    return
end

set(figH,'PaperPositionMode','auto');

curPos = get(figH,'Position');
if curPos(3) > curPos(4)
    set(figH,'PaperOrientation','landscape');
else
    set(figH,'PaperOrientation','portrait');
end

drawnow;

print(figH, fullfile(saveDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
print(figH, fullfile(saveDir,[stub '.png']), '-dpng', '-r600');
savefig(figH, fullfile(saveDir,[stub '.fig']));

end
function setLogAxisDecimalTicks(ax, whichAxis)
% Keep log scale, but display ticks as normal numbers instead of 10^x.
%
% X-axis uses fixed frequency ticks:
%   0.001, 0.01, 0.02, 0.1, 0.3, 0.4, 1
%
% Y-axis uses automatic 1, 2, 5 x 10^n ticks based on current ylim.

if nargin < 2
    whichAxis = 'both';
end

whichAxis = lower(char(whichAxis));

%% ---------------- X axis ----------------
if strcmp(whichAxis, 'x') || strcmp(whichAxis, 'both')

    xl = xlim(ax);

    % Your requested frequency ticks
    xt = [0.001 0.01 0.02 0.1 0.3 1];

    % Keep only ticks within the current x limits
    xt = xt(xt >= xl(1) & xt <= xl(2));

    set(ax, ...
        'XTick', xt, ...
        'XTickLabel', arrayfun(@(x) formatTickValue(x), xt, 'UniformOutput', false));
end

%% ---------------- Y axis ----------------
if strcmp(whichAxis, 'y') || strcmp(whichAxis, 'both')

    yl = ylim(ax);

    % Avoid invalid log ticks
    if yl(1) <= 0 || yl(2) <= 0
        return
    end

    decadeMin = floor(log10(yl(1)));
    decadeMax = ceil(log10(yl(2)));

    yt = [];

    for dd = decadeMin:decadeMax
        yt = [yt, 1*10^dd, 2*10^dd, 5*10^dd]; %#ok<AGROW>
    end

    yt = unique(yt);
    yt = yt(yt >= yl(1) & yt <= yl(2));

    set(ax, ...
        'YTick', yt, ...
        'YTickLabel', arrayfun(@(y) formatTickValue(y), yt, 'UniformOutput', false));
end

end

function label = formatTickValue(x)
% Format tick labels as readable numeric values.

if x >= 0.001 && x < 1000
    label = sprintf('%g', x);
else
    label = sprintf('%.1e', x);
end

end