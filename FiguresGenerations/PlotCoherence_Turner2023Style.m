function [TurnerSummaryTable, TurnerStatsTable, figHandles] = PlotCoherence_Turner2023Style( ...
    rootFolder, FP_animalIDs, SpectralResults, varargin)
% PlotCoherence_Turner2023Style
% -------------------------------------------------------------------------
% Turner-2023-style coherence figures with calculated Chronux confC line.
%
% Figure layout for each pair:
%   2 x 2 layout
%
%   Panel 1: Full coherence spectrum
%            Optional state-specific Chronux confC lines
%
%   Panel 2: 0.02 Hz band coherence
%            default states: Alert, Asleep, All, Stim
%
%   Panel 3: 0.10 Hz band coherence
%            default states: Rest, NREM, REM, Alert, Asleep, All, Stim
%
%   Panel 4: 0.35 Hz band coherence
%            default states: Rest, NREM, REM, Alert, Asleep, All, Stim
%
% Uses raw coherence by default:
%   S.C_mean
%
% Optional:
%   'useSquaredCoherence', true
% uses:
%   S.C2_mean if available, otherwise S.C_mean.^2
%
% confC line:
%   Uses S.confC_mean from the actual analysis code.
%   If useSquaredCoherence = true, the plotted confC line is confC_mean.^2.
% -------------------------------------------------------------------------

%% Parse inputs
p = inputParser;

addParameter(p,'saveFigs',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'fontName','Arial',@(s)ischar(s)||isstring(s));
addParameter(p,'fontSize',14,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'lineWidth',2,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'dotSize',50,@(x)isnumeric(x)&&isscalar(x));

addParameter(p,'cohPairsToPlot','all',@(x)iscell(x)||isstring(x)||ischar(x));

% Raw coherence by default. Set true to plot/analyze coherence^2.
addParameter(p,'useSquaredCoherence',false,@(x)islogical(x)||isnumeric(x));

% Spectrum plotting range
addParameter(p,'fpass',[0.001 1],@(x)isnumeric(x)&&numel(x)==2);

% Frequency bands
addParameter(p,'lowBand',[0.015 0.025],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'midBand',[0.095 0.105],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'highBand',[0.30 0.40],@(x)isnumeric(x)&&numel(x)==2);

addParameter(p,'lowBandLabel','0.02 Hz',@(s)ischar(s)||isstring(s));
addParameter(p,'midBandLabel','0.10 Hz',@(s)ischar(s)||isstring(s));
addParameter(p,'highBandLabel','0.35 Hz',@(s)ischar(s)||isstring(s));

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
addParameter(p,'minAnimalsForStats',3,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'runSignrank',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'applyFDR',true,@(x)islogical(x)||isnumeric(x));

% Spectrum error
addParameter(p,'showError',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'errorMode','sem',@(s)ischar(s)||isstring(s)); % 'sem' or 'ci95'
addParameter(p,'errorAlpha',0.18,@(x)isnumeric(x)&&isscalar(x));

% Chronux confC line
addParameter(p,'showConfCLine',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'confCLineStyle',':',@(s)ischar(s)||isstring(s));
addParameter(p,'confCLineWidth',1.2,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'confCLabelMode','none',@(s)ischar(s)||isstring(s)); % 'none' or 'value'

% Stats stars
addParameter(p,'showStatsStars',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'starPColumn','p_ttest_FDR',@(s)ischar(s)||isstring(s));
addParameter(p,'hideNS',true,@(x)islogical(x)||isnumeric(x));

% Labels
addParameter(p,'useCaMKIIaNames',false,@(x)islogical(x)||isnumeric(x));

parse(p,varargin{:});
opt = p.Results;

opt.lowBandStates = cellstr(opt.lowBandStates);
opt.midBandStates = cellstr(opt.midBandStates);
opt.highBandStates = cellstr(opt.highBandStates);
opt.spectrumStates = cellstr(opt.spectrumStates);

opt.lowBandLabel = char(opt.lowBandLabel);
opt.midBandLabel = char(opt.midBandLabel);
opt.highBandLabel = char(opt.highBandLabel);

opt.errorMode = lower(char(opt.errorMode));
opt.starPColumn = char(opt.starPColumn);
opt.confCLineStyle = char(opt.confCLineStyle);
opt.confCLabelMode = lower(char(opt.confCLabelMode));

pairMap = getPairMap();
pairKeysAll = fieldnames(pairMap);

if ischar(opt.cohPairsToPlot) || isstring(opt.cohPairsToPlot)
    if strcmpi(char(opt.cohPairsToPlot),'all')
        cohPairsToPlot = pairKeysAll;
    else
        cohPairsToPlot = cellstr(opt.cohPairsToPlot);
    end
else
    cohPairsToPlot = cellstr(opt.cohPairsToPlot);
end

saveDir = fullfile(rootFolder,'Coherence_Turner2023Style');
if ~exist(saveDir,'dir')
    mkdir(saveDir);
end

stateColor = getStateColors();

%% ------------------------------------------------------------------------
% Build summary table
% -------------------------------------------------------------------------
rows = {};

for pp = 1:numel(cohPairsToPlot)
    pairKey = cohPairsToPlot{pp};

    for ss = 1:numel(opt.spectrumStates)
        stateName = opt.spectrumStates{ss};

        for aa = 1:numel(FP_animalIDs)
            animalID = FP_animalIDs{aa};

            [f, c, confC] = getAnimalCoherence(SpectralResults, animalID, pairKey, stateName, opt.useSquaredCoherence);

            if isempty(f) || isempty(c)
                continue
            end

            lowVal  = extractBandMean(f,c,opt.lowBand(1),opt.lowBand(2));
            midVal  = extractBandMean(f,c,opt.midBand(1),opt.midBand(2));
            highVal = extractBandMean(f,c,opt.highBand(1),opt.highBand(2));

            rows(end+1,:) = {pairKey, animalID, stateName, opt.lowBandLabel, ...
                opt.lowBand(1), opt.lowBand(2), lowVal, confC}; %#ok<AGROW>

            rows(end+1,:) = {pairKey, animalID, stateName, opt.midBandLabel, ...
                opt.midBand(1), opt.midBand(2), midVal, confC}; %#ok<AGROW>

            rows(end+1,:) = {pairKey, animalID, stateName, opt.highBandLabel, ...
                opt.highBand(1), opt.highBand(2), highVal, confC}; %#ok<AGROW>
        end
    end
end

if isempty(rows)
    TurnerSummaryTable = table();
    TurnerStatsTable = table();
    figHandles = gobjects(0);
    warning('No coherence values found. Check pair names, states, and SpectralResults.');
    return
end

TurnerSummaryTable = cell2table(rows, ...
    'VariableNames', {'Pair','AnimalID','State','FrequencyBand','FreqLow','FreqHigh','Value','confC'});

%% ------------------------------------------------------------------------
% Run stats
% -------------------------------------------------------------------------
statRows = {};

for pp = 1:numel(cohPairsToPlot)
    pairKey = cohPairsToPlot{pp};

    % 0.02 Hz band stats
    for cc = 1:size(opt.lowBandComparisons,1)
        state1 = opt.lowBandComparisons{cc,1};
        state2 = opt.lowBandComparisons{cc,2};

        statRows = addOneStatsRow(statRows, TurnerSummaryTable, pairKey, ...
            opt.lowBandLabel, state1, state2, opt.minAnimalsForStats, opt.runSignrank);
    end

    % 0.10 Hz band stats
    for cc = 1:size(opt.midBandComparisons,1)
        state1 = opt.midBandComparisons{cc,1};
        state2 = opt.midBandComparisons{cc,2};

        statRows = addOneStatsRow(statRows, TurnerSummaryTable, pairKey, ...
            opt.midBandLabel, state1, state2, opt.minAnimalsForStats, opt.runSignrank);
    end

    % 0.35 Hz band stats
    for cc = 1:size(opt.highBandComparisons,1)
        state1 = opt.highBandComparisons{cc,1};
        state2 = opt.highBandComparisons{cc,2};

        statRows = addOneStatsRow(statRows, TurnerSummaryTable, pairKey, ...
            opt.highBandLabel, state1, state2, opt.minAnimalsForStats, opt.runSignrank);
    end
end

if isempty(statRows)
    TurnerStatsTable = table();
else
    TurnerStatsTable = cell2table(statRows, ...
        'VariableNames', { ...
        'Pair','FrequencyBand','State1','State2','N', ...
        'Mean1','SEM1','Mean2','SEM2', ...
        'MeanDiff','SEMDiff','PercentChange', ...
        'CohenDz','p_ttest','p_signrank','h_ttest','AnimalIDs'});
end

if logical(opt.applyFDR) && ~isempty(TurnerStatsTable)
    TurnerStatsTable = addFDRColumns(TurnerStatsTable);
end

%% ------------------------------------------------------------------------
% Make figures
% -------------------------------------------------------------------------
figHandles = gobjects(numel(cohPairsToPlot),1);

for pp = 1:numel(cohPairsToPlot)
    pairKey = cohPairsToPlot{pp};

    figHandles(pp) = figure( ...
        'Name',['Turner2023Style_' pairKey], ...
        'NumberTitle','off','Color','w');

    tlo = tiledlayout(figHandles(pp),2,2,'Padding','compact','TileSpacing','compact');

    % Panel 1: coherence spectrum
    ax1 = nexttile(tlo,1);
    plotSpectrumPanel(ax1, SpectralResults, FP_animalIDs, pairKey, opt.spectrumStates, ...
        opt, stateColor);

    title(ax1, [getPairTitle(pairKey,opt.useCaMKIIaNames)], ...
        'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

    if logical(opt.useSquaredCoherence)
        ylabel(ax1,'Coherence^2','FontName',opt.fontName,'FontSize',opt.fontSize);
    else
        ylabel(ax1,'Coherence','FontName',opt.fontName,'FontSize',opt.fontSize);
    end

    xlabel(ax1,'Frequency (Hz)','FontName',opt.fontName,'FontSize',opt.fontSize);

    % Panel 2: low band, 15-min states only
    ax2 = nexttile(tlo,2);
    plotBandBarPanel(ax2, TurnerSummaryTable, TurnerStatsTable, pairKey, ...
        opt.lowBandLabel, opt.lowBandStates, opt, stateColor);

    title(ax2, ['0.02 Hz'], ...
        'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

    % Panel 3: mid band, all states
    ax3 = nexttile(tlo,3);
    plotBandBarPanel(ax3, TurnerSummaryTable, TurnerStatsTable, pairKey, ...
        opt.midBandLabel, opt.midBandStates, opt, stateColor);

    title(ax3, ['0.10 Hz'], ...
        'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

    % Panel 4: high band, all states
    ax4 = nexttile(tlo,4);
    plotBandBarPanel(ax4, TurnerSummaryTable, TurnerStatsTable, pairKey, ...
        opt.highBandLabel, opt.highBandStates, opt, stateColor);

    title(ax4, ['0.35 Hz'], ...
        'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

    if logical(opt.useSquaredCoherence)
        ylabel(ax2,'Coherence^2','FontName',opt.fontName,'FontSize',opt.fontSize);
        ylabel(ax3,'Coherence^2','FontName',opt.fontName,'FontSize',opt.fontSize);
        ylabel(ax4,'Coherence^2','FontName',opt.fontName,'FontSize',opt.fontSize);
    else
        ylabel(ax2,'Coherence','FontName',opt.fontName,'FontSize',opt.fontSize);
        ylabel(ax3,'Coherence','FontName',opt.fontName,'FontSize',opt.fontSize);
        ylabel(ax4,'Coherence','FontName',opt.fontName,'FontSize',opt.fontSize);
    end

    set([ax1 ax2 ax3 ax4], ...
        'FontName',opt.fontName, ...
        'FontSize',opt.fontSize, ...
        'LineWidth',1.2, ...
        'Box','off', ...
        'TickDir','out');

    axis(ax1,'square');
    axis(ax2,'square');
    axis(ax3,'square');
    axis(ax4,'square');

    ylim(ax1,[0 1]);
    % Bar-panel limits are set in plotBandBarPanel/addStatsStars to protect annotations.
end

%% ------------------------------------------------------------------------
% Save
% -------------------------------------------------------------------------
if logical(opt.saveFigs)
    save(fullfile(saveDir,'Turner2023Style_Coherence_Summary.mat'), ...
        'TurnerSummaryTable','TurnerStatsTable','opt','-v7.3');

    writetable(TurnerSummaryTable, fullfile(saveDir,'Turner2023Style_Coherence_AnimalValues.csv'));
    writetable(TurnerStatsTable,   fullfile(saveDir,'Turner2023Style_Coherence_Stats.csv'));

    for pp = 1:numel(figHandles)
        if isempty(figHandles(pp)) || ~ishandle(figHandles(pp))
            continue
        end

        pairKey = cohPairsToPlot{pp};

        if logical(opt.useSquaredCoherence)
            stub = ['Turner2023Style_' pairKey '_CoherenceSquared'];
        else
            stub = ['Turner2023Style_' pairKey '_Coherence'];
        end

        saveFigureSet(figHandles(pp), saveDir, stub);
    end
end

end

%% =========================================================================
% STATS HELPERS
% =========================================================================

function statRows = addOneStatsRow(statRows, T, pairKey, freqBand, state1, state2, minAnimalsForStats, runSignrank)

T1 = T(strcmp(T.Pair,pairKey) & strcmp(T.FrequencyBand,freqBand) & strcmp(T.State,state1), :);
T2 = T(strcmp(T.Pair,pairKey) & strcmp(T.FrequencyBand,freqBand) & strcmp(T.State,state2), :);

if isempty(T1) || isempty(T2)
    return
end

animals = intersect(T1.AnimalID, T2.AnimalID, 'stable');

x1 = nan(numel(animals),1);
x2 = nan(numel(animals),1);

for aa = 1:numel(animals)
    animalID = animals{aa};

    idx1 = find(strcmp(T1.AnimalID,animalID),1,'first');
    idx2 = find(strcmp(T2.AnimalID,animalID),1,'first');

    x1(aa) = T1.Value(idx1);
    x2(aa) = T2.Value(idx2);
end

valid = isfinite(x1) & isfinite(x2);
x1 = x1(valid);
x2 = x2(valid);
animals = animals(valid);

n = numel(x1);

p_ttest = nan;
p_signrank = nan;
h_ttest = nan;
cohenDz = nan;

if n >= minAnimalsForStats
    try
        [h_ttest,p_ttest] = ttest(x1,x2);
    catch
        h_ttest = nan;
        p_ttest = nan;
    end

    if logical(runSignrank)
        try
            p_signrank = signrank(x1,x2);
        catch
            p_signrank = nan;
        end
    end

    d = x1 - x2;
    sd = std(d,0,'omitnan');
    if isfinite(sd) && sd > 0
        cohenDz = mean(d,'omitnan') ./ sd;
    end
end

d = x1 - x2;

mean1 = mean(x1,'omitnan');
mean2 = mean(x2,'omitnan');

if isfinite(mean2) && mean2 ~= 0
    pctChange = 100 * (mean1 - mean2) ./ mean2;
else
    pctChange = nan;
end

statRows(end+1,:) = { ...
    pairKey, freqBand, state1, state2, n, ...
    mean1, semVector(x1), ...
    mean2, semVector(x2), ...
    mean(d,'omitnan'), semVector(d), ...
    pctChange, cohenDz, ...
    p_ttest, p_signrank, h_ttest, ...
    strjoin(animals,',')}; %#ok<AGROW>

end

function T = addFDRColumns(T)

T.p_ttest_FDR = nan(height(T),1);
T.p_signrank_FDR = nan(height(T),1);

pairs = unique(T.Pair,'stable');

for pp = 1:numel(pairs)
    pairKey = pairs{pp};

    bands = unique(T.FrequencyBand(strcmp(T.Pair,pairKey)),'stable');

    for bb = 1:numel(bands)
        bandName = bands{bb};

        idx = strcmp(T.Pair,pairKey) & strcmp(T.FrequencyBand,bandName);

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

%% =========================================================================
% PLOTTING HELPERS
% =========================================================================

function plotSpectrumPanel(ax, SpectralResults, FP_animalIDs, pairKey, states, opt, stateColor)

hold(ax,'on');

legendHandles = gobjects(0);
legendText = {};

for ss = 1:numel(states)
    stateName = states{ss};

    [fRef, Cmat, confCVec] = collectCoherenceMatrix(SpectralResults, FP_animalIDs, pairKey, stateName, opt.useSquaredCoherence);

    if isempty(fRef) || isempty(Cmat)
        continue
    end

    use = fRef >= opt.fpass(1) & fRef <= opt.fpass(2) & fRef > 0;

    if ~any(use)
        continue
    end

    x = fRef(use);
    y = mean(Cmat(:,use),1,'omitnan');

    if strcmpi(opt.errorMode,'ci95')
        err = ci95Rows(Cmat(:,use));
    else
        err = semRows(Cmat(:,use));
    end

    col = getStateColor(stateName,stateColor);

    if logical(opt.showError) && ~isempty(err)
        xx = [x(:); flipud(x(:))];
        yy = [y(:) - err(:); flipud(y(:) + err(:))];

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

    % Plot Chronux confC threshold for this state.
    if logical(opt.showConfCLine)
        confCMean = mean(confCVec,'omitnan');

        if isfinite(confCMean)
            if strcmpi(opt.confCLabelMode,'value')
                labelText = sprintf('%s confC=%.2f', stateName, confCMean);
            else
                labelText = '';
            end

            yline(ax,confCMean,opt.confCLineStyle, ...
                labelText, ...
                'Color',col, ...
                'LineWidth',opt.confCLineWidth, ...
                'HandleVisibility','off', ...
                'LabelHorizontalAlignment','left', ...
                'LabelVerticalAlignment','bottom');
        end
    end
end

set(ax,'XScale','log');
xlim(ax,opt.fpass);
ylim(ax,[0 1]);
% Keep log-scaled x-axis, but show decimal tick labels instead of 10^x
% xt = [0.001 0.002 0.005 0.01 0.02 0.05 0.1 0.2 0.5 1];
xt = [0.001 0.01 0.02 0.1 0.3 1];

xt = xt(xt >= opt.fpass(1) & xt <= opt.fpass(2));

set(ax, ...
    'XTick', xt, ...
    'XTickLabel', arrayfun(@(x) sprintf('%g', x), xt, 'UniformOutput', false));

xline(ax,0.02,'--k','LineWidth',0.75,'HandleVisibility','off');
xline(ax,0.10,'--k','LineWidth',0.75,'HandleVisibility','off');
xline(ax,0.35,'--k','LineWidth',0.75,'HandleVisibility','off');

if ~isempty(legendHandles)
    legend(ax,legendHandles,legendText, ...
        'Location','best','Box','off', ...
        'FontName',opt.fontName,'FontSize',opt.fontSize-1);
end

end

function plotBandBarPanel(ax, T, StatsTable, pairKey, freqBand, states, opt, stateColor)

hold(ax,'on');

xPos = 1:numel(states);
barX = containers.Map();

for ss = 1:numel(states)
    stateName = states{ss};
    x = xPos(ss);

    barX(stateName) = x;

    vals = T.Value(strcmp(T.Pair,pairKey) & ...
                   strcmp(T.FrequencyBand,freqBand) & ...
                   strcmp(T.State,stateName));

    vals = vals(isfinite(vals));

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

ylim(ax,[0 1.15]);

if logical(opt.showStatsStars)
    addStatsStars(ax, StatsTable, pairKey, freqBand, barX, states, T, opt);
end

end

function addStatsStars(ax, StatsTable, pairKey, freqBand, barX, states, T, opt)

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

S = StatsTable(strcmp(StatsTable.Pair,pairKey) & ...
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
dataTop = 0;
for ss = 1:numel(states)
    v = T.Value(strcmp(T.Pair,pairKey) & ...
        strcmp(T.FrequencyBand,freqBand) & strcmp(T.State,states{ss}));
    v = v(isfinite(v));
    if ~isempty(v)
        upperErr = mean(v)+semVector(v);
        candidates = [dataTop; v(:); upperErr];
        dataTop = max(candidates(isfinite(candidates)));
    end
end
baseY = dataTop + 0.08;
stepY = 0.12;
barHeight = 0.018;
textGap = 0.016;
neededTop = baseY + (nLevels-1)*stepY + barHeight + 0.09;
set(ax,'YLim',[0 max(1.15,neededTop)]);

for rr = 1:numel(records)
    r = records(rr);
    y = baseY + (r.level-1)*stepY;
    plot(ax,[r.x1 r.x1 r.x2 r.x2], ...
        [y y+barHeight y+barHeight y],'-k', ...
        'LineWidth',1,'HandleVisibility','off');
    text(ax,(r.x1+r.x2)/2,y+barHeight+textGap,r.label, ...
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

%% =========================================================================
% DATA HELPERS
% =========================================================================

function [f, c, confC] = getAnimalCoherence(SpectralResults, animalID, pairKey, stateName, useSquaredCoherence)

f = [];
c = [];
confC = nan;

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

if logical(useSquaredCoherence)
    if isfield(S,'C2_mean') && ~isempty(S.C2_mean)
        c = S.C2_mean(:);
    elseif isfield(S,'C_mean') && ~isempty(S.C_mean)
        c = S.C_mean(:).^2;
    else
        return
    end
else
    if isfield(S,'C_mean') && ~isempty(S.C_mean)
        c = S.C_mean(:);
    else
        return
    end
end

if isfield(S,'confC_mean') && ~isempty(S.confC_mean) && isfinite(S.confC_mean)
    confC = S.confC_mean;
    if logical(useSquaredCoherence)
        confC = confC.^2;
    end
end

if numel(c) ~= numel(f)
    f = [];
    c = [];
    confC = nan;
end

end

function [fRef, Cmat, confCVec] = collectCoherenceMatrix(SpectralResults, FP_animalIDs, pairKey, stateName, useSquaredCoherence)

fRef = [];
Cmat = [];
confCVec = [];

for aa = 1:numel(FP_animalIDs)
    animalID = FP_animalIDs{aa};

    [f,c,confC] = getAnimalCoherence(SpectralResults, animalID, pairKey, stateName, useSquaredCoherence);

    if isempty(f) || isempty(c)
        continue
    end

    if isempty(fRef)
        fRef = f(:)';
        cVec = c(:)';
    else
        if numel(f) ~= numel(fRef) || any(abs(f(:)' - fRef) > 1e-9)
            cVec = interp1(f,c,fRef,'linear',nan);
        else
            cVec = c(:)';
        end
    end

    Cmat(end+1,:) = cVec; %#ok<AGROW>
    confCVec(end+1,1) = confC; %#ok<AGROW>
end

end

function val = extractBandMean(f,c,fLow,fHigh)

val = nan;

if isempty(f) || isempty(c)
    return
end

f = f(:);
c = c(:);

valid = isfinite(f) & isfinite(c);
f = f(valid);
c = c(valid);

use = f >= fLow & f <= fHigh;

if any(use)
    val = mean(c(use),'omitnan');
else
    fCenter = mean([fLow fHigh]);
    [~,idx] = min(abs(f - fCenter));
    if ~isempty(idx)
        val = c(idx);
    end
end

end

%% =========================================================================
% DEFINITIONS / STYLE
% =========================================================================

function pairMap = getPairMap()

pairMap = struct();

pairMap.NE_CBV_vs_NE_GFP.display = 'NE vs CBV';
pairMap.NE_CBV_vs_NE_GFP.sig1Label = 'CBV';
pairMap.NE_CBV_vs_NE_GFP.sig2Label = 'NE';

pairMap.ACh_CBV_vs_ACh_GFP.display = 'ACh vs CBV';
pairMap.ACh_CBV_vs_ACh_GFP.sig1Label = 'CBV';
pairMap.ACh_CBV_vs_ACh_GFP.sig2Label = 'ACh';

pairMap.NE_CBV_vs_Pupil.display = 'Pupil vs CBV';
pairMap.NE_CBV_vs_Pupil.sig1Label = 'CBV';
pairMap.NE_CBV_vs_Pupil.sig2Label = 'Pupil';

pairMap.NE_GFP_vs_Pupil.display = 'NE vs Pupil';
pairMap.NE_GFP_vs_Pupil.sig1Label = 'NE';
pairMap.NE_GFP_vs_Pupil.sig2Label = 'Pupil';

pairMap.ACh_GFP_vs_Pupil.display = 'ACh vs Pupil';
pairMap.ACh_GFP_vs_Pupil.sig1Label = 'ACh';
pairMap.ACh_GFP_vs_Pupil.sig2Label = 'Pupil';

end

function titleText = getPairTitle(pairKey, useCaMKIIaNames)

pairMap = getPairMap();

if ~isfield(pairMap,pairKey)
    titleText = pairKey;
    return
end

sig1 = pairMap.(pairKey).sig1Label;
sig2 = pairMap.(pairKey).sig2Label;

sig1 = mapPairLabel(sig1,useCaMKIIaNames);
sig2 = mapPairLabel(sig2,useCaMKIIaNames);

titleText = [sig2 ' vs ' sig1];

end

function lbl = mapPairLabel(sig, useCaMKIIaNames)

if ~useCaMKIIaNames
    lbl = sig;
    return
end

switch sig
    case 'NE'
        lbl = 'CaMKIIa RH';
    case 'ACh'
        lbl = 'CaMKIIa LH';
    case 'CBV'
        lbl = 'CBV';
    case 'Pupil'
        lbl = 'Pupil';
    otherwise
        lbl = sig;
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