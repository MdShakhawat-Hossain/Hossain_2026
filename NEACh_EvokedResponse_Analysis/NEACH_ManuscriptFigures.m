function NEACH_ManuscriptFigures(results, animalIDs, outputFolder, varargin)
% NEACH_MANUSCRIPTFIGURES Create Figure 1 and eight organized supplements.
% All figure-specific functions and their private helpers live in this file.
% FIXED channels: RH = NE (GFP_P_NE) + CBV_P_NE;
%                 LH = ACh (GFP_P_ACh) + CBV_P_ACh.
% There is NO selectable hemisphere setting in the NE/ACh cohort.
% No analysis values are overwritten in AllResults.mat.
%
% Example:
% NEACH_ManuscriptFigures(AllResults, animalIDs, outputFolder);


options = inputParser;
addParameter(options, 'rootFolder', 'D:\NEACh');
addParameter(options, 'makeMain', true);
addParameter(options, 'makeSupplement1', true);
addParameter(options, 'makeSupplement2', true);
addParameter(options, 'makeSupplement3', false);
addParameter(options, 'makeSupplement4', true);
addParameter(options, 'makeSupplement5', true);
addParameter(options, 'makeSupplement6', true);
addParameter(options, 'makeSupplement7', true);
addParameter(options, 'makeSupplement8', false);
addParameter(options, 'makeSupplement9', true);
addParameter(options, 'makeHighLowComparisons', true); % NE/ACh and whisk-speed tertile analyses; no pupil
addParameter(options, 'timeLimits', [-5 15]);
addParameter(options, 'nmLimits', [-3 5]);
addParameter(options, 'cbvLimits', [-0.5 0.7]);
addParameter(options, 'whiskLimits', [0 200]);
addParameter(options, 'stimPeriod', [0 1]);
addParameter(options, 'screenMAD', 3.0);
addParameter(options, 'scatterRateHz', 10);
parse(options, varargin{:});
settings = options.Results;

if ~isfolder(outputFolder)
    mkdir(outputFolder);
end

% The source files are loaded only to calculate the behavioral top row.
% Sensory analyses use saved results. Volitional whisking panels use only 2-5 s events.
source = struct('stim', struct(), 'whisk', struct());
if settings.makeMain || settings.makeSupplement1 || settings.makeSupplement2 || settings.makeSupplement4 || settings.makeSupplement5 || settings.makeSupplement6 || settings.makeSupplement7 || settings.makeSupplement8 || settings.makeSupplement9 || settings.makeHighLowComparisons
    source = loadBehaviorSource(settings.rootFolder);
end

activeResults = selectIntermediateWhisking(results, animalIDs, source.whisk);

jobs = {
    'Figure1_Main', settings.makeMain, @() figure1Main(activeResults, animalIDs, outputFolder, source, settings);
    'Figure1_Supplement1', settings.makeSupplement1, @() figure1Supplement1(activeResults, animalIDs, outputFolder, source);
    'Figure1_Supplement2', settings.makeSupplement2, @() figure1Supplement2(activeResults, animalIDs, outputFolder);
    'Figure1_Supplement3', settings.makeSupplement3, @() figure1Supplement3(activeResults, animalIDs, outputFolder);
    'Figure1_Supplement4', settings.makeSupplement4, @() figure1Supplement4(activeResults, animalIDs, outputFolder);
    'Figure1_Supplement5', settings.makeSupplement5, @() figure1Supplement5(activeResults, animalIDs, outputFolder);
    'Figure1_Supplement6', settings.makeSupplement6, @() figure1Supplement6(animalIDs, outputFolder, source);
    'Figure1_Supplement7', settings.makeSupplement7, @() figure1Supplement7(activeResults, animalIDs, outputFolder);
    'Figure1_Supplement8', settings.makeSupplement8, @() figure1Supplement8(activeResults, animalIDs, outputFolder, settings.scatterRateHz);
    'Figure1_Supplement9', settings.makeSupplement9, @() figure1Supplement9(activeResults, animalIDs, outputFolder);
    'HighLow_Comparisons', settings.makeHighLowComparisons, @() highLowComparisonSuite(activeResults,animalIDs,outputFolder,source)
};

for jobIndex = 1:size(jobs, 1)
    if ~jobs{jobIndex, 2}
        continue;
    end
    try
        jobs{jobIndex, 3}();
        fprintf('Created %s\n', jobs{jobIndex, 1});
    catch errorInfo
        warning('NEACH:ManuscriptFigure', '%s failed:\n%s', jobs{jobIndex, 1}, getReport(errorInfo, 'extended', 'hyperlinks', 'off'));
    end
end

if settings.makeMain || settings.makeSupplement4
    try
        exportSlopeStatistics(activeResults, animalIDs, outputFolder);
    catch errorInfo
        warning('Could not export class-conditioned slope statistics: %s', errorInfo.message);
    end
end
end

%% Figures 1 and 2: mean responses, response classes, and mouse-level slopes
function figure1Main(results, animalIDs, outputFolder, source, settings)
conditions = {'Contra', 'Auditory', 'Whisking'};
conditionTitles = {'Sensory whisker stimulation', 'Auditory stimulation', 'Volitional whisking (2-5 s)'};
time = linspace(-5, 15, 601);

% Figure 1: behavior, population means, NE classes, and matched CBV.
layout1 = createPage(4, 3);
figureHandle1 = layout1.Parent;

% Figure 2: ACh classes, matched CBV, and all component slope statistics.
layout2 = createPage(3, 3);
figureHandle2 = layout2.Parent;

for column = 1:3
    condition = conditions{column};

    ax = nexttile(layout1, column);
    [whiskTime, speed, whiskEvents] = behaviorTraces(source, animalIDs, condition);
    plotPopulationTrace(ax, whiskTime, speed, [0.24 0.24 0.24], 'Whisk speed', whiskEvents);
    title(ax, conditionTitles{column}, 'FontSize', 9);
    % Display limits adapt to the event-based mean and 95% CI. In particular,
    % whisking speed is not capped at the previous 200-unit limit.
    ylim(ax, mainWhiskLimits(speed, whiskEvents, settings.whiskLimits));
    decorateEventAxis(ax, condition);
    xlabel(ax, '');
    if column == 1
        ylabel(ax, 'Whisk speed');
    else
        ylabel(ax, '');
    end

    ax = nexttile(layout1, 3 + column);
    [~, ne] = populationTraces(results, animalIDs, 'RH', condition, 'NM', time);
    [~, ach] = populationTraces(results, animalIDs, 'LH', condition, 'NM', time);
    [~, rightCBV] = populationTraces(results, animalIDs, 'RH', condition, 'CBV', time);
    [~, leftCBV] = populationTraces(results, animalIDs, 'LH', condition, 'CBV', time);
    combinedCBV = mean(cat(3, rightCBV, leftCBV), 3, 'omitnan');

    % Each condition has its own response scale. The original fixed limits
    % obscured auditory responses; zero must line up on the two y-axes.
    cbvEvents = combinedCBVEventTracesNEACH(results,animalIDs,condition,time);
    neEvents = eventTracesNEACH(results,animalIDs,'RH',condition,'NM',time);
    achEvents = eventTracesNEACH(results,animalIDs,'LH',condition,'NM',time);
    [cbvYLim, nmYLim] = mainAlignedDualLimits(time, cbvEvents, ...
        neEvents, achEvents, settings.cbvLimits, settings.nmLimits);

    hold(ax, 'on');
    yyaxis(ax, 'left');
    plotPopulationTrace(ax,time,combinedCBV,palette('CBV'),'CBV',cbvEvents);
    ylim(ax, cbvYLim);
    ax.YAxis(1).Color = palette('CBV');
    ylabel(ax, 'CBV (%)');

    yyaxis(ax, 'right');
    plotPopulationTrace(ax,time,ne,palette('NE'),'NE',neEvents);
    plotPopulationTrace(ax,time,ach,palette('ACh'),'ACh',achEvents);
    ylim(ax, nmYLim);
    ax.YAxis(2).Color = [0.2 0.2 0.2];
    ylabel(ax, 'NE / ACh (%)');

    decorateEventAxis(ax, condition);
    xlabel(ax, '');
    if column > 1
        yyaxis(ax, 'left');
        ylabel(ax, '');
        yyaxis(ax, 'right');
        ylabel(ax, '');
    end
    if column == 1
        addSignalLegend(ax);
    end

    [neGroups, neCBV, neCounts, neEvents, neCBVEvents] = phenotypeTraces(results, animalIDs, 'RH', condition, time);
    [achGroups, achCBV, achCounts, achEvents, achCBVEvents] = phenotypeTraces(results, animalIDs, 'LH', condition, time);

    % NE response and its matching CBV are on Figure 1.
    nePanels = {neGroups, neCBV};
    neEventPanels = {neEvents, neCBVEvents};
    for row = 1:2
        ax = nexttile(layout1, (row + 1) * 3 + column);
        isCBV = row == 2;
        plotPhenotype(ax, time, nePanels{row}, neCounts, condition, isCBV, 'NE', neEventPanels{row});
        if column == 1
            if isCBV
                title(ax, 'CBV matched to NE', 'FontSize', 9);
            else
                title(ax, 'NE response groups', 'FontSize', 9);
            end
        end
        if isCBV
            ylim(ax, classResponseLimits(time, neCBVEvents, settings.cbvLimits));
            ylabel(ax, 'CBV (%)');
        else
            ylim(ax, classResponseLimits(time, neEvents, settings.nmLimits));
            ylabel(ax, 'NE (%)');
        end
        decorateEventAxis(ax, condition);
        if column > 1
            ylabel(ax, '');
        end
        if row == 1
            xlabel(ax, '');
            if column == 1
                legend(ax, 'show', 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 7);
            end
        end
    end

    % ACh response and its matching CBV are on Figure 2.
    achPanels = {achGroups, achCBV};
    achEventPanels = {achEvents, achCBVEvents};
    for row = 1:2
        ax = nexttile(layout2, (row - 1) * 3 + column);
        isCBV = row == 2;
        plotPhenotype(ax, time, achPanels{row}, achCounts, condition, isCBV, 'ACh', achEventPanels{row});
        title(ax, conditionTitles{column}, 'FontSize', 9);
        if isCBV
            ylim(ax, classResponseLimits(time, achCBVEvents, settings.cbvLimits));
            ylabel(ax, 'CBV (%)');
        else
            ylim(ax, classResponseLimits(time, achEvents, settings.nmLimits));
            ylabel(ax, 'ACh (%)');
        end
        decorateEventAxis(ax, condition);
        if column > 1
            ylabel(ax, '');
        end
        if row == 1
            xlabel(ax, '');
            if column == 1
                legend(ax, 'show', 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 7);
            end
        end
    end

    % All three NE and both ACh components remain in the Figure 2 stats.
    ax = nexttile(layout2, 6 + column);
    plotSlopeSummary(ax, results, animalIDs, condition, settings.screenMAD);
    title(ax, 'Mouse-level NM-CBV slopes', 'FontSize', 9);
end

saveManuscriptFigure(figureHandle1, outputFolder, 'Figure1_Main', 'Figure 1 | Whisking, neuromodulators, and NE-associated CBV');
saveManuscriptFigure(figureHandle2, outputFolder, 'Figure2_Main', 'Figure 2 | ACh-associated CBV and mouse-level response slopes');
end

function addSignalLegend(ax)
hold(ax, 'on');
hNE = plot(ax, NaN, NaN, '-', 'Color', palette('NE'), 'LineWidth', 1.7);
hACh = plot(ax, NaN, NaN, '-', 'Color', palette('ACh'), 'LineWidth', 1.7);
hCBV = plot(ax, NaN, NaN, '-', 'Color', palette('CBV'), 'LineWidth', 1.7);
legend(ax, [hNE hACh hCBV], {'NE', 'ACh', 'CBV'}, 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 6);
end

%% Supplement 1: ipsilateral and contralateral whisker-stimulus responses
function figure1Supplement1(results, animalIDs, outputFolder, ~)
layout = createPage(2, 1);
figureHandle = layout.Parent;
time = linspace(-5, 15, 601);

ax = nexttile(layout, 1);
[~, neContra] = populationTraces(results, animalIDs, 'RH', 'Contra', 'NM', time);
[~, neIpsi] = populationTraces(results, animalIDs, 'RH', 'Ipsi', 'NM', time);
[~, achContra] = populationTraces(results, animalIDs, 'LH', 'Contra', 'NM', time);
[~, achIpsi] = populationTraces(results, animalIDs, 'LH', 'Ipsi', 'NM', time);
hold(ax, 'on');
yyaxis(ax, 'left');
plotPopulationTrace(ax, time, neContra, [0.27 0.57 0.13], 'NE contra', eventTracesNEACH(results,animalIDs,'RH','Contra','NM',time));
plotPopulationTrace(ax, time, neIpsi, [0.62 0.78 0.40], 'NE ipsi', eventTracesNEACH(results,animalIDs,'RH','Ipsi','NM',time));
ylabel(ax, 'NE ΔF/F (%)');
ylim(ax, [-3 5]);
ax.YAxis(1).Color = palette('NE');
yyaxis(ax, 'right');
plotPopulationTrace(ax, time, achContra, [0.03 0.37 0.77], 'ACh contra', eventTracesNEACH(results,animalIDs,'LH','Contra','NM',time));
plotPopulationTrace(ax, time, achIpsi, [0.48 0.72 0.93], 'ACh ipsi', eventTracesNEACH(results,animalIDs,'LH','Ipsi','NM',time));
ylabel(ax, 'ACh ΔF/F (%)');
ylim(ax, [-3 5]);
ax.YAxis(2).Color = palette('ACh');
title(ax, 'NE and ACh | contra versus ipsi');
decorateEventAxis(ax, 'Contra');
legend(ax, 'show', 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 7);

ax = nexttile(layout, 2);
[~, rhContra] = populationTraces(results, animalIDs, 'RH', 'Contra', 'CBV', time);
[~, rhIpsi] = populationTraces(results, animalIDs, 'RH', 'Ipsi', 'CBV', time);
[~, lhContra] = populationTraces(results, animalIDs, 'LH', 'Contra', 'CBV', time);
[~, lhIpsi] = populationTraces(results, animalIDs, 'LH', 'Ipsi', 'CBV', time);
hold(ax, 'on');
yyaxis(ax, 'left');
plotPopulationTrace(ax, time, rhContra, [0.85 0.14 0.18], 'CBV RH contra', eventTracesNEACH(results,animalIDs,'RH','Contra','CBV',time));
plotPopulationTrace(ax, time, rhIpsi, [0.95 0.57 0.58], 'CBV RH ipsi', eventTracesNEACH(results,animalIDs,'RH','Ipsi','CBV',time));
ylabel(ax, 'CBV RH ΔF/F (%)');
ylim(ax, [-0.8 1.0]);
ax.YAxis(1).Color = [0.85 0.14 0.18];
yyaxis(ax, 'right');
plotPopulationTrace(ax, time, lhContra, [0.48 0.05 0.11], 'CBV LH contra', eventTracesNEACH(results,animalIDs,'LH','Contra','CBV',time));
plotPopulationTrace(ax, time, lhIpsi, [0.73 0.39 0.46], 'CBV LH ipsi', eventTracesNEACH(results,animalIDs,'LH','Ipsi','CBV',time));
ylabel(ax, 'CBV LH ΔF/F (%)');
ylim(ax, [-0.8 1.0]);
ax.YAxis(2).Color = [0.48 0.05 0.11];
title(ax, 'Matched CBV | hemisphere comparison');
decorateEventAxis(ax, 'Contra');
legend(ax, 'show', 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 7);

saveManuscriptFigure(figureHandle, outputFolder, 'Figure1_Supplement1', 'Supplement 1 | Contra and ipsi whisker stimulation');
end

%% Supplement 2: individual mouse population traces, same limits across columns
function figure1Supplement2(results, animalIDs, outputFolder)
layout = createPage(4, 3);
figureHandle = layout.Parent;
conditions = {'Contra', 'Auditory', 'Whisking'};
labels = {'NE', 'ACh', 'CBV RH', 'CBV LH'};
hems = {'RH', 'LH', 'RH', 'LH'};
signals = {'NM', 'NM', 'CBV', 'CBV'};
time = linspace(-5, 15, 601);

for row = 1:4
    for column = 1:3
        ax = nexttile(layout, (row - 1) * 3 + column);
        [~, data] = populationTraces(results, animalIDs, hems{row}, conditions{column}, signals{row}, time);
        hold(ax, 'on');
        for mouse = 1:size(data, 1)
            if any(isfinite(data(mouse, :)))
                plot(ax, time, data(mouse, :), '-', 'Color', [0.73 0.73 0.73], 'LineWidth', 0.7, 'HandleVisibility', 'off');
            end
        end
        plotPopulationTrace(ax,time,data,palette(labels{row}),labels{row}, ...
            eventTracesNEACH(results,animalIDs,hems{row},conditions{column},signals{row},time));
        title(ax, [labels{row} ' | ' conditionTitle(conditions{column})], 'FontSize', 8);
        ylabel(ax, [labels{row} ' ΔF/F (%)']);
        if row <= 2
            ylim(ax, [-3 5]);
        else
            ylim(ax, [-0.8 1.0]);
        end
        decorateEventAxis(ax, conditions{column});
    end
end
saveManuscriptFigure(figureHandle, outputFolder, 'Figure1_Supplement2', 'Supplement 2 | Individual-animal responses (2-5 s whisking)');
end

%% Supplement 3: preserved heatmap design; each NM is paired with its CBV
function figure1Supplement3(results, animalIDs, outputFolder)
layout = createPage(4, 3);
figureHandle = layout.Parent;
conditions = {'Contra', 'Auditory', 'Whisking'};
time = linspace(-5, 15, 601);
for column = 1:3
    for row = 1:4
        ax = nexttile(layout, (row - 1) * 3 + column);
        hemisphere = 'RH';
        signal = 'NM';
        label = 'NE';
        if row >= 3
            hemisphere = 'LH';
            label = 'ACh';
        end
        if mod(row, 2) == 0
            signal = 'CBV';
            label = 'CBV';
        end
        [data, nTrials] = matchedHeatmap(results, animalIDs, hemisphere, conditions{column}, signal, time);
        if ~isempty(data)
            imagesc(ax, time, 1:size(data, 1), data);
            axis(ax, 'xy');
            finiteValues = data(isfinite(data));
            if ~isempty(finiteValues)
                amplitudeLimit = max(eps, prctile(abs(finiteValues), 97));
                clim(ax, [-amplitudeLimit amplitudeLimit]);
            end
            colormap(ax, heatmapColors(palette(label)));
            colorbar(ax);
        else
            emptyPanel(ax, 'No matched trials');
        end
        ylabel(ax, 'Event Number');
        title(ax, sprintf('%s | %s | n=%d', conditionTitle(conditions{column}), label, nTrials), 'FontSize', 8);
        xlim(ax, [-5 15]);
        if nTrials > 0
            ylim(ax, [0.5 size(data, 1) + 0.5]);
        end
        decorateEventAxis(ax, conditions{column});
    end
end
saveManuscriptFigure(figureHandle, outputFolder, 'Figure1_Supplement3', 'Supplement 3 | Matched-trial heatmaps');
end

%% Supplement 4: the five component windows, per-mouse fits and true slope tests
function figure1Supplement4(results, animalIDs, outputFolder)
conditions = {'Contra', 'Auditory', 'Whisking'};
sensoryNames = {
    'EarlyNE_Dip', 'Early NE versus initial CBV', 'RH';
    'NETrough_Hyperemia', 'NE trough versus hyperemia', 'RH';
    'LateNE_Undershoot', 'Late NE versus undershoot', 'RH';
    'InitialACh_Hyperemia', 'Initial ACh versus hyperemia', 'LH';
    'SustainedACh_Hyperemia', 'Sustained ACh versus hyperemia', 'LH'
};
whiskingNames = {
    'WhiskOnset', 'NE at whisk onset', 'RH';
    'WhiskSustained', 'NE during sustained whisking', 'RH';
    'WhiskOnset', 'ACh at whisk onset', 'LH';
    'WhiskSustained', 'ACh during sustained whisking', 'LH'
};

for conditionIndex = 1:numel(conditions)
    condition = conditions{conditionIndex};
    comparisonNames = sensoryNames;
    if strcmp(condition, 'Whisking')
        comparisonNames = whiskingNames;
    end

    layout = createPage(3, 2);
    figureHandle = layout.Parent;
    allSlopes = nan(numel(animalIDs), size(comparisonNames, 1));
    qcShown = zeros(size(comparisonNames, 1), 1);
    qcExcluded = zeros(size(comparisonNames, 1), 1);

    for comparisonIndex = 1:size(comparisonNames, 1)
        ax = nexttile(layout, comparisonIndex);
        hold(ax, 'on');
        key = comparisonNames{comparisonIndex, 1};
        hemisphere = comparisonNames{comparisonIndex, 3};
        xAll = [];
        yAll = [];

        mouseColors = lines(numel(animalIDs));
        for mouse = 1:numel(animalIDs)
            comparison = getComparison(results, animalIDs{mouse}, condition, hemisphere, key);
            [x, y] = screenedValues(comparison);
            xAll = [xAll; x]; %#ok<AGROW>
            yAll = [yAll; y]; %#ok<AGROW>
            allSlopes(mouse, comparisonIndex) = medianSlope(x, y);
            qcShown(comparisonIndex) = qcShown(comparisonIndex) + numel(x);
            if ~isempty(comparison) && isfield(comparison, 'qc')
                qcExcluded(comparisonIndex) = qcExcluded(comparisonIndex) + comparison.qc.nExcluded;
            end
            if ~isempty(x)
                scatter(ax, x, y, 8, mouseColors(mouse, :), 'filled', 'MarkerFaceAlpha', 0.24, 'HandleVisibility', 'off');
                drawFittedLine(ax, x, y, mouseColors(mouse, :));
            end
        end
        if isempty(xAll)
            emptyPanel(ax, 'No screened comparisons');
        end
        title(ax, sprintf('%s | n=%d | excluded=%d', comparisonNames{comparisonIndex, 2}, qcShown(comparisonIndex), qcExcluded(comparisonIndex)), 'FontSize', 8);
        xlabel(ax, 'NM trial mean (ΔF/F %)');
        ylabel(ax, 'CBV trial mean (ΔF/F %)');
        finishAxis(ax);
    end

    if size(comparisonNames, 1) == 4
        ax = nexttile(layout, 5);
        axis(ax, 'off');
    end

    ax = nexttile(layout, 6);
    shortLabels = {'NE-E', 'NE-T', 'NE-L', 'ACh-I', 'ACh-S'};
    if strcmp(condition, 'Whisking')
        shortLabels = {'NE-on', 'NE-sus', 'ACh-on', 'ACh-sus'};
    end
    drawSlopeTests(ax, allSlopes, shortLabels);
    filename = ['Figure1_Supplement4_' condition];
    caption = ['Supplement 4 | Component slopes | ' conditionTitle(condition)];
    saveManuscriptFigure(figureHandle, outputFolder, filename, caption);
end
end

%% Supplement 5: response classes for 2-5 s volitional whisking
function figure1Supplement5(results, animalIDs, outputFolder)
layout = createPage(2, 2);
figureHandle = layout.Parent;
time = linspace(-5, 15, 601);

for column = 1:2
    hemisphere = 'RH';
    neuromodulator = 'NE';
    if column == 2
        hemisphere = 'LH';
        neuromodulator = 'ACh';
    end
    [groups, matchedCBV, counts, groupEvents, cbvEventGroups] = phenotypeTraces(results, animalIDs, hemisphere, 'Whisking', time);
    ax = nexttile(layout, column);
    plotPhenotype(ax, time, groups, counts, 'Whisking', false, neuromodulator, groupEvents);
    title(ax, [neuromodulator ' response groups (2-5 s whisking)']);
    ylabel(ax, [neuromodulator ' ΔF/F (%)']);
    decorateEventAxis(ax, 'Whisking');
    ylim(ax, classResponseLimits(time, groupEvents, [-3 5]));
    legend(ax, 'show', 'Location', 'southoutside', 'Box', 'off');

    ax = nexttile(layout, 2 + column);
    plotPhenotype(ax, time, matchedCBV, counts, 'Whisking', true, neuromodulator, cbvEventGroups);
    title(ax, ['CBV matched to ' neuromodulator ' groups']);
    ylabel(ax, 'CBV ΔF/F (%)');
    decorateEventAxis(ax, 'Whisking');
    ylim(ax, classResponseLimits(time, cbvEventGroups, [-0.5 0.7]));
    legend(ax, 'show', 'Location', 'southoutside', 'Box', 'off');
end
saveManuscriptFigure(figureHandle, outputFolder, 'Figure1_Supplement5', 'Supplement 5 | Volitional whisking response phenotypes');
end

%% Supplement 6: Duration-stratified whisking, kept separate from Supplement 5
function figure1Supplement6(animalIDs, outputFolder, source)
% Duration grouping follows event labels in Whisk_results; it does not
% estimate duration from a truncated event-aligned whisking trace.
durationNames = {'Brief whisking (<2 s)', 'Intermediate whisking (2–5 s)', 'Long whisking (>5 s)'};
durationIDs = {'Brief', 'Intermediate', 'Long'};
time = linspace(-5, 15, 601);
layout = createPage(6, 3);
figureHandle = layout.Parent;

for column = 1:3
    duration = durationIDs{column};
    data = whiskDurationTraces(source.whisk, animalIDs, duration, time);
    ax = nexttile(layout, column);
    plotPopulationTrace(ax,time,data.movement,[0.15 0.15 0.15],'Absolute whisker angular velocity',data.event.movement);
    title(ax, durationNames{column}, 'FontSize', 9);
    ylabel(ax, 'Whisk speed');
    ylim(ax, mainWhiskLimits(data.movement, data.event.movement, [0 200]));
    decorateEventAxis(ax, 'Whisking');

    ax = nexttile(layout, 3 + column);
    hold(ax, 'on');
    yyaxis(ax, 'left');
    combinedCBV = mean(cat(3, data.CBV_RH, data.CBV_LH), 3, 'omitnan');
    plotPopulationTrace(ax,time,combinedCBV,palette('CBV'),'Combined CBV',data.event.CBV);
    ylabel(ax, 'CBV ΔF/F (%)');
    ax.YAxis(1).Color = palette('CBV');
    ylim(ax, automaticLimits(combinedCBV, [-0.5 0.7], false));
    yyaxis(ax, 'right');
    plotPopulationTrace(ax,time,data.NE,palette('NE'),'NE',data.event.NE);
    plotPopulationTrace(ax,time,data.ACh,palette('ACh'),'ACh',data.event.ACh);
    ylabel(ax, 'NM ΔF/F (%)');
    ax.YAxis(2).Color = [0.25 0.25 0.25];
    ylim(ax, automaticLimits([data.NE; data.ACh], [-3 5], false));
    title(ax, 'NE + ACh + CBV', 'FontSize', 8);
    decorateEventAxis(ax, 'Whisking');

    groupPanels = {data.NEGroups, data.NECBV, data.AChGroups, data.AChCBV};
    eventGroupPanels = {data.NEEvents, data.NECBVEvents, data.AChEvents, data.AChCBVEvents};
    countPanels = {data.NECounts, data.NECounts, data.AChCounts, data.AChCounts};
    panelTitles = {'NE response classes', 'CBV matched to NE', 'ACh response classes', 'CBV matched to ACh'};
    for row = 1:4
        ax = nexttile(layout, (row + 1) * 3 + column);
        nm = 'NE';
        if row > 2
            nm = 'ACh';
        end
        plotPhenotype(ax,time,groupPanels{row},countPanels{row},'Whisking',mod(row,2)==0,nm,eventGroupPanels{row});
        title(ax, panelTitles{row}, 'FontSize', 8);
        if mod(row, 2) == 0
            ylabel(ax, 'CBV ΔF/F (%)');
        else
            ylabel(ax, [nm ' ΔF/F (%)']);
        end
        if mod(row, 2) == 0
            ylim(ax, classResponseLimits(time, eventGroupPanels{row}, [-0.5 0.7]));
        else
            ylim(ax, classResponseLimits(time, eventGroupPanels{row}, [-3 5]));
        end
        decorateEventAxis(ax, 'Whisking');
    end
end
saveManuscriptFigure(figureHandle, outputFolder, 'Figure1_Supplement6', 'Supplement 6 | Neuromodulation and CBV by whisking duration');
end

function data = whiskDurationTraces(whiskSource, animalIDs, duration, time)
% Each mouse contributes one average per condition and response class.
nMice = numel(animalIDs);
blank = nan(nMice, numel(time));
data = struct('movement', blank, 'NE', blank, 'ACh', blank, 'CBV_RH', blank, 'CBV_LH', blank);
data.event = struct('movement',nan(0,numel(time)),'NE',nan(0,numel(time)), ...
    'ACh',nan(0,numel(time)),'CBV',nan(0,numel(time)), ...
    'CBV_RH',nan(0,numel(time)),'CBV_LH',nan(0,numel(time)));
[data.NEEvents,data.NECBVEvents,~] = emptyDurationGroups(0,time,{'Negative','Positive','Biphasic'});
[data.AChEvents,data.AChCBVEvents,~] = emptyDurationGroups(0,time,{'Negative','Positive'});
[data.NEGroups, data.NECBV, data.NECounts] = emptyDurationGroups(nMice, time, {'Negative', 'Positive', 'Biphasic'});
[data.AChGroups, data.AChCBV, data.AChCounts] = emptyDurationGroups(nMice, time, {'Negative', 'Positive'});
matchedKeys = {};

for mouse = 1:nMice
    animal = animalIDs{mouse};
    if ~isfield(whiskSource, animal)
        continue;
    end
    events = whiskSource.(animal);
    names = fieldnames(events);
    movementRows = [];
    nmRows = {[], []};
    cbvRows = {[], []};
    classRowsNM = {struct(), struct()};
    classRowsCBV = {struct(), struct()};
    % Fixed sensor/channel mapping, NOT a hemisphere-selection mechanism.
    % h=1: RH NE with CBV_P_NE; h=2: LH ACh with CBV_P_ACh.
    signalNames = {'GFP_P_NE', 'GFP_P_ACh'};
    cbvNames = {'CBV_P_NE', 'CBV_P_ACh'};
    groupNames = {{'Negative', 'Positive', 'Biphasic'}, {'Negative', 'Positive'}};
    for h = 1:2
        for group = 1:numel(groupNames{h})
            name = groupNames{h}{group};
            classRowsNM{h}.(name) = [];
            classRowsCBV{h}.(name) = [];
        end
    end

    for keyIndex = 1:numel(names)
        key = names{keyIndex};
        if ~matchesWhiskDuration(key, duration)
            continue;
        end
        if ~isfield(events.(key), 'Awake')
            continue;
        end
        matchedKeys{end+1} = key; %#ok<AGROW>
        event = events.(key).Awake;
        % Trial QC masks are specific to this event set and physical hemisphere.
        % Preserve original event row identity so combined CBV counts each
        % physical whisking event once, never twice across hemispheres.
        acceptedHem = {[], []};
        [angle, tAngle] = signalTrials(event, 'whiskerAngle');
        if ~isempty(angle)
            dt = median(diff(tAngle));
            speed = abs([zeros(size(angle, 1), 1), diff(angle, 1, 2)]) ./ dt;
            speed = movmean(speed, max(1, round(0.2 / dt)), 2);
            sampled = interpolateRows(tAngle,speed,time);
            movementRows = [movementRows; sampled]; %#ok<AGROW>
            data.event.movement = [data.event.movement;sampled]; %#ok<AGROW>
        end

        for h = 1:2
            [nm, tNM] = signalTrials(event, signalNames{h});
            [cbv, tCBV] = signalTrials(event, cbvNames{h});
            if isempty(nm) || isempty(cbv) || ~isequal(size(nm), size(cbv)) || ~isequal(tNM, tCBV)
                continue;
            end
            signalName = 'NE';
            if h == 2
                signalName = 'ACh';
            end
            classData = NEACH_WholeTrial('classify', nm, cbv, tNM, signalName);
            good = ~classData.qc.artifactExcluded(:);
            acceptedHem{h} = good;
            if ~any(good)
                continue;
            end
            nmInterp = interpolateRows(tNM, nm, time);
            cbvInterp = interpolateRows(tNM, cbv, time);
            nmRows{h} = [nmRows{h}; nmInterp(good, :)]; %#ok<AGROW>
            cbvRows{h} = [cbvRows{h}; cbvInterp(good, :)]; %#ok<AGROW>
            if h == 1
                data.event.NE = [data.event.NE;nmInterp(good,:)]; %#ok<AGROW>
                data.event.CBV_RH = [data.event.CBV_RH;cbvInterp(good,:)]; %#ok<AGROW>
            else
                data.event.ACh = [data.event.ACh;nmInterp(good,:)]; %#ok<AGROW>
                data.event.CBV_LH = [data.event.CBV_LH;cbvInterp(good,:)]; %#ok<AGROW>
            end
            for groupIndex = 1:numel(groupNames{h})
                group = groupNames{h}{groupIndex};
                mask = classMask(classData.classes.labels(:), good, group, 'RH', 'Whisking');
                if h == 2
                    mask = classMask(classData.classes.labels(:), good, group, 'LH', 'Whisking');
                end
                classRowsNM{h}.(group) = [classRowsNM{h}.(group); nmInterp(mask, :)]; %#ok<AGROW>
                classRowsCBV{h}.(group) = [classRowsCBV{h}.(group); cbvInterp(mask, :)]; %#ok<AGROW>
                if h == 1
                    data.NEEvents.(group) = [data.NEEvents.(group);nmInterp(mask,:)]; %#ok<AGROW>
                    data.NECBVEvents.(group) = [data.NECBVEvents.(group);cbvInterp(mask,:)]; %#ok<AGROW>
                else
                    data.AChEvents.(group) = [data.AChEvents.(group);nmInterp(mask,:)]; %#ok<AGROW>
                    data.AChCBVEvents.(group) = [data.AChCBVEvents.(group);cbvInterp(mask,:)]; %#ok<AGROW>
                end
                if h == 1
                    data.NECounts.(group) = data.NECounts.(group) + nnz(mask);
                else
                    data.AChCounts.(group) = data.AChCounts.(group) + nnz(mask);
                end
            end
        end
        % Combined CBV has one row per physical event rather than two sides.
        [cbvRH, tRH] = signalTrials(event,'CBV_P_NE');
        [cbvLH, tLH] = signalTrials(event,'CBV_P_ACh');
        if ~isempty(cbvRH) && ~isempty(cbvLH) && isequal(tRH,tLH) && isequal(size(cbvRH),size(cbvLH))
            rightMask=acceptedHem{1};leftMask=acceptedHem{2};
            if isempty(rightMask),rightMask=false(size(cbvRH,1),1);end
            if isempty(leftMask),leftMask=false(size(cbvLH,1),1);end
            if numel(rightMask)==size(cbvRH,1) && numel(leftMask)==size(cbvLH,1)
                cbvRH(~rightMask,:)=NaN; cbvLH(~leftMask,:)=NaN;
                accepted = rightMask | leftMask;
                avgB = mean(cat(3,cbvRH,cbvLH),3,'omitnan');
                data.event.CBV = [data.event.CBV;interpolateRows(tRH,avgB(accepted,:),time)]; %#ok<AGROW>
            end
        elseif ~isempty(cbvRH) && numel(acceptedHem{1})==size(cbvRH,1)
            data.event.CBV = [data.event.CBV;interpolateRows(tRH,cbvRH(acceptedHem{1},:),time)]; %#ok<AGROW>
        elseif ~isempty(cbvLH) && numel(acceptedHem{2})==size(cbvLH,1)
            data.event.CBV = [data.event.CBV;interpolateRows(tLH,cbvLH(acceptedHem{2},:),time)]; %#ok<AGROW>
        end
    end

    if ~isempty(movementRows)
        data.movement(mouse, :) = mean(movementRows, 1, 'omitnan');
    end
    for h = 1:2
        if isempty(nmRows{h})
            continue;
        end
        if h == 1
            data.NE(mouse, :) = mean(nmRows{h}, 1, 'omitnan');
            data.CBV_RH(mouse, :) = mean(cbvRows{h}, 1, 'omitnan');
        else
            data.ACh(mouse, :) = mean(nmRows{h}, 1, 'omitnan');
            data.CBV_LH(mouse, :) = mean(cbvRows{h}, 1, 'omitnan');
        end
        for groupIndex = 1:numel(groupNames{h})
            group = groupNames{h}{groupIndex};
            if isempty(classRowsNM{h}.(group))
                continue;
            end
            nmAverage = mean(classRowsNM{h}.(group), 1, 'omitnan');
            cbvAverage = mean(classRowsCBV{h}.(group), 1, 'omitnan');
            if h == 1
                groupNM = data.NEGroups.(group);
                groupCBV = data.NECBV.(group);
                groupNM(mouse, :) = nmAverage;
                groupCBV(mouse, :) = cbvAverage;
                data.NEGroups.(group) = groupNM;
                data.NECBV.(group) = groupCBV;
            else
                groupNM = data.AChGroups.(group);
                groupCBV = data.AChCBV.(group);
                groupNM(mouse, :) = nmAverage;
                groupCBV(mouse, :) = cbvAverage;
                data.AChGroups.(group) = groupNM;
                data.AChCBV.(group) = groupCBV;
            end
        end
    end
end
if isempty(matchedKeys)
    availableKeys = {};
    for mouse = 1:numel(animalIDs)
        animal = animalIDs{mouse};
        if isfield(whiskSource, animal)
            availableKeys = [availableKeys; fieldnames(whiskSource.(animal))];
        end
    end
    availableKeys = unique(availableKeys, 'stable');
    if isempty(availableKeys)
        keyText = '(none: Whisk_results missing or empty)';
    else
        keyText = strjoin(availableKeys, ', ');
    end
    warning('NEACH:MissingWhiskDurations', 'No whisk events matched %s. Available event keys: %s', duration, keyText);
end
end

function [nmGroups, cbvGroups, counts] = emptyDurationGroups(nMice, time, names)
nmGroups = struct();
cbvGroups = struct();
counts = struct();
for index = 1:numel(names)
    key = names{index};
    nmGroups.(key) = nan(nMice, numel(time));
    cbvGroups.(key) = nan(nMice, numel(time));
    counts.(key) = 0;
end
end

function yes = matchesWhiskDuration(eventName, duration)
switch lower(char(duration))
    case 'brief'
        yes = strcmpi(eventName, 'Whisk_0p5_to_2');
    case 'intermediate'
        yes = strcmpi(eventName, 'Whisk_2_to_5');
    case 'long'
        yes = strcmpi(eventName, 'Whisk_5_to_Inf');
    otherwise
        error('Unknown whisking duration: %s', duration);
end
end

%% Supplement 7: signed xcorr with a legend tied to the actual animal lines
function figure1Supplement7(results, animalIDs, outputFolder)
layout = createPage(2, 3);
figureHandle = layout.Parent;
conditions = {'Contra', 'Auditory', 'Whisking'};
colors = lines(numel(animalIDs));

for row = 1:2
    hemisphere = 'RH';
    signalLabel = 'NE-CBV';
    if row == 2
        hemisphere = 'LH';
        signalLabel = 'ACh-CBV';
    end

    for column = 1:3
        ax = nexttile(layout, (row - 1) * 3 + column);
        hold(ax, 'on');
        animalHandles = gobjects(0);
        animalLabels = {};

        for mouse = 1:numel(animalIDs)
            panel = getWholeTrialPanel(results, animalIDs{mouse}, hemisphere, conditions{column});
            if isempty(panel)
                continue;
            end

            lags = [];
            curve = [];
            if isfield(panel, 'fullXCorr') && isfield(panel.fullXCorr, 'lags')
                lags = panel.fullXCorr.lags;
                curve = panel.fullXCorr.rawMedian;
            else
                [lags, curve] = descriptiveSelectedXCorr(panel);
            end

            if isempty(lags) || isempty(curve) || ~any(isfinite(curve))
                continue;
            end

            h = plot(ax, lags, curve, '-', 'Color', colors(mouse, :), 'LineWidth', 1.3, 'DisplayName', animalIDs{mouse});
            animalHandles(end + 1) = h;
            animalLabels{end + 1} = animalIDs{mouse};
        end

        % This reference is not a data trace and must never appear in legends.
        xline(ax, 0, '-', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
        xlim(ax, [-10 10]);
        ylim(ax, [-1 1]);
        xlabel(ax, 'Lag (s); positive = NM leads CBV');
        ylabel(ax, 'Signed correlation');
        title(ax, [conditionTitle(conditions{column}) ' | ' signalLabel], 'FontSize', 8);
        finishAxis(ax);

        if ~isempty(animalHandles)
            legend(ax, animalHandles, animalLabels, 'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', 6, 'AutoUpdate', 'off');
        end
    end
end

saveManuscriptFigure(figureHandle, outputFolder, 'Figure1_Supplement7', 'Supplement 7 | Full-trial cross-correlations (whisking 2-5 s)');
end

%% Supplement 8: optional full-trial time-point scatter, zero and held-out lag
function figure1Supplement8(results, animalIDs, outputFolder, scatterRateHz)
conditions = {'Contra', 'Auditory', 'Whisking'};
for conditionIndex = 1:3
    condition = conditions{conditionIndex};
    layout = createPage(2, 2);
    figureHandle = layout.Parent;
    for panelIndex = 1:4
        hemisphere = 'RH';
        if mod(panelIndex, 2) == 0
            hemisphere = 'LH';
        end
        useLag = panelIndex >= 3;
        [x, y, trialCount] = pointwisePairs(results, animalIDs, hemisphere, condition, useLag, scatterRateHz);
        ax = nexttile(layout, panelIndex);
        if ~isempty(x)
            scatter(ax, x, y, 6, [0.35 0.35 0.35], 'filled', 'MarkerFaceAlpha', 0.13);
        else
            emptyPanel(ax, 'No valid pairs');
        end
        title(ax, sprintf('%s | %s | n=%d trials', conditionTitle(condition), hemisphere, trialCount), 'FontSize', 8);
        xlabel(ax, 'NM ΔF/F (%)');
        ylabel(ax, 'CBV ΔF/F (%)');
        finishAxis(ax);
        if useLag
            subtitle(ax, 'Lag chosen on separate training trials', 'FontSize', 7);
        else
            subtitle(ax, 'Zero lag (same-time samples)', 'FontSize', 7);
        end
    end
    saveManuscriptFigure(figureHandle, outputFolder, ['Figure1_Supplement8_' condition], ['Supplement 8 | Pointwise trial scatter | ' conditionTitle(condition)]);
end
end

function exportSlopeStatistics(results, animalIDs, outputFolder)
% Fully transparent mouse-level regression summaries, without pseudoreplication.
slopesRows = cell(0, 6);
testRows = cell(0, 6);
conditions = {'Contra', 'Auditory', 'Whisking'};
for conditionIndex = 1:numel(conditions)
    condition = conditions{conditionIndex};
    for signalIndex = 1:2
        hemisphere = 'RH';
        if signalIndex == 2
            hemisphere = 'LH';
        end
        keys = slopeComparisonKeys(condition);
        [slopes, groups] = groupSlopes(results, animalIDs, condition, hemisphere, keys);
        if strcmp(condition, 'Whisking')
            componentKeys = keys;
        elseif strcmp(hemisphere, 'RH')
            componentKeys = keys(1:3);
        else
            componentKeys = keys(4:5);
        end
        for componentIndex = 1:numel(componentKeys)
            for groupIndex = 1:numel(groups)
                groupValues = slopes(:, groupIndex, componentIndex);
                for mouse = 1:numel(animalIDs)
                    slopesRows(end + 1, :) = {string(animalIDs{mouse}), string(condition), string(hemisphere), string(componentKeys{componentIndex}), string(groups{groupIndex}), groupValues(mouse)}; %#ok<AGROW>
                end
            end
            if numel(groups) < 2
                continue;
            end
            A = slopes(:, 1, componentIndex);
            B = slopes(:, 2, componentIndex);
            [pValue, nPairs] = pairedSlopeTest(A, B);
            testRows(end + 1, :) = {string(condition), string(hemisphere), string(componentKeys{componentIndex}), string(groups{1}) + " vs " + string(groups{2}), nPairs, pValue}; %#ok<AGROW>
            if numel(groups) == 3
                [pValue, nPairs] = pairedSlopeTest(B, slopes(:, 3, componentIndex));
                testRows(end + 1, :) = {string(condition), string(hemisphere), string(componentKeys{componentIndex}), string(groups{2}) + " vs " + string(groups{3}), nPairs, pValue}; %#ok<AGROW>
            end
        end
    end
end
slopeTable = cell2table(slopesRows, 'VariableNames', {'AnimalID', 'Condition', 'Hemisphere', 'Component', 'ResponseClass', 'FitSlope'});
testTable = cell2table(testRows, 'VariableNames', {'Condition', 'Hemisphere', 'Component', 'GroupContrast', 'PairedMice', 'PairedTTestP'});
writetable(slopeTable, fullfile(outputFolder, 'Figure1_MouseSlopes.csv'));
writetable(testTable, fullfile(outputFolder, 'Figure1_GroupComparisons.csv'));
end

%% Supplement 9: individual mouse traces for NM response classes and matched CBV
function figure1Supplement9(results, animalIDs, outputFolder)
time = linspace(-5, 15, 601);
conditions = {'Contra', 'Auditory', 'Whisking'};
for conditionIndex = 1:numel(conditions)
    condition = conditions{conditionIndex};
    layout = createPage(4, 3);
    figureHandle = layout.Parent;
    for nmIndex = 1:2
        hemisphere = 'RH';
        nm = 'NE';
        if nmIndex == 2
            hemisphere = 'LH';
            nm = 'ACh';
        end
        [groupNM, groupCBV, ~, groupNMEvents, groupCBVEvents] = phenotypeTraces(results, animalIDs, hemisphere, condition, time);
        classNames = fieldnames(groupNM);
        for classIndex = 1:numel(classNames)
            group = classNames{classIndex};
            for traceType = 1:2
                row = (nmIndex - 1) * 2 + traceType;
                ax = nexttile(layout, (row - 1) * 3 + classIndex);
                hold(ax, 'on');
                data = groupNM.(group);
                if traceType == 2
                    data = groupCBV.(group);
                end
                color = groupColor(nm, group, traceType == 2);
                for mouse = 1:size(data, 1)
                    if any(isfinite(data(mouse, :)))
                        plot(ax, time, data(mouse, :), '-', 'Color', [0.70 0.70 0.70], 'LineWidth', 0.75, 'HandleVisibility', 'off');
                    end
                end
                ev = groupNMEvents.(group);
                if traceType == 2, ev = groupCBVEvents.(group); end
                plotPopulationTrace(ax,time,data,color, ...
                    sprintf('Events from %d mice',sum(any(isfinite(data),2))),ev);
                title(ax, [nm ' ' group ' | ' ternaryLabel(traceType == 2, 'CBV', nm)], 'FontSize', 8);
                ylabel(ax, [ternaryLabel(traceType == 2, 'CBV', nm) ' ΔF/F (%)']);
                if traceType == 2
                    ylim(ax, automaticLimits(data, [-0.5 0.7], false));
                else
                    ylim(ax, automaticLimits(data, [-3 5], false));
                end
                decorateEventAxis(ax, condition);
            end
        end
    end
    name = ['Figure1_Supplement9_' condition];
    saveManuscriptFigure(figureHandle, outputFolder, name, ['Supplement 9 | Individual mouse response groups | ' conditionTitle(condition)]);
end
end

function label = ternaryLabel(test, yes, no)
label = no;
if test
    label = yes;
end
end

%% Local figure utilities: deliberately not distributed across more files
function selected = selectIntermediateWhisking(results, animalIDs, whiskSource)
% Replace only in-memory whisking panels. Cache and other conditions untouched.
% Figure whisking data must come from the explicit 2-5 s event category.
selected = results;
if isempty(fieldnames(whiskSource))
    for mouse = 1:numel(animalIDs)
        animalID = animalIDs{mouse};
        if isfield(selected, animalID) && isfield(selected.(animalID), 'WholeTrial')
            for hem = {'RH', 'LH'}
                key = [hem{1} '_Whisking'];
                if isfield(selected.(animalID).WholeTrial.panels, key)
                    selected.(animalID).WholeTrial.panels = rmfield(selected.(animalID).WholeTrial.panels, key);
                end
            end
        end
    end
    warning('NEACH:WhiskSourceMissing', 'Missing whisk source: cannot select 2-5 s whisking. Whisking figure data will be empty.');
end
for mouse = 1:numel(animalIDs)
    animalID = animalIDs{mouse};
    if ~isfield(whiskSource, animalID)
        continue;
    end
    if isfield(selected, animalID) && isfield(selected.(animalID), 'WholeTrial')
        for hem = {'RH', 'LH'}
            key = [hem{1} '_Whisking'];
            if isfield(selected.(animalID).WholeTrial.panels, key)
                selected.(animalID).WholeTrial.panels = rmfield(selected.(animalID).WholeTrial.panels, key);
            end
        end
    end
    sourceKeys = fieldnames(whiskSource.(animalID));
    matching = sourceKeys(cellfun(@(name) matchesWhiskDuration(name, 'Intermediate'), sourceKeys));
    if isempty(matching)
        if isfield(selected, animalID) && isfield(selected.(animalID), 'WhiskLagWindowSpearman')
            selected.(animalID) = rmfield(selected.(animalID), 'WhiskLagWindowSpearman');
        end
        warning('NEACH:WhiskKeyMissing', 'No 2-5 s whisking events for %s.', animalID);
        if isfield(selected, animalID) && isfield(selected.(animalID), 'WholeTrial')
            for hem = {'RH', 'LH'}
                key = [hem{1} '_Whisking'];
                if isfield(selected.(animalID).WholeTrial.panels, key)
                    selected.(animalID).WholeTrial.panels = rmfield(selected.(animalID).WholeTrial.panels, key);
                end
            end
        end
        continue;
    end
    if numel(matching) ~= 1
        error('NEACH:AmbiguousWhiskEvents', 'Expected one 2-5 s source for %s; found %d.', animalID, numel(matching));
    end
    sourceNode = whiskSource.(animalID).(matching{1});
    if ~isfield(sourceNode, 'Awake')
        continue;
    end
    event = sourceNode.Awake;
    if ~isfield(selected, animalID)
        selected.(animalID) = struct();
    end
    if ~isfield(selected.(animalID), 'WholeTrial')
        selected.(animalID).WholeTrial = struct('panels', struct());
    end
    for hemIndex = 1:2
        nm = 'NE';
        hem = 'RH';
        cbv = 'CBV_P_NE';
        signal = 'GFP_P_NE';
        if hemIndex == 2
            nm = 'ACh';
            hem = 'LH';
            cbv = 'CBV_P_ACh';
            signal = 'GFP_P_ACh';
        end
        [X, tx] = signalTrials(event, signal);
        [Y, ty] = signalTrials(event, cbv);
        if isempty(X) || isempty(Y) || ~isequal(size(X), size(Y)) || ~isequal(tx, ty)
            continue;
        end
        classified = NEACH_WholeTrial('classify', X, Y, tx, nm);
        panel = struct('condition', 'Whisking', 'hemisphere', hem, 'signal', nm, 'sourceKey', matching{1}, 'time', tx, 'nmTrials', X, 'cbvTrials', Y, 'nTrials', size(X, 1), 'qc', classified.qc, 'classes', classified.classes);
        selected.(animalID).WholeTrial.panels.([hem '_Whisking']) = panel;
    end
    % Lag-window slopes are calculated from the same selected events.
    % This overwrites only the temporary figure copy, not AllResults.mat.
    selected.(animalID).WhiskLagWindowSpearman = NEACH_WindowSpearman(struct('Whisking', event), 'maxLagSec', 5, 'outlierMAD', 3);
end
end

function source = loadBehaviorSource(rootFolder)
source = struct('stim', struct(), 'whisk', struct());
stimPath = fullfile(rootFolder, 'Stim_results_sleep_SingleBaseline.mat');
whiskPath = fullfile(rootFolder, 'Whisk_results_sleep_SingleBaseline.mat');
if isfile(stimPath)
    temp = load(stimPath, 'Stim_results');
    if isfield(temp, 'Stim_results')
        source.stim = temp.Stim_results;
    end
else
    warning('No stimulus file available for behavior top row: %s', stimPath);
end
if isfile(whiskPath)
    temp = load(whiskPath, 'Whisk_results');
    if isfield(temp, 'Whisk_results')
        source.whisk = temp.Whisk_results;
    end
else
    warning('No whisking file available for behavior top row: %s', whiskPath);
end
end

function [time, traces, eventRows] = behaviorTraces(source, animalIDs, condition)
time = linspace(-5, 15, 601);
eventRows = nan(0,numel(time));
traces = nan(numel(animalIDs), numel(time));
for mouse = 1:numel(animalIDs)
    if strcmp(condition, 'Whisking')
        parent = source.whisk;
        targetKeys = {};
    else
        parent = source.stim;
        if strcmp(condition, 'Auditory')
            targetKeys = {'AudSol'};
        elseif strcmp(condition, 'Ipsi')
            targetKeys = {'RPadSol'};
        else
            % Left whisker is tracked; LPadSol is RH contralateral stimulus.
            targetKeys = {'LPadSol'};
        end
    end
    if ~isfield(parent, animalIDs{mouse})
        continue;
    end
    animal = parent.(animalIDs{mouse});
    conditions = fieldnames(animal);
    trialMeans = [];
    for sourceIndex = 1:numel(conditions)
        key = conditions{sourceIndex};
        if strcmp(condition, 'Whisking') && ~matchesWhiskDuration(key, 'Intermediate')
            continue;
        end
        if ~isempty(targetKeys) && ~ismember(key, targetKeys)
            continue;
        end
        node = animal.(key);
        if ~isfield(node, 'Awake')
            continue;
        end
        event = node.Awake;
        % Use the SAME measurement for every mouse and condition.
        % Whisker angle is available at ~30 Hz; absolute angular velocity
        % is a movement proxy, not a high-frequency whisking amplitude.
        [angle, eventTime] = signalTrials(event, 'whiskerAngle');
        if isempty(angle)
            continue;
        end
        dt = median(diff(eventTime));
        movement = abs([zeros(size(angle, 1), 1), diff(angle, 1, 2)]) ./ dt;
        movement = movmean(movement, max(1, round(0.2 / dt)), 2);
        trialMeans = [trialMeans; interpolateRows(eventTime, movement, time)]; %#ok<AGROW>
    end
    if ~isempty(trialMeans)
        traces(mouse, :) = mean(trialMeans, 1, 'omitnan');
        eventRows = [eventRows; trialMeans]; %#ok<AGROW>
    end
end
end

function [X, time] = signalTrials(node, signal)
X = [];
time = [];
if ~isstruct(node) || ~isfield(node, 'timeVector') || ~isfield(node, signal)
    return;
end
if ~isfield(node.(signal), 'Raw')
    return;
end
X = double(node.(signal).Raw);
time = double(node.timeVector(:)');
if size(X, 2) ~= numel(time)
    if size(X, 1) == numel(time)
        X = X.';
    else
        X = [];
    end
end
end

function X = eventTracesNEACH(results, animalIDs, hemisphere, condition, signal, time, classGroup)
% Individual, QC-accepted event rows. No new classification or baselining.
% Class grouping is inherited from the existing WholeTrial classifier.
if nargin < 7, classGroup = ''; end
X = nan(0, numel(time));
for mouse = 1:numel(animalIDs)
    panel = getWholeTrialPanel(results, animalIDs{mouse}, hemisphere, condition);
    if isempty(panel), continue; end
    valid = ~panel.qc.artifactExcluded(:);
    if ~isempty(classGroup)
        if ~isfield(panel,'classes') || ~isfield(panel.classes,'labels'), continue; end
        labels = panel.classes.labels(:);
        if numel(labels) ~= numel(valid), continue; end
        valid = classMask(labels,valid,classGroup,hemisphere,condition);
    end
    if strcmp(signal, 'NM'), rows = panel.nmTrials;
    else, rows = panel.cbvTrials; end
    if size(rows,1) ~= numel(valid), continue; end
    if any(valid)
        X = [X; interpolateRows(panel.time,rows(valid,:),time)]; %#ok<AGROW>
    end
end
end

function X = combinedCBVEventTracesNEACH(results,animalIDs,condition,time)
% Auditory/whisking LH+RH measure the SAME event: average within event.
% Contra LH+RH arise from DIFFERENT pad stimulation, so concatenate events.
X = nan(0,numel(time));
for m = 1:numel(animalIDs)
    right = getWholeTrialPanel(results,animalIDs{m},'RH',condition);
    left  = getWholeTrialPanel(results,animalIDs{m},'LH',condition);
    if strcmp(condition,'Contra')
        for h = 1:2
            side = right; if h==2,side=left;end
            if isempty(side),continue;end
            valid=~side.qc.artifactExcluded(:);
            if size(side.cbvTrials,1)~=numel(valid),continue;end
            X=[X; interpolateRows(side.time,side.cbvTrials(valid,:),time)]; %#ok<AGROW>
        end
    else
        % Require equal source event identities before averaging hemispheres.
        compatible = ~isempty(right) && ~isempty(left) && ...
            isfield(right,'sourceKey') && isfield(left,'sourceKey') && ...
            strcmp(right.sourceKey,left.sourceKey) && ...
            isequal(right.time,left.time) && ...
            isequal(size(right.cbvTrials),size(left.cbvTrials));
        if compatible
            validR=~right.qc.artifactExcluded(:);
            validL=~left.qc.artifactExcluded(:);
            if numel(validR)==size(right.cbvTrials,1) && numel(validL)==size(left.cbvTrials,1)
                % One row per physical event, use available valid hemispheres.
                R=right.cbvTrials; L=left.cbvTrials;
                R(~validR,:)=NaN; L(~validL,:)=NaN;
                jointly=mean(cat(3,R,L),3,'omitnan');
                selected=validR | validL;
                X=[X;interpolateRows(right.time,jointly(selected,:),time)]; %#ok<AGROW>
            end
        else
            % Event identities cannot be proven equivalent: use one side
            % only, avoiding doubled event counts in the descriptive CI.
            side=right;if isempty(side),side=left;end
            if ~isempty(side)
                valid=~side.qc.artifactExcluded(:);
                if size(side.cbvTrials,1)==numel(valid)
                    X=[X;interpolateRows(side.time,side.cbvTrials(valid,:),time)]; %#ok<AGROW>
                end
            end
        end
    end
end
end

function [time, values] = populationTraces(results, animalIDs, hemisphere, condition, signal, time)
values = nan(numel(animalIDs), numel(time));
for mouse = 1:numel(animalIDs)
    panel = getWholeTrialPanel(results, animalIDs{mouse}, hemisphere, condition);
    if isempty(panel)
        continue;
    end
    if strcmp(signal, 'NM')
        trials = panel.nmTrials;
    else
        trials = panel.cbvTrials;
    end
    valid = ~panel.qc.artifactExcluded(:);
    if numel(valid) ~= size(trials, 1) || ~any(valid)
        continue;
    end
    average = mean(trials(valid, :), 1, 'omitnan');
    values(mouse, :) = interpolateRows(panel.time, average, time);
end
end

function [nmGroups, cbvGroups, counts, nmEvents, cbvEvents] = phenotypeTraces(results, animalIDs, hemisphere, condition, time)
% Display NE biphasic separately only for 2-5 s volitional whisking.
% For sensory and auditory responses, merge biphasic + late positive for
% display, without modifying the saved source classification labels.
% ACh retains its established negative and positive display classes.
if strcmp(hemisphere, 'RH') && strcmp(condition, 'Whisking')
    groupNames = {'Negative', 'Positive', 'Biphasic'};
else
    groupNames = {'Negative', 'Positive'};
end
nmGroups = struct();
cbvGroups = struct();
nmEvents = struct();
cbvEvents = struct();
counts = struct();
for index = 1:numel(groupNames)
    name = groupNames{index};
    nmGroups.(name) = nan(numel(animalIDs), numel(time));
    cbvGroups.(name) = nan(numel(animalIDs), numel(time));
    nmEvents.(name) = nan(0,numel(time));
    cbvEvents.(name) = nan(0,numel(time));
    counts.(name) = 0;
end
for mouse = 1:numel(animalIDs)
    panel = getWholeTrialPanel(results, animalIDs{mouse}, hemisphere, condition);
    if isempty(panel) || ~isfield(panel.classes, 'labels')
        continue;
    end
    labels = panel.classes.labels(:);
    good = ~panel.qc.artifactExcluded(:);
    for index = 1:numel(groupNames)
        name = groupNames{index};
        select = classMask(labels, good, name, hemisphere, condition);
        counts.(name) = counts.(name) + nnz(select);
        if ~any(select)
            continue;
        end
        matchedNM = interpolateRows(panel.time,panel.nmTrials(select,:),time);
        matchedCBV = interpolateRows(panel.time,panel.cbvTrials(select,:),time);
        nmEvents.(name) = [nmEvents.(name);matchedNM]; %#ok<AGROW>
        cbvEvents.(name) = [cbvEvents.(name);matchedCBV]; %#ok<AGROW>
        nmMean = mean(panel.nmTrials(select, :), 1, 'omitnan');
        cbvMean = mean(panel.cbvTrials(select, :), 1, 'omitnan');
        nmMatrix = nmGroups.(name);
        cbvMatrix = cbvGroups.(name);
        nmMatrix(mouse, :) = interpolateRows(panel.time, nmMean, time);
        cbvMatrix(mouse, :) = interpolateRows(panel.time, cbvMean, time);
        nmGroups.(name) = nmMatrix;
        cbvGroups.(name) = cbvMatrix;
    end
end
end

function selection = classMask(labels, good, group, hemisphere, condition)
% The source classification is retained; only displayed groups are merged.
% No CBV measurement is used to choose a neuromodulator class.
switch group
    case 'Negative'
        selection = strcmp(labels, 'Early negative');
    case 'Biphasic'
        selection = strcmp(labels, 'Biphasic');
    case 'Positive'
        if strcmp(hemisphere, 'RH') && ~strcmp(condition, 'Whisking')
            % Sensory/auditory display group (not a new classification).
            selection = strcmp(labels, 'Late positive') | strcmp(labels, 'Biphasic');
        else
            selection = strcmp(labels, 'Late positive');
        end
    otherwise
        selection = false(size(labels));
end
selection = selection(:) & good(:);
end

function plotPhenotype(ax, time, groups, counts, condition, isCBV, neuromodulator, varargin)
% Optional event-group matrices supply the plotted mean and Student-t band.
eventGroups = struct();
if nargin >= 8 && isstruct(varargin{1}), eventGroups = varargin{1}; end
hold(ax, 'on');
groupNames = fieldnames(groups);
for index = 1:numel(groupNames)
    group = groupNames{index};
    values = groups.(group);
    if ~any(isfinite(values(:)))
        continue;
    end
    lineColor = groupColor(neuromodulator, group, isCBV);
    if isfield(eventGroups,group) && ~isempty(eventGroups.(group))
        plotPopulationTrace(ax,time,values,lineColor,sprintf('%s (n=%d)',group,counts.(group)),eventGroups.(group));
    else
        plotPopulationTrace(ax,time,values,lineColor,sprintf('%s (n=%d)',group,counts.(group)));
    end
end
if strcmp(condition, 'Whisking')
    xlabel(ax, 'Peri-whisking time (s)');
else
    xlabel(ax, 'Peri-stimulus time (s)');
end
finishAxis(ax);
end

function color = groupColor(signal, group, isCBV)
if strcmp(group, 'Negative')
    color = [0.38 0.38 0.38];
elseif isCBV
    if strcmp(group, 'Biphasic')
        color = [0.55 0.06 0.11];
    else
        color = palette('CBV');
    end
elseif strcmp(signal, 'ACh')
    color = palette('ACh');
elseif strcmp(group, 'Biphasic')
    color = [0.04 0.33 0.12];
else
    color = palette('NE');
end
end

function plotSlopeSummary(ax, results, animalIDs, condition, ~)
% Class-conditioned slopes, grouped by component; individual dots are mice.
% Sensory/auditory NE: negative versus positive/biphasic; whisk NE: three separate classes.
hold(ax, 'on');
comparisonNames = {'EarlyNE_Dip', 'NETrough_Hyperemia', 'LateNE_Undershoot', 'InitialACh_Hyperemia', 'SustainedACh_Hyperemia'};
labels = {'NE-E', 'NE-T', 'NE-L', 'ACh-I', 'ACh-S'};
if strcmp(condition, 'Whisking')
    comparisonNames = {'WhiskOnset', 'WhiskSustained', 'WhiskOnset', 'WhiskSustained'};
    labels = {'NE-on', 'NE-sus', 'ACh-on', 'ACh-sus'};
end

for component = 1:numel(comparisonNames)
    hemisphere = 'RH';
    nm = 'NE';
    if (~strcmp(condition, 'Whisking') && component > 3) || (strcmp(condition, 'Whisking') && component > 2)
        hemisphere = 'LH';
        nm = 'ACh';
    end
    [slopeValues, classNames] = groupSlopes(results, animalIDs, condition, hemisphere, comparisonNames(component));
    slopes = slopeValues(:, :, 1);
    for groupIndex = 1:numel(classNames)
        offset = (groupIndex - (numel(classNames) + 1) / 2) * 0.19;
        x = component + offset;
        values = slopes(:, groupIndex);
        valid = isfinite(values);
        color = groupColor(nm, classNames{groupIndex}, false);
        if any(valid)
            scatter(ax, x * ones(nnz(valid), 1), values(valid), 12, color, 'filled');
            [mu, ci] = meanCI95NEACH(values(valid));
            if isfinite(ci)
                errorbar(ax, x, mu, ci, '-', 'Color', color, 'LineWidth', 1.5, 'CapSize', 3);
            end
        end
    end

end
xlabel(ax, 'Component');
ylabel(ax, 'CBV/NM slope');
xticks(ax, 1:numel(labels));
xticklabels(ax, labels);
xtickangle(ax, 0);
xlim(ax, [0.5 numel(labels) + 0.5]);
yline(ax, 0, '-', 'Color', [0.65 0.65 0.65]);
finishAxis(ax);
end

function keys = slopeComparisonKeys(condition)
if strcmp(condition, 'Whisking')
    keys = {'WhiskOnset', 'WhiskSustained'};
else
    keys = {'EarlyNE_Dip', 'NETrough_Hyperemia', 'LateNE_Undershoot', 'InitialACh_Hyperemia', 'SustainedACh_Hyperemia'};
end
end

function [slopes, names] = groupSlopes(results, animalIDs, condition, hemisphere, comparisons)
if strcmp(hemisphere, 'RH') && strcmp(condition, 'Whisking')
    names = {'Negative', 'Positive', 'Biphasic'};
else
    names = {'Negative', 'Positive'};
end
if strcmp(condition, 'Whisking') || numel(comparisons) < 5
    % A single preselected representative component is also supported.
    keys = comparisons;
elseif strcmp(hemisphere, 'RH')
    keys = comparisons(1:3);
else
    keys = comparisons(4:5);
end
slopes = nan(numel(animalIDs), numel(names), numel(keys));
for mouse = 1:numel(animalIDs)
    panel = getWholeTrialPanel(results, animalIDs{mouse}, hemisphere, condition);
    if isempty(panel) || ~isfield(panel.classes, 'labels')
        continue;
    end
    for componentIndex = 1:numel(keys)
        comparison = getComparison(results, animalIDs{mouse}, condition, hemisphere, keys{componentIndex});
        if isempty(comparison)
            continue;
        end
        [x, y, trialIndices] = screenedValues(comparison);
        for groupIndex = 1:numel(names)
            select = false(size(x));
            validIndices = trialIndices >= 1 & trialIndices <= numel(panel.classes.labels);
            if any(validIndices)
                indices = trialIndices(validIndices);
                flags = classMask(panel.classes.labels(indices), ~panel.qc.artifactExcluded(indices), names{groupIndex}, hemisphere, condition);
                select(validIndices) = flags;
            end
            slopes(mouse, groupIndex, componentIndex) = medianSlope(x(select), y(select));
        end
    end
end
end

function comparison = getComparison(results, animalID, condition, hemisphere, key)
comparison = [];
if ~isfield(results, animalID)
    return;
end
if strcmp(condition, 'Whisking')
    module = 'WhiskLagWindowSpearman';
else
    module = 'StimLagWindowSpearman';
end
if ~isfield(results.(animalID), module)
    return;
end
panels = results.(animalID).(module).panels;
name = matlab.lang.makeValidName([hemisphere '_' condition]);
if isfield(panels, name) && isfield(panels.(name), 'comparisons')
    C = panels.(name).comparisons;
    if isfield(C, key)
        comparison = C.(key);
    end
end
end

function [x, y, indices] = screenedValues(comparison)
x = [];
y = [];
indices = [];
if isempty(comparison) || ~isfield(comparison, 'detected') || ~comparison.detected
    return;
end
x = comparison.x(:);
y = comparison.y(:);
if isfield(comparison, 'trialIndices')
    indices = comparison.trialIndices(:);
else
    indices = (1:numel(x))';
end
valid = isfinite(x) & isfinite(y);
x = x(valid);
y = y(valid);
indices = indices(valid);
end

function slope = medianSlope(x, y)
% Repeated median-slope estimation, deterministic and no robustfit warnings.
slope = NaN;
x = x(:);
y = y(:);
valid = isfinite(x) & isfinite(y);
x = x(valid);
y = y(valid);
if numel(x) < 5 || numel(unique(x)) < 3
    return;
end
n = numel(x);
perPoint = nan(n, 1);
for index = 1:n
    denominator = x - x(index);
    allowed = abs(denominator) > 10 * eps(max(1, abs(x(index))));
    if nnz(allowed) >= 3
        perPoint(index) = median((y(allowed) - y(index)) ./ denominator(allowed));
    end
end
slope = median(perPoint, 'omitnan');
end

function drawFittedLine(ax, x, y, color)
slope = medianSlope(x, y);
if ~isfinite(slope)
    return;
end
intercept = median(y - slope * x, 'omitnan');
rangeX = prctile(x, [5, 95]);
plot(ax, rangeX, intercept + slope * rangeX, '-', 'Color', color, 'LineWidth', 2);
end

function [pValue, nPairs] = pairedSlopeTest(groupA, groupB)
valid = isfinite(groupA) & isfinite(groupB);
nPairs = nnz(valid);
pValue = NaN;
if nPairs < 3
    return;
end
change = groupB(valid) - groupA(valid);
if std(change) <= eps
    return;
end
[~, pValue] = ttest(change);
end

function drawSlopeTests(ax, slopes, labels)
hold(ax, 'on');
mouseColors = lines(size(slopes, 1));
for mouse = 1:size(slopes, 1)
    values = slopes(mouse, :);
    valid = isfinite(values);
    if nnz(valid) >= 2
        plot(ax, find(valid), values(valid), '-', 'Color', mouseColors(mouse, :), 'LineWidth', 0.9, 'HandleVisibility', 'off');
    end
    if any(valid)
        scatter(ax, find(valid), values(valid), 15, mouseColors(mouse, :), 'filled', 'HandleVisibility', 'off');
    end
end
pValues = nan(1, size(slopes, 2));
for column = 1:size(slopes, 2)
    values = slopes(:, column);
    valid = isfinite(values);
    if nnz(valid) < 1
        continue;
    end
    [average, ci] = meanCI95NEACH(values(valid));
    if isfinite(ci)
        errorbar(ax, column, average, ci, 'k-', 'LineWidth', 1.4, 'CapSize', 4, 'HandleVisibility', 'off');
    end
    if nnz(valid) >= 3 && std(values(valid)) > eps
        [~, pValues(column)] = ttest(values(valid));
    end
end
yline(ax, 0, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
xticks(ax, 1:numel(labels));
xticklabels(ax, labels);
xtickangle(ax, 35);
xlim(ax, [0.5 numel(labels) + 0.5]);
ylabel(ax, 'Mouse CBV/NM slope');
xlabel(ax, 'Component');
title(ax, 'Mouse-level slopes: t-test vs zero', 'FontSize', 8);
pText = cell(1, numel(pValues));
for index = 1:numel(pValues)
    if isfinite(pValues(index))
        pText{index} = sprintf('%.2g', pValues(index));
    else
        pText{index} = 'n/a';
    end
end
subtitle(ax, ['p in component order: ' strjoin(pText, '  |  ')], 'FontSize', 6);
finishAxis(ax);
end

function panel = getWholeTrialPanel(results, animalID, hemisphere, condition)
% The two channels are fixed by sensor identity: RH=NE, LH=ACh.
% This argument identifies a known physical channel; it is NOT a selection.
assert(any(strcmp(hemisphere, {'RH','LH'})), ...
    'NEACH:InvalidChannel', 'Only the fixed RH/NE and LH/ACh channels exist.');
panel = [];
if ~isfield(results, animalID) || ~isfield(results.(animalID), 'WholeTrial')
    return;
end
panels = results.(animalID).WholeTrial.panels;
name = matlab.lang.makeValidName([hemisphere '_' condition]);
if isfield(panels, name)
    panel = panels.(name);
end
if isempty(panel) || ~isfield(panel, 'qc') || ~isfield(panel.qc, 'artifactExcluded')
    panel = [];
end
end

function [matrix, nTrials] = matchedHeatmap(results, animalIDs, hemisphere, condition, signal, time)
matrix = [];
nTrials = 0;
for mouse = 1:numel(animalIDs)
    panel = getWholeTrialPanel(results, animalIDs{mouse}, hemisphere, condition);
    if isempty(panel)
        continue;
    end
    selected = find(~panel.qc.artifactExcluded);
    if isempty(selected)
        continue;
    end
    traces = panel.nmTrials;
    if strcmp(signal, 'CBV')
        traces = panel.cbvTrials;
    end
    nmTraces = interpolateRows(panel.time, panel.nmTrials(selected, :), time);
    [~, order] = sort(mean(nmTraces(:, time >= 0 & time <= 2), 2, 'omitnan'), 'descend');
    data = interpolateRows(panel.time, traces(selected, :), time);
    matrix = [matrix; data(order, :)]; %#ok<AGROW>
    nTrials = nTrials + numel(selected);
end
end

function [lags, curve] = descriptiveSelectedXCorr(panel)
% Exploratory mouse-level xcorr from selected 2-5 s trials; not held-out.
lags = -10:0.1:10;
curve = nan(size(lags));
time = panel.time(:)';
good = ~panel.qc.artifactExcluded(:);
if ~any(good)
    return;
end
nm = mean(panel.nmTrials(good, :), 1, 'omitnan');
cbv = mean(panel.cbvTrials(good, :), 1, 'omitnan');
for index = 1:numel(lags)
    ts = time + lags(index);
    valid = time >= -5 & time <= 15 & ts >= -5 & ts <= 15;
    y = interp1(time, cbv, ts(valid), 'linear', NaN);
    x = nm(valid);
    ok = isfinite(x) & isfinite(y);
    if nnz(ok) >= 30 && std(x(ok)) > eps && std(y(ok)) > eps
        curve(index) = corr(x(ok)', y(ok)', 'Type', 'Pearson');
    end
end
end

function [x, y, trialCount] = pointwisePairs(results, animalIDs, hemisphere, condition, lagged, sampleRate)
x = [];
y = [];
trialCount = 0;
for mouse = 1:numel(animalIDs)
    panel = getWholeTrialPanel(results, animalIDs{mouse}, hemisphere, condition);
    if isempty(panel)
        continue;
    end
    t = panel.time(:)';
    samplesPerBlock = max(1, round(1 / median(diff(t)) / sampleRate));
    for trial = 1:panel.nTrials
        if panel.qc.artifactExcluded(trial)
            continue;
        end
        lag = 0;
        if lagged
            if ~isfield(panel, 'fullXCorr') || ~isfield(panel.fullXCorr, 'heldoutLag')
                continue;
            end
            lag = panel.fullXCorr.heldoutLag(trial);
        end
        if ~isfinite(lag)
            continue;
        end
        sampleTimes = find(t >= 0 & t <= 7 & t + lag >= 0 & t + lag <= 7);
        blocks = floor(numel(sampleTimes) / samplesPerBlock);
        if blocks < 1
            continue;
        end
        sampleTimes = sampleTimes(1:blocks * samplesPerBlock);
        nm = panel.nmTrials(trial, sampleTimes);
        cbv = interp1(t, panel.cbvTrials(trial, :), t(sampleTimes) + lag, 'linear', NaN);
        nm = reshape(nm, samplesPerBlock, blocks);
        cbv = reshape(cbv, samplesPerBlock, blocks);
        good = all(isfinite(nm), 1) & all(isfinite(cbv), 1);
        if ~any(good)
            continue;
        end
        nmMean = mean(nm(:, good), 1);
        cbvMean = mean(cbv(:, good), 1);
        x = [x; nmMean(:)]; %#ok<AGROW>
        y = [y; cbvMean(:)]; %#ok<AGROW>
        trialCount = trialCount + 1;
    end
end
end

function output = interpolateRows(originalTime, matrix, queryTime)
output = nan(size(matrix, 1), numel(queryTime));
if isempty(matrix)
    return;
end
originalTime = double(originalTime(:));
queryTime = double(queryTime(:));
if size(matrix, 2) ~= numel(originalTime)
    return;
end
[uniqueTime, ia] = unique(originalTime, 'stable');
if numel(uniqueTime) < 2
    return;
end
interpolated = interp1(uniqueTime, double(matrix(:, ia)).', queryTime, 'linear', NaN);
output = interpolated.';
end

function plotPopulationTrace(ax, time, values, lineColor, displayName, varargin)
% Student-t 95%% CI from independent ROWS of the supplied plot matrix.
% Event rows are passed explicitly for population / phenotype plots.
% Original mouse means are retained for individual-mouse trace panels.
if nargin >= 6 && ~isempty(varargin{1})
    values = varargin{1};
end
if isempty(values) || ~any(isfinite(values(:)))
    emptyPanel(ax, 'No valid data');
    return;
end
hold(ax, 'on');
[mu, CI95, lowerCI, upperCI, Neff] = meanCI95NEACH(values);
valid = Neff >= 2 & isfinite(lowerCI) & isfinite(upperCI);
if nnz(valid) >= 3
    fill(ax, [time(valid) fliplr(time(valid))], ...
        [lowerCI(valid) fliplr(upperCI(valid))], lineColor, ...
        'FaceAlpha', 0.13, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
plot(ax, time, mu, '-', 'Color', lineColor, 'LineWidth', 1.6, 'DisplayName', displayName);
finishAxis(ax);
end

function limits = mainWhiskLimits(mouseMeans, eventRows, fallback)
% Let the upper bound grow to contain the observed response AND its CI.
% Movement speed cannot be negative. Use a small headroom above the band.
X = eventRows;
if isempty(X) || ~any(isfinite(X(:))), X = mouseMeans; end
if isempty(X) || ~any(isfinite(X(:))), limits = fallback; return; end
[mu,~,~,hi] = meanCI95NEACH(X);
y = [mu(:);hi(:)]; y=y(isfinite(y));
if isempty(y), limits = fallback; return; end
upper = max(y);
if ~isfinite(upper) || upper <= 0, limits=fallback; return; end
% Round up to a readable tick increment, preserving the visible CI band.
step = 25;
limits = [0, max(step, ceil(upper*1.08/step)*step)];
end

function [cbvLimits,nmLimits] = mainAlignedDualLimits(time,CBV,NE,ACh,cbvFallback,nmFallback)
% Use within-condition mean and Student-t 95% CI, rather than global fixed
% axes. Align the physical y=0 height on the left and right axes.
% Use data from the displayed interval and enforce a small minimum span.
window = time >= -2 & time <= 12;
[cbvLo,cbvHi] = mainVisibleRange(CBV,window,0.08);
[neLo,neHi] = mainVisibleRange(NE,window,0.30);
[achLo,achHi] = mainVisibleRange(ACh,window,0.30);
nmCandidatesLo=[neLo,achLo];nmCandidatesHi=[neHi,achHi];
nmCandidatesLo=nmCandidatesLo(isfinite(nmCandidatesLo));
nmCandidatesHi=nmCandidatesHi(isfinite(nmCandidatesHi));
if isempty(nmCandidatesLo) || isempty(nmCandidatesHi)
    nmLo=NaN;nmHi=NaN;
else
    nmLo=min(nmCandidatesLo);nmHi=max(nmCandidatesHi);
end
if ~all(isfinite([cbvLo cbvHi])), cbvLimits=cbvFallback; else
    cbvLimits=[cbvLo cbvHi];
end
if ~all(isfinite([nmLo nmHi])), nmLimits=nmFallback; else
    nmLimits=[nmLo nmHi];
end
% Ensure each axis includes 0. Then choose a shared fractional zero height
% that is practical for both positive and negative responses.
cbvLimits=[min(cbvLimits(1),0) max(cbvLimits(2),0)];
nmLimits=[min(nmLimits(1),0) max(nmLimits(2),0)];
zeroFraction = -cbvLimits(1)/max(diff(cbvLimits),eps);
zeroFraction = min(0.72,max(0.28,zeroFraction));
cbvLimits = alignMainZero(cbvLimits,zeroFraction);
nmLimits = alignMainZero(nmLimits,zeroFraction);
end

function [lo,hi] = mainVisibleRange(X,window,minimumSpan)
lo=NaN;hi=NaN;
if isempty(X) || ~any(isfinite(X(:))),return;end
[mu,~,lower,upper] = meanCI95NEACH(X);
values=[mu(window),lower(window),upper(window)];
values=values(isfinite(values));
if isempty(values),return;end
lo=min(values); hi=max(values);
% Pad the visible trace and CI, not the extremes of individual events.
span=max(hi-lo,minimumSpan);
mid=(hi+lo)/2;
lo=mid-0.58*span; hi=mid+0.58*span;
end

function out=alignMainZero(bounds,fraction)
neg=max(0,-bounds(1)); pos=max(0,bounds(2));
scale=max(neg/fraction,pos/(1-fraction));
if ~isfinite(scale)||scale<=0,scale=1;end
out=[-fraction*scale (1-fraction)*scale];
end

function [mu, CI95, lowerCI, upperCI, Neff] = meanCI95NEACH(X)
% Identical calculation to the approved CaMKIIa implementation.
% For trace figures X is event x time; for slope summaries X is mouse x 1.
Neff = sum(~isnan(X),1);
mu   = mean(X,1,'omitnan');
SD   = std(X,0,1,'omitnan');
SEM  = SD ./ sqrt(max(Neff,1));
tcrit = tinv(0.975,max(Neff-1,1));
tcrit(Neff < 2) = NaN;
CI95 = tcrit .* SEM;
lowerCI = mu - CI95;
upperCI = mu + CI95;
end

function col = palette(name)
switch name
    case 'NE'
        col = [0.38 0.61 0.12];
    case 'ACh'
        col = [0.05 0.42 0.77];
    case {'CBV', 'CBV_Positive'}
        col = [0.84 0.13 0.18];
    case 'Negative'
        col = [0.38 0.38 0.38];
    case 'Positive'
        col = [0.38 0.61 0.12];
    case 'Biphasic'
        col = [0.04 0.33 0.12];
    case 'CBV_Negative'
        col = [0.38 0.38 0.38];
    case 'CBV_Biphasic'
        col = [0.54 0.07 0.16];
    case 'CBV RH'
        col = [0.84 0.13 0.18];
    case 'CBV LH'
        col = [0.84 0.13 0.18];
    otherwise
        col = [0.35 0.35 0.35];
end
end

function cmap = heatmapColors(positive)
steps = 128;
fade = linspace(0, 1, steps)';
negative = [0.38 0.38 0.38];
low = negative .* (1 - fade) + ones(steps, 3) .* fade;
high = ones(steps, 3) .* (1 - fade) + positive .* fade;
cmap = [low; high];
end

function name = conditionTitle(condition)
switch condition
    case 'Contra'
        name = 'Sensory whisker stimulation';
    case 'Ipsi'
        name = 'Ipsilateral whisker stimulation';
    case 'Auditory'
        name = 'Auditory stimulation';
    otherwise
        name = 'Volitional whisking';
end
end

function layout = createPage(rows, columns)
figureHandle = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 8.5 11], 'Renderer', 'painters');
layout = tiledlayout(figureHandle, rows, columns, 'Padding', 'tight', 'TileSpacing', 'tight');
end

function decorateEventAxis(ax, condition)
% Called after the final y limits, so stimulation spans the full axis.
hold(ax, 'on');
xlim(ax, [-5 15]);
if ~strcmp(condition, 'Whisking')
    dualAxis = numel(ax.YAxis) == 2;
    if dualAxis
        yyaxis(ax, 'left');
    end
    limits = ylim(ax);
    hasImage = ~isempty(findobj(ax, 'Type', 'image'));
    if hasImage
        % White boundaries stay visible on heatmaps regardless of colormap.
        xline(ax, 0, '-', 'Color', [1 1 1], 'LineWidth', 1.2, 'HandleVisibility', 'off');
        xline(ax, 1, '-', 'Color', [1 1 1], 'LineWidth', 1.2, 'HandleVisibility', 'off');
    else
        band = patch(ax, [0 1 1 0], [limits(1) limits(1) limits(2) limits(2)], [0.7 0.7 0.7]);
        set(band, 'FaceAlpha', 0.14, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        xline(ax, 0, '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.55, 'HandleVisibility', 'off');
        xline(ax, 1, '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.55, 'HandleVisibility', 'off');
    end
    ylim(ax, limits);
    if dualAxis
        yyaxis(ax, 'right');
    end
end
finishAxis(ax);
end

function finishAxis(ax)
set(ax, 'FontName', 'Arial', 'FontSize', 7, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 0.7);
axis(ax, 'square');
end

function limits = automaticLimits(values, fallback, nonnegative)
finiteValues = values(isfinite(values));
if numel(finiteValues) < 3
    limits = fallback;
    return;
end
lower = min(finiteValues);
upper = max(finiteValues);
span = upper - lower;
if span < eps
    limits = fallback;
    return;
end
padding = max(0.12 * span, 0.015);
limits = [lower - padding, upper + padding];
if nonnegative
    limits(1) = max(0, limits(1));
end
end

function limits = classResponseLimits(time, eventGroups, fallback)
% Autoscale the MEAN and Student-t 95%% CI of class-matched event rows.
% Ignore empty classes, preserve comparability within each condition/panel,
% and never let isolated trial extremes set the displayed y-axis.
limits = fallback;
if isempty(eventGroups) || ~isstruct(eventGroups), return; end
names = fieldnames(eventGroups);
low = []; high = [];
visible = time >= -5 & time <= 15;
for k = 1:numel(names)
    X = eventGroups.(names{k});
    if isempty(X) || ~any(isfinite(X(:))), continue; end
    [mu,~,lo,hi] = meanCI95NEACH(X);
    v = [mu(visible),lo(visible),hi(visible)];
    v = v(isfinite(v));
    if isempty(v), continue; end
    low(end+1) = min(v); %#ok<AGROW>
    high(end+1) = max(v); %#ok<AGROW>
end
if isempty(low), return; end
lo = min([low,0]); hi = max([high,0]);
span = max(hi-lo, 0.06);
pad = 0.09*span;
limits = [lo-pad,hi+pad];
if ~all(isfinite(limits)) || limits(1)>=limits(2)
    limits = fallback;
end
end

function limits = groupAutomaticLimits(groups, fallback)
names = fieldnames(groups);
values = [];
for index = 1:numel(names)
    group = groups.(names{index});
    values = [values; group(:)]; %#ok<AGROW>
end
limits = automaticLimits(values, fallback, false);
end

function emptyPanel(ax, label)
text(ax, 0.5, 0.5, label, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'Color', [0.4 0.4 0.4]);
finishAxis(ax);
end

function saveManuscriptFigure(figureHandle, outputFolder, filename, titleText)
set(figureHandle, 'Units', 'inches', 'Position', [0.5 0.5 8.5 11], 'PaperUnits', 'inches', 'PaperSize', [8.5 11], 'PaperOrientation', 'portrait');
set(figureHandle, 'PaperPositionMode', 'manual', 'PaperPosition', [0 0 8.5 11]);
titleHandle = findobj(figureHandle, 'Type', 'TiledChartLayout');
if ~isempty(titleHandle)
    title(titleHandle(1), titleText, 'FontName', 'Arial', 'FontSize', 9, 'FontWeight', 'bold');
end
savefig(figureHandle, fullfile(outputFolder, [filename '.fig']));
print(figureHandle, fullfile(outputFolder, [filename '.pdf']), '-dpdf', '-painters');
print(figureHandle, fullfile(outputFolder, [filename '.png']), '-dpng', '-r300');
close(figureHandle);
end

%% NEW: CaMKIIa-style high/low NE, ACh and whisk-speed comparisons (NO PUPIL)
function highLowComparisonSuite(results,animalIDs,outDir,source)
% Every classification is independent within mouse and its fixed channel.
% NE=RH GFP_P_NE / CBV_P_NE; ACh=LH GFP_P_ACh / CBV_P_ACh.
% For auditory/whisking, a single whisk-speed vector is used for both
% channels before intersecting with each channel's technical QC.
% For contra, the RH and LH panels refer to DIFFERENT pad stimuli.
% The lowest/highest floor(N/3) ranked events are compared; center omitted.
% No CBV data are used for class assignment. No pupil is read or plotted.
conditionNames={'Contra','Auditory','Whisking'};
t=linspace(-5,15,601);
nMouse=numel(animalIDs);
records=struct('id',{},'cond',{},'hem',{},'nm',{},'time',{},'X',{},'Y',{},'W',{},'nmLow',{},'nmHigh',{},'whLow',{},'whHigh',{},'valid',{});
for ci=1:3
    cond=conditionNames{ci};
    for mi=1:nMouse
        name=animalIDs{mi};
        for h=1:2
            hem='RH';nm='NE';if h==2,hem='LH';nm='ACh';end
            panel=getWholeTrialPanel(results,name,hem,cond);
            if isempty(panel) || ~isfield(panel,'nmTrials') || ~isfield(panel,'cbvTrials') || ...
                    ~isfield(panel,'qc') || ~isfield(panel.qc,'artifactExcluded'),continue;end
            n=size(panel.nmTrials,1);
            if size(panel.cbvTrials,1)~=n || n<9,continue;end
            valid=~panel.qc.artifactExcluded(:);
            if numel(valid)~=n,continue;end
            X=interpolateRows(panel.time,panel.nmTrials,t);
            Y=interpolateRows(panel.time,panel.cbvTrials,t);
            W=highLowWhiskSource(source,name,cond,panel,n,t);
            response=t>=0 & t<=5;
            baseline=t>=-2 & t<0;
            % Signed change in NM response, not absolute magnitude.
            strength=mean(X(:,response),2,'omitnan')-mean(X(:,baseline),2,'omitnan');
            [nmLow,nmHigh]=highLowTertiles(strength,valid);
            % Whisk-strength ranking is independent of NM/CBV technical QC.
            % This yields the same original-event whisk labels for two fixed
            % channels when source events are shared.
            if ~isempty(W)
                movement=mean(W(:,response),2,'omitnan');
                [rawLow,rawHigh]=highLowTertiles(movement,true(n,1));
                whLow=rawLow & valid; whHigh=rawHigh & valid;
            else
                W=nan(n,numel(t)); whLow=false(n,1);whHigh=whLow;
            end
            records(end+1)=struct('id',name,'cond',cond,'hem',hem,'nm',nm,'time',t, ...
                'X',X,'Y',Y,'W',W,'nmLow',nmLow,'nmHigh',nmHigh, ...
                'whLow',whLow,'whHigh',whHigh,'valid',valid); %#ok<AGROW>
        end
    end
end
if isempty(records)
    warning('NEACH:HighLowEmpty','No matched WholeTrial recordings available for high/low analysis.');return;
end
% Response curves. All CIs are from the *event x time* matrix, exactly
% following meanCI95NEACH; technical-QC masks are applied first.
for typ={'NM','Whisk'}
    selection=typ{1};
    for h=1:2
        hem='RH';nm='NE';if h==2,hem='LH';nm='ACh';end
        nrows=3;
        if strcmp(selection,'Whisk') && h==1,nrows=3;end
        L=createPage(nrows,3);f=L.Parent;
        for ci=1:3
            cond=conditionNames{ci};
            for si=1:3
                ax=nexttile(L,(si-1)*3+ci);hold(ax,'on');
                sig='X';label=nm;
                if si==2,sig='Y';label='Matched CBV';end
                if si==3,sig='W';label='Whisk speed';end
                low=highLowCollect(records,cond,hem,selection,'Low',sig,t);
                high=highLowCollect(records,cond,hem,selection,'High',sig,t);
                if strcmp(sig,'Y'),coLow=[.60 .48 .49];coHigh=palette('CBV');
                elseif strcmp(sig,'W'),coLow=[.65 .65 .65];coHigh=[.15 .15 .15];
                else,coLow=[.65 .65 .65];coHigh=palette(nm);end
                if ~isempty(low),plotPopulationTrace(ax,t,low,coLow,sprintf('Low (n=%d)',size(low,1)));end
                if ~isempty(high),plotPopulationTrace(ax,t,high,coHigh,sprintf('High (n=%d)',size(high,1)));end
                title(ax,[conditionTitle(cond) ' | ' label],'FontSize',8);
                ylabel(ax,label);
                highLowAxisFromCI(ax,low,high,label);
                decorateEventAxis(ax,cond);
                if si==1 && ci==1,legend(ax,'show','Box','off','Location','southoutside','Orientation','horizontal','FontSize',7);end
            end
        end
        if strcmp(selection,'NM'),stub=['Figure1_Supplement10_' nm '_Strength'];
        else,stub=['Figure1_Supplement11_WhiskStrength_' nm];end
        saveManuscriptFigure(f,outDir,stub,[nm ' | ' selection ' lower / upper third, matched event traces']);
    end
end
% One actual high/low whisk-speed demonstration using one physical event per
% mouse for each shared-event condition; contra uses RH stimulus as reference.
L=createPage(1,3);f=L.Parent;
for ci=1:3
    ax=nexttile(L,ci);hold(ax,'on');cond=conditionNames{ci};
    low=nan(0,numel(t));high=low;
    for mi=1:nMouse
        idx=find(strcmp({records.id},animalIDs{mi}) & strcmp({records.cond},cond) & strcmp({records.hem},'RH'),1);
        if isempty(idx),idx=find(strcmp({records.id},animalIDs{mi}) & strcmp({records.cond},cond),1);end
        if isempty(idx),continue;end
        r=records(idx);
        low=[low;r.W(r.whLow,:)];high=[high;r.W(r.whHigh,:)]; %#ok<AGROW>
    end
    if ~isempty(low),plotPopulationTrace(ax,t,low,[.60 .60 .60],sprintf('Low whisk (n=%d)',size(low,1)));end
    if ~isempty(high),plotPopulationTrace(ax,t,high,[.12 .12 .12],sprintf('High whisk (n=%d)',size(high,1)));end
    title(ax,conditionTitle(cond),'FontSize',9);ylabel(ax,'Whisk angular speed');
    highLowAxisFromCI(ax,low,high,'Whisk speed');
    decorateEventAxis(ax,cond);
    if ci==1,legend(ax,'show','Location','southoutside','Box','off');end
end
saveManuscriptFigure(f,outDir,'Figure1_Supplement12_Actual_LowHighWhisk', ...
    'Actual whisk movement | low versus high whisking events');

% Event-matched NM-CBV scatterplots, separately for low/high classes.
% Each mouse supplies its own points and at most one descriptive fit line.
for classification={'NM','Whisk'}
    typ=classification{1};
    L=createPage(4,3);f=L.Parent;
    for h=1:2
        nm='NE';hem='RH';if h==2,nm='ACh';hem='LH';end
        for grp=1:2
            level='Low';if grp==2,level='High';end
            row=(h-1)*2+grp;
            for ci=1:3
                ax=nexttile(L,(row-1)*3+ci);hold(ax,'on');
                nTotal=0;colors=lines(nMouse);
                for mi=1:nMouse
                    idx=find(strcmp({records.id},animalIDs{mi}) & ...
                        strcmp({records.cond},conditionNames{ci}) & strcmp({records.hem},hem),1);
                    if isempty(idx),continue;end
                    r=records(idx);m=highLowMask(r,typ,level);
                    post=t>=0&t<=5;
                    xx=mean(r.X(m,post),2,'omitnan');yy=mean(r.Y(m,post),2,'omitnan');
                    good=isfinite(xx)&isfinite(yy);xx=xx(good);yy=yy(good);
                    nTotal=nTotal+numel(xx);
                    if isempty(xx),continue;end
                    scatter(ax,xx,yy,9,colors(mi,:),'filled','MarkerFaceAlpha',.25,'HandleVisibility','off');
                    if numel(xx)>=5 && numel(unique(xx))>=3 && numel(unique(yy))>=3
                        drawFittedLine(ax,xx,yy,colors(mi,:));
                    end
                end
                title(ax,sprintf('%s %s | %s | n=%d',nm,level,conditionTitle(conditionNames{ci}),nTotal),'FontSize',7);
                xlabel(ax,[nm ' response (0-5 s)']);ylabel(ax,'Matched CBV (0-5 s)');finishAxis(ax);
            end
        end
    end
    saveManuscriptFigure(f,outDir,['Figure1_Supplement15_Scatter_' typ], ...
        [typ ' stratification | mouse-colored NM vs matched CBV']);
end

% Per-mouse response means, high-minus-low differences, and mouse-level
% paired t-tests (never pooled event-level inferential p-values).
comparison=cell(0,9); mouseDifferences=cell(0,8);
for ci=1:3
 for h=1:2
  hem='RH';nm='NE';if h==2,hem='LH';nm='ACh';end
  for classification={'NM','Whisk'}
   typ=classification{1};
   for sig={'X','Y','W'}
    field=sig{1};lowValues=nan(nMouse,1);highValues=lowValues;
    for mi=1:nMouse
       idx=find(strcmp({records.id},animalIDs{mi}) & strcmp({records.cond},conditionNames{ci}) & strcmp({records.hem},hem),1);
       if isempty(idx),continue;end
       r=records(idx);lo=highLowMask(r,typ,'Low');hi=highLowMask(r,typ,'High');
       Z=r.(field);win=t>=0&t<=5;
       if any(lo),lowValues(mi)=mean(mean(Z(lo,win),2,'omitnan'),'omitnan');end
       if any(hi),highValues(mi)=mean(mean(Z(hi,win),2,'omitnan'),'omitnan');end
       mouseDifferences(end+1,:)={string(r.id),string(r.cond),string(nm),string(typ),string(field),lowValues(mi),highValues(mi),highValues(mi)-lowValues(mi)}; %#ok<AGROW>
    end
    paired=isfinite(lowValues)&isfinite(highValues);d=highValues(paired)-lowValues(paired);
    [mu,ci95]=meanCI95NEACH(d(:));p=NaN;
    if numel(d)>=3 && std(d)>eps,[~,p]=ttest(d);end
    comparison(end+1,:)={string(conditionNames{ci}),string(nm),string(typ),string(field),nnz(paired),mu,ci95,p,string('Mouse paired high minus low')}; %#ok<AGROW>
   end
  end
 end
end
T=cell2table(mouseDifferences,'VariableNames',{'Mouse','Condition','Channel','Classification','Response','Low','High','HighMinusLow'});
writetable(T,fullfile(outDir,'NEACH_HighLow_MouseResponses.csv'));
T=cell2table(comparison,'VariableNames',{'Condition','Channel','Classification','Response','N_Mice','MeanDifference','CI95_HalfWidth','PairedT_P','Description'});
writetable(T,fullfile(outDir,'NEACH_HighLow_PairedTests.csv'));
% Mouse-paired summaries: individual animals connected within channel,
% black mean and 95% CI across mice. Statistical unit is always mouse.
for classification={'NM','Whisk'}
    typ=classification{1};
    L=createPage(3,3);f=L.Parent;
    for ci=1:3
      for j=1:3
        ax=nexttile(L,(ci-1)*3+j);hold(ax,'on');
        field='X';if j==2,field='Y';elseif j==3,field='W';end
        for h=1:2
          nm='NE';if h==2,nm='ACh';end
          lowVals=nan(nMouse,1);highVals=lowVals;
          for k=1:size(mouseDifferences,1)
            row=mouseDifferences(k,:);
            if row{2}~=string(conditionNames{ci}) || row{3}~=string(nm) || ...
                    row{4}~=string(typ) || row{5}~=string(field),continue;end
            m=find(strcmp(animalIDs,char(row{1})),1);
            if ~isempty(m),lowVals(m)=row{6};highVals(m)=row{7};end
          end
          base=(h-1)*3;colors=lines(nMouse);
          for m=1:nMouse
            if isfinite(lowVals(m)),scatter(ax,base+1,lowVals(m),17,colors(m,:),'filled');end
            if isfinite(highVals(m)),scatter(ax,base+2,highVals(m),17,colors(m,:),'filled');end
            if all(isfinite([lowVals(m),highVals(m)]))
               plot(ax,[base+1,base+2],[lowVals(m),highVals(m)],'-','Color',colors(m,:),'LineWidth',.8);
            end
          end
          for group=1:2
            v=lowVals;if group==2,v=highVals;end
            v=v(isfinite(v));
            [mu,ci95]=meanCI95NEACH(v(:));
            if isfinite(ci95),errorbar(ax,base+group,mu,ci95,'k-','CapSize',4,'LineWidth',1.2);end
          end
        end
        title(ax,[conditionTitle(conditionNames{ci}) ' | ' field],'FontSize',8);
        xlim(ax,[.5 5.5]);xticks(ax,[1 2 4 5]);xticklabels(ax,{'NE-L','NE-H','ACh-L','ACh-H'});
        ylabel(ax,[field ' response (0-5 s)']);finishAxis(ax);
      end
    end
    saveManuscriptFigure(f,outDir,['Figure1_Supplement14_MouseStats_' typ], ...
       [typ ' lower/upper third | paired individual mice, mean and t-95% CI']);
end

% Within-mouse, within-class Spearman of matched measurements. Three pairs:
% NM-CBV, whisk-NM, whisk-CBV. No pupil, no pooled-event p-values.
rhoRows=cell(0,9);
for i=1:numel(records)
 r=records(i);post=t>=0&t<=5;
 x=mean(r.X(:,post),2,'omitnan');y=mean(r.Y(:,post),2,'omitnan');w=mean(r.W(:,post),2,'omitnan');
 for classification={'NM','Whisk'}
  typ=classification{1};
  for group={'Low','High'}
   cat=group{1};mask=highLowMask(r,typ,cat);
   pairs={x,y,'NM-CBV';w,x,'Whisk-NM';w,y,'Whisk-CBV'};
   for j=1:size(pairs,1)
    a=pairs{j,1};b=pairs{j,2};good=mask & isfinite(a) & isfinite(b);
    rho=NaN;pDescriptive=NaN;
    if nnz(good)>=5 && numel(unique(a(good)))>=3 && numel(unique(b(good)))>=3
       [rho,pDescriptive]=corr(a(good),b(good),'Type','Spearman');
    end
    rhoRows(end+1,:)={string(r.id),string(r.cond),string(r.nm),string(typ),string(cat),string(pairs{j,3}),nnz(good),rho,pDescriptive}; %#ok<AGROW>
   end
  end
 end
end
rhot=cell2table(rhoRows,'VariableNames',{'Mouse','Condition','Channel','Classification','Group','Pair','N_Events','SpearmanRho','WithinMouseDescriptiveP'});
writetable(rhot,fullfile(outDir,'NEACH_HighLow_MouseSpearman.csv'));
% Inference on Fisher-z transformed within-mouse rho. The two class
% groups are compared as paired mouse observations when possible.
testRows=cell(0,9);
for ci=1:3
 for h=1:2
  nm='NE';if h==2,nm='ACh';end
  for classification={'NM','Whisk'}
   typ=classification{1};
   for j={'NM-CBV','Whisk-NM','Whisk-CBV'}
    pair=j{1};vl=nan(nMouse,1);vh=vl;
    for mi=1:nMouse
     for k=1:height(rhot)
      if rhot.Mouse(k)~=string(animalIDs{mi}) || rhot.Condition(k)~=string(conditionNames{ci}) || ...
         rhot.Channel(k)~=string(nm) || rhot.Classification(k)~=string(typ) || rhot.Pair(k)~=string(pair),continue;end
      if rhot.Group(k)=="Low",vl(mi)=rhot.SpearmanRho(k);else,vh(mi)=rhot.SpearmanRho(k);end
     end
    end
    good=isfinite(vl)&isfinite(vh);
    delta=atanh(max(-.999999,min(.999999,vh(good))))-atanh(max(-.999999,min(.999999,vl(good))));
    [meanDelta,ciDelta]=meanCI95NEACH(delta(:));p=NaN;
    if numel(delta)>=3 && std(delta)>eps,[~,p]=ttest(delta);end
    testRows(end+1,:)={string(conditionNames{ci}),string(nm),string(typ),string(pair),nnz(good),meanDelta,ciDelta,p,string('Paired Fisher-z high minus low')}; %#ok<AGROW>
   end
  end
 end
end
T=cell2table(testRows,'VariableNames',{'Condition','Channel','Classification','Pair','N_PairedMice','MeanFisherZDifference','CI95_HalfWidth','PairedT_P','Description'});
writetable(T,fullfile(outDir,'NEACH_HighLow_SpearmanMouseTests.csv'));
for classification={'NM','Whisk'}
 typ=classification{1};
 for pair={'NM-CBV','Whisk-NM','Whisk-CBV'}
    L=createPage(2,3);f=L.Parent;
    for h=1:2
      nm='NE';if h==2,nm='ACh';end
      for ci=1:3
        ax=nexttile(L,(h-1)*3+ci);hold(ax,'on');
        lowVals=nan(nMouse,1);highVals=lowVals;
        for k=1:height(rhot)
          if rhot.Condition(k)~=string(conditionNames{ci}) || rhot.Channel(k)~=string(nm) || ...
             rhot.Classification(k)~=string(typ) || rhot.Pair(k)~=string(pair{1}),continue;end
          m=find(strcmp(animalIDs,char(rhot.Mouse(k))),1);
          if isempty(m),continue;end
          if rhot.Group(k)=="Low",lowVals(m)=rhot.SpearmanRho(k);else,highVals(m)=rhot.SpearmanRho(k);end
        end
        colors=lines(nMouse);
        for mi=1:nMouse
            if isfinite(lowVals(mi)),scatter(ax,1,lowVals(mi),20,colors(mi,:),'filled');end
            if isfinite(highVals(mi)),scatter(ax,2,highVals(mi),20,colors(mi,:),'filled');end
            if all(isfinite([lowVals(mi),highVals(mi)])),plot(ax,[1 2],[lowVals(mi) highVals(mi)],'-','Color',colors(mi,:),'LineWidth',.8);end
        end
        for grp=1:2
            vals=lowVals;if grp==2,vals=highVals;end
            vals=vals(isfinite(vals));
            [mu,ci95]=meanCI95NEACH(vals(:));
            if isfinite(ci95),errorbar(ax,grp,mu,ci95,'k-','LineWidth',1.4,'CapSize',5);end
        end
        title(ax,[nm ' | ' conditionTitle(conditionNames{ci})],'FontSize',8);
        xlim(ax,[.5 2.5]);ylim(ax,[-1 1]);xticks(ax,[1 2]);xticklabels(ax,{'Low','High'});
        ylabel(ax,'Mouse Spearman rho');finishAxis(ax);
      end
    end
    stub=['Figure1_Supplement13_Spearman_' typ '_' strrep(pair{1},'-','')];
    saveManuscriptFigure(f,outDir,stub,[typ ' strength | mouse Spearman | ' pair{1}]);
 end
end
fprintf('High/low NE/ACh/whisk comparisons completed: figures and four CSV reports. No pupil.\n');
end

function [low,high]=highLowTertiles(score,accepted)
% Strict sorted lower/upper third, deterministic ties by original row index.
score=double(score(:));accepted=logical(accepted(:));
low=false(size(score));high=low;
if numel(score)~=numel(accepted),return;end
ids=find(accepted & isfinite(score));n=numel(ids);k=floor(n/3);
if k<3,return;end
[~,ord]=sortrows([score(ids) double(ids)],[1 2]);ids=ids(ord);
low(ids(1:k))=true;high(ids(end-k+1:end))=true;
end

function W=highLowWhiskSource(source,id,condition,panel,n,time)
W=[];key='';if isfield(panel,'sourceKey'),key=panel.sourceKey;end
if isempty(key),return;end
if strcmp(condition,'Whisking'),parent=source.whisk;else,parent=source.stim;end
if ~isfield(parent,id) || ~isfield(parent.(id),key) || ~isfield(parent.(id).(key),'Awake'),return;end
node=parent.(id).(key).Awake;
[angle,ta]=signalTrials(node,'whiskerAngle');
if isempty(angle) || size(angle,1)~=n || numel(ta)<3,return;end
dt=median(diff(ta));if ~isfinite(dt) || dt<=0,return;end
speed=abs([zeros(n,1),diff(angle,1,2)])/dt;
speed=movmean(speed,max(1,round(.20/dt)),2,'omitnan');
W=interpolateRows(ta,speed,time);
end

function mask=highLowMask(r,typ,level)
if strcmp(typ,'NM')
    if strcmp(level,'Low'),mask=r.nmLow;else,mask=r.nmHigh;end
else
    if strcmp(level,'Low'),mask=r.whLow;else,mask=r.whHigh;end
end
end

function rows=highLowCollect(records,cond,hem,typ,level,sig,time)
rows=nan(0,numel(time));
for i=1:numel(records)
    r=records(i);
    if ~strcmp(r.cond,cond)||~strcmp(r.hem,hem),continue;end
    mask=highLowMask(r,typ,level);Z=r.(sig);
    if ~isempty(Z) && any(mask),rows=[rows;Z(mask,:)];end %#ok<AGROW>
end
end

function highLowAxisFromCI(ax,low,high,label)
% Plot-only limits. IMPORTANT: compute bounds for EACH low/high group
% separately; pooled CI can be narrower and clip the high-group trace.
% Include the mean and both Student-t 95% CI edges, then give breathing room.
lo = Inf; hi = -Inf;
for group = 1:2
    if group == 1, X = low; else, X = high; end
    if isempty(X) || ~any(isfinite(X(:))), continue; end
    [mu,~,lowerCI,upperCI] = meanCI95NEACH(X);
    v = [mu(:); lowerCI(:); upperCI(:)];
    v = v(isfinite(v));
    if isempty(v), continue; end
    lo = min(lo,min(v));
    hi = max(hi,max(v));
end
if ~isfinite(lo) || ~isfinite(hi), return; end
if contains(lower(char(label)),'whisk')
    % Physical speeds are nonnegative; 25% headroom above largest band.
    hi = max(1,hi) * 1.25;
    lo = 0;
else
    % Preserve the real zero position and add 20% headroom on each side.
    lo = min(lo,0); hi = max(hi,0);
    span = max(hi-lo,0.08);
    lo = lo - 0.20*span;
    hi = hi + 0.20*span;
end
if hi > lo, ylim(ax,[lo hi]); end
end
