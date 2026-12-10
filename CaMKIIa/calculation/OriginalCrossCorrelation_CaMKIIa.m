% PURPOSE Preserve the original figure design; no visual redesign.
% SOURCE MainAnalysisFunctions/PlotCrossCorrelationPopulation_ChunkedSingleBaseline.m (unchanged).
% INPUT cached analysis and a separate new output directory.
% OUTPUT original-style figures/mean exports; no source-data writes.
function [figCBV, figPupil, PopulationSummary, PeakTable, StatsSummary, StatFigs] = OriginalCrossCorrelation_CaMKIIa(rootFolder, FP_animalIDs, CrossCorrResults, varargin)
% PlotCrossCorrelationPopulation_ChunkedSingleBaseline
% -------------------------------------------------------------------------
% Population cross-correlation plots + per-animal peak summary statistics
%
% UPDATED:
%   1) State traces can be split across two figure groups:
%        - WakeSleepStimOverview: {'Stim','All','Alert','Asleep'}
%        - StateSpecificSleep: {'Rest','NREM','REM'} (or {'NREM','REM'})
%   2) Legends are removed from data subplots and shown only in the last
%      tile of each figure.
%   3) Added splitStates toggle:
%        - true  -> split figures by state groups
%        - false -> overlay all states in one figure
%   4) Removed interpolation. Lag vectors must match across animals.
%
% FIGURES
%   figCBV   -> array of figures (one per active state group)
%   figPupil -> array of figures (one per active state group)
%
% SUMMARY METRICS (per animal, state, pair)
%   - PeakCorr: maximum absolute cross-correlation value, reported with sign
%   - PeakLag: lag (s) at PeakCorr, reported with sign
%
% STATS
%   For each metric separately:
%   - One-sample animal-level t-tests against zero are performed for each
%     State × Pair combination.
%   - BH-FDR correction is applied across the tested State × Pair bars
%     within each metric family.
%   - Significance stars on the bar plots indicate whether that bar is
%     significantly different from zero.
%
% BAR/DOT FIGURES
%   - CBV family, PeakCorr
%   - CBV family, PeakLag
%   - Pupil family, PeakCorr
%   - Pupil family, PeakLag
% -------------------------------------------------------------------------

p = inputParser;
addParameter(p, 'includeRest', false, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'saveFigs', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'fontName', 'Arial', @(s)ischar(s) || isstring(s));
addParameter(p, 'fontSize', 11, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'lineWidth', 2.0, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'dotJitter', 0.08, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'barFaceAlpha', 0.85, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'useCaMKIIaLabels', false, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'showError', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'errorType', 'ci95', @(s)ischar(s) || isstring(s));
addParameter(p, 'splitStates', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'smoothPeakDetection', false, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'smoothPeakWindowSec', 1.0, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'maxLagSearchSec', 5, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'peakSearchMode', 'pairSpecific', @(s)ischar(s) || isstring(s));
addParameter(p, 'cbvPeakWindowSec', [-5 0], @(x)isnumeric(x) && numel(x)==2);
addParameter(p, 'pupilPeakWindowSec', [-5 5], @(x)isnumeric(x) && numel(x)==2);
addParameter(p, 'statsCBVPairs', {'NE_vs_CBV','ACh_vs_CBV','Pupil_vs_CBV'}, @(x)iscell(x) || isstring(x) || ischar(x));
addParameter(p, 'statsPupilPairs', {'NE_vs_Pupil','ACh_vs_Pupil'}, @(x)iscell(x) || isstring(x) || ischar(x));
addParameter(p, 'plotStatsCBV', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'plotStatsPupil', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'smoothErrorForPlot', false, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'smoothErrorWindowSec', 1.0, @(x)isnumeric(x) && isscalar(x));


% Split correlation/stat bar plots into two subplots:
% short states = Rest/NREM/REM
% long states  = Alert/Asleep/All/Stim
addParameter(p, 'splitStatsBars', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'statsBarShortStates', {'Rest','NREM','REM'}, @(x)iscell(x) || isstring(x) || ischar(x));
addParameter(p, 'statsBarLongStates', {'Alert','Asleep','All','Stim'}, @(x)iscell(x) || isstring(x) || ischar(x));

% Shared y-limits for trace and stats-bar figures
addParameter(p, 'traceYLimMode', 'perPair', @(s)ischar(s) || isstring(s));
% options: 'none' | 'perPair' | 'global'

addParameter(p, 'statsBarYLimMode', 'global', @(s)ischar(s) || isstring(s));
% options: 'none' | 'global'

% Significance stars on stats bar plots
addParameter(p, 'showStatsStars', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'statsStarFontSize', 11, @(x)isnumeric(x) && isscalar(x));
addParameter(p, 'statsStarUseFDR', true, @(x)islogical(x) || isnumeric(x));
addParameter(p, 'statsStarAlpha', 0.05, @(x)isnumeric(x) && isscalar(x));


addParameter(p,'pupilCBVHemi','Right',@(x)ismember(string(x),["Left","Right"]));
addParameter(p,'combineValidHemispheres',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'hemisphereSelection',struct(),@(x)isstruct(x)||isempty(x));
parse(p, varargin{:});
opt = p.Results;

if logical(opt.combineValidHemispheres)
    CrossCorrResults = combineCrossCorrValidHemispheres(CrossCorrResults,FP_animalIDs,opt.hemisphereSelection);
end

% Map the selected physical pupil-CBV pair into the original figure template.
% Native saved analysis keeps both physical keys; this is a plotting copy only.
if logical(opt.combineValidHemispheres)
    % combineCrossCorrValidHemispheres already creates Pupil_vs_CBV.
else
    key='Pupil_vs_NE_CBV'; if strcmp(opt.pupilCBVHemi,'Left'), key='Pupil_vs_ACh_CBV'; end
    for aa=1:numel(FP_animalIDs)
        id=FP_animalIDs{aa}; if ~isfield(CrossCorrResults,id), continue; end
        for st=string(fieldnames(CrossCorrResults.(id).states))'
            if isfield(CrossCorrResults.(id).states.(st).pairs,key)
                CrossCorrResults.(id).states.(st).pairs.Pupil_vs_CBV=CrossCorrResults.(id).states.(st).pairs.(key);
            end
        end
    end
end

pairDefs = get_pair_definitions_plot();

stateNames = {'Asleep','Stim','All','Alert','REM','NREM'};
if logical(opt.includeRest)
    stateNames = [stateNames, {'Rest'}];
end

stateGroups = struct();
stateGroups(1).name = 'WakeSleepStimOverview';
stateGroups(1).states = {'Asleep','Stim','All','Alert'};

stateGroups(2).name = 'StateSpecificSleep';
if logical(opt.includeRest)
    stateGroups(2).states = {'REM','NREM','Rest'};
else
    stateGroups(2).states = {'REM','NREM'};
end

if logical(opt.splitStates)
    activeGroups = stateGroups;
else
    activeGroups = struct( ...
        'name', 'AllStatesOverlay', ...
        'states', {stateNames});
end

if logical(opt.combineValidHemispheres)
    pairDefs = pairDefs(ismember({pairDefs.key},{'NE_vs_CBV','Pupil_vs_CBV','NE_vs_Pupil'}));
    cbvPairs   = {'NE_vs_CBV','Pupil_vs_CBV'};
    pupilPairs = {'NE_vs_Pupil'};
else
    cbvPairs   = {'NE_vs_CBV','ACh_vs_CBV','Pupil_vs_CBV'};
    pupilPairs = {'NE_vs_Pupil','ACh_vs_Pupil'};
end

% Pairs allowed in the pupil-related STATS figure
if logical(opt.combineValidHemispheres)
    statsPupilAllowedPairs = {'NE_vs_Pupil','Pupil_vs_CBV'};
    opt.statsCBVPairs = {'NE_vs_CBV','Pupil_vs_CBV'};
    opt.statsPupilPairs = {'NE_vs_Pupil','Pupil_vs_CBV'};
else
    statsPupilAllowedPairs = {'NE_vs_Pupil','ACh_vs_Pupil','Pupil_vs_CBV'};
end

% Stats/bar-plot pair selections
statsCBVPairs   = normalize_pair_list(opt.statsCBVPairs);
statsPupilPairs = normalize_pair_list(opt.statsPupilPairs);

% Keep only valid pairs
statsCBVPairs   = intersect(cbvPairs, statsCBVPairs, 'stable');
% statsPupilPairs = intersect(pupilPairs, statsPupilPairs, 'stable');
statsPupilPairs = intersect(statsPupilAllowedPairs, statsPupilPairs, 'stable');

PopulationSummary = struct();
PopulationSummary.pupilCBVHemi=opt.pupilCBVHemi;
PopulationSummary.states = stateNames;
PopulationSummary.pairs = {pairDefs.key};

saveDir = fullfile(rootFolder, 'Figures');
if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

%% ---------------- colors ----------------
stateColor = struct();

stateColor.Alert  = [30 240 30]/255;
stateColor.Asleep = [0.05 0.20 0.55];
stateColor.All    = [0.45 0.45 0.45];
stateColor.Stim   = [1 0 0.8];

stateColor.NREM   = [0 174 239]/255;
stateColor.REM    = [254 139 0]/255;



if logical(opt.includeRest)
    stateColor.Rest   = [0 64 64]/255;
end

pairColor = struct();
pairColor.NE_vs_CBV    = [0.53 0.30 0.62];%[0.4660 0.6740 0.1880];%
pairColor.ACh_vs_CBV   = [0.10 0.55 0.85];
pairColor.Pupil_vs_CBV = [0.25 0.25 0.25];
pairColor.NE_vs_Pupil  = [0.20 0.60 0.20];
pairColor.ACh_vs_Pupil = [0.60 0.25 0.75];

%% ---------------- aggregate across animals ----------------
peakRows = {};

for pp = 1:numel(pairDefs)
    pairKey = pairDefs(pp).key;
    for ss = 1:numel(stateNames)
        stateName = stateNames{ss};

        allLagCell = {};
        allXcCell = {};
        animalList = {};

        for aa = 1:numel(FP_animalIDs)
            animalID = FP_animalIDs{aa};

            if ~isfield(CrossCorrResults, animalID); continue; end
            if ~isfield(CrossCorrResults.(animalID), 'states'); continue; end
            if ~isfield(CrossCorrResults.(animalID).states, stateName); continue; end
            if ~isfield(CrossCorrResults.(animalID).states.(stateName), 'pairs'); continue; end
            if ~isfield(CrossCorrResults.(animalID).states.(stateName).pairs, pairKey); continue; end

            S = CrossCorrResults.(animalID).states.(stateName).pairs.(pairKey);
            if isempty(S.lagsSec) || isempty(S.xcVals)
                continue
            end

            allLagCell{end+1,1} = S.lagsSec(:)'; %#ok<AGROW>
            allXcCell{end+1,1}  = S.xcVals(:)';  %#ok<AGROW>
            animalList{end+1,1} = animalID;      %#ok<AGROW>

            [peakCorr, peakLag] = extract_peak_metrics( ...
                                    S.lagsSec(:), S.xcVals(:), pairKey, ...
                                    opt.smoothPeakDetection, opt.smoothPeakWindowSec, ...
                                    opt.maxLagSearchSec, opt.peakSearchMode, ...
                                    opt.cbvPeakWindowSec, opt.pupilPeakWindowSec);

            peakRows(end+1,:) = {animalID, stateName, pairKey, peakCorr, peakLag}; %#ok<AGROW>
        end

        if isempty(allLagCell)
            PopulationSummary.(stateName).(pairKey).lagsSec   = [];
            PopulationSummary.(stateName).(pairKey).mean      = [];
            PopulationSummary.(stateName).(pairKey).sem       = [];
            PopulationSummary.(stateName).(pairKey).ci95      = [];
            PopulationSummary.(stateName).(pairKey).nAnimals  = 0;
            PopulationSummary.(stateName).(pairKey).animalIDs = {};
            continue
        end

        refLag = allLagCell{1};
        for kk = 2:numel(allLagCell)
            if numel(allLagCell{kk}) ~= numel(refLag) || any(abs(allLagCell{kk} - refLag) > 1e-9)
                error('Lag vectors do not match across animals for pair %s, state %s.', pairKey, stateName);
            end
        end

        lagsSec = refLag;
        M = cell2mat(cellfun(@(x) x(:)', allXcCell, 'UniformOutput', false));

        PopulationSummary.(stateName).(pairKey).lagsSec = lagsSec;
        PopulationSummary.(stateName).(pairKey).mean = mean(M, 1, 'omitnan');

        nAnimals = size(M,1);
        PopulationSummary.(stateName).(pairKey).nAnimals = nAnimals;

        if nAnimals > 1
            sem = std(M, 0, 1, 'omitnan') ./ sqrt(nAnimals);
            tcrit = tinv(0.975, nAnimals - 1);
            ci95 = tcrit .* sem;

            PopulationSummary.(stateName).(pairKey).sem = sem;
            PopulationSummary.(stateName).(pairKey).ci95 = ci95;
        else
            PopulationSummary.(stateName).(pairKey).sem = nan(size(lagsSec));
            PopulationSummary.(stateName).(pairKey).ci95 = nan(size(lagsSec));
        end

        PopulationSummary.(stateName).(pairKey).animalIDs = animalList;
    end
end

PeakTable = cell2table(peakRows, ...
    'VariableNames', {'Mouse','State','Pair','PeakCorr','PeakLag'});

%% ---------------- shared y-limits for trace figures ----------------
cbvTraceYLims   = compute_shared_trace_ylims(PopulationSummary, activeGroups, cbvPairs, opt);
pupilTraceYLims = compute_shared_trace_ylims(PopulationSummary, activeGroups, pupilPairs, opt);

%% ---------------- figure 1: CBV-related ----------------
figCBV = gobjects(numel(activeGroups),1);

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    
    % Standardized trace figure dimensions
    figCBV(gg) = figure( ...
        'Name', ['Population_CrossCorrelation_CBVRelated_' groupName], ...
        'NumberTitle', 'off', ...
        'Color', 'w', ...
        'Units', 'inches', ...
        'Position', [1 1 7.5 9.5]);
    
    % Fixed 1x2 layout for consistent plot sizing
    tlo1 = tiledlayout(figCBV(gg), 2, 1, ...
        'Padding', 'loose', ...
        'TileSpacing', 'compact');


    legendHandles = gobjects(0);
    legendText = {};

    for pp = 1:numel(cbvPairs)
        pairKey = cbvPairs{pp};
        ax = nexttile(tlo1, pp);
        hold(ax, 'on');
        axis(ax, 'square');

        yAll = [];

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};
            S = PopulationSummary.(stateName).(pairKey);

            if isempty(S.lagsSec) || isempty(S.mean)
                continue
            end

            x = S.lagsSec(:);
            y = S.mean(:);

            if opt.showError
                switch lower(char(opt.errorType))
                    case 'sem'
                        e = S.sem(:);
                    otherwise
                        e = S.ci95(:);
                end

                if ~isempty(e) && any(isfinite(e))

                    x = x(:);
                    y = y(:);
                    e = e(:);

                    good = isfinite(x) & isfinite(y) & isfinite(e);
                    xFill = x(good);
                    yFill = y(good);
                    eFill = e(good);

                    yLower = yFill - eFill;
                    yUpper = yFill + eFill;

                    fill(ax, [xFill; flipud(xFill)], ...
                             [yLower; flipud(yUpper)], ...
                             stateColor.(stateName), ...
                             'FaceAlpha', 0.12, ...
                             'EdgeColor', 'none', ...
                             'HandleVisibility', 'off');

                    yAll = [yAll; yLower; yUpper]; %#ok<AGROW>
                else
                    yAll = [yAll; y]; %#ok<AGROW>
                end
            else
                yAll = [yAll; y]; %#ok<AGROW>
            end

            h = plot(ax, x, y, '-', ...
                'Color', stateColor.(stateName), ...
                'LineWidth', opt.lineWidth);


            if pp == 1
                legendHandles(end+1) = h; %#ok<AGROW>
                legendText{end+1} = stateName; %#ok<AGROW>
            end
        end

        xline(ax, 0, ':', 'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');
        yline(ax, 0, ':', 'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');

        xlabel(ax, 'Lag (s)', 'FontName', opt.fontName, 'FontSize', opt.fontSize);
        ylabel(ax, 'Cross-correlation', 'FontName', opt.fontName, 'FontSize', opt.fontSize);
        title(ax, get_pair_display_name(pairKey, opt.useCaMKIIaLabels, opt.combineValidHemispheres), ...
            'FontName', opt.fontName, 'FontSize', opt.fontSize, 'Interpreter', 'none');

        set(ax, 'FontName', opt.fontName, 'FontSize', opt.fontSize, ...
            'LineWidth', 1.2, 'Box', 'off', 'TickDir', 'out', ...
            'XColor', [0 0 0], 'YColor', [0 0 0]);

        xlim(ax, [-30 30]);
        xt = -30:5:30;
        xticks(ax, xt);

        xtlbl = strings(size(xt));
        xtlbl(mod(xt,10) == 0) = string(xt(mod(xt,10) == 0));

        xticklabels(ax, xtlbl);
        xtickangle(ax, 0);

        ylFixed = get_shared_trace_ylim(cbvTraceYLims, pairKey);

        if ~isempty(ylFixed)
            ylim(ax, ylFixed);
        else
            yAll = yAll(isfinite(yAll));
            if ~isempty(yAll)
                yMin = min(yAll);
                yMax = max(yAll);
                yMin = min(yMin, 0);
                yMax = max(yMax, 0);
                ylim(ax, expand_limits([yMin, yMax], 0.05));
            end
        end
    end

    % One shared legend outside the data axes
    if ~isempty(legendHandles)
        lgd = legend(legendHandles, legendText, ...
            'Orientation', 'horizontal', ...
            'Box', 'off', ...
            'FontName', opt.fontName, ...
            'FontSize', 11, ...
            'Interpreter', 'none');
    
        lgd.Layout.Tile = 'south';
    end
end

%% ---------------- figure 2: pupil-related ----------------
figPupil = gobjects(numel(activeGroups),1);

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    
    % Use identical dimensions to the CBV figures
    figPupil(gg) = figure( ...
        'Name', ['Population_CrossCorrelation_PupilRelated_' groupName], ...
        'NumberTitle', 'off', ...
        'Color', 'w', ...
        'Units', 'inches', ...
        'Position', [1 1 7.5 9.5]);
    
    % Same fixed 1x2 layout as CBV
    tlo2 = tiledlayout(figPupil(gg), 2, 1, ...
        'Padding', 'loose', ...
        'TileSpacing', 'compact');


    legendHandles = gobjects(0);
    legendText = {};

    for pp = 1:numel(pupilPairs)
        pairKey = pupilPairs{pp};
        ax = nexttile(tlo2, pp);
        hold(ax, 'on');
        axis(ax, 'square');

        yAll = [];

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};
            S = PopulationSummary.(stateName).(pairKey);

            if isempty(S.lagsSec) || isempty(S.mean)
                continue
            end

            x = S.lagsSec(:);
            y = S.mean(:);

           if opt.showError
                switch lower(char(opt.errorType))
                    case 'sem'
                        e = S.sem(:);
                    otherwise
                        e = S.ci95(:);
                end

                if ~isempty(e) && any(isfinite(e))

                    x = x(:);
                    y = y(:);
                    e = e(:);

                    good = isfinite(x) & isfinite(y) & isfinite(e);
                    xFill = x(good);
                    yFill = y(good);
                    eFill = e(good);

                    yLower = yFill - eFill;
                    yUpper = yFill + eFill;

                    fill(ax, [xFill; flipud(xFill)], ...
                             [yLower; flipud(yUpper)], ...
                             stateColor.(stateName), ...
                             'FaceAlpha', 0.12, ...
                             'EdgeColor', 'none', ...
                             'HandleVisibility', 'off');

                    yAll = [yAll; yLower; yUpper]; %#ok<AGROW>
                else
                    yAll = [yAll; y]; %#ok<AGROW>
                end
            else
                yAll = [yAll; y]; %#ok<AGROW>
            end

            h = plot(ax, x, y, '-', ...
                'Color', stateColor.(stateName), ...
                'LineWidth', opt.lineWidth);

            if pp == 1
                legendHandles(end+1) = h; %#ok<AGROW>
                legendText{end+1} = stateName; %#ok<AGROW>
            end
        end

        xline(ax, 0, ':', 'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');
        yline(ax, 0, ':', 'Color', [0.35 0.35 0.35], 'HandleVisibility', 'off');

        xlabel(ax, 'Lag (s)', 'FontName', opt.fontName, 'FontSize', opt.fontSize);
        ylabel(ax, 'Cross-correlation', 'FontName', opt.fontName, 'FontSize', opt.fontSize);
        title(ax, get_pair_display_name(pairKey, opt.useCaMKIIaLabels, opt.combineValidHemispheres), ...
            'FontName', opt.fontName, 'FontSize', opt.fontSize, 'Interpreter', 'none');

        set(ax, 'FontName', opt.fontName, 'FontSize', opt.fontSize, ...
            'LineWidth', 1.2, 'Box', 'off', 'TickDir', 'out', ...
            'XColor', [0 0 0], 'YColor', [0 0 0]);

        xlim(ax, [-30 30]);
        xt = -30:5:30;
        xticks(ax, xt);

        xtlbl = strings(size(xt));
        xtlbl(mod(xt,10) == 0) = string(xt(mod(xt,10) == 0));

        xticklabels(ax, xtlbl);
        xtickangle(ax, 0);

        ylFixed = get_shared_trace_ylim(pupilTraceYLims, pairKey);

        if ~isempty(ylFixed)
            ylim(ax, ylFixed);
        else
            yAll = yAll(isfinite(yAll));
            if ~isempty(yAll)
                yMin = min(yAll);
                yMax = max(yAll);
                yMin = min(yMin, 0);
                yMax = max(yMax, 0);
                ylim(ax, expand_limits([yMin, yMax], 0.12));
            end
        end
    end

    % Shared state legend outside the plotting area
    if ~isempty(legendHandles)
        lgd = legend(legendHandles, legendText, ...
            'Orientation', 'horizontal', ...
            'Box', 'off', ...
            'FontName', opt.fontName, ...
            'FontSize', 11, ...
            'Interpreter', 'none');
    
        lgd.Layout.Tile = 'south';
    end
end

%% ---------------- stats ----------------
% One-sample animal-level t-tests against zero for each State x Pair.
% Stars in the bar plots should come from these vsZero tables.

StatsSummary = struct();

if logical(opt.plotStatsCBV) && ~isempty(statsCBVPairs)
    StatsSummary.CBV.PeakCorr.vsZero = compare_bars_against_zero( ...
        PeakTable, stateNames, statsCBVPairs, 'PeakCorr', opt);

    StatsSummary.CBV.PeakLag.vsZero = compare_bars_against_zero( ...
        PeakTable, stateNames, statsCBVPairs, 'PeakLag', opt);
else
    StatsSummary.CBV = struct();
end

if logical(opt.plotStatsPupil) && ~isempty(statsPupilPairs)
    StatsSummary.Pupil.PeakCorr.vsZero = compare_bars_against_zero( ...
        PeakTable, stateNames, statsPupilPairs, 'PeakCorr', opt);

    StatsSummary.Pupil.PeakLag.vsZero = compare_bars_against_zero( ...
        PeakTable, stateNames, statsPupilPairs, 'PeakLag', opt);
else
    StatsSummary.Pupil = struct();
end

%% ---------------- bar/dot plots ----------------
StatFigs = struct();

StatFigs.CBV_PeakCorr   = [];
StatFigs.CBV_PeakLag    = [];
StatFigs.Pupil_PeakCorr = [];
StatFigs.Pupil_PeakLag  = [];

% ------------------------------------------------------------
% Select stats source for significance stars.
% Preferred = one-sample tests against zero.
% Fallback  = old byState field, only if vsZero does not exist.
% ------------------------------------------------------------
CBV_PeakCorr_StatsForBars   = struct();
CBV_PeakLag_StatsForBars    = struct();
Pupil_PeakCorr_StatsForBars = struct();
Pupil_PeakLag_StatsForBars  = struct();

if isfield(StatsSummary,'CBV') && isfield(StatsSummary.CBV,'PeakCorr')
    if isfield(StatsSummary.CBV.PeakCorr,'vsZero')
        CBV_PeakCorr_StatsForBars = StatsSummary.CBV.PeakCorr.vsZero;
    elseif isfield(StatsSummary.CBV.PeakCorr,'byState')
        CBV_PeakCorr_StatsForBars = StatsSummary.CBV.PeakCorr.byState;
    end
end

if isfield(StatsSummary,'CBV') && isfield(StatsSummary.CBV,'PeakLag')
    if isfield(StatsSummary.CBV.PeakLag,'vsZero')
        CBV_PeakLag_StatsForBars = StatsSummary.CBV.PeakLag.vsZero;
    elseif isfield(StatsSummary.CBV.PeakLag,'byState')
        CBV_PeakLag_StatsForBars = StatsSummary.CBV.PeakLag.byState;
    end
end

if isfield(StatsSummary,'Pupil') && isfield(StatsSummary.Pupil,'PeakCorr')
    if isfield(StatsSummary.Pupil.PeakCorr,'vsZero')
        Pupil_PeakCorr_StatsForBars = StatsSummary.Pupil.PeakCorr.vsZero;
    elseif isfield(StatsSummary.Pupil.PeakCorr,'byState')
        Pupil_PeakCorr_StatsForBars = StatsSummary.Pupil.PeakCorr.byState;
    end
end

if isfield(StatsSummary,'Pupil') && isfield(StatsSummary.Pupil,'PeakLag')
    if isfield(StatsSummary.Pupil.PeakLag,'vsZero')
        Pupil_PeakLag_StatsForBars = StatsSummary.Pupil.PeakLag.vsZero;
    elseif isfield(StatsSummary.Pupil.PeakLag,'byState')
        Pupil_PeakLag_StatsForBars = StatsSummary.Pupil.PeakLag.byState;
    end
end

% ------------------------------------------------------------
% CBV family bar/dot plots
% Pass stateColor so single-pair plots can use state-matched colors.
% ------------------------------------------------------------
if logical(opt.plotStatsCBV) && ~isempty(statsCBVPairs)

    StatFigs.CBV_PeakCorr = plot_grouped_bar_with_dots( ...
        PeakTable, stateNames, statsCBVPairs, 'PeakCorr', pairColor, ...
        'CBV family: max cross-correlation', 'Max cross-correlation', opt, ...
        CBV_PeakCorr_StatsForBars, stateColor);

    StatFigs.CBV_PeakLag = plot_grouped_bar_with_dots( ...
        PeakTable, stateNames, statsCBVPairs, 'PeakLag', pairColor, ...
        'CBV family: delay at max correlation', 'Lag at max correlation (s)', opt, ...
        CBV_PeakLag_StatsForBars, stateColor);
end

% ------------------------------------------------------------
% Pupil family bar/dot plots
% Pass stateColor so single-pair plots can use state-matched colors.
% ------------------------------------------------------------
if logical(opt.plotStatsPupil) && ~isempty(statsPupilPairs)

    StatFigs.Pupil_PeakCorr = plot_grouped_bar_with_dots( ...
        PeakTable, stateNames, statsPupilPairs, 'PeakCorr', pairColor, ...
        'Pupil family: max cross-correlation', 'Max cross-correlation', opt, ...
        Pupil_PeakCorr_StatsForBars, stateColor);

    StatFigs.Pupil_PeakLag = plot_grouped_bar_with_dots( ...
        PeakTable, stateNames, statsPupilPairs, 'PeakLag', pairColor, ...
        'Pupil family: delay at max correlation', 'Lag at max correlation (s)', opt, ...
        Pupil_PeakLag_StatsForBars, stateColor);
end
%% ---------------- save figures ----------------
if logical(opt.saveFigs)
    figList = {};

    for gg = 1:numel(activeGroups)
        figList(end+1,:) = {figCBV(gg),   ['Population_CrossCorrelation_CBV_' activeGroups(gg).name]}; %#ok<AGROW>
        figList(end+1,:) = {figPupil(gg), ['Population_CrossCorrelation_Pupil_' activeGroups(gg).name]}; %#ok<AGROW>
    end

    if ~isempty(StatFigs.CBV_PeakCorr) && ishandle(StatFigs.CBV_PeakCorr)
        figList(end+1,:) = {StatFigs.CBV_PeakCorr, 'Population_CrossCorrelation_CBV_PeakCorr_Bars'}; %#ok<AGROW>
    end

    if ~isempty(StatFigs.CBV_PeakLag) && ishandle(StatFigs.CBV_PeakLag)
        figList(end+1,:) = {StatFigs.CBV_PeakLag, 'Population_CrossCorrelation_CBV_PeakLag_Bars'}; %#ok<AGROW>
    end

    if ~isempty(StatFigs.Pupil_PeakCorr) && ishandle(StatFigs.Pupil_PeakCorr)
        figList(end+1,:) = {StatFigs.Pupil_PeakCorr, 'Population_CrossCorrelation_Pupil_PeakCorr_Bars'}; %#ok<AGROW>
    end

    if ~isempty(StatFigs.Pupil_PeakLag) && ishandle(StatFigs.Pupil_PeakLag)
        figList(end+1,:) = {StatFigs.Pupil_PeakLag, 'Population_CrossCorrelation_Pupil_PeakLag_Bars'}; %#ok<AGROW>
    end

    for ii = 1:size(figList,1)
        figH = figList{ii,1};
        stub = figList{ii,2};

        if isempty(figH) || ~ishandle(figH)
            continue
        end

        SaveFigureLetter_CaMKIIa(figH,saveDir,stub);
    end

    save(fullfile(saveDir, 'Population_CrossCorrelation_PeakStats.mat'), ...
        'PopulationSummary', 'PeakTable', 'StatsSummary', '-v7.3');
end
end

%% =========================================================================
% Helpers
%% =========================================================================
function R = combineCrossCorrValidHemispheres(R,animalIDs,hemisphereSelection)
for aa=1:numel(animalIDs)
    id=animalIDs{aa};
    if ~isfield(R,id) || ~isfield(R.(id),'states'), continue; end
    [useL,useR]=selectedSidesXC(id,hemisphereSelection);
    sts=fieldnames(R.(id).states);
    for ss=1:numel(sts)
        st=sts{ss}; P=R.(id).states.(st).pairs;
        P.NE_vs_CBV = chooseAveragePair(P,'ACh_vs_CBV','NE_vs_CBV',useL,useR,'CaMKIIa','CBV');
        P.NE_vs_Pupil = chooseAveragePair(P,'ACh_vs_Pupil','NE_vs_Pupil',useL,useR,'CaMKIIa','Pupil');
        P.Pupil_vs_CBV = chooseAveragePair(P,'Pupil_vs_ACh_CBV','Pupil_vs_NE_CBV',useL,useR,'Pupil','CBV');
        remove={'ACh_vs_CBV','ACh_vs_Pupil','Pupil_vs_ACh_CBV','Pupil_vs_NE_CBV'};
        for rr=1:numel(remove), if isfield(P,remove{rr}), P=rmfield(P,remove{rr}); end, end
        R.(id).states.(st).pairs=P;
    end
end
end

function out=chooseAveragePair(P,leftKey,rightKey,useL,useR,sig1,sig2)
L=[]; Q=[];
if useL && isfield(P,leftKey), L=P.(leftKey); end
if useR && isfield(P,rightKey), Q=P.(rightKey); end

% Treat an existing pair with no actual correlation samples as unavailable.
if ~isempty(L) && (~isfield(L,'lagsSec') || ~isfield(L,'xcVals') || isempty(L.lagsSec) || isempty(L.xcVals))
    L=[];
end
if ~isempty(Q) && (~isfield(Q,'lagsSec') || ~isfield(Q,'xcVals') || isempty(Q.lagsSec) || isempty(Q.xcVals))
    Q=[];
end

if isempty(L) && isempty(Q)
    out=struct('sig1Type',sig1,'sig2Type',sig2,'displayName',[sig1 ' vs ' sig2], ...
        'lagsSec',[],'xcVals',[],'sem',[],'nSegments',0);
elseif isempty(L)
    out=Q;
elseif isempty(Q)
    out=L;
else
    out=Q;
    if numel(L.lagsSec)==numel(Q.lagsSec) && all(abs(L.lagsSec(:)-Q.lagsSec(:))<1e-9)
        out.lagsSec=Q.lagsSec;
        out.xcVals=mean([L.xcVals(:)';Q.xcVals(:)'],1,'omitnan');
        if isfield(L,'sem') && isfield(Q,'sem') && ~isempty(L.sem) && ~isempty(Q.sem)
            out.sem=mean([L.sem(:)';Q.sem(:)'],1,'omitnan');
        end
    end
end
out.sig1Type=sig1;
out.sig2Type=sig2;
out.displayName=[sig1 ' vs ' sig2];
end

function [useL,useR]=selectedSidesXC(id,sel)
useL=true; useR=true;
if ~isempty(sel) && isfield(sel,id)
    s=upper(string(sel.(id)));
    useL=s=="LH"||s=="BOTH"; useR=s=="RH"||s=="BOTH";
end
end

function pairDefs = get_pair_definitions_plot()
pairDefs = struct([]);

pairDefs(1).key = 'NE_vs_CBV';
pairDefs(1).displayName = 'NE vs CBV';

pairDefs(2).key = 'ACh_vs_CBV';
pairDefs(2).displayName = 'ACh vs CBV';

pairDefs(3).key = 'Pupil_vs_CBV';
pairDefs(3).displayName = 'Pupil vs CBV';

pairDefs(4).key = 'NE_vs_Pupil';
pairDefs(4).displayName = 'NE vs Pupil';

pairDefs(5).key = 'ACh_vs_Pupil';
pairDefs(5).displayName = 'ACh vs Pupil';
end

function name = get_pair_display_name(pairKey, useCaMKIIa, combineValidHemispheres)
if nargin < 3
    combineValidHemispheres = false;
end
if nargin < 2
    useCaMKIIa = false;
end

if useCaMKIIa
    if logical(combineValidHemispheres)
        NElabel  = 'CaMKIIa';
        AChlabel = 'CaMKIIa';
    else
        NElabel  = 'CaMKIIa RH';
        AChlabel = 'CaMKIIa LH';
    end
else
    NElabel  = 'NE';
    AChlabel = 'ACh';
end

switch pairKey
    case 'NE_vs_CBV'
        name = [NElabel ' vs CBV'];
    case 'ACh_vs_CBV'
        name = [AChlabel ' vs CBV'];
    case 'Pupil_vs_CBV'
        name = 'Pupil vs CBV';
    case 'NE_vs_Pupil'
        name = [NElabel ' vs Pupil'];
    case 'ACh_vs_Pupil'
        name = [AChlabel ' vs Pupil'];
    otherwise
        name = pairKey;
end
end

function pairList = normalize_pair_list(pairList)

if isempty(pairList)
    pairList = {};
    return
end

if ischar(pairList) || isstring(pairList)
    pairList = cellstr(string(pairList));
elseif iscell(pairList)
    pairList = cellfun(@char, pairList, 'UniformOutput', false);
else
    error('Pair list must be a char, string, string array, or cell array.');
end

pairList = pairList(:)';

end

function lims = expand_limits(limsIn, frac)
if nargin < 2
    frac = 0.08;
end
if isempty(limsIn) || any(~isfinite(limsIn))
    lims = [-1 1];
    return
end
lo = limsIn(1);
hi = limsIn(2);
if lo == hi
    pad = max(1e-6, abs(lo)*0.1);
else
    pad = (hi - lo)*frac;
end
lims = [lo - pad, hi + pad];
end

function [peakCorr, peakLag] = extract_peak_metrics( ...
    lagsSec, xcVals, pairKey, doSmooth, smoothWindowSec, ...
    maxLagSearchSec, peakSearchMode, cbvPeakWindowSec, pupilPeakWindowSec)

peakCorr = NaN;
peakLag  = NaN;

if nargin < 4 || isempty(doSmooth)
    doSmooth = true;
end
if nargin < 5 || isempty(smoothWindowSec)
    smoothWindowSec = 1.0;
end
if nargin < 6 || isempty(maxLagSearchSec)
    maxLagSearchSec = 5;
end
if nargin < 7 || isempty(peakSearchMode)
    peakSearchMode = 'pairSpecific';
end
if nargin < 8 || isempty(cbvPeakWindowSec)
    cbvPeakWindowSec = [-5 0];
end
if nargin < 9 || isempty(pupilPeakWindowSec)
    pupilPeakWindowSec = [-5 5];
end

if isempty(lagsSec) || isempty(xcVals)
    return
end

lagsSec = lagsSec(:);
xcVals  = xcVals(:);

% ---------------- choose search window + peak rule ----------------
switch lower(char(peakSearchMode))

    case 'pairspecific'
        if contains(pairKey, '_vs_CBV')
            searchWin = cbvPeakWindowSec;
            peakRule  = 'min';      % CBV correlations: negative peak only
        else
            searchWin = pupilPeakWindowSec;
            peakRule  = 'abs';      % pupil correlations: strongest relation
        end

    case 'negativecbv'
        if contains(pairKey, '_vs_CBV')
            searchWin = cbvPeakWindowSec;
            peakRule  = 'min';
        else
            searchWin = [-maxLagSearchSec maxLagSearchSec];
            peakRule  = 'abs';
        end

    case 'absolute'
        searchWin = [-maxLagSearchSec maxLagSearchSec];
        peakRule  = 'abs';

    case 'negative'
        searchWin = [-maxLagSearchSec maxLagSearchSec];
        peakRule  = 'min';

    case 'positive'
        searchWin = [-maxLagSearchSec maxLagSearchSec];
        peakRule  = 'max';

    otherwise
        error('Unknown peakSearchMode: %s', peakSearchMode);
end

valid = isfinite(lagsSec) & isfinite(xcVals) & ...
        lagsSec >= searchWin(1) & lagsSec <= searchWin(2);

if ~any(valid)
    return
end

lagsUse = lagsSec(valid);
xcRaw   = xcVals(valid);

xcForPeak = xcRaw;

% ---------------- no smoothing ----------------
% Peak detection uses the raw cross-correlation curve.
xcForPeak = xcRaw;

% ---------------- detect peak ----------------
switch lower(peakRule)

    case 'min'
        targetVal = min(xcForPeak, [], 'omitnan');
        idxAll = find(xcForPeak == targetVal);

    case 'max'
        targetVal = max(xcForPeak, [], 'omitnan');
        idxAll = find(xcForPeak == targetVal);

    case 'abs'
        absVals = abs(xcForPeak);
        targetVal = max(absVals, [], 'omitnan');
        idxAll = find(absVals == targetVal);

    otherwise
        error('Unknown peakRule: %s', peakRule);
end

% If tie, choose closest to zero lag
if numel(idxAll) > 1
    [~, kk] = min(abs(lagsUse(idxAll)));
    idx = idxAll(kk);
else
    idx = idxAll;
end

% Report raw correlation value at smoothed-detected lag
peakCorr = xcRaw(idx);
peakLag  = lagsUse(idx);
end

function out = compare_pairs_within_each_state(T, stateNames, pairList, metricName)
out = struct();

for ss = 1:numel(stateNames)
    stateName = stateNames{ss};

    % ------------------------------------------------------------
    % If only one pair is selected, there are no pair-vs-pair
    % comparisons to run. Return an empty table and continue.
    % This prevents nchoosek(...,2) from failing.
    % ------------------------------------------------------------
    if numel(pairList) < 2
        stateTable = cell2table(cell(0,11), 'VariableNames', ...
            {'State','Pair1','Pair2','N','Mean1','Mean2','MeanDiff_1minus2','tStat','df','pRaw','MatchedMice'});
        stateTable.pFDR = nan(0,1);
        out.(stateName) = stateTable;
        continue
    end

    pairCombs = nchoosek(1:numel(pairList), 2);

    rows = {};
    rawP = nan(size(pairCombs,1),1);

    for cc = 1:size(pairCombs,1)
        p1 = pairList{pairCombs(cc,1)};
        p2 = pairList{pairCombs(cc,2)};

        [x1, x2, miceUsed] = get_paired_values_same_state(T, stateName, p1, p2, metricName);

        if numel(x1) >= 2
            [~, p, ~, stats] = ttest(x1, x2);
            mean1 = mean(x1, 'omitnan');
            mean2 = mean(x2, 'omitnan');
            delta = x1 - x2;
            rows(end+1,:) = {stateName, p1, p2, numel(x1), mean1, mean2, mean(delta,'omitnan'), ...
                             stats.tstat, stats.df, p, strjoin(miceUsed, ', ')}; %#ok<AGROW>
            rawP(cc) = p;
        else
            rows(end+1,:) = {stateName, p1, p2, numel(x1), nan, nan, nan, nan, nan, nan, ''}; %#ok<AGROW>
        end
    end

    q = bh_fdr(rawP);

    stateTable = cell2table(rows, 'VariableNames', ...
        {'State','Pair1','Pair2','N','Mean1','Mean2','MeanDiff_1minus2','tStat','df','pRaw','MatchedMice'});
    stateTable.pFDR = q;

    out.(stateName) = stateTable;
end
end

function out = compare_states_within_each_pair(T, stateNames, pairList, metricName)
out = struct();

for pp = 1:numel(pairList)
    pairName = pairList{pp};
    stateCombs = nchoosek(1:numel(stateNames), 2);

    rows = {};
    rawP = nan(size(stateCombs,1),1);

    for cc = 1:size(stateCombs,1)
        s1 = stateNames{stateCombs(cc,1)};
        s2 = stateNames{stateCombs(cc,2)};

        [x1, x2, miceUsed] = get_paired_values_same_pair(T, pairName, s1, s2, metricName);

        if numel(x1) >= 2
            [~, p, ~, stats] = ttest(x1, x2);
            mean1 = mean(x1, 'omitnan');
            mean2 = mean(x2, 'omitnan');
            delta = x1 - x2;
            rows(end+1,:) = {pairName, s1, s2, numel(x1), mean1, mean2, mean(delta,'omitnan'), ...
                             stats.tstat, stats.df, p, strjoin(miceUsed, ', ')}; %#ok<AGROW>
            rawP(cc) = p;
        else
            rows(end+1,:) = {pairName, s1, s2, numel(x1), nan, nan, nan, nan, nan, nan, ''}; %#ok<AGROW>
        end
    end

    q = bh_fdr(rawP);

    pairTable = cell2table(rows, 'VariableNames', ...
        {'Pair','State1','State2','N','Mean1','Mean2','MeanDiff_1minus2','tStat','df','pRaw','MatchedMice'});
    pairTable.pFDR = q;

    validField = matlab.lang.makeValidName(pairName);
    out.(validField) = pairTable;
end
end

function [x1, x2, miceUsed] = get_paired_values_same_state(T, stateName, pair1, pair2, metricName)
idx1 = strcmp(T.State, stateName) & strcmp(T.Pair, pair1);
idx2 = strcmp(T.State, stateName) & strcmp(T.Pair, pair2);

A = T(idx1, {'Mouse', metricName});
B = T(idx2, {'Mouse', metricName});

[commonMice, ia, ib] = intersect(A.Mouse, B.Mouse, 'stable');
x1 = A.(metricName)(ia);
x2 = B.(metricName)(ib);

valid = isfinite(x1) & isfinite(x2);
x1 = x1(valid);
x2 = x2(valid);
miceUsed = commonMice(valid);
end

function [x1, x2, miceUsed] = get_paired_values_same_pair(T, pairName, state1, state2, metricName)
idx1 = strcmp(T.Pair, pairName) & strcmp(T.State, state1);
idx2 = strcmp(T.Pair, pairName) & strcmp(T.State, state2);

A = T(idx1, {'Mouse', metricName});
B = T(idx2, {'Mouse', metricName});

[commonMice, ia, ib] = intersect(A.Mouse, B.Mouse, 'stable');
x1 = A.(metricName)(ia);
x2 = B.(metricName)(ib);

valid = isfinite(x1) & isfinite(x2);
x1 = x1(valid);
x2 = x2(valid);
miceUsed = commonMice(valid);
end

function q = bh_fdr(p)
q = nan(size(p));
valid = find(isfinite(p));
if isempty(valid)
    return
end

pv = p(valid);
[ps, order] = sort(pv(:));
m = numel(ps);

qs = ps .* m ./ (1:m)';
qs = flipud(cummin(flipud(qs)));
qs(qs > 1) = 1;

tmp = nan(size(ps));
tmp(order) = qs;
q(valid) = tmp;
end

function figH = plot_grouped_bar_with_dots(T, stateNames, pairList, metricName, pairColor, figTitleStr, ylabStr, opt, statsVsZero, stateColor)

% ============================================================
% Split-state stats bar plot with:
%   - shared y-limits across the two split subplots for this metric figure
%   - adaptive coloring:
%       * one pair  = bars/dots colored by stateColor, matching xcorr traces
%       * >1 pairs  = bars/dots colored by pairColor
%   - optional black significance stars for one-sample tests vs zero
% ============================================================

if nargin < 9 || isempty(statsVsZero)
    statsVsZero = struct();
end

if nargin < 10 || isempty(stateColor)
    stateColor = struct();
end

sharedBarYLim = compute_shared_bar_ylim(T, stateNames, pairList, metricName, opt);

if isfield(opt,'splitStatsBars') && logical(opt.splitStatsBars)

    shortStates = normalize_state_list(opt.statsBarShortStates);
    longStates  = normalize_state_list(opt.statsBarLongStates);

    % Keep only states that exist in stateNames and preserve requested order
    shortStates = intersect(shortStates, stateNames, 'stable');
    longStates  = intersect(longStates,  stateNames, 'stable');

    % Wider figure for cleaner subplot spacing
    figH = figure('Color','w', ...
    'Name',figTitleStr, ...
    'NumberTitle','off', ...
    'Units','inches', ...
    'Position',[1 1 7.5 9.5]);
    
    tlo = tiledlayout(figH,2,1, ...
        'Padding','loose', ...
        'TileSpacing','loose');
    
    % Short sleep states
    ax1 = nexttile(tlo,1);
    plot_one_grouped_bar_axis(ax1,T,shortStates,pairList,metricName,pairColor, ...
        'Rest / NREM / REM',ylabStr,opt,statsVsZero,sharedBarYLim,stateColor);
    
    % Wake/sleep overview
    ax2 = nexttile(tlo,2);
    set(ax2,'Tag','RightStatsPanel');
    plot_one_grouped_bar_axis(ax2,T,longStates,pairList,metricName,pairColor, ...
        'Alert / Asleep / All / Stim',ylabStr,opt,statsVsZero,sharedBarYLim,stateColor);
    
    % One overall figure title
    title(tlo,figTitleStr, ...
        'FontName',opt.fontName, ...
        'FontSize',16, ...
        'FontWeight','normal', ...
        'Interpreter','none');

    % ============================================================
    % ONE SHARED LEGEND BELOW BOTH STATISTICS PANELS
    % ============================================================
    if numel(pairList) > 1
    
        % Retrieve the original bar handles from the left panel
        barHandles = getappdata(ax1, 'StatsBarHandles');
    
        % Generate correct signal names
        legNames = cellfun(@(x) ...
            get_pair_display_name(x, ...
            opt.useCaMKIIaLabels, opt.combineValidHemispheres), ...
            pairList, 'UniformOutput', false);
    
        % One legend using bar handles only
        lgd = legend(ax1, barHandles, legNames, ...
            'Orientation', 'horizontal', ...
            'Box', 'off', ...
            'FontName', opt.fontName, ...
            'FontSize', 11, ...
            'Interpreter', 'none');
    
        % Place legend in a dedicated bottom tile
        lgd.Layout.Tile = 'south';
    
    end



else

    figH = figure('Color', 'w', ...
        'Name', figTitleStr, ...
        'NumberTitle', 'off', ...
        'Units', 'inches', ...
        'Position', [1 1 7.5 9.5]);

    ax = axes(figH);

    plot_one_grouped_bar_axis(ax, T, stateNames, pairList, ...
        metricName, pairColor, figTitleStr, ylabStr, ...
        opt, statsVsZero, sharedBarYLim, stateColor);

    % Legend outside plot area for non-split mode
    if numel(pairList) > 1

        barHandles = getappdata(ax, 'StatsBarHandles');

        legNames = cellfun(@(x) ...
            get_pair_display_name(x, ...
            opt.useCaMKIIaLabels, ...
            opt.combineValidHemispheres), ...
            pairList, 'UniformOutput', false);

        legend(ax, barHandles, legNames, ...
            'Location', 'southoutside', ...
            'Orientation', 'horizontal', ...
            'Box', 'off', ...
            'FontName', opt.fontName, ...
            'FontSize', 11, ...
            'Interpreter', 'none');
    end

end


end

function plot_one_grouped_bar_axis(ax, T, stateNames, pairList, metricName, pairColor, figTitleStr, ylabStr, opt, statsVsZero, fixedYLim, stateColor)

if nargin < 10 || isempty(statsVsZero)
    statsVsZero = struct();
end
if nargin < 11 || isempty(fixedYLim)
    fixedYLim = [];
end
if nargin < 12 || isempty(stateColor)
    stateColor = struct();
end

axes(ax);
cla(ax);
hold(ax, 'on');
box(ax, 'off');

set(ax, 'TickDir', 'out', 'LineWidth', 1.2, ...
    'FontName', opt.fontName, 'FontSize', opt.fontSize);

nStates = numel(stateNames);
nPairs  = numel(pairList);

if nStates == 0 || nPairs == 0
    axis(ax, 'off');
    title(ax, [figTitleStr ' (no data)'], ...
        'FontName', opt.fontName, 'FontSize', opt.fontSize, ...
        'Interpreter', 'none');
    return
end

meanMat = nan(nStates, nPairs);
semMat  = nan(nStates, nPairs);
allVals = cell(nStates, nPairs);
allMice = cell(nStates, nPairs);

for ss = 1:nStates
    for pp = 1:nPairs

        idx = strcmp(T.State, stateNames{ss}) & strcmp(T.Pair, pairList{pp});

        vals0 = T.(metricName)(idx);
        mice0 = T.Mouse(idx);

        good = isfinite(vals0);
        vals = vals0(good);
        mice = mice0(good);

        allVals{ss,pp} = vals;
        allMice{ss,pp} = mice;

        if ~isempty(vals)
            meanMat(ss,pp) = mean(vals, 'omitnan');

            if numel(vals) > 1
                semMat(ss,pp) = std(vals, 0, 'omitnan') / sqrt(numel(vals));
            else
                semMat(ss,pp) = nan;
            end
        end
    end
end

bh = bar(ax, meanMat, 'grouped', 'LineWidth', 1.0);

% ============================================================
% BAR COLORS
%   - one pair: color bars by state, matching xcorr traces
%   - multiple pairs: color bars by pair
% ============================================================
if nPairs == 1
    bh(1).FaceColor = 'flat';
    bh(1).FaceAlpha = opt.barFaceAlpha;

    for ss = 1:nStates
        if isfield(stateColor, stateNames{ss})
            bh(1).CData(ss,:) = stateColor.(stateNames{ss});
        else
            bh(1).CData(ss,:) = [0.5 0.5 0.5];
        end
    end
else
    for pp = 1:nPairs
        bh(pp).FaceColor = pairColor.(pairList{pp});
        bh(pp).FaceAlpha = opt.barFaceAlpha;
    end
end

% Error bars
for pp = 1:nPairs
    xBar = bh(pp).XEndPoints;
    errorbar(ax, xBar, meanMat(:,pp), semMat(:,pp), ...
        'k', 'LineStyle', 'none', 'LineWidth', 1.2, 'CapSize', 10);
end

% ============================================================
% ANIMAL DOT COLORS
%   - one pair: color dots by state, matching xcorr traces
%   - multiple pairs: color dots by pair
% ============================================================
for pp = 1:nPairs
    xBar = bh(pp).XEndPoints;

    for ss = 1:nStates
        vals = allVals{ss,pp};
        if isempty(vals)
            continue
        end

        xj = xBar(ss) + (rand(size(vals)) - 0.5) * 2 * opt.dotJitter;

        if nPairs == 1
            if isfield(stateColor, stateNames{ss})
                dotColor = stateColor.(stateNames{ss});
            else
                dotColor = [0.5 0.5 0.5];
            end
        else
            dotColor = pairColor.(pairList{pp});
        end

        scatter(ax, xj, vals, 36, ...
            'MarkerFaceColor', dotColor, ...
            'MarkerEdgeColor', 'k', ...
            'MarkerFaceAlpha', 0.65, ...
            'MarkerEdgeAlpha', 0.65, ...
            'LineWidth', 0.5);
    end
end

% X-axis formatting
ax.XTick = 1:nStates;
ax.XTickLabel = stateNames;

% Keep horizontal labels but reduce their font size
ax.XAxis.FontSize = 11;
xtickangle(ax, 0);

% Provide horizontal margins around the first and last bars
xlim(ax, [0.4, nStates + 0.6]);

% Display ylabel only on the left panel
if ~logical(opt.splitStatsBars) || ...
        ~strcmp(get(ax,'Tag'),'RightStatsPanel')
    ylabel(ax,ylabStr, ...
        'FontName',opt.fontName, ...
        'FontSize',14);
else
    ylabel(ax,'');
end

title(ax, figTitleStr, ...
    'FontName', opt.fontName, 'FontSize', opt.fontSize, ...
    'Interpreter', 'none');

axis(ax, 'square');
box(ax,'off');
% ============================================================
% LEGEND HANDLES
% Save bar handles for one shared legend outside the axes.
% ============================================================
setappdata(ax, 'StatsBarHandles', bh);

% Never display legends inside data subplots
legend(ax, 'off');

% ============================================================
% Y LIMITS
% Shared across split subplots if fixedYLim is provided.
% ============================================================
if ~isempty(fixedYLim)
    ylim(ax, fixedYLim);
else
    yAll = [];

    for pp = 1:nPairs
        yAll = [yAll; meanMat(:,pp) + semMat(:,pp)]; %#ok<AGROW>
        yAll = [yAll; meanMat(:,pp) - semMat(:,pp)]; %#ok<AGROW>
    end

    % Include dots too
    for ss = 1:nStates
        for pp = 1:nPairs
            yAll = [yAll; allVals{ss,pp}(:)]; %#ok<AGROW>
        end
    end

    yAll = yAll(isfinite(yAll));

    if ~isempty(yAll)
        ylim(ax, expand_limits([min(yAll), max(yAll)], 0.12));
    end
end

% ============================================================
% SIGNIFICANCE STARS
% One-sample stats against zero.
% Stars are black and placed above individual bars.
% ============================================================
if isfield(opt,'showStatsStars') && logical(opt.showStatsStars)
    add_sig_stars_vs_zero(ax, bh, stateNames, pairList, statsVsZero, opt, allVals, meanMat, semMat);
end

end

function stateList = normalize_state_list(stateList)

if isempty(stateList)
    stateList = {};
    return
end

if ischar(stateList) || isstring(stateList)
    stateList = cellstr(string(stateList));
elseif iscell(stateList)
    stateList = cellfun(@char, stateList, 'UniformOutput', false);
else
    error('State list must be a char, string, string array, or cell array.');
end

stateList = stateList(:)';

end

function sharedYLims = compute_shared_trace_ylims(PopulationSummary, activeGroups, pairList, opt)

mode = lower(string(opt.traceYLimMode));
sharedYLims = struct();

if mode == "none"
    return
end

allValsGlobal = [];

for pp = 1:numel(pairList)
    pairKey = pairList{pp};
    valsThisPair = [];

    for gg = 1:numel(activeGroups)
        theseStates = activeGroups(gg).states;

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};

            if ~isfield(PopulationSummary, stateName)
                continue
            end
            if ~isfield(PopulationSummary.(stateName), pairKey)
                continue
            end

            S = PopulationSummary.(stateName).(pairKey);

            if isempty(S.mean)
                continue
            end

            y = S.mean(:);

            if isfield(opt,'showError') && logical(opt.showError)
                switch lower(char(opt.errorType))
                    case 'sem'
                        e = S.sem(:);
                    otherwise
                        e = S.ci95(:);
                end

                if ~isempty(e) && any(isfinite(e))
                    valsThisPair = [valsThisPair; y - e; y + e]; %#ok<AGROW>
                else
                    valsThisPair = [valsThisPair; y]; %#ok<AGROW>
                end
            else
                valsThisPair = [valsThisPair; y]; %#ok<AGROW>
            end
        end
    end

    valsThisPair = valsThisPair(isfinite(valsThisPair));

    if ~isempty(valsThisPair)
        valsThisPair = [valsThisPair; 0]; %#ok<AGROW>
        yl = expand_limits([min(valsThisPair), max(valsThisPair)], 0.08);

        if mode == "perpair"
            sharedYLims.perPair.(matlab.lang.makeValidName(pairKey)) = yl;
        end

        allValsGlobal = [allValsGlobal; valsThisPair]; %#ok<AGROW>
    end
end

allValsGlobal = allValsGlobal(isfinite(allValsGlobal));

if mode == "global" && ~isempty(allValsGlobal)
    allValsGlobal = [allValsGlobal; 0]; %#ok<AGROW>
    sharedYLims.global = expand_limits([min(allValsGlobal), max(allValsGlobal)], 0.08);
end

end

function yl = get_shared_trace_ylim(sharedYLims, pairKey)

yl = [];

if isempty(sharedYLims) || ~isstruct(sharedYLims)
    return
end

if isfield(sharedYLims, 'global')
    yl = sharedYLims.global;
    return
end

key = matlab.lang.makeValidName(pairKey);

if isfield(sharedYLims, 'perPair') && isfield(sharedYLims.perPair, key)
    yl = sharedYLims.perPair.(key);
end

end

function sharedYLim = compute_shared_bar_ylim(T, stateNames, pairList, metricName, opt)

mode = lower(string(opt.statsBarYLimMode));
sharedYLim = [];

if mode == "none"
    return
end

yAll = [];

for ss = 1:numel(stateNames)
    for pp = 1:numel(pairList)

        idx = strcmp(T.State, stateNames{ss}) & strcmp(T.Pair, pairList{pp});
        vals = T.(metricName)(idx);
        vals = vals(isfinite(vals));

        if isempty(vals)
            continue
        end

        m = mean(vals, 'omitnan');

        if numel(vals) > 1
            sem = std(vals, 0, 'omitnan') / sqrt(numel(vals));
        else
            sem = 0;
        end

        yAll = [yAll; vals(:); m + sem; m - sem]; %#ok<AGROW>
    end
end

yAll = yAll(isfinite(yAll));

if ~isempty(yAll)

    % Include all individual points and SEM
    yMin = min([yAll; 0]);
    yMax = max([yAll; 0]);

    dataRange = yMax - yMin;

    if dataRange <= 0
        dataRange = max(abs(yMax), 1);
    end

    % Space below data and reserved area above data
    lowerPad = 0.08 * dataRange;
    upperPad = 0.30 * dataRange;

    sharedYLim = [ ...
        yMin - lowerPad, ...
        yMax + upperPad];

end

end

function add_sig_stars_vs_zero(ax, bh, stateNames, pairList, statsVsZero, opt, allVals, meanMat, semMat)

% ============================================================
% Add black significance stars above individual bars.
% Stats are one-sample tests against zero for each State x Pair.
% ============================================================

if isempty(statsVsZero)
    return
end

yl = ylim(ax);
yr = yl(2) - yl(1);
if yr <= 0 || ~isfinite(yr)
    return
end

alpha = 0.05;
if isfield(opt,'statsStarAlpha') && ~isempty(opt.statsStarAlpha)
    alpha = opt.statsStarAlpha;
end

starFontSize = 12;
if isfield(opt,'statsStarFontSize') && ~isempty(opt.statsStarFontSize)
    starFontSize = opt.statsStarFontSize;
end

useFDR = true;
if isfield(opt,'statsStarUseFDR') && ~isempty(opt.statsStarUseFDR)
    useFDR = logical(opt.statsStarUseFDR);
end

% Use one shared star height per axes, based on all plotted points.
% Handle positive/negative values and bars with SEM.
allPoints = [];
for a = 1:numel(allVals)
    v = allVals{a};
    if isnumeric(v), allPoints = [allPoints;v(isfinite(v))]; end %#ok<AGROW>
end
barTops = meanMat(:) + abs(semMat(:));
barTops = barTops(isfinite(barTops));
allPoints = [allPoints;barTops];
if isempty(allPoints), return; end
lowerY = min([yl(1);allPoints]);
dataTop = max([0;allPoints]);
span = max([dataTop - lowerY,abs(dataTop),0.1]);
sharedStarY = dataTop + 0.10 * span;
neededTop = sharedStarY + 0.12 * span;
if yl(2) < neededTop
    ylim(ax,[yl(1),neededTop]);
end

for ss = 1:numel(stateNames)
    stateName = stateNames{ss};

    for pp = 1:numel(pairList)
        pairName = pairList{pp};

        pval = NaN;

        % ------------------------------------------------------------
        % Expected format option 1:
        % statsVsZero is a table with columns:
        % State, Pair, pRaw, pFDR
        % ------------------------------------------------------------
        if istable(statsVsZero)
            if all(ismember({'State','Pair'}, statsVsZero.Properties.VariableNames))
                idx = strcmp(string(statsVsZero.State), string(stateName)) & ...
                      strcmp(string(statsVsZero.Pair),  string(pairName));

                if any(idx)
                    if useFDR && ismember('pFDR', statsVsZero.Properties.VariableNames)
                        pval = statsVsZero.pFDR(find(idx,1,'first'));
                    elseif ismember('pRaw', statsVsZero.Properties.VariableNames)
                        pval = statsVsZero.pRaw(find(idx,1,'first'));
                    elseif ismember('p_raw', statsVsZero.Properties.VariableNames)
                        pval = statsVsZero.p_raw(find(idx,1,'first'));
                    end
                end
            end
        end

        % ------------------------------------------------------------
        % Expected format option 2:
        % statsVsZero.(State) is a table with columns:
        % Pair, pRaw, pFDR
        % ------------------------------------------------------------
        if ~isfinite(pval) && isstruct(statsVsZero) && isfield(statsVsZero, stateName)
            Tstats = statsVsZero.(stateName);

            if istable(Tstats) && height(Tstats) > 0
                if ismember('Pair', Tstats.Properties.VariableNames)
                    idx = strcmp(string(Tstats.Pair), string(pairName));
                else
                    idx = true(height(Tstats),1);
                end

                if any(idx)
                    rr = find(idx,1,'first');

                    if useFDR && ismember('pFDR', Tstats.Properties.VariableNames)
                        pval = Tstats.pFDR(rr);
                    elseif ismember('pRaw', Tstats.Properties.VariableNames)
                        pval = Tstats.pRaw(rr);
                    elseif ismember('p_raw', Tstats.Properties.VariableNames)
                        pval = Tstats.p_raw(rr);
                    elseif ismember('P_FDR', Tstats.Properties.VariableNames) && useFDR
                        pval = Tstats.P_FDR(rr);
                    elseif ismember('P_raw', Tstats.Properties.VariableNames)
                        pval = Tstats.P_raw(rr);
                    end
                end
            elseif isstruct(Tstats) && isfield(Tstats, pairName)
                S = Tstats.(pairName);

                if useFDR && isfield(S,'pFDR')
                    pval = S.pFDR;
                elseif isfield(S,'pRaw')
                    pval = S.pRaw;
                elseif useFDR && isfield(S,'p_fdr')
                    pval = S.p_fdr;
                elseif isfield(S,'p_raw')
                    pval = S.p_raw;
                end
            end
        end

        if ~isfinite(pval) || pval >= alpha
            continue
        end

        stars = p_to_stars(pval);
        if isempty(stars)
            continue
        end


        % All significant stars share a horizontal line in this axis.
        % Reserve enough clearance over ALL animal dots and error bars.
        x = bh(pp).XEndPoints(ss);
        yStar = sharedStarY;
        text(ax,x,yStar,stars, ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle', ...
            'FontName',opt.fontName, ...
            'FontSize',starFontSize, ...
            'FontWeight','bold', ...
            'Color','k', ...
            'Interpreter','none', ...
            'Clipping','on', ...
            'HandleVisibility','off');

    end
end

end

function stars = p_to_stars(p)

if ~isfinite(p)
    stars = '';
elseif p < 0.0005
    stars = '***';
elseif p < 0.005
    stars = '**';
elseif p < 0.05
    stars = '*';
else
    stars = '';
end

end

function statsTable = compare_bars_against_zero(T, stateNames, pairList, metricName, opt)

rows = {};
rawP = [];

for ss = 1:numel(stateNames)
    stateName = stateNames{ss};

    for pp = 1:numel(pairList)
        pairName = pairList{pp};

        idx = strcmp(T.State, stateName) & strcmp(T.Pair, pairName);
        vals = T.(metricName)(idx);
        mice = T.Mouse(idx);

        good = isfinite(vals);
        vals = vals(good);
        mice = mice(good);

        n = numel(vals);

        meanVal = mean(vals, 'omitnan');
        semVal  = std(vals, 0, 'omitnan') / sqrt(max(n,1));

        if n >= 2
            [~, pRaw, ci, stats] = ttest(vals, 0, ...
                'Alpha', get_opt_local(opt, 'statsStarAlpha', 0.05));

            tStat = stats.tstat;
            df    = stats.df;
            ciLow = ci(1);
            ciHi  = ci(2);
        else
            pRaw  = NaN;
            tStat = NaN;
            df    = NaN;
            ciLow = NaN;
            ciHi  = NaN;
        end

        rawP(end+1,1) = pRaw; %#ok<AGROW>

        rows(end+1,:) = { ...
            stateName, ...
            pairName, ...
            metricName, ...
            n, ...
            meanVal, ...
            semVal, ...
            tStat, ...
            df, ...
            pRaw, ...
            NaN, ...
            ciLow, ...
            ciHi, ...
            strjoin(cellstr(string(mice)), ', ')}; %#ok<AGROW>
    end
end

statsTable = cell2table(rows, 'VariableNames', { ...
    'State', ...
    'Pair', ...
    'Metric', ...
    'N', ...
    'Mean', ...
    'SEM', ...
    'tStat', ...
    'df', ...
    'pRaw', ...
    'pFDR', ...
    'ciLow', ...
    'ciHigh', ...
    'Mice'});

% BH-FDR correction across all plotted State x Pair bars
statsTable.pFDR = bh_fdr(rawP);

alpha = get_opt_local(opt, 'statsStarAlpha', 0.05);
statsTable.sigRaw = statsTable.pRaw < alpha;
statsTable.sigFDR = statsTable.pFDR < alpha;

fprintf('\nOne-sample t-tests against zero for %s\n', metricName);
disp(statsTable);

end

function val = get_opt_local(opt, fieldName, defaultVal)

if isstruct(opt) && isfield(opt, fieldName) && ~isempty(opt.(fieldName))
    val = opt.(fieldName);
else
    val = defaultVal;
end

end
