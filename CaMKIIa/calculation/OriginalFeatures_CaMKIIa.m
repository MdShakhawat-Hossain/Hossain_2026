function OriginalFeatures_CaMKIIa(rootFolder, saveFigs, delim, AnalysisResults, FP_animalIDs, featureName, showMouseScatter, varargin)
% Fig_EventFeatures_Bars
%
% Plots bar summaries of per-event (or per-sleep-episode) features stored in:
%   AnalysisResults.(mouse).EventFeatures.(EventName).(BaselineMode).<signals>.<feature>
%
% Where BaselineMode is typically:
%   - 'EventBL'  (event-triggered baseline)
%   - 'BoutBL'   (bout baseline; e.g., pre-NREM awake baseline for sleep bout, and resting baseline for events)
%   - 'RawFeats' (if you saved raw/no baseline features)
%
% Supports optional plotting of "Combined" hemispheres (if your analysis code produced them):
%   - EF.GFP.Combined.<feature>
%   - EF.CBV.Combined.<feature>
%
% ----------------------- Inputs -----------------------
% rootFolder, saveFigs, delim, AnalysisResults, FP_animalIDs
% featureName        : 'peak'|'p2p'|'mean'|'median'|'std'  (default 'peak')
% showMouseScatter   : true/false (default false)  (one dot per mouse per event)
%
% ----------------------- Optional name/value pairs -----------------------
% 'baselineMode'         : 'BoutBL' (default) | 'EventBL' | 'RawFeats'
% 'plotGFPMode'          : 'both' (default) | 'combined' | 'ne' | 'ach'
% 'plotCBVMode'          : 'both' (default) | 'combined' | 'ne' | 'ach'
% 'eventsOrder'          : cellstr order of events to try (default shown below)
% 'useOptoStim'          : true/false (default true) include OptoStim if present
% 'groups'               : struct of signal-specific animal groups
%
% NEW:
% 'makeStimNormalizedCopy' : true/false (default true)
% 'stimNormUseAbs'         : true/false (default false)
%
% Stim-normalized version:
%   each mouse is normalized by that mouse's own Stim response
%   for the same signal/field (e.g. GFP_P_NE normalized by that mouse's Stim GFP_P_NE mean)

% ---------------- Defaults ----------------
if nargin < 6 || isempty(featureName), featureName = 'peak'; end
if nargin < 7 || isempty(showMouseScatter), showMouseScatter = false; end

p = inputParser;
p.addParameter('baselineMode','BoutBL',@(x)ischar(x) || isstring(x));
p.addParameter('plotGFPMode','both',@(x)ischar(x) || isstring(x));
p.addParameter('plotCBVMode','both',@(x)ischar(x) || isstring(x));
p.addParameter('useOptoStim',true,@(x)islogical(x) || isnumeric(x));
p.addParameter('eventsOrder',{'Rest','Whisk','Movement','Stim','OptoStim','NREM','REM'},@(x)iscell(x));
p.addParameter('makeStimNormalizedCopy',true,@(x)islogical(x) || isnumeric(x));
p.addParameter('stimNormUseAbs',true,@(x)islogical(x) || isnumeric(x));
p.addParameter('normalizationEvent','Stim',@(x)ischar(x) || isstring(x));
p.addParameter('normMinDenom',1e-6,@(x)isnumeric(x) && isscalar(x));

% grouping
p.addParameter('groups',struct(),@(x)isstruct(x) || isempty(x));
p.addParameter('combineValidHemispheres',false,@(x)islogical(x) || isnumeric(x));
p.addParameter('hemisphereSelection',struct(),@(x)isstruct(x) || isempty(x));

p.parse(varargin{:});

baselineMode           = char(string(p.Results.baselineMode));
plotGFPMode            = lower(string(p.Results.plotGFPMode));
plotCBVMode            = lower(string(p.Results.plotCBVMode));
useOptoStim            = logical(p.Results.useOptoStim);
eventsOrder            = p.Results.eventsOrder;
makeStimNormalizedCopy = logical(p.Results.makeStimNormalizedCopy);
stimNormUseAbs         = logical(p.Results.stimNormUseAbs);
normalizationEvent     = char(string(p.Results.normalizationEvent));
normMinDenom           = p.Results.normMinDenom;

groups = p.Results.groups;
if isempty(groups), groups = struct(); end
combineValidHemispheres = logical(p.Results.combineValidHemispheres);
hemisphereSelection = p.Results.hemisphereSelection;

% Ensure group defaults (empty => include all FP_animalIDs)
defGroups = struct();
defGroups.GFP_NE   = {};
defGroups.GFP_ACh  = {};
defGroups.GFP_Comb = {};
defGroups.CBV_NE   = {};
defGroups.CBV_ACh  = {};
defGroups.CBV_Comb = {};
defGroups.Pupil    = {};
defGroups.OptoStim = {};
groups = applyDefaults(groups, defGroups);
groups = normalizeGroupStruct(groups);

if combineValidHemispheres
    plotGFPMode = "combined";
    plotCBVMode = "combined";
end

% ---------------- Event name aliases ----------------
eventAlias = containers.Map({'Stim'},{'StimContra'});

% filter OptoStim if disabled
if ~useOptoStim
    eventsOrder = eventsOrder(~strcmpi(eventsOrder,'OptoStim'));
end


% colors
evColors = containers.Map( ...
    {'Rest','Whisk','Movement','Stim','OptoStim','NREM','REM'}, ...
    {[0 64 64]/255, [0 166 81]/255, [0.5 0.5 0.5], [1 0 0.8], [0.7 0.2 1], [0 174 239]/255, [254 139 0]/255} );

% ---------------- Font settings ----------------
fontName      = 'Arial';
fontSizeAx    = 11;
fontSizeLab   = 12;
fontSizeTitle = 12;
fontSizeLeg   = 11; %#ok<NASGU>

% ---------------- Collect per-animal values ----------------
rec = struct();
evPresent = false(size(eventsOrder));

for ee = 1:numel(eventsOrder)
    ev = eventsOrder{ee};

    vals = struct();
    vals.GFP_P_NE     = [];
    vals.GFP_P_ACh    = [];
    vals.GFP_Combined = [];
    vals.CBV_P_NE     = [];
    vals.CBV_P_ACh    = [];
    vals.CBV_Combined = [];
    vals.Pupil        = [];

    anyHit = false;

    for a = 1:numel(FP_animalIDs)
        sid = FP_animalIDs{a};

        if ~isfield(AnalysisResults, sid) || ~isfield(AnalysisResults.(sid),'EventFeatures')
            continue
        end

        isOptoEvent = strcmpi(ev,'OptoStim');
        if isOptoEvent
            if ~isInGroup(sid, groups.OptoStim, FP_animalIDs)
                continue
            end
        end

        evKey = ev;
        if isKey(eventAlias, ev)
            evKey = eventAlias(ev);
        end

        if ~isfield(AnalysisResults.(sid).EventFeatures, evKey)
            continue
        end

        EF_event = AnalysisResults.(sid).EventFeatures.(evKey);

        EF = getBaselineNode(EF_event, baselineMode);
        if isempty(EF), continue; end

        allow_GFP_NE   = isInGroup(sid, groups.GFP_NE,   FP_animalIDs);
        allow_GFP_ACh  = isInGroup(sid, groups.GFP_ACh,  FP_animalIDs);
        allow_GFP_Comb = isInGroup(sid, groups.GFP_Comb, FP_animalIDs);
        allow_CBV_NE   = isInGroup(sid, groups.CBV_NE,   FP_animalIDs);
        allow_CBV_ACh  = isInGroup(sid, groups.CBV_ACh,  FP_animalIDs);
        allow_CBV_Comb = isInGroup(sid, groups.CBV_Comb, FP_animalIDs);
        allow_Pupil    = isInGroup(sid, groups.Pupil,    FP_animalIDs);

        if combineValidHemispheres
            [useLeft,useRight] = getValidSidesForAnimal(sid,hemisphereSelection, ...
                allow_GFP_ACh || allow_CBV_ACh, allow_GFP_NE || allow_CBV_NE);

            gfpLH = getFieldSafe(EF,'GFP','P_ACh',featureName);
            gfpRH = getFieldSafe(EF,'GFP','P_NE', featureName);
            cbvLH = getFieldSafe(EF,'CBV','P_ACh',featureName);
            cbvRH = getFieldSafe(EF,'CBV','P_NE', featureName);

            gfpCombined = combineFeatureVectorsBySide(gfpLH,gfpRH,useLeft,useRight);
            cbvCombined = combineFeatureVectorsBySide(cbvLH,cbvRH,useLeft,useRight);

            [vals.GFP_Combined, anyHit] = appendFeat(vals.GFP_Combined,sid,gfpCombined,ev,anyHit);
            [vals.CBV_Combined, anyHit] = appendFeat(vals.CBV_Combined,sid,cbvCombined,ev,anyHit);
        else
            % A saved Combined channel can contain an excluded hemisphere.
            % Keep the original combination only when both sides are selected.
            for signal = {'GFP','CBV'}
                key = signal{1};
                left = isInGroup(sid,groups.([key '_ACh']),FP_animalIDs);
                right = isInGroup(sid,groups.([key '_NE']),FP_animalIDs);
                if isfield(EF,key) && xor(left,right)
                    channel='P_ACh'; if right, channel='P_NE'; end
                    if isfield(EF.(key),channel), EF.(key).Combined=EF.(key).(channel);
                    else, EF.(key).Combined=struct(); end
                elseif isfield(EF,key) && ~left && ~right
                    EF.(key).Combined=struct();
                end
            end

            % --- GFP ---
            if allow_GFP_NE
                [vals.GFP_P_NE,  anyHit] = appendFeat(vals.GFP_P_NE,  sid, getFieldSafe(EF,'GFP','P_NE', featureName), ev, anyHit);
            end
            if allow_GFP_ACh
                [vals.GFP_P_ACh, anyHit] = appendFeat(vals.GFP_P_ACh, sid, getFieldSafe(EF,'GFP','P_ACh',featureName), ev, anyHit);
            end
            if allow_GFP_Comb
                [vals.GFP_Combined, anyHit] = appendFeat(vals.GFP_Combined, sid, getFieldSafe(EF,'GFP','Combined',featureName), ev, anyHit);
            end

            % --- CBV ---
            if allow_CBV_NE
                [vals.CBV_P_NE,  anyHit] = appendFeat(vals.CBV_P_NE,  sid, getFieldSafe(EF,'CBV','P_NE', featureName), ev, anyHit);
            end
            if allow_CBV_ACh
                [vals.CBV_P_ACh, anyHit] = appendFeat(vals.CBV_P_ACh, sid, getFieldSafe(EF,'CBV','P_ACh',featureName), ev, anyHit);
            end
            if allow_CBV_Comb
                [vals.CBV_Combined, anyHit] = appendFeat(vals.CBV_Combined, sid, getFieldSafe(EF,'CBV','Combined',featureName), ev, anyHit);
            end
        end

        % --- Pupil ---
        if allow_Pupil
            [vals.Pupil, anyHit] = appendFeat(vals.Pupil, sid, getLeafSafe(EF,'Pupil',featureName), ev, anyHit);
        end
    end

    if anyHit
        rec.(ev) = vals;
        evPresent(ee) = true;
    end
end

plotEvents = eventsOrder(evPresent);

if isempty(plotEvents)
    warning('No events found for plotting (baselineMode=%s).', baselineMode);
    return
end

% ============================================================
% ORIGINAL FIGURE
% ============================================================
summaryFigure = figure('Name',['Event features: ' featureName ' (' baselineMode ')'], ...
    'Color','w','Position',[100 100 1150 800]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact')

ax = nexttile; hold(ax,'on');
set(ax,'FontName',fontName,'FontSize',fontSizeAx)
[tile1Field, tile1Title] = pickGFPField(plotGFPMode, 1);
plot_bar_mouse(rec, plotEvents, tile1Field, evColors, showMouseScatter);
title([tile1Title], ...
    'FontName',fontName,'FontSize',fontSizeTitle);
ylabel('\DeltaF/F(%)','FontName',fontName,'FontSize',fontSizeLab);
axis square; box off

ax = nexttile; hold(ax,'on');
set(ax,'FontName',fontName,'FontSize',fontSizeAx)
[tile2Field, tile2Title] = pickGFPField(plotGFPMode, 2);
if isempty(tile2Field)
    axis off
    title('','FontName',fontName,'FontSize',fontSizeTitle);
else
    plot_bar_mouse(rec, plotEvents, tile2Field, evColors, showMouseScatter);
    title([tile2Title], ...
        'FontName',fontName,'FontSize',fontSizeTitle);
    ylabel('\DeltaF/F(%)','FontName',fontName,'FontSize',fontSizeLab);
    axis square; box off
end

ax = nexttile; hold(ax,'on');
set(ax,'FontName',fontName,'FontSize',fontSizeAx)
if plotCBVMode == "combined"
    plot_bar_mouse(rec, plotEvents, 'CBV_Combined', evColors, showMouseScatter);
    title(['CBV'], ...
        'FontName',fontName,'FontSize',fontSizeTitle);
    ylabel('\DeltaF/F(%)','FontName',fontName,'FontSize',fontSizeLab);
    axis square; box off
elseif plotCBVMode == "ne"
    plot_bar_mouse(rec, plotEvents, 'CBV_P_NE', evColors, showMouseScatter);
    title(['CBV RH'], ...
        'FontName',fontName,'FontSize',fontSizeTitle);
    ylabel('\DeltaF/F(%)','FontName',fontName,'FontSize',fontSizeLab);
    axis square; box off
elseif plotCBVMode == "ach"
    plot_bar_mouse(rec, plotEvents, 'CBV_P_ACh', evColors, showMouseScatter);
    title(['CBV LH'], ...
        'FontName',fontName,'FontSize',fontSizeTitle);
    ylabel('\DeltaF/F(%)','FontName',fontName,'FontSize',fontSizeLab);
    axis square; box off
else
    plot_cbv_grouped_mouse(rec, plotEvents, evColors, showMouseScatter);
    title(['CBV'], ...
        'FontName',fontName,'FontSize',fontSizeTitle);
    ylabel('\DeltaF/F(%)','FontName',fontName,'FontSize',fontSizeLab);
    axis square; box off
end

ax = nexttile; hold(ax,'on');
set(ax,'FontName',fontName,'FontSize',fontSizeAx)
plot_bar_mouse(rec, plotEvents, 'Pupil', evColors, showMouseScatter);
title(['Pupil'], ...
    'FontName',fontName,'FontSize',fontSizeTitle);
ylabel('\DeltaZ Diameter ','FontName',fontName,'FontSize',fontSizeLab);
axis square; box off

sgtitle(['Event features (per-mouse means): ' featureName ' | ' baselineMode], ...
    'FontName',fontName,'FontSize',fontSizeTitle)

% ---------------- Original paired stats ----------------
alpha = 0.05;

if plotGFPMode == "combined"
    statsOrig.GFP_Combined = run_paired_vs_rest_bh(rec, plotEvents, 'GFP_Combined', alpha);
else
    statsOrig.GFP_P_NE  = run_paired_vs_rest_bh(rec, plotEvents, 'GFP_P_NE', alpha);
    statsOrig.GFP_P_ACh = run_paired_vs_rest_bh(rec, plotEvents, 'GFP_P_ACh', alpha);
end

if plotCBVMode == "combined"
    statsOrig.CBV_Combined = run_paired_vs_rest_bh(rec, plotEvents, 'CBV_Combined', alpha);
elseif plotCBVMode == "ne"
    statsOrig.CBV_P_NE = run_paired_vs_rest_bh(rec, plotEvents, 'CBV_P_NE', alpha);
elseif plotCBVMode == "ach"
    statsOrig.CBV_P_ACh = run_paired_vs_rest_bh(rec, plotEvents, 'CBV_P_ACh', alpha);
else
    statsOrig.CBV_P_NE  = run_paired_vs_rest_bh(rec, plotEvents, 'CBV_P_NE', alpha);
    statsOrig.CBV_P_ACh = run_paired_vs_rest_bh(rec, plotEvents, 'CBV_P_ACh', alpha);
end

statsOrig.Pupil = run_paired_vs_rest_bh(rec, plotEvents, 'Pupil', alpha);

% ============================================================
% STIM-NORMALIZED COPY
% ============================================================
summaryFigureNorm = [];
statsStimNorm = struct();
recStimNorm   = struct();

if makeStimNormalizedCopy && ismember(normalizationEvent, plotEvents)
    recStimNorm = normalize_rec_to_stim(rec, plotEvents, normalizationEvent, stimNormUseAbs, normMinDenom);

    summaryFigureNorm = figure('Name',['Event features: ' featureName ' (' baselineMode ', ' normalizationEvent '-normalized)'], ...
    'Color','w','Position',[100 100 1150 800]);
    tiledlayout(2,2,'Padding','compact','TileSpacing','compact')

    ax = nexttile; hold(ax,'on');
    set(ax,'FontName',fontName,'FontSize',fontSizeAx)
    [tile1Field, tile1Title] = pickGFPField(plotGFPMode, 1);
    plot_bar_mouse(recStimNorm, plotEvents, tile1Field, evColors, showMouseScatter);
    title([tile1Title], ...
        'FontName',fontName,'FontSize',fontSizeTitle);
    ylabel(['Normalized to ' normalizationEvent], ...
        'FontName',fontName,'FontSize',fontSizeLab);
    axis square; box off

    ax = nexttile; hold(ax,'on');
    set(ax,'FontName',fontName,'FontSize',fontSizeAx)
    [tile2Field, tile2Title] = pickGFPField(plotGFPMode, 2);
    if isempty(tile2Field)
        axis off
        title('','FontName',fontName,'FontSize',fontSizeTitle);
    else
        plot_bar_mouse(recStimNorm, plotEvents, tile2Field, evColors, showMouseScatter);
        title([tile2Title], ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        ylabel('Normalized to Stim','FontName',fontName,'FontSize',fontSizeLab);
        axis square; box off
    end

    ax = nexttile; hold(ax,'on');
    set(ax,'FontName',fontName,'FontSize',fontSizeAx)
    if plotCBVMode == "combined"
        plot_bar_mouse(recStimNorm, plotEvents, 'CBV_Combined', evColors, showMouseScatter);
        title(['CBV'], ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        ylabel('Normalized to Stim','FontName',fontName,'FontSize',fontSizeLab);
        axis square; box off
    elseif plotCBVMode == "ne"
        plot_bar_mouse(recStimNorm, plotEvents, 'CBV_P_NE', evColors, showMouseScatter);
        title(['CBV RH'], ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        ylabel('Normalized to Stim','FontName',fontName,'FontSize',fontSizeLab);
        axis square; box off
    elseif plotCBVMode == "ach"
        plot_bar_mouse(recStimNorm, plotEvents, 'CBV_P_ACh', evColors, showMouseScatter);
        title(['CBV LH'], ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        ylabel('Normalized to Stim','FontName',fontName,'FontSize',fontSizeLab);
        axis square; box off
    else
        plot_cbv_grouped_mouse(recStimNorm, plotEvents, evColors, showMouseScatter);
        title(['CBV'], ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        ylabel('Normalized to Stim','FontName',fontName,'FontSize',fontSizeLab);
        axis square; box off
    end

    ax = nexttile; hold(ax,'on');
    set(ax,'FontName',fontName,'FontSize',fontSizeAx)
    plot_bar_mouse(recStimNorm, plotEvents, 'Pupil', evColors, showMouseScatter);
    title(['Pupil'], ...
        'FontName',fontName,'FontSize',fontSizeTitle);
    ylabel('Normalized to Stim','FontName',fontName,'FontSize',fontSizeLab);
    axis square; box off

    sgtitle(['Event features (per-mouse means): ' featureName ' | ' baselineMode ' | normalized to ' normalizationEvent], ...
        'FontName',fontName,'FontSize',fontSizeTitle)

    % ---------------- Normalized paired stats ----------------
    if plotGFPMode == "combined"
        statsStimNorm.GFP_Combined = run_paired_vs_rest_bh(recStimNorm, plotEvents, 'GFP_Combined', alpha);
    else
        statsStimNorm.GFP_P_NE  = run_paired_vs_rest_bh(recStimNorm, plotEvents, 'GFP_P_NE', alpha);
        statsStimNorm.GFP_P_ACh = run_paired_vs_rest_bh(recStimNorm, plotEvents, 'GFP_P_ACh', alpha);
    end

    if plotCBVMode == "combined"
        statsStimNorm.CBV_Combined = run_paired_vs_rest_bh(recStimNorm, plotEvents, 'CBV_Combined', alpha);
    elseif plotCBVMode == "ne"
        statsStimNorm.CBV_P_NE = run_paired_vs_rest_bh(recStimNorm, plotEvents, 'CBV_P_NE', alpha);
    elseif plotCBVMode == "ach"
        statsStimNorm.CBV_P_ACh = run_paired_vs_rest_bh(recStimNorm, plotEvents, 'CBV_P_ACh', alpha);
    else
        statsStimNorm.CBV_P_NE  = run_paired_vs_rest_bh(recStimNorm, plotEvents, 'CBV_P_NE', alpha);
        statsStimNorm.CBV_P_ACh = run_paired_vs_rest_bh(recStimNorm, plotEvents, 'CBV_P_ACh', alpha);
    end

    statsStimNorm.Pupil = run_paired_vs_rest_bh(recStimNorm, plotEvents, 'Pupil', alpha);
else
    if makeStimNormalizedCopy
        warning('Stim-normalized copy was requested, but %s is not present in plotEvents.', normalizationEvent);
    end
end

% ============================================================
% SAVE
% ============================================================
if strcmpi(saveFigs,'y')
    outDir = fullfile(rootFolder, 'Figures'); % short path for Windows PDF export
    if ~exist(outDir,'dir'), mkdir(outDir); end

    base = sprintf('EventFeatures_%s_%s_GFP-%s_CBV-%s_perMouse', featureName, baselineMode, plotGFPMode, plotCBVMode);

    MakeAxesSquare_CaMKIIa(summaryFigure);
    SaveFigureLetter_CaMKIIa(summaryFigure,outDir,base);

    save(fullfile(outDir, [base '_Stats.mat']), ...
        'statsOrig', 'rec', 'plotEvents', 'featureName', 'baselineMode', ...
        'plotGFPMode', 'plotCBVMode', 'groups');

    if ~isempty(summaryFigureNorm) && ~isempty(fieldnames(recStimNorm))
        baseNorm = [base '_' normalizationEvent 'Norm'];

        MakeAxesSquare_CaMKIIa(summaryFigureNorm);
        SaveFigureLetter_CaMKIIa(summaryFigureNorm,outDir,baseNorm);

        save(fullfile(outDir, [baseNorm '_Stats.mat']), ...
            'statsStimNorm', 'recStimNorm', 'plotEvents', 'featureName', 'baselineMode', ...
            'plotGFPMode', 'plotCBVMode', 'groups', 'stimNormUseAbs', 'normalizationEvent', 'normMinDenom');
    end

    close(summaryFigure);
    if ~isempty(summaryFigureNorm)
        close(summaryFigureNorm);
    end
end

end

%% ============================================================
% Helper: choose GFP fields for tiles
% ============================================================
function [fieldName, titleStr] = pickGFPField(plotGFPMode, whichTile)
fieldName = '';
titleStr  = '';

switch plotGFPMode
    case "both"
        if whichTile == 1
            fieldName = 'GFP_P_NE';  titleStr = 'CaMKIIa RH';
        else
            fieldName = 'GFP_P_ACh'; titleStr = 'CaMKIIa LH';
        end

    case "combined"
        if whichTile == 1
            fieldName = 'GFP_Combined'; titleStr = 'CaMKIIa';
        else
            fieldName = '';             titleStr = ''; % combined mode: no reference panel
        end

    case "ne"
        if whichTile == 1
            fieldName = 'GFP_P_NE'; titleStr = 'CaMKIIa RH';
        else
            fieldName = ''; titleStr = '';
        end

    case "ach"
        if whichTile == 1
            fieldName = 'GFP_P_ACh'; titleStr = 'CaMKIIa LH';
        else
            fieldName = ''; titleStr = '';
        end

    otherwise
        if whichTile == 1
            fieldName = 'GFP_P_NE';  titleStr = 'CaMKIIa RH';
        else
            fieldName = 'GFP_P_ACh'; titleStr = 'CaMKIIa LH';
        end
end
end

% ============================================================
% Core data extraction helpers
% ============================================================
function node = getBaselineNode(EF_event, baselineMode)
node = [];
if isempty(EF_event) || ~isstruct(EF_event), return; end

if isfield(EF_event, baselineMode)
    node = EF_event.(baselineMode);
    return
end

f = fieldnames(EF_event);
hit = find(strcmpi(f, baselineMode), 1);
if ~isempty(hit)
    node = EF_event.(f{hit});
    return
end

if strcmpi(baselineMode,'raw') && isfield(EF_event,'RawFeats')
    node = EF_event.RawFeats;
end
end

function [arr, anyHit] = appendFeat(arr, mouse, vec, ev, anyHit)
if isempty(vec), return; end
v = vec(:);
if isempty(v), return; end

if isempty(arr)
    arr = table(string(repmat({mouse},numel(v),1)), string(repmat({ev},numel(v),1)), v, ...
        'VariableNames',{'Mouse','Event','Value'});
else
    arr2 = table(string(repmat({mouse},numel(v),1)), string(repmat({ev},numel(v),1)), v, ...
        'VariableNames',{'Mouse','Event','Value'});
    arr = [arr; arr2]; %#ok<AGROW>
end
anyHit = true;
end

function [useLeft,useRight] = getValidSidesForAnimal(sid,hemisphereSelection,fallbackLeft,fallbackRight)
useLeft = logical(fallbackLeft);
useRight = logical(fallbackRight);
if ~isempty(hemisphereSelection) && isfield(hemisphereSelection,sid)
    side = upper(string(hemisphereSelection.(sid)));
    useLeft = side == "LH" || side == "BOTH";
    useRight = side == "RH" || side == "BOTH";
end
end

function v = combineFeatureVectorsBySide(leftVec,rightVec,useLeft,useRight)
% Return ONE animal-level value for this event/signal.
% Each selected hemisphere is first reduced to that animal's mean feature;
% if both hemispheres are valid, the two hemisphere means are averaged.
if ~useLeft, leftVec = []; end
if ~useRight, rightVec = []; end

leftMean = [];
rightMean = [];
if ~isempty(leftVec),  leftMean  = mean(leftVec(:),'omitnan');  end
if ~isempty(rightVec), rightMean = mean(rightVec(:),'omitnan'); end

if ~isempty(leftMean) && isfinite(leftMean) && ~isempty(rightMean) && isfinite(rightMean)
    v = mean([leftMean rightMean],'omitnan');
elseif ~isempty(leftMean) && isfinite(leftMean)
    v = leftMean;
elseif ~isempty(rightMean) && isfinite(rightMean)
    v = rightMean;
else
    v = [];
end
end

function v = getFieldSafe(EF, main, sub, feat)
v = [];
if isfield(EF,main) && isfield(EF.(main),sub) && isfield(EF.(main).(sub), feat)
    v = EF.(main).(sub).(feat);
end
end

function v = getLeafSafe(EF, leaf, feat)
v = [];
if ~isfield(EF,leaf), return; end

if isfield(EF.(leaf), feat)
    v = EF.(leaf).(feat);
    return
end

if isstruct(EF.(leaf))
    sub = fieldnames(EF.(leaf));
    for k = 1:numel(sub)
        if isfield(EF.(leaf).(sub{k}), feat)
            v = EF.(leaf).(sub{k}).(feat);
            return
        end
    end
end
end

function S = perMouseMeans(T)
if isempty(T)
    S = table(string.empty(0,1), double.empty(0,1), 'VariableNames',{'Mouse','Value'});
    return
end
M = groupsummary(T,'Mouse','mean','Value');
S = table(string(M.Mouse), M.mean_Value, 'VariableNames',{'Mouse','Value'});
end

% ============================================================
% NEW: Stim normalization
% ============================================================
function recNorm = normalize_rec_to_stim(rec, plotEvents, normEvent, useAbsDenom, minDenom)

if nargin < 4 || isempty(useAbsDenom)
    useAbsDenom = true;
end
if nargin < 5 || isempty(minDenom)
    minDenom = 1e-6;
end

recNorm = rec;

if ~ismember(normEvent, plotEvents) || ~isfield(rec, normEvent)
    warning('Normalization event %s not found. Returning unmodified rec.', normEvent);
    return
end

fieldList = {'GFP_P_NE','GFP_P_ACh','GFP_Combined','CBV_P_NE','CBV_P_ACh','CBV_Combined','Pupil'};

for ff = 1:numel(fieldList)
    fieldName = fieldList{ff};

    if ~isfield(rec.(normEvent), fieldName) || isempty(rec.(normEvent).(fieldName))
        continue
    end

    Sref = perMouseMeans(rec.(normEvent).(fieldName));   % Mouse, Value
    if isempty(Sref)
        continue
    end

    denom = Sref.Value;
    if useAbsDenom
        denom = abs(denom);
    end

    valid = isfinite(denom) & (denom > minDenom);
    Sref = table(Sref.Mouse(valid), denom(valid), 'VariableNames',{'Mouse','Denom'});

    if isempty(Sref)
        continue
    end

    for ee = 1:numel(plotEvents)
        ev = plotEvents{ee};
        if ~isfield(recNorm,ev) || ~isfield(recNorm.(ev),fieldName)
            continue
        end

        T = recNorm.(ev).(fieldName);
        if isempty(T)
            continue
        end

        [tf, idx] = ismember(T.Mouse, Sref.Mouse);
        Tnorm = T(tf,:);
        if isempty(Tnorm)
            recNorm.(ev).(fieldName) = Tnorm;
            continue
        end

        Tnorm.Value = Tnorm.Value ./ Sref.Denom(idx(tf));
        recNorm.(ev).(fieldName) = Tnorm;
    end
end
end

% ============================================================
% Plot helpers
% ============================================================
function plot_bar_mouse(rec, plotEvents, fieldName, evColors, showMouseScatter)
mns = nan(1,numel(plotEvents));
sems = nan(1,numel(plotEvents));
mousePts = cell(1,numel(plotEvents));

for i = 1:numel(plotEvents)
    ev = plotEvents{i};
    T = [];
    if isfield(rec, ev) && isfield(rec.(ev), fieldName)
        T = rec.(ev).(fieldName);
    end

    Sm = perMouseMeans(T);
    mousePts{i} = Sm;

    if ~isempty(Sm)
        mns(i)  = mean(Sm.Value,'omitnan');
        sems(i) = std(Sm.Value,0,'omitnan') / max(1, sqrt(height(Sm)));
    end
end

b = bar(1:numel(plotEvents), mns, 'FaceColor','flat');
for i = 1:numel(plotEvents)
    if isKey(evColors, plotEvents{i})
        b.CData(i,:) = evColors(plotEvents{i});
    else
        b.CData(i,:) = [0.6 0.6 0.6];
    end
end

hold on
errorbar(1:numel(plotEvents), mns, sems, 'k.', 'LineWidth',1)

if showMouseScatter
    for i = 1:numel(plotEvents)
        Sm = mousePts{i};
        if isempty(Sm), continue; end
        x = i + 0.15*(rand(height(Sm),1)-0.5);
        if isKey(evColors, plotEvents{i})
            dotColor = evColors(plotEvents{i});
        else
            dotColor = [0.6 0.6 0.6];
        end

        scatter(x, Sm.Value, 24, ...
            'MarkerFaceColor', dotColor, ...
            'MarkerEdgeColor', 'k', ...
            'MarkerFaceAlpha', 0.85, ...
            'MarkerEdgeAlpha', 0.85, ...
            'LineWidth', 0.5);
    end
end

xlim([0.5, numel(plotEvents)+0.5]);
xticks(1:numel(plotEvents));
xticklabels(plotEvents);

ax = gca;
set(ax,'FontName','Arial','FontSize',14)
end

function plot_cbv_grouped_mouse(rec, plotEvents, ~, showMouseScatter)
m_ne  = nan(1,numel(plotEvents)); se_ne  = nan(1,numel(plotEvents));
m_ach = nan(1,numel(plotEvents)); se_ach = nan(1,numel(plotEvents));
mousePtsNE  = cell(1,numel(plotEvents));
mousePtsACh = cell(1,numel(plotEvents));

for i = 1:numel(plotEvents)
    ev = plotEvents{i};
    Tne = []; Tach = [];
    if isfield(rec, ev)
        if isfield(rec.(ev),'CBV_P_NE'),  Tne  = rec.(ev).CBV_P_NE;  end
        if isfield(rec.(ev),'CBV_P_ACh'), Tach = rec.(ev).CBV_P_ACh; end
    end

    SNE  = perMouseMeans(Tne);
    SACh = perMouseMeans(Tach);
    mousePtsNE{i}  = SNE;
    mousePtsACh{i} = SACh;

    if ~isempty(SNE)
        m_ne(i)  = mean(SNE.Value,'omitnan');
        se_ne(i) = std(SNE.Value,0,'omitnan')/max(1,sqrt(height(SNE)));
    end
    if ~isempty(SACh)
        m_ach(i)  = mean(SACh.Value,'omitnan');
        se_ach(i) = std(SACh.Value,0,'omitnan')/max(1,sqrt(height(SACh)));
    end
end

Y = [m_ne(:) m_ach(:)];
b = bar(Y, 'grouped');
b(1).FaceColor = [0.00 0.45 0.74];
b(2).FaceColor = [0.85 0.33 0.10];

hold on
ng = numel(plotEvents); nb = 2; %#ok<NASGU>
xb = nan(nb,ng);
for i = 1:nb
    xb(i,:) = b(i).XEndPoints;
end
errorbar(xb(1,:), m_ne,  se_ne,  'k.', 'LineWidth',1);
errorbar(xb(2,:), m_ach, se_ach, 'k.', 'LineWidth',1);

if showMouseScatter
    for i = 1:numel(plotEvents)
        SNE  = mousePtsNE{i};
        SACh = mousePtsACh{i};

        if ~isempty(SNE)
            x = xb(1,i) + 0.15*(rand(height(SNE),1)-0.5);
            dotColorNE = b(1).FaceColor;

            scatter(x, SNE.Value, 24, ...
                'MarkerFaceColor', dotColorNE, ...
                'MarkerEdgeColor', 'k', ...
                'MarkerFaceAlpha', 0.85, ...
                'MarkerEdgeAlpha', 0.85, ...
                'LineWidth', 0.5);
        end
        if ~isempty(SACh)
            x = xb(2,i) + 0.15*(rand(height(SACh),1)-0.5);
            dotColorACh = b(2).FaceColor;

            scatter(x, SACh.Value, 24, ...
                'MarkerFaceColor', dotColorACh, ...
                'MarkerEdgeColor', 'k', ...
                'MarkerFaceAlpha', 0.85, ...
                'MarkerEdgeAlpha', 0.85, ...
                'LineWidth', 0.5);
        end
    end
end

xticks(1:numel(plotEvents));
xticklabels(plotEvents);

ax = gca;
set(ax,'FontName','Arial','FontSize',14)
end

% ============================================================
% GLME helper
% ============================================================
function run_glme_mouse(rec, plotEvents, fieldName)
T = table(string.empty(0,1), string.empty(0,1), double.empty(0,1), ...
    'VariableNames',{'Mouse','Event','Value'});

for i = 1:numel(plotEvents)
    ev = plotEvents{i};
    if ~isfield(rec,ev) || ~isfield(rec.(ev),fieldName), continue; end

    Ti = rec.(ev).(fieldName);
    Si = perMouseMeans(Ti);

    if ~isempty(Si)
        Ti2 = table(Si.Mouse, repmat(string(ev),height(Si),1), Si.Value, ...
            'VariableNames',{'Mouse','Event','Value'});
        T = [T; Ti2]; %#ok<AGROW>
    end
end

if height(T) < 5
    fprintf('GLME skipped for %s (too few data points)\n', fieldName);
    return
end

T.Event = categorical(T.Event);

cats = categories(T.Event);
if any(strcmpi(cats,'Rest'))
    restCat = cats{find(strcmpi(cats,'Rest'),1,'first')};
    T.Event = reordercats(T.Event, [restCat; setdiff(cats, restCat, 'stable')]);
else
    warning('GLME: Rest not present for %s. Using default reference.', fieldName);
end

try
    mdl = fitglme(T, 'Value ~ 1 + Event + (1|Mouse)', 'Distribution','normal','Link','identity');
    fprintf('\nGLME (per-mouse means) for %s:\n', fieldName);
    disp(mdl)
    C = mdl.Coefficients;
    C = C(~strcmp(C.Name,'(Intercept)'),:);
    disp(C(:,{'Name','Estimate','SE','pValue'}));
catch ME
    fprintf('GLME error for %s: %s\n', fieldName, ME.message);
end
end

% ============================================================
% group helpers
% ============================================================
function cfg = applyDefaults(cfg, def)
f = fieldnames(def);
for i = 1:numel(f)
    if ~isfield(cfg,f{i}) || isempty(cfg.(f{i}))
        cfg.(f{i}) = def.(f{i});
    end
end
end

function G = normalizeGroupStruct(G)
f = fieldnames(G);
for i = 1:numel(f)
    v = G.(f{i});
    if isempty(v)
        G.(f{i}) = {};
    elseif isstring(v)
        G.(f{i}) = cellstr(v(:)).';
    elseif ischar(v)
        G.(f{i}) = {v};
    elseif iscell(v)
        tmp = v(:);
        for k = 1:numel(tmp)
            if isstring(tmp{k}), tmp{k} = char(tmp{k}); end
        end
        G.(f{i}) = tmp(:).';
    else
        error('groups.%s must be empty, cellstr, char, or string.', f{i});
    end
end
end

function tf = isInGroup(animalID, groupList, fallbackAll)
tf = any(strcmp(animalID, groupList)); % Explicit empty group excludes it.
end

function statsTable = run_paired_vs_rest_bonf(rec, plotEvents, fieldName, alpha)
if nargin < 4 || isempty(alpha)
    alpha = 0.05;
end

if ~ismember('Rest', plotEvents)
    error('Rest must be present in plotEvents for paired comparisons.');
end

if ~isfield(rec,'Rest') || ~isfield(rec.Rest,fieldName)
    error('Rest data not found for field %s.', fieldName);
end

Trest = rec.Rest.(fieldName);
Srest = perMouseMeans(Trest);

results = [];
eventNames = {};

for i = 1:numel(plotEvents)
    ev = plotEvents{i};
    if strcmp(ev,'Rest')
        continue
    end

    if ~isfield(rec,ev) || ~isfield(rec.(ev),fieldName)
        continue
    end

    Tev = rec.(ev).(fieldName);
    Sev = perMouseMeans(Tev);

    [commonMice, idxRest, idxEv] = intersect(Srest.Mouse, Sev.Mouse);

    if numel(commonMice) < 2
        continue
    end

    y_rest  = Srest.Value(idxRest);
    y_event = Sev.Value(idxEv);

    [~,p,~,stats] = ttest(y_event, y_rest);

    diffVals = y_event - y_rest;

    results = [results; ...
        {ev, numel(commonMice), ...
         mean(diffVals,'omitnan'), ...
         stats.tstat, stats.df, p}];

    eventNames{end+1} = ev; %#ok<AGROW>
end

if isempty(results)
    warning('No valid paired comparisons found for %s.', fieldName);
    statsTable = table();
    return
end

statsTable = cell2table(results, ...
    'VariableNames',{'Event','N_mice','MeanDiff','t','df','p_raw'});

m = height(statsTable);
statsTable.p_bonf = min(1, statsTable.p_raw * m);

statsTable.sig_raw  = statsTable.p_raw  < alpha;
statsTable.sig_bonf = statsTable.p_bonf < alpha;

fprintf('\nPaired t-tests vs Rest for %s\n', fieldName);
disp(statsTable);
end

function statsTable = run_paired_vs_rest_bh(rec, plotEvents, fieldName, alpha)
if nargin < 4 || isempty(alpha)
    alpha = 0.05;
end

if ~ismember('Rest', plotEvents)
    error('Rest must be present in plotEvents for paired comparisons.');
end

if ~isfield(rec,'Rest') || ~isfield(rec.Rest,fieldName)
    error('Rest data not found for field %s.', fieldName);
end

Trest = rec.Rest.(fieldName);
Srest = perMouseMeans(Trest);

results = [];

for i = 1:numel(plotEvents)
    ev = plotEvents{i};
    if strcmpi(ev,'Rest')
        continue
    end

    if ~isfield(rec,ev) || ~isfield(rec.(ev),fieldName)
        continue
    end

    Tev = rec.(ev).(fieldName);
    Sev = perMouseMeans(Tev);

    [commonMice, idxRest, idxEv] = intersect(Srest.Mouse, Sev.Mouse);

    if numel(commonMice) < 2
        continue
    end

    y_rest  = Srest.Value(idxRest);
    y_event = Sev.Value(idxEv);

    [~,p,~,stats] = ttest(y_event, y_rest);

    diffVals = y_event - y_rest;

    results = [results; ...
        {char(ev), numel(commonMice), ...
         mean(diffVals,'omitnan'), ...
         stats.tstat, stats.df, p}]; %#ok<AGROW>
end

if isempty(results)
    warning('No valid paired comparisons found for %s.', fieldName);
    statsTable = table();
    return
end

statsTable = cell2table(results, ...
    'VariableNames',{'Event','N_mice','MeanDiff','t','df','p_raw'});

p = statsTable.p_raw(:);
[ps, order] = sort(p, 'ascend');
m = numel(ps);

q = (m ./ (1:m)') .* ps;
q = flipud(cummin(flipud(q)));
q = min(q, 1);

p_fdr = nan(size(p));
p_fdr(order) = q;

statsTable.p_fdr = p_fdr;
statsTable.sig_raw = statsTable.p_raw < alpha;
statsTable.sig_fdr = statsTable.p_fdr < alpha;

fprintf('\nPaired t-tests vs Rest (BH-FDR) for %s (q=%g)\n', fieldName, alpha);
disp(statsTable);
end
