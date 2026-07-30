function Fig_EventFeatures_Bars_NE(rootFolder, saveFigs, delim, AnalysisResults, FP_animalIDs, featureName, showMouseScatter, varargin)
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
% 'baselineMode'     : 'BoutBL' (default) | 'EventBL' | 'RawFeats'
% 'plotGFPMode'      : 'both' (default) | 'combined' | 'ne' | 'ach'
% 'plotCBVMode'      : 'both' (default) | 'combined' | 'ne' | 'ach'
% 'eventsOrder'      : cellstr order of events to try (default shown below)
% 'useOptoStim'      : true/false (default true) include OptoStim if present
%
% NEW: Per-signal grouping (like your transition figure) + OptoStim intersection list
% 'groups' : struct with optional fields (empty/missing => include all FP_animalIDs):
%   groups.GFP_NE     = {mouseIDs...}
%   groups.GFP_ACh    = {mouseIDs...}
%   groups.GFP_Comb   = {mouseIDs...}
%   groups.CBV_NE     = {mouseIDs...}
%   groups.CBV_ACh    = {mouseIDs...}
%   groups.CBV_Comb   = {mouseIDs...}
%   groups.Pupil      = {mouseIDs...}
%   groups.OptoStim   = {mouseIDs...}  % only applied when event is OptoStim:
%                                      % final inclusion = intersect(OptoStim, signal-group)
%
% ----------------------- Notes -----------------------
% 1) YES: this function accounts for your "combine bilateral GFP/CBV" decision
%    by letting you choose plot modes:
%       - plotGFPMode = 'combined' uses EF.GFP.Combined
%       - plotCBVMode = 'combined' uses EF.CBV.Combined
%    If your analysis did NOT compute Combined fields, it will gracefully skip them.
%
% 2) Bars show mean of per-mouse means; error bars are SEM across mice.
% 3) GLME is run on per-mouse means (Value ~ 1 + Event + (1|Mouse)).
%
% Example:
%   groups = struct();
%   groups.GFP_NE   = {'NEACh007','NEACh008'};
%   groups.GFP_ACh  = {'NEACh010'};
%   groups.CBV_NE   = {'NEACh007','NEACh010'};
%   groups.CBV_ACh  = {'NEACh008'};
%   groups.Pupil    = {'NEACh007','NEACh008','NEACh010'};
%   groups.OptoStim = {'NEACh010'}; % only OptoStim mice
%   Fig_EventFeatures_Bars(root,'y',filesep,AR,mice,'mean',false, ...
%       'baselineMode','BoutBL','plotGFPMode','both','plotCBVMode','both','groups',groups);

% ---------------- Defaults ----------------
if nargin < 6 || isempty(featureName), featureName = 'peak'; end
if nargin < 7 || isempty(showMouseScatter), showMouseScatter = false; end

p = inputParser;
p.addParameter('baselineMode','BoutBL',@(x)ischar(x) || isstring(x));
p.addParameter('plotGFPMode','both',@(x)ischar(x) || isstring(x));      % 'both'|'combined'|'ne'|'ach'
p.addParameter('plotCBVMode','both',@(x)ischar(x) || isstring(x));      % 'both'|'combined'|'ne'|'ach'
p.addParameter('useOptoStim',true,@(x)islogical(x) || isnumeric(x));
p.addParameter('eventsOrder',{'Rest','Whisk','Movement','Stim','OptoStim','NREM','REM'},@(x)iscell(x));

% NEW grouping
p.addParameter('groups',struct(),@(x)isstruct(x) || isempty(x));

p.parse(varargin{:});

baselineMode = char(string(p.Results.baselineMode));
plotGFPMode  = lower(string(p.Results.plotGFPMode));
plotCBVMode  = lower(string(p.Results.plotCBVMode));
useOptoStim  = logical(p.Results.useOptoStim);
eventsOrder  = p.Results.eventsOrder;

groups = p.Results.groups;
if isempty(groups), groups = struct(); end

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

% ---------------- Event name aliases (analysis naming vs plot naming) ----------------
eventAlias = containers.Map({'Stim'},{'StimContra'});

% filter OptoStim if disabled
if ~useOptoStim
    eventsOrder = eventsOrder(~strcmpi(eventsOrder,'OptoStim'));
end

% colors (yours)
evColors = containers.Map( ...
    {'Rest','Whisk','Movement','Stim','OptoStim','NREM','REM'}, ...
    {[31 120 179]/255, [0 166 81]/255, [0.5 0.5 0.5], [1 0 0.8], [0.7 0.2 1], [191 0 255]/255, [254 139 0]/255} );

% ---------------- Collect per-animal values ----------------
% Each rec.(EventName).<Field> is a table(Mouse,Event,Value) of per-event values (not averaged yet)
rec = struct();
evPresent = false(size(eventsOrder));

for ee = 1:numel(eventsOrder)
    ev = eventsOrder{ee};

    vals = struct();
    % GFP
    vals.GFP_P_NE     = [];
    vals.GFP_P_ACh    = [];
    vals.GFP_Combined = [];
    % CBV
    vals.CBV_P_NE     = [];
    vals.CBV_P_ACh    = [];
    vals.CBV_Combined = [];
    % Pupil
    vals.Pupil        = [];

    anyHit = false;

    for a = 1:numel(FP_animalIDs)
        sid = FP_animalIDs{a};

        if ~isfield(AnalysisResults, sid) || ~isfield(AnalysisResults.(sid),'EventFeatures')
            continue
        end

        % ---- OptoStim intersection rule:
        % If this event is OptoStim, the mouse must be in groups.OptoStim (unless that list is empty).
        isOptoEvent = strcmpi(ev,'OptoStim');
        if isOptoEvent
            if ~isInGroup(sid, groups.OptoStim, FP_animalIDs)
                continue
            end
        end

        % --- map plotting name -> stored name (e.g., Stim -> StimContra) ---
        evKey = ev;
        if isKey(eventAlias, ev)
            evKey = eventAlias(ev);
        end

        if ~isfield(AnalysisResults.(sid).EventFeatures, evKey)
            continue
        end

        EF_event = AnalysisResults.(sid).EventFeatures.(evKey);

        % pick baseline node (EventBL/BoutBL/RawFeats)
        EF = getBaselineNode(EF_event, baselineMode);
        if isempty(EF), continue; end

        % ---------------- NEW: per-signal grouping (plus OptoStim intersection) ----------------
        % For OptoStim: we already enforced OptoStim list above, so here we only enforce signal-group.
        % For other events: just enforce signal-group.
        allow_GFP_NE   = isInGroup(sid, groups.GFP_NE,   FP_animalIDs);
        allow_GFP_ACh  = isInGroup(sid, groups.GFP_ACh,  FP_animalIDs);
        allow_GFP_Comb = isInGroup(sid, groups.GFP_Comb, FP_animalIDs);
        allow_CBV_NE   = isInGroup(sid, groups.CBV_NE,   FP_animalIDs);
        allow_CBV_ACh  = isInGroup(sid, groups.CBV_ACh,  FP_animalIDs);
        allow_CBV_Comb = isInGroup(sid, groups.CBV_Comb, FP_animalIDs);
        allow_Pupil    = isInGroup(sid, groups.Pupil,    FP_animalIDs);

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

% ---------------- Figure ----------------
summaryFigure = figure('Name',['Event features: ' featureName ' (' baselineMode ')'], ...
    'Color','w','Position',[100 100 1150 800]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact')

% ---- Tile 1 (GFP) ----
nexttile; hold on
[tile1Field, tile1Title] = pickGFPField(plotGFPMode, 1);
plot_bar_mouse(rec, plotEvents, tile1Field, evColors, showMouseScatter);
title([tile1Title ' — ' featureName ' (' baselineMode ')']); ylabel('Value'); axis square; box off

% ---- Tile 2 (GFP) ----
nexttile; hold on
[tile2Field, tile2Title] = pickGFPField(plotGFPMode, 2);
if isempty(tile2Field)
    axis off
    title('');
else
    plot_bar_mouse(rec, plotEvents, tile2Field, evColors, showMouseScatter);
    title([tile2Title ' — ' featureName ' (' baselineMode ')']); ylabel('Value'); axis square; box off
end

% ---- Tile 3 (CBV) ----
nexttile; hold on
if plotCBVMode == "combined"
    plot_bar_mouse(rec, plotEvents, 'CBV_Combined', evColors, showMouseScatter);
    title(['CBV Combined — ' featureName ' (' baselineMode ')']); ylabel('Value'); axis square; box off
elseif plotCBVMode == "ne"
    plot_bar_mouse(rec, plotEvents, 'CBV_P_NE', evColors, showMouseScatter);
    title(['CBV P\_NE — ' featureName ' (' baselineMode ')']); ylabel('Value'); axis square; box off
elseif plotCBVMode == "ach"
    plot_bar_mouse(rec, plotEvents, 'CBV_P_ACh', evColors, showMouseScatter);
    title(['CBV P\_ACh — ' featureName ' (' baselineMode ')']); ylabel('Value'); axis square; box off
else
    % 'both' => grouped NE/ACh
    plot_cbv_grouped_mouse(rec, plotEvents, evColors, showMouseScatter);
    title(['CBV (P\_NE & P\_ACh) — ' featureName ' (' baselineMode ')']); ylabel('Value'); axis square; box off
end

% ---- Tile 4 (Pupil) ----
nexttile; hold on
plot_bar_mouse(rec, plotEvents, 'Pupil', evColors, showMouseScatter);
title(['Pupil — ' featureName ' (' baselineMode ')']); ylabel('Value'); axis square; box off

sgtitle(['Event features (per-mouse means): ' featureName ' | ' baselineMode])

% % ---------------- GLME (per-mouse means) ----------------
% % GFP
% if plotGFPMode == "combined"
%     run_glme_mouse(rec, plotEvents, 'GFP_Combined');
% else
%     run_glme_mouse(rec, plotEvents, 'GFP_P_NE');
%     run_glme_mouse(rec, plotEvents, 'GFP_P_ACh');
% end
% % CBV
% if plotCBVMode == "combined"
%     run_glme_mouse(rec, plotEvents, 'CBV_Combined');
% elseif plotCBVMode == "ne"
%     run_glme_mouse(rec, plotEvents, 'CBV_P_NE');
% elseif plotCBVMode == "ach"
%     run_glme_mouse(rec, plotEvents, 'CBV_P_ACh');
% else
%     run_glme_mouse(rec, plotEvents, 'CBV_P_NE');
%     run_glme_mouse(rec, plotEvents, 'CBV_P_ACh');
% end
% % Pupil
% run_glme_mouse(rec, plotEvents, 'Pupil');
% ---------------- Paired t-tests vs Rest (Bonferroni) ----------------

alpha = 0.05;

% ---- GFP ----
if plotGFPMode == "combined"
    run_paired_vs_rest_bh(rec, plotEvents, 'GFP_Combined', alpha);
else
    run_paired_vs_rest_bh(rec, plotEvents, 'GFP_P_NE', alpha);
    run_paired_vs_rest_bh(rec, plotEvents, 'GFP_P_ACh', alpha);
end

% ---- CBV ----
if plotCBVMode == "combined"
    run_paired_vs_rest_bh(rec, plotEvents, 'CBV_Combined', alpha);
elseif plotCBVMode == "ne"
    run_paired_vs_rest_bh(rec, plotEvents, 'CBV_P_NE', alpha);
elseif plotCBVMode == "ach"
    run_paired_vs_rest_bh(rec, plotEvents, 'CBV_P_ACh', alpha);
else
    run_paired_vs_rest_bh(rec, plotEvents, 'CBV_P_NE', alpha);
    run_paired_vs_rest_bh(rec, plotEvents, 'CBV_P_ACh', alpha);
end

% ---- Pupil ----
run_paired_vs_rest_bh(rec, plotEvents, 'Pupil', alpha);


% ---------------- Save ----------------
if strcmpi(saveFigs,'y')
    outDir = fullfile(rootFolder, 'Summary Figures and Structures','MATLAB Analysis Figures');
    if ~exist(outDir,'dir'), mkdir(outDir); end

    base = sprintf('EventFeatures_%s_%s_GFP-%s_CBV-%s_perMouse', featureName, baselineMode, plotGFPMode, plotCBVMode);

    savefig(summaryFigure, fullfile(outDir, [base '.fig']));
    saveas(summaryFigure,  fullfile(outDir, [base '.png']));
    set(summaryFigure,'Renderer','painters','PaperPositionMode','auto');
    print(summaryFigure,'-dpdf','-bestfit', fullfile(outDir, [base '.pdf']));
    close(summaryFigure);
end

end

% ============================================================
% Helper: choose GFP fields for tiles
% ============================================================
function [fieldName, titleStr] = pickGFPField(plotGFPMode, whichTile)
fieldName = '';
titleStr  = '';

switch plotGFPMode
    case "both"
        if whichTile == 1
            fieldName = 'GFP_P_NE';  titleStr = 'GFP P\_NE';
        else
            fieldName = 'GFP_P_ACh'; titleStr = 'GFP P\_ACh';
        end

    case "combined"
        if whichTile == 1
            fieldName = 'GFP_Combined'; titleStr = 'GFP Combined';
        else
            fieldName = 'GFP_P_NE';     titleStr = 'GFP P\_NE (ref)';
        end

    case "ne"
        if whichTile == 1
            fieldName = 'GFP_P_NE'; titleStr = 'GFP P\_NE';
        else
            fieldName = ''; titleStr = '';
        end

    case "ach"
        if whichTile == 1
            fieldName = 'GFP_P_ACh'; titleStr = 'GFP P\_ACh';
        else
            fieldName = ''; titleStr = '';
        end

    otherwise
        if whichTile == 1
            fieldName = 'GFP_P_NE';  titleStr = 'GFP P\_NE';
        else
            fieldName = 'GFP_P_ACh'; titleStr = 'GFP P\_ACh';
        end
end
end

% ============================================================
% Core data extraction helpers
% ============================================================
function node = getBaselineNode(EF_event, baselineMode)
node = [];
if isempty(EF_event) || ~isstruct(EF_event), return; end

% exact
if isfield(EF_event, baselineMode)
    node = EF_event.(baselineMode);
    return
end

% case-insensitive fallback
f = fieldnames(EF_event);
hit = find(strcmpi(f, baselineMode), 1);
if ~isempty(hit)
    node = EF_event.(f{hit});
    return
end

% common alias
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

function v = getFieldSafe(EF, main, sub, feat)
v = [];
if isfield(EF,main) && isfield(EF.(main),sub) && isfield(EF.(main).(sub), feat)
    v = EF.(main).(sub).(feat);
end
end

function v = getLeafSafe(EF, leaf, feat)
% handles EF.Pupil.<feat> OR EF.Pupil.zDiameter.<feat> etc.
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
% returns table with columns: Mouse, Value (mean per mouse)
if isempty(T)
    S = table(string.empty(0,1), double.empty(0,1), 'VariableNames',{'Mouse','Value'});
    return
end
M = groupsummary(T,'Mouse','mean','Value');
S = table(string(M.Mouse), M.mean_Value, 'VariableNames',{'Mouse','Value'});
end

% ============================================================
% Plot helpers
% ============================================================
function plot_bar_mouse(rec, plotEvents, fieldName, evColors, showMouseScatter)
% Bars: mean across mice of per-mouse means; error: SEM across mice
mns = nan(1,numel(plotEvents));
sems = nan(1,numel(plotEvents));
mousePts = cell(1,numel(plotEvents));  % for optional scatter

for i = 1:numel(plotEvents)
    ev = plotEvents{i};
    T = [];
    if isfield(rec, ev) && isfield(rec.(ev), fieldName)
        T = rec.(ev).(fieldName);
    end

    Sm = perMouseMeans(T);  % one row per mouse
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

        scatter(x, Sm.Value, 20, ...
            'MarkerFaceColor',[0.1 0.1 0.1], ...
            'MarkerEdgeColor','k', ...
            'LineWidth',0.5);
    end
end

xlim([0.5, numel(plotEvents)+0.5]);
xticks(1:numel(plotEvents));
xticklabels(plotEvents);
end

function plot_cbv_grouped_mouse(rec, plotEvents, ~, showMouseScatter)
% Grouped bars for CBV P_NE & P_ACh using per-mouse means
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
b(1).FaceColor = [0.00 0.45 0.74];  % NE
b(2).FaceColor = [0.85 0.33 0.10];  % ACh

hold on
ng = numel(plotEvents); nb = 2;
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
            scatter(x, SNE.Value, 22, 'MarkerEdgeColor',[0.2 0.2 0.2], ...
                'MarkerFaceColor',[0.95 0.95 0.95], 'MarkerFaceAlpha',0.9, 'LineWidth',0.5);
        end
        if ~isempty(SACh)
            x = xb(2,i) + 0.15*(rand(height(SACh),1)-0.5);
            scatter(x, SACh.Value, 22, 'MarkerEdgeColor',[0.2 0.2 0.2], ...
                'MarkerFaceColor',[0.95 0.95 0.95], 'MarkerFaceAlpha',0.9, 'LineWidth',0.5);
        end
    end
end

xticks(1:numel(plotEvents));
xticklabels(plotEvents);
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
    Si = perMouseMeans(Ti); % one row per mouse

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

% --- make Rest the reference (baseline) ---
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
% NEW group helpers (same logic as your transition code)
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
% If groupList empty => include by default
if isempty(groupList)
    tf = any(strcmp(animalID, fallbackAll));
else
    tf = any(strcmp(animalID, groupList));
end
end

function statsTable = run_paired_vs_rest_bonf(rec, plotEvents, fieldName, alpha)
% run_paired_vs_rest_bonf
% ------------------------------------------------------------
% Performs paired t-tests comparing each Event vs Rest
% using per-mouse means.
%
% - Mouse is the unit of analysis.
% - Only mice with BOTH Rest and the given Event are included.
% - Bonferroni correction applied across all tested events.
%
% INPUTS:
%   rec         : struct built in Fig_EventFeatures_Bars
%   plotEvents  : cell array of event names (including 'Rest')
%   fieldName   : e.g., 'GFP_P_NE', 'CBV_P_ACh', 'Pupil'
%   alpha       : significance level (e.g., 0.05)
%
% OUTPUT:
%   statsTable  : table of results
% ------------------------------------------------------------

if nargin < 4 || isempty(alpha)
    alpha = 0.05;
end

if ~ismember('Rest', plotEvents)
    error('Rest must be present in plotEvents for paired comparisons.');
end

% --- Get Rest per-mouse means ---
if ~isfield(rec,'Rest') || ~isfield(rec.Rest,fieldName)
    error('Rest data not found for field %s.', fieldName);
end

Trest = rec.Rest.(fieldName);
Srest = perMouseMeans(Trest);   % table: Mouse, Value

results = [];
eventNames = {};

% --- Loop through events (excluding Rest) ---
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

    % --- Match mice present in BOTH Rest and this event ---
    [commonMice, idxRest, idxEv] = intersect(Srest.Mouse, Sev.Mouse);

    if numel(commonMice) < 2
        continue
    end

    y_rest  = Srest.Value(idxRest);
    y_event = Sev.Value(idxEv);

    % --- Paired t-test ---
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

% --- Convert to table ---
statsTable = cell2table(results, ...
    'VariableNames',{'Event','N_mice','MeanDiff','t','df','p_raw'});

% --- Bonferroni correction ---
m = height(statsTable);
statsTable.p_bonf = min(1, statsTable.p_raw * m);

statsTable.sig_raw  = statsTable.p_raw  < alpha;
statsTable.sig_bonf = statsTable.p_bonf < alpha;

% --- Print nicely ---
fprintf('\nPaired t-tests vs Rest for %s\n', fieldName);
disp(statsTable);

end

function statsTable = run_paired_vs_rest_bh(rec, plotEvents, fieldName, alpha)
% run_paired_vs_rest_bh
% ------------------------------------------------------------
% Performs paired t-tests comparing each Event vs Rest using per-mouse means.
% Multiple-comparisons correction: Benjamini–Hochberg FDR (BH-FDR).
%
% - Mouse is the unit of analysis.
% - Only mice with BOTH Rest and the given Event are included.
%
% INPUTS:
%   rec         : struct built in Fig_EventFeatures_Bars
%   plotEvents  : cell array of event names (including 'Rest')
%   fieldName   : e.g., 'GFP_P_NE', 'CBV_P_ACh', 'Pupil'
%   alpha       : FDR level (e.g., 0.05)
%
% OUTPUT:
%   statsTable  : table with p_raw, p_fdr (BH adjusted), and significance flags
% ------------------------------------------------------------

if nargin < 4 || isempty(alpha)
    alpha = 0.05;
end

if ~ismember('Rest', plotEvents)
    error('Rest must be present in plotEvents for paired comparisons.');
end

% --- Get Rest per-mouse means ---
if ~isfield(rec,'Rest') || ~isfield(rec.Rest,fieldName)
    error('Rest data not found for field %s.', fieldName);
end

Trest = rec.Rest.(fieldName);
Srest = perMouseMeans(Trest);   % table: Mouse, Value

results = [];

% --- Loop through events (excluding Rest) ---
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

    % --- Match mice present in BOTH Rest and this event ---
    [commonMice, idxRest, idxEv] = intersect(Srest.Mouse, Sev.Mouse);

    if numel(commonMice) < 2
        continue
    end

    y_rest  = Srest.Value(idxRest);
    y_event = Sev.Value(idxEv);

    % --- Paired t-test ---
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

% --- Convert to table ---
statsTable = cell2table(results, ...
    'VariableNames',{'Event','N_mice','MeanDiff','t','df','p_raw'});

% --- BH-FDR correction (adjusted p-values / q-values) ---
p = statsTable.p_raw(:);
[ps, order] = sort(p, 'ascend');
m = numel(ps);

% BH adjusted p-values (step-up), then enforce monotonicity
q = (m ./ (1:m)') .* ps;
q = flipud(cummin(flipud(q)));     % make non-decreasing with rank
q = min(q, 1);

% map back to original order
p_fdr = nan(size(p));
p_fdr(order) = q;

statsTable.p_fdr = p_fdr;

% --- significance flags ---
statsTable.sig_raw = statsTable.p_raw < alpha;
statsTable.sig_fdr = statsTable.p_fdr < alpha;

% --- Print nicely ---
fprintf('\nPaired t-tests vs Rest (BH-FDR) for %s (q=%g)\n', fieldName, alpha);
disp(statsTable);

end