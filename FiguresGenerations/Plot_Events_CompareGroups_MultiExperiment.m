function Plot_Events_CompareGroups_MultiExperiment(whichCat, experiments, varargin)
% Plot_Events_CompareGroups
% Compare experiment groups by overlaying NE-CBV (P_NE) [yyaxis LEFT] and NE-GFP [yyaxis RIGHT].
% - Call from ROOT; results live in ROOT/<experiment>/<results>.mat
% - whichCat: 'stim' | 'whisk' | 'movement' | 'opto'
% - Saves .fig/.pdf into ROOT/comparison figures (and closes figs)
% - Stats (GLME per signal per subgroup/panel):
%   * All categories: |AUC| (0..10 s)
%   * OPTO: Negative peak (min), Time to negative peak (s)
%   * STIM/WHISK/MOVEMENT: Positive peak (max), Negative peak (min)
%
% Parameters:
%   'saveFigs'  -> 'y'|'n' (default 'n')
%   'ylimLeft'  -> [ymin ymax] for CBV (yyaxis left), default = auto
%   'ylimRight' -> [ymin ymax] for GFP (yyaxis right), default = auto
%
% Examples:
%   Plot_Events_CompareGroups('stim', {'Water','Prazosin'}, 'saveFigs','y');
%   Plot_Events_CompareGroups('opto', {'Water','Prazosin'}, 'ylimLeft',[-1 2], 'ylimRight',[-0.5 1.5]);

if nargin < 2
    error('Usage: Plot_Events_CompareGroups(whichCat, experimentsCell, ...)');
end

p = inputParser;
addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));
addParameter(p,'ylimLeft',[],@(v)(isnumeric(v)&&numel(v)==2) || (ischar(v)&&strcmpi(v,'auto')) || (isstring(v)&&strcmpi(v,'auto')));
addParameter(p,'ylimRight',[],@(v)(isnumeric(v)&&numel(v)==2) || (ischar(v)&&strcmpi(v,'auto')) || (isstring(v)&&strcmpi(v,'auto')));
parse(p,varargin{:});
saveFigs  = char(p.Results.saveFigs);
ylimLeft  = normalizeYArg(p.Results.ylimLeft);
ylimRight = normalizeYArg(p.Results.ylimRight);

rootFolder  = pwd;
whichCat    = lower(string(whichCat));
experiments = cellstr(string(experiments));
if numel(experiments) < 2
    warning('Only one experiment provided; overlay is okay but stats need 2+ groups.');
end

% ---- Highly separable palettes (solid lines only) ----
% Axis colors (used ONLY for tick/label color; NOT for the line colors)
axisColorLeft  = [0.40 0.00 0.00];   % dark red for CBV axis (distinct from any line)
axisColorRight = [0.00 0.40 0.00];   % dark green for GFP axis (distinct from any line)

Nexp = max(1, numel(experiments));

% CBV lines: strongly separated red-family colors
cbvCols = cbvDistinct(Nexp);            % DO NOT override cbvCols(1,:) here

% GFP lines: separated green-family palette
neCols  = familyPalette(0.33, Nexp, [0.60 1.00], [0.55 0.98], 0.22);  % greens

% (Keep axis colors separate; do not force any line to equal axisColorLeft/Right)


% Results file per category
switch whichCat
    case "stim"
        resFile = 'Stim_results.mat';    resVar = 'Stim_results';    ttl='Stimulus';
    case "whisk"
        resFile = 'Whisk_results.mat';   resVar = 'Whisk_results';   ttl='Whisk';
    case "movement"
        resFile = 'Movement_results.mat';resVar = 'Movement_results';ttl='Movement';
    case "opto"
        resFile = 'OptoStim_results.mat';resVar = 'OptoStim_results';ttl='OptoStim';
    otherwise
        error('whichCat must be: stim | whisk | movement | opto');
end

% Load each experiment
R = cell(1,numel(experiments));
for i = 1:numel(experiments)
    expDir = fullfile(rootFolder, experiments{i});
    [ok, Ri] = loadResults(fullfile(expDir, resFile), resVar);
    if ~ok
        error('Missing or invalid results: %s', fullfile(expDir, resFile));
    end
    R{i} = Ri;
end

switch whichCat
    case "stim"
        % Build Ipsi/Contra/Auditory for NE-only
        D = cell(1,numel(experiments));
        haveAud = false;
        commonMice = intersectAll( cellfun(@(S) fieldnames(S), R, 'UniformOutput', false) );
        if isempty(commonMice)
            f1 = fieldnames(R{1});
            if numel(R) >= 2, f2 = fieldnames(R{2}); else, f2 = f1; end
            commonMice = unique([f1; f2]);
        end
        for i = 1:numel(experiments)
            D{i} = buildStim_IpsiContra_nested_NEonly(R{i}, commonMice);
            haveAud = haveAud || hasAnyPanel(D{i}.Auditory);
        end

        f = figure('Color','w','Position',[100 100 1300 450]);
        tlo = tiledlayout(f,1,2+haveAud,'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, sprintf('%s — NE-CBV (left) & NE-GFP (right) | %s', ttl, strjoin(experiments, ' vs ')));

        ax = nexttile(tlo); hold(ax,'on');
        overlayStimNE(ax, D, experiments, cbvCols, neCols, 'Ipsi',   ylimLeft, ylimRight, axisColorLeft, axisColorRight);  title(ax, 'Ipsi');
        ax = nexttile(tlo); hold(ax,'on');
        overlayStimNE(ax, D, experiments, cbvCols, neCols, 'Contra', ylimLeft, ylimRight, axisColorLeft, axisColorRight);  title(ax, 'Contra');
        if haveAud
            ax = nexttile(tlo); hold(ax,'on');
            overlayStimNE(ax, D, experiments, cbvCols, neCols, 'Auditory', ylimLeft, ylimRight, axisColorLeft, axisColorRight); title(ax, 'Auditory');
        end

        addComparisonLegend(f, experiments);
        finishAndSaveFigure(f, rootFolder, experiments, ttl, whichCat, saveFigs);

        % Stats: AUC + peaks (pos/neg) for STIM
        runStats_STIM(D, experiments, whichCat, rootFolder);

    case {"whisk","movement","opto"}
        % union of subgroups across experiments
        subAll = {};
        for i=1:numel(experiments)
            mice_i = fieldnames(R{i});
            subs = listSubgroupsPresent(R{i}, mice_i);
            subAll = [subAll; subs(:)];
        end
        subgroups = unique(subAll);
        if isempty(subgroups)
            warning('No subgroups found to plot.');
            return
        end

        nSG = numel(subgroups);
        nCols = ceil(sqrt(nSG)); nRows = ceil(nSG/nCols);
        f = figure('Color','w','Position',[100 100 1300 900]);
        tlo = tiledlayout(f, nRows, nCols, 'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, sprintf('%s — NE-CBV (left) & NE-GFP (right) | %s', ttl, strjoin(experiments, ' vs ')));

        for i = 1:nSG
            sg = subgroups{i};
            ax = nexttile(tlo); hold(ax,'on');

            anyPlotted = false;

            % ---- LEFT: CBV (all groups)
            yyaxis(ax,'left');
            for e = 1:numel(experiments)
                mice_e = fieldnames(R{e});
                [CBV_NEraw, NEraw] = collectGenericNested_NEonly(R{e}, mice_e, sg);
                if isempty(CBV_NEraw) && isempty(NEraw), continue, end
                t = buildTimeVec30(CBV_NEraw, NEraw);
                [mCBV_NE, cCBV_NE] = meanCI(CBV_NEraw);
                if ~isempty(mCBV_NE)
                    ciPatch(ax, t, cCBV_NE, cbvCols(e,:), 0.20);
                    plot(ax, t, mCBV_NE, '-', 'LineWidth', 2, 'Color', cbvCols(e,:));
                    anyPlotted = true;
                end
            end
            ylabel(ax,'\DeltaF/F (%)'); ax.YAxis(1).Color = axisColorLeft; % dark red

            % ---- RIGHT: GFP (all groups)
            yyaxis(ax,'right');
            for e = 1:numel(experiments)
                mice_e = fieldnames(R{e});
                [CBV_NEraw, NEraw] = collectGenericNested_NEonly(R{e}, mice_e, sg);
                t = buildTimeVec30(CBV_NEraw, NEraw);
                [mNE, cNE] = meanCI(NEraw);
                if ~isempty(mNE)
                    ciPatch(ax, t, cNE, neCols(e,:), 0.15);
                    plot(ax, t, mNE, '-', 'LineWidth', 2, 'Color', neCols(e,:));
                    anyPlotted = true;
                end
            end
            ylabel(ax,'\DeltaF/F (%)'); ax.YAxis(2).Color = axisColorRight; % dark green

            if ~anyPlotted
                axis(ax,'off'); title(ax, [sg ' (no data)'],'Interpreter','none');
            else
                xlim(ax, [-5 15]); axis(ax,'square');
                title(ax, sg, 'Interpreter','none');
                box(ax,'off'); set(ax,'TickDir','out');
                if strcmp(whichCat,'opto')
                    drawStimBandUsingCurrent(ax, 0, 5); % limit-safe band
                end
                % --- apply & lock user y-lims (or lock autoscale) ---
                lockBothYLimits(ax, ylimLeft, ylimRight);
            end
        end

        addComparisonLegend(f, experiments);
        finishAndSaveFigure(f, rootFolder, experiments, ttl, whichCat, saveFigs);

        % Stats for generic categories
        if strcmp(whichCat,'opto')
            % AUC + negative peak + time-to-negative-peak
            runStats_Generic(R, experiments, subgroups, whichCat, rootFolder, true);
        else
            % AUC + pos/neg peaks
            runStats_Generic(R, experiments, subgroups, whichCat, rootFolder, false);
        end
end
end

%% ===== Overlay helpers (STIM) =====
function overlayStimNE(ax, Dcell, experiments, cbvCols, neCols, whichPanel, ylimLeft, ylimRight, axisColorLeft, axisColorRight)
hold(ax,'on');
anyPlotted = false;

% LEFT: CBV
yyaxis(ax,'left');
for e = 1:numel(experiments)
    P = Dcell{e}.(whichPanel);
    if isempty(P) || (isempty(P.CBV_NE) && isempty(P.NE)), continue, end
    t = buildTimeVec30(P.CBV_NE, P.NE);
    [mCBV_NE, cCBV_NE] = meanCI(P.CBV_NE);
    if ~isempty(mCBV_NE)
        ciPatch(ax, t, cCBV_NE, cbvCols(e,:), 0.20);
        plot(ax, t, mCBV_NE, '-', 'LineWidth',2, 'Color', cbvCols(e,:));
        anyPlotted = true;
    end
end
ylabel(ax,'\DeltaF/F (%)'); ax.YAxis(1).Color = axisColorLeft; % dark red

% RIGHT: NE-GFP
yyaxis(ax,'right');
for e = 1:numel(experiments)
    P = Dcell{e}.(whichPanel);
    if isempty(P) || (isempty(P.CBV_NE) && isempty(P.NE)), continue, end
    t = buildTimeVec30(P.CBV_NE, P.NE);
    [mNE, cNE] = meanCI(P.NE);
    if ~isempty(mNE)
        ciPatch(ax, t, cNE, neCols(e,:), 0.15);
        plot(ax, t, mNE, '-', 'LineWidth',2, 'Color', neCols(e,:));
        anyPlotted = true;
    end
end
ylabel(ax,'\DeltaF/F (%)'); ax.YAxis(2).Color = axisColorRight; % dark green

if ~anyPlotted
    axis(ax,'off'); title(ax,[whichPanel ' (no data)']);
else
    xlim(ax, [-5 15]); axis(ax,'square');
    drawStimBandUsingCurrent(ax, 0, 1); % limit-safe band
end
box(ax,'off'); set(ax,'TickDir','out');

% apply & lock y-lims for both sides
lockBothYLimits(ax, ylimLeft, ylimRight);
end

function lockBothYLimits(ax, ylimLeft, ylimRight)
% Apply provided y-lims (if any), otherwise lock autoscaled limits, on both yyaxes.

% LEFT (CBV)
yyaxis(ax,'left');
if ~isempty(ylimLeft)
    ylim(ax, ylimLeft);
else
    ylim(ax, ylim(ax));  % re-set to lock current autoscale
end
set(ax,'YLimMode','manual');  % lock left

% RIGHT (GFP)
yyaxis(ax,'right');
if ~isempty(ylimRight)
    ylim(ax, ylimRight);
else
    ylim(ax, ylim(ax));
end
set(ax,'YLimMode','manual');  % lock right
end


function addComparisonLegend(f, experiments)
% Legend with BOTH signals per experiment (solid lines).
% - Column 1: CBV (left axis, red family)
% - Column 2: GFP (right axis, green family)
% - Labels are ONLY experiment names (duplicated per row).

Nexp = max(1, numel(experiments));
cbvCols = cbvDistinct(Nexp);                           % no overrides
neCols  = familyPalette(0.33, Nexp, [0.60,1.00], [0.55,0.98], 0.22);

% Host axes
ax = findobj(f,'Type','axes');
if isempty(ax), return; end
ax = ax(1); hold(ax,'on');

% Build dummy handles in pairs: [CBV_i, GFP_i] for each experiment
H = gobjects(0);
Lbl = {};
for e = 1:Nexp
    h1 = plot(ax, nan, nan, '-', 'LineWidth', 2, 'Color', cbvCols(e,:), 'HandleVisibility','on');
    h2 = plot(ax, nan, nan, '-', 'LineWidth', 2, 'Color', neCols(e,:),  'HandleVisibility','on');
    H(end+1:end+2) = [h1 h2]; %#ok<AGROW>
    Lbl{end+1} = experiments{e}; %#ok<AGROW>
    Lbl{end+1} = experiments{e}; %#ok<AGROW>
end

Lg = legend(ax, H, Lbl, 'Location','best', 'NumColumns', 2);
set(Lg, 'Box','off', 'AutoUpdate','off');
try
    Lg.Title.String = 'CBV (left)        |        GFP (right)';
end
end


function finishAndSaveFigure(f, rootFolder, experiments, ttl, whichCat, saveFigs)
outDir = fullfile(rootFolder, 'comparison figures');
if ~exist(outDir,'dir')
    mkdir(outDir);
end
base = sprintf('%s_Compare_%s', char(ttl), strjoin(experiments,'_vs_'));
set(f,'Renderer','opengl');

if strcmpi(saveFigs,'y')
    if ~exist(outDir,'dir'), mkdir(outDir); end
    savefig(f, fullfile(outDir, [base '.fig']));

    % Robust PDF save (prefers exportgraphics; falls back to print)
    pdfPath = fullfile(outDir, [base '.pdf']);
    if exist('exportgraphics','file') == 2
        exportgraphics(f, pdfPath, 'ContentType','vector', 'BackgroundColor','white');
    else
        set(f,'PaperPositionMode','auto');  % ensure print respects on-screen size
        print(f, pdfPath, '-dpdf','-bestfit','-painters');
    end
    fprintf('Saved figure to: %s\n', pdfPath);
end

close(f); % close after saving
end

%% ===== Stats: STIM (AUC + pos/neg peaks) =====
function runStats_STIM(Dcell, experiments, whichCat, rootFolder)
panels = {'Ipsi','Contra','Auditory'};
for p = 1:numel(panels)
    Pname = panels{p};
    T = table(); % Condition, Mouse, Signal, Metric, Value
    for e = 1:numel(experiments)
        P = Dcell{e}.(Pname);
        if isempty(P), continue; end
        Fs = 30; t = buildTimeVec30(P.CBV_NE, P.NE);
        if isempty(t), continue; end
        idx = find(t >= 0 & t <= 10); if isempty(idx), continue; end

        if ~isempty(P.CBV_NE)
            [rows, aucV, posPk, negPk, ~] = computeEventMetrics(P.CBV_NE, idx, Fs, t, false);
            T = addMetricRows(T, experiments{e}, P.MouseIDs_CBV, 'CBV_NE', rows, aucV, posPk, negPk, []);
        end
        if ~isempty(P.NE)
            [rows, aucV, posPk, negPk, ~] = computeEventMetrics(P.NE, idx, Fs, t, false);
            T = addMetricRows(T, experiments{e}, P.MouseIDs_NE, 'NE_GFP', rows, aucV, posPk, negPk, []);
        end
    end
    if ~isempty(T)
        runAndSaveGLME_AllMetrics(T, whichCat, Pname, rootFolder, experiments);
    end
end
end

%% ===== Stats: Generic (WHISK/MOVEMENT/OPTO) =====
function runStats_Generic(Rcell, experiments, subgroups, whichCat, rootFolder, isOpto)
for i = 1:numel(subgroups)
    sg = subgroups{i};
    T = table(); % Condition, Mouse, Signal, Metric, Value
    for e = 1:numel(experiments)
        Ri = Rcell{e};
        mice = fieldnames(Ri);
        [CBV_NEraw, NEraw, ~, mouseIDs_CBV, mouseIDs_NE] = collectGenericNested_NEonly_withMouse(Ri, mice, sg); %#ok<ASGLU>
        Fs = 30; t = buildTimeVec30(CBV_NEraw, NEraw);
        if isempty(t), continue; end
        idx = find(t >= 0 & t <= 10); if isempty(idx), continue; end

        if ~isempty(CBV_NEraw)
            [rows, aucV, posPk, negPk, tNeg] = computeEventMetrics(CBV_NEraw, idx, Fs, t, isOpto);
            T = addMetricRows(T, experiments{e}, mouseIDs_CBV, 'CBV_NE', rows, aucV, posPk, negPk, tNeg);
        end
        if ~isempty(NEraw)
            [rows, aucV, posPk, negPk, tNeg] = computeEventMetrics(NEraw, idx, Fs, t, isOpto);
            T = addMetricRows(T, experiments{e}, mouseIDs_NE, 'NE_GFP', rows, aucV, posPk, negPk, tNeg);
        end
    end
    if ~isempty(T)
        runAndSaveGLME_AllMetrics(T, whichCat, sg, rootFolder, experiments);
    end
end
end

%% ===== Metric computation & GLME dispatcher =====
function [nRows, aucAbs, posPeak, negPeak, tNegPeak] = computeEventMetrics(X, idx, Fs, t, wantTimeToNeg)
% X: events x samples
nRows = size(X,1);
dt = 1/max(1,Fs);
Xw = X(:, idx);

% |AUC|
aucAbs = trapz(abs(Xw), 2) * dt;

% peaks
[posPeak, ~] = max(Xw, [], 2);
[negPeak, iMin] = min(Xw, [], 2);

if wantTimeToNeg
    tWin = t(idx);
    tNegPeak = tWin(max(1,min(iMin, numel(tWin))));
else
    tNegPeak = NaN(size(negPeak));
end
end

function T = addMetricRows(T, conditionName, mouseIDs, signalName, nRows, aucVals, posPk, negPk, tNeg)
% Builds tall table: rows per metric per event
cond = repmat(string(conditionName), nRows, 1);
sig  = repmat(string(signalName),  nRows, 1);
if isempty(mouseIDs)
    mouseIDs = repmat("unknown", nRows, 1);
else
    mouseIDs = string(mouseIDs(:));
    if numel(mouseIDs)==1, mouseIDs = repmat(mouseIDs, nRows, 1); end
end

% Always add AUC
T = [T; table(cond, mouseIDs, sig, repmat("AUC",nRows,1), double(aucVals(:)), ...
    'VariableNames', {'Condition','Mouse','Signal','Metric','Value'})];

% For OPTO case, tNeg is valid; for others it's NaN
if ~all(isnan(tNeg))
    T = [T; table(cond, mouseIDs, sig, repmat("NegPeak",nRows,1), double(negPk(:)), ...
        'VariableNames', {'Condition','Mouse','Signal','Metric','Value'})];
    T = [T; table(cond, mouseIDs, sig, repmat("TimeToNegPeak",nRows,1), double(tNeg(:)), ...
        'VariableNames', {'Condition','Mouse','Signal','Metric','Value'})];
else
    % For non-opto include pos+neg peaks
    T = [T; table(cond, mouseIDs, sig, repmat("PosPeak",nRows,1), double(posPk(:)), ...
        'VariableNames', {'Condition','Mouse','Signal','Metric','Value'})];
    T = [T; table(cond, mouseIDs, sig, repmat("NegPeak",nRows,1), double(negPk(:)), ...
        'VariableNames', {'Condition','Mouse','Signal','Metric','Value'})];
end
end

function runAndSaveGLME_AllMetrics(Tall, whichCat, subgroupName, rootFolder, experiments)
% Split by Signal and Metric, run GLME: Value ~ 1 + Condition + (1|Mouse)
outDir = fullfile(rootFolder, 'comparison figures');
if ~exist(outDir,'dir'), mkdir(outDir); end
Tall.Condition = categorical(Tall.Condition, experiments);
Tall.Mouse     = categorical(Tall.Mouse);
sigCats   = categories(categorical(Tall.Signal));
metCats   = categories(categorical(Tall.Metric));
txtOut = fullfile(outDir, sprintf('GLME_%s_%s.txt', char(whichCat), matlab.lang.makeValidName(subgroupName)));
fid = fopen(txtOut,'w');
fprintf(fid, 'GLME results for %s — %s\n', upper(char(whichCat)), subgroupName);
for s = 1:numel(sigCats)
    for m = 1:numel(metCats)
        sig = sigCats{s};
        met = metCats{m};
        Ts = Tall(strcmp(Tall.Signal, sig) & strcmp(Tall.Metric, met), :);
        if height(Ts) < 3
            fprintf(fid,'\n[%s | %s] Not enough data for GLME.\n', sig, met);
            continue
        end
        try
            mdl = fitglme(Ts, 'Value ~ 1 + Condition + (1|Mouse)', 'Distribution','Normal','Link','Identity');
            fprintf(fid,'\nSignal: %s | Metric: %s\n', sig, met);
            fprintf(fid,'%s\n', evalc('disp(anova(mdl))'));
            fprintf(fid,'%s\n', evalc('disp(mdl.Coefficients)'));
        catch ME
            fprintf(fid,'\nSignal: %s | Metric: %s — GLME failed: %s\n', sig, met, ME.message);
        end
    end
end
fclose(fid);
fprintf('Saved GLME summary: %s\n', txtOut);
end

%% ===== Stim data builders (NE-only) =====
function D = buildStim_IpsiContra_nested_NEonly(R, mice)
D.Ipsi     = struct('CBV_NE',[],'NE',[],'MouseIDs_CBV',strings(0,1),'MouseIDs_NE',strings(0,1));
D.Contra   = D.Ipsi;
D.Auditory = D.Ipsi;
for i = 1:numel(mice)
    id = mice{i};
    [CBV_NE_i, NE_i] = collectStimNEside(R, id, 'RPadSol');
    D.Ipsi.CBV_NE = [D.Ipsi.CBV_NE; CBV_NE_i];
    D.Ipsi.NE     = [D.Ipsi.NE;     NE_i];
    D.Ipsi.MouseIDs_CBV = [D.Ipsi.MouseIDs_CBV; repmat(string(id), size(CBV_NE_i,1), 1)];
    D.Ipsi.MouseIDs_NE  = [D.Ipsi.MouseIDs_NE;  repmat(string(id), size(NE_i,1), 1)];

    [CBV_NE_c, NE_c] = collectStimNEside(R, id, 'LPadSol');
    D.Contra.CBV_NE = [D.Contra.CBV_NE; CBV_NE_c];
    D.Contra.NE     = [D.Contra.NE;     NE_c];
    D.Contra.MouseIDs_CBV = [D.Contra.MouseIDs_CBV; repmat(string(id), size(CBV_NE_c,1), 1)];
    D.Contra.MouseIDs_NE  = [D.Contra.MouseIDs_NE;  repmat(string(id), size(NE_c,1), 1)];

    if isfield(R,id) && isfield(R.(id),'AudSol')
        [CBV_NE_a, NE_a] = pullNEonlyNested(R.(id).AudSol);
        D.Auditory.CBV_NE = [D.Auditory.CBV_NE; CBV_NE_a];
        D.Auditory.NE     = [D.Auditory.NE;     NE_a];
        D.Auditory.MouseIDs_CBV = [D.Auditory.MouseIDs_CBV; repmat(string(id), size(CBV_NE_a,1), 1)];
        D.Auditory.MouseIDs_NE  = [D.Auditory.MouseIDs_NE;  repmat(string(id), size(NE_a,1), 1)];
    end
end
end

function [CBV_NE, NEraw] = collectStimNEside(R, id, solNE)
CBV_NE=[]; NEraw=[];
if ~isfield(R,id), return; end
if isfield(R.(id), solNE)
    [CBV_NE_side, NE_side] = pullNEonlyNested(R.(id).(solNE));
    CBV_NE = [CBV_NE; CBV_NE_side];
    NEraw  = [NEraw;  NE_side];
end
end

function [CBV_NE, NEraw] = pullNEonlyNested(Ssol)
sg = chooseSubgroup(Ssol);
CBV_NE=[]; NEraw=[];
if sg == "", return; end
SS = Ssol.(sg);
CBV_NE = getMatrixAnyCBV(SS,'P_NE');
NEraw  = getMatrixAnyGFP(SS,'P_NE');
end

function sg = chooseSubgroup(Ssol)
fns = string(fieldnames(Ssol));
idx = find(strcmpi(fns,'All'),1,'first');
if ~isempty(idx)
    sg = fns(idx);
    return
end
sg = "";
for k = 1:numel(fns)
    name = fns{k};
    if hasAnyLeafDeep(Ssol.(name))
        sg = name;
        return
    end
end
end

%% ===== Generic collectors (NE-only) =====
function [CBV_NEraw, NEraw, Pupilraw] = collectGenericNested_NEonly(R, mice, subgroup)
CBV_NEraw=[]; NEraw=[]; Pupilraw=[];
for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    SS = R.(id).(subgroup);
    CBV_NEraw  = stackIfAny(CBV_NEraw,  getMatrixAnyCBV(SS,'P_NE'));
    NEraw      = stackIfAny(NEraw,      getMatrixAnyGFP(SS,'P_NE'));
    Pupilraw   = stackIfAny(Pupilraw,   getMatrixAnyPupil(SS));
end
end

function [CBV_NEraw, NEraw, Pupilraw, mouseIDs_CBV, mouseIDs_NE] = collectGenericNested_NEonly_withMouse(R, mice, subgroup)
CBV_NEraw=[]; NEraw=[]; Pupilraw=[]; mouseIDs_CBV=string([]); mouseIDs_NE=string([]);
for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    SS = R.(id).(subgroup);
    Xc = getMatrixAnyCBV(SS,'P_NE');
    Xn = getMatrixAnyGFP(SS,'P_NE');
    if ~isempty(Xc)
        CBV_NEraw  = stackIfAny(CBV_NEraw,  Xc);
        mouseIDs_CBV = [mouseIDs_CBV; repmat(string(id), size(Xc,1), 1)];
    end
    if ~isempty(Xn)
        NEraw      = stackIfAny(NEraw, Xn);
        mouseIDs_NE = [mouseIDs_NE; repmat(string(id), size(Xn,1), 1)];
    end
    Pupilraw = stackIfAny(Pupilraw, getMatrixAnyPupil(SS));
end
end

%% ===== Subgroup discovery & “has data” =====
function subgroups = listSubgroupsPresent(R, mice)
keep = string([]);
for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id), continue; end
    fns = fieldnames(R.(id));
    for k = 1:numel(fns)
        fn = string(fns{k});
        val = R.(id).(fns{k});
        if isstruct(val) && hasAnyLeafDeep(val)
            keep(end+1) = fn;
        end
    end
end
bad = lower(string({'timevector','tvec','fs','params','meta','notes','info'}));
subgroups = unique(cellstr(keep(~ismember(lower(keep), bad))));
end

function tf = hasAnyLeafDeep(S)
tf = false;
if ~isstruct(S), return; end
try
    tf = ~isempty(getMatrixAnyCBV(S,'P_NE'))  || ...
         ~isempty(getMatrixAnyGFP(S,'P_NE'))  || ...
         ~isempty(getMatrixAnyPupil(S));
catch
    tf = false;
end
end

function tf = hasAnyPanel(P)
% True if the panel struct has any NE-CBV or NE-GFP trials
tf = false;
if ~isstruct(P), return; end
if isfield(P,'CBV_NE') && ~isempty(P.CBV_NE), tf = true; end
if isfield(P,'NE')     && ~isempty(P.NE),     tf = true; end
end

%% ===== Robust leaf getters =====
function M = getMatrixAnyCBV(S, hemiTag)
M = [];
M = tryLeaves( getfield_safe(S, {'CBV', hemiTag}) );
if ~isempty(M), return; end
flatName = ['CBV_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName)); if ~isempty(M), return; end
end
fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'CBV', hemiTag})); if ~isempty(M), return; end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName)); if ~isempty(M), return; end
        end
    end
end
end

function M = getMatrixAnyGFP(S, hemiTag)
M = [];
M = tryLeaves( getfield_safe(S, {'GFP', hemiTag}) );
if ~isempty(M), return; end
flatName = ['GFP_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName)); if ~isempty(M), return; end
end
fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'GFP', hemiTag})); if ~isempty(M), return; end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName)); if ~isempty(M), return; end
        end
    end
end
end

function M = getMatrixAnyPupil(S)
M = [];
if ~isstruct(S), return; end
% hierarchical
M = tryLeaves(getfield_safe(S, {'Pupil','zDiameter'})); if ~isempty(M), return; end
M = tryLeaves(getfield_safe(S, {'Pupil','Diameter'}));  if ~isempty(M), return; end
% flat
if isfield(S, 'Pupil_zDiameter'), M = tryLeaves(S.Pupil_zDiameter); if ~isempty(M), return; end, end
if isfield(S, 'Pupil_Diameter'),  M = tryLeaves(S.Pupil_Diameter);  if ~isempty(M), return; end, end
% wrappers
fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if ~isstruct(val), continue; end
    M = tryLeaves(getfield_safe(val, {'Pupil','zDiameter'})); if ~isempty(M), return; end
    M = tryLeaves(getfield_safe(val, {'Pupil','Diameter'}));  if ~isempty(M), return; end
    if isfield(val, 'Pupil_zDiameter'), M = tryLeaves(val.Pupil_zDiameter); if ~isempty(M), return; end, end
    if isfield(val, 'Pupil_Diameter'),  M = tryLeaves(val.Pupil_Diameter);  if ~isempty(M), return; end, end
end
end

function node = getfield_safe(S, path)
node = [];
if ~isstruct(S), return; end
node = S;
for i = 1:numel(path)
    p = path{i};
    if ~isfield(node, p), node = []; return; end
    node = node.(p);
end
end

function M = tryLeaves(node)
M = [];
if isempty(node) || ~isstruct(node), return; end
order = {'Zeroed','Raw','Mean','Std','StD','NormData','data','normData','raw'};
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

function Xev = orientEventsBySamples(X)
[s1,s2] = size(X);
isSample1 = abs(s1 - 900) <= 3 || abs(s1 - 901) <= 3 || abs(s1 - 899) <= 3;
isSample2 = abs(s2 - 900) <= 3 || abs(s2 - 901) <= 3 || abs(s2 - 899) <= 3;
if isSample1 && ~isSample2
    Xev = X.'; else
    if ~isSample1 && isSample2
        Xev = X;
    else
        if s1 > s2, Xev = X.'; else, Xev = X; end
    end
end
end

%% ===== misc utils =====
function out = stackIfAny(out, M)
if isempty(M), return; end
if isvector(M), out = [out; M(:).']; else, out = [out; M]; end
end

function [ok,R] = loadResults(path, varname)
ok = false; R = struct();
if ~exist(path,'file'), warning('Missing %s', path); return; end
S = load(path);
if isfield(S, varname), R = S.(varname); ok = true; return; end
fns = fieldnames(S);
for i=1:numel(fns)
    v = S.(fns{i});
    if isstruct(v), R = v; ok = true; return; end
end
warning('No struct variable found in %s.', path);
end

function t = buildTimeVec30(varargin)
Fs = 30; N = 0;
for k = 1:numel(varargin)
    M = varargin{k}; if ~isempty(M), N = size(M,2); break; end
end
if N==0, t = []; else, t = (0:(N-1))/Fs - 15; end
end

function [mu, yCI] = meanCI(X)
if isempty(X), mu=[]; yCI=[]; return; end
mu  = mean(X,1);
sem = std(X,0,1) / max(1,sqrt(size(X,1)));
ci  = tinv([0.025 0.975], max(1,size(X,1)-1));
yCI = [mu + ci(1)*sem; mu + ci(2)*sem];
end

function ciPatch(ax, t, yCI, colorRGB, alphaVal)
if isempty(yCI), return; end
patch('Parent',ax, 'XData',[t fliplr(t)], 'YData',[yCI(1,:) fliplr(yCI(2,:))], ...
      'FaceColor',colorRGB, 'FaceAlpha',alphaVal, 'EdgeColor','none', ...
      'HitTest','off','PickableParts','none', 'Clipping','on');
end

function drawStimBandUsingCurrent(ax, x0, x1)
% Draw a grey band from x0..x1 WITHOUT changing either yyaxis limits.
% Capture and lock both sides' limits
yyaxis(ax,'left');   ylL = ylim(ax); set(ax,'YLimMode','manual');  % lock left
yyaxis(ax,'right');  ylR = ylim(ax); set(ax,'YLimMode','manual');  % lock right
% Use the combined vertical span to size the patch and draw on LEFT
ymin = min(ylL(1), ylR(1)); ymax = max(ylL(2), ylR(2));
yyaxis(ax,'left');
patch('Parent',ax, 'XData',[x0 x1 x1 x0], 'YData',[ymin ymin ymax ymax], ...
      'FaceColor',[0.6 0.6 0.6], 'FaceAlpha',0.15, 'EdgeColor','none', ...
      'HitTest','off','PickableParts','none', 'Clipping','on');
% Restore both sides' limits (in case the patch nudged autoscale internally)
ylim(ax, ylL); yyaxis(ax,'right'); ylim(ax, ylR);
end

function v = normalizeYArg(v)
% convert 'auto' -> []; leave numeric [min max] untouched
if isstring(v) || ischar(v)
    if strcmpi(char(v),'auto'), v = []; end
end
end

function out = intersectAll(listOfLists)
out = listOfLists{1};
for k=2:numel(listOfLists)
    out = intersect(out, listOfLists{k});
end
end

%% ===== Palette generators =====
function cols = familyPalette(baseHue, N, satRange, valRange, hueSpan)
% FAMILYPALETTE — generate N distinct RGB colors around a base hue by
% spreading hue (±hueSpan/2), saturation, and value.
% baseHue  in [0,1] (0=red, 1/3=green), satRange/valRange = [min max], hueSpan ~ 0.1–0.25
% Returns N×3 RGB (0..1)

if N <= 1
    cols = hsv2rgb([baseHue, max(satRange), max(valRange)]);
    return
end

phi = 0.61803398875;   % golden step for separation
cols = zeros(N,3);
for k = 1:N
    t = (k-1)/max(1,N-1);           % 0..1
    a = mod(k*phi,1);
    % Hue: small arc around base
    h = baseHue + (a - 0.5)*hueSpan; 
    h = h - floor(h);                % wrap into [0,1]
    % Saturation / Value: span ranges (opposite trends to increase contrast)
    s = satRange(1) + (1 - t)*(satRange(2) - satRange(1));   % higher sat earlier
    v = valRange(1) + t*(valRange(2) - valRange(1));         % brighter later
    cols(k,:) = hsv2rgb([h s v]);
end
end

function cols = cbvDistinct(N)
% CBVDISTINCT — strongly separated "red family" RGBs (solid lines only).
% Ordered to maximize perceptual distance between consecutive picks.

% Curated palette (0..1 RGB)
base = [
    0.55 0.00 0.00;  % 1 maroon (dark red)
    1.00 0.35 0.00;  % 2 orange-red (very bright, not used for axis)
    0.70 0.00 0.40;  % 3 wine (magenta-leaning red)
    0.80 0.35 0.00;  % 4 burnt orange
    0.60 0.15 0.10;  % 5 brick
    0.95 0.30 0.30;  % 6 coral red
    0.65 0.00 0.25;  % 7 claret
    0.88 0.12 0.12;  % 8 crimson
    0.75 0.25 0.25;  % 9 rosewood
    0.98 0.45 0.10;  % 10 orange-red (lighter variant)
];

% Pick order to keep adjacent selections far apart
order = [1 6 3 10 5 2 7 4 9 8];  % covers all 10 distinctly

M = numel(order);
if N <= M
    cols = base(order(1:N), :);
    return
end

% If more than 10 experiments, rotate each cycle to avoid near neighbors
cols = zeros(N,3);
k = 0; cyc = 0;
while k < N
    remaining = N - k;
    take = min(M, remaining);
    idx = circshift(order, cyc);
    cols(k+(1:take), :) = base(idx(1:take), :);
    k = k + take;
    cyc = cyc + 1;
end
end

