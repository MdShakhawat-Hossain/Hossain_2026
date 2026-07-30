function PlotCrossCorrelation_Population_MultiExp(rootFolder, saveFigs, expNames, expAnimalIDs)
% Overlay population xcorr (mean ±95% CI) across experiments, with
% Awake & Asleep in the SAME figure (solid lines).
%
% Rules:
% - For each comparison, a state (Awake/Asleep) is plotted ONLY IF
%   **every experiment** has data for that state & comparison.
% - Stats (KW + Dunn–Šidák) also run only when all experiments contribute.
%
% Folder layout per experiment:
%   <rootFolder>/<expName>/cross_correlation_fullfile.mat
%
% Inputs
%   rootFolder   : base path
%   saveFigs     : true/false to save .fig/.pdf + CSV stats
%   expNames     : 1xE cellstr, e.g. {'saline','Atipamezole','Trazodone'}
%   expAnimalIDs : 1xE cell; each cell is a cellstr of animal IDs in that experiment

arguments
    rootFolder (1,1) string
    saveFigs (1,1) logical
    expNames (1,:) cell
    expAnimalIDs (1,:) cell
end
assert(numel(expNames)==numel(expAnimalIDs), 'expNames and expAnimalIDs must match length.');

% ----- config -----
states      = {'Awake','Asleep'};
comparisons = {'NE_CBV','ACh_CBV','Pupil_CBV','Pupil_NE','Pupil_ACh'};
titleMap = containers.Map( ...
    {'NE_CBV','ACh_CBV','Pupil_CBV','Pupil_NE','Pupil_ACh'}, ...
    {'NE – CBV','ACh – CBV','Pupil – CBV','Pupil – NE','Pupil – ACh'} );

% Color families generated for ANY number of experiments:
awakeBase  = [0.12 0.85 0.45];   % blue family base [0.12 0.45 0.85];
asleepBase = [0.80 0.20 0.05];   % magenta/pink family base [0.80 0.20 0.55];
awakeColors  = makeColorFamily(awakeBase , numel(expNames));   % E-by-3
asleepColors = makeColorFamily(asleepBase, numel(expNames));   % E-by-3
awakeAlpha  = 0.20;   % CI face alpha
asleepAlpha = 0.16;

% ----- load per-experiment, per-animal curves -----
% store(e).(state).(comparison) = struct('lags',[],'xcMean',[],'animal',id)
store = struct();
for e = 1:numel(expNames)
    expName = expNames{e};
    animals = expAnimalIDs{e};
    matPath = fullfile(rootFolder, expName, 'cross_correlation_fullfile.mat');
    if ~exist(matPath,'file')
        warning('Missing MAT for experiment %s: %s', expName, matPath);
        continue
    end
    S = load(matPath,'cross_correlation_fullfile');
    if ~isfield(S,'cross_correlation_fullfile')
        warning('cross_correlation_fullfile missing in %s', matPath);
        continue
    end
    CC = S.cross_correlation_fullfile;

    for si = 1:numel(states)
        st = states{si};
        for ci = 1:numel(comparisons)
            cname = comparisons{ci};
            store(e).(st).(cname) = struct('lags',{},'xcMean',{},'animal',{});
        end
    end

    for a = 1:numel(animals)
        id = animals{a};
        if ~isfield(CC, id), continue; end
        for si = 1:numel(states)
            st = states{si};
            if ~isfield(CC.(id), st), continue; end
            for ci = 1:numel(comparisons)
                cname = comparisons{ci};
                if ~isfield(CC.(id).(st), cname), continue; end
                entry = CC.(id).(st).(cname);
                if ~isfield(entry,'lags_s') || ~isfield(entry,'meanXc') || isempty(entry.meanXc)
                    continue;
                end
                ds.lags   = entry.lags_s(:);
                ds.xcMean = entry.meanXc(:);
                if numel(ds.lags) ~= numel(ds.xcMean) || numel(ds.lags) < 3
                    continue;
                end
                ds.animal = id;
                store(e).(st).(cname)(end+1) = ds; %#ok<AGROW>
            end
        end
    end
end

% ----- build experiment-level population curves (overlap grids) -----
% expCurves(e).(state).(comparison) = struct('tGrid',[],'mu',[],'se',[],'N',[])
expCurves = struct();
for e = 1:numel(expNames)
    for si = 1:numel(states)
        st = states{si};
        for ci = 1:numel(comparisons)
            cname = comparisons{ci};
            if e>numel(store) || ~isfield(store(e),st) || ~isfield(store(e).(st),cname)
                expCurves(e).(st).(cname) = struct('tGrid',[],'mu',[],'se',[],'N',0);
                continue
            end
            D = store(e).(st).(cname);
            if isempty(D)
                expCurves(e).(st).(cname) = struct('tGrid',[],'mu',[],'se',[],'N',0);
                continue
            end
            [tGrid, Y] = buildCommonGrid(D);           % intersection grid, median dt
            if isempty(tGrid)
                expCurves(e).(st).(cname) = struct('tGrid',[],'mu',[],'se',[],'N',0);
                continue
            end
            mu = nanmean(Y,1);
            N  = sum(isfinite(Y),1);
            se = nanstd(Y,[],1)/sqrt(max(N,1));
            expCurves(e).(st).(cname) = struct('tGrid',tGrid,'mu',mu,'se',se,'N',max(N));
        end
    end
end

% ----- ONE figure: Awake (blue family) & Asleep (magenta family) in same subplot -----
f = figure('Color','w','Position',[80 80 1350 720], 'Name','Population xcorr (Awake & Asleep together)');
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

for ci = 1:numel(comparisons)
    cname = comparisons{ci};
    nexttile; hold on
    legendH = []; legendT = {};

    % check availability flags across experiments for each state
    awakeOK  = all(arrayfun(@(e) hasCurve(expCurves,e,'Awake', cname), 1:numel(expNames)));
    asleepOK = all(arrayfun(@(e) hasCurve(expCurves,e,'Asleep',cname), 1:numel(expNames)));

    % If neither state available across all experiments -> show message
    if ~awakeOK && ~asleepOK
        text(0.5,0.5,'No data across ALL experiments','HorizontalAlignment','center');
        formatAxes; title(titleMap(cname)); continue
    end

    % Awake plots (only if ALL experiments have it)
    if awakeOK
        for e = 1:numel(expNames)
            Cw = expCurves(e).Awake.(cname);
            col = awakeColors(e,:);
            lo = Cw.mu - 1.96*Cw.se; hi = Cw.mu + 1.96*Cw.se;
            [xp,yp] = safeFillCI(Cw.tGrid(:), lo(:), hi(:));
            if ~isempty(xp), fill(xp,yp,col,'FaceAlpha',awakeAlpha,'EdgeColor','none'); end
            h = plot(Cw.tGrid, Cw.mu, 'LineWidth', 2.0, 'Color', col, 'LineStyle','-');
            legendH(end+1) = h; %#ok<AGROW>
            legendT{end+1} = sprintf('%s – Awake (N=%d)', expNames{e}, Cw.N); %#ok<AGROW>
        end
    end

    % Asleep plots (only if ALL experiments have it)
    if asleepOK
        for e = 1:numel(expNames)
            Cs = expCurves(e).Asleep.(cname);
            col = asleepColors(e,:);
            lo = Cs.mu - 1.96*Cs.se; hi = Cs.mu + 1.96*Cs.se;
            [xp,yp] = safeFillCI(Cs.tGrid(:), lo(:), hi(:));
            if ~isempty(xp), fill(xp,yp,col,'FaceAlpha',asleepAlpha,'EdgeColor','none'); end
            h = plot(Cs.tGrid, Cs.mu, 'LineWidth', 2.0, 'Color', col, 'LineStyle','-');
            legendH(end+1) = h; %#ok<AGROW>
            legendT{end+1} = sprintf('%s – Asleep (N=%d)', expNames{e}, Cs.N); %#ok<AGROW>
        end
    end

    formatAxes; title(titleMap(cname));
    if ~isempty(legendH), legend(legendH,legendT,'Location','best'); legend boxoff; end
end
% sixth tile filler
nexttile; axis off
sgtitle('Population cross-correlation (mean \pm 95% CI) — Awake (blue family) & Asleep (magenta family)');

% ----- Stats: run ONLY when all experiments have that state for the comparison -----
summaryRows = {};   % per-animal peaks
kwRows = {};        % KW p-values
postRows = {};      % Dunn–Šidák posthoc rows

for si = 1:numel(states)
    st = states{si};
    for ci = 1:numel(comparisons)
        cname = comparisons{ci};

        % Only proceed if ALL experiments have this state for this comparison
        stateOK = all(arrayfun(@(e) hasCurve(expCurves,e,st,cname), 1:numel(expNames)));
        if ~stateOK
            % record NA line for transparency
            kwRows(end+1,1:4) = {st, cname, NaN, NaN}; %#ok<AGROW>
            continue
        end

        % Gather per-animal peaks (interp to each experiment's grid)
        values = []; lags = []; groups = {}; animalsList = {};
        for e = 1:numel(expNames)
            if e>numel(store) || ~isfield(store(e),st) || ~isfield(store(e).(st),cname), stateOK=false; break; end
            D = store(e).(st).(cname);
            if isempty(D), stateOK=false; break; end
            Cexp = expCurves(e).(st).(cname);
            if isempty(Cexp.tGrid), stateOK=false; break; end

            anyAnimal=false;
            for k = 1:numel(D)
                t = D(k).lags(:); y = D(k).xcMean(:);
                if numel(t)<3 || numel(y)~=numel(t), continue; end
                yi = interp1(t, y, Cexp.tGrid, 'linear', NaN);
                if all(~isfinite(yi)), continue; end
                [pk, idx] = max(yi); pkLag = Cexp.tGrid(idx);
                values(end+1,1) = pk;      %#ok<AGROW>
                lags(end+1,1)   = pkLag;   %#ok<AGROW>
                groups{end+1,1} = expNames{e}; %#ok<AGROW>
                animalsList{end+1,1} = D(k).animal; %#ok<AGROW>
                summaryRows(end+1,1:6) = {st, cname, expNames{e}, D(k).animal, pk, pkLag}; %#ok<AGROW>
                anyAnimal = true;
            end
            if ~anyAnimal, stateOK=false; break; end
        end
        if ~stateOK
            kwRows(end+1,1:4) = {st, cname, NaN, NaN}; %#ok<AGROW>
            continue
        end

        % Need >= 2 groups and >= 3 total samples
        if numel(unique(groups)) >= 2 && numel(values) >= 3
            % Peak VALUE
            try
                [pV,~,statsV] = kruskalwallis(values,groups,'off');
                postV = multcompare(statsV,'CType','dunn-sidak','Display','off');
            catch
                pV = NaN; postV = nan(0,6);
            end
            % Peak LAG
            try
                [pL,~,statsL] = kruskalwallis(lags,groups,'off');
                postL = multcompare(statsL,'CType','dunn-sidak','Display','off');
            catch
                pL = NaN; postL = nan(0,6);
            end
        else
            pV = NaN; pL = NaN; postV = nan(0,6); postL = nan(0,6);
        end

        kwRows(end+1,1:4) = {st, cname, pV, pL}; %#ok<AGROW>
        if ~isempty(postV), addBlock(postRows, st, cname, 'PeakValue', postV); end
        if ~isempty(postL), addBlock(postRows, st, cname, 'PeakLag',   postL); end
    end
end

% ----- save -----
outDir = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
if ~exist(outDir,'dir'), mkdir(outDir); end
if saveFigs
    figPath = fullfile(outDir, 'CrossCorr_Population_AllStates_SolidColors_Filtered.fig');
    pdfPath = fullfile(outDir, 'CrossCorr_Population_AllStates_SolidColors_Filtered.pdf');
    saveas(f, figPath);
    set(f,'PaperPositionMode','auto');
    print(f, pdfPath, '-dpdf','-painters','-bestfit');
end

% Per-animal peaks table
if ~isempty(summaryRows)
    summaryTbl = cell2table(summaryRows, ...
        'VariableNames', {'State','Comparison','Experiment','AnimalID','PeakValue','PeakLag_s'});
    writetable(summaryTbl, fullfile(outDir,'CrossCorr_Peaks_PerAnimal.csv'));
end

% KW p-values per (state,comparison)
if ~isempty(kwRows)
    kwTbl = cell2table(kwRows, 'VariableNames', {'State','Comparison','KW_p_PeakValue','KW_p_PeakLag'});
    writetable(kwTbl, fullfile(outDir,'CrossCorr_KW_Pvalues.csv'));
end

% Posthoc table
if ~isempty(postRows)
    postTbl = cell2table(postRows, 'VariableNames', ...
        {'State','Comparison','Metric','GroupI','GroupJ','Lower','Delta','Upper','pValue'});
    writetable(postTbl, fullfile(outDir,'CrossCorr_Posthoc_DunnSidak.csv'));
end

disp('Population plots (filtered by availability) and stats complete.');
close all
end % === main ===


% ======================= helpers =======================

function tf = hasCurve(expCurves,e,st,cname)
tf = e<=numel(expCurves) && isfield(expCurves(e),st) && ...
     isfield(expCurves(e).(st),cname) && ~isempty(expCurves(e).(st).(cname).mu);
end

function C = makeColorFamily(baseRGB, N)
% Generate N shades in the same color family as baseRGB (row vector).
% Shades go from lighter to base (solid-line friendly).
baseRGB = baseRGB(:)'; baseRGB = max(0,min(1,baseRGB));
t = linspace(0.45, 1.00, N)';         % light -> base
light = 0.92*ones(1,3);               % light anchor
C = t.*baseRGB + (1-t).*light;        % linear mix in RGB
C = max(0,min(1,C));
end

function formatAxes
xline(0,'k:'); yline(0,'k:'); axis square; box off
xlabel('Lag (s)'); ylabel('xcorr (coeff)');
end

function addBlock(postRows, st, cname, metric, MC)
% MC columns: [i j lower delta upper p]
for r = 1:size(MC,1)
    postRows{end+1,1} = {st, cname, metric, MC(r,1), MC(r,2), MC(r,3), MC(r,4), MC(r,5), MC(r,6)}; %#ok<AGROW>
end
end

function [tGrid, Y] = buildCommonGrid(D)
% Build a common lag grid (intersection of supports) using median dt.

n = numel(D);
if n==0, tGrid=[]; Y=[]; return; end

mins = nan(n,1); maxs = nan(n,1); dts = nan(n,1);
for i = 1:n
    t = D(i).lags(:);
    mins(i) = min(t); maxs(i) = max(t);
    dt_i = median(diff(t)); dts(i) = abs(dt_i);
end

tmin = max(mins); tmax = min(maxs);
if ~isfinite(tmin) || ~isfinite(tmax) || tmax <= tmin
    tGrid = []; Y = []; return;
end

dt = median(dts(isfinite(dts) & dts>0));
if ~isfinite(dt) || dt<=0
    dt = min(dts(dts>0 & isfinite(dts)));
end
if ~isfinite(dt) || dt<=0
    tGrid = []; Y = []; return;
end

tGrid = tmin:dt:tmax;
Y = nan(n, numel(tGrid));
for i = 1:n
    t = D(i).lags(:); y = D(i).xcMean(:);
    if numel(t)>=3 && numel(y)==numel(t)
        Y(i,:) = interp1(t, y, tGrid, 'linear', NaN);
    end
end
end

function [xpoly, ypoly] = safeFillCI(x, lower, upper)
% Polygon for CI fill; guards NaNs, requires increasing x.
x = x(:); lower = lower(:); upper = upper(:);
v = isfinite(x) & isfinite(lower) & isfinite(upper);
x = x(v); lower = lower(v); upper = upper(v);
if numel(x) < 2, xpoly=[]; ypoly=[]; return; end
inc = [true; diff(x) > 0];
x = x(inc); lower = lower(inc); upper = upper(inc);
if numel(x) < 2, xpoly=[]; ypoly=[]; return; end
xpoly = [x; flipud(x)];
ypoly = [lower; flipud(upper)];
end
