function PlotCrossCorrelation_Population(rootFolder, saveFigs, FP_animalIDs)
% PlotCrossCorrelation_Population(rootFolder, saveFigs, FP_animalIDs)
% - Loads <rootFolder>/cross_correlation_fullfile.mat
% - Aggregates population mean ±95% CI across animals
% - States: Awake, Asleep; Comparisons: NE–CBV, ACh–CBV, Pupil–CBV, Pupil–NE, Pupil–ACh
% - Handles differing lag grids by interpolating to a common grid per comparison/state
%
% Inputs
%   rootFolder : path containing cross_correlation_fullfile.mat
%   saveFigs   : logical (true/false) to save .fig and .pdf to:
%                <rootFolder>/Summary Figures and Structures/MATLAB Analysis Figures/
%   FP_animalIDs : cellstr of animal IDs to include (missing animals skipped).

arguments
    rootFolder (1,1) string
    saveFigs (1,1) logical
    FP_animalIDs cell
end

matPath = fullfile(rootFolder,'cross_correlation_fullfile.mat');
if ~exist(matPath,'file')
    error('File not found: %s', matPath);
end
S = load(matPath,'cross_correlation_fullfile');
if ~isfield(S,'cross_correlation_fullfile')
    error('cross_correlation_fullfile struct missing in %s', matPath);
end
C = S.cross_correlation_fullfile;

% ---- configuration ----
states = {'Awake','Asleep'};
compOrder = {'NE_CBV','ACh_CBV','Pupil_CBV','Pupil_NE','Pupil_ACh'};
titleMap = containers.Map( ...
    {'NE_CBV','ACh_CBV','Pupil_CBV','Pupil_NE','Pupil_ACh'}, ...
    {'NE – CBV','ACh – CBV','Pupil – CBV','Pupil – NE','Pupil – ACh'} );
stateClr = struct('Awake',[0 119 190]/255, 'Asleep',[197 27 125]/255);

% ---- collect per-animal data ----
% dataStore(state).(comp) = struct array with fields: lags, xcMean, animal
for si = 1:numel(states)
    st = states{si};
    for ci = 1:numel(compOrder)
        cname = compOrder{ci};
        dataStore.(st).(cname) = struct('lags',{},'xcMean',{},'animal',{});
    end
end

for a = 1:numel(FP_animalIDs)
    id = FP_animalIDs{a};
    if ~isfield(C, id), continue; end
    for si = 1:numel(states)
        st = states{si};
        if ~isfield(C.(id), st), continue; end
        for ci = 1:numel(compOrder)
            cname = compOrder{ci};
            if ~isfield(C.(id).(st), cname), continue; end
            entry = C.(id).(st).(cname);
            if ~isfield(entry,'lags_s') || ~isfield(entry,'meanXc') || isempty(entry.meanXc)
                continue;
            end
            ds.lags   = entry.lags_s(:);
            ds.xcMean = entry.meanXc(:);
            if numel(ds.lags) ~= numel(ds.xcMean) || numel(ds.lags) < 3
                continue;
            end
            ds.animal = id;
            dataStore.(st).(cname)(end+1) = ds; %#ok<AGROW>
        end
    end
end

% ---- figure (no per-animal traces; only mean ±95% CI) ----
f = figure('Color','w','Position',[80 80 1350 720]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

for ci = 1:numel(compOrder)
    cname = compOrder{ci};
    nexttile; hold on

    legendHandles = []; legendText = {};

    % population overlays (Awake, Asleep)
    for si = 1:numel(states)
        st = states{si};
        D = dataStore.(st).(cname);
        if isempty(D)
            continue;
        end

        % build common grid over intersection; median dt
        [tGrid, Y] = buildCommonGrid(D);
        if isempty(tGrid), continue; end

        mu  = nanmean(Y,1);
        N   = sum(isfinite(Y),1);
        se  = nanstd(Y,[],1) ./ sqrt(max(N,1));
        lo  = mu - 1.96*se;
        hi  = mu + 1.96*se;

        % CI + mean only
        [xp, yp] = safeFillCI(tGrid(:), lo(:), hi(:));
        if ~isempty(xp)
            fill(xp, yp, stateClr.(st), 'FaceAlpha', 0.18, 'EdgeColor','none');
        end
        h = plot(tGrid, mu, 'LineWidth', 2.2, 'Color', stateClr.(st));
        legendHandles(end+1) = h; %#ok<AGROW>
        legendText{end+1} = sprintf('%s (N=%d)', st, max(N)); %#ok<AGROW>
    end

    xline(0,'k:'); yline(0,'k:');
    axis square; box off
    xlabel('Lag (s)'); ylabel('xcorr (coeff)');
    title(titleMap(cname));
    if ~isempty(legendHandles)
        legend(legendHandles, legendText, 'Location','best'); legend boxoff
    else
        text(0.5,0.5,'No data','HorizontalAlignment','center');
    end
end

% empty 6th tile spacer if needed
if mod(numel(compOrder),6) ~= 0
    nexttile; axis off
end

sgtitle('Population cross-correlation (mean \pm 95% CI)');

% ---- save if requested ----
if saveFigs
    outDir = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
    if ~exist(outDir,'dir'); mkdir(outDir); end
    figPath = fullfile(outDir, 'CrossCorr_Population.fig');
    pdfPath = fullfile(outDir, 'CrossCorr_Population.pdf');
    saveas(f, figPath);
    set(f,'PaperPositionMode','auto');
    print(f, pdfPath, '-dpdf','-painters','-bestfit');
end
close all
end % main


% ======================= helpers =======================

function [tGrid, Y] = buildCommonGrid(D)
% Build a common lag grid over the intersection of supports for all animals in D,
% using median time step. Interpolate each curve onto the grid (linear, NaN outside).

n = numel(D);
if n==0, tGrid=[]; Y=[]; return; end

% Collect min/max and dt per animal
mins = nan(n,1); maxs = nan(n,1); dts = nan(n,1);
for i = 1:n
    t = D(i).lags(:);
    mins(i) = min(t);
    maxs(i) = max(t);
    dt_i = median(diff(t));
    dts(i) = abs(dt_i);
end

% Intersection window (avoid extrapolation)
tmin = max(mins);
tmax = min(maxs);
if ~isfinite(tmin) || ~isfinite(tmax) || tmax <= tmin
    tGrid = []; Y = []; return;
end

% Choose common step
dt = median(dts(isfinite(dts) & dts>0));
if ~isfinite(dt) || dt<=0
    dt = min(dts(dts>0 & isfinite(dts)));
end
if ~isfinite(dt) || dt<=0
    tGrid = []; Y = []; return;
end

% Build grid and interpolate each animal
tGrid = tmin:dt:tmax;
Y = nan(n, numel(tGrid));
for i = 1:n
    t = D(i).lags(:);
    y = D(i).xcMean(:);
    if numel(t)>=3 && numel(y)==numel(t)
        Y(i,:) = interp1(t, y, tGrid, 'linear', NaN);
    end
end
end

function [xpoly, ypoly] = safeFillCI(x, lower, upper)
% Return polygon coords for CI fill, guarding for NaNs and non-increasing x.
x = x(:); lower = lower(:); upper = upper(:);
valid = isfinite(x) & isfinite(lower) & isfinite(upper);
x = x(valid); lower = lower(valid); upper = upper(valid);
if numel(x) < 2
    xpoly = []; ypoly = []; return
end
inc = [true; diff(x) > 0];
x = x(inc); lower = lower(inc); upper = upper(inc);
if numel(x) < 2
    xpoly = []; ypoly = []; return
end
xpoly = [x; flipud(x)];
ypoly = [lower; flipud(upper)];
end
