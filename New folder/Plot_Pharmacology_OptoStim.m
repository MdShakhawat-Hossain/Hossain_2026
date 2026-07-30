%% Compare_OptoStim_Water_vs_Prazosin_AutoHours.m
% Run from the PARENT folder that contains:
%   Water\AnimalID\CombinedImaging\AnimalID_EventData.mat
%   Prazosin\AnimalID\CombinedImaging\AnimalID_EventData.mat
%
% Adds (per your request):
%   1) Extra figures:
%        - Population GFP overlay: Hr1-4 on same axes (Water shades, Prazosin shades)
%        - Population CBV overlay: Hr1-4 on same axes (Water shades, Prazosin shades)
%   2) Save/load plotted data with a flag (no conversion to a function):
%        - If replotOnly == true AND cache exists -> load cached PlotData and only plot
%        - Else -> compute PlotData from EventData, save it, then plot
%
% Other requirements preserved:
%   - axis square ON
%   - xline at 0 and 5
%   - thin lines
%   - hour labels are Hr 1..Hr 4 (not actual hour)
%   - ylabels use Delta: '\DeltaF/F (%)'
%   - ONLY OptoStim trials, multiple stims per hour handled correctly

clear; clc; close all;

%% ---------------- USER SETTINGS ----------------
waterAnimals    = {'NEACh056','NEACh065'};
prazosinAnimals = {'NEACh056','NEACh065'};

waterRoot    = fullfile(pwd,'Water');
prazosinRoot = fullfile(pwd,'Prazosin');

sideField = 'P_NE';

fs = 30;               % Hz
t0 = 15;               % seconds pre-stim
xlimSec = [-5 15];     % plot window

useYYaxis = true;      % yyaxis in the 2x2 figures
lw = 1.1;              % thin lines
alphaSEM = 0.12;       % SEM shading

% --------- CACHE / REPLOT FLAGS ----------
replotOnly = true;    % true = load cached PlotData and only plot
saveCache  = true;     % save PlotData after computing
cacheFile  = fullfile(pwd,'OptoStim_Water_vs_Prazosin_PlotData.mat');

% --------- COLORS (SHADES OF SAME HUE) ----------
shade = @(c, f) max(0, min(1, c*f));   % f<1 darker, f>1 lighter
cbvBase = [0.80 0.20 0.22];            % red-ish base
gfpBase = [0.2 0.30 0.80];            % purple-ish base

% Water vs Prazosin: very close shades
col.CBV.water    = cbvBase;
col.CBV.prazosin = [1 0 1];

col.GFP.water    = gfpBase;
col.GFP.prazosin = [0.10 0.70 0.70];

% Hour shades (for Hr1..Hr4 overlays). Water uses lighter->darker of its base.
hourShadeFactors = [1.15 1.00 0.88 0.78];  % Hr1 lightest -> Hr4 darkest

% Save figs?
saveFigs = true;
saveDir = fullfile(pwd,'StimComparison_Figures');
if saveFigs && ~exist(saveDir,'dir'), mkdir(saveDir); end

%% ===================== LOAD CACHE OR COMPUTE =====================
if replotOnly && exist(cacheFile,'file') == 2
    tmp = load(cacheFile);
    if ~isfield(tmp,'PlotData')
        error('Cache file exists but does not contain PlotData: %s', cacheFile);
    end
    PlotData = tmp.PlotData;
    fprintf('Loaded cached PlotData: %s\n', cacheFile);
else
    %% ---------------- LOAD + EXTRACT (per condition) ----------------
    Wraw = collectOptoStimTrials(waterRoot, waterAnimals, sideField);
    Praw = collectOptoStimTrials(prazosinRoot, prazosinAnimals, sideField);

    % Determine the 4 hours automatically (based on hours available & how many trials)
    chosenHours = chooseTopHoursAcrossAll(Wraw, Praw, 4);
    if isempty(chosenHours) || all(isnan(chosenHours))
        error('No OptoStim trials found in either condition.');
    end

    % Build binned means (per mouse) + population stacks
    W = buildBinnedMeans(Wraw, chosenHours);
    P = buildBinnedMeans(Praw, chosenHours);

    % Time vector from data
    plotTime = getPlotTimeFromAny(W, P, fs, t0);

    % Pack what we need for plotting into PlotData (so replotOnly is fast)
    PlotData = struct();
    PlotData.waterAnimals    = waterAnimals;
    PlotData.prazosinAnimals = prazosinAnimals;
    PlotData.sideField       = sideField;
    PlotData.fs              = fs;
    PlotData.t0              = t0;
    PlotData.xlimSec         = xlimSec;
    PlotData.chosenHours     = chosenHours;   % hidden from labels, but saved for reproducibility
    PlotData.plotTime        = plotTime;

    PlotData.W = W;
    PlotData.P = P;

    if saveCache
        save(cacheFile,'PlotData','-v7.3');
        fprintf('Saved PlotData cache: %s\n', cacheFile);
    end
end

%% ===================== PLOTTING (from PlotData) =====================
W = PlotData.W;
P = PlotData.P;
plotTime = PlotData.plotTime;

hourLabels = arrayfun(@(k) sprintf('Hr %d',k), 1:4, 'UniformOutput', false);

%% ---------------- PER-MOUSE 2x2 PLOTS ----------------
allMice = unique([PlotData.waterAnimals(:); PlotData.prazosinAnimals(:)]);

for iM = 1:numel(allMice)
    mouseID = allMice{iM};

    iw = find(strcmp(W.mouseIDs, mouseID), 1);
    ip = find(strcmp(P.mouseIDs, mouseID), 1);
    if isempty(iw) && isempty(ip), continue; end

    f = figure('Color','w','Name',['PerMouse_' mouseID], ...
        'Units','normalized','Position',[0.10 0.10 0.78 0.70]);
    tlo = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
    title(tlo, ['OptoStim evoked: ' mouseID ' (Water vs Prazosin), auto-hour bins']);

    for b = 1:4
        ax = nexttile(tlo,b); hold(ax,'on');

        [mw_cbv, sw_cbv] = getMouseBinTrace(W, iw, b, 'CBV');
        [mw_gfp, sw_gfp] = getMouseBinTrace(W, iw, b, 'GFP');

        [mp_cbv, sp_cbv] = getMouseBinTrace(P, ip, b, 'CBV');
        [mp_gfp, sp_gfp] = getMouseBinTrace(P, ip, b, 'GFP');

        if useYYaxis
            yyaxis(ax,'left');
            if ~isempty(mw_cbv), plotWithSEM(ax, plotTime, mw_cbv, sw_cbv, col.CBV.water, lw, alphaSEM); end
            if ~isempty(mp_cbv), plotWithSEM(ax, plotTime, mp_cbv, sp_cbv, col.CBV.prazosin, lw, alphaSEM); end
            ylabel(ax,'\DeltaF/F (%)');

            yyaxis(ax,'right');
            if ~isempty(mw_gfp), plotWithSEM(ax, plotTime, mw_gfp, sw_gfp, col.GFP.water, lw, alphaSEM); end
            if ~isempty(mp_gfp), plotWithSEM(ax, plotTime, mp_gfp, sp_gfp, col.GFP.prazosin, lw, alphaSEM); end
            ylabel(ax,'\DeltaF/F (%)');
        else
            if ~isempty(mw_cbv), plotWithSEM(ax, plotTime, mw_cbv, sw_cbv, col.CBV.water, lw, alphaSEM); end
            if ~isempty(mp_cbv), plotWithSEM(ax, plotTime, mp_cbv, sp_cbv, col.CBV.prazosin, lw, alphaSEM); end
            if ~isempty(mw_gfp), plotWithSEM(ax, plotTime, mw_gfp, sw_gfp, col.GFP.water, lw, alphaSEM); end
            if ~isempty(mp_gfp), plotWithSEM(ax, plotTime, mp_gfp, sp_gfp, col.GFP.prazosin, lw, alphaSEM); end
            ylabel(ax,'\DeltaF/F (%)');
        end

        xline(ax,0,'k-','LineWidth',1);
        xline(ax,5,'k-','LineWidth',1);
        xlim(ax, PlotData.xlimSec);
        title(ax, hourLabels{b});
        xlabel(ax,'Time (s)');
        grid(ax,'on'); box(ax,'off');
        axis(ax,'square');

        [legHandles, legLabels] = buildLegendHandles(ax, mw_cbv, mp_cbv, mw_gfp, mp_gfp, col, lw);
        if ~isempty(legHandles)
            lgd = legend(ax, legHandles, legLabels, 'Location','southeast');
            lgd.Box = 'off';
            lgd.FontSize = 9;
        end
    end

    if saveFigs
        outName = fullfile(saveDir, ['PerMouse_' mouseID '_OptoStim_AutoHours']);
        savefig(f, [outName '.fig']);
        print(f, [outName '.png'], '-dpng','-r300');
        close(f);
    end
end

%% ---------------- POPULATION AVERAGE 2x2 ----------------
f = figure('Color','w','Name','PopulationAverage_2x2', ...
    'Units','normalized','Position',[0.10 0.10 0.78 0.70]);
tlo = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
title(tlo,'OptoStim evoked: Population average (Water vs Prazosin), auto-hour bins');

for b = 1:4
    ax = nexttile(tlo,b); hold(ax,'on');

    [mw_cbv, semw_cbv] = popMeanSEM(W.popByBinCBV{b});
    [mw_gfp, semw_gfp] = popMeanSEM(W.popByBinGFP{b});
    [mp_cbv, semp_cbv] = popMeanSEM(P.popByBinCBV{b});
    [mp_gfp, semp_gfp] = popMeanSEM(P.popByBinGFP{b});

    if useYYaxis
        yyaxis(ax,'left');
        if ~isempty(mw_cbv), plotWithSEM(ax, plotTime, mw_cbv, semw_cbv, col.CBV.water, lw, alphaSEM); end
        if ~isempty(mp_cbv), plotWithSEM(ax, plotTime, mp_cbv, semp_cbv, col.CBV.prazosin, lw, alphaSEM); end
        ylabel(ax,'\DeltaF/F (%)');

        yyaxis(ax,'right');
        if ~isempty(mw_gfp), plotWithSEM(ax, plotTime, mw_gfp, semw_gfp, col.GFP.water, lw, alphaSEM); end
        if ~isempty(mp_gfp), plotWithSEM(ax, plotTime, mp_gfp, semp_gfp, col.GFP.prazosin, lw, alphaSEM); end
        ylabel(ax,'\DeltaF/F (%)');
    else
        if ~isempty(mw_cbv), plotWithSEM(ax, plotTime, mw_cbv, semw_cbv, col.CBV.water, lw, alphaSEM); end
        if ~isempty(mp_cbv), plotWithSEM(ax, plotTime, mp_cbv, semp_cbv, col.CBV.prazosin, lw, alphaSEM); end
        if ~isempty(mw_gfp), plotWithSEM(ax, plotTime, mw_gfp, semw_gfp, col.GFP.water, lw, alphaSEM); end
        if ~isempty(mp_gfp), plotWithSEM(ax, plotTime, mp_gfp, semp_gfp, col.GFP.prazosin, lw, alphaSEM); end
        ylabel(ax,'\DeltaF/F (%)');
    end

    xline(ax,0,'k-','LineWidth',1);
    xline(ax,5,'k-','LineWidth',1);
    xlim(ax, PlotData.xlimSec);
    title(ax, hourLabels{b});
    xlabel(ax,'Time (s)');
    grid(ax,'on'); box(ax,'off');
    axis(ax,'square');

    [legHandles, legLabels] = buildLegendHandles(ax, mw_cbv, mp_cbv, mw_gfp, mp_gfp, col, lw);
    if ~isempty(legHandles)
        lgd = legend(ax, legHandles, legLabels, 'Location','southeast');
        lgd.Box = 'off';
        lgd.FontSize = 9;
    end
end

if saveFigs
    outName = fullfile(saveDir, 'Population_OptoStim_AutoHours_2x2');
    savefig(f, [outName '.fig']);
    print(f, [outName '.png'], '-dpng','-r300');
end

%% ========================================================================
%   NEW FIGURE SETS: Hr1-4 OVERLAY (Population) for GFP and for CBV
% ========================================================================

% Build hour-shaded colors for Water/Prazosin separately
gfpHourCol_W = cell(1,4);
gfpHourCol_P = cell(1,4);
cbvHourCol_W = cell(1,4);
cbvHourCol_P = cell(1,4);
for b = 1:4
    gfpHourCol_W{b} = shade(col.GFP.water,    hourShadeFactors(b));
    gfpHourCol_P{b} = shade(col.GFP.prazosin, hourShadeFactors(b));
    cbvHourCol_W{b} = shade(col.CBV.water,    hourShadeFactors(b));
    cbvHourCol_P{b} = shade(col.CBV.prazosin, hourShadeFactors(b));
end

% -------- GFP overlay --------
f = figure('Color','w','Name','Population_GFP_HrOverlay', ...
    'Units','normalized','Position',[0.12 0.12 0.72 0.55]);
ax = axes(f); hold(ax,'on');

for b = 1:4
    [mw_gfp, semw_gfp] = popMeanSEM(W.popByBinGFP{b});
    [mp_gfp, semp_gfp] = popMeanSEM(P.popByBinGFP{b});
    if ~isempty(mw_gfp), plotWithSEM(ax, plotTime, mw_gfp, semw_gfp, gfpHourCol_W{b}, lw, alphaSEM); end
    if ~isempty(mp_gfp), plotWithSEM(ax, plotTime, mp_gfp, semp_gfp, gfpHourCol_P{b}, lw, alphaSEM); end
end

xline(ax,0,'k-','LineWidth',1);
xline(ax,5,'k-','LineWidth',1);
xlim(ax, PlotData.xlimSec);
xlabel(ax,'Time (s)');
ylabel(ax,'\DeltaF/F (%)');
title(ax,'GFP OptoStim: Hr1-4 overlay (Water shades + Prazosin shades)');
grid(ax,'on'); box(ax,'off'); axis(ax,'square');

% Legend: 8 entries (Water Hr1-4, Prazosin Hr1-4)
h = gobjects(0); lab = {};
for b = 1:4
    h(end+1) = plot(ax,nan,nan,'-','Color',gfpHourCol_W{b},'LineWidth',lw); %#ok<AGROW>
    lab{end+1} = sprintf('Water %s',hourLabels{b}); %#ok<AGROW>
end
for b = 1:4
    h(end+1) = plot(ax,nan,nan,'-','Color',gfpHourCol_P{b},'LineWidth',lw); %#ok<AGROW>
    lab{end+1} = sprintf('Prazosin %s',hourLabels{b}); %#ok<AGROW>
end
lgd = legend(ax,h,lab,'Location','southeast'); lgd.Box='off'; lgd.FontSize=9;

if saveFigs
    outName = fullfile(saveDir, 'Population_GFP_HrOverlay');
    savefig(f, [outName '.fig']);
    print(f, [outName '.png'], '-dpng','-r300');
end

% -------- CBV overlay --------
f = figure('Color','w','Name','Population_CBV_HrOverlay', ...
    'Units','normalized','Position',[0.12 0.12 0.72 0.55]);
ax = axes(f); hold(ax,'on');

for b = 1:4
    [mw_cbv, semw_cbv] = popMeanSEM(W.popByBinCBV{b});
    [mp_cbv, semp_cbv] = popMeanSEM(P.popByBinCBV{b});
    if ~isempty(mw_cbv), plotWithSEM(ax, plotTime, mw_cbv, semw_cbv, cbvHourCol_W{b}, lw, alphaSEM); end
    if ~isempty(mp_cbv), plotWithSEM(ax, plotTime, mp_cbv, semp_cbv, cbvHourCol_P{b}, lw, alphaSEM); end
end

xline(ax,0,'k-','LineWidth',1);
xline(ax,5,'k-','LineWidth',1);
xlim(ax, PlotData.xlimSec);
xlabel(ax,'Time (s)');
ylabel(ax,'\DeltaF/F (%)');
title(ax,'CBV OptoStim: Hr1-4 overlay (Water shades + Prazosin shades)');
grid(ax,'on'); box(ax,'off'); axis(ax,'square');

h = gobjects(0); lab = {};
for b = 1:4
    h(end+1) = plot(ax,nan,nan,'-','Color',cbvHourCol_W{b},'LineWidth',lw); %#ok<AGROW>
    lab{end+1} = sprintf('Water %s',hourLabels{b}); %#ok<AGROW>
end
for b = 1:4
    h(end+1) = plot(ax,nan,nan,'-','Color',cbvHourCol_P{b},'LineWidth',lw); %#ok<AGROW>
    lab{end+1} = sprintf('Prazosin %s',hourLabels{b}); %#ok<AGROW>
end
lgd = legend(ax,h,lab,'Location','southeast'); lgd.Box='off'; lgd.FontSize=9;

if saveFigs
    outName = fullfile(saveDir, 'Population_CBV_HrOverlay');
    savefig(f, [outName '.fig']);
    print(f, [outName '.png'], '-dpng','-r300');
end

disp('All plots done.');

%% ========================================================================
%                               LOCAL FUNCTIONS
% ========================================================================

function Raw = collectOptoStimTrials(rootDir, mouseIDs, sideField)
    Raw = struct();
    Raw.mouseIDs = mouseIDs(:)';
    Raw.data = repmat(struct('mouseID','','gdat',[],'cdat',[],'hrs',[]), 1, numel(mouseIDs));

    for iM = 1:numel(mouseIDs)
        mouseID = mouseIDs{iM};
        Raw.data(iM).mouseID = mouseID;

        evtPath = fullfile(rootDir, mouseID, 'CombinedImaging', [mouseID '_EventData.mat']);
        if ~exist(evtPath,'file')
            warning('Missing EventData: %s', evtPath);
            continue
        end
        tmp = load(evtPath);
        if ~isfield(tmp,'EventData')
            warning('No EventData in: %s', evtPath);
            continue
        end
        EventData = tmp.EventData;

        if ~isfield(EventData,'GFP') || ~isfield(EventData,'CBV') || ...
           ~isfield(EventData.GFP,sideField) || ~isfield(EventData.CBV,sideField) || ...
           ~isfield(EventData.GFP.(sideField),'stim') || ~isfield(EventData.CBV.(sideField),'stim')
            warning('Missing required fields for %s', mouseID);
            continue
        end

        G = EventData.GFP.(sideField).stim;
        C = EventData.CBV.(sideField).stim;

        % Robustly accept either stimNormData or NormData (you had both in different versions)
        gField = '';
        if isfield(G,'stimNormData'), gField = 'stimNormData'; end
        if isempty(gField) && isfield(G,'NormData'), gField = 'NormData'; end
        cField = '';
        if isfield(C,'stimNormData'), cField = 'stimNormData'; end
        if isempty(cField) && isfield(C,'NormData'), cField = 'NormData'; end

        if ~isfield(G,'solenoidName') || ~isfield(G,'fileIDs') || isempty(gField) || isempty(cField)
            warning('Missing stim fields for %s (need solenoidName, fileIDs, stimNormData/NormData).', mouseID);
            continue
        end

        sol = G.solenoidName;
        fids = G.fileIDs;
        gdat = double(G.(gField));
        cdat = double(C.(cField));

        if ischar(sol), sol = cellstr(sol); end
        if isstring(sol), sol = cellstr(sol); end
        if isstring(fids), fids = cellstr(fids); end
        sol = sol(:); fids = fids(:);

        nTrials = size(gdat,2);
        if numel(sol) ~= nTrials || numel(fids) ~= nTrials
            warning('Trial mismatch for %s (data=%d sol=%d fids=%d) -> trimming to min.', ...
                mouseID, nTrials, numel(sol), numel(fids));
            nMin = min([nTrials, numel(sol), numel(fids)]);
            sol = sol(1:nMin); fids = fids(1:nMin);
            gdat = gdat(:,1:nMin); cdat = cdat(:,1:nMin);
        end

        isOpto = strcmp(sol,'OptoStim');
        if ~any(isOpto)
            warning('No OptoStim trials for %s', mouseID);
            continue
        end

        fidsOpto = fids(isOpto);
        gOpto = gdat(:,isOpto);
        cOpto = cdat(:,isOpto);
        hrs = parseHoursFromFileIDs(fidsOpto);

        Raw.data(iM).gdat = gOpto;
        Raw.data(iM).cdat = cOpto;
        Raw.data(iM).hrs  = hrs;
    end
end

function chosen = chooseTopHoursAcrossAll(Wraw, Praw, K)
    allH = [];
    for i = 1:numel(Wraw.data), allH = [allH; Wraw.data(i).hrs(:)]; end %#ok<AGROW>
    for i = 1:numel(Praw.data), allH = [allH; Praw.data(i).hrs(:)]; end %#ok<AGROW>
    allH = allH(~isnan(allH));
    if isempty(allH), chosen = []; return; end

    u = unique(allH);
    cnt = zeros(size(u));
    for i = 1:numel(u), cnt(i) = sum(allH == u(i)); end

    T = sortrows([u(:), cnt(:)], [-2, 1]); % count desc, hour asc
    chosen = T(1:min(K,size(T,1)),1)';

    if numel(chosen) < K
        chosen = [chosen, nan(1, K-numel(chosen))];
    end
end

function S = buildBinnedMeans(Raw, chosenHours)
    S = struct();
    S.mouseIDs = Raw.mouseIDs(:)';
    nM = numel(S.mouseIDs);
    nB = 4;

    S.perMouse = cell(nM,nB);
    S.popByBinCBV = cell(1,nB);
    S.popByBinGFP = cell(1,nB);

    for iM = 1:nM
        dat = Raw.data(iM);
        for b = 1:nB
            h = chosenHours(b);
            if isnan(h) || isempty(dat.hrs) || isempty(dat.gdat) || isempty(dat.cdat)
                S.perMouse{iM,b} = struct('CBVmean',[],'CBVsem',[],'GFPmean',[],'GFPsem',[],'nTrials',0);
                continue
            end

            keep = (dat.hrs == h);
            if ~any(keep)
                S.perMouse{iM,b} = struct('CBVmean',[],'CBVsem',[],'GFPmean',[],'GFPsem',[],'nTrials',0);
                continue
            end

            gg = dat.gdat(:,keep);
            cc = dat.cdat(:,keep);

            mG = mean(gg,2,'omitnan');
            mC = mean(cc,2,'omitnan');
            sG = semAcrossCols(gg);
            sC = semAcrossCols(cc);

            S.perMouse{iM,b} = struct('CBVmean',mC,'CBVsem',sC,'GFPmean',mG,'GFPsem',sG,'nTrials',sum(keep));

            S.popByBinCBV{b} = addCol(S.popByBinCBV{b}, mC);
            S.popByBinGFP{b} = addCol(S.popByBinGFP{b}, mG);
        end
    end
end

function plotTime = getPlotTimeFromAny(W, P, fs, t0)
    L = [];
    for b = 1:4
        if ~isempty(W.popByBinCBV{b}), L = size(W.popByBinCBV{b},1); break; end
        if ~isempty(W.popByBinGFP{b}), L = size(W.popByBinGFP{b},1); break; end
    end
    if isempty(L)
        for b = 1:4
            if ~isempty(P.popByBinCBV{b}), L = size(P.popByBinCBV{b},1); break; end
            if ~isempty(P.popByBinGFP{b}), L = size(P.popByBinGFP{b},1); break; end
        end
    end
    if isempty(L), error('Could not determine trace length (no data found after filtering).'); end
    plotTime = ((0:L-1)./fs) - t0;
end

function hrs = parseHoursFromFileIDs(fids)
    n = numel(fids);
    hrs = nan(n,1);
    for i = 1:n
        s = fids{i};
        if isempty(s) || ~(ischar(s) || isstring(s))
            hrs(i) = nan; continue
        end
        s = char(s);
        tok = regexp(s,'_','split');
        if numel(tok) < 2, hrs(i) = nan; continue; end
        hrs(i) = str2double(tok{2});
    end
end

function s = semAcrossCols(X)
    if isempty(X), s = []; return; end
    n = sum(~isnan(X),2);
    sd = std(X,0,2,'omitnan');
    s = sd ./ sqrt(max(n,1));
end

function M = addCol(M, col)
    if isempty(col), return; end
    if isempty(M)
        M = col(:);
    else
        L = min(size(M,1), numel(col));
        M = M(1:L,:);
        col = col(1:L);
        M(:,end+1) = col(:);
    end
end

function [m, semv] = popMeanSEM(X)
    if isempty(X), m = []; semv = []; return; end
    m = mean(X,2,'omitnan');
    n = sum(~isnan(X),2);
    sd = std(X,0,2,'omitnan');
    semv = sd ./ sqrt(max(n,1));
end

function [m, s] = getMouseBinTrace(S, iMouse, b, whichSignal)
    if isempty(iMouse), m = []; s = []; return; end
    st = S.perMouse{iMouse,b};
    if isempty(st) || ~isstruct(st), m = []; s = []; return; end
    switch upper(whichSignal)
        case 'CBV', m = st.CBVmean; s = st.CBVsem;
        case 'GFP', m = st.GFPmean; s = st.GFPsem;
        otherwise,  m = []; s = [];
    end
end

function plotWithSEM(ax, x, m, s, c, lw, alphaSEM)
    if isempty(m), return; end
    plot(ax, x, m, '-', 'Color', c, 'LineWidth', lw);
    if alphaSEM > 0 && ~isempty(s)
        xx = x(:);
        lo = m(:) - s(:);
        hi = m(:) + s(:);
        patch(ax, [xx; flipud(xx)], [lo; flipud(hi)], c, ...
            'FaceAlpha', alphaSEM, 'EdgeColor','none');
        plot(ax, x, m, '-', 'Color', c, 'LineWidth', lw);
    end
end

function [h, lab] = buildLegendHandles(ax, mw_cbv, mp_cbv, mw_gfp, mp_gfp, col, lw)
    h = [];
    lab = {};
    if ~isempty(mw_cbv), h(end+1)=plot(ax,nan,nan,'-','Color',col.CBV.water,'LineWidth',lw); lab{end+1}='CBV Water'; end %#ok<AGROW>
    if ~isempty(mp_cbv), h(end+1)=plot(ax,nan,nan,'-','Color',col.CBV.prazosin,'LineWidth',lw); lab{end+1}='CBV Prazosin'; end %#ok<AGROW>
    if ~isempty(mw_gfp), h(end+1)=plot(ax,nan,nan,'-','Color',col.GFP.water,'LineWidth',lw); lab{end+1}='CaMKIIa GCaMP Water'; end %#ok<AGROW>
    if ~isempty(mp_gfp), h(end+1)=plot(ax,nan,nan,'-','Color',col.GFP.prazosin,'LineWidth',lw); lab{end+1}='CaMKIIa GCaMP Prazosin'; end %#ok<AGROW>
end
