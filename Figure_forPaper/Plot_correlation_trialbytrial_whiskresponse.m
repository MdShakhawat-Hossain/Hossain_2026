clc; close all;

% =========================================================
% correlation_whisk_pertrials.m
%
% Volitional whisking correlation analysis (NE vs CBV)
% Binned by whisk duration, compared across time windows.
%
% DATA (per mouse):
%   ParentFolder\AnimalID\CombinedImaging\AnimalID_EventData.mat
%
% CACHE (saved in ParentFolder):
%   correlation_whisk_pertrials.mat
%
% MODES:
%   opts.mode = "rerun"       -> compute + save cache + make figures
%   opts.mode = "figuresOnly" -> load cache + make figures only
% =========================================================

% --------------------- USER OPTIONS ----------------------
opts = struct();

opts.mode            = "rerun";        % "rerun" | "figuresOnly"
opts.mouseSelectMode = "include";      % "all" | "include" | "exclude"

% Use cell array (NOT a char matrix)
opts.includeMice = { ...
    'NEACh001','NEACh007','NEACh008','NEACh009','NEACh010','NEACh011', ...
    'NEAChGi001','NEAChGi002','NEAChChR2002'};

opts.excludeMice  = {};                % e.g. {'BadMouseA'}

opts.saveFigs     = true;
opts.outPrefix    = "WhiskCorr";
opts.cacheName    = "correlation_whisk_pertrials.mat";

% Plot sizes
opts.allTrialsDotSize = 10;   % smaller dots (all trials combined)
opts.perMouseDotSize  = 10;

% Duration bin control
opts.binSelectMode = "include";   % "all" | "include" | "exclude"
opts.includeBins   = {'Whisk_2_to_5'};      % e.g. {'Whisk_0p5_to_2'} (only used if include)
opts.excludeBins   = {};      % e.g. {'Whisk_5_to_Inf'} (only used if exclude)

% --------------------- ANALYSIS PARAMS -------------------
Fs  = 30;
Fc  = 5;
ord = 2;

baselineIdx = 390:450;   % samples (pre)
stimOnIdx   = 451;       % sample index of onset (time 0)

% 3 time windows (seconds relative to onset)
winDefs = struct();
winDefs(1).name = "0to1s";  winDefs(1).t0 = 0;  winDefs(1).t1 = 2;
winDefs(2).name = "2to5s";  winDefs(2).t0 = 2;  winDefs(2).t1 = 5;
winDefs(3).name = "5to10s"; winDefs(3).t0 = 5;  winDefs(3).t1 = 10;

% Whisk duration bins (seconds)
bins = struct();
bins(1).name = "Whisk_0p5_to_2";  bins(1).min = 0.5; bins(1).max = 2;
bins(2).name = "Whisk_2_to_5";    bins(2).min = 2;   bins(2).max = 5;
bins(3).name = "Whisk_5_to_Inf";  bins(3).min = 5;   bins(3).max = Inf;

% --------------------- paths & filter --------------------
parentFolder = pwd;
cachePath    = fullfile(parentFolder, opts.cacheName);
eventFileName = @(aID) fullfile(parentFolder, aID, "CombinedImaging", aID + "_EventData.mat");

[b,a] = butter(ord, Fc/(Fs/2), 'low');

% =========================================================
% LOAD CACHE OR RERUN
% =========================================================
if opts.mode == "figuresOnly"
    if exist(cachePath,'file') ~= 2
        error('figuresOnly requested but cache not found: %s', cachePath);
    end
    S = load(cachePath, 'R');
    if ~isfield(S,'R')
        error('Cache exists but missing struct R: %s', cachePath);
    end
    R = S.R;
    fprintf('Loaded cache: %s\n', cachePath);

else
    % ----------------- select mice -----------------------
    switch opts.mouseSelectMode
        case "include"
            selMice = string(opts.includeMice(:));
            selMice = selMice(selMice ~= "");
            if isempty(selMice), error('opts.includeMice is empty.'); end

        case "exclude"
            d = dir(parentFolder);
            d = d([d.isdir]);
            d = d(~ismember({d.name},{'.','..'}));
            allMice = string({d.name}');
            hasFile = false(size(allMice));
            for i = 1:numel(allMice)
                hasFile(i) = exist(eventFileName(allMice(i)), 'file') == 2;
            end
            allMice = allMice(hasFile);
            exc = string(opts.excludeMice(:)); exc = exc(exc ~= "");
            selMice = allMice(~ismember(allMice, exc));

        case "all"
            d = dir(parentFolder);
            d = d([d.isdir]);
            d = d(~ismember({d.name},{'.','..'}));
            allMice = string({d.name}');
            hasFile = false(size(allMice));
            for i = 1:numel(allMice)
                hasFile(i) = exist(eventFileName(allMice(i)), 'file') == 2;
            end
            selMice = allMice(hasFile);

        otherwise
            error('opts.mouseSelectMode must be "all" | "include" | "exclude".');
    end
    if isempty(selMice), error('No mice selected.'); end

    selPaths = strings(size(selMice));
    for i = 1:numel(selMice)
        selPaths(i) = string(eventFileName(selMice(i)));
    end
    fprintf('Selected mice (%d): %s\n', numel(selMice), strjoin(cellstr(selMice), ', '));

    % ----------------- select bins -----------------------
    binNames = string({bins.name}');
    switch opts.binSelectMode
        case "all"
            useBins = true(size(binNames));
        case "include"
            incB = string(opts.includeBins(:)); incB = incB(incB ~= "");
            if isempty(incB), error('binSelectMode="include" but includeBins empty.'); end
            useBins = ismember(binNames, incB);
        case "exclude"
            excB = string(opts.excludeBins(:)); excB = excB(excB ~= "");
            if isempty(excB)
                useBins = true(size(binNames));
            else
                useBins = ~ismember(binNames, excB);
            end
        otherwise
            error('opts.binSelectMode must be "all" | "include" | "exclude".');
    end
    binsUse = bins(useBins);
    if isempty(binsUse), error('No duration bins selected.'); end

    % ----------------- init cache struct -----------------
    R = struct();
    R.createdOn = datetime('now');
    R.parentFolder = string(parentFolder);
    R.selMice  = selMice;
    R.selPaths = selPaths;
    R.opts     = opts;

    R.params = struct('Fs',Fs,'Fc',Fc,'ord',ord,'baselineIdx',baselineIdx,'stimOnIdx',stimOnIdx);
    R.winDefs = winDefs;
    R.bins    = binsUse;

    % for each bin and window: store all-trials and per-mouse stats
    for bI = 1:numel(binsUse)
        R.bin(bI).name = binsUse(bI).name;
        R.bin(bI).min  = binsUse(bI).min;
        R.bin(bI).max  = binsUse(bI).max;

        for w = 1:numel(winDefs)
            R.bin(bI).win(w).name = winDefs(w).name;
            R.bin(bI).win(w).t0   = winDefs(w).t0;
            R.bin(bI).win(w).t1   = winDefs(w).t1;

            R.bin(bI).win(w).ALL_NE  = [];
            R.bin(bI).win(w).ALL_CBV = [];
            R.bin(bI).win(w).ALL_mouseLabel = strings(0,1);

            pm = struct();
            pm.ID        = strings(0,1);
            pm.NE_trials = {};
            pm.CBV_trials= {};
            pm.rPear     = [];
            pm.pPear     = [];
            pm.slope     = [];
            pm.intercept = [];
            pm.nGood     = [];
            pm.nAll      = [];
            R.bin(bI).win(w).perMouse = pm;
        end
    end

    % ----------------- compute ---------------------------
    for m = 1:numel(selMice)
        aID = selMice(m);
        fpath = selPaths(m);

        if exist(fpath,'file') ~= 2
            warning('%s: missing %s. Skipping.', aID, fpath);
            continue;
        end

        S = load(fpath, 'EventData');
        if ~isfield(S,'EventData') || isempty(S.EventData)
            warning('%s: EventData missing. Skipping.', aID);
            continue;
        end
        EventData = S.EventData;

        % --- whisk node (for duration + event list reference) ---
        try
            whiskNode = EventData.CBV.P_NE.whisk;
        catch
            warning('%s: missing EventData.CBV.P_NE.whisk. Skipping.', aID);
            continue;
        end

        % durations
        if isfield(whiskNode,'duration') && ~isempty(whiskNode.duration)
            dur = double(whiskNode.duration(:));
        else
            warning('%s: whisk duration missing. Skipping.', aID);
            continue;
        end

        % --- signal matrices aligned to whisk events ---
        try
            NEData0  = EventData.GFP.P_NE.whisk.NormData;
            CBVData0 = EventData.CBV.P_NE.whisk.NormData;
        catch
            warning('%s: missing GFP.P_NE.whisk or CBV.P_NE.whisk NormData. Skipping.', aID);
            continue;
        end

        nSamp = size(NEData0,1);
        nEv   = size(NEData0,2);

        if numel(dur) ~= nEv
            % some structures sometimes mismatch; try best effort clip
            n = min(numel(dur), nEv);
            dur = dur(1:n);
            NEData0  = NEData0(:,1:n);
            CBVData0 = CBVData0(:,1:n);
            nEv = n;
        end

        blIdx = baselineIdx(baselineIdx>=1 & baselineIdx<=nSamp);
        if numel(blIdx) < 5
            warning('%s: baselineIdx too short after clipping. Skipping.', aID);
            continue;
        end

        % filter all events
        NEf  = nan(size(NEData0));
        CBVf = nan(size(CBVData0));
        for k = 1:nEv
            NEf(:,k)  = filtfilt(b,a,double(NEData0(:,k)));
            CBVf(:,k) = filtfilt(b,a,double(CBVData0(:,k)));
        end

        % baseline subtract
        for k = 1:nEv
            NEf(:,k)  = NEf(:,k)  - mean(NEf(blIdx,k),'omitnan');
            CBVf(:,k) = CBVf(:,k) - mean(CBVf(blIdx,k),'omitnan');
        end

        % per duration bin, per window
        for bI = 1:numel(binsUse)
            lo = binsUse(bI).min;
            hi = binsUse(bI).max;

            idxEv = find(dur >= lo & dur < hi);
            if isempty(idxEv)
                fprintf('OK: %s | %s | no events\n', aID, binsUse(bI).name);
                continue;
            end

            NEb  = NEf(:, idxEv);
            CBVb = CBVf(:, idxEv);
            nTr  = size(NEb,2);

            for w = 1:numel(winDefs)
                s0 = stimOnIdx + round(winDefs(w).t0 * Fs);
                s1 = stimOnIdx + round(winDefs(w).t1 * Fs) - 1;
                xIdx = s0:s1;
                xIdx = xIdx(xIdx>=1 & xIdx<=nSamp);
                if numel(xIdx) < 5
                    warning('%s: %s %s window too short after clipping.', aID, binsUse(bI).name, winDefs(w).name);
                    continue;
                end

                NEwin = nan(nTr,1);
                CBVwin= nan(nTr,1);
                for k = 1:nTr
                    NEwin(k)  = mean(NEb(xIdx,k),'omitnan');
                    CBVwin(k) = mean(CBVb(xIdx,k),'omitnan');
                end

                good = isfinite(NEwin) & isfinite(CBVwin);
                if nnz(good) < 3
                    fprintf('OK: %s | %s | %s | <3 good events\n', aID, binsUse(bI).name, winDefs(w).name);
                    continue;
                end

                NEg = NEwin(good);
                CBVg= CBVwin(good);

                [rPear, pPear] = corr(NEg, CBVg, 'Type','Pearson');
                pLine = polyfit(NEg, CBVg, 1);

                % store all-trials combined
                R.bin(bI).win(w).ALL_NE  = [R.bin(bI).win(w).ALL_NE;  NEg]; %#ok<AGROW>
                R.bin(bI).win(w).ALL_CBV = [R.bin(bI).win(w).ALL_CBV; CBVg]; %#ok<AGROW>
                R.bin(bI).win(w).ALL_mouseLabel = [R.bin(bI).win(w).ALL_mouseLabel; repmat(aID, numel(NEg), 1)]; %#ok<AGROW>

                % store per-mouse
                pm = R.bin(bI).win(w).perMouse;
                pm.ID(end+1,1)         = aID;
                pm.NE_trials{end+1,1}  = NEg;
                pm.CBV_trials{end+1,1} = CBVg;
                pm.rPear(end+1,1)      = rPear;
                pm.pPear(end+1,1)      = pPear;
                pm.slope(end+1,1)      = pLine(1);
                pm.intercept(end+1,1)  = pLine(2);
                pm.nGood(end+1,1)      = nnz(good);
                pm.nAll(end+1,1)       = nTr;
                R.bin(bI).win(w).perMouse = pm;

                fprintf('OK: %s | %s | %s | nGood=%d/%d | r=%.3f p=%.3g\n', ...
                    aID, binsUse(bI).name, winDefs(w).name, nnz(good), nTr, rPear, pPear);
            end
        end
    end

    save(cachePath, 'R', '-v7.3');
    fprintf('Saved cache: %s\n', cachePath);
end

% =========================================================
% FIGURES (always from R)
% =========================================================
if ~isfield(R,'bin') || isempty(R.bin)
    error('No results in R to plot.');
end

% --------------------- FIG 1: All trials combined -------------------
for bI = 1:numel(R.bin)
    for w = 1:numel(R.bin(bI).win)
        NEall  = R.bin(bI).win(w).ALL_NE;
        CBVall = R.bin(bI).win(w).ALL_CBV;
        good = isfinite(NEall) & isfinite(CBVall);
        NEall = NEall(good);
        CBVall= CBVall(good);
        if numel(NEall) < 3, continue; end

        [rAll, pAll] = corr(NEall, CBVall, 'Type','Pearson');

        fig = figure('Color','w','Name',"AllTrials_"+R.bin(bI).name+"_"+R.bin(bI).win(w).name);
        ax = axes(fig); hold(ax,'on');
        scatter(ax, NEall, CBVall, opts.allTrialsDotSize, 'filled');
        axis(ax,'square');
        xlabel(ax,'Mean NE (%)');
        ylabel(ax,'Mean CBV (%)');
        title(ax, sprintf('%s | %s | ALL events (r=%.3f, p=%.3g)', R.bin(bI).name, R.bin(bI).win(w).name, rAll, pAll));

        if opts.saveFigs
            exportgraphics(fig, fullfile(parentFolder, opts.outPrefix + "_AllTrials_" + R.bin(bI).name + "_" + R.bin(bI).win(w).name + ".png"), ...
                'Resolution',300,'BackgroundColor','white');
        end
    end
end

% --------------------- FIG 2: Per-mouse lines -----------------------
for bI = 1:numel(R.bin)
    for w = 1:numel(R.bin(bI).win)
        pm = R.bin(bI).win(w).perMouse;
        if isempty(pm.ID), continue; end

        fig = figure('Color','w','Name',"PerMouseLines_"+R.bin(bI).name+"_"+R.bin(bI).win(w).name);
        ax = axes(fig); hold(ax,'on');

        C = lines(numel(pm.ID));
        for i = 1:numel(pm.ID)
            NEg = pm.NE_trials{i};
            CBVg= pm.CBV_trials{i};

            scatter(ax, NEg, CBVg, opts.perMouseDotSize, 'filled', ...
                'MarkerFaceColor', C(i,:), 'MarkerEdgeColor','none');

            if isfinite(pm.slope(i)) && isfinite(pm.intercept(i)) && numel(NEg) >= 2
                xFit = linspace(min(NEg), max(NEg), 50);
                yFit = pm.slope(i)*xFit + pm.intercept(i);
                plot(ax, xFit, yFit, '-', 'LineWidth', 2, 'Color', C(i,:));
            end

            if ~isempty(NEg)
                xlab = max(NEg);
                ylab = pm.slope(i)*xlab + pm.intercept(i);
                text(ax, xlab, ylab, "  " + pm.ID(i) + sprintf(' (r=%.2f)', pm.rPear(i)), ...
                    'Interpreter','none', 'FontSize',8, 'Color', C(i,:));
            end
        end

        axis(ax,'square');
        xlabel(ax,'Mean NE (%)');
        ylabel(ax,'Mean CBV (%)');
        title(ax, "Per-mouse events + per-mouse fit lines | " + R.bin(bI).name + " | " + R.bin(bI).win(w).name);

        if opts.saveFigs
            exportgraphics(fig, fullfile(parentFolder, opts.outPrefix + "_PerMouseLines_" + R.bin(bI).name + "_" + R.bin(bI).win(w).name + ".png"), ...
                'Resolution',300,'BackgroundColor','white');
        end
    end
end

% =========================================================
% GROUP STATS: Pearson r per mouse
%   A) compare TIME WINDOWS within each DURATION BIN (paired)
%   B) compare DURATION BINS within each TIME WINDOW (paired)
% =========================================================

% helper: get r vector for a given (bin, win) aligned to commonMice
getR = @(binIdx, winIdx, commonMice) local_getR_for_commonMice(R, binIdx, winIdx, commonMice);

% ---------- A) TIME comparisons within each bin ----------
for bI = 1:numel(R.bin)
    % find mice common across all windows for this bin
    lists = cell(numel(R.bin(bI).win),1);
    for w = 1:numel(R.bin(bI).win)
        lists{w} = cellstr(R.bin(bI).win(w).perMouse.ID);
    end
    common = lists{1};
    for w = 2:numel(lists)
        common = intersect(common, lists{w}, 'stable');
    end
    commonMice = string(common(:));

    if numel(commonMice) < 2
        fprintf('\n[%s] Not enough common mice across time windows for paired tests.\n', R.bin(bI).name);
        continue;
    end

    % build rMat: mice x windows
    nW = numel(R.bin(bI).win);
    rMat = nan(numel(commonMice), nW);
    for w = 1:nW
        rMat(:,w) = getR(bI, w, commonMice);
    end

    % plot
    fig = figure('Color','w','Name',"GroupStats_TimeCompare_"+R.bin(bI).name);
    ax = axes(fig); hold(ax,'on');

    m = mean(rMat,1,'omitnan');
    sem = std(rMat,0,1,'omitnan') ./ sqrt(sum(isfinite(rMat),1));

    x = 1:nW;
    bar(ax, x, m);
    errorbar(ax, x, m, sem, 'k', 'LineStyle','none', 'LineWidth',1.5);

    for i = 1:size(rMat,1)
        y = rMat(i,:);
        plot(ax, x, y, '-', 'LineWidth',1);
        scatter(ax, x + 0.06*randn(1,nW), y, 45, 'filled');
    end

    set(ax,'XTick',x,'XTickLabel',cellstr(string({R.bin(bI).win.name})));
    ylim(ax, [-1 1]);
    ylabel(ax,'Pearson r (per mouse)');
    title(ax, sprintf('%s: Pearson r across TIME windows (paired). n=%d mice', R.bin(bI).name, numel(commonMice)));

    if opts.saveFigs
        exportgraphics(fig, fullfile(parentFolder, opts.outPrefix + "_GroupStats_TimeCompare_" + R.bin(bI).name + ".png"), ...
            'Resolution',300,'BackgroundColor','white');
    end

    % paired t-tests between time windows (print)
    fprintf('\nPaired t-tests (TIME) within %s (n=%d common mice):\n', R.bin(bI).name, numel(commonMice));
    for a = 1:nW
        for b = a+1:nW
            xa = rMat(:,a); xb = rMat(:,b);
            good = isfinite(xa) & isfinite(xb);
            if nnz(good) >= 2
                [~, p] = ttest(xa(good), xb(good));
                fprintf('  %s vs %s: p = %.3g\n', R.bin(bI).win(a).name, R.bin(bI).win(b).name, p);
            end
        end
    end
end

% ---------- B) DURATION comparisons within each time window ----------
for w = 1:numel(R.bin(1).win)
    % mice common across all bins for this window
    lists = cell(numel(R.bin),1);
    for bI = 1:numel(R.bin)
        lists{bI} = cellstr(R.bin(bI).win(w).perMouse.ID);
    end
    common = lists{1};
    for bI = 2:numel(lists)
        common = intersect(common, lists{bI}, 'stable');
    end
    commonMice = string(common(:));

    if numel(commonMice) < 2
        fprintf('\n[%s] Not enough common mice across duration bins for paired tests.\n', R.bin(1).win(w).name);
        continue;
    end

    nB = numel(R.bin);
    rMat = nan(numel(commonMice), nB);
    for bI = 1:nB
        rMat(:,bI) = getR(bI, w, commonMice);
    end

    fig = figure('Color','w','Name',"GroupStats_DurationCompare_"+R.bin(1).win(w).name);
    ax = axes(fig); hold(ax,'on');

    m = mean(rMat,1,'omitnan');
    sem = std(rMat,0,1,'omitnan') ./ sqrt(sum(isfinite(rMat),1));

    x = 1:nB;
    bar(ax, x, m);
    errorbar(ax, x, m, sem, 'k', 'LineStyle','none', 'LineWidth',1.5);

    for i = 1:size(rMat,1)
        y = rMat(i,:);
        plot(ax, x, y, '-', 'LineWidth',1);
        scatter(ax, x + 0.06*randn(1,nB), y, 45, 'filled');
    end

    set(ax,'XTick',x,'XTickLabel',cellstr(string({R.bin.name})));
    ylim(ax, [-1 1]);
    ylabel(ax,'Pearson r (per mouse)');
    title(ax, sprintf('%s: Pearson r across DURATION bins (paired). n=%d mice', R.bin(1).win(w).name, numel(commonMice)));

    if opts.saveFigs
        exportgraphics(fig, fullfile(parentFolder, opts.outPrefix + "_GroupStats_DurationCompare_" + R.bin(1).win(w).name + ".png"), ...
            'Resolution',300,'BackgroundColor','white');
    end

    % paired t-tests between duration bins (print)
    fprintf('\nPaired t-tests (DURATION) within %s (n=%d common mice):\n', R.bin(1).win(w).name, numel(commonMice));
    for a = 1:nB
        for b = a+1:nB
            xa = rMat(:,a); xb = rMat(:,b);
            good = isfinite(xa) & isfinite(xb);
            if nnz(good) >= 2
                [~, p] = ttest(xa(good), xb(good));
                fprintf('  %s vs %s: p = %.3g\n', R.bin(a).name, R.bin(b).name, p);
            end
        end
    end
end

% Save stats-added R back into cache (so figuresOnly keeps it)
save(cachePath, 'R', '-v7.3');
disp('Done.');

% =========================================================
% local helper (kept at end so file is one script)
% =========================================================
function rVec = local_getR_for_commonMice(R, binIdx, winIdx, commonMice)
pm = R.bin(binIdx).win(winIdx).perMouse;
rVec = nan(numel(commonMice),1);
for i = 1:numel(commonMice)
    k = find(pm.ID == commonMice(i), 1, 'first');
    if ~isempty(k)
        rVec(i) = pm.rPear(k);
    end
end
end
