clc; close all;

% =========================================================
% correlation_evoked_pertrials.m
%
% DATA PATH (per mouse):
%   ParentFolder\AnimalID\CombinedImaging\AnimalID_EventData.mat
%
% CACHE (saved in ParentFolder):
%   correlation_evoked_pertrials.mat
%
% MODES:
%   opts.mode = "rerun"       -> load EventData, compute everything, save cache, make figures
%   opts.mode = "figuresOnly" -> load cache only, make figures
% =========================================================

% --------------------- USER OPTIONS ----------------------
opts = struct();

opts.mode            = "rerun";        % "rerun" | "figuresOnly"
opts.mouseSelectMode = "include";      % "all" | "include" | "exclude"

% IMPORTANT: use cell array (not char matrix)
opts.includeMice = { ...
    'NEACh007','NEACh008','NEACh009','NEACh010','NEACh011', ...
    'NEAChGi001','NEAChGi002','NEAChChR2002'};

opts.excludeMice  = {};                % e.g. {'BadMouseA','Test123'}

opts.saveFigs     = true;
opts.outPrefix    = "PertrialCorrelation";
opts.cacheName    = "correlation_evoked_pertrials.mat";   % <-- requested

% Make dots smaller for "all trials combined"
opts.allTrialsDotSize = 10;            % smaller than before
opts.perMouseDotSize  = 10;

% --------------------- ANALYSIS PARAMS -------------------
Fs  = 30;
Fc  = 5;
ord = 2;

% baseline and stim onset convention from your original indexing:
% baselineIdx = 390:450 (pre)
% stimOnIdx   = 451     (time 0)
baselineIdx = 390:450;
stimOnIdx   = 451;

stimNameTarget = 'AudSol';

% Windows relative to stim onset (in seconds)
winDefs = struct();
winDefs(1).name = "0to1s";
winDefs(1).t0   = 0;
winDefs(1).t1   = 2;

winDefs(2).name = "2to5s";
winDefs(2).t0   = 2;
winDefs(2).t1   = 5;

winDefs(3).name = "5to10s";
winDefs(3).t0   = 5;
winDefs(3).t1   = 10;

% --------------------- paths -----------------------------
parentFolder = pwd;
cachePath    = fullfile(parentFolder, opts.cacheName);

eventFileName = @(aID) fullfile(parentFolder, aID, "CombinedImaging", aID + "_EventData.mat");

% --------------------- design filter ---------------------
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
    fprintf('Mice in cache (%d): %s\n', numel(R.selMice), strjoin(cellstr(R.selMice), ', '));

else
    % =====================================================
    % SELECT MICE
    % =====================================================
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

            exc = string(opts.excludeMice(:));
            exc = exc(exc ~= "");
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

    % =====================================================
    % PREPARE RESULT STRUCT (cache)
    % =====================================================
    R = struct();
    R.createdOn = datetime('now');
    R.parentFolder = string(parentFolder);
    R.selMice  = selMice;
    R.selPaths = selPaths;

    R.opts = opts;
    R.params = struct('Fs',Fs,'Fc',Fc,'ord',ord,'baselineIdx',baselineIdx,'stimOnIdx',stimOnIdx, ...
                      'stimNameTarget',stimNameTarget, 'winDefs', winDefs);

    % Per-window all-trials and per-mouse results
    for w = 1:numel(winDefs)
        R.win(w).name = winDefs(w).name;
        R.win(w).t0   = winDefs(w).t0;
        R.win(w).t1   = winDefs(w).t1;

        R.win(w).ALL_NE  = [];
        R.win(w).ALL_CBV = [];
        R.win(w).ALL_mouseLabel = strings(0,1);

        R.win(w).perMouse = struct();
        R.win(w).perMouse.ID        = strings(0,1);
        R.win(w).perMouse.NE_trials = {};   % cell per mouse
        R.win(w).perMouse.CBV_trials= {};   % cell per mouse
        R.win(w).perMouse.rPear     = [];
        R.win(w).perMouse.pPear     = [];
        R.win(w).perMouse.slope     = [];
        R.win(w).perMouse.intercept = [];
        R.win(w).perMouse.nTrials   = [];
        R.win(w).perMouse.nGood     = [];
    end

    % =====================================================
    % MAIN LOOP: compute per mouse, per window
    % =====================================================
    for i = 1:numel(selPaths)

        aID = selMice(i);

        if exist(selPaths(i),'file') ~= 2
            warning('%s: missing file: %s. Skipping.', aID, selPaths(i));
            continue;
        end

        S = load(selPaths(i), 'EventData');
        if ~isfield(S,'EventData')
            warning('%s: EventData not found in file. Skipping.', aID);
            continue;
        end
        EventData = S.EventData;

        % ---- required fields ----
        try
            solNames = EventData.GFP.P_NE.stim.solenoidName;
            NEData0  = EventData.GFP.P_NE.stim.NormData;
            CBVData0 = EventData.CBV.P_NE.stim.NormData;
        catch
            warning('%s: missing required fields (GFP.P_NE / CBV.P_NE). Skipping.', aID);
            continue;
        end

        % ---- pick trials ----
        ContraLoc = find(strcmp(solNames, stimNameTarget));
        if isempty(ContraLoc)
            warning('%s: no trials with solenoidName == "%s". Skipping.', aID, stimNameTarget);
            continue;
        end

        NEData  = NEData0(:,ContraLoc);
        CBVData = CBVData0(:,ContraLoc);

        nSamp = size(NEData,1);
        nTr   = size(NEData,2);

        % clip baseline idx
        blIdx = baselineIdx(baselineIdx>=1 & baselineIdx<=nSamp);
        if numel(blIdx) < 5
            warning('%s: baselineIdx invalid after clipping. Skipping.', aID);
            continue;
        end

        % ---- filter ----
        NEf  = nan(size(NEData));
        CBVf = nan(size(CBVData));
        for k = 1:nTr
            NEf(:,k)  = filtfilt(b,a,double(NEData(:,k)));
            CBVf(:,k) = filtfilt(b,a,double(CBVData(:,k)));
        end

        % ---- baseline subtract ----
        for k = 1:nTr
            NEf(:,k)  = NEf(:,k)  - mean(NEf(blIdx,k),'omitnan');
            CBVf(:,k) = CBVf(:,k) - mean(CBVf(blIdx,k),'omitnan');
        end

        % ---- each window ----
        for w = 1:numel(winDefs)
            % convert window seconds to sample indices relative to stimOnIdx
            s0 = stimOnIdx + round(winDefs(w).t0 * Fs);
            s1 = stimOnIdx + round(winDefs(w).t1 * Fs) - 1; % inclusive end
            xIdx = s0:s1;
            xIdx = xIdx(xIdx>=1 & xIdx<=nSamp);

            if numel(xIdx) < 5
                warning('%s: window %s too short after clipping. Skipping window for this mouse.', aID, winDefs(w).name);
                continue;
            end

            NEwinMean  = nan(nTr,1);
            CBVwinMean = nan(nTr,1);
            for k = 1:nTr
                NEwinMean(k)  = mean(NEf(xIdx,k),'omitnan');
                CBVwinMean(k) = mean(CBVf(xIdx,k),'omitnan');
            end

            good = isfinite(NEwinMean) & isfinite(CBVwinMean);
            if nnz(good) < 3
                warning('%s: window %s has <3 good trials. Skipping window for this mouse.', aID, winDefs(w).name);
                continue;
            end

            NEg  = NEwinMean(good);
            CBVg = CBVwinMean(good);

            % Pearson per mouse
            [rPear, pPear] = corr(NEg, CBVg, 'Type','Pearson');
            pLine = polyfit(NEg, CBVg, 1);  % [slope intercept]

            % store all trials
            R.win(w).ALL_NE  = [R.win(w).ALL_NE;  NEg]; %#ok<AGROW>
            R.win(w).ALL_CBV = [R.win(w).ALL_CBV; CBVg]; %#ok<AGROW>
            R.win(w).ALL_mouseLabel = [R.win(w).ALL_mouseLabel; repmat(aID, numel(NEg), 1)]; %#ok<AGROW>

            % store per mouse
            pm = R.win(w).perMouse;
            pm.ID(end+1,1)         = aID;
            pm.NE_trials{end+1,1}  = NEg;
            pm.CBV_trials{end+1,1} = CBVg;
            pm.rPear(end+1,1)      = rPear;
            pm.pPear(end+1,1)      = pPear;
            pm.slope(end+1,1)      = pLine(1);
            pm.intercept(end+1,1)  = pLine(2);
            pm.nTrials(end+1,1)    = nTr;
            pm.nGood(end+1,1)      = nnz(good);
            R.win(w).perMouse = pm;

            fprintf('OK: %s | %s | nGood=%d/%d | r=%.3f p=%.3g\n', aID, winDefs(w).name, nnz(good), nTr, rPear, pPear);
        end
    end

    % Save cache
    save(cachePath, 'R', '-v7.3');
    fprintf('Saved cache: %s\n', cachePath);
end

% =========================================================
% FIGURES (always from R)
% =========================================================

% -------- helper: safe export --------
doExport = @(fig, fname) (opts.saveFigs * exportgraphics(fig, fullfile(parentFolder,fname), ...
    'Resolution',300,'BackgroundColor','white'));

% =========================================================
% FIG SET 1: ALL TRIALS COMBINED (per window)
% =========================================================
for w = 1:numel(R.win)
    NEall  = R.win(w).ALL_NE;
    CBVall = R.win(w).ALL_CBV;
    goodAll = isfinite(NEall) & isfinite(CBVall);
    NEall = NEall(goodAll);
    CBVall = CBVall(goodAll);

    if numel(NEall) < 3
        warning('Window %s: not enough combined trials to plot.', R.win(w).name);
        continue;
    end

    [rAll, pAll] = corr(NEall, CBVall, 'Type','Pearson');

    fig = figure('Color','w','Name',"AllTrials_"+R.win(w).name);
    ax = axes(fig); hold(ax,'on');
    scatter(ax, NEall, CBVall, opts.allTrialsDotSize, 'filled'); % smaller dots
    axis(ax,'square');
    xlabel(ax,'Mean NE (%)');
    ylabel(ax,'Mean CBV (%)');
    title(ax, sprintf('ALL trials | %s (r=%.3f, p=%.3g)', R.win(w).name, rAll, pAll));

    if opts.saveFigs
        exportgraphics(fig, fullfile(parentFolder, opts.outPrefix + "_AllTrials_" + R.win(w).name + ".png"), ...
            'Resolution',300,'BackgroundColor','white');
    end
end

% =========================================================
% FIG SET 2: PER-MOUSE PLOT with PER-MOUSE PEARSON LINES (per window)
%   - scatter each mouse's trials
%   - plot that mouse's best-fit line
% =========================================================
for w = 1:numel(R.win)
    pm = R.win(w).perMouse;

    if isempty(pm.ID)
        warning('Window %s: no per-mouse data to plot.', R.win(w).name);
        continue;
    end

    fig = figure('Color','w','Name',"PerMouseLines_"+R.win(w).name);
    ax = axes(fig); hold(ax,'on');

    % simple colors (built-in)
    C = lines(numel(pm.ID));

    for i = 1:numel(pm.ID)
        NEg  = pm.NE_trials{i};
        CBVg = pm.CBV_trials{i};

        scatter(ax, NEg, CBVg, opts.perMouseDotSize, 'filled', 'MarkerFaceColor', C(i,:), 'MarkerEdgeColor', 'none');

        % per-mouse fit line
        if numel(NEg) >= 2 && all(isfinite([pm.slope(i), pm.intercept(i)]))
            xFit = linspace(min(NEg), max(NEg), 50);
            yFit = pm.slope(i)*xFit + pm.intercept(i);
            plot(ax, xFit, yFit, '-', 'LineWidth', 2, 'Color', C(i,:));
        end

        % label (small, near line end)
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
    title(ax, "Per-mouse trials + per-mouse fit lines | " + R.win(w).name);

    if opts.saveFigs
        exportgraphics(fig, fullfile(parentFolder, opts.outPrefix + "_PerMouseLines_" + R.win(w).name + ".png"), ...
            'Resolution',300,'BackgroundColor','white');
    end
end

% =========================================================
% FIG SET 3: GROUP STATS = Pearson r per mouse (compare windows)
%   - plot mean±SEM per window
%   - dots per mouse
%   - paired t-tests between windows
% =========================================================

% Build r matrix: rows = mice, cols = windows
% Use intersection of mice present in ALL windows (paired)
mouseLists = cell(numel(R.win),1);
for w = 1:numel(R.win)
    mouseLists{w} = cellstr(R.win(w).perMouse.ID);
end

commonMice = mouseLists{1};
for w = 2:numel(R.win)
    commonMice = intersect(commonMice, mouseLists{w}, 'stable');
end
commonMice = string(commonMice(:));

if numel(commonMice) < 2
    warning('Not enough common mice across all windows for paired comparisons (need >=2).');
else
    rMat = nan(numel(commonMice), numel(R.win));
    for w = 1:numel(R.win)
        pm = R.win(w).perMouse;
        for i = 1:numel(commonMice)
            idx = find(pm.ID == commonMice(i), 1, 'first');
            if ~isempty(idx)
                rMat(i,w) = pm.rPear(idx);
            end
        end
    end

    % Paired t-tests between windows
    pPair = nan(numel(R.win));
    for a = 1:numel(R.win)
        for b = a+1:numel(R.win)
            xa = rMat(:,a);
            xb = rMat(:,b);
            good = isfinite(xa) & isfinite(xb);
            if nnz(good) >= 2
                [~, p] = ttest(xa(good), xb(good)); % paired
                pPair(a,b) = p;
                pPair(b,a) = p;
            end
        end
    end

    % Plot mean±SEM with dots
    fig = figure('Color','w','Name','GroupStats_PearsonR');
    ax = axes(fig); hold(ax,'on');

    nW = numel(R.win);
    x = 1:nW;

    m = mean(rMat, 1, 'omitnan');
    sem = std(rMat, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(rMat),1));

    bar(ax, x, m);
    errorbar(ax, x, m, sem, 'k', 'LineStyle','none', 'LineWidth',1.5);

    % dots per mouse + connect lines
    for i = 1:size(rMat,1)
        y = rMat(i,:);
        if all(isfinite(y))
            plot(ax, x, y, '-', 'LineWidth', 1); % connect mouse across conditions
        end
        scatter(ax, x + 0.06*randn(1,nW), y, 45, 'filled');
    end

    set(ax,'XTick',x,'XTickLabel',cellstr(string({R.win.name})));
    ylabel(ax,'Pearson r (per mouse)');
    ylim(ax, [-1 1]);
    title(ax, sprintf('Pearson r per mouse across windows (paired t-tests in Command Window). n=%d mice', numel(commonMice)));

    % print p-values simply
    fprintf('\nPaired t-tests on Pearson r (common mice only, n=%d):\n', numel(commonMice));
    for a = 1:nW
        for b = a+1:nW
            fprintf('  %s vs %s: p = %.3g\n', R.win(a).name, R.win(b).name, pPair(a,b));
        end
    end

    % save
    if opts.saveFigs
        exportgraphics(fig, fullfile(parentFolder, opts.outPrefix + "_GroupStats_PearsonR_CompareWindows.png"), ...
            'Resolution',300,'BackgroundColor','white');
    end

    % store stats back into R (and update cache so figuresOnly keeps them)
    R.stats.commonMice = commonMice;
    R.stats.rMat = rMat;
    R.stats.pPair = pPair;
    save(cachePath, 'R', '-v7.3');
end

disp('Done.');
close all