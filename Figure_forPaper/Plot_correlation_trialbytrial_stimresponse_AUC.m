clc; close all;

% =========================================================
% correlation_evoked_AUC_pertrials.m
%
% Stim-evoked correlation analysis using:
%   1) Cross-correlation (event-averaged traces) per mouse
%   2) AUC per trial using different windows for GFP vs CBV (NO SHIFT)
%   3) Pearson + fit line per mouse (AUC points)
%   4) Stats: per-mouse significance + group t-test vs 0
%
% DATA PATH (per mouse):
%   ParentFolder\AnimalID\CombinedImaging\AnimalID_EventData.mat
%
% CACHE:
%   correlation_evoked_AUC_pertrials.mat
%
% FIGS:
%   (1) xcorr curves per mouse superimposed + grand mean (and mean lag)
%   (2) AUC scatter per mouse + fit lines superimposed
%   (3) boxplot + histogram of slopes (animal averages)
% =========================================================

% --------------------- USER OPTIONS ----------------------
opts = struct();

opts.mode            = "rerun";        % "rerun" | "figuresOnly"
opts.mouseSelectMode = "include";      % "all" | "include" | "exclude"

opts.includeMice = { ...
    'NEACh007','NEACh008','NEACh009','NEACh010','NEACh011', ...
    'NEAChGi001','NEAChGi002','NEAChChR2002'};

opts.excludeMice  = {};

opts.saveFigs     = true;
opts.outPrefix    = "EvokedAUC";
opts.cacheName    = "correlation_evoked_AUC_pertrials.mat";

% Stim selection
stimNameTarget = 'RPadSol';   % 

% --------------------- ANALYSIS PARAMS -------------------
Fs  = 30;
Fc  = 5;
ord = 2;

baselineIdx = 390:450;   % samples (pre)
stimOnIdx   = 451;       % sample index of onset (time 0)

% ---- Cross-correlation settings ----
opts.maxLagSec      = 5;     % search +/- this lag
opts.xcorrSeg_t0    = 0;     % xcorr segment relative to onset
opts.xcorrSeg_t1    = 10;    % seconds
opts.useZscoreXCorr = true; % zscore segment before xcorr

% ---- AUC windows (DIFFERENT windows allowed) ----
% Add multiple definitions if desired; figures/stats run per definition.
aucDefs = struct();
aucDefs(1).name   = "AUC_def1";
aucDefs(1).gfp_t0 = 0;  aucDefs(1).gfp_t1 = 5;
aucDefs(1).cbv_t0 = 1;  aucDefs(1).cbv_t1 = 6;

% Plot sizes
opts.perMouseDotSize = 10;

% --------------------- paths -----------------------------
parentFolder = pwd;
cachePath    = fullfile(parentFolder, opts.cacheName);
eventFileName = @(aID) fullfile(parentFolder, aID, "CombinedImaging", aID + "_EventData.mat");

% --------------------- filter ----------------------------
[b,a] = butter(ord, Fc/(Fs/2), 'low');

% =========================================================
% LOAD CACHE OR RERUN
% =========================================================
if opts.mode == "figuresOnly"
    if exist(cachePath,'file') ~= 2
        error('figuresOnly requested but cache not found: %s', cachePath);
    end
    S = load(cachePath, 'R');
    if ~isfield(S,'R'), error('Cache exists but missing R.'); end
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
            d = dir(parentFolder); d = d([d.isdir]);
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
            d = dir(parentFolder); d = d([d.isdir]);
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

    % ----------------- init results -----------------------
    R = struct();
    R.createdOn = datetime('now');
    R.parentFolder = string(parentFolder);
    R.selMice  = selMice;
    R.selPaths = selPaths;
    R.opts     = opts;

    R.params = struct('Fs',Fs,'Fc',Fc,'ord',ord,'baselineIdx',baselineIdx,'stimOnIdx',stimOnIdx, ...
                      'stimNameTarget',stimNameTarget);
    R.aucDefs = aucDefs;

    % xcorr storage (one curve per mouse)
    R.xcorr = struct();
    R.xcorr.lagsSec = [];
    R.xcorr.curves  = []; % [nLag x nMice]
    R.xcorr.mouseID = strings(0,1);
    R.xcorr.rMax    = [];
    R.xcorr.lagAtMaxSec = [];

    % AUC/per-mouse per definition
    for dI = 1:numel(aucDefs)
        R.auc(dI).name = aucDefs(dI).name;
        pm = struct();
        pm.ID = strings(0,1);
        pm.nTrials = [];
        pm.nGood   = [];
        pm.lagSec  = [];      % lag@max from xcorr (for your manual use)
        pm.gfpWin  = [];      % [t0 t1 len]
        pm.cbvWin  = [];      % [t0 t1 len]
        pm.rPear   = [];
        pm.pPear   = [];
        pm.slope   = [];
        pm.intercept = [];
        pm.pSlope  = [];
        pm.AUC_GFP = {};
        pm.AUC_CBV = {};
        R.auc(dI).perMouse = pm;
    end

    % =====================================================
    % MAIN LOOP
    % =====================================================
    for i = 1:numel(selPaths)
        aID = selMice(i);

        if exist(selPaths(i),'file') ~= 2
            warning('%s: missing file: %s. Skipping.', aID, selPaths(i));
            continue;
        end

        S = load(selPaths(i), 'EventData');
        if ~isfield(S,'EventData') || isempty(S.EventData)
            warning('%s: EventData missing. Skipping.', aID);
            continue;
        end
        EventData = S.EventData;

        % ---- required fields ----
        try
            solNames = EventData.GFP.P_NE.stim.solenoidName;
            GFP0     = EventData.GFP.P_NE.stim.NormData;
            CBV0     = EventData.CBV.P_NE.stim.NormData;
        catch
            warning('%s: missing required fields (GFP/CBV stim). Skipping.', aID);
            continue;
        end

        % ---- pick trials for this stim ----
        useLoc = find(strcmp(solNames, stimNameTarget));
        if isempty(useLoc)
            warning('%s: no trials with solenoidName == "%s". Skipping.', aID, stimNameTarget);
            continue;
        end

        GFPData  = GFP0(:, useLoc);
        CBVData  = CBV0(:, useLoc);

        nSamp = size(GFPData,1);
        nTr   = size(GFPData,2);

        blIdx = baselineIdx(baselineIdx>=1 & baselineIdx<=nSamp);
        if numel(blIdx) < 5
            warning('%s: baselineIdx invalid after clipping. Skipping.', aID);
            continue;
        end

        % ---- filter + baseline subtract ----
        GFPf = nan(size(GFPData));
        CBVf = nan(size(CBVData));
        for k = 1:nTr
            GFPf(:,k) = filtfilt(b,a,double(GFPData(:,k)));
            CBVf(:,k) = filtfilt(b,a,double(CBVData(:,k)));

            GFPf(:,k) = GFPf(:,k) - mean(GFPf(blIdx,k),'omitnan');
            CBVf(:,k) = CBVf(:,k) - mean(CBVf(blIdx,k),'omitnan');
        end

        % =================================================
        % 1) Cross-correlation (EVENT-AVERAGED traces)
        % =================================================
        seg0 = stimOnIdx + round(opts.xcorrSeg_t0*Fs);
        seg1 = stimOnIdx + round(opts.xcorrSeg_t1*Fs) - 1;
        segIdx = seg0:seg1;
        segIdx = segIdx(segIdx>=1 & segIdx<=nSamp);

        if numel(segIdx) < 10
            warning('%s: xcorr segment too short after clipping. Skipping xcorr.', aID);
            continue;
        end

        gMean = mean(GFPf(segIdx,:), 2, 'omitnan');
        cMean = mean(CBVf(segIdx,:), 2, 'omitnan');

        if opts.useZscoreXCorr
            gX = (gMean - mean(gMean,'omitnan')) ./ std(gMean,0,'omitnan');
            cX = (cMean - mean(cMean,'omitnan')) ./ std(cMean,0,'omitnan');
        else
            gX = gMean; cX = cMean;
        end

        maxLagSamp = max(1, round(opts.maxLagSec * Fs));
        [xc,lags]  = xcorr(gX, cX, maxLagSamp, 'coeff'); % xcorr(GFP,CBV)
        lagsSec = lags(:)./Fs;

        [rMax, iMax] = max(xc);
        lagAtMaxSec  = lagsSec(iMax);

        if isempty(R.xcorr.lagsSec)
            R.xcorr.lagsSec = lagsSec;
            R.xcorr.curves  = xc(:);
        else
            if numel(R.xcorr.lagsSec) == numel(lagsSec)
                R.xcorr.curves(:,end+1) = xc(:); %#ok<AGROW>
            end
        end
        R.xcorr.mouseID(end+1,1) = aID;
        R.xcorr.rMax(end+1,1) = rMax;
        R.xcorr.lagAtMaxSec(end+1,1) = lagAtMaxSec;

        % =================================================
        % 2) AUC per trial (NO SHIFTING)
        % 3) Pearson + slope per mouse
        % =================================================
        for dI = 1:numel(aucDefs)
            g_t0 = aucDefs(dI).gfp_t0; g_t1 = aucDefs(dI).gfp_t1;
            c_t0 = aucDefs(dI).cbv_t0; c_t1 = aucDefs(dI).cbv_t1;

            g0 = stimOnIdx + round(g_t0*Fs);
            g1 = stimOnIdx + round(g_t1*Fs) - 1;
            c0 = stimOnIdx + round(c_t0*Fs);
            c1 = stimOnIdx + round(c_t1*Fs) - 1;

            gIdx = g0:g1; gIdx = gIdx(gIdx>=1 & gIdx<=nSamp);
            cIdx = c0:c1; cIdx = cIdx(cIdx>=1 & cIdx<=nSamp);

            if numel(gIdx) < 5 || numel(cIdx) < 5
                warning('%s: %s AUC window too short after clipping. Skipping.', aID, aucDefs(dI).name);
                continue;
            end

            tG = (0:(numel(gIdx)-1))'./Fs;
            tC = (0:(numel(cIdx)-1))'./Fs;

            AUCg = nan(nTr,1);
            AUCc = nan(nTr,1);
            for k = 1:nTr
                yg = GFPf(gIdx,k);
                yc = CBVf(cIdx,k);
                if all(isfinite(yg)) && all(isfinite(yc))
                    AUCg(k) = trapz(tG, yg);
                    AUCc(k) = trapz(tC, yc);
                end
            end

            good = isfinite(AUCg) & isfinite(AUCc);
            if nnz(good) < 3
                warning('%s: %s has <3 good trials. Skipping.', aID, aucDefs(dI).name);
                continue;
            end

            x = AUCg(good);
            y = AUCc(good);

            [rPear, pPear] = corr(x, y, 'Type','Pearson');

            T = table(x, y, 'VariableNames', {'GFP_AUC','CBV_AUC'});
            mdl = fitlm(T, 'CBV_AUC ~ GFP_AUC');
            slope = mdl.Coefficients.Estimate(2);
            intercept = mdl.Coefficients.Estimate(1);
            pSlope = mdl.Coefficients.pValue(2);

            pm = R.auc(dI).perMouse;
            pm.ID(end+1,1) = aID;
            pm.nTrials(end+1,1) = nTr;
            pm.nGood(end+1,1) = nnz(good);
            pm.lagSec(end+1,1) = lagAtMaxSec;
            pm.gfpWin(end+1,:) = [g_t0, g_t1, (g_t1-g_t0)];
            pm.cbvWin(end+1,:) = [c_t0, c_t1, (c_t1-c_t0)];
            pm.rPear(end+1,1) = rPear;
            pm.pPear(end+1,1) = pPear;
            pm.slope(end+1,1) = slope;
            pm.intercept(end+1,1) = intercept;
            pm.pSlope(end+1,1) = pSlope;
            pm.AUC_GFP{end+1,1} = x;
            pm.AUC_CBV{end+1,1} = y;
            R.auc(dI).perMouse = pm;

            fprintf('OK: %s | %s | nGood=%d/%d | lag=%.3fs | r=%.3f p=%.3g | slope=%.3g pSlope=%.3g\n', ...
                aID, aucDefs(dI).name, nnz(good), nTr, lagAtMaxSec, rPear, pPear, slope, pSlope);
        end
    end

    % Save cache
    save(cachePath, 'R', '-v7.3');
    fprintf('Saved cache: %s\n', cachePath);
end

% =========================================================
% FIGURE 1: XCORR curves per mouse + grand mean + mean lag
% =========================================================
if ~isempty(R.xcorr.curves)
    lagsSec = R.xcorr.lagsSec;
    X = R.xcorr.curves;

    fig = figure('Color','w','Name',"Fig1_XCorr_"+stimNameTarget);
    ax = axes(fig); hold(ax,'on');

    for i = 1:size(X,2)
        plot(ax, lagsSec, X(:,i), '-', 'LineWidth', 1);
    end
    mX = mean(X,2,'omitnan');
    plot(ax, lagsSec, mX, 'k-', 'LineWidth', 3);

    [~,iPk] = max(mX);
    plot(ax, lagsSec(iPk), mX(iPk), 'ko', 'MarkerFaceColor','k');

    xlabel(ax,'Lag (s)  [xcorr(GFP,CBV)]');
    ylabel(ax,'xcorr coeff');
    title(ax, sprintf('%s: xcorr per mouse + grand mean', stimNameTarget));

    lagV = R.xcorr.lagAtMaxSec;
    fprintf('\n%s: mean lag@max = %.4f s (SD=%.4f, n=%d)\n', ...
        stimNameTarget, mean(lagV,'omitnan'), std(lagV,0,'omitnan'), numel(lagV));

    % annotate on plot
    txt = sprintf('mean lag@max = %.3f s (SD %.3f), n=%d', ...
        mean(lagV,'omitnan'), std(lagV,0,'omitnan'), numel(lagV));
    xlimv = xlim(ax); ylimv = ylim(ax);
    text(ax, xlimv(1)+0.02*range(xlimv), ylimv(2)-0.06*range(ylimv), txt, ...
        'FontSize',10, 'BackgroundColor','w', 'EdgeColor',[0.2 0.2 0.2]);

    if opts.saveFigs
        exportgraphics(fig, fullfile(R.parentFolder, opts.outPrefix + "_Fig1_XCorr_" + stimNameTarget + ".png"), ...
            'Resolution',300,'BackgroundColor','white');
    end
else
    warning('No xcorr curves available to plot.');
end

% =========================================================
% FIGURE 2: AUC scatter per mouse + fit lines superimposed
% =========================================================
for dI = 1:numel(R.auc)
    pm = R.auc(dI).perMouse;
    if isempty(pm.ID), continue; end

    fig = figure('Color','w','Name',"Fig2_AUCScatter_"+stimNameTarget+"_"+R.auc(dI).name);
    ax = axes(fig); hold(ax,'on');
    C = lines(numel(pm.ID));

    for i = 1:numel(pm.ID)
        x = pm.AUC_GFP{i};
        y = pm.AUC_CBV{i};

        scatter(ax, x, y, opts.perMouseDotSize, 'filled', ...
            'MarkerFaceColor', C(i,:), 'MarkerEdgeColor','none');

        if numel(x) >= 2 && all(isfinite([pm.slope(i), pm.intercept(i)]))
            xFit = linspace(min(x), max(x), 60);
            yFit = pm.slope(i)*xFit + pm.intercept(i);
            plot(ax, xFit, yFit, '-', 'LineWidth', 2, 'Color', C(i,:));
        end

        if ~isempty(x)
            xlab = max(x);
            ylab = pm.slope(i)*xlab + pm.intercept(i);
            text(ax, xlab, ylab, "  "+pm.ID(i)+sprintf(' (r=%.2f)', pm.rPear(i)), ...
                'Interpreter','none','FontSize',8,'Color',C(i,:));
        end
    end

    xlabel(ax,'GFP AUC');
    ylabel(ax,'CBV AUC');
    title(ax, sprintf('%s | %s: AUC scatter + per-mouse fits', stimNameTarget, R.auc(dI).name));
    axis(ax,'square');

    if opts.saveFigs
        exportgraphics(fig, fullfile(R.parentFolder, opts.outPrefix + "_Fig2_AUCScatter_" + stimNameTarget + "_" + R.auc(dI).name + ".png"), ...
            'Resolution',300,'BackgroundColor','white');
    end
end

% =========================================================
% FIGURE 3: Boxplot + histogram of slopes, plus STATS
% =========================================================
for dI = 1:numel(R.auc)
    pm = R.auc(dI).perMouse;
    if isempty(pm.ID), continue; end

    slopes = pm.slope(:);
    pSlope = pm.pSlope(:);
    rVals  = pm.rPear(:);

    good = isfinite(slopes);
    slopes = slopes(good);
    pSlope = pSlope(good);
    IDs = pm.ID(good);

    fig = figure('Color','w','Name',"Fig3_SlopeDist_"+stimNameTarget+"_"+R.auc(dI).name);

    subplot(1,2,1);
    boxplot(slopes);
    hold on;
    scatter(ones(size(slopes)) + 0.06*randn(size(slopes)), slopes, 60, 'filled');
    ylabel('Slope (CBV_AUC ~ GFP_AUC)');
    title(sprintf('%s | %s: slopes (per mouse)', stimNameTarget, R.auc(dI).name));
    grid on;

    subplot(1,2,2);
    histogram(slopes, max(5, round(numel(slopes)/2)));
    xlabel('Slope');
    ylabel('Count');
    title('Histogram of slopes');
    grid on;

    if opts.saveFigs
        exportgraphics(fig, fullfile(R.parentFolder, opts.outPrefix + "_Fig3_SlopeDist_" + stimNameTarget + "_" + R.auc(dI).name + ".png"), ...
            'Resolution',300,'BackgroundColor','white');
    end

    % ---------- STATS ----------
    fprintf('\n=== %s | %s: per-mouse significance ===\n', stimNameTarget, R.auc(dI).name);
    for i = 1:numel(IDs)
        fprintf('  %s: slope=%.4g  pSlope=%.3g\n', IDs(i), slopes(i), pSlope(i));
    end

    if numel(slopes) >= 2
        [~, pT, ci, stats] = ttest(slopes, 0);
        fprintf('\n--- Group one-sample t-test (slope vs 0) ---\n');
        fprintf('  n=%d, mean=%.4g, SD=%.4g, t(%d)=%.3f, p=%.3g, CI=[%.4g %.4g]\n', ...
            numel(slopes), mean(slopes,'omitnan'), std(slopes,0,'omitnan'), stats.df, stats.tstat, pT, ci(1), ci(2));
    else
        fprintf('\nNot enough mice for group t-test on slopes (need >=2).\n');
    end

    rVals = rVals(isfinite(rVals));
    if numel(rVals) >= 2
        [~, pTr, ciR, statsR] = ttest(rVals, 0);
        fprintf('--- Group one-sample t-test (Pearson r vs 0) ---\n');
        fprintf('  n=%d, mean=%.4g, SD=%.4g, t(%d)=%.3f, p=%.3g, CI=[%.4g %.4g]\n', ...
            numel(rVals), mean(rVals,'omitnan'), std(rVals,0,'omitnan'), statsR.df, statsR.tstat, pTr, ciR(1), ciR(2));
    end
end

save(cachePath, 'R', '-v7.3');
disp('Done.');