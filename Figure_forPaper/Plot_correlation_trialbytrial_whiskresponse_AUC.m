clc; close all;

% =========================================================
% correlation_whisk_AUC_pertrials_NOshift.m
%
% 1) Cross-correlation (event-averaged traces) per mouse
% 2) AUC per event using different windows (GFP vs CBV) - NO SHIFTING
% 3) Pearson + fit line per mouse (AUC_GFP vs AUC_CBV)
% 4) Stats vs 0 (per-mouse slope p, group t-test)
%
% FIGS:
%   (1) xcorr curves: per mouse + grand mean
%   (2) AUC scatter: per mouse points + per mouse fit lines
%   (3) boxplot + histogram of slopes (animal averages)
% =========================================================

% --------------------- USER OPTIONS ----------------------
opts = struct();
opts.mode            = "rerun";        % "rerun" | "figuresOnly"
opts.mouseSelectMode = "include";      % "all" | "include" | "exclude"

opts.includeMice = { ...
    'NEACh001','NEACh007','NEACh008','NEACh009','NEACh010','NEACh011', ...
    'NEAChGi001','NEAChGi002','NEAChChR2002'};

opts.excludeMice  = {};

opts.saveFigs     = true;
opts.outPrefix    = "WhiskAUC";
opts.cacheName    = "correlation_whisk_AUC_pertrials.mat";

% Duration bin control
opts.binSelectMode = "include";   % "all" | "include" | "exclude"
opts.includeBins   = {'Whisk_2_to_5'};
opts.excludeBins   = {};

% Filter
Fs  = 30;
Fc  = 5;
ord = 2;

baselineIdx = 390:450;   % samples (pre)
stimOnIdx   = 451;       % sample index of onset (time 0)

% XCORR params
opts.maxLagSec      = 5;
opts.xcorrSeg_t0    = 0;
opts.xcorrSeg_t1    = 10;
opts.useZscoreXCorr = true;

% AUC windows (DIFFERENT for GFP and CBV)
aucDefs = struct();
aucDefs(1).name   = "AUC_def1";
aucDefs(1).gfp_t0 = 0;  aucDefs(1).gfp_t1 = 5;
aucDefs(1).cbv_t0 = 2;  aucDefs(1).cbv_t1 = 7;

% add more if you want:
% aucDefs(2).name="AUC_def2"; aucDefs(2).gfp_t0=2; aucDefs(2).gfp_t1=5; aucDefs(2).cbv_t0=3; aucDefs(2).cbv_t1=7;

% Plot sizes
opts.perMouseDotSize = 10;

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
    if ~isfield(S,'R'), error('Cache missing R.'); end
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

    % ----------------- select bins -----------------------
    binNames = string({bins.name}');
    switch opts.binSelectMode
        case "all"
            useBins = true(size(binNames));
        case "include"
            incB = string(opts.includeBins(:)); incB = incB(incB ~= "");
            if isempty(incB), error('includeBins empty.'); end
            useBins = ismember(binNames, incB);
        case "exclude"
            excB = string(opts.excludeBins(:)); excB = excB(excB ~= "");
            if isempty(excB), useBins = true(size(binNames));
            else, useBins = ~ismember(binNames, excB);
            end
        otherwise
            error('opts.binSelectMode must be "all" | "include" | "exclude".');
    end
    binsUse = bins(useBins);
    if isempty(binsUse), error('No duration bins selected.'); end

    % ----------------- init results struct ----------------
    R = struct();
    R.createdOn = datetime('now');
    R.parentFolder = string(parentFolder);
    R.selMice  = selMice;
    R.selPaths = selPaths;
    R.opts     = opts;
    R.params = struct('Fs',Fs,'Fc',Fc,'ord',ord,'baselineIdx',baselineIdx,'stimOnIdx',stimOnIdx);
    R.aucDefs = aucDefs;
    R.bins    = binsUse;

    for bI = 1:numel(binsUse)
        R.bin(bI).name = binsUse(bI).name;
        R.bin(bI).min  = binsUse(bI).min;
        R.bin(bI).max  = binsUse(bI).max;

        % xcorr storage (per mouse curves)
        R.bin(bI).xcorr.lagsSec = [];
        R.bin(bI).xcorr.curves  = [];     % [nLag x nMice]
        R.bin(bI).xcorr.mouseID = strings(0,1);
        R.bin(bI).xcorr.rMax    = [];
        R.bin(bI).xcorr.lagAtMaxSec = [];

        % AUC per definition
        for dI = 1:numel(aucDefs)
            pm = struct();
            pm.ID = strings(0,1);
            pm.nGood = [];
            pm.lagSec = [];            % stored from xcorr (for your manual use)
            pm.gfpWin = [];            % [t0 t1 len]
            pm.cbvWin = [];            % [t0 t1 len]
            pm.rPear = [];
            pm.pPear = [];
            pm.slope = [];
            pm.intercept = [];
            pm.pSlope = [];
            pm.AUC_GFP = {};
            pm.AUC_CBV = {};
            R.bin(bI).auc(dI).name = aucDefs(dI).name;
            R.bin(bI).auc(dI).perMouse = pm;
        end
    end

    % =====================================================
    % COMPUTE
    % =====================================================
    for m = 1:numel(selMice)
        aID = selMice(m);
        fpath = selPaths(m);

        if exist(fpath,'file') ~= 2
            warning('%s: missing file. Skipping.', aID);
            continue;
        end

        S = load(fpath, 'EventData');
        if ~isfield(S,'EventData') || isempty(S.EventData)
            warning('%s: EventData missing. Skipping.', aID);
            continue;
        end
        EventData = S.EventData;

        % durations
        try
            dur = double(EventData.CBV.P_NE.whisk.duration(:));
        catch
            warning('%s: whisk duration missing. Skipping.', aID);
            continue;
        end

        % signals
        try
            GFP0 = EventData.GFP.P_NE.whisk.NormData;
            CBV0 = EventData.CBV.P_NE.whisk.NormData;
        catch
            warning('%s: missing GFP/CBV whisk NormData. Skipping.', aID);
            continue;
        end

        nSamp = size(GFP0,1);
        nEv   = size(GFP0,2);
        if numel(dur) ~= nEv
            n = min(numel(dur), nEv);
            dur = dur(1:n);
            GFP0 = GFP0(:,1:n);
            CBV0 = CBV0(:,1:n);
            nEv = n;
        end

        blIdx = baselineIdx(baselineIdx>=1 & baselineIdx<=nSamp);
        if numel(blIdx) < 5
            warning('%s: baselineIdx too short. Skipping.', aID);
            continue;
        end

        % filter + baseline subtract
        GFPf = nan(size(GFP0));
        CBVf = nan(size(CBV0));
        for k = 1:nEv
            GFPf(:,k) = filtfilt(b,a,double(GFP0(:,k)));
            CBVf(:,k) = filtfilt(b,a,double(CBV0(:,k)));
            GFPf(:,k) = GFPf(:,k) - mean(GFPf(blIdx,k),'omitnan');
            CBVf(:,k) = CBVf(:,k) - mean(CBVf(blIdx,k),'omitnan');
        end

        % xcorr segment
        seg0 = stimOnIdx + round(opts.xcorrSeg_t0*Fs);
        seg1 = stimOnIdx + round(opts.xcorrSeg_t1*Fs) - 1;
        segIdx = seg0:seg1;
        segIdx = segIdx(segIdx>=1 & segIdx<=nSamp);
        if numel(segIdx) < 10
            warning('%s: xcorr segment too short. Skipping mouse.', aID);
            continue;
        end
        maxLagSamp = max(1, round(opts.maxLagSec * Fs));

        % ---- per duration bin ----
        for bI = 1:numel(binsUse)
            idxEv = find(dur >= binsUse(bI).min & dur < binsUse(bI).max);
            if isempty(idxEv), continue; end

            GFPb = GFPf(:, idxEv);
            CBVb = CBVf(:, idxEv);

            % -------------------------
            % 1) Cross-correlation (event-averaged)
            % -------------------------
            gMean = mean(GFPb(segIdx,:), 2, 'omitnan');
            cMean = mean(CBVb(segIdx,:), 2, 'omitnan');

            if opts.useZscoreXCorr
                gX = (gMean - mean(gMean,'omitnan')) ./ std(gMean,0,'omitnan');
                cX = (cMean - mean(cMean,'omitnan')) ./ std(cMean,0,'omitnan');
            else
                gX = gMean; cX = cMean;
            end

            [xc,lags] = xcorr(gX, cX, maxLagSamp, 'coeff'); % xcorr(GFP,CBV)
            lagsSec = lags(:)./Fs;

            [rMax, iMax] = max(xc);
            lagAtMaxSec = lagsSec(iMax);

            if isempty(R.bin(bI).xcorr.lagsSec)
                R.bin(bI).xcorr.lagsSec = lagsSec;
                R.bin(bI).xcorr.curves  = xc(:);
            else
                if numel(R.bin(bI).xcorr.lagsSec) == numel(lagsSec)
                    R.bin(bI).xcorr.curves(:,end+1) = xc(:); %#ok<AGROW>
                end
            end
            R.bin(bI).xcorr.mouseID(end+1,1) = aID;
            R.bin(bI).xcorr.rMax(end+1,1) = rMax;
            R.bin(bI).xcorr.lagAtMaxSec(end+1,1) = lagAtMaxSec;

            % -------------------------
            % 2) AUC per event (NO SHIFTING)
            % -------------------------
            for dI = 1:numel(aucDefs)
                g_t0 = aucDefs(dI).gfp_t0; g_t1 = aucDefs(dI).gfp_t1;
                c_t0 = aucDefs(dI).cbv_t0; c_t1 = aucDefs(dI).cbv_t1;

                g0 = stimOnIdx + round(g_t0*Fs);
                g1 = stimOnIdx + round(g_t1*Fs) - 1;
                c0 = stimOnIdx + round(c_t0*Fs);
                c1 = stimOnIdx + round(c_t1*Fs) - 1;

                gIdx = (g0:g1); gIdx = gIdx(gIdx>=1 & gIdx<=nSamp);
                cIdx = (c0:c1); cIdx = cIdx(cIdx>=1 & cIdx<=nSamp);
                if numel(gIdx) < 5 || numel(cIdx) < 5, continue; end

                tG = (0:(numel(gIdx)-1))'./Fs;
                tC = (0:(numel(cIdx)-1))'./Fs;

                nTr = size(GFPb,2);
                AUCg = nan(nTr,1);
                AUCc = nan(nTr,1);
                for k = 1:nTr
                    yg = GFPb(gIdx,k);
                    yc = CBVb(cIdx,k);
                    if all(isfinite(yg)) && all(isfinite(yc))
                        AUCg(k) = trapz(tG, yg);
                        AUCc(k) = trapz(tC, yc);
                    end
                end

                good = isfinite(AUCg) & isfinite(AUCc);
                if nnz(good) < 3, continue; end

                x = AUCg(good);
                y = AUCc(good);

                % 3) Pearson + slope per mouse
                [rPear, pPear] = corr(x, y, 'Type','Pearson');

                T = table(x, y, 'VariableNames', {'GFP_AUC','CBV_AUC'});
                mdl = fitlm(T, 'CBV_AUC ~ GFP_AUC');
                slope = mdl.Coefficients.Estimate(2);
                intercept = mdl.Coefficients.Estimate(1);
                pSlope = mdl.Coefficients.pValue(2);

                pm = R.bin(bI).auc(dI).perMouse;
                pm.ID(end+1,1) = aID;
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

                R.bin(bI).auc(dI).perMouse = pm;
            end
        end
    end

    save(cachePath, 'R', '-v7.3');
    fprintf('Saved cache: %s\n', cachePath);
end

% =========================================================
% FIGURE 1: XCORR curves per mouse + grand mean + mean lag
% =========================================================
for bI = 1:numel(R.bin)
    lagsSec = R.bin(bI).xcorr.lagsSec;
    X = R.bin(bI).xcorr.curves;
    if isempty(lagsSec) || isempty(X), continue; end

    fig = figure('Color','w','Name',"XCorr_"+R.bin(bI).name);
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
    title(ax, sprintf('%s: xcorr per mouse + mean', R.bin(bI).name));

    lagV = R.bin(bI).xcorr.lagAtMaxSec;
    fprintf('\n%s: mean lag@max = %.4f s (SD=%.4f, n=%d)\n', ...
        R.bin(bI).name, mean(lagV,'omitnan'), std(lagV,0,'omitnan'), numel(lagV));

    if opts.saveFigs
        exportgraphics(fig, fullfile(R.parentFolder, opts.outPrefix + "_Fig1_XCorr_" + R.bin(bI).name + ".png"), ...
            'Resolution',300,'BackgroundColor','white');
    end
end

% =========================================================
% FIGURE 2: Pearson scatter per mouse + fit lines (AUC)
% =========================================================
for bI = 1:numel(R.bin)
    for dI = 1:numel(R.bin(bI).auc)
        pm = R.bin(bI).auc(dI).perMouse;
        if isempty(pm.ID), continue; end

        fig = figure('Color','w','Name',"AUCscatter_"+R.bin(bI).name+"_"+R.bin(bI).auc(dI).name);
        ax = axes(fig); hold(ax,'on');

        C = lines(numel(pm.ID));
        for i = 1:numel(pm.ID)
            x = pm.AUC_GFP{i};
            y = pm.AUC_CBV{i};

            scatter(ax, x, y, opts.perMouseDotSize, 'filled', ...
                'MarkerFaceColor', C(i,:), 'MarkerEdgeColor','none');

            if isfinite(pm.slope(i)) && isfinite(pm.intercept(i)) && numel(x)>=2
                xFit = linspace(min(x), max(x), 60);
                yFit = pm.slope(i)*xFit + pm.intercept(i);
                plot(ax, xFit, yFit, '-', 'LineWidth', 2, 'Color', C(i,:));
            end

            % label with mouse + r
            if ~isempty(x)
                xlab = max(x);
                ylab = pm.slope(i)*xlab + pm.intercept(i);
                text(ax, xlab, ylab, "  "+pm.ID(i)+sprintf(' (r=%.2f)', pm.rPear(i)), ...
                    'Interpreter','none','FontSize',8,'Color',C(i,:));
            end
        end

        xlabel(ax,'GFP AUC');
        ylabel(ax,'CBV AUC');
        title(ax, sprintf('%s | %s: per-mouse AUC scatter + fit lines', R.bin(bI).name, R.bin(bI).auc(dI).name));
        axis(ax,'square');

        if opts.saveFigs
            exportgraphics(fig, fullfile(R.parentFolder, opts.outPrefix + "_Fig2_AUCScatter_" + R.bin(bI).name + "_" + R.bin(bI).auc(dI).name + ".png"), ...
                'Resolution',300,'BackgroundColor','white');
        end
    end
end

% =========================================================
% FIGURE 3: Slope distribution (boxplot + histogram)
% + STATS: per mouse + group t-test vs 0
% =========================================================
for bI = 1:numel(R.bin)
    for dI = 1:numel(R.bin(bI).auc)
        pm = R.bin(bI).auc(dI).perMouse;
        if isempty(pm.ID), continue; end

        slopes = pm.slope(:);
        rVals  = pm.rPear(:);

        goodS = isfinite(slopes);
        slopes = slopes(goodS);
        IDs = pm.ID(goodS);
        pSlope = pm.pSlope(goodS);

        % ---- Figure: boxplot + histogram ----
        fig = figure('Color','w','Name',"SlopeDist_"+R.bin(bI).name+"_"+R.bin(bI).auc(dI).name);

        % boxplot
        subplot(1,2,1);
        boxplot(slopes);
        hold on;
        scatter(ones(size(slopes)) + 0.06*randn(size(slopes)), slopes, 60, 'filled');
        ylabel('Slope (CBV_AUC ~ GFP_AUC)');
        title(sprintf('%s | %s: slopes (per mouse)', R.bin(bI).name, R.bin(bI).auc(dI).name));
        grid on;

        % histogram
        subplot(1,2,2);
        histogram(slopes, max(5, round(numel(slopes)/2)));
        xlabel('Slope');
        ylabel('Count');
        title('Histogram of slopes');
        grid on;

        if opts.saveFigs
            exportgraphics(fig, fullfile(R.parentFolder, opts.outPrefix + "_Fig3_SlopeDist_" + R.bin(bI).name + "_" + R.bin(bI).auc(dI).name + ".png"), ...
                'Resolution',300,'BackgroundColor','white');
        end

        % ---- Per-mouse significance (slope) ----
        fprintf('\n=== %s | %s: per-mouse slope significance (pSlope) ===\n', ...
            R.bin(bI).name, R.bin(bI).auc(dI).name);
        for i = 1:numel(IDs)
            fprintf('  %s: slope=%.4g  pSlope=%.3g\n', IDs(i), slopes(i), pSlope(i));
        end

        % ---- Group t-test vs 0 ----
        if numel(slopes) >= 2
            [~, pT, ci, stats] = ttest(slopes, 0);
            fprintf('\n--- Group one-sample t-test (slope vs 0) ---\n');
            fprintf('  n=%d, mean=%.4g, SD=%.4g, t(%d)=%.3f, p=%.3g, CI=[%.4g %.4g]\n', ...
                numel(slopes), mean(slopes,'omitnan'), std(slopes,0,'omitnan'), stats.df, stats.tstat, pT, ci(1), ci(2));
        else
            fprintf('\nNot enough mice for group t-test (need >=2).\n');
        end

        % Optional: group t-test on r vs 0 (animal averages)
        rVals = rVals(isfinite(rVals));
        if numel(rVals) >= 2
            [~, pTr, ciR, statsR] = ttest(rVals, 0);
            fprintf('--- Group one-sample t-test (Pearson r vs 0) ---\n');
            fprintf('  n=%d, mean=%.4g, SD=%.4g, t(%d)=%.3f, p=%.3g, CI=[%.4g %.4g]\n', ...
                numel(rVals), mean(rVals,'omitnan'), std(rVals,0,'omitnan'), statsR.df, statsR.tstat, pTr, ciR(1), ciR(2));
        end
    end
end

% Save updated R (so figuresOnly can reuse everything)
save(cachePath, 'R', '-v7.3');
disp('Done.');