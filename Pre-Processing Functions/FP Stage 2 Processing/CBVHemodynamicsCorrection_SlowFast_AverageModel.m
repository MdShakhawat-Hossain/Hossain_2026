%% Read ALL Slow/Fast parameter files (no per-animal averaging), plot ALL values, and save pooled (LH+RH) model
% Per your request:
%   - Keep the SAME CBVCorrection struct layout (LH + RH both present, Slow/Fast, Inter/Slope)
%   - Population estimate is computed using ALL values across ALL files and BOTH sides (LH+RH pooled)
%   - The pooled value is then assigned to BOTH LH and RH in the saved model (same value both sides)
%   - Plot shows ALL per-file values (LH and RH separately) in 2x2 subplot
% Saves:
%   1) PNG plot
%   2) CBVCorrection_AverageModel_SlowFast.mat with variable CBVCorrection

clear; clc; close all

%% ===================== USER PARAMS =====================
filePattern  = '*_FiberDataCBVCorrectionParameters_SlowFast.mat';
useMedianPop = true;   % true=median across ALL values (LH+RH pooled), false=mean
figPngName   = 'CBVCorrectionParams_SlowFast_AllFiles_2x2.png';
outMatName   = 'CBVCorrection_AverageModel_SlowFast.mat';

%% ===================== FIND FILES =====================
files = dir(filePattern);
if isempty(files)
    error('No files found matching pattern: %s (cwd = %s)', filePattern, pwd);
end
fprintf('Found %d files.\n', numel(files));

%% ===================== COLLECT PER-FILE VALUES =====================
FileVals = table('Size',[0 10], ...
    'VariableTypes',{'string','string','double','double','double','double','double','double','double','double'}, ...
    'VariableNames',{'File','MouseID', ...
    'LH_Slow_Inter','LH_Slow_Slope','LH_Fast_Inter','LH_Fast_Slope', ...
    'RH_Slow_Inter','RH_Slow_Slope','RH_Fast_Inter','RH_Fast_Slope'});

hemoParamsSet = false;
HemoParams = struct();

for i = 1:numel(files)
    fn = files(i).name;

    % parse mouse ID = prefix before first underscore (only for optional labeling)
    parts = split(string(fn),'_');
    mouseID = parts(1);

    try
        S = load(fn);

        if ~isfield(S,'CBVCorrection')
            warning('Skipping %s (no CBVCorrection struct).', fn);
            continue;
        end
        C = S.CBVCorrection;

        % Keep one copy of HemoParams if present
        if ~hemoParamsSet && isfield(C,'HemoParams')
            HemoParams = C.HemoParams;
            hemoParamsSet = true;
        end

        ok = isfield(C,'Percent') && isfield(C.Percent,'LH') && isfield(C.Percent,'RH') && ...
             isfield(C.Percent.LH,'Slow') && isfield(C.Percent.LH,'Fast') && ...
             isfield(C.Percent.RH,'Slow') && isfield(C.Percent.RH,'Fast') && ...
             isfield(C.Percent.LH.Slow,'Inter') && isfield(C.Percent.LH.Slow,'Slope') && ...
             isfield(C.Percent.LH.Fast,'Inter') && isfield(C.Percent.LH.Fast,'Slope') && ...
             isfield(C.Percent.RH.Slow,'Inter') && isfield(C.Percent.RH.Slow,'Slope') && ...
             isfield(C.Percent.RH.Fast,'Inter') && isfield(C.Percent.RH.Fast,'Slope');

        if ~ok
            warning('Skipping %s (missing expected fields).', fn);
            continue;
        end

        LH_Slow_Inter = double(C.Percent.LH.Slow.Inter);
        LH_Slow_Slope = double(C.Percent.LH.Slow.Slope);

        LH_Fast_Inter = double(C.Percent.LH.Fast.Inter);
        LH_Fast_Slope = double(C.Percent.LH.Fast.Slope);

        RH_Slow_Inter = double(C.Percent.RH.Slow.Inter);
        RH_Slow_Slope = double(C.Percent.RH.Slow.Slope);

        RH_Fast_Inter = double(C.Percent.RH.Fast.Inter);
        RH_Fast_Slope = double(C.Percent.RH.Fast.Slope);

        FileVals = [FileVals; {string(fn), mouseID, ...
            LH_Slow_Inter, LH_Slow_Slope, LH_Fast_Inter, LH_Fast_Slope, ...
            RH_Slow_Inter, RH_Slow_Slope, RH_Fast_Inter, RH_Fast_Slope}]; %#ok<AGROW>

    catch ME
        warning('Failed loading %s: %s', fn, ME.message);
    end
end

if isempty(FileVals)
    error('No usable files found (CBVCorrection fields missing in all).');
end

fprintf('Usable files: %d\n', height(FileVals));

%% ===================== 2x2 PLOT (ALL FILE VALUES) =====================
x = (1:height(FileVals))';

f = figure('Color','w');
tlo = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

% Slow Intercepts
nexttile; hold on;
plot(x, FileVals.LH_Slow_Inter, 'o', 'LineWidth', 1);
plot(x, FileVals.RH_Slow_Inter, 'o', 'LineWidth', 1);
title('Slow Intercepts (all files)');
ylabel('Intercept'); xlabel('File #');
legend({'LH','RH'},'Location','best'); legend boxoff;
grid on; xlim([0.5, max(x)+0.5]);
axis square

% Slow Slopes
nexttile; hold on;
plot(x, FileVals.LH_Slow_Slope, 'o', 'LineWidth', 1);
plot(x, FileVals.RH_Slow_Slope, 'o', 'LineWidth', 1);
title('Slow Slopes (all files)');
ylabel('Slope'); xlabel('File #');
legend({'LH','RH'},'Location','best'); legend boxoff;
grid on; xlim([0.5, max(x)+0.5]);
axis square

% Fast Intercepts
nexttile; hold on;
plot(x, FileVals.LH_Fast_Inter, 'o', 'LineWidth', 1);
plot(x, FileVals.RH_Fast_Inter, 'o', 'LineWidth', 1);
title('Fast Intercepts (all files)');
ylabel('Intercept'); xlabel('File #');
legend({'LH','RH'},'Location','best'); legend boxoff;
grid on; xlim([0.5, max(x)+0.5]);
axis square

% Fast Slopes
nexttile; hold on;
plot(x, FileVals.LH_Fast_Slope, 'o', 'LineWidth', 1);
plot(x, FileVals.RH_Fast_Slope, 'o', 'LineWidth', 1);
title('Fast Slopes (all files)');
ylabel('Slope'); xlabel('File #');
legend({'LH','RH'},'Location','best'); legend boxoff;
grid on; xlim([0.5, max(x)+0.5]);
axis square

title(tlo, sprintf('CBV Slow/Fast Correction Parameters (N=%d files)', height(FileVals)));

exportgraphics(f, figPngName, 'Resolution', 300);
fprintf('Saved plot: %s\n', fullfile(pwd, figPngName));

%% ===================== POPULATION MODEL (POOL LH+RH ACROSS ALL FILES) =====================
popFun = @mean;
if useMedianPop
    popFun = @median;
end

% Pool across hemispheres by concatenating LH and RH vectors for each metric
SlowInter_all = [FileVals.LH_Slow_Inter; FileVals.RH_Slow_Inter];
SlowSlope_all = [FileVals.LH_Slow_Slope; FileVals.RH_Slow_Slope];
FastInter_all = [FileVals.LH_Fast_Inter; FileVals.RH_Fast_Inter];
FastSlope_all = [FileVals.LH_Fast_Slope; FileVals.RH_Fast_Slope];

SlowInter_pop = popFun(SlowInter_all,'omitnan');
SlowSlope_pop = popFun(SlowSlope_all,'omitnan');
FastInter_pop = popFun(FastInter_all,'omitnan');
FastSlope_pop = popFun(FastSlope_all,'omitnan');

%% ===================== SAVE (SAME STRUCTURE; SAME VALUES FOR LH & RH) =====================
CBVCorrection = struct();
CBVCorrection.HemoParams = HemoParams;

CBVCorrection.Percent.LH.Slow.Inter = SlowInter_pop;
CBVCorrection.Percent.LH.Slow.Slope = SlowSlope_pop;
CBVCorrection.Percent.LH.Fast.Inter = FastInter_pop;
CBVCorrection.Percent.LH.Fast.Slope = FastSlope_pop;

CBVCorrection.Percent.RH.Slow.Inter = SlowInter_pop;
CBVCorrection.Percent.RH.Slow.Slope = SlowSlope_pop;
CBVCorrection.Percent.RH.Fast.Inter = FastInter_pop;
CBVCorrection.Percent.RH.Fast.Slope = FastSlope_pop;

save(outMatName,'CBVCorrection');
fprintf('Saved pooled population model: %s\n', fullfile(pwd, outMatName));

% OPTIONAL (traceability): save the per-file extracted values too
% save(outMatName,'FileVals','-append');
