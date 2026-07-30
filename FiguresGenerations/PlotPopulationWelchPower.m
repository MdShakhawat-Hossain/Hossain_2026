function PlotPopulationWelchPower(rootFolder, animalIDs, varargin)
% PlotPopulationWelchPower(rootFolder, animalIDs, 'weightByTrials', true)
% Loads PowerSpectraResults.mat and plots population-average PSDs.
% - One figure, 2x2 subplots (NE, ACh, CBV, Pupil)
% - States overlaid (Rest black, NREM ocean blue, REM red)
% - Mean ±95% CI across animals (optionally weighted by per-animal N)
% - Safe CI fill (never mismatched sizes)

ip = inputParser;
addParameter(ip,'weightByTrials',true,@islogical);
parse(ip,varargin{:});
weightByTrials = ip.Results.weightByTrials;

matPath = fullfile(rootFolder,'PowerSpectraResults.mat');
if ~exist(matPath,'file'); error('File not found: %s', matPath); end
S = load(matPath,'PowerSpectraResults');
PowerSpectraResults = S.PowerSpectraResults;

% Animals
if nargin<2 || isempty(animalIDs)
    animalIDs = fieldnames(PowerSpectraResults);
end

% Colors
stateColor = containers.Map( ...
    {'Rest','NREM','REM'}, ...
    { [0 0 0], [0 119 190]/255, [220 50 47]/255 } );

signals = {'NE','ACh','CBV','Pupil'};
states  = {'Rest','NREM','REM'};

% Figure
f = figure('Color','w','Position',[100 100 1200 900]);

for si = 1:numel(signals)
    sig = signals{si};
    subplot(2,2,si); hold on
    hList = []; legTxt = {};
    for st = states
        st = st{1};

        % --- collect per-animal curves ---
        fsets = {}; ysets = {}; wsets = [];
        for a = 1:numel(animalIDs)
            A = animalIDs{a};
            if ~isfield(PowerSpectraResults,A) || ...
               ~isfield(PowerSpectraResults.(A).Power,st) || ...
               ~isfield(PowerSpectraResults.(A).Power.(st),sig)
                continue
            end
            D = PowerSpectraResults.(A).Power.(st).(sig);
            if isempty(D) || ~isfield(D,'f') || isempty(D.f) || ~isfield(D,'psdMean') || isempty(D.psdMean)
                continue
            end
            fsets{end+1} = D.f(:)'; %#ok<AGROW>
            ysets{end+1} = D.psdMean(:)'; %#ok<AGROW>
            if weightByTrials && isfield(D,'N') && ~isempty(D.N)
                wsets(end+1) = max(D.N(:),1); %#ok<AGROW>
            else
                wsets(end+1) = 1; %#ok<AGROW>
            end
        end
        if isempty(ysets), continue; end

        % --- align onto densest frequency grid and stack ---
        [fCommon, M, w] = align_and_stack_generic(fsets, ysets, wsets);
        if isempty(M), continue; end

        % --- population mean ± SEM (across animals) ---
        [mu, sem] = mean_sem_across_animals(M, w);

        % --- prepare vectors safely ---
        fCommon = fCommon(:);
        mu      = mu(:);
        sem     = sem(:);

        % remove f=0 for log x
        keep = (fCommon > 0) & isfinite(mu);
        fHz = fCommon(keep);
        Pm  = mu(keep);
        se  = sem(keep);

        col = stateColor(st);

        % --- 95% CI shading (safe) ---
        if ~isempty(se) && any(~isnan(se))
            ci95  = 1.96 .* se(:);
            lower = Pm(:) - ci95;
            upper = Pm(:) + ci95;
            [xpoly, ypoly] = safeFillCI(fHz(:), lower(:), upper(:));
            if ~isempty(xpoly)
                fill(xpoly, ypoly, col, 'FaceAlpha',0.14, 'EdgeColor','none');
            end
        end

        plot(fHz, Pm, 'LineWidth',2, 'Color', col);
        hList(end+1) = plot(NaN,NaN,'-','LineWidth',2,'Color',col); %#ok<AGROW>
        legTxt{end+1} = sprintf('%s (n=%d)', st, size(M,1)); %#ok<AGROW>
    end

    set(gca,'XScale','log'); axis square; box off
    xlabel('Frequency (Hz, log)'); ylabel('PSD (power/Hz)'); title(sig)
    if ~isempty(hList), L=legend(hList,legTxt,'Location','best'); set(L,'Box','off'); end
end

sgtitle('Population Welch Power (mean \pm 95% CI across animals)')
% -------------------- Save --------------------
outDir = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
if ~exist(outDir,'dir'); mkdir(outDir); end
figPath = fullfile(outDir,sprintf('WelchPower_All.fig'));
pdfPath = fullfile(outDir,sprintf('WelchPower_All.pdf'));
saveas(f, figPath); set(f,'PaperPositionMode','auto');
print(f, pdfPath, '-dpdf','-painters','-bestfit'); close(f)
end

% ===== helpers =====
function [xCommon, M, w] = align_and_stack_generic(xsets, ysets, weights)
% Interpolate each (x,y) onto the densest x grid; return matrix (animals x X)
[~,ix] = max(cellfun(@numel, xsets));
xCommon = xsets{ix};
A = numel(ysets);
M = nan(A, numel(xCommon));
w = weights(:);
for a = 1:A
    x = xsets{a}; y = ysets{a};
    if isempty(x) || isempty(y), continue; end
    lo = max(min(x), min(xCommon));
    hi = min(max(x), max(xCommon));
    mask = (xCommon>=lo) & (xCommon<=hi);
    if any(mask)
        M(a,mask) = interp1(x, y, xCommon(mask), 'linear');
    end
end
% Drop columns with all-NaN
keep = any(~isnan(M),1);
xCommon = xCommon(keep);
M = M(:,keep);
end

function [mu, sem] = mean_sem_across_animals(M, w)
% Weighted/unweighted mean & SEM across animals
if nargin<2 || isempty(w), w = ones(size(M,1),1); end
w = w(:); w = w ./ sum(w);       % normalize weights
num = nansum(M .* w, 1);
den = nansum(~isnan(M) .* w, 1);
mu  = num ./ max(den,eps);
diff2 = (M - mu).^2;
varw = nansum(bsxfun(@times, diff2, w), 1) ./ max(den,eps);
sem  = sqrt(varw ./ max(sum(~isnan(M),1),1));
end

function [xpoly, ypoly] = safeFillCI(x, lower, upper)
% Returns polygon arrays with guaranteed matched lengths/columns, or [] if not plottable
x = x(:); lower = lower(:); upper = upper(:);
valid = isfinite(x) & isfinite(lower) & isfinite(upper);
x = x(valid); lower = lower(valid); upper = upper(valid);
% Require at least 2 points and strictly increasing x
if numel(x) < 2
    xpoly = []; ypoly = []; return
end
% Remove non-increasing duplicates (keep first of equal x)
inc = [true; diff(x) > 0];
x = x(inc); lower = lower(inc); upper = upper(inc);
if numel(x) < 2
    xpoly = []; ypoly = []; return
end
xpoly = [x; flipud(x)];
ypoly = [lower; flipud(upper)];
end
