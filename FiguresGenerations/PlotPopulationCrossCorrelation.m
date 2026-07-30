function PlotPopulationCrossCorrelation(rootFolder, animalIDs, varargin)
% PlotPopulationCrossCorrelation(rootFolder, animalIDs, 'weightByTrials', true)
% Loads CrossCorrelationResults.mat and plots population-average xcorr.
% - One figure, 2x3 subplots for comparisons
% - States overlaid
% - Mean ±95% CI across animals (optionally weighted by per-animal N across lags)

ip = inputParser;
addParameter(ip,'weightByTrials',true,@islogical);
parse(ip,varargin{:});
weightByTrials = ip.Results.weightByTrials;

matPath = fullfile(rootFolder,'CrossCorrelationResults.mat');
if ~exist(matPath,'file'); error('File not found: %s', matPath); end
S = load(matPath,'CrossCorrelationResults');
CrossCorrelationResults = S.CrossCorrelationResults;

if nargin<2 || isempty(animalIDs)
    animalIDs = fieldnames(CrossCorrelationResults);
end

% Colors
stateColor = containers.Map( ...
    {'Rest','NREM','REM'}, ...
    { [0 0 0], [0 119 190]/255, [220 50 47]/255 } );

compList = {'NE_CBV','ACh_CBV','NE_ACh','Pupil_CBV','Pupil_NE','Pupil_ACh'};
titleMap = containers.Map( ...
    {'NE_CBV','ACh_CBV','NE_ACh','Pupil_CBV','Pupil_NE','Pupil_ACh'}, ...
    {'NE – CBV','ACh – CBV','NE – ACh','Pupil – CBV','Pupil – NE','Pupil – ACh'} );
states = {'Rest','NREM','REM'};

% Figure
f = figure('Color','w','Position',[100 100 1300 900]);
for k = 1:numel(compList)
    cname = compList{k};
    subplot(2,3,k); hold on
    hList = []; legTxt = {};
    for st = states
        st = st{1};
        lsets = {}; ysets = {}; wsets = {};
        for a = 1:numel(animalIDs)
            A = animalIDs{a};
            if ~isfield(CrossCorrelationResults,A) || ...
               ~isfield(CrossCorrelationResults.(A).CrossCorrelation,st) || ...
               ~isfield(CrossCorrelationResults.(A).CrossCorrelation.(st),cname)
                continue
            end
            D = CrossCorrelationResults.(A).CrossCorrelation.(st).(cname);
            if isempty(D) || ~isfield(D,'lags') || isempty(D.lags) || ~isfield(D,'xcMean') || isempty(D.xcMean)
                continue
            end
            lsets{end+1} = D.lags(:)'; %#ok<AGROW>
            ysets{end+1} = D.xcMean(:)'; %#ok<AGROW>
            if weightByTrials && isfield(D,'N') && ~isempty(D.N)
                % D.N is per-lag; use its mean as a single weight per animal
                wsets{end+1} = max(nanmean(D.N(:)), 1); %#ok<AGROW>
            else
                wsets{end+1} = 1; %#ok<AGROW>
            end
        end
        if isempty(ysets), continue; end

        [xCommon, M, w] = align_and_stack_generic(lsets, ysets, cell2mat(wsets));
        if isempty(M), continue; end

        [mu, sem] = mean_sem_across_animals(M, w);

        col = stateColor(st);
        x = xCommon(:); y = mu(:); s = sem(:);
        % Safe CI fill
        if ~isempty(s) && any(~isnan(s))
            lower = y - 1.96.*s;
            upper = y + 1.96.*s;
            valid = isfinite(x) & isfinite(lower) & isfinite(upper);
            if any(valid)
                xpoly = [x(valid); flipud(x(valid))];
                ypoly = [lower(valid); flipud(upper(valid))];
                fill(xpoly, ypoly, col, 'FaceAlpha',0.14, 'EdgeColor','none');
            end
        end
        plot(x, y, 'LineWidth',2, 'Color', col);
        hList(end+1) = plot(NaN,NaN,'-','LineWidth',2,'Color',col); %#ok<AGROW>
        legTxt{end+1} = sprintf('%s (n=%d)', st, size(M,1)); %#ok<AGROW>
    end
    yline(0,'k:'); xline(0,'k:'); axis square; box off
    xlabel('Lag (s)'); ylabel('xcorr (coeff)'); title(titleMap(cname))
    if ~isempty(hList), L=legend(hList,legTxt,'Location','best'); set(L,'Box','off'); end
end
sgtitle('Population Cross-Correlation (mean \pm 95% CI across animals)')
% -------------------- Save --------------------
outDir = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
if ~exist(outDir,'dir'); mkdir(outDir); end
figPath = fullfile(outDir,sprintf('CrossCorr_All.fig'));
pdfPath = fullfile(outDir,sprintf('CrossCorr_All.pdf'));
saveas(f, figPath); set(f,'PaperPositionMode','auto');
print(f, pdfPath, '-dpdf','-painters','-bestfit'); close(f)
end

% ===== helpers =====
function [xCommon, M, w] = align_and_stack_generic(xsets, ysets, weights)
[~,ix] = max(cellfun(@numel, xsets));
xCommon = xsets{ix};
A = numel(ysets);
M = nan(A, numel(xCommon));
w = weights(:);
for a = 1:A
    x = xsets{a}; y = ysets{a};
    lo = max(min(x), min(xCommon));
    hi = min(max(x), max(xCommon));
    mask = (xCommon>=lo) & (xCommon<=hi);
    if any(mask)
        M(a,mask) = interp1(x, y, xCommon(mask), 'linear');
    end
end
keep = any(~isnan(M),1);
xCommon = xCommon(keep);
M = M(:,keep);
end

function [mu, sem] = mean_sem_across_animals(M, w)
if nargin<2 || isempty(w), w = ones(size(M,1),1); end
w = w(:); w = w ./ sum(w);
num = nansum(M .* w, 1);
den = nansum(~isnan(M) .* w, 1);
mu  = num ./ max(den,eps);
diff2 = (M - mu).^2;
varw = nansum(bsxfun(@times, diff2, w), 1) ./ max(den,eps);
sem  = sqrt(varw ./ max(sum(~isnan(M),1),1));
end
