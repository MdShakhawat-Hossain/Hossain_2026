function PlotPopulationCoherence(rootFolder, animalIDs, varargin)
% PlotPopulationCoherence(rootFolder, animalIDs, 'includeRest', false, 'weightByTrials', true)
% Loads CoherenceResults.mat and plots population-average coherence.
% - One figure, 2x3 subplots for comparisons
% - States overlaid (optionally excluding Rest)
% - Mean ±95% CI across animals (optionally weighted by per-animal N)

ip = inputParser;
addParameter(ip,'includeRest',false,@islogical);
addParameter(ip,'weightByTrials',true,@islogical);
parse(ip,varargin{:});
includeRest    = ip.Results.includeRest;
weightByTrials = ip.Results.weightByTrials;

matPath = fullfile(rootFolder,'CoherenceResults.mat');
if ~exist(matPath,'file'); error('File not found: %s', matPath); end
S = load(matPath,'CoherenceResults');
CoherenceResults = S.CoherenceResults;

% Determine animals
if nargin<2 || isempty(animalIDs)
    animalIDs = fieldnames(CoherenceResults);
end

% Colors
stateColor = containers.Map( ...
    {'Rest','NREM','REM'}, ...
    { [0 0 0], [0 119 190]/255, [220 50 47]/255 } );

% Comparisons to show
compList = {'NE_CBV','ACh_CBV','NE_ACh','Pupil_CBV','Pupil_NE','Pupil_ACh'};
titleMap = containers.Map( ...
    {'NE_CBV','ACh_CBV','NE_ACh','Pupil_CBV','Pupil_NE','Pupil_ACh'}, ...
    {'NE – CBV','ACh – CBV','NE – ACh','Pupil – CBV','Pupil – NE','Pupil – ACh'} );

if includeRest
    states = {'Rest','NREM','REM'};
else
    states = {'NREM','REM'};
end

% Figure
f = figure('Color','w','Position',[100 100 1300 900]);
yEps = 1e-4;

for k = 1:numel(compList)
    cname = compList{k};
    subplot(2,3,k); hold on
    hList = []; legTxt = {};
    for st = states
        st = st{1};
        % --- Gather animal curves for this comparison/state ---
        fsets = {}; Csets = {}; Nsets = [];
        for a = 1:numel(animalIDs)
            A = animalIDs{a};
            if ~isfield(CoherenceResults,A) || ...
               ~isfield(CoherenceResults.(A).Coherence,st) || ...
               ~isfield(CoherenceResults.(A).Coherence.(st),cname)
                continue
            end
            D = CoherenceResults.(A).Coherence.(st).(cname);
            if isempty(D) || ~isfield(D,'f') || isempty(D.f) || ~isfield(D,'Cmean') || isempty(D.Cmean)
                continue
            end
            fsets{end+1} = D.f(:)'; %#ok<AGROW>
            Csets{end+1} = D.Cmean(:)'; %#ok<AGROW>
            if weightByTrials && isfield(D,'N') && ~isempty(D.N)
                Nsets(end+1) = max(D.N(:)); %#ok<AGROW>
            else
                Nsets(end+1) = 1; %#ok<AGROW>
            end
        end
        if isempty(Csets), continue; end

        % Align to densest grid
        [fCommon, Cmat, w] = align_and_stack(fsets, Csets, Nsets);
        if isempty(Cmat), continue; end

        % Population mean ±95%CI (across animals)
        [mu, sem] = mean_sem_across_animals(Cmat, w);

        % --- Prepare vectors safely ---
        fCommon = fCommon(:);
        mu      = mu(:);
        sem     = sem(:);

        % Keep >0 freq for log scale; clamp coherence to (yEps, 1-1e-12)
        keep1 = (fCommon > 0) & isfinite(mu);
        fHz = fCommon(keep1);
        Cm  = min(max(mu(keep1), yEps), 1-1e-12);
        se  = sem(keep1);

        col = stateColor(st);

        % 95% CI (safe)
        if ~isempty(se) && any(~isnan(se))
            ci95  = 1.96 .* se(:);
            lower = max(min(Cm(:) - ci95, 1-1e-12), yEps);
            upper = max(min(Cm(:) + ci95, 1-1e-12), yEps);
            % One global valid mask and column-shape enforcement
            [xpoly, ypoly] = safeFillCI(fHz(:), lower(:), upper(:));
            if ~isempty(xpoly)
                fill(xpoly, ypoly, col, 'FaceAlpha',0.14, 'EdgeColor','none');
            end
        end

        plot(fHz, Cm, 'LineWidth',2, 'Color', col);
        hList(end+1) = plot(NaN,NaN,'-','LineWidth',2,'Color',col); %#ok<AGROW>
        legTxt{end+1} = sprintf('%s (n=%d)', st, size(Cmat,1)); %#ok<AGROW>
    end
    set(gca,'XScale','log','YScale','linear'); ylim([yEps 1]); 
    axis square; box off
    xlabel('Frequency (Hz)'); ylabel('Coherence'); title(titleMap(cname))
    if ~isempty(hList), L=legend(hList,legTxt,'Location','best'); set(L,'Box','off'); end
end
sgtitle('Population Coherence (mean \pm 95% CI across animals)')
% -------------------- Save --------------------
outDir = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
if ~exist(outDir,'dir'); mkdir(outDir); end
figPath = fullfile(outDir,sprintf('Coherence_All.fig'));
pdfPath = fullfile(outDir,sprintf('Coherence_All.pdf'));
saveas(f, figPath); set(f,'PaperPositionMode','auto');
print(f, pdfPath, '-dpdf','-painters','-bestfit'); close(f)

end

% ===== helpers =====
function [fCommon, M, w] = align_and_stack(fsets, ysets, weights)
% Interpolate each (f,y) onto the densest f grid; return matrix (animals x F)
[~,ix] = max(cellfun(@numel, fsets));
fCommon = fsets{ix};
A = numel(ysets);
M = nan(A, numel(fCommon));
w = weights(:);
for a = 1:A
    f = fsets{a}; y = ysets{a};
    lo = max(min(f), min(fCommon));
    hi = min(max(f), max(fCommon));
    mask = (fCommon>=lo) & (fCommon<=hi);
    if any(mask)
        M(a,mask) = interp1(f, y, fCommon(mask), 'linear');
    end
end
% Drop columns with all-NaN
keep = any(~isnan(M),1);
fCommon = fCommon(keep);
M = M(:,keep);
end

function [mu, sem] = mean_sem_across_animals(M, w)
% Weighted or unweighted mean/SEM across animals, treating each row as one animal curve
if nargin<2 || isempty(w), w = ones(size(M,1),1); end
w = w(:); w = w ./ sum(w);         % normalize
% Weighted mean ignoring NaNs
num = nansum(M .* w, 1);
den = nansum(~isnan(M) .* w, 1);
mu  = num ./ max(den,eps);
% Weighted SEM (approx.)
diff2 = (M - mu).^2;
varw = nansum(bsxfun(@times, diff2, w), 1) ./ max(den,eps);
sem  = sqrt(varw ./ max(sum(~isnan(M),1),1));
end

function [xpoly, ypoly] = safeFillCI(x, lower, upper)
% Returns polygon arrays with guaranteed matched lengths/columns, or [] if not plottable
x = x(:); lower = lower(:); upper = upper(:);
valid = isfinite(x) & isfinite(lower) & isfinite(upper);
x = x(valid); lower = lower(valid); upper = upper(valid);
% Require at least 2 points and strictly increasing x for a sane fill
if numel(x) < 2
    xpoly = []; ypoly = []; return
end
% Enforce monotonic increasing (remove non-increasing duplicates)
inc = [true; diff(x) > 0];
x = x(inc); lower = lower(inc); upper = upper(inc);
if numel(x) < 2
    xpoly = []; ypoly = []; return
end
xpoly = [x; flipud(x)];
ypoly = [lower; flipud(upper)];
end
