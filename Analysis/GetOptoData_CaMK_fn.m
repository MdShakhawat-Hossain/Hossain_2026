function optoData = GetOptoData_CaMK_fn(AnalysisResults, mice, categories)
% GetOptoData_CaMK  Collect OptoStim category means across mice with debug
%
%   optoData = GetOptoData_CaMK(AnalysisResults, mice, categories)
%
% - AnalysisResults: struct loaded from your .mat
% - mice: cellstr of animal IDs
% - categories: optional cellstr; if empty, will auto-discover from mice
%
% Output (per category):
%   optoData.(cat).t                 [1 x T] time vector
%   optoData.(cat).CaMK              [T x M] GFP P_NE per mouse (aligned)
%   optoData.(cat).CBV               [T x M] CBV P_NE per mouse (aligned)
%   optoData.(cat).Pupil             [T x M] Pupil per mouse (aligned)
%   optoData.(cat).CaMK_mean         [T x 1]
%   optoData.(cat).CBV_mean          [T x 1]
%   optoData.(cat).Pupil_mean        [T x 1]
%   optoData.(cat).CaMK_CI95_half    [T x 1] 95% CI half-width
%   optoData.(cat).CBV_CI95_half     [T x 1]
%   optoData.(cat).Pupil_CI95_half   [T x 1]
%
% Debug prints explain what was found or missing.

if nargin < 2 || isempty(mice)
    error('Provide "mice" as a cell array of animal IDs.');
end
if ~iscell(mice), mice = cellstr(mice); end

% ---------- discover categories if not provided ----------
if nargin < 3 || isempty(categories)
    catsFound = {};
    for i = 1:numel(mice)
        a = mice{i};
        if ~isfield(AnalysisResults, a) || ~isfield(AnalysisResults.(a),'OptoStim')
            continue
        end
        catsFound = union(catsFound, fieldnames(AnalysisResults.(a).OptoStim), 'stable');
    end
    % keep the ones you likely want, in a nice order
    pref = {'PreActive','PreInactive','InactiveToActive','Inactive','AllOptostim'};
    categories = intersect(pref, catsFound, 'stable');
    if isempty(categories)
        categories = catsFound;  % whatever exists
    end
end

fprintf('== GetOptoData_CaMK debug ==\n');
fprintf('Mice (%d): %s\n', numel(mice), strjoin(mice, ', '));
fprintf('Categories discovered/used (%d): %s\n', numel(categories), strjoin(categories, ', '));
fprintf('Fields expected under each category: timeVector, CBV.P_NE.Mean, GFP.P_NE.Mean, Pupil.(zDiameter|Diameter).Mean\n');
fprintf('------------------------------------\n');

% ---------- process each category independently ----------
for ci = 1:numel(categories)
    cat = categories{ci};

    % choose a time base for this category: first mouse that has it
    tRef = [];
    for mi = 1:numel(mice)
        a = mice{mi};
        S = safeCatNode(AnalysisResults, a, cat);
        if ~isempty(S) && isfield(S,'timeVector') && ~isempty(S.timeVector)
            tRef = S.timeVector(:)'; break
        end
    end
    if isempty(tRef)
        % fallback: 901 @ 30 Hz centered on 0 if any Mean exists
        [Nfound, ~] = firstMeanLength(AnalysisResults, mice, cat);
        if ~isempty(Nfound)
            Fs = 30; dur = (Nfound-1)/Fs; tRef = linspace(-dur/2, +dur/2, Nfound);
            fprintf('[%s] No timeVector found; fallback len=%d (%.1f s @30Hz)\n', cat, Nfound, dur);
        else
            fprintf('[%s] SKIPPED: no timeVector and no Mean lengths found in any mouse.\n', cat);
            continue
        end
    end
    T = numel(tRef);
    M = numel(mice);

    % preallocate
    CaMK   = nan(T, M);   % GFP P_NE
    CBV    = nan(T, M);   % CBV P_NE
    Pupil  = nan(T, M);

    % fill per mouse
    for mi = 1:M
        a = mice{mi};
        S = safeCatNode(AnalysisResults, a, cat);
        if isempty(S)
            fprintf('[%s] %s: missing OptoStim.%s — all signals NaN for this mouse.\n', cat, a, cat);
            continue
        end

        % time for this mouse/category
        if isfield(S,'timeVector') && ~isempty(S.timeVector)
            tMouse = S.timeVector(:)';
        else
            tMouse = []; % will fallback to uniform
        end

        % --- CaMK (NE-aligned GFP) ---
        [ok, v] = getSig(S, {'GFP','P_NE','Mean'});
        if ok
            CaMK(:,mi) = alignToRef(v(:)', tMouse, tRef);
        else
            fprintf('[%s] %s: missing GFP.P_NE.Mean\n', cat, a);
        end

        % --- CBV (NE-aligned) ---
        [ok, v] = getSig(S, {'CBV','P_NE','Mean'});
        if ok
            CBV(:,mi) = alignToRef(v(:)', tMouse, tRef);
        else
            fprintf('[%s] %s: missing CBV.P_NE.Mean\n', cat, a);
        end

        % --- Pupil (prefer zDiameter, else Diameter) ---
        [ok, v] = getSig(S, {'Pupil','zDiameter','Mean'});
        if ~ok, [ok, v] = getSig(S, {'Pupil','Diameter','Mean'}); end
        if ok
            Pupil(:,mi) = alignToRef(v(:)', tMouse, tRef);
        else
            fprintf('[%s] %s: missing Pupil.(zDiameter|Diameter).Mean\n', cat, a);
        end
    end

    % store raw aligned matrices
    optoData.(cat).t     = tRef;
    optoData.(cat).CaMK  = CaMK;
    optoData.(cat).CBV   = CBV;
    optoData.(cat).Pupil = Pupil;

    % means
    optoData.(cat).CaMK_mean  = mean(CaMK,  2, 'omitnan');
    optoData.(cat).CBV_mean   = mean(CBV,   2, 'omitnan');
    optoData.(cat).Pupil_mean = mean(Pupil, 2, 'omitnan');

    % 95% CI (half-width) per timepoint
    optoData.(cat).CaMK_CI95_half  = ciHalf(CaMK);
    optoData.(cat).CBV_CI95_half   = ciHalf(CBV);
    optoData.(cat).Pupil_CI95_half = ciHalf(Pupil);

    % quick summary
    fprintf('[%s] counts (non-NaN per timepoint): CaMK med=%d, CBV med=%d, Pupil med=%d (of %d)\n', ...
        cat, median(sum(~isnan(CaMK),2)), median(sum(~isnan(CBV),2)), median(sum(~isnan(Pupil),2)), M);
end

if ~exist('optoData','var') || isempty(fieldnames(optoData))
    warning('No categories could be populated. Check debug output above.');
end
end

% ----------------- helpers (must remain at end of file) -----------------

function S = safeCatNode(AR, animal, cat)
S = [];
if ~isfield(AR, animal), return; end
if ~isfield(AR.(animal),'OptoStim'), return; end
if ~isfield(AR.(animal).OptoStim, cat), return; end
S = AR.(animal).OptoStim.(cat);
end

function [ok, v] = getSig(S, path)
% path: e.g. {'GFP','P_NE','Mean'}
ok = false; v = [];
try
    node = S.(path{1});
    for i = 2:numel(path)
        node = node.(path{i});
    end
    if ~isempty(node)
        v = node; ok = true;
    end
catch
    ok = false;
end
end

function y = alignToRef(v, tMouse, tRef)
% Interpolate v onto tRef; if no tMouse, assume uniform coverage of tRef span
if numel(v) == numel(tRef) && ~isempty(tMouse) && numel(tMouse) == numel(tRef)
    % same length; if time shapes differ slightly, still interp by tMouse
    if max(abs(tMouse - tRef)) < 1e-9
        y = v(:);
        return
    end
end
if ~isempty(tMouse) && numel(tMouse) == numel(v)
    y = interp1(tMouse, v, tRef, 'linear', 'extrap')';
else
    tm = linspace(tRef(1), tRef(end), numel(v));
    y  = interp1(tm, v, tRef, 'linear', 'extrap')';
end
end

function hw = ciHalf(X)
% 95% CI half-width per timepoint across mice (columns)
% X: [T x M]
alpha = 0.05;
T = size(X,1);
hw = nan(T,1);
n  = sum(~isnan(X), 2);
sd = std(X, 0, 2, 'omitnan');
sem = sd ./ sqrt(max(n,1));
tcrit = tinv(1 - alpha/2, max(n-1,1));
tcrit(n < 2) = NaN;
hw = tcrit .* sem;
end

function [L, aID] = firstMeanLength(AR, mice, cat)
% look for any Mean length to infer T if no timeVector found
L = []; aID = '';
for i = 1:numel(mice)
    a = mice{i};
    S = safeCatNode(AR, a, cat);
    if isempty(S), continue; end
    % try in order: CBV.P_NE.Mean, GFP.P_NE.Mean, Pupil.zDiameter.Mean, Pupil.Diameter.Mean
    cands = { {'CBV','P_NE','Mean'}, {'GFP','P_NE','Mean'}, {'Pupil','zDiameter','Mean'}, {'Pupil','Diameter','Mean'} };
    for k = 1:numel(cands)
        [ok, v] = getSig(S, cands{k});
        if ok && ~isempty(v)
            L = numel(v); aID = a; return
        end
    end
end
end
