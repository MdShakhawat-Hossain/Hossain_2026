function [RestData, EventData, RestingBaselines] = InjectZDiameter_OPT(RestData, EventData, RestingBaselines, varargin)
% InjectZDiameter_OPT (fast + robust)
% -------------------------------------------------------------------------
% Z-score pupil Diameter -> zDiameter using RestingBaselines.manualSelection.Pupil.Diameter.(day).
% Handles BOTH common layouts:
%   • RestData: 'cell per event'
%   • EventData: single cell with a [T x E x C] numeric block (events in dim 2)
%
% Optional name-value:
%   'Force'       (false)  : recompute even if zDiameter already exists
%   'SaveFiles'   (false)  : write MAT files with -v7.3 -nocompression
%   'Animal'      ('')     : used to build default filenames if SaveFiles=true
%   'RestFile'    ('')     : override rest filename (default <Animal>_RestData.mat)
%   'EventFile'   ('')     : override event filename (default <Animal>_EventData.mat)
%   'BaseFile'    ('')     : override baseline filename (default <Animal>_RestingBaselines.mat)
%
% USAGE:
%   [RestData, EventData, RestingBaselines] = InjectZDiameter_OPT(RestData, EventData, RestingBaselines);
%   [...] = InjectZDiameter_OPT(..., 'SaveFiles', true, 'Animal', animalID);

% ----------- options -----------
opt = struct('Force',false,'SaveFiles',false,'Animal','', ...
             'RestFile','', 'EventFile','', 'BaseFile','');
if ~isempty(varargin)
    for k = 1:2:numel(varargin)
        opt.(varargin{k}) = varargin{k+1};
    end
end

% ----------- short-circuit if we already have zDiameter -----------
if ~opt.Force
    if hasZ(RestData) && hasZ(EventData)
        RestingBaselines = ensureZPlaceholders(RestingBaselines);
        if opt.SaveFiles
            [rf,ef,bf] = resolveFilenames(opt);
            if ~isempty(rf), fastsave_vars(rf, struct('RestData',RestData)); end
            if ~isempty(ef), fastsave_vars(ef, struct('EventData',EventData)); end
            if ~isempty(bf), fastsave_vars(bf, struct('RestingBaselines',RestingBaselines)); end
        end
        return
    end
end

% ----------- inject -----------
t0 = tic;
RestData  = zInjectFast(RestData, RestingBaselines);
fprintf('[zPupil] RestData injected in %.2fs\n', toc(t0));

t1 = tic;
EventData = zInjectFast(EventData, RestingBaselines);
fprintf('[zPupil] EventData injected in %.2fs\n', toc(t1));

% ----------- add z-baseline placeholders (mean=0,std=1) -----------
RestingBaselines = ensureZPlaceholders(RestingBaselines);

% ----------- optional save (no compression) -----------
if opt.SaveFiles
    [rf,ef,bf] = resolveFilenames(opt);
    if ~isempty(rf), fastsave_vars(rf, struct('RestData',RestData)); end
    if ~isempty(ef), fastsave_vars(ef, struct('EventData',EventData)); end
    if ~isempty(bf), fastsave_vars(bf, struct('RestingBaselines',RestingBaselines)); end
end
end

% ======================================================================
%                               HELPERS
% ======================================================================

function tf = hasZ(S)
tf = isstruct(S) && isfield(S,'Pupil') && isfield(S.Pupil,'zDiameter') ...
   && ~isempty(S.Pupil.zDiameter);
end

function RB = ensureZPlaceholders(RB)
if isfield(RB,'manualSelection') && ...
   isfield(RB.manualSelection,'Pupil') && ...
   isfield(RB.manualSelection.Pupil,'Diameter')

    dnames = fieldnames(RB.manualSelection.Pupil.Diameter);
    if ~isfield(RB.manualSelection.Pupil,'zDiameter')
        RB.manualSelection.Pupil.zDiameter = struct();
    end
    for i = 1:numel(dnames)
        day = dnames{i};
        RB.manualSelection.Pupil.zDiameter.(day).mean = 0;
        RB.manualSelection.Pupil.zDiameter.(day).std  = 1;
    end
end
end

function [rf,ef,bf] = resolveFilenames(opt)
rf = opt.RestFile;
ef = opt.EventFile;
bf = opt.BaseFile;
if isempty(opt.Animal), return; end
if isempty(rf), rf = [opt.Animal '_RestData.mat']; end
if isempty(ef), ef = [opt.Animal '_EventData.mat']; end
if isempty(bf), bf = [opt.Animal '_RestingBaselines.mat']; end
end

function fastsave_vars(fname, Svars)
% Save variables from a struct Svars (fieldnames=varnames) with no compression.
% This avoids the "Variable 'X' not found" issue when using save in a subfunction.
if isempty(Svars) || ~isstruct(Svars), return; end
varNames = fieldnames(Svars);
tmp = struct();
for i = 1:numel(varNames)
    v = varNames{i};
    tmp.(v) = Svars.(v);
end
save(fname, '-struct', 'tmp', '-v7.3', '-nocompression');
end

function S = zInjectFast(S, RB)
% Robust + fast injection:
% - RestData often uses cell-per-event → per-cell z
% - EventData often uses one cell containing [T x E x C] → per-event along dim 2

if ~isfield(S,'Pupil') || ~isfield(S.Pupil,'Diameter')
    return
end

behaviors = fieldnames(S.Pupil.Diameter);
for b = 1:numel(behaviors)
    B = behaviors{b};
    if ~isfield(S.Pupil.Diameter.(B),'data'); continue; end

    D = S.Pupil.Diameter.(B).data;
    if isempty(D); continue; end

    % Resolve per-event fileDates
    if isfield(S.Pupil.Diameter.(B),'fileDates')
        fdates = S.Pupil.Diameter.(B).fileDates;
    else
        fdates = [];
    end

    % ---------- A) RestData style: many cells (one per event) ----------
    if iscell(D) && numel(D) > 1
        n = numel(D);
        dayVec         = getDayVector(fdates, n);     % n x 1
        [muVec, sdVec] = getMuSdVectors(dayVec, RB);  % n x 1
        Z = cell(size(D));
        for i = 1:n
            Z{i} = zscoreOne(D{i}, muVec(i), sdVec(i));
        end
        S.Pupil.zDiameter.(B) = S.Pupil.Diameter.(B);
        S.Pupil.zDiameter.(B).data = Z;
        continue
    end

    % ---------- B) EventData style: single cell with [T x E x C] ----------
    if iscell(D) && numel(D) == 1 && isnumeric(D{1})
        X = D{1};  % [T x E x C] or [T x E]
        if ndims(X) == 2
            X = reshape(X, size(X,1), size(X,2), 1);
        end
        T = size(X,1);
        E = size(X,2);
        C = size(X,3);

        dayVec = getDayVector_perEvent(fdates, E);    % E x 1
        [muVec, sdVec] = getMuSdVectors(dayVec, RB);  % E x 1

        Z = zeros(T, E, C, class(X));
        for e = 1:E
            mu = muVec(e); sd = max(sdVec(e), eps);
            Z(:,e,:) = (X(:,e,:) - mu) ./ sd;         % broadcast per-event
        end

        S.Pupil.zDiameter.(B) = S.Pupil.Diameter.(B);
        S.Pupil.zDiameter.(B).data = {Z};
        continue
    end

    % ---------- C) Plain numeric ----------
    if isnumeric(D)
        day = getSingleDay(fdates);
        [mu, sd] = getBaselineMS(RB, day);
        S.Pupil.zDiameter.(B) = S.Pupil.Diameter.(B);
        S.Pupil.zDiameter.(B).data = zscoreOne(D, mu, sd);
        continue
    end

    % ---------- Fallback ----------
    S.Pupil.zDiameter.(B) = S.Pupil.Diameter.(B);
    S.Pupil.zDiameter.(B).data = D;
end
end

% -------------------- z-score helpers --------------------
function Z = zscoreOne(X, mu, sd)
if isempty(X), Z = X; return; end
sd = max(sd, eps);
Z = (X - mu)./sd;
end

function [mu, sd] = getBaselineMS(RB, day)
mu = 0; sd = 1;
if isempty(day), return; end
try
    if isfield(RB,'manualSelection') && isfield(RB.manualSelection,'Pupil') && ...
       isfield(RB.manualSelection.Pupil,'Diameter') && ...
       isfield(RB.manualSelection.Pupil.Diameter, day)
        mu = RB.manualSelection.Pupil.Diameter.(day).mean;
        sd = RB.manualSelection.Pupil.Diameter.(day).std;
        if ~isfinite(sd) || sd == 0, sd = 1; end
    end
catch
    mu = 0; sd = 1;
end
end

function dayVec = getDayVector(fdates, n)
% For cell-per-event (RestData) style
dayVec = repmat({''}, n, 1);
if isempty(fdates), return; end
if iscell(fdates)
    m = min(n, numel(fdates));
    for k = 1:m
        fk = fdates{k};
        if iscell(fk)
            if ~isempty(fk) && ~isempty(fk{1})
                dayVec{k} = char(fk{1});
            end
        elseif ischar(fk) || (isstring(fk) && isscalar(fk))
            dayVec{k} = char(fk);
        end
    end
elseif ischar(fdates) || (isstring(fdates) && isscalar(fdates))
    dayAll = char(fdates);
    dayVec = repmat({dayAll}, n, 1);
end
end

function dayVec = getDayVector_perEvent(fdates, E)
% For EventData style (single cell [T x E x C])
dayVec = repmat({''}, E, 1);
if isempty(fdates), return; end

if iscell(fdates) && numel(fdates) == E
    for i = 1:E
        v = fdates{i};
        if iscell(v)
            if ~isempty(v) && ~isempty(v{1}), dayVec{i} = char(v{1}); end
        elseif ischar(v) || (isstring(v) && isscalar(v))
            dayVec{i} = char(v);
        end
    end
    return
end

if ischar(fdates) || (isstring(fdates) && isscalar(fdates))
    dayVec = repmat({char(fdates)}, E, 1);
    return
end

if iscell(fdates) && numel(fdates) ~= E
    flat = cell(E,1);
    m = min(E, numel(fdates));
    for i = 1:m
        v = fdates{i};
        if iscell(v)
            if ~isempty(v) && ~isempty(v{1}), flat{i} = char(v{1}); else, flat{i} = ''; end
        elseif ischar(v) || (isstring(v) && isscalar(v))
            flat{i} = char(v);
        else
            flat{i} = '';
        end
    end
    dayVec(:) = flat(:);
end
end

function [muVec, sdVec] = getMuSdVectors(dayVec, RB)
n = numel(dayVec);
muVec = zeros(n,1);
sdVec = ones(n,1);

if ~isfield(RB,'manualSelection') || ~isfield(RB.manualSelection,'Pupil') || ...
   ~isfield(RB.manualSelection.Pupil,'Diameter')
    return
end

[udays, ~, idx] = unique(dayVec);  % '' included if present
for j = 1:numel(udays)
    dj = udays{j};
    [mu, sd] = getBaselineMS(RB, dj);
    sel = (idx == j);
    muVec(sel) = mu;
    sdVec(sel) = max(sd, eps);
end
end

function day = getSingleDay(fdates)
day = '';
if isempty(fdates), return; end
if iscell(fdates)
    fk = fdates{1};
    if iscell(fk)
        if ~isempty(fk) && ~isempty(fk{1}), day = char(fk{1}); end
    elseif ischar(fk) || (isstring(fk) && isscalar(fk))
        day = char(fk);
    end
elseif ischar(fdates) || (isstring(fdates) && isscalar(fdates))
    day = char(fdates);
end
end
