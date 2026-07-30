function FiltArray = FilterEvents_FP_OPT(DataStruct, Criteria)
% Simple, robust event filter.
% Key change: size mask by #events, not by samples in .data.

% ---- infer #events (N) ----
if isfield(DataStruct,'fileIDs')
    N = numel(DataStruct.fileIDs);
elseif isfield(DataStruct,'eventTime')
    N = numel(DataStruct.eventTime);
elseif isfield(DataStruct,'duration')
    N = numel(DataStruct.duration);
elseif iscell(DataStruct.data)
    N = numel(DataStruct.data);
else
    % numeric data: assume columns are events (common for [samples x events])
    d = DataStruct.data;
    if isvector(d), N = numel(d); else, N = max(size(d)); end
end
if N == 0, error('FilterEvents_FP: no events inferred.'); end

FName = Criteria.Fieldname;
Comp  = Criteria.Comparison;
Val   = Criteria.Value;
if numel(FName)~=numel(Comp) || numel(FName)~=numel(Val)
    error('Fieldname/Comparison/Value must be same length.');
end

FiltArray = true(N,1);

for k = 1:numel(FName)
    fn = FName{k};
    if ~isfield(DataStruct, fn)
        error('Criteria field not found: %s', fn);
    end
    X = DataStruct.(fn);                 % one value per event (vector/cell) or per-sample (matrix)

    % ---- make IndFilt as N×1 logical ----
    switch lower(Comp{k})
        case 'gt'
            IndFilt = make_mask(X, @(a) a > Val{k}, N);
        case 'lt'
            IndFilt = make_mask(X, @(a) a < Val{k}, N);
        case 'equal'
            if iscell(X)
                IndFilt = strcmp(colcell(X,N), Val{k});
            else
                x = colvec(X,N);
                IndFilt = (x == Val{k});
            end
        otherwise
            error('Unknown comparison: %s', Comp{k});
    end

    FiltArray = FiltArray & IndFilt;
end
end

% ================= helpers =================
function y = colvec(x, N)
% return N×1 numeric/logical vector (trim/pad with last value if needed)
    if isvector(x), x = x(:);
    else
        % matrix → reduce across samples so one value per event
        [r,c] = size(x);
        if c == N, x = all(x,1).';          % rows=samples, cols=events
        elseif r == N, x = all(x,2);        % rows=events, cols=samples
        else
            % pick smaller dim as events
            if r < c, x = all(x,2); else, x = all(x,1).'; end
        end
    end
    % trim/pad
    if numel(x) > N, x = x(1:N); end
    if numel(x) < N
        if isempty(x), x = false(N,1);
        else, x = [x; repmat(x(end), N-numel(x), 1)];
        end
    end
    y = x;
end

function c = colcell(x, N)
% return N×1 cell array (trim/pad with empty)
    if ~iscell(x), c = arrayfun(@(i){x(i)}, 1:numel(x)).'; else, c = x(:); end
    if numel(c) > N, c = c(1:N); end
    if numel(c) < N, c = [c; cell(N-numel(c),1)]; end
end

function m = make_mask(X, cmpfun, N)
% build N×1 logical for gt/lt with minimal fuss
    if iscell(X)
        C = colcell(X,N);
        m = false(N,1);
        for i = 1:N
            xi = C{i};
            if isempty(xi)
                m(i) = false;
            elseif isvector(xi)
                m(i) = all(cmpfun(xi(:)));
            else
                m(i) = all(cmpfun(xi(:)));
            end
        end
    else
        x = colvec(X,N);
        m = cmpfun(x);
        m = logical(m(:));
        if numel(m) > N, m = m(1:N); end
        if numel(m) < N, m = [m; false(N-numel(m),1)]; end
    end
end
