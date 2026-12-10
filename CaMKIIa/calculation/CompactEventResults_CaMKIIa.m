function C = CompactEventResults_CaMKIIa(S)
% CompactEventResults_CaMKIIa
%
% Convert full event-response result structures to a plotting/statistics
% cache without retaining event-by-time Raw/RawZ matrices.
%
% Each signal leaf retains:
%   fileIDs, eventTime
%   Mean, StD, SEM, CI95, N
%   MeanZ, StDZ, SEMZ, CI95Z, NZ
%   PlotSummary / PlotSummaryZ
%
% PlotSummary is a 7 x time matrix:
%   row 1 = Mean
%   row 2 = StD
%   row 3 = SEM
%   row 4 = CI95 lower bound
%   row 5 = CI95 upper bound
%   row 6 = N
%   row 7 = NaN sentinel
%
% The summary matrix lets legacy plotting code recognize that this is a
% compact summary rather than an event-by-time trial matrix.

C = recurseNode(S);
end

function Y = recurseNode(X)
if ~isstruct(X)
    Y = X;
    return
end

if numel(X) > 1
    Y = X;
    for ii = 1:numel(X)
        Y(ii) = recurseNode(X(ii));
    end
    return
end

% Signal leaf
if isfield(X,'Raw') || isfield(X,'Mean') || isfield(X,'RawZ') || isfield(X,'MeanZ')
    Y = compactSignalLeaf(X);
    return
end

Y = struct();
f = fieldnames(X);
for ii = 1:numel(f)
    nm = f{ii};

    % Event-triggered spectrogram matrices are intentionally excluded from
    % compact caches. They can always be reconstructed from source data or
    % retained in the full cache.
    if strcmp(nm,'cortical_LH_LFP')
        continue
    end

    Y.(nm) = recurseNode(X.(nm));
end
end

function Y = compactSignalLeaf(X)
Y = struct();

% Minimal identity metadata
for nm = {'fileIDs','eventTime'}
    if isfield(X,nm{1})
        Y.(nm{1}) = X.(nm{1});
    end
end

[mu,sd,se,ci,n] = getStats(X,'Raw','Mean','StD','SEM','CI95','N');
if ~isempty(mu)
    Y.Mean = mu;
    Y.StD = sd;
    Y.SEM = se;
    Y.CI95 = ci;
    Y.N = n;
    Y.PlotSummary = makePlotSummary(mu,sd,se,ci,n);
end

[muz,sdz,sez,ciz,nz] = getStats(X,'RawZ','MeanZ','StDZ','SEMZ','CI95Z','NZ');
if ~isempty(muz)
    Y.MeanZ = muz;
    Y.StDZ = sdz;
    Y.SEMZ = sez;
    Y.CI95Z = ciz;
    Y.NZ = nz;
    Y.PlotSummaryZ = makePlotSummary(muz,sdz,sez,ciz,nz);
end
end

function [mu,sd,se,ci,n] = getStats(S,rawField,meanField,stdField,semField,ciField,nField)
mu=[]; sd=[]; se=[]; ci=[]; n=[];

if isfield(S,rawField) && ~isempty(S.(rawField))
    X = double(S.(rawField));
    if isvector(X), X = X(:)'; end
    n = sum(isfinite(X),1);
    mu = mean(X,1,'omitnan');
    sd = std(X,0,1,'omitnan');
    se = sd ./ sqrt(max(n,1));
    tcrit = tinv(0.975,max(n-1,1));
    tcrit(n<2) = NaN;
    ci = [mu - tcrit.*se; mu + tcrit.*se];
    return
end

if isfield(S,meanField) && ~isempty(S.(meanField))
    mu = double(S.(meanField));
    mu = mu(:)';

    if isfield(S,stdField) && ~isempty(S.(stdField))
        sd = double(S.(stdField)); sd=sd(:)';
    else
        sd = nan(size(mu));
    end

    if isfield(S,nField) && ~isempty(S.(nField))
        n = double(S.(nField)); n=n(:)';
        if isscalar(n), n = repmat(n,size(mu)); end
    else
        n = nan(size(mu));
    end

    if isfield(S,semField) && ~isempty(S.(semField))
        se = double(S.(semField)); se=se(:)';
    elseif all(isfinite(n))
        se = sd ./ sqrt(max(n,1));
    else
        se = nan(size(mu));
    end

    if isfield(S,ciField) && ~isempty(S.(ciField))
        ci = double(S.(ciField));
        if size(ci,1) ~= 2 && size(ci,2)==2, ci=ci'; end
    else
        ci = nan(2,numel(mu));
        good = isfinite(n) & n>=2;
        if any(good)
            tcrit = nan(size(n));
            tcrit(good) = tinv(0.975,n(good)-1);
            ci(:,good) = [mu(good)-tcrit(good).*se(good); ...
                          mu(good)+tcrit(good).*se(good)];
        end
    end
end
end

function P = makePlotSummary(mu,sd,se,ci,n)
mu=mu(:)'; sd=sd(:)'; se=se(:)'; n=n(:)';
if isempty(ci), ci=nan(2,numel(mu)); end
if size(ci,1)~=2 && size(ci,2)==2, ci=ci'; end
P = [mu; sd; se; ci(1,:); ci(2,:); n; nan(1,numel(mu))];
end
