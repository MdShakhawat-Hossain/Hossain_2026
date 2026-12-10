function C = CompactTransitions_CaMKIIa(T)
% CompactTransitions_CaMKIIa
%
% Replace transition trial-by-time matrices with compact 7-row summary
% matrices while preserving the existing field names expected by plotting
% code. This keeps one-animal mean/error plotting possible without storing
% every transition trial.

C = T;
if ~isstruct(C), return; end

animals = fieldnames(C);
for aa = 1:numel(animals)
    id = animals{aa};
    if ~isstruct(C.(id)), continue; end
    trNames = fieldnames(C.(id));
    for tt = 1:numel(trNames)
        tr = trNames{tt};
        if ~isstruct(C.(id).(tr)), continue; end

        S = C.(id).(tr);
        fields = {'AChCBVRaw','NECBVRaw','AChGFPRaw','NEGFPRaw','PupilRaw', ...
                  'AChCBVRawZ','NECBVRawZ','AChGFPRawZ','NEGFPRawZ'};

        for ff = 1:numel(fields)
            nm = fields{ff};
            if isfield(S,nm) && ~isempty(S.(nm))
                X = double(S.(nm));
                if isCompactSummary(X)
                    continue
                end
                S.(nm) = makeSummary(X);
            end
        end

        if isfield(S,'baselineMeta')
            S = rmfield(S,'baselineMeta');
        end

        C.(id).(tr) = S;
    end
end
end

function P = makeSummary(X)
if isvector(X), X=X(:)'; end
n = sum(isfinite(X),1);
mu = mean(X,1,'omitnan');
sd = std(X,0,1,'omitnan');
se = sd ./ sqrt(max(n,1));
tcrit = tinv(0.975,max(n-1,1));
tcrit(n<2)=NaN;
lo = mu - tcrit.*se;
hi = mu + tcrit.*se;
P = [mu; sd; se; lo; hi; n; nan(1,size(X,2))];
end

function tf = isCompactSummary(X)
tf = isnumeric(X) && size(X,1)==7 && all(isnan(X(7,:)));
end
