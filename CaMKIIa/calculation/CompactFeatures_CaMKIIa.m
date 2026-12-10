function C = CompactFeatures_CaMKIIa(F)
% CompactFeatures_CaMKIIa
%
% Keep per-event scalar feature vectors needed by bar/scatter plots and
% statistics, but remove the large event-by-time Raw matrices and verbose
% baseline metadata.

C = recurseNode(F);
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

Y = struct();
f = fieldnames(X);
for ii = 1:numel(f)
    nm = f{ii};

    if strcmp(nm,'Raw') || strcmp(nm,'baselineMeta')
        continue
    end

    Y.(nm) = recurseNode(X.(nm));
end
end
