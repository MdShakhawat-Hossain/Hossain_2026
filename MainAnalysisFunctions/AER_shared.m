function H = AER_shared()
% AER_shared — small helper library used by the analyzers/plotters.

H.pickDataField       = @pickDataField;
H.extractSignalEpochs = @extractSignalEpochs;
H.zeroToPreMean       = @zeroToPreMean;
H.mapToMasterColumns  = @mapToMasterColumns;
H.getScalar           = @getScalar;

% ---------- helpers ----------

function fld = pickDataField(node, candidates)
% Pick first candidate that exists and has at least 10% finite values.
fld = '';
for k = 1:numel(candidates)
    c = candidates{k};
    if isfield(node, c) && ~isempty(node.(c)) && isnumeric(node.(c))
        x = node.(c);
        if sum(isfinite(x(:))) / numel(x) > 0.10
            fld = c; return
        end
    end
end
end

function epochs = extractSignalEpochs(dataNode, dataField, fileIDs, eventTimes, epoch_ref, masterIdxMap, tag)
% Returns [nEvents x W_expected]; robust orientation and size checks.
if nargin < 7, tag = 'unknown'; end
epochs = [];

if isempty(dataNode) || ~isfield(dataNode,dataField) || isempty(dataNode.(dataField))
    fprintf('    [%s] missing field %s\n', tag, dataField); return
end

X = double(dataNode.(dataField));          % raw matrix
if ndims(X) > 2, sz = size(X); X = reshape(X, sz(1), []); end
[W_node, N_node] = size(X);

Fs_node = getScalar(dataNode,'samplingRate'); if isempty(Fs_node), Fs_node = 30; end
if isfield(dataNode,'epoch') && ~isempty(dataNode.epoch)
    epUse = dataNode.epoch;
else
    epUse = epoch_ref;
end

W_expected = max(1, round(epUse.duration * Fs_node) + 1);

% Heuristic orientation fix: if columns equal expected width, transpose.
if N_node == W_expected && W_node ~= W_expected
    X = X.'; [W_node, N_node] = size(X);
    fprintf('    [%s] transposed data to [W x N] = [%d x %d]\n', tag, W_node, N_node);
end

alreadyEpoched = (W_node == W_expected);

nodeTimes = []; nodeFiles = {};
if isfield(dataNode,'eventTime') && ~isempty(dataNode.eventTime), nodeTimes = double(dataNode.eventTime(:)); end
if isfield(dataNode,'fileIDs') && ~isempty(dataNode.fileIDs),   nodeFiles = dataNode.fileIDs(:);            end

nEv = numel(eventTimes);
epochs = NaN(nEv, W_expected);
colIdxs = nan(nEv,1);

% Prefer master map if valid
if nargin >= 6 && ~isempty(masterIdxMap) && any(~isnan(masterIdxMap)) && max(masterIdxMap(~isnan(masterIdxMap))) <= N_node
    colIdxs = masterIdxMap;
else
    timeTol = max(2/Fs_node, 0.05);     % relaxed tolerance
    for i = 1:nEv
        % time match
        if ~isempty(nodeTimes)
            d = abs(nodeTimes - double(eventTimes(i)));
            j = find(d <= timeTol, 1, 'first');
            if ~isempty(j), colIdxs(i) = j; continue; end
        end
        % fileID match
        if ~isempty(nodeFiles) && i <= numel(fileIDs) && ~isempty(fileIDs{i})
            j = find(strcmp(nodeFiles, fileIDs{i}), 1, 'first');
            if isempty(j), j = find(cellfun(@(c) ~isempty(c) && contains(c, fileIDs{i}), nodeFiles), 1, 'first'); end
            if ~isempty(j), colIdxs(i) = j; continue; end
        end
        % nearest (cap 5 s)
        if ~isempty(nodeTimes)
            [dt, j] = min(abs(nodeTimes - double(eventTimes(i))));
            if ~isempty(dt) && dt < 5, colIdxs(i) = j; end
        end
    end
end

% Materialize rows
padWarned = false;
for i = 1:nEv
    c = colIdxs(i);
    if isnan(c) || c < 1 || c > N_node, continue; end
    col = X(:,c);                            % vector

    if alreadyEpoched
        L = min(numel(col), W_expected);
        epochs(i,1:L) = col(1:L).';
        if L < W_expected && ~padWarned
            fprintf('    [%s] WARNING: epoched column shorter (%d) than expected (%d). NaN-padded tail.\n', ...
                    tag, L, W_expected);
            padWarned = true;
        end
    else
        % treat as continuous (rare): cut window
        t_start  = double(eventTimes(i)) + epUse.offset;
        idxStart = max(1, round(t_start*Fs_node)+1);
        idxEnd   = min(idxStart + W_expected - 1, numel(col));
        if idxStart <= idxEnd
            epochs(i,1:(idxEnd-idxStart+1)) = col(idxStart:idxEnd).';
        end
        if (idxEnd-idxStart+1) < W_expected && ~padWarned
            fprintf('    [%s] WARNING: continuous cut shorter than expected (%d < %d). NaN-padded tail.\n', ...
                    tag, (idxEnd-idxStart+1), W_expected);
            padWarned = true;
        end
    end

    % inline audit
    if mean(isnan(epochs(i,:))) > 0.9
        fracFinite = 100*mean(isfinite(col));
        fprintf('      [%s] row %d from col %d is %.1f%% finite in source.\n', tag, i, c, fracFinite);
    end
end

% final audit
finFrac = 100*mean(isfinite(epochs(:)));
fprintf('    [%s] epochs finite = %.1f%%   (W_node=%d, N_node=%d, W_expected=%d, Fs=%.3f)\n', ...
        tag, finFrac, W_node, N_node, W_expected, Fs_node);

if all(all(isnan(epochs))), epochs = []; end
end

function [epochsZeroed, perEventBaseline] = zeroToPreMean(epochs, tvec, preWin)
epochsZeroed = epochs;
perEventBaseline = NaN(size(epochs,1),1);
if isempty(epochs) || isempty(tvec) || size(epochs,2) == 0, return; end

W = size(epochs,2);
tloc = linspace(tvec(1), tvec(end), W);
mask = tloc >= preWin(1) & tvec <= preWin(2); %#ok<AND2> (tvec used below)
mask = tloc >= preWin(1) & tloc <= preWin(2);
if ~any(mask)
    [~,ix] = min(abs(tloc - mean(preWin)));
    mask = false(1,W); mask(ix) = true;
end
perEventBaseline = mean(epochs(:,mask), 2, 'omitnan');
epochsZeroed = epochs - perEventBaseline;
end

function masterIdxMap = mapToMasterColumns(refNode, eventTimes)
masterIdxMap = [];
try
    if ~isempty(refNode) && isfield(refNode,'eventTime') && ~isempty(refNode.eventTime)
        masterEv = double(refNode.eventTime(:));
        tol = 1e-3; % s
        masterIdxMap = nan(numel(eventTimes),1);
        for ii = 1:numel(eventTimes)
            d = abs(masterEv - double(eventTimes(ii)));
            j = find(d <= tol, 1, 'first');
            if ~isempty(j), masterIdxMap(ii) = j; end
        end
        if all(isnan(masterIdxMap)), masterIdxMap = []; end
    end
catch
    masterIdxMap = [];
end
end

function val = getScalar(node, fieldName)
val = [];
if isempty(node) || ~isfield(node, fieldName), return; end
try
    v = node.(fieldName);
    if iscell(v) && ~isempty(v), v = v{1}; end
    val = double(v);
    if numel(val) > 1, val = val(1); end
catch
    val = [];
end
end

end
