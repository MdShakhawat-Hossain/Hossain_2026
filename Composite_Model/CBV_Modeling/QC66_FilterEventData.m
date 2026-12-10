function [D, audit] = QC66_FilterEventData(D, animalID)
% Remove only six specified sessions, across all EventData modalities.
% Never change the original files; this operates on a loaded variable.
ex={...
    'NEACh009_231128_11_38_39', ...
    'NEACh010_240129_11_44_10', ...
    'NEACh011_240102_10_22_45', ...
    'NEACh011_240123_11_20_47', ...
    'NEAChChR2002_240212_09_48_39', ...
    'NEAChGi002_231006_11_24_16'};
audit=struct('removedColumns',0,'affectedNodes',0,'visitedNodes',0);
for ii=1:numel(ex)
    if startsWith(ex{ii},[char(animalID) '_'])
        tok=regexp(ex{ii},'\d{6}_\d{2}_\d{2}_\d{2}','match','once');
        [D,audit]=visit(D,tok,audit);
    end
end
end

function [S,audit]=visit(S,excludedTimestamp,audit)
if ~isstruct(S),return;end
if numel(S)~=1
    for jj=1:numel(S),[S(jj),audit]=visit(S(jj),excludedTimestamp,audit);end
    return
end
if isfield(S,'fileIDs') && isfield(S,'eventTime') && ...
        ~isempty(S.fileIDs) && ~isempty(S.eventTime)
    audit.visitedNodes=audit.visitedNodes+1;
    ids=cellstr(string(S.fileIDs(:)));
    n=numel(ids);
    assert(numel(S.eventTime)==n,'QC66: inconsistent eventTime/fileIDs lengths.');
    drop=false(n,1);
    for ii=1:n
        tok=regexp(ids{ii},'\d{6}_\d{2}_\d{2}_\d{2}','match','once');
        drop(ii)=strcmp(tok,excludedTimestamp);
    end
    if any(drop)
        S=filterNode(S,~drop,n);
        audit.removedColumns=audit.removedColumns+sum(drop);
        audit.affectedNodes=audit.affectedNodes+1;
    end
    return
end
f=fieldnames(S);
for ii=1:numel(f)
    fn=f{ii};
    if isstruct(S.(fn))
        [S.(fn),audit]=visit(S.(fn),excludedTimestamp,audit);
    end
end
end

function S=filterNode(S,keep,n)
fs=fieldnames(S);
for ii=1:numel(fs)
    fn=fs{ii};X=S.(fn);
    if isstruct(X),continue;end
    if iscell(X) || isstring(X)
        if isvector(X) && numel(X)==n
            if isrow(X),S.(fn)=X(keep.');else,S.(fn)=X(keep);end
        end
    elseif isnumeric(X) || islogical(X)
        if isscalar(X)
            if n==1 && ~keep(1) && ismember(lower(fn), ...
                    {'eventtime','duration','onset','offset','trialindex','eventindex'})
                S.(fn)=X([]);
            end
            continue;
        end
        if isvector(X) && numel(X)==n && ismember(lower(fn), ...
                {'eventtime','duration','time','onset','offset','trialindex', ...
                 'trialindices','eventindex','eventindices','eventduration'})
            if isrow(X),S.(fn)=X(keep.');else,S.(fn)=X(keep);end
        elseif ismatrix(X) && size(X,2)==n && size(X,1)>1
            if ismember(lower(fn),{'data','normdata','raw','rawdata', ...
                    'zdata','rawz','samples','eventdata'})
                S.(fn)=X(:,keep);
            else
                error('QC66: Unrecognized sample-by-event field %s; refusing partial filtering.',fn);
            end
        elseif ismatrix(X) && size(X,1)==n && size(X,2)>1
            if ismember(lower(fn),{'features','eventfeatures','data','normdata'})
                S.(fn)=X(keep,:);
            end
        end
    end
end
% Fail if a deleted recording is somehow still named in this event node.
assert(numel(S.fileIDs)==sum(keep),'QC66: filterNode failed to prune fileIDs.');
assert(numel(S.eventTime)==sum(keep),'QC66: filterNode failed to prune eventTime.');
end
