function [D,audit] = QC38_FilterEventData(D,animalID,goodSessions)
% Filter a cached EventData structure by exact session ID.
audit = struct('nodes',0,'eventsBefore',0,'eventsKept',0);
D = visit(D,animalID,string(goodSessions),audit);
[audit,~] = countEvents(D,audit);
end

function S = visit(S,animal,good,audit) %#ok<INUSD>
if ~isstruct(S),return;end
if numel(S)>1
    for j=1:numel(S),S(j)=visit(S(j),animal,good,audit);end
    return
end
if isfield(S,'fileIDs') && isfield(S,'eventTime') && ~isempty(S.fileIDs)
    ids=string(S.fileIDs(:));n=numel(ids);
    assert(numel(S.eventTime)==n,'EventData fileIDs/eventTime mismatch.');
    key=regexp(cellstr(ids), '\d{6}_\d{2}_\d{2}_\d{2}','match','once');
    sid=strcat(string(animal),'_',string(key));
    assert(all(strlength(string(key))>0), 'Cannot decode recording ID in EventData for %s.',animal);
    keep=ismember(sid,good);
    fields=fieldnames(S);
    for k=1:numel(fields)
        f=fields{k};v=S.(f);
        if isstruct(v),continue;end
        if iscell(v)||isstring(v)||ischar(v)
            if (iscell(v)||isstring(v)) && isvector(v) && numel(v)==n
                if isrow(v),S.(f)=v(keep.');else,S.(f)=v(keep);end
            end
        elseif isnumeric(v)||islogical(v)
            if isscalar(v)
                if n==1 && ~keep(1) && ismember(lower(f), ...
                        {'eventtime','duration','time','onset','offset','trialindex','eventindex'})
                    S.(f)=v([]);
                end
                continue
            end
            if isvector(v) && numel(v)==n && ismember(lower(f),...
                    {'eventtime','duration','time','onset','offset','trialindex', ...
                    'trialindices','eventindex','eventindices','eventduration'})
                if isrow(v),S.(f)=v(keep.');else,S.(f)=v(keep);end
            elseif ismatrix(v) && size(v,2)==n && size(v,1)>1
                assert(ismember(lower(f),{'data','normdata','raw','rawdata','zdata', ...
                    'rawz','samples','eventdata'}),'Unknown event matrix field %s; stop.',f);
                S.(f)=v(:,keep);
            elseif ismatrix(v) && size(v,1)==n && size(v,2)>1
                assert(ismember(lower(f),{'features','eventfeatures','data','normdata'}), ...
                    'Unknown trial matrix field %s; stop.',f);
                S.(f)=v(keep,:);
            end
        end
    end
    assert(numel(S.fileIDs)==nnz(keep) && numel(S.eventTime)==nnz(keep), ...
        'Filtered event node is inconsistent.');
    return
end
for k=1:numel(fieldnames(S))
    fn=fieldnames(S);fn=fn{k};
    if isstruct(S.(fn)),S.(fn)=visit(S.(fn),animal,good,audit);end
end
end

function [a,count]=countEvents(S,a)
count=0;
if ~isstruct(S),return;end
if numel(S)>1
    for j=1:numel(S),[a,n]=countEvents(S(j),a);count=count+n;end
    return
end
if isfield(S,'fileIDs') && isfield(S,'eventTime')
    a.nodes=a.nodes+1;
    n=numel(S.fileIDs);count=n;a.eventsKept=a.eventsKept+n;
    return
end
ff=fieldnames(S);
for k=1:numel(ff)
    if isstruct(S.(ff{k})),[a,n]=countEvents(S.(ff{k}),a);count=count+n;end
end
end
