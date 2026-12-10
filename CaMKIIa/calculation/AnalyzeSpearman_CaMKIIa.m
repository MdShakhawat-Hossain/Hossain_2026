function Results=AnalyzeSpearman_CaMKIIa(resultsFolder,animalIDs,includeLeft,includeRight,windows)
% Trial-wise CaMKIIa/CBV Spearman association, with different response windows.
% INPUT saved event files, physical hemisphere switches and windows per event.
% OUTPUT per-animal/hemisphere results and paired feature values; caller saves.
% Trials must match by recording AND onset. No truncated or time-shifted traces.
% P-values describe within-mouse trials, not independent biological subjects.
Results=struct([]);
types={'stim','whisk','movement'}; files={'Stim','Whisk','Movement'};
for ee=1:numel(types)
    % Trial-wise correlation needs the Raw event-by-time matrices, which only the
    % FULL event cache keeps (the compact cache stores mean/SD/SEM only).
    type=types{ee}; file=fullfile(resultsFolder,[files{ee} '_results_sleep_SingleBaseline_full.mat']);
    assert(isfile(file),['Spearman analysis needs the full event cache: %s\n' ...
        'Set makeFullData = true (MainScript does this automatically when runSpearman is on).'],file);
    variable=[files{ee} '_results']; S=load(file,variable); R=S.(variable);
    for aa=1:numel(animalIDs)
        id=animalIDs{aa}; if ~isfield(R,id), continue; end
        for hh=1:2
            if (hh==1&&~includeLeft(aa))||(hh==2&&~includeRight(aa)), continue; end
            side='Left'; channel='P_ACh'; if hh==2, side='Right'; channel='P_NE'; end
            for setName=string(fieldnames(R.(id)))'
                for category=string(fieldnames(R.(id).(setName)))'
                    n=R.(id).(setName).(category);
                    if ~isfield(n,'timeVector')||isempty(n.timeVector), continue; end
                    gf=['GFP_' channel]; cf=['CBV_' channel];
                    if ~isfield(n,gf)||~isfield(n,cf), continue; end
                    G=n.(gf); C=n.(cf);
                    assert(isfield(G,'fileIDs')&&isfield(G,'eventTime')&&isfield(C,'fileIDs')&&isfield(C,'eventTime'), ...
                        'Trial IDs missing; use an identified event cache rather than assuming row order.');
                    gkeys=string(G.fileIDs(:))+"/"+compose('%.9f',G.eventTime(:));
                    ckeys=string(C.fileIDs(:))+"/"+compose('%.9f',C.eventTime(:));
                    assert(isequal(gkeys,ckeys)&&numel(unique(gkeys))==numel(gkeys),'Event pairing mismatch.');
                    t=n.timeVector(:)'; w=windows.(type);
                    gi=t>=w.GCaMP(1)&t<=w.GCaMP(2); ci=t>=w.CBV(1)&t<=w.CBV(2);
                    assert(nnz(gi)>1&&nnz(ci)>1,'Response window outside saved epoch.');
                    x=mean(G.Raw(:,gi),2,'omitnan'); y=mean(C.Raw(:,ci),2,'omitnan');
                    good=isfinite(x)&isfinite(y); rho=NaN; p=NaN;
                    if nnz(good)>=5&&numel(unique(x(good)))>1&&numel(unique(y(good)))>1
                        [rho,p]=corr(x(good),y(good),'Type','Spearman');
                    end
                    panel=char(setName);
                    if strcmp(type,'stim')&&ismember(setName,["LPadSol","RPadSol"])
                        ipsi=(hh==1&&setName=="LPadSol")||(hh==2&&setName=="RPadSol");
                        panel='Contra'; if ipsi, panel='Ipsi'; end
                    end
                    q=struct('AnimalID',id,'Hemisphere',side,'Event',type,'Panel',panel, ...
                        'SourceSet',char(setName),'SleepCategory',char(category),'rho',rho,'P',p, ...
                        'NTrials',nnz(good),'GCaMPWindow',w.GCaMP,'CBVWindow',w.CBV, ...
                        'GCaMPFeatures',x(good),'CBVFeatures',y(good),'TrialIDs',gkeys(good));
                    if isempty(Results), Results=q; else, Results(end+1)=q; end
                end
            end
        end
    end
    clear S R
end
if ~isempty(Results)
    p=[Results.P]; valid=find(isfinite(p)); [ps,ord]=sort(p(valid));
    q=flip(cummin(flip(ps*numel(ps)./(1:numel(ps))))); adjusted=nan(size(p));
    adjusted(valid(ord))=min(q,1);
    for k=1:numel(Results), Results(k).P_FDR=adjusted(k); end
end
end
