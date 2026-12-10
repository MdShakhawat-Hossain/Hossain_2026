function Results = Analyze_LCOpto_Blinded(root,animalIDs,cfg)
% Analyze_LCOpto_Blinded -- independent, blinded, read-only event analysis.
% Identity: file ID + event onset; never pair trials by row number.
% Sources: EventData.CBV.P_NE.(stim|optostim), GFP.P_NE,
%          Pupil.zDiameter, whiskerAngle, binWhiskerAngle.
% ECoG intentionally deferred. All source MAT files remain untouched.
if ~exist(cfg.outputFolder,'dir'), mkdir(cfg.outputFolder); end
figDir=fullfile(cfg.outputFolder,'IndividualMice');
if ~exist(figDir,'dir'), mkdir(figDir); end
states={'Awake','NREM','REM'};
signals={'WhiskSpeed','Pupil','CaMKIIa','CBV'};
Inventory=table(); Features=table();
Results=struct('settings',cfg,'animals',struct());
for ai=1:numel(animalIDs)
    mouse=animalIDs{ai}; datadir=fullfile(root,mouse,'CombinedImaging');
    fprintf('[%02d/%02d] %s\n',ai,numel(animalIDs),mouse);
    if ~isfolder(datadir)
        Inventory=[Inventory; inventoryRow(mouse,'missing_directory',0,0,0,0,0)]; %#ok<AGROW>
        continue
    end
    ef=dir(fullfile(datadir,'*_EventData.mat'));
    if isempty(ef)
        Inventory=[Inventory; inventoryRow(mouse,'missing_EventData',0,0,0,0,0)]; %#ok<AGROW>
        continue
    end
    if numel(ef)>1
        warning('%s has %d EventData files; taking matching mouse prefix if unique.',mouse,numel(ef));
        matching=startsWith({ef.name},[mouse '_']);
        if nnz(matching)==1, ef=ef(matching); else
            Inventory=[Inventory; inventoryRow(mouse,'ambiguous_EventData_files',0,0,0,0,0)]; %#ok<AGROW>
            continue
        end
    end
    try
        tmp=load(fullfile(datadir,ef(1).name),'EventData');
        if ~isfield(tmp,'EventData'), error('EventData variable missing'); end
        E=tmp.EventData;clear tmp
        sources=struct('CaMKIIa',{{'GFP','P_NE'}},'CBV',{{'CBV','P_NE'}}, ...
                       'Pupil',{{'Pupil','zDiameter'}}, ...
                       'WhiskAngle',{{'whiskerAngle'}}, ...
                       'WhiskBinary',{{'binWhiskerAngle'}});
        anchor=getLeaf(E,sources.CBV);
        if isempty(anchor), anchor=getLeaf(E,sources.CaMKIIa); end
        if isempty(anchor)
            Inventory=[Inventory; inventoryRow(mouse,'no_RH_anchor',0,0,0,0,0)]; %#ok<AGROW>
            continue
        end
        [keys,anchorNote]=eventKeys(anchor);
        if isempty(keys)
            Inventory=[Inventory; inventoryRow(mouse,'no_identified_opto_events',0,0,0,0,0)]; %#ok<AGROW>
            continue
        end
        n=numel(keys); labels=repmat({'Unknown'},n,1); woke=false(n,1);
        % ProcData is read only for recording file IDs. Missing state is Unknown,
        % never silently assigned as Awake.
        fileList=unique({keys.fileID});
        for fi=1:numel(fileList)
            fid=fileList{fi}; idx=find(strcmp({keys.fileID},fid));
            pf=fullfile(datadir,sprintf('%s_%s_ProcData.mat',mouse,fid));
            if ~isfile(pf)
                dd=dir(fullfile(datadir,sprintf('%s_%s*_ProcData.mat',mouse,fid)));
                if numel(dd)==1,pf=fullfile(datadir,dd.name);end
            end
            if ~isfile(pf), continue; end
            try
                ss=load(pf,'ProcData');
                for k=idx
                    [labels{k},woke(k)] = preState(ss.ProcData,keys(k).onset,cfg.sleepPreSec,cfg.sleepPostSec);
                end
            catch ME
                warning('%s/%s state labels not available: %s',mouse,fid,ME.message);
            end
        end
        [time,dt]=timeForLeaf(anchor); if isempty(time), error('Invalid anchor epoch');end
        traces=struct();matched=struct();
        names=fieldnames(sources);
        for si=1:numel(names)
            nm=names{si};leaf=getLeaf(E,sources.(nm));
            [traces.(nm),matched.(nm)]=matchLeaf(leaf,keys,time);
        end
        % Continuous whisker speed in angle units/second, no binary substitution.
        a=traces.WhiskAngle;
        v=nan(size(a));
        if ~isempty(a)
            v(:,2:end)=abs(diff(a,1,2))/dt;
            v=movmean(v,max(1,round(0.2/dt)),2,'omitnan');
        end
        traces.WhiskSpeed=v;
        traces.WhiskOccupancy=double(traces.WhiskBinary>0);
        traces.WhiskOccupancy(~isfinite(traces.WhiskBinary))=NaN;
        % Event-specific pre-zeroing for display and change measurements,
        % not a second global resting-baseline normalization.
        pre=time>=cfg.baselineWindow(1) & time<cfg.baselineWindow(2);
        if nnz(pre)<3,error('No adequate prestimulus baseline samples');end
        for nm={'Pupil','CaMKIIa','CBV'}
            f=nm{1};x=traces.(f);
            traces.(f)=x-mean(x(:,pre),2,'omitnan');
        end
        % Technical QC is independent for every signal; do not discard other
        % channels when pupil or a fluorescence trace is absent.
        good=struct();
        for nm={'Pupil','CaMKIIa','CBV','WhiskSpeed','WhiskOccupancy'}
            f=nm{1};x=traces.(f);
            good.(f)=sum(isfinite(x),2)>=cfg.minFiniteFraction*size(x,2);
            x(~good.(f),:)=NaN;
            traces.(f)=x;
        end
        Results.animals.(mouse)=struct('eventKeys',keys,'state',{labels}, ...
            'postWake',woke,'time',time,'matching',matched,'anchor',anchorNote);
        if cfg.saveTrialMatrices
            Results.animals.(mouse).traces=traces;
            Results.animals.(mouse).technicalValid=good;
        end
        counts=cellfun(@(x)nnz(strcmp(labels,x)),states);
        Inventory=[Inventory;inventoryRow(mouse,'processed',n,counts(1),counts(2),counts(3),nnz(strcmp(labels,'Unknown')))]; %#ok<AGROW>
        for st=1:numel(states)
            which=strcmp(labels,states{st});
            for si=1:numel(signals)
                name=signals{si}; X=traces.(name)(which,:);
                win=cfg.responseWindows.(name); response=time>=win(1) & time<=win(2);
                % Two-sided amplitude and signed AUC describe response, not
                % whether the stimulation successfully activated LC.
                valid=good.(name)&which(:);
                XX=traces.(name)(valid,:);
                vals=mean(XX(:,response),2,'omitnan');
                peaks=max(abs(XX(:,response)),[],2,'omitnan');
                if isempty(XX), av=NaN;pk=NaN;auc=NaN;nValid=0;
                else
                    av=mean(vals,'omitnan');pk=mean(peaks,'omitnan');
                    auc=mean(trapz(time(response),XX(:,response),2),'omitnan');
                    nValid=size(XX,1);
                end
                Features=[Features;table({mouse},{states{st}},{name},nValid,av,pk,auc, ...
                    'VariableNames',{'Mouse','State','Signal','NValidEvents','MeanWindowValue','MeanAbsolutePeak','MeanSignedAUC'})]; %#ok<AGROW>
            end
        end
        if cfg.saveFigures
            drawMouse(mouse,time,traces,labels,states,signals,cfg,figDir,anchorNote);
        end
        clear E
    catch ME
        warning('Blinded mouse %s not processed: %s',mouse,ME.message);
        Inventory=[Inventory;inventoryRow(mouse,['error_' ME.identifier],0,0,0,0,0)]; %#ok<AGROW>
    end
end
writetable(Inventory,fullfile(cfg.outputFolder,'Opto_EventInventory.csv'));
writetable(Features,fullfile(cfg.outputFolder,'Opto_BlindedResponseFeatures.csv'));
Results.inventory=Inventory;Results.features=Features;
% Save without replacing an earlier result; output folder is separate.
save(fullfile(cfg.outputFolder,'LCOpto_BlindedResults.mat'),'Results','-v7.3');
fprintf('Blinded analysis complete. Output: %s\n',cfg.outputFolder);
end

function T=inventoryRow(id,status,total,awake,nrem,rem,unknown)
T=table({id},{status},total,awake,nrem,rem,unknown,'VariableNames', ...
 {'Mouse','Status','NOpto','AwakeEvents','NREMEvents','REMEvents','UnknownEvents'});
end

function L=getLeaf(E,path)
L=[];T=E;
for i=1:numel(path)
    if ~isstruct(T)||~isfield(T,path{i}),return;end
    T=T.(path{i});
end
if ~isstruct(T),return;end
% Support both real-world formats: opto tagged inside stim, or .optostim.
L=struct();
for optoField={'stim','optostim'}
    f=optoField{1};
    if isfield(T,f)&&isstruct(T.(f)),L.(f)=T.(f);end
end
if isempty(fieldnames(L)),L=[];end
end

function [keys,note]=eventKeys(L)
keys=struct('fileID',{},'onset',{});note='';
% Prefer source .stim with OptoStim names; also accept distinct .optostim.
for field={'stim','optostim'}
    name=field{1};if ~isfield(L,name),continue;end
    D=L.(name);if ~isfield(D,'eventTime')||~isfield(D,'fileIDs'),continue;end
    tt=double(D.eventTime(:));ff=cellstr(string(D.fileIDs(:)));
    if numel(tt)~=numel(ff),continue;end
    names=cell(numel(tt),1);
    if isfield(D,'solenoidName')
        names=cellstr(string(D.solenoidName(:)));
        if numel(names)~=numel(tt),names=repmat({''},numel(tt),1);end
    else
        names=repmat({''},numel(tt),1);
    end
    if strcmp(name,'stim')
        keep=strcmpi(strtrim(names),'OptoStim');
    else
        % Dedicated optostim leaf is sufficient only if its labels do not
        % contradict it; excludes accidentally copied sensory stim labels.
        keep=cellfun(@(c) isempty(strtrim(c))||strcmpi(strtrim(c),'OptoStim'),names);
    end
    keep=keep & isfinite(tt) & tt>0 & ~cellfun(@isempty,ff);
    ids=find(keep);
    for j=ids(:)'
        if ~hasKey(keys,ff{j},tt(j))
            keys(end+1)=struct('fileID',ff{j},'onset',tt(j)); %#ok<AGROW>
        end
    end
end
if ~isempty(keys)
    [~,i]=sort([keys.onset]);keys=keys(i);
end
note=sprintf('Candidate unique event identities: %d',numel(keys));
end
function tf=hasKey(keys,f,t)
if isempty(keys),tf=false;return;end
tf=any(strcmp({keys.fileID},f)&abs([keys.onset]-t)<0.025);
end
function [t,dt]=timeForLeaf(L)
t=[];dt=NaN;
for f={'stim','optostim'}
    if ~isfield(L,f{1}),continue;end
    D=L.(f{1});
    if isfield(D,'data'),A=D.data;elseif isfield(D,'NormData'),A=D.NormData;else,continue;end
    if ~isfield(D,'epoch')||~isfield(D,'samplingRate'),continue;end
    fs=double(D.samplingRate);if fs<=0,continue;end
    nt=size(A,1);dt=1/fs;t=(0:nt-1)/fs-double(D.epoch.offset);return
end
end

function [X,nMatched]=matchLeaf(L,keys,targetTime)
X=nan(numel(keys),numel(targetTime));nMatched=0;
if isempty(L),return;end
found=false(numel(keys),1);
for fld={'stim','optostim'}
    f=fld{1};if ~isfield(L,f),continue;end
    D=L.(f);
    if ~isfield(D,'eventTime')||~isfield(D,'fileIDs')||~isfield(D,'data'),continue;end
    tt=double(D.eventTime(:));ff=cellstr(string(D.fileIDs(:)));
    if numel(tt)~=numel(ff),continue;end
    [t,~]=timeForLeaf(struct(f,D));if isempty(t),continue;end
    for j=1:numel(keys)
        if found(j),continue;end
        ix=find(strcmp(ff,keys(j).fileID)&abs(tt-keys(j).onset)<0.025);
        if numel(ix)~=1,continue;end
        if isfield(D,'solenoidName')
            nm=cellstr(string(D.solenoidName(:)));
            if numel(nm)==numel(tt) && ~isempty(nm{ix}) && ~strcmpi(nm{ix},'OptoStim')
                continue
            end
        end
        A=D.data;
        if size(A,2)<ix,continue;end
        z=double(A(:,ix));
        if size(A,3)>1,z=mean(double(A(:,ix,:)),3,'omitnan');end
        if numel(t)==numel(targetTime)&&max(abs(t(:)-targetTime(:)))<1e-5
            X(j,:)=z(:)';
        else
            X(j,:)=interp1(t(:),z(:),targetTime(:),'linear',NaN)';
        end
        found(j)=true;
    end
end
nMatched=nnz(found);
end

function [lab,woke]=preState(P,t,preSec,postSec)
lab='Unknown';woke=false;
try
    L=P.sleep.logicals.Manual;
    a=logical(L.awakeLogical(:)); n=logical(L.nremLogical(:));r=logical(L.remLogical(:));
    % Stored manual sleep labels are five-second bins (0.2 Hz).
    fs=0.2;
    if numel(a)==0||numel(a)~=numel(n)||numel(a)~=numel(r),return;end
    preStart=ceil((t-preSec)*fs)+1;preEnd=ceil(t*fs);
    postStart=floor(t*fs)+1;postEnd=ceil((t+postSec)*fs);
    if preStart<1||preEnd>numel(a)||preStart>preEnd,return;end
    if all(a(preStart:preEnd)), lab='Awake';
    elseif all(n(preStart:preEnd)),lab='NREM';
    elseif all(r(preStart:preEnd)),lab='REM';
    end
    if ~strcmp(lab,'Unknown')&&~strcmp(lab,'Awake')&&postStart>=1&&postEnd<=numel(a)
        woke=any(a(postStart:postEnd));
    end
catch
end
end

function [mu,lo,hi,n]=CI95(X)
if isempty(X),mu=[];lo=[];hi=[];n=[];return;end
n=sum(~isnan(X),1);mu=mean(X,1,'omitnan');SD=std(X,0,1,'omitnan');
SEM=SD./sqrt(max(n,1));critical=tinv(0.975,max(n-1,1));critical(n<2)=NaN;
w=critical.*SEM;lo=mu-w;hi=mu+w;
end
function drawMouse(mouse,t,traces,labels,states,signals,cfg,figDir,note)
f=figure('Visible','off','Color','w','Units','inches','Position',[0 0 8.5 11]);
layout=tiledlayout(f,4,3,'TileSpacing','compact','Padding','compact');
colors=struct('WhiskSpeed',[0.1 0.1 0.1],'Pupil',[0.30 0.30 0.30], ...
   'CaMKIIa',[0.53 0.30 0.62],'CBV',[0.82 0.13 0.20]);
for row=1:4
    name=signals{row};
    for col=1:3
        ax=nexttile(layout,(row-1)*3+col);hold(ax,'on');
        rows=strcmp(labels,states{col});X=traces.(name)(rows,:);
        [m,lo,hi,~]=CI95(X);
        if ~isempty(m)
            ok=isfinite(lo)&isfinite(hi)&t>=cfg.plotEpoch(1)&t<=cfg.plotEpoch(2);
            if nnz(ok)>2
                fill(ax,[t(ok) fliplr(t(ok))],[lo(ok) fliplr(hi(ok))], ...
                    colors.(name),'FaceAlpha',0.18,'EdgeColor','none');
            end
            plot(ax,t,m,'-','Color',colors.(name),'LineWidth',1.5);
        end
        xlim(ax,cfg.plotEpoch);yl=ylim(ax);
        hStim=patch(ax,[0 cfg.stimDurationSec cfg.stimDurationSec 0], ...
            [yl(1) yl(1) yl(2) yl(2)],[.75 .75 .75], ...
            'FaceAlpha',0.17,'EdgeColor','none','HandleVisibility','off');
        try,uistack(hStim,'bottom');catch,end
        ylim(ax,yl);
        if col==1,ylabel(ax,name,'Interpreter','none');end
        if row==1,title(ax,sprintf('%s (n=%d)',states{col},nnz(rows)));end
        if row==4,xlabel(ax,'Time from LED onset (s)');end
        box(ax,'off');set(ax,'FontSize',8);
    end
end
title(layout,sprintf('%s | blinded optostimulation | %s',mouse,note), ...
    'Interpreter','none','FontSize',11);
set(f,'PaperUnits','inches','PaperSize',[8.5 11], ...
      'PaperPositionMode','manual','PaperPosition',[0 0 8.5 11]);
base=fullfile(figDir,[mouse '_LCOpto_Blinded']);
print(f,[base '.pdf'],'-dpdf','-painters');
print(f,[base '.png'],'-dpng',sprintf('-r%d',cfg.figureDPI));
savefig(f,[base '.fig']);close(f);
end
