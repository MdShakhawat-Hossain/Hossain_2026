function Output = Analyze_LCOpto_CBV_QC(root,ids,cfg)
% Independent, read-only CBV technical QC. Uses EventData.CBV.P_NE and
% ProcData.data.CBV.P_NE (when present). Never selects on evoked response.
% Trial identity = exact recording fileID + nominal stimulation onset.
% Output decisions are *review flags*, never automated biological exclusion.
if ~isfolder(cfg.outputFolder),mkdir(cfg.outputFolder);end
figDir=fullfile(cfg.outputFolder,'CBV_SessionFigures');
if ~isfolder(figDir),mkdir(figDir);end
EventRows=table(); SessionRows=table(); MouseRows=table();
for mi=1:numel(ids)
    id=ids{mi}; fprintf('CBV technical QC %d/%d: %s\n',mi,numel(ids),id);
    dataDir=fullfile(root,id,'CombinedImaging');
    if ~isfolder(dataDir)
        MouseRows=[MouseRows;mouseRow(id,'MISSING_FOLDER',0,0,NaN)]; %#ok<AGROW>
        continue
    end
    [L,err]=readEventLeaf(dataDir,id);
    if ~isempty(err)
        warning('%s: %s',id,err);
        MouseRows=[MouseRows;mouseRow(id,err,0,0,NaN)]; %#ok<AGROW>
        continue
    end
    [K,XX,t,origin]=extractOpto(L);
    if isempty(K)
        MouseRows=[MouseRows;mouseRow(id,'NO_OPTO_CBV_EVENTS',0,0,NaN)]; %#ok<AGROW>
        continue
    end
    % extractOpto already deduplicates across .stim and .optostim using
    % matched fileID and timestamp. Do not deduplicate by array position.
    mBas=t>=cfg.baselineWindow(1) & t<cfg.baselineWindow(2);
    mEarly=t>=cfg.earlyBaselineWindow(1) & t<cfg.earlyBaselineWindow(2);
    mLate=t>=cfg.lateBaselineWindow(1) & t<cfg.lateBaselineWindow(2);
    if nnz(mBas)<10
        MouseRows=[MouseRows;mouseRow(id,'INVALID_EVENT_EPOCH',numel(K),0,NaN)]; %#ok<AGROW>
        continue
    end
    % Each metric below is computed exclusively before stimulation.
    n=numel(K); eventSD=nan(n,1); medVal=nan(n,1); drift=nan(n,1);
    spikeFrac=nan(n,1); finiteFrac=nan(n,1); maxStep=nan(n,1);
    for k=1:n
        x=XX(k,:);b=x(mBas);finiteFrac(k)=nnz(isfinite(b))/numel(b);
        if finiteFrac(k)<cfg.minBaselineFinite,continue;end
        eventSD(k)=std(b,0,'omitnan');
        medVal(k)=median(b,'omitnan');
        drift(k)=mean(x(mLate),'omitnan')-mean(x(mEarly),'omitnan');
        d=diff(b);d=d(isfinite(d));
        if numel(d)>4
            medD=median(d);sigD=1.4826*median(abs(d-medD));
            if isfinite(sigD)&&sigD>0
                spikeFrac(k)=mean(abs(d-medD)>8*sigD);
            elseif all(d==0)
                spikeFrac(k)=0;
            end
            maxStep(k)=max(abs(d));
        end
    end
    fileNames=unique({K.fileID},'stable');
    mouseMed=median(eventSD,'omitnan');
    validAll=nnz(isfinite(eventSD));
    MouseRows=[MouseRows;mouseRow(id,'SCREENED',n,validAll,mouseMed)]; %#ok<AGROW>
    oneRows=table();
    for fi=1:numel(fileNames)
        fid=fileNames{fi};mask=strcmp({K.fileID},fid)';ix=find(mask);
        [rawStats,rawNote]=procDataCBVSummary(dataDir,id,fid);
        for jj=1:numel(ix)
            i=ix(jj);
            EventRows=[EventRows;table({id},{fid},K(i).onset,{origin{i}}, ...
                finiteFrac(i),eventSD(i),medVal(i),drift(i),spikeFrac(i),maxStep(i), ...
                'VariableNames',{'Mouse','FileID','OnsetSec','SourceLeaf', ...
                'BaselineFiniteFraction','BaselineSD','BaselineMedian', ...
                'BaselineEarlyLateDifference','BaselineSpikeFraction','MaxSingleSampleStep'})]; %#ok<AGROW>
        end
        nValid=nnz(isfinite(eventSD(mask)));
        sessNoise=median(eventSD(mask),'omitnan');
        sessionDrift=median(abs(drift(mask)),'omitnan');
        medSpike=median(spikeFrac(mask),'omitnan');
        reason={};
        if nValid<cfg.minEventsToSummarize, reason{end+1}='FEW_VALID_TRIALS';end %#ok<AGROW>
        if isfinite(mouseMed) && mouseMed>0 && isfinite(sessNoise) && ...
                sessNoise>cfg.medianNoiseRatioFlag*mouseMed
            reason{end+1}='HIGH_NOISE_RELATIVE_TO_MOUSE';end %#ok<AGROW>
        if isfinite(medSpike) && medSpike>cfg.excessSpikeFractionFlag
            reason{end+1}='FREQUENT_PRESTIM_SPIKES';end %#ok<AGROW>
        if isempty(reason),status='REVIEW_RAW_LABELING';else,status='FLAG_REVIEW';end
        if isempty(reason),reason={'No automatic exclusion; verify plasma-label quality independently'};end
        knownConcern=priorCBVConcern(id);
        sess=table({id},{fid},numel(ix),nValid,sessNoise, ...
             sessionDrift,medSpike,rawStats.nSamples,rawStats.finiteFraction, ...
             rawStats.fullTraceMedian,rawStats.fullTraceSD, ...
             {rawNote},{knownConcern},{status},{strjoin(reason,'; ')}, ...
             'VariableNames',{'Mouse','FileID','NOptoEvents','NBaselineValid', ...
             'MedianPrestimSD','MedianAbsPrestimEarlyLateDifference', ...
             'MedianPrestimSpikeFraction','ContinuousCBVSamples','ContinuousCBVFiniteFraction', ...
             'ContinuousCBVMedian','ContinuousCBVSD','RawTraceNote','KnownCBVTechnicalConcern','QCStatus','QCReason'});
        SessionRows=[SessionRows;sess];oneRows=[oneRows;sess]; %#ok<AGROW>
        if cfg.makeFigures && cfg.makePerSessionFigures
            try
                sessionFigure(figDir,id,fid,t,XX(mask,:),cfg,sessNoise,nValid);
            catch ME
                warning('Per-session figure %s/%s: %s',id,fid,ME.message);
            end
        end
    end
    if cfg.makeFigures
        try
            overviewFigure(figDir,id,fileNames,K,eventSD,drift,spikeFrac,oneRows);
        catch ME
            warning('Overview figure %s: %s',id,ME.message);
        end
    end
end
writetable(EventRows,fullfile(cfg.outputFolder,'CBV_EventTechnicalQC.csv'));
writetable(SessionRows,fullfile(cfg.outputFolder,'CBV_SessionTechnicalQC.csv'));
writetable(MouseRows,fullfile(cfg.outputFolder,'CBV_MouseTechnicalInventory.csv'));
Output=struct('eventQC',EventRows,'sessionQC',SessionRows,'mouseInventory',MouseRows,'settings',cfg);
save(fullfile(cfg.outputFolder,'LCOpto_CBV_SessionQC.mat'),'Output','-v7.3');
fprintf('CBV QC completed: %s\n',cfg.outputFolder);
end

function T=mouseRow(id,status,n,nValid,med)
T=table({id},{status},n,nValid,med,'VariableNames', ...
    {'Mouse','Status','NOptoEvents','NBaselineValid','MedianPrestimSD'});
end

function [L,errorMessage]=readEventLeaf(dataDir,id)
L=[];errorMessage='';
f=fullfile(dataDir,[id '_EventData.mat']);
if ~isfile(f)
    ff=dir(fullfile(dataDir,'*_EventData.mat'));
    if numel(ff)~=1,errorMessage='MISSING_OR_AMBIGUOUS_EVENTDATA';return;end
    f=fullfile(dataDir,ff(1).name);
end
try
    S=load(f,'EventData'); E=S.EventData;
    if ~isfield(E,'CBV')||~isfield(E.CBV,'P_NE')
        errorMessage='MISSING_CBV_P_NE';return
    end
    L=E.CBV.P_NE;
catch ME
    errorMessage=['EVENTDATA_LOAD_ERROR: ' ME.message];
end
end

function [keys,X,t,sources]=extractOpto(L)
keys=struct('fileID',{},'onset',{});X=[];t=[];sources={};
for names={'stim','optostim'}
    nm=names{1};if ~isfield(L,nm),continue;end
    A=L.(nm);
    if ~isfield(A,'eventTime')||~isfield(A,'fileIDs')||~isfield(A,'data')|| ...
            ~isfield(A,'samplingRate')||~isfield(A,'epoch'),continue;end
    if ~isnumeric(A.data)||ndims(A.data)>3,continue;end
    fs=double(A.samplingRate);if isempty(fs)||fs(1)<=0,continue;end
    time=((0:size(A.data,1)-1)/fs(1))-double(A.epoch.offset);
    if isempty(t),t=time;end
    tt=double(A.eventTime(:));ff=cellstr(string(A.fileIDs(:)));
    if numel(tt)~=numel(ff),continue;end
    if strcmp(nm,'stim')
        if ~isfield(A,'solenoidName'),continue;end
        labels=cellstr(string(A.solenoidName(:)));
        if numel(labels)~=numel(tt),continue;end
        keep=strcmpi(strtrim(labels),'OptoStim');
    else
        keep=true(numel(tt),1);
        if isfield(A,'solenoidName')
            labels=cellstr(string(A.solenoidName(:)));
            if numel(labels)==numel(tt)
                keep=strcmpi(strtrim(labels),'OptoStim')|strcmp(strtrim(labels),'');
            end
        end
    end
    for j=find(keep(:) & isfinite(tt) & tt>0)'
        if isempty(ff{j})||j>size(A.data,2),continue;end
        matches=find(strcmp({keys.fileID},ff{j}) & abs([keys.onset]-tt(j))<0.025);
        if ~isempty(matches),continue;end
        z=double(A.data(:,j,1));
        if size(A.data,3)>1,z=mean(double(A.data(:,j,:)),3,'omitnan');end
        if numel(time)~=numel(t)||max(abs(time(:)-t(:)))>1e-5
            z=interp1(time(:),z(:),t(:),'linear',NaN);
        end
        keys(end+1)=struct('fileID',ff{j},'onset',tt(j)); %#ok<AGROW>
        X(end+1,:)=z(:)'; %#ok<AGROW>
        sources{end+1,1}=nm; %#ok<AGROW>
    end
end
end

function [S,note]=procDataCBVSummary(dataDir,id,fid)
S=struct('nSamples',NaN,'finiteFraction',NaN,'fullTraceMedian',NaN,'fullTraceSD',NaN);
note='Continuous RH CBV not available';
pf=fullfile(dataDir,sprintf('%s_%s_ProcData.mat',id,fid));
if ~isfile(pf)
    dd=dir(fullfile(dataDir,sprintf('%s_%s*_ProcData.mat',id,fid)));
    if numel(dd)==1,pf=fullfile(dataDir,dd(1).name);end
end
if ~isfile(pf),note='ProcData not found';return;end
try
    A=load(pf,'ProcData');
    if ~isfield(A.ProcData,'data')||~isfield(A.ProcData.data,'CBV')|| ...
            ~isfield(A.ProcData.data.CBV,'P_NE')
        note='ProcData.data.CBV.P_NE not present';return
    end
    x=double(A.ProcData.data.CBV.P_NE);x=x(:);
    S.nSamples=numel(x);S.finiteFraction=mean(isfinite(x));
    S.fullTraceMedian=median(x,'omitnan');S.fullTraceSD=std(x,0,'omitnan');
    note='Continuous RH CBV channel available; values may already be processed';
catch ME
    note=['ProcData inspection error: ' ME.message];
end
end

function sessionFigure(figDir,id,fid,t,X,cfg,noise,nValid)
f=figure('Visible','off','Color','w','Units','inches','Position',[1 1 8.5 11]);
c=onCleanup(@()close(f));
tl=tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
title(tl,sprintf('%s | file %s | n=%d, baseline-valid=%d',id,fid,size(X,1),nValid), ...
    'Interpreter','none','FontSize',11);
pre=t>=cfg.baselineWindow(1)&t<cfg.baselineWindow(2);
post=t>=cfg.plotWindow(1)&t<=cfg.plotWindow(2);
if ~any(post),post=true(size(t));end
A=X-mean(X(:,pre),2,'omitnan');
ax=nexttile(tl);hold(ax,'on');
for i=1:size(A,1)
    plot(ax,t(post),A(i,post),'Color',[.82 .72 .72],'LineWidth',.5);
end
stimShade(ax,0,cfg.stimDuration);
xlim(ax,cfg.plotWindow);ylabel(ax,'Baseline-centered CBV');title(ax,'All stimulation events (not smoothed)');
ax=nexttile(tl);hold(ax,'on');
[n,mu,lo,hi]=ciAcrossEvents(A);
ok=n>=2&isfinite(lo)&isfinite(hi);
if nnz(ok)>2
    patch(ax,[t(ok) fliplr(t(ok))],[lo(ok) fliplr(hi(ok))],[.82 .13 .20], ...
        'EdgeColor','none','FaceAlpha',.18);
end
plot(ax,t,mu,'-','Color',[.82 .13 .20],'LineWidth',1.7);
stimShade(ax,0,cfg.stimDuration);
xlim(ax,cfg.plotWindow);ylabel(ax,'CBV');title(ax,'Mean and event-based 95% CI (descriptive only)');
ax=nexttile(tl);imagesc(ax,t,1:size(A,1),A);axis(ax,'xy');colormap(ax,'parula');
colorbar(ax);xlim(ax,cfg.plotWindow);xlabel(ax,'Time from LED onset (s)');ylabel(ax,'Event number');
title(ax,sprintf('Unsmoothed event heatmap | median pre SD %.3g',noise));
exportLetter(f,fullfile(figDir,[id '_' safeName(fid) '_CBV_SessionQC']));
end

function overviewFigure(figDir,id,fileNames,K,sdv,drift,spike,sessionRows)
f=figure('Visible','off','Color','w','Units','inches','Position',[1 1 8.5 11]);
c=onCleanup(@()close(f));
tl=tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
title(tl,[id ' | per-file CBV technical metrics (pre-LED only)'],'Interpreter','none');
metrics={sdv,abs(drift),spike};labs={'Prestim SD','Absolute early/late prestim difference','Prestim spike fraction'};
for m=1:3
    ax=nexttile(tl);hold(ax,'on');
    for fi=1:numel(fileNames)
        idx=find(strcmp({K.fileID},fileNames{fi}));
        if isempty(idx),continue;end
        plot(ax,fi+0.1*linspace(-.4,.4,numel(idx)),metrics{m}(idx),'o', ...
            'MarkerSize',3,'Color',[.50 .50 .50]);
        plot(ax,fi,median(metrics{m}(idx),'omitnan'),'ko','MarkerFaceColor','k','MarkerSize',5);
    end
    xlim(ax,[.5 numel(fileNames)+.5]);xticks(ax,1:numel(fileNames));
    xticklabels(ax,fileNames);xtickangle(ax,45);ylabel(ax,labs{m});
end
xlabel(tl,'Recording file ID');
exportLetter(f,fullfile(figDir,[id '_CBV_QC_Overview']));
end

function [n,mu,lo,hi]=ciAcrossEvents(X)
n=sum(isfinite(X),1);mu=mean(X,1,'omitnan');
sd=std(X,0,1,'omitnan');sem=sd./sqrt(max(n,1));
tcrit=tinv(.975,max(n-1,1));tcrit(n<2)=NaN;
half=tcrit.*sem;lo=mu-half;hi=mu+half;
end

function stimShade(ax,start,duration)
y=ylim(ax);h=patch(ax,start+[0 duration duration 0],[y(1) y(1) y(2) y(2)], ...
    [.85 .85 .85],'FaceAlpha',.18,'EdgeColor','none','HandleVisibility','off');
try,uistack(h,'bottom');catch,end
ylim(ax,y);
end
function exportLetter(f,stem)
set(f,'PaperUnits','inches','PaperSize',[8.5 11], ...
      'PaperPosition',[0 0 8.5 11],'PaperOrientation','portrait');
print(f,[stem '.pdf'],'-dpdf','-painters');
print(f,[stem '.png'],'-dpng','-r300');
savefig(f,[stem '.fig']);
end
function x=safeName(x)
x=regexprep(x,'[^A-Za-z0-9_-]','_');
end

function note=priorCBVConcern(id)
switch id
    case 'NEACh075'
        note='Pupil-only control; no usable cortical imaging per experimental log';
    case {'NEACh080','NEACh081','NEACh083','NEACh084'}
        note='mScarlet injection issue plus cortical mCherry: exclude primary CBV regardless of numerical smoothness';
    case {'NEACh091','NEACh092'}
        note='Questionable CBV: independent QC and raw fluorescence review required';
    otherwise
        note='No reported CBV-specific labeling concern; still requires technical review';
end
end
