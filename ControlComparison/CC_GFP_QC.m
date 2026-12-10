function CC_GFP_QC(cfg)
% Diagnostic QC only; no automatic exclusions based on biological responses.
C=cfg.cohorts(strcmp({cfg.cohorts.name},'GFP')); out=fullfile(cfg.outputRoot,'GFP_QC'); if ~isfolder(out), mkdir(out); end
rows={}; issues={}; names={'LH','RH'}; evNames={'Contra','Ipsi','Auditory','WhiskShort','WhiskMedium','WhiskLong','AwakeNREM','NREMAwake','NREMREM','REMAwake'};
for a=1:numel(C.ids)
    id=C.ids{a}; D=dir(fullfile(C.root,id,'CombinedImaging','*_ProcData.mat')); A=cell(2,numel(evNames)); spec=cell(2,1); coh=cell(2,1); xc=cell(2,1); F=[]; L=[]; evT=[]; trT=[];
    for k=1:numel(D)
        fprintf('GFP QC: %s %d/%d\n',id,k,numel(D));
        try
            R=CC_ReadRecording(fullfile(D(k).folder,D(k).name)); fs=R.Fs; assert(abs(fs-30)<1e-9,'QC currently requires 30 Hz');
            if R.hasOpto || ~R.optoKnown || ~R.stimKnown
                issues(end+1,:)={id,R.fileID,'Excluded: opto present or stimulus metadata unknown'}; continue; %#ok<AGROW>
            end
            for h=1:2
                x=R.P{h}; y=R.CBV{h}; z=R.Z{h}; v=x(isfinite(x));
                if isempty(v), issues(end+1,:)={id,R.fileID,[names{h} ': no finite percentage data']}; continue; end %#ok<AGROW>
                if numel(v)>1, same=mean(diff(v)==0); else, same=NaN; end
                q=max(1,floor(numel(x)/10)); drift=mean(x(end-q+1:end),'omitnan')-mean(x(1:q),'omitnan');
                rows(end+1,:)={id,R.fileID,names{h},numel(x),numel(z),numel(y),nnz(~isfinite(x)),min(v),max(v),mean(v),std(v),median(abs(diff(v)),'omitnan'),same,drift}; %#ok<AGROW>
                % Diagnostic event-aligned traces (not final manuscript extraction).
                if h==1, contra=2; ipsi=1; else, contra=1; ipsi=2; end
                et={R.stim{contra},R.stim{ipsi},R.stim{3},[],[],[]};
                if numel(R.whiskTimes)==numel(R.whiskDur)
                    st=vertcat(R.stim{:});
                    for b=1:3
                        keep=R.whiskDur>=cfg.whiskBounds(b)&R.whiskDur<cfg.whiskBounds(b+1);
                        for j=1:numel(R.whiskTimes), keep(j)=keep(j)&&~any(abs(st-R.whiskTimes(j))<=15); end
                        et{3+b}=R.whiskTimes(keep);
                    end
                end
                for j=1:6
                    [M,evT]=epochs(x,et{j},fs,15,cfg.eventBaseline,cfg); A{h,j}=[A{h,j};M];
                end
                pairs=[1 2;2 1;2 3;3 1];
                for j=1:4
                    pat=[repmat(pairs(j,1),1,6) repmat(pairs(j,2),1,6)]; hits=strfind(R.states(:)',pat); ts=(hits+5)*cfg.binSec;
                    [M,trT]=epochs(x,ts,fs,30,[-20 -10],cfg); A{h,j+6}=[A{h,j+6};M];
                end
                % Diagnostic spectra/xcorr: nonstim 15-min chunks, no state splitting.
                if all(cellfun(@isempty,R.stim))
                    n=round(cfg.windowSec*fs); lag=round(cfg.maxLagSec*fs);
                    for i=1:floor(numel(x)/n)
                        ix=(i-1)*n+1:i*n; xx=x(ix); if any(~isfinite(xx))||std(xx)==0, continue; end
                        xx=xx-mean(xx); [p,freq]=pmtm(xx,cfg.spectralTapers(1),[],fs); sel=freq>0 & freq<=cfg.spectralRange(2); F=freq(sel); spec{h}=[spec{h};p(sel)'];
                        if numel(y)<ix(end), continue; end
                        yy=y(ix); if any(~isfinite(yy))||std(yy)==0, continue; end
                        yy=yy-mean(yy); [c,l]=xcorr(sgolayfilt(xx,3,31),sgolayfilt(yy,3,31),lag,'coeff'); L=l/fs; xc{h}=[xc{h};c(:)'];
                        % Welch coherence is a diagnostic fallback, NOT manuscript Chronux coherence.
                        [cv,cf]=mscohere(xx,yy,hamming(1800),900,2048,fs); coh{h}=[coh{h};interp1(cf,sqrt(max(cv,0)),F,'linear',NaN)'];
                    end
                end
            end
            % One full-recording overview per valid file, both sides.
            if cfg.qcSaveEveryRecording
            f=figure('Visible','off'); tl=tiledlayout(f,5,1,'Padding','compact','TileSpacing','compact'); sgtitle(tl,[id ' | ' R.fileID],'Interpreter','none');
            ax=nexttile(tl); CC_StateBars(ax,R,0,R.duration,cfg);
            for h=1:2
                ax=nexttile(tl); trace(ax,R.P{h},fs,cfg.colors.(names{h})); ylabel(ax,[names{h} ' %']); xlim(ax,[0 R.duration/60]);
                ax=nexttile(tl); trace(ax,R.Z{h},fs,cfg.colors.(names{h})); ylabel(ax,[names{h} ' Z']); xlim(ax,[0 R.duration/60]);
            end
            xlabel(ax,'Time (min)'); CC_Export(f,fullfile(out,id,'Recordings'),[id '_' R.fileID],cfg);
            end
        catch ME
            issues(end+1,:)={id,D(k).name,ME.message}; warning('%s: %s',id,ME.message); %#ok<AGROW>
        end
    end
    save(fullfile(out,[id '_Diagnostic.mat']),'A','spec','coh','xc','F','L','evT','trT','evNames','-v7.3');
    for h=1:2
        f=figure('Visible','off'); tl=tiledlayout(f,5,2,'Padding','compact','TileSpacing','compact'); sgtitle(tl,[id ' | ' names{h} ' | diagnostic event means']);
        for j=1:10
            ax=nexttile(tl); if j<=6, t=evT; else, t=trT; end
            curve(ax,t,A{h,j},cfg.colors.(names{h}),true); title(ax,sprintf('%s (n=%d)',evNames{j},size(A{h,j},1))); xlabel(ax,'s'); ylabel(ax,'Delta F/F (%)');
            if j<=6, xlim(ax,cfg.eventDisplay); else, xlim(ax,[-30 30]); end
        end
        CC_Export(f,fullfile(out,id),[id '_' names{h} '_Events'],cfg);
        f=figure('Visible','off'); tl=tiledlayout(f,3,1,'Padding','compact','TileSpacing','compact'); sgtitle(tl,[id ' | ' names{h} ' | nonstim 15-min diagnostic chunks']);
        ax=nexttile(tl); curve(ax,L,xc{h},cfg.colors.(names{h}),false); title(ax,'Fluorescence vs same-side CBV'); xlabel(ax,'Lag (s)'); ylabel(ax,'Correlation');
        ax=nexttile(tl); curve(ax,F,spec{h},cfg.colors.(names{h}),false); set(ax,'XScale','log','YScale','log'); title(ax,'Diagnostic multitaper PSD'); xlabel(ax,'Hz'); ylabel(ax,'% squared/Hz');
        ax=nexttile(tl); curve(ax,F,coh{h},cfg.colors.(names{h}),false); set(ax,'XScale','log'); ylim(ax,[0 1]); title(ax,'Diagnostic Welch magnitude coherence'); xlabel(ax,'Hz'); ylabel(ax,'Coherence');
        CC_Export(f,fullfile(out,id),[id '_' names{h} '_Spectral'],cfg);
    end
end
write(rows,{'Animal','FileID','Hemisphere','PercentN','ZScoreN','CBVN','NonfiniteN','Min','Max','Mean','SD','MedianAbsDiff','EqualAdjacentFraction','EndMinusStart'},fullfile(out,'GFP_HemisphereMetrics.csv'));
write(issues,{'Animal','FileID','Reason'},fullfile(out,'GFP_QCIssues.csv'));
end
function [M,t]=epochs(x,onsets,fs,half,base,cfg)
t=(-round(half*fs):round(half*fs))/fs; M=zeros(0,numel(t));
for j=1:numel(onsets)
    if ~isfinite(onsets(j)), continue; end
    ix=round(onsets(j)*fs)+1+round(t*fs); if ix(1)<1||ix(end)>numel(x), continue; end
    v=x(ix); if any(~isfinite(v)), continue; end
    v=medfilt1(v,cfg.medSamples); [b,a]=butter(3,cfg.eventLowpassHz/(fs/2)); v=filtfilt(b,a,v);
    v=v-mean(v(t>=base(1)&t<base(2))); M(end+1,:)=v(:)'; %#ok<AGROW>
end
end
function curve(ax,t,M,col,ci)
if isempty(M)||isempty(t), text(ax,.5,.5,'No valid data','Units','normalized','HorizontalAlignment','center'); return; end
hold(ax,'on'); t=t(:)'; mu=mean(M,1,'omitnan'); n=sum(isfinite(M),1); e=std(M,0,1,'omitnan')./sqrt(n); e(n<2)=NaN;
if ci, e=e.*tinv(.975,max(n-1,1)); end
ok=isfinite(mu)&isfinite(e)&isfinite(t); if all(ok)&&~isempty(t), patch(ax,[t fliplr(t)],[mu-e fliplr(mu+e)],.78+.22*col,'EdgeColor','none'); end
plot(ax,t,mu,'Color',col,'LineWidth',1.4,'LineStyle','-');
end
function trace(ax,x,fs,c)
if isempty(x), text(ax,.5,.5,'Missing signal','Units','normalized'); else, plot(ax,(0:numel(x)-1)/fs/60,x,'Color',c,'LineWidth',.5); end
end
function write(rows,names,path)
if isempty(rows), rows=cell(0,numel(names)); end
writetable(cell2table(rows,'VariableNames',names),path);
end
