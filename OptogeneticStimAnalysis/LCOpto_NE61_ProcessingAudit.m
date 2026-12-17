function Audit = LCOpto_NE61_ProcessingAudit(root)
% READ-ONLY audit of one NEACh061 LC optostimulation recording.
% Original pre-hemo: ProcData.data.GFP.P_NE_E; post-hemo: GFP.P_NE.
% No files are overwritten; no corrections are re-applied.
if nargin<1, root='D:\CaMKIIa'; end
mouse='NEACh061';
datadir=fullfile(root,mouse,'CombinedImaging');
requested='NEACh061_250514_10_40_28_ProcData.mat';
pf=fullfile(datadir,requested);
if ~isfile(pf)
    files=dir(fullfile(datadir,'*_ProcData.mat'));
    assert(~isempty(files),'No ProcData MAT files found in %s',datadir);
    fprintf('Requested session not found; choosing first session: %s\n',files(1).name);
    pf=fullfile(datadir,files(1).name);
end
S=load(pf,'ProcData'); assert(isfield(S,'ProcData'),'ProcData variable missing'); P=S.ProcData;
assert(isfield(P,'data') && isfield(P.data,'GFP'),'No GFP field in ProcData');
assert(isfield(P.data.GFP,'P_NE') && isfield(P.data.GFP,'P_NE_E'), ...
    'Need both GFP.P_NE and GFP.P_NE_E in this ProcData');
fs=double(P.notes.dsFs); assert(isfinite(fs)&&fs>0,'Invalid ProcData.notes.dsFs');
post=double(P.data.GFP.P_NE(:)); pre=double(P.data.GFP.P_NE_E(:));
assert(numel(pre)==numel(post),'GFP vectors have different lengths');
n=numel(post); t=(0:n-1)'/fs;
cbv=nan(n,1); if isfield(P.data,'CBV') && isfield(P.data.CBV,'P_NE'), cbv=double(P.data.CBV.P_NE(:)); end
assert(numel(cbv)==n,'CBV length differs');
iso=nan(n,1); if isfield(P.data,'Isos') && isfield(P.data.Isos,'P_NE'), iso=double(P.data.Isos.P_NE(:)); end
if numel(iso)~=n, iso=nan(n,1); end
stim=[];
if isfield(P.data,'stimulations') && isfield(P.data.stimulations,'OptoStim')
    stim=double(P.data.stimulations.OptoStim(:));
end
stim=stim(isfinite(stim)&stim>5&stim<t(end)-15);
% Stim onsets are seconds according to ProcessRawDataFiles_FP_GRABNE.m.
outdir=fullfile(root,'LCOpto_Project','Outputs','ProcessingAudit_NE61');
if ~isfolder(outdir),mkdir(outdir);end
[~,session]=fileparts(pf); session=erase(session,'_ProcData');
F=figure('Color','w','Position',[100 100 1450 930],'Visible','off');
tiledlayout(4,1,'TileSpacing','compact','Padding','compact');
nexttile; plot(t,pre,'Color',[.45 .45 .45]); hold on; plot(t,post,'Color',[0 .36 .75]); ylabel('465 P_NE units'); title('Full session: pre-hemodynamic (gray) vs post-hemodynamic (blue)');
nexttile; plot(t,pre-post,'Color',[.65 .2 .55]); ylabel('Pre minus post'); title('What the stored hemodynamic correction removed');
nexttile;plot(t,cbv,'Color',[.65 .25 .18]); ylabel('560 CBV'); title('CBV.P_NE');
nexttile; plot(t,iso,'Color',[.17 .5 .35]); ylabel('405 Isos');xlabel('Time from ProcData recording start (s)'); title('Isos.P_NE');
sgtitle(sprintf('%s | ProcData, %.1f Hz | nStim=%d | read only',session,fs,numel(stim)),'Interpreter','none');
base=fullfile(outdir,[session '_FullProcessed']);savefig(F,[base '.fig']); exportgraphics(F,[base '.pdf'],'ContentType','vector');close(F);
% Individual examples with identical per-event offset subtraction across streams.
% Do not normalize by each stream's SD or independently fit baselines.
nShow=min(8,numel(stim)); W=[-5 15]; npre=round(-W(1)*fs); npost=round(W(2)*fs);
if nShow>0
 F=figure('Color','w','Position',[100 100 1450 220*nShow+100],'Visible','off');
 T=tiledlayout(nShow,3,'TileSpacing','compact','Padding','compact');
 for j=1:nShow
    ix=round(stim(j)*fs)+1; ind=(ix-npre):(ix+npost); te=((ind-ix)/fs)';
    xpre=pre(ind); xpost=post(ind); xcbv=cbv(ind);
    b=(te>=-3 & te<0);
    xpre=xpre-mean(xpre(b),'omitnan');xpost=xpost-mean(xpost(b),'omitnan');xcbv=xcbv-mean(xcbv(b),'omitnan');
    nexttile;plot(te,xpre,'Color',[.4 .4 .4]);hold on;plot(te,xpost,'Color',[0 .36 .75]);xline(0,'k:');xline(5,'k:');title(sprintf('Event %d, t=%.1fs | GFP',j,stim(j)));ylabel('Baseline-subtracted');
    nexttile;plot(te,xpre-xpost,'Color',[.65 .2 .55]);xline(0,'k:');xline(5,'k:');title('Removed component (pre-post)');
    nexttile;plot(te,xcbv,'Color',[.65 .25 .18]);xline(0,'k:');xline(5,'k:');title('CBV');
 end
 xlabel(T,'Time from LED onset (s)');
 base=fullfile(outdir,[session '_FirstEvents']);savefig(F,[base '.fig']);exportgraphics(F,[base '.pdf'],'ContentType','vector');close(F);
end
% Optional FiberData: inventory and raw native plots, no fabricated synchronization.
ff=fullfile(datadir,strrep(requested,'_ProcData.mat','_FiberData.mat'));
[~,pname]=fileparts(pf); ff=fullfile(datadir,[erase(pname,'_ProcData') '_FiberData.mat']);
if isfile(ff)
    Q=load(ff,'FiberData');D=Q.FiberData;
    if isfield(D,'RawData') && isfield(D.RawData,'Raw_RH')
        rr=double(D.RawData.Raw_RH);nativeFs=double(D.params.DataFs);
        if size(rr,2)>=3 && isfinite(nativeFs) && nativeFs>0
            tr=(0:size(rr,1)-1)'/nativeFs;
            F=figure('Color','w','Position',[100 100 1450 850],'Visible','off');
            tiledlayout(3,1,'TileSpacing','compact');
            for k=1:3,nexttile;plot(tr,rr(:,k));wavelengths=[405 465 560];ylabel(sprintf('Raw %d nm',wavelengths(k)));end
            xlabel('Time from native FiberData recording start (s)');
            sgtitle('Native RH raw channels: NO alignment to ProcData assumed');
            base=fullfile(outdir,[session '_FiberNativeRaw']);savefig(F,[base '.fig']);exportgraphics(F,[base '.pdf'],'ContentType','vector');close(F);
        end
    end
end
Audit=struct('ProcDataFile',pf,'FiberDataFile',ff,'outputDir',outdir,'nEvents',numel(stim), ...
             'GFPpre','ProcData.data.GFP.P_NE_E','GFPpost','ProcData.data.GFP.P_NE');
fprintf('Audit complete: %s\n',outdir);
end
