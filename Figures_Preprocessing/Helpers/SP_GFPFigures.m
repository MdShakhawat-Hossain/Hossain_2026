function Audit=SP_GFPFigures(cfg,mode)
% Read only existing source recordings. No StageTwo or model fitting calls.
assert(isfolder(cfg.sourceRoot),'Missing source root');
root=char(java.io.File(cfg.sourceRoot).getCanonicalPath());
outRoot=char(java.io.File(cfg.outputRoot).getCanonicalPath());
assert(~strcmpi(root,outRoot)&&~startsWith(lower(outRoot),lower([root filesep])), ...
    'Output must be outside source root');
hemoDir=fullfile(outRoot,'HemodynamicCorrection','SelectedGFP');
bleachDir=fullfile(outRoot,'PhotobleachingCorrection','SelectedGFP');
if ismember(mode,{'hemo','both'}) && ~isfolder(hemoDir), mkdir(hemoDir); end
if ismember(mode,{'bleach','both'}) && ~isfolder(bleachDir), mkdir(bleachDir); end
rows=cell(0,6);
model=[];
if ismember(mode,{'hemo','both'})
 assert(isfile(cfg.hemoModelFile),'Missing original averaged model: %s',cfg.hemoModelFile);
 M=load(cfg.hemoModelFile,'CBVCorrection'); model=M.CBVCorrection;
end
lastStem=''; N=[]; P=[];
for k=1:size(cfg.examples,1)
 animal=cfg.examples{k,1}; id=cfg.examples{k,2}; hemi=cfg.examples{k,3};
 role=cfg.examples{k,4}; limits=cfg.examples{k,5}; stem=[animal '_' id '_' hemi];
 try
  if ~strcmp(lastStem,stem)
   src=locate(cfg,[stem(1:end-3) '_FiberData.mat']); S=load(src,'FiberData');
   N=SP_NativeCorrection(cfg,S.FiberData,hemi,model); clear S
   lastStem=stem; P=[];
   if ismember(mode,{'hemo','both'})
    try
     pp=locate(cfg,[stem(1:end-3) '_ProcData.mat']); Q=load(pp,'ProcData');
     rp=locate(cfg,[stem(1:end-3) '_RawData.mat']); Qr=load(rp,'RawData');
     P=SP_MapAnnotations(cfg,Q.ProcData,Qr.RawData.notes,N); clear Q Qr
    catch ME
     warning('Annotations omitted (no verified native mapping): %s',ME.message); P=[];
    end
   end
  end
  if ismember(mode,{'bleach','both'}) && ~contains(role,'Zoom')
   status=SP_ReconstructPhotobleaching(cfg,bleachDir,[stem '_' role '_Photobleaching'],stem,N,src);
   rows(end+1,:)={animal,id,hemi,role,'Photobleaching',status};
  end
  if ismember(mode,{'hemo','both'})
   Fs=N.Fs; n=size(N.pct,1); idx=(floor(limits(1)*60*Fs)+1):min(n,round(limits(2)*60*Fs));
   assert(numel(idx)>31,'Invalid window');
   hemoPlot(cfg,hemoDir,[stem '_' role '_HemodynamicCorrection'],role,Fs,N.pct(:,1),N.corrected,N.pct(:,2),P,idx,hemi,N);
   status='Completed; mapped annotations'; if isempty(P), status='Completed; annotations omitted'; end
   rows(end+1,:)={animal,id,hemi,role,'Hemodynamic',status};
  end
 catch ME
  rows(end+1,:)={animal,id,hemi,role,mode,ME.message}; warning('%s: %s',stem,ME.message);
 end
end
Audit=cell2table(rows,'VariableNames',{'Animal','FileID','Hemisphere','Role','Analysis','Status'});
auditDir=bleachDir; if strcmp(mode,'hemo'),auditDir=hemoDir;end; writetable(Audit,fullfile(auditDir,['SelectedGFP_' mode '_Audit.csv'])); disp(Audit);
end
function p=locate(cfg,name)
f=dir(fullfile(cfg.sourceRoot,'**',name));
if isempty(f)&&endsWith(name,'_FiberData.mat')&&isfolder(cfg.originalRoot), f=dir(fullfile(cfg.originalRoot,'**',name)); end
assert(numel(f)==1,'Expected one %s, found %d',name,numel(f)); p=fullfile(f.folder,f.name);
end
function f=page(cfg)
f=figure('Visible',cfg.visible,'Color','w','Units','inches','Position',[1 1 8.5 11]);
set(f,'PaperUnits','inches','PaperSize',[8.5 11],'PaperPosition',[0 0 8.5 11]);
end
function exportPage(f,out,name)
print(f,fullfile(out,[name '.pdf']),'-dpdf','-painters');
set(f,'Visible','on'); savefig(f,fullfile(out,[name '.fig']));
end
function style(ax)
set(ax,'Box','off','FontName','Arial','FontSize',9,'TickDir','out');
end
function lim=span(x)
lim=[min(x) max(x)]; if diff(lim)<=eps(max(abs(lim))+1), lim=lim+[-1 1]*.01; end
end
function lim=symmetricSpan(x,padFrac)
if nargin<2, padFrac=.05; end
m=max(abs(x(:))); if ~isfinite(m) || m==0, m=1; end
m=m*(1+padFrac); lim=[-m m];
end
function hemoPlot(cfg,out,name,role,Fs,b,a,x,P,idx,hemi,N)
% Native reconstruction and original saved model; no second clipping.
f=page(cfg); clean=onCleanup(@()close(f)); %#ok<NASGU>
savedFull=N.saved(:,[1 3 2]); savedCorrection=savedFull(:,1)-savedFull(:,2);
correctionDisplay=N.correction; nativeFs=Fs;
[z,p,k]=butter(cfg.hemoDisplayFilterOrder,cfg.hemoDisplayLowpassHz/(Fs/2),'low'); [sos,g]=zp2sos(z,p,k);
Dfull=filtfilt(sos,g,[b a x correctionDisplay]);
Dnative=Dfull(idx,:); clear Dfull
b=b(idx); a=a(idx); x=x(idx);
t=(idx(:)-1)/Fs/60; xlim0=[t(1) t(end)];

% Common symmetric axes for before/after density plots.
xDensityLim=symmetricSpan(x,.06);
yDensityLim=symmetricSpan([b;a],.06);
xe=linspace(xDensityLim(1),xDensityLim(2),cfg.densityBins+1);
ye=linspace(yDensityLim(1),yDensityLim(2),cfg.densityBins+1);
H={histcounts2(x,b,xe,ye),histcounts2(x,a,xe,ye)}; top=max([H{1}(:);H{2}(:)]);
densityIncluded=[sum(H{1}(:));sum(H{2}(:))];
assert(all(densityIncluded==numel(x)),'Density must include every cleaned sample');
SpikeAudit=table(["F465";"F560"],repmat(Fs,2,1),repmat(N.winN,2,1),N.spikeCount,N.retainedSpikeCount, ...
 'VariableNames',{'Signal','NativeFs','WindowSamples','ClippedFull','ClippedRetained'});
writetable(SpikeAudit,fullfile(out,[name '_SpikeAudit.csv']));
rawWindow=[savedFull(idx,:) savedCorrection(idx)]; cleanedWindow=[b a x correctionDisplay(idx)];
[~,maxIdx]=max(abs(cleanedWindow),[],1);
RangeAudit=table(["BeforeGFP";"AfterGFP";"CBV";"AppliedCorrection"],min(rawWindow,[],1)',max(rawWindow,[],1)',min(cleanedWindow,[],1)',max(cleanedWindow,[],1)',reshape(t(maxIdx),[],1), ...
 'VariableNames',{'Signal','SavedMin','SavedMax','CleanedMin','CleanedMax','PeakAbsTimeMin'});
writetable(RangeAudit,fullfile(out,[name '_RangeAudit.csv']));
DensityAudit=table(["Before";"After"],repmat(numel(x),2,1),densityIncluded,numel(x)-densityIncluded,100*densityIncluded/numel(x), ...
    'VariableNames', {'Stage','NativeSamples','DisplayedSamples','OutsideDensityLimits','DisplayedPercent'});
writetable(DensityAudit,fullfile(out,[name '_DensityAudit.csv']));
xc=(xe(1:end-1)+xe(2:end))/2; yc=(ye(1:end-1)+ye(2:end))/2;

% Layout
axA=axes(f,'Position',[.10 .685 .245 .19]);
axB=axes(f,'Position',[.43 .685 .48 .19]);
axC=axes(f,'Position',[.10 .405 .245 .19]);
axD=axes(f,'Position',[.43 .405 .48 .19]);
axE=axes(f,'Position',[.10 .115 .245 .19]);
axF=axes(f,'Position',[.43 .115 .48 .19]);

for j=1:2
    ax=choose(j==1,axA,axC);
    imagesc(ax,xc,yc,log10(1+H{j}')); axis(ax,'xy'); axis(ax,'square');
    xlim(ax,xDensityLim); ylim(ax,yDensityLim); caxis(ax,[0 log10(1+top)]); colormap(ax,parula(256));
    xlabel(ax,'CBV \DeltaF/F (%)'); ylabel(ax,'GFP \DeltaF/F (%)');
    title(ax,sprintf('%s. %s',char(64+2*(j-1)+1),choose(j==1,'Before correction','After correction')));
    style(ax);
end

% Shared resampled display for traces.
plotFs=cfg.displayFs;
if contains(role,'Zoom'), plotFs=cfg.displayFsZoom; end
[tt,D,actualPlotFs]=SP_PreparePlotTrace(Dnative,Fs,plotFs,t(1));
fl=symmetricSpan([Dnative(:,1);Dnative(:,2);Dnative(:,4)],.08); xl=symmetricSpan(Dnative(:,3),.08);
for j=1:2
    ax=choose(j==1,axB,axD);
    yyaxis(ax,'left');
    hold(ax,'on');
    if j==2
        plot(ax,tt,D(:,1),'Color',cfg.colors.beforeLight,'LineStyle','-','LineWidth',.65);
    end
    plot(ax,tt,D(:,j),'Color',choose(j==1,cfg.colors.beforeLight,cfg.colors.after),'LineStyle','-','LineWidth',.85);
    ylim(ax,fl); ylabel(ax,'GFP \DeltaF/F (%)');
    yyaxis(ax,'right');
    plot(ax,tt,D(:,3),'Color',cfg.colors.cbv,'LineStyle','-','LineWidth',0.65);
    ylim(ax,xl); ylabel(ax,'CBV \DeltaF/F (%)');
    ax.YAxis(1).Color=[.15 .15 .15]; ax.YAxis(2).Color=cfg.colors.cbv;
    xlim(ax,xlim0); if j==1, set(ax,'XTickLabel',[]); else, xlabel(ax,'Time (min)'); end
    style(ax);
    annotationStrip(f,cfg,P,hemi,xlim0,[.43 .887-(j-1)*.28 .48 .028]);
    annotation(f,'textbox',[.43 .917-(j-1)*.28 .48 .022],'String', ...
        sprintf('%s. %s',char(64+2*(j-1)+2),choose(j==1,'Before correction','Before and after')),...
        'EdgeColor','none','HorizontalAlignment','center','FontSize',9,'FontWeight','bold','Margin',0);
end

% E: representative xcorr kept compact.
hold(axE,'on');
lagN=min(round(cfg.hemoLagSec*Fs),numel(x)-1);
xx=x-mean(x); R=nan(2*lagN+1,2);
for j=1:2
    v=choose(j==1,b,a); v=v-mean(v);
    assert(norm(v)>0&&norm(xx)>0,'Constant signal for xcorr');
    [r,l]=xcorr(v,xx,lagN,'coeff'); R(:,j)=r;
    plot(axE,l/Fs,R(:,j),'Color',choose(j==1,cfg.colors.beforeLight,cfg.colors.after),'LineStyle','-','LineWidth',1.1);
end
xline(axE,0,'-','Color',[.5 .5 .5],'HandleVisibility','off');
xlim(axE,[-cfg.hemoLagDisplaySec cfg.hemoLagDisplaySec]);
rShown=R(abs(l/Fs)<=cfg.hemoLagDisplaySec,:);
rLim=[min(rShown(:)) max(rShown(:))];
rPad=max(.01,.08*diff(rLim)); rLim=rLim+[-rPad rPad];
ylim(axE,rLim);
xlabel(axE,'Lag (s)'); ylabel(axE,'R'); title(axE,'E. Cross-correlation'); axis(axE,'square'); style(axE);

% F: actual saved correction, not a new fitted model.
corrTerm=correctionDisplay(idx); cleanedDifference=b-a;
plot(axF,tt,D(:,4),'Color',cfg.colors.correction,'LineStyle','-','LineWidth',.85);
xlim(axF,xlim0); ylim(axF,fl);
xlabel(axF,'Time (min)'); ylabel(axF,'\DeltaF/F (pp)');
title(axF,'F. Applied correction'); style(axF);
% One shared signal legend and one shared behavior legend in reserved space.
annotation(f,'textbox',[.07 .963 .87 .025],'String',['GFP hemodynamic correction | ' role],'EdgeColor','none','FontSize',12,'FontWeight','bold','HorizontalAlignment','center','Margin',0);
% Color scale placed between density panels and correlation panel, away from labels.
cbax=axes(f,'Position',[.12 .357 .20 .010],'Visible','off'); colormap(cbax,parula(256)); caxis(cbax,[0 log10(1+top)]);
cb=colorbar(cbax,'southoutside'); cb.Units='normalized'; cb.Position=[.12 .357 .20 .009]; cb.FontSize=7;
cb.Label.String='log_{10}(1 + count)'; cb.Label.FontSize=7;
drawKey(f,cfg,~isempty(P));
exportPage(f,out,name);
% Retain the original correlation alongside the cleaned figure correlation.
originalWindow=savedFull(idx,:); ROriginal=nan(size(R));
xOrig=originalWindow(:,3); xOrig=xOrig-mean(xOrig);
for j=1:2
 vOrig=originalWindow(:,j); vOrig=vOrig-mean(vOrig);
 if norm(vOrig)>0 && norm(xOrig)>0
   ROriginal(:,j)=xcorr(vOrig,xOrig,lagN,'coeff');
 end
end
T=table(l(:)/Fs,R(:,1),R(:,2),ROriginal(:,1),ROriginal(:,2),'VariableNames',{'LagSec','BeforeR','AfterR','OriginalBeforeR','OriginalAfterR'}); writetable(T,fullfile(out,[name '_XCorr.csv']));
save(fullfile(out,[name '_PlotData.mat']),'Fs','t','b','a','x','xe','ye','H','R','l','D','tt','xDensityLim','yDensityLim','corrTerm','densityIncluded','fl','rLim','originalWindow','ROriginal','cleanedDifference','nativeFs','plotFs','actualPlotFs','-v7.3');
end
function annotationStrip(f,cfg,P,hemi,lim,pos)
if isempty(P), return; end
ax=axes(f,'Position',pos); hold(ax,'on');
try
 M=P.sleep.logicals.Manual; A=[logical(M.awakeLogical(:)) logical(M.nremLogical(:)) logical(M.remLogical(:))];
 for k=1:size(A,1)
   x0=P.map((k-1)*cfg.sleepBinSec)/60; x1=P.map(k*cfg.sleepBinSec)/60;
   if x1<=lim(1)||x0>=lim(2)||sum(A(k,:))~=1, continue; end
   patch(ax,[x0 x1 x1 x0],[2.2 2.2 3.2 3.2],cfg.colors.sleep(find(A(k,:),1),:),'EdgeColor','none');
 end
catch
end
st=P.data.stimulations;
if strcmp(hemi,'LH'), ev={st.RPadSol,st.LPadSol,st.AudSol}; else, ev={st.LPadSol,st.RPadSol,st.AudSol}; end
for j=1:3
 for e=double(ev{j}(:))'
   x0=P.map(e)/60; x1=P.map(e+cfg.stimDurationSec)/60;
   if ~isfinite(e)||x1<=lim(1)||x0>=lim(2), continue; end
   patch(ax,[x0 x1 x1 x0],[0.05 0.05 2.05 2.05],cfg.colors.stim(j,:),'EdgeColor','none');
 end
end
xlim(ax,lim); ylim(ax,[0 3.3]); axis(ax,'off');
end
function collectDiagnostics(cfg,src,id,out,stem)
[folder,~,~]=fileparts(src); animal=extractBefore(stem,'_');
while true
 [parent,leaf]=fileparts(folder); if strcmpi(leaf,animal)||isempty(parent)||strcmp(parent,folder), break; end
 folder=parent;
end
if ~strcmpi(leaf,animal), folder=fileparts(src); end
ff=dir(fullfile(folder,'**',['*' id '*'])); dest=fullfile(out,'OriginalDiagnostics',stem);
for k=1:numel(ff)
 if ff(k).isdir, continue; end
 [~,nm,ext]=fileparts(ff(k).name); p=fullfile(ff(k).folder,ff(k).name);
 if ~ismember(lower(ext),{'.fig','.png','.pdf','.tif','.tiff','.jpg'})||~any(contains(lower(p),{'correction','exponential','bleach'})), continue; end
 if ~isfolder(dest), mkdir(dest); end
 copyfile(p,fullfile(dest,sprintf('Diagnostic_%03d_%s%s',k,nm,ext)));
end
end
function v=choose(test,a,b)
if test, v=a; else, v=b; end
end
function drawKey(f,cfg,hasAnnotations)
% Shared legends placed below bottom axis labels, not in plot space.
ax=axes(f,'Position',[.10 .045 .82 .023]); hold(ax,'on');
labels={'Before hemodynamic correction','After hemodynamic correction','CBV','Applied correction'};
colors=[cfg.colors.beforeLight;cfg.colors.after;cfg.colors.cbv;cfg.colors.correction];
positions=[0 .35 .69 .80];
for j=1:4
 x=positions(j); plot(ax,x+[0 .025],[.5 .5],'Color',colors(j,:),'LineWidth',1.6);
 text(ax,x+.030,.5,labels{j},'FontSize',7.5,'VerticalAlignment','middle');
end
xlim(ax,[0 1]); ylim(ax,[0 1]); axis(ax,'off');
if ~hasAnnotations, return; end
ax=axes(f,'Position',[.10 .014 .82 .023]); hold(ax,'on');
labels={'Awake','NREM','REM','Contra','Ipsi','Auditory'}; colors=[cfg.colors.sleep;cfg.colors.stim];
for j=1:6
 x=(j-1)/6; patch(ax,x+[0 .025 .025 0],[.25 .25 .75 .75],colors(j,:),'EdgeColor','none');
 text(ax,x+.032,.5,labels{j},'FontSize',8,'VerticalAlignment','middle');
end
xlim(ax,[0 1]); ylim(ax,[0 1]); axis(ax,'off');
end
