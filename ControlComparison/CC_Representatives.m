function CC_Representatives(cfg,contexts)
if nargin<2,contexts={'Stim','Sleep'};end
% Independent native raw clock; P and Z share the processed clock.
% Never apply processed state/stimulus times to native raw samples.
out=fullfile(cfg.outputRoot,'Phase3','Representatives');
if ~isfolder(out),mkdir(out);end
names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa-GCaMP7s','CAG-GFP'};
units={'\DeltaF/F (%)','Stored z-score','Raw fluorescence (a.u.)'};
selections=cell(0,9); issues=cell(0,4); stimAudit=cell(0,10);
for c=1:numel(contexts)
 ctx=contexts{c};
 for native=[false true]
  if native, selected=cfg.rawExamples; modes=3; else, selected=cfg.examples; modes=1:2; end
  selected=selected(strcmpi(selected(:,6),ctx),:);
  if isempty(selected),continue;end
  Q=cell(1,6);
  for a=1:size(selected,1)
   e=selected(a,:); id=char(e{2}); fid=char(e{3}); t0=60*e{4}; t1=t0+cfg.windowSec;
   try
    g=find(strcmp({cfg.cohorts.name},e{1}),1); assert(~isempty(g)&&ismember(id,cfg.cohorts(g).ids),'Unknown cohort/animal');
    h=validatestring(e{5},{'LH','RH','Both'});
    if g<=2, assert(strcmp(h,'Both'),'NE/ACh must use both simultaneous channels'); hs=1:2;
    else, assert(~strcmp(h,'Both'),'Choose a single LH or RH example'); hs=1+strcmp(h,'RH');end
    if g==4, allow=cfg.GFPSelection.(id);assert(strcmp(allow,'Both')||strcmp(allow,h),'Excluded GFP hemisphere');end
    folder=fullfile(cfg.cohorts(g).root,id,'CombinedImaging');
    R=CC_ReadRecording(fullfile(folder,[id '_' fid '_ProcData.mat']));
    assert(R.optoKnown&&~R.hasOpto&&R.stimKnown,'Excluded opto recording or unknown stimulus metadata');
    if native
     source=char(e{7}); if ~isfile(source),source=fullfile(folder,source);end
     assert(isfile(source),'Missing native FiberData file');
     F=load(source,'FiberData'); F=F.FiberData;
     Fs=double(F.params.DataFs);assert(isscalar(Fs)&&isfinite(Fs)&&Fs>0,'Invalid native sampling rate');
     X={F.RawData.Raw_LH,F.RawData.Raw_RH};
     if numel(hs)==2,assert(size(X{1},1)==size(X{2},1),'Native LH/RH sample counts differ');end
     ii=round(t0*Fs)+1:round(t1*Fs); assert(~isempty(ii)&&ii(1)>=1,'Invalid native window');
     t=(ii-1)/Fs-t0; t=t(:)/60;
     % Choose a common set of original sample indices for all included raw sides.
     rawY=cell(1,2);displayIx=[];
     for side=hs
      assert(size(X{side},1)>=ii(end)&&size(X{side},2)>=cfg.rawColumn,'Raw window/channel not available');
      rawY{side}=double(X{side}(ii,cfg.rawColumn));
      displayIx=union(displayIx,extremaIndices(rawY{side},cfg.rawMaxPoints));
     end
    else
     source=R.path; Fs=R.Fs; assert(t0>=0&&t1<=R.duration,'Processed window outside recording');
     if strcmp(ctx,'Stim'),assert(any(cellfun(@(x)any(x>=t0&x<t1),R.stim)),'No sensory stimulation in selected processed window');end
     if strcmp(ctx,'Sleep'),assert(~isempty(R.states),'No manual sleep scores');end
     ii=round(t0*Fs)+1:round(t1*Fs);t=((ii-1)/Fs-t0)'/60;
    end
    for side=hs
     switch g,case 1,sg=5-2*side;case 2,sg=6-2*side;otherwise,sg=g+2;end
     assert(isempty(Q{sg}),'Duplicate selected sensor for context/clock');
     v=struct('id',id,'fid',fid,'side',side,'start',t0,'stop',t1,'states',[],'stim',{{[],[],[]}},'t',{{[],[],[]}},'x',{{[],[],[]}});
     if native
      v.t{3}=t(displayIx);v.x{3}=rawY{side}(displayIx);v.x{3}=v.x{3}(:);
     else
      v.states=R.states;v.stim=R.stim; xx={R.P{side},R.Z{side}};
      for m=modes
       if numel(xx{m})<ii(end),issues(end+1,:)={ctx,'Processed',id,['Missing/short ' units{m}]};continue;end
       y=xx{m};if cfg.exampleLowpassHz>0
        [b,d]=butter(4,cfg.exampleLowpassHz/(Fs/2),'low');y=finiteFilter(y,b,d);
       end
       v.t{m}=t(:);v.x{m}=y(ii);v.x{m}=v.x{m}(:);
      end
     end
     if ~native && strcmp(ctx,'Stim')
      if side==1,order=[2 1 3];else,order=[1 2 3];end
      types={'Contra','Ipsi','Auditory'}; channels={'LPadSol','RPadSol','AudSol'};
      for kk=1:3
       onsets=R.stim{order(kk)}; onsets=onsets(isfinite(onsets)&onsets>=t0&onsets<t1);
       for jj=1:numel(onsets)
        stimAudit(end+1,:)={names{sg},id,fid,sideName(side),t0/60,t1/60,channels{order(kk)},types{kk},onsets(jj),(onsets(jj)-t0)/60};
       end
      end
     end
     Q{sg}=v;clock='Processed';if native,clock='Native TDT';end
     selections(end+1,:)={ctx,clock,names{sg},id,fid,sideName(side),t0/60,t1/60,source};
    end
   catch ME
    issues(end+1,:)={ctx,clockName(native),id,ME.message};warning('%s/%s: %s',ctx,id,ME.message);
   end
  end
  for m=modes
   if all(cellfun(@(v)isempty(v)||isempty(v.x{m}),Q)),continue;end
   renderPage(Q,names,units{m},m,ctx,cfg,out);
  end
 end
end
if numel(contexts)==1,stem=[contexts{1} '_'];else,stem='';end
writetable(cell2table(selections,'VariableNames',{'Context','Clock','Sensor','Animal','FileID','Hemisphere','StartMin','EndMin','Source'}),fullfile(out,[stem 'Selections.csv']));
writetable(cell2table(issues,'VariableNames',{'Context','Clock','Animal','Issue'}),fullfile(out,[stem 'Issues.csv']));
if any(strcmp(contexts,'Stim'))
 writetable(cell2table(stimAudit,'VariableNames',{'Sensor','Animal','FileID','Hemisphere','StartMin','EndMin','SourceChannel','StimType','OnsetSec','WindowOnsetMin'}),fullfile(out,'Stim_EventAudit.csv'));
end
if isempty(cfg.examples)&&isempty(cfg.rawExamples),fprintf('Select processed/raw representative windows in cfg first.\n');end
end
function renderPage(Q,names,unit,m,ctx,cfg,out)
f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.5 11]);
clock='Processed time';if m==3,clock='Native TDT time (not aligned to processed recordings)';end
annotation(f,'textbox',[.035 .95 .93 .037],'String',['Representative ' ctx ' recordings | ' clock],'EdgeColor','none','HorizontalAlignment','center','FontName','Arial','FontSize',12,'FontWeight','bold','Interpreter','none');
% Equal limits for each respective sensor-control pair, independently for each unit.
for p=1:3
 groups=2*p-1:2*p; bounds=[];
 for g=groups
  if ~isempty(Q{g}),x=Q{g}.x{m};bounds=[bounds;x(isfinite(x))];end
 end
 yl=limits(bounds);dy=diff(yl);if m<3
  if strcmp(ctx,'Stim'),yl(2)=yl(2)+max(.43,3*(cfg.plot.stimMarkerHeight+cfg.plot.stimMarkerGap)+.03+.03*1.7)*dy;else,yl(2)=yl(2)+.08*dy;end
 end
 for g=groups
  pos=[.88 8.95-(g-1)*1.47 7.12 1.12];
  ax=axes('Parent',f,'Units','inches','Position',pos,'FontName','Arial','FontSize',9,'Box','off','TickDir','out','LineWidth',.75);hold(ax,'on');
  xlim(ax,[0 cfg.windowSec/60]);ylim(ax,yl);xticks(ax,0:5:cfg.windowSec/60);ylabel(ax,unit,'FontSize',9);
  if g==6,xlabel(ax,'Time (min)');else,ax.XTickLabel=[];end
  v=Q{g};
  if isempty(v)||isempty(v.x{m})
   title(ax,names{g},'Color',cfg.plot.sensorColors(g,:));text(ax,.5,.5,'No selected data','Units','normalized','HorizontalAlignment','center');continue
  end
  plot(ax,v.t{m},v.x{m},'Color',cfg.plot.sensorColors(g,:),'LineStyle','-','LineWidth',.7);
  % Title identifies the colored trace and source, rather than an overlapping legend.
  title(ax,names{g},'Interpreter','none','FontSize',11,'Color',cfg.plot.sensorColors(g,:));
  if m<3,stateAndStim(ax,v,yl,dy,cfg,ctx);end
 end
end
if m<3
 L={'Awake','NREM','REM'};for s=1:3
  xx=.10+(s-1)*.17;annotation(f,'rectangle',[xx .055 .035 .009],'FaceColor',cfg.colors.states(s,:),'EdgeColor','none');
  annotation(f,'textbox',[xx+.037 .043 .12 .033],'String',L{s},'EdgeColor','none','FontSize',8,'VerticalAlignment','middle');
 end
 if strcmp(ctx,'Stim')
  labels={'Contra','Ipsi','Auditory'};
  annotation(f,'textbox',[.73 .012 .25 .033],'String',sprintf('Markers: %g s nominal duration',cfg.plot.stimMarkerSec),'EdgeColor','none','FontSize',7,'VerticalAlignment','middle');
  for k=1:3
   xx=.10+(k-1)*.22;
   annotation(f,'rectangle',[xx .024 .035 .009],'FaceColor',cfg.plot.representativeStimColors(k,:),'EdgeColor','none');
   annotation(f,'textbox',[xx+.037 .012 .17 .033],'String',labels{k},'EdgeColor','none','FontSize',8,'VerticalAlignment','middle');
  end
 end
else
 annotation(f,'textbox',[.05 .038 .90 .037],'String','Native raw intensity; no processed-clock sleep or stimulus annotations. Bilateral channels share native sample indices.','EdgeColor','none','FontSize',8,'HorizontalAlignment','center');
end
modes={'Percent','ZScore','Raw'};CC_Export(f,out,[ctx '_' modes{m}],cfg,false);
end
function y=finiteFilter(x,b,a)
y=x;d=diff([false;isfinite(x(:));false]);i=find(d==1);j=find(d==-1)-1;
for k=1:numel(i),ix=i(k):j(k);if numel(ix)>3*max(numel(a),numel(b)),y(ix)=filtfilt(b,a,x(ix));end;end
end
function ix=extremaIndices(y,n)
y=y(:);if numel(y)<=n,ix=(1:numel(y))';return;end
edges=round(linspace(1,numel(y)+1,floor(n/2)+1));ix=zeros(2*(numel(edges)-1),1);nUsed=0;
for k=1:numel(edges)-1
 r=edges(k):edges(k+1)-1;good=r(isfinite(y(r)));if isempty(good),keep=r(1);else,[~,a]=min(y(good));[~,b]=max(y(good));keep=sort(unique([good(a) good(b)]));end
 ix(nUsed+(1:numel(keep)))=keep;nUsed=nUsed+numel(keep);
end
ix=ix(1:nUsed);
end
function yl=limits(y)
if isempty(y),yl=[-1 1];return;end
lo=min(y);hi=max(y);d=hi-lo;if d==0,d=max(1,abs(lo)*.1);end;yl=[lo-.05*d hi+.05*d];
end
function stateAndStim(ax,v,yl,dy,cfg,ctx)
y1=yl(2);y0=y1-.03*diff(yl);
for s=1:3
 q=diff([false;v.states(:)==s;false]);a=find(q==1);b=find(q==-1)-1;
 for k=1:numel(a)
  lo=max(v.start,(a(k)-1)*cfg.binSec);hi=min(v.stop,b(k)*cfg.binSec);if hi<=lo,continue;end
  t=([lo hi hi lo]-v.start)/60;patch(ax,t,[y0 y0 y1 y1],cfg.colors.states(s,:),'EdgeColor','none','HandleVisibility','off');
 end
end
% Sleep pages show state only. For stimulation pages, classify relative to side.
if ~strcmp(ctx,'Stim'),return;end
% R.stim order: LPadSol, RPadSol, AudSol. side 1=LH; side 2=RH.
if v.side==1, order=[2 1 3];else,order=[1 2 3];end
for k=1:3
 t=v.stim{order(k)};t=t(isfinite(t));
 height=cfg.plot.stimMarkerHeight*dy;
 y=y0-k*(height+cfg.plot.stimMarkerGap*dy);
 for j=1:numel(t)
  lo=max(v.start,t(j));hi=min(v.stop,t(j)+cfg.plot.stimMarkerSec);
  if hi<=lo,continue;end
  x=([lo hi hi lo]-v.start)/60;
  patch(ax,x,[y y y+height y+height],cfg.plot.representativeStimColors(k,:), ...
   'EdgeColor','none','HandleVisibility','off');
 end
end
end
function n=sideName(h)
n={'LH','RH'};n=n{h};
end
function n=clockName(native)
n='Processed';if native,n='Native TDT';end
end
