function CC_Behavior(cfg,replot)
% Reuse original BoutBL mean feature vectors. Calculate missing conditions using
% the original manuscript function, not an independent feature implementation.
if nargin<2,replot=false;end
out=fullfile(cfg.outputRoot,'Phase3','Behavior');if ~isfolder(out),mkdir(out);end
names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa','GFP'};
keys={'Rest','Whisk','Movement','StimContra','NREM','REM'};
labels={'Rest','Whisk','Movement','Stim','NREM','REM'};
tags={'P_ACh','P_NE'};
if replot
 T=readtable(fullfile(out,'EventMeans.csv'),'TextType','string');
else
 rows=cell(0,9);issues=cell(0,5);
 for g=1:numel(cfg.cohorts)
  C=cfg.cohorts(g);[saved,sources]=loadFeatures(cfg,C);
  for a=1:numel(C.ids)
   id=C.ids{a};fprintf('Behavioral features: %s\n',id);
   folder=fullfile(C.root,id,'CombinedImaging');hs=1:2;
   if g==4
    switch cfg.GFPSelection.(id),case 'LH',hs=1;case 'RH',hs=2;case 'Both',otherwise,error('Unknown GFP selection');end
   end
   F=struct();source='';if isfield(saved,id),F=saved.(id);source=sources.(id);end
   valid=false(6,2);for k=1:6,for h=hs,valid(k,h)=compatible(F,keys{k},tags{h},g,cfg);end,end
   missing=any(~valid(:,hs),2);G=struct();freshSource='';
   if any(missing)&&cfg.calculateMissingBehavior
    try
     [G,freshSource]=calculateMissing(cfg,C,id,missing,g,out);
    catch ME
     issues(end+1,:)={C.name,id,'All','Both',['Missing-feature calculation failed: ' ME.message]};warning('%s: %s',id,ME.message);
    end
   end
   recordOK=containers.Map('KeyType','char','ValueType','logical');
   for k=1:6
    for h=hs
     sg=g+2;if g==1,sg=5-2*h;elseif g==2,sg=6-2*h;end
     A=F;src=source;if ~valid(k,h),A=G;src=freshSource;end
     [ok,v,meta]=compatible(A,keys{k},tags{h},g,cfg);
     if ~ok
      issues(end+1,:)={C.name,id,keys{k},sideName(h),'Missing or incompatible feature/window/row metadata'};continue
     end
     for j=1:numel(v)
      if ~isfinite(v(j)),continue;end
      fid=char(meta(j).fileID);
      if ~isKey(recordOK,fid)
       recordOK(fid)=eligibleFile(folder,id,fid);
       if ~recordOK(fid),issues(end+1,:)={C.name,id,'All','Both',['Excluded or unavailable recording: ' fid]};end
      end
      if ~recordOK(fid),continue;end
      sd=double(meta(j).std);z=NaN;if isfinite(sd)&&sd>0,z=v(j)/sd;end
      rows(end+1,:)={id,names{sg},h,keys{k},fid,j,v(j),z,src}; %#ok<AGROW>
     end
    end
   end
  end
 end
 T=cell2table(rows,'VariableNames',{'Animal','Sensor','Hemisphere','Condition','FileID','FeatureRow','Percent','ZScore','Source'});
 writetable(T,fullfile(out,'EventMeans.csv'));
 writetable(cell2table(issues,'VariableNames',{'Group','Animal','Condition','Hemisphere','Issue'}),fullfile(out,'Issues.csv'));
end
assert(height(T)>0,'No compatible behavioral features. Inspect Phase3/Behavior/Issues.csv and cfg.featureFiles.');
% Animal aggregation: average events within each retained hemisphere, then
% average the retained hemispheres with equal weight within each animal.
A=cell(0,6);B=cell(2,6,6);stats=cell(0,10);
for im=1:2
 modes={'Percent','ZScore'};mode=modes{im};
 for k=1:6
  for g=1:6
   Q=T(strcmp(T.Sensor,names{g})&strcmp(T.Condition,keys{k}),:);ids=unique(string(Q.Animal));v=[];used=strings(0,1);
   for a=1:numel(ids)
    U=Q(strcmp(string(Q.Animal),ids(a)),:);hs=unique(U.Hemisphere);hv=nan(size(hs));
    for j=1:numel(hs),x=U.(mode);x=x(U.Hemisphere==hs(j));hv(j)=mean(x(isfinite(x)));end
    x=hv(isfinite(hv));if isempty(x),continue;end
    val=mean(x);v(end+1,1)=val;used(end+1,1)=ids(a);A(end+1,:)={char(ids(a)),names{g},keys{k},mode,val,nnz(isfinite(U.(mode)))}; %#ok<AGROW>
   end
   se=NaN;if numel(v)>1,se=std(v,0)/sqrt(numel(v));end
   B{im,k,g}=struct('values',v,'ids',used,'mean',mean(v),'sem',se);
  end
  for g=1:2:5
   a=B{im,k,g}.values;b=B{im,k,g+1}.values;pv=NaN;
   if numel(a)>=2&&numel(b)>=2,[~,pv]=ttest2(a,b,'Vartype','unequal');end
   stats(end+1,:)={mode,keys{k},names{g},names{g+1},'Between groups',numel(a),numel(b),mean(a)-mean(b),pv,NaN};
  end
 end
 % Original paired within-animal tests vs Rest; BH separately per sensor.
 for g=1:6
  r=B{im,1,g};for k=2:6
   z=B{im,k,g};[~,ia,ib]=intersect(z.ids,r.ids);n=numel(ia);pv=NaN;d=z.values(ia)-r.values(ib);
   if n>=2,[~,pv]=ttest(d);end
   stats(end+1,:)={mode,keys{k},names{g},'Rest','Paired vs rest',n,n,mean(d),pv,NaN};
  end
 end
end
AT=cell2table(A,'VariableNames',{'Animal','Sensor','Condition','Mode','Mean','NEvents'});
ST=cell2table(stats,'VariableNames',{'Mode','Condition','Sensor','Comparison','Family','N1','N2','MeanDifference','P','Q'});
for mode={'Percent','ZScore'}
 ix=find(strcmp(ST.Mode,mode{1})&strcmp(ST.Family,'Between groups')&isfinite(ST.P));ST.Q(ix)=bh(ST.P(ix));
 for g=1:6
  ix=find(strcmp(ST.Mode,mode{1})&strcmp(ST.Family,'Paired vs rest')&strcmp(ST.Sensor,names{g})&isfinite(ST.P));ST.Q(ix)=bh(ST.P(ix));
 end
end
writetable(AT,fullfile(out,'AnimalMeans.csv'));writetable(ST,fullfile(out,'GroupStats.csv'));
for im=1:2
 modes={'Percent','ZScore'};mode=modes{im};plotWide(B,ST,im,mode,keys,labels,names,cfg,out);
end
save(fullfile(out,'BehaviorSummary.mat'),'B','ST','names','keys','-v7.3');
end

function [ok,v,meta]=compatible(F,key,tag,g,cfg)
ok=false;v=[];meta=[];
try
 c=F.cfg;N=F.(key).BoutBL;
 % The provided original code makes BoutBL an alias of SingleBaseline.
 % Require the saved settings and row-level baseline metadata before reuse.
 if ~isfield(F.(key),'SingleBaseline')||~isequaln(N.GFP.(tag).mean,F.(key).SingleBaseline.GFP.(tag).mean),return;end
 v=double(N.GFP.(tag).mean(:));meta=N.baselineMeta.(['GFP_' tag]);
 if isempty(v)||numel(v)~=numel(meta)||~all(isfield(meta,{'fileID','std'})),return;end
 if ~c.computeSingleBaseline||c.Fs~=30,return;end
 if any(strcmp(key,{'NREM','REM'}))
  if ~c.computeSleepMeanSubtract||~isequal(c.sleepBoutBaselineRel,[-30 -20]),return;end
  q=c.sleepWin.(key).GFP.(tag);if q.lenSec~=15,return;end
  start=isfield(q,'startOffsetSec')&&~isempty(q.startOffsetSec);
  wantStart=strcmp(key,'REM')&&remStartsEarly(g,tag,cfg);
  if wantStart,if ~start||q.startOffsetSec~=5,return;end
  else,if start||~isfield(q,'endOffsetSec')||q.endOffsetSec~=5,return;end;end
 else
  switch key,case 'Rest',et='rest';w=[-7 -3];case 'Whisk',et='whisk';w=[0 5];case 'Movement',et='movement';w=[0 5];otherwise,et='stim';w=[0 3];if ~c.stimContraOnly,return;end;end
  if ~c.computeEventMeanSubtract||~isequal(c.eventMeanSubtractRelWin,[-3 0])||~isequal(c.featWin.(et).GFP.(tag),w)||c.eventPreSec~=15||c.eventWinSec~=30,return;end
  if any(strcmp(et,{'whisk','movement'})),if ~c.filterByDuration||~isequal(c.durationWin.(et),[2 5]),return;end;end
 end
 ok=true;
catch
 ok=false;
end
end
function [F,path]=calculateMissing(cfg,C,id,missing,g,out)
F=struct();path=fullfile(out,[C.name '_' id '_MissingFeatures.mat']);
% Cache new calculations outside the original data folders. Reuse if compatible.
if isfile(path)
 q=load(path,'F','signature');if isfield(q,'signature')&&isequaln(q.signature,struct('missing',missing,'REMPolicy',cfg.behaviorREMPolicy)),F=q.F;return;end
end
assert(exist('AnalyzeEventFeatures_GRABNE_SingleBaseline','file')==2,'Put original AnalyzeEventFeatures_GRABNE_SingleBaseline.m on MATLAB path.');
c=struct();c.saveToDisk=false;c.doRest=missing(1);c.doWhisk=missing(2);c.doMovement=missing(3);c.doStim=missing(4);c.doNREM=missing(5)||missing(6);c.doREM=missing(6);c.doOptoStimSubset=false;c.includeAuditoryStim=false;c.stimContraOnly=true;c.combineGFP=false;
for tag={'P_NE','P_ACh'}
 t=tag{1};c.featWin.rest.GFP.(t)=[-7 -3];c.featWin.whisk.GFP.(t)=[0 5];c.featWin.movement.GFP.(t)=[0 5];c.featWin.stim.GFP.(t)=[0 3];
 if g>=3
  if remStartsEarly(g,t,cfg),c.sleepWin.REM.GFP.(t)=struct('lenSec',15,'startOffsetSec',5,'endOffsetSec',5);
  else,c.sleepWin.REM.GFP.(t)=struct('lenSec',15,'startOffsetSec',[],'endOffsetSec',5);end
 end
end
old=pwd;restore=onCleanup(@()cd(old)); %#ok<NASGU>
R=AnalyzeEventFeatures_GRABNE_SingleBaseline(id,C.root,struct(),c);F=R.(id).EventFeatures;
signature=struct('missing',missing,'REMPolicy',cfg.behaviorREMPolicy);save(path,'F','signature','-v7.3');
end
function [F,S]=loadFeatures(cfg,C)
F=struct();S=struct();candidates={fullfile(C.root,'AnalysisResults.mat'),fullfile(C.root,'CaMKIIa_Analysis','features_full.mat')};
for a=1:numel(C.ids),candidates{end+1}=fullfile(C.root,C.ids{a},'CombinedImaging','AnalysisResults.mat');end
if isfield(cfg.featureFiles,C.name)&&~isempty(cfg.featureFiles.(C.name)),candidates=[{cfg.featureFiles.(C.name)},candidates];end
for j=1:numel(candidates)
 path=candidates{j};if ~isfile(path),continue;end
 try
  w=whos('-file',path);vars=intersect({w.name},{'AnalysisResults','BlockResults','Results','FeatureResults'});if isempty(vars),continue;end;q=load(path,vars{:});
  for v=vars
   X=q.(v{1});if ~isstruct(X),continue;end
   ids=intersect(fieldnames(X),C.ids);for a=1:numel(ids)
    id=ids{a};Y=X.(id);if isfield(Y,'EventFeatures'),Y=Y.EventFeatures;end
    if ~isstruct(Y)||~isfield(Y,'cfg'),continue;end
    if ~isfield(F,id),F.(id)=Y;S.(id)=path;end
   end
  end
 catch ME,warning('Cannot read %s: %s',path,ME.message);end
 if all(isfield(F,C.ids)),break;end
end
end
function ok=eligibleFile(folder,id,fid)
% Only metadata needed to enforce the existing no-opto-recording selection.
ok=false;path=fullfile(folder,[id '_' fid '_ProcData.mat']);if ~isfile(path),return;end
try,q=load(path,'ProcData');s=q.ProcData.data.stimulations;ok=isfield(s,'OptoStim')&&isempty(s.OptoStim)&&all(isfield(s,{'LPadSol','RPadSol','AudSol'}));catch,ok=false;end
end
function q=bh(p)
q=nan(size(p));if isempty(p),return;end
[pv,o]=sort(p(:));n=numel(pv);q(o)=min(1,flipud(cummin(flipud(pv*n./(1:n)'))));
end
function tf=remStartsEarly(g,tag,cfg)
policy=validatestring(cfg.behaviorREMPolicy,{'legacy','late','early'});
if g<=2||strcmp(policy,'legacy'),tf=strcmp(tag,'P_ACh');else,tf=strcmp(policy,'early');end
end
function n=sideName(h)
n={'LH','RH'};n=n{h};
end
function plotWide(B,ST,im,mode,keys,labels,names,cfg,out)
f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.5 11]);
annotation(f,'textbox',[.03 .95 .94 .037],'String',['Behavioral mean responses | ' mode],'FontName','Arial','FontSize',14,'FontWeight','bold','HorizontalAlignment','center','EdgeColor','none');
pos=[.79 5.6 7.25 3.85];ax=axes('Parent',f,'Units','inches','Position',pos,'FontName','Arial','FontSize',10,'Box','off','TickDir','out','LineWidth',.9);hold(ax,'on');
centers=(0:5)*9.1;offsets=[-3 -2 -.5 .5 2 3];bw=.77;cols=cfg.plot.sensorColors;hh=gobjects(1,6);bounds=0;tops=nan(6,6);
for k=1:6
 for g=1:6
  x=centers(k)+offsets(g);r=B{im,k,g};mu=r.mean;se=r.sem;v=r.values;
  if isfinite(mu)
   h=patch(ax,x+bw/2*[-1 1 1 -1],[0 0 mu mu],cols(g,:),'EdgeColor','none');
   if isfinite(se),errorbar(ax,x,mu,se,'k','LineStyle','none','CapSize',4,'LineWidth',.8,'HandleVisibility','off');end
   jitter=linspace(-.24,.24,numel(v))';if numel(v)==1,jitter=0;end
   scatter(ax,x+jitter,v,11,'k','filled','HandleVisibility','off');
   b=[v(:);mu;mu-se;mu+se];b=b(isfinite(b));bounds=[bounds;b];tops(k,g)=max(b); %#ok<AGROW>
  else
   h=patch(ax,nan(1,4),nan(1,4),cols(g,:),'EdgeColor','none');
  end
  if k==1,hh(g)=h;else,h.HandleVisibility='off';end
 end
end
lo=min(bounds);hi=max(bounds);span=hi-lo;if span==0,span=1;end
% Only real FDR-corrected between-group results receive adjacent pair brackets.
ymax=hi;
for k=1:6
 for g=1:2:5
  r=ST(strcmp(ST.Mode,mode)&strcmp(ST.Condition,keys{k})&strcmp(ST.Sensor,names{g})&strcmp(ST.Family,'Between groups'),:);
  if isempty(r)||~isfinite(r.Q(1))||r.Q(1)>=.05,continue;end
  x=centers(k)+offsets(g:g+1);y=max(tops(k,g:g+1))+.045*span;d=.015*span;
  plot(ax,[x(1) x(1) x(2) x(2)],[y-d y y y-d],'-k','LineWidth',.7,'HandleVisibility','off');
  stars='*';if r.Q(1)<.001,stars='***';elseif r.Q(1)<.01,stars='**';end
  text(ax,mean(x),y+.008*span,stars,'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',9,'HandleVisibility','off');ymax=max(ymax,y+.08*span);
 end
end
ylim(ax,[lo-.07*span ymax+.08*span]);xlim(ax,[centers(1)-4.2 centers(end)+4.2]);xticks(ax,centers);
% Exact behavior colors from the original Fig_EventFeatures_Bars_Stim_Normalized.
evCols=[0 64 64;0 166 81;127.5 127.5 127.5;255 0 204;0 174 239;254 139 0]/255;
coloredLabels=cell(size(labels));
for k=1:numel(labels)
 coloredLabels{k}=sprintf('\\color[rgb]{%.6f,%.6f,%.6f}%s',evCols(k,:),labels{k});
end
ax.TickLabelInterpreter='tex';xticklabels(ax,coloredLabels);xlabel(ax,'');
if im==1,ylabel(ax,'\DeltaF/F (%)');else,ylabel(ax,'Daily baseline z-score');end
lg=legend(ax,hh,names,'Location','northoutside','NumColumns',3,'Box','off','FontSize',9,'Interpreter','none','AutoUpdate','off');lg.ItemTokenSize=[11 8];lg.Units='inches';drawnow;lp=lg.Position;lp(1)=pos(1)+(pos(3)-lp(3))/2;lp(2)=9.55;lg.Position=lp;ax.Position=pos;
annotation(f,'textbox',[.08 .397 .84 .055],'String',{'Mean +/- SEM; each black point = one animal.','Brackets: between sensor and control, Welch t-test, BH-FDR q < 0.05.'},'EdgeColor','none','FontSize',8,'HorizontalAlignment','center');
CC_Export(f,out,['Behavior_' mode],cfg,false);
end
