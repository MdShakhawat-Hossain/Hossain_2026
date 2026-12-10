function Results = Analyze_LCOpto_PupilControl(cfg)
% Pupil positive-control analysis, MATLAB R2021b+. Mouse is the replicate.
% Trial-level traces are descriptive; no inference treats trials as independent mice.
if ~isfolder(cfg.outputDir),mkdir(cfg.outputDir);end
[A,source] = loadStage1(cfg.inputMAT);
if isempty(fieldnames(A)),error('No Stage 1 animals found: check cfg.inputMAT and saved trial matrices.');end
ids=fieldnames(A);
expected=[cfg.controlIDs cfg.experimentalIDs];
unknown=setdiff(ids,expected);
if ~isempty(unknown),error('Unexpected mouse IDs: %s. Update cohort list explicitly.',strjoin(unknown,', '));end
% One row per eligible stimulation event; no exclusions based on pupil response.
eventRows={}; traceRows={}; qcRows={};
for i=1:numel(ids)
 id=ids{i};a=A.(id);
 if ismember(id,cfg.controlIDs),group='Control';else,group='Experimental';end
 if ~isfield(a,'time')||~isfield(a,'state')||~isfield(a,'traces')||~isfield(a,'eventKeys')
  warning('%s missing time/state/traces/eventKeys',id);continue;end
 t=double(a.time(:)');state=cellstr(string(a.state(:)));n=numel(state);nt=numel(t);
 if numel(a.eventKeys)~=n,error('%s eventKeys/state mismatch',id);end
 P=readSignal(a,'Pupil',n,nt);W=readSignal(a,'WhiskOccupancy',n,nt);S=readSignal(a,'WhiskSpeed',n,nt);
 base=t>=cfg.baseline(1)&t<cfg.baseline(2);
 resp=t>=cfg.pupilWindow(1)&t<=cfg.pupilWindow(2);
 if ~any(base)||~any(resp),error('%s time axis does not cover configured windows',id);end
 goodB=sum(isfinite(P(:,base)),2)>=ceil(cfg.minFiniteFraction*nnz(base));
 goodR=sum(isfinite(P(:,resp)),2)>=ceil(cfg.minFiniteFraction*nnz(resp));
 pupilGood=goodB&goodR;
 pBase=mean(P(:,base),2,'omitnan');pResp=mean(P(:,resp),2,'omitnan');
 pDelta=pResp-pBase;
 wGood=sum(isfinite(W(:,base)),2)>=ceil(cfg.minWhiskFraction*nnz(base));
 wOcc=mean(W(:,base),2,'omitnan');wSpeed=mean(S(:,base),2,'omitnan');
 for k=1:n
  st=state{k};
  if strcmpi(st,'Awake')
   if ~wGood(k),bclass='Awake_WhiskUnavailable';
   elseif wOcc(k)<=cfg.quietOccupancyMax,bclass='QuietAwake';
   elseif wOcc(k)>=cfg.activeOccupancyMin,bclass='ActiveAwake';
   else,bclass='Awake_Intermediate';end
  elseif strcmpi(st,'NREM'),bclass='NREM';
  elseif strcmpi(st,'REM'),bclass='REM';
  else,bclass='OtherState';end
  key=string(sprintf('%s|%.6f',char(string(a.eventKeys(k).fileID)),double(a.eventKeys(k).onset))); % explicit file ID and onset
  eventRows(end+1,:)={id,group,string(st),string(bclass),key, ...
   double(pupilGood(k)),double(goodB(k)),double(goodR(k)), ...
   pBase(k),pResp(k),pDelta(k),wOcc(k),wSpeed(k),double(wGood(k))}; %#ok<AGROW>
 end
 % Mouse-wise pupil trace (baseline-subtracted) for each classification.
 categories={'Awake','QuietAwake','ActiveAwake','NREM','REM'};
 for j=1:numel(categories)
  cat=categories{j};
  if strcmp(cat,'Awake'),mask=strcmp(state,'Awake')&pupilGood;
  else
   cls=string(eventRows(end-n+1:end,4));mask=strcmp(cellstr(cls),cat)&pupilGood;
  end
  [mu,lower,upper]=traceCI(P(mask,:)-pBase(mask),nt);
  for q=1:nt
   traceRows(end+1,:)={id,group,cat,t(q),nnz(mask),mu(q),lower(q),upper(q)}; %#ok<AGROW>
  end
 end
 qcRows(end+1,:)={id,group,n,nnz(pupilGood),nnz(strcmp(state,'Awake')), ...
   nnz(strcmp(state,'NREM')),nnz(strcmp(state,'REM'))}; %#ok<AGROW>
end
Events=makeTable(eventRows,{'Mouse','Group','State','Behavior','EventKey', ...
 'PupilValid','BaselineValid','ResponseValid','BaselinePupil','ResponsePupil', ...
 'PupilDelta','BaselineWhiskOccupancy','BaselineWhiskSpeed','WhiskValid'}, ...
 [6 7 8 9 10 11 12 13 14]);
Traces=makeTable(traceRows,{'Mouse','Group','Behavior','Time','NEvents','Mean','CI95Lower','CI95Upper'},[4 5 6 7 8]);
QC=makeTable(qcRows,{'Mouse','Group','NAll','NPupilValid','NAwakeEvents','NNREMEvents','NREvents'},[3 4 5 6 7]);
% NB no inference from event-level CIs; mouse means feed group testing.
mouseRows={};categories={'Awake','QuietAwake','ActiveAwake','NREM','REM'};
for i=1:numel(ids)
 id=ids{i};r=strcmp(Events.Mouse,id)&Events.PupilValid==1;
 grp=char(Events.Group(find(strcmp(Events.Mouse,id),1,'first')));
 for j=1:numel(categories)
  cat=categories{j};
  if strcmp(cat,'Awake'),mask=r&strcmp(Events.State,'Awake');
  else,mask=r&strcmp(Events.Behavior,cat);end
  x=Events.PupilDelta(mask);n=numel(x);m=NaN;h=NaN;
  if n>0,m=mean(x);h=halfCI(x);end
  mouseRows(end+1,:)={id,grp,cat,n,m,h}; %#ok<AGROW>
 end
end
Mice=makeTable(mouseRows,{'Mouse','Group','Behavior','NEvents','MeanPupilDelta','EventCI95HalfWidth'},[4 5 6]);
groups={'Experimental','Control'};statRows={};
for j=1:numel(categories)
 cat=categories{j};
 for g=1:2
  grp=groups{g};sel=strcmp(Mice.Behavior,cat)&strcmp(Mice.Group,grp)&Mice.NEvents>=cfg.minEvents;
  x=Mice.MeanPupilDelta(sel);x=x(isfinite(x));
  p=NaN;if numel(x)>=3&&std(x)>eps,[~,p]=ttest(x,0);end
  statRows(end+1,:)={cat,grp,'WithinGroup_vsZero',numel(x),meanOrNan(x),halfCI(x),p}; %#ok<AGROW>
 end
 x=Mice.MeanPupilDelta(strcmp(Mice.Behavior,cat)&strcmp(Mice.Group,'Experimental')&Mice.NEvents>=cfg.minEvents);
 y=Mice.MeanPupilDelta(strcmp(Mice.Behavior,cat)&strcmp(Mice.Group,'Control')&Mice.NEvents>=cfg.minEvents);
 x=x(isfinite(x));y=y(isfinite(y));
 p=NaN;if numel(x)>=2&&numel(y)>=2&&std([x;y])>eps,[~,p]=ttest2(x,y,'Vartype','unequal');end
 statRows(end+1,:)={cat,'Experimental-Control','BetweenGroup_Welch',numel(x)+numel(y),meanOrNan(x)-meanOrNan(y),NaN,p}; %#ok<AGROW>
end
% Paired comparisons between behavioral states, within each mouse.
pairedRows={};contrasts={'Awake','NREM';'QuietAwake','ActiveAwake';'QuietAwake','NREM';'ActiveAwake','NREM'};
for g=1:numel(groups)
 grp=groups{g};for j=1:size(contrasts,1)
 a=contrasts{j,1};b=contrasts{j,2};
 aa=Mice(strcmp(Mice.Group,grp)&strcmp(Mice.Behavior,a),:);
 bb=Mice(strcmp(Mice.Group,grp)&strcmp(Mice.Behavior,b),:);
 [common,ia,ib]=intersect(aa.Mouse,bb.Mouse,'stable');
 ok=aa.NEvents(ia)>=cfg.minEvents&bb.NEvents(ib)>=cfg.minEvents;
 d=bb.MeanPupilDelta(ib(ok))-aa.MeanPupilDelta(ia(ok));d=d(isfinite(d));
 p=NaN;if numel(d)>=3&&std(d)>eps,[~,p]=ttest(d,0);end
 pairedRows(end+1,:)={grp,[b '_minus_' a],numel(d),meanOrNan(d),halfCI(d),p}; %#ok<AGROW>
 end
end
Stats=makeTable(statRows,{'Behavior','Group','Contrast','NMiceTotal','Effect','CI95HalfWidth','PValue'},[4 5 6 7]);
Paired=makeTable(pairedRows,{'Group','Contrast','NMice','MeanPairedDifference','CI95HalfWidth','PValue'},[3 4 5 6]);
writetable(source,fullfile(cfg.outputDir,'SourceAudit.csv'));
writetable(QC,fullfile(cfg.outputDir,'Pupil_SourceQC.csv'));
writetable(Events,fullfile(cfg.outputDir,'Pupil_EventAudit.csv'));
writetable(Mice,fullfile(cfg.outputDir,'Pupil_MouseResponses.csv'));
writetable(Stats,fullfile(cfg.outputDir,'Pupil_GroupStatistics.csv'));
writetable(Paired,fullfile(cfg.outputDir,'Pupil_PairedStateStatistics.csv'));
writetable(Traces,fullfile(cfg.outputDir,'Pupil_MouseTraces.csv'));
if cfg.makeFigures
 plotPupilTraces(Traces,cfg);
 plotMouseScatter(Mice,cfg);
end
Results=struct('Events',Events,'Mice',Mice,'Stats',Stats,'Paired',Paired, ...
 'QC',QC,'Traces',Traces,'SourceAudit',source,'settings',cfg);
save(fullfile(cfg.outputDir,'Pupil_PositiveControl_Results.mat'),'Results','-v7.3');
fprintf('Pupil analysis complete: %s\n',cfg.outputDir);
end

function [A,T]=loadStage1(paths)
A=struct();rows={};
for i=1:numel(paths)
 f=char(paths{i});
 if ~isfile(f),rows(end+1,:)={f,'Missing',0};continue;end %#ok<AGROW>
 v=load(f,'Results');
 if ~isfield(v,'Results')||~isfield(v.Results,'animals'),rows(end+1,:)={f,'Invalid',0};continue;end %#ok<AGROW>
 ids=fieldnames(v.Results.animals);added=0;
 for j=1:numel(ids)
  id=ids{j};if isfield(A,id),error('Duplicate mouse %s across Stage 1 inputs',id);end
  a=v.Results.animals.(id);if ~isfield(a,'traces'),continue;end
  A.(id)=a;added=added+1;
 end
 rows(end+1,:)={f,'Loaded',added}; %#ok<AGROW>
end
T=makeTable(rows,{'File','LoadStatus','AnimalsLoaded'},3);
end
function X=readSignal(a,name,n,nt)
X=nan(n,nt);
if ~isfield(a.traces,name),return;end
v=double(a.traces.(name));
if isequal(size(v),[n nt]),X=v;
elseif isequal(size(v),[nt n]),X=v';
else,warning('Wrong %s dimensions [%d,%d] vs [%d,%d]',name,size(v,1),size(v,2),n,nt);end
end
function T=makeTable(rows,names,numeric)
if isempty(rows),T=table();return;end
v=cell(1,numel(names));
for j=1:numel(names)
 if ismember(j,numeric),v{j}=cell2mat(rows(:,j));
 else,v{j}=string(rows(:,j));end
end
T=table(v{:},'VariableNames',names);
end
function x=meanOrNan(v)
if isempty(v),x=NaN;else,x=mean(v,'omitnan');end
end
function h=halfCI(v)
v=v(isfinite(v));n=numel(v);h=NaN;
if n>=2,h=tinv(.975,n-1)*std(v)/sqrt(n);end
end
function [mu,lo,hi]=traceCI(X,nt)
mu=nan(1,nt);lo=mu;hi=mu;
if isempty(X),return;end
n=sum(isfinite(X),1);mu=mean(X,1,'omitnan');sd=std(X,0,1,'omitnan');
h=tinv(.975,max(n-1,1)).*sd./sqrt(max(n,1));h(n<2)=NaN;
lo=mu-h;hi=mu+h;
end
function plotPupilTraces(T,cfg)
% Unweighted averages of per-mouse traces: no pseudoreplication.
categories={'Awake','QuietAwake','ActiveAwake','NREM'};groups={'Experimental','Control'};
f=figure('Visible','off','Color','w','Position',[100 100 1080 840]);
tl=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
for j=1:4
 ax=nexttile(tl);hold(ax,'on');
 for g=1:2
  r=strcmp(T.Behavior,categories{j})&strcmp(T.Group,groups{g})&T.NEvents>=cfg.minEvents;
  tt=unique(T.Time(r));if isempty(tt),continue;end
  m=unique(T.Mouse(r));X=nan(numel(m),numel(tt));
  for k=1:numel(m)
   z=T(strcmp(T.Mouse,m(k))&strcmp(T.Behavior,categories{j})&T.NEvents>=cfg.minEvents,:);
   [~,ix]=ismember(z.Time,tt);X(k,ix)=z.Mean;
  end
  [mu,lo,hi]=traceCI(X,numel(tt));
  color=[.13 .36 .65];if g==2,color=[.45 .45 .45];end
  good=isfinite(lo)&isfinite(hi);
  if nnz(good)>2,fill(ax,[tt(good);flipud(tt(good))],[lo(good)';flipud(hi(good)')],color, ...
      'FaceAlpha',.16,'EdgeColor','none','HandleVisibility','off');end
  plot(ax,tt,mu,'Color',color,'LineWidth',1.6,'DisplayName',sprintf('%s (n=%d mice)',groups{g},size(X,1)));
 end
 xline(ax,0,'k:','HandleVisibility','off');yline(ax,0,'k:','HandleVisibility','off');
 title(ax,categories{j},'Interpreter','none');xlabel(ax,'Time from LED (s)');
 ylabel(ax,'Pupil change from baseline');axis(ax,'square');box(ax,'off');
 if j==1,legend(ax,'Location','best','Box','off');end
end
sgtitle(tl,'LC stimulation: pupil response, equal mouse weighting');
exportgraphics(f,fullfile(cfg.outputDir,'Pupil_MouseWeightedTraces.pdf'),'ContentType','vector');
savefig(f,fullfile(cfg.outputDir,'Pupil_MouseWeightedTraces.fig'));close(f);
end
function plotMouseScatter(M,cfg)
cat={'Awake','QuietAwake','ActiveAwake','NREM'};groups={'Experimental','Control'};
f=figure('Visible','off','Color','w','Position',[100 100 1080 840]);tl=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
for j=1:4
 ax=nexttile(tl);hold(ax,'on');
 for k=1:2
  ix=strcmp(M.Behavior,cat{j})&strcmp(M.Group,groups{k})&M.NEvents>=cfg.minEvents;
  v=M.MeanPupilDelta(ix);n=numel(v);c=[.13 .36 .65];if k==2,c=[.45 .45 .45];end
  if n==0,continue;end
  scatter(ax,k+linspace(-.09,.09,n)',v,32,c,'filled');
  h=halfCI(v);if isfinite(h),errorbar(ax,k,mean(v),h,'k','LineWidth',1.5);
  else,plot(ax,k,mean(v),'kd','MarkerFaceColor','k');end
 end
 xlim(ax,[.5 2.5]);xticks(ax,1:2);xticklabels(ax,groups);
 title(ax,cat{j},'Interpreter','none');ylabel(ax,'Mean pupil change (mouse)');
 yline(ax,0,'k:');axis(ax,'square');box(ax,'off');
end
sgtitle(tl,'Each point is one mouse; bars show group mean and mouse-level 95% CI');
exportgraphics(f,fullfile(cfg.outputDir,'Pupil_MouseLevelSummary.pdf'),'ContentType','vector');
savefig(f,fullfile(cfg.outputDir,'Pupil_MouseLevelSummary.fig'));close(f);
end
