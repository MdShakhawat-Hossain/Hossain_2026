function CC_MatchedPlots(A,B,L,Sens,V,names,conds,cfg,out)
% Population mean +/- animal SEM; all exported plots are descriptive.
M=cfg.matched;t=M.primary;cols=cfg.plot.sensorColors;folder=fullfile(out,'Figures');
for metric=1:2
 f=fig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
 if metric==1,tag='Percent';yl='PSD (%^2/Hz)';else,tag='ZScore';yl='PSD (z-score^2/Hz)';end
 lim=limits(A(:,:,metric,t));
 for k=1:2
  ax=nexttile(tl,k);curves(ax,A(k,:,metric,t),names,cols,1,M,yl,conds{k},lim);
  ax=nexttile(tl,k+2);curves(ax,A(k,:,3,t),names,cols,2,M,'Magnitude coherence',conds{k},[0 1]);
 end
 CC_Export(f,folder,['MatchedSpectral_' tag],cfg);
end
% Pairwise supplement: one page per representation, metric, and pair; two states.
for m=1:3
 fields={'PSD_Percent','PSD_ZScore','Coherence'};labels={'PSD (%^2/Hz)','PSD (z-score^2/Hz)','Magnitude coherence'};
 if m<3,typ=1;lim=limits(A(:,:,m,t));else,typ=2;lim=[0 1];end
 for p=1:3
  gs=2*p-1:2*p;f=fig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
  for k=1:2,ax=nexttile(tl,k);curves(ax,A(k,gs,m,t),names(gs),cols(gs,:),typ,M,labels{m},conds{k},lim);end
  CC_Export(f,fullfile(folder,'Pairwise'),sprintf('%s_Pair%d',fields{m},p),cfg);
 end
end
% Cross-correlation: combined and pairwise, same limits and lag convention.
for p=0:3
 gs=1:6;tag='Combined';if p>0,gs=2*p-1:2*p;tag=sprintf('Pair%d',p);end
 f=fig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
 for k=1:2,ax=nexttile(tl,k);curves(ax,A(k,gs,4,t),names(gs),cols(gs,:),3,M,'Correlation coefficient',conds{k},[-1 1]);end
 title(tl,'Cross-correlation: negative lag = fluorescence leads CBV');
 CC_Export(f,folder,['MatchedXCorr_' tag],cfg);
end
% Frequency-band plots: one page per metric; each column a condition.
for m=1:3
 met={'P','Z','C'};tag={'PSD_Percent','PSD_ZScore','Coherence'};yl={'log_{10} mean PSD (%^2/Hz)','log_{10} mean PSD (z-score^2/Hz)','Mean coherence'};
 Q=B(B.Setting==t&strcmp(B.Metric,met{m}),:);f=fig();tl=tiledlayout(f,size(M.bands,1),2,'TileSpacing','compact','Padding','compact');
 for b=1:size(M.bands,1),for k=1:2
  ax=nexttile(tl);hold(ax,'on');W=Q(Q.Band==b&strcmp(Q.Condition,conds{k}),:);
  for g=1:6
   x=W.Value(strcmp(W.Sensor,names{g}));x=x(isfinite(x));if m<3,x=log10(x(x>0));end
   dots(ax,g,x,cols(g,:));
  end
  axislabels(ax,names);ylabel(ax,yl{m});title(ax,sprintf('%s | %.2f-%.2f Hz',conds{k},M.bands(b,:)));if m==3,ylim(ax,[0 1]);end
 end,end
 CC_Export(f,folder,['MatchedSpectral_' tag{m} '_Statistics'],cfg);
end
% Positive and negative extrema independently; peak search within +/-5 s.
for p=1:2
 if p==1,fields={'MaximumR','MaximumLagSec','MinimumR','MinimumLagSec'};tag='Extrema';else,fields={'AbsolutePeakR','AbsolutePeakLagSec','ZeroLagR'};tag='AbsolutePeak';end
 f=fig();tl=tiledlayout(f,numel(fields),2,'TileSpacing','compact','Padding','compact');
 for b=1:numel(fields),for k=1:2
  ax=nexttile(tl);hold(ax,'on');W=L(strcmp(L.Condition,conds{k}),:);
  for g=1:6,x=W.(fields{b})(strcmp(W.Sensor,names{g}));dots(ax,g,x(isfinite(x)),cols(g,:));end
  axislabels(ax,names);title(ax,conds{k});ylabel(ax,fields{b},'Interpreter','none');
  if contains(fields{b},'Lag'),ylim(ax,[-M.peakLag M.peakLag]);else,ylim(ax,[-1 1]);end
 end,end
 CC_Export(f,folder,['MatchedXCorr_' tag '_Statistics'],cfg);
end
% Matched-count sensitivity; full-cohort minimum and fixed target separated.
for q=1:2
 f=fig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
 for k=1:2
  j=find([Sens.condition]==k&[Sens.kind]==q,1);
  ax=nexttile(tl,k);curves(ax,A(k,:,3,t),names,cols,2,M,'Magnitude coherence',[conds{k} ' | all windows'],[0 1]);
  ax=nexttile(tl,k+2);curves(ax,Sens(j).A,names,cols,2,M,'Magnitude coherence',sprintf('%s | %d windows/hemisphere',conds{k},Sens(j).target),[0 1]);
 end
 if q==1,tag='FullCohortMinimum';else,tag='FiveWindowSubset';end
 CC_Export(f,fullfile(folder,'Sensitivity'),['Coherence_' tag],cfg);
end
% Taper sensitivity pages: identical windows, each condition/metric.
for m=1:3
 for k=1:2
  f=fig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
  yl={'PSD (%^2/Hz)','PSD (z-score^2/Hz)','Magnitude coherence'};if m==3,typ=2;lim=[0 1];else,typ=1;lim=limits(A(k,:,m,:));end
  for v=1:size(M.tapers,1)
   ax=nexttile(tl);curves(ax,A(k,:,m,v),names,cols,typ,M,yl{m},sprintf('%s | TW=%g, K=%g',conds{k},M.tapers(v,:)),lim);
  end
  CC_Export(f,fullfile(folder,'Sensitivity'),sprintf('Tapers_Metric%d_Condition%d',m,k),cfg);
 end
end
% Behavioral QC uses unique recording windows per sensor and animal.
f=fig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
Q=V(V.Condition==1,:);Q=unique(Q(:,{'Animal','Sensor','FileID','StartSec','WhiskFraction','MovementFraction'}));
for m=1:2
 ax=nexttile(tl);hold(ax,'on');fields={'WhiskFraction','MovementFraction'};yl={'Whisking occupancy (%)','Movement occupancy (%)'};
 for g=1:6
  W=Q(Q.Sensor==string(names{g}),:);ids=unique(W.Animal);x=nan(numel(ids),1);
  for a=1:numel(ids),x(a)=100*mean(W.(fields{m})(W.Animal==ids(a)),'omitnan');end
  dots(ax,g,x(isfinite(x)),cols(g,:));
 end
 axislabels(ax,names);ylabel(ax,yl{m});title(ax,'Matched awake');if m==1,ylim(ax,[0 5]);else,ylim(ax,[0 1]);end
end
CC_Export(f,folder,'MatchedSpectral_BehaviorQC',cfg);
end
function f=fig()
f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.5 11]);
end
function curves(ax,Q,names,cols,typ,M,yl,ttl,lim)
hold(ax,'on');H=gobjects(0);L={};
for g=1:numel(Q)
 q=Q{g};if isempty(q)||q.n==0,continue;end
 x=q.grid;lo=q.mean-q.sem;hi=q.mean+q.sem;ok=isfinite(lo)&isfinite(hi);
 if typ==1,ok=ok&x>=M.fmin&lo>0;elseif typ==2,ok=ok&x>=M.fmin;end
 d=diff([false;ok(:);false]);a=find(d==1);b=find(d==-1)-1;
 for j=1:numel(a),ix=a(j):b(j);patch(ax,[x(ix);flipud(x(ix))],[lo(ix);flipud(hi(ix))],1-.14*(1-cols(g,:)),'EdgeColor','none','HandleVisibility','off');end
end
for g=1:numel(Q)
 q=Q{g};if isempty(q)||q.n==0,continue;end
 x=q.grid;y=q.mean;if typ<3,y(x<M.fmin)=NaN;end;if typ==1,y(y<=0)=NaN;end
 H(end+1)=plot(ax,x,y,'Color',cols(g,:),'LineWidth',1.5);L{end+1}=sprintf('%s (n=%d)',names{g},q.n);
end
if typ<3,set(ax,'XScale','log');xlim(ax,[M.fmin 1]);xlabel(ax,'Frequency (Hz)');else,xlim(ax,[-M.maxLag M.maxLag]);xlabel(ax,'Lag (s)');end
if typ==1,set(ax,'YScale','log');end
if ~isempty(lim),ylim(ax,lim);end
ylabel(ax,yl);title(ax,ttl);set(ax,'FontSize',8);axis(ax,'square');
if ~isempty(H),legend(ax,H,L,'Location','southoutside','FontSize',6,'Box','off');else,text(ax,.5,.5,'No eligible animals','Units','normalized','HorizontalAlignment','center');end
end
function lim=limits(Q)
v=[];for j=1:numel(Q),q=Q{j};if isempty(q),continue;end;x=[q.mean;q.mean-q.sem;q.mean+q.sem];v=[v;x(isfinite(x)&x>0)];end %#ok<AGROW>
lim=[];if ~isempty(v),lim=10.^[floor(log10(min(v))) ceil(log10(max(v)))];if lim(1)==lim(2),lim=lim.*[.1 10];end,end
end
function dots(ax,g,x,col)
if isempty(x),return;end
bar(ax,g,mean(x),.65,'FaceColor',col,'EdgeColor','none');if numel(x)>1,errorbar(ax,g,mean(x),std(x)/sqrt(numel(x)),'k','LineStyle','none');end
if numel(x)==1,j=0;else,j=linspace(-.12,.12,numel(x))';end
scatter(ax,g+j,x,12,'k','filled');
end
function axislabels(ax,names)
xlim(ax,[.4 6.6]);xticks(ax,1:6);xticklabels(ax,names);xtickangle(ax,45);set(ax,'FontSize',7);
end
