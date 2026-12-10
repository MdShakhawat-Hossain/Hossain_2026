function CC_FinalMatchedPlots(A,Sens,V,names,conds,cfg,out)
% Animal-normalized spectral shape; coherence remains magnitude coherence.
M=cfg.matched;t=M.primary;cols=cfg.plot.sensorColors;folder=fullfile(out,'Figures');
Q=A(:,:,1,t); N=Q; rows=cell(0,7);
for k=1:3,for g=1:6
 q=Q{k,g};if isempty(q),continue;end
 f=q.grid(:); x=q.X; upper=min(1,max(f));
 % Interpolate band endpoints; do not extrapolate beyond measured FFT grid.
 for a=1:size(x,2)
  ff=[M.fmin;f(f>M.fmin&f<upper);upper]; yy=interp1(f,x(:,a),ff,'linear');
  area=trapz(ff,yy);
  if ~isfinite(area)||area<=0,x(:,a)=NaN;continue;end
  x(:,a)=x(:,a)/area;
  for b=1:size(M.bands,1)
   lo=M.bands(b,1);hi=min(M.bands(b,2),upper); fb=[lo;f(f>lo&f<hi);hi];
   frac=trapz(fb,interp1(f,x(:,a),fb,'linear'));
   rows(end+1,:)={q.ids{a},names{g},conds{k},b,lo,hi,frac};
  end
 end
 q.X=x;valid=any(isfinite(x),1);q.X=x(:,valid);q.ids=q.ids(valid);q.n=sum(valid);
 n=sum(isfinite(q.X),2);q.mean=mean(q.X,2,'omitnan');q.sem=std(q.X,0,2,'omitnan')./sqrt(n);q.sem(n<2)=NaN;N{k,g}=q;
end,end
writetable(cell2table(rows,'VariableNames',{'Animal','Sensor','Condition','Band','LowHz','HighHz','PowerFraction'}),fullfile(out,'AnimalRelativePower.csv'));
save(fullfile(out,'NormalizedPSD.mat'),'N','M','names','conds','-v7.3');
C=A(:,:,3,t); sets={Q,N,C}; yl={'PSD (a.u.)','Normalized PSD (Hz^{-1})','Magnitude coherence'};
f=fig();tl=tiledlayout(f,3,3,'TileSpacing','compact','Padding','compact');
for m=1:3
 lim=limits(sets{m},M,m<3);
 for k=1:3
  ax=nexttile(tl);curves(ax,sets{m}(k,:),names,cols,M,yl{m},conds{k},lim,m<3);
 end
end
CC_Export(f,folder,'MatchedSpectral_Combined',cfg);
% Final supplementary page: absolute PSD and magnitude coherence, awake/NREM.
f=fig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
for m=[1 3]
 lim=limits(sets{m}(1:2,:),M,m==1);
 for k=1:2,ax=nexttile(tl);curves(ax,sets{m}(k,:),names,cols,M,yl{m},conds{k},lim,m==1);end
end
CC_Export(f,folder,'MatchedSpectral_Awake_NREM',cfg);
CC_CoherenceTargets(A,Sens,names,conds,cfg,out);
% Behavioral occupancy QC retained separately. Unique windows within animal/sensor.
f=fig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
W=V(V.Condition==1 & V.UsedP,:);W=unique(W(:,{'Animal','Sensor','FileID','StartSec','WhiskFraction','MovementFraction'}));
fields={'WhiskFraction','MovementFraction'};yl={'Whisking occupancy (%)','Movement occupancy (%)'};
for m=1:2
 ax=nexttile(tl);hold(ax,'on');
 for g=1:6
  U=W(W.Sensor==string(names{g}),:); ids=unique(U.Animal);x=nan(numel(ids),1);
  for a=1:numel(ids),x(a)=100*mean(U.(fields{m})(U.Animal==ids(a)),'omitnan');end
  if isempty(x),continue;end
  bar(ax,g,mean(x),.65,'FaceColor',cols(g,:),'EdgeColor','none');if numel(x)>1,errorbar(ax,g,mean(x),std(x)/sqrt(numel(x)),'k','LineStyle','none');end
  scatter(ax,g+linspace(-.12,.12,numel(x))',x,12,'k','filled');
 end
 xlim(ax,[.4 6.6]);xticks(ax,1:6);xticklabels(ax,names);xtickangle(ax,40);ylabel(ax,yl{m});title(ax,'Matched awake');if m==1,ylim(ax,[0 5]);else,ylim(ax,[0 1]);end
end
CC_Export(f,folder,'MatchedSpectral_BehaviorQC',cfg);
% Internal coherence sensitivity, including all-window comparator.
for kind=1:2
 f=fig();tl=tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');
 for k=1:3
  ax=nexttile(tl,k);curves(ax,C(k,:),names,cols,M,'Magnitude coherence',[conds{k} ' | all'],[0 1],false);
  j=find([Sens.condition]==k & [Sens.kind]==kind,1);
  ax=nexttile(tl,k+3);curves(ax,Sens(j).A,names,cols,M,'Magnitude coherence',sprintf('%s | %d windows',conds{k},Sens(j).target),[0 1],false);
 end
 CC_Export(f,fullfile(folder,'Sensitivity'),sprintf('Coherence_MatchedCount%d',kind),cfg);
end
% Internal taper sensitivity, identical windows at each setting.
for m=[1 3]
 f=fig();tl=tiledlayout(f,size(M.tapers,1),3,'TileSpacing','compact','Padding','compact');
 lim=limits(A(:,:,m,:),M,m==1);if m==1,y='PSD (a.u.)';else,y='Magnitude coherence';end
 for v=1:size(M.tapers,1),for k=1:3
  ax=nexttile(tl);curves(ax,A(k,:,m,v),names,cols,M,y,sprintf('%s | [%g %g]',conds{k},M.tapers(v,:)),lim,m==1);
 end,end
 CC_Export(f,fullfile(folder,'Sensitivity'),sprintf('TaperSensitivity_Metric%d',m),cfg);
end
end
function f=fig()
f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.5 11]);
end
function lim=limits(Q,M,islog)
v=[];
for j=1:numel(Q)
 q=Q{j};if isempty(q),continue;end
 ix=q.grid>=M.fmin&q.grid<=1;x=[q.mean(ix);q.mean(ix)-q.sem(ix);q.mean(ix)+q.sem(ix)];v=[v;x(isfinite(x)&x>0)]; %#ok<AGROW>
end
if isempty(v),if islog,lim=[.001 1];else,lim=[0 1];end;return;end
if islog,lim=10.^[floor(log10(min(v))) ceil(log10(max(v)))];if lim(1)==lim(2),lim=lim.*[.1 10];end
else,lim=[0 min(1,max(.2,ceil(1.05*max(v)/.1)*.1))];end
end
function curves(ax,Q,names,cols,M,yl,ttl,lim,islog)
hold(ax,'on');h=gobjects(0);labels={};
for g=1:numel(Q)
 q=Q{g};if isempty(q)||q.n==0,continue;end
 x=q.grid(:);lo=q.mean-q.sem;hi=q.mean+q.sem;
 ok=isfinite(lo)&isfinite(hi)&x>=M.fmin&x<=1;
 if islog,ok=ok&lo>0;else,lo=max(0,lo);hi=min(1,hi);end
 d=diff([false;ok(:);false]);aa=find(d==1);bb=find(d==-1)-1;
 for j=1:numel(aa),i=aa(j):bb(j);patch(ax,[x(i);flipud(x(i))],[lo(i);flipud(hi(i))],1-.17*(1-cols(g,:)),'EdgeColor','none','HandleVisibility','off');end
end
for g=1:numel(Q)
 q=Q{g};if isempty(q)||q.n==0,continue;end
 x=q.grid(:);y=q.mean;y(x<M.fmin|x>1)=NaN;if islog,y(y<=0)=NaN;end
 h(end+1)=plot(ax,x,y,'Color',cols(g,:),'LineWidth',1.3);labels{end+1}=sprintf('%s (n=%d)',names{g},q.n);
end
set(ax,'XScale','log','FontSize',7,'Box','off');if islog,set(ax,'YScale','log');end
xlim(ax,[M.fmin 1]);ylim(ax,lim);xlabel(ax,'Frequency (Hz)');ylabel(ax,yl);title(ax,ttl,'FontSize',8);axis(ax,'square');
if ~isempty(h),legend(ax,h,labels,'Location','southoutside','NumColumns',2,'FontSize',5.5,'Box','off');else,text(ax,.5,.5,'No eligible animals','Units','normalized','HorizontalAlignment','center');end
end
