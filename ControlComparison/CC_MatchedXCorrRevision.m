function CC_MatchedXCorrRevision(cfg)
% Replot existing window-level xcorr; no source recordings or PSD recalculation.
root=fullfile(cfg.outputRoot,'Phase4','Matched60s');
file=fullfile(root,'MatchedWindowCheckpoint.mat');
assert(isfile(file),'MatchedWindowCheckpoint.mat missing. Run matched with checkpoint-enabled code first.');
D=load(file,'V','XC','checkpointSignature'); M=cfg.matched;
assert(isequaln(D.checkpointSignature.matched,M),'Matched settings changed since checkpoint.');
V=D.V; XC=D.XC; Fs=30; lag=(-round(M.maxLag*Fs):round(M.maxLag*Fs))'/Fs;
assert(height(V)==numel(XC),'Checkpoint row mismatch.');
valid=V.UsedXC & ~cellfun('isempty',XC);
for r=find(valid(:))',valid(r)=numel(XC{r})==numel(lag)&&all(isfinite(XC{r}(:)));end
assert(any(valid),'No valid cross-correlation windows.');
V=V(valid,:);XC=XC(valid); X=cellfun(@(x)x(:),XC,'UniformOutput',false); X=cat(2,X{:});
names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa','GFP'}; conds={'Matched awake','NREM'}; cols=cfg.plot.sensorColors;
out=fullfile(root,'XCorr_Revised'); if ~isfolder(out),mkdir(out);end
% Each pooled event is one hemisphere-window, matching the event trace convention.
% Animal version averages windows per hemisphere, then hemispheres per animal.
Q=cell(2,6,2); rows=cell(0,13); arows=cell(0,12); counts=cell(0,6);
for k=1:2,for g=1:6
 r=find(V.Condition==k & V.Group==g); if isempty(r),continue;end
 Y=X(:,r); ids=unique(V.Animal(r)); Z=nan(numel(lag),numel(ids));
 for a=1:numel(ids)
  rr=r(V.Animal(r)==ids(a)); hs=unique(V.Hemisphere(rr)); H=nan(numel(lag),numel(hs));
  for h=1:numel(hs),H(:,h)=mean(X(:,rr(V.Hemisphere(rr)==hs(h))),2);end
  Z(:,a)=mean(H,2); e=extrema(Z(:,a),lag,M.peakLag);
  arows(end+1,:)=[{char(ids(a)),names{g},conds{k},numel(rr),numel(hs)},num2cell(e)];
 end
 for j=1:numel(r)
  a=r(j);e=extrema(X(:,a),lag,M.peakLag);
  rows(end+1,:)=[{char(V.Animal(a)),names{g},conds{k},char(V.FileID(a)),V.Hemisphere(a),V.StartSec(a)},num2cell(e)];
 end
 Q{k,g,1}=summarycurve(Z,lag,false);Q{k,g,2}=summarycurve(Y,lag,true);
 counts(end+1,:)={names{g},conds{k},numel(ids),numel(r),height(unique(V(r,{'Animal','FileID','StartSec'}))),sum(V.Hemisphere(r)==1)};
end,end
fields={'MaximumR','MaximumLagSec','MinimumR','MinimumLagSec','AbsolutePeakR','AbsolutePeakLagSec','ZeroLagR'};
E=cell2table(rows,'VariableNames',[{'Animal','Sensor','Condition','FileID','Hemisphere','StartSec'},fields]);
A=cell2table(arows,'VariableNames',[{'Animal','Sensor','Condition','NWindows','NHemispheres'},fields]);
C=cell2table(counts,'VariableNames',{'Sensor','Condition','NAnimals','NHemisphereWindows','NUniqueRecordingWindows','NLHWindows'});
writetable(E,fullfile(out,'EventXCorrPeaks.csv'));writetable(A,fullfile(out,'AnimalXCorrPeaks.csv'));writetable(C,fullfile(out,'XCorrCounts.csv'));
save(fullfile(out,'XCorrPlotInputs.mat'),'Q','E','A','C','lag','M','names','conds','-v7.3');
% Common limits across both weighting schemes and both states; no clipping.
bound=0;for j=1:numel(Q),q=Q{j};if isempty(q),continue;end; z=[q.mu;q.lo;q.hi];z=z(isfinite(z));if ~isempty(z),bound=max(bound,max(abs(z)));end,end
bound=max(.1,ceil(1.05*bound/.05)*.05); lim=[-bound bound];
T={A,E}; tags={'Animal','PooledEvent'};
for m=1:2
 folder=fullfile(out,tags{m});
 f=makefig();tl=tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
 for p=1:3,for k=1:2
  ax=nexttile(tl);gs=2*p-1:2*p;drawcurves(ax,Q(k,gs,m),names(gs),cols(gs,:),lim,M,conds{k});
 end,end
 if m==1,subtitleText='Animal mean +/- SEM';else,subtitleText='Pooled hemisphere-window mean and pointwise 95% CI';end
 title(tl,{subtitleText,'Negative lag = fluorescence leads CBV'},'FontSize',10);
 CC_Export(f,folder,['MatchedXCorr_' tags{m} '_Pairwise'],cfg);
 f=makefig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
 for k=1:2,ax=nexttile(tl);drawcurves(ax,Q(k,:,m),names,cols,lim,M,conds{k});end
 title(tl,{subtitleText,'Negative lag = fluorescence leads CBV'},'FontSize',10);
 CC_Export(f,folder,['MatchedXCorr_' tags{m} '_Combined'],cfg);
 % Maximum/minimum computed independently per animal curve or window curve.
 W=T{m}; f=makefig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
 v=[W.MaximumR;W.MinimumR]; b=max(.1,ceil(1.05*max(abs(v))/.05)*.05);
 for metric=1:2,for k=1:2
  ax=nexttile(tl);hold(ax,'on'); field={'MaximumR','MinimumR'}; yl={'Maximum R','Minimum R'};
  for g=1:6
   x=W.(field{metric})(strcmp(W.Sensor,names{g}) & strcmp(W.Condition,conds{k}));x=x(isfinite(x));
   if isempty(x),continue;end
   mu=mean(x); se=std(x)/sqrt(numel(x)); if m==2&&numel(x)>1,se=se*tinv(.975,numel(x)-1);end
   bar(ax,g,mu,.65,'FaceColor',cols(g,:),'EdgeColor','none','ShowBaseLine','off');
   if numel(x)>1,errorbar(ax,g,mu,se,'k','LineStyle','none','CapSize',5);end
   % Deterministic spread; all points retained, no random selection.
   jitter=.18*sin((1:numel(x))'*2.399963229728653);
   scatter(ax,g+jitter,x,6+6*(m==1),'k','filled');
  end
  xlim(ax,[.4 6.6]);xticks(ax,1:6);xticklabels(ax,names);xtickangle(ax,40);ylim(ax,[-b b]);ylabel(ax,yl{metric});title(ax,conds{k});set(ax,'FontSize',8,'Box','off');axis(ax,'square');
 end,end
 title(tl,{subtitleText,sprintf('Extrema within +/- %g s',M.peakLag)},'FontSize',10);
 CC_Export(f,folder,['MatchedXCorr_' tags{m} '_Extrema'],cfg);
end
fprintf('Revised xcorr figures and tables: %s\n',out);
end
function e=extrema(x,lag,peak)
i=find(abs(lag)<=peak);[mx,a]=max(x(i));[mn,b]=min(x(i));[~,c]=max(abs(x(i)));e=[mx lag(i(a)) mn lag(i(b)) x(i(c)) lag(i(c)) x(lag==0)];
end
function q=summarycurve(X,lag,event)
n=size(X,2);mu=mean(X,2);se=nan(size(mu));if n>1,se=std(X,0,2)/sqrt(n);if event,se=se*tinv(.975,n-1);end,end
q=struct('lag',lag,'mu',mu,'lo',mu-se,'hi',mu+se,'n',n);
end
function f=makefig()
f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.5 11]);
end
function drawcurves(ax,Q,names,cols,lim,M,ttl)
hold(ax,'on');h=gobjects(0);labels={};
for g=1:numel(Q)
 q=Q{g};if isempty(q),continue;end
 if all(isfinite(q.lo)),patch(ax,[q.lag;flipud(q.lag)],[q.lo;flipud(q.hi)],1-.18*(1-cols(g,:)),'EdgeColor','none','HandleVisibility','off');end
end
for g=1:numel(Q)
 q=Q{g};if isempty(q),continue;end
 h(end+1)=plot(ax,q.lag,q.mu,'Color',cols(g,:),'LineWidth',1.5);labels{end+1}=sprintf('%s (n=%d)',names{g},q.n);
end
xlim(ax,[-M.maxLag M.maxLag]);ylim(ax,lim);xlabel(ax,'Lag (s)');ylabel(ax,'Correlation coefficient');title(ax,ttl);axis(ax,'square');set(ax,'FontSize',8,'Box','off');
if ~isempty(h),legend(ax,h,labels,'Location','southoutside','FontSize',7,'Box','off');end
end
