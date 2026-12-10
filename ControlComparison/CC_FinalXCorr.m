function CC_FinalXCorr(cfg,narrow)
if nargin<2,narrow=false;end
% Replot existing window-level xcorr; no source recordings or PSD recalculation.
root=fullfile(cfg.outputRoot,'Phase4','Matched60s_Final');
file=fullfile(root,'MatchedWindowCheckpoint.mat');
assert(isfile(file),'MatchedWindowCheckpoint.mat missing. Run matched with checkpoint-enabled code first.');
D=load(file,'V','XC','checkpointSignature'); M=cfg.matched;
assert(isequaln(D.checkpointSignature.matched,M),'Matched settings changed since checkpoint.');
assert(cfg.plot.xcorrSearchSec>M.peakLag && cfg.plot.xcorrSearchSec<M.maxLag,'Invalid primary lag search');
if ~narrow,M.peakLag=cfg.plot.xcorrSearchSec;end
% Independent absolute-peak search (seconds); regular extrema unchanged.
M.absolutePeakLag=3;
assert(M.absolutePeakLag>0 && M.absolutePeakLag<=M.maxLag,'Invalid absolute peak search');
assert(cfg.plot.xcorrZoomSec>0 && cfg.plot.xcorrZoomSec<=M.maxLag,'Invalid display zoom');
V=D.V; XC=D.XC; Fs=30; lag=(-round(M.maxLag*Fs):round(M.maxLag*Fs))'/Fs;
assert(height(V)==numel(XC),'Checkpoint row mismatch.');
valid=V.UsedXC & ~cellfun('isempty',XC);
for r=find(valid(:))',valid(r)=numel(XC{r})==numel(lag)&&all(isfinite(XC{r}(:)));end
assert(any(valid),'No valid cross-correlation windows.');
V=V(valid,:);XC=XC(valid); X=cellfun(@(x)x(:),XC,'UniformOutput',false); X=cat(2,X{:});
names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa','GFP'}; conds={'Matched awake','NREM','REM'}; cols=cfg.plot.sensorColors;
out=fullfile(root,'XCorr_Manuscript');if narrow,out=fullfile(out,'NarrowSearch');end; if ~isfolder(out),mkdir(out);end
% Each pooled event is one hemisphere-window, matching the event trace convention.
% Animal version averages windows per hemisphere, then hemispheres per animal.
Q=cell(3,6,2); rows=cell(0,13); arows=cell(0,12); counts=cell(0,6);
for k=1:3,for g=1:6
 r=find(V.Condition==k & V.Group==g); if isempty(r),continue;end
 Y=X(:,r); ids=unique(V.Animal(r)); Z=nan(numel(lag),numel(ids));
 for a=1:numel(ids)
  rr=r(V.Animal(r)==ids(a)); hs=unique(V.Hemisphere(rr)); H=nan(numel(lag),numel(hs));
  for h=1:numel(hs),H(:,h)=mean(X(:,rr(V.Hemisphere(rr)==hs(h))),2);end
  Z(:,a)=mean(H,2); e=extrema(Z(:,a),lag,M.peakLag,M.absolutePeakLag);
  arows(end+1,:)=[{char(ids(a)),names{g},conds{k},numel(rr),numel(hs)},num2cell(e)];
 end
 for j=1:numel(r)
  a=r(j);e=extrema(X(:,a),lag,M.peakLag,M.absolutePeakLag);
  rows(end+1,:)=[{char(V.Animal(a)),names{g},conds{k},char(V.FileID(a)),V.Hemisphere(a),V.StartSec(a)},num2cell(e)];
 end
 Q{k,g,1}=summarycurve(Z,lag,false);Q{k,g,2}=summarycurve(Y,lag,true);
 counts(end+1,:)={names{g},conds{k},numel(ids),numel(r),height(unique(V(r,{'Animal','FileID','StartSec'}))),sum(V.Hemisphere(r)==1)};
end,end
fields={'MaximumR','MaximumLagSec','MinimumR','MinimumLagSec','AbsolutePeakR','AbsolutePeakLagSec','ZeroLagR'};
E=cell2table(rows,'VariableNames',[{'Animal','Sensor','Condition','FileID','Hemisphere','StartSec'},fields]);
A=cell2table(arows,'VariableNames',[{'Animal','Sensor','Condition','NWindows','NHemispheres'},fields]);
C=cell2table(counts,'VariableNames',{'Sensor','Condition','NAnimals','NHemisphereWindows','NUniqueRecordingWindows','NLHWindows'});
E.MaximumAtBoundary=abs(E.MaximumLagSec)>=M.peakLag-1e-9; E.MinimumAtBoundary=abs(E.MinimumLagSec)>=M.peakLag-1e-9;
A.MaximumAtBoundary=abs(A.MaximumLagSec)>=M.peakLag-1e-9; A.MinimumAtBoundary=abs(A.MinimumLagSec)>=M.peakLag-1e-9;
R=cell(0,15); tags={'Animal','PooledEvent'};
for m=1:2,for k=1:3,for g=1:6
 q=Q{k,g,m};if isempty(q),continue;end; e=extrema(q.mu,lag,M.peakLag,M.absolutePeakLag);
 R(end+1,:)=[{tags{m},names{g},conds{k},q.n},num2cell(e(1:4)),{abs(e(2))>=M.peakLag-1e-9,abs(e(4))>=M.peakLag-1e-9}, {e(7),e(5),abs(e(5)),e(6),abs(e(6))>=M.absolutePeakLag-1e-9}];
end,end,end
Pop=cell2table(R,'VariableNames',{'Weighting','Sensor','Condition','N','MaximumR','MaximumLagSec','MinimumR','MinimumLagSec','MaximumAtBoundary','MinimumAtBoundary','ZeroLagR','AbsolutePeakR','AbsolutePeakMagnitude','AbsolutePeakLagSec','AbsolutePeakAtBoundary'});
Pop.AbsolutePeakResolvedLagSec=Pop.AbsolutePeakLagSec;Pop.AbsolutePeakResolvedLagSec(Pop.AbsolutePeakAtBoundary)=NaN;
Pop.SearchSec=repmat(M.peakLag,height(Pop),1);
Pop.AbsolutePeakSearchSec=repmat(M.absolutePeakLag,height(Pop),1);
writetable(Pop,fullfile(out,'PopulationCurveExtrema.csv'));
% Boundary hits are unresolved lags; retain raw extrema separately.
E.MaximumResolvedLagSec=E.MaximumLagSec;E.MaximumResolvedLagSec(E.MaximumAtBoundary)=NaN;
E.MinimumResolvedLagSec=E.MinimumLagSec;E.MinimumResolvedLagSec(E.MinimumAtBoundary)=NaN;
A.MaximumResolvedLagSec=A.MaximumLagSec;A.MaximumResolvedLagSec(A.MaximumAtBoundary)=NaN;
A.MinimumResolvedLagSec=A.MinimumLagSec;A.MinimumResolvedLagSec(A.MinimumAtBoundary)=NaN;
E.AbsolutePeakMagnitude=abs(E.AbsolutePeakR);A.AbsolutePeakMagnitude=abs(A.AbsolutePeakR);
E.AbsolutePeakAtBoundary=abs(E.AbsolutePeakLagSec)>=M.absolutePeakLag-1e-9;
A.AbsolutePeakAtBoundary=abs(A.AbsolutePeakLagSec)>=M.absolutePeakLag-1e-9;
E.AbsolutePeakResolvedLagSec=E.AbsolutePeakLagSec;E.AbsolutePeakResolvedLagSec(E.AbsolutePeakAtBoundary)=NaN;
A.AbsolutePeakResolvedLagSec=A.AbsolutePeakLagSec;A.AbsolutePeakResolvedLagSec(A.AbsolutePeakAtBoundary)=NaN;
B=cell(0,10);for mm=1:2,if mm==1,U=A;else,U=E;end;for kk=1:3,for gg=1:6
 ix=strcmp(U.Sensor,names{gg})&strcmp(U.Condition,conds{kk}); n=sum(ix);if n==0,continue;end
 B(end+1,:)={tags{mm},names{gg},conds{kk},M.peakLag,n,sum(U.MaximumAtBoundary(ix)),sum(U.MinimumAtBoundary(ix)),sum(U.MaximumAtBoundary(ix)|U.MinimumAtBoundary(ix)),sum(U.AbsolutePeakAtBoundary(ix)),M.absolutePeakLag};
end,end,end
writetable(cell2table(B,'VariableNames',{'Weighting','Sensor','Condition','SearchSec','N','MaximumBoundaryN','MinimumBoundaryN','EitherBoundaryN','AbsolutePeakBoundaryN','AbsolutePeakSearchSec'}),fullfile(out,'LagBoundaryCounts.csv'));
E.SearchSec=repmat(M.peakLag,height(E),1);A.SearchSec=repmat(M.peakLag,height(A),1);
E.AbsolutePeakSearchSec=repmat(M.absolutePeakLag,height(E),1);A.AbsolutePeakSearchSec=repmat(M.absolutePeakLag,height(A),1);
writetable(E,fullfile(out,'EventXCorrPeaks.csv'));writetable(A,fullfile(out,'AnimalXCorrPeaks.csv'));writetable(C,fullfile(out,'XCorrCounts.csv'));
save(fullfile(out,'XCorrPlotInputs.mat'),'Q','E','A','C','lag','M','names','conds','-v7.3');
% Common limits across both weighting schemes and all states; no clipping.
bound=0;for j=1:numel(Q),q=Q{j};if isempty(q),continue;end; z=[q.mu;q.lo;q.hi];z=z(isfinite(z));if ~isempty(z),bound=max(bound,max(abs(z)));end,end
bound=max(.1,ceil(1.05*bound/.05)*.05); lim=[-bound bound];
T={A,E}; tags={'Animal','PooledEvent'};
for m=1:2
 folder=fullfile(out,tags{m});
 if ~narrow
 f=makefig();tl=tiledlayout(f,3,3,'TileSpacing','compact','Padding','compact');
 for p=1:3,for k=1:3
  ax=nexttile(tl);gs=2*p-1:2*p;drawcurves(ax,Q(k,gs,m),names(gs),cols(gs,:),lim,M,conds{k});
 end,end
 if m==1,subtitleText='Animal mean +/- SEM';else,subtitleText='Pooled hemisphere-window mean and pointwise 95% CI';end
 title(tl,{subtitleText,'Negative lag = fluorescence leads CBV'},'FontSize',10);
 CC_Export(f,folder,['MatchedXCorr_' tags{m} '_Pairwise'],cfg);
 f=makefig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
 for zoomIdx=1:2,for k=1:2
  ax=nexttile(tl); Pm=M; if zoomIdx==2,Pm.maxLag=cfg.plot.xcorrZoomSec;end
  drawcurves(ax,Q(k,:,m),names,cols,lim,Pm,conds{k});
 end,end
 title(tl,{subtitleText,'Negative lag = fluorescence leads CBV'},'FontSize',10);
 CC_Export(f,folder,['MatchedXCorr_' tags{m} '_Combined'],cfg);
 f=makefig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
 for k=1:2,ax=nexttile(tl);drawcurves(ax,Q(k,[2 4 6],m),names([2 4 6]),cols([2 4 6],:),lim,M,conds{k});end
 for k=1:2,ax=nexttile(tl);Pm=M;Pm.maxLag=cfg.plot.xcorrZoomSec;drawcurves(ax,Q(k,[2 4 6],m),names([2 4 6]),cols([2 4 6],:),lim,Pm,conds{k});end
 title(tl,{subtitleText,'Control signals only'},'FontSize',10);CC_Export(f,folder,['MatchedXCorr_' tags{m} '_Controls'],cfg);
 f=makefig();tl=tiledlayout(f,2,1,'TileSpacing','compact','Padding','compact');
 for k=1:2,ax=nexttile(tl);Pm=M;if k==2,Pm.maxLag=cfg.plot.xcorrZoomSec;end;drawcurves(ax,Q(3,:,m),names,cols,lim,Pm,'REM');end
 title(tl,subtitleText,'FontSize',10);CC_Export(f,folder,['MatchedXCorr_' tags{m} '_REM'],cfg);
 end % full curves unchanged in narrow search
 if narrow,if m==1,subtitleText='Animal mean +/- SEM';else,subtitleText='Pooled hemisphere-window mean and pointwise 95% CI';end,end
 % Maximum/minimum computed independently per animal curve or window curve.
 W=T{m}; f=makefig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
 v=[A.MaximumR;A.MinimumR;E.MaximumR;E.MinimumR]; b=max(.1,ceil(1.05*max(abs(v))/.05)*.05);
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
 CC_Export(f,folder,['MatchedXCorr_' tags{m} '_Statistics'],cfg);
 % Lag distributions: boundary extrema marked as open circles; not interpreted as resolved peaks.
 f=makefig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
 for metric=1:2,for k=1:2
  ax=nexttile(tl);hold(ax,'on');fieldsLag={'MaximumLagSec','MinimumLagSec'};fieldsB={'MaximumAtBoundary','MinimumAtBoundary'};
  for g=1:6
   ix=strcmp(W.Sensor,names{g}) & strcmp(W.Condition,conds{k}); x=W.(fieldsLag{metric})(ix); edge=W.(fieldsB{metric})(ix); j=.18*sin((1:numel(x))'*2.399963229728653);
   scatter(ax,g+j(~edge),x(~edge),8+5*(m==1),cols(g,:),'filled');scatter(ax,g+j(edge),x(edge),12,cols(g,:),'o');
   q=Q{k,g,m};if ~isempty(q),e=extrema(q.mu,lag,M.peakLag,M.absolutePeakLag);plot(ax,g,e(2*metric),'kd','MarkerFaceColor','w','MarkerSize',6);end
  end
  xlim(ax,[.4 6.6]);ylim(ax,[-M.peakLag-.25 M.peakLag+.25]);xticks(ax,1:6);xticklabels(ax,names);xtickangle(ax,40);lagLabels={'Maximum lag (s)','Minimum lag (s)'};ylabel(ax,lagLabels{metric});title(ax,conds{k});axis(ax,'square');set(ax,'FontSize',8,'Box','off');
 end,end
 title(tl,{subtitleText,sprintf('Search +/- %g s; open circles: boundary; diamonds: population extrema',M.peakLag)},'FontSize',9);CC_Export(f,folder,['MatchedXCorr_' tags{m} '_LagStatistics'],cfg);
 if ~narrow
  % Absolute extremum: choose by magnitude, preserve signed R and its exact lag.
  % One figure per weighting. Boundary values remain visible but unresolved.
  f=makefig();tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
  for metric=1:2,for k=1:2
   ax=nexttile(tl);hold(ax,'on');
   for g=1:6
    ix=strcmp(W.Sensor,names{g}) & strcmp(W.Condition,conds{k});
    x=W.AbsolutePeakMagnitude(ix); signed=W.AbsolutePeakR(ix);
    L=W.AbsolutePeakLagSec(ix);edge=W.AbsolutePeakAtBoundary(ix);
    if isempty(x),continue;end
    j=.18*sin((1:numel(x))'*2.399963229728653);
    q=Q{k,g,m}; e=extrema(q.mu,lag,M.peakLag,M.absolutePeakLag);
    if metric==1
     mu=mean(x);se=std(x)/sqrt(numel(x));if m==2&&numel(x)>1,se=se*tinv(.975,numel(x)-1);end
     bar(ax,g,mu,.65,'FaceColor',cols(g,:),'EdgeColor','none','ShowBaseLine','off');
     if numel(x)>1,errorbar(ax,g,mu,se,'k','LineStyle','none','CapSize',5);end
     pos=signed>=0;scatter(ax,g+j(pos),x(pos),8+5*(m==1),'k','^','filled');
     scatter(ax,g+j(~pos),x(~pos),8+5*(m==1),'k','v','filled');
     plot(ax,g,abs(e(5)),'kd','MarkerFaceColor','w','MarkerSize',6);
    else
     scatter(ax,g+j(~edge),L(~edge),8+5*(m==1),cols(g,:),'filled');
     scatter(ax,g+j(edge),L(edge),12,cols(g,:),'o');
     plot(ax,g,e(6),'kd','MarkerFaceColor','w','MarkerSize',6);
    end
   end
   xlim(ax,[.4 6.6]);xticks(ax,1:6);xticklabels(ax,names);xtickangle(ax,40);
   if metric==1,ylim(ax,[0 1.05]);ylabel(ax,'Maximum |R|');else,ylim(ax,[-M.absolutePeakLag-.25 M.absolutePeakLag+.25]);ylabel(ax,'Lag at maximum |R| (s)');end
   title(ax,conds{k});axis(ax,'square');set(ax,'FontSize',8,'Box','off');
  end,end
  if m==1,absSub='Animal observations: mean +/- SEM';else,absSub='Pooled hemisphere-windows: mean +/- 95% CI (descriptive)';end
  title(tl,{absSub,sprintf('Absolute peak search: +/- %g s',M.absolutePeakLag),'Up/down triangles: positive/negative R; open circles: boundary; diamonds: population peak'},'FontSize',9);
  CC_Export(f,folder,['MatchedXCorr_' tags{m} '_AbsolutePeakStatistics'],cfg);
 end
end
fprintf('Revised xcorr figures and tables: %s\n',out);
end
function e=extrema(x,lag,peak,absolutePeak)
i=find(abs(lag)<=peak);[mx,a]=max(x(i));[mn,b]=min(x(i));
iAbs=find(abs(lag)<=absolutePeak);[~,c]=max(abs(x(iAbs)));
e=[mx lag(i(a)) mn lag(i(b)) x(iAbs(c)) lag(iAbs(c)) x(lag==0)];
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
xline(ax,0,'Color',[.55 .55 .55],'HandleVisibility','off');xlim(ax,[-M.maxLag M.maxLag]);ylim(ax,lim);xlabel(ax,'Lag (s)');ylabel(ax,'Correlation coefficient');title(ax,ttl);axis(ax,'square');set(ax,'FontSize',8,'Box','off');
if ~isempty(h),legend(ax,h,labels,'Location','southoutside','FontSize',6,'Box','off');end
end
