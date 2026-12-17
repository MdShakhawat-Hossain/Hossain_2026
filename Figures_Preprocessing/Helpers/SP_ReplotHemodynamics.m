function SP_ReplotHemodynamics(cfg,hd,out,cutoffHz)
rows=cell(0,11);
for k=1:size(cfg.examples,1)
 role=cfg.examples{k,4}; if contains(role,'Zoom'),continue;end
 stem=strjoin(cfg.examples(k,1:3),'_'); hn=[stem '_' role '_HemodynamicCorrection'];
 H=load(fullfile(hd,[hn '_PlotData.mat']),'Fs','b','a','x','corrTerm','t','originalWindow'); Fs=H.Fs; n=numel(H.x);
 assert(numel(H.t)==n&&abs(H.t(1))<1e-10,'Unexpected full-session time origin');
 [z,p,g0]=butter(3,cutoffHz/(Fs/2),'low'); [sos,g]=zp2sos(z,p,g0);
 U=[H.b(:),H.a(:),H.x(:),H.corrTerm(:)]; V=filtfilt(sos,g,U); W=filtfilt(sos,g,H.originalWindow);
 assert(max(abs(V(:,1)-V(:,2)-V(:,4)))<1e-5,'Correction identity failed');
 err=NaN; errG=NaN;
 bp=fullfile(cfg.outputRoot,'PhotobleachingCorrection','SelectedGFP',[stem '_' role '_Photobleaching_Data.mat']);
 if isfile(bp)
  B=load(bp,'Fs','reconstructed'); assert(B.Fs==Fs && size(B.reconstructed,1)==n,'Cross-analysis cache mismatch');
  err=max(abs(B.reconstructed(:,2)-H.x(:))); errG=max(abs(B.reconstructed(:,1)-H.b(:)));
  assert(max(err,errG)<1e-10,'Photobleaching and hemodynamic inputs differ'); clear B
 end
 for m=1:size(cfg.examples,1)
  if ~isequal(cfg.examples(m,1:3),cfg.examples(k,1:3)), continue; end
  rr=cfg.examples{m,4}; lim=cfg.examples{m,5}; nm=[stem '_' rr '_HemodynamicCorrection'];
  ix=(floor(lim(1)*60*Fs)+1):min(n,round(lim(2)*60*Fs));
  rate=cfg.displayFs; if contains(rr,'Zoom'), rate=cfg.displayFsZoom; end
  [tt,D]=SP_PreparePlotTrace(V(ix,:),Fs,rate,(ix(1)-1)/Fs/60);
  f=openfig(fullfile(hd,[nm '.fig']),'new','invisible'); c=onCleanup(@()close(f));
  ax=findall(f,'Type','axes');
  % Locate the three wide trace axes by their original normalized positions.
  A=pickAxis(ax,[.43 .685 .48 .19]); Q=pickAxis(ax,[.43 .405 .48 .19]); C=pickAxis(ax,[.43 .115 .48 .19]);
  updateTrace(A,cfg.colors.beforeLight,tt,D(:,1)); updateTrace(A,cfg.colors.cbv,tt,D(:,3));
  updateTrace(Q,cfg.colors.beforeLight,tt,D(:,1)); updateTrace(Q,cfg.colors.after,tt,D(:,2)); updateTrace(Q,cfg.colors.cbv,tt,D(:,3));
  updateTrace(C,cfg.colors.correction,tt,D(:,4));
  gl=symLim(D(:,[1 2 4])); xl=symLim(D(:,3));
  for a=[A Q], yyaxis(a,'left'); ylim(a,gl); yyaxis(a,'right'); ylim(a,xl); yyaxis(a,'left'); end
  ylim(C,gl); exportCached(f,out,nm); clear c
  r0=corrcoef(U(ix,1),U(ix,3)); r1=corrcoef(U(ix,2),U(ix,3)); r2=corrcoef(V(ix,1),V(ix,3)); r3=corrcoef(V(ix,2),V(ix,3));
  ro0=corrcoef(W(ix,1),W(ix,3)); ro1=corrcoef(W(ix,2),W(ix,3));
  rows(end+1,:)={stem,rr,Fs,numel(ix),err,errG,max(abs(U(ix,3))),max(abs(V(ix,3))),r0(1,2),r1(1,2),r2(1,2)}; %#ok<AGROW>
  T=table(["Before";"After"],[r0(1,2);r1(1,2)],[r2(1,2);r3(1,2)],[ro0(1,2);ro1(1,2)],'VariableNames',{'Stage','NativeR0','MatchedDisplayR0','OriginalSavedMatchedR0'});
  writetable(T,fullfile(out,[nm '_CorrelationAudit.csv']));
 end
end
Audit=cell2table(rows,'VariableNames', {'Recording','Role','NativeFs','N','CBVMaxDiscrepancy_pp','GFPMaxDiscrepancy_pp','CBVNativeMaxAbs','CBVFilteredMaxAbs','NativeBeforeR0','NativeAfterR0','FilteredBeforeR0'}); writetable(Audit,fullfile(out,'CachedDisplayAudit.csv'));
end
function a=pickAxis(ax,pos)
d=inf(size(ax)); for k=1:numel(ax), if strcmp(ax(k).Units,'normalized'), d(k)=norm(ax(k).Position-pos); end, end
[v,i]=min(d); assert(v<.06,'Original trace axes not found'); a=ax(i);
end
function updateTrace(ax,color,t,y)
ls=findall(ax,'Type','line'); hit=ls(arrayfun(@(h) isnumeric(h.Color)&&numel(h.Color)==3&&norm(h.Color-color)<1e-8&&numel(h.XData)>100,ls));
assert(isscalar(hit),'Trace color not uniquely found'); set(hit,'XData',t,'YData',y);
end
function lim=symLim(y)
m=max(abs(y(:))); lim=1.08*max(m,eps)*[-1 1];
end
function exportCached(f,out,name)
print(f,fullfile(out,[name '.pdf']),'-dpdf','-painters'); set(f,'Visible','on'); savefig(f,fullfile(out,[name '.fig']));
end
