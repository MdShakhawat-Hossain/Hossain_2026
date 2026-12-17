function SP_ReplotPhotobleaching(cfg,pd,out,cutoffHz)
for k=1:size(cfg.examples,1)
 role=cfg.examples{k,4}; if contains(role,'Zoom'),continue;end
 stem=strjoin(cfg.examples(k,1:3),'_'); pn=[stem '_' role '_Photobleaching'];
 B=load(fullfile(pd,[pn '_Data.mat']),'Fs','F','F0','DeltaF','reconstructed'); Fs=B.Fs;
 [z,p,g0]=butter(3,cutoffHz/(Fs/2),'low'); [sos,g]=zp2sos(z,p,g0);
 [tp,Y]=SP_PreparePlotTrace(filtfilt(sos,g,B.reconstructed),Fs,cfg.displayFs,0);
 [tb,Fplot]=SP_PreparePlotTrace(filtfilt(sos,g,B.F),Fs,cfg.displayFs,0);
 [~,F0plot]=SP_PreparePlotTrace(filtfilt(sos,g,B.F0),Fs,cfg.displayFs,0);
 [~,DFplot]=SP_PreparePlotTrace(filtfilt(sos,g,B.DeltaF),Fs,cfg.displayFs,0);
 assert(isequal(tp,tb),'Plot clocks differ');
 f=openfig(fullfile(pd,[pn '.fig']),'new','invisible'); c=onCleanup(@()close(f));
 ax=findall(f,'Type','axes');
 for j=1:6
  prefix=[char(64+j) '.']; hit=ax(arrayfun(@(a) startsWith(string(a.Title.String),prefix),ax));
  assert(isscalar(hit),'Photobleaching panel %s not uniquely found',prefix);
  ch=1+mod(j-1,2); ls=findall(hit,'Type','line');
  if j<=2
   isBase=arrayfun(@(h) isequal(h.Color,[0 0 0]),ls); assert(nnz(isBase)==1&&nnz(~isBase)==1,'Unexpected baseline lines');
   set(ls(isBase),'XData',tb,'YData',F0plot(:,ch)); set(ls(~isBase),'XData',tb,'YData',Fplot(:,ch));
  elseif j<=4
   assert(isscalar(ls),'Unexpected delta lines'); set(ls,'XData',tb,'YData',DFplot(:,ch));
  else
   assert(isscalar(ls),'Unexpected percent lines'); set(ls,'XData',tp,'YData',Y(:,ch)); % GFP before, CBV
  end
  ylim(hit,'auto');
 end
 exportCached(f,out,pn); clear c

end
end
function exportCached(f,out,name)
print(f,fullfile(out,[name '.pdf']),'-dpdf','-painters'); set(f,'Visible','on'); savefig(f,fullfile(out,[name '.fig']));
end
