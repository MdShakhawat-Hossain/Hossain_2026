function CC_Export(f,folder,name,cfg,squareAxes)
if nargin<5, squareAxes=true; end
if ~isfolder(folder), mkdir(folder); end
set(f,'Units','inches','Position',[.5 .5 8.5 11],'PaperUnits','inches', ...
    'PaperType','usletter','PaperOrientation','portrait','PaperSize',[8.5 11],'PaperPosition',[0 0 8.5 11],'PaperPositionMode','manual', ...
    'Renderer','painters','Color','w','InvertHardcopy','off');
ax=findall(f,'Type','axes');
for j=1:numel(ax)
    set(ax(j),'FontName','Arial','Box','off');
    if squareAxes, axis(ax(j),'square'); pbaspect(ax(j),[1 1 1]); end
end
ln=findall(f,'Type','line');
for k=1:numel(ln), if ~strcmp(ln(k).LineStyle,'none'), ln(k).LineStyle='-'; end, end
lg=findall(f,'Type','legend');if ~isempty(lg),set(lg,'ItemTokenSize',[10 8]);end
drawnow; savefig(f,fullfile(folder,[name '.fig']));
print(f,fullfile(folder,[name '.pdf']),'-dpdf','-painters');
if cfg.savePNG, print(f,fullfile(folder,[name '.png']),'-dpng','-r150'); end
close(f);
end
