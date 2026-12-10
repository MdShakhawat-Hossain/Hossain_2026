function SaveFigureLetter_CaMKIIa(fig,outDir,stub)
% US Letter portrait PDF, largest proportional artwork inside margins.
% Preserve each axes' physical proportions; never stretch x versus y.
if ~isfolder(outDir), mkdir(outDir); end
assert(ishandle(fig),'Invalid figure handle');
% Keep subplot titles readable on a physical Letter page.
% Do not alter axis ticks, stat annotations, or plotting colors here.
for ax = reshape(findall(fig,'Type','axes'),1,[])
    if isprop(ax,'Title') && ~isempty(ax.Title.String)
        ax.Title.FontSize = min(ax.Title.FontSize,12);
    end
end
for t = reshape(findall(fig,'Type','text'),1,[])
    if isprop(t,'Tag') && strcmpi(t.Tag,'suptitle')
        t.FontSize = min(t.FontSize,13);
    end
end
drawnow;
oldUnits=get(fig,'Units'); set(fig,'Units','inches'); pos=get(fig,'Position');
set(fig,'Units',oldUnits);
w=pos(3); h=pos(4);
assert(all(isfinite([w h])) && w>0 && h>0,'Invalid figure dimensions');
% FILL the usable width/height while retaining its aspect ratio.
% Earlier exporter capped scale at 1, leaving small plots on large pages.
scale=min(7.5/w,10/h);
fitW=w*scale; fitH=h*scale;
set(fig,'PaperUnits','inches','PaperSize',[8.5 11], ...
    'PaperOrientation','portrait','PaperPositionMode','manual', ...
    'PaperPosition',[(8.5-fitW)/2,(11-fitH)/2,fitW,fitH]);
% Export cached native figure and letter PDF separately.
savefig(fig,fullfile(outDir,[stub '.fig']));
print(fig,fullfile(outDir,[stub '.pdf']),'-dpdf','-painters');
exportgraphics(fig,fullfile(outDir,[stub '.png']), ...
    'Resolution',300,'BackgroundColor','white');
end
