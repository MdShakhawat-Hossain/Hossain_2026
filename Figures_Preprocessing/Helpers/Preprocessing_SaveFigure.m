function Preprocessing_SaveFigure(f,base)
set(f,'Visible','on','Renderer','painters'); drawnow;
savefig(f,[base '.fig']); print(f,[base '.pdf'],'-dpdf','-painters');
end
