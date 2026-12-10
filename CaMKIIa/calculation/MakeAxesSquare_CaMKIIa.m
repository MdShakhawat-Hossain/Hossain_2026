function MakeAxesSquare_CaMKIIa(fig)
% Apply square plot boxes to populated data axes before export.
ax=findall(fig,'Type','axes');
for i=1:numel(ax)
    if strcmpi(get(ax(i),'Visible'),'off'), continue; end
    axis(ax(i),'square');
end
end
