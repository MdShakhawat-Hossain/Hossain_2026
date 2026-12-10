function AlignDualYZero_CaMKIIa(fig)
% Align y=0 on both axes without clipping either existing y-range.
% Symmetric limits put both zero levels at the same vertical pixel.
ax=findall(fig,'Type','axes');
for k=1:numel(ax)
    a=ax(k);
    try
        if numel(a.YAxis)~=2, continue; end
        yyaxis(a,'left'); l=ylim(a);
        yyaxis(a,'right'); r=ylim(a);
        if ~all(isfinite([l r])), continue; end
        L=max(abs(l)); R=max(abs(r));
        if L<=0 || R<=0, continue; end
        yyaxis(a,'left'); ylim(a,[-L L]);
        yyaxis(a,'right'); ylim(a,[-R R]);
        yyaxis(a,'left');
    catch ME
        warning('Could not align dual y-axis zero for one axes: %s',ME.message);
    end
end
end
