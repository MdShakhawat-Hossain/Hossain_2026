function CC_StateBars(ax,R,t0,t1,cfg)
% Bars drawn on their own axis; no amplitude-dependent placement.
hold(ax,'on');
for s=1:3
    mask=R.states==s; q=diff([false;mask(:);false]); starts=find(q==1); ends=find(q==-1);
    for k=1:numel(starts)
        a=max(t0,(starts(k)-1)*cfg.binSec); b=min(t1,(ends(k)-1)*cfg.binSec);
        if b>a, patch(ax,([a b b a]-t0)/60,[0 0 .8 .8],cfg.colors.states(s,:),'EdgeColor','none'); end
    end
end
for k=1:3
    x=R.stim{k}; x=x(isfinite(x)&x>=t0&x<t1);
    if ~isempty(x), plot(ax,(x-t0)/60,repmat(k+.05,size(x)),'|','LineStyle','none','Color',[0 0 0],'MarkerSize',4); end
end
xlim(ax,[0 (t1-t0)/60]); ylim(ax,[-.1 3.5]); yticks(ax,[.4 1.05 2.05 3.05]); yticklabels(ax,{'State','Left','Right','Aud'});
title(ax,'State: Awake black | NREM blue | REM red; blank = unknown','FontSize',8);
end
