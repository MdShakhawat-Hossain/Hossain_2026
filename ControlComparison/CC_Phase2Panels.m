function CC_Phase2Panels(P,B,names,cols,cfg,folder)
% Consolidated manuscript pages. All data axes have physical square plot boxes.
% P and B are pooled trace statistics and scalar bar summaries, respectively.
labels={'Contralateral','Ipsilateral','Auditory','Whisking 0.5-2 s', ...
    'Whisking 2-5 s','Whisking >=5 s','Awake to NREM','NREM to Awake','NREM to REM','REM to Awake'};
pairs={'NE','ACh','CaMKIIa'};
for m=1:2
    modes={'Percent','ZScore'}; mode=modes{m};
    if m==1, unit='\DeltaF/F (%)'; else, unit='Daily baseline z-score'; end
    % Shared sensory y-limits across Contra/Ipsi/Auditory to align zero across figures.
    sensoryYL = sharedYLimits(P,m,1:3,1:6,cfg,'event');
    whiskYL   = sharedYLimits(P,m,4:6,1:6,cfg,'event');
    sleepYL_1 = sharedYLimits(P,m,7:8,1:6,cfg,'sleep'); % Awake<->NREM
    sleepYL_2 = sharedYLimits(P,m,9:10,1:6,cfg,'sleep'); % NREM<->REM/REM->Awake
    for family=1:2
        if family==1, kk=1:3; familyName='Sensory stimulation'; tag='Sensory'; traceYL=sensoryYL;
        else, kk=4:6; familyName='Volitional whisking'; tag='Whisking'; traceYL=whiskYL; end
        [f,layout]=newPage(3,3,[familyName ' | pairwise traces'], ...
            'Mean +/- event-based 95% CI. n = included events. All pages US Letter portrait.');
        for p=1:3
            for j=1:3
                k=kk(j); i=(p-1)*3+j; [ax,pos]=panel(f,layout,i);
                tracePanel(ax,pos,P(m,k,:),2*p-1:2*p,k,names,cols,cfg,unit, ...
                    sprintf('%s: %s',labels{k},pairs{p}),i,traceYL);
            end
        end
        CC_Export(f,folder,[tag '_' mode '_Pairwise'],cfg);
        if family==1, footer='Traces: event-based 95% CI. Peak bars/dots: individual events, mean +/- SEM.';
        else, footer='Traces: event-based 95% CI. Mean bars/dots: individual animals, mean +/- SEM.'; end
        [f,layout]=newPage(3,2,[familyName ' | combined traces and statistics'], ...
            {footer,'Trace legends: n = included hemisphere-event measurements.'});
        for j=1:3
            k=kk(j); i=2*j-1; [ax,pos]=panel(f,layout,i);
            tracePanel(ax,pos,P(m,k,:),1:6,k,names,cols,cfg,unit,labels{k},i,traceYL);
            [ax,pos]=panel(f,layout,i+1);
            if family==1, statName='Peak'; else, statName='Mean'; end
            basis='events'; if family~=1, basis='animals'; end
            barPanel(ax,pos,B(m,k,:),names,cols,unit,statName,[labels{k} ' | ' lower(statName)],i+1,basis);
        end
        CC_Export(f,folder,[tag '_' mode '_Combined_Stats'],cfg);
    end
    % Three pairwise pages plus one all-group page and one statistics page.
    sleepYL={sleepYL_1,sleepYL_1,sleepYL_2,sleepYL_2};
    for p=1:4
        if p<=3, groups=2*p-1:2*p; tag=pairs{p}; else, groups=1:6; tag='Combined'; end
        [f,layout]=newPage(2,2,['Sleep transitions | ' tag], ...
            'Mean +/- event-based 95% CI. n = included transitions. Top bars show state before and after t = 0 s.');
        for j=1:4
            k=j+6; [ax,pos]=panel(f,layout,j);
            tracePanel(ax,pos,P(m,k,:),groups,k,names,cols,cfg,unit,labels{k},j,sleepYL{j});
        end
        CC_Export(f,folder,['Sleep_' mode '_' tag],cfg);
    end
    [f,layout]=newPage(2,2,'Sleep transitions | post minus pre', ...
        {'Bars/dots: animal means, mean +/- SEM. Pre: -20 to -10 s; post: 10 to 20 s.', ...
        'Black dots are individual animals.'});
    for j=1:4
        k=j+6; [ax,pos]=panel(f,layout,j);
        barPanel(ax,pos,B(m,k,:),names,cols,unit,'Change',labels{k},j,'animals');
    end
    CC_Export(f,folder,['Sleep_' mode '_Stats'],cfg);
end
end

function [f,L]=newPage(nr,nc,heading,footer)
f=figure('Visible','off','Units','inches','Position',[.5 .5 8.5 11], ...
    'Color','w','Renderer','painters','InvertHardcopy','off');
L.nr=nr; L.nc=nc; L.left=.28; L.right=.28; L.bottom=.55; L.top=10.40;
L.w=(8.5-L.left-L.right)/nc; L.h=(L.top-L.bottom)/nr;
if nc==3, L.side=min(L.w-.77,L.h-1.18); else, L.side=min(L.w-.92,L.h-1.36); end
annotation(f,'textbox',[.025 .95 .95 .038],'String',heading,'EdgeColor','none', ...
    'FontName','Arial','FontSize',13,'FontWeight','bold','HorizontalAlignment','center', ...
    'VerticalAlignment','middle','Interpreter','none','FitBoxToText','off');
annotation(f,'textbox',[.035 .012 .93 .037],'String',footer,'EdgeColor','none', ...
    'FontName','Arial','FontSize',8,'HorizontalAlignment','center', ...
    'VerticalAlignment','middle','Interpreter','none','FitBoxToText','off');
end

function [ax,pos]=panel(f,L,i)
r=floor((i-1)/L.nc); c=mod(i-1,L.nc);
x=L.left+c*L.w+(L.w-L.side)/2+.15;
y=L.top-r*L.h-.34-L.side;
pos=[x y L.side L.side];
ax=axes('Parent',f,'Units','inches','Position',pos,'FontName','Arial', ...
    'FontSize',8.5,'Box','off','LineWidth',.8,'TickDir','out','Layer','top');
if isprop(ax,'PositionConstraint'), ax.PositionConstraint='innerposition'; end
hold(ax,'on'); axis(ax,'square'); pbaspect(ax,[1 1 1]);
end

function tracePanel(ax,pos,P,groups,k,names,cols,cfg,unit,heading,i,yl)
if k<=6, t=-15:1/30:15; lim=cfg.eventDisplay; else, t=(-900:899)/30; lim=[-30 30]; end
keep=t>=lim(1)&t<=lim(2); tx=t(keep);
xlim(ax,lim); ylim(ax,yl);
% Sensory stimulus block or sleep t=0 marker.
if k<=3
    patch(ax,[0 cfg.plot.stimDurationSec cfg.plot.stimDurationSec 0], ...
        [yl(1) yl(1) yl(2) yl(2)],[.92 .92 .92],'EdgeColor','none','HandleVisibility','off');
end
% Sleep-state bar at top.
if k>6 && cfg.plot.showSleepBars
    addSleepBar(ax,yl,k,cfg);
end
% All patches precede every mean line. Wider bands go behind narrower bands.
breadth=zeros(size(groups));
for j=1:numel(groups)
    g=groups(j); R=P{g}; if isempty(R), continue; end
    w=R.upper(keep)-R.lower(keep); w=w(isfinite(w)); if ~isempty(w), breadth(j)=mean(w); end
end
[~,ord]=sort(breadth,'descend');
for j=ord
    g=groups(j); R=P{g}; if isempty(R), continue; end
    lo=R.lower(keep); hi=R.upper(keep); valid=isfinite(lo)&isfinite(hi);
    shade=1-cfg.plot.shadeStrength*(1-cols(g,:));
    edges=diff([false valid false]); starts=find(edges==1); stops=find(edges==-1)-1;
    for q=1:numel(starts)
        ix=starts(q):stops(q); if numel(ix)<2, continue; end
        patch(ax,[tx(ix) fliplr(tx(ix))],[lo(ix) fliplr(hi(ix))],shade, ...
            'EdgeColor','none','FaceAlpha',1,'HandleVisibility','off');
    end
end
if k>6 && cfg.plot.showSleepTZeroLine
    line(ax,[0 0],[yl(1) yl(2)-.03*diff(yl)],'Color',[.55 .55 .55],'LineStyle','-','LineWidth',.8,'HandleVisibility','off');
end
h=gobjects(1,numel(groups)); leg=cell(1,numel(groups));
for j=1:numel(groups)
    g=groups(j); R=P{g}; n=0; y=nan(size(tx));
    if ~isempty(R), n=R.nEvents; y=R.mean(keep); end
    h(j)=plot(ax,tx,y,'Color',cols(g,:),'LineStyle','-','LineWidth',cfg.plot.meanLineWidth);
    leg{j}=sprintf('%s (n=%d)',names{g},n);
end
if all(cellfun(@isempty,P(groups))), noData(ax); end
xlabel(ax,'Time (s)'); ylabel(ax,unit); panelTitle(ax,heading,i);
if k<=6, xticks(ax,[-5 0 5 10 15]); else, xticks(ax,[-30 -15 0 15 30]); end
placeLegend(ax,pos,h,leg,1+(numel(groups)>2));
end

function barPanel(ax,pos,B,names,cols,unit,metric,heading,i,basis)
xx=[1 2 4 5 7 8]; h=gobjects(1,6); leg=cell(1,6); allY=0;
for g=1:6
    R=B{g}; n=0; mu=NaN; d=[];
    if ~isempty(R)
        if strcmpi(basis,'events')
            n=R.nEvents;
            d=R.points(:); d=d(isfinite(d));
        else
            n=R.nAnimals;
            d=R.points(:); d=d(isfinite(d));
        end
        mu=R.mean;
    end
    h(g)=bar(ax,xx(g),mu,.72,'FaceColor',cols(g,:),'EdgeColor','none');
    leg{g}=sprintf('%s (n=%d)',names{g},n);
    if ~isempty(d)
        if numel(d) <= 12
            jitter = linspace(-0.14,0.14,numel(d))';
        else
            jitter = .22*sin((1:numel(d))'*12.9898);
        end
        scatter(ax,xx(g)+jitter,d,10,'k','filled','HandleVisibility','off');
        allY=[allY;d]; %#ok<AGROW>
    end
    if ~isempty(R) && isfinite(R.sem)
        errorbar(ax,xx(g),mu,R.sem,'Color','k','LineStyle','none','LineWidth',.9, ...
            'CapSize',5,'HandleVisibility','off');
        allY=[allY;mu-R.sem;mu+R.sem]; %#ok<AGROW>
    elseif isfinite(mu), allY=[allY;mu]; end %#ok<AGROW>
end
set(ax,'XTick',[1.5 4.5 7.5],'XTickLabel',{'NE','ACh','CaMKIIa'});
xlim(ax,[.35 8.65]); ylim(ax,dataLimits(allY));
xlabel(ax,'Sensor-control pair'); ylabel(ax,[metric ' ' unit]); panelTitle(ax,heading,i);
if all(cellfun(@isempty,B)), noData(ax); end
placeLegend(ax,pos,h,leg,2);
end

function panelTitle(ax,heading,i)
title(ax,sprintf('%c | %s',char(64+i),heading),'FontSize',9,'FontWeight','bold','Interpreter','none');
end
function noData(ax)
text(ax,.5,.5,'No valid events','Units','normalized','HorizontalAlignment','center','FontSize',9);
end
function yl=dataLimits(y)
y=y(isfinite(y)); if isempty(y), yl=[-1 1]; return; end
lo=min(y); hi=max(y); span=hi-lo;
if span==0, span=max(abs(lo),1); end
yl=[lo-.07*span hi+.07*span];
end
function placeLegend(ax,pos,h,leg,nc)
lg=legend(ax,h,leg,'Location','southoutside','Box','off','NumColumns',nc, ...
    'FontName','Arial','FontSize',7.5,'Interpreter','none','AutoUpdate','off');
lg.ItemTokenSize=[10 8]; lg.Units='inches'; drawnow;
lp=lg.Position; lp(1)=pos(1)+(pos(3)-lp(3))/2; lp(2)=pos(2)-.44-lp(4);
lg.Position=lp; ax.Units='inches'; ax.Position=pos;
axis(ax,'square'); pbaspect(ax,[1 1 1]);
end

function yl = sharedYLimits(P,m,conds,groups,cfg,kind)
vals = 0;
for k = conds
    if strcmpi(kind,'event')
        if k<=6, t=-15:1/30:15; lim=cfg.eventDisplay; else, t=(-900:899)/30; lim=[-30 30]; end
    else
        t=(-900:899)/30; lim=[-30 30];
    end
    keep = t>=lim(1) & t<=lim(2);
    for g = groups
        R = P{m,k,g};
        if isempty(R), continue; end
        y=[R.mean(keep),R.lower(keep),R.upper(keep)];
        vals=[vals,y(isfinite(y))]; %#ok<AGROW>
    end
end
yl = dataLimits(vals);
if strcmpi(kind,'sleep'), yl(2)=yl(2)+.06*diff(yl); end
end

function addSleepBar(ax,yl,k,cfg)
% Small state bar at top of axis. Colors follow cfg.colors.states = [Awake; NREM; REM].
barH = 0.03*diff(yl);
yTop = yl(2);
y0 = yTop-barH;
cols = cfg.colors.states;
switch k
    case 7, pre=cols(1,:); post=cols(2,:); preLab='Awake'; postLab='NREM';
    case 8, pre=cols(2,:); post=cols(1,:); preLab='NREM'; postLab='Awake';
    case 9, pre=cols(2,:); post=cols(3,:); preLab='NREM'; postLab='REM';
    case 10, pre=cols(3,:); post=cols(1,:); preLab='REM'; postLab='Awake';
    otherwise, return;
end
patch(ax,[-30 0 0 -30],[y0 y0 yTop yTop],pre,'EdgeColor','none','HandleVisibility','off');
patch(ax,[0 30 30 0],[y0 y0 yTop yTop],post,'EdgeColor','none','HandleVisibility','off');
text(ax,-15,y0-0.005*diff(yl),preLab,'HorizontalAlignment','center','VerticalAlignment','top', ...
    'FontName','Arial','FontSize',7,'Color',[0 0 0]);
text(ax, 15,y0-0.005*diff(yl),postLab,'HorizontalAlignment','center','VerticalAlignment','top', ...
    'FontName','Arial','FontSize',7,'Color',[0 0 0]);
end
