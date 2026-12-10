function CC_DailyScreening(cfg)
% One portrait page per animal/day; each recording has independent time axes.
% Screening only: all available ProcData files, no concatenation or normalization.
out=fullfile(cfg.outputRoot,'Phase3','DailyScreening');
if ~isfolder(out),mkdir(out);end
issues=cell(0,3);
for g=1:numel(cfg.cohorts)
 C=cfg.cohorts(g);
 if ~ismember(C.name,cfg.screeningCohorts),continue;end
 for a=1:numel(C.ids)
  id=C.ids{a};folder=fullfile(C.root,id,'CombinedImaging');
  F=dir(fullfile(folder,[id '_*_ProcData.mat']));
  if isempty(F),issues(end+1,:)={id,'','No ProcData files'};continue;end
  [~,ord]=sort({F.name});F=F(ord);dates=cell(size(F));
  for j=1:numel(F)
   tok=regexp(F(j).name,'^[^_]+_([^_]+)_','tokens','once');
   if isempty(tok),dates{j}='Unknown';else,dates{j}=tok{1};end
  end
  days=unique(dates,'stable');
  for d=1:numel(days)
   FF=F(strcmp(dates,days{d}));n=numel(FF);
   % Four recording blocks fit on one page. Extra files, if any, get another page.
   for page=1:ceil(n/4)
    ix=(page-1)*4+1:min(page*4,n);f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.5 11]);
    annotation(f,'textbox',[.035 .955 .93 .035],'String',sprintf('%s | %s | %s | processed percent',C.name,id,days{d}), ...
     'EdgeColor','none','FontName','Arial','FontSize',12,'FontWeight','bold','HorizontalAlignment','center','Interpreter','none');
    for j=1:numel(ix)
     file=FF(ix(j)); top=10.35-(j-1)*2.37;
     try
      R=CC_ReadRecording(fullfile(folder,file.name));
      drawFile(f,R,g,id,top,cfg);
     catch ME
      issues(end+1,:)={id,file.name,ME.message};
      annotation(f,'textbox',[.10 (top-1.65)/11 .8 .13],'String',{file.name,ME.message},'Interpreter','none','EdgeColor','none');
      warning('%s: %s',file.name,ME.message);
     end
    end
    stateLegend(f,cfg);
    dest=fullfile(out,C.name,id);base=[id '_' days{d}];if n>4,base=sprintf('%s_Page%d',base,page);end
    CC_Export(f,dest,base,cfg,false);
   end
  end
 end
end
writetable(cell2table(issues,'VariableNames',{'Animal','File','Issue'}),fullfile(out,'Issues.csv'));
end
function drawFile(f,R,g,id,top,cfg)
% Separate fluorescence axes preserve each channel's real amplitude.
left=.88; width=7.12; duration=R.duration/60;
if g==1,names={'ACh','NE'};colors=cfg.plot.sensorColors([3 1],:);
elseif g==2,names={'ACh mutant','NE mutant'};colors=cfg.plot.sensorColors([4 2],:);
else
 names={'LH','RH'};colors=repmat(cfg.plot.sensorColors(g+2,:),2,1);
end
allowed=[true true];if g==4
 h=cfg.GFPSelection.(id);allowed=[ismember(h,{'Both','LH'}) ismember(h,{'Both','RH'})];
end
heading=R.fileID;
if R.hasOpto,heading=[heading ' | contains opto (screening only)'];elseif ~R.optoKnown,heading=[heading ' | opto metadata unknown'];end
annotation(f,'textbox',[left/8.5 (top-.19)/11 width/8.5 .022],'String',heading,'EdgeColor','none','FontSize',9,'FontWeight','bold','Interpreter','none','HorizontalAlignment','center');
% Annotation track: sleep above sensory marks, never concatenate file clocks.
a=axes('Parent',f,'Units','inches','Position',[left top-.49 width .25],'Visible','off');hold(a,'on');xlim(a,[0 duration]);ylim(a,[0 4]);
for s=1:3
 z=diff([false;R.states(:)==s;false]);starts=find(z==1);ends=find(z==-1)-1;
 for j=1:numel(starts)
  x0=(starts(j)-1)*cfg.binSec/60;x1=min(duration,ends(j)*cfg.binSec/60);if x1<=x0,continue;end
  patch(a,[x0 x1 x1 x0],[3 3 4 4],cfg.colors.states(s,:),'EdgeColor','none');
 end
end
if isempty(R.states),text(a,duration/2,3.5,'No manual sleep scores','HorizontalAlignment','center','FontSize',7);end
for s=1:3
 t=R.stim{s};t=t(isfinite(t)&t>=0&t<=R.duration)/60;
 if ~isempty(t),line(a,[t(:)';t(:)'],repmat([3-s;4-s-.12],1,numel(t)),'Color',[.2 .2 .2],'LineWidth',.55);end
end
if ~R.stimKnown,text(a,duration/2,1.3,'Sensory metadata incomplete','HorizontalAlignment','center','FontSize',7);end
axs=gobjects(1,2);
for j=1:2
 side=3-j; % RH (NE) first, then LH (ACh)
 ax=axes('Parent',f,'Units','inches','Position',[left top-.99-(j-1)*.69 width .43], ...
  'FontName','Arial','FontSize',8,'TickDir','out','Box','off');axs(j)=ax;hold(ax,'on');
 xlim(ax,[0 duration]);ylabel(ax,'\DeltaF/F (%)','FontSize',7);
 y=R.P{side};
 if ~allowed(side),text(ax,.5,.5,'Excluded hemisphere','Units','normalized','HorizontalAlignment','center','FontSize',8);
 elseif isempty(y)||~any(isfinite(y)),text(ax,.5,.5,'No finite percent data','Units','normalized','HorizontalAlignment','center','FontSize',8);
 else
  t=(0:numel(y)-1)'/R.Fs/60;keep=t<=duration;
  plot(ax,t(keep),y(keep),'Color',colors(side,:),'LineWidth',.55,'LineStyle','-');
  ylim(ax,'auto');
 end
 text(ax,.995,.94,names{side},'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top','Color',colors(side,:),'FontSize',8,'FontWeight','bold');
 if j==1,ax.XTickLabel=[];else,xlabel(ax,'Time within file (min)','FontSize',8);end
end
linkaxes([a axs],'x');xlim(axs(2),[0 duration]);
end
function stateLegend(f,cfg)
labels={'Awake','NREM','REM'};
for s=1:3
 x=.10+(s-1)*.17;annotation(f,'rectangle',[x .027 .025 .009],'FaceColor',cfg.colors.states(s,:),'EdgeColor','none');
 annotation(f,'textbox',[x+.026 .016 .13 .03],'String',labels{s},'EdgeColor','none','FontSize',8,'VerticalAlignment','middle');
end
annotation(f,'textbox',[.61 .014 .36 .035],'String','Sensory marks: L / R / Aud (top to bottom)','EdgeColor','none','FontSize',7.5,'VerticalAlignment','middle');
end
