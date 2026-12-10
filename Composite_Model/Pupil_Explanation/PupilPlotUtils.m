function varargout=PupilPlotUtils(action,varargin)
% Independent Pupil figures; no CBV plotting or CBV model dependencies.
switch lower(action)
 case 'keys'
  varargout{1}={'Contra','Ipsi','Auditory','Whisk_2_to_5','Movement_gt10','AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
 case 'shortlabel'
  switch varargin{1}
   case 'Contra',v='Contra';case 'Ipsi',v='Ipsi';case 'Auditory',v='Auditory';case 'Whisk_2_to_5',v='Whisk 2-5 s';case 'Movement_gt10',v='Movement >10 s';case 'AWAKEtoNREM',v='Awake-NREM';case 'NREMtoAWAKE',v='NREM-Awake';case 'NREMtoREM',v='NREM-REM';case 'REMtoAWAKE',v='REM-Awake';otherwise,v=varargin{1};
  end
  varargout{1}=v;
 case 'data'
  Data=varargin{1};key=varargin{2};idx=0;
  if strcmp(key,'Contra'),D=Data.training;else,idx=find(strcmp({Data.transfers.name},key),1);assert(~isempty(idx),'Condition not found: %s',key);D=Data.transfers(idx).data;end
  varargout{1}=D;varargout{2}=idx;
 case 'figure'
  nr=varargin{1};nc=varargin{2};fig=figure('Color','w','Visible','off','Units','inches','Position',[.25 .25 8 10.3]);tl=tiledlayout(fig,nr,nc,'TileSpacing','compact','Padding','compact');varargout{1}=fig;varargout{2}=tl;
 case 'style'
  ax=varargin{1};set(ax,'FontName','Arial','FontSize',7.5,'Box','off','TickDir','out','LineWidth',.8,'XGrid','off','YGrid','off');axis(ax,'square');
  if isprop(ax,'Toolbar')&&~isempty(ax.Toolbar),ax.Toolbar.Visible='off';end
  for j=1:numel(ax.YAxis),if isprop(ax.YAxis(j),'Exponent'),ax.YAxis(j).Exponent=0;end,end
  yt=yticks(ax);if max(abs(yt))<.01,yticklabels(ax,compose('%.5f',yt));end
 case 'limits'
  ax=varargin{1};t=varargin{2};xlim(ax,[t(1) t(end)]);
 case 'fitlimits'
  ax=varargin{1};t=varargin{2};win=varargin{3};xlim(ax,[max(t(1),win(1)) min(t(end),win(2))]);
 case 'legend'
  ax=varargin{1};tl=varargin{2};lg=legend(ax,'show','Box','off','Orientation','horizontal','FontSize',7,'Interpreter','none');lg.Layout.Tile='south';lg.NumColumns=min(4,numel(lg.String));if isprop(lg,'ItemTokenSize'),lg.ItemTokenSize=[9 6];end
 case 'save'
  fig=varargin{1};folder=varargin{2};name=varargin{3};if ~isfolder(folder),mkdir(folder);end
  ax=findall(fig,'Type','axes');for i=1:numel(ax),PupilPlotUtils('style',ax(i));end
  % Prevent oversized bars when a plot contains only one category.
  for ai=1:numel(ax), bb=findall(ax(ai),'-property','BarWidth'); for bi=1:numel(bb), if isprop(bb(bi),'XData') && numel(unique(bb(bi).XData(isfinite(bb(bi).XData))))==1,bb(bi).BarWidth=.20;end,end,end
  lines=findall(fig,'Type','line');for i=1:numel(lines),lines(i).LineStyle='-';lines(i).Marker='none';end
  lg=findall(fig,'Type','legend');for i=1:numel(lg),lg(i).Box='off';end
  set(fig,'PaperUnits','inches','PaperSize',[8.5 11],'PaperOrientation','portrait','PaperPosition',[.25 .25 8 10.3],'PaperPositionMode','manual','Renderer','painters','RendererMode','manual');
  savefig(fig,fullfile(folder,[name '.fig']));print(fig,fullfile(folder,[name '.pdf']),'-dpdf','-painters');exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',300,'BackgroundColor','white');close(fig);
 otherwise,error('Unknown pupil plot action: %s',action);
end
end
