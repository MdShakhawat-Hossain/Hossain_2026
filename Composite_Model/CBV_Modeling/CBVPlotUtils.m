function varargout=CBVPlotUtils(action,varargin)
% Shared figure utilities; no fitting. Colors are stable for every model.
switch lower(action)
    case 'colors'
        varargout{1}=[.20 .62 .22;.10 .45 .82;.00 .62 .72;.55 .35 .72;.00 .55 .55;.82 .58 .12;.18 .30 .62;.20 .20 .20;.46 .58 .12;.18 .55 .68;.58 .42 .12;.42 .46 .70;.00 .45 .35;.64 .50 .22;.12 .12 .40];
    case 'signalcolors'
        varargout{1}=[.20 .62 .22;.10 .45 .82;.55 .35 .72;.20 .20 .20];
    case 'cbvcolor'
        varargout{1}=[.6350 .0780 .1840];
    case 'keys'
        varargout{1}={'Contra','Ipsi','Auditory','Whisk_2_to_5','Movement_gt10','AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
    case 'label'
        x=varargin{1};
        switch x
            case 'Contra',o='Contralateral stimulation | Fitting data';
            case 'Ipsi',o='Ipsilateral stimulation | Prediction';
            case 'Auditory',o='Auditory stimulation | Prediction';
            case 'Whisk_2_to_5',o='Whisking 2–5 s | Volitional prediction';
            case 'Movement_gt10',o='Movement >10 s | Volitional prediction';
            case 'AWAKEtoNREM',o='Awake to NREM | Prediction';
            case 'NREMtoAWAKE',o='NREM to Awake | Prediction';
            case 'NREMtoREM',o='NREM to REM | Prediction';
            case 'REMtoAWAKE',o='REM to Awake | Prediction';
            otherwise,o=x;
        end
        varargout{1}=o;
    case 'shortlabel'
        x=varargin{1};
        switch x
            case 'Contra',o='Contra fit';
            case 'Ipsi',o='Ipsi stim';
            case 'Auditory',o='Auditory stim';
            case 'Whisk_2_to_5',o='Whisk 2–5 s';
            case 'Movement_gt10',o='Move >10 s';
            case 'AWAKEtoNREM',o='Awake–NREM';
            case 'NREMtoAWAKE',o='NREM–Awake';
            case 'NREMtoREM',o='NREM–REM';
            case 'REMtoAWAKE',o='REM–Awake';
            otherwise,o=x;
        end
        varargout{1}=o;
    case 'data'
        R=varargin{1};key=varargin{2};idx=0;
        if strcmp(key,'Contra'),D=R.training;else,idx=find(strcmp({R.transfers.name},key),1);assert(~isempty(idx),'Missing condition %s',key);D=R.transfers(idx).data;end
        varargout{1}=D;varargout{2}=idx;
    case 'model'
        R=varargin{1};mi=varargin{2};idx=varargin{3};
        if idx==0,yp=R.models(mi).trainPrediction;met=R.models(mi).trainMetrics;parts=R.models(mi).trainParts;
        else,q=R.transfers(idx).models(mi);assert(strcmp(q.status,'TESTED'),'Model %d unavailable for condition %d',mi,idx);yp=q.prediction;met=q.metrics;parts=q.parts;end
        varargout{1}=yp;varargout{2}=met;varargout{3}=parts;
    case 'figure'
        nr=varargin{1};nc=varargin{2};
        fig=figure('Color','w','Visible','off','Units','inches','Position',[.25 .25 8.0 10.3]);
        tl=tiledlayout(fig,nr,nc,'TileSpacing','compact','Padding','compact');
        varargout{1}=fig;varargout{2}=tl;
    case 'style'
        ax=varargin{1};set(ax,'FontName','Arial','FontSize',7,'Box','off','TickDir','out','LineWidth',.8,'XGrid','off','YGrid','off');
        axis(ax,'square');
        if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar),ax.Toolbar.Visible='off';end
        if isprop(ax,'YAxis') && numel(ax.YAxis)==2
            yyaxis(ax,'left');setYDecimal(ax);
            yyaxis(ax,'right');setYDecimal(ax);
        elseif isprop(ax,'YAxis') && numel(ax.YAxis)==1
            setYDecimal(ax);
        end
    case 'limits'
        ax=varargin{1};t=varargin{2};xlim(ax,[t(1) t(end)]);
    case 'fitlimits'
        ax=varargin{1};t=varargin{2};win=varargin{3};xlim(ax,[max(t(1),win(1)) min(t(end),win(2))]);
    case 'zeroyy'
        ax=varargin{1};yyaxis(ax,'left');a=ylim(ax);aa=max(abs(a));if aa==0,aa=1;end;ylim(ax,[-aa aa]);
        yyaxis(ax,'right');b=ylim(ax);bb=max(abs(b));if bb==0,bb=1;end;ylim(ax,[-bb bb]);
    case 'legend'
        tl=varargin{1};ax=varargin{2};
        lg=legend(ax,'show','Box','off','FontSize',6.5,'Orientation','horizontal','Interpreter','none');
        if isprop(lg,'ItemTokenSize'),lg.ItemTokenSize=[10 6];end
        lg.Layout.Tile='south';lg.NumColumns=min(5,numel(lg.String));
    case 'save'
        fig=varargin{1};folder=varargin{2};file=varargin{3};
        if ~isfolder(folder),mkdir(folder);end
        aa=findall(fig,'Type','axes');for i=1:numel(aa),CBVPlotUtils('style',aa(i));end
        % A single category must never occupy most of a square axes.
        for ai=1:numel(aa), bb=findall(aa(ai),'-property','BarWidth'); for bi=1:numel(bb), if isprop(bb(bi),'XData') && numel(unique(bb(bi).XData(isfinite(bb(bi).XData))))==1,bb(bi).BarWidth=.20;end,end,end
        ll=findall(fig,'Type','line');for i=1:numel(ll),if isprop(ll(i),'LineStyle'),ll(i).LineStyle='-';end;if isprop(ll(i),'Marker'),ll(i).Marker='none';end;end
        lg=findall(fig,'Type','legend');for i=1:numel(lg),lg(i).Box='off';if isprop(lg(i),'ItemTokenSize'),lg(i).ItemTokenSize=[10 6];end;end
        set(fig,'PaperUnits','inches','PaperSize',[8.5 11],'PaperOrientation','portrait','PaperPositionMode','manual','PaperPosition',[.25 .25 8.0 10.3]);
        savefig(fig,fullfile(folder,[file '.fig']));
        % PDF: genuine vector graphics via MATLAB Painters (no raster fallback).
        % PNG: independent raster preview only; .fig retains editability.
        set(fig,'Renderer','painters','RendererMode','manual','Color','w');
        print(fig,fullfile(folder,[file '.pdf']),'-dpdf','-painters');
        exportgraphics(fig,fullfile(folder,[file '.png']),'Resolution',300,'BackgroundColor','white');
        close(fig);
    case 'prediction'
        ax=varargin{1};R=varargin{2};key=varargin{3};models=varargin{4};dual=varargin{5};
        cols=CBVPlotUtils('colors');cbv=CBVPlotUtils('cbvcolor');[D,idx]=CBVPlotUtils('data',R,key);hold(ax,'on');
        hh=gobjects(1,numel(models)+1);
        if dual
            assert(numel(models)==1,'Dual prediction axes require one model.');
            yyaxis(ax,'left');hh(1)=plot(ax,D.time,D.CBV,'Color',cbv,'LineWidth',1.6,'LineStyle','-','DisplayName','Obs CBV');ylabel(ax,'Observed CBV');ax.YAxis(1).Color=cbv;
            [yp,~]=CBVPlotUtils('model',R,models(1),idx);yyaxis(ax,'right');hh(2)=plot(ax,D.time,yp,'Color',cols(models(1),:),'LineWidth',1.5,'LineStyle','-','DisplayName',R.models(models(1)).name);ylabel(ax,'Predicted CBV');ax.YAxis(2).Color=cols(models(1),:);
            CBVPlotUtils('zeroyy',ax);
        else
            hh(1)=plot(ax,D.time,D.CBV,'Color',cbv,'LineWidth',1.7,'LineStyle','-','DisplayName','Obs CBV');
            for j=1:numel(models),[yp,~]=CBVPlotUtils('model',R,models(j),idx);hh(j+1)=plot(ax,D.time,yp,'LineWidth',1.35,'LineStyle','-','Color',cols(models(j),:),'DisplayName',R.models(models(j)).name);end
            ylabel(ax,'CBV');
        end
        xlabel(ax,'Time (s)');title(ax,CBVPlotUtils('label',key),'FontSize',8,'FontWeight','normal');
        if idx==0,CBVPlotUtils('fitlimits',ax,D.time,R.cfg.fitWindowSec);else,CBVPlotUtils('limits',ax,D.time);end
        CBVPlotUtils('style',ax);varargout{1}=hh;
    case 'inputs'
        ax=varargin{1};D=varargin{2};ids=varargin{3};target=varargin{4};
        sg={'NE','ACh','CaMKIIa','Pupil'};sc=CBVPlotUtils('signalcolors');cbv=CBVPlotUtils('cbvcolor');
        yyaxis(ax,'left');hold(ax,'on');if strcmp(target,'CBV'),targetCol=cbv;else,targetCol=[0 0 0];end
        h=gobjects(1,numel(ids)+1);h(1)=plot(ax,D.time,D.(target),'Color',targetCol,'LineWidth',1.7,'LineStyle','-','DisplayName',strrep(target,'_NEACh',''));ylabel(ax,strrep(target,'_NEACh',''));ax.YAxis(1).Color=targetCol;
        yyaxis(ax,'right');hold(ax,'on');for j=1:numel(ids),i=ids(j);h(j+1)=plot(ax,D.time,D.(sg{i}),'Color',sc(i,:),'LineWidth',1.25,'LineStyle','-','DisplayName',sg{i});end
        ylabel(ax,'Predictors');ax.YAxis(2).Color=[.25 .25 .25];xlabel(ax,'Time (s)');CBVPlotUtils('zeroyy',ax);CBVPlotUtils('limits',ax,D.time);CBVPlotUtils('style',ax);varargout{1}=h;
    case 'kernels'
        ax=varargin{1};R=varargin{2};models=varargin{3};sc=CBVPlotUtils('signalcolors');sg={'NE','ACh','CaMKIIa','Pupil'};hold(ax,'on');
        for mi=models
            m=R.models(mi);
            for id=m.keys
                h=m.kernels.(sg{id})(:);t=(0:numel(h)-1)'/R.cfg.fs;
                if numel(models)>1,nm=[m.name ': ' sg{id}];else,nm=sg{id};end
                plot(ax,t,h,'Color',sc(id,:),'LineWidth',1.4,'LineStyle','-','DisplayName',nm);
            end
        end
        xlim(ax,[0 R.cfg.kernelLengthSec]);xticks(ax,0:1:R.cfg.kernelLengthSec);xtickangle(ax,0);
        xlabel(ax,'Lag (s)');ylabel(ax,'Fitted kernel');CBVPlotUtils('style',ax);
    otherwise,error('Unknown plot action %s',action);
end
end

function setYDecimal(ax)
yr=ylim(ax);mx=max(abs(yr));
if mx>=100,fmt='%.0f';elseif mx>=10,fmt='%.1f';elseif mx>=1,fmt='%.2f';elseif mx>=.01,fmt='%.3f';elseif mx>=.001,fmt='%.4f';else,fmt='%.6f';end
if strcmp(ax.YTickLabelMode,'auto'),ytickformat(ax,fmt);end
for ii=1:numel(ax.YAxis),if isprop(ax.YAxis(ii),'Exponent'),ax.YAxis(ii).Exponent=0;end,end
end
