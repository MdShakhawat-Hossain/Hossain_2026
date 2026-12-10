function varargout = NEACH_Figures(mode,varargin)
% Entry point for paper figures, whole-trial figures and optional QC.
% Each former plotting utility is now local to this file.
switch lower(char(mode))
 case 'paper'
    paperFiguresInternal(varargin{:});
 case 'wholetrial'
    wholeTrialFiguresInternal(varargin{:});
 case 'summary'
    if nargout>0, [varargout{1:nargout}]=wholeTrialSummaryInternal(varargin{:});
    else, wholeTrialSummaryInternal(varargin{:}); end
 case 'selectedwindowaudit'
    if nargout>0, [varargout{1:nargout}]=selectedWindowAuditInternal(varargin{:});
    else, selectedWindowAuditInternal(varargin{:}); end
 case 'extremeqc'
    if nargout>0, [varargout{1:nargout}]=extremeQCInternal(varargin{:});
    else, extremeQCInternal(varargin{:}); end
 otherwise
    error('Unknown figure/QC operation: %s',char(mode));
end
end

function paperFiguresInternal(A,ids,outDir)
if ~isfolder(outDir), mkdir(outDir); end

%% USER AXIS LIMITS
cfg.figure1.useManual = true;
cfg.figure1.x = [-5 15];
cfg.figure1.cbv = [-0.35 0.5];
cfg.figure1.neACh = [-3 4];

cfg.supp1.x = [-5 15];
cfg.supp1.NE = [-1 5];
cfg.supp1.ACh = [-1 5];
cfg.supp1.CBV_RH = [-0.8 0.8];
cfg.supp1.CBV_LH = [-0.8 0.8];

conds = {'Contra','Ipsi','Auditory'};
red=[0.85 0.10 0.10]; green=[0.4660 0.6740 0.1880]; blue=[0 0.4470 0.7410];

condOrder = {'Auditory','Ipsi','Contra'};
condCols.Auditory.line = [0.45 0.45 0.45]; condCols.Auditory.fill = [0.84 0.84 0.84];
condCols.Ipsi.line     = [0.91 0.50 0.20]; condCols.Ipsi.fill     = [0.98 0.87 0.76];
condCols.Contra.line   = [0.25 0.62 0.95]; condCols.Contra.fill   = [0.82 0.91 0.98];

%% Figure 1
[xF1,fig1Data,fig1Lims] = collectFigure1Data(A,ids,conds,cfg);
f=paperFig(); t=tiledlayout(f,3,1,'Padding','compact','TileSpacing','compact');
for i=1:3
    plotCombined(nexttile(t),xF1,fig1Data(i),conds{i},red,green,blue,fig1Lims);
end
savePaper(f,t,'Figure 1 | Combined sensory-evoked responses','Figure_1_CombinedResponses',outDir);

%% Supplement 1
f=paperFig(); t=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
plotIndividual(nexttile(t),A,ids,'NE','RH',condOrder,condCols,cfg.supp1.NE,cfg.supp1.x);
plotIndividual(nexttile(t),A,ids,'ACh','LH',condOrder,condCols,cfg.supp1.ACh,cfg.supp1.x);
plotIndividual(nexttile(t),A,ids,'CBV_RH','RH',condOrder,condCols,cfg.supp1.CBV_RH,cfg.supp1.x);
plotIndividual(nexttile(t),A,ids,'CBV_LH','LH',condOrder,condCols,cfg.supp1.CBV_LH,cfg.supp1.x);
savePaper(f,t,'Supplement 1 | Separate response profiles','Supplement_1_AnimalResponses',outDir);

%% Supplement 2 and 3: lag-window correlations
for ci=1:numel(conds)
    cond=conds{ci};
    plotWindowFigure(A,ids,outDir,'StimLagWindowSpearman',cond, ...
        ['Supplement_2_Sensory_' cond '_LagWindowSpearman'],['Sensory ' cond]);
end
plotWindowFigure(A,ids,outDir,'WhiskLagWindowSpearman','Whisking', ...
    'Supplement_3_Whisking_LagWindowSpearman','Volitional whisking');

%% Supplement 4 and 5: lag/window diagnostics
for ci=1:numel(conds)
    cond=conds{ci};
    plotLagDiagnostics(A,ids,outDir,'StimLagWindowSpearman',cond, ...
        ['Supplement_4_Sensory_' cond '_LagDiagnostics'],['Sensory ' cond ' lag diagnostics']);
end
plotLagDiagnostics(A,ids,outDir,'WhiskLagWindowSpearman','Whisking', ...
    'Supplement_5_Whisking_LagDiagnostics','Whisking lag and window diagnostics');
end

%% --- general helpers ---
function f=paperFig()
f=figure('Visible','off','Color','w','Units','inches','Position',[0.5 0.5 8.5 11],'Renderer','painters');
end
function savePaper(f,tl,heading,stub,path)
title(tl,heading,'FontName','Arial','FontSize',14,'FontWeight','bold');
set(f,'PaperUnits','inches','PaperSize',[8.5 11],'PaperOrientation','portrait', ...
    'PaperPositionMode','manual','PaperPosition',[0 0 8.5 11]);
savefig(f,fullfile(path,[stub '.fig']));
print(f,fullfile(path,[stub '.pdf']),'-dpdf','-painters');
print(f,fullfile(path,[stub '.png']),'-dpng','-r300');
close(f);
end
function paperStyle(ax)
set(ax,'FontName','Arial','FontSize',10,'Box','off','TickDir','out','LineWidth',0.9,'TickLength',[0.013 0.013]);
axis(ax,'square');
end
function stimBand(ax)
yl=ylim(ax);
patch(ax,[0 1 1 0],[yl(1) yl(1) yl(2) yl(2)],[0.82 0.82 0.82],'FaceAlpha',0.22,'EdgeColor','none','HandleVisibility','off');
xline(ax,0,'-','Color',[0.45 0.45 0.45],'LineWidth',0.9,'HandleVisibility','off');
xline(ax,1,'-','Color',[0.45 0.45 0.45],'LineWidth',0.9,'HandleVisibility','off');
end

%% --- data access ---
function [F,ok] = feature(A,id,module,sig,hem,cond)
F=[]; ok=false;
if ~isfield(A,id) || ~isfield(A.(id),module), return; end
R=A.(id).(module); if ~isfield(R,'panels'), return; end
keys=fieldnames(R.panels);
for j=1:numel(keys)
    D=R.panels.(keys{j});
    if ~isfield(D,'condition') || ~strcmpi(D.condition,cond), continue; end
    if ~isfield(D,'hemisphere'), continue; end
    if isnumeric(D.hemisphere), matched = D.hemisphere==(1+strcmp(hem,'LH')); else, matched = strcmpi(D.hemisphere,hem); end
    if ~matched, continue; end
    if isfield(D,'signals') && isfield(D.signals,sig), F=D.signals.(sig); ok=true; return; end
end
end
function [x,Y] = population(A,ids,sig,hem,cond)
x=linspace(-5,15,601); Y=nan(numel(ids),numel(x));
if strcmp(sig,'NE'), mod='NEDynamics'; elseif strcmp(sig,'ACh'), mod='PupilCoupling'; else, mod='CBVPhases'; end
for m=1:numel(ids)
    [D,ok]=feature(A,ids{m},mod,sig,hem,cond);
    if ~ok || ~isfield(D,'template') || isempty(D.template), continue; end
    t=double(D.time(:)); y=double(D.template(:)); v=isfinite(t)&isfinite(y); if nnz(v)<4, continue; end
    tt=t(v); yy=y(v); [tt,ix]=unique(tt); yy=yy(ix); Y(m,:)=interp1(tt,yy,x,'linear',NaN);
end
end
function [x,D,lims] = collectFigure1Data(A,ids,conds,cfg)
D=struct('B',[],'N',[],'C',[]);
for i=1:numel(conds)
    [x,R1]=population(A,ids,'CBV_RH','RH',conds{i}); [~,R2]=population(A,ids,'CBV_LH','LH',conds{i});
    [~,N]=population(A,ids,'NE','RH',conds{i}); [~,C]=population(A,ids,'ACh','LH',conds{i});
    D(i).B=mean(cat(3,R1,R2),3,'omitnan'); D(i).N=N; D(i).C=C;
end
lims.x=cfg.figure1.x; lims.left=cfg.figure1.cbv; lims.right=cfg.figure1.neACh;
end

%% --- figure 1 ---
function plotCI(ax,x,Y,color)
Neff=sum(~isnan(Y),1);mu=mean(Y,1,'omitnan');SD=std(Y,0,1,'omitnan');
SEM=SD./sqrt(max(Neff,1));tcrit=tinv(0.975,max(Neff-1,1));
tcrit(Neff<2)=NaN;CI95=tcrit.*SEM;lo=mu-CI95;hi=mu+CI95;
v=Neff>=2 & isfinite(lo) & isfinite(hi);
if nnz(v)>2, fill(ax,[x(v) fliplr(x(v))],[lo(v) fliplr(hi(v))],color,'FaceAlpha',0.15,'EdgeColor','none','HandleVisibility','off'); end
plot(ax,x,mu,'-','Color',color,'LineWidth',1.9,'HandleVisibility','off');
end
function plotCombined(ax,x,D,cond,red,green,blue,lims)
hold(ax,'on'); yyaxis(ax,'left'); plotCI(ax,x,D.B,red); ylabel(ax,'CBV \DeltaF/F (%)'); set(ax,'YColor',red,'YLim',lims.left); stimBand(ax);
yyaxis(ax,'right'); plotCI(ax,x,D.N,green); plotCI(ax,x,D.C,blue); ylabel(ax,'NE / ACh \DeltaF/F (%)'); set(ax,'YColor',green,'YLim',lims.right);
xlim(ax,lims.x); xlabel(ax,'Time (s)'); title(ax,[cond ' stimulation'],'FontWeight','bold');
h1=plot(ax,NaN,NaN,'-','Color',red,'LineWidth',1.8); h2=plot(ax,NaN,NaN,'-','Color',green,'LineWidth',1.8); h3=plot(ax,NaN,NaN,'-','Color',blue,'LineWidth',1.8);
legend(ax,[h1 h2 h3],{'CBV combined','NE','ACh'},'Box','off','Orientation','horizontal','Location','southoutside','FontSize',9); paperStyle(ax);
end

%% --- supplement 1 ---
function plotIndividual(ax,A,ids,sig,hem,condOrder,condCols,yLim,xLim)
hold(ax,'on'); xlim(ax,xLim); ylim(ax,yLim); stimBand(ax);
for kk=1:numel(condOrder)
    cond=condOrder{kk}; [x,Y]=population(A,ids,sig,hem,cond); fillCol=condCols.(cond).fill;
    for jj=1:size(Y,1)
        if any(isfinite(Y(jj,:))), plot(ax,x,Y(jj,:),'-','Color',fillCol,'LineWidth',0.7,'HandleVisibility','off'); end
    end
end
for kk=1:numel(condOrder)
    cond=condOrder{kk}; [x,Y]=population(A,ids,sig,hem,cond); if ~any(isfinite(Y(:))), continue; end
    plot(ax,x,mean(Y,1,'omitnan'),'-','Color',condCols.(cond).line,'LineWidth',2.2,'DisplayName',cond);
end
xlim(ax,xLim); ylim(ax,yLim); xlabel(ax,'Time (s)'); ylabel(ax,strrep(sig,'_',' ')); title(ax,strrep(sig,'_',' '),'FontWeight','bold');
legend(ax,'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8); paperStyle(ax);
end

%% --- lag-window scatter summary ---
function plotWindowFigure(A,ids,outDir,module,condWanted,stub,heading)
if strcmpi(condWanted,'Whisking')
 labels={'NE at whisk onset','NE sustained whisking','ACh at whisk onset','ACh sustained whisking'};
 keys={'WhiskOnset_NE','WhiskSustained_NE','WhiskOnset_ACh','WhiskSustained_ACh'};
else
 labels={'Early NE vs initial CBV','NE trough vs CBV hyperemia','Late NE vs CBV undershoot','Initial ACh vs CBV rise','Sustained ACh vs CBV rise'};
 keys={'EarlyNE_Dip','NETrough_Hyperemia','LateNE_Undershoot','InitialACh_Hyperemia','SustainedACh_Hyperemia'};
end
colors=lines(max(6,numel(ids))); nComp=numel(keys); summaryN=zeros(nComp,1); summaryMed=nan(nComp,1); summaryP=nan(nComp,1);
f=paperFig(); tl=tiledlayout(f,3,2,'Padding','compact','TileSpacing','compact');
for j=1:nComp
    ax=nexttile(tl,j); hold(ax,'on'); anyData=false;
    for k=1:numel(ids)
        [x,y,r]=getWindowXY(A,ids{k},module,condWanted,keys{j});
        if numel(x)<5, continue; end
        anyData=true;
        scatter(ax,x,y,12,'MarkerFaceColor',colors(k,:),'MarkerEdgeColor','none','MarkerFaceAlpha',0.40,'HandleVisibility','off');
        if isfinite(r) && numel(unique(x))>2
            pp=robustLineMedianSlope(x,y); xx=linspace(prctile(x,5),prctile(x,95),40); plot(ax,xx,pp(1)+pp(2)*xx,'-','Color',colors(k,:),'LineWidth',1.4,'HandleVisibility','off');
        end
    end
    xlabel(ax,'Neuromodulator trial mean'); ylabel(ax,'Lag-adjusted CBV trial mean'); title(ax,labels{j},'FontSize',10,'FontWeight','bold'); paperStyle(ax);
    if ~anyData, text(ax,0.5,0.5,'No valid data','Units','normalized','HorizontalAlignment','center'); end
end
ax=nexttile(tl,6); hold(ax,'on');
for j=1:nComp
    rr=nan(1,numel(ids));
    for k=1:numel(ids)
        [~,~,rr(k)] = getWindowXY(A,ids{k},module,condWanted,keys{j});
        if isfinite(rr(k))
            scatter(ax,j+(k-(numel(ids)+1)/2)*0.045,rr(k),24,'filled','MarkerFaceColor',colors(k,:),'MarkerEdgeColor','none');
        end
    end
    rr=rr(isfinite(rr)); summaryN(j)=numel(rr);
    if ~isempty(rr), summaryMed(j)=median(rr); summaryP(j)=exactSignFlipP(rr); plot(ax,[j-0.22 j+0.22],[summaryMed(j) summaryMed(j)],'k-','LineWidth',1.8); end
end
plot(ax,[0.5 nComp+0.5],[0 0],'-','Color',[.6 .6 .6]); xlim(ax,[0.5 nComp+0.5]); ylim(ax,[-1 1]); xticks(ax,1:nComp);
if strcmpi(condWanted,'Whisking'), xticklabels(ax,{'NE-O','NE-S','ACh-O','ACh-S'});
else, xticklabels(ax,{'NE-E','NE-T','NE-L','ACh-I','ACh-S'}); end
ax.XTickLabelRotation=25; ylabel(ax,'Within-mouse Spearman \rho'); title(ax,'Across-mouse summary','FontSize',10); paperStyle(ax);
T=table(string(keys(:)),summaryN,summaryMed,summaryP,'VariableNames',{'Comparison','N_Animals','Median_SpearmanRho','SignFlip_P_TwoSided'});
writetable(T,fullfile(outDir,[stub '_AnimalStatistics.csv']));
writeAuditCSV(A,ids,module,condWanted,keys,outDir,stub);
savePaper(f,tl,[heading ' | lag-matched trial measurements'],stub,outDir);
end
function [x,y,r]=getWindowXY(A,id,module,condWanted,key)
x=[]; y=[]; r=NaN;
if ~isfield(A,id)||~isfield(A.(id),module), return; end
R=A.(id).(module); if ~isfield(R,'panels'), return; end
pn=fieldnames(R.panels);
for i=1:numel(pn)
    D=R.panels.(pn{i});
    if ~isfield(D,'condition') || ~strcmpi(D.condition,condWanted), continue; end
    if ~isfield(D,'comparisons'), continue; end
    if endsWith(key,'_NE'), keyLocal=key(1:end-3); side='RH';
    elseif endsWith(key,'_ACh'), keyLocal=key(1:end-4); side='LH';
    else, keyLocal=key; side=char('RH'); end
    if ~isfield(D.comparisons,char(keyLocal)), continue; end
    if startsWith(key,'Whisk') && ~strcmpi(D.hemisphere,side), continue; end
    C=D.comparisons.(char(keyLocal)); if ~isfield(C,'detected') || ~C.detected, continue; end
    x=C.x(:); y=C.y(:); r=C.r; return;
end
end
function p=exactSignFlipP(v)
v=v(:); n=numel(v); if n<2, p=NaN; return; end
obs=abs(mean(v)); samples=zeros(2^n,1);
for k=0:(2^n-1)
    signs=ones(n,1); for j=1:n, if bitget(k,j), signs(j)=-1; end, end
    samples(k+1)=abs(mean(v.*signs));
end
p=mean(samples>=obs-1e-12);
end

%% --- lag/window diagnostics ---
function plotLagDiagnostics(A,ids,outDir,module,condWanted,stub,heading)
% Keep only two scientific lag curves; the busy windows/width panels removed.
f=paperFig();tl=tiledlayout(f,2,1,'Padding','compact','TileSpacing','compact');
plotLagCurvePanel(nexttile(tl,1),A,ids,module,condWanted,'NE','RH');
plotLagCurvePanel(nexttile(tl,2),A,ids,module,condWanted,'ACh','LH');
savePaper(f,tl,heading,stub,outDir);
end

function plotLagCurvePanel(ax,A,ids,module,condWanted,nm,hem)
hold(ax,'on'); colors=lines(max(6,numel(ids))); anyData=false;
for k=1:numel(ids)
    D=paperGetPanel(A,ids{k},module,condWanted,hem);
    if isempty(D), continue; end
    if isfield(D,'fullLagGrid') && ~isempty(D.fullLagGrid)
        lg=D.fullLagGrid; yy=D.fullLagScore;
    elseif isfield(D,'lagGrid')
        lg=D.lagGrid; yy=D.lagScore;
    else, continue; end
    plot(ax,lg,yy,'-','Color',colors(k,:),'LineWidth',1.4,'DisplayName',ids{k});
    if isfield(D,'lagSeconds') && isfinite(D.lagSeconds)
        score=interp1(lg,yy,D.lagSeconds,'linear',NaN);
        plot(ax,D.lagSeconds,score,'o','Color',colors(k,:), ...
            'MarkerFaceColor',colors(k,:),'MarkerSize',4,'HandleVisibility','off');
    end
    anyData=true;
end
% NE searches only nonnegative lags; ACh searches both signs.
if ~strcmpi(nm,'NE'),xline(ax,-5,'-','Color',[.78 .78 .78],'HandleVisibility','off');end
xline(ax,5,'-','Color',[.78 .78 .78],'HandleVisibility','off');
xline(ax,0,'-','Color',[.45 .45 .45],'HandleVisibility','off');
yline(ax,0,'-','Color',[.7 .7 .7],'HandleVisibility','off');
xlabel(ax,'Lag (s): positive = NM leads CBV'); ylabel(ax,'Signed correlation r');
title(ax,[nm ' - CBV full cross-correlation'],'FontWeight','bold');
ylim(ax,[-1 1]); xlim(ax,[-10 10]); paperStyle(ax);
if anyData, legend(ax,'Location','southoutside','NumColumns',3,'Box','off','FontSize',7);
else, text(ax,.5,.5,'No valid xcorr','Units','normalized','HorizontalAlignment','center');end
end

function paperPlotWindowPanel(ax,A,ids,module,condWanted,nm,hem)
% Overlaid filtered NM and CBV (CBV normalized for display), plus NM and CBV windows.
hold(ax,'on'); colors=lines(max(6,numel(ids))); anyData=false;
for k=1:numel(ids)
    D=paperGetPanel(A,ids{k},module,condWanted,hem);
    if isempty(D) || ~isfield(D,'nmFiltered'), continue; end
    if strcmpi(condWanted,'Whisking'), comps={'WhiskOnset','WhiskSustained'};
    elseif strcmpi(nm,'NE'), comps={'EarlyNE_Dip','NETrough_Hyperemia','LateNE_Undershoot'};
    else, comps={'InitialACh_Hyperemia','SustainedACh_Hyperemia'}; end
    yyaxis(ax,'left');
    plot(ax,D.time,D.nmFiltered,'-','Color',colors(k,:),'LineWidth',1.1,'HandleVisibility','off');
    yyaxis(ax,'right');
    plot(ax,D.time,D.cbvFiltered,'-','Color',0.55+0.45*colors(k,:),'LineWidth',0.85,'HandleVisibility','off');
    yyaxis(ax,'left');
    for j=1:numel(comps)
        if ~isfield(D.comparisons,comps{j}), continue; end
        C=D.comparisons.(comps{j});
        if all(isfinite(C.nmWindow))
            yl=ylim(ax); patch(ax,[C.nmWindow(1) C.nmWindow(2) C.nmWindow(2) C.nmWindow(1)], ...
                [yl(1) yl(1) yl(2) yl(2)],colors(k,:),'FaceAlpha',0.055,'EdgeColor','none','HandleVisibility','off');
            anyData=true;
        end
        if all(isfinite(C.cbvWindow))
            yyaxis(ax,'right'); yl=ylim(ax);
            patch(ax,[C.cbvWindow(1) C.cbvWindow(2) C.cbvWindow(2) C.cbvWindow(1)], ...
                [yl(1) yl(1) yl(2) yl(2)],colors(k,:),'FaceAlpha',0.04, ...
                'EdgeColor',colors(k,:),'LineStyle','-','LineWidth',0.45,'HandleVisibility','off');
            yyaxis(ax,'left');
        end
    end
end
xlabel(ax,'Time (s)'); yyaxis(ax,'left'); ylabel(ax,[nm ' (filtered)']);
yyaxis(ax,'right'); ylabel(ax,'CBV (filtered)');
title(ax,[nm ' and CBV selected windows'],'FontWeight','bold'); xlim(ax,[-1 7]); paperStyle(ax);
if ~anyData, text(ax,0.5,0.5,'No valid windows','Units','normalized','HorizontalAlignment','center'); end
end
function plotWindowWidthSummary(ax,A,ids,module,condWanted,nm,hem)
hold(ax,'on'); colors=lines(max(6,numel(ids)));
if strcmpi(condWanted,'Whisking'), comps={'WhiskOnset','WhiskSustained'}; labs={'Onset','Sustained'};
elseif strcmpi(nm,'NE'), comps={'EarlyNE_Dip','NETrough_Hyperemia','LateNE_Undershoot'}; labs={'Early','Trough','Late'};
else, comps={'InitialACh_Hyperemia','SustainedACh_Hyperemia'}; labs={'Initial','Sustained'}; end
for j=1:numel(comps)
    widths=[]; centers=[];
    for k=1:numel(ids)
        D=paperGetPanel(A,ids{k},module,condWanted,hem);
        if isempty(D) || ~isfield(D,'comparisons') || ~isfield(D.comparisons,comps{j}), continue; end
        C=D.comparisons.(comps{j});
        if isfield(C,'windowSec') && isfinite(C.windowSec) && isfield(C,'nmTime') && isfinite(C.nmTime)
            widths(end+1)=C.windowSec; centers(end+1)=C.nmTime; %#ok<AGROW>
            scatter(ax,j, C.windowSec, 25, 'filled', 'MarkerFaceColor', colors(k,:), 'MarkerEdgeColor','none');
        end
    end
    if ~isempty(widths)
        plot(ax,[j-0.18 j+0.18],[median(widths) median(widths)],'k-','LineWidth',1.6);
    end
end
xlim(ax,[0.5 numel(comps)+0.5]); xticks(ax,1:numel(comps)); xticklabels(ax,labs); ylabel(ax,'NE/ACh window (s)'); title(ax,[nm ' window widths'],'FontWeight','bold'); paperStyle(ax);
end
function D=paperGetPanel(A,id,module,condWanted,hem)
D=[]; if ~isfield(A,id)||~isfield(A.(id),module), return; end
R=A.(id).(module); if ~isfield(R,'panels'), return; end
pn=fieldnames(R.panels);
for i=1:numel(pn)
    X=R.panels.(pn{i}); if ~isfield(X,'condition')||~strcmpi(X.condition,condWanted), continue; end
    if ~isfield(X,'hemisphere'), continue; end
    if isnumeric(X.hemisphere), ok = X.hemisphere==(1+strcmp(hem,'LH')); else, ok = strcmpi(X.hemisphere,hem); end
    if ok, D=X; return; end
end
end

function writeAuditCSV(A,ids,module,condWanted,keys,outDir,stub)
% One row per animal and target comparison, INCLUDING non-detections.
rows=cell(0,10);
for k=1:numel(ids)
 for j=1:numel(keys)
  key=keys{j}; x=[]; y=[]; r=NaN; n=0; reason='missing_panel'; lag=NaN; nmWindow=[NaN NaN]; cbvWindow=[NaN NaN];
  if endsWith(key,'_NE'),side='RH';localKey=string(key(1:end-3));
  elseif endsWith(key,'_ACh'),side='LH';localKey=string(key(1:end-4));
  elseif startsWith(key,'InitialACh')||startsWith(key,'SustainedACh'),side='LH';localKey=string(key);
  else, side='RH';localKey=string(key); end
  D=paperGetPanel(A,ids{k},module,condWanted,side);
  if ~isempty(D)
   lag=D.lagSeconds;reason='missing_comparison';
   if isfield(D,'comparisons')&&isfield(D.comparisons,char(localKey))
    C=D.comparisons.(char(localKey)); n=C.n;r=C.r;
    nmWindow=C.nmWindow;cbvWindow=C.cbvWindow;
    if C.detected,reason='ok';else,reason='not_detected_or_invalid_window';end
   end
  end
  rows(end+1,:)={string(ids{k}),string(condWanted),string(key),n,r,lag,nmWindow(1),nmWindow(2),cbvWindow(1),cbvWindow(2)}; %#ok<AGROW>
 end
end
T=cell2table(rows,'VariableNames',{'Animal','Condition','Comparison','N_Trials','SpearmanRho','LagSeconds','NMStart','NMEnd','CBVStart','CBVEnd'});
writetable(T,fullfile(outDir,[stub '_AllComparisons.csv']));
end


function wholeTrialFiguresInternal(A,ids,outDir,varargin)
% Compact US Letter portrait figures from WholeTrialAnalysis results.
% Intentionally leaves Figure_1_CombinedResponses and Supplement_1_AnimalResponses unchanged.
p=inputParser;
addParameter(p,'rasterAnimals',ids);
addParameter(p,'showWhisk',true);
addParameter(p,'scatterRateHz',10,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'plotXCorrDiagnostics',false);
addParameter(p,'plotScatterHeatmaps',false);
addParameter(p,'plotComponentScatter',true);
addParameter(p,'plotResponseClasses',true);addParameter(p,'plotClassConditionedScatter',true);
addParameter(p,'componentOutlierMAD',3.5);
parse(p,varargin{:});o=p.Results;
if ~isfolder(outDir),mkdir(outDir);end
% Only rewrite expanded PDF when companion pages were requested.
if o.plotScatterHeatmaps || o.plotComponentScatter || o.plotResponseClasses
    fig1Original=fullfile(outDir,'Figure_1_CombinedResponses.pdf');
    fig1Expanded=fullfile(outDir,'Figure_1_Expanded.pdf');
    if isfile(fig1Original),copyfile(fig1Original,fig1Expanded);end
end
conds={'Contra','Ipsi','Auditory'};
if o.showWhisk,conds{end+1}='Whisking';end
for ci=1:numel(conds)
    cond=conds{ci};
    % Companion to Figure 1: unaveraged pointwise fluorescence pairs + rasters.
    if o.plotScatterHeatmaps
        makePointScatter(A,ids,cond,outDir,o.scatterRateHz);
        makeRasters(A,o.rasterAnimals,cond,outDir);
    end
    if strcmp(cond,'Contra') && o.plotComponentScatter
       makeComponentScatter(A,ids,outDir,o.componentOutlierMAD);
    end
    % Separate properties: held-out full xcorr + trial shuffle controls.
    if o.plotXCorrDiagnostics, makeXCorr(A,ids,cond,outDir); end
    if o.plotResponseClasses, makeClasses(A,ids,cond,outDir); end
    if o.plotClassConditionedScatter,makeClassConditionedScatter(A,ids,cond,outDir);end
end
end

function P=getPanel(A,id,hem,cond)
P=[];
if ~isfield(A,id)||~isfield(A.(id),'WholeTrial'),return;end
S=A.(id).WholeTrial;if ~isfield(S,'panels'),return;end
key=matlab.lang.makeValidName([hem '_' cond]);
if isfield(S.panels,key),P=S.panels.(key);if ~isfield(P,'qc')||~isfield(P.qc,'artifactExcluded'),P=[];end;end
end
function f=letterFig()
f=figure('Visible','off','Color','w','Units','inches','Position',[0 0 8.5 11],'Renderer','painters');
end
function savePage(f,tl,heading,outDir,stub)
title(tl,heading,'FontName','Arial','FontSize',13,'FontWeight','bold');
set(f,'PaperUnits','inches','PaperSize',[8.5 11],'PaperOrientation','portrait','PaperPositionMode','manual','PaperPosition',[0 0 8.5 11]);
savefig(f,fullfile(outDir,[stub '.fig']));
print(f,fullfile(outDir,[stub '.pdf']),'-dpdf','-painters');
print(f,fullfile(outDir,[stub '.png']),'-dpng','-r300');
close(f);
end
function appendFigure1(f,outDir)
% Append a full-size companion page to the preserved Figure 1 PDF.
pdf=fullfile(outDir,'Figure_1_Expanded.pdf');
if ~isfile(pdf),return;end
try
   exportgraphics(f,pdf,'ContentType','vector','Append',true);
catch ME
   warning('Unable to append Figure 1 companion page: %s',ME.message);
end
end
function style(ax)
set(ax,'FontName','Arial','FontSize',9,'Box','off','LineWidth',0.9,'TickDir','out');axis(ax,'square');
end
function note(ax,str)
text(ax,.98,.97,str,'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top', ...
    'BackgroundColor','w','Margin',2,'FontName','Arial','FontSize',8,'Color',[.2 .2 .2]);
end
function [x,y,nTrials]=rawPoints(A,ids,hem,cond,lagged,targetHz)
% Matched pointwise trial samples, temporally compressed to targetHz.
% Each pair is averaged over the SAME nonoverlapping time block.
x=[];y=[];nTrials=0;
for m=1:numel(ids)
    P=getPanel(A,ids{m},hem,cond);
    if isempty(P)||~isfield(P,'qc')||~isfield(P.qc,'artifactExcluded'),continue;end
    t=P.time(:)'; fs=1/median(diff(t));
    originalTimes=find(t>=0 & t<=7);
    block=max(1,round(fs/targetHz));
    for j=1:P.nTrials
       if P.qc.artifactExcluded(j),continue;end
       if lagged
          lag=P.fullXCorr.heldoutLag(j);
          if ~isfinite(lag),continue;end
       else
          lag=0;
       end
       src=originalTimes(t(originalTimes)+lag>=0 & t(originalTimes)+lag<=7);
       if numel(src)<block,continue;end
       a=P.nmTrials(j,src);
       b=interp1(t,P.cbvTrials(j,:),t(src)+lag,'linear',NaN);
       % Nonoverlapping moving-mean blocks avoid repeated correlated dots.
       nn=floor(numel(src)/block);
       a=reshape(a(1:nn*block),block,nn);
       b=reshape(b(1:nn*block),block,nn);
       valid=all(isfinite(a),1)&all(isfinite(b),1);
       if ~any(valid),continue;end
       aa=mean(a(:,valid),1); bb=mean(b(:,valid),1);
       x=[x;aa(:)];y=[y;bb(:)];nTrials=nTrials+1; %#ok<AGROW>
    end
end
end
function makePointScatter(A,ids,cond,outDir,targetHz)
f=letterFig();tl=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
settings={'RH',false,'NE vs CBV RH | zero lag';'LH',false,'ACh vs CBV LH | zero lag'; ...
          'RH',true,'NE vs CBV RH | held-out lag';'LH',true,'ACh vs CBV LH | held-out lag'};
for k=1:4
    ax=nexttile(tl,k);hold(ax,'on');
    [x,y,ntr]=rawPoints(A,ids,settings{k,1},cond,settings{k,2},targetHz);
    if ~isempty(x)
       scatter(ax,x,y,7,'filled','MarkerFaceColor',[.22 .22 .22], ...
           'MarkerFaceAlpha',.12,'MarkerEdgeColor','none','HandleVisibility','off');
    else
       text(ax,.5,.5,'No valid paired trials','Units','normalized','HorizontalAlignment','center');
    end
    xlabel(ax,'Neuromodulator \DeltaF/F (%)');ylabel(ax,'CBV \DeltaF/F (%)');
    title(ax,settings{k,3},'FontWeight','bold','FontSize',10);
    style(ax);
    % Keep count OUTSIDE the data cloud.
    subtitle(ax,sprintf('n = %d time pairs from %d trials | %.0f Hz',numel(x),ntr,targetHz), ...
        'FontSize',8);
end
if strcmp(cond,'Contra'),appendFigure1(f,outDir);end
savePage(f,tl,['Figure 1 companion | ' cond ' | temporally binned pointwise scatter'], ...
 outDir,['Figure_1B_' cond '_PointwiseScatter']);
end

function [mat,t,mouseBreaks,nTrials] = matrixForRaster(A,ids,hem,cond,sig)
mat=[];mouseBreaks=[];nTrials=0;tq=linspace(-2,8,301);
for m=1:numel(ids)
    P=getPanel(A,ids{m},hem,cond);if isempty(P),continue;end
    if strcmp(sig,'NM'),tr=P.nmTrials;else,tr=P.cbvTrials;end
    good=find(~P.qc.artifactExcluded);
    if isempty(good),continue;end
    tmp=resampleTrialRows(P.time,tr(good,:),tq);
    if strcmp(sig,'NM')
      sel=tq>=0&tq<=2;
      [~,order]=sort(mean(tmp(:,sel),2,'omitnan'),'descend');
    else
      % Use NM ordering in matched CBV matrix.
      nmTmp=resampleTrialRows(P.time,P.nmTrials(good,:),tq);
      sel=tq>=0&tq<=2;[~,order]=sort(mean(nmTmp(:,sel),2,'omitnan'),'descend');
    end
    tmp=tmp(order,:);
    mat=[mat;tmp]; nTrials=nTrials+size(tmp,1); mouseBreaks=[mouseBreaks;nTrials]; %#ok<AGROW>
end
t=tq;
end
function makeRasters(A,ids,cond,outDir)
f=letterFig();tl=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
settings={'RH','NM','NE | RH';'RH','CBV','CBV RH';'LH','NM','ACh | LH';'LH','CBV','CBV LH'};
for k=1:4
    ax=nexttile(tl,k);[M,t,breaks,n]=matrixForRaster(A,ids,settings{k,1},cond,settings{k,2});
    if isempty(M)
      text(ax,.5,.5,'No trials','Units','normalized','HorizontalAlignment','center');
    else
      imagesc(ax,t,1:size(M,1),M);axis(ax,'xy');
      v=M(isfinite(M)); cap=prctile(abs(v),97);cap=max(cap,eps);
      caxis(ax,[-cap cap]);
      if strcmp(settings{k,2},'CBV'), posColor=[0.85 .10 .10];
      elseif strcmp(settings{k,1},'RH'),posColor=[.4660 .6740 .1880];
      else,posColor=[0 .4470 .7410];end
      colormap(ax,signalHeatmap(posColor));
      hold(ax,'on'); xline(ax,0,'-','Color',[.15 .15 .15],'LineWidth',1);
      if ~strcmp(cond,'Whisking'), xline(ax,1,'-','Color',[.35 .35 .35],'LineWidth',.8);end
      for m=1:max(0,numel(breaks)-1),yline(ax,breaks(m)+.5,'-','Color',[.15 .15 .15],'LineWidth',.7);end
      cb=colorbar(ax);cb.FontSize=8;
      title(ax,sprintf('%s  |  n = %d trials',settings{k,3},n),'FontWeight','bold','FontSize',10);
    end
    if isempty(M),title(ax,settings{k,3},'FontWeight','bold','FontSize',10);end
    if strcmp(cond,'Whisking'),xlabel(ax,'Peri-whisking time (s)');
    else,xlabel(ax,'Peri-stimulus time (s)');end
    ylabel(ax,'Event Number');style(ax);
end
if strcmp(cond,'Contra'),appendFigure1(f,outDir);end
savePage(f,tl,['Figure 1 companion | ' cond ' | matched trial rasters'],outDir,['Figure_1C_' cond '_Heatmaps']);
end
function cm=signalHeatmap(posColor)
% Negative gray -> zero white -> signal-specific positive hue.
n=128; z=linspace(0,1,n)';
negative=[.38 .38 .38];
lo=negative.*(1-z)+ones(n,3).*z;
hi=ones(n,3).*(1-z)+posColor.*z;
cm=[lo;hi];
end

function makeComponentScatter(A,ids,outDir,madCutoff)
% Figure 1D: five component scatter plots + a sixth mouse-level t-null panel.
% Screening is performed ONCE upstream in NEACH_WindowSpearman. No second
% screening of the already screened points. Unscreened data are in C.rawX/Y.
keys={'EarlyNE_Dip','NETrough_Hyperemia','LateNE_Undershoot', ...
      'InitialACh_Hyperemia','SustainedACh_Hyperemia'};
labels={'Early NE / initial CBV','NE trough / hyperemia','Late NE / undershoot', ...
        'Initial ACh / CBV rise','Sustained ACh / CBV rise'};
colors=lines(max(6,numel(ids)));
f=letterFig();tl=tiledlayout(f,3,2,'Padding','compact','TileSpacing','compact');
rows={}; audit={}; zstat=nan(1,5);dof=nan(1,5);pT=nan(1,5);
for j=1:5
    ax=nexttile(tl,j);hold(ax,'on');hem='RH';if j>=4,hem='LH';end
    rr=nan(1,numel(ids));nInc=0;nExc=0;
    for k=1:numel(ids)
       [C,~]=getComponent(A,ids{k},'Contra',hem,keys{j});
       if isempty(C),continue;end
       [x,y,tr]=componentValues(C);nInc=nInc+numel(x);
       bad=0; if isfield(C,'qc'),bad=C.qc.nExcluded;end
       nExc=nExc+bad;
       if numel(x)>=1
          scatter(ax,x,y,14,'filled','MarkerFaceColor',colors(k,:), ...
             'MarkerFaceAlpha',.48,'MarkerEdgeColor','none','HandleVisibility','off');
       end
       if numel(x)>=5 && numel(unique(x))>=3 && numel(unique(y))>=3
           rr(k)=corr(x,y,'Type','Spearman');
           xx=linspace(prctile(x,5),prctile(x,95),40);
           try
             b=robustLineMedianSlope(x,y);
             plot(ax,xx,b(1)+b(2)*xx,'-','LineWidth',1.4, ...
                  'Color',colors(k,:),'HandleVisibility','off');
           catch
           end
       end
       original=NaN; if isfield(C,'rawX') && numel(C.rawX)>=5
           x0=C.rawX(:);y0=C.rawY(:);ok=isfinite(x0)&isfinite(y0);
           if nnz(ok)>=5 && numel(unique(x0(ok)))>=3 && numel(unique(y0(ok)))>=3
                original=corr(x0(ok),y0(ok),'Type','Spearman');
           end
       end
       rows(end+1,:)={string(ids{k}),string(keys{j}),numel(x)+bad,numel(x),bad,original,rr(k)}; %#ok<AGROW>
       if isfield(C,'qc') && isfield(C.qc,'excludedTrialIndices')
           inds=C.qc.excludedTrialIndices(:);
           for ii=1:numel(inds)
               audit(end+1,:)={string(ids{k}),string(keys{j}),inds(ii),true}; %#ok<AGROW>
           end
       end
    end
    [zstat(j),dof(j),pT(j)]=mouseLevelT(rr);
    title(ax,sprintf('%s | trials %d, screened %d',labels{j},nInc,nExc), ...
         'FontSize',9,'FontWeight','bold');
    xlabel(ax,'Neuromodulator trial mean (\DeltaF/F %)');
    ylabel(ax,'CBV trial mean (\DeltaF/F %)');style(ax);
end
ax=nexttile(tl,6);hold(ax,'on');
% Student t reference distribution, df = nAnimals-1 per comparison.
xx=linspace(-8,8,401);yy=tpdf(xx,5);
plot(ax,xx,yy,'-','Color',[.25 .25 .25],'LineWidth',1.6,'DisplayName','t null (df=5)');
cvals=lines(5);
for j=1:5
    if isfinite(zstat(j))
       v=min(max(zstat(j),-8),8);
       plot(ax,[v v],[0 interp1(xx,yy,v)],'-','LineWidth',1.8, ...
           'Color',cvals(j,:),'DisplayName',sprintf('%s: t=%.2f, p=%.3g', ...
           keys{j},zstat(j),pT(j)));
    end
end
xlabel(ax,'t statistic of mouse-level Fisher-z(\rho)');ylabel(ax,'Student t density');
title(ax,'Across-mouse tests (descriptive)','FontSize',9);style(ax);
legend(ax,'Location','southoutside','Box','off','FontSize',6,'NumColumns',1);
if ~isempty(rows)
    T=cell2table(rows,'VariableNames',{'AnimalID','Comparison','N_Original','N_Shown','N_Flagged', ...
       'Spearman_Original','Spearman_Screened'});
    writetable(T,fullfile(outDir,'Figure1D_QCSensitivity.csv'));
end
if ~isempty(audit)
   T=cell2table(audit,'VariableNames',{'AnimalID','Comparison','TrialIndex','Excluded'});
   writetable(T,fullfile(outDir,'Figure1D_ExcludedTrials.csv'));
end
% Export full included/excluded identity table from upstream comparison QC.
allQC=cell(0,8);
for jj=1:numel(keys)
   hem='RH';if jj>3,hem='LH';end
   for kk=1:numel(ids)
      [C,~]=getComponent(A,ids{kk},'Contra',hem,keys{jj});
      if isempty(C)||~isfield(C,'rawX'),continue;end
      ix=C.rawTrialIndices(:);ex=[];
      if isfield(C,'qc'),ex=C.qc.excludedTrialIndices(:);end
      for tt=1:numel(ix)
        allQC(end+1,:)={string(ids{kk}),string(keys{jj}),ix(tt), ...
           C.rawX(tt),C.rawY(tt),ismember(ix(tt),ex), ...
           ismember(ix(tt),C.trialIndices(:)),string('two-sided MAD + joint robust')}; %#ok<AGROW>
      end
   end
end
if ~isempty(allQC)
   T=cell2table(allQC,'VariableNames',{'AnimalID','Comparison','TrialIndex', ...
       'NMValue','CBVValue','Excluded','Included','ScreenRule'});
   writetable(T,fullfile(outDir,'Figure1D_TrialQC.csv'));
end
appendFigure1(f,outDir);
savePage(f,tl,'Figure 1D | QC-screened component correlations',outDir, ...
   'Figure_1D_Contra_ComponentSpearman');
end

function [tstat,df,p]=mouseLevelT(r)
r=r(isfinite(r));n=numel(r);tstat=NaN;df=NaN;p=NaN;
if n<3,return;end
z=atanh(max(-.999,min(.999,r)));df=n-1;
se=std(z)/sqrt(n);
if se<=eps,return;end
tstat=mean(z)/se;p=2*tcdf(-abs(tstat),df);
end

function [C,D]=getComponent(A,id,cond,hem,key)
C=[];D=[];
if ~isfield(A,id)||~isfield(A.(id),'StimLagWindowSpearman'),return;end
R=A.(id).StimLagWindowSpearman;
if ~isfield(R,'panels'),return;end
pn=matlab.lang.makeValidName([hem '_' cond]);
if ~isfield(R.panels,pn),return;end
D=R.panels.(pn);
if isfield(D,'comparisons')&&isfield(D.comparisons,key),C=D.comparisons.(key);end
end
function [x,y,tr]=componentValues(C)
x=[];y=[];tr=[];
if isempty(C)||~isfield(C,'detected')||~C.detected,return;end
x=C.x(:);y=C.y(:);
if isfield(C,'trialIndices'),tr=C.trialIndices(:);
else,tr=(1:numel(x))';end
if numel(tr)~=numel(x),tr=(1:numel(x))';end
ok=isfinite(x)&isfinite(y);x=x(ok);y=y(ok);tr=tr(ok);
end

function flag=twoSidedMADFlag(x,valid,k)
flag=false(size(x)); v=x(valid); if numel(v)<8,return;end
m=median(v);sc=1.4826*median(abs(v-m));
if ~isfinite(sc)||sc<=eps,return;end
flag(valid)=abs(v-m)>k*sc;
end

function makeXCorr(A,ids,cond,outDir)
% Optional diagnostic: signed full-length correlation and mouse-matched
% trial-residual null bands. Each mouse has its own shuffle band; curves
% are never pooled across incompatible sample intervals.
f=letterFig();tl=tiledlayout(f,1,2,'Padding','compact','TileSpacing','compact');
colors=lines(max(numel(ids),6));
for h=1:2
    if h==1,hem='RH';nm='NE';else,hem='LH';nm='ACh';end
    ax=nexttile(tl,h);hold(ax,'on');validMice=0;
    for k=1:numel(ids)
        P=getPanel(A,ids{k},hem,cond);
        if isempty(P)||~isfield(P,'fullXCorr')||~isfield(P.fullXCorr,'lags'),continue;end
        plot(ax,P.fullXCorr.lags,P.fullXCorr.rawMedian,'-', ...
            'Color',colors(k,:),'LineWidth',1.2,'DisplayName',ids{k});
        validMice=validMice+1;
    end
    xlim(ax,[-10 10]);ylim(ax,[-1 1]);xlabel(ax,'Lag (s), positive: NM leads CBV');
    ylabel(ax,'Within-trial Pearson r');title(ax,sprintf('%s | full lag curve | n = %d mice',nm,validMice),'FontSize',9);
    style(ax);
    if validMice>0 && h==1,legend(ax,'Location','southoutside','Orientation','horizontal','NumColumns',3,'Box','off','FontSize',7);end

end
savePage(f,tl,['Diagnostic | ' cond ' | full-trial xcorr and trial shuffle'], ...
 outDir,['Diagnostic_FullTrialXCorr_' cond]);
end

function makeClasses(A,ids,cond,outDir)
% Figure 1E: NE row counts/NE/CBV and ACh row counts/ACh/CBV.
% All = early negative + biphasic + late positive; weak/absent omitted.
classOrder={'Early negative','Biphasic','Late positive'};
f=letterFig();tl=tiledlayout(f,2,3,'Padding','compact','TileSpacing','compact');
tRef=linspace(-2,8,301);
for h=1:2
   hem='RH';nm='NE';base=[.4660 .6740 .1880];
   if h==2,hem='LH';nm='ACh';base=[0 .4470 .7410];end
   count=zeros(1,3);nmTr=cell(1,4);cbvTr=cell(1,4);
   for k=1:numel(ids)
       P=getPanel(A,ids{k},hem,cond);
       if isempty(P)||~isfield(P,'classes')||~isfield(P.classes,'labels'),continue;end
       labs=P.classes.labels(:);good=~P.qc.artifactExcluded(:);
       for j=1:3
          idx=find(strcmp(labs,classOrder{j}) & good);
          if isempty(idx),continue;end
          count(j)=count(j)+numel(idx);
          N=resampleTrialRows(P.time,P.nmTrials(idx,:),tRef);
          B=resampleTrialRows(P.time,P.cbvTrials(idx,:),tRef);
          nmTr{j}=[nmTr{j};N];cbvTr{j}=[cbvTr{j};B]; %#ok<AGROW>
          nmTr{4}=[nmTr{4};N];cbvTr{4}=[cbvTr{4};B]; %#ok<AGROW>
       end
   end
   ax=nexttile(tl,3*(h-1)+1);
   b=bar(ax,count,'FaceColor','flat');
   barColors=zeros(3,3);
   for j=1:3,barColors(j,:)=min(1,base*(.6+.2*j));end
   b.CData=barColors;
   xticks(ax,1:3);xticklabels(ax,{'Early neg.','Biphasic','Late pos.'});
   ax.XTickLabelRotation=22;
   ylabel(ax,'Event Number');title(ax,sprintf('%s classes | n = %d',nm,sum(count)),'FontSize',9);style(ax);
   for sig=1:2
     ax=nexttile(tl,3*(h-1)+sig+1);hold(ax,'on');
     for j=1:4
       mat=nmTr{j}; col=base;
       if sig==2,mat=cbvTr{j};col=[.85 .10 .10];end
       if isempty(mat),continue;end
       mu=mean(mat,1,'omitnan');
       % Savitzky-Golay smoothing is display-only; class assignment stored in results.
       mu=sgolayfilt(mu,3,11);
       if j==4,shade=.95;else,shade=.30+.20*j;end
       lc=1-(1-col)*shade;
       plot(ax,tRef,mu,'-','Color',lc,'LineWidth',1.2+.8*(j==4), ...
          'DisplayName',sprintf('%s (n=%d)',classLabel(j,classOrder),size(mat,1)));
     end
     xline(ax,0,'-','Color',[.55 .55 .55],'HandleVisibility','off');
     xlabel(ax,'Peri-stimulus time (s)');
     if strcmp(cond,'Whisking'),xlabel(ax,'Peri-event time (s)');end
     if sig==1,ylabel(ax,[nm ' \DeltaF/F (%)']);title(ax,[nm ' | class-conditioned'],'FontSize',9);
     else,ylabel(ax,'CBV \DeltaF/F (%)');title(ax,['Matched CBV ' hem],'FontSize',9);end
     style(ax);legend(ax,'Location','southoutside','Box','off','FontSize',7);
   end
end
if strcmp(cond,'Contra'),appendFigure1(f,outDir);end
savePage(f,tl,['Figure 1E | ' cond ' | response classes and matched CBV'],outDir, ...
   ['Figure_1E_' cond '_ResponseClasses']);
end
function s=classLabel(j,classes)
if j==4,s='All';else,s=classes{j};end
end

function makeClassConditionedScatter(A,ids,cond,outDir)
% Figure 1F: compare selected NM-response classes in each component.
% A class is assigned from NM ONLY, never from CBV or correlation signs.
keys={'EarlyNE_Dip','NETrough_Hyperemia','LateNE_Undershoot', ...
      'InitialACh_Hyperemia','SustainedACh_Hyperemia'};
labels={'Early NE / initial CBV','NE trough / hyperemia','Late NE / undershoot', ...
        'Initial ACh / CBV rise','Sustained ACh / CBV rise'};
baseNE=[.4660 .6740 .1880];baseACh=[0 .4470 .7410];
[targetNE,otherNE]=classComparator(A,ids,cond,'RH','Biphasic');
[targetACh,otherACh]=classComparator(A,ids,cond,'LH','Late positive');
f=letterFig();tl=tiledlayout(f,3,2,'Padding','compact','TileSpacing','compact');
stats={};delta=nan(numel(ids),5);
for j=1:5
  hem='RH';wanted=targetNE;other=otherNE;base=baseNE;
  if j>3,hem='LH';wanted=targetACh;other=otherACh;base=baseACh;end
  ax=nexttile(tl,j);hold(ax,'on');px=cell(1,2);py=cell(1,2);
  nClass=zeros(1,2);mouseR=nan(numel(ids),2);
  for k=1:numel(ids)
    [C,D]=getComponent(A,ids{k},cond,hem,keys{j});
    [x,y,tr]=componentValues(C);if isempty(x),continue;end
    P=getPanel(A,ids{k},hem,cond);
    if isempty(P)||~isfield(P,'classes')||~isfield(P.classes,'labels'),continue;end
    if isfield(D,'sourceKey') && isfield(P,'sourceKey') && ~strcmp(D.sourceKey,P.sourceKey),continue;end
    if any(tr>numel(P.classes.labels)),continue;end
    classes=P.classes.labels(tr);
    for grp=1:2
      label=wanted;if grp==2,label=other;end
      ix=strcmp(classes,label);
      if nnz(ix)==0,continue;end
      col=base;if grp==2,col=.65*base+.35*[1 1 1];end
      scatter(ax,x(ix),y(ix),13,'filled','MarkerFaceColor',col, ...
          'MarkerFaceAlpha',.40,'MarkerEdgeColor','none','HandleVisibility','off');
      px{grp}=[px{grp};x(ix)];py{grp}=[py{grp};y(ix)];nClass(grp)=nClass(grp)+nnz(ix); %#ok<AGROW>
      rho=NaN;
      if nnz(ix)>=5 && numel(unique(x(ix)))>=3 && numel(unique(y(ix)))>=3
         rho=corr(x(ix),y(ix),'Type','Spearman');
      end
      mouseR(k,grp)=rho;
      stats(end+1,:)={string(ids{k}),string(keys{j}),string(label),nnz(ix),rho}; %#ok<AGROW>
    end
  end
  for grp=1:2
      x=px{grp};y=py{grp};
      if numel(x)<6 || numel(unique(x))<3,continue;end
      col=base;if grp==2,col=.65*base+.35*[1 1 1];end
      try
         b=robustLineMedianSlope(x,y);xx=linspace(prctile(x,5),prctile(x,95),30);
         plot(ax,xx,b(1)+b(2)*xx,'-','Color',col,'LineWidth',1.8,'HandleVisibility','off');
      catch
      end
  end
  title(ax,sprintf('%s | n=%d/%d',labels{j},nClass),'FontSize',9);
  xlabel(ax,'NM trial mean (\DeltaF/F %)');ylabel(ax,'CBV trial mean (\DeltaF/F %)');style(ax);
  valid=all(isfinite(mouseR),2);delta(valid,j)=mouseR(valid,1)-mouseR(valid,2);
end
ax=nexttile(tl,6);hold(ax,'on');
colors=lines(5);
for j=1:5
   for k=1:numel(ids)
       if ~isfinite(delta(k,j)),continue;end
       scatter(ax,j+(k-3.5)*.045,delta(k,j),20,'filled','MarkerFaceColor',colors(j,:));
   end
   d=delta(:,j);d=d(isfinite(d));if ~isempty(d),plot(ax,[j-.18 j+.18], ...
      [median(d) median(d)],'k-','LineWidth',1.8);end
end
yline(ax,0,'-','Color',[.5 .5 .5]);xlim(ax,[.5 5.5]);ylim(ax,[-2 2]);
xticks(ax,1:5);xticklabels(ax,{'NE-E','NE-T','NE-L','ACh-I','ACh-S'});
ylabel(ax,'\Delta Spearman \rho (target - comparator)');
title(ax,'Within-mouse class comparison','FontSize',9);style(ax);
if ~isempty(stats)
   T=cell2table(stats,'VariableNames',{'AnimalID','Comparison','ResponseClass','N_Trials','SpearmanRho'});
   writetable(T,fullfile(outDir,'Figure1F_ClassComparison.csv'));
end
if strcmp(cond,'Contra'),appendFigure1(f,outDir);end
savePage(f,tl,['Figure 1F | ' cond ' | target vs dominant other classes'],outDir, ...
 ['Figure_1F_' cond '_ClassConditionedCorrelations']);
end

function [target,other]=classComparator(A,ids,cond,hem,target)
other='Early negative'; opts={'Early negative','Biphasic','Late positive'};
counts=zeros(size(opts));
for k=1:numel(ids)
    P=getPanel(A,ids{k},hem,cond);
    if isempty(P)||~isfield(P,'classes')||~isfield(P.classes,'labels'),continue;end
    labs=P.classes.labels(:);valid=~P.qc.artifactExcluded(:);
    for j=1:numel(opts),counts(j)=counts(j)+nnz(strcmp(labs,opts{j})&valid);end
end
counts(strcmp(opts,target))=-Inf;[~,i]=max(counts);other=opts{i};
end

function M=resampleTrialRows(t,X,tQuery)
% Always return [number of trials x number of query samples], including
% when exactly one trial is selected. MATLAB interp1 changes vector output
% orientation depending on vector/matrix inputs.
t=double(t(:));tQuery=double(tQuery(:));
if isempty(X)
    M=nan(0,numel(tQuery));
    return;
end
if size(X,2)~=numel(t)
    error('NEACH_WholeTrialFigures:TimeMismatch', ...
        'Trial matrix has %d samples per trial, but time has %d.',size(X,2),numel(t));
end
nTrials=size(X,1);
V=double(X.');
[ts,ii]=sort(t);V=V(ii,:);
[ts,ia]=unique(ts,'stable');V=V(ia,:);
if numel(ts)<2
    M=nan(nTrials,numel(tQuery));
    return;
end
Q=interp1(ts,V,tQuery,'linear',NaN);
M=reshape(Q,numel(tQuery),nTrials).';
end


function T=wholeTrialSummaryInternal(A,ids,outDir)
% One row per animal / condition / hemisphere; animal is the statistical unit.
if ~isfolder(outDir),mkdir(outDir);end
rows={};flagRows={};
for k=1:numel(ids)
  id=ids{k}; if ~isfield(A,id)||~isfield(A.(id),'WholeTrial'),continue;end
  P=A.(id).WholeTrial.panels; fn=fieldnames(P);
  for j=1:numel(fn)
     D=P.(fn{j});
     if ~isfield(D,'qc')||~isfield(D,'fullXCorr')||~isfield(D.fullXCorr,'summaryR'),continue;end
     sh=D.shuffle;
     for tt=1:D.nTrials
         cls='Unknown';if isfield(D.classes,'labels')&&numel(D.classes.labels)>=tt,cls=D.classes.labels{tt};end
         delta=NaN;if isfield(D.fullXCorr,'leaveOneTrialOutDelta'),delta=D.fullXCorr.leaveOneTrialOutDelta(tt);end
         flagRows(end+1,:)={id,D.condition,D.hemisphere,D.signal,tt, ...
             D.qc.artifactExcluded(tt),D.qc.trialNMExtreme(tt),D.qc.trialCBVExtreme(tt),cls,delta}; %#ok<AGROW>
     end
     rows(end+1,:)={id,D.condition,D.hemisphere,D.signal,D.nTrials, ...
       D.qc.nIncluded,D.qc.nExcluded, ...
       D.fullXCorr.summaryLag,D.fullXCorr.summaryR,D.fullXCorr.summaryResidualR, ...
       sh.matchedR,sh.pTwoSided,sh.matchedResidualR,sh.pResidualTwoSided}; %#ok<AGROW>
  end
end
if isempty(rows),T=table();return;end
T=cell2table(rows,'VariableNames',{'AnimalID','Condition','Hemisphere','Signal','N_Total', ...
 'N_Valid','N_QCExcluded','CV_SelectedLag_s','Median_HeldOut_r','Median_HeldOutResidual_r', ...
 'MatchedRaw_r','ShuffleRaw_p','MatchedResidual_r','ShuffleResidual_p'});
writetable(T,fullfile(outDir,'WholeTrial_AllAnimalSummary.csv'));
if ~isempty(flagRows)
  F=cell2table(flagRows,'VariableNames',{'AnimalID','Condition','Hemisphere','Signal','TrialIndex', ...
      'TechnicalQCExcluded','NMAmplitudeFlag','CBVAmplitudeFlag','ResponseClass','LOO_DeltaR'});
  writetable(F,fullfile(outDir,'WholeTrial_TrialQC_Flags.csv'));
end
end


function T = selectedWindowAuditInternal(AllResults, animalIDs, outDir, moduleName)
% Plot all per-trial neuromodulator traces for the selected windows.
% Purpose: verify whether selected windows make sense and whether the
% selected-window means are truly negative on a trial basis.
%
% Inputs:
%   AllResults : struct returned by MainScript_NEACH_Multimodal_Analysis
%   animalIDs  : cell array of animal IDs
%   outDir     : output directory for PDFs/PNGs/CSVs
%   moduleName : usually 'StimLagWindowSpearman'
%
% Output:
%   T : table summarizing negativity for each mouse / condition / component

if nargin < 4 || isempty(moduleName), moduleName = 'StimLagWindowSpearman'; end
if nargin < 3 || isempty(outDir), outDir = fullfile(pwd,'SelectedWindowAudit'); end
if ~isfolder(outDir), mkdir(outDir); end

condList = {'Contra','Ipsi','Auditory'};
compInfo = {
    'RH','EarlyNE_Dip',           'Early NE rise','NE';
    'RH','NETrough_Hyperemia',    'NE trough',   'NE';
    'RH','LateNE_Undershoot',     'Late NE rise','NE';
    'LH','InitialACh_Hyperemia',  'Initial ACh rise','ACh';
    'LH','SustainedACh_Hyperemia','Sustained ACh','ACh'};

rows = {};
for a = 1:numel(animalIDs)
    id = animalIDs{a};
    if ~isfield(AllResults,id) || ~isfield(AllResults.(id),moduleName), continue; end
    R = AllResults.(id).(moduleName);
    if ~isfield(R,'panels') || isempty(fieldnames(R.panels)), continue; end

    for c = 1:numel(condList)
        cond = condList{c};
        f = figure('Visible','off','Color','w','Units','inches','Position',[0.5 0.5 8.5 11], 'Renderer','painters');
        tl = tiledlayout(f,3,2,'Padding','compact','TileSpacing','compact');
        title(tl,sprintf('%s | %s | selected-window audit',id,cond),'FontName','Arial','FontSize',14,'FontWeight','bold');

        panelSummary = cell(5,1);
        for ii = 1:size(compInfo,1)
            hem   = compInfo{ii,1};
            key   = compInfo{ii,2};
            label = compInfo{ii,3};
            sig   = compInfo{ii,4};
            ax = nexttile(tl,ii);
            [D, C] = getPanelAndComparison(R, cond, hem, key);
            if isempty(D) || isempty(C) || ~isfield(D,'nmTrials') || isempty(D.nmTrials)
                axis(ax,'off'); text(ax,0.5,0.5,'No data','Units','normalized','HorizontalAlignment','center');
                panelSummary{ii} = sprintf('%s: no data',label);
                continue
            end
            t = D.trialTime(:)'; X = D.nmTrials;
            win = C.nmWindow;
            if ~all(isfinite(win))
                axis(ax,'off'); text(ax,0.5,0.5,'Window not detected','Units','normalized','HorizontalAlignment','center');
                panelSummary{ii} = sprintf('%s: window not detected',label);
                continue
            end
            idx = t >= win(1) & t <= win(2);
            xmean = mean(X(:,idx),2,'omitnan');
            neg = isfinite(xmean) & xmean < 0;
            nNeg = nnz(neg); nTot = nnz(isfinite(xmean));
            plotWindowPanel(ax,t,X,win,neg,label,sig,xmean,C);

            rows(end+1,:) = {id,cond,key,label,sig,hem,nTot,nNeg,100*nNeg/max(1,nTot),median(xmean,'omitnan'),mean(xmean,'omitnan'),win(1),win(2)}; %#ok<AGROW>
            panelSummary{ii} = sprintf('%s: %d/%d negative (%.1f%%), median=%.3f',label,nNeg,nTot,100*nNeg/max(1,nTot),median(xmean,'omitnan'));
        end

        ax = nexttile(tl,6); axis(ax,'off');
        text(0,1,[{'Selected-window summary:'}; panelSummary(:)],'Parent',ax,'Units','normalized', ...
            'VerticalAlignment','top','FontName','Arial','FontSize',11);

        stub = sprintf('%s_%s_SelectedWindowAudit',id,cond);
        set(f,'PaperUnits','inches','PaperSize',[8.5 11],'PaperOrientation','portrait', ...
            'PaperPositionMode','manual','PaperPosition',[0 0 8.5 11]);
        savefig(f,fullfile(outDir,[stub '.fig']));
        print(f,fullfile(outDir,[stub '.pdf']),'-dpdf','-painters');
        print(f,fullfile(outDir,[stub '.png']),'-dpng','-r300');
        close(f);
    end
end

if isempty(rows)
    T = table();
else
    T = cell2table(rows,'VariableNames',{'AnimalID','Condition','ComparisonKey','Label','Signal','Hemisphere', ...
        'N_Trials','N_Negative','Pct_Negative','Median_WindowMean','Mean_WindowMean','WindowStart_s','WindowEnd_s'});
    writetable(T,fullfile(outDir,'SelectedWindowAudit_Summary.csv'));
end
end

function [D,C] = getPanelAndComparison(R, cond, hem, key)
D = []; C = [];
pn = fieldnames(R.panels);
for i = 1:numel(pn)
    X = R.panels.(pn{i});
    if ~isfield(X,'condition') || ~strcmpi(X.condition,cond), continue; end
    if ~isfield(X,'hemisphere'), continue; end
    if isnumeric(X.hemisphere)
        okHem = X.hemisphere == (1 + strcmpi(hem,'LH'));
    else
        okHem = strcmpi(X.hemisphere,hem);
    end
    if ~okHem, continue; end
    if ~isfield(X,'comparisons') || ~isfield(X.comparisons,key), continue; end
    D = X;
    C = X.comparisons.(key);
    return
end
end

function plotWindowPanel(ax,t,X,win,neg,label,sig,xmean,C)
hold(ax,'on');
xl = [max(min(t),win(1)-1.25) min(max(t),win(2)+1.25)];
patch(ax,[win(1) win(2) win(2) win(1)],[-1e6 -1e6 1e6 1e6],[0.88 0.88 0.88], ...
    'FaceAlpha',0.35,'EdgeColor','none','HandleVisibility','off');
for k = 1:size(X,1)
    if ~any(isfinite(X(k,:))), continue; end
    if k <= numel(neg) && neg(k)
        plot(ax,t,X(k,:),'-','Color',[0.85 0.30 0.30],'LineWidth',0.8,'HandleVisibility','off');
    else
        plot(ax,t,X(k,:),'-','Color',[0.75 0.75 0.75],'LineWidth',0.7,'HandleVisibility','off');
    end
end
mu = mean(X,1,'omitnan');
plot(ax,t,mu,'k-','LineWidth',2.0,'HandleVisibility','off');
xline(ax,win(1),'-','Color',[0.35 0.35 0.35],'LineWidth',1.0,'HandleVisibility','off');
xline(ax,win(2),'-','Color',[0.35 0.35 0.35],'LineWidth',1.0,'HandleVisibility','off');
if isfield(C,'nmTime') && isfinite(C.nmTime)
    xline(ax,C.nmTime,'-','Color',[0.12 0.35 0.73],'LineWidth',1.5,'HandleVisibility','off');
end
xline(ax,0,'-','Color',[0.55 0.55 0.55],'LineWidth',0.8,'HandleVisibility','off');
xlim(ax,xl);
ydat = X(:,t>=xl(1)&t<=xl(2));
finiteY = ydat(isfinite(ydat));
if ~isempty(finiteY)
    lo = prctile(finiteY,2); hi = prctile(finiteY,98);
    if ~isfinite(lo) || ~isfinite(hi) || lo==hi
        lo = min(finiteY); hi = max(finiteY);
    end
    pad = 0.10*max(eps,(hi-lo)); ylim(ax,[lo-pad hi+pad]);
end
xlabel(ax,'Time (s)');
ylabel(ax,[sig ' \DeltaF/F']);
if isfield(C,'landmarkStatus'), status=C.landmarkStatus; else, status=''; end
title(ax,{sprintf('%s | neg %d/%d | med %.3f',label,nnz(neg),nnz(isfinite(xmean)),median(xmean,'omitnan')), ...
    strrep(status,'_',' ')}, ...
    'FontName','Arial','FontSize',10,'FontWeight','bold');
set(ax,'FontName','Arial','FontSize',9,'Box','off','TickDir','out','LineWidth',0.9,'TickLength',[0.013 0.013]);
axis(ax,'square');
end


function [trialTable, summaryTable] = extremeQCInternal(rootFolder, varargin)
% Inspect extreme negative neuromodulator trial means without altering data.
% Reads cached StimLagWindowSpearman results (baseline-corrected/aligned
% fluorometry traces, NOT the pre-processing raw photodiode signal).
%
% A FLAG is defined *within mouse, condition, comparison* as:
%     x < 0 AND x < median(x) - madMultiplier * 1.4826 * MAD(x)
% where x is the NM mean inside the selected NM window.
% Uses all finite matched trials to compute the threshold and keeps the
% same trial rows for NM and CBV. Does NOT delete or overwrite any data.
%
% Outputs:
%  TrialFlags.csv  - each matched trial and robust threshold/flag
%  SpearmanSensitivity.csv - before/after provisional flags (per mouse)
%  FlaggedTrace_* .pdf/.fig/.png - raw aligned, baseline-corrected trial
%                                 NM and CBV traces with selected windows
%
% Example:
%  [T,S] = NEACH_AuditExtremeTrials('D:\NEACh');
%  [T,S] = NEACH_AuditExtremeTrials('D:\NEACh','madMultiplier',3.5);

p = inputParser;
addParameter(p,'madMultiplier',3.5,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'minAbsoluteNegative',0,@(v)isnumeric(v)&&isscalar(v)&&v>=0);
addParameter(p,'maxTracesPerPage',5,@(v)isnumeric(v)&&isscalar(v)&&v>=1&&v<=7);
addParameter(p,'plotTime',[-2 8],@(v)isnumeric(v)&&numel(v)==2&&v(1)<v(2));
addParameter(p,'outDir','',@(v)ischar(v)||isstring(v));
addParameter(p,'onlyFlagged',true,@(v)islogical(v)&&isscalar(v));
parse(p,varargin{:}); opt=p.Results;

rootFolder=char(rootFolder);
cacheFile=fullfile(rootFolder,'NEACh_MouseSpecific_Analysis','AllResults.mat');
if ~isfile(cacheFile), error('Cache not found: %s',cacheFile); end
S=load(cacheFile,'AllResults'); A=S.AllResults;
if isempty(opt.outDir)
    outDir=fullfile(rootFolder,'NEACh_MouseSpecific_Analysis','PaperFigures','ExtremeTrialQC');
else
    outDir=char(opt.outDir);
end
if ~isfolder(outDir), mkdir(outDir); end

trialRows={}; summaryRows={};
traceRows=struct('id',{},'cond',{},'hemi',{},'name',{},'trial',{}, ...
    't',{},'nm',{},'cbv',{},'nmWin',{},'cbvWin',{}, ...
    'x',{},'y',{},'z',{},'cutoff',{},'nmMedian',{},'cbvMedian',{});
ids=fieldnames(A);
for ai=1:numel(ids)
    id=ids{ai};
    if ~isfield(A.(id),'StimLagWindowSpearman'), continue; end
    R=A.(id).StimLagWindowSpearman;
    if ~isfield(R,'panels'), continue; end
    panelNames=fieldnames(R.panels);
    for di=1:numel(panelNames)
        D=R.panels.(panelNames{di});
        if ~isfield(D,'condition')||~ismember(D.condition,{'Contra','Ipsi','Auditory'}), continue; end
        if ~all(isfield(D,{'nmTrials','cbvTrials','trialTime','comparisons'})), continue; end
        N=D.nmTrials; B=D.cbvTrials; t=double(D.trialTime(:)');
        if size(N,1)~=size(B,1)||size(N,2)~=numel(t)||size(B,2)~=numel(t)
            warning('Skipping %s %s %s: mismatched trial matrices.',id,D.condition,D.hemisphere); continue;
        end
        comps=fieldnames(D.comparisons);
        for ci=1:numel(comps)
            name=comps{ci}; C=D.comparisons.(name);
            if ~all(isfield(C,{'nmWindow','cbvWindow'})) || ~all(isfinite(C.nmWindow)) || ~all(isfinite(C.cbvWindow)),continue;end
            inNM=t>=C.nmWindow(1)&t<=C.nmWindow(2);
            inCBV=t>=C.cbvWindow(1)&t<=C.cbvWindow(2);
            if nnz(inNM)<2||nnz(inCBV)<2,continue;end
            % Recompute directly from cached original trial matrices,
            % independently of C.x and any analysis-time exclusions.
            x=mean(N(:,inNM),2,'omitnan'); y=mean(B(:,inCBV),2,'omitnan');
            paired=isfinite(x)&isfinite(y);
            xv=x(paired);
            if nnz(paired)<4,continue;end
            med=median(xv);
            sigma=1.4826*median(abs(xv-med));
            if ~isfinite(sigma)||sigma<eps
                sigma=max(std(xv),eps);
            end
            cutoff=min(-abs(opt.minAbsoluteNegative),med-opt.madMultiplier*sigma);
            flag=paired & x<cutoff & x<0;
            [rAll,pAll]=getSpearman(x(paired),y(paired));
            retained=paired & ~flag;
            [rRet,pRet]=getSpearman(x(retained),y(retained));
            delta=rRet-rAll;
            summaryRows(end+1,:)={id,D.condition,D.hemisphere,name,nnz(paired),nnz(flag),cutoff,med,sigma,rAll,pAll,rRet,pRet,delta}; %#ok<AGROW>
            for tr=find(paired(:))'
                z=(x(tr)-med)/sigma;
                trialRows(end+1,:)={id,D.condition,D.hemisphere,name,tr,x(tr),y(tr),z,cutoff,logical(flag(tr)),C.nmWindow(1),C.nmWindow(2),C.cbvWindow(1),C.cbvWindow(2)}; %#ok<AGROW>
            end
            for tr=find(flag(:))'
                rec=struct('id',id,'cond',D.condition,'hemi',D.hemisphere,'name',name,'trial',tr, ...
                    't',t,'nm',N(tr,:),'cbv',B(tr,:), ...
                    'nmWin',C.nmWindow,'cbvWin',C.cbvWindow, ...
                    'x',x(tr),'y',y(tr),'z',(x(tr)-med)/sigma,'cutoff',cutoff, ...
                    'nmMedian',median(N,1,'omitnan'),'cbvMedian',median(B,1,'omitnan'));
                traceRows(end+1)=rec; %#ok<AGROW>
            end
        end
    end
end

trialNames={'AnimalID','Condition','Hemisphere','Comparison','TrialRow','NM_WindowMean','CBV_WindowMean','NM_RobustZ','NM_FlagCutoff','FlagExtremeNegativeNM','NM_WindowStart_s','NM_WindowEnd_s','CBV_WindowStart_s','CBV_WindowEnd_s'};
summaryNames={'AnimalID','Condition','Hemisphere','Comparison','N_Matched','N_Flagged','NM_FlagCutoff','NM_Median','NM_RobustSigma','Spearman_All','P_All','Spearman_Screened','P_Screened','DeltaRho'};
trialTable=emptyOrTable(trialRows,trialNames);
summaryTable=emptyOrTable(summaryRows,summaryNames);
writetable(trialTable,fullfile(outDir,'TrialFlags.csv'));
writetable(summaryTable,fullfile(outDir,'SpearmanSensitivity.csv'));

if ~isempty(traceRows)
    % Order by magnitude of the negative robust score, strongest first.
    [~,ord]=sort([traceRows.z],'ascend'); traceRows=traceRows(ord);
    if opt.onlyFlagged
        plotTraces(traceRows,outDir,opt);
    end
end
fprintf('\nQC complete: %d matched trials evaluated, %d flagged trial-component instances.\n', ...
    height(trialTable),numel(traceRows));
fprintf('Outputs: %s\n',outDir);
end

function T=emptyOrTable(rows,names)
if isempty(rows)
    T=cell2table(cell(0,numel(names)),'VariableNames',names);
else
    T=cell2table(rows,'VariableNames',names);
end
end

function [r,p]=getSpearman(x,y)
r=NaN;p=NaN;
if numel(x)<5 || numel(unique(x))<3 || numel(unique(y))<3,return;end
[r,p]=corr(x(:),y(:),'Type','Spearman','Rows','complete');
end

function plotTraces(rows,outDir,opt)
% One multi-panel page for up to maxTracesPerPage flagged events.
% Each row: individual NM trace, paired CBV trace with the exact windows.
perPage=round(opt.maxTracesPerPage);
np=ceil(numel(rows)/perPage);
for page=1:np
    selected=rows((page-1)*perPage+1:min(page*perPage,numel(rows)));
    n=numel(selected);
    fig=figure('Visible','off','Color','w','Units','inches','Position',[0.5 .5 8.5 11],'Renderer','painters');
    layout=tiledlayout(fig,n,2,'TileSpacing','compact','Padding','compact');
    title(layout,sprintf('Extreme negative NM trials | page %d/%d',page,np), ...
        'FontSize',13,'FontName','Arial','FontWeight','bold');
    for i=1:n
        rec=selected(i);
        ax1=nexttile(layout,2*i-1);
        drawTrace(ax1,rec.t,rec.nm,rec.nmMedian,rec.nmWin, ...
            sprintf('%s | %s | %s | trial %d | NM %.2f, z %.1f', ...
            rec.id,rec.cond,rec.name,rec.trial,rec.x,rec.z), ...
            'NE/ACh \DeltaF/F',opt.plotTime,[.82 .16 .16]);
        ax2=nexttile(layout,2*i);
        drawTrace(ax2,rec.t,rec.cbv,rec.cbvMedian,rec.cbvWin, ...
            sprintf('%s | CBV %s | mean %.2f',rec.id,rec.hemi,rec.y), ...
            'CBV \DeltaF/F',opt.plotTime,[.12 .40 .76]);
    end
    set(fig,'PaperUnits','inches','PaperSize',[8.5 11],'PaperOrientation','portrait', ...
        'PaperPositionMode','manual','PaperPosition',[0 0 8.5 11]);
    stub=sprintf('FlaggedTraces_Page_%02d',page);
    savefig(fig,fullfile(outDir,[stub '.fig']));
    print(fig,fullfile(outDir,[stub '.pdf']),'-dpdf','-painters');
    print(fig,fullfile(outDir,[stub '.png']),'-dpng','-r300');
    close(fig);
end
end

function drawTrace(ax,t,trial,reference,win,titleText,yLabel,plotTime,col)
hold(ax,'on');
% Plot window behind traces, without uistack (yyaxis issues avoided).
mask=t>=plotTime(1)&t<=plotTime(2); mask=mask & (isfinite(trial)|isfinite(reference));
if ~any(mask),return;end
v=[trial(mask),reference(mask)];v=v(isfinite(v));
lo=min(v);hi=max(v); rngY=max(hi-lo,0.2);lo=lo-.1*rngY;hi=hi+.1*rngY;
patch(ax,[win(1) win(2) win(2) win(1)],[lo lo hi hi],[.83 .83 .83], ...
    'FaceAlpha',.3,'EdgeColor','none','HandleVisibility','off');
plot(ax,t,reference,'-','Color',[.45 .45 .45],'LineWidth',1,'DisplayName','Mouse median');
plot(ax,t,trial,'-','Color',col,'LineWidth',1.3,'DisplayName','Flagged trial');
plot(ax,[plotTime(1) plotTime(2)],[0 0],'-','Color',[.65 .65 .65],'LineWidth',.7,'HandleVisibility','off');
xlim(ax,plotTime);ylim(ax,[lo hi]);
xlabel(ax,'Time (s)');ylabel(ax,yLabel);
title(ax,titleText,'Interpreter','none','FontName','Arial','FontSize',8.7);
set(ax,'FontName','Arial','FontSize',8.5,'TickDir','out','Box','off');
end



function b = robustLineMedianSlope(x,y)
% Deterministic median-slope regression used for plotted lines only.
% No iterative solver, convergence warnings, or hypothesis-sign filtering.
x=double(x(:)); y=double(y(:)); ok=isfinite(x)&isfinite(y);
x=x(ok); y=y(ok); b=[NaN;NaN];
if numel(x)<3 || numel(unique(x))<3, return; end
% Limit the pairwise slope array for large pooled datasets.
if numel(x)>200
    ix=unique(round(linspace(1,numel(x),200)));
    x=x(ix); y=y(ix);
end
slopes=[];
for k=1:numel(x)-1
    dx=x(k+1:end)-x(k); dy=y(k+1:end)-y(k);
    valid=isfinite(dx)&isfinite(dy)&abs(dx)>1e-10;
    if any(valid),slopes=[slopes;dy(valid)./dx(valid)]; end %#ok<AGROW>
end
if isempty(slopes),return;end
b(2)=median(slopes);
b(1)=median(y-b(2)*x);
end
