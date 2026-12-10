function Pupil_CBV_ComponentFigures(P,cfg)
% Separate optional pupil figure suite. Classes ALWAYS originate from CaMKIIa.
% Three component scatter variants: A is in CaMKIIa figure module; B/C here.
col.ca=[.53 .30 .62];col.pupil=[.20 .20 .20];col.cbv=[.82 .13 .20];
col.whisk=[.24 .24 .24];col.mouse=lines(numel(P.animalIDs));
conds=P.conditions;
titles={'Sensory whisker stimulation','Auditory stimulation','Volitional whisking (2-5 s)'};
cfg.outputFolder=fullfile(cfg.outputRoot,'Pupil_CBV');
if cfg.makeScatter
    componentScatter(P,cfg,conds,titles,col,'earlyCa','peakPupil',...
        'Figure3B_CaMKIIa_vs_Pupil_HighCaMKIIaTrials','CaMKIIa peak (%)','Pupil peak (z-diameter)');
    componentScatter(P,cfg,conds,titles,col,'peakPupil','peakCBV',...
        'Figure3C_Pupil_vs_CBV_HighCaMKIIaTrials','Pupil peak (z-diameter)','CBV peak (%)');
end
if cfg.makeScatter && cfg.makeLowCaMKIIaFigures
    componentScatter(P,cfg,conds,titles,col,'earlyCa','peakPupil',...
        'Figure3B_CaMKIIa_vs_Pupil_LowCaMKIIaTrials','CaMKIIa peak (%)','Pupil peak (z-diameter)','weak');
    componentScatter(P,cfg,conds,titles,col,'peakPupil','peakCBV',...
        'Figure3C_Pupil_vs_CBV_LowCaMKIIaTrials','Pupil peak (z-diameter)','CBV peak (%)','weak');
end
if cfg.makeXCorr,xcorrFigure(P,cfg,conds,titles,col);end
if cfg.makePointwiseScatter,pointwiseFigure(P,cfg,conds,titles,col);end
if cfg.makeIndividualSupplement,individualFigure(P,cfg,conds,titles,col);end
if cfg.makeHeatmaps
    for k=1:3,heatmaps(P,cfg,conds{k},titles{k},col);end
end
end

function componentScatter(P,cfg,conds,titles,col,xf,yf,filename,xlabelText,ylabelText,className)
% One robust fit per mouse. Default to the original high-class trials.
if nargin<11,className='strong';end
classText='High';if strcmp(className,'weak'),classText='Low';end
[f,tl]=page(2,3);
for k=1:3
    [X,Y,slopes]=selectedPairs(P,conds{k},xf,yf,className);
    ax=nexttile(tl,k);hold(ax,'on');
    for m=1:numel(P.animalIDs)
        x=X{m};y=Y{m};if isempty(x),continue;end
        scatter(ax,x,y,11,col.mouse(m,:),'filled','MarkerFaceAlpha',.28,'DisplayName',P.animalIDs{m});
        if numel(x)>=4&&std(x)>eps
            b=robustfit(x,y,'bisquare');xx=prctile(x,[5 95]);
            plot(ax,xx,b(1)+b(2)*xx,'-','Color',col.mouse(m,:),'LineWidth',1.3,'HandleVisibility','off');
        end
    end
    xlabel(ax,[classText ' CaMKIIa trials: ' xlabelText]);ylabel(ax,ylabelText);title(ax,titles{k});style(ax);
    if k==1,legend(ax,'show','Location','southoutside','Box','off','NumColumns',2,'FontSize',7);end
    ax=nexttile(tl,3+k);plotSlopeStats(ax,slopes,col,['Slope: ' ylabelText ' / ' xlabelText],[classText ' CaMKIIa']);title(ax,'One slope per mouse');
end
saveFig(f,cfg,filename);
end
function [X,Y,slopes]=selectedPairs(P,condition,xf,yf,className)
X=cell(1,numel(P.animalIDs));Y=X;slopes=nan(numel(P.animalIDs),1);
for m=1:numel(P.animalIDs)
    id=P.animalIDs{m};if ~isfield(P.animals,id)||~isfield(P.animals.(id),condition),continue;end
    ss=P.animals.(id).(condition).sides;names=fieldnames(ss);x=[];y=[];
    for h=1:numel(names)
        S=ss.(names{h});xx=S.(xf);yy=S.(yf);
        g=S.(className) & S.valid & isfinite(xx) & isfinite(yy);
        x=[x;xx(g)];y=[y;yy(g)];
    end
    X{m}=x;Y{m}=y;
    if numel(x)>=4&&std(x)>eps,b=robustfit(x,y,'bisquare');slopes(m)=b(2);end
end
end
function plotSlopeStats(ax,values,col,ylabelText,classLabel)
hold(ax,'on');good=find(isfinite(values));
for m=good(:)',scatter(ax,1,values(m),27,col.mouse(m,:),'filled');end
v=values(good);
if ~isempty(v)
    [mu,ci95]=mouseMeanCI95(v(:));
    if isfinite(ci95),errorbar(ax,1,mu,ci95,'k-','CapSize',5,'LineWidth',1.4);
    else,plot(ax,1,mu,'ks','MarkerSize',5);end
end
if numel(v)>=3&&std(v)>eps,[~,p]=ttest(v);subtitle(ax,sprintf('Slope vs 0: p=%.3g, n=%d mice',p,numel(v)));else,subtitle(ax,sprintf('n=%d mice',numel(v)));end
xlim(ax,[.5 1.5]);xticks(ax,1);xticklabels(ax,{classLabel});ylabel(ax,ylabelText);style(ax);
end

function xcorrFigure(P,cfg,conds,titles,col)
% Pupil-CBV xcorr retained as a descriptive supplement (all matched QC trials).
% CaMKIIa-CBV xcorr, separately, uses high-CaMKIIa trials only.
[f,tl]=page(2,2);
for k=1:3
    A=collect(P,conds{k});if isempty(A.time),continue;end
    ax=nexttile(tl,k);hold(ax,'on');
    for m=1:numel(P.animalIDs)
        if any(isfinite(A.xcorr(m,:)))
            plot(ax,A.lags,A.xcorr(m,:),'-','Color',col.mouse(m,:),'DisplayName',P.animalIDs{m});
        end
    end
    plot(ax,A.lags,mean(A.xcorr,1,'omitnan'),'k-','LineWidth',2,'DisplayName','Mouse mean');
    xline(ax,0,'-','Color',[.65 .65 .65],'HandleVisibility','off');xlim(ax,cfg.xcorrLag);
    xlabel(ax,'Lag (s): positive = pupil leads CBV');ylabel(ax,'Pearson r');title(ax,titles{k});style(ax);
    if k==1,legend(ax,'show','Location','southoutside','Box','off','FontSize',7);end
end
saveFig(f,cfg,'Figure3_Supplement_PupilCBV_XCorr');
end

function pointwiseFigure(P,cfg,conds,titles,col)
[f,tl]=page(2,2);
for k=1:3
    ax=nexttile(tl,k);hold(ax,'on');
    for m=1:numel(P.animalIDs)
        id=P.animalIDs{m};if ~isfield(P.animals,id)||~isfield(P.animals.(id),conds{k}),continue;end
        sides=P.animals.(id).(conds{k}).sides;names=fieldnames(sides);x=[];y=[];
        for h=1:numel(names)
            S=sides.(names{h});ii=find(S.time>=cfg.heatmapWindow(1)&S.time<=cfg.heatmapWindow(2));ii=ii(1:cfg.pointwiseStride:end);
            xx=S.pupilTrials(S.valid,ii);yy=S.cbvTrials(S.valid,ii);x=[x;xx(:)];y=[y;yy(:)];
        end
        good=isfinite(x)&isfinite(y);x=x(good);y=y(good);if isempty(x),continue;end
        idx=round(linspace(1,numel(x),min(numel(x),cfg.maxPointwisePointsPerMouse)));
        scatter(ax,x(idx),y(idx),5,'k','filled','MarkerFaceAlpha',.08);
    end
    xlabel(ax,'Pupil z-diameter');ylabel(ax,'Matched CBV (%)');title(ax,titles{k});style(ax);
end
saveFig(f,cfg,'Figure2_Supplement4_PupilCBV_PointwiseScatter');
end
function individualFigure(P,cfg,conds,titles,col)
[f,tl]=page(2,3);
for k=1:3
    A=collect(P,conds{k});if isempty(A.time),continue;end
    ax=nexttile(tl,k);hold(ax,'on');
    for m=1:numel(P.animalIDs),plot(ax,A.time,A.pupil(m,:),'-','Color',col.mouse(m,:));end
    autoY(ax,A.time,A.pupil,cfg.plotWindow);ylabel(ax,'Pupil z-diameter');title(ax,titles{k});eventAxis(ax,conds{k},cfg);
    ax=nexttile(tl,3+k);hold(ax,'on');
    for m=1:numel(P.animalIDs),plot(ax,A.time,smoothCBV(A.cbv(m,:),A.time,cfg),'-','Color',col.mouse(m,:));end
    autoY(ax,A.time,smoothCBV(A.cbv,A.time,cfg),cfg.plotWindow);ylabel(ax,'CBV (%)');eventAxis(ax,conds{k},cfg);
end
saveFig(f,cfg,'Figure2_Supplement2_PupilCBV_IndividualMice');
end
function heatmaps(P,cfg,condition,label,col)
% Neural peak sort only; use identical event indices for all four matrices.
t=[];ca=[];pupil=[];cbv=[];whisk=[];breaks=[];
for m=1:numel(P.animalIDs)
    id=P.animalIDs{m};if ~isfield(P.animals,id)||~isfield(P.animals.(id),condition),continue;end
    ss=P.animals.(id).(condition).sides;names=fieldnames(ss);
    for h=1:numel(names)
        S=ss.(names{h});if isempty(t),t=S.time;else,assert(max(abs(t-S.time))<1e-7,'Time mismatch');end
        good=find(S.valid);if isempty(good),continue;end
        [~,ord]=sort(S.earlyCa(good),'descend');good=good(ord);
        ca=[ca;S.caTrials(good,:)];pupil=[pupil;S.pupilTrials(good,:)];
        cbv=[cbv;S.cbvTrials(good,:)];whisk=[whisk;S.whiskTrials(good,:)];breaks=[breaks;size(ca,1)];
    end
end
[f,tl]=page(2,2);
if ~isempty(t)
    sel=t>=cfg.heatmapWindow(1)&t<=cfg.heatmapWindow(2);
    t=t(sel);ca=ca(:,sel);pupil=pupil(:,sel);cbv=cbv(:,sel);whisk=whisk(:,sel);
end
X={ca,pupil,cbv,whisk};labels={'CaMKIIa sorting signal','Matched pupil','Matched CBV','Matched whisker speed'};
colors={col.ca,col.pupil,col.cbv,col.whisk};
for j=1:4
    ax=nexttile(tl,j);if isempty(t)||isempty(X{j}),axis(ax,'off');continue;end
    drawHeat(ax,t,X{j},breaks,condition,labels{j},colors{j},cfg,j==4);
end
sgtitle(tl,['CaMKIIa-sorted matched trials | ' label]);
saveFig(f,cfg,['Figure2_Supplement3_PupilCBV_CaMKIIaSortedHeatmaps_' condition]);
end
function A=collect(P,condition)
A=struct('time',[]);keys={'pupilMean','cbvMean','xcorr'};names={'pupil','cbv','xcorr'};
for m=1:numel(P.animalIDs)
    id=P.animalIDs{m};if isfield(P.animals,id)&&isfield(P.animals.(id),condition)
        d=P.animals.(id).(condition);A.time=d.time;A.lags=d.lags;break;
    end
end
if isempty(A.time),return;end
for j=1:numel(names)
    n=numel(A.time);if j==3,n=numel(A.lags);end
    A.(names{j})=nan(numel(P.animalIDs),n);
end
for m=1:numel(P.animalIDs)
    id=P.animalIDs{m};if ~isfield(P.animals,id)||~isfield(P.animals.(id),condition),continue;end
    d=P.animals.(id).(condition);
    for j=1:numel(names),A.(names{j})(m,:)=d.(keys{j});end
end
end
function Y=smoothCBV(X,t,cfg)
Y=X;if isempty(X)||numel(t)<5||size(X,2)~=numel(t),return;end
method=lower(char(cfg.cbvPlotSmoothMethod));if strcmp(method,'none'),return;end
dt=median(diff(t));w=max(3,round(cfg.cbvPlotSmoothSec/dt));w=min(w,numel(t));
if strcmp(method,'sgolay')
    if mod(w,2)==0,w=w-1;end
    if w>=3,Y=smoothdata(X,2,'sgolay',w,'omitnan');end
elseif strcmp(method,'median'),Y=smoothdata(X,2,'movmedian',w,'omitnan');
else,error('Unknown CBV plot smoother');end
end
function drawHeat(ax,t,X,breaks,condition,label,color,cfg,nonnegative)
imagesc(ax,t,1:size(X,1),X);axis(ax,'xy');hold(ax,'on');v=X(isfinite(X));
if isempty(v),axis(ax,'off');return;end
if nonnegative
    top=max(eps,prctile(v,cfg.heatmapPercentile));clim(ax,[0 top]);colormap(ax,interp1([0 1],[1 1 1;color],linspace(0,1,256)));
else
    cap=max(eps,prctile(abs(v),cfg.heatmapPercentile));clim(ax,[-cap cap]);colormap(ax,diverge(color));
end
xline(ax,0,'-','Color',[1 1 1],'LineWidth',1);if ~strcmp(condition,'Whisking'),xline(ax,1,'-','Color',[1 1 1],'LineWidth',1);end
for j=1:numel(breaks)-1,yline(ax,breaks(j)+.5,'-','Color',[.15 .15 .15]);end
colorbar(ax);xlabel(ax,'Peri-event time (s)');ylabel(ax,'Matched trial number');title(ax,label);set(ax,'FontSize',8,'Box','off','TickDir','out');
end
function cm=diverge(pos)
n=128;z=linspace(0,1,n)';neg=[.38 .38 .38];cm=[neg.*(1-z)+ones(n,3).*z;ones(n,3).*(1-z)+pos.*z];
end
function eventAxis(ax,cond,cfg)
xlim(ax,cfg.plotWindow);
if ~strcmp(cond,'Whisking')
    b=ylim(ax);patch(ax,[cfg.stimPeriod(1) cfg.stimPeriod(2) cfg.stimPeriod(2) cfg.stimPeriod(1)],[b(1) b(1) b(2) b(2)],[.7 .7 .7],'FaceAlpha',.14,'EdgeColor','none','HandleVisibility','off');
    xline(ax,cfg.stimPeriod(1),'-','Color',[.45 .45 .45],'LineWidth',.6,'HandleVisibility','off');
    xline(ax,cfg.stimPeriod(2),'-','Color',[.45 .45 .45],'LineWidth',.6,'HandleVisibility','off');ylim(ax,b);
end
xlabel(ax,'Peri-event time (s)');style(ax);
end
function autoY(ax,t,rows,view)
idx=t>=view(1)&t<=view(2);v=rows(:,idx);v=v(isfinite(v));if isempty(v),return;end
padding=max((max(v)-min(v))*.08,.01);ylim(ax,[min(v)-padding max(v)+padding]);
end
function style(ax)
set(ax,'FontName','Arial','FontSize',8,'Box','off','TickDir','out');axis(ax,'square');
end
function [f,tl]=page(nr,nc)
f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.5 11],'Renderer','painters');
set(f,'PaperUnits','inches','PaperSize',[8.5 11],'PaperOrientation','portrait','PaperPositionMode','manual','PaperPosition',[0 0 8.5 11]);
tl=tiledlayout(f,nr,nc,'Padding','compact','TileSpacing','compact');
end
function saveFig(f,cfg,name)
set(f,'Units','inches','Position',[.5 .5 8.5 11],'PaperUnits','inches','PaperSize',[8.5 11],...
    'PaperOrientation','portrait','PaperPositionMode','manual','PaperPosition',[0 0 8.5 11],'InvertHardcopy','off');
if cfg.saveFigures
    if ~isfolder(cfg.outputFolder),mkdir(cfg.outputFolder);end
    base=fullfile(cfg.outputFolder,name);savefig(f,[base '.fig']);print(f,[base '.pdf'],'-dpdf','-painters');print(f,[base '.png'],'-dpng','-r300');
end
close(f);fprintf('Saved Letter portrait: %s\n',name);
end

function [mu,CI95] = mouseMeanCI95(X)
% Exact user 95% CI formula, with one independent mouse per row here.
Neff = sum(~isnan(X),1);
mu   = mean(X,1,'omitnan');
SD   = std(X,0,1,'omitnan');
SEM  = SD ./ sqrt(max(Neff,1));
tcrit = tinv(0.975,max(Neff-1,1));
tcrit(Neff < 2) = NaN;
CI95 = tcrit .* SEM;
end
