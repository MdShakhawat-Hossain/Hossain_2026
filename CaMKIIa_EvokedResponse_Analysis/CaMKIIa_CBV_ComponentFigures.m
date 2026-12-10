function CaMKIIa_CBV_ComponentFigures(C,cfg,P)
% One figure suite. Pupil may be excluded independently.
% CBV smoothing is ONLY for display of time-course lines.
if nargin<3,P=[];end
col.ca=[.53 .30 .62];col.pupil=[.18 .18 .18];col.cbv=[.82 .13 .20];
col.whisk=[.24 .24 .24];col.low=[.65 .65 .65];col.mouse=lines(numel(C.animalIDs));
conds=C.conditions;
titles={'Sensory whisker stimulation','Auditory stimulation','Volitional whisking (2-5 s)'};
if cfg.makeOverview,overview(C,P,cfg,conds,titles,col);end
if cfg.makeClassFigures
    grouped(C,P,cfg,conds,titles,col,'ca');
    grouped(C,P,cfg,conds,titles,col,'whisk');
end
if cfg.makeScatter
    componentScatter(C,cfg,conds,titles,col);
    if cfg.makeLowCaMKIIaFigures,lowComponentScatter(C,cfg,conds,titles,col);end
end
if cfg.makePointwiseScatter,pointwiseFigure(C,cfg,conds,titles,col);end
if cfg.makeXCorr
    xcorrFigure(C,cfg,conds,titles,col);
    if cfg.makeLowCaMKIIaFigures,lowXCorrFigure(C,cfg,conds,titles,col);end
end
if cfg.makeIndividualSupplement,individualFigure(C,cfg,conds,titles,col);end
if cfg.makeHeatmaps
    for k=1:3,heatmaps(C,cfg,conds{k},titles{k},col);end
end
if cfg.makeHemisphereValidation,hemisphereFigures(C,cfg,conds,titles,col);end
end

function overview(C,P,cfg,conds,titles,col)
% Exactly 4 rows x 3 columns: whisk speed / pupil / CaMKIIa / CBV.
[f,tl]=page(4,3);
for k=1:3
    A=collect(C,conds{k});if isempty(A.time),continue;end
    ax=nexttile(tl,k);hold(ax,'on');meanTrace(ax,A.time,eventRows(C,conds{k},'whisk','all'),col.whisk,'Whisker speed',[]);ylim(ax,cfg.whiskLimits);ylabel(ax,'Whisker speed (deg/s)');title(ax,titles{k});eventAxis(ax,conds{k},cfg);
    ax=nexttile(tl,3+k);hold(ax,'on');
    if ~isempty(P)
        D=collectPupil(P,conds{k},C.animalIDs,A.time);
        meanTrace(ax,A.time,eventRows(P,conds{k},'pupil','all'),col.pupil,'Pupil',[]);
    end
    ylim(ax,cfg.pupilLimits);ylabel(ax,'Pupil z-diameter');eventAxis(ax,conds{k},cfg);
    ax=nexttile(tl,6+k);hold(ax,'on');meanTrace(ax,A.time,eventRows(C,conds{k},'ca','all'),col.ca,'CaMKIIa',[]);ylim(ax,cfg.caLimits);ylabel(ax,'CaMKIIa (%)');eventAxis(ax,conds{k},cfg);
    ax=nexttile(tl,9+k);hold(ax,'on');meanTrace(ax,A.time,eventRows(C,conds{k},'cbv','all'),col.cbv,'CBV',cfg);ylim(ax,cfg.cbvLimits);ylabel(ax,'CBV (%)');eventAxis(ax,conds{k},cfg);
end
saveFig(f,cfg,'Figure1_Overview_WhiskPupilCaMKIIaCBV');
end

function grouped(C,P,cfg,conds,titles,col,mode)
% 4 x 3 class traces on one Letter page, paired mouse statistics on another.
% Exactly one paired high-vs-low line per mouse in each statistic panel.
if strcmp(mode,'ca')
    signalFields={'whiskCaStrong','strongPupil','strongCa','strongCBV'};
    lowFields={'whiskCaWeak','weakPupil','weakCa','weakCBV'};
    names={'Whisker speed','Pupil z-diameter','CaMKIIa','CBV'};
    units={'Whisker speed (deg/s)','Pupil z-diameter','CaMKIIa (%)','CBV (%)'};
    fname='Figure2_CaMKIIaClassResponses';
    statname='Figure2_CaMKIIaClass_MouseStatistics';
    highLabel='High CaMKIIa';lowLabel='Low CaMKIIa';
else
    signalFields={'whiskHighTrace','pupilWhiskHigh','caWhiskHigh','cbvWhiskHigh'};
    lowFields={'whiskLowTrace','pupilWhiskLow','caWhiskLow','cbvWhiskLow'};
    names={'Whisker speed','Pupil z-diameter','CaMKIIa','CBV'};
    units={'Whisker speed (deg/s)','Pupil z-diameter','CaMKIIa (%)','CBV (%)'};
    fname='Figure2_Supplement1_WhiskingClassResponses';
    statname='Figure2_Supplement1_WhiskingClass_MouseStatistics';
    highLabel='High whisking';lowLabel='Low whisking';
end
[f,tl]=page(4,3);
for k=1:3
    A=collect(C,conds{k});if isempty(A.time),continue;end
    B=collectPupil(P,conds{k},C.animalIDs,A.time);
    for j=1:4
        ax=nexttile(tl,(j-1)*3+k);hold(ax,'on');
        if j==2,source=B;else,source=A;end
        hi=source.(signalFields{j});lo=source.(lowFields{j});
        smoothing=[];if j==4,smoothing=cfg;end
        meanTrace(ax,A.time,eventRowsForPanel(C,P,conds{k},j,mode,'high'),signalColor(j,col),highLabel,smoothing);
        meanTrace(ax,A.time,eventRowsForPanel(C,P,conds{k},j,mode,'low'),col.low,lowLabel,smoothing);
        ylabel(ax,units{j});title(ax,[titles{k} ' | ' names{j}],'FontSize',8);
        if j==1,ylim(ax,cfg.whiskLimits);end
        if j==2,ylim(ax,cfg.pupilLimits);end
        if j==3,ylim(ax,cfg.caLimits);end
        if j==4,ylim(ax,cfg.cbvLimits);end
        eventAxis(ax,conds{k},cfg);
        if k==1&&j==1,legend(ax,'show','Location','southoutside','Box','off');end
    end
end
saveFig(f,cfg,fname);
[f,tl]=page(4,3);
for k=1:3
    A=collect(C,conds{k});if isempty(A.time),continue;end
    B=collectPupil(P,conds{k},C.animalIDs,A.time);
    for j=1:4
        ax=nexttile(tl,(j-1)*3+k);
        if j==2,source=B;else,source=A;end
        if strcmp(mode,'ca')
            if j==1,differenceField='whiskAmplitude';elseif j==2,differenceField='peakPupil';elseif j==3,differenceField='caAmplitude';else,differenceField='peakCBV';end
            hfield='strong';lfield='weak';
        else
            if j==1,differenceField='whiskAmplitude';elseif j==2,differenceField='peakPupil';elseif j==3,differenceField='caAmplitude';else,differenceField='peakCBV';end
            hfield='whiskHigh';lfield='whiskLow';
        end
        pairedStats(ax,source,differenceField,hfield,lfield,col,highLabel,lowLabel,units{j});
        title(ax,[titles{k} ' | ' names{j}],'FontSize',8);
    end
end
saveFig(f,cfg,statname);
end

function pairedStats(ax,A,valueField,hfield,lfield,col,hiLabel,loLabel,units)
hold(ax,'on');n=numel(A.ids);values=nan(n,2);
for m=1:n
    S=A.sides{m};if isempty(S),continue;end
    nm=fieldnames(S);sideVals=nan(numel(nm),2);
    for h=1:numel(nm)
        d=S.(nm{h});if ~isfield(d,valueField),continue;end
        x=d.(valueField);high=d.(hfield);low=d.(lfield);
        if any(high),sideVals(h,1)=mean(x(high),'omitnan');end
        if any(low),sideVals(h,2)=mean(x(low),'omitnan');end
    end
    values(m,:)=mean(sideVals,1,'omitnan');
    if all(isfinite(values(m,:)))
        plot(ax,[1 2],values(m,:),'-','Color',col.mouse(m,:),'LineWidth',1);
        scatter(ax,[1 2],values(m,:),25,repmat(col.mouse(m,:),2,1),'filled');
    end
end
paired=all(isfinite(values),2);v=values(paired,:);nPairs=size(v,1);
if nPairs>0
    [mu,ci95]=mouseMeanCI95(v);
    for i=1:2
        if isfinite(ci95(i))
            errorbar(ax,i,mu(i),ci95(i),'k-','LineWidth',1.4,'CapSize',5);
        else
            plot(ax,i,mu(i),'ks','MarkerSize',5);
        end
    end
end
if nPairs>=3 && std(v(:,1)-v(:,2))>eps
    [~,p]=ttest(v(:,1),v(:,2));
    subtitle(ax,sprintf('Paired t-test: p=%.3g, n=%d mice',p,nPairs),'FontSize',7);
else
    subtitle(ax,sprintf('Paired mice: n=%d',nPairs),'FontSize',7);
end
xlim(ax,[.5 2.5]);xticks(ax,[1 2]);xticklabels(ax,{hiLabel,loLabel});
ylabel(ax,units);style(ax);
end

function componentScatter(C,cfg,conds,titles,col)
% HIGH CaMKIIa trials ONLY. One fit and one robust slope per mouse.
[f,tl]=page(2,3);
for k=1:3
    [X,Y,ids,slopes]=pairValues(C,conds{k},'caAmplitude','peakCBV');
    ax=nexttile(tl,k);plotScatterMouseFits(ax,X,Y,ids,col);
    xlabel(ax,'High-CaMKIIa trial: CaMKIIa peak (%)');ylabel(ax,'Matched CBV peak (%)');title(ax,titles{k});style(ax);
    ax=nexttile(tl,3+k);slopeStats(ax,slopes,col,'CBV peak / CaMKIIa peak slope');title(ax,'One high-class slope per mouse');
end
saveFig(f,cfg,'Figure3A_CaMKIIa_vs_CBV_HighCaMKIIaTrials');
end
function lowComponentScatter(C,cfg,conds,titles,col)
% Low-class companion: exactly the high-class layout, fits and slope tests.
[f,tl]=page(2,3);
for k=1:3
    [X,Y,ids,slopes]=pairValues(C,conds{k},'caAmplitude','peakCBV','weak');
    ax=nexttile(tl,k);plotScatterMouseFits(ax,X,Y,ids,col);
    xlabel(ax,'Low-CaMKIIa trial: CaMKIIa peak (%)');
    ylabel(ax,'Matched CBV peak (%)');title(ax,titles{k});style(ax);
    ax=nexttile(tl,3+k);
    slopeStats(ax,slopes,col,'CBV peak / CaMKIIa peak slope','Low CaMKIIa');
    title(ax,'One low-class slope per mouse');
end
saveFig(f,cfg,'Figure3A_CaMKIIa_vs_CBV_LowCaMKIIaTrials');
end

function [X,Y,ids,slopes]=pairValues(C,condition,xf,yf,className)
if nargin<5,className='strong';end
ids=C.animalIDs;X=cell(1,numel(ids));Y=X;slopes=nan(numel(ids),1);
for m=1:numel(ids)
    id=ids{m};if ~isfield(C.animals,id)||~isfield(C.animals.(id),condition),continue;end
    ss=C.animals.(id).(condition).sides;names=fieldnames(ss);x=[];y=[];
    for h=1:numel(names)
        S=ss.(names{h});mask=S.(className) & S.valid;xx=S.(xf);yy=S.(yf);
        good=mask & isfinite(xx) & isfinite(yy);x=[x;xx(good)];y=[y;yy(good)];
    end
    X{m}=x;Y{m}=y;
    if numel(x)>=4&&std(x)>eps,b=robustfit(x,y,'bisquare');slopes(m)=b(2);end
end
end
function plotScatterMouseFits(ax,X,Y,ids,col)
hold(ax,'on');
for m=1:numel(ids)
    x=X{m};y=Y{m};if isempty(x),continue;end
    scatter(ax,x,y,11,col.mouse(m,:),'filled','MarkerFaceAlpha',.25,'DisplayName',ids{m});
    if numel(x)>=4&&std(x)>eps
        b=robustfit(x,y,'bisquare');xx=prctile(x,[5 95]);
        plot(ax,xx,b(1)+b(2)*xx,'-','Color',col.mouse(m,:),'LineWidth',1.3,'HandleVisibility','off');
    end
end
end
function slopeStats(ax,values,col,ylabelText,classLabel)
if nargin<5,classLabel='High CaMKIIa';end
hold(ax,'on');good=find(isfinite(values));
for i=good(:)',scatter(ax,1,values(i),26,col.mouse(i,:),'filled');end
v=values(good);if ~isempty(v)
    [mu,ci95]=mouseMeanCI95(v(:));
    if isfinite(ci95),errorbar(ax,1,mu,ci95,'k-','LineWidth',1.4,'CapSize',5);
    else,plot(ax,1,mu,'ks','MarkerSize',5);end
end
if numel(v)>=3&&std(v)>eps,[~,p]=ttest(v);subtitle(ax,sprintf('Slope vs 0: p=%.3g; n=%d mice',p,numel(v)));else,subtitle(ax,sprintf('n=%d mice',numel(v)));end
xlim(ax,[.5 1.5]);xticks(ax,1);xticklabels(ax,{classLabel});ylabel(ax,ylabelText);style(ax);
end

function xcorrFigure(C,cfg,conds,titles,col)
% Correlate within each HIGH-CaMKIIa trial, then average by side and mouse.
% Positive lag: CaMKIIa leads CBV; never peak-select and never residual-xcorr.
[f,tl]=page(2,2);
for k=1:3
    A=collect(C,conds{k});if isempty(A.time),continue;end
    ax=nexttile(tl,k);hold(ax,'on');
    for m=1:numel(C.animalIDs)
        if any(isfinite(A.xcorr(m,:)))
            plot(ax,A.lags,A.xcorr(m,:),'-','Color',col.mouse(m,:),'LineWidth',1,'DisplayName',C.animalIDs{m});
        end
    end
    plot(ax,A.lags,mean(A.xcorr,1,'omitnan'),'-','Color',[0 0 0],'LineWidth',2,'DisplayName','Mouse mean');
    xline(ax,0,'-','Color',[.65 .65 .65],'HandleVisibility','off');
    xlim(ax,cfg.xcorrLag);xlabel(ax,'Lag (s): positive = CaMKIIa leads CBV');
    ylabel(ax,'Pearson r (high CaMKIIa trials)');title(ax,titles{k});style(ax);
    if k==1,legend(ax,'show','Location','southoutside','Box','off','FontSize',7);end
end
saveFig(f,cfg,'Figure3_Supplement_CaMKIIaCBV_XCorr_HighCaMKIIaTrials');
end

function lowXCorrFigure(C,cfg,conds,titles,col)
% Low CaMKIIa versus CBV, matched trial-based Pearson lag curves.
% Same axis, layout, data averaging, and style as high-class xcorr.
[f,tl]=page(2,2);
for k=1:3
    A=collect(C,conds{k});if isempty(A.time),continue;end
    ax=nexttile(tl,k);hold(ax,'on');
    for m=1:numel(C.animalIDs)
        if any(isfinite(A.lowXCorr(m,:)))
            plot(ax,A.lags,A.lowXCorr(m,:),'-','Color',col.mouse(m,:), ...
                'LineWidth',1,'DisplayName',C.animalIDs{m});
        end
    end
    plot(ax,A.lags,mean(A.lowXCorr,1,'omitnan'),'-','Color',[0 0 0], ...
        'LineWidth',2,'DisplayName','Mouse mean');
    xline(ax,0,'-','Color',[.65 .65 .65],'HandleVisibility','off');
    xlim(ax,cfg.xcorrLag);
    xlabel(ax,'Lag (s): positive = CaMKIIa leads CBV');
    ylabel(ax,'Pearson r (low CaMKIIa trials)');title(ax,titles{k});style(ax);
    if k==1,legend(ax,'show','Location','southoutside','Box','off','FontSize',7);end
end
saveFig(f,cfg,'Figure3_Supplement_CaMKIIaCBV_XCorr_LowCaMKIIaTrials');
end

function pointwiseFigure(C,cfg,conds,titles,col)
[f,tl]=page(2,2);
for k=1:3
    ax=nexttile(tl,k);hold(ax,'on');
    for m=1:numel(C.animalIDs)
        id=C.animalIDs{m};if ~isfield(C.animals,id)||~isfield(C.animals.(id),conds{k}),continue;end
        ss=C.animals.(id).(conds{k}).sides;names=fieldnames(ss);x=[];y=[];
        for h=1:numel(names)
            S=ss.(names{h});ii=find(S.time>=cfg.heatmapWindow(1)&S.time<=cfg.heatmapWindow(2));ii=ii(1:cfg.pointwiseStride:end);
            a=S.caTrials(S.valid,ii);b=S.cbvTrials(S.valid,ii);x=[x;a(:)];y=[y;b(:)];
        end
        ok=isfinite(x)&isfinite(y);x=x(ok);y=y(ok);if isempty(x),continue;end
        sel=round(linspace(1,numel(x),min(numel(x),cfg.maxPointwisePointsPerMouse)));
        scatter(ax,x(sel),y(sel),5,'k','filled','MarkerFaceAlpha',.08);
    end
    xlabel(ax,'CaMKIIa (%)');ylabel(ax,'Matched CBV (%)');title(ax,titles{k});style(ax);
end
saveFig(f,cfg,'Figure1_Supplement4_CaMKIIaCBV_PointwiseScatter');
end

function individualFigure(C,cfg,conds,titles,col)
[f,tl]=page(2,3);
for k=1:3
    A=collect(C,conds{k});if isempty(A.time),continue;end
    ax=nexttile(tl,k);hold(ax,'on');
    for m=1:numel(A.ids),plot(ax,A.time,A.ca(m,:),'-','Color',col.mouse(m,:),'LineWidth',1);end
    autoY(ax,A.time,A.ca,cfg.plotWindow);ylabel(ax,'CaMKIIa (%)');title(ax,titles{k});eventAxis(ax,conds{k},cfg);
    ax=nexttile(tl,3+k);hold(ax,'on');
    for m=1:numel(A.ids),plot(ax,A.time,smoothCBV(A.cbv(m,:),A.time,cfg),'-','Color',col.mouse(m,:),'LineWidth',1);end
    autoY(ax,A.time,smoothCBV(A.cbv,A.time,cfg),cfg.plotWindow);ylabel(ax,'CBV (%)');eventAxis(ax,conds{k},cfg);
end
saveFig(f,cfg,'Figure1_Supplement2_CaMKIIaCBV_IndividualMice');
end

function heatmaps(C,cfg,condition,label,col)
% Same CaMKIIa ordering applied to neural, CBV and whisker-speed rows.
t=[];ca=[];cbv=[];whisk=[];breaks=[];
for m=1:numel(C.animalIDs)
    id=C.animalIDs{m};if ~isfield(C.animals,id)||~isfield(C.animals.(id),condition),continue;end
    ss=C.animals.(id).(condition).sides;names=fieldnames(ss);
    for h=1:numel(names)
        S=ss.(names{h});if isempty(t),t=S.time;else,assert(max(abs(t-S.time))<1e-7,'Time mismatch');end
        good=find(S.valid);if isempty(good),continue;end
        [~,ord]=sort(S.caAmplitude(good),'descend');good=good(ord);
        ca=[ca;S.caTrials(good,:)];cbv=[cbv;S.cbvTrials(good,:)];
        whisk=[whisk;S.whiskTrials(good,:)];breaks=[breaks;size(ca,1)];
    end
end
[f,tl]=page(2,2);
if ~isempty(t)
    sel=t>=cfg.heatmapWindow(1)&t<=cfg.heatmapWindow(2);
    t=t(sel);ca=ca(:,sel);cbv=cbv(:,sel);whisk=whisk(:,sel);
end
X={ca,cbv,whisk};labels={'CaMKIIa','Matched CBV','Matched whisker speed'};
colors={col.ca,col.cbv,col.whisk};
for j=1:3
    ax=nexttile(tl,j);if isempty(t)||isempty(X{j}),axis(ax,'off');continue;end
    drawHeat(ax,t,X{j},breaks,condition,labels{j},colors{j},cfg,j==3);
end
ax=nexttile(tl,4);axis(ax,'off');
sgtitle(tl,['Matched CaMKIIa-sorted trials | ' label]);
saveFig(f,cfg,['Figure1_Supplement3_CaMKIIaCBV_Heatmaps_' condition]);
end

function hemisphereFigures(C,cfg,conds,titles,col)
% Cross-correlation LH against RH only. No autocorrelation.
[f,tl]=page(2,3);
for k=1:3
    for j=1:2
        ax=nexttile(tl,(j-1)*3+k);hold(ax,'on');traces=[];lags=[];
        for m=1:numel(C.animalIDs)
            id=C.animalIDs{m};if ~isfield(C.hemisphere,id)||~isfield(C.hemisphere.(id),conds{k}),continue;end
            H=C.hemisphere.(id).(conds{k});lags=H.lags;
            if j==1,x=H.caCross;else,x=H.cbvCross;end
            traces=[traces;x];plot(ax,lags,x,'-','Color',col.mouse(m,:),'DisplayName',id);
        end
        if ~isempty(traces),plot(ax,lags,mean(traces,1,'omitnan'),'k-','LineWidth',2,'DisplayName','Mouse mean');end
        xline(ax,0,'-','Color',[.65 .65 .65]);xlim(ax,cfg.hemCorrLag);
        xlabel(ax,'LH-to-RH lag (s)');if j==1,ylabel(ax,'LH–RH CaMKIIa Pearson r');else,ylabel(ax,'LH–RH CBV Pearson r');end
        title(ax,titles{k});style(ax);
        if j==1&&k==1,legend(ax,'show','Location','southoutside','Box','off');end
    end
end
saveFig(f,cfg,'Figure1_Supplement1_HemisphereCrossCorrelation');
end

function A=collect(C,cond)
A=struct('time',[],'ids',{C.animalIDs},'sides',{cell(1,numel(C.animalIDs))});
names={'ca','cbv','whisk','strongCa','weakCa','strongCBV','weakCBV','whiskCaStrong','whiskCaWeak','caWhiskHigh','caWhiskLow','cbvWhiskHigh','cbvWhiskLow','whiskHighTrace','whiskLowTrace','xcorr','lowXCorr'};
keys={'caMean','cbvMean','whiskMean','strongCa','weakCa','strongCBV','weakCBV','whiskCaStrong','whiskCaWeak','caWhiskHigh','caWhiskLow','cbvWhiskHigh','cbvWhiskLow','whiskHighTrace','whiskLowTrace','xcorr','lowXCorr'};
for m=1:numel(C.animalIDs)
    id=C.animalIDs{m};if isfield(C.animals,id)&&isfield(C.animals.(id),cond)
        d=C.animals.(id).(cond);A.time=d.time;A.lags=d.lags;break;
    end
end
if isempty(A.time),return;end
for f=1:numel(names)
    n=numel(A.time);if any(strcmp(names{f},{'xcorr','lowXCorr'})),n=numel(A.lags);end
    A.(names{f})=nan(numel(C.animalIDs),n);
end
for m=1:numel(C.animalIDs)
    id=C.animalIDs{m};if ~isfield(C.animals,id)||~isfield(C.animals.(id),cond),continue;end
    d=C.animals.(id).(cond);A.sides{m}=d.sides;
    for f=1:numel(names)
        key=keys{f};if isfield(d,key),A.(names{f})(m,:)=d.(key);end
    end
    % Whisk-high/low traces are distinct from the overall whisk mean.
    for type={'whiskHighTrace','whiskLowTrace'}
        fld=type{1};if isfield(d,fld),A.(fld)(m,:)=d.(fld);end
    end
end
end
function B=collectPupil(P,condition,ids,t)
B=struct('time',t,'ids',{ids},'sides',{cell(1,numel(ids))});
fields={'pupil','strongPupil','weakPupil','pupilWhiskHigh','pupilWhiskLow'};
keys={'pupilMean','strongPupil','weakPupil','pupilWhiskHigh','pupilWhiskLow'};
for k=1:numel(fields),B.(fields{k})=nan(numel(ids),numel(t));end
if isempty(P),return;end
for m=1:numel(ids)
    id=ids{m};if ~isfield(P.animals,id)||~isfield(P.animals.(id),condition),continue;end
    d=P.animals.(id).(condition);B.sides{m}=d.sides;
    for k=1:numel(fields),B.(fields{k})(m,:)=d.(keys{k});end
end
end
function color=signalColor(j,col)
if j==1,color=col.whisk;elseif j==2,color=col.pupil;elseif j==3,color=col.ca;else,color=col.cbv;end
end

function X=eventRowsForPanel(C,P,condition,signalIndex,mode,strength)
% Return original event-level traces, never averaged mouse-level traces.
if strcmp(mode,'ca')
    if strcmp(strength,'high'),classField='strong';else,classField='weak';end
else
    if strcmp(strength,'high'),classField='whiskHigh';else,classField='whiskLow';end
end
if signalIndex==1
    X=eventRows(C,condition,'whisk',classField);
elseif signalIndex==2
    X=eventRows(P,condition,'pupil',classField);
elseif signalIndex==3
    X=eventRows(C,condition,'ca',classField);
else
    X=eventRows(C,condition,'cbv',classField);
end
end

function X=eventRows(D,condition,signal,classField)
% Each row corresponds to a matched, accepted event recording.
% CaMKIIa/CBV: physical hemisphere event records; pupil/whisking: event
% traces in the hemisphere-defined matching/classification structure.
% No averaging is done before computing the event-based confidence interval.
X=[];
if isempty(D) || ~isstruct(D) || ~isfield(D,'animals'),return;end
switch signal
    case 'ca',name='caTrials';
    case 'cbv',name='cbvTrials';
    case 'whisk',name='whiskTrials';
    case 'pupil',name='pupilTrials';
    otherwise,error('Unknown signal %s',signal);
end
for m=1:numel(D.animalIDs)
    animal=D.animalIDs{m};
    if ~isfield(D.animals,animal) || ~isfield(D.animals.(animal),condition),continue;end
    sides=D.animals.(animal).(condition).sides;
    hemisphereNames=fieldnames(sides);
    seen=[];
    for h=1:numel(hemisphereNames)
        S=sides.(hemisphereNames{h});
        if ~isfield(S,name) || isempty(S.(name)),continue;end
        if strcmp(classField,'all'),mask=logical(S.valid(:));
        else
            if ~isfield(S,classField),continue;end
            classMask=S.(classField);
            mask=logical(classMask(:)) & logical(S.valid(:));
        end
        indices=find(mask);
        % Pupil and whisker movement are shared between hemispheres for
        % auditory/volitional events. In the unclassified overview, prevent
        % double-counting the same original physical event within a mouse.
        if strcmp(classField,'all') && ~strcmp(condition,'Contra') && ...
                any(strcmp(signal,{'whisk','pupil'}))
            original=S.originalTrialIndex(indices);
            keep=~ismember(original,seen);
            indices=indices(keep);
            seen=[seen;original(keep)];
        end
        if isempty(indices),continue;end
        values=double(S.(name)(indices,:));
        if isempty(X),X=values;
        else
            assert(size(X,2)==size(values,2),'Event time vectors differ for %s/%s',animal,condition);
            X=[X;values];
        end
    end
end
end

function meanTrace(ax,t,X,c,label,cfg)
if isempty(X)||~any(isfinite(X(:))),return;end
if ~isempty(cfg),X=smoothCBV(X,t,cfg);end
[mu,ci95]=eventMeanCI95(X);good=isfinite(ci95);
if nnz(good)>2,fill(ax,[t(good) fliplr(t(good))],[mu(good)+ci95(good) fliplr(mu(good)-ci95(good))],c,'FaceAlpha',.12,'EdgeColor','none','HandleVisibility','off');end
plot(ax,t,mu,'-','LineWidth',1.8,'Color',c,'DisplayName',label);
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
xline(ax,0,'-','Color',[1 1 1],'LineWidth',1);
if ~strcmp(condition,'Whisking'),xline(ax,1,'-','Color',[1 1 1],'LineWidth',1);end
for b=1:numel(breaks)-1,yline(ax,breaks(b)+.5,'-','Color',[.15 .15 .15]);end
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

function [mu,CI95] = eventMeanCI95(X)
% Exact user-specified 95% CI: rows are events; columns are time samples.
% For mouse-level statistics the same calculation is applied to mouse rows.
Neff = sum(~isnan(X),1);
mu   = mean(X,1,'omitnan');
SD   = std(X,0,1,'omitnan');
SEM  = SD ./ sqrt(max(Neff,1));
tcrit = tinv(0.975,max(Neff-1,1));
tcrit(Neff < 2) = NaN;
CI95 = tcrit .* SEM;
end

function [mu,CI95] = mouseMeanCI95(X)
% Identical CI formula; X rows are mice for paired dots and slope tests.
[mu,CI95] = eventMeanCI95(X);
end
