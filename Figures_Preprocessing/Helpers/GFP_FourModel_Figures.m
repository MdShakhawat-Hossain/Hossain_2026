function GFP_FourModel_Figures(cfg,index,models,cache,out)
% Final manuscript figures for four GFP-control correction models.
% Representative plots use pooled-population coefficients.
% Quantitative summaries use held-out animal evaluation.

fdir=fullfile(out,'Figures'); if ~isfolder(fdir), mkdir(fdir); end
names={'Slow-fast CBV regression','Histogram-based CBV regression', ...
    '405-nm reference regression','Joint slow-fast CBV and 405-nm regression'};
short={'Slow-fast CBV','Histogram CBV','405 reference','Joint slow-fast + 405'};
mc=[0 .447 .741;.85 .325 .098;.494 .184 .556;0 .545 .545];
E=cfg.examples; reps=cell(4,1);
H=load(fullfile(out,'HistoricalModel.mat'),'historical'); old=H.historical;
if isstruct(old)&&isfield(old,'CBVCorrection'), old=old.CBVCorrection; end
if isempty(old)&&isfile(cfg.hemoModelFile)
    H=load(cfg.hemoModelFile,'CBVCorrection'); old=H.CBVCorrection;
end

% Load each native recording once; apply population coefficients once.
for j=[1 3]
    stem=strjoin(E(j,1:3),'_'); hemi=string(E{j,3});
    assert(any(index.Stem==string(stem)),'Missing representative: %s',stem);
    R=load(fullfile(cache,[stem '.mat']));
    b=models([models.HeldOut]=="ALL" & [models.Hemisphere]==hemi);
    assert(isscalar(b),'Missing population coefficients');
    [Z,D]=GFP_ApplyModels(R,b,cfg);
    M=Z; M(:,[1 2 4 5])=GFP_LP(Z(:,[1 2 4 5]),R.Fs,1);
    [V,actualFs]=GFP_Resample([M GFP_LP(R.Y(:,2:3),R.Fs,1)],R.Fs,cfg.fitFs);
    clear M
    tv=(0:size(V,1)-1)'/actualFs/60;
    T=table(string(stem),b.NTrainingMice,b.Hist100,b.Slow,b.Fast,b.SF405,D.isoCoef(1),D.isoCoef(2), ...
        'VariableNames',{'Recording','TrainingMiceCount','HistogramSlope100','JointSlowSlope','JointFastSlope','Joint405Slope','WithinRecording405Intercept','WithinRecording405Slope'});
    writetable(T,fullfile(out,[stem '_RepresentativeCoefficients.csv']));
    for k=j:j+1
        role=char(E{k,4}); lim=E{k,5}; rate=cfg.displayFs;
        if k~=j, rate=cfg.displayFsZoom; end
        [P,t]=displayData([Z R.Y(:,2:3)],R.Fs,rate,cfg.compareDisplayHz,lim);
        r=struct('P',P,'t',t,'role',role,'title',roleName(role),'state',R.state,'stim',R.stim,'stem',stem,'lim',lim,'rate',rate);
        reps{k}=r;
        r.R=R; r.Z=Z; r.D=D;
        keep=tv>=lim(1)&tv<lim(2); Q=V(keep,:);
        s1aEvaluationFigure(r,Q,cfg,fullfile(fdir,['S1a_SlowFast_Evaluation_' role]));
        s1bDecompositionFigure(r,old,cfg,fullfile(fdir,['S1b_SlowFast_Decomposition_' role]),out);
        s2HistogramFigure(r,Q,cfg,fullfile(fdir,['S2_Histogram_CBV_' role]));
        s3ReferenceFigure(r,Q,cfg,fullfile(fdir,['S3_405_Reference_' role]));
        s4JointFigure(r,Q,cfg,fullfile(fdir,['S4_Joint_SlowFast_405_' role]));
        clear r Q
    end
    clear R Z D V
end

% Representative comparison and overlay figures.
for j=1:4
    r=reps{j}; ym=sym(r.P(:,1:5)); xm=sym(r.P(:,6));
    f=makeFig(cfg,8.5,11); tl=tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
    inputPanel(nexttile(tl),r,ym,xm,cfg,'A. GFP and CBV before correction');
    for m=1:4
        ax=nexttile(tl); hold(ax,'on');
        h1=ln(ax,r.t,r.P(:,1),cfg.colors.before); h2=ln(ax,r.t,r.P(:,m+1),cfg.colors.after);
        ylim(ax,ym); ylabel(ax,'GFP \DeltaF/F (%)'); fmt(ax,r.t);
        legend(ax,[h1 h2],{'Before','After'},'Box','off','Location','best');
        title(ax,[char(65+m) '. ' short{m}]);
    end
    overlay(nexttile(tl),r,ym,mc,short,'F. Correction comparison');
    title(tl,r.title,'Interpreter','none');
    saveVector(f,fullfile(fdir,[r.stem '_' r.role '_Comparison']));

    f=makeFig(cfg,8.5,11); tl=tiledlayout(f,2,1,'TileSpacing','compact','Padding','compact');
    inputPanel(nexttile(tl),r,ym,xm,cfg,'A. GFP and CBV before correction');
    overlay(nexttile(tl),r,ym,mc,short,'B. Correction comparison');
    title(tl,r.title,'Interpreter','none');
    saveVector(f,fullfile(fdir,[r.stem '_' r.role '_Overlay']));
end

% Main representative figure only.
f=makeFig(cfg,8.5,11); tl=tiledlayout(f,4,2,'TileSpacing','compact','Padding','compact');
order=[3 1 4 2]; letter='A';
for idx=1:numel(order)
    r=reps{order(idx)}; inputPanel(nexttile(tl),r,sym(r.P(:,1:5)),sym(r.P(:,6)),cfg,[letter '. ' r.title ': GFP and CBV']); letter=char(letter+1);
    overlay(nexttile(tl),r,sym(r.P(:,1:5)),mc,short,[letter '. ' r.title ': correction comparison']); letter=char(letter+1);
end
saveVector(f,fullfile(fdir,'Main_GFP_FourModels_Representatives'));

% Mouse-level CSV statistics retained; statistical figure intentionally omitted.

end

function s1aEvaluationFigure(r,V,cfg,saveBase)
% Slow-fast evaluation only; no animal ID in title.
f=makeFig(cfg,8.5,11); tl=tiledlayout(f,3,3,'TileSpacing','compact','Padding','compact');
pairDensity(nexttile(tl,1),V,1,cfg,false,'A. GFP-CBV density: before');
ym=sym(r.P(:,[1 2])); xm=sym(r.P(:,6));
inputPanel(nexttile(tl,2,[1 2]),r,ym,xm,cfg,'B. GFP and CBV before correction');
pairDensity(nexttile(tl,4),V,1,cfg,true,'C. GFP-CBV density: after');
dualTrace(nexttile(tl,5,[1 2]),r,ym,xm,cfg,1,'D. GFP before and after correction');
correlationPanel(nexttile(tl,7),V,1,cfg,'E. GFP-CBV cross-correlation');
tracePanel(nexttile(tl,8,[1 2]),r.t,r.P(:,1)-r.P(:,2),cfg.colors.correction,{},'F. Net fluorescence removed','GFP (pp)');
title(tl,['Slow-fast CBV regression evaluation | ' r.title],'Interpreter','none');
saveVector(f,saveBase);
end

function s1bDecompositionFigure(r,old,cfg,saveBase,out)
% Historical model reconstruction; the saved GFP correction is not replaced.
R=r.R; D=r.D;
assert(isstruct(old)&&isfield(old,'Percent')&&isfield(old,'HemoParams'),'Historical coefficient file missing.');
hp=old.HemoParams; fac=old.Percent.LH; Fs=R.Fs; x=R.Y(:,2); y=R.Y(:,1);
w=max(3,round(hp.slowWinSec*Fs)); w=w+mod(w+1,2);
if strcmpi(hp.slowMethod,'movmedian'), s=movmedian(x,w); elseif strcmpi(hp.slowMethod,'movmean'), s=movmean(x,w); else, error('Unknown historical slow method'); end
q=x-s; cs=fac.Slow.Inter+fac.Slow.Slope*s; cf=zeros(size(cs)); fslope=0; finter=0;
if ~isfield(hp,'useFast')||hp.useFast, fslope=fac.Fast.Slope; finter=fac.Fast.Inter; cf=finter+fslope*q; end
total=cs+cf; err=total-D.original;
T=table(string(r.stem),fac.Slow.Slope,fac.Slow.Inter,fslope,finter,sqrt(mean(err.^2)),max(abs(err)),mean(err), ...
    'VariableNames',{'Recording','SlowSlope','SlowIntercept','FastSlope','FastIntercept','RMSError','MaxAbsError','MeanError'});
writetable(T,fullfile(out,[r.stem '_HistoricalReconstructionAudit.csv']));
[P,t]=displayData([x s q cs cf total y y-cs y-total],Fs,r.rate,cfg.compareDisplayHz,r.lim);
slowc=[.36 .20 .58]; fastc=[.05 .53 .53]; comb=cfg.colors.correction;
W=GFP_Resample([s q y-cf y-cs],Fs,cfg.fitFs);
% Two diagnostic regression densities on top; three aligned wide traces below.
f=makeFig(cfg,8.5,11); tl=tiledlayout(f,4,2,'TileSpacing','compact','Padding','compact');
regressionDensity(nexttile(tl,1),W(:,1),W(:,3),fac.Slow.Slope,fac.Slow.Inter,cfg,sprintf('A. Slow regression (slope %.3f)',fac.Slow.Slope),'Slow CBV (%)','GFP - fast term (pp)');
regressionDensity(nexttile(tl,2),W(:,2),W(:,4),fslope,finter,cfg,sprintf('B. Fast regression (slope %.3f)',fslope),'Fast CBV (%)','GFP - slow term (pp)');
tracePanel(nexttile(tl,3,[1 2]),t,P(:,1:3),[cfg.colors.cbv;slowc;fastc],{'CBV','Slow','Fast'},'C. Slow-fast CBV decomposition','CBV (%)');
tracePanel(nexttile(tl,5,[1 2]),t,P(:,[4 6 5]),[slowc;comb;fastc],{'Slow','Combined','Fast'},'D. Predicted GFP contamination','GFP (pp)');
tracePanel(nexttile(tl,7,[1 2]),t,P(:,7:9),[cfg.colors.before;slowc;cfg.colors.after],{'Before','After slow correction','After slow + fast (reconstructed)'},'E. Stepwise fluorescence correction','GFP (%)');
title(tl,{['Slow-fast CBV regression decomposition | ' r.title],'Regression densities: full recording; saved coefficient lines'},'Interpreter','none','FontSize',10);
saveVector(f,saveBase);
end

function s2HistogramFigure(r,V,cfg,saveBase)
R=r.R; D=r.D; Fs=R.Fs;
L=GFP_LP(R.Y(:,1:3),Fs,1); W=GFP_Resample(L,Fs,cfg.fitFs); W=W(31:end-30,:);
[beta,N,centers,xx,yy,b0]=GFP_HistFit(W(:,2),W(:,1),cfg.histogramBins);
[P,t]=displayData([rescale(L(:,1),0,1),rescale(L(:,2),0,1),D.drew,L(:,1),r.Z(:,3)],Fs,r.rate,cfg.compareDisplayHz,r.lim);
f=makeFig(cfg,8.5,11); tl=tiledlayout(f,3,3,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl,1); edges=linspace(0,1,numel(centers)+1); N=100*N./max(sum(N,2),1);
density(ax,edges,edges,N,[0 max([N(:);eps])],'Within bin (%)'); hold(ax,'on');
h1=plot(ax,xx,yy,'o','MarkerSize',2,'Color',[.2 .2 .2],'LineStyle','none'); h2=ln(ax,centers,b0+beta*centers,[.1 .6 .7]); h3=ln(ax,centers,mean(yy)+D.histSlope*(centers-mean(xx)),[.85 .325 .098]);
legend(ax,[h1 h2 h3],{'Modes','Local fit','Population slope'},'Box','off','Location','best','FontSize',6);
title(ax,'A. Histogram regression'); xlabel(ax,'Normalized CBV'); ylabel(ax,'Normalized GFP');
tracePanel(nexttile(tl,2,[1 2]),t,P(:,1:2),[cfg.colors.before;cfg.colors.cbv],{'GFP','CBV'},'B. Normalized 1-Hz signals','Normalized fluorescence');
pairDensity(nexttile(tl,4),V,2,cfg,false,'C. GFP-CBV density: before');
tracePanel(nexttile(tl,5,[1 2]),t,P(:,3),cfg.colors.correction,{},sprintf('D. Predicted CBV contamination (slope %.3f)',D.histSlope),'GFP (pp)');
pairDensity(nexttile(tl,7),V,2,cfg,true,'E. GFP-CBV density: after');
tracePanel(nexttile(tl,8,[1 2]),t,P(:,4:5),[cfg.colors.before;cfg.colors.after],{'Before (1 Hz)','After'},'F. GFP before and after correction','GFP (%)');
title(tl,{['Histogram-based CBV regression | ' r.title],'Histogram fit: full recording'},'Interpreter','none','FontSize',10); saveVector(f,saveBase);
end

function s3ReferenceFigure(r,V,cfg,saveBase)
R=r.R; D=r.D; Fs=R.Fs; iso=[.494 .184 .556];
L=GFP_LP(R.Y(:,1:3),Fs,1); W=GFP_Resample(L,Fs,cfg.fitFs); W=W(31:end-30,:);
[P,t]=displayData([R.Y(:,1) R.Y(:,3) D.iso r.Z(:,4)],Fs,r.rate,cfg.compareDisplayHz,r.lim);
f=makeFig(cfg,8.5,11); tl=tiledlayout(f,3,3,'TileSpacing','compact','Padding','compact');
regressionDensity(nexttile(tl,1),W(:,3),W(:,1),D.isoCoef(2),D.isoCoef(1),cfg,sprintf('A. 405 regression (slope %.3f)',D.isoCoef(2)),'405 (%)','GFP (%)');
tracePanel(nexttile(tl,2,[1 2]),t,P(:,1:2),[cfg.colors.before;iso],{'GFP','405'},'B. GFP and 405-nm reference','Fluorescence (%)');
pairDensity(nexttile(tl,4),V,3,cfg,false,'C. GFP-CBV density: before');
tracePanel(nexttile(tl,5,[1 2]),t,P(:,3),cfg.colors.correction,{},'D. Predicted 405-nm contamination','GFP (pp)');
pairDensity(nexttile(tl,7),V,3,cfg,true,'E. GFP-CBV density: after');
tracePanel(nexttile(tl,8,[1 2]),t,P(:,[1 4]),[cfg.colors.before;cfg.colors.after],{'Before','After'},'F. GFP before and after correction','GFP (%)');
title(tl,{['405-nm reference regression | ' r.title],'Reference fit: full recording'},'Interpreter','none','FontSize',10); saveVector(f,saveBase);
end

function s4JointFigure(r,V,cfg,saveBase)
R=r.R; D=r.D; Fs=R.Fs; slowc=[.36 .20 .58]; fastc=[.05 .53 .53]; iso=[.494 .184 .556];
[P,t]=displayData([R.slow R.Y(:,3) R.fast D.jointSF sum(D.jointSF,2)],Fs,r.rate,cfg.compareDisplayHz,r.lim);
f=makeFig(cfg,8.5,11); tl=tiledlayout(f,4,3,'TileSpacing','compact','Padding','compact');
pairDensity(nexttile(tl,1),V,4,cfg,false,'A. GFP-CBV density: before');
inputPanel(nexttile(tl,2,[1 2]),r,sym(r.P(:,[1 5])),sym(r.P(:,6)),cfg,'B. GFP and CBV before correction');
pairDensity(nexttile(tl,4),V,4,cfg,true,'C. GFP-CBV density: after');
dualTrace(nexttile(tl,5,[1 2]),r,sym(r.P(:,[1 5])),sym(r.P(:,6)),cfg,4,'D. GFP before and after correction');
correlationPanel(nexttile(tl,7),V,4,cfg,'E. GFP-CBV cross-correlation');
tracePanel(nexttile(tl,8,[1 2]),t,P(:,1:3),[slowc;iso;fastc],{'Slow CBV','405','Fast CBV'},'F. Regression predictors','Signal (%)');
tracePanel(nexttile(tl,10,[1 3]),t,P(:,[4 6 7 5]),[slowc;iso;cfg.colors.correction;fastc],{'Slow CBV','405','Combined','Fast CBV'},'G. Predicted contamination','GFP (pp)');
title(tl,['Joint slow-fast CBV and 405-nm regression | ' r.title],'Interpreter','none'); saveVector(f,saveBase);
end

function pairDensity(ax,V,m,cfg,after,ttl)
y=V(:,1); a=V(:,m+1); x=V(:,6); gy=sym([y a]); cx=sym(x);
xe=linspace(cx(1),cx(2),cfg.densityBins+1); ye=linspace(gy(1),gy(2),cfg.densityBins+1);
N1=100*histcounts2(x,y,xe,ye)/numel(y); N2=100*histcounts2(x,a,xe,ye)/numel(a); cl=[0 max([N1(:);N2(:);eps])];
N=N1; if after, N=N2; end
density(ax,xe,ye,N,cl); title(ax,ttl); xlabel(ax,'CBV (%)'); ylabel(ax,'GFP (%)');
end

function correlationPanel(ax,V,m,cfg,ttl)
y=V(:,1); a=V(:,m+1); x=V(:,6); hold(ax,'on'); maxlag=min(round(cfg.hemoLagSec*cfg.fitFs),numel(y)-1);
if std(y)>0&&std(a)>0&&std(x)>0
    [b,l]=xcorr(y-mean(y),x-mean(x),maxlag,'coeff'); q=xcorr(a-mean(a),x-mean(x),maxlag,'coeff');
    ln(ax,l/cfg.fitFs,b,cfg.colors.before); ln(ax,l/cfg.fitFs,q,cfg.colors.after); legend(ax,{'Before','After'},'Location','best','Box','off','FontSize',7);
end
xlabel(ax,'Lag (s)'); ylabel(ax,'Correlation'); title(ax,ttl); axis(ax,'square'); style(ax);
end

function regressionDensity(ax,x,y,b,a,cfg,ttl,xlab,ylab)
xe=linspace(min(x),max(x),cfg.densityBins+1); ye=linspace(min(y),max(y),cfg.densityBins+1);
if range(x)==0||range(y)==0, axis(ax,'off'); title(ax,ttl); return; end
N=100*histcounts2(x,y,xe,ye)/numel(x); density(ax,xe,ye,N,[0 max([N(:);eps])]); hold(ax,'on');
ln(ax,[xe(1) xe(end)],a+b*[xe(1) xe(end)],[.85 .325 .098]); title(ax,ttl); xlabel(ax,xlab); ylabel(ax,ylab);
end
function density(ax,xe,ye,N,cl,label)
if nargin<6, label='Samples (%)'; end
[i,j]=find(N>0); v=N(sub2ind(size(N),i,j)); x1=xe(i); x2=xe(i+1); y1=ye(j); y2=ye(j+1);
x1=x1(:); x2=x2(:); y1=y1(:); y2=y2(:); n=numel(i);
V=[x1 y1;x2 y1;x2 y2;x1 y2]; F=[(1:n)' (1:n)'+n (1:n)'+2*n (1:n)'+3*n];
patch(ax,'Faces',F,'Vertices',V,'FaceVertexCData',v(:),'FaceColor','flat','EdgeColor','none');
colormap(ax,parula(64)); caxis(ax,cl); cb=colorbar(ax); cb.Label.String=label; axis(ax,'xy'); xlim(ax,xe([1 end])); ylim(ax,ye([1 end])); axis(ax,'square'); style(ax);
end
function inputPanel(ax,r,ym,xm,cfg,ttl), dualTrace(ax,r,ym,xm,cfg,0,ttl); end
function dualTrace(ax,r,ym,xm,cfg,m,ttl)
yyaxis(ax,'left'); hold(ax,'on'); h=ln(ax,r.t,r.P(:,1),cfg.colors.before); labels={'Before'};
if m>0, h(2)=ln(ax,r.t,r.P(:,m+1),cfg.colors.after); labels{2}='After'; end
ylim(ax,ym); ylabel(ax,'GFP \DeltaF/F (%)'); ax.YAxis(1).Color=cfg.colors.before;
yyaxis(ax,'right'); h(end+1)=ln(ax,r.t,r.P(:,6),cfg.colors.cbv); labels{end+1}='CBV'; ylim(ax,xm); ylabel(ax,'CBV \DeltaF/F (%)'); ax.YAxis(2).Color=cfg.colors.cbv;
fmt(ax,r.t); title(ax,ttl); legend(ax,h,labels,'Location','best','Box','off','FontSize',7); annotate(ax,r.state,r.stim,cfg);
end
function overlay(ax,r,ym,c,short,ttl)
hold(ax,'on'); h=gobjects(1,4); for m=1:4, h(m)=ln(ax,r.t,r.P(:,m+1),c(m,:)); end
fmt(ax,r.t); ylim(ax,ym); ylabel(ax,'GFP \DeltaF/F (%)'); title(ax,ttl); legend(ax,h,short,'Location','southoutside','NumColumns',2,'Box','off','FontSize',7);
end
function tracePanel(ax,t,P,c,labels,ttl,ylab)
hold(ax,'on'); if size(c,1)==1 && size(P,2)>1, c=repmat(c,size(P,2),1); end
h=gobjects(1,size(P,2)); for k=1:size(P,2), h(k)=ln(ax,t,P(:,k),c(k,:)); end
fmt(ax,t); ylabel(ax,ylab); title(ax,ttl); if ~isempty(labels), legend(ax,h,labels,'Location','best','Box','off','FontSize',7); end
end
function annotate(ax,state,stim,cfg)
hold(ax,'on'); yl=ylim(ax); xl=xlim(ax); dy=diff(yl);
for j=1:2
    if j==1, S=state; cc=cfg.colors.sleep; else, S=stim; cc=cfg.colors.stim; end
    lo=yl(2)-j*.045*dy; hi=lo+.04*dy;
    for k=1:size(S,1)
        a=max(xl(1),S(k,1)/60); b=min(xl(2),S(k,2)/60); if b<=a, continue; end
        patch(ax,[a b b a],[lo lo hi hi],cc(S(k,3),:),'EdgeColor','none','HandleVisibility','off');
    end
end
ylim(ax,yl); xlim(ax,xl);
end
function mousePanel(ax,T,var,ttl,ylab,c,short,cfg)
hold(ax,'on'); cc=[[.4 .4 .4];c]; mice=string(cfg.animals); offsets=linspace(-.15,.15,numel(mice));
for m=0:4
    vals=nan(numel(mice),1);
    for j=1:numel(mice)
        v=T.(var); q=v(T.Mouse==mice(j)&T.Model==m); if ~isempty(q), vals(j)=mean(q,'omitnan'); end
        if isfinite(vals(j)), plot(ax,m+offsets(j),vals(j),'o','MarkerFaceColor',cc(m+1,:),'MarkerEdgeColor','k','MarkerSize',5,'LineStyle','none'); end
    end
    good=vals(isfinite(vals)); if ~isempty(good), ln(ax,m+[-.23 .23],repmat(mean(good),1,2),cc(m+1,:)); end
end
xlim(ax,[-.5 4.5]); xticks(ax,0:4); xticklabels(ax,{'Before','M1','M2','M3','M4'}); xtickangle(ax,0); ylabel(ax,ylab); title(ax,ttl); axis(ax,'square'); style(ax);
end
function [P,t]=displayData(X,Fs,rate,fc,lim)
[P,actual]=GFP_Resample(GFP_LP(X,Fs,fc),Fs,rate); t=(0:size(P,1)-1)'/actual/60;
keep=t>=lim(1)&t<lim(2); P=P(keep,:); t=t(keep); assert(numel(t)>1,'Empty plot');
end
function yl=sym(x), a=max(eps,1.05*max(abs(x),[],'all')); yl=[-a a]; end
function t=roleName(role)
switch role
    case 'Stim', t='Stimulation';
    case 'StimZoom', t='Stimulation (15-25 min)';
    case 'Sleep', t='Sleep';
    case 'SleepZoom', t='Sleep (25-35 min)';
    otherwise, t=role;
end
end
function f=makeFig(cfg,w,h)
f=figure('Visible',cfg.visible,'Color','w','Renderer','painters','Units','inches','Position',[0.5 0.5 w h],'PaperUnits','inches','PaperType','usletter','PaperOrientation','portrait','PaperPositionMode','manual','PaperPosition',[0.15 0.15 w-0.3 h-0.3]);
end
function h=ln(ax,x,y,c), h=plot(ax,x,y,'Color',c,'LineStyle','-','LineWidth',.8); end
function style(ax), set(ax,'Box','off','FontName','Arial','FontSize',8,'TickDir','out','TitleFontSizeMultiplier',1,'LabelFontSizeMultiplier',1); end
function fmt(ax,t), style(ax); xlim(ax,[t(1) t(end)]); xlabel(ax,'Time (min)'); end
function saveVector(f,base)
set(f,'Renderer','painters','PaperPositionMode','manual','InvertHardcopy','off'); drawnow;
print(f,[base '.pdf'],'-dpdf','-painters');
set(f,'Visible','on'); savefig(f,[base '.fig']); close(f);
end
