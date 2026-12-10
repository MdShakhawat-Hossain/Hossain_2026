function Summary = Analyze_LCOpto_Stage2(cfg)
% READ-ONLY Stage 2; mouse = biological replicate. MATLAB R2021b or later.
% Descriptive trial traces: event-based Student-t 95% CI (as requested).
% Inference: mouse-level signed response, high-low matched differences.
% High/low whisking defined within each mouse/state, bottom/top thirds of
% whisk-speed CHANGE (post 0:5 minus pre -3:0). Mid-third excluded.
% Do NOT interpret high-low whisk speed group separation as independent test.
if ~isfolder(cfg.outputDir), mkdir(cfg.outputDir); end
figDir = fullfile(cfg.outputDir,'Figures_CompactSquare');
if cfg.makeFigures && ~isfolder(figDir),mkdir(figDir);end
[A,srcAudit] = collectAnimals(cfg.inputMAT);
writetable(srcAudit,fullfile(cfg.outputDir,'SourceAudit.csv'));
ids=fieldnames(A);
if isempty(ids), error('No saved trial matrices loaded. Check inputMAT paths and cfg.saveTrialMatrices=true in Stage 1.');end

states=cfg.states; signals=cfg.signals;
rows={}; comp={}; spear={}; avail={};
for ii=1:numel(ids)
    id=ids{ii}; animal=A.(id);
    if ~isfield(animal,'traces') || ~isfield(animal,'time') || ~isfield(animal,'state')
        warning('%s has no saved traces/state/time; skipping.',id); continue
    end
    t=double(animal.time(:)'); labels=cellstr(string(animal.state(:)));
    n=numel(labels); keys=animal.eventKeys;
    fprintf('%s: %d indexed stimulation events\n',id,n);
    if numel(keys)~=n, warning('%s: event keys do not match state labels; skipping.',id);continue;end
    if ismember(id,cfg.controlIDs)
        group='Control';
    elseif ismember(id,cfg.experimentalIDs)
        group='Experimental';
    else
        error('Mouse %s is not in the declared cohort.',id);
    end
    cbvClass=cbvClassFor(id,cfg);
    if ismember(id,cfg.noCortexIDs), cortexAllowed=false;else,cortexAllowed=true;end
    classByState=struct();
    for si=1:numel(states)
        st=states{si}; stateMask=strcmp(labels,st);
        W=signalMatrix(animal,'WhiskSpeed',n,numel(t));
        [wDelta,wOK]=trialChange(W,t,cfg.baseline,cfg.windows.WhiskSpeed,cfg.minimumFiniteFractionInWindow);
        eligible=stateMask & wOK;
        rankidx=find(eligible); class=repmat({'NoWhiskData'},n,1);
        class(stateMask)=repmat({'Unranked'},nnz(stateMask),1);
        % Stable rank: event index breaks ties; groups do not cross mice/states.
        [~,ord]=sortrows([wDelta(rankidx),rankidx],[1 2]);
        sorted=rankidx(ord); k=floor(numel(sorted)/3);
        if k>=cfg.minEventsPerTertile
            class(sorted(1:k))=repmat({'Low'},k,1);
            class(sorted(end-k+1:end))=repmat({'High'},k,1);
            class(sorted(k+1:end-k))=repmat({'Middle'},numel(sorted)-2*k,1);
        end
        for gi=1:numel(signals)
            sig=signals{gi}; X=signalMatrix(animal,sig,n,numel(t));
            status=signalStatus(sig,cbvClass,cortexAllowed);
            [d,good]=trialChange(X,t,cfg.baseline,cfg.windows.(sig),cfg.minimumFiniteFractionInWindow);
            for cl={'All','Low','High'}
                cname=cl{1}; mask=stateMask & good;
                if ~strcmp(cname,'All'),mask=mask & strcmp(class,cname);end
                v=d(mask); nn=numel(v);
                [mu,half,~,~]=ci95(v(:));
                if isempty(mu),mu=NaN;half=NaN;end
                rows(end+1,:)={id,group,st,sig,status,cname,nn,mu,half}; %#ok<AGROW>
            end
            low=d(strcmp(class,'Low') & good);high=d(strcmp(class,'High') & good);
            % Paired within-animal high minus low; ignore this mouse if either class too small.
            if numel(low)>=cfg.minEventsPerTertile && numel(high)>=cfg.minEventsPerTertile
                delta=mean(high,'omitnan')-mean(low,'omitnan');
            else,delta=NaN;end
            comp(end+1,:)={id,group,st,sig,status,numel(low),numel(high),delta}; %#ok<AGROW>
        end
        % Per-mouse within-state rank correlations on trial-matched events.
        pairs={'CaMKIIa','CBV';'Pupil','CaMKIIa';'Pupil','CBV'; ...
               'WhiskSpeed','CaMKIIa';'WhiskSpeed','CBV';'WhiskSpeed','Pupil'};
        for pi=1:size(pairs,1)
            xname=pairs{pi,1};yname=pairs{pi,2};
            x=signalMatrix(animal,xname,n,numel(t));y=signalMatrix(animal,yname,n,numel(t));
            [dx,okx]=trialChange(x,t,cfg.baseline,cfg.windows.(xname),cfg.minimumFiniteFractionInWindow);
            [dy,oky]=trialChange(y,t,cfg.baseline,cfg.windows.(yname),cfg.minimumFiniteFractionInWindow);
            for cl={'All','Low','High'}
                cname=cl{1};ok=stateMask & okx & oky;
                if ~strcmp(cname,'All'),ok=ok & strcmp(class,cname);end
                rho=NaN;p=NaN;nn=nnz(ok);
                if nn>=4 && std(dx(ok))>eps && std(dy(ok))>eps
                    [rho,p]=corr(dx(ok),dy(ok),'Type','Spearman','Rows','complete');
                end
                stat='Primary';
                if (strcmp(xname,'CBV') || strcmp(yname,'CBV')),stat=cbvClass;end
                if (~cortexAllowed && (strcmp(xname,'CaMKIIa') || strcmp(yname,'CaMKIIa'))),stat='Exclude';end
                spear(end+1,:)={id,group,st,xname,yname,cname,stat,nn,rho,p}; %#ok<AGROW>
            end
        end
        for cl={'Low','High'}
            avail(end+1,:)={id,st,cl{1},nnz(strcmp(class,cl{1})),numel(rankidx)}; %#ok<AGROW>
        end
        if k>=cfg.minEventsPerTertile
            classByState.(st)=class;
        end
    end
    if cfg.makeFigures && ~isempty(fieldnames(classByState))
        plotMouseComparisonCompact(id,t,animal,classByState,signals,cfg,figDir,cbvClass,cortexAllowed);
    end
end
Responses=typedRows(rows,{'Mouse','GenotypeGroup','State','Signal','TechnicalStatus','WhiskClass','NEvents','MeanDelta','CI95HalfWidth'},[7 8 9]);
Comparisons=typedRows(comp,{'Mouse','GenotypeGroup','State','Signal','TechnicalStatus','NLow','NHigh','HighMinusLow'},[6 7 8]);
Correlations=typedRows(spear,{'Mouse','GenotypeGroup','State','SignalX','SignalY','WhiskClass','TechnicalStatus','NMatched','SpearmanRho','SpearmanP'},[8 9 10]);
ClassCounts=typedRows(avail,{'Mouse','State','Class','NEvents','NWhiskEligible'},[4 5]);
% Cross-mouse stats: count each animal ONCE in each state and signal.
GroupStats=mouseStats(Responses,Comparisons,cfg);
writetable(Responses,fullfile(cfg.outputDir,'MouseState_SignalResponses.csv'));
writetable(Comparisons,fullfile(cfg.outputDir,'MouseState_HighLowWhisk_Comparisons.csv'));
writetable(Correlations,fullfile(cfg.outputDir,'MouseState_Spearman.csv'));
writetable(ClassCounts,fullfile(cfg.outputDir,'WhiskTertileCounts.csv'));
writetable(GroupStats,fullfile(cfg.outputDir,'MouseLevel_95CI_Stats.csv'));
if cfg.makeFigures
 plotAcrossMice(Responses,Comparisons,cfg,figDir,'Experimental');
 plotAcrossMice(Responses,Comparisons,cfg,figDir,'Control');
end
Summary=struct('Responses',Responses,'Comparisons',Comparisons,'Correlations',Correlations, ...
 'ClassCounts',ClassCounts,'GroupStats',GroupStats,'SourceAudit',srcAudit,'settings',cfg);
save(fullfile(cfg.outputDir,'LCOpto_Stage2_Results.mat'),'Summary','-v7.3');
fprintf('Stage 2 complete: %s\n',cfg.outputDir);
end

function [A,Audit]=collectAnimals(paths)
A=struct(); records={};
for i=1:numel(paths)
    file=char(paths{i});
    if ~isfile(file)
        warning('Missing input: %s',file);
        records(end+1,:)={file,'missing',0};continue; %#ok<AGROW>
    end
    x=load(file,'Results');
    if ~isfield(x,'Results') || ~isfield(x.Results,'animals')
        records(end+1,:)={file,'no_Results_animals',0};continue; %#ok<AGROW>
    end
    ids=fieldnames(x.Results.animals); accepted=0;
    for j=1:numel(ids)
        id=ids{j};v=x.Results.animals.(id);
        if ~isfield(v,'traces') || ~isfield(v,'eventKeys'),continue;end
        if isfield(A,id)
            error('Duplicate mouse %s in input files: do not silently concatenate overlapping events.',id);
        end
        A.(id)=v;accepted=accepted+1;
    end
    records(end+1,:)={file,'loaded',accepted}; %#ok<AGROW>
end
Audit=typedRows(records,{'File','LoadStatus','AnimalsLoaded'},3);
end
function C=cbvClassFor(id,cfg)
if ismember(id,cfg.cbvExcludeIDs),C='Exclude';
elseif ismember(id,cfg.cbvPrimaryIDs),C='Primary';
elseif ismember(id,cfg.cbvReviewIDs),C='Review';
else,C='Review';end
end
function status=signalStatus(signal,cbvClass,cortexAllowed)
if strcmp(signal,'CBV'),status=cbvClass;
elseif strcmp(signal,'CaMKIIa') && ~cortexAllowed,status='Exclude';
else,status='Primary';end
end
function X=signalMatrix(a,sig,n,nt)
X=nan(n,nt);
if ~isfield(a.traces,sig),return;end
v=double(a.traces.(sig));
if size(v,1)==n && size(v,2)==nt,X=v;
elseif size(v,2)==n && size(v,1)==nt,X=v';
else,warning('Invalid %s size: [%d %d], expected [%d %d]',sig,size(v,1),size(v,2),n,nt);end
end
function [d,good]=trialChange(X,t,base,win,frac)
b=t>=base(1) & t<base(2);w=t>=win(1) & t<=win(2);
n=size(X,1);d=nan(n,1);good=false(n,1);
if ~any(b)||~any(w),return;end
okB=sum(isfinite(X(:,b)),2)>=ceil(frac*nnz(b));
okW=sum(isfinite(X(:,w)),2)>=ceil(frac*nnz(w));
good=okB&okW;
pre=mean(X(:,b),2,'omitnan');post=mean(X(:,w),2,'omitnan');
d(good)=post(good)-pre(good);
end
function [mu,h,lo,hi]=ci95(X)
if isempty(X),mu=[];h=[];lo=[];hi=[];return;end
n=sum(~isnan(X),1);mu=mean(X,1,'omitnan');SD=std(X,0,1,'omitnan');
SEM=SD./sqrt(max(n,1));tcrit=tinv(0.975,max(n-1,1));tcrit(n<2)=NaN;
h=tcrit.*SEM;lo=mu-h;hi=mu+h;
end
function G=mouseStats(R,C,cfg)
out={};
% Controls and experimental mice are kept separate; histology is not yet adjudicated.
% These are per-group descriptive mouse-level summaries, not genotype tests.
for s=1:numel(cfg.states)
 for j=1:numel(cfg.signals)
  st=cfg.states{s};sig=cfg.signals{j};
  for g={'Control','Experimental'}
   grp=g{1};
   r=strcmp(R.State,st)&strcmp(R.Signal,sig)&strcmp(R.GenotypeGroup,grp) ...
    &strcmp(R.WhiskClass,'All')&strcmp(R.TechnicalStatus,'Primary') ...
    &R.NEvents>=cfg.minEventsPerMouseState;
   x=R.MeanDelta(r);x=x(isfinite(x));
   [mu,half]=ci95(x(:));if isempty(mu),mu=NaN;half=NaN;end
   pp=NaN;if numel(x)>=3&&std(x)>eps,[~,pp]=ttest(x,0);end
   out(end+1,:)={st,sig,grp,'AllResponse',numel(x),mu,half,pp}; %#ok<AGROW>
   c=strcmp(C.State,st)&strcmp(C.Signal,sig)&strcmp(C.GenotypeGroup,grp) ...
    &strcmp(C.TechnicalStatus,'Primary') ...
    &C.NLow>=cfg.minEventsPerTertile&C.NHigh>=cfg.minEventsPerTertile;
   x=C.HighMinusLow(c);x=x(isfinite(x));
   [mu,half]=ci95(x(:));if isempty(mu),mu=NaN;half=NaN;end
   pp=NaN;if numel(x)>=3&&std(x)>eps,[~,pp]=ttest(x,0);end
   out(end+1,:)={st,sig,grp,'HighMinusLow',numel(x),mu,half,pp}; %#ok<AGROW>
  end
 end
end
G=typedRows(out,{'State','Signal','GenotypeGroup','Contrast','NMice','Mean','CI95HalfWidth','MouseLevelP'},[5 6 7 8]);
end
function T=typedRows(rows,names,numericCols)
% Build MATLAB tables with actual numeric columns (not cell arrays).
if isempty(rows),T=table();return;end
vars=cell(1,numel(names));
for c=1:numel(names)
 if ismember(c,numericCols)
  vars{c}=cell2mat(rows(:,c));
 else
  vars{c}=string(rows(:,c));
 end
end
T=table(vars{:},'VariableNames',names);
end
function plotMouseComparisonCompact(id,t,a,classes,signals,cfg,figDir,cbvClass,cortexAllowed)
% ONE Letter page per mouse: rows=signals, columns=Awake/NREM.
% Square plot boxes; event-level t confidence intervals; NO pooled trials
% across states, and no change to data/QC/statistical calculations.
f=figure('Visible','off','Color','w','Units','inches','Position',[0 0 8.5 11]);
tl=tiledlayout(f,numel(signals),numel(cfg.states), ...
    'TileSpacing','compact','Padding','compact');
cols={[.53 .30 .62],[.12 .12 .12]};
for j=1:numel(signals)
 for s=1:numel(cfg.states)
  ax=nexttile(tl,(j-1)*numel(cfg.states)+s);hold(ax,'on');
  sig=signals{j};st=cfg.states{s};
  title(ax,st,'FontSize',8,'FontWeight','normal');
  if isfield(classes,st)
   class=classes.(st);X=signalMatrix(a,sig,numel(class),numel(t));
   if (strcmp(sig,'CBV') && strcmp(cbvClass,'Exclude')) || ...
      (strcmp(sig,'CaMKIIa') && ~cortexAllowed)
       text(ax,.5,.5,'Excluded: technical QC','Units','normalized', ...
         'HorizontalAlignment','center','FontSize',7);
   else
    for k=1:2
     if k==1, mask=strcmp(class,'Low');groupName='Low';
     else,mask=strcmp(class,'High');groupName='High';end
     [mu,~,lo,hi]=ci95(X(mask,:));if isempty(mu),continue;end
     ok=isfinite(lo)&isfinite(hi)&t>=-5&t<=15;
     if nnz(ok)>2
      fill(ax,[t(ok),fliplr(t(ok))],[lo(ok),fliplr(hi(ok))],cols{k}, ...
         'FaceAlpha',.13,'EdgeColor','none','HandleVisibility','off');
     end
     plot(ax,t,mu,'-','Color',cols{k},'LineWidth',1.15, ...
       'DisplayName',sprintf('%s whisk (n=%d)',groupName,nnz(mask)));
    end
   end
  else
   text(ax,.5,.5,'Insufficient matched whisk events','Units','normalized', ...
      'HorizontalAlignment','center','FontSize',7);
  end
  xlim(ax,[-5 15]);
  yl=ylim(ax);
  if all(isfinite(yl)) && yl(2)>yl(1)
   h=patch(ax,[0 5 5 0],[yl(1) yl(1) yl(2) yl(2)],[.7 .7 .7], ...
      'FaceAlpha',.15,'EdgeColor','none','HandleVisibility','off');
   try,uistack(h,'bottom');catch,end
   ylim(ax,yl);
  end
  axis(ax,'square');box(ax,'off');set(ax,'FontSize',7);
  if s==1,ylabel(ax,sig,'Interpreter','none','FontSize',8);end
  if j==numel(signals),xlabel(ax,'Time from LED (s)','FontSize',8);end
  if j==1 && s==1
   hlines=findobj(ax,'Type','line');
   if ~isempty(hlines),legend(ax,'Location','best','Box','off','FontSize',7);end
  end
 end
end
sgtitle(tl,sprintf('%s | matched low/high whisking | CBV: %s | CaMKIIa valid: %d', ...
 id,cbvClass,cortexAllowed),'Interpreter','none','FontSize',11);
letterExport(f,fullfile(figDir,sprintf('%s_AwakeNREM_HighLowWhisk_Compact',id)));
end
function letterExport(f,name)
set(f,'PaperUnits','inches','PaperSize',[8.5 11], ...
 'PaperPositionMode','manual','PaperPosition',[0 0 8.5 11], ...
 'PaperOrientation','portrait');
print(f,[name '.pdf'],'-dpdf','-painters');
print(f,[name '.png'],'-dpng','-r300');
savefig(f,[name '.fig']);close(f);
end
function plotAcrossMice(R,C,cfg,figDir,grp)
% one panel per signal, mouse-level mean CI; both groups shown for audit.
f=figure('Visible','off','Color','w','Units','inches','Position',[0 0 8.5 11]);
tl=tiledlayout(f,numel(cfg.signals),numel(cfg.states),'TileSpacing','compact','Padding','compact');
for j=1:numel(cfg.signals)
 for s=1:2
  ax=nexttile;hold(ax,'on');sig=cfg.signals{j};st=cfg.states{s};
  for k=1:2
   if k==1,cat='Low';else,cat='High';end
   ok=strcmp(R.Signal,sig)&strcmp(R.State,st)&strcmp(R.GenotypeGroup,grp)&strcmp(R.WhiskClass,cat) ...
       &strcmp(R.TechnicalStatus,'Primary')&R.NEvents>=cfg.minEventsPerTertile;
   v=R.MeanDelta(ok);v=v(isfinite(v));
   if isempty(v),continue;end
   scatter(ax,repmat(k,numel(v),1),v,16,[.5 .5 .5],'filled');
   [mu,half]=ci95(v(:));if isfinite(half),errorbar(ax,k,mu,half,'k-','LineWidth',1.5,'CapSize',5);
   else,plot(ax,k,mu,'ko','MarkerFaceColor','k');end
  end
  xlim(ax,[.5 2.5]);xticks(ax,[1 2]);xticklabels(ax,{'Low whisk','High whisk'});
  title(ax,[st ' | ' sig],'Interpreter','none','FontSize',8);
  axis(ax,'square');box(ax,'off');set(ax,'FontSize',7);
  if s==1,ylabel(ax,'Response change','FontSize',8);end
 end
end
sgtitle(tl,sprintf('LC optostimulation | %s | mouse means and 95%% CI',grp),'FontSize',11);
name=fullfile(figDir,['Stage2_HighLowWhisk_MouseStatistics_' grp '_Compact']);
letterExport(f,name);
end
