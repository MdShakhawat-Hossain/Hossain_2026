function CC_CoherenceTargets(A,Sens,names,conds,cfg,out)
% Animal-level magnitude coherence, using saved spectra (no new estimation).
% The 0.02-Hz band is below nominal multitaper resolution: descriptive only.
M=cfg.matched; bands=cfg.plot.coherenceBands; centers=[.02 .1 .4];
assert(isequal(size(bands),[3 2])&&all(bands(:,1)>0)&all(bands(:,2)<=1)&all(bands(:,2)>bands(:,1)),'Invalid coherence bands.');
bw=2*M.tapers(M.primary,1)/M.duration;
rows=cell(0,12); tests=cell(0,12); summary=cell(0,10);
for k=1:3
 for kind=0:2
  if kind==0,Q=A(k,:,3,M.primary);label='AllWindows';target=NaN;
  else,j=find([Sens.condition]==k & [Sens.kind]==kind,1);if isempty(j),continue;end;Q=Sens(j).A;target=Sens(j).target;label=sprintf('MatchedCount%d',kind);end
  for b=1:3
   values=cell(1,6);resolved=diff(bands(b,:))+1e-12>=bw;
   for g=1:6
    q=Q{g};if isempty(q),continue;end
    f=q.grid(:);ix=f>=bands(b,1)&f<=bands(b,2); nbin=sum(ix);ok=resolved&&nbin>=2;
    if nbin<2,continue;end
    x=mean(q.X(ix,:),1,'omitnan');values{g}=x(isfinite(x));
    for a=1:numel(q.ids)
     rows(end+1,:)={q.ids{a},names{g},conds{k},label,target,centers(b),bands(b,1),bands(b,2),nbin,bw,ok,x(a)};
    end
    v=values{g};n=numel(v);se=NaN;if n>1,se=std(v)/sqrt(n);end
    summary(end+1,:)={names{g},conds{k},label,target,centers(b),bands(b,1),bands(b,2),n,mean(v),se};
   end
   % Unmatched coherence is descriptive; inferential comparisons on count-
   % matched estimates only, with at least five windows per hemisphere.
   for pair=1:3
    g=2*pair-1;u=values{g};v=values{g+1};pv=NaN;
    if resolved&&kind>0&&target>=5&&numel(u)>=2&&numel(v)>=2
     [~,pv]=ttest2(u,v,'Vartype','unequal');
    end
    tests(end+1,:)={conds{k},label,target,centers(b),bands(b,1),bands(b,2),names{g},names{g+1},numel(u),numel(v),mean(u)-mean(v),pv};
   end
  end
 end
end
T=cell2table(rows,'VariableNames',{'Animal','Sensor','Condition','Analysis','TargetWindows','CenterHz','LowHz','HighHz','FFTBinCount','NominalBandwidthHz','Resolved','Coherence'});
S=cell2table(summary,'VariableNames',{'Sensor','Condition','Analysis','TargetWindows','CenterHz','LowHz','HighHz','NAnimals','Mean','SEM'});
P=cell2table(tests,'VariableNames',{'Condition','Analysis','TargetWindows','CenterHz','LowHz','HighHz','Sensor','Control','NSensor','NControl','MeanDifference','P'});
P.Q=nan(height(P),1);
% One BH family across all eligible matched-count comparisons (including REM).
ix=find(isfinite(P.P));[v,o]=sort(P.P(ix));n=numel(v);if n>0,q=flipud(cummin(flipud(v(:)*n./(1:n)')));P.Q(ix(o))=min(1,q);end
writetable(T,fullfile(out,'CoherenceTargetAnimalValues.csv'));writetable(S,fullfile(out,'CoherenceTargetSummary.csv'));writetable(P,fullfile(out,'CoherenceTargetTests.csv'));
f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.5 11]);tl=tiledlayout(f,3,3,'TileSpacing','compact','Padding','compact');
for b=1:3,for k=1:3
 ax=nexttile(tl);hold(ax,'on');
 for g=1:6
  ix=strcmp(T.Sensor,names{g})&strcmp(T.Condition,conds{k})&strcmp(T.Analysis,'AllWindows')&T.CenterHz==centers(b);x=T.Coherence(ix);x=x(isfinite(x));if isempty(x),continue;end
  bar(ax,g,mean(x),.65,'FaceColor',cfg.plot.sensorColors(g,:),'EdgeColor','none','ShowBaseLine','off');
  if numel(x)>1,errorbar(ax,g,mean(x),std(x)/sqrt(numel(x)),'k','LineStyle','none','CapSize',4);end
  scatter(ax,g+.12*sin((1:numel(x))'*2.3999632297),x,10,'k','filled');
 end
 xlim(ax,[.4 6.6]);ylim(ax,[0 1]);xticks(ax,1:6);xticklabels(ax,names);xtickangle(ax,50);ylabel(ax,'Magnitude coherence');set(ax,'FontSize',7,'Box','off');
 ttl=sprintf('%s | %.2f Hz',conds{k},centers(b));if diff(bands(b,:))<bw,ttl=[ttl ' (exploratory)'];end;title(ax,{ttl,sprintf('%.3f-%.3f Hz',bands(b,1),bands(b,2))},'FontSize',7);
end,end
 title(tl,{'All-window animal means +/- SEM; black dots = animals','0.02 Hz not independently resolved; matched-count tests saved separately'},'FontSize',9);
CC_Export(f,fullfile(out,'Figures'),'MatchedCoherence_TargetBands',cfg);
end
