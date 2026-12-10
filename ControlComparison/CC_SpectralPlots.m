function CC_SpectralPlots(S,cfg,out,names,conds)
% Each hemisphere has a spectrum; average hemispheres, then animals equally.
fields={'P','Z','C'};labels={'PSD (%^2/Hz)','PSD (z-score^2/Hz)','Coherence'};types={'PSD_Percent','PSD_ZScore','Coherence'};
A=cell(2,7,6,3);counts=cell(0,7);bands=cell(0,12);sens=cell(0,9);
for k=1:7,for g=1:6,for v=1:2
 U=S([S.condition]==k&[S.group]==g&[S.setting]==v);if isempty(U),continue;end
 ids=unique({U.animal});f=U(1).f;
 for m=1:3
  X=nan(numel(f),numel(ids));
  for a=1:numel(ids)
   V=U(strcmp({U.animal},ids{a}));Y=cat(2,V.(fields{m}));X(:,a)=mean(Y,2,'omitnan');
   if m==1,for h=1:numel(V),counts(end+1,:)={ids{a},names{g},conds{k},v,V(h).side,V(h).n,V(h).nz};end,end
   for b=1:size(cfg.spectral.bands,1)
    lo=cfg.spectral.bands(b,1);hi=cfg.spectral.bands(b,2);tap=cfg.spectral.oldTapers(k,:);if v==2,tap=cfg.spectral.newTapers(k,:);end
    bw=2*tap(1)/cfg.spectral.duration(k);q=f>=lo&f<=hi;ok=bw<=hi-lo&&nnz(q)>=2;
    val=NaN;if ok,val=mean(X(q,a),'omitnan');end
    bands(end+1,:)={ids{a},names{g},conds{k},v,types{m},b,lo,hi,bw,nnz(q),ok,val};
   end
  end
  n=sum(isfinite(X),2);mu=mean(X,2,'omitnan');se=std(X,0,2,'omitnan')./sqrt(n);se(n<2)=NaN;
  A{v,k,g,m}=struct('f',f,'X',X,'ids',{ids},'mean',mu,'sem',se,'n',sum(any(isfinite(X),1)));
 end
end,end,end
B=cell2table(bands,'VariableNames',{'Animal','Sensor','Condition','Setting','Metric','Band','LowHz','HighHz','BandwidthHz','FrequencyBins','Resolved','Value'});
writetable(B,fullfile(out,'AnimalBandValues.csv'));
writetable(cell2table(counts,'VariableNames',{'Animal','Sensor','Condition','Setting','Hemisphere','NSegments','NZSegments'}),fullfile(out,'SegmentCounts.csv'));
for k=1:7,for g=1:6,for m=1:3
 a=A{1,k,g,m};b=A{2,k,g,m};if isempty(a)||isempty(b),continue;end
 [ids,i,j]=intersect(a.ids,b.ids);for q=1:numel(ids)
  u=a.X(:,i(q));w=b.X(:,j(q));ix=isfinite(u)&isfinite(w)&a.f>0;
  if ~any(ix),continue;end
  sens(end+1,:)={ids{q},names{g},conds{k},types{m},2*cfg.spectral.oldTapers(k,1)/cfg.spectral.duration(k),2*cfg.spectral.newTapers(k,1)/cfg.spectral.duration(k),mean(u(ix)),mean(w(ix)),sqrt(mean((w(ix)-u(ix)).^2))};
 end
end,end,end
writetable(cell2table(sens,'VariableNames',{'Animal','Sensor','Condition','Metric','OldBandwidthHz','NewBandwidthHz','OldMean','NewMean','RMSE'}),fullfile(out,'TaperSensitivity.csv'));
save(fullfile(out,'PopulationSpectra.mat'),'A','B','names','conds','-v7.3');
for v=1:2
 if v==1,tag='OriginalTapers';else,tag='ReducedTapers';end
 for m=1:3
  for layoutIdx=1:2
   if layoutIdx==1,ks=4:7;label='Long';else,ks=1:3;label='Short';end
   for pair=0:3
    gs=1:6;pn='Combined';if pair>0,gs=2*pair-1:2*pair;pn=names{gs(1)};end
    f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.5 11]);tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
    title(tl,[strrep(types{m},'_',' ') ' | ' label ' | ' tag],'Interpreter','none');
    for k=ks
     ax=nexttile(tl);hold(ax,'on');H=gobjects(0);L={};
     for g=gs
      q=A{v,k,g,m};if isempty(q)||q.n==0,continue;end
      col=cfg.plot.sensorColors(g,:);x=q.f;lo=q.mean-q.sem;hi=q.mean+q.sem;ok=x>0&isfinite(lo)&isfinite(hi);if m<3,ok=ok&lo>0;end
      % Draw only contiguous valid intervals (never bridge missing frequencies).
      d=diff([false;ok;false]);aa=find(d==1);bb=find(d==-1)-1;
      for j=1:numel(aa),ix=aa(j):bb(j);patch(ax,[x(ix);flipud(x(ix))],[lo(ix);flipud(hi(ix))],1-.14*(1-col),'EdgeColor','none','HandleVisibility','off');end
     end
     for g=gs
      q=A{v,k,g,m};if isempty(q)||q.n==0,continue;end
      x=q.f;z=q.mean;z(x<=0)=NaN;if m<3,z(z<=0)=NaN;end
      H(end+1)=plot(ax,x,z,'Color',cfg.plot.sensorColors(g,:),'LineWidth',1.5);L{end+1}=sprintf('%s (n=%d)',names{g},q.n);
     end
     set(ax,'XScale','log','FontSize',9);xlim(ax,[max(.001,1/cfg.spectral.duration(k)) 1]);if m<3,set(ax,'YScale','log');else,ylim(ax,[0 1]);end
     title(ax,conds{k});xlabel(ax,'Frequency (Hz)');ylabel(ax,labels{m});axis(ax,'square');
     if ~isempty(H),legend(ax,H,L,'Location','southoutside','FontSize',6,'Box','off');end
    end
    CC_Export(f,fullfile(out,tag),[types{m} '_' label '_' pn],cfg);
   end
  end
 end
end
% Band values are exported for both settings; final reduced-taper descriptive plots.
for m=1:3
 for k=1:7
  Q=B(B.Setting==2&strcmp(B.Metric,types{m})&strcmp(B.Condition,conds{k})&B.Resolved,:);
  if isempty(Q)||~any(isfinite(Q.Value)),continue;end
  f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.5 11]);tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');title(tl,[types{m} ' | ' conds{k}],'Interpreter','none');
  for b=unique(Q.Band)'
   ax=nexttile(tl);hold(ax,'on');
   for g=1:6
    x=Q.Value(Q.Band==b&strcmp(Q.Sensor,names{g}));x=x(isfinite(x));if m<3,x=log10(x(x>0));end;if isempty(x),continue;end
    bar(ax,g,mean(x),.65,'FaceColor',cfg.plot.sensorColors(g,:),'EdgeColor','none');if numel(x)>1,errorbar(ax,g,mean(x),std(x)/sqrt(numel(x)),'k','LineStyle','none');end
    scatter(ax,g+linspace(-.12,.12,numel(x))',x,12,'k','filled');
   end
   xticks(ax,1:6);xticklabels(ax,names);xtickangle(ax,45);title(ax,sprintf('%.3f–%.3f Hz',cfg.spectral.bands(b,:)));if m<3,ylabel(ax,'log_{10} mean PSD');else,ylabel(ax,'Mean coherence');ylim(ax,[0 1]);end
  end
  CC_Export(f,fullfile(out,'Bands'),[types{m} '_' conds{k}],cfg);
 end
end
end
