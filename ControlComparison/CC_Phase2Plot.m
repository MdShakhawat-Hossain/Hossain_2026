function CC_Phase2Plot(cfg)
% Pooled-event trace mean and pointwise t-based 95% CI (original manuscript formula).
% Animal-level inference is unchanged. No source files or calculation caches are modified.
cacheDir=fullfile(cfg.outputRoot,'Phase2');
out=fullfile(cacheDir,'PooledEventPlots'); figdir=fullfile(out,'Figures');
if ~isfolder(figdir), mkdir(figdir); end
names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa','GFP'};
cols=cfg.plot.sensorColors;
keys={'Contra','Ipsi','Auditory','WhiskShort','WhiskMedium','WhiskLong','AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
S=cell(2,10,6); blocks=cell(2,10,6); E=cell(0,1); counts=cell(0,6); A=cell(0,6); tests=cell(0,8);
PooledTraceStats=cell(2,10,6); AnimalTraceStats=cell(2,10,6); BarStats=cell(2,10,6);
for g=1:numel(cfg.cohorts)
 C=cfg.cohorts(g);
 for a=1:numel(C.ids)
  id=C.ids{a}; p=fullfile(cacheDir,[C.name '_' id '.mat']); if ~isfile(p), warning('Missing %s',p); continue; end
  q=load(p); assert(isequaln(q.signatureSaved,CC_Phase2Signature(cfg)),'Stale cache: %s',p); D=q.D;
  for h=D.hemispheres
   switch g, case 1, group=5-2*h; case 2, group=6-2*h; case 3, group=5; case 4, group=6; end
   for k=1:10
    for m=1:2
     unit={'P','Z'}; mode=unit{m}; x=[]; ids={}; times=[];
     if k<=6
      if ~isstruct(D.events)||~isfield(D.events,keys{k}), continue; end
      V=D.events.(keys{k}){h}; x=V.(mode); ids=V.fileID; times=V.time; t=-15:1/30:15;
     else
      if ~isstruct(D.transitions)||~isfield(D.transitions,keys{k}), continue; end
      V=D.transitions.(keys{k}); tags={'AChGFPRaw','NEGFPRaw'}; tag=tags{h}; if m==2, tag=[tag 'Z']; end
      if ~isfield(V,tag), continue; end; x=V.(tag); t=(-900:899)/30;
      if isfield(V,'baselineMeta'), ids={V.baselineMeta.fileID}'; times=[V.baselineMeta.startTime_sec]'+30; end
     end
     if isempty(x), continue; end; assert(numel(ids)==size(x,1)&&numel(times)==size(x,1),'Missing/mismatched event identity in %s/%s',id,keys{k}); good=all(isfinite(x),2); x=x(good,:); if isempty(x), continue; end
     assert(size(x,2)==numel(t),'Unexpected epoch length'); ids=ids(good); times=times(good);
     counts(end+1,:)={id,names{group},h,keys{k},mode,size(x,1)};
     raw=x; x=medfilt1(x,cfg.medSamples,[],2); if k<=6, [b,c]=butter(3,cfg.eventLowpassHz/15,'low'); x=filtfilt(b,c,x')'; end
     if k<=3, w=t>=cfg.peakWindow(1)&t<=cfg.peakWindow(2); v=max(x(:,w),[],2); minimum=min(x(:,w),[],2); metric='Peak';
     elseif k<=6, w=t>=0&t<=5; v=mean(x(:,w),2); minimum=nan(size(v)); metric='Mean';
     else, v=mean(x(:,t>=10&t<=20),2)-mean(x(:,t>=-20&t<=-10),2); minimum=nan(size(v)); metric='PostMinusPre'; end
     nEvents=size(x,1);
     % Store original identities; each row is a hemisphere-event measurement.
     E{end+1,1}=[repmat({id,names{group},h,keys{k},mode},nEvents,1), ...
         ids(:),num2cell(times(:)),num2cell(v(:)),num2cell(minimum(:))];
     B=blocks{m,k,group}; if isempty(B), B={}; end; B{end+1}=x; blocks{m,k,group}=B;
     clear B;
     R=struct('animal',id,'trace',mean(x,1),'raw',mean(raw,1),'value',mean(v),'events',v,'pre',NaN,'post',NaN);
     if k>6, R.pre=mean(mean(x(:,t>=-20&t<=-10),2)); R.post=mean(mean(x(:,t>=10&t<=20),2)); end
     Q=S{m,k,group}; if isempty(Q), Q=R; else, Q(end+1)=R; end; S{m,k,group}=Q;
    end
   end
  end
 end
end
assert(~isempty(counts),'No valid Phase 2 data. Inspect CalculationIssues.csv.');
for m=1:2
 modes={'Percent','ZScore'}; mode=modes{m}; if m==1, unit='Delta F/F (%)'; else, unit='Daily baseline z-score'; end
 for k=1:10
  if k<=6, t=-15:1/30:15; lim=cfg.eventDisplay; else, t=(-900:899)/30; lim=[-30 30]; end
  vals=cell(1,6); events=cell(1,6); traces=cell(1,6);
  for g=1:6
   Q=S{m,k,g}; if isempty(Q), continue; end
   ids=unique({Q.animal},'stable'); for a=1:numel(ids)
    q=Q(strcmp({Q.animal},ids{a})); traces{g}(a,:)=mean(vertcat(q.trace),1); vals{g}(a,1)=mean([q.value]); events{g}=[events{g};vertcat(q.events)];
    A(end+1,:)={ids{a},names{g},keys{k},mode,vals{g}(a),numel(q)};
   end
   if k>6 && numel(vals{g})>=2, [~,p]=ttest(vals{g}); tests(end+1,:)={mode,keys{k},names{g},'Post vs pre',numel(vals{g}),NaN,p,NaN}; end
  end
  for g=1:2:5
   a=vals{g}; b=vals{g+1}; p=NaN; if numel(a)>=2&&numel(b)>=2, [~,p]=ttest2(a,b,'Vartype','unequal'); end
   tests(end+1,:)={mode,keys{k},names{g},names{g+1},numel(a),numel(b),p,NaN};
  end
  % Use the original pooled-trial meanCI/meanStdSemCI formula, not animal means.
  for g=1:6
   if isempty(blocks{m,k,g}), continue; end
   X=vertcat(blocks{m,k,g}{:});
   PooledTraceStats{m,k,g}=CC_EventMeanCI(X);
   blocks{m,k,g}=[]; clear X;
   AnimalTraceStats{m,k,g}=CC_EventMeanCI(traces{g});
   % Sensory bars: each point and SEM refer to an individual event.
   % Whisk/sleep bars: each point and SEM refer to an animal mean.
   d=vals{g}; if k<=3, d=events{g}; end
   d=d(isfinite(d)); B=struct('points',d,'mean',NaN,'sem',NaN, ...
       'nEvents',PooledTraceStats{m,k,g}.nEvents,'nAnimals',numel(vals{g}));
   if ~isempty(d), B.mean=mean(d); end
   if numel(d)>1, B.sem=std(d,0)/sqrt(numel(d)); end
   BarStats{m,k,g}=B;
  end
 end
end
T=cell2table(tests,'VariableNames',{'Mode','Condition','Group','Comparison','N1','N2','P','Q'});
% BH within representation and hypothesis family (pre/post vs between groups).
for m={'Percent','ZScore'}
 for within=[false true]
  ix=find(strcmp(T.Mode,m{1}) & (strcmp(T.Comparison,'Post vs pre')==within) & isfinite(T.P)); [p,o]=sort(T.P(ix)); n=numel(p); if n, q=min(1,flipud(cummin(flipud(p.*n./(1:n)')))); T.Q(ix(o))=q; end
 end
end
writetable(T,fullfile(out,'GroupStats.csv'));
writetable(cell2table(vertcat(E{:}),'VariableNames',{'Animal','Sensor','Hemisphere','Condition','Mode','FileID','TimeSec','Value','Minimum'}),fullfile(out,'EventValues.csv'));
writetable(cell2table(A,'VariableNames',{'Animal','Sensor','Condition','Mode','Value','NHemispheres'}),fullfile(out,'AnimalValues.csv'));
writetable(cell2table(counts,'VariableNames',{'Animal','Sensor','Hemisphere','Condition','Mode','NEvents'}),fullfile(out,'EventCounts.csv'));
plotDataSignature=CC_PlotDataSignature(cfg);
W=cell(0,8);
for im=1:2
    mm={'Percent','ZScore'};
    for ik=1:10
        for ig=1:6
            r=BarStats{im,ik,ig}; if isempty(r), continue; end
            basis='Animal means'; if ik<=3, basis='Hemisphere-events'; end
            W(end+1,:)={mm{im},keys{ik},names{ig},r.nEvents,r.nAnimals,basis,r.mean,r.sem};
        end
    end
end
writetable(cell2table(W,'VariableNames',{'Mode','Condition','Sensor','NEvents','NAnimals','BarBasis','Mean','SEM'}),fullfile(out,'BarSummary.csv'));
save(fullfile(out,'PopulationInputs.mat'),'S','names','keys','PooledTraceStats','AnimalTraceStats','BarStats','plotDataSignature','-v7.3');
CC_Phase2Panels(PooledTraceStats,BarStats,names,cols,cfg,figdir);
fprintf('Revised pooled-event figures: %s\n',figdir);
end
