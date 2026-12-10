function CC_CollectComparison(cfg,xcorrOnly)
if islogical(xcorrOnly),if xcorrOnly,scope='xcorr';else,scope='all';end;else,scope=xcorrOnly;end
% Publish finalized figures only; never move/delete existing numerical caches.
r=cfg.outputRoot; out=fullfile(r,'FinalComparison');
if ~isfolder(out),mkdir(out);end
m=fullfile(r,'Phase4','Matched60s_Final'); x=fullfile(m,'XCorr_Manuscript');
manifest=cell(0,3);
if strcmp(scope,'all')
 rep=fullfile(r,'Phase3','Representatives'); beh=fullfile(r,'Phase3','Behavior'); ev=fullfile(r,'Phase2','PooledEventPlots');
 for n={'Stim_Percent','Stim_ZScore','Sleep_Percent','Sleep_ZScore'},publish(rep,n{1},'01_RepresentativeRecordings');end
 for n={'Behavior_Percent','Behavior_ZScore'},publish(beh,n{1},'02_BehavioralResponses');end
 for mode={'Percent','ZScore'}
  for f={'Sensory','Whisking'}
   if strcmp(f{1},'Sensory'),d='03_SensoryEvokedResponses';else,d='04_WhiskingResponses';end
   for t={'Pairwise','Combined_Stats'},publish(fullfile(ev,'Figures'),[f{1} '_' mode{1} '_' t{1}],d);end
  end
  for t={'NE','ACh','CaMKIIa','Combined','Stats'},publish(fullfile(ev,'Figures'),['Sleep_' mode{1} '_' t{1}],'05_SleepTransitions');end
 end
 publish(fullfile(m,'Figures'),'MatchedSpectral_Awake_NREM','07_SpectralSupplementary');
 publish(fullfile(m,'Figures'),'MatchedSpectral_Combined','Archive/Spectral');
 publish(fullfile(m,'Figures'),'MatchedSpectral_BehaviorQC','QualityControl');
 copycsv(rep,'01_RepresentativeRecordings/Data');copycsv(beh,'02_BehavioralResponses/Data');copycsv(ev,'TimeDomainStatistics');copycsv(m,'07_SpectralSupplementary/Data');
end
if ismember(scope,{'all','representatives','stim'})
 rep=fullfile(r,'Phase3','Representatives');
 if strcmp(scope,'stim'),nn={'Stim_Percent','Stim_ZScore'};else,nn={'Stim_Percent','Stim_ZScore','Sleep_Percent','Sleep_ZScore'};end
 if ~strcmp(scope,'all'),for j=1:numel(nn),publish(rep,nn{j},'01_RepresentativeRecordings');end;copycsv(rep,'01_RepresentativeRecordings/Data');end
end
if ismember(scope,{'all','spectral'})
 if strcmp(scope,'spectral'),publish(fullfile(m,'Figures'),'MatchedSpectral_Awake_NREM','07_SpectralSupplementary');publish(fullfile(m,'Figures'),'MatchedSpectral_Combined','Archive/Spectral');end
 publish(fullfile(m,'Figures'),'MatchedCoherence_TargetBands','07_SpectralSupplementary');
 copycsv(m,'07_SpectralSupplementary/Data');
end
if ismember(scope,{'all','xcorr'})
for tag={'Animal','PooledEvent'}
 for t={'Combined','Statistics','LagStatistics','AbsolutePeakStatistics','Controls','Pairwise','REM'}
  dest=['06_CrossCorrelation/' tag{1}];
  if ismember(t{1},{'Pairwise','REM','Controls'}),dest=[dest '/Supplementary'];end
  publish(fullfile(x,tag{1}),['MatchedXCorr_' tag{1} '_' t{1}],dest);
 end
end
copycsv(x,'06_CrossCorrelation/Data');
for tag={'Animal','PooledEvent'}
 for t={'Statistics','LagStatistics'}
  publish(fullfile(x,'NarrowSearch',tag{1}),['MatchedXCorr_' tag{1} '_' t{1}],['06_CrossCorrelation/' tag{1} '/Supplementary/NarrowSearch']);
 end
end
copycsv(fullfile(x,'NarrowSearch'),'06_CrossCorrelation/Data/NarrowSearch');
end
if strcmp(scope,'all'),fn='FigureManifest.csv';else,fn=[scope '_FigureManifest.csv'];end
writetable(cell2table(manifest,'VariableNames',{'Figure','Destination','Source'}),fullfile(out,fn));
fprintf('Final comparison figures: %s\n',out);
 function publish(src,name,dest)
  target=fullfile(out,dest);if ~isfolder(target),mkdir(target);end
  ext={'.pdf','.fig'};if cfg.savePNG,ext{end+1}='.png';end
  for z=1:numel(ext)
   file=fullfile(src,[name ext{z}]);assert(isfile(file),'Missing finalized output: %s',file);copyfile(file,fullfile(target,[name ext{z}]),'f');
  end
  manifest(end+1,:)={name,dest,src};
 end
 function copycsv(src,dest)
  target=fullfile(out,dest);if ~isfolder(target),mkdir(target);end
  files=dir(fullfile(src,'*.csv'));for z=1:numel(files),copyfile(fullfile(src,files(z).name),fullfile(target,files(z).name),'f');end
 end
end
