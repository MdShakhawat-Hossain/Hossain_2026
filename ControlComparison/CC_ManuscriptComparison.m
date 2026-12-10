function CC_ManuscriptComparison(cfg,mode)
% Final comparison only. Historical calculation caches remain in place.
r=cfg.outputRoot;
p=fullfile(r,'Phase2','PooledEventPlots','PopulationInputs.mat');
if isfile(p)
 q=load(p,'plotDataSignature');
 valid=isfield(q,'plotDataSignature')&&isequaln(q.plotDataSignature,CC_PlotDataSignature(cfg));
else,valid=false;end
if valid && ~cfg.forcePhase2
 MainScript_ControlComparison('phase2replot',cfg);
else
 assert(strcmp(mode,'all'),'Missing/stale event cache; use all.');
 CC_Phase2Calculate(cfg);CC_Phase2Plot(cfg);
end
if isfile(fullfile(r,'Phase3','Behavior','EventMeans.csv'))
 CC_Behavior(cfg,true);
else
 assert(strcmp(mode,'all'),'Missing behavior cache; use all.');CC_Behavior(cfg);
end
% Representative plotting reads existing processed data, not raw processing.
CC_Representatives(cfg);
base=fullfile(r,'Phase4','Matched60s_Final');
if isfile(fullfile(base,'MatchedResults.mat')) && isfile(fullfile(base,'MatchedWindowCheckpoint.mat'))
 CC_FinalMatchedAnalysis(cfg,'replot');
else
 assert(strcmp(mode,'all'),'Missing matched results/checkpoint; use all.');
 if isfile(fullfile(base,'MatchedWindowCheckpoint.mat'))
  CC_FinalMatchedAnalysis(cfg,'resume');
 else
  if ~isfile(fullfile(r,'Phase4','SegmentAvailability_Refreshed','CandidateSegments.csv'))
   if ~isfile(fullfile(r,'Phase4','SegmentAvailability','Availability.mat')),CC_SegmentAvailability(cfg);end
   CC_RefreshAvailability(cfg);
  end
  CC_FinalMatchedAnalysis(cfg,'all');
 end
end
CC_CollectComparison(cfg,false);
end
