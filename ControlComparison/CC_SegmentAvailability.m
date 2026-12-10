function CC_SegmentAvailability(cfg)
% Availability only: no spectral calculation, no response-based selection.
% Each duration is an independent nonoverlapping tiling of eligible runs.
A=cfg.availability; B=cfg.binSec; durations=A.durations(:)';
assert(all(durations>0 & mod(durations,B)==0),'Durations must be positive multiples of sleep bin length');
out=fullfile(cfg.outputRoot,'Phase4','SegmentAvailability');if ~isfolder(out),mkdir(out);end
names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa','GFP'};
states={'Awake','QuietAwake','NREM','REM'};
rows=cell(0,15); audit=cell(0,13); roster=cell(0,3);
for g=1:numel(cfg.cohorts)
 C=cfg.cohorts(g);
 for a=1:numel(C.ids)
  id=C.ids{a}; fprintf('Availability: %s\n',id); hs=1:2;
  if g==4
   switch cfg.GFPSelection.(id),case 'LH',hs=1;case 'RH',hs=2;case 'Both',case 'Exclude',hs=[];otherwise,error('Invalid GFP selection');end
  end
  sg=g+2+zeros(1,2);if g==1,sg=[3 1];elseif g==2,sg=[4 2];end
  for h=hs,roster(end+1,:)={id,names{sg(h)},h};end
  F=dir(fullfile(C.root,id,'CombinedImaging','*_ProcData.mat'));
  if isempty(F),audit(end+1,:)={id,C.name,'','No files',NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN};end
  for j=1:numel(F)
   try
    R=CC_ReadRecording(fullfile(F(j).folder,F(j).name));Fs=R.Fs;L=R.states(:);
    st=vertcat(R.stim{:}); status='Eligible';
    if R.hasOpto,status='Confirmed opto';elseif ~R.optoKnown,status='Unknown opto metadata';elseif ~R.stimKnown,status='Unknown sensory metadata';elseif any(~isfinite(st)|st<0|st>R.duration),status='Invalid sensory timestamps';elseif isempty(L),status='Missing manual sleep scores';elseif abs(Fs-30)>1e-8,status='Unexpected sampling rate';end
    nbin=min(numel(L),floor(R.duration/B)); nsp=round(B*Fs);
    [wp,mp,wk,mk]=CC_BehaviorOccupancy(R,B,A);
    audit(end+1,:)={id,C.name,R.fileID,status,R.optoKnown,R.hasOpto,R.stimKnown,numel(st),numel(L),numel(R.whisk),numel(R.force),wk,mk};
    if ~strcmp(status,'Eligible')||nbin==0,continue;end
    L=L(1:nbin); clean=CC_CleanBins(R,B,A,nbin);
    masks={L==1,L==1 & wp==0 & mp==0,L==2,L==3};
    % Use the same behavioral candidate windows for both sides; report P and
    % paired CBV availability separately, rather than conditioning PSD on CBV.
    for k=1:4
     mask=masks{k}&clean;d=diff([false;mask;false]);starts=find(d==1);ends=find(d==-1)-1;
     for T=durations
      nb=T/B;
      for r=1:numel(starts)
       for b=starts(r):nb:ends(r)-nb+1
        ib=b:b+nb-1; ix=(b-1)*nsp+(1:nb*nsp);
        wfrac=mean(wp(ib));mfrac=mean(mp(ib));
        for h=hs
         p=validSignal(R.P{h},ix); z=validSignal(R.Z{h},ix); cb=validSignal(R.CBV{h},ix);
         rows(end+1,:)={id,C.name,names{sg(h)},h,R.fileID,states{k},(b-1)*B,T,wfrac,mfrac,p,z,cb,p&&cb,z&&cb}; %#ok<AGROW>
        end
       end
      end
     end
    end
   catch ME
    audit(end+1,:)={id,C.name,F(j).name,['Error: ' ME.message],NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN};
   end
  end
 end
end
V=cell2table(rows,'VariableNames',{'Animal','Cohort','Sensor','Hemisphere','FileID','State','StartSec','DurationSec','WhiskFraction','MovementFraction','ValidP','ValidZ','ValidCBV','ValidPairP','ValidPairZ'});
if isempty(rows)
 for nm={'Hemisphere','StartSec','DurationSec','WhiskFraction','MovementFraction','ValidP','ValidZ','ValidCBV','ValidPairP','ValidPairZ'},V.(nm{1})=zeros(0,1);end
end
F=cell2table(audit,'VariableNames',{'Animal','Cohort','FileID','Status','OptoKnown','HasOpto','StimKnown','StimCount','SleepBins','WhiskSamples','MovementSamples','WhiskClockOK','MovementClockOK'});
R=cell2table(roster,'VariableNames',{'Animal','Sensor','Hemisphere'});
CC_AvailabilitySummary(V,F,R,A,out);
end
function ok=validSignal(x,ix)
ok=~isempty(x)&&ix(end)<=numel(x);if ok,y=x(ix);ok=all(isfinite(y));end
% Constant signals are not excluded by magnitude from availability. Spectral
% coherence may be undefined for zero variance; report that separately later.
end
