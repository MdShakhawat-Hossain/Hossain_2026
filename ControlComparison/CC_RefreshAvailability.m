function CC_RefreshAvailability(cfg)
% Refresh behavior only using saved state-matched candidate windows. Original
% inventory and spectral caches are preserved. Re-tile quiet runs separately.
base=fullfile(cfg.outputRoot,'Phase4','SegmentAvailability');
source=fullfile(base,'Availability.mat');assert(isfile(source),'Run availability first; original Availability.mat is required.');
D=load(source,'V','F','R','A');V=D.V;F=D.F;R=D.R;A=cfg.availability;B=cfg.binSec;
for key={'durations','stimGuardSec','stimDurationSec'}
 k=key{1};assert(isequaln(A.(k),D.A.(k)),'Availability selection changed (%s); run availability instead.',k);
end
assert(all(mod(V.StartSec,B)==0 & mod(V.DurationSec,B)==0),'Cached bin grid differs from configuration.');
% Ensure the same population roster is being used.
expected=cell(0,3);names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa','GFP'};
for g=1:numel(cfg.cohorts)
 for a=1:numel(cfg.cohorts(g).ids)
  id=cfg.cohorts(g).ids{a};hs=1:2;
  if g==4,switch cfg.GFPSelection.(id),case 'LH',hs=1;case 'RH',hs=2;case 'Exclude',hs=[];end,end
  sg=[g+2 g+2];if g==1,sg=[3 1];elseif g==2,sg=[4 2];end
  for h=hs,expected(end+1,:)={id,names{sg(h)},h};end
 end
end
assert(isequaln(sortrows(R),sortrows(cell2table(expected,'VariableNames',R.Properties.VariableNames))),'Animal/hemisphere roster changed; run availability instead.');
V=V(~strcmp(V.State,'QuietAwake'),:);V.WhiskFraction(:)=NaN;V.MovementFraction(:)=NaN;
Q=V([],:);diag=cell(0,12);
for j=1:height(F)
 if ~strcmp(F.Status{j},'Eligible'),continue;end
 id=F.Animal{j};fid=F.FileID{j};cohort=F.Cohort{j};
 g=find(strcmp({cfg.cohorts.name},cohort),1);
 ix=find(strcmp(V.Animal,id)&strcmp(V.FileID,fid)&strcmp(V.Cohort,cohort));
 fprintf('Occupancy refresh: %s %s\n',id,fid);
 status='OK';detail=nan(1,6);wk=false;mk=false;ncomplete=0;
 try
  rec=CC_ReadRecording(fullfile(cfg.cohorts(g).root,id,'CombinedImaging',[id '_' fid '_ProcData.mat']));
  assert(abs(rec.Fs-30)<1e-8 && rec.optoKnown && ~rec.hasOpto && rec.stimKnown,'Recording eligibility changed.');
  st=vertcat(rec.stim{:});assert(all(isfinite(st)&st>=0&st<=rec.duration),'Invalid stimulus timestamps.');
  assert(numel(rec.states)==F.SleepBins(j)&&numel(st)==F.StimCount(j),'Recording metadata changed.');
  [wp,mp,wk,mk,detail]=CC_BehaviorOccupancy(rec,B,A);n=numel(wp);clean=CC_CleanBins(rec,B,A,n);
  L=rec.states(1:n); ws=nan(numel(ix),1);ms=ws;
  for z=1:numel(ix)
   r=ix(z);b=V.StartSec(r)/B+1;nb=V.DurationSec(r)/B; ib=b:b+nb-1;
   state=find(strcmp({'Awake','NREM','REM'},V.State{r}),1);
   assert(~isempty(state)&&ib(end)<=n&&all(clean(ib))&&all(L(ib)==state),'Cached segment state/stimulus eligibility changed.');
   ws(z)=mean(wp(ib));ms(z)=mean(mp(ib));
  end
  % Independently tile quiet-awake runs; do not just take the quiet subset
  % of the original awake tiling, which would miss eligible quiet windows.
  mask=L==1 & clean & wp==0 & mp==0;d=diff([false;mask;false]);a=find(d==1);e=find(d==-1)-1;
  rr=R(strcmp(R.Animal,id),:); rows=cell(0,15);nsp=round(B*rec.Fs);
  for T=A.durations(:)'
   nb=T/B;
   for z=1:numel(a)
    for b=a(z):nb:e(z)-nb+1
     samples=(b-1)*nsp+(1:nb*nsp);
     for h=1:height(rr)
      side=rr.Hemisphere(h);p=valid(rec.P{side},samples);zz=valid(rec.Z{side},samples);cb=valid(rec.CBV{side},samples);
      rows(end+1,:)={id,cohort,rr.Sensor{h},side,fid,'QuietAwake',(b-1)*B,T,0,0,p,zz,cb,p&&cb,zz&&cb}; %#ok<AGROW>
     end
    end
   end
  end
  if ~isempty(rows),Q=[Q;cell2table(rows,'VariableNames',V.Properties.VariableNames)];end %#ok<AGROW>
  V.WhiskFraction(ix)=ws;V.MovementFraction(ix)=ms;ncomplete=sum(isfinite(ws)&isfinite(ms));
  if ~wk||~mk,status='Behavior length mismatch';elseif detail(6)==0,status='No complete valid behavior bins';end
 catch ME
  error('Refresh stopped at %s %s: %s. Original cache unchanged. If recordings changed, rebuild availability.',id,fid,ME.message);
 end
 F.WhiskClockOK(j)=wk;F.MovementClockOK(j)=mk;
 F.WhiskSamples(j)=detail(2);F.MovementSamples(j)=detail(3);
 diag(end+1,:)=[{id,cohort,fid,status},num2cell(detail),{numel(ix),ncomplete}]; %#ok<AGROW>
end
V=[V;Q];out=fullfile(cfg.outputRoot,'Phase4','SegmentAvailability_Refreshed');if ~isfolder(out),mkdir(out);end
T=cell2table(diag,'VariableNames',{'Animal','Cohort','FileID','Status','ExpectedSamples','WhiskSamples','MovementSamples','CompleteWhiskBins','CompleteMovementBins','ValidJointBins','CachedHemisphereWindows','KnownJointWindows'});
writetable(T,fullfile(out,'BehaviorClockAudit.csv'));
CC_AvailabilitySummary(V,F,R,A,out);
end
function ok=valid(x,ix)
ok=~isempty(x)&&ix(end)<=numel(x);if ok,ok=all(isfinite(x(ix)));end
end
