function CC_FinalMatchedAnalysis(cfg,mode)
% Fixed refreshed candidate windows; independent output, no source writes.
if nargin<2,mode='all';end
M=cfg.matched; out=fullfile(cfg.outputRoot,'Phase4','Matched60s_Final');
if ~isfolder(out),mkdir(out);end
cache=fullfile(out,'MatchedResults.mat');
checkpoint=fullfile(out,'MatchedWindowCheckpoint.mat');
names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa','GFP'};
conds={'Matched awake','NREM','REM'};
if strcmp(mode,'replot')
 Q=load(cache);assert(isequaln(Q.M,M),'Matched settings changed; recalculate.');
 CC_FinalMatchedPlots(Q.A,Q.Sens,Q.V,Q.names,Q.conds,cfg,out); CC_FinalXCorr(cfg); CC_FinalXCorr(cfg,true);return
end
assert(exist('coherencyc','file')~=0&&exist('mtspectrumc','file')~=0,'Add Chronux to MATLAB path.');
assert(exist('xcorr','file')~=0&&exist('sgolayfilt','file')~=0,'Signal Processing Toolbox required.');
source=fullfile(cfg.outputRoot,'Phase4','SegmentAvailability_Refreshed','CandidateSegments.csv');
assert(isfile(source),'Run availabilityrefresh first.');
V=readtable(source,'TextType','string');
awake=V.State=="Awake" & V.WhiskFraction>=M.whisk(1)&V.WhiskFraction<M.whisk(2)&V.MovementFraction>=M.movement(1)&V.MovementFraction<M.movement(2);
V=V(V.DurationSec==M.duration & (awake|V.State=="NREM"|V.State=="REM"),:);
assert(~isempty(V),'No matching windows.');
V=sortrows(V,{'Animal','Hemisphere','FileID','StartSec'});
assert(height(unique(V(:,{'Animal','Hemisphere','FileID','StartSec','DurationSec'})))==height(V),'Duplicate candidate windows.');
[ok,V.Group]=ismember(V.Sensor,string(names));assert(all(ok),'Unknown sensor.');
V.Condition=1+double(V.State=="NREM")+2*double(V.State=="REM");
inventory=V;
checkpointSignature=struct('matched',M,'cohorts',cfg.cohorts,'GFPSelection',cfg.GFPSelection,'binSec',cfg.binSec,'availability',cfg.availability);
N=height(V); nt=size(M.tapers,1); Fs=30; lag=(-round(M.maxLag*Fs):round(M.maxLag*Fs))'/Fs;
if strcmp(mode,'resume')
 assert(isfile(checkpoint),'No window checkpoint found. Run matched first.');
 D=load(checkpoint);
 assert(isequaln(D.checkpointSignature,checkpointSignature)&&isequaln(D.inventory,inventory),'Checkpoint settings or candidate inventory changed. Run matched again.');
 V=D.V;P=D.P;Z=D.Z;XX=D.XX;YY=D.YY;XY=D.XY;XC=D.XC;f=D.f;issues=D.issues;clear D;
 fprintf('Resuming from saved window-level checkpoint.\n');
else
 P=cell(N,nt);Z=P;XX=P;YY=P;XY=P;XC=cell(N,1);f=[];
V.UsedP=false(N,1);V.UsedZ=V.UsedP;V.UsedPair=V.UsedP;V.UsedXC=V.UsedP;
issues=cell(0,5); done=false(N,1);
% Reuse only an exact old inventory and matching configuration.
old=fullfile(cfg.outputRoot,'Phase4','Matched60s','MatchedWindowCheckpoint.mat');
if isfile(old)
 D=load(old);
 if isequaln(D.checkpointSignature,checkpointSignature) && isequaln(D.inventory,inventory(inventory.Condition<3,:))
  rr=find(V.Condition<3); P(rr,:)=D.P; Z(rr,:)=D.Z; XX(rr,:)=D.XX; YY(rr,:)=D.YY; XY(rr,:)=D.XY; XC(rr)=D.XC;
  V.UsedP(rr)=D.V.UsedP; V.UsedZ(rr)=D.V.UsedZ; V.UsedPair(rr)=D.V.UsedPair; V.UsedXC(rr)=D.V.UsedXC;
  f=D.f; issues=D.issues; done(rr)=true;
  fprintf('Reused %d exact awake/NREM checkpoint rows.\n',numel(rr));
 else
  warning('Old checkpoint does not match current settings/inventory; calculating all windows.');
 end
 clear D
end
[~,~,fileGroup]=unique(V(:,{'Animal','Cohort','FileID'}));
for j=1:max(fileGroup)
 rows=find(fileGroup==j & ~done); if isempty(rows),continue;end; r=rows(1); id=char(V.Animal(r)); fid=char(V.FileID(r));
 g=find(strcmp({cfg.cohorts.name},char(V.Cohort(r))),1);
 assert(~isempty(g)&&ismember(id,cfg.cohorts(g).ids),'Candidate cohort changed.');
 fprintf('Matched spectra and xcorr: %s %s (%d/%d)\n',id,fid,j,max(fileGroup));
 R=CC_ReadRecording(fullfile(cfg.cohorts(g).root,id,'CombinedImaging',[id '_' fid '_ProcData.mat']));
 assert(abs(R.Fs-Fs)<1e-8&&R.optoKnown&&~R.hasOpto&&R.stimKnown,'Recording eligibility changed: %s %s',id,fid);
 st=vertcat(R.stim{:});assert(all(isfinite(st)&st>=0&st<=R.duration),'Invalid stimulation timestamps.');
 [wp,mp]=CC_BehaviorOccupancy(R,cfg.binSec,cfg.availability); clean=CC_CleanBins(R,cfg.binSec,cfg.availability,numel(wp));
 for r=rows(:)'
  h=V.Hemisphere(r); k=V.Condition(r); assert(ismember(h,[1 2]),'Invalid hemisphere');
  sg=[g+2 g+2];if g==1,sg=[3 1];elseif g==2,sg=[4 2];end
  assert(sg(h)==V.Group(r),'Sensor/hemisphere mismatch.');
  if g==4,sel=cfg.GFPSelection.(id);assert(strcmp(sel,'Both')||(h==1&&strcmp(sel,'LH'))||(h==2&&strcmp(sel,'RH')),'GFP inclusion changed.');end
  b=V.StartSec(r)/cfg.binSec+1; ib=b:b+M.duration/cfg.binSec-1;
  assert(b==round(b)&&ib(end)<=numel(clean)&&all(clean(ib))&&all(R.states(ib)==k),'Candidate state or stimulation changed.');
  if k==1
   w=mean(wp(ib));m=mean(mp(ib));assert(abs(w-V.WhiskFraction(r))<1e-10&&abs(m-V.MovementFraction(r))<1e-10,'Awake occupancy changed; refresh inventory.');
  end
  ix=round(V.StartSec(r)*Fs)+(1:round(M.duration*Fs));
  x=segment(R.P{h},ix);z=segment(R.Z{h},ix);y=segment(R.CBV{h},ix);
  vp=V.ValidP(r)&&~isempty(x);vz=V.ValidZ(r)&&~isempty(z);pair=vp&&V.ValidPairP(r)&&~isempty(y)&&std(x)>0&&std(y)>0;
  if ~vp,issues(end+1,:)={id,fid,h,V.StartSec(r),'Invalid percentage fluorescence'};end
  if ~vz,issues(end+1,:)={id,fid,h,V.StartSec(r),'Invalid stored z-score'};end
  if ~pair,issues(end+1,:)={id,fid,h,V.StartSec(r),'Invalid or constant fluorescence/CBV pair'};end
  for t=1:nt
   p=struct('Fs',Fs,'tapers',M.tapers(t,:),'pad',1,'fpass',[0 1],'trialave',1,'err',0);
   if vp,[s,ff]=mtspectrumc(detrend(x,0),p);f=gridcheck(f,ff);P{r,t}=s(:);end
   if vz,[s,ff]=mtspectrumc(detrend(z,0),p);f=gridcheck(f,ff);Z{r,t}=s(:);end
   if pair
    [~,~,sxy,sxx,syy,ff]=coherencyc(detrend(x,0),detrend(y,0),p);f=gridcheck(f,ff);
    XX{r,t}=sxx(:);YY{r,t}=syy(:);XY{r,t}=sxy(:);
   end
  end
  V.UsedP(r)=vp;V.UsedZ(r)=vz;V.UsedPair(r)=pair;
  if pair
   u=sgolayfilt(x,M.sgOrder,M.sgFrame);v=sgolayfilt(y,M.sgOrder,M.sgFrame);
   u=u-mean(u);v=v-mean(v);
   if norm(u)>0&&norm(v)>0
    c=xcorr(u,v,round(M.maxLag*Fs),'coeff');XC{r}=sgolayfilt(c(:),M.sgOrder,M.sgFrame);V.UsedXC(r)=true;
   else,issues(end+1,:)={id,fid,h,V.StartSec(r),'Constant after xcorr smoothing'};end
  end
 end
end
assert(~isempty(f),'No valid spectra.');
 tmp=[checkpoint '.tmp.mat'];
 save(tmp,'V','P','Z','XX','YY','XY','XC','f','issues','inventory','checkpointSignature','-v7.3');
 [ok,msg]=movefile(tmp,checkpoint,'f');assert(ok,'Checkpoint move failed: %s',msg);
 fprintf('Window-level checkpoint saved: %s\n',checkpoint);
end
writetable(V,fullfile(out,'SelectedSegments.csv'));
writetable(cell2table(issues,'VariableNames',{'Animal','FileID','Hemisphere','StartSec','Issue'}),fullfile(out,'Issues.csv'));
% Aggregate per hemisphere first. Equal animal weighting occurs below.
[~,~,hg]=unique(V(:,{'Animal','Group','Hemisphere','Condition'}));
H=struct([]);counts=cell(0,10);
for j=1:max(hg)
 r=find(hg==j); a=r(1); H(j).animal=char(V.Animal(a));H(j).group=V.Group(a);H(j).condition=V.Condition(a);H(j).side=V.Hemisphere(a);
 H(j).rows=r;H(j).pairRows=r(V.UsedPair(r));H(j).n=numel(H(j).pairRows);
 H(j).P=nan(numel(f),nt);H(j).Z=H(j).P;H(j).C=H(j).P;
 for t=1:nt
  H(j).P(:,t)=avg(P(r,t),numel(f));H(j).Z(:,t)=avg(Z(r,t),numel(f));H(j).C(:,t)=coh(XX,YY,XY,H(j).pairRows,t,numel(f));
 end
 H(j).XC=avg(XC(r),numel(lag));
 counts(end+1,:)={H(j).animal,names{H(j).group},conds{H(j).condition},H(j).side,numel(r),sum(V.UsedP(r)),sum(V.UsedZ(r)),H(j).n,sum(V.UsedXC(r)),sum(V.UsedPair(r))*M.tapers(M.primary,2)};
end
writetable(cell2table(counts,'VariableNames',{'Animal','Sensor','Condition','Hemisphere','Candidates','PSD','ZPSD','Coherence','XCorr','NominalPrimarySpectralObservations'}),fullfile(out,'SegmentCounts.csv'));
% Matched coherence: same number per hemisphere, repeated draws; use common
% minimum for complete cohort, and fixed >=5 windows for sensitivity subset.
% Preserve complete available hemisphere roster within each included animal.
oldrng=rng; cleanup=onCleanup(@()rng(oldrng)); %#ok<NASGU>
Sens=struct([]); si=0; matchRows=cell(0,7);
for k=1:3
 hh=find([H.condition]==k); n=[H(hh).n]; targets=[min(n),M.sensitivityMin];
 for q=1:2
  K=targets(q); si=si+1;Sens(si).condition=k;Sens(si).target=K;Sens(si).kind=q;Sens(si).H=H([]);
  ii=0;
  for j=hh
   same=hh(strcmp({H(hh).animal},H(j).animal)&[H(hh).group]==H(j).group);
   eligible=K>0&&all([H(same).n]>=K);
   matchRows(end+1,:)={H(j).animal,names{H(j).group},conds{k},H(j).side,q,K,eligible};
   if ~eligible,continue;end
   ii=ii+1;Q=H(j);rr=Q.pairRows;C=nan(numel(f),M.repeats);
   % Identical seed for each hemisphere; identical ordered windows yield same draws.
   rng(M.seed+k*100+q,'twister');
   for rep=1:M.repeats
    pick=rr(randperm(numel(rr),K));C(:,rep)=coh(XX,YY,XY,pick,M.primary,numel(f));
   end
   Q.C=mean(C,2,'omitnan');Sens(si).H(ii)=orderfields(Q,H(1));
  end
 end
end
writetable(cell2table(matchRows,'VariableNames',{'Animal','Sensor','Condition','Hemisphere','SensitivityKind','TargetSegments','Included'}),fullfile(out,'CoherenceMatching.csv'));
% Population inputs, including all taper settings and all-window xcorr.
A=cell(3,6,4,nt);B=cell(0,9);L=cell(0,10);
for k=1:3,for g=1:6
 U=H([H.condition]==k&[H.group]==g);if isempty(U),continue;end
 for t=1:nt,for m=1:4
  if m==4&&t~=M.primary,continue;end
  fields={'P','Z','C','XC'};grid=f;if m==4,grid=lag;end
  Q=animalcurves(U,fields{m},t,grid);A{k,g,m,t}=Q;
  for a=1:numel(Q.ids)
   x=Q.X(:,a);
   if m<4
    for b=1:size(M.bands,1)
     ix=f>=M.bands(b,1)&f<M.bands(b,2);if b==size(M.bands,1),ix=f>=M.bands(b,1)&f<=M.bands(b,2);end
     resolved=diff(M.bands(b,:))+1e-12>=2*M.tapers(t,1)/M.duration&&sum(ix)>=2;
     value=NaN;if resolved,value=mean(x(ix),'omitnan');end
     B(end+1,:)={Q.ids{a},names{g},conds{k},t,fields{m},b,M.bands(b,1),M.bands(b,2),value};
    end
   else
    ix=find(abs(lag)<=M.peakLag&isfinite(x));if isempty(ix),continue;end
    [pos,i]=max(x(ix));[neg,j]=min(x(ix));[~,p]=max(abs(x(ix)));
    L(end+1,:)={Q.ids{a},names{g},conds{k},pos,lag(ix(i)),neg,lag(ix(j)),x(ix(p)),lag(ix(p)),x(lag==0)};
   end
  end
 end,end
end,end
B=cell2table(B,'VariableNames',{'Animal','Sensor','Condition','Setting','Metric','Band','LowHz','HighHz','Value'});
L=cell2table(L,'VariableNames',{'Animal','Sensor','Condition','MaximumR','MaximumLagSec','MinimumR','MinimumLagSec','AbsolutePeakR','AbsolutePeakLagSec','ZeroLagR'});
writetable(B,fullfile(out,'AnimalBandValues.csv'));writetable(L,fullfile(out,'AnimalXCorrPeaks.csv'));
for j=1:numel(Sens)
 U=Sens(j).H;Sens(j).A=cell(1,6);
 for g=1:6
  if isempty(U),continue;end
  G=U([U.group]==g);if ~isempty(G),Sens(j).A{g}=animalcurves(G,'C',1,f);end
 end
end
save(cache,'A','B','L','Sens','V','H','M','names','conds','f','lag','-v7.3');
CC_FinalMatchedPlots(A,Sens,V,names,conds,cfg,out); CC_FinalXCorr(cfg); CC_FinalXCorr(cfg,true);
end
function x=segment(v,ix)
x=[];if ~isempty(v)&&ix(1)>=1&&ix(end)<=numel(v)&&all(isfinite(v(ix))),x=double(v(ix));x=x(:);end
end
function f=gridcheck(f,ff)
ff=ff(:);if isempty(f),f=ff;else,assert(isequal(f,ff),'Frequency grid mismatch.');end
end
function x=avg(C,n)
C=C(~cellfun('isempty',C));x=nan(n,1);if ~isempty(C),x=mean(cat(2,C{:}),2,'omitnan');end
end
function c=coh(X,Y,Z,r,t,n)
c=nan(n,1);if isempty(r),return;end
x=avg(X(r,t),n);y=avg(Y(r,t),n);z=avg(Z(r,t),n);c=abs(z)./sqrt(x.*y);c(~isfinite(c))=NaN;c=min(c,1);
end
function Q=animalcurves(U,field,t,grid)
ids=unique({U.animal});X=nan(numel(grid),numel(ids));
for a=1:numel(ids)
 G=U(strcmp({U.animal},ids{a}));Y=nan(numel(grid),numel(G));
 for h=1:numel(G),x=G(h).(field);if strcmp(field,'XC'),Y(:,h)=x(:,1);else,Y(:,h)=x(:,t);end,end
 X(:,a)=mean(Y,2,'omitnan');
end
valid=any(isfinite(X),1);X=X(:,valid);ids=ids(valid);n=sum(isfinite(X),2);mu=mean(X,2,'omitnan');se=std(X,0,2,'omitnan')./sqrt(n);se(n<2)=NaN;
Q=struct('grid',grid,'X',X,'ids',{ids},'mean',mu,'sem',se,'n',numel(ids));
end
