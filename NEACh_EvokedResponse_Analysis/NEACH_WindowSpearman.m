function R = NEACH_WindowSpearman(S,varargin)
% Contra-reference narrow windows for stimulus and independent whisk epochs.
R=NEACH_AnalyzeLagWindowSpearman(S,varargin{:});
end

function R = NEACH_AnalyzeLagWindowSpearman(S, varargin)
% Mouse-specific, lag-aware, matched-trial Spearman analysis.
% Supports sensory stimulation and volitional whisking.
p = inputParser;
addParameter(p,'windowMode','adaptive',@(x)ischar(x)||isstring(x));
addParameter(p,'windowSec',0.5,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'minWindowSec',0.25,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'maxWindowSec',1.5,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'fullLagSec',10,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'maxLagSec',3,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'minTrials',8,@(x)isnumeric(x)&&isscalar(x)&&x>=4);
addParameter(p,'lagLowpassHz',0.8,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'lagSmoothingSec',0.20,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'xcorrSmoothSec',0.28,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p,'nearPeakFraction',0.80,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<=1);
addParameter(p,'outlierMAD',3.0,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'minPeakStrength',0.20,@(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
parse(p,varargin{:}); o=p.Results;

R=struct('meta',struct('name','LagWindowSpearman', ...
  'windowMode',o.windowMode,'windowSec',o.windowSec, ...
  'minWindowSec',o.minWindowSec,'maxWindowSec',o.maxWindowSec, ...
  'maxLagSec',o.maxLagSec,'fullLagSec',o.fullLagSec,'lagLowpassHz',o.lagLowpassHz, ...
  'outlierMAD',o.outlierMAD,'screeningVersion','TwoSidedNM_CBV_Bivariate_v2', ...
  'xcorrSmoothSec',o.xcorrSmoothSec,'nearPeakFraction',o.nearPeakFraction,'minPeakStrength',o.minPeakStrength,'notes','Sensory windows from mouse contra reference; ipsi local adjustment; auditory unchanged; whisking independent; signed trial means'), ...
  'panels',struct());
keys=fieldnames(S);
% First pass: find CONTRALATERAL landmarks for each mouse and hemisphere.
% Reference is never taken from ipsilateral or auditory responses.
refs=struct();
for h=1:2
    if h==1, nm='NE'; cv='CBV_RH'; hem='RH'; else, nm='ACh'; cv='CBV_LH'; hem='LH'; end
    refs.(hem)=struct('valid',false,'centers',[],'status',{{}},'widths',[],'mean',[], 'time',[],'lag',NaN);
    for ci=1:numel(keys)
        cond=conditionForSource(keys{ci},hem);
        if ~strcmpi(cond,'Contra'),continue;end
        [N,B,t]=NEACH_pair(S.(keys{ci}),nm,cv);
        if isempty(N)||isempty(B)||numel(t)<40||size(N,1)<o.minTrials,continue;end
        t=double(t(:)');dt=median(diff(t));
        raw=median(N,1,'omitnan');
        % Landmark smoothing is deliberately lighter than lag filtering.
        trace=movmean(raw,max(3,round(0.12/dt)),'omitnan');
        if strcmp(nm,'NE')
            [centers,status]=referenceNE(t,trace);
            widths=[0.22 0.32 0.50];
        else
            [centers,status]=referenceACh(t,trace,dt);
            widths=[0.30 0.65];
        end
        refs.(hem)=struct('valid',true,'centers',centers,'status',{status}, ...
           'widths',widths,'mean',trace,'time',t,'lag',NaN);
        break
    end
end

% Process contra first to get reference vascular lags; then ipsi; then
% auditory. Whisking is independent from this sensory reference scheme.
for h=1:2
 if h==1, nm='NE'; cv='CBV_RH'; hem='RH'; else, nm='ACh'; cv='CBV_LH'; hem='LH'; end
 refsLag=NaN;
 idsContra=[];idsIpsi=[];idsAud=[];idsWhisk=[];
 for ci=1:numel(keys)
   cond=conditionForSource(keys{ci},hem);
   switch cond
    case 'Contra',idsContra(end+1)=ci;
    case 'Ipsi',idsIpsi(end+1)=ci;
    case 'Auditory',idsAud(end+1)=ci;
    otherwise,idsWhisk(end+1)=ci;
   end
 end
 for ci=[idsContra idsIpsi idsAud idsWhisk]
  node=S.(keys{ci}); cond=conditionForSource(keys{ci},hem);
  [N,B,t]=NEACH_pair(node,nm,cv);
  if isempty(N)||isempty(B)||numel(t)<40||size(N,1)<o.minTrials,continue;end
  t=double(t(:)');dt=median(diff(t));n=size(N,1);
  rawA=median(N,1,'omitnan');rawB=median(B,1,'omitnan');
  a=lowpassForLag(rawA,dt,o.lagLowpassHz,o.lagSmoothingSec);
  b=lowpassForLag(rawB,dt,o.lagLowpassHz,o.lagSmoothingSec);
  D=struct('condition',cond,'hemisphere',hem,'neuromodulator',nm,'nTrials',n, ...
      'time',t,'lagSeconds',NaN,'lagGrid',[],'lagScore',[], ...
      'fullLagGrid',[],'fullLagScore',[],'fullLagScoreSmoothed',[], ...
      'selectedLagStatus','not_selected','selectedLagCorrelation',NaN,'xcorrCandidates',[], ...
      'nmMean',rawA,'cbvMean',rawB,'nmFiltered',a,'cbvFiltered',b, ...
      'sourceKey',keys{ci},'trialTime',t,'nmTrials',N,'cbvTrials',B, ...
      'windowReferenceCondition','', 'comparisons',struct());

  if strcmp(cond,'Whisking')
      names={'WhiskOnset','WhiskSustained'};
      centers=detectWhiskLandmarks(t,a,dt);
      widths=[0.85 1.6];
      status={'whisking_onset','whisking_sustained'};
      D.windowReferenceCondition='Whisking';
  else
      if strcmp(nm,'NE')
          names={'EarlyNE_Dip','NETrough_Hyperemia','LateNE_Undershoot'};
      else
          names={'InitialACh_Hyperemia','SustainedACh_Hyperemia'};
      end
      ref=refs.(hem);
      centers=nan(1,numel(names));widths=nan(1,numel(names));
      status=repmat({'contra_reference_missing'},1,numel(names));
      if ref.valid
          centers=ref.centers; widths=ref.widths; status=ref.status;
          if strcmp(cond,'Ipsi')
              [centers,status]=localIpsilateral(t,rawA,ref.centers,ref.status,nm,dt);
          elseif strcmp(cond,'Auditory')
              status=cellfun(@(z)['auditory_contra_reference_' z],status,'UniformOutput',false);
          end
      end
      D.windowReferenceCondition='Contra';
      D.referenceCenters=ref.centers;
      D.referenceWindows=referenceWindows(ref.centers,ref.widths);
  end

  [lag,lags,scores,fullLags,fullScores,lagStatus,smoothed,candidates]=estimateLag( ...
      a,b,t,dt,o.maxLagSec,o.fullLagSec,nm, ...
      o.xcorrSmoothSec,o.nearPeakFraction,o.minPeakStrength);
  % The auditory *measurement* lag is inherited from contra as a control;
  % its independently computed xcorr curve is retained for inspection.
  if strcmp(cond,'Contra'),refsLag=lag;end
  if strcmp(cond,'Auditory')
      lag=refsLag;
      if isfinite(refsLag)
          lagStatus='contra_reference_lag';
      else
          lagStatus='no_contra_reference_lag';
      end
  end
  D.lagSeconds=lag;D.lagGrid=lags;D.lagScore=scores;
  D.fullLagGrid=fullLags;D.fullLagScore=fullScores;
  D.fullLagScoreSmoothed=smoothed;D.selectedLagStatus=lagStatus;
  D.xcorrCandidates=candidates;
  if isfinite(lag),D.selectedLagCorrelation=interp1(fullLags,smoothed,lag,'linear',NaN);end
  D.lagMethod=sprintf('Signed amplitude correlation; nearest qualifying local %s within %.1f s; NE lag >= 0', ...
      ternary(strcmp(nm,'NE'),'minimum','maximum'),o.maxLagSec);

  for j=1:numel(names)
      name=names{j};tNM=centers(j);
      C=blankComparison(name,tNM,lag,NaN);
      C.referenceCondition=D.windowReferenceCondition;
      C.landmarkStatus=status{j};
      if ~isfinite(tNM)
          C.reason='no_reference_landmark';D.comparisons.(name)=C;continue
      end
      nmWidth=widths(j);
      if strcmp(cond,'Whisking')
          [nmRange,cbvRange]=phaseWindowRanges(name);
          nmWidth=min(max(nmWidth,nmRange(1)),nmRange(2));
          cbvWidth=min(max(1.5*nmWidth,cbvRange(1)),cbvRange(2));
      else
          cbvWidth=sensoryCBVWidth(name);
      end
      % Sensory windows cannot start before stimulus onset.
      nmWin=[tNM-nmWidth/2,tNM+nmWidth/2];
      if ~strcmp(cond,'Whisking') && nmWin(1)<0
          nmWin=nmWin-nmWin(1); % preserve width, start at zero
      end
      C.windowSec=nmWin(2)-nmWin(1);C.nmWindow=nmWin;
      if ~isfinite(lag)
          C.reason='lag_not_selected';D.comparisons.(name)=C;continue
      end
      tCBV=mean(nmWin)+lag;
      cbvWin=[tCBV-cbvWidth/2,tCBV+cbvWidth/2];
      C.cbvWindowSec=cbvWidth;C.cbvTime=tCBV;C.cbvWindow=cbvWin;
      ia=t>=nmWin(1)&t<=nmWin(2);ib=t>=cbvWin(1)&t<=cbvWin(2);
      if nmWin(1)<min(t) || nmWin(2)>max(t) || ...
         cbvWin(1)<min(t) || cbvWin(2)>max(t) || nnz(ia)<3 || nnz(ib)<3
          C.reason='measurement_window_out_of_bounds';
          D.comparisons.(name)=C;continue
      end
      x=mean(N(:,ia),2,'omitnan');y=mean(B(:,ib),2,'omitnan');
      good=isfinite(x)&isfinite(y);
      % Apply one sign-independent QC mask to all subsequent Spearman figures.
      % Both NM and CBV are screened; original measurements are retained.
      [badNM,badCBV,badJoint]=pairOutliers(x,y,good,o.outlierMAD);
      rejected=good & (badNM|badCBV|badJoint);
      included=good & ~rejected;
      if nnz(included)<max(6,o.minTrials-2)
          % Do not silently relax QC for a cohort with too few survivors.
          C.reason='too_few_trials_after_QC';
      end
      C.rawX=x(good);C.rawY=y(good);C.rawTrialIndices=find(good);
      C.qc=struct('nOriginal',nnz(good),'nExcluded',nnz(rejected), ...
          'nmFlag',badNM,'cbvFlag',badCBV,'jointFlag',badJoint, ...
          'excludedTrialIndices',find(rejected),'includedTrialIndices',find(included), ...
          'MAD',o.outlierMAD,'rule','two-sided NM/CBV and radial robust outliers');
      C.x=x(included);C.y=y(included);C.n=nnz(included);
      C.trialIndices=find(included);C.fullTrialNMMeans=x;C.fullTrialCBVMeans=y;
      if C.n>=max(6,o.minTrials-2) && numel(unique(C.x))>2 && numel(unique(C.y))>2
          [C.r,C.p]=corr(C.x,C.y,'Type','Spearman','Rows','complete');
          try
              pp=robustLineMedianSlope(C.x,C.y);C.slope=pp(2);C.intercept=pp(1);
          catch
              C.slope=NaN;C.intercept=NaN;
          end
          C.detected=true;C.reason='ok';
      else
          if ~strcmp(C.reason,'too_few_trials_after_QC'),C.reason='insufficient_valid_matched_trials';end
      end
      D.comparisons.(name)=C;
  end
  R.panels.(matlab.lang.makeValidName([hem '_' cond]))=D;
 end
end
end

function cond=conditionForSource(key,hem)
if any(strcmpi(key,{'LPadSol','RPadSol','AudSol'}))
    cond=NEACH_ConditionName(key,hem);
else
    cond='Whisking';
end
end

function [centers,status]=referenceNE(t,y)
% Mouse CONTRALATERAL median landmarks, retaining early-peak latency.
% Short smoothing was already applied by caller. No hard-coded peak time.
centers=nan(1,3);status=repmat({'not_detected'},1,3);
base=y(t>=-2&t<0);noise=1.4826*median(abs(base-median(base,'omitnan')),'omitnan');
if ~isfinite(noise),noise=0;end
thr=max(0.06,0.65*noise);
early=find(t>=0.03&t<=0.85);
if isempty(early),return;end
% First prominent rise in this short period, not a late global maximum.
z=y(early);v=z;
loc=[];
for k=2:numel(z)-1
 if z(k)>=z(k-1)&&z(k)>=z(k+1)&&z(k)>thr
    loc(end+1)=k; %#ok<AGROW>
 end
end
if isempty(loc)
  [vmax,ix]=max(z);if ~isfinite(vmax)||vmax<thr,return;end
else
  % Prefer the earliest substantial peak, even when a later shoulder is higher.
  strong=loc(z(loc)>=max(thr,0.60*max(z(loc))));
  if isempty(strong),return;end
  ix=strong(1);
end
centers(1)=t(early(ix));status{1}='contra_detected';
% Trough has to follow early peak and precede a later rise.
tr=find(t>=centers(1)+0.20&t<=min(2.4,centers(1)+1.65));
if isempty(tr),return;end
[vmin,j]=min(y(tr));trTime=t(tr(j));
if y(early(ix))-vmin < max(thr,0.10),return;end
centers(2)=trTime;status{2}='contra_detected';
late=find(t>=max(trTime+0.32,1.25)&t<=5.5);
if isempty(late),return;end
[peak,j]=max(y(late));
if peak-vmin<max(thr,0.12),return;end
centers(3)=t(late(j));status{3}='contra_detected';
end

function [centers,status]=referenceACh(t,y,dt)
centers=nan(1,2);status={'not_detected','not_detected'};
% The onset feature is detected from positive signal after time zero;
% do not center on the prestimulus maximum of the derivative.
seg=find(t>=0.03&t<=1.1);
if isempty(seg),return;end
ym=movmean(y,max(3,round(0.10/dt)),'omitnan');
base=y(t>=-2&t<0);noise=1.4826*median(abs(base-median(base,'omitnan')),'omitnan');
if ~isfinite(noise),noise=0;end
thr=max(0.06,0.65*noise);
% Detect initial sharp ACh rise from earliest reliable positive slope,
% then center a short window just after the rise. Do NOT use a late peak
% of a rising plateau as the 'initial' response.
segSlope=find(t>=0.03&t<=0.75);
slope=gradient(ym,dt);
if ~isempty(segSlope)
    [bestSlope,j]=max(slope(segSlope));
    cand=t(segSlope(j));
    if isfinite(bestSlope) && bestSlope>max(0.10,thr/0.45) && ...
            max(ym(t>=cand & t<=min(cand+0.35,1.25)))>=thr
        centers(1)=min(1.05,max(0.15,cand+0.15));
        status{1}='contra_detected';
    end
end
seg=find(t>=1.1&t<=4.8);
if isempty(seg),return;end
% Sustained positive ACh is represented by the center of a short plateau,
% never a multi-second interval.
smoothY=movmean(ym,max(3,round(0.50/dt)),'omitnan');
[peak,j]=max(smoothY(seg));
if peak>=thr
    centers(2)=t(seg(j));status{2}='contra_detected';
end
end

function [centers,status]=localIpsilateral(t,raw,refCenters,refStatus,nm,dt)
centers=refCenters;status=refStatus;
sm=movmean(raw,max(3,round(0.12/dt)),'omitnan');
if strcmp(nm,'NE'),search=[.15 .25 .35];polarity=[1 -1 1];
else,search=[.20 .40];polarity=[1 1];end
for j=1:numel(centers)
 if ~isfinite(refCenters(j)),continue;end
 sel=find(t>=max(0,refCenters(j)-search(j)) & t<=refCenters(j)+search(j));
 if isempty(sel),status{j}='ipsi_no_samples_use_contra';continue;end
 if polarity(j)==1,[~,idx]=max(sm(sel));else,[~,idx]=min(sm(sel));end
 cand=t(sel(idx));
 if ~isfinite(sm(sel(idx))),status{j}='ipsi_no_peak_use_contra';continue;end
 % Check local prominence against nearby response baseline. When a clear
 % ipsilateral peak is absent, keep the contra time rather than fabricate.
 nearby=sm(sel);swing=max(nearby)-min(nearby);
 base=sm(t>=max(0,refCenters(j)-0.50)&t<max(0,refCenters(j)-search(j)));
 if isempty(base),base=nearby;end
 if swing<0.08 || (polarity(j)==1 && max(nearby)<0.06)
     status{j}='ipsi_no_clear_peak_use_contra';
 else
     centers(j)=cand;status{j}='ipsi_local_adjustment';
 end
end
end

function windows=referenceWindows(centers,widths)
windows=nan(numel(centers),2);
for j=1:numel(centers)
 if ~isfinite(centers(j)),continue;end
 w=widths(j);s=centers(j)-w/2;
 if s<0,s=0;end
 windows(j,:)=[s s+w];
end
end

function w=sensoryCBVWidth(name)
switch name
 case 'EarlyNE_Dip',w=0.60;
 case 'NETrough_Hyperemia',w=0.95;
 case 'LateNE_Undershoot',w=1.1;
 case 'InitialACh_Hyperemia',w=0.70;
 case 'SustainedACh_Hyperemia',w=1.00;
 otherwise,w=0.80;
end
end

function C=blankComparison(name,tNM,lag,w)
C=struct('label',name,'detected',false,'nmTime',tNM,'cbvTime',NaN, ...
 'windowSec',w,'cbvWindowSec',NaN,'nmWindow',[NaN NaN],'cbvWindow',[NaN NaN], ...
 'x',[],'y',[],'r',NaN,'p',NaN,'n',0,'slope',NaN,'intercept',NaN,'lagSeconds',lag,'reason','insufficient_data');
end

function [lag,lags,score,fullLags,fullScores,status,smoothed,candidates]=estimateLag( ...
        a,b,t,dt,maxLag,fullLagSec,nm,smoothSec,nearPeakFraction,minPeakStrength)
% Positive lag: neuromodulator leads CBV. NE is constrained to lead; ACh is bidirectional.
% NE: negative extrema; ACh: positive extrema.
% Pick nearest qualifying local extremum, not the largest far-away extremum.
% The full normalized signed correlation is retained for diagnostics.
% Use a fixed reference segment [0 7] at every shift; the valid overlap
% is tracked for each shift, and no shifted signal is padded with zeros.

nLags=round(fullLagSec/dt);
fullLags=(-nLags:nLags)*dt;  % exact zero centered grid
fullScores=nan(size(fullLags));
ref=t>=0 & t<=7;
baseTime=t(ref); u0=a(ref);
for ii=1:numel(fullLags)
    shiftedTime=baseTime+fullLags(ii);
    inRange=shiftedTime>=t(1) & shiftedTime<=t(end);
    u=u0(inRange);
    v=interp1(t,b,shiftedTime(inRange),'linear',NaN);
    good=isfinite(u)&isfinite(v);
    if nnz(good)>=max(15,round(1/dt)) && std(u(good))>eps && std(v(good))>eps
        cc=corrcoef(u(good),v(good)); fullScores(ii)=cc(1,2);
    end
end

% Smooth ONLY the correlation-vs-lag curve to avoid a spurious single-bin
% optimum. The full unsmoothed correlation remains saved for inspection.
smoothed=fullScores;
if smoothSec>0
    n=max(3,round(smoothSec/dt));
    smoothed=movmean(fullScores,n,'omitnan','Endpoints','shrink');
end
% Restrict NE to 0..+maxLag (NE must lead CBV); ACh may use either sign.
if strcmpi(nm,'NE')
    sel=fullLags>=-dt*0.25 & fullLags<=maxLag+dt*0.25;
else
    sel=abs(fullLags)<=maxLag+dt*0.25;
end
lags=fullLags(sel); score=fullScores(sel);
metric=smoothed(sel);
if strcmpi(nm,'NE'),metric=-metric;end
metric(~isfinite(metric))=-Inf;
lag=NaN;candidates=[];status='no_reliable_local_extremum';
if nnz(isfinite(metric)&metric>-Inf)<3,return;end
% Nearest locally resolved minimum (NE) or maximum (ACh), NOT the
% greatest peak within the search interval and NOT >=80% of the largest.
peaks=[];
for j=2:numel(metric)-1
  if isfinite(metric(j)) && metric(j)>=minPeakStrength && ...
     metric(j)>=metric(j-1) && metric(j)>=metric(j+1) && ...
     (metric(j)>metric(j-1)||metric(j)>metric(j+1))
      peaks(end+1)=j; %#ok<AGROW>
  end
end
candidates=lags(peaks);
if isempty(peaks),status='no_qualifying_local_extremum';return;end
[~,ord]=sortrows([abs(lags(peaks(:))) lags(peaks(:))],[1 2]);
lag=lags(peaks(ord(1)));
status='nearest_to_zero_local_extremum';

end

function [badX,badY,badJoint]=pairOutliers(x,y,ok,k)
% Sign-independent screening on the paired, original trial means.
badX=false(size(ok));badY=badX;badJoint=badX;
idx=find(ok);if numel(idx)<10,return;end
vx=x(idx);vy=y(idx);
mx=median(vx);my=median(vy);
sx=1.4826*median(abs(vx-mx));sy=1.4826*median(abs(vy-my));
if ~isfinite(sx)||sx<eps,sx=Inf;end
if ~isfinite(sy)||sy<eps,sy=Inf;end
zx=(vx-mx)./sx;zy=(vy-my)./sy;
badX(idx)=abs(zx)>k;badY(idx)=abs(zy)>k;
badJoint(idx)=hypot(zx,zy)>k;
end

function x=ternary(b,a,c)
if b, x=a; else, x=c; end
end

function y=lowpassForLag(x,dt,cutoffHz,smoothSec)
% NaN-safe zero-phase smoothing. Uses Signal Processing Toolbox when present.
x=double(x(:)');
y=x; ok=isfinite(x);
if nnz(ok)<15, return; end
ix=1:numel(x); y(~ok)=interp1(ix(ok),x(ok),ix(~ok),'linear','extrap');
fs=1/dt; fc=min(cutoffHz,0.45*fs);
if exist('butter','file')==2 && exist('filtfilt','file')==2
  [bb,aa]=butter(2,fc/(fs/2),'low');
  if numel(y)>3*max(numel(aa),numel(bb)), y=filtfilt(bb,aa,y); end
else
  % Symmetric Gaussian convolution if Signal Processing Toolbox unavailable.
  radius=max(2,ceil(3*fs/(2*pi*fc)));
  q=(-radius:radius); sigma=max(1,fs/(2*pi*fc));
  w=exp(-0.5*(q/sigma).^2); w=w/sum(w);
  yy=conv(y,w,'same'); norm=conv(ones(size(y)),w,'same'); y=yy./norm;
end
if smoothSec>0, y=movmean(y,max(3,round(smoothSec/dt)),'Endpoints','shrink'); end
y(~ok)=NaN;
end

function centers=detectWhiskLandmarks(t,a,dt)
% Do NOT force sensory NE biphasic landmarks on whisking bouts.
% The aligned whisking-bout onset is t=0; sustained window centers at
% the activity plateau (or 2s if no clear plateau).
centers=[0.55 2.4];
seg=find(t>=1.2 & t<=4.2);
if isempty(seg), return; end
sm=movmean(a,max(5,round(0.7/dt)),'omitnan');
[~,j]=max(abs(sm(seg))); centers(2)=t(seg(j));
end

function centers=detectAChLandmarks(t,y,dt)
centers=[NaN NaN];
sel=find(t>=0 & t<=2);
if isempty(sel), return; end
dy=gradient(y,dt); [~,ix]=max(dy(sel)); centers(1)=t(sel(ix));
post=find(t>=centers(1)+0.6 & t<=6);
if isempty(post), return; end
s=movmean(y,max(3,round(0.65/dt)),'omitnan'); [~,ix]=max(s(post)); centers(2)=t(post(ix));
end

function w=adaptiveWindowSec(t,y,c,sgn,minW,maxW)
ys=movmean(y,5,'omitnan'); [~,idx]=min(abs(t-c));
val=sgn*ys(idx);
if ~isfinite(val) || val<=0, w=min(max(0.5,minW),maxW); return; end
thr=0.5*val; i1=idx; i2=idx;
while i1>1 && sgn*ys(i1)>=thr, i1=i1-1; end
while i2<numel(t) && sgn*ys(i2)>=thr, i2=i2+1; end
w=t(i2)-t(i1);
if ~isfinite(w)||w<=0, w=0.5; end
w=min(max(w,minW),maxW);
end

function [nmRange,cbvRange]=phaseWindowRanges(name)
% Width bounds in seconds; set once for the manuscript analysis.
switch name
 case 'WhiskOnset'
  nmRange=[0.65 1.15]; cbvRange=[1.0 1.8];
 case 'WhiskSustained'
  nmRange=[1.2 2.2]; cbvRange=[1.6 2.8];
 case 'EarlyNE_Dip'
  nmRange=[0.25 0.50]; cbvRange=[0.30 0.65];
 case 'NETrough_Hyperemia'
  nmRange=[0.80 1.60]; cbvRange=[1.50 2.50];
 case 'LateNE_Undershoot'
  nmRange=[1.00 2.00]; cbvRange=[1.50 3.00];
 case 'InitialACh_Hyperemia'
  nmRange=[0.40 0.90]; cbvRange=[1.00 1.80];
 case 'SustainedACh_Hyperemia'
  nmRange=[1.50 3.00]; cbvRange=[1.50 3.00];
 otherwise
  nmRange=[0.40 0.80]; cbvRange=[0.50 1.00];
end
end


function [X,t]=NEACH_get(node,signal)
% No realignment/rebaselining. Returns trials x time, as saved.
X=[];t=[];
if isempty(node)||~isstruct(node),return;end
if isfield(node,'timeVector'),t=double(node.timeVector(:)');end
switch upper(signal)
    case 'NE',candidate={'GFP_P_NE'};
    case 'ACH',candidate={'GFP_P_ACh'};
    case {'CBV_NE','CBV_RH'},candidate={'CBV_P_NE'};
    case {'CBV_ACH','CBV_LH'},candidate={'CBV_P_ACh'};
    case 'PUPIL',candidate={'Pupil_zDiameter'}; % never substitute non-z pupil diameter
    case {'WHISK','WHISKING'},candidate={'whiskerAngle'};
    case 'BINWHISK',candidate={'binWhiskerAngle'};
    otherwise,candidate={signal};
end
for j=1:numel(candidate)
    key=candidate{j};
    if isfield(node,key)&&isstruct(node.(key))&&isfield(node.(key),'Raw')
        X=double(node.(key).Raw);break;
    end
end
if isempty(X)||isempty(t),X=[];return;end
if size(X,2)~=numel(t)
    if size(X,1)==numel(t),X=X';else,X=[];end
end
end


function [X,Y,t]=NEACH_pair(node,a,b)
[X,t]=NEACH_get(node,a);[Y,t2]=NEACH_get(node,b);
if isempty(X)||isempty(Y)||isempty(t)||numel(t)~=numel(t2)
    X=[];Y=[];t=[];return;
end
if size(X,1)~=size(Y,1)||size(X,2)~=size(Y,2)
    warning('%s / %s trial dimensions mismatch; skipping rather than truncating.',a,b);
    X=[];Y=[];t=[];
end
end


function label=NEACH_ConditionName(sol,hemisphere)
% Always interpret contra/ipsi relative to the measured cortical hemisphere.
if strcmpi(sol,'AudSol'),label='Auditory';return;end
if strcmpi(hemisphere,'RH')
 if strcmpi(sol,'LPadSol'),label='Contra';else,label='Ipsi';end
else
 if strcmpi(sol,'RPadSol'),label='Contra';else,label='Ipsi';end
end
end



function b = robustLineMedianSlope(x,y)
% Robust descriptive Theil-Sen-style median slope, deterministic.
% The Spearman statistic is computed separately from the screened pairs.
x=double(x(:));y=double(y(:));ok=isfinite(x)&isfinite(y);
x=x(ok);y=y(ok);b=[NaN;NaN];
if numel(x)<3 || numel(unique(x))<3,return;end
if numel(x)>200
    ix=unique(round(linspace(1,numel(x),200)));x=x(ix);y=y(ix);
end
slopes=[];
for k=1:numel(x)-1
    dx=x(k+1:end)-x(k);dy=y(k+1:end)-y(k);
    valid=isfinite(dx)&isfinite(dy)&abs(dx)>1e-10;
    if any(valid),slopes=[slopes;dy(valid)./dx(valid)];end %#ok<AGROW>
end
if isempty(slopes),return;end
b(2)=median(slopes);b(1)=median(y-b(2)*x);
end
