function R = NEACH_WholeTrial(S,varargin)
% Held-out full-trial xcorr, shuffled nulls, QC and phenotype. No modeling.
% The lightweight 'classify' mode reuses exactly the same QC/classifier
% without recomputing xcorr or running trial shuffles.
if (ischar(S) || isstring(S)) && strcmpi(char(S), 'classify')
    X = varargin{1};
    Y = varargin{2};
    time = varargin{3};
    neuromodulator = varargin{4};
    settings = struct('baselineNoiseZ', 5, 'baselineJumpZ', 8, 'sgOrder', 3, 'sgFrameSec', 0.35, 'classMinAmp', 0.10, 'classMinDip', 0.10, 'classMinRise', 0.10, 'classMinDipDurSec', 0.30);
    baseline = time >= -2 & time < 0;
    response = time >= 0 & time <= 7;
    if nnz(baseline) < 10 || nnz(response) < 45
        error('NEACH:WhiskDurationTime', 'The whisking source requires at least 10 baseline and 45 response samples for the existing classifier.');
    end
    [quality, keep] = qualityFlags(X, Y, baseline, settings);
    R = struct('qc', quality, 'classes', responseClasses(X, keep, time, baseline, response, neuromodulator, settings));
    return;
end
R=NEACH_WholeTrialAnalysis(S,varargin{:});
end

function R = NEACH_WholeTrialAnalysis(S,varargin)
% Event-matched, trial-resolved NM/CBV analysis. Does NOT use component windows.
% - Raw pointwise fluorescence scatters retain every sample of every valid trial.
% - Full-trial xcorr: complete 0-7 s response, lag up to 5 s; NE leads CBV.
% - Cross-fitted lags: train trials determine signed lag, test trials evaluate.
% - Matched-vs-shuffled and trial-residual matched-vs-shuffled nulls.
% - Artifacts judged from prestimulus signal QC, not direction of association.
% - Response classes are exploratory; no predictive model is run.
% Trial row identity is assumed from NEACH_pair, not independently verified.
p=inputParser;
addParameter(p,'responseEpoch',[0 7]); addParameter(p,'fullEpoch',[-5 15]); addParameter(p,'baselineEpoch',[-2 0]);
addParameter(p,'lagMaxSec',5); addParameter(p,'fullLagSec',10);
addParameter(p,'lowpassHz',0.8); addParameter(p,'nFolds',5);
addParameter(p,'nShuffle',200); addParameter(p,'seed',1729);
addParameter(p,'baselineNoiseZ',5); addParameter(p,'baselineJumpZ',8);
addParameter(p,'sourceType','sensory'); % 'sensory' or 'whisking'; never infer whisking from arbitrary keys
addParameter(p,'sgOrder',3); addParameter(p,'sgFrameSec',0.35);
addParameter(p,'classMinAmp',0.10); addParameter(p,'classMinDip',0.10);
addParameter(p,'classMinRise',0.10); addParameter(p,'classMinDipDurSec',0.30);
parse(p,varargin{:}); cfg=p.Results;
R.meta=cfg; R.meta.analysisVersion='WholeTrial_NoModel_Lag5_NEleads_v5'; R.meta.method='Full trial; signed correlation; leave-out testing; QC sign-independent'; R.panels=struct();
rng(cfg.seed,'twister'); keys=fieldnames(S);
for kk=1:numel(keys)
  for h=1:2
    if h==1, nm='NE'; cv='CBV_RH'; hem='RH'; else, nm='ACh'; cv='CBV_LH'; hem='LH'; end
    [X,Y,t]=NEACH_pair(S.(keys{kk}),nm,cv);
    if isempty(X)||size(X,1)<6, continue; end
    t=double(t(:)'); dt=median(diff(t)); fs=1/dt;
    if strcmpi(cfg.sourceType,'sensory')
      if ~any(strcmpi(keys{kk},{'LPadSol','RPadSol','AudSol'})), continue; end
      cond=NEACH_ConditionName(keys{kk},hem);
    elseif strcmpi(cfg.sourceType,'whisking')
      cond='Whisking';
    else
      error('sourceType must be sensory or whisking');
    end
    n=size(X,1);
    % Save true preprocessed sample arrays for all-point scatter / QC.
    D=struct('hemisphere',hem,'condition',cond,'signal',nm,'sourceKey',keys{kk},'time',t, ...
      'nmTrials',X,'cbvTrials',Y,'nTrials',n,'qc',struct(),'fullXCorr',struct(), ...
      'shuffle',struct(),'classes',struct());
    bidx=t>=cfg.baselineEpoch(1)&t<cfg.baselineEpoch(2);
    ridx=t>=cfg.responseEpoch(1)&t<=cfg.responseEpoch(2);
    if nnz(bidx)<10||nnz(ridx)<45, continue;end
    [qc,keep] = qualityFlags(X,Y,bidx,cfg); D.qc=qc;
    if nnz(keep)<6
      D.qc.note='Too few trials after technical QC';
      R.panels.(matlab.lang.makeValidName([hem '_' cond]))=D; continue;
    end
    XF=lowpassTrials(X,fs,cfg.lowpassHz); YF=lowpassTrials(Y,fs,cfg.lowpassHz);
    % Event-level mean removes common stimulus drive in residual analysis.
    XR=XF-mean(XF(keep,:),1,'omitnan'); YR=YF-mean(YF(keep,:),1,'omitnan');
    lagStep=max(1,round(0.10/dt));
    lagSamples=(-round(cfg.fullLagSec/dt)):lagStep:round(cfg.fullLagSec/dt);
    lagSamples=unique([lagSamples 0]); lags=lagSamples*dt;
    rawCurve=nan(n,numel(lags)); residualCurve=nan(n,numel(lags));
    for i=find(keep(:))'
      rawCurve(i,:)=trialCurve(XF(i,:),YF(i,:),t,lags,cfg.fullEpoch,4.0);
      residualCurve(i,:)=trialCurve(XR(i,:),YR(i,:),t,lags,cfg.fullEpoch,4.0);
    end
    D.fullXCorr.lags=lags;D.fullXCorr.raw=rawCurve;D.fullXCorr.residual=residualCurve;
    D.fullXCorr.rawMedian=median(rawCurve(keep,:),1,'omitnan');
    D.fullXCorr.residualMedian=median(residualCurve(keep,:),1,'omitnan');
    D.fullXCorr.noteResidualCurve='Descriptive curve subtracts overall template; held-out stats and trial shuffle use cross-fitted training-only templates';
    D.fullXCorr.nTrials=nnz(keep);
    % Full waveform xcorr signed lag chosen using training-only trials.
    good=find(keep); fold=mod(randperm(numel(good))-1,min(cfg.nFolds,numel(good)))+1;
    corrHold=nan(n,1); lagHold=nan(n,1); corrResidual=nan(n,1);
    XRcv=nan(size(XF)); YRcv=nan(size(YF));
    for f=1:max(fold)
      train=good(fold~=f); test=good(fold==f);
      if numel(train)<4||isempty(test),continue;end
      trainNMTemplate=mean(XF(train,:),1,'omitnan');
      trainCBVTemplate=mean(YF(train,:),1,'omitnan');
      XRcv(test,:)=XF(test,:)-trainNMTemplate;
      YRcv(test,:)=YF(test,:)-trainCBVTemplate;
      trainCurves=nan(numel(train),numel(lags));
      for ti=1:numel(train)
          ii=train(ti);
          trainCurves(ti,:)=trialCurve(XF(ii,:)-trainNMTemplate, ...
              YF(ii,:)-trainCBVTemplate,t,lags,cfg.responseEpoch,2.0);
      end
      trainCurve=mean(trainCurves,1,'omitnan');
      [chosen,status] = signedPeak(lags,trainCurve,cfg.lagMaxSec,nm);
      for i=test(:)'
        lagHold(i)=chosen;
        corrHold(i)=sampleCorr(XF(i,:),YF(i,:),t,chosen,cfg.responseEpoch,2.0);
        corrResidual(i)=sampleCorr(XRcv(i,:),YRcv(i,:),t,chosen,cfg.responseEpoch,2.0);
      end
    end
    D.qc.trialNMExtreme = ampExtreme(X,t,ridx,keep);
    D.qc.trialCBVExtreme = ampExtreme(Y,t,ridx,keep);
    D.qc.noteExtremes='Two-sided amplitude flags are descriptive; not automatic exclusions';
    D.fullXCorr.heldoutR=corrHold;D.fullXCorr.heldoutResidualR=corrResidual;
    D.fullXCorr.heldoutLag=lagHold;D.fullXCorr.fold=fold;D.fullXCorr.goodIdx=good;
    D.fullXCorr.summaryLag=median(lagHold(keep),'omitnan');
    D.fullXCorr.summaryR=median(corrHold(keep),'omitnan');
    D.fullXCorr.summaryResidualR=median(corrResidual(keep),'omitnan');
    rr=corrHold(good); D.fullXCorr.leaveOneTrialOutDelta=nan(n,1);
    for gi=1:numel(good)
      vv=rr;vv(gi)=NaN;
      D.fullXCorr.leaveOneTrialOutDelta(good(gi))=mean(vv,'omitnan')-mean(rr,'omitnan');
    end
    % Fixed cross-validated lags; shuffle *test* trial identities within
    % folds. Use robust mean of per-trial Pearson correlations as statistic.
    D.shuffle = shuffleNull(XF,YF,XRcv,YRcv,t,keep,good,fold,lagHold,cfg);
    D.classes = responseClasses(X,keep,t,bidx,ridx,nm,cfg);
    R.panels.(matlab.lang.makeValidName([hem '_' cond]))=D;
  end
end
end

function [q,keep]=qualityFlags(X,Y,bidx,c)
 n=size(X,1);noise=zeros(n,2);step=zeros(n,2);bad=false(n,1);
 for s=1:2
   if s==1,A=X;else,A=Y;end
   for i=1:n
      b=A(i,bidx);noise(i,s)=1.4826*median(abs(b-median(b,'omitnan')),'omitnan');
      step(i,s)=prctile(abs(diff(A(i,:))),99);
   end
 end
 for s=1:2
    nmed=median(noise(:,s),'omitnan'); smed=median(step(:,s),'omitnan');
    nscale=1.4826*median(abs(noise(:,s)-nmed),'omitnan')+eps;
    sscale=1.4826*median(abs(step(:,s)-smed),'omitnan')+eps;
    bad=bad | noise(:,s)>nmed+c.baselineNoiseZ*nscale | step(:,s)>smed+c.baselineJumpZ*sscale;
 end
 bad=bad | sum(isfinite(X),2)<size(X,2)*.90 | sum(isfinite(Y),2)<size(Y,2)*.90;
 % Inverted and extreme evoked responses are NOT technical-failure exclusions.
 keep=~bad;
 q=struct('artifactExcluded',bad,'nExcluded',nnz(bad),'nIncluded',nnz(keep), ...
    'baselineNoise',noise,'p99Step',step,'notes','Sign-blind technical QC; never exclude inverted NE/ACh or unusual CBV solely by amplitude');
end
function flags=ampExtreme(X,t,ridx,keep)
 amp=max(abs(X(:,ridx)),[],2,'omitnan');
 xx=amp(keep);med=median(xx,'omitnan');sc=1.4826*median(abs(xx-med),'omitnan');
 flags=false(size(keep));
 if isfinite(sc)&&sc>eps,flags=amp>med+3.5*sc;end
end
function A=lowpassTrials(A,fs,cut)
 if fs>2*cut
    [b,a]=butter(3,cut/(fs/2),'low');
    for k=1:size(A,1)
      v=A(k,:); finite=isfinite(v);
      if nnz(finite)<10,continue;end
      v(~finite)=interp1(find(finite),v(finite),find(~finite),'linear','extrap');
      A(k,:)=filtfilt(b,a,v);
    end
 end
end
function C=trialCurve(x,y,t,lags,epoch,minOverlap)
 C=nan(1,numel(lags));
 for j=1:numel(lags),C(j)=sampleCorr(x,y,t,lags(j),epoch,minOverlap);end
end
function r=sampleCorr(x,y,t,lag,epoch,minOverlap)
 r=NaN;if ~isfinite(lag),return;end
 dt=median(diff(t));
 src=find(t>=epoch(1)&t<=epoch(2)&(t+lag)>=epoch(1)&(t+lag)<=epoch(2));
 if numel(src)<ceil(minOverlap/dt),return;end
 shift=round(lag/dt);
 if abs(lag-shift*dt)<=.05*dt && min(src+shift)>=1 && max(src+shift)<=numel(y)
    a=x(src);b=y(src+shift);
 else
    a=x(src);b=interp1(t,y,t(src)+lag,'linear',NaN);
 end
 ok=isfinite(a)&isfinite(b);
 if nnz(ok)<15,return;end
 a=a(ok);b=b(ok);a=a-mean(a);b=b-mean(b);
 denom=sqrt(sum(a.^2)*sum(b.^2));
 if denom>eps,r=sum(a.*b)/denom;end
end
function [lag,status]=signedPeak(lags,r,maxLag,nm)
lag=NaN;status='no_qualifying_peak';
if strcmpi(nm,'NE')
    mask=(lags>=0 & lags<=maxLag & isfinite(r));sgn=-1;
else
    mask=(abs(lags)<=maxLag & isfinite(r));sgn=1;
end
ind=find(mask);if numel(ind)<3,return;end
z=movmean(sgn*r(ind),3,'omitnan');
peaks=[];
for i=2:numel(z)-1
    if z(i)>=0.15 && z(i)>=z(i-1) && z(i)>=z(i+1) && ...
       (z(i)>z(i-1)||z(i)>z(i+1)),peaks(end+1)=i;end %#ok<AGROW>
end
if isempty(peaks),return;end
[~,j]=min(abs(lags(ind(peaks))));lag=lags(ind(peaks(j)));
status='closest_to_zero';
end
function N=shuffleNull(X,Y,XR,YR,t,keep,good,fold,lagByTrial,c)
 rng(c.seed+size(X,1));n=c.nShuffle; realR=nan(numel(good),1);resR=realR;
 for k=1:numel(good)
   i=good(k);realR(k)=sampleCorr(X(i,:),Y(i,:),t,lagByTrial(i),c.responseEpoch,2);
   resR(k)=sampleCorr(XR(i,:),YR(i,:),t,lagByTrial(i),c.responseEpoch,2);
 end
 obs=mean(realR,'omitnan'); obsResid=mean(resR,'omitnan');
 null=zeros(n,1);nullResid=zeros(n,1);
 for rep=1:n
   vals=nan(numel(good),1);valsR=vals;
   for f=1:max(fold)
      ix=good(fold==f);if numel(ix)<2,continue;end
      perm=derangement(numel(ix));
      for k=1:numel(ix)
        i=ix(k);j=ix(perm(k));
        vals(good==i)=sampleCorr(X(i,:),Y(j,:),t,lagByTrial(i),c.responseEpoch,2);
        valsR(good==i)=sampleCorr(XR(i,:),YR(j,:),t,lagByTrial(i),c.responseEpoch,2);
      end
   end
   null(rep)=mean(vals,'omitnan');nullResid(rep)=mean(valsR,'omitnan');
 end
 % Build stimulus-residual xcorr null curves, preserving temporal pairing
 % within a trial but shuffling the event identity of CBV.
 curveLags=-c.lagMaxSec:.3:c.lagMaxSec;
 curveNull=nan(min(24,n),numel(curveLags));
 for rep=1:size(curveNull,1)
   tmp=nan(numel(good),numel(curveLags));
   for f=1:max(fold)
     ix=good(fold==f);if numel(ix)<2,continue;end
     perm=derangement(numel(ix));
     for j=1:numel(ix)
       tmp(good==ix(j),:)=trialCurve(XR(ix(j),:),YR(ix(perm(j)),:), ...
           t,curveLags,c.responseEpoch,2);
     end
   end
   curveNull(rep,:)=mean(tmp,1,'omitnan');
 end
 pRaw=NaN;pResidual=NaN;
 if isfinite(obs),pRaw=(1+sum(abs(null)>=abs(obs)))/(n+1);end
 if isfinite(obsResid),pResidual=(1+sum(abs(nullResid)>=abs(obsResid)))/(n+1);end
 N=struct('curveLags',curveLags,'nullResidualCurve',curveNull, ...
  'matchedR',obs,'matchedResidualR',obsResid,'nullR',null,'nullResidualR',nullResid, ...
  'pTwoSided',pRaw, ...
  'pResidualTwoSided',pResidual, ...
  'nShuffle',n,'note','Shuffles only within held-out CV folds; residual analysis subtracts stimulus mean');
end
function ix=derangement(n)
 if n<=1,ix=1:n;return;end
 ix=randperm(n);tries=0;
 while any(ix==1:n) && tries<20,ix=randperm(n);tries=tries+1;end
 if any(ix==1:n),ix=[2:n 1];end
end
function D=responseClasses(X,keep,t,bidx,~,nm,cfg)
% Shape-aware classifications; all labels are assigned from NM alone.
% 'All' is an aggregate display, not a fifth exclusive phenotype.
n=size(X,1);
labels=repmat({'QC excluded'},n,1);
classOrder={'Early negative','Weak/absent','Biphasic','Late positive'};
dt=median(diff(t)); fs=1/dt;
frame=max(5,2*floor(cfg.sgFrameSec*fs/2)+1);
order=min(cfg.sgOrder,frame-2);
feat=struct('firstPeakTime',nan(n,1),'troughTime',nan(n,1), ...
 'reboundTime',nan(n,1),'dipDurationSec',nan(n,1),'earlyNegative',false(n,1));
S=nan(size(X));
for i=find(keep(:))'
  x=X(i,:);good=isfinite(x);
  if nnz(good)<max(15,frame),labels{i}='Weak/absent';continue;end
  if ~all(good),x(~good)=interp1(t(good),x(good),t(~good),'linear','extrap');end
  xs=sgolayfilt(x,order,frame);S(i,:)=xs;
  b=X(i,bidx);b=b(isfinite(b));
  if numel(b)<5,labels{i}='Weak/absent';continue;end
  noise=1.4826*median(abs(b-median(b)));
  ampThreshold=max(cfg.classMinAmp,2*noise/sqrt(max(1,round(0.4*fs))));
  dipThreshold=max(cfg.classMinDip,noise);
  riseThreshold=max(cfg.classMinRise,noise);
  e=find(t>=0 & t<=1.2); l=find(t>=1.5 & t<=6);
  if isempty(e)||isempty(l),labels{i}='Weak/absent';continue;end
  earlySegment=xs(e);earlyNeg=(mean(earlySegment)<-ampThreshold && ...
      nnz(earlySegment<-ampThreshold)>=round(0.20*fs));
  feat.earlyNegative(i)=earlyNeg;
  % First local maximum after onset (not necessarily the global largest).
  first=[];
  for q=2:numel(e)-1
    if xs(e(q))>=xs(e(q-1)) && xs(e(q))>=xs(e(q+1)) && xs(e(q))>ampThreshold
      first=e(q);break;
    end
  end
  if isempty(first)
    [mx,j]=max(xs(e)); if mx>ampThreshold,first=e(j);end
  end
  biphasic=false;
  if strcmpi(nm,'NE') && ~isempty(first)
    % Restrict trough to after early peak; require a sustained low plateau
    % followed by a later rebound, not a single-sample wiggle.
    candidate=find(t>=t(first)+.12 & t<=min(3.3,t(end)-.5));
    if ~isempty(candidate)
      [trough,j]=min(xs(candidate));troughIdx=candidate(j);
      drop=xs(first)-trough;
      holdN=max(2,round(cfg.classMinDipDurSec*fs));
      nextIdx=troughIdx:min(numel(t),troughIdx+holdN-1);
      lowCut=trough+.40*max(drop,eps);
      stayedLow=(numel(nextIdx)==holdN && mean(xs(nextIdx)<=lowCut)>=.70);
      lateIdx=find(t>=max(1.5,t(troughIdx)+.20) & t<=6.5);
      if ~isempty(lateIdx)
        [rebound,j2]=max(xs(lateIdx));reboundIdx=lateIdx(j2);
        biphasic = drop>=dipThreshold && stayedLow && ...
             rebound-trough>=riseThreshold && ...
             t(reboundIdx)>t(troughIdx)+cfg.classMinDipDurSec;
        if biphasic
          feat.firstPeakTime(i)=t(first);
          feat.troughTime(i)=t(troughIdx);
          feat.reboundTime(i)=t(reboundIdx);
          feat.dipDurationSec(i)=cfg.classMinDipDurSec;
        end
      end
    end
  end
  if earlyNeg
    labels{i}='Early negative';
  elseif biphasic
    labels{i}='Biphasic';
  elseif max(xs(t>=0 & t<=6.5))>ampThreshold
    % Includes positive early-only responses to avoid a redundant fifth class.
    labels{i}='Late positive';
  else
    labels{i}='Weak/absent';
  end
end
D=struct('labels',{labels},'classList',{classOrder},'features',feat, ...
  'smoothedNM',S,'sgOrder',order,'sgFrameSec',cfg.sgFrameSec, ...
  'notes',['Savitzky-Golay morphology. Early negative takes priority; ', ...
  'NE biphasic requires first positive peak, sustained dip and rebound; ', ...
  'Late positive includes non-biphasic positive responses; ', ...
  'All is an aggregate only; categories are exploratory and NOT QC exclusions.']);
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

