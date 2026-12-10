function R = NEACH_ResponseFeatures(mode,S)
% One file for mouse-specific response features (all helpers local).
switch lower(char(mode))
 case 'nedynamics', R=NEACH_AnalyzeNEDynamics(S);
 case 'cbvphases', R=NEACH_AnalyzeCBVPhases(S);
 case 'pupilcoupling', R=NEACH_AnalyzePupilCoupling(S);
 otherwise, error('Unknown response feature module: %s',char(mode));
end
end

function R=NEACH_AnalyzeNEDynamics(S)
R=NEACH_AnalyzeComponents(S,'NEDynamics');
R.whiskIndependence=NEACH_AnalyzeNEWhiskIndependence(S,R);
end


function R=NEACH_AnalyzeCBVPhases(S)
R=NEACH_AnalyzeComponents(S,'CBVPhases');
end


function R=NEACH_AnalyzePupilCoupling(S)
R=NEACH_AnalyzeComponents(S,'PupilCoupling');
end


function R=NEACH_AnalyzeComponents(S,mode)
% All scientific modules share the same mouse-specific feature extractor.
% No second baseline correction; values are those already saved in events.
R=struct('meta',struct('mode',mode),'panels',struct());
keys=fieldnames(S);
for q=1:numel(keys)
 key=keys{q};node=S.(key);
 for hh=1:2
   if hh==1,mod='NE';cbv='CBV_RH';else,mod='ACh';cbv='CBV_LH';end
   if strcmpi(mode,'CBVPhases'), signals={cbv};
   elseif strcmpi(mode,'NEDynamics'),if hh>1,continue;end,signals={'NE','Whisking'};
   elseif strcmpi(mode,'WhiskCoupling'),signals={mod,'Whisking'};
   elseif strcmpi(mode,'PupilCoupling'),signals={mod,cbv,'Pupil','Whisking'};
   elseif strcmpi(mode,'CBVCoupling'),signals={mod,cbv};
   elseif strcmpi(mode,'VolitionalWhisk'),signals={mod,cbv,'Pupil','Whisking'};
   else,error('Unknown mode: %s',mode);
   end
   D=struct('signals',struct(),'coupling',struct(),'stimulus',key,'hemisphere',hh);
   for k=1:numel(signals)
       sn=signals{k};[x,t]=NEACH_get(node,sn);
       if isempty(x),continue;end
       F=NEACH_CharacterizeResponseComponents(x,t,sn);
       D.signals.(sn)=F;
   end
   if isempty(fieldnames(D.signals)),continue;end
   if hh==1,condition=NEACH_ConditionName(key,'RH');else,condition=NEACH_ConditionName(key,'LH');end
   D.condition=condition; D.signalLabel=mod;
   snames=fieldnames(D.signals);
   if ~strcmpi(mode,'CBVPhases')
     for a=1:numel(snames)
       A=D.signals.(snames{a});an=fieldnames(A.components);
       for b=a+1:numel(snames)
         % Keep only biologically relevant pairs; avoid redundant all-vs-all panels.
         if strcmpi(mode,'PupilCoupling') && ~any(strcmp({snames{a},snames{b}},'Pupil')),continue;end
         if strcmpi(mode,'VolitionalWhisk') && ~any(strcmp({snames{a},snames{b}},'Whisking')),continue;end
         B=D.signals.(snames{b});bn=fieldnames(B.components);
         % Original array rows correspond to the same extracted events.
         if A.nTrials~=B.nTrials,continue;end
         for ia=1:numel(an)
           ca=A.components.(an{ia});if ~ca.detected,continue;end
           for ib=1:numel(bn)
             cb=B.components.(bn{ib});if ~cb.detected,continue;end
             label=matlab.lang.makeValidName([snames{a} '_' an{ia} '_vs_' snames{b} '_' bn{ib}]);
             st=NEACH_stats(ca.amplitude,cb.amplitude);
             D.coupling.(label)=struct('x',ca.amplitude,'y',cb.amplitude,'stats',st, ...
               'xLabel',[snames{a} ' ' an{ia}],'yLabel',[snames{b} ' ' bn{ib}]);
           end
         end
       end
     end
   end
   pane=matlab.lang.makeValidName([condition '_' mod]);R.panels.(pane)=D;
 end
end
end


function O = NEACH_AnalyzeNEWhiskIndependence(S,R)
% Add an exploratory stimulus-locked NE-versus-whisking analysis.
% No raw/proc data, no additional baseline correction, no realignment.
% All inferences are per-animal; trial correlations descriptive.
O=struct();
keys=fieldnames(S);
for q=1:numel(keys)
    key=keys{q}; node=S.(key);
    [NE,W,t]=NEACH_pair(node,'NE','Whisking');
    if isempty(NE),continue;end
    [BW,tb]=NEACH_get(node,'binWhisk');
    useBin=~isempty(BW)&&isequal(size(BW),size(NE))&&numel(tb)==numel(t);
    dt=median(diff(t));fs=1/dt; n=size(NE,1);
    % The tracked whisker angle is not a true high-frequency whisking
    % envelope at 30 Hz. The binarized signal is preferred where available.
    if useBin
        activity=double(BW>0);
        method='Binarized whisking occupancy';
    else
        movement=abs([zeros(n,1),diff(W,1,2)])./dt;
        w=max(1,round(.20*fs));
        activity=movmean(movement,w,2,'omitnan');
        method='Abs derivative of tracked angle (30 Hz proxy)';
    end
    pre=t>=-1 & t<-.15;
    immediate=t>=0 & t<.35;
    post=t>=.35 & t<=min(6.5,t(end));
    if ~any(post)||~any(pre),continue;end
    activityPre=mean(activity(:,pre),2,'omitnan');
    activityPost=mean(activity(:,post),2,'omitnan');
    activityImmediate=mean(activity(:,immediate),2,'omitnan');
    activityChange=activityPost-activityPre;
    % Relative, within-animal classes with a genuinely thresholded quiet
    % subset only for binarized whisking; otherwise call these low/high.
    ok=isfinite(activityChange);
    edges=prctile(activityChange(ok),[33.333 66.667]);
    low=ok & activityChange<=edges(1);
    high=ok & activityChange>=edges(2);
    if useBin
        quiet=ok & all(activity(:,post)==0,2);
        quietLabel='No detected whisking';
    else
        quiet=false(n,1);
        quietLabel='Not asserted from angle proxy';
    end
    % Mouse-specific components are already detected by the NEDynamics
    % extractor. Never force component presence.
    F=[];
    pnames=fieldnames(R.panels);
    for h=1:numel(pnames)
        d=R.panels.(pnames{h});
        if strcmp(d.stimulus,key) && isfield(d.signals,'NE')
            F=d.signals.NE;break;
        end
    end
    if isempty(F),continue;end
    comp=struct();cs=fieldnames(F.components);
    for j=1:numel(cs)
        c=F.components.(cs{j});
        if ~c.detected,continue;end
        if numel(c.amplitude)~=n,continue;end
        sc=NEACH_stats(c.amplitude,activityChange);
        ll=c.amplitude(low);hh=c.amplitude(high);
        ll=ll(isfinite(ll));hh=hh(isfinite(hh));
        comp.(cs{j})=struct('amplitude',c.amplitude(:), ...
            'area',c.magnitudeAUC(:),'rho',sc.r,'pDescriptive',sc.p, ...
            'nPairs',sc.n,'lowMedian',median(ll,'omitnan'), ...
            'highMedian',median(hh,'omitnan'), ...
            'highMinusLow',median(hh,'omitnan')-median(ll,'omitnan'));
    end
    % Whisk leads NE at POSITIVE lag. Trial-demeaned residuals remove the
    % mouse's average evoked trajectory, not trial-to-trial covariates.
    win=t>=0 & t<=min(7,t(end));
    X=NE(:,win);Y=activity(:,win);
    X=X-mean(X,1,'omitnan');Y=Y-mean(Y,1,'omitnan');
    maxLag=round(min(2,range(t(win))/2)*fs);
    lags=(-maxLag:maxLag)/fs;
    corrs=nan(n,numel(lags));
    for a=1:n
        x=X(a,:);y=Y(a,:);
        for k=1:numel(lags)
            d=round(lags(k)*fs);
            if d>=0
                xx=x(1+d:end);yy=y(1:end-d);
            else
                dd=-d;xx=x(1:end-dd);yy=y(1+dd:end);
            end
            mask=isfinite(xx)&isfinite(yy);
            if nnz(mask)>=15 && std(xx(mask))>eps && std(yy(mask))>eps
                corrs(a,k)=corr(xx(mask)',yy(mask)','Type','Pearson');
            end
        end
    end
    record=struct('condition',NEACH_ConditionName(key,'RH'),'source',key, ...
        'nTrials',n,'time',t,'NE',NE,'Whisking',W,'activity',activity, ...
        'activityMethod',method,'useBinWhisk',useBin, ...
        'preMovement',activityPre,'immediateMovement',activityImmediate, ...
        'postMovement',activityPost,'movementChange',activityChange, ...
        'low',low,'high',high,'quiet',quiet,'quietLabel',quietLabel, ...
        'lowN',nnz(low),'highN',nnz(high),'quietN',nnz(quiet), ...
        'thresholds',edges,'components',comp,'lagSec',lags, ...
        'residualLagCorrelations',corrs,'meanResidualLagCorr',mean(corrs,1,'omitnan'));
    O.(matlab.lang.makeValidName(record.condition))=record;
end
end


function F = NEACH_CharacterizeResponseComponents(X,t,signal,opts)
% Mouse- and condition-specific templates. No mandatory component: missing
% responses have NaN features, NOT invented minima. Trials x time.
% Feature discovery uses the across-trial median. Inference from features
% selected on these trials is exploratory; confirm with held-out events.
if nargin<4,opts=struct();end
if strcmpi(signal,'NE')
 F=NEACH_CharacterizeNE(X,t,opts);
 return;
end
if contains(upper(signal),'CBV')
 F=NEACH_CharacterizeCBV(X,t,opts);
 F.signal=signal;
 return;
end
if ~isfield(opts,'maxTime'),opts.maxTime=7;end
if ~isfield(opts,'minTime'),opts.minTime=-0.6;end
if ~isfield(opts,'smoothSec'),opts.smoothSec=0.20;end
if ~isfield(opts,'minProminenceSD'),opts.minProminenceSD=1;end
F=struct('signal',signal,'time',t,'raw',X,'template',[], ...
    'components',struct(),'nTrials',size(X,1),'notes','Exploratory, mouse-specific templates');
if isempty(X)||isempty(t)||size(X,2)~=numel(t),return;end
fs=1/median(diff(t)); win=max(1,round(opts.smoothSec*fs));
y=median(X,1,'omitnan');
if win>1,y=movmedian(y,win,'omitnan');end
F.template=y;
base=(t>=-5 & t<-1);if nnz(base)<5,base=t<min(-0.6,t(1)+2);end
noise=std(y(base),0,'omitnan'); if ~isfinite(noise)||noise==0
 noise=std(y(t<0),0,'omitnan');end
if ~isfinite(noise)||noise<=0,noise=eps;end
s=upper(signal);
if contains(s,'CBV')
 specs={'InitialDip',-1,[-0.6 1]; 'Hyperemia',1,[0 4]; 'Undershoot',-1,[2 7]};
elseif strcmp(s,'NE')
 specs={'EarlyRise',1,[0 2];'InterveningTrough',-1,[0.5 4];'LateRise',1,[1.5 7]};
elseif strcmp(s,'ACH')
 specs={'PrimaryResponse',1,[0 5]};
elseif strcmp(s,'PUPIL')
 specs={'Dilation',1,[0 7];'Constriction',-1,[0 7]};
else
 specs={'Response',1,[0 7]};
end
% First determine ordered component extrema from the mouse template.
prevPeak=-Inf; peakTimes=nan(size(specs,1),1); peaks=nan(size(specs,1),1);
for j=1:size(specs,1)
 name=specs{j,1};sgn=specs{j,2}; range=specs{j,3};
 mask=t>=max(opts.minTime,range(1)) & t<=min(opts.maxTime,range(2));
 if j>1 && (contains(s,'CBV')||strcmp(s,'NE'))
   mask=mask & t>prevPeak;
 end
 ind=find(mask);
 if isempty(ind),continue;end
 [best,kk]=max(sgn*y(ind));ix=ind(kk);
 % For a real component demand amplitude beyond a noise-related threshold
 if best < opts.minProminenceSD*noise,continue;end
 peakTimes(j)=t(ix);peaks(j)=y(ix);prevPeak=t(ix);
end
% Refine component bounds from half-amplitude crossing, clipped to next
% component, avoiding a fixed across-animal integration interval.
for j=1:size(specs,1)
 name=specs{j,1};sgn=specs{j,2};
 D=struct('detected',false,'peakTime',NaN,'peakAmplitude',NaN, ...
   'bounds',[NaN NaN],'signedAUC',nan(size(X,1),1), ...
   'magnitudeAUC',nan(size(X,1),1), 'amplitude',nan(size(X,1),1), ...
   'latency',nan(size(X,1),1), 'fitR2',nan(size(X,1),1), ...
   'template',zeros(size(t)),'nTrials',size(X,1));
 if ~isfinite(peakTimes(j)),F.components.(name)=D;continue;end
 pk=peakTimes(j);ii=find(t>=pk,1); if isempty(ii),continue;end
 height=sgn*y(ii);threshold=0.4*height;
 left=ii;while left>1 && t(left-1)>=opts.minTime && sgn*y(left-1)>=threshold,left=left-1;end
 right=ii;while right<numel(t) && t(right+1)<=opts.maxTime && sgn*y(right+1)>=threshold,right=right+1;end
 if j>1 && isfinite(peakTimes(j-1))
    left=max(left,find(t>=mean([pk peakTimes(j-1)]),1));
 end
 if j<size(specs,1) && isfinite(peakTimes(j+1))
    right=min(right,find(t<=mean([pk peakTimes(j+1)]),1,'last'));
 end
 if isempty(left)||isempty(right)||right<=left,F.components.(name)=D;continue;end
 ids=left:right; bounds=[t(left) t(right)];
 basis=zeros(size(y));basis(ids)=y(ids);basis(ids)=sgn*max(sgn*basis(ids),0);
 if sum(basis.^2)>0
   for tr=1:size(X,1)
     v=X(tr,:);vv=v(ids);good=isfinite(vv);if nnz(good)<3,continue;end
     ti=t(ids);b=basis(ids);b=b(good);vv=vv(good);ti=ti(good);
     % Simple non-negative amplitude scaling of the mouse template
     amp=max(0,sum(vv(:).*b(:))/max(sum(b(:).^2),eps));
     D.amplitude(tr)=amp;
     D.signedAUC(tr)=trapz(ti,vv);
     D.magnitudeAUC(tr)=trapz(ti,max(sgn*vv,0));
     [~,mx]=max(sgn*vv);D.latency(tr)=ti(mx);
     denom=sum((vv-mean(vv)).^2);
     if denom>0,D.fitR2(tr)=1-sum((vv-amp*b).^2)/denom;end
   end
 end
 D.detected=true;D.peakTime=pk;D.peakAmplitude=peaks(j);
 D.bounds=bounds;D.template=basis;F.components.(name)=D;
end
end


function F = NEACH_CharacterizeNE(X,t,opts)
% Mouse-specific NE early peak / RELATIVE trough / late peak.
% Trials x time; no second baseline correction. All component intervals
% are disjoint. A component is absent unless the mouse-median supports it.
% Exploratory template discovery; confirm inferential claims held-out.
if nargin<3, opts=struct(); end
if ~isfield(opts,'smoothSec'), opts.smoothSec=0.22; end
if ~isfield(opts,'minProminenceSD'),opts.minProminenceSD=1.5;end
F=struct('signal','NE','time',t,'raw',X,'template',[], ...
 'components',struct(),'nTrials',size(X,1), ...
 'notes','Mouse-specific NE local extrema; no overlapping component bounds');
if isempty(X)||isempty(t)||size(X,2)~=numel(t),return;end
t=double(t(:)');fs=1/median(diff(t));
y=median(X,1,'omitnan');
w=max(3,round(opts.smoothSec*fs));if mod(w,2)==0,w=w+1;end
y=movmean(y,w,'omitnan');F.template=y;
pre=t>=max(-5,t(1)) & t<=-0.5;
if nnz(pre)<4,pre=t<0;end
% Noise threshold uses variability of trial-median estimate; applies a
% noise-related floor to local PEAK PROMINENCE, not zero-crossing.
if nnz(pre)>=4
 sigma=1.4826*median(abs(y(pre)-median(y(pre),'omitnan')),'omitnan');
else
 sigma=NaN;
end
if ~isfinite(sigma)||sigma<eps,sigma=0.03*max((max(y)-min(y)),eps);end
threshold=max(opts.minProminenceSD*sigma,0.04*max((max(y)-min(y)),eps));
% Analysis support excludes late unrelated events. Broad constraints below
% prevent relabelling the delayed peak as the first stimulus response.
search=t>=0 & t<=6.5;
idx=find(search);
if numel(idx)<8
 F.components.EarlyRise=blank(X,t);
 F.components.InterveningTrough=blank(X,t);
 F.components.LateRise=blank(X,t);return;
end
% Robust local maxima: ignore shallow wiggles and closely spaced peaks.
yp=y(idx);
[pv,loc]=NEACH_localPeaks(yp,threshold,max(2,round(0.65*fs)));
ix=idx(loc);
% A late broad peak can have a maximum on a plateau; preserve its location.
lateCandidates=ix(t(ix)>=1.5 & t(ix)<=6.5 & y(ix)>threshold);
if isempty(lateCandidates)
 inds=find(t>=1.5 & t<=6.5);
 [z,k]=max(y(inds));
 if ~isempty(z) && z>2*threshold,lateCandidates=inds(k);end
end
late=[];
if ~isempty(lateCandidates)
 [~,k]=max(y(lateCandidates));late=lateCandidates(k);
end
% Early peak must be a distinct local maximum followed by a RELATIVE drop
% before the late peak. It does NOT need a negative-valued trough.
early=[]; trough=[];
if ~isempty(late)
 earlyCandidates=ix(t(ix)>=0 & t(ix)<=min(1.65,t(late)-0.7));
 for k=1:numel(earlyCandidates)
    a=earlyCandidates(k);
    mid=find(t>=t(a)+0.20 & t<=t(late)-0.20);
    if isempty(mid),continue;end
    [~,q]=min(y(mid));v=mid(q);
    drop=y(a)-y(v);
    if y(a)>threshold && drop>=threshold && ...
       y(late)-y(v)>=threshold && t(v)-t(a)>=0.15
       early=a;trough=v;break
    end
 end
end
% If no separable early component, only report LateRise; do not fabricate
% two correlated predictors from the same delayed increase.
if isempty(early)
 F.components.EarlyRise=blank(X,t);
 F.components.InterveningTrough=blank(X,t);
else
 % Early response: onset to trough; late response starts AFTER trough.
 trLeft=(t(early)+t(trough))/2;
 trRight=(t(trough)+t(late))/2;
 F.components.EarlyRise=build(X,t,y,early,1,0,trLeft);
 % Trough depth is relative to straight-line bridge connecting both peaks.
 F.components.InterveningTrough=troughFeature(X,t,y,early,trough,late,trLeft,trRight);
end
if isempty(late)
 F.components.LateRise=blank(X,t);
else
 if isempty(trough)
    left=0;
 else
    left=(t(trough)+t(late))/2+1/fs;
 end
 F.components.LateRise=build(X,t,y,late,1,left,7);
end
end

function D=blank(X,t)
n=size(X,1);
D=struct('detected',false,'peakTime',NaN,'peakAmplitude',NaN, ...
 'bounds',[NaN NaN],'signedAUC',nan(n,1),'magnitudeAUC',nan(n,1), ...
 'amplitude',nan(n,1),'latency',nan(n,1),'fitR2',nan(n,1), ...
 'template',zeros(size(t)),'nTrials',n);
end

function D=build(X,t,y,peak,sgn,tmin,tmax)
D=blank(X,t);
mask=t>=tmin & t<=tmax;
ids=find(mask);
if numel(ids)<3 || ~ismember(peak,ids),return;end
% Component spans connected above a modest fraction of its peak; limit
% within biologically ordered interval to avoid overlapping NE phases.
height=max(sgn*y(peak),eps);
cut=0.25*height;
l=peak;r=peak;
while l>ids(1) && sgn*y(l-1)>=cut,l=l-1;end
while r<ids(end) && sgn*y(r+1)>=cut,r=r+1;end
if r-l<2
 l=max(ids(1),peak-2);r=min(ids(end),peak+2);
end
ix=l:r;basis=sgn*max(sgn*y(ix),0);
if sum(basis.^2)<=eps,return;end
for j=1:size(X,1)
 v=X(j,ix);good=isfinite(v)&isfinite(basis);
 if nnz(good)<3,continue;end
 vv=v(good);bb=basis(good);tt=t(ix);tt=tt(good);
 D.amplitude(j)=max(0,sum(vv.*bb)/sum(bb.^2));
 D.signedAUC(j)=trapz(tt,vv);
 D.magnitudeAUC(j)=trapz(tt,max(sgn*vv,0));
 [~,ii]=max(sgn*vv);D.latency(j)=tt(ii);
 den=sum((vv-mean(vv)).^2);
 if den>eps,D.fitR2(j)=1-sum((vv-D.amplitude(j)*bb).^2)/den;end
end
D.detected=true;D.peakTime=t(peak);D.peakAmplitude=y(peak);
D.bounds=[t(l),t(r)];D.template=zeros(size(t));D.template(ix)=basis;
end

function D=troughFeature(X,t,y,e,v,l,zoneLeft,zoneRight)
D=blank(X,t);
if isempty(e)||isempty(v)||isempty(l),return;end
% Relative depth calculated against peak-to-peak straight-line bridge.
span=e:l;
if numel(span)<5,return;end
bridge=interp1([t(e) t(l)],[y(e) y(l)],t(span),'linear');
ref=bridge-y(span);[depth,q]=max(ref);
idx=span(q);
if depth<=0,return;end
% Quantify local downward deflection relative to each trial's own bridge.
% IMPORTANT: this is NOT the negative NE signal amplitude vs zero.
ids=find(t>zoneLeft & t<zoneRight);
for j=1:size(X,1)
 z=X(j,:);if ~all(isfinite(z([e l]))),continue;end
 trbridge=interp1([t(e) t(l)],z([e l]),t(ids),'linear');
 d=trbridge-z(ids);
 g=isfinite(d);if nnz(g)<3,continue;end
 dg=d(g);tg=t(ids);tg=tg(g);
 [mx,q]=max(dg);
 D.amplitude(j)=max(0,mx/max(depth,eps));
 D.magnitudeAUC(j)=trapz(tg,max(dg,0));
 D.signedAUC(j)=trapz(tg,dg);
 D.latency(j)=tg(q);
end
D.detected=true;D.peakTime=t(idx);D.peakAmplitude=y(idx);
D.bounds=[t(ids(1)) t(ids(end))];D.template=zeros(size(t));
D.template(ids)=max(interp1([t(e) t(l)],[y(e) y(l)],t(ids),'linear')-y(ids),0);
end

function [pk,loc] = NEACH_localPeaks(y,minProm,minDist)
% Toolbox-independent peak finder. Avoid Chronux/findpeaks name collisions.
% Peak prominence is approximated from valleys between each local maximum
% and the nearest higher peak (or signal boundary).
y=double(y(:)');
N=numel(y); pk=[]; loc=[];
if N<3,return;end
% Find local maxima including smooth plateaus; skip non-finite neighborhoods.
candidates=[];
i=2;
while i<N
    if ~isfinite(y(i))
        i=i+1;continue
    end
    j=i;
    while j<N && isfinite(y(j+1)) && y(j+1)==y(i)
        j=j+1;
    end
    if i>1 && j<N && isfinite(y(i-1)) && isfinite(y(j+1)) && ...
            y(i)>y(i-1) && y(j)>y(j+1)
        candidates(end+1)=floor((i+j)/2); %#ok<AGROW>
    end
    i=j+1;
end
if isempty(candidates),return;end
prom=zeros(size(candidates));
for k=1:numel(candidates)
    c=candidates(k); h=y(c);
    left=c;
    while left>1 && isfinite(y(left-1)) && y(left-1)<=h
        left=left-1;
    end
    right=c;
    while right<N && isfinite(y(right+1)) && y(right+1)<=h
        right=right+1;
    end
    leftMin=min(y(left:c),[],'omitnan');
    rightMin=min(y(c:right),[],'omitnan');
    prom(k)=h-max(leftMin,rightMin);
end
candidates=candidates(prom>=minProm);
if isempty(candidates),return;end
% Greedy nonmaximum suppression, selecting stronger peaks first.
[~,order]=sort(y(candidates),'descend');
selected=[];
for k=1:numel(order)
    c=candidates(order(k));
    if isempty(selected) || all(abs(selected-c)>=minDist)
        selected(end+1)=c; %#ok<AGROW>
    end
end
loc=sort(selected);
pk=y(loc);
end


function F = NEACH_CharacterizeCBV(X,t,opts)
% Mouse-specific descriptive CBV components. X: trials x aligned samples.
% No re-normalization of stored signals, no significance claims, no
% compulsory dip or undershoot. Broad search GUARDS are not AUC windows.
% Component edges follow contiguous, baseline-referenced response lobes.
if nargin<3||isempty(opts),opts=struct();end
opts=cbvDefaults(opts,'smoothSec',0.18,'maxTime',7,'onsetGuard',[-0.75 1.0], ...
 'hyperemiaGuard',[0 4.0],'minDurationSec',0.10,'minTemplateSNR',1.0, ...
 'minTrialAgreement',0.50,'lobeFraction',0.25,'reference',[-3 -1]);
t=double(t(:)'); X=double(X); n=size(X,1);
F=struct('signal','CBV','time',t,'raw',X,'template',[], ...
 'components',struct(),'nTrials',n,'parameters',opts, ...
 'notes','Descriptive mouse-specific lobe detection; absence is allowed. No statistical significance test.');
names={'InitialDip','Hyperemia','Undershoot'};
for j=1:3,F.components.(names{j})=emptyComponent(n);end
if isempty(X)||size(X,2)~=numel(t)||numel(t)<12,return;end
fs=1/median(diff(t));
base=t>=opts.reference(1)&t<=opts.reference(2);
if nnz(base)<8,base=t<min(-0.8,max(t));end
if nnz(base)<5,warning('CBV:NoBaseline','Insufficient prestimulus samples');return;end
% Stored normalization is retained; this separate reference is used only
% to distinguish within-trial excursions from trial-to-trial offsets.
trialRef=median(X(:,base),2,'omitnan');
B=X-trialRef;
y=median(B,1,'omitnan');
w=max(3,round(opts.smoothSec*fs));
y=movmean(y,w,'omitnan');
F.template=median(X,1,'omitnan'); % Display original units (not reference shifted)
F.detectionTemplate=y;
noise=median(std(B(:,base),0,2,'omitnan'),'omitnan');
if ~isfinite(noise)||noise<=0,noise=std(y(base),0,'omitnan');end
if ~isfinite(noise)||noise<=0,noise=eps;end
% Use extrema only to find ordering. The bounds are data-driven lobes.
% Hyperemia: largest positive extremum before ~4 s.
hi=find(t>=opts.hyperemiaGuard(1)&t<=min(opts.hyperemiaGuard(2),opts.maxTime));
if isempty(hi),return;end
[~,kk]=max(y(hi));hpk=hi(kk);
hyper=makeLobe(1,hpk,hi,B,X,t,y,noise,opts);
if hyper.detected
 F.components.Hyperemia=hyper;
end
% A candidate dip must be near onset and BEFORE the hyperemia peak.
di=find(t>=opts.onsetGuard(1)&t<=min(opts.onsetGuard(2),t(hpk)-1/fs));
if ~isempty(di)
 [~,kk]=min(y(di));pk=di(kk);
 dip=makeLobe(-1,pk,di,B,X,t,y,noise,opts);
 if dip.detected && (isempty(hyper.bounds)||~hyper.detected||dip.bounds(2)<hyper.peakTime)
    F.components.InitialDip=dip;
 end
end
% Undershoot: negative lobe AFTER the hyperemic peak, bounded by 7 s.
% Never search ahead for a dip when hyperemia itself is undetected.
if hyper.detected
 ui=find(t>hyper.peakTime+max(0.15,1/fs)&t<=opts.maxTime);
 if ~isempty(ui)
   [~,kk]=min(y(ui));pk=ui(kk);
   under=makeLobe(-1,pk,ui,B,X,t,y,noise,opts);
   if under.detected && under.peakTime>hyper.peakTime
     F.components.Undershoot=under;
   end
 end
end
end

function C=makeLobe(signum,pk,search,B,X,t,y,noise,o)
n=size(X,1);C=emptyComponent(n);
a=signum*y(pk); if ~isfinite(a)||a<o.minTemplateSNR*noise/sqrt(n),return;end
edge=max(o.lobeFraction*a,0.15*noise/sqrt(n));
left=pk;right=pk;
minI=search(1);maxI=search(end);
while left>minI && signum*y(left-1)>edge,left=left-1;end
while right<maxI && signum*y(right+1)>edge,right=right+1;end
ids=left:right;
if numel(ids)<max(3,ceil(o.minDurationSec/median(diff(t)))),return;end
% Require mouse-level sign agreement over the candidate region; this
% guards against a feature created by only a few extreme trials.
trialMean=mean(B(:,ids),2,'omitnan');valid=isfinite(trialMean);
if nnz(valid)<5,return;end
agreement=mean(signum*trialMean(valid)>0);
if agreement<o.minTrialAgreement,return;end
C.detected=true;C.peakTime=t(pk);
C.peakAmplitude=median(X(:,pk),'omitnan');
C.bounds=[t(left) t(right)];
C.template=zeros(1,numel(t)); C.template(ids)=signum*max(signum*y(ids),0);
C.trialAgreement=agreement;
C.nSupportingTrials=nnz(signum*trialMean(valid)>0);
C.durationSec=t(right)-t(left)+median(diff(t));
for tr=1:n
 v=B(tr,ids);ok=isfinite(v);if nnz(ok)<3,continue;end
 tt=t(ids);tt=tt(ok);v=v(ok);
 C.signedAUC(tr)=trapz(tt,v);
 C.magnitudeAUC(tr)=trapz(tt,max(signum*v,0));
 [mx,q]=max(signum*v);
 C.peakExcursion(tr)=mx;
 C.latency(tr)=tt(q);
 C.amplitude(tr)=C.magnitudeAUC(tr);
 C.present(tr)=signum*mean(v)>0;
end
end

function C=emptyComponent(n)
C=struct('detected',false,'peakTime',NaN,'peakAmplitude',NaN, ...
 'bounds',[NaN NaN],'amplitude',nan(n,1),'latency',nan(n,1), ...
 'signedAUC',nan(n,1),'magnitudeAUC',nan(n,1),'fitR2',nan(n,1), ...
 'template',[],'nTrials',n,'present',false(n,1), ...
 'peakExcursion',nan(n,1),'trialAgreement',NaN, ...
 'nSupportingTrials',0,'durationSec',NaN);
end
function o=cbvDefaults(o,varargin)
for k=1:2:numel(varargin)
 if ~isfield(o,varargin{k})||isempty(o.(varargin{k})),o.(varargin{k})=varargin{k+1};end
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


function S=NEACH_stats(x,y)
S=struct('r',NaN,'p',NaN,'n',0);
if nargin<2 || isempty(y),return;end
x=x(:);y=y(:);ok=isfinite(x)&isfinite(y);
x=x(ok);y=y(ok);S.n=numel(x);
if S.n>=5&&numel(unique(x))>=3&&numel(unique(y))>=3
    [S.r,S.p]=corr(x,y,'Type','Spearman');
end
end


function F=NEACH_features(X,t,window,mode)
F=[];if isempty(X)||isempty(t),return;end
sel=t>=window(1)&t<=window(2);if nnz(sel)<2,return;end
switch lower(mode)
    case 'mean',F=mean(X(:,sel),2,'omitnan');
    case 'min',F=min(X(:,sel),[],2,'omitnan');
    case 'max',F=max(X(:,sel),[],2,'omitnan');
    case 'auc',Z=X(:,sel);Z(~isfinite(Z))=0;F=trapz(t(sel),Z,2);
    otherwise,error('Unknown feature');
end
end

