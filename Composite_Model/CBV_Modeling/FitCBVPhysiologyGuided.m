function R = FitCBVPhysiologyGuided(referenceMat, outputFolder, opt)
% PHYSIOLOGY-GUIDED sequential CBV refit, independent of the source exports.
% Uses the EXACT saved filtered inputs and training mask of the validated fit.
% Zero-delay 15-second gamma model, no intercept, all 15 subsets, same order.
% Optimize signed area A, gamma MODE (peak lag) and gamma SD (width), with
% explicit timing bounds and a weak soft prior to discourage edge solutions.
% IMPORTANT: these timing ranges are working modeling assumptions, NOT
% experimentally validated neurovascular latency ranges. Review the kernels.
%
% Input: referenceMat = path to validated CombinedCBVResults.mat.
% Output: NEW folder; NEVER overwrites validated reference parameters.
if nargin<3 || isempty(opt),opt=struct();end
if ~isfield(opt,'starts'),opt.starts=4;end
if ~isfield(opt,'priorFraction'),opt.priorFraction=0.025;end
if ~isfield(opt,'maxPeakToWidth'),opt.maxPeakToWidth=6;end
if ~isfield(opt,'showProgress'),opt.showProgress=true;end
if ~isfield(opt,'peakBounds'),opt.peakBounds=[0.15 8.0];end
if ~isfield(opt,'widthBounds'),opt.widthBounds=[0.35 3.5];end
assert(opt.starts>=1 && opt.starts==floor(opt.starts));
assert(opt.priorFraction>=0 && isfinite(opt.priorFraction));
assert(opt.peakBounds(1)>0 && opt.peakBounds(2)>opt.peakBounds(1));
assert(opt.widthBounds(1)>0 && opt.widthBounds(2)>opt.widthBounds(1));
assert(isfile(referenceMat),'Reference MAT missing: %s',referenceMat);
S=load(referenceMat,'Results');ref=S.Results;
assert(ref.zeroDelay && strcmpi(ref.cfg.fitMode,'sequential') && ...
    strcmpi(ref.cfg.sequentialMethod,'residual') && ref.cfg.kernelLengthSec==15, ...
    'Reference must be the validated 15-s zero-delay sequential residual fit.');
assert(all(ref.training.time(ref.trainMask)>=-5-1e-9) && ...
       all(ref.training.time(ref.trainMask)<=15+1e-9),'Unexpected training mask');
assert(~strcmp(char(outputFolder),fileparts(referenceMat)), ...
    'Output folder cannot equal the reference result folder.');
if ~isfolder(outputFolder),mkdir(outputFolder);end
rng(17,'twister');
names={'NE','ACh','CaMKIIa','Pupil'};
ampLimits=[-.020 0;0 .010;0 .020;-.050 0];
train=ref.training;mask=ref.trainMask;fs=ref.cfg.fs;kernelLength=ref.cfg.kernelLengthSec;
assert(fs==30 && nnz(mask)==601,'Unexpected cached sample grid: inspect the reference model.');
% Contra is stored separately in ref.training.  ref.transfers contains
% only the eight OTHER conditions, not all nine conditions.
assert(numel(ref.models)==15, ...
    'Expected 15 subset models, found %d.',numel(ref.models));
expectedTransfers={'Ipsi','Auditory','Whisk_2_to_5','Movement_gt10', ...
    'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
actualTransfers={ref.transfers.name};
assert(numel(actualTransfers)==numel(expectedTransfers) && ...
    numel(unique(actualTransfers))==numel(expectedTransfers) && ...
    all(ismember(expectedTransfers,actualTransfers)), ...
    'Expected Contra training plus eight named transfers; found %d transfers: %s', ...
    numel(actualTransfers),strjoin(actualTransfers,', '));
fprintf('Verified 15 models, 1 Contra training condition, and %d transfers.\n', ...
    numel(ref.transfers));
R=ref; R.cfg.fitMode='sequential';R.cfg.sequentialMethod='residual';
R.cfg.physiologyGuided=true;
R.cfg.physiologyWorkingBounds=struct('peakSec',opt.peakBounds,'widthSDsec',opt.widthBounds, ...
    'maxPeakToSD',opt.maxPeakToWidth,'priorFraction',opt.priorFraction, ...
    'note','Modeling assumptions; not established physiological latency bounds.');
R.cfg.outputDir=outputFolder; R.cfg.nStarts=opt.starts;
R.assumptions=[ref.assumptions ' Refit uses explicit gamma peak/width bounds and a soft regularizer.'];
R.inference=[ref.inference ' New timing limits are hypotheses requiring independent validation.'];
rowData={}; comparison={};
for code=1:15
    old=ref.models(code); keys=old.keys; priority=[3 1 2 4];
    priority=priority(ismember(priority,keys));
    residual=train.CBV(:);
    found=zeros(1,4*numel(keys)+1);exitflags=[];
    for sj=1:numel(priority)
        k=priority(sj); location=find(keys==k,1);
        oldP=old.parameters(4*(location-1)+(1:4));
        initial=toPeakWidth(oldP);
        initial(2)=min(max(initial(2),opt.peakBounds(1)),opt.peakBounds(2));
        initial(3)=min(max(initial(3),opt.widthBounds(1)),opt.widthBounds(2));
        if initial(2)/initial(3)>opt.maxPeakToWidth
            initial(2)=opt.maxPeakToWidth*initial(3);
        end
        lb=[ampLimits(k,1) opt.peakBounds(1) opt.widthBounds(1)];
        ub=[ampLimits(k,2) opt.peakBounds(2) opt.widthBounds(2)];
        assert(all(initial>=lb-1e-12) && all(initial<=ub+1e-12));
        y=residual(mask); referenceEnergy=max(sum(y.^2),eps);
        % Soft penalty is in units of this stage's target energy, so it
        % remains interpretable across stages and amplitude scales.
        objective=@(u) objectiveStage(u,train.(names{k})(:),y,mask,fs,kernelLength, ...
            referenceEnergy,opt);
        nonlin=@(u) deal(u(2)-opt.maxPeakToWidth*u(3),[]);
        fopts=optimoptions('fmincon','Algorithm','sqp','Display','off', ...
            'MaxIterations',2500,'MaxFunctionEvaluations',50000, ...
            'ConstraintTolerance',1e-8,'OptimalityTolerance',1e-9);
        bestLoss=inf; bestU=[];bestFlag=NaN;
        for st=1:opt.starts
            if st==1
                u0=initial;
            else
                u0=lb+(ub-lb).*rand(1,3);
                u0(2)=min(u0(2),opt.maxPeakToWidth*u0(3));
                if u0(2)<lb(2),u0(3)=max(u0(3),lb(2)/opt.maxPeakToWidth);u0(2)=lb(2);end
            end
            [u,f,flag]=fmincon(objective,u0,[],[],[],[],lb,ub,nonlin,fopts);
            if isfinite(f) && f<bestLoss
                bestLoss=f;bestU=u;bestFlag=flag;
            end
        end
        assert(~isempty(bestU),'Optimization failed: %s / %s',old.name,names{k});
        p=fromPeakWidth(bestU);
        predicted=component(train.(names{k})(:),p,fs,kernelLength);
        residual=residual-predicted;
        found(4*(location-1)+(1:4))=p;
        exitflags(end+1)=bestFlag; %#ok<AGROW>
        kShape=p(2);kScale=p(3);ratio=bestU(2)/bestU(3);
        % Boundary flags are intentionally not suppressed or hidden.
        near=@(v,b) abs(v-b)<=1e-3*max(1,abs(b));
        peakHit=near(bestU(2),opt.peakBounds(1)) || near(bestU(2),opt.peakBounds(2));
        widthHit=near(bestU(3),opt.widthBounds(1)) || near(bestU(3),opt.widthBounds(2));
        ratioHit=abs(ratio-opt.maxPeakToWidth)<1e-3;
        ampHit=abs(bestU(1)-lb(1))<1e-4*max(ub(1)-lb(1),eps) || ...
               abs(bestU(1)-ub(1))<1e-4*max(ub(1)-lb(1),eps);
        rowData(end+1,:)={old.name,names{k},bestU(1),kShape,kScale,bestU(2),bestU(3), ...
            ratio,peakHit,widthHit,ratioHit,ampHit,bestFlag}; %#ok<AGROW>
    end
    [prediction,parts,kernels]=predictAll(train,found,keys,names,fs,kernelLength);
    R.models(code).parameters=found;
    R.models(code).trainPrediction=prediction;
    R.models(code).trainParts=parts;
    R.models(code).kernels=kernels;
    R.models(code).trainMetrics=metrics(train.CBV(mask),prediction(mask),3*numel(keys));
    R.models(code).exitflag=min(exitflags);
    R.models(code).status='FITTED';
    comparison(end+1,:)={old.name,old.trainMetrics.R2,R.models(code).trainMetrics.R2, ...
        old.trainMetrics.r,R.models(code).trainMetrics.r}; %#ok<AGROW>
    if opt.showProgress
        fprintf('Physiology-guided refit %2d/15: %-33s R2 %.3f -> %.3f\n', ...
            code,old.name,old.trainMetrics.R2,R.models(code).trainMetrics.R2);
    end
end
% Transfer predictions and metrics are recalculated, never copied from ref.
for q=1:numel(R.transfers)
    T=R.transfers(q).data; good=R.transfers(q).evaluationMask;
    for code=1:15
        keys=R.models(code).keys;
        oldT=ref.transfers(q).models(code);
        if ~strcmp(oldT.status,'TESTED')
            R.transfers(q).models(code)=oldT; continue;
        end
        [y,parts]=predictAll(T,R.models(code).parameters,keys,names,fs,kernelLength);
        m=metrics(T.CBV(good),y(good),3*numel(keys));
        R.transfers(q).models(code)=struct('status','TESTED', ...
            'prediction',y,'parts',parts,'metrics',m);
    end
end
% Recalculate subset contributions using the newly fitted models.
trainR2=zeros(1,16);for ci=1:15,trainR2(ci+1)=R.models(ci).trainMetrics.R2;end
R.trainingShapley=shapleyCore(trainR2,names);
for q=1:numel(R.transfers)
    good=R.transfers(q).evaluationMask; T=R.transfers(q).data;
    vals=nan(1,16);vals(1)=0;
    if nnz(good)>3
        mseNull=mean(T.CBV(good).^2);
        for ci=1:15
            r=R.transfers(q).models(ci);
            if strcmp(r.status,'TESTED'),vals(ci+1)=mseNull-mean((T.CBV(good)-r.prediction(good)).^2);end
        end
    end
    R.transfers(q).shapleyMSEImprovement=shapleyCore(vals,names);
end
R.jointReference=struct('model',{},'R2',{},'RMSE',{},'status',{});
R.pupilModel=struct('status','DISABLED','models',[],'target','NEACh pupil');
R.physiologyGuidedReference=referenceMat;
P=cell2table(rowData,'VariableNames',{'Model','Predictor','Amplitude','ShapeDerived', ...
    'ScaleDerived','PeakSec','WidthSDsec','PeakDivWidth','PeakBoundHit','WidthBoundHit', ...
    'RatioBoundHit','AmplitudeBoundHit','ExitFlag'});
C=cell2table(comparison,'VariableNames',{'Model','SequentialR2','GuidedR2','SequentialR','GuidedR'});
writetable(P,fullfile(outputFolder,'Guided_KernelTimingAndBoundaryAudit.csv'));
writetable(C,fullfile(outputFolder,'Guided_VersusOriginal_Training.csv'));
transferRows={};
for q=1:numel(R.transfers)
    for ci=1:15
        a=R.transfers(q).models(ci);
        if strcmp(a.status,'TESTED')
            transferRows(end+1,:)={R.transfers(q).name,R.models(ci).name,a.metrics.R2,a.metrics.r,a.metrics.RMSE}; %#ok<AGROW>
        end
    end
end
if ~isempty(transferRows)
    writetable(cell2table(transferRows,'VariableNames',{'Condition','Model','R2','r','RMSE'}), ...
        fullfile(outputFolder,'Guided_TransferMetrics.csv'));
end
Results=R; %#ok<NASGU>
save(fullfile(outputFolder,'CombinedCBVResults.mat'),'Results','-v7.3');
fprintf('Saved NEW physiology-guided results: %s\n',outputFolder);
fprintf('Timing boundary hits: peak=%d, width=%d, ratio=%d, amplitude=%d (out of %d kernels).\n', ...
    nnz(cell2mat(rowData(:,9))),nnz(cell2mat(rowData(:,10))), ...
    nnz(cell2mat(rowData(:,11))),nnz(cell2mat(rowData(:,12))),size(rowData,1));
end

function u=toPeakWidth(p)
k=p(2);s=p(3);u=[p(1),max((k-1)*s,0),sqrt(k)*s];
end
function p=fromPeakWidth(u)
% Solve mode=(k-1)*s, SD=sqrt(k)*s without shape/scale hard limits.
A=u(1);t=u(2);w=u(3);r=t/w;z=(r+sqrt(r*r+4))/2;
k=z*z;s=w/z;
p=[A k s 0];
end
function f=objectiveStage(u,x,target,mask,fs,kernelLength,energy,opt)
p=fromPeakWidth(u);
y=component(x,p,fs,kernelLength);
d=target-y(mask);
% Weak, symmetric regularization around interior timing windows.
% It discourages extreme timing values without hardcoding ideal latencies.
centerPeak=sqrt(opt.peakBounds(1)*opt.peakBounds(2));
centerWidth=sqrt(opt.widthBounds(1)*opt.widthBounds(2));
pen=(log(u(2)/centerPeak)/log(opt.peakBounds(2)/opt.peakBounds(1)))^2 + ...
    (log(u(3)/centerWidth)/log(opt.widthBounds(2)/opt.widthBounds(1)))^2;
f=sum(d.^2)+opt.priorFraction*energy*pen;
end
function y=component(x,p,fs,kernelLength)
t=(0:1/fs:kernelLength)';
A=p(1);k=p(2);s=p(3);
% Stable log-density. At t=0, a shape >1 has density 0.
h=zeros(size(t));positive=t>0;
logh=(k-1)*log(t(positive))-t(positive)/s-k*log(s)-gammaln(k);
h(positive)=A*exp(logh);
if abs(k-1)<1e-12,h(1)=A/s;end
assert(all(isfinite(h)),'Nonfinite gamma kernel');
x=x(:);nPad=min(round(5*fs),floor((numel(x)-1)/2));
xx=[flipud(x(1:nPad));x;flipud(x(end-nPad+1:end))];
yall=filter(h,1,xx);y=yall(nPad+1:nPad+numel(x));
end
function [y,parts,kernels]=predictAll(D,p,keys,names,fs,kl)
y=zeros(numel(D.time),1);parts=struct();kernels=struct();
for j=1:numel(keys)
    nm=names{keys(j)};pp=p((j-1)*4+(1:4));
    yy=component(D.(nm),pp,fs,kl);
    y=y+yy;parts.(nm)=yy;
    t=(0:1/fs:kl)';positive=t>0;k=pp(2);s=pp(3);
    h=zeros(size(t));h(positive)=pp(1)*exp((k-1)*log(t(positive))-t(positive)/s-k*log(s)-gammaln(k));
    if abs(k-1)<1e-12,h(1)=pp(1)/s;end
    kernels.(nm)=h;
end
end
function m=metrics(y,yp,nk)
y=y(:);yp=yp(:);v=isfinite(y)&isfinite(yp);y=y(v);yp=yp(v);n=numel(y);
m=struct('N',n,'r',NaN,'R2',NaN,'RMSE',NaN,'AIC',NaN,'AICc',NaN);
if n<1,return;end
sse=sum((y-yp).^2);sst=sum((y-mean(y)).^2);
m.RMSE=sqrt(sse/n);if sst>0,m.R2=1-sse/sst;end
if n>2 && std(y)>0 && std(yp)>0,m.r=corr(y,yp);end
if n>nk+1
    m.AIC=n*log(max(sse/n,realmin))+2*nk;
    m.AICc=m.AIC+2*nk*(nk+1)/(n-nk-1);
end
end
function out=shapleyCore(v,names)
out=struct('predictors',{names},'values',v,'phi',nan(1,4), ...
    'dropOne',nan(1,4),'allPresent',all(isfinite(v)));
if ~out.allPresent,return;end
for j=1:4
    s=0;
    for subset=0:15
        if bitget(uint8(subset),j),continue;end
        n=sum(bitget(uint8(subset),1:4));
        w=factorial(n)*factorial(3-n)/factorial(4);
        plus=bitset(uint8(subset),j);
        s=s+w*(v(double(plus)+1)-v(subset+1));
    end
    out.phi(j)=s;
    without=bitset(uint8(15),j,0);
    out.dropOne(j)=v(16)-v(double(without)+1);
end
end
