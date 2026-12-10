function P=FitPupilByCondition(Data,outputFolder,pupilKernelLengthSec,opts)
% CONDITION-SPECIFIC pupil fits, not independent-event validation.
% Original CBV models are not changed. P is the selected broad-kernel fit.
% Duration sensitivity compares 3/5/10/15 s, always without a fitted intercept.
if nargin<3 || isempty(pupilKernelLengthSec),pupilKernelLengthSec=15;end
if nargin<4 || isempty(opts),opts=struct();end
if ~isfield(opts,'compareDurations'),opts.compareDurations=true;end
if ~isfield(opts,'durations'),opts.durations=[3 5 10 15];end
if ~isfield(opts,'nStarts'),opts.nStarts=5;end
if ~isfield(opts,'minGammaSD'),opts.minGammaSD=0;end
if ~isfield(opts,'peakEndMargin'),opts.peakEndMargin=0;end
if ~isfield(opts,'runConstrainedReference'),opts.runConstrainedReference=true;end
if ~isfield(opts,'nearBestFraction'),opts.nearBestFraction=.01;end
assert(isfield(Data,'independent')&&Data.independent,'Requires independent NEACh pupil inputs.');
assert(pupilKernelLengthSec>0 && pupilKernelLengthSec<=15,'Invalid pupil kernel length.');
assert(all(opts.durations>0) && all(opts.durations<=15),'Invalid sensitivity kernel lengths.');
assert(opts.minGammaSD>=0 && opts.peakEndMargin>=0,'Kernel constraints cannot be negative.');
if ~isfolder(outputFolder),mkdir(outputFolder);end
keys=PupilPlotUtils('keys');nC=numel(keys);fs=Data.cfg.fs;rng(17,'twister');
if opts.compareDurations,lengths=unique([opts.durations(:)' pupilKernelLengthSec]);else,lengths=pupilKernelLengthSec;end
P=struct('condition',{keys},'models',{{'NE','ACh','NE+ACh'}},'results',{{}},'fs',fs,'kernelLengthSec',pupilKernelLengthSec,'fitMode','joint-CBV-bounds-gamma','settings',opts);
P.results=cell(nC,3);P.shapley=nan(nC,2);P.dropOne=nan(nC,2);P.nullR2=nan(nC,1);P.predictorCorrelation=nan(nC,1);P.componentRMS=nan(nC,2);
Sensitivity=struct('lengths',lengths,'modelNames',{{'NE','ACh','NE+ACh'}},'condition',{keys},'fits',{cell(numel(lengths),nC,3)},'crossConditionR2',nan(numel(lengths),nC,nC,3),'crossConditionR',nan(numel(lengths),nC,nC,3));
rows={};crossRows={};referenceRows={};
for li=1:numel(lengths)
    kl=lengths(li);fprintf('\nPupil gamma length %g s: shape 1-20, scale 0.05-2, independent fits\n',kl);
    for c=1:nC
        [D,~]=PupilPlotUtils('data',Data,keys{c});[mask,y]=fitMask(D,c,Data.cfg.fitWindowSec);xNE=D.NE(:);xACh=D.ACh(:);
        a=fitOne(xNE,y,mask,fs,kl,opts,[]);b=fitOne(xACh,y,mask,fs,kl,opts,[]);
        seeds=[a.parameters 0 4 .3;0 4 .3 b.parameters;a.parameters b.parameters];
        j=fitTwo(xNE,xACh,y,mask,fs,kl,opts,seeds);
        fits={a,b,j};
        for m=1:3
            fit=fits{m};fit.metrics=score(y(mask),fit.prediction(mask),3*(m==3)+3);
            if m==3,fit.metrics=score(y(mask),fit.prediction(mask),6);end
            fit.mask=mask;fit.lengthSec=kl;
            fits{m}=fit;
            Sensitivity.fits{li,c,m}=fit;
            rows(end+1,:)={kl,keys{c},P.models{m},fit.metrics.R2,fit.metrics.r,fit.metrics.RMSE,fit.metrics.AICc,fit.kernelSD(1),fit.kernelPeak(1),fit.kernelSD(end),fit.kernelPeak(end),fit.stabilityNearBest,fit.exitflag}; %#ok<AGROW>
            if kl==pupilKernelLengthSec,P.results{c,m}=fit;end
        end
        fprintf('%s: NE %.3f, ACh %.3f, combined %.3f (in-sample R2)\n',keys{c},fits{1}.metrics.R2,fits{2}.metrics.R2,fits{3}.metrics.R2);
    end
    % No refitting to target: a kernel trained on one whole condition predicts another.
    for source=1:nC
        for target=1:nC
            [D,~]=PupilPlotUtils('data',Data,keys{target});[mask,y]=fitMask(D,target,Data.cfg.fitWindowSec);
            for m=1:3
                fit=Sensitivity.fits{li,source,m};yp=predict(D.NE(:),D.ACh(:),fit.parameters,fs,kl,m);
                metric=score(y(mask),yp(mask),3*(m==3)+3);
                if m==3,metric=score(y(mask),yp(mask),6);end
                Sensitivity.crossConditionR2(li,source,target,m)=metric.R2;Sensitivity.crossConditionR(li,source,target,m)=metric.r;
                crossRows(end+1,:)={kl,keys{source},keys{target},P.models{m},strcmp(keys{source},keys{target}),metric.R2,metric.r,metric.RMSE}; %#ok<AGROW>
            end
        end
    end
end
for c=1:nC
    [D,~]=PupilPlotUtils('data',Data,keys{c});[mask,y]=fitMask(D,c,Data.cfg.fitWindowSec);
    a=P.results{c,1};b=P.results{c,2};j=P.results{c,3};v=[a.metrics.R2 b.metrics.R2 j.metrics.R2];
    yy=y(mask);sst=sum((yy-mean(yy)).^2);assert(sst>0,'Zero target variance for %s.',keys{c});P.nullR2(c)=1-sum(yy.^2)/sst;
    P.predictorCorrelation(c)=corr(D.NE(mask),D.ACh(mask));P.componentRMS(c,:)=[rms(j.parts.NE(mask)) rms(j.parts.ACh(mask))];
    % Unconstrained and constrained models are distinct: within each fit the
    % two-predictor solution includes feasible single-predictor candidates.
    assert(v(3)>=max(v(1:2))-1e-6,'Joint pupil fit worsened despite feasible single models: %s.',keys{c});
    P.shapley(c,:)=[.5*(v(1)-P.nullR2(c)+v(3)-v(2)) .5*(v(2)-P.nullR2(c)+v(3)-v(1))];
    P.dropOne(c,:)=[v(3)-v(2),v(3)-v(1)];
end
metricRows=cell(nC*3,10);z=0;for c=1:nC,for m=1:3
    fit=P.results{c,m};z=z+1;metricRows(z,:)={keys{c},P.models{m},fit.metrics.r,fit.metrics.R2,fit.metrics.RMSE,fit.metrics.AIC,fit.metrics.AICc,fit.metrics.N,fit.exitflag,fit.relativeError};
end,end
P.metrics=cell2table(metricRows,'VariableNames',{'Condition','Model','PearsonR','R2','RMSE','AIC','AICc','N','ExitFlag','RelativeRMSE'});
writetable(P.metrics,fullfile(outputFolder,'PupilConditionSpecificFits.csv'));
T=cell2table(rows,'VariableNames',{'KernelLengthSec','Condition','Model','R2','PearsonR','RMSE','AICc','FirstKernelSD','FirstKernelPeak','LastKernelSD','LastKernelPeak','NearBestKernelVariation','ExitFlag'});
writetable(T,fullfile(outputFolder,'PupilKernelDurationSensitivity.csv'));
writetable(cell2table(crossRows,'VariableNames',{'KernelLengthSec','FittedCondition','PredictedCondition','Model','InSample','R2','PearsonR','RMSE'}),fullfile(outputFolder,'PupilCrossConditionPrediction.csv'));
S=table(string(keys(:)),P.shapley(:,1),P.shapley(:,2),P.dropOne(:,1),P.dropOne(:,2),P.nullR2,P.predictorCorrelation,P.componentRMS(:,1),P.componentRMS(:,2),'VariableNames',{'Condition','ShapleyNE_R2','ShapleyACh_R2','DropOneNE_R2','DropOneACh_R2','NullR2','NE_ACh_InputCorrelation','NE_ComponentRMS','ACh_ComponentRMS'});
writetable(S,fullfile(outputFolder,'PupilConditionAttribution.csv'));
if opts.runConstrainedReference
    fprintf('\nConstrained 15-s sensitivity reference (NOT the primary explanatory fit)\n');
    for c=1:nC
        [D,~]=PupilPlotUtils('data',Data,keys{c});[mask,y]=fitMask(D,c,Data.cfg.fitWindowSec);x=D.NE(:);z=D.ACh(:);
        ropts=opts;ropts.minGammaSD=.60;ropts.peakEndMargin=.50;ropts.nStarts=max(3,ceil(opts.nStarts/2));
        a=fitOne(x,y,mask,fs,pupilKernelLengthSec,ropts,[]);b=fitOne(z,y,mask,fs,pupilKernelLengthSec,ropts,[]);
        j=fitTwo(x,z,y,mask,fs,pupilKernelLengthSec,ropts,[a.parameters b.parameters;a.parameters 0 4 .3;0 4 .3 b.parameters]);
        for m=1:3
            if m==1,fit=a;elseif m==2,fit=b;else,fit=j;end
            metric=score(y(mask),fit.prediction(mask),3*(m==3)+3);if m==3,metric=score(y(mask),fit.prediction(mask),6);end
            referenceRows(end+1,:)={keys{c},P.models{m},metric.R2,metric.RMSE,fit.kernelSD(1),fit.kernelPeak(1),fit.kernelSD(end),fit.kernelPeak(end)}; %#ok<AGROW>
        end
    end
    writetable(cell2table(referenceRows,'VariableNames',{'Condition','Model','R2','RMSE','FirstKernelSD','FirstKernelPeak','LastKernelSD','LastKernelPeak'}),fullfile(outputFolder,'PupilConstrainedReference.csv'));
end
% Freeze Contra-fitted kernels: all other conditions are evaluated without refit.
P.contraPredictions=cell(nC,3);P.contraMetrics=cell(nC,3);
for c=1:nC
    [D,~]=PupilPlotUtils('data',Data,keys{c});[mask,y]=fitMask(D,c,Data.cfg.fitWindowSec);
    for m=1:3
        p=P.results{1,m}.parameters;
        yp=predict(D.NE(:),D.ACh(:),p,fs,pupilKernelLengthSec,m);
        P.contraPredictions{c,m}=yp;P.contraMetrics{c,m}=score(y(mask),yp(mask),3*(m==3)+3);
        if m==3,P.contraMetrics{c,m}=score(y(mask),yp(mask),6);end
    end
end
% Dedicated audit table: only Contra was used to fit these frozen kernels.
auditRows=cell(nC*3,7);ar=0;
for c=1:nC
    for m=1:3
        ar=ar+1;z=P.contraMetrics{c,m};
        auditRows(ar,:)={'Contra',keys{c},P.models{m},c==1,z.R2,z.r,z.RMSE};
    end
end
writetable(cell2table(auditRows,'VariableNames',{'FittedCondition','PredictedCondition','Model','InSampleFit','R2','PearsonR','RMSE'}),fullfile(outputFolder,'Pupil_ContraFrozen_Results.csv'));
P.contraTrainingCondition='Contra';P.contraEvaluationNote='Only Contra pupil targets used to fit main kernels; other conditions are evaluated without adjusting kernels or any prediction offset.';
% Parameter-boundary audit. CSV distinguishes numerical bounds from gamma width.
parameterRows=cell(nC*4,11);br=0;
for c=1:nC
    for m=1:3
        fit=P.results{c,m};nParams=numel(fit.parameters)/3;
        for k=1:nParams
            pp=fit.parameters(3*k-2:3*k);
            br=br+1;if m==1,signal='NE';elseif m==2,signal='ACh';elseif k==1,signal='NE';else,signal='ACh';end
            parameterRows(br,:)={keys{c},P.models{m},signal,pp(1),pp(2),pp(3),sqrt(pp(2))*pp(3),(pp(2)-1)*pp(3),abs(abs(pp(1))-.10)<1e-4, min(abs(pp(2)-[1 20]))<1e-3,min(abs(pp(3)-[.05 2]))<1e-3};
        end
    end
end
parameterRows=parameterRows(1:br,:);
P.boundaryAudit=cell2table(parameterRows,'VariableNames',{'Condition','Model','Signal','Amplitude','Shape','Scale','GammaSD','PeakSec','AmplitudeAtBound','ShapeAtBound','ScaleAtBound'});
writetable(P.boundaryAudit,fullfile(outputFolder,'Pupil_ParameterBoundaryAudit.csv'));
P.sensitivity=Sensitivity;P.validationDescription='Cross-condition prediction uses a gamma fit from one condition, applied without refitting to a different condition. It is NOT held-out events or mice.';
P.identifiabilityDescription='NE and ACh can be correlated; Shapley is in-sample predictive attribution, not causal or unique biological influence.';
save(fullfile(outputFolder,'PupilConditionModels.mat'),'P','-v7.3');
end

function [mask,y]=fitMask(D,c,win)
y=D.Pupil_NEACh(:);mask=isfinite(y)&isfinite(D.NE(:))&isfinite(D.ACh(:));
if c==1,mask=mask & D.time(:)>=win(1) & D.time(:)<=win(2);end
assert(nnz(mask)>30,'Insufficient pupil samples for %s.',D.name);
end

function out=fitOne(x,y,mask,fs,kl,opt,seeds)
if isempty(seeds),seeds=[.002 4 .3];end
p0=[seeds;[.004 5 .25];[-.004 5 .25]];
[outp,ef,varn]=optimize(@(p)sum((y(mask)-convolve(x,p,fs,kl,mask)).^2),1,kl,opt,p0);
yp=convolve(x,outp,fs,kl,[]);h=kernel(outp,fs,kl);[sd,pk]=kernelStats(outp);
out=struct('parameters',outp,'prediction',yp,'parts',struct(),'kernels',struct(),'exitflag',ef,'relativeError',sqrt(mean((y(mask)-yp(mask)).^2))/max(std(y(mask)),eps),'kernelSD',sd,'kernelPeak',pk,'stabilityNearBest',varn);
end

function out=fitTwo(x,z,y,mask,fs,kl,opt,seeds)
obj=@(p)sum((y(mask)-convolve(x,p(1:3),fs,kl,mask)-convolve(z,p(4:6),fs,kl,mask)).^2);
[outp,ef,varn]=optimize(obj,2,kl,opt,seeds);
a=convolve(x,outp(1:3),fs,kl,[]);b=convolve(z,outp(4:6),fs,kl,[]);
[sdA,pkA]=kernelStats(outp(1:3));[sdB,pkB]=kernelStats(outp(4:6));
out=struct('parameters',outp,'prediction',a+b,'parts',struct('NE',a,'ACh',b),'kernels',struct('NE',kernel(outp(1:3),fs,kl),'ACh',kernel(outp(4:6),fs,kl)),'exitflag',ef,'relativeError',sqrt(mean((y(mask)-a(mask)-b(mask)).^2))/max(std(y(mask)),eps),'kernelSD',[sdA sdB],'kernelPeak',[pkA pkB],'stabilityNearBest',varn);
end

function [bestp,flag,varn]=optimize(obj,n,kl,opt,seeds)
% CBV-equivalent shape/scale parameter bounds. Pupil amplitude retains signed
% +/-0.10 because pupil z-diameter is not CBV and biological sign is not fixed.
% Smoothness/peak constraints are optional numerical sensitivity settings.
lower=[-.10 1 .05];upper=[.10 20 2];
lb=repmat(lower,1,n);ub=repmat(upper,1,n);
if opt.minGammaSD>0 || opt.peakEndMargin>0,nonl=@(p)gammaConstraint(p,n,kl,opt);else,nonl=[];end
opts=optimoptions('fmincon','Algorithm','sqp','Display','off','MaxIterations',2000,'MaxFunctionEvaluations',70000);
candidates=[];values=[];flags=[];
for j=1:size(seeds,1)
    p=seeds(j,:);p=max(lb,min(ub,p));if feasible(p,n,kl,opt),candidates=[candidates;p];values=[values;obj(p)];flags=[flags;0];end %#ok<AGROW>
end
for j=1:opt.nStarts
    if j<=size(seeds,1),p0=seeds(j,:);else,p0=lb+(ub-lb).*rand(1,3*n);end
    p0=max(lb,min(ub,p0));p0=repair(p0,n,kl,opt);
    [p,~,ef]=fmincon(obj,p0,[],[],[],[],lb,ub,nonl,opts);
    if feasible(p,n,kl,opt)
        candidates=[candidates;p];values=[values;obj(p)];flags=[flags;ef]; %#ok<AGROW>
    end
end
assert(~isempty(candidates),'No feasible pupil gamma fits. Inspect constraints.');
[score0,k]=min(values);bestp=candidates(k,:);flag=flags(k);
near=values<=score0+opt.nearBestFraction*max(score0,eps);
% Across near-equivalent multistart solutions, record the largest gamma peak range.
peaks=zeros(nnz(near),n);hits=candidates(near,:);
for j=1:size(hits,1),for i=1:n,[~,peaks(j,i)]=kernelStats(hits(j,3*i-2:3*i));end,end
varn=max(max(peaks,[],1)-min(peaks,[],1));
end

function p=repair(p,n,kl,opt)
if opt.minGammaSD<=0 && opt.peakEndMargin<=0,return;end
for i=1:n
    id=(i-1)*3+(1:3);s=p(id(2));scale=p(id(3));
    if opt.minGammaSD>0,scale=max(scale,opt.minGammaSD/sqrt(s));end
    maxScale=inf;if opt.peakEndMargin>0,maxScale=(kl-opt.peakEndMargin)/max(s-1,eps);end
    if scale>maxScale
        s=max(2,min(s,1+(kl-opt.peakEndMargin)/scale));
        scale=max(.05,opt.minGammaSD/sqrt(s));
    end
    p(id(2:3))=[s scale];
end
end

function tf=feasible(p,n,kl,opt)
if opt.minGammaSD<=0 && opt.peakEndMargin<=0,tf=true;return;end
[c,~]=gammaConstraint(p,n,kl,opt);tf=all(c<=1e-6);
end

function [c,ceq]=gammaConstraint(p,n,kl,opt)
c=zeros(2*n,1);ceq=[];
for i=1:n
    shape=p(3*i-1);scale=p(3*i);
    c(2*i-1)=opt.minGammaSD-sqrt(shape)*scale;
    c(2*i)=-1;if opt.peakEndMargin>0,c(2*i)=(shape-1)*scale-(kl-opt.peakEndMargin);end
end
end

function [sd,peak]=kernelStats(p)
sd=sqrt(p(2))*p(3);peak=max(0,(p(2)-1)*p(3));
end

function h=kernel(p,fs,kl)
t=(0:1/fs:kl)';h=p(1)*(t.^(p(2)-1).*exp(-t/p(3)))/(p(3)^p(2)*gamma(p(2)));
end

function yp=convolve(x,p,fs,kl,mask)
h=kernel(p,fs,kl);nPad=min(round(5*fs),floor((numel(x)-1)/2));xx=[flipud(x(1:nPad));x;flipud(x(end-nPad+1:end))];tmp=filter(h,1,xx);yp=tmp(nPad+1:nPad+numel(x));if ~isempty(mask),yp=yp(mask);end
end

function yp=predict(x,z,p,fs,kl,m)
if m==1,yp=convolve(x,p,fs,kl,[]);elseif m==2,yp=convolve(z,p,fs,kl,[]);else,yp=convolve(x,p(1:3),fs,kl,[])+convolve(z,p(4:6),fs,kl,[]);end
end

function m=score(y,yp,k)
y=y(:);yp=yp(:);n=numel(y);sse=sum((y-yp).^2);sst=sum((y-mean(y)).^2);
m=struct('N',n,'r',NaN,'R2',NaN,'RMSE',sqrt(sse/n),'AIC',NaN,'AICc',NaN);
if sst>0,m.R2=1-sse/sst;end
if n>2&&std(y)>0&&std(yp)>0,m.r=corr(y,yp);end
if n>k+1,m.AIC=n*log(max(sse/n,realmin))+2*k;m.AICc=m.AIC+2*k*(k+1)/(n-k-1);end
end
