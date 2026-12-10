function RunCBVSequentialRefinement()
% CBV-only: refine sequential gamma parameters without refitting the inputs.
% Stage 1 is read exclusively from the already saved sequential model.
% Stage 2 optimizes 1, 2 or 3 parameter TYPES simultaneously across the
% predictors in each model, starting exactly at that sequential solution.
% This code does NOT overwrite the original fitted result or input cache.
%
% Requires MATLAB Optimization Toolbox (fmincon). No CBV/pupil data reload.
clc;
resultsRoot = 'D:\CombinedModel\Results';
sequentialFile = fullfile(resultsRoot,'Sequential_K15_residual_ZeroDelay','CombinedCBVResults.mat');
outputFolder = fullfile(resultsRoot,'SequentialSeededRefinement_K15');
if ~exist(outputFolder,'dir'), mkdir(outputFolder); end

% Always use identical training samples in the PRIMARY comparison.
% Set [] to inherit the original training mask (recommended).
% A broader fitting TIME window is an independent sensitivity experiment:
% e.g. [-10 20], ONLY if input traces actually contain those times.
fitWindowOverride = [];

% Broad relative parameter windows around each sequential parameter.
% 'broad' = 60% of the ORIGINAL legal parameter span on
% either side of the sequential estimate, clipped to original hard bounds.
% This can reach the full legal range for some parameters.
% 'full' ignores local windows and uses the original hard bounds directly.
% Test both; the stage-1 sequential solution always remains feasible.
windowModes = {'broad','full'};
broadSpanFraction = 0.60; % 60% of full legal span either side; 'full' is separate

% Four principal models by default (deadline-conscious). Set true for 15.
all15Models = false;
selectedModels = {'NE+CaMKIIa','CaMKIIa+Pupil', ...
                  'NE+ACh+CaMKIIa','NE+ACh+CaMKIIa+Pupil'};
maxIterations = 1800;
maxFunctionEvaluations = 60000;

assert(isfile(sequentialFile),'Missing sequential results: %s',sequentialFile);
S=load(sequentialFile,'Results'); R=S.Results;
assert(R.cfg.kernelLengthSec==15 && R.zeroDelay, 'Requires 15 s zero-delay sequential reference.');
assert(strcmpi(R.cfg.sequentialMethod,'residual'), 'Reference must use residual-sequential fitting.');
assert(numel(R.models)==15,'Expected 15 reference models.');
names = {'NE','ACh','CaMKIIa','Pupil'};
D=R.training; trainingMask=logical(R.trainMask(:));
if ~isempty(fitWindowOverride)
    assert(numel(fitWindowOverride)==2 && fitWindowOverride(1)<fitWindowOverride(2),'Invalid fit window.');
    trainingMask = D.time(:)>=fitWindowOverride(1) & D.time(:)<=fitWindowOverride(2);
    trainingMask = trainingMask & isfinite(D.CBV(:));
    for i=1:4, trainingMask=trainingMask & isfinite(D.(names{i})(:)); end
end
assert(nnz(trainingMask)>30,'Insufficient training samples.');
assert(exist('fmincon','file')==2,'Requires Optimization Toolbox fmincon.');

if all15Models
    modelIndices=1:15;
else
    modelIndices=[];
    for i=1:numel(selectedModels)
        k=find(strcmp({R.models.name},selectedModels{i}));
        assert(numel(k)==1,'Missing model %s',selectedModels{i});
        modelIndices(end+1)=k; %#ok<AGROW>
    end
end
% 'A','K','T' denote amplitude, shape and scale respectively.
variants={'A','K','T','AK','AT','KT','AKT'};
% Verify that our copied convolution implementation reproduces the saved
% predictions BEFORE trusting new results.
maxAbsDifference=0;
for mi=modelIndices
    m=R.models(mi);
    y=cbvPredict(D,m.parameters,m.keys,R.cfg,names);
    delta=max(abs(y(:)-m.trainPrediction(:)));
    maxAbsDifference=max(maxAbsDifference,delta);
    assert(delta<1e-8,'Prediction implementation differs from saved model %s (%.6g).',m.name,delta);
end
fprintf('Exact saved-sequential prediction check passed (maximum |difference| %.3g).\n',maxAbsDifference);

metricRows={}; paramRows={}; results=struct('Model',{},'Variant',{},'Window',{},'Params',{},'Training',{},'Transfers',{},'ExitFlag',{},'Objective',{});
for mi=modelIndices
    m=R.models(mi);
    assert(numel(m.parameters)==4*numel(m.keys)+1, ...
        'Unexpected saved layout for %s: %d parameters, expected %d.', ...
        m.name,numel(m.parameters),4*numel(m.keys)+1);
    assert(abs(m.parameters(end))<1e-12, ...
        'Trailing fixed intercept slot must be zero for %s.',m.name);
    fprintf('\nModel %s\n',m.name);
    [baseline,~]=evaluate(m.parameters,m.keys,R,trainingMask,names);
    metricRows=appendMetrics(metricRows,'Sequential', 'none',m.name,baseline);
    for wi=1:numel(windowModes)
        mode=windowModes{wi};
        for vi=1:numel(variants)
            variant=variants{vi};
            activeTypes=variantToPositions(variant);
            [allLB,allUB]=referenceBounds(m.keys,names);
            [localLB,localUB]=refinementBounds(m.parameters,allLB,allUB,mode,broadSpanFraction);
            active=activeParamIndices(numel(m.keys),activeTypes);
            pInitial=m.parameters(:)';
            x0=pInitial(active);
            lower=localLB(active);upper=localUB(active);
            assert(all(x0>=lower-1e-10 & x0<=upper+1e-10),'Sequential seed is not feasible.');
            opts=optimoptions('fmincon','Algorithm','sqp','Display','off', ...
                'MaxIterations',maxIterations,'MaxFunctionEvaluations',maxFunctionEvaluations, ...
                'OptimalityTolerance',1e-8,'StepTolerance',1e-10);
            fun=@(x)objectiveWithParameters(x,pInitial,active,D,m.keys,R.cfg,names,trainingMask);
            [xFinal,fFinal,exitflag]=fmincon(fun,x0,[],[],[],[],lower,upper,[],opts);
            % Guard against worse numerical optimization; sequential seed is feasible.
            initLoss=fun(x0);
            if ~isfinite(fFinal) || fFinal>initLoss+1e-9*max(1,initLoss)
                xFinal=x0;fFinal=initLoss;exitflag=-99;
            end
            pFinal=pInitial;pFinal(active)=reshape(xFinal,1,[]);
            assert(pFinal(end)==0,'Refinement must never change fixed trailing zero.');
            [e,transfer]=evaluate(pFinal,m.keys,R,trainingMask,names);
            metricRows=appendMetrics(metricRows,variant,mode,m.name,e);
            pRows=parameterRows(m.name,variant,mode,m.keys,pInitial,pFinal,allLB,allUB,names);
            paramRows=[paramRows;pRows]; %#ok<AGROW>
            z.Model=m.name;z.Variant=variant;z.Window=mode;z.Params=pFinal;
            z.Training=e;z.Transfers=transfer;z.ExitFlag=exitflag;z.Objective=fFinal;
            results(end+1)=z; %#ok<AGROW>
            fprintf('  %-3s %-5s Contra R2 %.4f -> %.4f (exit %d)\n',variant,mode,baseline.TrainR2,e.TrainR2,exitflag);
        end
    end
end
T=cell2table(metricRows,'VariableNames',{'Model','Refinement','Window','Condition','R2','PearsonR','RMSE','N'});
P=cell2table(paramRows,'VariableNames',{'Model','Refinement','Window','Predictor','Parameter', ...
    'SequentialValue','RefinedValue','HardLower','HardUpper','AtHardLower','AtHardUpper'});
writetable(T,fullfile(outputFolder,'Refinement_AllModels_AllConditions.csv'));
writetable(P,fullfile(outputFolder,'Refinement_Parameters_BoundaryAudit.csv'));
summary=makeSummary(T);
writetable(summary,fullfile(outputFolder,'Refinement_ManuscriptSummary.csv'));
save(fullfile(outputFolder,'Refinement_Results.mat'),'results','T','P','summary','sequentialFile', ...
    'fitWindowOverride','windowModes','broadSpanFraction','maxAbsDifference','-v7.3');
makeFigures(T,outputFolder);
fprintf('\nAll results saved: %s\n',outputFolder);
fprintf('Original sequential result was NOT modified.\n');
end

function indices=variantToPositions(s)
indices=[];
if contains(s,'A'),indices(end+1)=1;end
if contains(s,'K'),indices(end+1)=2;end
if contains(s,'T'),indices(end+1)=3;end
end
function i=activeParamIndices(n,types)
i=[];
for k=1:n,i=[i 4*(k-1)+types];end %#ok<AGROW>
end
function [lo,hi]=referenceBounds(keys,names)
% Saved CBV parameters have 4 entries per predictor [A K T delay],
% followed by one FIXED trailing zero slot (historical intercept placeholder).
% That final entry is never optimized and must remain exactly zero.
lo=zeros(1,4*numel(keys)+1);hi=lo;
for i=1:numel(keys)
  switch names{keys(i)}
    case 'NE',a=[-0.020 0];
    case 'ACh',a=[0 0.010];
    case 'CaMKIIa',a=[0 0.020];
    case 'Pupil',a=[-0.050 0];
  end
  j=(i-1)*4+(1:4);lo(j)=[a(1) 1 0.05 0];hi(j)=[a(2) 20 2 0];
end
end
function [l,u]=refinementBounds(p,lb,ub,mode,fraction)
% Normalize the saved MATLAB parameters (often N-by-1) and bounds (1-by-N)
% to matching row vectors. Without this, implicit expansion creates N-by-N
% arrays instead of elementwise parameter refinement bounds.
p=reshape(p,1,[]);
lb=reshape(lb,1,[]);
ub=reshape(ub,1,[]);
assert(numel(p)==numel(lb) && numel(p)==numel(ub), ...
    'Parameter/bounds lengths disagree: p=%d, lb=%d, ub=%d.', ...
    numel(p),numel(lb),numel(ub));
assert(all(lb<=ub),'Invalid original hard parameter bounds.');
assert(abs(p(end))<1e-12 && lb(end)==0 && ub(end)==0, ...
    'Expected fixed-zero trailing intercept placeholder.');
l=lb;u=ub;
if strcmp(mode,'full'),return;end
assert(strcmp(mode,'broad'),'Unknown mode %s',mode);
assert(isscalar(fraction) && isfinite(fraction) && fraction>=0, ...
    'broadSpanFraction must be a finite nonnegative scalar.');
% Compute an ELEMENTWISE window around the sequential estimate, using
% a fraction of the full legal range rather than of the seed value.
span=(ub-lb).*fraction;
l=max(lb,p-span);
u=min(ub,p+span);
assert(isrow(l) && isrow(u) && numel(l)==numel(p), ...
    'Refinement bounds must remain 1-by-N vectors.');
assert(all(l<=u),'Local refinement bounds are inconsistent.');
end
function f=objectiveWithParameters(x,p,active,D,keys,cfg,names,mask)
p(active)=x;
y=cbvPredict(D,p,keys,cfg,names);
r=D.CBV(:)-y(:);f=sum(r(mask).^2);
if ~isfinite(f),f=realmax;end
end
function y=cbvPredict(D,p,keys,cfg,names)
fs=cfg.fs;t=(0:1/fs:cfg.kernelLengthSec)';
y=zeros(numel(D.time),1);
for j=1:numel(keys)
    x=D.(names{keys(j)})(:);
    assert(all(isfinite(x)),'Nonfinite predictor %s',names{keys(j)});
    id=(j-1)*4+(1:4);
    v=p(id);lag=max(t-v(4),0);
    h=v(1).*(lag.^(v(2)-1).*exp(-lag./v(3)))./(v(3).^v(2).*gamma(v(2)));
    pad=min(round(5*fs),floor((numel(x)-1)/2));
    xx=[flipud(x(1:pad));x;flipud(x(end-pad+1:end))];
    tmp=filter(h,1,xx);y=y+tmp(pad+1:pad+numel(x));
end
end
function [s,transfers]=evaluate(p,keys,R,mask,names)
y=cbvPredict(R.training,p,keys,R.cfg,names);
met=metrics(R.training.CBV(mask),y(mask));
s.TrainR2=met.R2;s.TrainR=met.r;s.TrainRMSE=met.RMSE;s.TrainN=met.N;
transfers=struct('Name',{},'R2',{},'r',{},'RMSE',{},'N',{});
for q=1:numel(R.transfers)
    tt=R.transfers(q);D=tt.data;
    good=logical(tt.evaluationMask(:));
    if any(keys==4) && (~isfield(tt,'hasCompositePupil') || ~tt.hasCompositePupil),continue;end
    if nnz(good)<4,continue;end
    yy=cbvPredict(D,p,keys,R.cfg,names);
    if any(~isfinite(yy(good))),continue;end
    m=metrics(D.CBV(good),yy(good));
    a.Name=tt.name;a.R2=m.R2;a.r=m.r;a.RMSE=m.RMSE;a.N=m.N;
    transfers(end+1)=a; %#ok<AGROW>
end
s.Transfers=transfers;
end
function m=metrics(y,yp)
y=y(:);yp=yp(:);g=isfinite(y)&isfinite(yp);y=y(g);yp=yp(g);
n=numel(y);ss=sum((y-yp).^2);st=sum((y-mean(y)).^2);
m.N=n;m.RMSE=sqrt(ss/n);m.R2=NaN;m.r=NaN;
if st>0,m.R2=1-ss/st;end
if n>2 && std(y)>0 && std(yp)>0,m.r=corr(y,yp);end
end
function rows=appendMetrics(rows,variant,window,model,s)
rows(end+1,:)={model,variant,window,'Contra_FIT',s.TrainR2,s.TrainR,s.TrainRMSE,s.TrainN}; %#ok<AGROW>
for i=1:numel(s.Transfers)
 a=s.Transfers(i);
 rows(end+1,:)={model,variant,window,a.Name,a.R2,a.r,a.RMSE,a.N}; %#ok<AGROW>
end
end
function rows=parameterRows(model,v,w,keys,p0,p1,lb,ub,names)
rows={}; pn={'Amplitude','Shape','Scale'};
for j=1:numel(keys)
 for k=1:3
  i=(j-1)*4+k;
  tol=1e-5*(ub(i)-lb(i));
  rows(end+1,:)={model,v,w,names{keys(j)},pn{k},p0(i),p1(i),lb(i),ub(i), ...
      abs(p1(i)-lb(i))<=tol,abs(p1(i)-ub(i))<=tol}; %#ok<AGROW>
 end
end
end
function S=makeSummary(T)
models=unique(T.Model,'stable');vars=unique(T.Refinement,'stable');wins=unique(T.Window,'stable');rows={};
main={'Ipsi','Whisk_2_to_5','Movement_gt10','AWAKEtoNREM','NREMtoAWAKE'};
for i=1:numel(models)
 for j=1:numel(vars)
  for k=1:numel(wins)
   a=T(strcmp(T.Model,models{i}) & strcmp(T.Refinement,vars{j}) & strcmp(T.Window,wins{k}),:);
   if isempty(a),continue;end
   fit=a(strcmp(a.Condition,'Contra_FIT'),:);
   transfer=a(ismember(a.Condition,main),:);
   rows(end+1,:)={models{i},vars{j},wins{k},fit.R2(1),fit.PearsonR(1), ...
       median(transfer.R2,'omitnan'),median(transfer.PearsonR,'omitnan'),height(transfer)}; %#ok<AGROW>
  end
 end
end
S=cell2table(rows,'VariableNames',{'Model','Refinement','Window','ContraR2','ContraR', ...
    'TransferMedianR2','TransferMedianR','NTransfer'});
end
function makeFigures(T,outputFolder)
mods=unique(T.Model,'stable');
for i=1:numel(mods)
    model=mods{i};a=T(strcmp(T.Model,model),:);
    cond={'Contra_FIT','Ipsi','Whisk_2_to_5','Movement_gt10','AWAKEtoNREM','NREMtoAWAKE'};
    fig=figure('Color','w','Position',[150 150 1150 670]);hold on;
    groups=unique(strcat(a.Refinement,'_',a.Window),'stable');
    for j=1:numel(groups)
        part=strsplit(groups{j},'_'); %#ok<NASGU>
        vals=nan(size(cond));
        for k=1:numel(cond)
            q=a(strcmp(strcat(a.Refinement,'_',a.Window),groups{j}) & strcmp(a.Condition,cond{k}),:);
            if ~isempty(q),vals(k)=q.R2(1);end
        end
        plot(1:numel(cond),vals,'-','LineWidth',1.2,'DisplayName',groups{j});
    end
    yline(0,':');xticks(1:numel(cond));xticklabels(cond);xtickangle(20);
    ylabel('R^2 (ordinary scale)');title(['Sequential-seeded refinement: ' model], 'Interpreter','none');
    legend('Location','eastoutside','Interpreter','none');grid on;box off;
    filename=['Refinement_' strrep(model,'+','_')];
    exportgraphics(fig,fullfile(outputFolder,[filename '.pdf']),'ContentType','vector');
    savefig(fig,fullfile(outputFolder,[filename '.fig']));close(fig);
end
end
