function Results = FitCBVSequentialOrderIsolated(parentFolder, fitMode, sequentialOrder, kernelLengthSec, sequentialMethod, rebuildDataCache)
% ZERO-DELAY TEST of the existing composite model. No delay is optimized.
% NE/ACh ONLY from NEACh; CaMKIIa ONLY from CaMKIIa. CBV/pupil
% event targets pool trials from both cohorts where available.
% Fits all 15 nonempty subsets using gamma kernels, with NO fitted intercept.
% Sequential fitting is ORDER-DEPENDENT; joint sensitivity
% fits are included for scientific comparison.
% Apply trained kernels without refitting to transfer conditions.
% Shapley contributions are model-performance attributions, NOT causal effects.
% Requires Optimization Toolbox (fmincon). MATLAB R2026a recommended.
if nargin < 1 || isempty(parentFolder), parentFolder = pwd; end
if nargin < 2 || isempty(fitMode), fitMode = 'both'; end
if nargin < 3 || isempty(sequentialOrder)
    sequentialOrder = {'CaMKIIa','NE','ACh','Pupil'};
end
if nargin < 4 || isempty(kernelLengthSec), kernelLengthSec = 5; end
if nargin < 5 || isempty(sequentialMethod), sequentialMethod = 'current'; end
if nargin < 6 || isempty(rebuildDataCache), rebuildDataCache = false; end
assert(~rebuildDataCache,'Order sweep must use existing fixed cache.');
assert(strcmpi(fitMode,'sequential'),'Order sweep only supports sequential fits.');

validateattributes(rebuildDataCache,{'logical','numeric'},{'scalar'},mfilename,'rebuildDataCache');
rebuildDataCache = logical(rebuildDataCache);
assert(ismember(kernelLengthSec,[5,10,15]),'Kernel length must be 5, 10, or 15 seconds.');
assert(ismember(lower(string(sequentialMethod)),["current","residual"]), 'Sequential method must be current or residual.');
validNames = {'NE','ACh','CaMKIIa','Pupil'};
assert(iscell(sequentialOrder) && numel(sequentialOrder)==4 && numel(unique(sequentialOrder))==4 && all(ismember(sequentialOrder,validNames)), 'sequentialOrder must be a permutation of NE, ACh, CaMKIIa, Pupil.');
fitMode = lower(char(fitMode));
assert(any(strcmp(fitMode,{'joint','sequential','both'})), 'fitMode must be joint, sequential, or both.');
assert(isfolder(parentFolder),'Not a folder: %s',parentFolder);
if strcmp(fitMode,'both')
    fprintf('\n=== JOINT: 15 models, all fitted components optimized together ===\n');
    joint = FitCombinedCBVZeroDelay(parentFolder,'joint',sequentialOrder,kernelLengthSec,sequentialMethod,rebuildDataCache);
    fprintf('\n=== SEQUENTIAL: 15 models, order = %s ===\n', strjoin(sequentialOrder,' -> '));
    sequential = FitCombinedCBVZeroDelay(parentFolder,'sequential',sequentialOrder,kernelLengthSec,sequentialMethod,false);
    PlotCombinedFitModeComparison(joint,sequential, fullfile(parentFolder,'CombinedModel','Results',sprintf('Comparison_K%d_ZeroDelay',kernelLengthSec)));
    Results=struct('Joint',joint,'Sequential',sequential, 'sequentialOrder',{sequentialOrder});
    return
end

cfg = struct();
cfg.neachFolder = fullfile(parentFolder,'NEACh');
cfg.camFolder   = fullfile(parentFolder,'CaMKIIa');
% Exact population-mean export directories (independent cohorts).
cfg.neachMeansDir = fullfile(cfg.neachFolder,'Summary Figures and Structures');
cfg.camMeansDir   = fullfile(cfg.camFolder,'CaMKIIa_Analysis','Means');
% Full CaMKIIa event caches (NOT the Means folder) for trial-level pooling.
cfg.camFullDataDir = fullfile(cfg.camFolder,'CaMKIIa_Analysis');
cfg.outputDir = fullfile(parentFolder,'CombinedModel','Results',sprintf('CBV_OrderSensitivity_K%d',kernelLengthSec),strjoin(sequentialOrder,'_'));
cfg.fs = 30;
cfg.kernelLengthSec = kernelLengthSec;
cfg.sequentialMethod = char(sequentialMethod);
% Kernel amplitudes, shapes and scales retain the current bounds. Delay is fixed at zero.
cfg.fitWindowSec = [-5 15];
cfg.nStarts = 10;
cfg.filterInputs = true;
cfg.lowpassHz = 1;
cfg.poolTrials = true;
cfg.fitMode = fitMode; % 'joint' or 'sequential'; both modes run by default
cfg.sequentialOrder = sequentialOrder; % priority order when sequential
cfg.runJointSensitivity = false; % both full outputs are saved separately
cfg.runPupilModel = false; % CBV-only priority-order experiment
cfg.randomSeed = 17;
% Gamma kernels use the original six-model sampled gamma density.
% No new optimizer penalties or kernel-width bounds are added.
cfg.showFigures = false; % Manuscript figures generated separately.
cfg.makeBootstrap = false; % ONLY animal-level observations support valid bootstrap
cfg.groups = { {'NE','ACh','CaMKIIa','Pupil'}, {'NE+ACh','NE+CaMKIIa','ACh+CaMKIIa','NE+ACh+CaMKIIa'}, {'NE+Pupil','ACh+Pupil','CaMKIIa+Pupil'}, {'NE+ACh+Pupil','NE+CaMKIIa+Pupil','ACh+CaMKIIa+Pupil','NE+ACh+CaMKIIa+Pupil'}};
cfg.groupTitles = {'Individual predictors','Neural combinations', 'Neural plus pupil','Higher-order combinations'};
cfg.sourcesArePopulationMeans = true;
% Verify existing exports reflect intended mice/hemispheres before running.
% Rebuild population mean exports upstream if animal selections have changed.
assert(isfolder(cfg.neachFolder),'Missing NEACh folder: %s',cfg.neachFolder);
assert(isfolder(cfg.camFolder),'Missing CaMKIIa folder: %s',cfg.camFolder);
assert(isfolder(cfg.neachMeansDir), 'Missing NEACh population mean exports: %s',cfg.neachMeansDir);
assert(isfolder(cfg.camMeansDir), 'Missing CaMKIIa population mean exports: %s',cfg.camMeansDir);
assert(isfolder(cfg.camFullDataDir), 'Missing CaMKIIa full-cache folder: %s',cfg.camFullDataDir);
if ~isfolder(cfg.outputDir), mkdir(cfg.outputDir); end
assert(exist('fmincon','file')==2,'Optimization Toolbox fmincon is required.');
assert(~cfg.makeBootstrap,['Do NOT resample trial rows as mice. Animal-level ' 'cross-cohort bootstrap needs animal-level matched exports.']);
rng(cfg.randomSeed,'twister');

% A single shared input cache for all kernel lengths and fit methods.
% The cache holds ALREADY POOLED AND FILTERED traces (not fitted parameters).
% Set rebuildDataCache=true to reload original data and replace this cache.
cacheDir = fullfile(parentFolder,'CombinedModel','Cache');
if ~isfolder(cacheDir), mkdir(cacheDir); end
cacheFile = fullfile(cacheDir,'CombinedFilteredInputs.mat');
cacheSettings = struct('version',4, 'neachMeansDir',cfg.neachMeansDir, 'camMeansDir',cfg.camMeansDir, 'camFullDataDir',cfg.camFullDataDir, 'fs',cfg.fs,'poolTrials',cfg.poolTrials, 'filterInputs',cfg.filterInputs,'lowpassHz',cfg.lowpassHz);

useCache = false;
if ~rebuildDataCache && isfile(cacheFile)
    S = load(cacheFile,'Data','cacheSettings');
    if isfield(S,'Data') && isfield(S,'cacheSettings') && isequaln(S.cacheSettings,cacheSettings)
        Data = S.Data;
        useCache = true;
        fprintf('Using cached combined inputs: %s\n',cacheFile);
    else
        error('Cache settings mismatch. Refusing to rebuild during order sensitivity test.');
    end
end
if ~useCache
    error('No matching cached inputs. Aborting instead of rebuilding.');
    fprintf('Reading full cohort data and rebuilding combined input cache...\n');
    Data = BuildCombinedModelData(cfg);
    % Filtering is deliberately performed ONCE, BEFORE model fitting.
    if cfg.filterInputs
        Data.training = filterCompositeInputs(Data.training,cfg);
        for qi=1:numel(Data.transfers)
            Data.transfers(qi).data = filterCompositeInputs(Data.transfers(qi).data,cfg);
        end
    end
    % Atomic replacement: do not destroy an older good cache on save failure.
    tempFile = [tempname(cacheDir) '.mat'];
    try
        save(tempFile,'Data','cacheSettings','-v7.3');
        [ok,msg] = movefile(tempFile,cacheFile,'f');
        assert(ok,'Could not replace composite cache: %s',msg);
    catch ME
        if isfile(tempFile), delete(tempFile); end
        rethrow(ME);
    end
    fprintf('Saved combined input cache: %s\n',cacheFile);
end
% All runs share Data, but each fits kernels independently.
train = Data.training;
assert(~isempty(train) && isfield(train,'CBV') && ~isempty(train.CBV), 'No composite Contra training data could be constructed.');
names = {'NE','ACh','CaMKIIa','Pupil'};
allKeys = 1:15;
models = repmat(struct('name','','keys',[],'parameters',[],'status','', 'trainPrediction',[],'trainParts',struct(),'kernels',struct(), 'trainMetrics',struct(),'transfers',struct(),'exitflag',NaN),1,15);

% One global training mask for fair R2/AICc and subset comparisons.
mask = train.time>=cfg.fitWindowSec(1) & train.time<=cfg.fitWindowSec(2) & isfinite(train.CBV);
for j=1:4, mask=mask & isfinite(train.(names{j})); end
assert(nnz(mask)>30,'Fewer than 31 common finite training samples across four predictors.');
baseTrain = 0; % Zero-offset reference, consistent with no fitted intercept.
nullPrediction = zeros(size(train.CBV));
nullMetric = scoreMetrics(train.CBV(mask),nullPrediction(mask),0);
fprintf('Combined model: %d shared training samples, 15 models.\n',nnz(mask));

for code=allKeys
    keys=find(bitget(uint8(code),1:4));
    mname=strjoin(names(keys),'+');
    fprintf('Fitting %2d/15: %s\n',code,mname);
    [p,flag]=fitOne(train,keys,mask,cfg,names);
    [yh,parts,kernels]=predictOne(train,p,keys,cfg,names);
    M=models(code);M.name=mname;M.keys=keys;M.parameters=p;
    M.status='FITTED';M.exitflag=flag;M.trainPrediction=yh;
    M.trainParts=parts;M.kernels=kernels;
    M.trainMetrics=scoreMetrics(train.CBV(mask),yh(mask),3*numel(keys));
    models(code)=M;
end


% Report fitted parameters; Delay is zero and MinDelay=MaxDelay=zero.
modelLabel={};signalName={};A=[];shape=[];scale=[];delay=[];a0=[];shape0=[];scale0=[];delay0=[];
lowA=[];lowShape=[];lowScale=[];lowDelay=[];
highA=[];highShape=[];highScale=[];highDelay=[];
for ci=1:numel(models)
    if ~strcmp(models(ci).status,'FITTED'),continue;end
    for jj=1:numel(models(ci).keys)
        si=models(ci).keys(jj); nm=names{si};
        v=models(ci).parameters(4*(jj-1)+(1:4));
        [v0,vl,vu]=originalSixBounds(nm,cfg.kernelLengthSec);
        modelLabel{end+1,1}=models(ci).name;signalName{end+1,1}=nm;
        A(end+1,1)=v(1);shape(end+1,1)=v(2);scale(end+1,1)=v(3);delay(end+1,1)=v(4);
        a0(end+1,1)=v0(1);shape0(end+1,1)=v0(2);scale0(end+1,1)=v0(3);delay0(end+1,1)=v0(4);
        lowA(end+1,1)=vl(1);lowShape(end+1,1)=vl(2);lowScale(end+1,1)=vl(3);lowDelay(end+1,1)=vl(4);
        highA(end+1,1)=vu(1);highShape(end+1,1)=vu(2);highScale(end+1,1)=vu(3);highDelay(end+1,1)=vu(4);
    end
end
paramAudit=table(string(modelLabel),string(signalName),A,shape,scale,delay, a0,shape0,scale0,delay0,lowA,lowShape,lowScale,lowDelay, highA,highShape,highScale,highDelay, 'VariableNames',{'Model','Predictor','Amplitude','Shape','Scale','Delay', 'StartAmplitude','StartShape','StartScale','StartDelay', 'MinAmplitude','MinShape','MinScale','MinDelay', 'MaxAmplitude','MaxShape','MaxScale','MaxDelay'});
writetable(paramAudit,fullfile(cfg.outputDir,'FittedKernelParametersAndBounds.csv'));

% Optional (disabled by default) full joint-fitting sensitivity comparison: same 15 combinations,
% same training mask/target, but all kernels fitted simultaneously.
JointReference=struct('model',{},'R2',{},'RMSE',{},'status',{});
if cfg.runJointSensitivity && strcmpi(cfg.fitMode,'sequential')
    for code=allKeys
        keys=find(bitget(uint8(code),1:4));
        label=strjoin(names(keys),'+');
        try
            [pj,~]=fitOne(train,keys,mask,cfg,names,'CBV','joint');
            yj=predictOne(train,pj,keys,cfg,names);
            mj=scoreMetrics(train.CBV(mask),yj(mask),3*numel(keys));
            JointReference(code)=struct('model',label,'R2',mj.R2, 'RMSE',mj.RMSE,'status','FITTED'); %#ok<AGROW>
        catch ME
            JointReference(code)=struct('model',label,'R2',NaN, 'RMSE',NaN,'status',['FAILED: ' ME.message]); %#ok<AGROW>
        end
    end
end

% Separate NEACh-within-cohort pupil prediction task. Never use composite
% pupil as the response to this analysis: NE/ACh and NEACh pupil were
% measured in the same cohort, whereas CaMKIIa was measured separately.
PupilModel=struct('status','DISABLED','models',[],'target','NEACh pupil');
if cfg.runPupilModel
    yP=train.Pupil_NEACh;
    pupilMask=train.time>=cfg.fitWindowSec(1) & train.time<=cfg.fitWindowSec(2) & isfinite(yP)&isfinite(train.NE)&isfinite(train.ACh);
    if nnz(pupilMask)>=31
        keysList={[1],[2],[1 2]};
        outcomeNames={'NE','ACh','NE+ACh'};
        pupilModels=struct('name',{},'keys',{},'parameters',{}, 'prediction',{},'parts',{},'kernels',{},'metrics',{}, 'status',{},'transfer',{});
        for pi=1:3
            keys=keysList{pi};
            pm=struct('name',outcomeNames{pi},'keys',keys, 'parameters',[],'prediction',[],'parts',struct(), 'kernels',struct(),'metrics',struct(),'status','FAILED', 'transfer',struct());
            try
                [pp,~]=fitOne(train,keys,pupilMask,cfg,names, 'Pupil_NEACh',cfg.fitMode);
                [pred,parts,kernels]=predictOne(train,pp,keys,cfg,names);
                pm.parameters=pp;pm.prediction=pred;pm.parts=parts;
                pm.kernels=kernels;pm.metrics=scoreMetrics( yP(pupilMask),pred(pupilMask),3*numel(keys));
                pm.status='FITTED';
                for tq=1:numel(Data.transfers)
                    td=Data.transfers(tq).data;
                    if ~isfield(td,'Pupil_NEACh') || all(~isfinite(td.Pupil_NEACh))
                        pm.transfer.(matlab.lang.makeValidName(td.name))= struct('status','UNAVAILABLE: NEACh pupil','prediction',[]);
                        continue
                    end
                    yp=predictOne(td,pp,keys,cfg,names);
                    valid=isfinite(yp)&isfinite(td.Pupil_NEACh);
                    if nnz(valid)<4
                        pm.transfer.(matlab.lang.makeValidName(td.name))= struct('status','UNAVAILABLE: finite samples','prediction',[]);
                        continue
                    end
                    pm.transfer.(matlab.lang.makeValidName(td.name))= struct('status','TESTED','prediction',yp, 'metrics',scoreMetrics(td.Pupil_NEACh(valid),yp(valid),3*numel(keys)));
                end
            catch ME
                pm.status=['FAILED: ' ME.message];
            end
            pupilModels(pi)=pm;
        end
        PupilModel=struct('status','READY','models',pupilModels, 'target','NEACh pupil','mask',pupilMask);
    else
        PupilModel.status='UNAVAILABLE: insufficient NEACh pupil training samples';
    end
end

transfers=Data.transfers;
for q=1:numel(transfers)
    T=transfers(q).data;
    % Evaluate every model on a fixed target/NE/ACh/CaMKIIa sample grid.
    % Do not exclude an otherwise valid neural-only transfer solely because
    % its Pupil trace is absent. Pupil-dependent models are skipped there.
    good=isfinite(T.CBV)&isfinite(T.NE)&isfinite(T.ACh)&isfinite(T.CaMKIIa);
    hasPupil=isfield(T,'hasCompositePupil') && T.hasCompositePupil && ~isempty(T.Pupil) && all(isfinite(T.Pupil(good)));
    if hasPupil
        good=good & isfinite(T.Pupil);
    end
    transfers(q).evaluationMask=good;
    transfers(q).hasCompositePupil=hasPupil;
    transfers(q).baselinePrediction=baseTrain*ones(size(T.CBV));
    transfers(q).baselineMetrics=scoreMetrics(T.CBV(good), transfers(q).baselinePrediction(good),1);
    for code=allKeys
        res=struct('status','SKIPPED','prediction',[],'parts',struct(), 'metrics',struct());
        requiresPupil=any(models(code).keys==4);
        if requiresPupil && ~hasPupil
            res.status='SKIPPED: composite pupil unavailable';
        elseif ~strcmp(models(code).status,'FITTED')
            res.status='SKIPPED: model fit unavailable';
        elseif nnz(good)<4
            res.status='SKIPPED: insufficient valid samples';
        else
            try
                [yp,parts] = predictOne(T,models(code).parameters, models(code).keys,cfg,names);
                if all(isfinite(yp(good)))
                    res.status='TESTED';res.prediction=yp;res.parts=parts;
                    res.metrics=scoreMetrics(T.CBV(good),yp(good), 3*numel(models(code).keys));
                else
                    res.status='SKIPPED: non-finite prediction';
                end
            catch ME
                res.status=['SKIPPED: ' ME.message];
            end
        end
        transfers(q).models(code)=res;
    end
    if ~hasPupil
        fprintf(['%s: composite pupil unavailable; neural-only transfer ' 'models evaluated, pupil-dependent models skipped.\n'],T.name);
    end
end

% Exact subset Shapley using 2^4=16 subset fits. v(empty)=0 for
% training R2. Attribution sum = R2(full) when ALL subset fits succeed.
trainValue=nan(1,16);trainValue(1)=0;
for code=allKeys
    if strcmp(models(code).status,'FITTED')
        trainValue(code+1)=models(code).trainMetrics.R2;
    end
end
trainingAttribution=attribution(trainValue,names);

% Transfer Shapley uses IMPROVEMENT IN MSE over the zero-offset
% null prediction, not raw R2; signed contributions are permitted.
for q=1:numel(transfers)
    T=transfers(q).data; good=transfers(q).evaluationMask;
    v=nan(1,16);v(1)=0;
    if nnz(good)>3
        nullMSE=mean((T.CBV(good)-baseTrain).^2);
        for code=allKeys
            r=transfers(q).models(code);
            if strcmp(r.status,'TESTED')
                thisMSE=mean((T.CBV(good)-r.prediction(good)).^2);
                v(code+1)=nullMSE-thisMSE;
            end
        end
    end
    transfers(q).shapleyMSEImprovement=attribution(v,names);
    % Full four-predictor Shapley is undefined for a transfer missing the
    % shared pupil predictor; leave attribution NaN, never force zeros.
end

Results=struct();Results.zeroDelay=true;Results.cfg=cfg;Results.training=train;Results.trainMask=mask;
Results.sources=Data.sources;Results.models=models;
Results.trainingBaseline=baseTrain;Results.trainingNullMetrics=nullMetric;
Results.trainingShapley=trainingAttribution;
Results.jointReference=JointReference;Results.pupilModel=PupilModel;
Results.transfers=transfers;
Results.assumptions=['NE/ACh only NEACh; CaMKIIa only CaMKIIa; ' 'CBV/pupil are trial-pooled where trial caches exist; ' 'cross-cohort simultaneous activity is NOT observed.'];
Results.inference=['Descriptive population-mean model, not causal or animal-level ' 'validation. Trial-level rawUsed rows must NOT be bootstrapped as mice.'];
save(fullfile(cfg.outputDir,'CombinedCBVResults.mat'),'Results','-v7.3');

rows=cell(15,9);
for code=allKeys
    m=models(code); mm=m.trainMetrics;
    rows(code,:)={m.name,m.status,numel(m.keys),numVal(mm,'N'), numVal(mm,'r'),numVal(mm,'R2'),numVal(mm,'RMSE'), numVal(mm,'AICc'),m.exitflag};
end
trainTable=cell2table(rows,'VariableNames', {'Model','Status','Predictors','N','r','R2','RMSE','AICc','ExitFlag'});
writetable(trainTable,fullfile(cfg.outputDir,'TrainingMetrics.csv'));

transferRows={};
for q=1:numel(transfers)
 for code=allKeys
    r=transfers(q).models(code);
    transferRows(end+1,:)={transfers(q).name,models(code).name,r.status, numVal(r.metrics,'N'),numVal(r.metrics,'r'), numVal(r.metrics,'R2'),numVal(r.metrics,'RMSE')}; %#ok<AGROW>
 end
end
if ~isempty(transferRows)
 tab=cell2table(transferRows,'VariableNames', {'Condition','Model','Status','N','r','R2','RMSE'});
 writetable(tab,fullfile(cfg.outputDir,'TransferMetrics.csv'));
end

writetable(table(string(names(:)),trainingAttribution.phi(:), trainingAttribution.dropOne(:), 'VariableNames',{'Predictor','ShapleyR2','DropOneR2'}), fullfile(cfg.outputDir,'PredictorAttribution.csv'));
% Save joint-versus-sequential diagnostic (don't interpret order as causality).
if ~isempty(JointReference)
    compareRows=cell(15,4);
    for ci=1:15
        compareRows(ci,:)={models(ci).name,models(ci).trainMetrics.R2, JointReference(ci).R2,JointReference(ci).status};
    end
    writetable(cell2table(compareRows,'VariableNames', {'Model','SequentialR2','JointR2','JointStatus'}), fullfile(cfg.outputDir,'SequentialVsJoint.csv'));
end
if strcmp(PupilModel.status,'READY')
    pRows=cell(3,4);
    for ci=1:3
        pm=PupilModel.models(ci);
        pRows(ci,:)={pm.name,pm.status,numVal(pm.metrics,'R2'), numVal(pm.metrics,'RMSE')};
    end
    writetable(cell2table(pRows,'VariableNames', {'Model','Status','R2','RMSE'}), fullfile(cfg.outputDir,'NEACh_PupilPrediction.csv'));
end

fprintf('Saved combined results: %s\n',cfg.outputDir);
end

function D=filterCompositeInputs(D,cfg)
% Filter directly. No interpolated samples, silent skips, or replacements.
[b,a]=butter(3,cfg.lowpassHz/(cfg.fs/2),'low');
for fld={'NE','ACh','CaMKIIa','Pupil','CBV','Pupil_NEACh','Pupil_CaMKIIa','CBV_NEACh','CBV_CaMKIIa'}
    key=fld{1};
    if ~isfield(D,key),continue;end
    x=D.(key);
    if isempty(x),continue;end
    assert(all(isfinite(x(:))),'Nonfinite samples in %s. Inspect the original input.',key);
    D.(key)=filtfilt(b,a,x(:));
end
end

function [best,exitflag]=fitOne(D,keys,mask,cfg,names,targetField,mode)
if nargin<6 || isempty(targetField),targetField='CBV';end
if nargin<7 || isempty(mode),mode=cfg.fitMode;end
if strcmpi(mode,'sequential')
    if strcmpi(cfg.sequentialMethod,'residual')
        [best,exitflag]=fitSequentialResidual(D,keys,mask,cfg,names,targetField);
    else
        [best,exitflag]=fitSequential(D,keys,mask,cfg,names,targetField);
    end
    return
end
n=numel(keys);p0=zeros(1,4*n);lb=p0;ub=p0;
for j=1:n
    id=(j-1)*4+(1:4);
    [base0,baseLb,baseUb] = originalSixBounds(names{keys(j)},cfg.kernelLengthSec);
    if strcmp(targetField,'Pupil_NEACh')
        base0(1)=0.002; baseLb(1)=-0.10; baseUb(1)=0.10;
    end
    p0(id)=base0;
    lb(id)=baseLb;
    ub(id)=baseUb;
end
% No constant offset parameter. All coefficients belong to gamma kernels.
opts=optimoptions('fmincon','Algorithm','interior-point','Display','off', 'MaxIterations',5000,'MaxFunctionEvaluations',200000);
active=reshape([1:4:4*n;2:4:4*n;3:4:4*n],1,[]);
objective=@(u) loss(expandZeroDelay(u,n),D,keys,mask,cfg,names,targetField);
[warm,~]=fitSequential(D,keys,mask,cfg,names,targetField);
p0=warm(active);
minloss=Inf;best=[];exitflag=NaN;
for s=1:cfg.nStarts
    start=p0;
    if s>1
        for j=1:n
            ix=(j-1)*3+(1:3);
            start(ix(1))=min(ub(active(ix(1))),max(lb(active(ix(1))),p0(ix(1))*(0.5+1.5*rand)));
            start(ix(2:3))=lb(active(ix(2:3)))+(ub(active(ix(2:3)))-lb(active(ix(2:3)))).*rand(1,2);
        end
    end
    [u,f,flag]=fmincon(objective,start,[],[],[],[],lb(active),ub(active),[],opts);
    if isfinite(f)&&f<minloss,minloss=f;best=expandZeroDelay(u,n);exitflag=flag;end
end
if isempty(best),error('Optimizer returned no finite solution.');end
best=[best 0]; % Zero intercept, not an optimized parameter.
end

function [pFinal,flagFinal]=fitSequential(D,keys,mask,cfg,names,targetField)
% Sequential method: at each stage, previously fitted kernels remain fixed.
% Fit the next kernel to the complete prediction error with NO intercept.
priority = cellfun(@(nm)find(strcmp(names,nm),1),cfg.sequentialOrder);
stageKeys = priority(ismember(priority,keys));
previous=[];flagFinal=NaN;
opts=optimoptions('fmincon','Algorithm','interior-point','Display','off', 'MaxIterations',5000,'MaxFunctionEvaluations',200000);
for stage=1:numel(stageKeys)
    idx=stageKeys(stage);
    [base0,baseLb,baseUb]=originalSixBounds(names{idx},cfg.kernelLengthSec);
    if strcmp(targetField,'Pupil_NEACh')
        base0(1)=.002;baseLb(1)=-.10;baseUb(1)=.10;
    end
    thisKeys=stageKeys(1:stage);
    objective=@(u) stageLoss([u 0],previous,D,thisKeys,mask,cfg,names,targetField);
    bestScore=Inf;bestU=[];
    for si=1:cfg.nStarts
        u0=base0;
        if si>1
            u0(1)=min(baseUb(1),max(baseLb(1),base0(1)*(.5+1.5*rand)));
            u0(2:3)=baseLb(2:3)+(baseUb(2:3)-baseLb(2:3)).*rand(1,2);
        end
        [u,f,flag]=fmincon(objective,u0(1:3),[],[],[],[],baseLb(1:3),baseUb(1:3),[],opts);
        if isfinite(f) && f<bestScore
            bestScore=f;bestU=[u 0];flagFinal=flag;
        end
    end
    if isempty(bestU),error('Sequential optimization failed at stage %d.',stage);end
    previous=[previous,bestU]; %#ok<AGROW>
end
pFinal=zeros(1,4*numel(keys)+1);
for jj=1:numel(keys)
    pos=find(stageKeys==keys(jj),1);
    pFinal((jj-1)*4+(1:4))=previous((pos-1)*4+(1:4));
end
pFinal(end)=0; % Fixed, never fitted.
end

function [pFinal,flagFinal]=fitSequentialResidual(D,keys,mask,cfg,names,targetField)
% Original six-model logic: fit each kernel to the residual and subtract it.
% No fitted baseline correction.
priority=cellfun(@(nm)find(strcmp(names,nm),1),cfg.sequentialOrder);
stageKeys=priority(ismember(priority,keys));
resid=D.(targetField)(:); % No intercept refitting between stages.
allP=zeros(numel(stageKeys),4);flagFinal=NaN;
opts=optimoptions('fmincon','Algorithm','interior-point','Display','off', 'MaxIterations',5000,'MaxFunctionEvaluations',200000);
for j=1:numel(stageKeys)
    ind=stageKeys(j);
    [p0,lb,ub]=originalSixBounds(names{ind},cfg.kernelLengthSec);
    if strcmp(targetField,'Pupil_NEACh')
       p0(1)=.002;lb(1)=-.10;ub(1)=.10;
    end
    oneKey=ind;
    % Use a zero-intercept component model on residual, as in old script.
    oneD=D;oneD.CBV=resid;oneD.Pupil_NEACh=resid;
    objective=@(u) residualLoss([u 0],oneD,oneKey,mask,cfg,names);
    bestF=Inf;best=[];
    for z=1:cfg.nStarts
        start=p0;
        if z>1
            start(1)=min(ub(1),max(lb(1),p0(1)*(.5+1.5*rand)));
            start(2:3)=lb(2:3)+(ub(2:3)-lb(2:3)).*rand(1,2);
        end
        [u,f,flag]=fmincon(objective,start(1:3),[],[],[],[],lb(1:3),ub(1:3),[],opts);
        if isfinite(f)&&f<bestF,best=[u 0];bestF=f;flagFinal=flag;end
    end
    if isempty(best),error('Residual fit failed at stage %d.',j);end
    allP(j,:)=best;
    pred=predictOne(D,[best 0],oneKey,cfg,names);
    resid=resid-pred;
end
pFinal=zeros(1,4*numel(keys)+1);
for j=1:numel(keys)
    z=find(stageKeys==keys(j),1);
    pFinal((j-1)*4+(1:4))=allP(z,:);
end
% No intercept correction after residual fitting.
pFinal(end)=0;
end

function f=residualLoss(u,D,key,mask,cfg,names)
y=predictOne(D,[u 0],key,cfg,names);
d=D.CBV(mask)-y(mask);
f=sum(d.^2);
end

function p=expandZeroDelay(u,n)
p=zeros(1,4*n);
for j=1:n
    p((j-1)*4+(1:3))=u((j-1)*3+(1:3));
end
end

function [p0,lb,ub]=originalSixBounds(signal,kLen)
switch signal
    case 'NE'
        p0=[-0.0030 4.5 0.16 1.20];
        lb=[-0.020 1.0 0.05 0];
        ub=[0 20 2.00 min(10,kLen)];
    case 'CaMKIIa'
        p0=[0.0025 3.6 0.18 0.02];
        lb=[0 1.0 0.05 0];
        ub=[0.020 20 2.00 min(10,kLen)];
    case 'ACh'
        p0=[0.0003 4.0 0.30 0.03];
        lb=[0 1.0 0.05 0];
        ub=[0.010 20 2.00 min(10,kLen)];
    case 'Pupil'
        p0=[-0.001 3.6 0.18 0.10];
        lb=[-0.05 1.0 0.05 0];
        ub=[0 20 2.00 min(10,kLen)];
    otherwise
        error('Unknown predictor: %s',signal);
end
p0(4)=0;lb(4)=0;ub(4)=0;
end

function f=stageLoss(u,previous,D,keys,mask,cfg,names,targetField)
p=[previous,u];
f=loss(p,D,keys,mask,cfg,names,targetField);
end

function f=loss(p,D,keys,mask,cfg,names,targetField)
y=predictOne(D,p,keys,cfg,names);
d=D.(targetField)(mask)-y(mask);
f=sum(d.^2);
end

function [out,parts,kernels]=predictOne(D,p,keys,cfg,names)
fs=cfg.fs;tk=(0:1/fs:cfg.kernelLengthSec)';
assert(numel(p)==4*numel(keys) || numel(p)==4*numel(keys)+1,'Unexpected parameter vector length.');
out=zeros(numel(D.time),1);parts=struct();kernels=struct();
for j=1:numel(keys)
    signal=names{keys(j)};idx=(j-1)*4+(1:4);
    x=D.(signal)(:);h=gammaKernel(p(idx),tk);
    assert(all(isfinite(x)),'Nonfinite samples in %s.',signal);
    nPad=min(round(5*fs),floor((numel(x)-1)/2));
    xx=[flipud(x(1:nPad));x;flipud(x(end-nPad+1:end))];
    tmp=filter(h,1,xx);contrib=tmp(nPad+1:nPad+numel(x));
    out=out+contrib;parts.(signal)=contrib;kernels.(signal)=h;
end
end

function h=gammaKernel(p,t)
% Original six-model gamma PDF: [signed amplitude, shape, scale, delay].
A=p(1);shape=p(2);scale=p(3);delay=p(4);
lag=max(t(:)-delay,0);
h=A.*(lag.^(shape-1).*exp(-lag./scale))./(scale.^shape.*gamma(shape));
end

function m=scoreMetrics(y,yp,k)
y=y(:);yp=yp(:);g=isfinite(y)&isfinite(yp);
y=y(g);yp=yp(g);n=numel(y);
m=struct('N',n,'r',NaN,'R2',NaN,'RMSE',NaN,'AIC',NaN,'AICc',NaN);
if n<1,return;end
sse=sum((y-yp).^2);sst=sum((y-mean(y)).^2);
m.RMSE=sqrt(sse/n);
if sst>0,m.R2=1-sse/sst;end
if n>2&&std(y)>0&&std(yp)>0,m.r=corr(y,yp);end
if n>k+1
    m.AIC=n*log(max(sse/n,realmin))+2*k;
    m.AICc=m.AIC+2*k*(k+1)/(n-k-1);
end
end

function r=attribution(values,names)
% Exact Shapley over 4 features for any additive subset-performance value.
% Index 1 is empty set; index bitmask+1 is nonempty subset.
n=4;phi=nan(1,n);drop=nan(1,n);
r=struct('predictors',{names},'values',values,'phi',phi, 'dropOne',drop,'allPresent',all(isfinite(values)));
if ~r.allPresent,return;end
v=values;den=factorial(n);
for j=1:n
    score=0;
    for subset=0:(2^n-1)
        if bitget(uint8(subset),j),continue;end
        s=sum(bitget(uint8(subset),1:n));
        w=factorial(s)*factorial(n-s-1)/den;
        plus=bitset(uint8(subset),j);
        score=score+w*(v(double(plus)+1)-v(subset+1));
    end
    phi(j)=score;
    without=bitset(uint8(15),j,0);
    drop(j)=v(16)-v(double(without)+1);
end
r.phi=phi;r.dropOne=drop;
assert(abs(sum(phi)-v(16)+v(1))<1e-6*max(1,abs(v(16))), 'Shapley efficiency check failed.');
end

function x=numVal(S,f)
x=NaN;
if isstruct(S)&&isfield(S,f),x=S.(f);end
end
