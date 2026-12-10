clc; clear; close all;

Results = Model_NEACh_Pupil_CBV_Population_Local( ...
    'stim_PopulationMeanCI_Awake.mat', ...
    'NEACh_PopulationMeanCI_Transition.mat', ...
    'NEACh_CBV_Model_Results', ...
    'fs', 30, ...
    'kernelLengthSec', 5, ...
    'fitWindowSec', [-5 15], ...
    'nStarts', 3, ...
    'whiskFile', 'whisk_PopulationMeanCI_Awake.mat', ...
    'movementFile', 'movement_PopulationMeanCI_Awake.mat', ...
    'whiskPanel', 'Whisk_0p5_to_2', ...
    'movementPanel', 'Movement_gt10', ...
    'saveFigures', true);


function Results = Model_NEACh_Pupil_CBV_Population_Local(stimFile, transitionFile, outputDir, varargin)
% Model_NEACh_Pupil_CBV_Population
% Fit gamma-kernel NE/ACh/Pupil -> CBV models on awake contralateral
% whisker-stimulation POPULATION MEANS; transfer frozen kernels to the
% NEACh sleep-transition population means. No CaMKIIa data are used.
% Kernel constraints: NE amplitude < 0, ACh amplitude > 0,
% Pupil amplitude is free to be positive or negative.
%
% Example:
% Results = Model_NEACh_Pupil_CBV_Population( ...
%   'stim_PopulationMeanCI_Awake.mat', ...
%   'NEACh_PopulationMeanCI_Transition.mat', ...
%   'NEACh_CBV_Model_Results');
%
% Requires Optimization Toolbox (fmincon).
% WARNING: descriptive population-mean model fits, NOT held-out animal
% validation. Each sample is temporally autocorrelated; AICc is descriptive.

p = inputParser;
addParameter(p,'fs',30,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'kernelLengthSec',5,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'fitWindowSec',[-5 15],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'cbvField','rawUsed',@(x)ischar(x)||isstring(x));
addParameter(p,'stimPanel','Contra',@(x)ischar(x)||isstring(x));
addParameter(p,'useMedianFilter',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'medianWindowSec',0.25,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'nStarts',3,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'saveFigures',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'whiskFile','',@(x)ischar(x)||isstring(x));
addParameter(p,'movementFile','',@(x)ischar(x)||isstring(x));
addParameter(p,'whiskPanel','Whisk_0p5_to_2',@(x)ischar(x)||isstring(x));
addParameter(p,'movementPanel','Movement_gt10',@(x)ischar(x)||isstring(x));
parse(p,varargin{:}); cfg=p.Results;
if ~isfile(stimFile),error('Training file not found: %s',stimFile);end
if ~isfile(transitionFile),error('Transition file not found: %s',transitionFile);end
if ~exist('fmincon','file'),error('Optimization Toolbox fmincon is required.');end
if ~isfolder(outputDir),mkdir(outputDir);end

S = load(stimFile,'PopEventStats');
if ~isfield(S,'PopEventStats'),error('Missing PopEventStats in %s',stimFile);end
if ~isfield(S.PopEventStats,'panels') || ~isfield(S.PopEventStats.panels,char(cfg.stimPanel))
    error('Panel %s missing from training file.',char(cfg.stimPanel));
end
P=S.PopEventStats.panels.(char(cfg.stimPanel));
D=readStim(P,cfg);
if isempty(D.CBV),error('Training CBV unavailable.');end

Q=load(transitionFile,'PopTransitionStats');
if ~isfield(Q,'PopTransitionStats'),error('Missing PopTransitionStats in %s',transitionFile);end
Ts=readTransitions(Q.PopTransitionStats,cfg);
Transfers=readBehaviorStimTransfers(S.PopEventStats,stimFile,cfg);

names={'NE','ACh','NE+ACh','Pupil','NE+Pupil','ACh+Pupil','NE+ACh+Pupil'};
components={{'NE'},{'ACh'},{'NE','ACh'},{'Pupil'}, ...
            {'NE','Pupil'},{'ACh','Pupil'},{'NE','ACh','Pupil'}};
colors=struct('NE',[0.4660 0.6740 0.1880], ...
    'ACh',[0 0.4470 0.7410],'Pupil',[0.22 0.22 0.22], ...
    'CBV',[0.6350 0.0780 0.1840]);

Results=struct();
Results.info=struct('stimFile',stimFile,'transitionFile',transitionFile, ...
    'outputDir',outputDir,'cfg',cfg, ...
    'interpretation','Population-mean fitting and cross-condition transfer, not animal-level validation');
Results.trainingData=D; Results.transitionData=Ts;
Results.transferData=Transfers;
Results.models=cell(numel(names),1);
summaryRows={}; testRows={}; transferRows={};

for k=1:numel(names)
    used=components{k}; m=struct(); m.name=names{k}; m.signals=used;
    [ok,missing]=availableSignals(D,used);
    if ~ok
        m.status=['SKIPPED: training predictor unavailable: ' strjoin(missing,', ')];
        fprintf('%s\n',m.status); Results.models{k}=m;
        continue
    end
    good=isfinite(D.CBV);
    for j=1:numel(used),good=good & isfinite(D.(used{j}));end
    fitMask=good & D.time>=cfg.fitWindowSec(1) & D.time<=cfg.fitWindowSec(2);
    if nnz(fitMask)<max(30,8*numel(used))
        m.status='SKIPPED: insufficient finite training samples';
        Results.models{k}=m;
        continue
    end
    fprintf('\nFitting %s on %d samples...\n',m.name,nnz(fitMask));
    try
        [params,info]=fitOne(D,used,fitMask,cfg);
        m.status='FITTED';m.parameters=params;m.fitInfo=info;
        m.fitMask=fitMask;
        [m.trainingPrediction,m.trainParts,m.kernels,m.kernelTime]=predictOne(params,D,used,cfg);
        m.trainMetrics=metrics(D.CBV(fitMask),m.trainingPrediction(fitMask),numel(params));
        m.tests=struct();
        for it=1:numel(Ts)
            tr=Ts(it); [hasAll,missingTest]=availableSignals(tr,used);
            result=struct();result.name=tr.name;
            if ~hasAll || isempty(tr.CBV)
                result.status=['SKIPPED: unavailable test data: ' strjoin(missingTest,', ')];
                if isempty(tr.CBV),result.status='SKIPPED: CBV unavailable';end
            else
                [pred,parts]=predictOne(params,tr,used,cfg);
                valid=isfinite(tr.CBV)&isfinite(pred);
                if nnz(valid)<3
                    result.status='SKIPPED: insufficient finite test samples';
                else
                    result.status='TESTED';result.prediction=pred;
                    result.parts=parts;result.metrics=metrics(tr.CBV(valid),pred(valid),numel(params));
                    testRows(end+1,:)={names{k},tr.name,result.metrics.N, ... %#ok<AGROW>
                        result.metrics.r,result.metrics.R2,result.metrics.RMSE};
                end
            end
            m.tests.(tr.name)=result;
        end
        % Transfer to behavior and other stimulus conditions using FROZEN
        % training kernels and intercept. No additional optimization.
        m.transfers=struct();
        for it=1:numel(Transfers)
            tr=Transfers(it); result=struct('name',tr.name,'status','');
            [hasAll,missingTransfer]=availableSignals(tr,used);
            if isempty(tr.CBV) || isempty(tr.time)
                result.status='SKIPPED: CBV/time unavailable';
            elseif ~hasAll
                result.status=['SKIPPED: predictor unavailable: ' strjoin(missingTransfer,', ')];
            else
                try
                    [pred,parts]=predictOne(params,tr,used,cfg);
                    valid=isfinite(tr.CBV)&isfinite(pred);
                    if nnz(valid)<3
                        result.status='SKIPPED: insufficient finite test samples';
                    else
                        result.status='TESTED';
                        result.prediction=pred; result.parts=parts;
                        result.metrics=metrics(tr.CBV(valid),pred(valid),numel(params));
                        transferRows(end+1,:)={names{k},tr.name,result.metrics.N, ... %#ok<AGROW>
                            result.metrics.r,result.metrics.R2,result.metrics.RMSE};
                    end
                catch MEtransfer
                    result.status=['SKIPPED: ' MEtransfer.message];
                end
            end
            m.transfers.(tr.name)=result;
        end
        fprintf('  Train r = %.3f; R2 = %.3f; RMSE = %.4g\n', ...
            m.trainMetrics.r,m.trainMetrics.R2,m.trainMetrics.RMSE);
        summaryRows(end+1,:)={names{k},m.trainMetrics.N, ... %#ok<AGROW>
            m.trainMetrics.r,m.trainMetrics.R2,m.trainMetrics.RMSE, ...
            m.trainMetrics.AIC,m.trainMetrics.AICc};
        if cfg.saveFigures
            plotModel(m,D,Ts,colors,outputDir,cfg);
        end
    catch ME
        m.status=['FAILED: ' ME.message];warning('%s: %s',names{k},ME.message);
    end
    Results.models{k}=m;
end

% Compare ALL successfully fitted models with identical panels and axes.
if cfg.saveFigures
    try
        plotAllModelsComparison(Results.models,D,Ts,outputDir,cfg);
        plotAllTransferComparison(Results.models,Transfers,outputDir);
    catch ME
        warning('All-model comparison figures failed: %s',ME.message);
    end
end

if ~isempty(summaryRows)
    Results.trainingMetrics=cell2table(summaryRows,'VariableNames', ...
        {'Model','N','r','R2','RMSE','AIC','AICc'});
    writetable(Results.trainingMetrics,fullfile(outputDir,'TrainingMetrics.csv'));
else
    Results.trainingMetrics=table();
end
if ~isempty(testRows)
    Results.transitionMetrics=cell2table(testRows,'VariableNames', ...
        {'Model','Transition','N','r','R2','RMSE'});
    writetable(Results.transitionMetrics,fullfile(outputDir,'TransitionMetrics.csv'));
else
    Results.transitionMetrics=table();
end
if ~isempty(transferRows)
    Results.transferMetrics=cell2table(transferRows,'VariableNames', ...
        {'Model','Transfer','N','r','R2','RMSE'});
    writetable(Results.transferMetrics,fullfile(outputDir,'TransferMetrics.csv'));
else
    Results.transferMetrics=table();
end
save(fullfile(outputDir,'NEACh_Pupil_CBV_ModelResults.mat'),'Results','-v7.3');
fprintf('\nSaved modeling results in %s\n',outputDir);
end

function D=readStim(P,cfg)
D=struct('name','StimAwake','time',[],'NE',[],'ACh',[],'Pupil',[],'CBV',[],'CBV_CI95',[]);
D.NE=readMean(P,{'GFP_NE'});
D.ACh=readMean(P,{'GFP_ACh'});
D.Pupil=readMean(P,{'Pupil','Pupil_z','PupilZ','PupilDiameter','Pupil_zDiameter'});
% Pool available saved CBV trial rows, never combine with CaMKIIa cohorts.
raw={}; for n={'CBV_NE','CBV_ACh'}
    key=n{1};if isfield(P,key)
        v=getRaw(P.(key),char(cfg.cbvField));
        if ~isempty(v),raw{end+1}=v;end %#ok<AGROW>
    end
end
if ~isempty(raw)
    widths=cellfun(@(x)size(x,2),raw);
    if numel(unique(widths))~=1
        warning('Stim CBV row widths differ; using available combined CBV mean or CBV_NE mean.');
    else
        X=vertcat(raw{:}); D.CBV=mean(X,1,'omitnan')';D.CBV_CI95=ciRows(X);
    end
end
if isempty(D.CBV)
    D.CBV=readMean(P,{'CBV','CBV_NE','CBV_ACh'});
end
N=numel(D.CBV);
D.time=getTime(P,N,cfg.fs,[-15 15]);
D=validateAndFilter(D,cfg);
end


function Transfers=readBehaviorStimTransfers(StimStats,stimFile,cfg)
% Four optional transfer conditions. Missing files/panels are not fabricated.
% Input population means must have the SAME signal definitions, scaling and
% approximate sampling rate as the contralateral training export.
names={'Whisk','Movement','Ipsi','Auditory'};
Transfers=repmat(struct('name','','time',[],'NE',[],'ACh',[], ...
    'Pupil',[],'CBV',[],'CBV_CI95',[]),4,1);
for ii=1:4
    name=names{ii}; Transfers(ii).name=name;
    switch name
        case 'Whisk'
            src=char(cfg.whiskFile); panel=char(cfg.whiskPanel);
        case 'Movement'
            src=char(cfg.movementFile); panel=char(cfg.movementPanel);
        case 'Ipsi'
            src=stimFile; panel='Ipsi';
        otherwise
            src=stimFile; panel='Auditory';
    end
    try
        if ismember(name,{'Ipsi','Auditory'})
            root=StimStats;
        else
            if isempty(src)
                fprintf('[Transfer %s] No source file specified.\n',name);
                continue
            end
            if ~isfile(src)
                stimDir=fileparts(stimFile);
                candidate=fullfile(stimDir,src);
                if ~isfile(candidate)
                    warning('[Transfer %s] File not found: %s',name,src);
                    continue
                end
                src=candidate;
            end
            f=load(src,'PopEventStats');
            if ~isfield(f,'PopEventStats')
                warning('[Transfer %s] Missing PopEventStats: %s',name,src);
                continue
            end
            root=f.PopEventStats;
        end
        if ~isfield(root,'panels') || ~isfield(root.panels,panel)
            warning('[Transfer %s] Panel %s is absent.',name,panel);
            continue
        end
        d=readStim(root.panels.(panel),cfg);
        % The same event parsing convention as the training stimulus is
        % used, but avoid silently accepting an empty or mismatched trace.
        d.name=name;
        Transfers(ii)=d;
    catch ME
        warning('[Transfer %s] Cannot read panel: %s',name,ME.message);
    end
end
end

function Ts=readTransitions(S,cfg)
names={'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
Ts=repmat(struct('name','','time',[],'NE',[],'ACh',[], ...
    'Pupil',[],'CBV',[],'CBV_CI95',[]),numel(names),1);
for i=1:numel(names)
    Ts(i).name=names{i};
    if ~isfield(S,'transitions')||~isfield(S.transitions,names{i}),continue;end
    P=S.transitions.(names{i});
    Ts(i).NE=readMean(P,{'GFP_NE','NE'});
    Ts(i).ACh=readMean(P,{'GFP_ACh','ACh'});
    Ts(i).Pupil=readMean(P,{'Pupil','Pupil_z','PupilZ','PupilDiameter'});
    if isfield(P,'CBV')
        X=getRaw(P.CBV,char(cfg.cbvField));
        if ~isempty(X)
            Ts(i).CBV=mean(X,1,'omitnan')';Ts(i).CBV_CI95=ciRows(X);
        end
    end
    if isempty(Ts(i).CBV),Ts(i).CBV=readMean(P,{'CBV','CBV_NE','CBV_ACh'});end
    n=numel(Ts(i).CBV);
    if isfield(S,'time')&&numel(S.time)==n
        Ts(i).time=S.time(:);
    else
        Ts(i).time=getTime(P,n,cfg.fs,[-30 30]);
    end
    Ts(i)=validateAndFilter(Ts(i),cfg);
end
end

function y=readMean(P,names)
y=[];
for j=1:numel(names)
    key=names{j};
    if ~isfield(P,key),continue;end
    v=P.(key);
    if isstruct(v)
        if isfield(v,'mean')&&isnumeric(v.mean),v=v.mean;
        elseif isfield(v,'Mean')&&isnumeric(v.Mean),v=v.Mean;
        else,continue;end
    end
    if isnumeric(v)&&isvector(v)&&~isempty(v),y=v(:);return;end
end
end

function X=getRaw(v,key)
X=[];
if ~isstruct(v),return;end
if isfield(v,key)&&isnumeric(v.(key)),X=v.(key);end
if isempty(X)&&strcmp(key,'rawUsed')&&isfield(v,'raw')&&isnumeric(v.raw)
    X=v.raw;warning('rawUsed unavailable; falling back to raw.');
end
if ~isempty(X)&&isvector(X),X=X(:)';end
end

function t=getTime(P,n,fs,defaultSpan)
t=[];
for key={'time','t','timeSec','timeVec'}
    if isfield(P,key{1}) && isvector(P.(key{1})) && numel(P.(key{1}))==n
        t=P.(key{1})(:);return;
    end
end
if n==0,return;end
% Event averages are generally -15 to +15 s; transition -30 to +30 s.
% Enforce sample-based time to avoid subtly shifting the event at t=0.
t=defaultSpan(1)+(0:n-1)'/fs;
if abs(t(end)-defaultSpan(2))>2/fs
    warning('Inferred %d-sample timeline differs from expected [%g,%g] seconds. Check sampling.', ...
        n,defaultSpan(1),defaultSpan(2));
end
end

function D=validateAndFilter(D,cfg)
n=numel(D.CBV);
for key={'NE','ACh','Pupil'}
    k=key{1};if ~isempty(D.(k))&&numel(D.(k))~=n
        warning('%s: %s length does not match CBV; marking unavailable.',D.name,k);
        D.(k)=[];
    end
end
if ~isempty(D.time)&&numel(D.time)~=n
    error('Time/CBV length mismatch for %s.',D.name);
end
if cfg.useMedianFilter
    win=max(1,round(cfg.medianWindowSec*cfg.fs));
    for key={'NE','ACh','Pupil','CBV'}
        k=key{1};if ~isempty(D.(k)),D.(k)=movmedian(D.(k),win,'omitnan');end
    end
end
end

function [ok,missing]=availableSignals(D,used)
missing={};
for j=1:numel(used)
    s=used{j};
    if ~isfield(D,s)||isempty(D.(s))||nnz(isfinite(D.(s)))<10
        missing{end+1}=s; %#ok<AGROW>
    end
end
ok=isempty(missing);
end

function [pBest,info]=fitOne(D,used,mask,cfg)
% Each predictor: amplitude, gamma shape, scale, delay; shared intercept.
% Enforced direction of contribution to CBV:
%   NE    : strictly negative gamma kernel (negative amplitude)
%   ACh   : strictly positive gamma kernel (positive amplitude)
%   Pupil : unrestricted signed gamma kernel
% The gamma basis is nonnegative for t > delay, so these amplitude
% constraints hold across the entire kernel, including combined models.
n=numel(used); p0=zeros(1,4*n+1);lb=p0;ub=p0;
minAmp = 1e-8;  % practically zero but respects strict sign bounds
for j=1:n
    idx=(j-1)*4+(1:4);
    switch used{j}
        case 'NE'
            amp0 = -0.001;
            ampBounds = [-0.05, -minAmp];
        case 'ACh'
            amp0 = 0.001;
            ampBounds = [minAmp, 0.05];
        case 'Pupil'
            amp0 = 0.001;
            ampBounds = [-0.05, 0.05];
        otherwise
            error('Unknown predictor: %s',used{j});
    end
    p0(idx)=[amp0 3.6 0.18 0.1];
    lb(idx)=[ampBounds(1) 1.1 0.04 0];
    ub(idx)=[ampBounds(2) 8.0 2.0 cfg.kernelLengthSec];
end
p0(end)=mean(D.CBV(mask),'omitnan');
range=max(abs(D.CBV(mask)));
range=max(range,0.01);
lb(end)=-10*range;ub(end)=10*range;
objective=@(p)fitObjective(p,D,used,mask,cfg);
opt=optimoptions('fmincon','Algorithm','interior-point','Display','off', ...
    'MaxIterations',5000,'MaxFunctionEvaluations',200000);
best=Inf;pBest=[];exitFlag=NaN;
for it=1:round(cfg.nStarts)
    start=p0;
    if it>1
        for j=1:n
            idx=(j-1)*4+(1:4);
            start(idx(1))=p0(idx(1))*(0.5+rand()*1.5);
            start(idx(2))=2+rand()*3;
            start(idx(3))=0.08+rand()*0.4;
            start(idx(4))=rand()*0.8;
        end
    end
    [p,f,flag]=fmincon(objective,start,[],[],[],[],lb,ub,[],opt);
    if isfinite(f)&&f<best,best=f;pBest=p;exitFlag=flag;end
end
if isempty(pBest),error('No finite optimizer solution');end
info=struct('SSE',best,'exitflag',exitFlag,'nStarts',round(cfg.nStarts));
end

function loss=fitObjective(p,D,used,mask,cfg)
[pred]=predictOne(p,D,used,cfg);
r=D.CBV(mask)-pred(mask);
if any(~isfinite(r)),loss=realmax/100;else,loss=sum(r.^2);end
end

function [y,parts,kernels,tk]=predictOne(p,D,used,cfg)
tk=(0:1/cfg.fs:cfg.kernelLengthSec)';
y=ones(numel(D.CBV),1)*p(end);
parts=struct();kernels=struct();
for j=1:numel(used)
    s=used{j};idx=(j-1)*4+(1:4);h=gammaKernel(p(idx),tk);
    x=D.(s)(:);
    if any(~isfinite(x))
        good=find(isfinite(x));
        if numel(good)<2,error('Insufficient finite predictor data: %s',s);end
        x=interp1(good,x(good),(1:numel(x))','linear','extrap');
    end
    component=applyKernel(x,h,cfg.fs);
    y=y+component;parts.(s)=component;kernels.(s)=h;
end
end

function h=gammaKernel(p,t)
% Safe gamma at t-delay==0 (shape > 1); sign controlled by bounds.
z=t-p(4);h=zeros(size(t));good=z>0;
h(good)=p(1)*exp((p(2)-1).*log(z(good))-z(good)./p(3) ...
    -p(2)*log(p(3))-gammaln(p(2)));
end

function y=applyKernel(x,h,fs)
% Matches original attached code's discrete convolution (no dt multiplier).
n=min(round(5*fs),floor((numel(x)-1)/2));
if n>0,a=[flipud(x(1:n));x;flipud(x(end-n+1:end))];else,a=x;end
z=filter(h,1,a);y=z(n+1:n+numel(x));
end

function M=metrics(actual,pred,k)
y=actual(:);p=pred(:);good=isfinite(y)&isfinite(p);y=y(good);p=p(good);
n=numel(y);sse=sum((y-p).^2);sst=sum((y-mean(y)).^2);
M=struct('N',n,'r',NaN,'R2',NaN,'RMSE',NaN,'AIC',NaN,'AICc',NaN);
if n==0,return;end
M.RMSE=sqrt(sse/n);
if sst>0,M.R2=1-sse/sst;end
if n>2&&std(p)>0&&std(y)>0,M.r=corr(y,p);end
if n>k+1
    M.AIC=n*log(max(sse/n,realmin))+2*k;
    M.AICc=M.AIC+2*k*(k+1)/(n-k-1);
end
end

function ci=ciRows(X)
ci=[];if isempty(X),return;end
N=sum(isfinite(X),1);se=std(X,0,1,'omitnan')./sqrt(max(1,N));
tc=nan(size(N));keep=N>1;tc(keep)=tinv(0.975,N(keep)-1);
ci=(se.*tc)';
end

function plotModel(m,D,Ts,col,outDir,cfg)
% Clean publication-style 2x3 model figure.
% Fit metrics are in small independent boxes, never in the panel titles.
% No changes to model fitting, predictions, or statistics.

fig = figure('Color','w','Name',m.name, ...
    'Units','inches','Position',[1 1 7.3 6.2]);
tlo = tiledlayout(fig,2,3,'Padding','compact','TileSpacing','loose');

fsAx = 10;
fsTitle = 11;
fsStats = 9;
lwObs = 1.8;
lwPred = 1.7;

% Training fit
ax = nexttile(tlo,1); hold(ax,'on');
hObs = plot(ax,D.time,D.CBV,'Color',col.CBV,'LineWidth',lwObs);
hPred = plot(ax,D.time,m.trainingPrediction,'k','LineWidth',lwPred);
xlim(ax,cfg.fitWindowSec);
xlabel(ax,'Time (s)'); ylabel(ax,'CBV');
title(ax,'Stim fit','FontSize',fsTitle,'FontWeight','bold');
axis(ax,'square');
% Put legend in this panel only. Avoid stats text/legend collision.
legend(ax,[hObs,hPred],{'CBV','Predicted'}, ...
    'Location','southoutside','Orientation','horizontal', ...
    'FontSize',8,'Box','off','Color','none','EdgeColor','none');
addModelMetricsSubtitle(ax,m.trainMetrics,fsStats);

% Kernels
ax = nexttile(tlo,2); hold(ax,'on');
for j = 1:numel(m.signals)
    key = m.signals{j};
    plot(ax,m.kernelTime,m.kernels.(key), ...
        'LineWidth',1.8,'Color',col.(key));
end
xlabel(ax,'Lag (s)'); ylabel(ax,'Kernel amp.');
title(ax,'Kernels','FontSize',fsTitle,'FontWeight','bold');
legend(ax,m.signals, ...
    'Location','southoutside','Orientation','horizontal', ...
    'FontSize',8,'Box','off','Color','none','EdgeColor','none');
axis(ax,'square');

% Four sleep transitions
for it = 1:min(numel(Ts),4)
    ax = nexttile(tlo,it+2); hold(ax,'on');
    tr = Ts(it);
    test = m.tests.(tr.name);
    shortName = prettyTransitionName(tr.name);

    if strcmp(test.status,'TESTED')
        plot(ax,tr.time,tr.CBV,'Color',col.CBV,'LineWidth',lwObs);
        plot(ax,tr.time,test.prediction,'k','LineWidth',lwPred);
        % Metrics are added as a subtitle AFTER the panel title below.
    else
        text(ax,0.5,0.5,test.status,'Units','normalized', ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'Interpreter','none','FontSize',8);
    end
    xlabel(ax,'Time (s)'); ylabel(ax,'CBV');
    title(ax,shortName,'Interpreter','none', ...
        'FontSize',fsTitle,'FontWeight','bold');
    if strcmp(test.status,'TESTED')
        addModelMetricsSubtitle(ax,test.metrics,fsStats);
    end
    axis(ax,'square');
end

set(findall(fig,'Type','axes'), ...
    'FontName','Arial','FontSize',fsAx,'Box','off');
sgtitle(tlo,['Model: ' m.name], ...
    'Interpreter','none','FontName','Arial', ...
    'FontSize',13,'FontWeight','bold');

% Save unchanged size for MATLAB .fig and 300-DPI PNG.
stub = regexprep(m.name,'[^a-zA-Z0-9]+','_');
savefig(fig,fullfile(outDir,['Model_' stub '.fig']));

% US Letter PORTRAIT 8.5 x 11 in, no export-time scaling.
figPos = get(fig,'Position');
figW = figPos(3); figH = figPos(4);
pageW = 8.5; pageH = 11;
assert(figW<=pageW && figH<=pageH, ...
    'Figure size exceeds US Letter portrait page.');
set(fig,'PaperUnits','inches', ...
    'PaperSize',[pageW pageH], ...
    'PaperOrientation','portrait', ...
    'PaperPositionMode','manual', ...
    'PaperPosition',[(pageW-figW)/2 (pageH-figH)/2 figW figH]);
print(fig,fullfile(outDir,['Model_' stub '.pdf']),'-dpdf','-painters');
exportgraphics(fig,fullfile(outDir,['Model_' stub '.png']),'Resolution',300);
close(fig);
end

function addModelMetricsSubtitle(ax,M,fsStats)
% Keep fit metrics OUTSIDE the data region: no overlap with traces,
% no opaque background or textbox border.
label = sprintf('r = %.2f    R^2 = %.2f',M.r,M.R2);
subtitle(ax,label, ...
    'FontName','Arial','FontSize',fsStats, ...
    'FontWeight','normal','Interpreter','tex');
end

function shortName = prettyTransitionName(name)
switch char(name)
    case 'AWAKEtoNREM'
        shortName='Awake-NREM';
    case 'NREMtoAWAKE'
        shortName='NREM-Awake';
    case 'NREMtoREM'
        shortName='NREM-REM';
    case 'REMtoAWAKE'
        shortName='REM-Awake';
    otherwise
        shortName=strrep(char(name),'to','-');
end
end


function plotAllModelsComparison(models,D,Ts,outDir,cfg)
% Comparison figures across all successfully fitted models.
% Figure 1 overlays all model predictions on the same 2x3 trace layout.
% Figure 2 compares kernels in a larger 2x3 layout for easier reading.

valid=cellfun(@(m)isstruct(m)&&isfield(m,'status')&& ...
    strcmp(m.status,'FITTED')&&isfield(m,'trainingPrediction'),models);
models=models(valid);
if isempty(models)
    warning('No successfully fitted models for comparison plots.');
    return
end

% Consistent colors assigned by model identity.
modelNames={'NE','ACh','NE+ACh','Pupil','NE+Pupil','ACh+Pupil','NE+ACh+Pupil'};
modelColors=[0.4660 0.6740 0.1880; ...  % NE
             0      0.4470 0.7410; ...  % ACh
             0.0000 0.5500 0.6500; ...  % NE+ACh
             0.32   0.32   0.32;   ...  % Pupil
             0.60   0.32   0.65;   ...  % NE+Pupil
             0.90   0.51   0.10;   ...  % ACh+Pupil
             0.66   0.18   0.35];       % NE+ACh+Pupil
C=zeros(numel(models),3);
for k=1:numel(models)
    idx=find(strcmp(modelNames,models{k}.name),1);
    if isempty(idx)
        C(k,:)=[0.4 0.4 0.4];
    else
        C(k,:)=modelColors(idx,:);
    end
end

obsColor=[0.635 0.078 0.184];

% ================================================================
% Figure 1: TRAINING / SUMMED KERNEL / FOUR SLEEP TRANSITIONS
% Larger 2x3 figure for readability.
% ================================================================
fig=figure('Color','w','Name','All Models - CBV Predictions', ...
    'Units','inches','Position',[1 1 7.8 8.8]);
tlo=tiledlayout(fig,2,3,'Padding','compact','TileSpacing','compact');
ax=gobjects(6,1);
for tile=1:6
    ax(tile)=nexttile(tlo,tile);
    hold(ax(tile),'on');
end

% Training fit
plot(ax(1),D.time,D.CBV,'Color',obsColor,'LineWidth',2.3,'DisplayName','Observed CBV');
for k=1:numel(models)
    m=models{k};
    plot(ax(1),D.time,m.trainingPrediction,'Color',C(k,:), ...
        'LineWidth',1.35,'DisplayName',m.name);
end
xlim(ax(1),cfg.fitWindowSec);
xlabel(ax(1),'Time (s)'); ylabel(ax(1),'CBV'); title(ax(1),'Stim fit');

% Summed kernels
for k=1:numel(models)
    m=models{k};
    hTotal=zeros(size(m.kernelTime));
    for j=1:numel(m.signals)
        thisKernel=m.kernels.(m.signals{j});
        hTotal=hTotal+thisKernel(:);
    end
    plot(ax(2),m.kernelTime,hTotal,'Color',C(k,:), ...
        'LineWidth',1.45,'DisplayName',m.name);
end
xlabel(ax(2),'Lag (s)'); ylabel(ax(2),'Kernel amp.');
title(ax(2),'Summed kernels');
xlim(ax(2),[0 cfg.kernelLengthSec]);
yline(ax(2),0,':','Color',[0.7 0.7 0.7],'HandleVisibility','off');

% Transition predictions
for it=1:min(4,numel(Ts))
    a=ax(it+2);
    tr=Ts(it);
    if ~isempty(tr.time) && ~isempty(tr.CBV)
        plot(a,tr.time,tr.CBV,'Color',obsColor, ...
            'LineWidth',2.3,'DisplayName','Observed CBV');
    end
    for k=1:numel(models)
        m=models{k};
        if ~isfield(m.tests,tr.name), continue; end
        test=m.tests.(tr.name);
        if strcmp(test.status,'TESTED') && isfield(test,'prediction') && ...
                numel(test.prediction)==numel(tr.time)
            plot(a,tr.time,test.prediction,'Color',C(k,:), ...
                'LineWidth',1.35,'DisplayName',m.name);
        end
    end
    xlabel(a,'Time (s)'); ylabel(a,'CBV');
    title(a,prettyTransitionName(tr.name),'Interpreter','none');
    if ~isempty(tr.time)
        xlim(a,[min(tr.time) max(tr.time)]);
    end
end

set(ax,'FontName','Arial','FontSize',9,'LineWidth',1.0,'Box','off');
for k=1:6
    axis(ax(k),'square');
end

% Shared legend outside the axes.
legendHandles=gobjects(numel(models)+1,1);
legendLabels=cell(numel(models)+1,1);
legendHandles(1)=plot(ax(1),NaN,NaN,'Color',obsColor,'LineWidth',2.3);
legendLabels{1}='Observed CBV';
for k=1:numel(models)
    legendHandles(k+1)=plot(ax(1),NaN,NaN,'Color',C(k,:),'LineWidth',1.5);
    legendLabels{k+1}=models{k}.name;
end
lgd=legend(ax(1),legendHandles,legendLabels, ...
    'Orientation','horizontal','NumColumns',3, ...
    'Box','off','Color','none', ...
    'FontName','Arial','FontSize',8);
lgd.Layout.Tile='south';
title(tlo,'CBV prediction | model comparison','FontName','Arial','FontSize',12);
saveModelFigureLetter(fig,outDir,'AllModels_TrainingAndTransitions');

% ================================================================
% Figure 2: KERNEL COMPARISON IN A CLEARER 2x3 LAYOUT
% Top row: standalone-model kernels for each predictor.
% Bottom row: same predictor across multi-signal models.
% ================================================================
figK=figure('Color','w','Name','All Models - Kernel Comparison', ...
    'Units','inches','Position',[1 1 7.8 8.8]);
tk=tiledlayout(figK,2,3,'Padding','compact','TileSpacing','compact');
predictors={'NE','ACh','Pupil'};
standaloneMap=struct('NE','NE','ACh','ACh','Pupil','Pupil');
combinedLists=struct();
combinedLists.NE={'NE+ACh','NE+Pupil','NE+ACh+Pupil'};
combinedLists.ACh={'NE+ACh','ACh+Pupil','NE+ACh+Pupil'};
combinedLists.Pupil={'NE+Pupil','ACh+Pupil','NE+ACh+Pupil'};

% Helper lookup by model name.
nameToIdx=containers.Map();
for k=1:numel(models)
    nameToIdx(models{k}.name)=k;
end

for p=1:3
    pred=predictors{p};

    % --- top row: standalone model only ---
    a=nexttile(tk,p); hold(a,'on');
    standaloneName=standaloneMap.(pred);
    if isKey(nameToIdx,standaloneName)
        k=nameToIdx(standaloneName);
        m=models{k};
        plot(a,m.kernelTime,m.kernels.(pred),'Color',C(k,:), ...
            'LineWidth',2.1,'DisplayName',m.name);
        lgd=legend(a,m.name,'Location','southoutside','Box','off', ...
            'Color','none','FontName','Arial','FontSize',8);
        lgd.ItemTokenSize=[12 8];
    else
        text(a,0.5,0.5,'Standalone model unavailable','Units','normalized', ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontName','Arial','FontSize',9);
    end
    yline(a,0,':','Color',[0.7 0.7 0.7],'HandleVisibility','off');
    title(a,[pred ' only']);
    xlabel(a,'Lag (s)'); ylabel(a,'Kernel amp.');
    xlim(a,[0 cfg.kernelLengthSec]);
    set(a,'FontName','Arial','FontSize',9,'LineWidth',1,'Box','off');
    axis(a,'square');

    % --- bottom row: multi-signal models containing predictor ---
    a=nexttile(tk,p+3); hold(a,'on');
    legendH=gobjects(0); legendTxt={};
    theseNames=combinedLists.(pred);
    for jj=1:numel(theseNames)
        thisName=theseNames{jj};
        if ~isKey(nameToIdx,thisName), continue; end
        k=nameToIdx(thisName);
        m=models{k};
        if ~ismember(pred,m.signals), continue; end
        h=plot(a,m.kernelTime,m.kernels.(pred),'Color',C(k,:), ...
            'LineWidth',1.9,'DisplayName',m.name);
        legendH(end+1)=h; %#ok<AGROW>
        legendTxt{end+1}=m.name; %#ok<AGROW>
    end
    yline(a,0,':','Color',[0.7 0.7 0.7],'HandleVisibility','off');
    title(a,[pred ' in combined models']);
    xlabel(a,'Lag (s)'); ylabel(a,'Kernel amp.');
    xlim(a,[0 cfg.kernelLengthSec]);
    set(a,'FontName','Arial','FontSize',9,'LineWidth',1,'Box','off');
    axis(a,'square');
    if ~isempty(legendH)
        lgd=legend(a,legendH,legendTxt,'Location','southoutside', ...
            'Box','off','Color','none','FontName','Arial','FontSize',8);
        lgd.ItemTokenSize=[12 8];
    else
        text(a,0.5,0.5,'No combined models available','Units','normalized', ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontName','Arial','FontSize',9);
    end
end

title(tk,'Learned gamma kernels by predictor','FontName','Arial','FontSize',12);
saveModelFigureLetter(figK,outDir,'AllModels_KernelComparison');
end


function plotAllTransferComparison(models,Transfers,outDir)
% Seven original NE/ACh/Pupil models, one 2x2 non-training transfer figure.
valid=cellfun(@(m)isstruct(m) && isfield(m,'status') && ...
    strcmp(m.status,'FITTED') && isfield(m,'transfers'),models);
models=models(valid);
if isempty(models)
    warning('No fitted models available for transfer comparison.');
    return
end
modelNames={'NE','ACh','NE+ACh','Pupil','NE+Pupil','ACh+Pupil','NE+ACh+Pupil'};
modelColors=[0.4660 0.6740 0.1880; 0 0.4470 0.7410; ...
    0 0.55 0.65; 0.32 0.32 0.32; 0.60 0.32 0.65; ...
    0.90 0.51 0.10; 0.66 0.18 0.35];
obsColor=[0.6350 0.0780 0.1840];
fig=figure('Color','w','Name','Transfer: behaviors and stimuli', ...
    'Units','inches','Position',[1 1 7.7 8.4]);
tlo=tiledlayout(fig,2,2,'Padding','compact','TileSpacing','loose');
titles={'Whisking','Movement','Ipsilateral stimulation','Auditory stimulation'};
for it=1:4
    ax=nexttile(tlo,it); hold(ax,'on');
    tr=Transfers(it); nPred=0;
    if ~isempty(tr.time) && ~isempty(tr.CBV) && numel(tr.time)==numel(tr.CBV)
        plot(ax,tr.time,tr.CBV,'Color',obsColor,'LineWidth',2, ...
            'DisplayName','Observed CBV');
    end
    for k=1:numel(models)
        m=models{k};
        if ~isfield(m.transfers,tr.name),continue;end
        test=m.transfers.(tr.name);
        if ~strcmp(test.status,'TESTED') || ...
                numel(test.prediction)~=numel(tr.time),continue;end
        idx=find(strcmp(modelNames,m.name),1);
        if isempty(idx),color=[0.5 0.5 0.5];else,color=modelColors(idx,:);end
        plot(ax,tr.time,test.prediction,'Color',color, ...
            'LineWidth',1.25,'DisplayName',m.name);
        nPred=nPred+1;
    end
    if nPred==0
        text(ax,.5,.5,'No usable matched transfer data', ...
            'Units','normalized','HorizontalAlignment','center', ...
            'VerticalAlignment','middle','FontSize',9);
    end
    if ~isempty(tr.time),xlim(ax,[min(tr.time) max(tr.time)]);end
    xlabel(ax,'Time (s)');ylabel(ax,'CBV');title(ax,titles{it});
    set(ax,'FontName','Arial','FontSize',10,'Box','off');axis(ax,'square');
end
% Shared legend with consistent model colors; no axes or traces obscured.
ax=nexttile(tlo,1);
h=gobjects(numel(modelNames)+1,1);
labels=[{'Observed CBV'},modelNames];
h(1)=plot(ax,NaN,NaN,'Color',obsColor,'LineWidth',2);
for k=1:numel(modelNames)
    h(k+1)=plot(ax,NaN,NaN,'Color',modelColors(k,:), 'LineWidth',1.5);
end
lgd=legend(ax,h,labels,'Location','southoutside', ...
    'Orientation','horizontal','NumColumns',4,'Box','off', ...
    'FontName','Arial','FontSize',7);
lgd.Layout.Tile='south';
title(tlo,'CBV prediction | cross-condition transfer', ...
    'FontName','Arial','FontSize',12);
saveModelFigureLetter(fig,outDir,'AllModels_TransferBehaviorsAndStimuli');
end

function saveModelFigureLetter(fig,outDir,stub)
% Figure created at its physical print size; Letter portrait page is not
% used to shrink or enlarge it during PDF export.
savefig(fig,fullfile(outDir,[stub '.fig']));
figPos=get(fig,'Position');w=figPos(3);h=figPos(4);
assert(w<=8.5&&h<=11,'Figure exceeds US Letter portrait page.');
set(fig,'PaperUnits','inches','PaperSize',[8.5 11], ...
    'PaperOrientation','portrait','PaperPositionMode','manual', ...
    'PaperPosition',[(8.5-w)/2 (11-h)/2 w h]);
print(fig,fullfile(outDir,[stub '.pdf']),'-dpdf','-painters');
exportgraphics(fig,fullfile(outDir,[stub '.png']),'Resolution',300);
close(fig);
end
