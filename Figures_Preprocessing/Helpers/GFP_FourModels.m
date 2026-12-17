function GFP_FourModels(cfg)
% Original FiberData is read-only. Existing five-model caches may be reused.
if nargin==0, cfg=GFP_FourModel_Config(); end
assert(~cfg.RebuildData || (cfg.FitModels && cfg.EvaluateModels),'Rebuilding requires fitting and evaluation.');
assert(~cfg.FitModels || cfg.EvaluateModels,'Refitting requires evaluation.');
assert(ismember(cfg.histogramBins,[50 100 200]));
out=cfg.outputRoot; prior=cfg.previousRoot;
assert(~strcmpi(out,prior),'Use a separate final output folder.');
assert(~startsWith(lower(out),lower([cfg.sourceRoot filesep])),'Output must be outside FiberData root.');
if ~isfolder(out), mkdir(out); end
results=fullfile(out,'Results'); if ~isfolder(results), mkdir(results); end
if cfg.RebuildData
    cache=fullfile(out,'NativeCache'); if ~isfolder(cache), mkdir(cache); end
    index=buildCache(cfg,cache);
    cacheSettings=struct('slowWinSec',cfg.slowWinSec,'trimStartSec',cfg.trimStartSec,'trimEndSec',cfg.trimEndSec);
    save(fullfile(out,'Index.mat'),'index','cacheSettings','cache');
    historical=[]; if isfile(cfg.hemoModelFile), historical=load(cfg.hemoModelFile); end
    save(fullfile(out,'HistoricalModel.mat'),'historical');
else
    if isfile(fullfile(out,'Index.mat'))
        S=load(fullfile(out,'Index.mat')); cache=S.cache;
    else
        S=load(fullfile(prior,'Index.mat')); cache=fullfile(prior,'NativeCache');
    end
    index=S.index; cacheSettings=S.cacheSettings;
    assert(cacheSettings.slowWinSec==cfg.slowWinSec && cacheSettings.trimStartSec==cfg.trimStartSec && cacheSettings.trimEndSec==cfg.trimEndSec,'Cache settings changed.');
    assert(isfolder(cache),'Native cache not found: %s',cache);
    save(fullfile(out,'Index.mat'),'index','cacheSettings','cache');
    if ~isfile(fullfile(out,'HistoricalModel.mat'))
        if isfile(fullfile(prior,'HistoricalModel.mat'))
            copyfile(fullfile(prior,'HistoricalModel.mat'),fullfile(out,'HistoricalModel.mat'));
        else
            assert(isfile(cfg.hemoModelFile),'Saved slow-fast coefficient file not found.');
            historical=load(cfg.hemoModelFile); save(fullfile(out,'HistoricalModel.mat'),'historical');
        end
    end
    if ~isfile(fullfile(out,'SourceAudit.csv')) && isfile(fullfile(prior,'SourceAudit.csv'))
        copyfile(fullfile(prior,'SourceAudit.csv'),fullfile(out,'SourceAudit.csv'));
    end
end
if cfg.FitModels
    [models,training]=fitModels(cfg,index,cache);
else
    modelPath=fullfile(out,'Models.mat'); if ~isfile(modelPath), modelPath=fullfile(prior,'Models.mat'); end
    S=load(modelPath,'models','training','cfg'); models=S.models; training=S.training;
    assert(S.cfg.histogramBins==cfg.histogramBins && S.cfg.fitFs==cfg.fitFs && S.cfg.slowWinSec==cfg.slowWinSec,'Fitting settings changed.');
end
for field={'JointCBV','Joint405'}
    if isfield(models,field{1}), models=rmfield(models,field{1}); end
    if ismember(field{1},training.Properties.VariableNames), training(:,field)=[]; end
end
save(fullfile(out,'Models.mat'),'models','training','cfg');
C=struct2table(models); writetable(C,fullfile(out,'Coefficients.csv'));
writetable(C(string(C.HeldOut)=="ALL",:),fullfile(out,'PopulationCoefficients.csv'));
writetable(training,fullfile(out,'TrainingAudit.csv'));
writetable(C(:,{'HeldOut','Hemisphere','TrainingMice','Hist50','Hist100','Hist200'}),fullfile(out,'HistogramSensitivity.csv'));
if cfg.EvaluateModels
    evaluate(cfg,index,models,cache,results,out);
elseif ~isfile(fullfile(out,'MethodComparison.csv'))
    % Import held-out summaries only. Model ID 4 was the removed two-predictor
    % model in the original five-model package; ID 5 becomes final ID 4.
    T=readtable(fullfile(prior,'MethodComparison.csv'),'TextType','string');
    assert(all(ismember(0:4,unique(T.Model))) && all(ismember(unique(T.Model),0:5)),'Unexpected source model IDs.');
    oldFive=any(T.Model==5);
    for name={'MethodComparison.csv','MouseSummary.csv','StateComparison.csv','MouseStateSummary.csv'}
        src=fullfile(prior,name{1}); if ~isfile(src), continue; end
        A=readtable(src,'TextType','string');
        if oldFive, A(A.Model==4,:)=[]; A.Model(A.Model==5)=4; end
        writetable(A,fullfile(out,name{1}));
    end
end
labels=table((0:4)',["Uncorrected GFP";"Slow-fast CBV regression";"Histogram-based CBV regression";"405-nm reference regression";"Joint slow-fast CBV and 405-nm regression"],'VariableNames',{'Model','Method'});
writetable(labels,fullfile(out,'ModelKey.csv'));
if cfg.MakeFigures, GFP_FourModel_Figures(cfg,index,models,cache,out); end
fprintf('Finished: %s\n',out);
end

function index=buildCache(cfg,cache)
files=dir(fullfile(cfg.sourceRoot,'**','*_FiberData.mat'));
index=table(); audit={};
for m=1:numel(cfg.animals)
    mouse=cfg.animals{m}; ff=files(startsWith({files.name},[mouse '_']));
    assert(~isempty(ff),'No FiberData for %s',mouse);
    assert(numel(unique({ff.name}))==numel(ff),'Duplicate source filenames for %s',mouse);
    for k=1:numel(ff)
        path=fullfile(ff(k).folder,ff(k).name); S=load(path,'FiberData'); F=S.FiberData; clear S
        for h=1:numel(cfg.hemispheres{m})
            hemi=cfg.hemispheres{m}{h}; stem=[erase(ff(k).name,'_FiberData.mat') '_' hemi];
            try
                Fs=double(F.params.DataFs); assert(isscalar(Fs)&&Fs>100,'Expected native Fs');
                tag='ACh'; if strcmp(hemi,'RH'), tag='NE'; end
                A=F.(tag).expC_p; B=F.(tag).dFF0_p;
                n=size(F.RawData.(['Raw_' hemi]),1);
                Y=double([A.F465(:) A.F560(:) A.F405(:) B.F465(:)]);
                assert(size(Y,1)==n && numel(B.F560)==n && isequaln(A.F560(:),B.F560(:)),'Saved native lengths or CBV mismatch');
                idx=(floor(cfg.trimStartSec*Fs)+1):(n-floor(cfg.trimEndSec*Fs));
                assert(numel(idx)>Fs*60,'Too short'); Y=Y(idx,:);
                assert(all(isfinite(Y(:))),'Nonfinite native data');
                assert(all(std(Y(:,1:3),0,1)>0),'Constant reference or GFP');
                e=min(size(Y,1),round(2*Fs));
                assert(all(any(diff(Y(1:e,1:3)),1)) && all(any(diff(Y(end-e+1:end,1:3)),1)),'Unexpected endpoint padding');
                w=max(3,round(cfg.slowWinSec*Fs)); w=w+mod(w+1,2);
                slow=movmedian(Y(:,2),w); fast=Y(:,2)-slow;
                [state,stim,behaviorStatus]=behavior(cfg,ff(k),Fs,numel(idx),hemi);
                save(fullfile(cache,[stem '.mat']),'Y','Fs','slow','fast','state','stim','-v7.3');
                row=table(string(mouse),string(hemi),string(stem),string(path),Fs,numel(idx),string(behaviorStatus), ...
                    'VariableNames',{'Mouse','Hemisphere','Stem','Path','Fs','N','BehaviorStatus'});
                if isempty(index), index=row; else, index=[index;row]; end %#ok<AGROW>
                audit(end+1,:)={mouse,hemi,ff(k).name,'PASS',behaviorStatus}; %#ok<AGROW>
                fprintf('Cached %s\n',stem);
            catch ME
                audit(end+1,:)={mouse,hemi,ff(k).name,'SKIP',ME.message}; %#ok<AGROW>
                fprintf('Skipped %s: %s\n',stem,ME.message);
            end
        end
        clear F
    end
end
writetable(cell2table(audit,'VariableNames',{'Mouse','Hemisphere','File','Status','Detail'}),fullfile(cfg.outputRoot,'SourceAudit.csv'));
assert(~isempty(index)&&all(ismember(string(cfg.animals),index.Mouse)),'Missing eligible mouse; inspect SourceAudit');
end

function [state,stim,status]=behavior(cfg,f,Fs,n,hemi)
state=zeros(0,3); stim=zeros(0,3); status='Not requested';
if ~cfg.readBehavior, return; end
try
    stem=erase(f.name,'_FiberData.mat');
    p=load(fullfile(f.folder,[stem '_ProcData.mat']),'ProcData'); P=p.ProcData;
    r=load(fullfile(f.folder,[stem '_RawData.mat']),'RawData'); notes=r.RawData.notes; clear r
    assert(notes.trimTime==cfg.trimStartSec && cfg.trimStartSec==cfg.trimEndSec,'Trim mismatch');
    assert(abs(notes.trialDuration_sec-n/Fs)<9,'Duration mismatch');
    map=@(t)t;
    if notes.driftCorrection.enabled
        d=notes.driftCorrection.dtModel; ta=double(d.tA(:)); dt=double(d.dt_full(:));
        assert(numel(ta)==numel(dt)&&all(diff(ta)>0)&&all(isfinite(dt)),'Invalid drift model');
        map=@(t)t+interp1(ta,dt,min(max(t,ta(1)),ta(end)),'linear');
    end
    if isfield(P,'sleep') && isfield(P.sleep,'logicals') && isfield(P.sleep.logicals,'Manual')
        M=P.sleep.logicals.Manual; A=[logical(M.awakeLogical(:)) logical(M.nremLogical(:)) logical(M.remLogical(:))];
        [i,j]=find(A & (sum(A,2)==1)); state=[map((i-1)*cfg.sleepBinSec),map(i*cfg.sleepBinSec),j];
    end
    if isfield(P,'data')&&isfield(P.data,'stimulations')
        st=P.data.stimulations;
        if strcmp(hemi,'LH'), fields={'RPadSol','LPadSol','AudSol'}; else, fields={'LPadSol','RPadSol','AudSol'}; end
        for j=1:3
            if ~isfield(st,fields{j}), continue; end
            e=st.(fields{j}); e=double(e(:)); e=e(isfinite(e));
            stim=[stim;map(e),map(e+cfg.stimDurationSec),repmat(j,numel(e),1)]; %#ok<AGROW>
        end
    end
    status='Mapped';
catch ME
    state=zeros(0,3); stim=zeros(0,3); status=['Unavailable: ' ME.message];
end
end

function [models,T]=fitModels(cfg,index,cache)
% One fit per recording and hemisphere; equal session weight within each mouse.
rows={};
for k=1:height(index)
    R=load(fullfile(cache,[char(index.Stem(k)) '.mat']));
    Y=R.Y; Fs=R.Fs;
    L=GFP_LP(Y(:,1:3),Fs,1); V=GFP_Resample(L,Fs,cfg.fitFs); V=V(31:end-30,:);
    W=GFP_Resample([Y(:,1:3) R.slow R.fast],Fs,cfg.fitFs); W=W(31:end-30,:);
    try
        histB=zeros(1,3); bins=[50 100 200];
        for q=1:3, histB(q)=GFP_HistFit(V(:,2),V(:,1),bins(q)); end
        Xsf=W(:,[4 5 3]);
        assert(rank([ones(size(Xsf,1),1) Xsf])==4,'Rank deficient predictors');
        c=robustfit(Xsf,W(:,1),'bisquare');
        iso=[ones(size(V,1),1) V(:,3)]\V(:,1);
        assert(all(isfinite([c;iso])),'Nonfinite coefficients');
        rows(end+1,:)={index.Mouse(k),index.Hemisphere(k),index.Stem(k),histB(1),histB(2),histB(3),c(2),c(3),c(4),iso(1),iso(2),cond(corrcoef(Xsf)),'PASS'}; %#ok<AGROW>
    catch ME
        rows(end+1,:)={index.Mouse(k),index.Hemisphere(k),index.Stem(k),NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,string(ME.message)}; %#ok<AGROW>
    end
    fprintf('Fitted %s\n',index.Stem(k));
end
T=cell2table(rows,'VariableNames',{'Mouse','Hemisphere','Stem','Hist50','Hist100','Hist200','Slow','Fast','SF405','IsoIntercept','IsoSlope','PredictorCondition','Status'});
T.Mouse=string(T.Mouse); T.Hemisphere=string(T.Hemisphere); T.Stem=string(T.Stem); T.Status=string(T.Status);
vars={'Hist50','Hist100','Hist200','Slow','Fast','SF405'};
models=struct([]);
for h=["LH","RH"]
    for target=[string(cfg.animals),"ALL"]
        if target~="ALL" && ~any(index.Mouse==target & index.Hemisphere==h), continue; end
        mice=unique(T.Mouse(T.Status=="PASS" & T.Hemisphere==h & T.Mouse~=target));
        expected=unique(index.Mouse(index.Hemisphere==h & index.Mouse~=target));
        assert(numel(mice)>=2 && isequal(sort(mice),sort(expected)),'Incomplete fitting for %s %s',target,h);
        B=zeros(numel(mice),numel(vars));
        for m=1:numel(mice)
            keep=T.Mouse==mice(m)&T.Hemisphere==h&T.Status=="PASS";
            B(m,:)=mean(T{keep,vars},1);
        end
        b=mean(B,1);
        s=struct('HeldOut',target,'Hemisphere',h,'TrainingMice',strjoin(mice,','),'NTrainingMice',numel(mice), ...
            'Hist50',b(1),'Hist100',b(2),'Hist200',b(3),'Slow',b(4),'Fast',b(5),'SF405',b(6));
        if isempty(models), models=s; else, models=[models;s]; end %#ok<AGROW>
    end
end
end

function evaluate(cfg,index,models,cache,results,out)
rows={}; states={};
for k=1:height(index)
    stem=char(index.Stem(k)); R=load(fullfile(cache,[stem '.mat']));
    b=models([models.HeldOut]==index.Mouse(k)&[models.Hemisphere]==index.Hemisphere(k));
    assert(isscalar(b),'Missing held-out coefficients');
    [Z,detail]=GFP_ApplyModels(R,b,cfg);
    % M2 is intrinsically 1 Hz. All other branches get one 1 Hz filter for matched metrics.
    M=Z; M(:,[1 2 4 5])=GFP_LP(Z(:,[1 2 4 5]),R.Fs,1);
    refs=GFP_LP(R.Y(:,2:3),R.Fs,1);
    for v=1:5
        a=Z(:,v); z=M(:,v); before=M(:,1);
        rows(end+1,:)={index.Mouse(k),index.Hemisphere(k),index.Stem(k),v-1,R.Fs,numel(a),mean(a),std(a),range(a),mean(z),std(z),range(z),corr(z,refs(:,1)),corr(z,refs(:,2)),sqrt(mean((before-z).^2))}; %#ok<AGROW>
    end
    sm=zeros(3,5); cnt=zeros(3,1);
    for j=1:size(R.state,1)
        e=R.state(j,:); i0=max(1,ceil(e(1)*R.Fs)+1); i1=min(size(M,1),ceil(e(2)*R.Fs));
        if i1<i0, continue; end
        sm(e(3),:)=sm(e(3),:)+sum(M(i0:i1,:),1); cnt(e(3))=cnt(e(3))+i1-i0+1;
    end
    for j=2:3
        if cnt(1)>0 && cnt(j)>0
            for v=1:5
                states(end+1,:)={index.Mouse(k),index.Hemisphere(k),index.Stem(k),v-1,j,cnt(1)/R.Fs,cnt(j)/R.Fs,sm(j,v)/cnt(j)-sm(1,v)/cnt(1)}; %#ok<AGROW>
            end
        end
    end
    save(fullfile(results,[stem '.mat']),'Z','detail','-v7.3');
    fprintf('Evaluated %s\n',stem);
end
T=cell2table(rows,'VariableNames',{'Mouse','Hemisphere','Stem','Model','Fs','N','NativeMean','NativeSD','NativeRange','MatchedMean','MatchedSD','MatchedRange','R_CBV','R_405','RMSRemoved'});
writetable(T,fullfile(out,'MethodComparison.csv'));
T.AbsR_CBV=abs(T.R_CBV); T.AbsR_405=abs(T.R_405);
T.Mouse=string(T.Mouse); T.Hemisphere=string(T.Hemisphere);
metrics={'AbsR_CBV','AbsR_405','MatchedSD','NativeSD','R_CBV','R_405','MatchedMean','RMSRemoved'};
H=groupsummary(T,{'Mouse','Hemisphere','Model'},'mean',metrics);
A=groupsummary(H,{'Mouse','Model'},'mean',strcat('mean_',metrics));
writetable(A,fullfile(out,'MouseSummary.csv'));
if isempty(states)
    S=cell2table(cell(0,8),'VariableNames',{'Mouse','Hemisphere','Stem','Model','State','AwakeSec','StateSec','StateMinusAwake'});
else
    S=cell2table(states,'VariableNames',{'Mouse','Hemisphere','Stem','Model','State','AwakeSec','StateSec','StateMinusAwake'});
end
writetable(S,fullfile(out,'StateComparison.csv'));
if ~isempty(S)
    S.Mouse=string(S.Mouse); S.Hemisphere=string(S.Hemisphere);
    H=groupsummary(S,{'Mouse','Hemisphere','Model','State'},'mean','StateMinusAwake');
    A=groupsummary(H,{'Mouse','Model','State'},'mean','mean_StateMinusAwake');
    writetable(A,fullfile(out,'MouseStateSummary.csv'));
elseif isfile(fullfile(out,'MouseStateSummary.csv'))
    delete(fullfile(out,'MouseStateSummary.csv'));
end
end
