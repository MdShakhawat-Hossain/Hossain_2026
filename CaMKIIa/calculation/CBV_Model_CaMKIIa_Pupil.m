function Outputs = CBV_Model_CaMKIIa_Pupil(runFolder, makeFigures, hemisphereSelection, FP_animalIDs, modelMode)
% Selected-animal, selected-hemisphere CaMKIIa/Pupil -> CBV gamma models.
% Requires BuildModelData_CaMKIIa.m from the updated matched-entries pipeline.
% Fits CaMKOnly, PupilOnly, CaMKPlusPupil. Same fit mask for all models.
% Transfers frozen models to Whisk, Movement, Ipsi, Auditory and four sleep transitions.
% Results are population-mean descriptive fits, NOT held-out animal validation.
if nargin<2 || isempty(makeFigures), makeFigures=true; end
if nargin<3 || ~isstruct(hemisphereSelection), error('hemisphereSelection required.'); end
if nargin<4 || isempty(FP_animalIDs), error('FP_animalIDs required.'); end
if nargin<5 || isempty(modelMode), modelMode='combined'; end
modelMode=lower(char(string(modelMode)));
assert(ismember(modelMode,{'combined','all'}),'Use combined or all.');
FP_animalIDs=cellstr(string(FP_animalIDs(:)));
assert(numel(unique(FP_animalIDs))==numel(FP_animalIDs),'Repeated animal IDs.');
for k=1:numel(FP_animalIDs)
    id=FP_animalIDs{k};
    assert(isfield(hemisphereSelection,id),'Missing hemisphereSelection for %s.',id);
    assert(ismember(upper(string(hemisphereSelection.(id))),["LH","RH","BOTH"]), ...
        'Invalid selection for %s.',id);
end
cfg=struct('kernelLengthSec',5,'fitWindow',[-5 15],'nStarts',3, ...
    'maxIterations',5000,'maxEvaluations',200000,'randomSeed',1, ...
    'CaMKInitial',[0.0025 3.6 0.18 0.02], ...
    'CaMKLower',[1e-5 2.2 0.10 0], 'CaMKUpper',[0.020 5.5 0.80 5], ...
    'PupilInitial',[0.0025 3.6 0.18 0.02], ...
    'PupilLower',[-10 1.01 0.05 0], 'PupilUpper',[10 15 10 5]);
assert(exist('fmincon','file')==2,'Optimization Toolbox fmincon required.');
meansDir=fullfile(runFolder,'Means'); outRoot=fullfile(runFolder,'models');
assert(isfolder(meansDir),'Missing mean export folder: %s',meansDir);
if ~isfolder(outRoot), mkdir(outRoot); end
stimFile=fullfile(meansDir,'stim_PopulationMeanCI_All.mat');
assert(isfile(stimFile),'Missing training export %s',stimFile);
source=BuildModelData_CaMKIIa(stimFile,[]);
assert(isfield(source.panels,'Contra_Left')||isfield(source.panels,'Contra_Right'), ...
    'No matched Contra panels. Regenerate mean export from FULL event cache.');
L=pickPanel(source,'Contra_Left',selectedIDs('Left'));
R=pickPanel(source,'Contra_Right',selectedIDs('Right'));
Outputs=struct('selectedAnimalIDs',{FP_animalIDs},'mode',modelMode,'Combined',[]);
if strcmp(modelMode,'all')
    if ~isempty(L),Outputs.Left=fitAndSave(L,'Left');end
    if ~isempty(R),Outputs.Right=fitAndSave(R,'Right');end
end
D=combineData(L,R);
assert(~isempty(D),'No selected matched training data. Check selected hemispheres and pairedEntries.');
Outputs.Combined=fitAndSave(D,'Combined');
save(fullfile(outRoot,'ModelIndex.mat'),'Outputs','-v7.3');

    function ids=selectedIDs(side)
        ids={};
        for ii=1:numel(FP_animalIDs)
            id=FP_animalIDs{ii}; mode=upper(string(hemisphereSelection.(id)));
            if (strcmp(side,'Left') && (mode=="LH"||mode=="BOTH")) || ...
                    (strcmp(side,'Right') && (mode=="RH"||mode=="BOTH"))
                ids{end+1,1}=id; %#ok<AGROW>
            end
        end
    end

    function D0=pickPanel(M,panel,ids)
        D0=[];
        if isempty(ids)||~isfield(M.panels,panel), return; end
        V=M.panels.(panel); allIDs=cellstr(string(V.animalIDs(:)));
        [present,idx]=ismember(ids,allIDs); idx=idx(present);
        if isempty(idx), return; end
        V.animalIDs=allIDs(idx);
        for signal={'CaMKIIaAnimal','CBVAnimal','PupilZAnimal'}
            s=signal{1}; assert(size(V.(s),1)==numel(allIDs),'Animal alignment error in %s',s);
            V.(s)=V.(s)(idx,:);
        end
        if isfield(V,'entries') && numel(V.entries)==numel(allIDs)
            V.entries=V.entries(idx);
        else
            V.entries=struct('AnimalID',{},'NTrials',{});
            for z=1:numel(V.animalIDs)
                V.entries(z)=struct('AnimalID',V.animalIDs{z},'NTrials',NaN); %#ok<AGROW>
            end
        end
        D0=recompute(V);
    end

    function V=recompute(V)
        V.CaMKIIa=mean(V.CaMKIIaAnimal,1,'omitnan')';
        V.CBV=mean(V.CBVAnimal,1,'omitnan')';
        V.PupilZ=mean(V.PupilZAnimal,1,'omitnan')';
    end

    function V=combineData(LL,RR)
        V=[];
        if isempty(LL)&&isempty(RR),return;end
        ref=LL;if isempty(ref),ref=RR;end
        names={'CaMKIIaAnimal','CBVAnimal','PupilZAnimal'};
        rows=cell(1,3); for c=1:3,rows{c}=nan(0,numel(ref.time));end
        ids={}; entries=struct('AnimalID',{},'NTrials',{});
        for ii=1:numel(FP_animalIDs)
            id=FP_animalIDs{ii}; mode=upper(string(hemisphereSelection.(id)));
            choices={};
            if mode=="LH"||mode=="BOTH", choices{end+1}=LL; end %#ok<AGROW>
            if mode=="RH"||mode=="BOTH", choices{end+1}=RR; end %#ok<AGROW>
            triple=cell(0,3); nTrials=0;
            for s=1:numel(choices)
                P=choices{s}; if isempty(P),continue;end
                idx=find(strcmp(cellstr(string(P.animalIDs(:))),id),1);
                if isempty(idx),continue;end
                assert(numel(P.time)==numel(ref.time)&&max(abs(P.time(:)-ref.time(:)))<1e-8, ...
                    'Time grid differs across hemispheres for %s',id);
                assert(abs(P.Fs-ref.Fs)<1e-6,'Sampling-rate mismatch for %s',id);
                v=cell(1,3);
                for c=1:3,v{c}=P.(names{c})(idx,:);end
                % Keep available signals; do not exclude an animal just for missing pupil.
                if ~all(isfinite(v{1})) || ~all(isfinite(v{2})),continue;end
                triple(end+1,:)=v; %#ok<AGROW>
                if isfield(P,'entries') && numel(P.entries)>=idx && isfinite(P.entries(idx).NTrials)
                    nTrials=nTrials+P.entries(idx).NTrials;
                end
            end
            if isempty(triple),continue;end
            for c=1:3
                rows{c}(end+1,:)=mean(vertcat(triple{:,c}),1,'omitnan'); %#ok<AGROW>
            end
            ids{end+1,1}=id; %#ok<AGROW>
            entries(end+1)=struct('AnimalID',id,'NTrials',nTrials); %#ok<AGROW>
        end
        if isempty(ids),return;end
        V=struct('time',ref.time(:),'Fs',ref.Fs,'animalIDs',{ids}, ...
            'entries',entries,'CaMKIIaAnimal',rows{1}, ...
            'CBVAnimal',rows{2},'PupilZAnimal',rows{3});
        V=recompute(V);
    end

    function outputInfo=fitAndSave(train,label)
        dst=fullfile(outRoot,label); if ~isfolder(dst),mkdir(dst);end
        save(fullfile(dst,'StimInput.mat'),'train','-v7.3');
        fprintf('Fit %s: n=%d selected animals\n',label,numel(train.animalIDs));
        Results=fitThree(train);
        Results.training=train;
        Results.selectedAnimalIDs=FP_animalIDs;
        Results.hemisphereSelection=hemisphereSelection;
        Results.Hemisphere=label;
        Results.settings=cfg;
        Results.source=stimFile;
        Results.validation='Population-mean descriptive training and same-animal cross-condition transfer; not held-out-animal validation.';
        Results.tests=struct('panel',{},'source',{},'data',{},'models',{});
        tests={fullfile(meansDir,'whisk_PopulationMeanCI_All.mat'), ...
               fullfile(meansDir,'movement_PopulationMeanCI_All.mat'), ...
               stimFile}; % Reuse stimulus export for Ipsi/Auditory transfer ONLY
        trFiles=dir(fullfile(meansDir,'*_PopulationMeanCI_Transition.mat'));
        tests=[tests,fullfile({trFiles.folder},{trFiles.name})];
        if isempty(trFiles),warning('No transition population mean export found in %s',meansDir);end
        for ff=1:numel(tests)
            if ~isfile(tests{ff}),warning('Missing transfer source: %s',tests{ff});continue;end
            Tsrc=BuildModelData_CaMKIIa(tests{ff},[]);
            panelNames=fieldnames(Tsrc.panels); bases={};
            for pp=1:numel(panelNames)
                nm=panelNames{pp};
                if endsWith(nm,'_Left'), bases{end+1}=nm(1:end-5);end %#ok<AGROW>
                if endsWith(nm,'_Right'),bases{end+1}=nm(1:end-6);end %#ok<AGROW>
            end
            bases=unique(bases,'stable');
            for bb=1:numel(bases)
                base=bases{bb};
                % Contra is TRAINING data; never report it as a transfer test.
                if strcmp(tests{ff},stimFile) && ~ismember(base,{'Ipsi','Auditory'})
                    continue;
                end
                TL=pickPanel(Tsrc,[base '_Left'],selectedIDs('Left'));
                TR=pickPanel(Tsrc,[base '_Right'],selectedIDs('Right'));
                if strcmp(label,'Left'), T=TL;
                elseif strcmp(label,'Right'),T=TR;
                else,T=combineData(TL,TR);end
                if isempty(T),continue;end
                result=struct('panel',[base '_' label],'source',tests{ff},'data',T,'models',struct());
                modelNames=fieldnames(Results.models);
                for mm=1:numel(modelNames)
                    name=modelNames{mm}; modelResult=Results.models.(name);
                    if ~strcmp(modelResult.status,'FITTED'),continue;end
                    [pred,valid]=predict(modelResult.model,T);
                    if ~valid,result.models.(name)=struct('status','SKIPPED: predictor unavailable');continue;end
                    result.models.(name)=struct('status','TESTED','prediction',pred, ...
                        'metrics',metrics(T.CBV,pred.prediction,numel(modelResult.model.parameters)));
                end
                Results.tests(end+1)=result; %#ok<AGROW>
            end
        end
        % Explicit listing makes missing test panels easy to diagnose.
        fprintf('%s transfer panels: %d\n',label,numel(Results.tests));
        for j=1:numel(Results.tests),fprintf('  %s\n',Results.tests(j).panel);end
        save(fullfile(dst,'ModelResults.mat'),'Results','-v7.3');
        names=fieldnames(Results.models); rows={};
        for mm=1:numel(names)
            F=Results.models.(names{mm});
            rows(end+1,:)={names{mm},F.status,F.metrics.r,F.metrics.R2, ...
                F.metrics.RMSE,F.metrics.AIC,F.metrics.AICc,F.exitflag}; %#ok<AGROW>
        end
        summary=cell2table(rows,'VariableNames',{'Model','Status','r','R2','RMSE','AIC','AICc','ExitFlag'});
        writetable(summary,fullfile(dst,'TrainingMetrics.csv'));
        testRows={};
        for jj=1:numel(Results.tests)
            T=Results.tests(jj);
            for mm=1:numel(names)
                nm=names{mm}; if ~isfield(T.models,nm),continue;end
                M=T.models.(nm);if ~isfield(M,'metrics'),continue;end
                testRows(end+1,:)={nm,T.panel,M.metrics.r,M.metrics.R2,M.metrics.RMSE}; %#ok<AGROW>
            end
        end
        if ~isempty(testRows)
            writetable(cell2table(testRows,'VariableNames', ...
                {'Model','TestPanel','r','R2','RMSE'}),fullfile(dst,'TransferMetrics.csv'));
        end
        if makeFigures,PlotCachedModel_CaMKIIa(Results,dst);end
        outputInfo=struct('folder',dst,'nAnimals',numel(train.animalIDs), ...
            'nTransferPanels',numel(Results.tests),'comparison',summary);
    end

    function F=fitThree(T)
        modelSpecs={{'CaMKOnly',{'CaMKIIa'}}, ...
                    {'PupilOnly',{'PupilZ'}}, ...
                    {'CaMKPlusPupil',{'CaMKIIa','PupilZ'}}};
        F=struct('models',struct());
        common=isfinite(T.CBV(:)) & isfinite(T.CaMKIIa(:)) & isfinite(T.PupilZ(:)) & ...
            T.time(:)>=cfg.fitWindow(1) & T.time(:)<=cfg.fitWindow(2);
        if nnz(common)<30
            % Permit CaMK-only even if pupil missing, but flag unavailable comparisons.
            common=isfinite(T.CBV(:)) & isfinite(T.CaMKIIa(:)) & ...
                T.time(:)>=cfg.fitWindow(1) & T.time(:)<=cfg.fitWindow(2);
            warning('No common pupil-inclusive fit mask; model comparisons may be unavailable.');
        end
        F.fitMask=common; F.time=T.time; F.target=T.CBV; F.animalIDs=T.animalIDs;
        for ii=1:numel(modelSpecs)
            spec=modelSpecs{ii}; name=spec{1}; sig=spec{2};
            emptyMetrics=metrics([],[],1);
            item=struct('status','SKIPPED: insufficient predictor data', ...
                'model',struct(),'prediction',struct(), ...
                'metrics',emptyMetrics,'exitflag',NaN,'optimizer',struct());
            valid=common;
            for s=1:numel(sig),valid=valid & isfinite(T.(sig{s})(:));end
            if nnz(valid)<30,F.models.(name)=item;continue;end
            p0=[];lb=[];ub=[];
            for s=1:numel(sig)
                if strcmp(sig{s},'CaMKIIa')
                    p0=[p0 cfg.CaMKInitial];lb=[lb cfg.CaMKLower];ub=[ub cfg.CaMKUpper]; %#ok<AGROW>
                else
                    p0=[p0 cfg.PupilInitial];lb=[lb cfg.PupilLower];ub=[ub cfg.PupilUpper]; %#ok<AGROW>
                end
            end
            p0=[p0 mean(T.CBV(valid),'omitnan')]; lb=[lb -Inf];ub=[ub Inf];
            model=struct('parameters',p0,'signals',{sig},'Fs',T.Fs, ...
                'kernelLengthSec',cfg.kernelLengthSec);
            options=optimoptions('fmincon','Display','off', ...
                'MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations);
            best=Inf; bestP=[]; bestFlag=NaN; bestOut=struct();
            oldrng=rng; cleanrng=onCleanup(@()rng(oldrng)); %#ok<NASGU>
            rng(cfg.randomSeed);
            for start=1:cfg.nStarts
                pStart=p0;
                if start>1
                    for s=1:numel(sig)
                        ix=(s-1)*4+(1:4);
                        pStart(ix)=lb(ix)+(ub(ix)-lb(ix)).*rand(1,4);
                    end
                end
                objective=@(p)objectiveFn(p,model,T,valid);
                try
                    [pValue,score,flag,detail]=fmincon(objective,pStart,[],[],[],[],lb,ub,[],options);
                    if isfinite(score)&&score<best
                        best=score;bestP=pValue;bestFlag=flag;bestOut=detail;
                    end
                catch ME
                    warning('Fit %s start %d: %s',name,start,ME.message);
                end
            end
            if isempty(bestP),item.status='FAILED: no finite optimization'; F.models.(name)=item;continue;end
            model.parameters=bestP; [pred,ok]=predict(model,T);
            if ~ok,item.status='FAILED: prediction invalid';F.models.(name)=item;continue;end
            item=struct('status','FITTED','model',model,'prediction',pred, ...
                'metrics',metrics(T.CBV(valid),pred.prediction(valid),numel(bestP)), ...
                'exitflag',bestFlag,'optimizer',bestOut,'fitMask',valid);
            F.models.(name)=item;
            fprintf('  %-16s r=%.3f R2=%.3f AICc=%.2f\n',name, ...
                item.metrics.r,item.metrics.R2,item.metrics.AICc);
        end
    end

    function errorValue=objectiveFn(p,model,T,mask)
        model.parameters=p;[y,ok]=predict(model,T);
        if ~ok,errorValue=realmax/100;return;end
        residual=T.CBV(mask)-y.prediction(mask);
        errorValue=sum(residual.^2);
        if ~isfinite(errorValue),errorValue=realmax/100;end
    end

    function [P,ok]=predict(model,T)
        ok=false;P=struct();
        if abs(model.Fs-T.Fs)>1e-6,return;end
        n=numel(T.CBV); tk=(0:1/model.Fs:model.kernelLengthSec)';
        P=struct('prediction',ones(n,1)*model.parameters(end),'kernelTime',tk, ...
            'kernels',struct(),'parts',struct());
        for ss=1:numel(model.signals)
            signal=model.signals{ss};
            if ~isfield(T,signal) || isempty(T.(signal)),return;end
            x=T.(signal)(:);
            if numel(x)~=n || nnz(isfinite(x))<2,return;end
            if any(~isfinite(x))
                good=find(isfinite(x));
                x=interp1(good,x(good),(1:numel(x))','linear','extrap');
            end
            ix=(ss-1)*4+(1:4);p=model.parameters(ix);
            tRel=tk-p(4);h=zeros(size(tk)); q=tRel>0;
            h(q)=p(1)*exp((p(2)-1)*log(tRel(q))-tRel(q)/p(3)-p(2)*log(p(3))-gammaln(p(2)));
            pre=min(round(5*T.Fs),floor((n-1)/2));
            if pre>0,padded=[flipud(x(1:pre));x;flipud(x(end-pre+1:end))];else,padded=x;end
            filtered=filter(h,1,padded); component=filtered(pre+1:pre+n);
            P.parts.(signal)=component;P.kernels.(signal)=h;
            P.prediction=P.prediction+component;
        end
        ok=all(isfinite(P.prediction));
    end

    function M=metrics(y,p,k)
        y=y(:);p=p(:);g=isfinite(y)&isfinite(p);y=y(g);p=p(g);
        n=numel(y);M=struct('N',n,'SSE',NaN,'r',NaN,'R2',NaN, ...
            'RMSE',NaN,'AIC',NaN,'AICc',NaN);
        if n<1,return;end
        SSE=sum((y-p).^2);SST=sum((y-mean(y)).^2);
        M.SSE=SSE; M.RMSE=sqrt(SSE/n);
        if SST>0,M.R2=1-SSE/SST;end
        if n>2 && std(y)>0 && std(p)>0,M.r=corr(y,p);end
        K=k+1; % count residual variance in Gaussian likelihood
        M.AIC=n*(log(2*pi)+1+log(max(SSE/n,realmin)))+2*K;
        if n>K+1,M.AICc=M.AIC+2*K*(K+1)/(n-K-1);end
    end
end
