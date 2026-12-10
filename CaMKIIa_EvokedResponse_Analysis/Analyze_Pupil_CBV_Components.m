function P = Analyze_Pupil_CBV_Components(C,cfg)
% Pupil is a READOUT of CaMKIIa-defined classes, never a classifier.
% Match original event indices and hemisphere-specific stimulus sets explicitly.
S=load(cfg.stimFile,'Stim_results');W=load(cfg.whiskFile,'Whisk_results');
stim=S.Stim_results;whisk=W.Whisk_results;
P=struct();P.animalIDs=C.animalIDs;P.conditions=C.conditions;P.animals=struct();P.settings=cfg;
trialRows=table();mouseRows=table();
for ai=1:numel(C.animalIDs)
    id=C.animalIDs{ai};
    if ismember(id,cfg.pupilExcludeAnimals),continue;end
    if ~isfield(C.animals,id),continue;end
    for ci=1:numel(C.conditions)
        condition=C.conditions{ci};
        if ~isfield(C.animals.(id),condition),continue;end
        D=C.animals.(id).(condition);names=fieldnames(D.sides);sides=struct();
        for si=1:numel(names)
            name=names{si};caSide=D.sides.(name);
            node=sourceNode(stim,whisk,id,condition,name,cfg);
            assert(isfield(node,'Pupil_zDiameter')&&isfield(node.Pupil_zDiameter,'Raw'),'Missing pupil trial data: %s/%s/%s',id,condition,name);
            t=double(node.timeVector(:)');
            assert(isequal(t,caSide.time),'Pupil and CaMKIIa time vectors mismatch: %s/%s/%s',id,condition,name);
            pupilFull=double(node.Pupil_zDiameter.Raw);
            originalIndex=caSide.originalTrialIndex(:);
            assert(size(pupilFull,1)>=max(originalIndex),'Pupil original-trial indices out of range: %s/%s/%s',id,condition,name);
            pupil=pupilFull(originalIndex,:);
            assert(size(pupil,1)==size(caSide.caTrials,1),'Matched pupil and CaMKIIa event-count mismatch.');
            qidx=t>=cfg.pupilQCWindow(1)&t<=cfg.pupilQCWindow(2);
            assert(nnz(qidx)>5,'Invalid pupil QC window.');
            missing=mean(~isfinite(pupil(:,qidx)),2);
            review=false(size(missing));
            for k=1:numel(missing)
                delta=abs(diff(pupil(k,qidx)));
                longRun=0;run=0;
                for z=1:numel(delta)
                    if isfinite(delta(z))&&delta(z)<1e-8,run=run+1;longRun=max(longRun,run);else,run=0;end
                end
                review(k)=nnz(delta>cfg.maxPupilJump)>=cfg.maxPupilJumpCount || longRun*median(diff(t))>=cfg.pupilFlatlineSec;
            end
            accepted=missing<=cfg.maxPupilMissingFraction;
            if cfg.excludePupilReview,accepted=accepted&~review;end
            if ~any(accepted),fprintf('No usable pupil trials: %s / %s / %s\n',id,condition,name);continue;end
            side=struct();side.name=name;side.time=t;side.pupilTrials=pupil;side.cbvTrials=caSide.cbvTrials;side.caTrials=caSide.caTrials;
            side.originalTrialIndex=originalIndex;side.earlyCa=caSide.caAmplitude;side.peakCBV=caSide.peakCBV;
            side.caStrong=caSide.strong;side.caWeak=caSide.weak;side.caValid=caSide.valid;
            side.whiskTrials=caSide.whiskTrials;
            side.whiskAmplitude=caSide.whiskAmplitude;
            side.whiskHigh=caSide.whiskHigh;
            side.whiskLow=caSide.whiskLow;
            side.review=review;side.accepted=accepted;
            % A fixed pupil peak-centered readout, not a classification signal.
            fs=1/median(diff(t));search=find(t>=cfg.pupilPeakSearch(1)&t<=cfg.pupilPeakSearch(2));
            assert(~isempty(search),'Pupil peak-search window outside available time.');
            reference=smoothdata(mean(pupil(accepted,:),1,'omitnan'),'movmean',max(3,round(cfg.componentSmoothSec*fs)));
            [~,peakIndex]=max(abs(reference(search)));
            side.pupilPeakTime=t(search(peakIndex));
            side.pupilWindow=[max(cfg.pupilPeakSearch(1),side.pupilPeakTime-cfg.pupilWindowWidth/2),min(cfg.pupilPeakSearch(2),side.pupilPeakTime+cfg.pupilWindowWidth/2)];
            pupilIdx=t>=side.pupilWindow(1)&t<=side.pupilWindow(2);
            assert(nnz(pupilIdx)>=2,'Pupil peak response window too narrow.');
            side.peakPupil=mean(pupil(:,pupilIdx),2,'omitnan');
            side.valid=accepted&caSide.valid&isfinite(side.peakPupil);
            side.strong=side.valid&caSide.strong;side.weak=side.valid&caSide.weak;
            side.whiskHigh = side.whiskHigh & side.valid;
            side.whiskLow = side.whiskLow & side.valid;
            side.pupilMean=avgRows(pupil,side.valid);
            side.cbvMean=avgRows(side.cbvTrials,side.valid);
            side.strongPupil=avgRows(pupil,side.strong);
            side.weakPupil=avgRows(pupil,side.weak);
            side.strongCBV=avgRows(side.cbvTrials,side.strong);
            side.weakCBV=avgRows(side.cbvTrials,side.weak);
            side.peakDifference=groupDifference(side.peakPupil,side.strong,side.weak);
            side.cbvDifference=groupDifference(caSide.peakCBV,side.strong,side.weak);
            side.peakSlope=fitSlope(side.earlyCa,side.peakPupil,side.strong);
            side.pupilCBVSlope=fitSlope(side.peakPupil,caSide.peakCBV,side.strong);
            [side.lags,c]=pairXCorr(pupil(side.valid,:),side.cbvTrials(side.valid,:),t,cfg);
            side.xcorr=mean(c,1,'omitnan');
            side.whiskMean=avgRows(side.whiskTrials,side.valid);
            side.whiskCaStrong=avgRows(side.whiskTrials,side.strong);
            side.whiskCaWeak=avgRows(side.whiskTrials,side.weak);
            side.pupilWhiskHigh=avgRows(pupil,side.valid & side.whiskHigh);
            side.pupilWhiskLow=avgRows(pupil,side.valid & side.whiskLow);
            side.cbvWhiskHigh=avgRows(side.cbvTrials,side.valid & side.whiskHigh);
            side.cbvWhiskLow=avgRows(side.cbvTrials,side.valid & side.whiskLow);
            side.whiskHighTrace=avgRows(side.whiskTrials,side.valid & side.whiskHigh);
            side.whiskLowTrace=avgRows(side.whiskTrials,side.valid & side.whiskLow);
            side.whiskCaDifference=groupDifference(side.earlyCa,side.strong,side.weak);
            side.whiskDifference=groupDifference(side.whiskAmplitude,side.strong,side.weak);
            side.pupilWhiskDifference=groupDifference(side.peakPupil,side.valid & side.whiskHigh,side.valid & side.whiskLow);
            side.cbvWhiskDifference=groupDifference(side.peakCBV,side.valid & side.whiskHigh,side.valid & side.whiskLow);
            sides.(name)=side;
            n=numel(side.valid);class=repmat("Intermediate",n,1);class(caSide.strong)="Strong";class(caSide.weak)="Weak";class(~caSide.valid)="CaExcluded";
            trialRows=[trialRows;table(repmat(string(id),n,1),repmat(string(condition),n,1),repmat(string(name),n,1),originalIndex,class,side.peakPupil,side.valid,side.review,'VariableNames',{'AnimalID','Condition','Hemisphere','OriginalTrialIndex','CaMKIIaClass','PupilPeakResponse','Valid','QCReview'})];
        end
        if isempty(fieldnames(sides)),continue;end
        M=struct();M.sides=sides;M.time=D.time;M.animalID=id;M.condition=condition;
        usedNames=fieldnames(sides);
        for fn={'pupilMean','cbvMean','strongPupil','weakPupil','strongCBV','weakCBV','whiskMean','whiskCaStrong','whiskCaWeak','pupilWhiskHigh','pupilWhiskLow','cbvWhiskHigh','cbvWhiskLow','whiskHighTrace','whiskLowTrace','xcorr'}
            f=fn{1};v=[];
            for si=1:numel(usedNames)
                side=sides.(usedNames{si});if ~isempty(side.(f)),v=[v;side.(f)];end
            end
            if isempty(v),width=numel(D.time);if strcmp(f,'xcorr'),width=numel(sides.(usedNames{1}).lags);end; M.(f)=nan(1,width);else,M.(f)=mean(v,1,'omitnan');end
        end
        M.lags=sides.(usedNames{1}).lags;
        for fn={'peakDifference','cbvDifference','peakSlope','pupilCBVSlope','whiskDifference','pupilWhiskDifference','cbvWhiskDifference'}
            f=fn{1};v=nan(numel(usedNames),1);
            for si=1:numel(usedNames),v(si)=sides.(usedNames{si}).(f);end
            M.(f)=mean(v,'omitnan');
        end
        M.nTrials=sum(arrayfun(@(i)nnz(sides.(usedNames{i}).valid),1:numel(usedNames)));
        % Store the same one-per-mouse pooled high-class slopes as plotted.
        xCa=[];xPupil=[];yCBV=[];
        for si=1:numel(usedNames)
            q=sides.(usedNames{si});keep=q.strong & q.valid;
            xCa=[xCa;q.earlyCa(keep)];
            xPupil=[xPupil;q.peakPupil(keep)];
            yCBV=[yCBV;q.peakCBV(keep)];
        end
        M.peakSlope=fitSlope(xCa,xPupil,true(size(xCa)));
        M.pupilCBVSlope=fitSlope(xPupil,yCBV,true(size(xPupil)));
        P.animals.(id).(condition)=M;
        mouseRows=[mouseRows;table(string(id),string(condition),M.nTrials,M.peakDifference,M.cbvDifference,M.peakSlope,'VariableNames',{'AnimalID','Condition','NMatchedTrials','PupilStrongMinusWeak','CBVStrongMinusWeak','CaPupilSlope'})];
    end
end
P.trialTable=trialRows;P.mouseTable=mouseRows;
out=fullfile(cfg.outputRoot,'Pupil_CBV');if ~isfolder(out),mkdir(out);end
writetable(trialRows,fullfile(out,'Pupil_CaMKIIaMatchedTrials.csv'));
writetable(mouseRows,fullfile(out,'Pupil_CaMKIIaClassMouseStats.csv'));
save(fullfile(out,'Pupil_CBV_Analysis.mat'),'P','-v7.3');
end
function node=sourceNode(stim,whisk,id,condition,side,cfg)
if strcmp(condition,'Whisking')
    node=whisk.(id).(cfg.whiskKey).(cfg.sleepCategory);
elseif strcmp(condition,'Auditory')
    node=stim.(id).AudSol.(cfg.sleepCategory);
elseif strcmp(side,'LH')
    node=stim.(id).RPadSol.(cfg.sleepCategory);
else
    node=stim.(id).LPadSol.(cfg.sleepCategory);
end
end
function trace=avgRows(X,sel)
trace=nan(1,size(X,2));if any(sel),trace=mean(X(sel,:),1,'omitnan');end
end
function d=groupDifference(x,strong,weak)
d=NaN;if any(strong)&&any(weak),d=mean(x(strong),'omitnan')-mean(x(weak),'omitnan');end
end
function b=fitSlope(x,y,valid)
b=NaN;g=valid&isfinite(x)&isfinite(y);if nnz(g)>=4&&std(x(g))>eps,cf=robustfit(x(g),y(g),'bisquare');b=cf(2);end
end
function [lags,C]=pairXCorr(X,Y,t,cfg)
fs=1/median(diff(t));lags=(-round(abs(cfg.xcorrLag(1))*fs):round(cfg.xcorrLag(2)*fs))/fs;C=nan(size(X,1),numel(lags));
idx=find(t>=cfg.xcorrWindow(1)&t<=cfg.xcorrWindow(2));nsm=max(1,round(cfg.xcorrSmoothSec*fs));
for k=1:size(X,1)
    x=movmean(X(k,:),nsm,2,'omitnan');y=movmean(Y(k,:),nsm,2,'omitnan');
    for j=1:numel(lags)
        d=round(lags(j)*fs);a=idx;b=idx+d;g=b>=idx(1)&b<=idx(end);a=a(g);b=b(g);
        if numel(a)<round(cfg.minOverlapSec*fs),continue;end
        xx=x(a);yy=y(b);good=isfinite(xx)&isfinite(yy);
        if nnz(good)<3||std(xx(good))<=eps||std(yy(good))<=eps,continue;end
        C(k,j)=corr(xx(good)',yy(good)','Type','Pearson');
    end
end
end
