function C = Analyze_CaMKIIa_CBV_Components(previous,cfg)
% Matched CaMKIIa/CBV trials, CaMKIIa-only classes and hemisphere validation.
% Build matched event trials directly from full event caches when no saved MAT is selected.
if isempty(previous), previous = buildMatchedFromFullCaches(cfg); end
C = struct();
C.settings = cfg;
C.animalIDs = previous.settings.animalIDs;
C.conditions = {'Contra','Auditory','Whisking'};
C.animals = struct();
C.hemisphere = struct();
trialRows = table(); mouseRows = table(); hemiRows = table();
for ai = 1:numel(C.animalIDs)
    id = C.animalIDs{ai};
    if ~isfield(previous.animals,id),continue;end
    for ci = 1:numel(C.conditions)
        condition = C.conditions{ci};
        if ~isfield(previous.animals.(id),condition),continue;end
        original = previous.animals.(id).(condition);
        names = fieldnames(original.sides);
        sides = struct();
        for si = 1:numel(names)
            name = names{si};
            S = original.sides.(name);
            t = double(S.time(:)');
            ca = double(S.caTrials);
            cbv = double(S.cbvTrials);
            assert(isequal(size(ca),size(cbv)),'Unmatched CaMKIIa and CBV: %s/%s/%s',id,condition,name);
            idxPeak = t>=S.cbvWindow(1) & t<=S.cbvWindow(2);
            assert(nnz(idxPeak)>=2,'Invalid CBV peak measurement window.');
            side = struct();
            side.name = name;
            side.time = t;
            side.caTrials = ca;
            side.cbvTrials = cbv;
            side.originalTrialIndex = S.originalTrialIndex(:);
            side.caWindow = S.caWindow;
            side.caAmplitude = mean(ca(:,t>=S.caWindow(1)&t<=S.caWindow(2)),2,'omitnan');
            side.peakCBV = mean(cbv(:,idxPeak),2,'omitnan');
            side.cbvWindow = S.cbvWindow;
            side.valid = isfinite(side.caAmplitude)&isfinite(side.peakCBV);
            goodAmp = side.caAmplitude(side.valid);
            side.strong = false(size(side.valid)); side.weak = false(size(side.valid));
            if numel(goodAmp)>=cfg.minTrialsPerGroup*3
                thresholds = quantile(goodAmp,cfg.classQuantiles);
                if thresholds(1)<thresholds(2)
                    side.strong = side.valid & side.caAmplitude>=thresholds(2);
                    side.weak = side.valid & side.caAmplitude<=thresholds(1);
                end
                if nnz(side.strong)<cfg.minTrialsPerGroup || nnz(side.weak)<cfg.minTrialsPerGroup
                    side.strong(:)=false;side.weak(:)=false;
                end
            end
            side.intermediate = side.valid & ~side.strong & ~side.weak;
            side.caMean = mean(ca(side.valid,:),1,'omitnan');
            side.cbvMean = mean(cbv(side.valid,:),1,'omitnan');
            side.strongCa = avgRows(ca,side.strong);
            side.weakCa = avgRows(ca,side.weak);
            side.strongCBV = avgRows(cbv,side.strong);
            side.weakCBV = avgRows(cbv,side.weak);
            side.peakDifference = difference(side.peakCBV,side.strong,side.weak);
            side.peakSlope = fitSlope(side.caAmplitude,side.peakCBV,side.strong);
            [side.lags,side.xcorr] = trialXcorr(ca(side.strong,:),cbv(side.strong,:),t,cfg.xcorrWindow,cfg.xcorrLag,cfg.xcorrSmoothSec,cfg.minOverlapSec);
            if ~isempty(side.xcorr),side.xcorr = mean(side.xcorr,1,'omitnan');end
            % Low CaMKIIa trials: same lagged Pearson correlation algorithm.
            [~,lowCurves] = trialXcorr(ca(side.weak,:),cbv(side.weak,:),t,cfg.xcorrWindow,cfg.xcorrLag,cfg.xcorrSmoothSec,cfg.minOverlapSec);
            side.lowXCorr = mean(lowCurves,1,'omitnan');
            % Whisker movement is matched by ORIGINAL event index (not filtered row position).
            [whisk,whiskTime] = matchedWhiskTrials(cfg,id,condition,name,side.originalTrialIndex);
            if ~isempty(whisk)
                assert(numel(whiskTime)==numel(t) && max(abs(whiskTime-t))<1e-7,...
                    'Whisker time vector does not match neural time: %s/%s/%s.',id,condition,name);
                side.whiskTrials = whisk;
                selWindow = cfg.whiskClassWindowStim;
                if strcmp(condition,'Whisking'),selWindow = cfg.whiskClassWindowWhisk;end
                sel = t>=selWindow(1) & t<=selWindow(2);
                assert(nnz(sel)>=2,'Whisking classification window outside event data.');
                side.whiskAmplitude = mean(whisk(:,sel),2,'omitnan');
                wGood = side.valid & isfinite(side.whiskAmplitude);
                side.whiskHigh = false(size(wGood));
                side.whiskLow = false(size(wGood));
                if nnz(wGood)>=cfg.minTrialsPerGroup*3
                    limits = quantile(side.whiskAmplitude(wGood),cfg.classQuantiles);
                    if limits(1)<limits(2)
                        side.whiskHigh = wGood & side.whiskAmplitude>=limits(2);
                        side.whiskLow = wGood & side.whiskAmplitude<=limits(1);
                    end
                    if nnz(side.whiskHigh)<cfg.minTrialsPerGroup || nnz(side.whiskLow)<cfg.minTrialsPerGroup
                        side.whiskHigh(:)=false;side.whiskLow(:)=false;
                    end
                end
            else
                side.whiskTrials = nan(size(ca));
                side.whiskAmplitude = nan(size(side.valid));
                side.whiskHigh = false(size(side.valid));
                side.whiskLow = false(size(side.valid));
            end
            side.whiskHighTrace = avgRows(side.whiskTrials,side.whiskHigh);
            side.whiskLowTrace = avgRows(side.whiskTrials,side.whiskLow);
            side.whiskMean = avgRows(side.whiskTrials,side.valid);
            side.whiskCaStrong = avgRows(side.whiskTrials,side.strong);
            side.whiskCaWeak = avgRows(side.whiskTrials,side.weak);
            side.whiskDifference = difference(side.whiskAmplitude,side.strong,side.weak);
            side.whiskClassDifference = difference(side.whiskAmplitude,side.whiskHigh,side.whiskLow);
            side.caWhiskHigh = avgRows(side.caTrials,side.whiskHigh);
            side.caWhiskLow = avgRows(side.caTrials,side.whiskLow);
            side.cbvWhiskHigh = avgRows(side.cbvTrials,side.whiskHigh);
            side.cbvWhiskLow = avgRows(side.cbvTrials,side.whiskLow);
            side.caWhiskDifference = difference(side.caAmplitude,side.whiskHigh,side.whiskLow);
            side.cbvWhiskDifference = difference(side.peakCBV,side.whiskHigh,side.whiskLow);
            side.caPeakTime = S.caPeakTime;
            side.cbvPeakTime = S.cbvPeakTime;
            sides.(name) = side;
            n = numel(side.valid);
            labels = strings(n,1);labels(:)="Intermediate";labels(side.strong)="Strong";labels(side.weak)="Weak";labels(~side.valid)="Excluded";
            trialRows = [trialRows;table(repmat(string(id),n,1),repmat(string(condition),n,1),repmat(string(name),n,1),side.originalTrialIndex,side.caAmplitude,side.peakCBV,side.whiskAmplitude,side.whiskHigh,side.whiskLow,labels,side.valid,'VariableNames',{'AnimalID','Condition','Hemisphere','OriginalTrialIndex','CaMKIIaPeakResponse','CBVPeakResponse','WhiskSpeed','HighWhisking','LowWhisking','Class','Valid'})];
        end
        if isempty(fieldnames(sides)),continue;end
        M = combineSideData(sides,id,condition);
        C.animals.(id).(condition) = M;
        mouseRows = [mouseRows;table(string(id),string(condition),M.nSides,M.nTrials,M.peakDifference,M.peakSlope,'VariableNames',{'AnimalID','Condition','NSides','NTrials','PeakCBVStrongMinusWeak','PeakResponseSlope'})];
        if isfield(sides,'LH') && isfield(sides,'RH')
            H = hemisphereCompare(sides.LH,sides.RH,cfg);
            C.hemisphere.(id).(condition) = H;
            hemiRows = [hemiRows;table(string(id),string(condition),H.caCorr0,H.cbvCorr0,H.caMaxCorr,H.cbvMaxCorr,H.caMaxLag,H.cbvMaxLag,H.caLH,H.caRH,H.cbvLH,H.cbvRH,'VariableNames',{'AnimalID','Condition','CaZeroLagR','CBVZeroLagR','CaMaxR','CBVMaxR','CaMaxLag','CBVMaxLag','CaLH','CaRH','CBVLH','CBVRH'})];
        end
    end
end
C.trialTable = trialRows;C.mouseTable = mouseRows;C.hemisphereTable = hemiRows;
out = fullfile(cfg.outputRoot,'CaMKIIa_CBV');if ~isfolder(out),mkdir(out);end
writetable(trialRows,fullfile(out,'CaMKIIa_TrialClasses.csv'));
writetable(mouseRows,fullfile(out,'CaMKIIa_MouseStatistics.csv'));
writetable(hemiRows,fullfile(out,'LH_RH_HemisphereValidation.csv'));
save(fullfile(out,'CaMKIIa_CBV_Analysis.mat'),'C','-v7.3');
end

function M = combineSideData(sides,id,condition)
names = fieldnames(sides);M = struct();M.animalID=id;M.condition=condition;M.sides=sides;M.nSides=numel(names);M.nTrials=0;
M.time = sides.(names{1}).time;
fields = {'caMean','cbvMean','strongCa','weakCa','strongCBV','weakCBV','whiskMean','whiskCaStrong','whiskCaWeak','caWhiskHigh','caWhiskLow','cbvWhiskHigh','cbvWhiskLow','whiskHighTrace','whiskLowTrace','xcorr','lowXCorr'};
for fi=1:numel(fields)
    fld=fields{fi};rows=[];
    for si=1:numel(names)
        s=sides.(names{si});
        if strcmp(fld,'caMean'),assert(isequal(M.time,s.time),'Hemisphere time mismatch.');end
        if ~isempty(s.(fld)),rows=[rows;s.(fld)];end
    end
    if isempty(rows),width=numel(M.time);if any(strcmp(fld,{'xcorr','lowXCorr'})),width=numel(sides.(names{1}).lags);end; M.(fld)=nan(1,width);else,M.(fld)=mean(rows,1,'omitnan');end
end
M.lags = sides.(names{1}).lags;
for fld = {'peakDifference','peakSlope','whiskDifference','whiskClassDifference','caWhiskDifference','cbvWhiskDifference','caPeakTime','cbvPeakTime'}
    key=fld{1};values=nan(numel(names),1);
    for si=1:numel(names),values(si)=sides.(names{si}).(key);end
    M.(key)=mean(values,'omitnan');
end
for si=1:numel(names),M.nTrials=M.nTrials+nnz(sides.(names{si}).valid);end
% Statistical slope must match the ONE line per mouse in the scatter panel:
% pool matched high-CaMKIIa trial amplitudes within the mouse (not mice).
x=[];y=[];
for si=1:numel(names)
    S=sides.(names{si});keep=S.strong & S.valid;
    x=[x;S.caAmplitude(keep)];y=[y;S.peakCBV(keep)];
end
if numel(x)>=4 && std(x)>eps
    b=robustfit(x,y,'bisquare');M.peakSlope=b(2);
else
    M.peakSlope=NaN;
end
end

function H = hemisphereCompare(L,R,cfg)
assert(isequal(L.time,R.time),'Hemisphere sample times differ.');
t=L.time;H=struct();H.time=t;
H.caLH=L.caMean;H.caRH=R.caMean;H.cbvLH=L.cbvMean;H.cbvRH=R.cbvMean;
H.caLHamp=mean(L.caAmplitude(L.valid),'omitnan');H.caRHamp=mean(R.caAmplitude(R.valid),'omitnan');
H.caLH=H.caLHamp;H.caRH=H.caRHamp;
H.cbvLHamp=mean(L.peakCBV(L.valid),'omitnan');H.cbvRHamp=mean(R.peakCBV(R.valid),'omitnan');
H.cbvLH=H.cbvLHamp;H.cbvRH=H.cbvRHamp;
[H.lags,H.caCross] = traceXCorr(L.caMean,R.caMean,t,cfg.hemCorrWindow,cfg.hemCorrLag,cfg.xcorrSmoothSec,cfg.minOverlapSec);
[~,H.cbvCross] = traceXCorr(L.cbvMean,R.cbvMean,t,cfg.hemCorrWindow,cfg.hemCorrLag,cfg.xcorrSmoothSec,cfg.minOverlapSec);
[H.caMaxCorr,H.caMaxLag] = maxCurve(H.caCross,H.lags);
[H.cbvMaxCorr,H.cbvMaxLag] = maxCurve(H.cbvCross,H.lags);
H.caCorr0 = H.caCross(find(abs(H.lags)==min(abs(H.lags)),1));
H.cbvCorr0 = H.cbvCross(find(abs(H.lags)==min(abs(H.lags)),1));
end

function [peak,lag] = maxCurve(curve,lags)
valid = find(isfinite(curve));peak=NaN;lag=NaN;if isempty(valid),return;end
[peak,i]=max(curve(valid));lag=lags(valid(i));
end
function trace = avgRows(X,mask)
trace=nan(1,size(X,2));if any(mask),trace=mean(X(mask,:),1,'omitnan');end
end
function v = difference(X,strong,weak)
v=NaN;if any(strong)&&any(weak),v=mean(X(strong),'omitnan')-mean(X(weak),'omitnan');end
end
function b=fitSlope(x,y,valid)
b=NaN;x=x(valid);y=y(valid);if numel(x)>=4 && std(x)>eps,c=robustfit(x,y,'bisquare');b=c(2);end
end
function [lags,corrs]=trialXcorr(X,Y,t,win,lagWin,smoothSec,minOverlap)
fs=1/median(diff(t));lags=(-round(abs(lagWin(1))*fs):round(lagWin(2)*fs))/fs;corrs=nan(size(X,1),numel(lags));
idx=find(t>=win(1)&t<=win(2));nsm=max(1,round(smoothSec*fs));
for n=1:size(X,1)
    x=movmean(X(n,:),nsm,2,'omitnan');y=movmean(Y(n,:),nsm,2,'omitnan');
    for li=1:numel(lags)
        shift=round(lags(li)*fs);a=idx;b=idx+shift;keep=b>=idx(1)&b<=idx(end);a=a(keep);b=b(keep);
        if numel(a)<round(minOverlap*fs),continue;end
        xv=x(a);yv=y(b);good=isfinite(xv)&isfinite(yv);
        if nnz(good)<3 || std(xv(good))<=eps || std(yv(good))<=eps,continue;end
        corrs(n,li)=corr(xv(good)',yv(good)','Type','Pearson');
    end
end
end
function [lags,c]=traceXCorr(x,y,t,win,lagWin,smoothSec,minOverlap)
[lags,all]=trialXcorr(x,y,t,win,lagWin,smoothSec,minOverlap);c=all(1,:);
end


%% Direct extraction from FULL event caches (no ExpandedResults dependency)
function previous = buildMatchedFromFullCaches(cfg)
% The full caches hold event-aligned *.Raw matrices, NOT the original recording streams.
% Keep original event index so pupil can be matched to the SAME event later.
loadedStim = load(cfg.stimFile,'Stim_results');
loadedWhisk = load(cfg.whiskFile,'Whisk_results');
stim = loadedStim.Stim_results;
whisk = loadedWhisk.Whisk_results;
previous = struct();
previous.settings.animalIDs = cfg.animalIDs;
previous.animals = struct();
conditions = {'Contra','Auditory','Whisking'};
for ai = 1:numel(cfg.animalIDs)
    id = cfg.animalIDs{ai};
    assert(isfield(cfg.hemisphereSelection,id),'Missing hemisphere selection for %s.',id);
    for ci = 1:numel(conditions)
        condition = conditions{ci};
        sources = selectEventSources(stim,whisk,id,condition,cfg);
        sideResults = struct();
        for si = 1:numel(sources)
            source = sources{si};
            side = extractMatchedSide(source.node,source.side,condition,cfg);
            if ~isempty(side), sideResults.(source.side) = side; end
        end
        if isempty(fieldnames(sideResults))
            fprintf('No usable CaMKIIa/CBV events: %s | %s\n',id,condition);
            continue;
        end
        previous.animals.(id).(condition).sides = sideResults;
        fprintf('Extracted matched raw trials: %s | %s | %d hemisphere(s)\n',id,condition,numel(fieldnames(sideResults)));
    end
end
end

function sources = selectEventSources(stim,whisk,id,condition,cfg)
sources = {};
selection = upper(string(cfg.hemisphereSelection.(id)));
assert(any(selection == ["BOTH","LH","RH"]),'Invalid hemisphere selection for %s.',id);
useLH = selection == "BOTH" || selection == "LH";
useRH = selection == "BOTH" || selection == "RH";
if strcmp(condition,'Whisking')
    if ~isfield(whisk,id) || ~isfield(whisk.(id),cfg.whiskKey),return;end
    group = whisk.(id).(cfg.whiskKey);
    if ~isfield(group,cfg.sleepCategory),return;end
    node = group.(cfg.sleepCategory);
    if useLH,sources{end+1} = struct('node',node,'side','LH');end
    if useRH,sources{end+1} = struct('node',node,'side','RH');end
    return;
end
if ~isfield(stim,id),return;end
root = stim.(id);
if strcmp(condition,'Auditory')
    if ~isfield(root,'AudSol') || ~isfield(root.AudSol,cfg.sleepCategory),return;end
    node = root.AudSol.(cfg.sleepCategory);
    if useLH,sources{end+1} = struct('node',node,'side','LH');end
    if useRH,sources{end+1} = struct('node',node,'side','RH');end
    return;
end
% Contralateral sensory response: LH receives RPadSol; RH receives LPadSol.
if useLH && isfield(root,'RPadSol') && isfield(root.RPadSol,cfg.sleepCategory)
    sources{end+1} = struct('node',root.RPadSol.(cfg.sleepCategory),'side','LH');
end
if useRH && isfield(root,'LPadSol') && isfield(root.LPadSol,cfg.sleepCategory)
    sources{end+1} = struct('node',root.LPadSol.(cfg.sleepCategory),'side','RH');
end
end

function side = extractMatchedSide(node,hemisphere,condition,cfg)
side = [];
if ~isfield(node,'timeVector'),return;end
t = double(node.timeVector(:)');
assert(all(diff(t)>0),'Full event cache timeVector must increase.');
tag = 'P_ACh';
if strcmp(hemisphere,'RH'),tag = 'P_NE';end
caField = ['GFP_' tag];
cbvField = ['CBV_' tag];
if ~isfield(node,caField) || ~isfield(node,cbvField),return;end
if ~isfield(node.(caField),'Raw') || ~isfield(node.(cbvField),'Raw'),return;end
ca = double(node.(caField).Raw);
cbv = double(node.(cbvField).Raw);
if isvector(ca),ca = reshape(ca,1,[]);end
if isvector(cbv),cbv = reshape(cbv,1,[]);end
assert(isequal(size(ca),size(cbv)) && size(ca,2)==numel(t),'Unmatched raw events: %s.',hemisphere);
base = t>=cfg.baselineWindow(1) & t<cfg.baselineWindow(2);
required = t>=cfg.baselineWindow(1) & t<=max([cfg.xcorrWindow(2),cfg.cbvPeakSearchStim(2),cfg.cbvPeakSearchWhisk(2),cfg.caPeakSearchStim(2),cfg.caPeakSearchWhisk(2)]);
assert(nnz(base)>=3 && nnz(required)>=3,'Invalid measurement or baseline window.');
valid = all(isfinite(ca(:,required)),2) & all(isfinite(cbv(:,required)),2);
if nnz(valid)<cfg.minTrialsPerSide,return;end
originalTrialIndex = find(valid);
ca = ca(valid,:);
cbv = cbv(valid,:);
ca = ca-mean(ca(:,base),2,'omitnan');
cbv = cbv-mean(cbv(:,base),2,'omitnan');
caSearch = cfg.caPeakSearchStim;
if strcmp(condition,'Whisking'),caSearch = cfg.caPeakSearchWhisk;end
fs = 1/median(diff(t));
meanCa = smoothdata(mean(ca,1,'omitnan'),'movmean',max(3,round(cfg.componentSmoothSec*fs)));
indices = find(t>=caSearch(1)&t<=caSearch(2));
assert(~isempty(indices),'CaMKIIa peak search outside timeVector.');
[~,peakIndex] = max(meanCa(indices));
caPeakTime = t(indices(peakIndex));
caWindow = [max(cfg.caEarliestStart,caPeakTime-cfg.caWindowWidth/2),caPeakTime+cfg.caWindowWidth/2];
assert(nnz(t>=caWindow(1)&t<=caWindow(2))>=2,'CaMKIIa window too narrow.');
side = struct();
side.time = t;
side.caTrials = ca;
side.cbvTrials = cbv;
side.originalTrialIndex = originalTrialIndex;
side.caWindow = caWindow;
side.caPeakTime = caPeakTime;
% Select the population CBV response peak (or trough for a negative response).
% Every trial within the hemisphere uses the SAME peak-centered window.
cbvSearch = cfg.cbvPeakSearchStim;
if strcmp(condition,'Whisking'),cbvSearch=cfg.cbvPeakSearchWhisk;end
peakIndices = find(t>=cbvSearch(1) & t<=cbvSearch(2));
assert(~isempty(peakIndices),'CBV peak-search interval outside time vector.');
meanCBV = smoothdata(mean(cbv,1,'omitnan'),'movmean',max(3,round(cfg.componentSmoothSec*fs)));
if strcmp(condition,'Whisking')
    [~,peakIndex] = max(abs(meanCBV(peakIndices))); % Retain signed whisking response
else
    [~,peakIndex] = max(meanCBV(peakIndices)); % Hyperemic maximum, not initial dip
end
side.cbvPeakTime = t(peakIndices(peakIndex));
side.cbvWindow = [max(cbvSearch(1),side.cbvPeakTime-cfg.cbvWindowWidth/2),min(cbvSearch(2),side.cbvPeakTime+cfg.cbvWindowWidth/2)];
end

function [speed,t] = matchedWhiskTrials(cfg,id,condition,sideName,originalIndices)
% Strict original-event matching; source event arrays are never independently sorted.
persistent lastStim lastWhisk stim whisk
if isempty(lastStim) || ~strcmp(lastStim,cfg.stimFile) || ~strcmp(lastWhisk,cfg.whiskFile)
    A=load(cfg.stimFile,'Stim_results');B=load(cfg.whiskFile,'Whisk_results');
    stim=A.Stim_results;whisk=B.Whisk_results;
    lastStim=cfg.stimFile;lastWhisk=cfg.whiskFile;
end
speed=[];t=[];
if strcmp(condition,'Whisking')
    node=whisk.(id).(cfg.whiskKey).(cfg.sleepCategory);
elseif strcmp(condition,'Auditory')
    node=stim.(id).AudSol.(cfg.sleepCategory);
elseif strcmp(sideName,'LH')
    node=stim.(id).RPadSol.(cfg.sleepCategory);
else
    node=stim.(id).LPadSol.(cfg.sleepCategory);
end
if ~isfield(node,'whiskerAngle') || ~isfield(node.whiskerAngle,'Raw'),return;end
t=double(node.timeVector(:)');
a=double(node.whiskerAngle.Raw);
assert(size(a,2)==numel(t),'Whisker-angle sample count mismatch.');
assert(all(originalIndices>=1) && all(originalIndices<=size(a,1)),...
    'Original whisker event index out of range: %s/%s/%s.',id,condition,sideName);
a=a(originalIndices,:);
dt=median(diff(t));
assert(isfinite(dt) && dt>0,'Whisker time vector must increase.');
speed=abs([zeros(size(a,1),1) diff(a,1,2)]/dt);
speed=movmean(speed,max(1,round(cfg.whiskSpeedSmoothSec/dt)),2,'omitnan');
end
