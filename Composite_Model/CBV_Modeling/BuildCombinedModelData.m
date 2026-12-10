function Data = BuildCombinedModelData(cfg)
% Neural predictors: separate cohort population-mean exports.
% CBV and pupil event targets: pool trial matrices from NEACh exports and
% CaMKIIa *_full.mat event caches, using pupil z-diameter exclusively.
% Sleep-transition targets: pool NEACh export trial rows with CaMKIIa
% transitions_full.mat trial matrices (selected animals and valid hemispheres).
na=cfg.neachMeansDir;
ca=cfg.camMeansDir;
assert(isfolder(na),'NEACh mean exports not found: %s',na);
assert(isfolder(ca),'CaMKIIa mean exports not found: %s',ca);

sources=struct();sources.NEAChMeans=na;sources.CaMKIIaMeans=ca;
if isfield(cfg,'camFullDataDir') && ~isempty(cfg.camFullDataDir)
    sources.CaMKIIaFullEventCaches=cfg.camFullDataDir;
    sources.CaMKIIaFullTransitions=fullfile(cfg.camFullDataDir,'transitions_full.mat');
else
    sources.CaMKIIaFullEventCaches='';
end
% Exact preferred filenames, then guarded alternatives from each folder.
ns=pickFile(na,{'stim_PopulationMeanCI_Awake.mat','stim_PopulationMeanCI_All.mat'},'stim_*PopulationMeanCI*.mat');
cs=pickFile(ca,{'stim_PopulationMeanCI_All.mat','stim_PopulationMeanCI_Awake.mat'},'stim_*PopulationMeanCI*.mat');
sources.NEAChStim=ns;sources.CaMKIIaStim=cs;
N=loadPanels(ns);C=loadPanels(cs);
Data.training = combinePanel(N,C,'Contra',cfg);
assert(~isempty(Data.training),'Contra panel absent from one or both source exports.');

transfers=struct('name',{},'data',{},'sourceNEACh',{},'sourceCaMKIIa',{});
% Ipsi and auditory stimulation come from the two stimulus export files.
for name={'Ipsi','Auditory'}
    key=name{1};T=combinePanel(N,C,key,cfg);
    if ~isempty(T)
        transfers(end+1)=struct('name',key,'data',T, 'sourceNEACh',ns,'sourceCaMKIIa',cs); %#ok<AGROW>
    else
        warning('Combined prediction condition skipped: %s not present in BOTH cohorts.',key);
    end
end

% Whisk and Movement are duration-specific panels; preserve panel identity.
for cond={'whisk','movement'}
    c=cond{1};
    nf=pickFile(na,{[c '_PopulationMeanCI_Awake.mat'], [c '_PopulationMeanCI_All.mat']},[c '_PopulationMeanCI_*.mat'],false);
    cf=pickFile(ca,{[c '_PopulationMeanCI_All.mat'], [c '_PopulationMeanCI_Awake.mat']},[c '_PopulationMeanCI_*.mat'],false);
    if isempty(nf)||isempty(cf)
        warning('Missing paired %s mean files in NEACh/CaMKIIa; skipping.',c);
        continue
    end
    np=loadPanels(nf);cp=loadPanels(cf);
    if strcmp(c,'whisk'), names={'Whisk_2_to_5'};
    else,names={'Movement_gt10'};end
    for j=1:numel(names)
        T=combinePanel(np,cp,names{j},cfg);
        if isempty(T)
           warning('Panel %s missing in one cohort; skipping.',names{j});
           continue
        end
        transfers(end+1)=struct('name',names{j},'data',T, 'sourceNEACh',nf,'sourceCaMKIIa',cf); %#ok<AGROW>
    end
end

nf=pickFile(na,{'NEACh_PopulationMeanCI_Transition.mat', 'NEACh_Analysis_PopulationMeanCI_Transition.mat'}, '*_PopulationMeanCI_Transition.mat',false);
cf=pickFile(ca,{'CaMKIIa_PopulationMeanCI_Transition.mat', 'CaMKIIa_Analysis_PopulationMeanCI_Transition.mat'}, '*_PopulationMeanCI_Transition.mat',false);
if isempty(nf)||isempty(cf)
    warning('One or both cohort transition mean files missing; sleep transfers skipped.');
else
    np=loadPanels(nf);cp=loadPanels(cf);
    for nm={'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'}
        T=combinePanel(np,cp,nm{1},cfg);
        if isempty(T)
            warning('Transition %s missing from one cohort; skipping.',nm{1});
            continue
        end
        transfers(end+1)=struct('name',nm{1},'data',T, 'sourceNEACh',nf,'sourceCaMKIIa',cf); %#ok<AGROW>
    end
end
Data.sources=sources;Data.transfers=transfers;
fprintf('Combined data: Contra + %d transfer panels.\n',numel(transfers));
end

function f=pickFile(folder,preferred,pattern,required)
if nargin<4,required=true;end
f='';
for i=1:numel(preferred)
    p=fullfile(folder,preferred{i});
    if isfile(p),f=p;return;end
end
D=dir(fullfile(folder,pattern));D=D(~[D.isdir]);
if numel(D)==1,f=fullfile(D(1).folder,D(1).name);return;end
if numel(D)>1
    error(['Ambiguous exports in %s for %s. Set an unambiguous preferred ' 'filename in BuildCombinedModelData.m. Candidates: %s'], folder,pattern,strjoin({D.name},', '));
end
if required,error('Missing %s in %s',pattern,folder);end
end

function P=loadPanels(fname)
S=load(fname);
if isfield(S,'PopEventStats')
    Z=S.PopEventStats;branch='panels';
elseif isfield(S,'PopTransitionStats')
    Z=S.PopTransitionStats;branch='transitions';
else
    error('Expected PopEventStats or PopTransitionStats in %s',fname);
end
assert(isfield(Z,branch),'Missing %s in %s',branch,fname);
P=Z.(branch);
% Transition time is often stored at top level, not inside each panel.
if isfield(Z,'time')
    keys=fieldnames(P);
    for j=1:numel(keys)
        if ~isfield(P.(keys{j}),'time'),P.(keys{j}).time=Z.time;end
    end
end
end

function D=combinePanel(N,C,name,cfg)
assert(isfield(N,name)&&isfield(C,name),'Panel %s missing in one or both cohorts.',name);
n=N.(name);c=C.(name);
% NEACh: GFP_NE -> NE; GFP_ACh -> ACh.
% CaMKIIa: ONLY its GFP fields -> CaMKIIa.
% Use CBV_Combined if available; otherwise equal-mean of left/right CBV
% on that cohort. Pupil NEVER substituted for an absent pupil export.
tN=readTime(n,cfg.fs);tC=readTime(c,cfg.fs);
assert(~isempty(tN)&&~isempty(tC),'Missing time vector for %s',name);
assert(all(diff(tN)>0)&&all(diff(tC)>0),'Non-monotonic times: %s',name);
assert(abs(median(diff(tN))-1/cfg.fs)<1e-3 && abs(median(diff(tC))-1/cfg.fs)<1e-3, 'Sampling rate mismatch in %s; inspect time grids.',name);

NE=readMean(n,{'GFP_NE','NE'});
ACh=readMean(n,{'GFP_ACh','ACh'});
CaMK=readMean(c,{'GFP_Combined','GFP_NE','CaMKIIa'});
% Direct event-row pooling if original trial matrices survive export.
% No animal weighting is imposed. No statistical inference is performed.
[cbvRowsN, cbvSrcN]=readEventRows(n,{'CBV_Combined','CBV_NE','CBV_ACh'});
[cbvRowsC, cbvSrcC]=readEventRows(c,{'CBV_Combined','CBV_NE','CBV_ACh'});
[pupilRowsN,pupilSrcN]=readEventRows(n,{'Pupil','Pupil_zDiameter','PupilZ'});
[pupilRowsC,pupilSrcC]=readEventRows(c,{'Pupil','Pupil_zDiameter','PupilZ'});

% For stimulus, whisk and movement, the CaMKIIa mean exports often store
% only per-animal rows. Read original event trials instead from *_full.mat.
% Do not change source for neural GFP predictors.
if isfield(cfg,'poolTrials') && cfg.poolTrials && isfield(cfg,'camFullDataDir') && ~isempty(cfg.camFullDataDir) && ismember(name,{'Contra','Ipsi','Auditory','Whisk_2_to_5','Movement_gt10'})
    [camCBV,camPupil,camLabel,camTime] = readCaMKFullEventRows( cfg.camFullDataDir,name,c);
    if ~isempty(camCBV)
        assert(size(camCBV,2)==numel(tC), 'CaMKIIa full CBV grid length mismatch for %s',name);
        if max(abs(camTime(:)-tC(:)))>1e-3
            error('CaMKIIa full CBV time grid mismatch for %s',name);
        end
        cbvRowsC=camCBV;cbvSrcC=[camLabel '.CBV'];
    end
    if ~isempty(camPupil)
        assert(size(camPupil,2)==numel(tC), 'CaMKIIa full pupil grid length mismatch for %s',name);
        if max(abs(camTime(:)-tC(:)))>1e-3
            error('CaMKIIa full pupil time grid mismatch for %s',name);
        end
        pupilRowsC=camPupil;pupilSrcC=[camLabel '.Pupil_zDiameter.Raw'];
    end
end

% The CaMKIIa transition mean exports do not retain the original trial
% matrices. Read them from transitions_full.mat instead of treating
% one-animal summary rows as pooled trials. Keep hemisphere selection.
if isfield(cfg,'poolTrials') && cfg.poolTrials && isfield(cfg,'camFullDataDir') && ~isempty(cfg.camFullDataDir) && ismember(name,{'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'})
    [camCBV,camPupil,camLabel,camTime] = readCaMKFullTransitionRows( cfg.camFullDataDir,name,c,tC,cfg.fs);
    if ~isempty(camCBV)
        assert(size(camCBV,2)==numel(camTime), 'CaMKIIa transition CBV time mismatch: %s',name);
        assert(numel(camTime)==numel(tC) && max(abs(camTime(:)-tC(:)))<1e-3,'CaMKIIa transition CBV time grid mismatch: %s',name);cbvRowsC=camCBV;
        cbvSrcC=[camLabel '.CBV'];
    end
    if ~isempty(camPupil)
        assert(size(camPupil,2)==numel(camTime), 'CaMKIIa transition pupil time mismatch: %s',name);
        assert(numel(camTime)==numel(tC) && max(abs(camTime(:)-tC(:)))<1e-3,'CaMKIIa transition pupil time grid mismatch: %s',name);pupilRowsC=camPupil;
        pupilSrcC=[camLabel '.PupilRaw'];
    end
end

% Pool the original trial matrices directly; no animal-mean fallback.
assert(~isempty(NE) && ~isempty(ACh) && ~isempty(CaMK),'Neural predictor missing for %s.',name);
assert(~isempty(cbvRowsN) && ~isempty(cbvRowsC),'CBV trial rows missing for %s.',name);
assert(~isempty(pupilRowsN) && ~isempty(pupilRowsC),'Pupil z-diameter trial rows missing for %s.',name);
cbvN=mean(cbvRowsN,1)';cbvC=mean(cbvRowsC,1)';
pupilN=mean(pupilRowsN,1)';pupilC=mean(pupilRowsC,1)';
% Both cohorts must have the same grid. Never interpolate or substitute data.
assert(numel(tN)==numel(tC) && max(abs(tN(:)-tC(:)))<1e-3,'Cohort time grids differ for %s.',name);
t=tN(:);
assert(numel(NE)==numel(t) && numel(ACh)==numel(t) && numel(CaMK)==numel(t),'Neural predictor length mismatch: %s',name);
assert(numel(cbvN)==numel(t) && numel(cbvC)==numel(t),'CBV length mismatch: %s',name);
assert(~isempty(cbvRowsN) && ~isempty(cbvRowsC),'CBV trial rows missing for %s.',name);
assert(~isempty(pupilRowsN) && ~isempty(pupilRowsC),'Pupil z-diameter trial rows missing for %s.',name);
assert(size(cbvRowsN,2)==numel(t) && size(cbvRowsC,2)==numel(t),'CBV trial matrix size mismatch: %s',name);
assert(size(pupilRowsN,2)==numel(t) && size(pupilRowsC,2)==numel(t),'Pupil trial matrix size mismatch: %s',name);
assert(all(isfinite([cbvRowsN(:);cbvRowsC(:);pupilRowsN(:);pupilRowsC(:)])),'Nonfinite trial samples in %s.',name);
cbvFinal=mean([cbvRowsN;cbvRowsC],1)';
pupilFinal=mean([pupilRowsN;pupilRowsC],1)';
provenance=struct('CBV','trial-pooled','Pupil','trial-pooled','CBV_rows',[size(cbvRowsN,1),size(cbvRowsC,1)],'Pupil_rows',[size(pupilRowsN,1),size(pupilRowsC,1)],'CBV_source',{{cbvSrcN,cbvSrcC}},'Pupil_source',{{pupilSrcN,pupilSrcC}});
fprintf('%s: CBV=trial-pooled [%d,%d rows], pupil=trial-pooled [%d,%d rows]\n',name,provenance.CBV_rows,provenance.Pupil_rows);
D=struct('name',name,'time',t,'Fs',cfg.fs,'NE',NE(:),'ACh',ACh(:),'CaMKIIa',CaMK(:),'Pupil',pupilFinal,'CBV',cbvFinal,'CBV_NEACh',cbvN(:),'CBV_CaMKIIa',cbvC(:),'Pupil_NEACh',pupilN(:),'Pupil_CaMKIIa',pupilC(:),'hasCompositePupil',true,'poolProvenance',provenance);
end

function [rows,src]=readEventRows(P,keys)
rows=[];src='';
for j=1:numel(keys)
    key=keys{j};
    if ~isfield(P,key),continue;end
    V=P.(key);
    if ~isstruct(V),continue;end
    for fld={'rawUsed','raw','Raw','RawZ'}
        field=fld{1};
        if ~isfield(V,field),continue;end
        a=V.(field);
        if ~isnumeric(a)||~ismatrix(a)||size(a,1)<2||size(a,2)<30,continue;end
        rows=double(a);src=[key '.' field];return
    end
end
end


function tf=hasMean(P,key)
tf=isfield(P,key)&&~isempty(readMean(P,{key}));
end


function x=readMean(P,keys)
x=[];
for i=1:numel(keys)
    key=keys{i};
    if ~isfield(P,key),continue;end
    v=P.(key);
    if isstruct(v)
        if isfield(v,'mean'),v=v.mean;
        elseif isfield(v,'Mean'),v=v.Mean;
        else,continue;end
    end
    if isnumeric(v)&&isvector(v)&&~isempty(v)
        x=double(v(:));return
    end
end
end

function t=readTime(P,fs)
t=[];
for fld={'time','t','timeSec','timeVec'}
    if isfield(P,fld{1})&&isnumeric(P.(fld{1}))&&isvector(P.(fld{1}))
        t=double(P.(fld{1})(:));return
    end
end
% Require explicit grid to avoid silent trial alignment errors.
error('Missing explicit time vector in population export. Cannot safely align cohorts.');
end


function [cbvRows,pupilRows,src,tref] = readCaMKFullEventRows(root,condition,meanPanel)
% Read exactly the animals contributing to the CaMKIIa population export.
% Preserve pupil z-diameter; do NOT substitute Pupil_Diameter or RawZ.
cbvRows=[];pupilRows=[];src='';tref=[];
switch condition
    case {'Contra','Ipsi','Auditory'}
        fname='Stim_results_sleep_SingleBaseline_full.mat';
        varName='Stim_results';
        switch condition
            case 'Contra', pupilSol='LPadSol';
            case 'Ipsi', pupilSol='RPadSol';
            otherwise, pupilSol='AudSol';
        end
    case 'Whisk_2_to_5'
        fname='Whisk_results_sleep_SingleBaseline_full.mat';
        varName='Whisk_results';pupilSol='';
    case 'Movement_gt10'
        fname='Movement_results_sleep_SingleBaseline_full.mat';
        varName='Movement_results';pupilSol='';
    otherwise
        return
end
path=fullfile(root,fname);
if ~isfile(path)
    warning('CaMKIIa full event cache not found: %s',path);
    return
end

% Prevent repeated loads for the three stimulus panels. Only retain one
% full cache in memory at a time (not all event types at once).
persistent cachedPath cachedR
if isempty(cachedPath) || ~strcmp(path,cachedPath)
    fprintf('Loading CaMKIIa full event cache: %s\n',path);
    S=load(path,varName);
    if ~isfield(S,varName)
        error('%s is missing %s',path,varName);
    end
    cachedR=S.(varName);
    cachedPath=path;
end
R=cachedR;

% The exported pairedEntries records the selected animal subset. Do not
% silently include other animals from the full cache.
ids={};
if isfield(meanPanel,'pairedEntries') && isstruct(meanPanel.pairedEntries) && isfield(meanPanel.pairedEntries,'AnimalID')
    ids=unique(cellstr(string({meanPanel.pairedEntries.AnimalID})),'stable');
end
if isempty(ids)
    warning(['CaMKIIa %s: cannot identify selected animals from ' 'pairedEntries; full-trial pooling skipped to avoid mixing animals.'], condition);
    return
end
src=path;
for i=1:numel(ids)
    id=ids{i};
    if ~isfield(R,id),continue;end
    animal=R.(id);
    if ~isempty(pupilSol)
        if ~isfield(animal,pupilSol),continue;end
        % Pupil comes from a single stimulus side, as in the NEACh pipeline.
        if ~isfield(animal.(pupilSol),'Awake'),continue;end
        ev=animal.(pupilSol).Awake;
        % CBV from both hemispheres: for Contra, RH=LPadSol, LH=RPadSol;
        % for Ipsi the mapping is reversed; for Auditory both use AudSol.
        switch condition
            case 'Contra', cbvNEsol='LPadSol';cbvAChsol='RPadSol';
            case 'Ipsi', cbvNEsol='RPadSol';cbvAChsol='LPadSol';
            otherwise, cbvNEsol='AudSol';cbvAChsol='AudSol';
        end
        if isfield(animal,cbvNEsol) && isfield(animal.(cbvNEsol),'Awake')
            z=animal.(cbvNEsol).Awake;
            [cbvRows,tref]=appendCaMKFullSignal(cbvRows,z,'CBV_P_NE',tref);
        end
        if isfield(animal,cbvAChsol) && isfield(animal.(cbvAChsol),'Awake')
            z=animal.(cbvAChsol).Awake;
            [cbvRows,tref]=appendCaMKFullSignal(cbvRows,z,'CBV_P_ACh',tref);
        end
    else
        % Population panel labels need not match extraction-cache subgroup labels.
        cacheCondition=condition;
        if strcmp(condition,'Movement_gt10')
            cacheCondition='Move_10_to_Inf';
        end
        if ~isfield(animal,cacheCondition) || ~isfield(animal.(cacheCondition),'Awake'),continue;end
        ev=animal.(cacheCondition).Awake;
        [cbvRows,tref]=appendCaMKFullSignal(cbvRows,ev,'CBV_P_NE',tref);
        [cbvRows,tref]=appendCaMKFullSignal(cbvRows,ev,'CBV_P_ACh',tref);
    end
    [pupilRows,tref]=appendCaMKFullSignal(pupilRows,ev,'Pupil_zDiameter',tref);
end
fprintf('CaMKIIa full %s: %d CBV and %d pupil-z trials from selected animals.\n', condition,size(cbvRows,1),size(pupilRows,1));
end

function [acc,tref]=appendCaMKFullSignal(acc,ev,field,tref)
if ~isstruct(ev) || ~isfield(ev,field),return;end
v=ev.(field);
if ~isstruct(v)||~isfield(v,'Raw')||~isnumeric(v.Raw),return;end
x=double(v.Raw);
if isempty(x)||~ismatrix(x)||size(x,2)<30,return;end
if ~isfield(ev,'timeVector')||isempty(ev.timeVector)
    error('CaMKIIa full event lacks explicit timeVector for %s',field);
end
t=double(ev.timeVector(:));
if size(x,2)~=numel(t),error('CaMKIIa %s trial/time mismatch',field);end
if isempty(tref)
    tref=t;
else
    if numel(tref)~=numel(t)||max(abs(tref(:)-t(:)))>1e-3
        error('CaMKIIa trial grids differ across events for %s',field);
    end
end
if isempty(acc),acc=x;else,acc=[acc;x];end %#ok<AGROW>
end

function [cbvRows,pupilRows,source,t] = readCaMKFullTransitionRows(root,condition,meanPanel,tExport,fs)
% CaMKIIa full transition cache is saved by MainScript_CaMKIIa.
% BlockResults.(animalID).(condition).NECBVRaw/AChCBVRaw/PupilRaw
% PupilRaw is baseline-corrected ProcData.data.Pupil.zDiameter, NOT raw diameter.
% Pool each selected valid CBV hemisphere, but each pupil trial only once.
cbvRows=[];pupilRows=[];t=[];
source=fullfile(root,'transitions_full.mat');
if ~isfile(source)
    warning('CaMKIIa full transition cache missing: %s',source);
    return
end
persistent cacheFile cacheData
if isempty(cacheFile)||~strcmp(cacheFile,source)
    fprintf('Loading CaMKIIa full transition cache: %s\n',source);
    S=load(source,'BlockResults');
    assert(isfield(S,'BlockResults')&&isstruct(S.BlockResults), 'CaMKIIa transitions_full.mat must contain struct BlockResults.');
    cacheData=S.BlockResults;
    cacheFile=source;
end
R=cacheData;
% Use exported animals to match the neural mean population. If the export
% lacks animal IDs, use the saved upstream analysis selection, never all
% animals in the full cache without checking.
ids={};
if isfield(meanPanel,'pairedEntries') && isstruct(meanPanel.pairedEntries) && ~isempty(meanPanel.pairedEntries) && isfield(meanPanel.pairedEntries,'AnimalID')
    ids=unique(cellstr(string({meanPanel.pairedEntries.AnimalID})),'stable');
end
settingsFile=fullfile(root,'RunSettings_CaMKIIa.mat');
hemi=struct();
if isfile(settingsFile)
    z=load(settingsFile,'FP_animalIDs','hemisphereSelection');
    if isfield(z,'FP_animalIDs') && isempty(ids)
        ids=cellstr(string(z.FP_animalIDs));
    end
    if isfield(z,'hemisphereSelection'),hemi=z.hemisphereSelection;end
end
assert(~isempty(ids), ['Cannot identify selected CaMKIIa transition animals. Check ' 'pairedEntries or RunSettings_CaMKIIa.mat in %s.'],root);
% Honor hemisphere selection when saved. Never pool an excluded side.
for i=1:numel(ids)
    sid=ids{i};
    if ~isfield(R,sid) || ~isfield(R.(sid),condition),continue;end
    T=R.(sid).(condition);
    side='Both';
    if isfield(hemi,sid),side=char(hemi.(sid));end
    useRH=any(strcmpi(side,{'Both','RH'}));
    useLH=any(strcmpi(side,{'Both','LH'}));
    if ~useRH && ~useLH
        error('Unknown hemisphereSelection for %s: %s',sid,side);
    end
    if useRH,cbvRows=appendTransitionMatrix(cbvRows,T,'NECBVRaw',sid,condition);end
    if useLH,cbvRows=appendTransitionMatrix(cbvRows,T,'AChCBVRaw',sid,condition);end
    pupilRows=appendTransitionMatrix(pupilRows,T,'PupilRaw',sid,condition);
end
% Raw transition extraction uses exactly 60 seconds of samples at 30 Hz;
% the exported plotting grid sometimes includes an additional endpoint.
% Match sample positions, not an artificial linspace stretched to the end.
nCols=max([size(cbvRows,2),size(pupilRows,2)]);
if nCols==0
    fprintf('CaMKIIa full %s: no selected transition trials.\n',condition);
    return
end
assert((isempty(cbvRows)||size(cbvRows,2)==nCols) && (isempty(pupilRows)||size(pupilRows,2)==nCols), 'CaMKIIa transition CBV/pupil sample counts differ for %s',condition);
tExport=double(tExport(:));
if numel(tExport)==nCols
    t=tExport;
elseif numel(tExport)==nCols+1 && abs(median(diff(tExport))-1/fs)<1e-3
    t=tExport(1:nCols);
else
    error(['CaMKIIa %s transition matrix has %d samples, while export ' 'has %d. Inspect time alignment before pooling.'], condition,nCols,numel(tExport));
end
fprintf('CaMKIIa full %s: %d CBV (valid hemispheres) and %d pupil-z trials from %d selected animals.\n', condition,size(cbvRows,1),size(pupilRows,1),numel(ids));
end

function out=appendTransitionMatrix(out,T,field,sid,condition)
if ~isfield(T,field)||isempty(T.(field)),return;end
x=T.(field);
if ~isnumeric(x)||~ismatrix(x)||size(x,2)<30
    warning('%s/%s: invalid %s matrix.',sid,condition,field);
    return
end
x=double(x);
if isempty(out)
    out=x;
else
    assert(size(out,2)==size(x,2), 'Transition trial length mismatch in %s/%s.%s',sid,condition,field);
    out=[out;x]; %#ok<AGROW>
end
end
