function Output = LCOpto_Cohort(action, root)
% ONE-FILE LC optogenetic analysis for the 15-mouse CaMKIIa cohort.
% MATLAB R2021b+. Original EventData, ProcData and prior results are READ ONLY.
% Usage: Output = LCOpto_Cohort('run','D:\CaMKIIa'); % ONE COMMAND: organize + pupil + cortex
%        Output = LCOpto_Cohort('all');         % merge + pupil + Stage 2
%        Output = LCOpto_Cohort('cortex');      % CaMKIIa + QC-stratified CBV
%        Output = LCOpto_Cohort('stage2');      % mouse-level Stage 2
%        Output = LCOpto_Cohort('cbvqc');       % technical CBV QC from raw data
%        Output = LCOpto_Cohort('finalanalysis'); % updated, session-QC-masked cortex
%        Output = LCOpto_Cohort('eventraster'); % compact all-events CBV/GFP/Pupil maps
%        Output = LCOpto_Cohort('eventtraces'); % 8 event rows/page, 3 separate signal traces
%        Output = LCOpto_Cohort('rawreview');   % CONTINUOUS, not event-averaged, QC figures
%        Output = LCOpto_Cohort('sessionqc');   % 6 priority mice, cross-channel session QC
%        Output = LCOpto_Cohort('sessionqcall'); % all 15 mice, cross-channel session QC
%        Output = LCOpto_Cohort('extract');     % re-extract ALL 15 from raw data
%        Output = LCOpto_Cohort('organize');    % move old outputs into one LCOpto_Project folder
%        Output = LCOpto_Cohort('pupil','D:\CaMKIIa'); % explicit root
% Note: Existing 14+1 results are merged, NOT re-extracted by default.
if nargin<1 || isempty(action),action='run';end
if nargin<2 || isempty(root),root=pwd;end
root=char(root); action=lower(char(action));
controls={'NEACh067','NEACh075','NEACh078','NEACh079'};
experiments={'NEACh061','NEACh065','NEACh066','NEACh076','NEACh077', ...
 'NEACh080','NEACh081','NEACh083','NEACh084','NEACh091','NEACh092'};
allIDs=[controls experiments];
if strcmp(action,'eventtraces')
 root=lc_findRawRoot(root,allIDs);
 [root,sourceMAT,~]=lc_findOrMerge(root,allIDs);
 Output=lc_eventTraceSheets(root,sourceMAT,allIDs,controls);return;
end
if strcmp(action,'eventraster')
 root=lc_findRawRoot(root,allIDs);
 [root,sourceMAT,~]=lc_findOrMerge(root,allIDs);
 Output=lc_allEventRasters(root,sourceMAT,allIDs,controls);return;
end
if strcmp(action,'finalanalysis')
 root=lc_findRawRoot(root,allIDs);
 [root,sourceMAT,~]=lc_findOrMerge(root,allIDs);
 Output=lc_finalCohort(root,sourceMAT,controls,experiments);return;
end
if strcmp(action,'organize')
 Output=lc_organize(root,allIDs);return;
end
if strcmp(action,'run')
 Report=lc_organize(root,allIDs);
 Output=LCOpto_Cohort('allcore',Report.root);
 Output.organization=Report;return;
end
if strcmp(action,'extract')
 root=lc_findRawRoot(root,allIDs);
 cfg=struct();cfg.outputFolder=fullfile(root,'LCOpto_Blinded_Analysis_All15');
 cfg.stimDurationSec=5;cfg.plotEpoch=[-5 15];
 cfg.responseWindows=struct('Pupil',[0.5 10],'CaMKIIa',[0 5], ...
  'CBV',[0 10],'WhiskSpeed',[0 5],'WhiskOccupancy',[0 5]);
 cfg.baselineWindow=[-3 0];cfg.sleepPreSec=10;cfg.sleepPostSec=10;
 cfg.minFiniteFraction=.80;cfg.saveFigures=true;cfg.saveTrialMatrices=true;cfg.figureDPI=300;
 if isfile(fullfile(cfg.outputFolder,'LCOpto_BlindedResults.mat'))
  error('Consolidated extraction already exists; refusing to overwrite it.');
 end
 Output=blinded_Analyze_LCOpto_Blinded(root,allIDs,cfg);return;
end
if strcmp(action,'rawreview')
 root=lc_findRawRoot(root,allIDs);
 Output=lc_rawReview(root,allIDs);return;
end
if ismember(action,{'sessionqc','sessionqcall'})
 root=lc_findRawRoot(root,allIDs);
 idsQC={'NEACh067','NEACh078','NEACh079','NEACh077','NEACh091','NEACh092'};
 if strcmp(action,'sessionqcall'),idsQC=allIDs;end
 Output=lc_sessionQC(root,idsQC);return;
end
if strcmp(action,'cbvqc')
 root=lc_findRawRoot(root,allIDs);
 cfg=struct();cfg.outputFolder=fullfile(root,'LCOpto_Project','Outputs','CBV_QC');
 cfg.baselineWindow=[-10 -1];cfg.earlyBaselineWindow=[-10 -6];
 cfg.lateBaselineWindow=[-5 -1];cfg.plotWindow=[-10 15];
 cfg.minBaselineFinite=.90;cfg.minEventsToSummarize=3;
 cfg.medianNoiseRatioFlag=4;cfg.excessSpikeFractionFlag=.05;
 cfg.stimDuration=5;cfg.makeFigures=true;cfg.makePerSessionFigures=true;
 Output=cbvqc_Analyze_LCOpto_CBV_QC(root,allIDs,cfg);return;
end
if ~ismember(action,{'pupil','stage2','all','allcore','merge','cortex'})
 error('Action must be eventtraces, eventraster, finalanalysis, run, pupil, cortex, stage2, all, merge, cbvqc, rawreview, sessionqc, sessionqcall, extract, or organize.');
end
[root,sourceMAT,mergeInfo]=lc_findOrMerge(root,allIDs);
if strcmp(action,'merge'),Output=mergeInfo;return;end
if ismember(action,{'cortex','all','allcore'})
 cfg=struct();cfg.inputMAT=sourceMAT;
 cfg.outputDir=fullfile(root,'LCOpto_Project','Outputs','Cortex');
 cfg.controlIDs=controls;cfg.experimentalIDs=experiments;
 cfg.noCortexIDs={'NEACh075'};
 % Provisional, technical CBV groups from the established Stage 2 workflow.
 % REVIEW is reported separately, never silently included in primary tests.
 cfg.cbvPrimaryIDs={'NEACh061','NEACh065','NEACh066','NEACh076','NEACh078'};
 cfg.cbvReviewIDs={'NEACh067','NEACh077','NEACh079','NEACh091','NEACh092'};
 cfg.cbvExcludeIDs={'NEACh075','NEACh080','NEACh081','NEACh083','NEACh084'};
 cfg.baseline=[-3 0];cfg.stim=[0 5];
 cfg.minFiniteFraction=.80;cfg.minEvents=3;
 cfg.quietOccupancyMax=.10;cfg.activeOccupancyMin=.30;
 cfg.plotTime=-5:.1:15;
 Output.cortex=lc_cortexAnalysis(cfg);
end
if ismember(action,{'pupil','all','allcore'})
 cfg=struct();cfg.inputMAT={sourceMAT};
 cfg.outputDir=fullfile(root,'LCOpto_Project','Outputs','Pupil');
 cfg.controlIDs=controls;cfg.experimentalIDs=experiments;
 cfg.baseline=[-3 0];cfg.pupilWindow=[0.5 10];
 cfg.minFiniteFraction=.8;cfg.minEvents=3;
 cfg.quietOccupancyMax=.10;cfg.activeOccupancyMin=.30;
 cfg.minWhiskFraction=.8;cfg.makeFigures=true;
 Output.pupil=pupil_Analyze_LCOpto_PupilControl(cfg);
end
if ismember(action,{'stage2','all'})
 cfg=struct();cfg.inputMAT={sourceMAT};
 cfg.outputDir=fullfile(root,'LCOpto_Project','Outputs','Stage2');
 cfg.states={'Awake','NREM'};
 cfg.signals={'WhiskSpeed','WhiskOccupancy','Pupil','CaMKIIa','CBV'};
 cfg.baseline=[-3 0];
 cfg.windows=struct('WhiskSpeed',[0 5],'WhiskOccupancy',[0 5], ...
  'Pupil',[0.5 10],'CaMKIIa',[0 5],'CBV',[0 10]);
 cfg.minEventsPerMouseState=3;cfg.minEventsPerTertile=3;
 cfg.minimumFiniteFractionInWindow=.80;cfg.makeFigures=true;
 cfg.controlIDs=controls;cfg.experimentalIDs=experiments;
 cfg.cbvPrimaryIDs={'NEACh061','NEACh065','NEACh066','NEACh076','NEACh078'};
 cfg.cbvReviewIDs={'NEACh067','NEACh077','NEACh079','NEACh091','NEACh092'};
 cfg.cbvExcludeIDs={'NEACh075','NEACh080','NEACh081','NEACh083','NEACh084'};
 cfg.noCortexIDs={'NEACh075'};
 Output.stage2=stage2_Analyze_LCOpto_Stage2(cfg);
end
Output.mergedMAT=sourceMAT;
end

function Report=lc_organize(start,ids)
% SAFE, REVERSIBLE consolidation. Never deletes files, never edits raw mice.
% Validate all 15 trial matrices BEFORE moving any dataset or archived folder.
[base,matFile,~]=lc_findOrMerge(start,ids);
project=fullfile(base,'LCOpto_Project');
dataDir=fullfile(project,'Data');archive=fullfile(project,'Archive');
if ~isfolder(dataDir),mkdir(dataDir);end
if ~isfolder(archive),mkdir(archive);end
stable=fullfile(dataDir,'LCOpto_BlindedResults.mat');
rows={};
if ~strcmpi(matFile,stable)
 if isfile(stable),error('Refusing to replace existing project master MAT');end
 % COPY first and validate; only then MOVE original folder into archive.
 [ok,msg]=copyfile(matFile,stable);
 if ~ok,error('Cannot copy master MAT into project: %s',msg);end
 try
  tmp=load(stable,'Results');lc_validateAnimals(tmp.Results.animals,ids);
 catch ME
  delete(stable);rethrow(ME);
 end
 rows(end+1,:)={'Master15',matFile,stable,'COPIED and validated; source preserved'}; %#ok<AGROW>
else
 rows(end+1,:)={'Master15',matFile,stable,'Already in project'}; %#ok<AGROW>
end
legacy={ ...
 'LCOpto_Pupil_PositiveControl';'LCOpto_Cortex_ResponseAnalysis'; ...
 'LCOpto_Stage2_MouseStats';'LCOpto_CBV_SessionQC_v1'; ...
 'LCOpto_Blinded_Analysis';'LCOpto_Blinded_Analysis_NEACh061'; ...
 'LCOpto_Blinded_Analysis_All15'};
for i=1:numel(legacy)
 name=legacy{i};src=fullfile(base,name);dst=fullfile(archive,name);
 if ~isfolder(src),continue;end
 if isfolder(dst)||isfile(dst)
  % Preserve both versions; never overwrite or delete either.
  suffix=1;while isfolder(sprintf('%s_%03d',dst,suffix))||isfile(sprintf('%s_%03d',dst,suffix)),suffix=suffix+1;end
  dst=sprintf('%s_%03d',dst,suffix);
 end
 [ok,msg]=movefile(src,dst);
 if ok,status='ARCHIVED (reversible)';else,status=['NOT MOVED: ' msg];end
 rows(end+1,:)={name,src,dst,status}; %#ok<AGROW>
 fprintf('%s: %s\n',name,status);
end
% Older project output folders remain where they are, for run to update.
Report=cell2table(rows,'VariableNames',{'Folder','From','To','Status'});
if ~isfolder(project),mkdir(project);end
writetable(Report,fullfile(project,'Organization_Audit.csv'));
Report=struct('root',base,'project',project,'masterMAT',stable,'moves',Report);
fprintf('Master validated at %s\nNo files deleted; raw animal folders untouched.\n',stable);
end

function root=lc_findRawRoot(start,ids)
candidates=lc_candidateRoots(start);
root='';for i=1:numel(candidates)
 p=candidates{i};
 if isfolder(fullfile(p,ids{1},'CombinedImaging'))
  root=p;break;
 end
end
if isempty(root)
 error('Raw-data root not found under %s. Supply e.g. LCOpto_Cohort(''cbvqc'',''D:\CaMKIIa'').',start);
end
end

function roots=lc_candidateRoots(start)
% Covers a session launched from D:\ where the real experiment root is D:\CaMKIIa.
roots={start,fullfile(start,'CaMKIIa'),fullfile(start,'NEACh'), ...
 fullfile(start,'NEAChM'),fileparts(start),fullfile(fileparts(start),'CaMKIIa')};
roots=unique(roots,'stable');
end

function [root,matFile,Info]=lc_findOrMerge(start,ids)
roots=lc_candidateRoots(start);
for k=1:numel(roots)
 r=roots{k};
 merged=fullfile(r,'LCOpto_Project','Data','LCOpto_BlindedResults.mat');
 if ~isfile(merged),merged=fullfile(r,'LCOpto_Blinded_Analysis_All15','LCOpto_BlindedResults.mat');end
 if isfile(merged)
  try
   S=load(merged,'Results');lc_validateAnimals(S.Results.animals,ids);
   root=r;matFile=merged;Info=struct('outputFile',merged,'nMice',15,'reused',true);
   fprintf('Using consolidated 15-mouse MAT: %s\n',merged);return;
  catch ME
   error('Existing consolidated MAT cannot be validated: %s',ME.message);
  end
 end
 first=fullfile(r,'LCOpto_Blinded_Analysis','LCOpto_BlindedResults.mat');
 second=fullfile(r,'LCOpto_Blinded_Analysis_NEACh061','LCOpto_BlindedResults.mat');
 if isfile(first)&&isfile(second)
  root=r;[matFile,Info]=lc_mergeExisting(r,{first,second},ids);return;
 end
end
msg=sprintf(['Could not find the existing blinded results under %s.\n' ...
 'Expected both folders LCOpto_Blinded_Analysis and LCOpto_Blinded_Analysis_NEACh061,\n' ...
 'or LCOpto_Blinded_Analysis_All15.\n' ...
 'Supply the actual folder containing those results: LCOpto_Cohort(''pupil'',''D:\CaMKIIa'').'],start);
error('%s',msg);
end

function lc_validateAnimals(animals,ids)
actual=fieldnames(animals);missing=setdiff(ids,actual);extra=setdiff(actual,ids);
if ~isempty(missing)||~isempty(extra)
 error('Animal ID mismatch. Missing: %s; unexpected: %s', ...
  strjoin(missing,','),strjoin(extra,','));
end
for i=1:numel(ids)
 a=animals.(ids{i});required={'eventKeys','state','time','traces'};
 for j=1:numel(required)
  if ~isfield(a,required{j}),error('%s missing %s',ids{i},required{j});end
 end
 if numel(a.eventKeys)~=numel(a.state)
  error('Event/state mismatch for %s',ids{i});
 end
end
end

function [outFile,Info]=lc_mergeExisting(root,sources,ids)
animals=struct();Inventory=table();Features=table();mouseID=strings(0,1);sourcePath=strings(0,1);
for s=1:numel(sources)
 x=load(sources{s},'Results');
 if ~isfield(x,'Results')||~isfield(x.Results,'animals')
  error('Missing Results.animals in %s',sources{s});
 end
 old=x.Results;these=fieldnames(old.animals);
 for i=1:numel(these)
  id=these{i};
  if ~ismember(id,ids),error('Unexpected mouse %s in %s',id,sources{s});end
  if isfield(animals,id),error('Duplicate mouse %s across MAT sources',id);end
  animals.(id)=old.animals.(id);
  mouseID(end+1,1)=string(id);sourcePath(end+1,1)=string(sources{s}); %#ok<AGROW>
 end
 if isfield(old,'inventory')&&istable(old.inventory)
  Inventory=[Inventory;old.inventory]; %#ok<AGROW>
 end
 if isfield(old,'features')&&istable(old.features)
  Features=[Features;old.features]; %#ok<AGROW>
 end
end
lc_validateAnimals(animals,ids);
Results=struct('animals',animals,'inventory',Inventory,'features',Features, ...
 'settings',struct('operation','merge_existing_blinded_results', ...
 'sourceFiles',{sources},'reextracted',false));
outDir=fullfile(root,'LCOpto_Blinded_Analysis_All15');
if ~isfolder(outDir),mkdir(outDir);end
outFile=fullfile(outDir,'LCOpto_BlindedResults.mat');
if isfile(outFile),error('Refusing to overwrite existing %s',outFile);end
MergeAudit=table(mouseID,sourcePath,'VariableNames',{'Mouse','OriginalMAT'});
save(outFile,'Results','MergeAudit','-v7.3');
writetable(MergeAudit,fullfile(outDir,'Merge_SourceAudit.csv'));
if ~isempty(Inventory),writetable(Inventory,fullfile(outDir,'Opto_EventInventory.csv'));end
if ~isempty(Features),writetable(Features,fullfile(outDir,'Opto_BlindedResponseFeatures.csv'));end
Info=struct('outputFile',outFile,'nMice',numel(fieldnames(animals)),'reused',false);
fprintf('Merged all 15 mice into %s without re-extracting raw data.\n',outFile);
end

function Results = blinded_Analyze_LCOpto_Blinded(root,animalIDs,cfg)
% blinded_Analyze_LCOpto_Blinded -- independent, blinded, read-only event analysis.
% Identity: file ID + event onset; never pair trials by row number.
% Sources: EventData.CBV.P_NE.(stim|optostim), GFP.P_NE,
%          Pupil.zDiameter, whiskerAngle, binWhiskerAngle.
% ECoG intentionally deferred. All source MAT files remain untouched.
if ~exist(cfg.outputFolder,'dir'), mkdir(cfg.outputFolder); end
figDir=fullfile(cfg.outputFolder,'IndividualMice');
if ~exist(figDir,'dir'), mkdir(figDir); end
states={'Awake','NREM','REM'};
signals={'WhiskSpeed','Pupil','CaMKIIa','CBV'};
Inventory=table(); Features=table();
Results=struct('settings',cfg,'animals',struct());
for ai=1:numel(animalIDs)
    mouse=animalIDs{ai}; datadir=fullfile(root,mouse,'CombinedImaging');
    fprintf('[%02d/%02d] %s\n',ai,numel(animalIDs),mouse);
    if ~isfolder(datadir)
        Inventory=[Inventory; blinded_inventoryRow(mouse,'missing_directory',0,0,0,0,0)]; %#ok<AGROW>
        continue
    end
    ef=dir(fullfile(datadir,'*_EventData.mat'));
    if isempty(ef)
        Inventory=[Inventory; blinded_inventoryRow(mouse,'missing_EventData',0,0,0,0,0)]; %#ok<AGROW>
        continue
    end
    if numel(ef)>1
        warning('%s has %d EventData files; taking matching mouse prefix if unique.',mouse,numel(ef));
        matching=startsWith({ef.name},[mouse '_']);
        if nnz(matching)==1, ef=ef(matching); else
            Inventory=[Inventory; blinded_inventoryRow(mouse,'ambiguous_EventData_files',0,0,0,0,0)]; %#ok<AGROW>
            continue
        end
    end
    try
        tmp=load(fullfile(datadir,ef(1).name),'EventData');
        if ~isfield(tmp,'EventData'), error('EventData variable missing'); end
        E=tmp.EventData;clear tmp
        sources=struct('CaMKIIa',{{'GFP','P_NE'}},'CBV',{{'CBV','P_NE'}}, ...
                       'Pupil',{{'Pupil','zDiameter'}}, ...
                       'WhiskAngle',{{'whiskerAngle'}}, ...
                       'WhiskBinary',{{'binWhiskerAngle'}});
        anchor=blinded_getLeaf(E,sources.CBV);
        if isempty(anchor), anchor=blinded_getLeaf(E,sources.CaMKIIa); end
        if isempty(anchor)
            Inventory=[Inventory; blinded_inventoryRow(mouse,'no_RH_anchor',0,0,0,0,0)]; %#ok<AGROW>
            continue
        end
        [keys,anchorNote]=blinded_eventKeys(anchor);
        if isempty(keys)
            Inventory=[Inventory; blinded_inventoryRow(mouse,'no_identified_opto_events',0,0,0,0,0)]; %#ok<AGROW>
            continue
        end
        n=numel(keys); labels=repmat({'Unknown'},n,1); woke=false(n,1);
        % ProcData is read only for recording file IDs. Missing state is Unknown,
        % never silently assigned as Awake.
        fileList=unique({keys.fileID});
        for fi=1:numel(fileList)
            fid=fileList{fi}; idx=find(strcmp({keys.fileID},fid));
            pf=fullfile(datadir,sprintf('%s_%s_ProcData.mat',mouse,fid));
            if ~isfile(pf)
                dd=dir(fullfile(datadir,sprintf('%s_%s*_ProcData.mat',mouse,fid)));
                if numel(dd)==1,pf=fullfile(datadir,dd.name);end
            end
            if ~isfile(pf), continue; end
            try
                ss=load(pf,'ProcData');
                for k=idx
                    [labels{k},woke(k)] = blinded_preState(ss.ProcData,keys(k).onset,cfg.sleepPreSec,cfg.sleepPostSec);
                end
            catch ME
                warning('%s/%s state labels not available: %s',mouse,fid,ME.message);
            end
        end
        [time,dt]=blinded_timeForLeaf(anchor); if isempty(time), error('Invalid anchor epoch');end
        traces=struct();matched=struct();
        names=fieldnames(sources);
        for si=1:numel(names)
            nm=names{si};leaf=blinded_getLeaf(E,sources.(nm));
            [traces.(nm),matched.(nm)]=blinded_matchLeaf(leaf,keys,time);
        end
        % Continuous whisker speed in angle units/second, no binary substitution.
        a=traces.WhiskAngle;
        v=nan(size(a));
        if ~isempty(a)
            v(:,2:end)=abs(diff(a,1,2))/dt;
            v=movmean(v,max(1,round(0.2/dt)),2,'omitnan');
        end
        traces.WhiskSpeed=v;
        traces.WhiskOccupancy=double(traces.WhiskBinary>0);
        traces.WhiskOccupancy(~isfinite(traces.WhiskBinary))=NaN;
        % Event-specific pre-zeroing for display and change measurements,
        % not a second global resting-baseline normalization.
        pre=time>=cfg.baselineWindow(1) & time<cfg.baselineWindow(2);
        if nnz(pre)<3,error('No adequate prestimulus baseline samples');end
        for nm={'Pupil','CaMKIIa','CBV'}
            f=nm{1};x=traces.(f);
            traces.(f)=x-mean(x(:,pre),2,'omitnan');
        end
        % Technical QC is independent for every signal; do not discard other
        % channels when pupil or a fluorescence trace is absent.
        good=struct();
        for nm={'Pupil','CaMKIIa','CBV','WhiskSpeed','WhiskOccupancy'}
            f=nm{1};x=traces.(f);
            good.(f)=sum(isfinite(x),2)>=cfg.minFiniteFraction*size(x,2);
            x(~good.(f),:)=NaN;
            traces.(f)=x;
        end
        Results.animals.(mouse)=struct('blinded_eventKeys',keys,'state',{labels}, ...
            'postWake',woke,'time',time,'matching',matched,'anchor',anchorNote);
        if cfg.saveTrialMatrices
            Results.animals.(mouse).traces=traces;
            Results.animals.(mouse).technicalValid=good;
        end
        counts=cellfun(@(x)nnz(strcmp(labels,x)),states);
        Inventory=[Inventory;blinded_inventoryRow(mouse,'processed',n,counts(1),counts(2),counts(3),nnz(strcmp(labels,'Unknown')))]; %#ok<AGROW>
        for st=1:numel(states)
            which=strcmp(labels,states{st});
            for si=1:numel(signals)
                name=signals{si}; X=traces.(name)(which,:);
                win=cfg.responseWindows.(name); response=time>=win(1) & time<=win(2);
                % Two-sided amplitude and signed AUC describe response, not
                % whether the stimulation successfully activated LC.
                valid=good.(name)&which(:);
                XX=traces.(name)(valid,:);
                vals=mean(XX(:,response),2,'omitnan');
                peaks=max(abs(XX(:,response)),[],2,'omitnan');
                if isempty(XX), av=NaN;pk=NaN;auc=NaN;nValid=0;
                else
                    av=mean(vals,'omitnan');pk=mean(peaks,'omitnan');
                    auc=mean(trapz(time(response),XX(:,response),2),'omitnan');
                    nValid=size(XX,1);
                end
                Features=[Features;table({mouse},{states{st}},{name},nValid,av,pk,auc, ...
                    'VariableNames',{'Mouse','State','Signal','NValidEvents','MeanWindowValue','MeanAbsolutePeak','MeanSignedAUC'})]; %#ok<AGROW>
            end
        end
        if cfg.saveFigures
            blinded_drawMouse(mouse,time,traces,labels,states,signals,cfg,figDir,anchorNote);
        end
        clear E
    catch ME
        warning('Blinded mouse %s not processed: %s',mouse,ME.message);
        Inventory=[Inventory;blinded_inventoryRow(mouse,['error_' ME.identifier],0,0,0,0,0)]; %#ok<AGROW>
    end
end
writetable(Inventory,fullfile(cfg.outputFolder,'Opto_EventInventory.csv'));
writetable(Features,fullfile(cfg.outputFolder,'Opto_BlindedResponseFeatures.csv'));
Results.inventory=Inventory;Results.features=Features;
% Save without replacing an earlier result; output folder is separate.
save(fullfile(cfg.outputFolder,'LCOpto_BlindedResults.mat'),'Results','-v7.3');
fprintf('Blinded analysis complete. Output: %s\n',cfg.outputFolder);
end

function T=blinded_inventoryRow(id,status,total,awake,nrem,rem,unknown)
T=table({id},{status},total,awake,nrem,rem,unknown,'VariableNames', ...
 {'Mouse','Status','NOpto','AwakeEvents','NREMEvents','REMEvents','UnknownEvents'});
end

function L=blinded_getLeaf(E,path)
L=[];T=E;
for i=1:numel(path)
    if ~isstruct(T)||~isfield(T,path{i}),return;end
    T=T.(path{i});
end
if ~isstruct(T),return;end
% Support both real-world formats: opto tagged inside stim, or .optostim.
L=struct();
for optoField={'stim','optostim'}
    f=optoField{1};
    if isfield(T,f)&&isstruct(T.(f)),L.(f)=T.(f);end
end
if isempty(fieldnames(L)),L=[];end
end

function [keys,note]=blinded_eventKeys(L)
keys=struct('fileID',{},'onset',{});note='';
% Prefer source .stim with OptoStim names; also accept distinct .optostim.
for field={'stim','optostim'}
    name=field{1};if ~isfield(L,name),continue;end
    D=L.(name);if ~isfield(D,'eventTime')||~isfield(D,'fileIDs'),continue;end
    tt=double(D.eventTime(:));ff=cellstr(string(D.fileIDs(:)));
    if numel(tt)~=numel(ff),continue;end
    names=cell(numel(tt),1);
    if isfield(D,'solenoidName')
        names=cellstr(string(D.solenoidName(:)));
        if numel(names)~=numel(tt),names=repmat({''},numel(tt),1);end
    else
        names=repmat({''},numel(tt),1);
    end
    if strcmp(name,'stim')
        keep=strcmpi(strtrim(names),'OptoStim');
    else
        % Dedicated optostim leaf is sufficient only if its labels do not
        % contradict it; excludes accidentally copied sensory stim labels.
        keep=cellfun(@(c) isempty(strtrim(c))||strcmpi(strtrim(c),'OptoStim'),names);
    end
    keep=keep & isfinite(tt) & tt>0 & ~cellfun(@isempty,ff);
    ids=find(keep);
    for j=ids(:)'
        if ~blinded_hasKey(keys,ff{j},tt(j))
            keys(end+1)=struct('fileID',ff{j},'onset',tt(j)); %#ok<AGROW>
        end
    end
end
if ~isempty(keys)
    [~,i]=sort([keys.onset]);keys=keys(i);
end
note=sprintf('Candidate unique event identities: %d',numel(keys));
end
function tf=blinded_hasKey(keys,f,t)
if isempty(keys),tf=false;return;end
tf=any(strcmp({keys.fileID},f)&abs([keys.onset]-t)<0.025);
end
function [t,dt]=blinded_timeForLeaf(L)
t=[];dt=NaN;
for f={'stim','optostim'}
    if ~isfield(L,f{1}),continue;end
    D=L.(f{1});
    if isfield(D,'data'),A=D.data;elseif isfield(D,'NormData'),A=D.NormData;else,continue;end
    if ~isfield(D,'epoch')||~isfield(D,'samplingRate'),continue;end
    fs=double(D.samplingRate);if fs<=0,continue;end
    nt=size(A,1);dt=1/fs;t=(0:nt-1)/fs-double(D.epoch.offset);return
end
end

function [X,nMatched]=blinded_matchLeaf(L,keys,targetTime)
X=nan(numel(keys),numel(targetTime));nMatched=0;
if isempty(L),return;end
found=false(numel(keys),1);
for fld={'stim','optostim'}
    f=fld{1};if ~isfield(L,f),continue;end
    D=L.(f);
    if ~isfield(D,'eventTime')||~isfield(D,'fileIDs')||~isfield(D,'data'),continue;end
    tt=double(D.eventTime(:));ff=cellstr(string(D.fileIDs(:)));
    if numel(tt)~=numel(ff),continue;end
    [t,~]=blinded_timeForLeaf(struct(f,D));if isempty(t),continue;end
    for j=1:numel(keys)
        if found(j),continue;end
        ix=find(strcmp(ff,keys(j).fileID)&abs(tt-keys(j).onset)<0.025);
        if numel(ix)~=1,continue;end
        if isfield(D,'solenoidName')
            nm=cellstr(string(D.solenoidName(:)));
            if numel(nm)==numel(tt) && ~isempty(nm{ix}) && ~strcmpi(nm{ix},'OptoStim')
                continue
            end
        end
        A=D.data;
        if size(A,2)<ix,continue;end
        z=double(A(:,ix));
        if size(A,3)>1,z=mean(double(A(:,ix,:)),3,'omitnan');end
        if numel(t)==numel(targetTime)&&max(abs(t(:)-targetTime(:)))<1e-5
            X(j,:)=z(:)';
        else
            X(j,:)=interp1(t(:),z(:),targetTime(:),'linear',NaN)';
        end
        found(j)=true;
    end
end
nMatched=nnz(found);
end

function [lab,woke]=blinded_preState(P,t,preSec,postSec)
lab='Unknown';woke=false;
try
    L=P.sleep.logicals.Manual;
    a=logical(L.awakeLogical(:)); n=logical(L.nremLogical(:));r=logical(L.remLogical(:));
    % Stored manual sleep labels are five-second bins (0.2 Hz).
    fs=0.2;
    if numel(a)==0||numel(a)~=numel(n)||numel(a)~=numel(r),return;end
    preStart=ceil((t-preSec)*fs)+1;preEnd=ceil(t*fs);
    postStart=floor(t*fs)+1;postEnd=ceil((t+postSec)*fs);
    if preStart<1||preEnd>numel(a)||preStart>preEnd,return;end
    if all(a(preStart:preEnd)), lab='Awake';
    elseif all(n(preStart:preEnd)),lab='NREM';
    elseif all(r(preStart:preEnd)),lab='REM';
    end
    if ~strcmp(lab,'Unknown')&&~strcmp(lab,'Awake')&&postStart>=1&&postEnd<=numel(a)
        woke=any(a(postStart:postEnd));
    end
catch
end
end

function [mu,lo,hi,n]=blinded_CI95(X)
if isempty(X),mu=[];lo=[];hi=[];n=[];return;end
n=sum(~isnan(X),1);mu=mean(X,1,'omitnan');SD=std(X,0,1,'omitnan');
SEM=SD./sqrt(max(n,1));critical=tinv(0.975,max(n-1,1));critical(n<2)=NaN;
w=critical.*SEM;lo=mu-w;hi=mu+w;
end
function blinded_drawMouse(mouse,t,traces,labels,states,signals,cfg,figDir,note)
f=figure('Visible','off','Color','w','Units','inches','Position',[0 0 8.5 11]);
layout=tiledlayout(f,4,3,'TileSpacing','compact','Padding','compact');
colors=struct('WhiskSpeed',[0.1 0.1 0.1],'Pupil',[0.30 0.30 0.30], ...
   'CaMKIIa',[0.53 0.30 0.62],'CBV',[0.82 0.13 0.20]);
for row=1:4
    name=signals{row};
    for col=1:3
        ax=nexttile(layout,(row-1)*3+col);hold(ax,'on');
        rows=strcmp(labels,states{col});X=traces.(name)(rows,:);
        [m,lo,hi,~]=blinded_CI95(X);
        if ~isempty(m)
            ok=isfinite(lo)&isfinite(hi)&t>=cfg.plotEpoch(1)&t<=cfg.plotEpoch(2);
            if nnz(ok)>2
                fill(ax,[t(ok) fliplr(t(ok))],[lo(ok) fliplr(hi(ok))], ...
                    colors.(name),'FaceAlpha',0.18,'EdgeColor','none');
            end
            plot(ax,t,m,'-','Color',colors.(name),'LineWidth',1.5);
        end
        xlim(ax,cfg.plotEpoch);yl=ylim(ax);
        hStim=patch(ax,[0 cfg.stimDurationSec cfg.stimDurationSec 0], ...
            [yl(1) yl(1) yl(2) yl(2)],[.75 .75 .75], ...
            'FaceAlpha',0.17,'EdgeColor','none','HandleVisibility','off');
        try,uistack(hStim,'bottom');catch,end
        ylim(ax,yl);
        if col==1,ylabel(ax,name,'Interpreter','none');end
        if row==1,title(ax,sprintf('%s (n=%d)',states{col},nnz(rows)));end
        if row==4,xlabel(ax,'Time from LED onset (s)');end
        box(ax,'off');set(ax,'FontSize',8);
    end
end
title(layout,sprintf('%s | blinded optostimulation | %s',mouse,note), ...
    'Interpreter','none','FontSize',11);
set(f,'PaperUnits','inches','PaperSize',[8.5 11], ...
      'PaperPositionMode','manual','PaperPosition',[0 0 8.5 11]);
base=fullfile(figDir,[mouse '_LCOpto_Blinded']);
print(f,[base '.pdf'],'-dpdf','-painters');
print(f,[base '.png'],'-dpng',sprintf('-r%d',cfg.figureDPI));
savefig(f,[base '.fig']);close(f);
end


function Output = cbvqc_Analyze_LCOpto_CBV_QC(root,ids,cfg)
% Independent, read-only CBV technical QC. Uses EventData.CBV.P_NE and
% ProcData.data.CBV.P_NE (when present). Never selects on evoked response.
% Trial identity = exact recording fileID + nominal stimulation onset.
% Output decisions are *review flags*, never automated biological exclusion.
if ~isfolder(cfg.outputFolder),mkdir(cfg.outputFolder);end
figDir=fullfile(cfg.outputFolder,'CBV_SessionFigures');
if ~isfolder(figDir),mkdir(figDir);end
EventRows=table(); SessionRows=table(); MouseRows=table();
for mi=1:numel(ids)
    id=ids{mi}; fprintf('CBV technical QC %d/%d: %s\n',mi,numel(ids),id);
    dataDir=fullfile(root,id,'CombinedImaging');
    if ~isfolder(dataDir)
        MouseRows=[MouseRows;cbvqc_mouseRow(id,'MISSING_FOLDER',0,0,NaN)]; %#ok<AGROW>
        continue
    end
    [L,err]=cbvqc_readEventLeaf(dataDir,id);
    if ~isempty(err)
        warning('%s: %s',id,err);
        MouseRows=[MouseRows;cbvqc_mouseRow(id,err,0,0,NaN)]; %#ok<AGROW>
        continue
    end
    [K,XX,t,origin]=cbvqc_extractOpto(L);
    if isempty(K)
        MouseRows=[MouseRows;cbvqc_mouseRow(id,'NO_OPTO_CBV_EVENTS',0,0,NaN)]; %#ok<AGROW>
        continue
    end
    % cbvqc_extractOpto already deduplicates across .stim and .optostim using
    % matched fileID and timestamp. Do not deduplicate by array position.
    mBas=t>=cfg.baselineWindow(1) & t<cfg.baselineWindow(2);
    mEarly=t>=cfg.earlyBaselineWindow(1) & t<cfg.earlyBaselineWindow(2);
    mLate=t>=cfg.lateBaselineWindow(1) & t<cfg.lateBaselineWindow(2);
    if nnz(mBas)<10
        MouseRows=[MouseRows;cbvqc_mouseRow(id,'INVALID_EVENT_EPOCH',numel(K),0,NaN)]; %#ok<AGROW>
        continue
    end
    % Each metric below is computed exclusively before stimulation.
    n=numel(K); eventSD=nan(n,1); medVal=nan(n,1); drift=nan(n,1);
    spikeFrac=nan(n,1); finiteFrac=nan(n,1); maxStep=nan(n,1);
    for k=1:n
        x=XX(k,:);b=x(mBas);finiteFrac(k)=nnz(isfinite(b))/numel(b);
        if finiteFrac(k)<cfg.minBaselineFinite,continue;end
        eventSD(k)=std(b,0,'omitnan');
        medVal(k)=median(b,'omitnan');
        drift(k)=mean(x(mLate),'omitnan')-mean(x(mEarly),'omitnan');
        d=diff(b);d=d(isfinite(d));
        if numel(d)>4
            medD=median(d);sigD=1.4826*median(abs(d-medD));
            if isfinite(sigD)&&sigD>0
                spikeFrac(k)=mean(abs(d-medD)>8*sigD);
            elseif all(d==0)
                spikeFrac(k)=0;
            end
            maxStep(k)=max(abs(d));
        end
    end
    fileNames=unique({K.fileID},'stable');
    mouseMed=median(eventSD,'omitnan');
    validAll=nnz(isfinite(eventSD));
    MouseRows=[MouseRows;cbvqc_mouseRow(id,'SCREENED',n,validAll,mouseMed)]; %#ok<AGROW>
    oneRows=table();
    for fi=1:numel(fileNames)
        fid=fileNames{fi};mask=strcmp({K.fileID},fid)';ix=find(mask);
        [rawStats,rawNote]=cbvqc_procDataCBVSummary(dataDir,id,fid);
        for jj=1:numel(ix)
            i=ix(jj);
            EventRows=[EventRows;table({id},{fid},K(i).onset,{origin{i}}, ...
                finiteFrac(i),eventSD(i),medVal(i),drift(i),spikeFrac(i),maxStep(i), ...
                'VariableNames',{'Mouse','FileID','OnsetSec','SourceLeaf', ...
                'BaselineFiniteFraction','BaselineSD','BaselineMedian', ...
                'BaselineEarlyLateDifference','BaselineSpikeFraction','MaxSingleSampleStep'})]; %#ok<AGROW>
        end
        nValid=nnz(isfinite(eventSD(mask)));
        sessNoise=median(eventSD(mask),'omitnan');
        sessionDrift=median(abs(drift(mask)),'omitnan');
        medSpike=median(spikeFrac(mask),'omitnan');
        reason={};
        if nValid<cfg.minEventsToSummarize, reason{end+1}='FEW_VALID_TRIALS';end %#ok<AGROW>
        if isfinite(mouseMed) && mouseMed>0 && isfinite(sessNoise) && ...
                sessNoise>cfg.medianNoiseRatioFlag*mouseMed
            reason{end+1}='HIGH_NOISE_RELATIVE_TO_MOUSE';end %#ok<AGROW>
        if isfinite(medSpike) && medSpike>cfg.excessSpikeFractionFlag
            reason{end+1}='FREQUENT_PRESTIM_SPIKES';end %#ok<AGROW>
        if isempty(reason),status='REVIEW_RAW_LABELING';else,status='FLAG_REVIEW';end
        if isempty(reason),reason={'No automatic exclusion; verify plasma-label quality independently'};end
        knownConcern=cbvqc_priorCBVConcern(id);
        sess=table({id},{fid},numel(ix),nValid,sessNoise, ...
             sessionDrift,medSpike,rawStats.nSamples,rawStats.finiteFraction, ...
             rawStats.fullTraceMedian,rawStats.fullTraceSD, ...
             {rawNote},{knownConcern},{status},{strjoin(reason,'; ')}, ...
             'VariableNames',{'Mouse','FileID','NOptoEvents','NBaselineValid', ...
             'MedianPrestimSD','MedianAbsPrestimEarlyLateDifference', ...
             'MedianPrestimSpikeFraction','ContinuousCBVSamples','ContinuousCBVFiniteFraction', ...
             'ContinuousCBVMedian','ContinuousCBVSD','RawTraceNote','KnownCBVTechnicalConcern','QCStatus','QCReason'});
        SessionRows=[SessionRows;sess];oneRows=[oneRows;sess]; %#ok<AGROW>
        if cfg.makeFigures && cfg.makePerSessionFigures
            try
                cbvqc_sessionFigure(figDir,id,fid,t,XX(mask,:),cfg,sessNoise,nValid);
            catch ME
                warning('Per-session figure %s/%s: %s',id,fid,ME.message);
            end
        end
    end
    if cfg.makeFigures
        try
            cbvqc_overviewFigure(figDir,id,fileNames,K,eventSD,drift,spikeFrac,oneRows);
        catch ME
            warning('Overview figure %s: %s',id,ME.message);
        end
    end
end
writetable(EventRows,fullfile(cfg.outputFolder,'CBV_EventTechnicalQC.csv'));
writetable(SessionRows,fullfile(cfg.outputFolder,'CBV_SessionTechnicalQC.csv'));
writetable(MouseRows,fullfile(cfg.outputFolder,'CBV_MouseTechnicalInventory.csv'));
Output=struct('eventQC',EventRows,'sessionQC',SessionRows,'mouseInventory',MouseRows,'settings',cfg);
save(fullfile(cfg.outputFolder,'LCOpto_CBV_SessionQC.mat'),'Output','-v7.3');
fprintf('CBV QC completed: %s\n',cfg.outputFolder);
end

function T=cbvqc_mouseRow(id,status,n,nValid,med)
T=table({id},{status},n,nValid,med,'VariableNames', ...
    {'Mouse','Status','NOptoEvents','NBaselineValid','MedianPrestimSD'});
end

function [L,errorMessage]=cbvqc_readEventLeaf(dataDir,id)
L=[];errorMessage='';
f=fullfile(dataDir,[id '_EventData.mat']);
if ~isfile(f)
    ff=dir(fullfile(dataDir,'*_EventData.mat'));
    if numel(ff)~=1,errorMessage='MISSING_OR_AMBIGUOUS_EVENTDATA';return;end
    f=fullfile(dataDir,ff(1).name);
end
try
    S=load(f,'EventData'); E=S.EventData;
    if ~isfield(E,'CBV')||~isfield(E.CBV,'P_NE')
        errorMessage='MISSING_CBV_P_NE';return
    end
    L=E.CBV.P_NE;
catch ME
    errorMessage=['EVENTDATA_LOAD_ERROR: ' ME.message];
end
end

function [keys,X,t,sources]=cbvqc_extractOpto(L)
keys=struct('fileID',{},'onset',{});X=[];t=[];sources={};
for names={'stim','optostim'}
    nm=names{1};if ~isfield(L,nm),continue;end
    A=L.(nm);
    if ~isfield(A,'eventTime')||~isfield(A,'fileIDs')||~isfield(A,'data')|| ...
            ~isfield(A,'samplingRate')||~isfield(A,'epoch'),continue;end
    if ~isnumeric(A.data)||ndims(A.data)>3,continue;end
    fs=double(A.samplingRate);if isempty(fs)||fs(1)<=0,continue;end
    time=((0:size(A.data,1)-1)/fs(1))-double(A.epoch.offset);
    if isempty(t),t=time;end
    tt=double(A.eventTime(:));ff=cellstr(string(A.fileIDs(:)));
    if numel(tt)~=numel(ff),continue;end
    if strcmp(nm,'stim')
        if ~isfield(A,'solenoidName'),continue;end
        labels=cellstr(string(A.solenoidName(:)));
        if numel(labels)~=numel(tt),continue;end
        keep=strcmpi(strtrim(labels),'OptoStim');
    else
        keep=true(numel(tt),1);
        if isfield(A,'solenoidName')
            labels=cellstr(string(A.solenoidName(:)));
            if numel(labels)==numel(tt)
                keep=strcmpi(strtrim(labels),'OptoStim')|strcmp(strtrim(labels),'');
            end
        end
    end
    for j=find(keep(:) & isfinite(tt) & tt>0)'
        if isempty(ff{j})||j>size(A.data,2),continue;end
        matches=find(strcmp({keys.fileID},ff{j}) & abs([keys.onset]-tt(j))<0.025);
        if ~isempty(matches),continue;end
        z=double(A.data(:,j,1));
        if size(A.data,3)>1,z=mean(double(A.data(:,j,:)),3,'omitnan');end
        if numel(time)~=numel(t)||max(abs(time(:)-t(:)))>1e-5
            z=interp1(time(:),z(:),t(:),'linear',NaN);
        end
        keys(end+1)=struct('fileID',ff{j},'onset',tt(j)); %#ok<AGROW>
        X(end+1,:)=z(:)'; %#ok<AGROW>
        sources{end+1,1}=nm; %#ok<AGROW>
    end
end
end

function [S,note]=cbvqc_procDataCBVSummary(dataDir,id,fid)
S=struct('nSamples',NaN,'finiteFraction',NaN,'fullTraceMedian',NaN,'fullTraceSD',NaN);
note='Continuous RH CBV not available';
pf=fullfile(dataDir,sprintf('%s_%s_ProcData.mat',id,fid));
if ~isfile(pf)
    dd=dir(fullfile(dataDir,sprintf('%s_%s*_ProcData.mat',id,fid)));
    if numel(dd)==1,pf=fullfile(dataDir,dd(1).name);end
end
if ~isfile(pf),note='ProcData not found';return;end
try
    A=load(pf,'ProcData');
    if ~isfield(A.ProcData,'data')||~isfield(A.ProcData.data,'CBV')|| ...
            ~isfield(A.ProcData.data.CBV,'P_NE')
        note='ProcData.data.CBV.P_NE not present';return
    end
    x=double(A.ProcData.data.CBV.P_NE);x=x(:);
    S.nSamples=numel(x);S.finiteFraction=mean(isfinite(x));
    S.fullTraceMedian=median(x,'omitnan');S.fullTraceSD=std(x,0,'omitnan');
    note='Continuous RH CBV channel available; values may already be processed';
catch ME
    note=['ProcData inspection error: ' ME.message];
end
end

function cbvqc_sessionFigure(figDir,id,fid,t,X,cfg,noise,nValid)
f=figure('Visible','off','Color','w','Units','inches','Position',[1 1 8.5 11]);
c=onCleanup(@()close(f));
tl=tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
title(tl,sprintf('%s | file %s | n=%d, baseline-valid=%d',id,fid,size(X,1),nValid), ...
    'Interpreter','none','FontSize',11);
pre=t>=cfg.baselineWindow(1)&t<cfg.baselineWindow(2);
post=t>=cfg.plotWindow(1)&t<=cfg.plotWindow(2);
if ~any(post),post=true(size(t));end
A=X-mean(X(:,pre),2,'omitnan');
ax=nexttile(tl);hold(ax,'on');
for i=1:size(A,1)
    plot(ax,t(post),A(i,post),'Color',[.82 .72 .72],'LineWidth',.5);
end
cbvqc_stimShade(ax,0,cfg.stimDuration);
xlim(ax,cfg.plotWindow);ylabel(ax,'Baseline-centered CBV');title(ax,'All stimulation events (not smoothed)');
ax=nexttile(tl);hold(ax,'on');
[n,mu,lo,hi]=cbvqc_ciAcrossEvents(A);
ok=n>=2&isfinite(lo)&isfinite(hi);
if nnz(ok)>2
    patch(ax,[t(ok) fliplr(t(ok))],[lo(ok) fliplr(hi(ok))],[.82 .13 .20], ...
        'EdgeColor','none','FaceAlpha',.18);
end
plot(ax,t,mu,'-','Color',[.82 .13 .20],'LineWidth',1.7);
cbvqc_stimShade(ax,0,cfg.stimDuration);
xlim(ax,cfg.plotWindow);ylabel(ax,'CBV');title(ax,'Mean and event-based 95% CI (descriptive only)');
ax=nexttile(tl);imagesc(ax,t,1:size(A,1),A);axis(ax,'xy');colormap(ax,'parula');
colorbar(ax);xlim(ax,cfg.plotWindow);xlabel(ax,'Time from LED onset (s)');ylabel(ax,'Event number');
title(ax,sprintf('Unsmoothed event heatmap | median pre SD %.3g',noise));
cbvqc_exportLetter(f,fullfile(figDir,[id '_' cbvqc_safeName(fid) '_CBV_SessionQC']));
end

function cbvqc_overviewFigure(figDir,id,fileNames,K,sdv,drift,spike,sessionRows)
f=figure('Visible','off','Color','w','Units','inches','Position',[1 1 8.5 11]);
c=onCleanup(@()close(f));
tl=tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
title(tl,[id ' | per-file CBV technical metrics (pre-LED only)'],'Interpreter','none');
metrics={sdv,abs(drift),spike};labs={'Prestim SD','Absolute early/late prestim difference','Prestim spike fraction'};
for m=1:3
    ax=nexttile(tl);hold(ax,'on');
    for fi=1:numel(fileNames)
        idx=find(strcmp({K.fileID},fileNames{fi}));
        if isempty(idx),continue;end
        plot(ax,fi+0.1*linspace(-.4,.4,numel(idx)),metrics{m}(idx),'o', ...
            'MarkerSize',3,'Color',[.50 .50 .50]);
        plot(ax,fi,median(metrics{m}(idx),'omitnan'),'ko','MarkerFaceColor','k','MarkerSize',5);
    end
    xlim(ax,[.5 numel(fileNames)+.5]);xticks(ax,1:numel(fileNames));
    xticklabels(ax,fileNames);xtickangle(ax,45);ylabel(ax,labs{m});
end
xlabel(tl,'Recording file ID');
cbvqc_exportLetter(f,fullfile(figDir,[id '_CBV_QC_Overview']));
end

function [n,mu,lo,hi]=cbvqc_ciAcrossEvents(X)
n=sum(isfinite(X),1);mu=mean(X,1,'omitnan');
sd=std(X,0,1,'omitnan');sem=sd./sqrt(max(n,1));
tcrit=tinv(.975,max(n-1,1));tcrit(n<2)=NaN;
half=tcrit.*sem;lo=mu-half;hi=mu+half;
end

function cbvqc_stimShade(ax,start,duration)
y=ylim(ax);h=patch(ax,start+[0 duration duration 0],[y(1) y(1) y(2) y(2)], ...
    [.85 .85 .85],'FaceAlpha',.18,'EdgeColor','none','HandleVisibility','off');
try,uistack(h,'bottom');catch,end
ylim(ax,y);
end
function cbvqc_exportLetter(f,stem)
set(f,'PaperUnits','inches','PaperSize',[8.5 11], ...
      'PaperPosition',[0 0 8.5 11],'PaperOrientation','portrait');
print(f,[stem '.pdf'],'-dpdf','-painters');
print(f,[stem '.png'],'-dpng','-r300');
savefig(f,[stem '.fig']);
end
function x=cbvqc_safeName(x)
x=regexprep(x,'[^A-Za-z0-9_-]','_');
end

function note=cbvqc_priorCBVConcern(id)
switch id
    case 'NEACh075'
        note='Pupil-only control; no usable cortical imaging per experimental log';
    case {'NEACh080','NEACh081','NEACh083','NEACh084'}
        note='mScarlet injection issue plus cortical mCherry: exclude primary CBV regardless of numerical smoothness';
    case {'NEACh091','NEACh092'}
        note='Questionable CBV: independent QC and raw fluorescence review required';
    otherwise
        note='No reported CBV-specific labeling concern; still requires technical review';
end
end


function Summary = stage2_Analyze_LCOpto_Stage2(cfg)
% READ-ONLY Stage 2; mouse = biological replicate. MATLAB R2021b or later.
% Descriptive trial traces: event-based Student-t 95% CI (as requested).
% Inference: mouse-level signed response, high-low matched differences.
% High/low whisking defined within each mouse/state, bottom/top thirds of
% whisk-speed CHANGE (post 0:5 minus pre -3:0). Mid-third excluded.
% Do NOT interpret high-low whisk speed group separation as independent test.
if ~isfolder(cfg.outputDir), mkdir(cfg.outputDir); end
figDir = fullfile(cfg.outputDir,'Figures_CompactSquare');
if cfg.makeFigures && ~isfolder(figDir),mkdir(figDir);end
[A,srcAudit] = stage2_collectAnimals(cfg.inputMAT);
writetable(srcAudit,fullfile(cfg.outputDir,'SourceAudit.csv'));
ids=fieldnames(A);
if isempty(ids), error('No saved trial matrices loaded. Check inputMAT paths and cfg.saveTrialMatrices=true in Stage 1.');end

states=cfg.states; signals=cfg.signals;
rows={}; comp={}; spear={}; avail={};
for ii=1:numel(ids)
    id=ids{ii}; animal=A.(id);
    if ~isfield(animal,'traces') || ~isfield(animal,'time') || ~isfield(animal,'state')
        warning('%s has no saved traces/state/time; skipping.',id); continue
    end
    t=double(animal.time(:)'); labels=cellstr(string(animal.state(:)));
    n=numel(labels); keys=animal.eventKeys;
    fprintf('%s: %d indexed stimulation events\n',id,n);
    if numel(keys)~=n, warning('%s: event keys do not match state labels; skipping.',id);continue;end
    group='Experimental'; if ismember(id,cfg.controlIDs), group='Control';end
    cbvClass=stage2_cbvClassFor(id,cfg);
    if ismember(id,cfg.noCortexIDs), cortexAllowed=false;else,cortexAllowed=true;end
    classByState=struct();
    for si=1:numel(states)
        st=states{si}; stateMask=strcmp(labels,st);
        W=stage2_signalMatrix(animal,'WhiskSpeed',n,numel(t));
        [wDelta,wOK]=stage2_trialChange(W,t,cfg.baseline,cfg.windows.WhiskSpeed,cfg.minimumFiniteFractionInWindow);
        eligible=stateMask & wOK;
        rankidx=find(eligible); class=repmat({'NoWhiskData'},n,1);
        class(stateMask)=repmat({'Unranked'},nnz(stateMask),1);
        % Stable rank: event index breaks ties; groups do not cross mice/states.
        [~,ord]=sortrows([wDelta(rankidx),rankidx],[1 2]);
        sorted=rankidx(ord); k=floor(numel(sorted)/3);
        if k>=cfg.minEventsPerTertile
            class(sorted(1:k))=repmat({'Low'},k,1);
            class(sorted(end-k+1:end))=repmat({'High'},k,1);
            class(sorted(k+1:end-k))=repmat({'Middle'},numel(sorted)-2*k,1);
        end
        for gi=1:numel(signals)
            sig=signals{gi}; X=stage2_signalMatrix(animal,sig,n,numel(t));
            status=stage2_signalStatus(sig,cbvClass,cortexAllowed);
            [d,good]=stage2_trialChange(X,t,cfg.baseline,cfg.windows.(sig),cfg.minimumFiniteFractionInWindow);
            for cl={'All','Low','High'}
                cname=cl{1}; mask=stateMask & good;
                if ~strcmp(cname,'All'),mask=mask & strcmp(class,cname);end
                v=d(mask); nn=numel(v);
                [mu,half,~,~]=stage2_ci95(v(:));
                if isempty(mu),mu=NaN;half=NaN;end
                rows(end+1,:)={id,group,st,sig,status,cname,nn,mu,half}; %#ok<AGROW>
            end
            low=d(strcmp(class,'Low') & good);high=d(strcmp(class,'High') & good);
            % Paired within-animal high minus low; ignore this mouse if either class too small.
            if numel(low)>=cfg.minEventsPerTertile && numel(high)>=cfg.minEventsPerTertile
                delta=mean(high,'omitnan')-mean(low,'omitnan');
            else,delta=NaN;end
            comp(end+1,:)={id,group,st,sig,status,numel(low),numel(high),delta}; %#ok<AGROW>
        end
        % Per-mouse within-state rank correlations on trial-matched events.
        pairs={'CaMKIIa','CBV';'Pupil','CaMKIIa';'Pupil','CBV'; ...
               'WhiskSpeed','CaMKIIa';'WhiskSpeed','CBV';'WhiskSpeed','Pupil'};
        for pi=1:size(pairs,1)
            xname=pairs{pi,1};yname=pairs{pi,2};
            x=stage2_signalMatrix(animal,xname,n,numel(t));y=stage2_signalMatrix(animal,yname,n,numel(t));
            [dx,okx]=stage2_trialChange(x,t,cfg.baseline,cfg.windows.(xname),cfg.minimumFiniteFractionInWindow);
            [dy,oky]=stage2_trialChange(y,t,cfg.baseline,cfg.windows.(yname),cfg.minimumFiniteFractionInWindow);
            for cl={'All','Low','High'}
                cname=cl{1};ok=stateMask & okx & oky;
                if ~strcmp(cname,'All'),ok=ok & strcmp(class,cname);end
                rho=NaN;p=NaN;nn=nnz(ok);
                if nn>=4 && std(dx(ok))>eps && std(dy(ok))>eps
                    [rho,p]=corr(dx(ok),dy(ok),'Type','Spearman','Rows','complete');
                end
                stat='Primary';
                if (strcmp(xname,'CBV') || strcmp(yname,'CBV')),stat=cbvClass;end
                if (~cortexAllowed && (strcmp(xname,'CaMKIIa') || strcmp(yname,'CaMKIIa'))),stat='Exclude';end
                spear(end+1,:)={id,group,st,xname,yname,cname,stat,nn,rho,p}; %#ok<AGROW>
            end
        end
        for cl={'Low','High'}
            avail(end+1,:)={id,st,cl{1},nnz(strcmp(class,cl{1})),numel(rankidx)}; %#ok<AGROW>
        end
        if k>=cfg.minEventsPerTertile
            classByState.(st)=class;
        end
    end
    if cfg.makeFigures && ~isempty(fieldnames(classByState))
        stage2_plotMouseComparisonCompact(id,t,animal,classByState,signals,cfg,figDir,cbvClass,cortexAllowed);
    end
end
Responses=stage2_typedRows(rows,{'Mouse','GenotypeGroup','State','Signal','TechnicalStatus','WhiskClass','NEvents','MeanDelta','CI95HalfWidth'},[7 8 9]);
Comparisons=stage2_typedRows(comp,{'Mouse','GenotypeGroup','State','Signal','TechnicalStatus','NLow','NHigh','HighMinusLow'},[6 7 8]);
Correlations=stage2_typedRows(spear,{'Mouse','GenotypeGroup','State','SignalX','SignalY','WhiskClass','TechnicalStatus','NMatched','SpearmanRho','SpearmanP'},[8 9 10]);
ClassCounts=stage2_typedRows(avail,{'Mouse','State','Class','NEvents','NWhiskEligible'},[4 5]);
% Cross-mouse stats: count each animal ONCE in each state and signal.
GroupStats=stage2_mouseStats(Responses,Comparisons,cfg);
writetable(Responses,fullfile(cfg.outputDir,'MouseState_SignalResponses.csv'));
writetable(Comparisons,fullfile(cfg.outputDir,'MouseState_HighLowWhisk_Comparisons.csv'));
writetable(Correlations,fullfile(cfg.outputDir,'MouseState_Spearman.csv'));
writetable(ClassCounts,fullfile(cfg.outputDir,'WhiskTertileCounts.csv'));
writetable(GroupStats,fullfile(cfg.outputDir,'MouseLevel_95CI_Stats.csv'));
if cfg.makeFigures
 stage2_plotAcrossMice(Responses,Comparisons,cfg,figDir,'Experimental');
 stage2_plotAcrossMice(Responses,Comparisons,cfg,figDir,'Control');
end
Summary=struct('Responses',Responses,'Comparisons',Comparisons,'Correlations',Correlations, ...
 'ClassCounts',ClassCounts,'GroupStats',GroupStats,'SourceAudit',srcAudit,'settings',cfg);
save(fullfile(cfg.outputDir,'LCOpto_Stage2_Results.mat'),'Summary','-v7.3');
fprintf('Stage 2 complete: %s\n',cfg.outputDir);
end

function [A,Audit]=stage2_collectAnimals(paths)
A=struct(); records={};
for i=1:numel(paths)
    file=char(paths{i});
    if ~isfile(file)
        warning('Missing input: %s',file);
        records(end+1,:)={file,'missing',0};continue; %#ok<AGROW>
    end
    x=load(file,'Results');
    if ~isfield(x,'Results') || ~isfield(x.Results,'animals')
        records(end+1,:)={file,'no_Results_animals',0};continue; %#ok<AGROW>
    end
    ids=fieldnames(x.Results.animals); accepted=0;
    for j=1:numel(ids)
        id=ids{j};v=x.Results.animals.(id);
        if ~isfield(v,'traces') || ~isfield(v,'eventKeys'),continue;end
        if isfield(A,id)
            error('Duplicate mouse %s in input files: do not silently concatenate overlapping events.',id);
        end
        A.(id)=v;accepted=accepted+1;
    end
    records(end+1,:)={file,'loaded',accepted}; %#ok<AGROW>
end
Audit=stage2_typedRows(records,{'File','LoadStatus','AnimalsLoaded'},3);
end
function C=stage2_cbvClassFor(id,cfg)
if ismember(id,cfg.cbvExcludeIDs),C='Exclude';
elseif ismember(id,cfg.cbvPrimaryIDs),C='Primary';
elseif ismember(id,cfg.cbvReviewIDs),C='Review';
else,C='Review';end
end
function status=stage2_signalStatus(signal,cbvClass,cortexAllowed)
if strcmp(signal,'CBV'),status=cbvClass;
elseif strcmp(signal,'CaMKIIa') && ~cortexAllowed,status='Exclude';
else,status='Primary';end
end
function X=stage2_signalMatrix(a,sig,n,nt)
X=nan(n,nt);
if ~isfield(a.traces,sig),return;end
v=double(a.traces.(sig));
if size(v,1)==n && size(v,2)==nt,X=v;
elseif size(v,2)==n && size(v,1)==nt,X=v';
else,warning('Invalid %s size: [%d %d], expected [%d %d]',sig,size(v,1),size(v,2),n,nt);end
end
function [d,good]=stage2_trialChange(X,t,base,win,frac)
b=t>=base(1) & t<base(2);w=t>=win(1) & t<=win(2);
n=size(X,1);d=nan(n,1);good=false(n,1);
if ~any(b)||~any(w),return;end
okB=sum(isfinite(X(:,b)),2)>=ceil(frac*nnz(b));
okW=sum(isfinite(X(:,w)),2)>=ceil(frac*nnz(w));
good=okB&okW;
pre=mean(X(:,b),2,'omitnan');post=mean(X(:,w),2,'omitnan');
d(good)=post(good)-pre(good);
end
function [mu,h,lo,hi]=stage2_ci95(X)
if isempty(X),mu=[];h=[];lo=[];hi=[];return;end
n=sum(~isnan(X),1);mu=mean(X,1,'omitnan');SD=std(X,0,1,'omitnan');
SEM=SD./sqrt(max(n,1));tcrit=tinv(0.975,max(n-1,1));tcrit(n<2)=NaN;
h=tcrit.*SEM;lo=mu-h;hi=mu+h;
end
function G=stage2_mouseStats(R,C,cfg)
out={};
% Known controls are never pooled with animals of unconfirmed ChR2 status.
% These are per-group descriptive mouse-level summaries, not genotype tests.
for s=1:numel(cfg.states)
 for j=1:numel(cfg.signals)
  st=cfg.states{s};sig=cfg.signals{j};
  for g={'Control','Experimental'}
   grp=g{1};
   r=strcmp(R.State,st)&strcmp(R.Signal,sig)&strcmp(R.GenotypeGroup,grp) ...
    &strcmp(R.WhiskClass,'All')&strcmp(R.TechnicalStatus,'Primary') ...
    &R.NEvents>=cfg.minEventsPerMouseState;
   x=R.MeanDelta(r);x=x(isfinite(x));
   [mu,half]=stage2_ci95(x(:));if isempty(mu),mu=NaN;half=NaN;end
   pp=NaN;if numel(x)>=3&&std(x)>eps,[~,pp]=ttest(x,0);end
   out(end+1,:)={st,sig,grp,'AllResponse',numel(x),mu,half,pp}; %#ok<AGROW>
   c=strcmp(C.State,st)&strcmp(C.Signal,sig)&strcmp(C.GenotypeGroup,grp) ...
    &strcmp(C.TechnicalStatus,'Primary') ...
    &C.NLow>=cfg.minEventsPerTertile&C.NHigh>=cfg.minEventsPerTertile;
   x=C.HighMinusLow(c);x=x(isfinite(x));
   [mu,half]=stage2_ci95(x(:));if isempty(mu),mu=NaN;half=NaN;end
   pp=NaN;if numel(x)>=3&&std(x)>eps,[~,pp]=ttest(x,0);end
   out(end+1,:)={st,sig,grp,'HighMinusLow',numel(x),mu,half,pp}; %#ok<AGROW>
  end
 end
end
G=stage2_typedRows(out,{'State','Signal','GenotypeGroup','Contrast','NMice','Mean','CI95HalfWidth','MouseLevelP'},[5 6 7 8]);
end
function T=stage2_typedRows(rows,names,numericCols)
% Build MATLAB tables with actual numeric columns (not cell arrays).
if isempty(rows),T=table();return;end
vars=cell(1,numel(names));
for c=1:numel(names)
 if ismember(c,numericCols)
  vars{c}=cell2mat(rows(:,c));
 else
  vars{c}=string(rows(:,c));
 end
end
T=table(vars{:},'VariableNames',names);
end
function stage2_plotMouseComparisonCompact(id,t,a,classes,signals,cfg,figDir,cbvClass,cortexAllowed)
% ONE Letter page per mouse: rows=signals, columns=Awake/NREM.
% Square plot boxes; event-level t confidence intervals; NO pooled trials
% across states, and no change to data/QC/statistical calculations.
f=figure('Visible','off','Color','w','Units','inches','Position',[0 0 8.5 11]);
tl=tiledlayout(f,numel(signals),numel(cfg.states), ...
    'TileSpacing','compact','Padding','compact');
cols={[.53 .30 .62],[.12 .12 .12]};
for j=1:numel(signals)
 for s=1:numel(cfg.states)
  ax=nexttile(tl,(j-1)*numel(cfg.states)+s);hold(ax,'on');
  sig=signals{j};st=cfg.states{s};
  title(ax,st,'FontSize',8,'FontWeight','normal');
  if isfield(classes,st)
   class=classes.(st);X=stage2_signalMatrix(a,sig,numel(class),numel(t));
   if (strcmp(sig,'CBV') && strcmp(cbvClass,'Exclude')) || ...
      (strcmp(sig,'CaMKIIa') && ~cortexAllowed)
       text(ax,.5,.5,'Excluded: technical QC','Units','normalized', ...
         'HorizontalAlignment','center','FontSize',7);
   else
    for k=1:2
     if k==1, mask=strcmp(class,'Low');groupName='Low';
     else,mask=strcmp(class,'High');groupName='High';end
     [mu,~,lo,hi]=stage2_ci95(X(mask,:));if isempty(mu),continue;end
     ok=isfinite(lo)&isfinite(hi)&t>=-5&t<=15;
     if nnz(ok)>2
      fill(ax,[t(ok),fliplr(t(ok))],[lo(ok),fliplr(hi(ok))],cols{k}, ...
         'FaceAlpha',.13,'EdgeColor','none','HandleVisibility','off');
     end
     plot(ax,t,mu,'-','Color',cols{k},'LineWidth',1.15, ...
       'DisplayName',sprintf('%s whisk (n=%d)',groupName,nnz(mask)));
    end
   end
  else
   text(ax,.5,.5,'Insufficient matched whisk events','Units','normalized', ...
      'HorizontalAlignment','center','FontSize',7);
  end
  xlim(ax,[-5 15]);
  yl=ylim(ax);
  if all(isfinite(yl)) && yl(2)>yl(1)
   h=patch(ax,[0 5 5 0],[yl(1) yl(1) yl(2) yl(2)],[.7 .7 .7], ...
      'FaceAlpha',.15,'EdgeColor','none','HandleVisibility','off');
   try,uistack(h,'bottom');catch,end
   ylim(ax,yl);
  end
  axis(ax,'square');box(ax,'off');set(ax,'FontSize',7);
  if s==1,ylabel(ax,sig,'Interpreter','none','FontSize',8);end
  if j==numel(signals),xlabel(ax,'Time from LED (s)','FontSize',8);end
  if j==1 && s==1
   hlines=findobj(ax,'Type','line');
   if ~isempty(hlines),legend(ax,'Location','best','Box','off','FontSize',7);end
  end
 end
end
sgtitle(tl,sprintf('%s | matched low/high whisking | CBV: %s | CaMKIIa valid: %d', ...
 id,cbvClass,cortexAllowed),'Interpreter','none','FontSize',11);
stage2_letterExport(f,fullfile(figDir,sprintf('%s_AwakeNREM_HighLowWhisk_Compact',id)));
end
function stage2_letterExport(f,name)
set(f,'PaperUnits','inches','PaperSize',[8.5 11], ...
 'PaperPositionMode','manual','PaperPosition',[0 0 8.5 11], ...
 'PaperOrientation','portrait');
print(f,[name '.pdf'],'-dpdf','-painters');
print(f,[name '.png'],'-dpng','-r300');
savefig(f,[name '.fig']);close(f);
end
function stage2_plotAcrossMice(R,C,cfg,figDir,grp)
% one panel per signal, mouse-level mean CI; both groups shown for audit.
f=figure('Visible','off','Color','w','Units','inches','Position',[0 0 8.5 11]);
tl=tiledlayout(f,numel(cfg.signals),numel(cfg.states),'TileSpacing','compact','Padding','compact');
for j=1:numel(cfg.signals)
 for s=1:2
  ax=nexttile;hold(ax,'on');sig=cfg.signals{j};st=cfg.states{s};
  for k=1:2
   if k==1,cat='Low';else,cat='High';end
   ok=strcmp(R.Signal,sig)&strcmp(R.State,st)&strcmp(R.GenotypeGroup,grp)&strcmp(R.WhiskClass,cat) ...
       &strcmp(R.TechnicalStatus,'Primary')&R.NEvents>=cfg.minEventsPerTertile;
   v=R.MeanDelta(ok);v=v(isfinite(v));
   if isempty(v),continue;end
   scatter(ax,repmat(k,numel(v),1),v,16,[.5 .5 .5],'filled');
   [mu,half]=stage2_ci95(v(:));if isfinite(half),errorbar(ax,k,mu,half,'k-','LineWidth',1.5,'CapSize',5);
   else,plot(ax,k,mu,'ko','MarkerFaceColor','k');end
  end
  xlim(ax,[.5 2.5]);xticks(ax,[1 2]);xticklabels(ax,{'Low whisk','High whisk'});
  title(ax,[st ' | ' sig],'Interpreter','none','FontSize',8);
  axis(ax,'square');box(ax,'off');set(ax,'FontSize',7);
  if s==1,ylabel(ax,'Response change','FontSize',8);end
 end
end
sgtitle(tl,sprintf('LC optostimulation | %s | mouse means and 95%% CI',grp),'FontSize',11);
name=fullfile(figDir,['Stage2_HighLowWhisk_MouseStatistics_' grp '_Compact']);
stage2_letterExport(f,name);
end


function Results = pupil_Analyze_LCOpto_PupilControl(cfg)
% Pupil positive-control analysis, MATLAB R2021b+. Mouse is the replicate.
% Trial-level traces are descriptive; no inference treats trials as independent mice.
if ~isfolder(cfg.outputDir),mkdir(cfg.outputDir);end
[A,source] = pupil_loadStage1(cfg.inputMAT);
if isempty(fieldnames(A)),error('No Stage 1 animals found: check cfg.inputMAT and saved trial matrices.');end
ids=fieldnames(A);
expected=[cfg.controlIDs cfg.experimentalIDs];
unknown=setdiff(ids,expected);
if ~isempty(unknown),error('Unexpected mouse IDs: %s. Update cohort list explicitly.',strjoin(unknown,', '));end
% One row per eligible stimulation event; no exclusions based on pupil response.
eventRows={}; traceRows={}; qcRows={};
for i=1:numel(ids)
 id=ids{i};a=A.(id);
 if ismember(id,cfg.controlIDs),group='Control';else,group='Experimental';end
 if ~isfield(a,'time')||~isfield(a,'state')||~isfield(a,'traces')||~isfield(a,'eventKeys')
  warning('%s missing time/state/traces/eventKeys',id);continue;end
 t=double(a.time(:)');state=cellstr(string(a.state(:)));n=numel(state);nt=numel(t);
 if numel(a.eventKeys)~=n,error('%s eventKeys/state mismatch',id);end
 P=pupil_readSignal(a,'Pupil',n,nt);W=pupil_readSignal(a,'WhiskOccupancy',n,nt);S=pupil_readSignal(a,'WhiskSpeed',n,nt);
 base=t>=cfg.baseline(1)&t<cfg.baseline(2);
 resp=t>=cfg.pupilWindow(1)&t<=cfg.pupilWindow(2);
 if ~any(base)||~any(resp),error('%s time axis does not cover configured windows',id);end
 goodB=sum(isfinite(P(:,base)),2)>=ceil(cfg.minFiniteFraction*nnz(base));
 goodR=sum(isfinite(P(:,resp)),2)>=ceil(cfg.minFiniteFraction*nnz(resp));
 pupilGood=goodB&goodR;
 pBase=mean(P(:,base),2,'omitnan');pResp=mean(P(:,resp),2,'omitnan');
 pDelta=pResp-pBase;
 wGood=sum(isfinite(W(:,base)),2)>=ceil(cfg.minWhiskFraction*nnz(base));
 wOcc=mean(W(:,base),2,'omitnan');wSpeed=mean(S(:,base),2,'omitnan');
 for k=1:n
  st=state{k};
  if strcmpi(st,'Awake')
   if ~wGood(k),bclass='Awake_WhiskUnavailable';
   elseif wOcc(k)<=cfg.quietOccupancyMax,bclass='QuietAwake';
   elseif wOcc(k)>=cfg.activeOccupancyMin,bclass='ActiveAwake';
   else,bclass='Awake_Intermediate';end
  elseif strcmpi(st,'NREM'),bclass='NREM';
  elseif strcmpi(st,'REM'),bclass='REM';
  else,bclass='OtherState';end
  key=string(sprintf('%s|%.6f',char(string(a.eventKeys(k).fileID)),double(a.eventKeys(k).onset))); % explicit file ID and onset
  eventRows(end+1,:)={id,group,string(st),string(bclass),key, ...
   double(pupilGood(k)),double(goodB(k)),double(goodR(k)), ...
   pBase(k),pResp(k),pDelta(k),wOcc(k),wSpeed(k),double(wGood(k))}; %#ok<AGROW>
 end
 % Mouse-wise pupil trace (baseline-subtracted) for each classification.
 categories={'Awake','QuietAwake','ActiveAwake','NREM','REM'};
 for j=1:numel(categories)
  cat=categories{j};
  if strcmp(cat,'Awake'),mask=strcmp(state,'Awake')&pupilGood;
  else
   cls=string(eventRows(end-n+1:end,4));mask=strcmp(cellstr(cls),cat)&pupilGood;
  end
  [mu,lower,upper]=pupil_traceCI(P(mask,:)-pBase(mask),nt);
  for q=1:nt
   traceRows(end+1,:)={id,group,cat,t(q),nnz(mask),mu(q),lower(q),upper(q)}; %#ok<AGROW>
  end
 end
 qcRows(end+1,:)={id,group,n,nnz(pupilGood),nnz(strcmp(state,'Awake')), ...
   nnz(strcmp(state,'NREM')),nnz(strcmp(state,'REM'))}; %#ok<AGROW>
end
Events=pupil_makeTable(eventRows,{'Mouse','Group','State','Behavior','EventKey', ...
 'PupilValid','BaselineValid','ResponseValid','BaselinePupil','ResponsePupil', ...
 'PupilDelta','BaselineWhiskOccupancy','BaselineWhiskSpeed','WhiskValid'}, ...
 [6 7 8 9 10 11 12 13 14]);
Traces=pupil_makeTable(traceRows,{'Mouse','Group','Behavior','Time','NEvents','Mean','CI95Lower','CI95Upper'},[4 5 6 7 8]);
QC=pupil_makeTable(qcRows,{'Mouse','Group','NAll','NPupilValid','NAwakeEvents','NNREMEvents','NREvents'},[3 4 5 6 7]);
% NB no inference from event-level CIs; mouse means feed group testing.
mouseRows={};categories={'Awake','QuietAwake','ActiveAwake','NREM','REM'};
for i=1:numel(ids)
 id=ids{i};r=strcmp(Events.Mouse,id)&Events.PupilValid==1;
 grp=char(Events.Group(find(strcmp(Events.Mouse,id),1,'first')));
 for j=1:numel(categories)
  cat=categories{j};
  if strcmp(cat,'Awake'),mask=r&strcmp(Events.State,'Awake');
  else,mask=r&strcmp(Events.Behavior,cat);end
  x=Events.PupilDelta(mask);n=numel(x);m=NaN;h=NaN;
  if n>0,m=mean(x);h=pupil_halfCI(x);end
  mouseRows(end+1,:)={id,grp,cat,n,m,h}; %#ok<AGROW>
 end
end
Mice=pupil_makeTable(mouseRows,{'Mouse','Group','Behavior','NEvents','MeanPupilDelta','EventCI95HalfWidth'},[4 5 6]);
groups={'Experimental','Control'};statRows={};
for j=1:numel(categories)
 cat=categories{j};
 for g=1:2
  grp=groups{g};sel=strcmp(Mice.Behavior,cat)&strcmp(Mice.Group,grp)&Mice.NEvents>=cfg.minEvents;
  x=Mice.MeanPupilDelta(sel);x=x(isfinite(x));
  p=NaN;if numel(x)>=3&&std(x)>eps,[~,p]=ttest(x,0);end
  statRows(end+1,:)={cat,grp,'WithinGroup_vsZero',numel(x),pupil_meanOrNan(x),pupil_halfCI(x),p}; %#ok<AGROW>
 end
 x=Mice.MeanPupilDelta(strcmp(Mice.Behavior,cat)&strcmp(Mice.Group,'Experimental')&Mice.NEvents>=cfg.minEvents);
 y=Mice.MeanPupilDelta(strcmp(Mice.Behavior,cat)&strcmp(Mice.Group,'Control')&Mice.NEvents>=cfg.minEvents);
 x=x(isfinite(x));y=y(isfinite(y));
 p=NaN;if numel(x)>=2&&numel(y)>=2&&std([x;y])>eps,[~,p]=ttest2(x,y,'Vartype','unequal');end
 statRows(end+1,:)={cat,'Experimental-Control','BetweenGroup_Welch',numel(x)+numel(y),pupil_meanOrNan(x)-pupil_meanOrNan(y),NaN,p}; %#ok<AGROW>
end
% Paired comparisons between behavioral states, within each mouse.
pairedRows={};contrasts={'Awake','NREM';'QuietAwake','ActiveAwake';'QuietAwake','NREM';'ActiveAwake','NREM'};
for g=1:numel(groups)
 grp=groups{g};for j=1:size(contrasts,1)
 a=contrasts{j,1};b=contrasts{j,2};
 aa=Mice(strcmp(Mice.Group,grp)&strcmp(Mice.Behavior,a),:);
 bb=Mice(strcmp(Mice.Group,grp)&strcmp(Mice.Behavior,b),:);
 [common,ia,ib]=intersect(aa.Mouse,bb.Mouse,'stable');
 ok=aa.NEvents(ia)>=cfg.minEvents&bb.NEvents(ib)>=cfg.minEvents;
 d=bb.MeanPupilDelta(ib(ok))-aa.MeanPupilDelta(ia(ok));d=d(isfinite(d));
 p=NaN;if numel(d)>=3&&std(d)>eps,[~,p]=ttest(d,0);end
 pairedRows(end+1,:)={grp,[b '_minus_' a],numel(d),pupil_meanOrNan(d),pupil_halfCI(d),p}; %#ok<AGROW>
 end
end
Stats=pupil_makeTable(statRows,{'Behavior','Group','Contrast','NMiceTotal','Effect','CI95HalfWidth','PValue'},[4 5 6 7]);
Paired=pupil_makeTable(pairedRows,{'Group','Contrast','NMice','MeanPairedDifference','CI95HalfWidth','PValue'},[3 4 5 6]);
writetable(source,fullfile(cfg.outputDir,'SourceAudit.csv'));
writetable(QC,fullfile(cfg.outputDir,'Pupil_SourceQC.csv'));
writetable(Events,fullfile(cfg.outputDir,'Pupil_EventAudit.csv'));
writetable(Mice,fullfile(cfg.outputDir,'Pupil_MouseResponses.csv'));
writetable(Stats,fullfile(cfg.outputDir,'Pupil_GroupStatistics.csv'));
writetable(Paired,fullfile(cfg.outputDir,'Pupil_PairedStateStatistics.csv'));
writetable(Traces,fullfile(cfg.outputDir,'Pupil_MouseTraces.csv'));
if cfg.makeFigures
 pupil_plotPupilTraces(Traces,cfg);
 pupil_plotMouseScatter(Mice,cfg);
end
Results=struct('Events',Events,'Mice',Mice,'Stats',Stats,'Paired',Paired, ...
 'QC',QC,'Traces',Traces,'SourceAudit',source,'settings',cfg);
save(fullfile(cfg.outputDir,'Pupil_PositiveControl_Results.mat'),'Results','-v7.3');
fprintf('Pupil analysis complete: %s\n',cfg.outputDir);
end

function [A,T]=pupil_loadStage1(paths)
A=struct();rows={};
for i=1:numel(paths)
 f=char(paths{i});
 if ~isfile(f),rows(end+1,:)={f,'Missing',0};continue;end %#ok<AGROW>
 v=load(f,'Results');
 if ~isfield(v,'Results')||~isfield(v.Results,'animals'),rows(end+1,:)={f,'Invalid',0};continue;end %#ok<AGROW>
 ids=fieldnames(v.Results.animals);added=0;
 for j=1:numel(ids)
  id=ids{j};if isfield(A,id),error('Duplicate mouse %s across Stage 1 inputs',id);end
  a=v.Results.animals.(id);if ~isfield(a,'traces'),continue;end
  A.(id)=a;added=added+1;
 end
 rows(end+1,:)={f,'Loaded',added}; %#ok<AGROW>
end
T=pupil_makeTable(rows,{'File','LoadStatus','AnimalsLoaded'},3);
end
function X=pupil_readSignal(a,name,n,nt)
X=nan(n,nt);
if ~isfield(a.traces,name),return;end
v=double(a.traces.(name));
if isequal(size(v),[n nt]),X=v;
elseif isequal(size(v),[nt n]),X=v';
else,warning('Wrong %s dimensions [%d,%d] vs [%d,%d]',name,size(v,1),size(v,2),n,nt);end
end
function T=pupil_makeTable(rows,names,numeric)
if isempty(rows),T=table();return;end
v=cell(1,numel(names));
for j=1:numel(names)
 if ismember(j,numeric),v{j}=cell2mat(rows(:,j));
 else,v{j}=string(rows(:,j));end
end
T=table(v{:},'VariableNames',names);
end
function x=pupil_meanOrNan(v)
if isempty(v),x=NaN;else,x=mean(v,'omitnan');end
end
function h=pupil_halfCI(v)
v=v(isfinite(v));n=numel(v);h=NaN;
if n>=2,h=tinv(.975,n-1)*std(v)/sqrt(n);end
end
function [mu,lo,hi]=pupil_traceCI(X,nt)
mu=nan(1,nt);lo=mu;hi=mu;
if isempty(X),return;end
n=sum(isfinite(X),1);mu=mean(X,1,'omitnan');sd=std(X,0,1,'omitnan');
h=tinv(.975,max(n-1,1)).*sd./sqrt(max(n,1));h(n<2)=NaN;
lo=mu-h;hi=mu+h;
end
function pupil_plotPupilTraces(T,cfg)
% Unweighted averages of per-mouse traces: no pseudoreplication.
categories={'Awake','QuietAwake','ActiveAwake','NREM'};groups={'Experimental','Control'};
f=figure('Visible','off','Color','w','Position',[100 100 1080 840]);
tl=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
for j=1:4
 ax=nexttile(tl);hold(ax,'on');
 for g=1:2
  r=strcmp(T.Behavior,categories{j})&strcmp(T.Group,groups{g})&T.NEvents>=cfg.minEvents;
  tt=unique(T.Time(r));if isempty(tt),continue;end
  m=unique(T.Mouse(r));X=nan(numel(m),numel(tt));
  for k=1:numel(m)
   z=T(strcmp(T.Mouse,m(k))&strcmp(T.Behavior,categories{j})&T.NEvents>=cfg.minEvents,:);
   [~,ix]=ismember(z.Time,tt);X(k,ix)=z.Mean;
  end
  [mu,lo,hi]=pupil_traceCI(X,numel(tt));
  color=[.13 .36 .65];if g==2,color=[.45 .45 .45];end
  good=isfinite(lo)&isfinite(hi);
  if nnz(good)>2,fill(ax,[tt(good);flipud(tt(good))],[lo(good)';flipud(hi(good)')],color, ...
      'FaceAlpha',.16,'EdgeColor','none','HandleVisibility','off');end
  plot(ax,tt,mu,'Color',color,'LineWidth',1.6,'DisplayName',sprintf('%s (n=%d mice)',groups{g},size(X,1)));
 end
 xline(ax,0,'k:','HandleVisibility','off');yline(ax,0,'k:','HandleVisibility','off');
 title(ax,categories{j},'Interpreter','none');xlabel(ax,'Time from LED (s)');
 ylabel(ax,'Pupil change from baseline');axis(ax,'square');box(ax,'off');
 if j==1,legend(ax,'Location','best','Box','off');end
end
sgtitle(tl,'LC stimulation: pupil response, equal mouse weighting');
exportgraphics(f,fullfile(cfg.outputDir,'Pupil_MouseWeightedTraces.pdf'),'ContentType','vector');
savefig(f,fullfile(cfg.outputDir,'Pupil_MouseWeightedTraces.fig'));close(f);
end
function pupil_plotMouseScatter(M,cfg)
cat={'Awake','QuietAwake','ActiveAwake','NREM'};groups={'Experimental','Control'};
f=figure('Visible','off','Color','w','Position',[100 100 1080 840]);tl=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
for j=1:4
 ax=nexttile(tl);hold(ax,'on');
 for k=1:2
  ix=strcmp(M.Behavior,cat{j})&strcmp(M.Group,groups{k})&M.NEvents>=cfg.minEvents;
  v=M.MeanPupilDelta(ix);n=numel(v);c=[.13 .36 .65];if k==2,c=[.45 .45 .45];end
  if n==0,continue;end
  scatter(ax,k+linspace(-.09,.09,n)',v,32,c,'filled');
  h=pupil_halfCI(v);if isfinite(h),errorbar(ax,k,mean(v),h,'k','LineWidth',1.5);
  else,plot(ax,k,mean(v),'kd','MarkerFaceColor','k');end
 end
 xlim(ax,[.5 2.5]);xticks(ax,1:2);xticklabels(ax,groups);
 title(ax,cat{j},'Interpreter','none');ylabel(ax,'Mean pupil change (mouse)');
 yline(ax,0,'k:');axis(ax,'square');box(ax,'off');
end
sgtitle(tl,'Each point is one mouse; bars show group mean and mouse-level 95% CI');
exportgraphics(f,fullfile(cfg.outputDir,'Pupil_MouseLevelSummary.pdf'),'ContentType','vector');
savefig(f,fullfile(cfg.outputDir,'Pupil_MouseLevelSummary.fig'));close(f);
end


function Out=lc_cortexAnalysis(cfg)
% Read-only follow-up: CaMKIIa and QC-stratified CBV. Mice are replicates.
% Responses are relative to pre-LED [-3,0). No biological-response-based QC.
if ~isfolder(cfg.outputDir),mkdir(cfg.outputDir);end
S=load(cfg.inputMAT,'Results');A=S.Results.animals;
ids=[cfg.experimentalIDs cfg.controlIDs];
if ~isempty(setxor(fieldnames(A),ids)),error('Consolidated animal IDs differ from the 15 specified mice.');end
states={'Awake','QuietAwake','ActiveAwake','NREM'};
signals={'CaMKIIa','CBV'};
windows=[0 5;5 10;0 10];wlabels={'Stim0to5','Post5to10','Full0to10'};
Events=table();Mouse=table();Audit=table();Trace=table();
for ii=1:numel(ids)
 id=ids{ii};a=A.(id);n=numel(a.eventKeys);t=double(a.time(:)');nt=numel(t);
 if numel(a.state)~=n,error('%s state and event identifiers do not match',id);end
 label=string(a.state(:));
 if ismember(id,cfg.controlIDs),grp="Control";else,grp="Experimental";end
 if ismember(id,cfg.noCortexIDs),cortex="Excluded_Autofluorescence";else,cortex="Primary";end
 if ismember(id,cfg.cbvPrimaryIDs),cbv="Primary";
 elseif ismember(id,cfg.cbvReviewIDs),cbv="Review";
 elseif ismember(id,cfg.cbvExcludeIDs),cbv="Exclude";
 else,error('Unclassified CBV status for %s',id);end
 W=lc_cortexRead(a,'WhiskOccupancy',n,nt);
 b=t>=cfg.baseline(1)&t<cfg.baseline(2);
 if nnz(b)<3,error('%s lacks enough pre-stimulation samples',id);end
 wvalid=sum(isfinite(W(:,b)),2)>=ceil(cfg.minFiniteFraction*nnz(b));
 wocc=mean(W(:,b),2,'omitnan');
 behavior=strings(n,1);
 for k=1:n
  if label(k)=="Awake"
   if ~wvalid(k),behavior(k)="AwakeWhiskUnavailable";
   elseif wocc(k)<=cfg.quietOccupancyMax,behavior(k)="QuietAwake";
   elseif wocc(k)>=cfg.activeOccupancyMin,behavior(k)="ActiveAwake";
   else,behavior(k)="AwakeIntermediate";end
  else,behavior(k)=label(k);end
 end
 for si=1:numel(signals)
  signal=signals{si};X=lc_cortexRead(a,signal,n,nt);
  if strcmp(signal,'CaMKIIa'),status=cortex;else,status=cbv;end
  % Only signal quality/identity determines exclusion. Review remains listed.
  included=(status=="Primary");
  baseMean=mean(X(:,b),2,'omitnan');
  centered=X-baseMean;
  goodBase=sum(isfinite(X(:,b)),2)>=ceil(cfg.minFiniteFraction*nnz(b));
  % Require full main 0-10 analysis window to be sufficiently finite.
  full=t>=0&t<=10;
  goodFull=sum(isfinite(X(:,full)),2)>=ceil(cfg.minFiniteFraction*nnz(full));
  finiteGood=goodBase&goodFull;
  finiteGood(isnan(baseMean))=false;
  good=finiteGood;
  sessionIncluded=true(n,1);sessionDecision=repmat("Retain",n,1);
  if isfield(cfg,'sessionPolicy') && strcmp(signal,'CBV')
   [sessionIncluded,sessionDecision]=lc_finalCBVMask(id,a.eventKeys,cfg.sessionPolicy);
   good=good&sessionIncluded;
  end
  Audit=[Audit;table(string(id),grp,string(signal),status,n,nnz(good),nnz(label=="Awake"&good),nnz(label=="NREM"&good),included, ...
   'VariableNames',{'Mouse','Group','Signal','TechnicalStatus','NIndexed','NValid','NValidAwake','NValidNREM','PrimaryEligible'})]; %#ok<AGROW>
  driftSlopes=nan(n,1);driftStim=nan(n,1);
  for k=1:n
   key=sprintf('%s|%.6f',char(string(a.eventKeys(k).fileID)),double(a.eventKeys(k).onset));
   if good(k)
    xb=t(b);yb=X(k,b);ok=isfinite(yb);
    if nnz(ok)>=3
     xm=mean(xb(ok));ym=mean(yb(ok));
     denom=sum((xb(ok)-xm).^2);
     if denom>0
      driftSlopes(k)=sum((xb(ok)-xm).*(yb(ok)-ym))/denom;
      ib=t>=0&t<=5;
      z=centered(k,ib)-driftSlopes(k)*(t(ib)-xm);
      driftStim(k)=mean(z,'omitnan');
     end
    end
   end
   vals=nan(1,3);
   for wi=1:3
    mask=t>=windows(wi,1)&t<=windows(wi,2);
    if good(k)&&sum(isfinite(X(k,mask)))>=ceil(cfg.minFiniteFraction*nnz(mask))
     vals(wi)=mean(centered(k,mask),'omitnan');
    end
   end
   Events=[Events;table(string(id),grp,string(signal),status,string(key),label(k),behavior(k),wocc(k),finiteGood(k),sessionIncluded(k),sessionDecision(k),good(k),vals(1),vals(2),vals(3),driftSlopes(k),driftStim(k), ...
    'VariableNames',{'Mouse','Group','Signal','TechnicalStatus','EventKey','State','Behavior','PrestimWhiskOccupancy','FiniteSignalValid','SessionIncluded','SessionDecision','SignalValid','Stim0to5','Post5to10','Full0to10','PrestimLinearSlopePerSecond','DriftAdjustedStim0to5'})]; %#ok<AGROW>
  end
  for st=1:numel(states)
   cat=states{st};if strcmp(cat,'Awake'),sel=label=="Awake";else,sel=behavior==string(cat);end
   sel=sel&good;nm=nnz(sel);
   % Mouse mean time course, then peak/min of this mean (not noisy trial extrema).
   m=nan(1,nt);
   if nm>0,m=mean(centered(sel,:),1,'omitnan');end
   minVal=NaN;minLatency=NaN;maxVal=NaN;maxLatency=NaN;
   window=t>=0&t<=10;idx=find(window&isfinite(m));
   if ~isempty(idx)
    [minVal,j]=min(m(idx));minLatency=t(idx(j));
    [maxVal,j]=max(m(idx));maxLatency=t(idx(j));
   end
   v=nan(1,3);
   for wi=1:3
    mask=t>=windows(wi,1)&t<=windows(wi,2);
    if nm>0,v(wi)=mean(mean(centered(sel,mask),2,'omitnan'),'omitnan');end
   end
   Mouse=[Mouse;table(string(id),grp,string(signal),status,string(cat),nm,v(1),v(2),v(3),minVal,minLatency,maxVal,maxLatency,mean(driftStim(sel),'omitnan'), ...
    'VariableNames',{'Mouse','Group','Signal','TechnicalStatus','Behavior','NEvents','Stim0to5','Post5to10','Full0to10','MeanTraceMinimum','MinimumLatencySec','MeanTraceMaximum','MaximumLatencySec','DriftAdjustedStim0to5'})]; %#ok<AGROW>
   if nm>=cfg.minEvents
    ok=isfinite(t)&isfinite(m);
    interp=nan(size(cfg.plotTime));
    if nnz(ok)>=2,interp=interp1(t(ok),m(ok),cfg.plotTime,'linear',NaN);end
    for j=1:numel(cfg.plotTime)
     Trace=[Trace;table(string(id),grp,string(signal),status,string(cat),cfg.plotTime(j),nm,interp(j), ...
      'VariableNames',{'Mouse','Group','Signal','TechnicalStatus','Behavior','Time','NEvents','MeanResponse'})]; %#ok<AGROW>
    end
   end
  end
 end
end
Stats=table();comparisons={'Stim0to5','Post5to10','Full0to10','MeanTraceMinimum','DriftAdjustedStim0to5'};
for si=1:numel(signals)
 for st=1:numel(states)
  for wi=1:numel(comparisons)
   metric=comparisons{wi};sel=Mouse.Signal==string(signals{si})&Mouse.Behavior==string(states{st}) ...
    &Mouse.TechnicalStatus=="Primary"&Mouse.NEvents>=cfg.minEvents;
   x=Mouse.(metric)(sel&Mouse.Group=="Experimental");x=x(isfinite(x));
   y=Mouse.(metric)(sel&Mouse.Group=="Control");y=y(isfinite(y));
   mx=lc_cortexMean(x);my=lc_cortexMean(y);
   px=NaN;py=NaN;pb=NaN;
   if numel(x)>=3&&std(x)>eps,[~,px]=ttest(x,0);end
   if numel(y)>=3&&std(y)>eps,[~,py]=ttest(y,0);end
   if numel(x)>=2&&numel(y)>=2&&(std(x)>eps||std(y)>eps)
    [~,pb]=ttest2(x,y,'Vartype','unequal');
   end
   Stats=[Stats;table(string(signals{si}),string(states{st}),string(metric),numel(x),numel(y), ...
    mx,lc_cortexHalfCI(x),px,my,lc_cortexHalfCI(y),py,mx-my,pb, ...
    'VariableNames',{'Signal','Behavior','Metric','NExperimental','NControl','ExperimentalMean','ExperimentalCI95Half','ExperimentalVsZeroP','ControlMean','ControlCI95Half','ControlVsZeroP','ExperimentalMinusControl','WelchP'})]; %#ok<AGROW>
  end
 end
end
if isfield(cfg,'mCherryIDs')
 Events.mCherryMarker=ismember(Events.Mouse,string(cfg.mCherryIDs));
 Mouse.mCherryMarker=ismember(Mouse.Mouse,string(cfg.mCherryIDs));
 Audit.mCherryMarker=ismember(Audit.Mouse,string(cfg.mCherryIDs));
end
writetable(Audit,fullfile(cfg.outputDir,'Cortex_TechnicalAudit.csv'));
writetable(Events,fullfile(cfg.outputDir,'Cortex_EventAudit.csv'));
writetable(Mouse,fullfile(cfg.outputDir,'Cortex_MouseResponses.csv'));
writetable(Trace,fullfile(cfg.outputDir,'Cortex_MouseTraces.csv'));
writetable(Stats,fullfile(cfg.outputDir,'Cortex_GroupStatistics.csv'));
lc_cortexPlotTraces(Trace,signals,states,cfg);
lc_cortexPlotMice(Mouse,signals,states,cfg);
% Descriptive diagnostic: Review-class CBV measurements NOT used in primary inferential stats.
lc_cortexPlotCBVReview(Trace,Mouse,states,cfg);
Out=struct('Audit',Audit,'Mouse',Mouse,'Stats',Stats,'inputMAT',cfg.inputMAT,'config',cfg);
save(fullfile(cfg.outputDir,'Cortex_Results.mat'),'Out','-v7.3');
fprintf('Cortex analysis complete: %s\n',cfg.outputDir);
end

function X=lc_cortexRead(a,name,n,nt)
X=nan(n,nt);
if ~isfield(a.traces,name),return;end
v=double(a.traces.(name));
if isequal(size(v),[n nt]),X=v;
elseif isequal(size(v),[nt n]),X=v';
else,warning('%s wrong dimensions for %s',name,inputname(1));end
end
function m=lc_cortexMean(x)
if isempty(x),m=NaN;else,m=mean(x,'omitnan');end
end
function h=lc_cortexHalfCI(x)
x=x(isfinite(x));h=NaN;
if numel(x)>=2,h=tinv(.975,numel(x)-1)*std(x)/sqrt(numel(x));end
end
function lc_cortexPlotTraces(T,signals,states,cfg)
cols={[.14 .37 .68],[.38 .38 .38]};groups=["Experimental","Control"];
for si=1:numel(signals)
 f=figure('Visible','off','Color','w','Position',[100 100 1200 900]);
 tl=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
 for st=1:numel(states)
  ax=nexttile(tl);hold(ax,'on');
  for gi=1:2
   sel=T.Signal==string(signals{si})&T.Behavior==string(states{st})&T.Group==groups(gi)&T.TechnicalStatus=="Primary";
   sub=T(sel,:);mouse=unique(sub.Mouse);x=cfg.plotTime;Y=nan(numel(mouse),numel(x));
   for mi=1:numel(mouse)
    tr=sub(sub.Mouse==mouse(mi),:);[~,idx]=ismember(tr.Time,x);
    Y(mi,idx(idx>0))=tr.MeanResponse(idx>0);
   end
   if isempty(mouse),continue;end
   avg=mean(Y,1,'omitnan');n=sum(isfinite(Y),1);sd=std(Y,0,1,'omitnan');
   half=tinv(.975,max(n-1,1)).*sd./sqrt(max(n,1));half(n<2)=NaN;
   ok=isfinite(half);
   if nnz(ok)>2
    fill(ax,[x(ok) fliplr(x(ok))],[avg(ok)-half(ok) fliplr(avg(ok)+half(ok))],cols{gi}, ...
     'FaceAlpha',.14,'EdgeColor','none','HandleVisibility','off');
   end
   plot(ax,x,avg,'Color',cols{gi},'LineWidth',1.7,'DisplayName',sprintf('%s (n=%d)',groups(gi),numel(mouse)));
  end
  xlim(ax,[-5 15]);xline(ax,0,'k:','HandleVisibility','off');
  yline(ax,0,'k:','HandleVisibility','off');
  yy=ylim(ax);patch(ax,[0 5 5 0],[yy(1) yy(1) yy(2) yy(2)], ...
   [.7 .7 .7],'FaceAlpha',.13,'EdgeColor','none','HandleVisibility','off');
  title(ax,states{st},'Interpreter','none');xlabel(ax,'Time from LED onset (s)');
  ylabel(ax,[signals{si} ' baseline-corrected']);axis(ax,'square');box(ax,'off');
  if st==1,legend(ax,'Location','best','Box','off');end
 end
 if strcmp(signals{si},'CBV'),extra=' | provisional Primary CBV QC only';else,extra=' | NEACh075 excluded';end
 title(tl,['LC stimulation | ' signals{si} ' | mouse-weighted 95% CI' extra], 'Interpreter','none');
 stem=fullfile(cfg.outputDir,[signals{si} '_MouseWeightedTraces']);
 savefig(f,[stem '.fig']);exportgraphics(f,[stem '.png'],'Resolution',200);
 exportgraphics(f,[stem '.pdf'],'ContentType','vector');close(f);
end
end
function lc_cortexPlotMice(M,signals,states,cfg)
for si=1:numel(signals)
 f=figure('Visible','off','Color','w','Position',[100 100 1200 900]);
 tl=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
 for st=1:numel(states)
  ax=nexttile(tl);hold(ax,'on');
  for gi=1:2
   if gi==1,g="Experimental";c=[.14 .37 .68];else,g="Control";c=[.38 .38 .38];end
   sel=M.Signal==string(signals{si})&M.Behavior==string(states{st})&M.Group==g ...
    &M.TechnicalStatus=="Primary"&M.NEvents>=cfg.minEvents;
   v=M.Stim0to5(sel);v=v(isfinite(v));n=numel(v);
   if n==0,continue;end
   scatter(ax,gi+linspace(-.08,.08,n)',v,35,c,'filled');
   h=lc_cortexHalfCI(v);mu=mean(v);
   if isfinite(h),errorbar(ax,gi,mu,h,'k','LineWidth',1.5);
   else,plot(ax,gi,mu,'kd','MarkerFaceColor','k');end
  end
  xlim(ax,[.5 2.5]);xticks(ax,[1 2]);xticklabels(ax,{'Experimental','Control'});
  ylabel(ax,'Mean change during LED (0-5 s)');title(ax,states{st},'Interpreter','none');
  yline(ax,0,'k:');axis(ax,'square');box(ax,'off');
 end
 title(tl,['LC stimulation | ' signals{si} ' | each point = one mouse'],'Interpreter','none');
 stem=fullfile(cfg.outputDir,[signals{si} '_MouseResponseSummary']);
 savefig(f,[stem '.fig']);exportgraphics(f,[stem '.png'],'Resolution',200);
 exportgraphics(f,[stem '.pdf'],'ContentType','vector');close(f);
end
end


function lc_cortexPlotCBVReview(T,M,states,cfg)
% Separate Review-only CBV figures: transparent QC, no inferential claim.
% Includes NEACh067 and NEACh079 if their 3-event threshold is met.
f=figure('Visible','off','Color','w','Position',[100 100 1200 900]);
tl=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
colors={[.15 .45 .72],[.5 .5 .5]};groups=["Experimental","Control"];
for st=1:numel(states)
 ax=nexttile(tl);hold(ax,'on');
 for gi=1:2
  sub=T(T.Signal=="CBV"&T.Behavior==string(states{st}) ...
   &T.Group==groups(gi)&T.TechnicalStatus=="Review",:);
  mouse=unique(sub.Mouse);if isempty(mouse),continue;end
  x=cfg.plotTime;Y=nan(numel(mouse),numel(x));
  for mi=1:numel(mouse)
   tr=sub(sub.Mouse==mouse(mi),:);[tf,ix]=ismember(tr.Time,x);
   Y(mi,ix(tf))=tr.MeanResponse(tf);
  end
  plot(ax,x,mean(Y,1,'omitnan'),'Color',colors{gi},'LineWidth',1.5,...
   'DisplayName',sprintf('%s review (n=%d)',groups(gi),numel(mouse)));
 end
 yy=ylim(ax);h=patch(ax,[0 5 5 0],[yy(1) yy(1) yy(2) yy(2)],...
 [.8 .8 .8],'FaceAlpha',.12,'EdgeColor','none','HandleVisibility','off');
 try,uistack(h,'bottom');catch,end
 xlim(ax,[-5 15]);yline(ax,0,'k:');axis(ax,'square');box(ax,'off');
 title(ax,states{st});xlabel(ax,'Time from LED (s)');ylabel(ax,'CBV change');
 if st==1,legend(ax,'Location','best','Box','off');end
end
title(tl,'CBV technical REVIEW only — NOT included in primary statistics');
stem=fullfile(cfg.outputDir,'CBV_ReviewOnly_MouseWeightedTraces');
savefig(f,[stem '.fig']);exportgraphics(f,[stem '.pdf'],'ContentType','vector');close(f);
% Explicit mouse IDs / status output used for visual audit (no p-values).
R=M(M.Signal=="CBV"&M.TechnicalStatus=="Review",:);
writetable(R,fullfile(cfg.outputDir,'CBV_ReviewOnly_MouseResponses.csv'));
end

function Report=lc_rawReview(root,ids)
% CONTINUOUS SESSION REVIEW: never uses the peri-event trial matrices.
% Uses the numeric stored ProcData.data.CBV.P_NE and .GFP.P_NE values.
% These may be PROCESSED signals; they are not certified raw camera channels.
% No animal is excluded and no QC threshold makes an inclusion decision.
% Output: one multipage vector PDF per mouse, editable .fig per session,
% and an audit table with channel availability and full-recording metrics.
out=fullfile(root,'LCOpto_Project','Outputs','RawContinuousReview');
figRoot=fullfile(out,'EditableSessions');
if ~isfolder(out),mkdir(out);end
if ~isfolder(figRoot),mkdir(figRoot);end
records={};maxPoints=4500; % peak-preserving min/max plot decimation per panel
for mi=1:numel(ids)
 id=ids{mi};loc=fullfile(root,id,'CombinedImaging');
 mousePDF=fullfile(out,[id '_ContinuousReview.pdf']);
 if isfile(mousePDF)
  % Avoid append-on-top of a prior run. Only generated QC PDFs are replaced.
  delete(mousePDF);
 end
 mouseFigs=fullfile(figRoot,id);if ~isfolder(mouseFigs),mkdir(mouseFigs);end
 if ~isfolder(loc)
  records(end+1,:)={id,'','MISSING_COMBINEDIMAGING','',0,0,NaN,NaN,NaN,NaN,NaN,NaN,'',''}; %#ok<AGROW>
  continue
 end
 files=dir(fullfile(loc,'*_ProcData.mat'));
 if isempty(files)
  records(end+1,:)={id,'','NO_PROCDATA','',0,0,NaN,NaN,NaN,NaN,NaN,NaN,'',''}; %#ok<AGROW>
  continue
 end
 [~,order]=sort({files.name});files=files(order);
 fprintf('Continuous QC %s (%d recording files)\n',id,numel(files));
 for si=1:numel(files)
  file=files(si).name;filePath=fullfile(loc,file);
  try
   P=load(filePath,'ProcData');
   if ~isfield(P,'ProcData'),error('ProcData variable absent');end
   P=P.ProcData;
   [cbv,cbvfields]=lc_rawChannel(P,'CBV');
   [gfp,gfpfields]=lc_rawChannel(P,'GFP');
   [n1,f1,sd1,d1,~]=lc_rawMetrics(cbv);
   [n2,f2,sd2,d2,~]=lc_rawMetrics(gfp);
   status='REVIEW_REQUIRED';
   if isempty(cbv)&&isempty(gfp),status='NO_MATCHING_CONTINUOUS_CHANNELS';end
   records(end+1,:)={id,file,status,'CBV/GFP P_NE as saved in ProcData', ...
    n1,n2,f1,f2,sd1,sd2,d1,d2,cbvfields,gfpfields}; %#ok<AGROW>
   % One sheet per recording session, then combine into one mouse PDF.
   fig=figure('Visible','off','Color','w','Units','inches','Position',[0 0 11 8.5]);
   tl=tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
   lc_rawPlot(nexttile(tl,1),cbv,'CBV.P_NE | full recording',maxPoints,false);
   lc_rawPlot(nexttile(tl,2),gfp,'GFP.P_NE (CaMKIIa) | full recording',maxPoints,false);
   lc_rawPlot(nexttile(tl,3),cbv,'CBV.P_NE | middle 5% zoom',maxPoints,true);
   lc_rawPlot(nexttile(tl,4),gfp,'GFP.P_NE | middle 5% zoom',maxPoints,true);
   title(tl,sprintf('%s | %s | stored CONTINUOUS ProcData (not evoked)',id,file),...
    'Interpreter','none','FontSize',10);
   annotation(fig,'textbox',[.08 .006 .84 .035],'String', ...
    'QC only. Sample index (not seconds). P_NE may be processed; labeling/raw fluorescence cannot be established from this figure.', ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',7);
   stem=fullfile(mouseFigs,sprintf('%03d_%s',si,lc_rawSafeName(file)));
   savefig(fig,[stem '.fig']);
   if si==1
    exportgraphics(fig,mousePDF,'ContentType','vector');
   else
    exportgraphics(fig,mousePDF,'ContentType','vector','Append',true);
   end
   close(fig);
  catch ME
   if exist('fig','var')&&ishandle(fig),close(fig);end
   records(end+1,:)={id,file,['ERROR: ' ME.message],'',0,0,NaN,NaN,NaN,NaN,NaN,NaN,'',''}; %#ok<AGROW>
   warning('%s / %s: %s',id,file,ME.message);
  end
  clear fig P cbv gfp
 end
end
Report=cell2table(records,'VariableNames',{'Mouse','ProcDataFile','Status','StoredSignals',...
 'NCBVSamples','NCaMKIIaSamples','CBVFiniteFraction','CaMKIIaFiniteFraction',...
 'CBVStd','CaMKIIaStd','CBVFirstLastMedianShift','CaMKIIaFirstLastMedianShift',...
 'CBVAvailableFields','GFPAvailableFields'});
writetable(Report,fullfile(out,'ContinuousSessionAudit.csv'));
fprintf('Continuous QC figures + audit saved at %s\n',out);
end

function [x,fieldsText]=lc_rawChannel(P,name)
x=[];fieldsText='not found';
if ~isfield(P,'data')||~isstruct(P.data)||~isfield(P.data,name),return;end
Q=P.data.(name);
if ~isstruct(Q)
 fieldsText='data category not a struct';return
end
fieldsText=strjoin(fieldnames(Q),'; ');
if ~isfield(Q,'P_NE'),return;end
v=Q.P_NE;
if ~isnumeric(v)||~isreal(v)||isempty(v),return;end
if ~isvector(v)
 fieldsText=[fieldsText '; P_NE nonvector; not plotted'];return;
end
x=double(v(:));
end

function [n,frac,sd,shift,maxJump]=lc_rawMetrics(x)
n=numel(x);frac=NaN;sd=NaN;shift=NaN;maxJump=NaN;
if n==0,return;end
frac=nnz(isfinite(x))/n;
sd=std(x,0,'omitnan');
k=max(1,floor(n*.1));
shift=median(x(end-k+1:end),'omitnan')-median(x(1:k),'omitnan');
% Compute single-point steps without deleting gaps / rejoining segments.
d=diff(x);d=d(isfinite(d));
if ~isempty(d),maxJump=max(abs(d));end
end

function lc_rawPlot(ax,x,ttl,maxPoints,zoom)
hold(ax,'on');title(ax,ttl,'Interpreter','none','FontSize',8);
if isempty(x)
 text(ax,.5,.5,'Channel unavailable / nonvector','Units','normalized',...
  'HorizontalAlignment','center');axis(ax,'off');return
end
n=numel(x);
if zoom
 width=max(100,min(n,round(.05*n)));
 first=max(1,round(n/2-width/2));last=min(n,first+width-1);
else
 first=1;last=n;
end
[xx,yy]=lc_rawPeakPreserving(x,first,last,maxPoints);
plot(ax,xx,yy,'k-','LineWidth',.55);
xlim(ax,[first max(first+1,last)]);
ylabel(ax,'Saved P_NE units');xlabel(ax,'Continuous sample index');
box(ax,'off');set(ax,'FontSize',8);
if nnz(isfinite(yy))>2
 yl=prctile(yy(isfinite(yy)),[.1 99.9]);
 if yl(2)>yl(1),pad=.15*(yl(2)-yl(1));ylim(ax,[yl(1)-pad yl(2)+pad]);end
end
end

function [xx,yy]=lc_rawPeakPreserving(x,first,last,maxPoints)
% Min/max per block (vs plain subsampling) preserves abrupt transients.
% NaNs remain as gaps when a whole block contains no finite samples.
n=last-first+1;block=max(1,ceil(n/max(1,floor(maxPoints/2))));
nb=ceil(n/block);xx=nan(1,2*nb);yy=nan(1,2*nb);
for i=1:nb
 a=first+(i-1)*block;b=min(last,a+block-1);
 v=x(a:b);ok=find(isfinite(v));
 if isempty(ok),continue;end
 [lo,imin]=min(v(ok));[hi,imax]=max(v(ok));
 xx(2*i-1)=a+ok(imin)-1;yy(2*i-1)=lo;
 xx(2*i)=a+ok(imax)-1;yy(2*i)=hi;
 if xx(2*i)<xx(2*i-1)
  xx([2*i-1 2*i])=xx([2*i 2*i-1]);
  yy([2*i-1 2*i])=yy([2*i 2*i-1]);
 end
end
end

function s=lc_rawSafeName(s)
s=regexprep(s,'[^A-Za-z0-9_-]','_');
end

function Report=lc_sessionQC(root,ids)
% Session-level, hypothesis-blind technical inspection, MATLAB R2021b+.
% Reads ProcData only (no edits). Never automatically excludes animals.
% Candidate raw fluorescence is inventoried, not assumed to be raw.
% Cross-channel metrics require identical sample counts AND explicit dsFs.
base=fullfile(root,'LCOpto_Project','Outputs','SessionQC');
figRoot=fullfile(base,'EditableSessions');
if ~isfolder(figRoot),mkdir(figRoot);end
rows={}; inventory={};
for ai=1:numel(ids)
 id=ids{ai};d=fullfile(root,id,'CombinedImaging');
 if ~isfolder(d),warning('Missing %s',d);continue;end
 files=dir(fullfile(d,'*_ProcData.mat'));
 [~,ii]=sort({files.name});files=files(ii);
 mouseDir=fullfile(figRoot,id);if ~isfolder(mouseDir),mkdir(mouseDir);end
 mousePDF=fullfile(base,[id '_SessionQC.pdf']);
 if isfile(mousePDF),delete(mousePDF);end
 fprintf('Session QC %s: %d files\n',id,numel(files));
 for j=1:numel(files)
  f=files(j).name;path=fullfile(d,f);h=[];
  try
   dat=load(path,'ProcData');P=dat.ProcData;clear dat;
   [cbv,~]=lc_rawChannel(P,'CBV');[gfp,~]=lc_rawChannel(P,'GFP');
   [pupil,pupilPath]=lc_qcGetFirst(P,{'data.Pupil.zDiameter','data.Pupil.diameter','data.pupil.zDiameter','data.PupilDiameter','data.pupilDiameter'});
   [whisk,whiskPath]=lc_qcGetFirst(P,{'data.whiskerAngle','data.Whisker.whiskerAngle','data.whiskerSpeed','data.Whisker.speed','data.binWhiskerAngle'});
   [fs,fsPath]=lc_qcTimebase(P);
   names=lc_qcInventory(P);inventory(end+1,:)={id,f,strjoin(names,' | ')}; %#ok<AGROW>
   n=numel(cbv);aligned=isfinite(fs)&&fs>0&&n>0&&numel(gfp)==n;
   pupilAligned=aligned&&numel(pupil)==n;
   whiskAligned=aligned&&numel(whisk)==n;
   % Spikes are *descriptive flags*, not exclusions or inferred artifacts.
   [sd,shift,jump,spike]=lc_qcSignalStats(cbv);
   [~,~,~,gfpSpike]=lc_qcSignalStats(gfp);
   rhoW=NaN;rhoP=NaN;
   if whiskAligned,rhoW=lc_qcStepCorr(cbv,whisk);end
   if pupilAligned,rhoP=lc_qcStepCorr(cbv,pupil);end
   rows(end+1,:)={id,f,numel(cbv),numel(gfp),numel(pupil),numel(whisk), ...
    fs,fsPath,aligned,pupilAligned,whiskAligned,pupilPath,whiskPath, ...
    sd,shift,jump,spike,gfpSpike,rhoW,rhoP}; %#ok<AGROW>
   h=figure('Visible','off','Color','w','Units','inches','Position',[0 0 11 8.5]);
   tl=tiledlayout(h,3,2,'TileSpacing','compact','Padding','compact');
   lc_qcPanel(nexttile(tl),cbv,fs,aligned,'CBV.P_NE | stored processed',false);
   lc_qcPanel(nexttile(tl),gfp,fs,aligned,'GFP.P_NE | stored processed',false);
   lc_qcPanel(nexttile(tl),pupil,fs,pupilAligned,['Pupil: ' pupilPath],false);
   lc_qcPanel(nexttile(tl),whisk,fs,whiskAligned,['Whisker: ' whiskPath],false);
   lc_qcPanel(nexttile(tl),cbv,fs,aligned,'CBV.P_NE | middle 5% zoom',true);
   lc_qcPanel(nexttile(tl),gfp,fs,aligned,'GFP.P_NE | middle 5% zoom',true);
   if aligned
    timing=sprintf('dsFs=%.6g Hz (%s); matching lengths do NOT prove acquisition alignment',fs,fsPath);
   else
    timing='NO VERIFIED SHARED TIMEBASE; panels use independent sample indices';
   end
   title(tl,sprintf('%s | %s | %s',id,f,timing),'Interpreter','none','FontSize',9);
   annotation(h,'textbox',[.06 .003 .88 .029],'EdgeColor','none','FontSize',7, ...
    'HorizontalAlignment','center','String', ...
    'Technical review ONLY. No automatic exclusions. Raw fluorescence labeling cannot be established from processed ProcData.');
   stem=fullfile(mouseDir,sprintf('%03d_%s',j,lc_rawSafeName(f)));
   savefig(h,[stem '.fig']);
   if j==1,exportgraphics(h,mousePDF,'ContentType','vector');
   else,exportgraphics(h,mousePDF,'ContentType','vector','Append',true);end
   close(h);h=[];
  catch ME
   if ~isempty(h)&&ishandle(h),close(h);end
   warning('Session QC %s/%s: %s',id,f,ME.message);
   rows(end+1,:)={id,f,NaN,NaN,NaN,NaN,NaN,'ERROR',false,false,false,'','', ...
     NaN,NaN,NaN,NaN,NaN,NaN,NaN}; %#ok<AGROW>
  end
 end
end
if isempty(rows),error('No ProcData sessions could be inspected. Verify root and animal folders.');end
Report=cell2table(rows,'VariableNames',{'Mouse','ProcDataFile','CBVSamples','GFPSamples', ...
 'PupilSamples','WhiskSamples','SamplingHz','SamplingHzSource','CBVGFPTimebaseCandidate', ...
 'PupilTimebaseCandidate','WhiskTimebaseCandidate','PupilPath','WhiskPath', ...
 'CBVStd','CBVFirstLastMedianShift','CBVMaxStep','CBVStepOutlierFraction', ...
 'GFPStepOutlierFraction','CBVWhiskStepCorrelation','CBVPupilStepCorrelation'});
Inv=cell2table(inventory,'VariableNames',{'Mouse','ProcDataFile','AvailableNumericChannels'});
writetable(Report,fullfile(base,'SessionQC_Audit.csv'));
writetable(Inv,fullfile(base,'SessionQC_ChannelInventory.csv'));
fprintf('Session QC completed (no exclusions): %s\n',base);
end

function [x,path]=lc_qcGetFirst(S,paths)
x=[];path='unavailable';
for i=1:numel(paths)
 v=S;names=strsplit(paths{i},'.');ok=true;
 for k=1:numel(names)
  if ~isstruct(v)||~isscalar(v)||~isfield(v,names{k}),ok=false;break;end
  v=v.(names{k});
 end
 if ok && isnumeric(v) && isreal(v) && isvector(v) && numel(v)>10
  x=double(v(:));path=paths{i};return;
 end
end
end

function [fs,source]=lc_qcTimebase(P)
% Use only an explicitly stored downsampled sampling rate.
fs=NaN;source='not found';
paths={'notes.dsFs','notes.samplingRate','data.samplingRate','notes.Fs'};
for i=1:numel(paths)
 v=P;sp=strsplit(paths{i},'.');ok=true;
 for j=1:numel(sp)
  if ~isstruct(v)||~isscalar(v)||~isfield(v,sp{j}),ok=false;break;end
  v=v.(sp{j});
 end
 if ok&&isnumeric(v)&&isscalar(v)&&isfinite(v)&&v>0&&v<100000
  fs=double(v);source=paths{i};return;
 end
end
end

function names=lc_qcInventory(P)
names={};if ~isfield(P,'data')||~isstruct(P.data),return;end
names=lc_qcFindVectors(P.data,'data',0);
end
function names=lc_qcFindVectors(S,prefix,depth)
names={};if depth>4||~isstruct(S)||~isscalar(S),return;end
f=fieldnames(S);
for i=1:numel(f)
 v=S.(f{i});tag=[prefix '.' f{i}];
 if isnumeric(v)&&isvector(v)&&numel(v)>10
  names{end+1}=sprintf('%s (%d samples)',tag,numel(v)); %#ok<AGROW>
 elseif isstruct(v)&&isscalar(v)
  names=[names,lc_qcFindVectors(v,tag,depth+1)]; %#ok<AGROW>
 end
end
end

function [sd,shift,maxStep,frac]=lc_qcSignalStats(x)
sd=NaN;shift=NaN;maxStep=NaN;frac=NaN;
if isempty(x),return;end
sd=std(x,0,'omitnan');n=numel(x);k=max(1,floor(.1*n));
shift=median(x(end-k+1:end),'omitnan')-median(x(1:k),'omitnan');
d=diff(x);d=d(isfinite(d));if isempty(d),return;end
maxStep=max(abs(d));m=median(d);sigma=1.4826*median(abs(d-m));
if isfinite(sigma)&&sigma>0,frac=mean(abs(d-m)>8*sigma);end
end
function rho=lc_qcStepCorr(x,y)
% Only descriptive: do not interpret as causal/motion artifact proof.
rho=NaN;if numel(x)~=numel(y)||numel(x)<10,return;end
a=diff(x(:));b=diff(y(:));ok=isfinite(a)&isfinite(b);
if nnz(ok)<20||std(a(ok))==0||std(b(ok))==0,return;end
r=corrcoef(a(ok),b(ok));rho=r(1,2);
end
function lc_qcPanel(ax,x,fs,verified,ttl,zoom)
title(ax,ttl,'Interpreter','none','FontSize',8);hold(ax,'on');
if isempty(x),text(ax,.5,.5,'Not available','Units','normalized', ...
 'HorizontalAlignment','center');axis(ax,'off');return;end
n=numel(x);first=1;last=n;
if zoom
 width=max(100,min(n,round(.05*n)));
 first=max(1,round(n/2-width/2));last=min(n,first+width-1);
end
[xx,yy]=lc_rawPeakPreserving(x,first,last,2300);
if verified
 xx=(xx-1)/fs;axName='Time (s), from recording start (candidate)';
 a=(first-1)/fs;b=(last-1)/fs;
else
 axName='Native sample index (timing unverified)';a=first;b=last;
end
plot(ax,xx,yy,'k-','LineWidth',.55);
if a==b,b=a+1;end
xlim(ax,[a b]);xlabel(ax,axName,'FontSize',7);
ylabel(ax,'Stored signal units','FontSize',7);box(ax,'off');set(ax,'FontSize',7);
end


function Output=lc_finalCohort(root,sourceMAT,controls,experiments)
% Full cohort analysis with event-level CBV QC and linear-drift sensitivity.
% Read-only for original extraction and raw recordings. Never calls organize.
base=fullfile(root,'LCOpto_Project','Outputs','FinalCohort');
if ~isfolder(base),mkdir(base);end
cfg=struct();cfg.inputMAT=sourceMAT;
cfg.outputDir=base;
cfg.controlIDs=controls;cfg.experimentalIDs=experiments;
cfg.noCortexIDs={'NEACh075'};
cfg.cbvPrimaryIDs=[controls(~strcmp(controls,'NEACh075')) experiments];
cfg.cbvReviewIDs={};cfg.cbvExcludeIDs={'NEACh075'};
cfg.sessionPolicy='Primary';
cfg.mCherryIDs={'NEACh080','NEACh081','NEACh083','NEACh084'};
cfg.baseline=[-3 0];cfg.stim=[0 5];
cfg.minFiniteFraction=.80;cfg.minEvents=3;
cfg.quietOccupancyMax=.10;cfg.activeOccupancyMin=.30;
cfg.plotTime=-5:.1:15;
Output=lc_cortexAnalysis(cfg);
% Session-level ledger based on actual optogenetic event extraction.
Ev=readtable(fullfile(base,'Cortex_EventAudit.csv'),'TextType','string');
Ev=Ev(Ev.Signal=="CBV",:);
Ev.SessionID=extractBefore(Ev.EventKey,'|');
[groups,mouseIDs,sessionIDs,decisions,inc]=findgroups(Ev.Mouse,Ev.SessionID,Ev.SessionDecision,Ev.SessionIncluded);
eventCounts=splitapply(@numel,Ev.EventKey,groups);
validCounts=splitapply(@sum,double(Ev.SignalValid),groups);
ledger=table(mouseIDs,sessionIDs,decisions,logical(inc),eventCounts,validCounts, ...
 'VariableNames',{'Mouse','SessionID','CBVDecision','IncludeCBV','IndexedEvents','ValidIncludedEvents'});
% Previously reviewed NEACh078 recording sessions are NOT in the evoked matrix.
% Record their QC outcomes explicitly without inventing optogenetic events.
feb={ '260228_12_12_18','260228_13_18_01','260228_14_24_00','260228_15_30_05'};
mar={ '260303_11_39_31','260303_12_45_05','260303_13_51_08','260303_14_57_09'};
for k=1:4
 ledger=[ledger;table("NEACh078",string(feb{k}),"Exclude_Feb28_Noise",false,0,0, ...
  'VariableNames',ledger.Properties.VariableNames)]; %#ok<AGROW>
 ledger=[ledger;table("NEACh078",string(mar{k}),"Hold_March03_QC_NoIndexedStim",false,0,0, ...
  'VariableNames',ledger.Properties.VariableNames)]; %#ok<AGROW>
end
ledger=sortrows(ledger,{'Mouse','SessionID'});
writetable(ledger,fullfile(base,'CBV_SessionInclusionLedger.csv'));
% Separate mouse-level summaries for readers checking marker subgroup robustness.
P=Output.Mouse;
rows=table(); states=["Awake","QuietAwake","ActiveAwake","NREM"];
for sig=["CaMKIIa","CBV"]
 for st=states
  for typ=["AllExperimental","NoMCherryExperimental","Controls"]
   keep=P.Signal==sig&P.Behavior==st&P.NEvents>=3&isfinite(P.Stim0to5);
   if typ=="AllExperimental",keep=keep&P.Group=="Experimental";
   elseif typ=="NoMCherryExperimental",keep=keep&P.Group=="Experimental"&~P.mCherryMarker;
   else,keep=keep&P.Group=="Control";end
   v=P.Stim0to5(keep);n=numel(v);
   mu=NaN;h=NaN;if n>0,mu=mean(v);end
   if n>=2,h=tinv(.975,n-1)*std(v)/sqrt(n);end
   rows=[rows;table(sig,st,typ,n,mu,h,'VariableNames', ...
     {'Signal','Behavior','Subgroup','NMouse','MeanStim0to5','CI95Half'})]; %#ok<AGROW>
  end
 end
end
writetable(rows,fullfile(base,'MarkerSubgroupDescriptives.csv'));
% Lock metadata is explicit, not inferred from signal direction.
notes={
 'Cohort: 11 experimental, 4 control; NEACh075 pupil only.'
 'CBV: all other mice retained except NEACh078 date-specific CBV session masks.'
 'NEACh078 2026-02-28: four CBV sessions excluded due to noise identified by researcher.'
 'NEACh078 2026-03-03: four CBV sessions pending QC; NONE contain indexed events in current evoked dataset.'
 'NEACh078 2026-03-23: four CBV sessions provisionally retained.'
 'CaMKIIa: NEACh078 sessions NOT excluded merely because CBV is noisy.'
 '080/081/083/084: mCherry marker animals, no DREADD manipulation; retained.'
 'Technical QC does not verify LC fiber placement, dye labeling, fluorophore cross-talk, or sync.'
 'Response units are saved processed fluorescence, NOT calibrated blood volume.'
 'Theoretical 0-5 s stimulation and -3 to 0 s baseline. Welch p values unadjusted exploratory.'
 'Drift-adjusted response is a LINEAR extrapolation sensitivity, not proof that baseline drift is absent.'
 'Single analysis output; baseline slope-correction sensitivity is a separate metric; source MAT unchanged.'};
fid=fopen(fullfile(base,'QC_And_Analysis_Decisions.txt'),'w');
for k=1:numel(notes),fprintf(fid,'%s\n',notes{k});end
fclose(fid);
Output.outputFolder=base;
fprintf('Updated cohort analysis complete: %s\n',base);
end

function [included,reason]=lc_finalCBVMask(mouse,keys,policy)
n=numel(keys);included=true(n,1);reason=repmat("Retain",n,1);
if ~strcmp(mouse,'NEACh078'),return;end
for k=1:n
 if ~isfield(keys(k),'fileID'),error('Event key lacks fileID for CBV session mask.');end
 fileID=char(string(keys(k).fileID));
 if startsWith(fileID,'260228_')
  included(k)=false;reason(k)="Exclude_Feb28_Noise";
 elseif startsWith(fileID,'260303_')
  if strcmp(policy,'Primary')
   included(k)=false;reason(k)="Hold_March03_QC";
  else
   reason(k)="Sensitivity_March03_Retained";
  end
 elseif startsWith(fileID,'260323_')
  reason(k)="Retain_March23";
 else
  error('Unrecognized NEACh078 session %s; review before running inference.',fileID);
 end
end
end



function Out=lc_eventTraceSheets(root,sourceMAT,ids,controls)
% Trial-contact sheets: every event is an individual ROW, each signal a COLUMN.
% No event averages, amplitude sorting, significance gating, or exclusions.
% Full-resolution saved data are never modified; only display smoothing is applied.
% Data can be read by matching RowIndex in the CSV with saved EventData keys.
S=load(sourceMAT,'Results');A=S.Results.animals;
outdir=fullfile(root,'LCOpto_Project','Outputs','EventTraceSheets');
if ~isfolder(outdir),mkdir(outdir);end
perPage=8;
index=table(); ledger=table();
for ii=1:numel(ids)
 id=ids{ii}; a=A.(id); t=double(a.time(:)');n=numel(a.eventKeys);nt=numel(t);
 if ~isfield(a,'traces') || numel(a.state)~=n
  warning('Skipping %s: trial matrices / state labels unavailable',id);continue;
 end
 cbv=lc_cortexRead(a,'CBV',n,nt);
 gfp=lc_cortexRead(a,'CaMKIIa',n,nt);
 pup=lc_cortexRead(a,'Pupil',n,nt);
 if strcmp(id,'NEACh075'),cbv(:)=NaN;gfp(:)=NaN;end
 fileid=strings(n,1);onset=nan(n,1);
 for k=1:n
  fileid(k)=string(a.eventKeys(k).fileID);
  onset(k)=double(a.eventKeys(k).onset);
 end
 state=string(a.state(:));
 qc=repmat("Retain",n,1);
 if strcmp(id,'NEACh078')
  [~,qc]=lc_finalCBVMask(id,a.eventKeys,'Primary');
 end
 if strcmp(id,'NEACh075'),qc(:)="PupilOnly_NoCorticalSignal";end
 grp="Experimental";if ismember(id,controls),grp="Control";end
 [~,order]=sortrows(table(fileid,onset),{'fileid','onset'});
 fileid=fileid(order);onset=onset(order);state=state(order);qc=qc(order);
 cbv=cbv(order,:);gfp=gfp(order,:);pup=pup(order,:);
 % Keep all events in audit, including rows without certain channels.
 led=table(repmat(string(id),n,1),repmat(grp,n,1),(1:n)',fileid,onset,state,qc, ...
   'VariableNames',{'Mouse','Group','ChronologicalRow','FileID','Onset','State','CBVSessionDecision'});
 ledger=[ledger;led]; %#ok<AGROW>
 typeNames={'Awake','NREM','Other'};
 for kk=1:numel(typeNames)
  typ=typeNames{kk};
  if strcmp(typ,'Awake'),which=find(state=="Awake");
  elseif strcmp(typ,'NREM'),which=find(state=="NREM");
  else,which=find(state~="Awake" & state~="NREM");end
  if isempty(which),continue;end
  for pg=1:ceil(numel(which)/perPage)
   loc=(pg-1)*perPage+1:min(pg*perPage,numel(which)); rows=which(loc);
   f=figure('Visible','off','Color','w','Position',[30 30 1600 1750]);
   tl=tiledlayout(f,perPage,3,'TileSpacing','compact','Padding','compact');
   labels={'CBV (processed)','CaMKIIa (processed)','Pupil zDiameter'};
   colors=[.12 .38 .67; .52 .20 .55; .75 .31 .13];
   for rr=1:perPage
    for cc=1:3
     ax=nexttile(tl,(rr-1)*3+cc);
     if rr>numel(rows),axis(ax,'off');continue;end
     ix=rows(rr);
     if cc==1,Y=cbv(ix,:);elseif cc==2,Y=gfp(ix,:);else,Y=pup(ix,:);end
     if ~any(isfinite(Y))
      axis(ax,'off');text(ax,.5,.5,'No valid signal','HorizontalAlignment','center');
     else
      % Full-resolution trace used for context; robust smoother reveals shape.
      smoothN=max(1,round(.30/median(diff(t))));
      ysm=movmean(Y,smoothN,'omitnan');
      sampleStride=max(1,round(.10/median(diff(t))));
      keep=1:sampleStride:nt;
      v=Y(isfinite(Y));
      if isempty(v),yr=[-1 1];else
       lo=min(v);hi=max(v);pad=.07*max(hi-lo,eps);
       yr=[lo-pad,hi+pad];
       if hi==lo,yr=[lo-1,hi+1];end
      end
      hold(ax,'on');
      patch(ax,[0 5 5 0],[yr(1) yr(1) yr(2) yr(2)], ...
       [.88 .90 .94],'EdgeColor','none','FaceAlpha',.45);
      plot(ax,t(keep),Y(keep),'Color',[.76 .76 .76],'LineWidth',.45);
      plot(ax,t,ysm,'Color',colors(cc,:),'LineWidth',1.15);
      xline(ax,0,'k:');xline(ax,5,'k:');yline(ax,0,':','Color',[.45 .45 .45]);
      xlim(ax,[-5 15]);ylim(ax,yr);
      hold(ax,'off');
      ax.FontSize=8;ax.Box='off';
      if rr~=numel(rows),ax.XTickLabel=[];end
     end
     if rr==1,title(ax,labels{cc},'FontWeight','bold','Interpreter','none');end
     if cc==1
      % Match event row to source filename and original onset in the ledger.
      [~,shortname]=fileparts(char(fileid(ix)));
      if numel(shortname)>26,shortname=shortname(end-25:end);end
      ylabel(ax,sprintf('#%d | %s',ix,shortname),'Interpreter','none','FontSize',8);
      if qc(ix)~="Retain" && qc(ix)~="Primary"
       text(ax,.99,.9,char(qc(ix)),'Units','normalized','HorizontalAlignment','right', ...
        'FontSize',7,'Color',[.60 .20 .15],'Interpreter','none');
      end
     end
     if rr==numel(rows),xlabel(ax,'Time from LED (s)');end
    end
   end
   title(tl,sprintf('%s | %s | %s | events %d–%d / %d | page %d', ...
    id,char(grp),typ,loc(1),loc(end),numel(which),pg),'Interpreter','none');
   base=sprintf('%s_%s_Events_Page%03d',id,typ,pg);
   basepath=fullfile(outdir,base);
   savefig(f,[basepath '.fig']);
   try
    exportgraphics(f,[basepath '.pdf'],'ContentType','vector');
   catch ME
    warning('Vector PDF export failed for %s: %s',base,ME.message);
   end
   close(f);
   this=led(rows,:);
   this.RowOnPage=(1:numel(rows))';
   writetable(this,[basepath '_Events.csv']);
   index=[index;table(string(id),string(typ),pg,numel(rows),string([base '.pdf']), ...
     'VariableNames',{'Mouse','State','Page','Events','PDF'})]; %#ok<AGROW>
  end
  fprintf('%s %s: %d events in %d contact pages\n',id,typ,numel(which),ceil(numel(which)/perPage));
 end
end
writetable(index,fullfile(outdir,'EventTraceSheets_Index.csv'));
writetable(ledger,fullfile(outdir,'EventTraceSheets_AllEvents.csv'));
Out=struct('folder',outdir,'figureIndex',index,'eventLedger',ledger,'sourceMAT',sourceMAT);
fprintf('Individual event trace contact sheets saved: %s\n',outdir);
end

function Out=lc_allEventRasters(root,sourceMAT,ids,controls)
% Visual review only. Every indexed trial is retained, with explicit event keys.
% Source Stage-1 trials are already baseline-zeroed (-3 to 0 seconds).
% Display decimation averages <=0.2 s bins; NEVER changes source matrices.
S=load(sourceMAT,'Results');A=S.Results.animals;
outdir=fullfile(root,'LCOpto_Project','Outputs','EventRasters');
if ~isfolder(outdir),mkdir(outdir);end
manifest=table(); summary=table();
for ii=1:numel(ids)
 id=ids{ii}; a=A.(id); t=double(a.time(:)');
 n=numel(a.eventKeys);nt=numel(t);
 if ~isfield(a,'traces') || numel(a.state)~=n
  error('%s missing trial matrices or has mismatched labels',id);
 end
 cbv=lc_cortexRead(a,'CBV',n,nt);
 gfp=lc_cortexRead(a,'CaMKIIa',n,nt);
 pupil=lc_cortexRead(a,'Pupil',n,nt);
 if strcmp(id,'NEACh075'),cbv(:)=NaN;gfp(:)=NaN;end
 % Preserve the original chronological ordering by fileID and onset.
 keys=strings(n,1);fileid=strings(n,1);onset=nan(n,1);
 for k=1:n
  fileid(k)=string(a.eventKeys(k).fileID);
  onset(k)=double(a.eventKeys(k).onset);
  keys(k)=fileid(k)+"|"+compose('%.6f',onset(k));
 end
 state=string(a.state(:));
 qc=repmat("Retain",n,1);
 if strcmp(id,'NEACh078')
  [~,qc]=lc_finalCBVMask(id,a.eventKeys,'Primary');
 end
 if strcmp(id,'NEACh075'),qc(:)="PupilOnly_NoCorticalSignal";end
 % Behavior is descriptive and does not filter events.
 occ=nan(n,1);behavior=state;
 if isfield(a.traces,'WhiskOccupancy')
  W=lc_cortexRead(a,'WhiskOccupancy',n,nt);pre=t>=-3&t<0;
  occ=mean(W(:,pre),2,'omitnan');
  awake=(state=="Awake");
  behavior(awake & occ<=.10)="QuietAwake";
  behavior(awake & occ>=.30)="ActiveAwake";
  behavior(awake & occ>.10 & occ<.30)="AwakeIntermediate";
  behavior(awake & ~isfinite(occ))="AwakeWhiskUnavailable";
 end
 [~,order]=sortrows(table(fileid,onset),{'fileid','onset'});
 % The same row order is used for ALL three signals.
 state=state(order);behavior=behavior(order);occ=occ(order);
 keys=keys(order);fileid=fileid(order);onset=onset(order);qc=qc(order);
 cbv=cbv(order,:);gfp=gfp(order,:);pupil=pupil(order,:);
 grp="Experimental";if ismember(id,controls),grp="Control";end
 M=table(repmat(string(id),n,1),repmat(grp,n,1),(1:n)',keys,fileid,onset,state,behavior,occ,qc, ...
   'VariableNames',{'Mouse','Group','RowInMouse','EventKey','FileID','Onset','State','Behavior','PrestimWhiskOccupancy','CBVSessionDecision'});
 manifest=[manifest;M]; %#ok<AGROW>
 % Downsample only the display grid; 0.2 seconds per heatmap column.
 edges=-5:.2:15;centers=(edges(1:end-1)+edges(2:end))/2;
 data={cbv,gfp,pupil};small=cell(1,3);
 for sig=1:3
  small{sig}=nan(n,numel(centers));
  for jj=1:numel(centers)
   mask=t>=edges(jj)&t<edges(jj+1);
   if any(mask),small{sig}(:,jj)=mean(data{sig}(:,mask),2,'omitnan');end
  end
 end
 subsets={"Awake","NREM","Other"};
 for ss=1:numel(subsets)
  typ=subsets{ss};
  if typ=="Awake",sel=(state=="Awake");
  elseif typ=="NREM",sel=(state=="NREM");
  else,sel=state~="Awake"&state~="NREM";end
  rows=find(sel);
  if isempty(rows),continue;end
  figureName=sprintf('%s_%s_EventRaster',id,char(typ));
  f=figure('Visible','off','Color','w','Position',[60 60 1450 750]);
  tl=tiledlayout(f,1,3,'Padding','compact','TileSpacing','compact');
  names={'CBV (processed)','CaMKIIa (processed)','Pupil zDiameter'};
  for sig=1:3
   ax=nexttile(tl);D=small{sig}(rows,:);
   if all(~isfinite(D(:)))
    axis(ax,'off');text(ax,.5,.5,'Signal not available / not valid','HorizontalAlignment','center');
    title(ax,names{sig});continue;
   end
   % One robust symmetric amplitude scale per channel AND mouse, all states.
   vals=small{sig}(:);vals=abs(vals(isfinite(vals)));
   vmax=1;if ~isempty(vals),vmax=max(eps,prctile(vals,98));end
   % Surface with flat patches attempts vector PDF export; .fig is fully editable.
   % Padding duplicates final cell so every event row and time bin is visible.
   d2=D;d2(~isfinite(d2))=NaN;
   zpad=[d2 d2(:,end)];zpad=[zpad;zpad(end,:)];
   xx=repmat(edges,numel(rows)+1,1);
   yy=repmat((.5:(numel(rows)+.5))',1,numel(edges));
   surface(ax,xx,yy,zeros(size(zpad)),zpad,'FaceColor','flat','EdgeColor','none');
   view(ax,2);set(ax,'YDir','reverse','Color',[.83 .83 .83]);
   colormap(ax,lc_rasterDivergent(257));clim(ax,[-vmax vmax]);
   cb=colorbar(ax);cb.Label.String='Saved, baseline-zeroed units';
   xlim(ax,[-5 15]);ylim(ax,[.5 numel(rows)+.5]);
   hold(ax,'on');xline(ax,0,'k--','LineWidth',1);
   xline(ax,5,'k--','LineWidth',1);hold(ax,'off');
   xlabel(ax,'Time from LED onset (s)');
   if sig==1,ylabel(ax,'Event row (chronological)');end
   title(ax,names{sig},'Interpreter','none');
  end
  title(tl,sprintf('%s | %s | %s | n=%d events | LED 0-5 s',id,char(grp),char(typ),numel(rows)), ...
    'Interpreter','none');
  path=fullfile(outdir,figureName);
  savefig(f,[path '.fig']);
  try
   exportgraphics(f,[path '.pdf'],'ContentType','vector');
  catch ME
   warning('Vector PDF export failed for %s: %s',figureName,ME.message);
  end
  close(f);
  rowtab=M(rows,:);rowtab.RowInPanel=(1:height(rowtab))';
  rowtab=movevars(rowtab,'RowInPanel','After','RowInMouse');
  writetable(rowtab,[path '_RowKeys.csv']);
  summary=[summary;table(string(id),string(typ),numel(rows),string([path '.pdf']), ...
    'VariableNames',{'Mouse','State','Events','PDF'})]; %#ok<AGROW>
  fprintf('%s | %s | %d event rows\n',id,typ,numel(rows));
 end
end
writetable(manifest,fullfile(outdir,'AllEventRaster_Manifest.csv'));
writetable(summary,fullfile(outdir,'AllEventRaster_FigureIndex.csv'));
Out=struct('folder',outdir,'manifest',manifest,'figureIndex',summary,'sourceMAT',sourceMAT);
fprintf('Event raster figures completed: %s\n',outdir);
end

function rgb=lc_rasterDivergent(n)
% Blue = negative, white = zero, red = positive.
% This is for visual inspection; no statistical thresholds.
anchors=[.10 .30 .75;1 1 1;.76 .18 .15];
x=linspace(0,1,n)';
rgb=[interp1([0 .5 1],anchors(:,1),x), ...
     interp1([0 .5 1],anchors(:,2),x), ...
     interp1([0 .5 1],anchors(:,3),x)];
end
