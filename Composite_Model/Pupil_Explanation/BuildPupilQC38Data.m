function BuildPupilQC38Data(sourceRoot,workRoot,qcFile,resumeEvents)
% Rebuild NE/ACh/pupil population inputs using Good sessions only.
% Original NEACh files are never modified.
if nargin<4, resumeEvents=false; end
if ~isfolder(workRoot),mkdir(workRoot);end
sourceRoot=char(sourceRoot);workRoot=char(workRoot);
assert(~strcmpi(sourceRoot,workRoot));
T=readtable(qcFile,'Delimiter',',','ReadVariableNames',true,'TextType','string');
assert(all(ismember({'Session','File','Decision'},T.Properties.VariableNames)), ...
    'QC CSV needs Session, File and Decision columns.');
assert(height(T)==72 && numel(unique(T.Session))==72,'Expected 72 unique QC sessions.');
assert(all(ismember(lower(strtrim(T.Decision)),["good","bad"])), ...
    'Incomplete pupil QC decisions.');
good=T(lower(strtrim(T.Decision))=="good",:);
assert(height(good)==38,'Expected 38 Good sessions; got %d.',height(good));
ids={'NEACh009','NEACh010','NEACh011','NEAChChR2002','NEAChGi001','NEAChGi002'};
workData=fullfile(workRoot,'Working');out=fullfile(workRoot,'Data');
if ~isfolder(workData),mkdir(workData);end
if ~isfolder(out),mkdir(out);end
writetable(good,fullfile(out,'SessionInventory_Good.csv'));

fprintf('Building isolated working files for %d Good sessions.\n',height(good));
for i=1:numel(ids)
    animal=ids{i};src=fullfile(sourceRoot,animal,'CombinedImaging');
    dst=fullfile(workData,animal,'CombinedImaging');
    assert(isfolder(src),'Missing animal source: %s',src);
    if ~isfolder(dst),mkdir(dst);end
    keep=good(startsWith(good.Session,animal+"_"),:);
    fprintf('  %s: %d Good sessions\n',animal,height(keep));
    if isempty(keep),continue;end
    for j=1:height(keep)
        srcFile=char(keep.File(j));
        assert(isfile(srcFile),'Missing Good ProcData: %s',srcFile);
        [~,nm,ext]=fileparts(srcFile);
        dstFile=fullfile(dst,[nm ext]);
        if ~isfile(dstFile)
            % Hard links avoid duplicating large ProcData files on D:.
            cmd=sprintf('cmd /c mklink /H "%s" "%s" >NUL',dstFile,srcFile);
            [status,msg]=system(cmd);
            assert(status==0,'Hard-link failed for %s: %s',srcFile,msg);
        end
    end
    % Sleep-transition extractor enumerates ModelData and loads matching
    % TrainingData, ProcData, and SpecDataB from the same working folder.
    % Link ONLY accepted QC sessions; otherwise rejected sleep epochs leak in.
    for j=1:height(keep)
        [~,procStem]=fileparts(char(keep.File(j)));
        assert(endsWith(procStem,'_ProcData'),'Unexpected QC ProcData filename: %s',procStem);
        prefix=extractBefore(string(procStem),'_ProcData');
        for suffix={'_ModelData.mat','_TrainingData.mat','_SpecDataB.mat'}
            srcExtra=fullfile(src,char(prefix+suffix{1}));
            dstExtra=fullfile(dst,char(prefix+suffix{1}));
            assert(isfile(srcExtra),'Missing accepted-session transition input: %s',srcExtra);
            linkIfMissing(srcExtra,dstExtra);
        end
    end
    % Reject stale linked inputs from previous runs with different QC selections.
    % Never delete ProcData or event files here; halt rather than use stale labels.
    allowed=strings(height(keep),1);
    for aj=1:height(keep)
        [~,aname]=fileparts(char(keep.File(aj)));
        allowed(aj)=extractBefore(string(aname),'_ProcData');
    end
    for suffix={'_ModelData.mat','_TrainingData.mat','_SpecDataB.mat'}
        found=dir(fullfile(dst,['*' suffix{1}]));
        for q=1:numel(found)
            stem=erase(string(found(q).name),string(suffix{1}));
            assert(any(stem==allowed), ...
                'Unapproved/stale transition file in Working: %s. Remove it and rerun.', ...
                fullfile(dst,found(q).name));
        end
    end
    baseFile=fullfile(src,[animal '_SingleBaseline.mat']);
    if isfile(baseFile),copyIfMissing(baseFile,fullfile(dst,[animal '_SingleBaseline.mat']));end
    evFile=fullfile(src,[animal '_EventData.mat']);
    assert(isfile(evFile),'Missing EventData: %s',evFile);
    S=load(evFile,'EventData');
    assert(isfield(S,'EventData'),'Missing EventData variable: %s',evFile);
    [EventData,audit]=QC38_FilterEventData(S.EventData,animal,good.Session);
    assert(audit.eventsKept>0,'No Good events found for %s',animal);
    save(fullfile(dst,[animal '_EventData.mat']),'EventData','-v7.3');
    fprintf('    kept %d event references across %d nodes\n',audit.eventsKept,audit.nodes);
end

previous=pwd;back=onCleanup(@()cd(previous)); %#ok<NASGU>
cd(workData);
if ~resumeEvents
    Analyze_Events_Sleep_Categories_SingleBaseline(ids, ...
        'doStim',true,'doOpto',false,'doWhisk',true,'doMovement',true, ...
        'forceRerun',true,'skipAnimalIfExists',false, ...
        'sleepMode','5s','firstProcDataStimOnly',false);

    cfg=struct();cfg.exportOnly=true;
    for name={'stim','whisk','movement'}
        Plot_Events_Sleep_Categories_SingleBaseline(name{1},ids, ...
            'useSleepCats',true,'sleepCat','Awake','savePopMeanCI',true, ...
            'saveFigs','n','combineCBV',true,'cbvCombineMode','meanOfMeans', ...
            'gfpHemi','both','cfg',cfg);
    end
else
    fprintf('[QC38] Reusing event-stage exports; skipping costly event extraction.\n');
    summaryDir=fullfile(workData,'Summary Figures and Structures');
    for file={'stim_PopulationMeanCI_Awake.mat', ...
              'whisk_PopulationMeanCI_Awake.mat', ...
              'movement_PopulationMeanCI_Awake.mat'}
        assert(isfile(fullfile(summaryDir,file{1})), ...
            'Missing earlier event export: %s. Set resumeEvents=false.',file{1});
    end
end

% Sleep transitions must be extracted afresh from the 38-session working set.
assert(exist('AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline','file')==2, ...
    ['Missing original transition extractor on MATLAB path: ' ...
    'AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline.m']);
AnalysisResults=struct();
for i=1:numel(ids)
    animal=ids{i};
    if ~any(startsWith(good.Session,animal+"_")),continue;end
    fprintf('Rebuilding sleep transitions: %s\n',animal);
    AnalysisResults=AnalyzeTransitionalAverages_FP_GRABNE_baseline_SingleBaseline( ...
        animal,'n',workData,AnalysisResults,'false');
    assert(isfield(AnalysisResults,animal) && ...
        isfield(AnalysisResults.(animal),'Transitions'), ...
        'Transitions not rebuilt for %s',animal);
end
save(fullfile(out,'QC38_Transitions_Source.mat'),'AnalysisResults','-v7.3');
trCfg=struct('savePopMeanCI',true,'exportOnly',true,'runPrePostStats',false, ...
    'useMedianFilterCBV',true,'useMedianFilterGFP',true, ...
    'useMedianFilterPupil',true,'medFiltWin',15,'cbvMode','combined','gfpMode','both');
Fig4_FP_Transition_GRAB_withStats(workData,'n',filesep,AnalysisResults,ids,'NEACh','cfg',trCfg);

R=BuildPupilQC38Inputs(workData,good,out);
save(fullfile(out,'PupilInputs_QC38.mat'),'R','-v7.3');
fprintf('Saved %s\n',fullfile(out,'PupilInputs_QC38.mat'));
end

function copyIfMissing(source,target)
if isfile(target),return;end
[ok,msg]=copyfile(source,target);
assert(ok,'Copy failed for %s: %s',source,msg);
end

function linkIfMissing(source,target)
if isfile(target),return;end
cmd=sprintf('cmd /c mklink /H "%s" "%s" >NUL',target,source);
[status,msg]=system(cmd);
assert(status==0,'Hard-link failed for %s: %s',source,msg);
end
