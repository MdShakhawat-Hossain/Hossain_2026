function R = BuildPupilQC38Inputs(workData,good,outputDir)
% Assemble the nine condition means from newly rebuilt Good-only exports.
keys={'Contra','Ipsi','Auditory','Whisk_2_to_5','Movement_gt10', ...
      'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
srcDir=fullfile(workData,'Summary Figures and Structures');
files=[repmat({'stim_PopulationMeanCI_Awake.mat'},1,3), ...
       {'whisk_PopulationMeanCI_Awake.mat','movement_PopulationMeanCI_Awake.mat'}, ...
       repmat({'NEACh_PopulationMeanCI_Transition.mat'},1,4)];
assert(numel(keys)==numel(files));

R=struct();R.zeroDelay=true;
R.cfg=struct('fs',30,'kernelLengthSec',15,'fitWindowSec',[-5 15]);
R.cfg.cohort='QC38 Good pupil sessions only';
R.cfg.provenance='Rebuilt events from filtered session-level EventData and retained ProcData';
R.sourceSessions=good.Session;
R.sourceAnimals=unique(extractBefore(good.Session,'_'),'stable');
R.transfers=struct('name',{},'data',{});
rows=cell(numel(keys),9);
for k=1:numel(keys)
    filename=fullfile(srcDir,files{k});
    assert(isfile(filename),'Missing Good-only export %s',filename);
    S=load(filename);
    if isfield(S,'PopEventStats')
        P=S.PopEventStats.panels;
        assert(isfield(P,keys{k}),'Missing panel %s in %s',keys{k},filename);
        panel=P.(keys{k});
    elseif isfield(S,'PopTransitionStats')
        Z=S.PopTransitionStats;P=Z.transitions;
        assert(isfield(P,keys{k}),'Missing transition %s in %s',keys{k},filename);
        panel=P.(keys{k});
        if ~isfield(panel,'time') && isfield(Z,'time'),panel.time=Z.time;end
    else
        error('Unknown export type: %s',filename);
    end
    assert(isfield(panel,'time') && ~isempty(panel.time), ...
        'No explicit time axis in %s',keys{k});
    D=struct();D.name=keys{k};D.time=double(panel.time(:));D.Fs=30;
    assert(abs(median(diff(D.time))-1/30)<1e-3,'Sampling grid mismatch: %s',keys{k});
    [D.NE,nNE]   = readSignal(panel,'GFP_NE');
    [D.ACh,nACh] = readSignal(panel,'GFP_ACh');
    [D.Pupil_NEACh,nPupil] = readSignal(panel,'Pupil');
    D.Pupil=D.Pupil_NEACh;
    assert(all([numel(D.NE),numel(D.ACh),numel(D.Pupil)]==numel(D.time)), ...
        'Signal length mismatch: %s',keys{k});
    assert(all(isfinite(D.NE)) && all(isfinite(D.ACh)) && all(isfinite(D.Pupil)), ...
        'Nonfinite population means: %s',keys{k});
    assert(all([nNE,nACh,nPupil]>0),'Missing trial rows in %s',keys{k});
    D.sourceFile=filename;
    if k==1,R.training=D;
    else,R.transfers(end+1)=struct('name',keys{k},'data',D);end %#ok<AGROW>
    rows(k,:)={keys{k},nNE,nACh,nPupil, ...
        numel(unique(good.Session)),numel(unique(extractBefore(good.Session,'_'))), ...
        numel(D.time),false,filename};
    fprintf('%-18s NE=%5d ACh=%5d pupil=%5d trial rows\n',keys{k},nNE,nACh,nPupil);
end
R.validationNote=['Signal-specific trial totals are recorded. These exports do not ' ...
    'prove identical event columns across modalities; they do use the same Good ' ...
    'recording whitelist and event categories.'];
Audit=cell2table(rows,'VariableNames',{'Condition','NE_TrialRows','ACh_TrialRows', ...
    'Pupil_TrialRows','GoodSessionsInWhitelist','GoodMiceInWhitelist', ...
    'SamplesPerTrace','IdenticalEventsProven','ExportFile'});
writetable(Audit,fullfile(outputDir,'ConditionEventCounts.csv'));
R.audit=Audit;
end

function [x,n]=readSignal(panel,key)
assert(isfield(panel,key),'Missing %s export field.',key);
S=panel.(key);
assert(isstruct(S) && isfield(S,'rawUsed') && ~isempty(S.rawUsed), ...
    'Missing %s.rawUsed. Source event trials must be preserved.',key);
M=double(S.rawUsed);
assert(ismatrix(M),'Invalid event matrix for %s',key);
n=size(M,1);
assert(n>0,'No trial rows for %s',key);
% Use the exported mean when available: it includes original preprocessing.
assert(isfield(S,'mean') && ~isempty(S.mean),'Missing mean for %s.',key);
x=double(S.mean(:));
assert(numel(x)==size(M,2),'Mean and rawUsed widths differ for %s.',key);
end
