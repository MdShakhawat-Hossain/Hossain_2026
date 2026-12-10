function Data=BuildPupilExplanationData(parentFolder,fs)
% Standalone NEACh-cohort input construction. Does not read CBV results.
% NE and ACh are NEACh-population mean fluorescence. Pupil is the mean of
% original NEACh pupil z-diameter trial rows, matching the earlier CBV cache.
if nargin<2,fs=30;end
root=fullfile(parentFolder,'NEACh','Summary Figures and Structures');
assert(isfolder(root),'Missing NEACh means folder: %s',root);
Data=struct();Data.cfg=struct('fs',fs,'fitWindowSec',[-5 15]);Data.sources=struct();
files={ {'stim_PopulationMeanCI_Awake.mat','stim_PopulationMeanCI_All.mat'}, {'whisk_PopulationMeanCI_Awake.mat','whisk_PopulationMeanCI_All.mat'}, {'movement_PopulationMeanCI_Awake.mat','movement_PopulationMeanCI_All.mat'}, {'NEACh_PopulationMeanCI_Transition.mat','NEACh_Analysis_PopulationMeanCI_Transition.mat'} };
patterns={'stim_*PopulationMeanCI*.mat','whisk_PopulationMeanCI_*.mat','movement_PopulationMeanCI_*.mat','*_PopulationMeanCI_Transition.mat'};
for i=1:4
    path=selectFile(root,files{i},patterns{i});Data.sources.(sprintf('Source%d',i))=path;
    S=load(path);if isfield(S,'PopEventStats'),Z=S.PopEventStats;branch='panels';else,assert(isfield(S,'PopTransitionStats'),'Missing PopEventStats/PopTransitionStats in %s',path);Z=S.PopTransitionStats;branch='transitions';end
    panels=Z.(branch);names=fieldnames(panels);
    for k=1:numel(names),if ~isfield(panels.(names{k}),'time') && isfield(Z,'time'),panels.(names{k}).time=Z.time;end,end
    if i==1,keep={'Contra','Ipsi','Auditory'};elseif i==2,keep={'Whisk_2_to_5'};elseif i==3,keep={'Movement_gt10'};else,keep={'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};end
    for k=1:numel(keep)
        key=keep{k};assert(isfield(panels,key),'Missing %s in %s',key,path);Q=panels.(key);
        t=readTime(Q);assert(all(diff(t)>0) && abs(median(diff(t))-1/fs)<1e-3,'Time grid mismatch %s',key);
        NE=readMean(Q,{'GFP_NE','NE'});ACh=readMean(Q,{'GFP_ACh','ACh'});
        pupil=readTrials(Q,{'Pupil','Pupil_zDiameter','PupilZ'});
        assert(numel(NE)==numel(t)&&numel(ACh)==numel(t)&&size(pupil,2)==numel(t),'Signal/time mismatch %s',key);
        assert(all(isfinite([NE;ACh;pupil(:)])),'Non-finite NEACh pupil data in %s',key);
        y=mean(pupil,1)';[b,a]=butter(3,1/(fs/2),'low');
        D=struct('name',key,'time',t,'NE',filtfilt(b,a,NE),'ACh',filtfilt(b,a,ACh),'Pupil_NEACh',filtfilt(b,a,y),'pupilTrialCount',size(pupil,1));
        if strcmp(key,'Contra'),Data.training=D;else
            if ~isfield(Data,'transfers'),Data.transfers=struct('name',{},'data',{});end
            Data.transfers(end+1)=struct('name',key,'data',D);
        end
    end
end
assert(isfield(Data,'training')&&numel(Data.transfers)==8,'Expected Contra plus eight conditions.');
Data.independent=true;Data.populationMean=true;
Data.validationNote='Condition-held-out kernel prediction only: test-condition pupil target not used for fitting. Population means may share animals; NOT held-out-animal or event-level validation.';
end
function path=selectFile(folder,preferred,pattern)
for i=1:numel(preferred),path=fullfile(folder,preferred{i});if isfile(path),return;end,end
D=dir(fullfile(folder,pattern));assert(numel(D)==1,'Expected exactly one file matching %s in %s',pattern,folder);path=fullfile(folder,D(1).name);
end
function t=readTime(P)
for keys={'time','t','timeSec','timeVec'},fld=keys{1};if isfield(P,fld),t=double(P.(fld)(:));return;end,end
error('Explicit time vector missing.');
end
function x=readMean(P,keys)
for i=1:numel(keys)
 if ~isfield(P,keys{i}),continue;end
 v=P.(keys{i});if isstruct(v),if isfield(v,'mean'),v=v.mean;elseif isfield(v,'Mean'),v=v.Mean;else,continue;end,end
 if isnumeric(v)&&isvector(v),x=double(v(:));return;end
end
error('Missing required mean signal (%s).',strjoin(keys,','));
end
function rows=readTrials(P,keys)
for i=1:numel(keys)
 if ~isfield(P,keys{i}),continue;end
 v=P.(keys{i});if ~isstruct(v),continue;end
 for f={'rawUsed','raw','Raw','RawZ'}
  if ~isfield(v,f{1}),continue;end
  a=v.(f{1});if isnumeric(a)&&ismatrix(a)&&size(a,1)>=2&&size(a,2)>=30,rows=double(a);return;end
 end
end
error('Pupil trial rows absent; refusing to substitute another pupil measure.');
end
