function RunNEAChQC66Rebuild()
% NE/ACh 66-session sensitivity analysis: regenerates STIM/WHISK/MOVE
% event results and mean/CI exports only. No CBV fitting or model edits.
% Copy six original animal-level EventData and SingleBaseline files into
% working directories, then filter excluded trials by exact recording IDs.
% See README for the independent sleep-transition export dependency.
sourceRoot = 'D:\NEACh';
workRoot   = 'D:\NEACh_SixSessionSensitivity';
ids={'NEACh009','NEACh010','NEACh011','NEAChChR2002', ...
     'NEAChGi001','NEAChGi002'};
assert(isfolder(sourceRoot) && isfolder(workRoot),'Missing source/work root.');
assert(~strcmpi(sourceRoot,workRoot),'Work root must not equal source.');
M=QC66_ValidateWorkingSet(sourceRoot,workRoot,ids);
codeFolder=fileparts(mfilename('fullpath'));
addpath(codeFolder,'-begin');
assert(strcmpi(which('Analyze_Events_Sleep_Categories_SingleBaseline'), ...
    fullfile(codeFolder,'Analyze_Events_Sleep_Categories_SingleBaseline.m')), ...
    'QC66 patched Analyze function is not first on MATLAB path.');
assert(strcmpi(which('Plot_Events_Sleep_Categories_SingleBaseline'), ...
    fullfile(codeFolder,'Plot_Events_Sleep_Categories_SingleBaseline.m')), ...
    'QC66 patched Plot function is not first on MATLAB path.');

for i=1:numel(ids)
    id=ids{i}; src=fullfile(sourceRoot,id,'CombinedImaging');
    dst=fullfile(workRoot,id,'CombinedImaging');
    assert(isfolder(src) && isfolder(dst),'Missing animal directory %s',id);
    copyOne(src,dst,[id '_EventData.mat'],true);
    copyOne(src,dst,[id '_SingleBaseline.mat'],true);
    % Spectrograms not needed for ACh/NE/CBV population traces.
    ev=dir(fullfile(dst,'*_EventData.mat'));
    assert(numel(ev)==1,'Require exactly one cached EventData per animal: %s',id);
    % The original EventData remains a cached source; exclusions are applied
    % IN MEMORY by our patched analyzer before any trial is extracted.
    E=load(fullfile(dst,ev(1).name),'EventData');
    assert(isfield(E,'EventData'),'Missing EventData variable in %s',ev(1).name);
    [~, audit]=QC66_FilterEventData(E.EventData,id);
    fprintf('SOURCE CHECK %s: %d excluded cached event columns in %d nodes.\n', ...
        id,audit.removedColumns,audit.affectedNodes);
    if any(startsWith(string(M.Session(M.Decision=="EXCLUDE")),id+"_"))
        assert(audit.removedColumns>0, ...
            'No excluded events found for %s in cached EventData: stop for inspection.',id);
    end
end

previous=pwd; c=onCleanup(@()cd(previous)); %#ok<NASGU>
cd(workRoot);
fprintf('\nRe-extracting all NE/ACh event categories from filtered EventData.\n');
Analyze_Events_Sleep_Categories_SingleBaseline(ids, ...
    'doStim',true,'doOpto',false,'doWhisk',true,'doMovement',true, ...
    'forceRerun',true,'skipAnimalIfExists',false, ...
    'sleepMode','5s','firstProcDataStimOnly',false);

cfg=struct(); cfg.exportOnly=true;
for name={'stim','whisk','movement'}
    typ=name{1};
    Plot_Events_Sleep_Categories_SingleBaseline(typ,ids, ...
        'useSleepCats',true,'sleepCat','Awake', ...
        'savePopMeanCI',true,'saveFigs','n', ...
        'combineCBV',true,'cbvCombineMode','meanOfMeans', ...
        'gfpHemi','both','cfg',cfg);
end

out=fullfile(workRoot,'Summary Figures and Structures');
files={'stim_PopulationMeanCI_Awake.mat', ...
       'whisk_PopulationMeanCI_Awake.mat', ...
       'movement_PopulationMeanCI_Awake.mat'};
for ii=1:numel(files)
    fp=fullfile(out,files{ii});assert(isfile(fp),'Missing regenerated export %s',fp);
    A=load(fp,'PopEventStats');
    assert(isfield(A,'PopEventStats'),'Missing PopEventStats in %s',fp);
    names=fieldnames(A.PopEventStats.panels);
    fprintf('QC66 export %s: %s\n',files{ii},strjoin(names,', '));
    for k=1:numel(names)
        panel=A.PopEventStats.panels.(names{k});
        if isfield(panel,'GFP_ACh') && isfield(panel.GFP_ACh,'rawUsed')
            fprintf('  %s retained ACh trial rows: %d\n', ...
                names{k},size(panel.GFP_ACh.rawUsed,1));
        end
    end
end
fprintf('\nDONE: three QC66 event exports regenerated in %s\n',out);
fprintf('NEXT: regenerate transition export separately before full 9-condition CBV model.\n');
end

function copyOne(sourceDir,targetDir,fn,required)
src=fullfile(sourceDir,fn);dst=fullfile(targetDir,fn);
if ~isfile(src)
    if required,error('Required source cache missing: %s',src);end
    return
end
if isfile(dst)
    % Don't silently reuse a possibly stale working cache.
    ds=dir(src);dd=dir(dst);
    assert(ds.bytes==dd.bytes, ...
        'Working cache differs from source; use a clean working folder: %s',dst);
    return
end
[ok,msg]=copyfile(src,dst);
assert(ok,'Could not copy %s: %s',src,msg);
end
