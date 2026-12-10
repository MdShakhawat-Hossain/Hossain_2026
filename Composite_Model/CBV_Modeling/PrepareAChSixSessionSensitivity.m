function PrepareAChSixSessionSensitivity(rootDir, workDir)
% PrepareAChSixSessionSensitivity  Non-destructive session-matched exclusion.
% MATLAB R2023b. Read-only original data. Does NOT refit models or edit exports.
% Copies retained per-session ProcData/RawData/FiberData/etc. to an isolated tree.
% Excludes the entire recording stem (ACh, NE, CBV, pupil, related files).
%
% Usage:
%   PrepareAChSixSessionSensitivity
%   PrepareAChSixSessionSensitivity('D:\NEACh','D:\NEACh_SixSessionSensitivity')
%
% IMPORTANT: Existing population-mean exports and event-result caches cannot
% be filtered safely without their recording-level provenance. They MUST be
% REGENERATED from the retained session files in the NEW workDir.
% Do NOT run the existing CBV fitter on unchanged old exports/cache.

if nargin < 1 || isempty(rootDir), rootDir='D:\NEACh'; end
if nargin < 2 || isempty(workDir), workDir='D:\NEACh_SixSessionSensitivity'; end
rootDir=char(rootDir); workDir=char(workDir);
assert(isfolder(rootDir),'Original NEACh root not found: %s',rootDir);
assert(~strcmpi(stripTrailing(rootDir),stripTrailing(workDir)), ...
    'workDir must NOT be the original data folder.');

ids={'NEACh009','NEACh010','NEACh011','NEAChChR2002','NEAChGi001','NEAChGi002'};
ex={...
 'NEACh009_231128_11_38_39',...
 'NEACh011_240102_10_22_45',...
 'NEACh011_240123_11_20_47',...
 'NEAChChR2002_240212_09_48_39',...
 'NEACh010_240129_11_44_10',...
 'NEAChGi002_231006_11_24_16'};
assert(numel(unique(ex))==6,'Expected six distinct excluded sessions.');
if ~isfolder(workDir),mkdir(workDir);end
% Never merge with prior analysis: stale session copies may persist.
marker=fullfile(workDir,'00_SensitivityFileManifest.csv');
assert(~isfile(marker), ['Output already contains a prior file manifest: %s. ' ...
 'Use a NEW empty output folder to avoid stale files.'],marker);

AllAnimal={};AllSession={};AllDecision={};AllSource={};AllDestination={};AllCompanions=zeros(0,1);
fileSource={};fileDest={};fileDecision={};
for a=1:numel(ids)
    id=ids{a}; inDir=fullfile(rootDir,id,'CombinedImaging');
    assert(isfolder(inDir),'Missing CombinedImaging: %s',inDir);
    proc=dir(fullfile(inDir,[id '_*_ProcData.mat']));
    assert(~isempty(proc),'No ProcData files for %s',id);
    [~,idx]=sort({proc.name});proc=proc(idx);
    outDir=fullfile(workDir,id,'CombinedImaging');
    if ~isfolder(outDir),mkdir(outDir);end
    for j=1:numel(proc)
        name=proc(j).name;
        stem=regexprep(name,'_ProcData\.mat$','');
        assert(~strcmp(stem,name),'Unexpected ProcData name %s',name);
        assert(~isempty(regexp(stem,['^' regexptranslate('escape',id) '_\d{6}_\d{2}_\d{2}_\d{2}$'],'once')), ...
            'Unexpected session filename: %s',name);
        isExcluded=ismember(stem,ex);
        if isExcluded,decision='EXCLUDE';else,decision='KEEP';end
        companions=dir(fullfile(inDir,[stem '_*']));
        companions=companions(~[companions.isdir]);
        % Include only files belonging to EXACT session stem, with underscore.
        nCopied=0;
        for k=1:numel(companions)
            f=companions(k).name;
            src=fullfile(inDir,f);dst=fullfile(outDir,f);
            fileSource{end+1,1}=src; %#ok<AGROW>
            fileDest{end+1,1}=dst; %#ok<AGROW>
            fileDecision{end+1,1}=decision; %#ok<AGROW>
            if ~isExcluded
                assert(~isfile(dst),'Refusing overwrite in working copy: %s',dst);
                [ok,msg]=copyfile(src,dst);
                assert(ok,'Copy failed (%s): %s',src,msg);
                nCopied=nCopied+1;
            end
        end
        if ~isExcluded
            assert(isfile(fullfile(outDir,name)), ...
                'Retained ProcData not copied: %s',name);
        end
        AllAnimal{end+1,1}=id; %#ok<AGROW>
        AllSession{end+1,1}=stem; %#ok<AGROW>
        AllDecision{end+1,1}=decision; %#ok<AGROW>
        AllSource{end+1,1}=fullfile(inDir,name); %#ok<AGROW>
        AllDestination{end+1,1}=fullfile(outDir,name); %#ok<AGROW>
        AllCompanions(end+1,1)=nCopied; %#ok<AGROW>
        fprintf('%-7s  %-39s  %d matching files copied\n',decision,stem,nCopied);
    end
end
nKeep=sum(strcmp(AllDecision,'KEEP'));nExclude=sum(strcmp(AllDecision,'EXCLUDE'));
assert(nExclude==6,'Expected to locate six excluded ProcData sessions; found %d.',nExclude);
assert(nKeep+nExclude==numel(AllSession),'Session accounting failed.');
% This cohort was previously inventoried as 72 sessions; insist on a match.
assert(numel(AllSession)==72,'Expected exactly 72 sessions, found %d. Investigate before reprocessing.',numel(AllSession));
T=table(AllAnimal,AllSession,AllDecision,AllSource,AllDestination,AllCompanions, ...
 'VariableNames',{'Animal','Session','Decision','SourceProcData','WorkingProcData','FilesCopied'});
F=table(fileSource,fileDest,fileDecision,'VariableNames',{'SourceFile','WorkingFile','Decision'});
writetable(T,fullfile(workDir,'01_SessionInclusion.csv'));
writetable(F,marker);
% Post-copy verification: excluded recording stems MUST have no companion.
for i=1:numel(ex)
    tok=regexp(ex{i},'^(.*?)_\d{6}_','tokens','once'); id=tok{1};
    found=dir(fullfile(workDir,id,'CombinedImaging',[ex{i} '_*']));
    assert(isempty(found),'Excluded files remain in work tree for %s',ex{i});
end
fprintf('\nPASS: %d kept, %d excluded. Original data untouched.\n',nKeep,nExclude);
fprintf('Working recordings: %s\n',workDir);
fprintf(['STOP: Now re-extract all event categories and regenerate NEACh ' ...
    'population exports from the WORKING recordings only. ' ...
    'Do NOT use the old NEACh *_results*.mat or *_PopulationMeanCI*.mat caches.\n']);
end

function x=stripTrailing(x)
x=regexprep(x,'[\\/]+$','');
end
