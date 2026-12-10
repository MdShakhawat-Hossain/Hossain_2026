function Merged = Merge_LCOpto_Blinded_Results(root)
% Merge EXISTING blinded extraction outputs for 14 mice + NEACh061.
% No raw EventData/ProcData re-extraction; original MAT files are untouched.
% Run from experiment root, or supply root as an argument.
if nargin < 1 || isempty(root), root = pwd; end
sourceFiles = { ...
    fullfile(root,'LCOpto_Blinded_Analysis','LCOpto_BlindedResults.mat'), ...
    fullfile(root,'LCOpto_Blinded_Analysis_NEACh061','LCOpto_BlindedResults.mat')};
allIDs = {'NEACh061','NEACh065','NEACh066','NEACh067','NEACh075', ...
          'NEACh076','NEACh077','NEACh078','NEACh079','NEACh080', ...
          'NEACh081','NEACh083','NEACh084','NEACh091','NEACh092'};
outputDir = fullfile(root,'LCOpto_Blinded_Analysis_All15');
outputFile = fullfile(outputDir,'LCOpto_BlindedResults.mat');
if isfile(outputFile)
    error('Merged output already exists. Refusing to overwrite: %s',outputFile);
end
animals = struct(); Inventory = table(); Features = table();
sourcePath = strings(0,1); mouseID = strings(0,1);
for i=1:numel(sourceFiles)
    f = sourceFiles{i};
    if ~isfile(f), error('Missing source MAT: %s',f); end
    tmp = load(f,'Results');
    if ~isfield(tmp,'Results') || ~isfield(tmp.Results,'animals')
        error('Missing Results.animals in %s',f);
    end
    R = tmp.Results;
    these = fieldnames(R.animals);
    for k=1:numel(these)
        id = these{k};
        if ~ismember(id,allIDs)
            error('Unexpected animal %s in source %s',id,f);
        end
        if isfield(animals,id)
            error('Duplicate animal %s across sources. No silent overwriting.',id);
        end
        a = R.animals.(id);
        required = {'eventKeys','state','time','traces'};
        for j=1:numel(required)
            if ~isfield(a,required{j})
                error('Mouse %s has no %s; recheck source extraction settings.',id,required{j});
            end
        end
        if numel(a.eventKeys) ~= numel(a.state)
            error('Event/state count mismatch for %s.',id);
        end
        animals.(id) = a;
        mouseID(end+1,1) = string(id); %#ok<AGROW>
        sourcePath(end+1,1) = string(f); %#ok<AGROW>
    end
    if isfield(R,'inventory') && istable(R.inventory)
        if isempty(Inventory), Inventory=R.inventory;
        else, Inventory=[Inventory;R.inventory]; end %#ok<AGROW>
    end
    if isfield(R,'features') && istable(R.features)
        if isempty(Features), Features=R.features;
        else, Features=[Features;R.features]; end %#ok<AGROW>
    end
end
missing = setdiff(allIDs,fieldnames(animals));
if ~isempty(missing), error('Merged source is missing mice: %s',strjoin(missing,', '));end
if numel(fieldnames(animals))~=numel(allIDs)
    error('Expected %d mice, found %d.',numel(allIDs),numel(fieldnames(animals)));
end
% Preserve each animal struct exactly. The settings field documents the merge.
Results = struct();
Results.animals=animals;
Results.inventory=Inventory;
Results.features=Features;
Results.settings=struct('operation','merge_existing_blinded_results', ...
    'sourceFiles',{sourceFiles},'cohortIDs',{allIDs},'reextracted',false);
MergeAudit=table(mouseID,sourcePath,'VariableNames',{'Mouse','OriginalMAT'});
if ~isfolder(outputDir),mkdir(outputDir);end
save(outputFile,'Results','MergeAudit','-v7.3');
writetable(MergeAudit,fullfile(outputDir,'Merge_SourceAudit.csv'));
if ~isempty(Inventory),writetable(Inventory,fullfile(outputDir,'Opto_EventInventory.csv'));end
if ~isempty(Features),writetable(Features,fullfile(outputDir,'Opto_BlindedResponseFeatures.csv'));end
Merged=struct('outputFile',outputFile,'nMice',numel(fieldnames(animals)), ...
    'audit',MergeAudit);
fprintf('Merged %d mice into %s (no source re-extraction)\n',Merged.nMice,outputFile);
end
