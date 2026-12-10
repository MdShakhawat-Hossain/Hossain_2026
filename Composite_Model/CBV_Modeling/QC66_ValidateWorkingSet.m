function M = QC66_ValidateWorkingSet(sourceRoot,workRoot,ids)
% Validate against ACTUAL ProcData filenames, independent of CSV headers.
% Throws on missing retained records, unexpected records or wrong exclusions.
excluded = string({ ...
 'NEACh009_231128_11_38_39', ...
 'NEACh010_240129_11_44_10', ...
 'NEACh011_240102_10_22_45', ...
 'NEACh011_240123_11_20_47', ...
 'NEAChChR2002_240212_09_48_39', ...
 'NEAChGi002_231006_11_24_16'});
assert(isfolder(sourceRoot),'Missing original source root: %s',sourceRoot);
assert(isfolder(workRoot),'Missing filtered root: %s',workRoot);
assert(~strcmpi(sourceRoot,workRoot),'Source and working roots cannot match.');
orig = strings(0,1); kept = strings(0,1);
for i = 1:numel(ids)
    origDir = fullfile(sourceRoot,ids{i},'CombinedImaging');
    workDir = fullfile(workRoot,ids{i},'CombinedImaging');
    assert(isfolder(origDir) && isfolder(workDir), ...
        'Missing animal CombinedImaging directory for %s',ids{i});
    x = dir(fullfile(origDir,[ids{i} '_*_ProcData.mat']));
    y = dir(fullfile(workDir,[ids{i} '_*_ProcData.mat']));
    sx = erase(string({x.name})','_ProcData.mat');
    sy = erase(string({y.name})','_ProcData.mat');
    assert(numel(unique(sx))==numel(sx) && numel(unique(sy))==numel(sy), ...
        'Duplicate recording IDs for %s',ids{i});
    orig = [orig; sx]; %#ok<AGROW>
    kept = [kept; sy]; %#ok<AGROW>
    fprintf('  %-14s original=%2d retained=%2d\n',ids{i},numel(sx),numel(sy));
end
assert(numel(orig)==72,'Expected 72 source ProcData recordings, found %d.',numel(orig));
assert(numel(kept)==66,'Expected 66 retained ProcData recordings, found %d.',numel(kept));
assert(all(ismember(kept,orig)),'Working tree contains session(s) absent from original data.');
missing=setdiff(orig,kept);
assert(numel(missing)==6 && isequal(sort(missing),sort(excluded(:))), ...
    'The six excluded sessions do not match the exact approved list.');
assert(~any(ismember(kept,excluded)),'Excluded session found in working data.');
M=table(orig,repmat("KEEP",numel(orig),1), ...
    'VariableNames',{'Session','Decision'});
M.Decision(ismember(M.Session,excluded))="EXCLUDE";
assert(nnz(M.Decision=="KEEP")==66 && nnz(M.Decision=="EXCLUDE")==6);
% Supplementary audit written separately; do not overwrite prior manifests.
auditPath=fullfile(workRoot,'QC66_ValidatedSessions.csv');
writetable(M,auditPath);
fprintf('PASS: 72 source, 66 retained, six exact exclusions. Audit: %s\n',auditPath);
end
