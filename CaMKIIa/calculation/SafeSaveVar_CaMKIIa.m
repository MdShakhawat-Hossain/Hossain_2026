function SafeSaveVar_CaMKIIa(fileName,varName,value,fmt,backupExisting)
% SafeSaveVar_CaMKIIa
%
% Crash-safe MAT save of ONE variable.
%   1) write to a temporary file next to the target
%   2) verify the variable really is in the temporary file
%      (-v7 silently skips variables >2 GB; if that happens it is rewritten
%       as -v7.3 automatically)
%   3) optionally keep the previous file as *_backup_<timestamp>.mat
%   4) move the temporary file over the target
% The existing file is therefore never left half-written or deleted early.
%
% fmt: '-v7' (fast, <2 GB per variable) or '-v7.3'.

if nargin < 4 || isempty(fmt), fmt = '-v7.3'; end
if nargin < 5 || isempty(backupExisting), backupExisting = false; end

[p,n,~] = fileparts(fileName);
if isempty(p), p = pwd; end
if ~isfolder(p), mkdir(p); end
tmpFile = fullfile(p,[n '_tmp_writing.mat']);
if isfile(tmpFile), delete(tmpFile); end

S = struct();
S.(varName) = value;

save(tmpFile,'-struct','S',fmt);
ok = hasVar(tmpFile,varName);

if ~ok && ~strcmp(fmt,'-v7.3')
    if isfile(tmpFile), delete(tmpFile); end
    save(tmpFile,'-struct','S','-v7.3');
    ok = hasVar(tmpFile,varName);
end
if ~ok
    if isfile(tmpFile), delete(tmpFile); end
    error('SafeSaveVar:WriteFailed', ...
        'Could not verify variable "%s" in temporary file for %s. Existing file left untouched.', ...
        varName,fileName);
end

if backupExisting && isfile(fileName)
    bk = fullfile(p,sprintf('%s_backup_%s.mat',n,datestr(now,'yyyymmdd_HHMMSS')));
    movefile(fileName,bk,'f');
    fprintf('Backed up previous cache to %s\n',bk);
end
movefile(tmpFile,fileName,'f');
end

function tf = hasVar(fileName,varName)
tf = false;
if ~isfile(fileName), return; end
info = whos('-file',fileName);
tf = any(strcmp({info.name},varName));
end
