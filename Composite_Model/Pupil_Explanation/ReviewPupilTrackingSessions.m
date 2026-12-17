function ReviewPupilTrackingSessions()
% Manual review of original NEACh pupil recordings.

rootFolder = 'D:\NEACh';
outputFile = fullfile(rootFolder,'PupilTracking_ManualQC.csv');

% Review only the 72 sessions in the original modeling cohort.
scriptFolder = fileparts(mfilename('fullpath'));
manifest = readtable(fullfile(scriptFolder,'Original72_SessionInventory.csv'), ...
    'Delimiter',',','ReadVariableNames',true,'TextType','string');
assert(height(manifest)==72,'Expected exactly 72 original sessions.');

animals = ["NEACh009","NEACh010","NEACh011", ...
    "NEAChChR2002","NEAChGi001","NEAChGi002"];
assert(all(ismember(manifest.Animal,animals)), ...
    'Manifest contains an animal outside the selected six.');

paths = strings(height(manifest),1);
for i = 1:height(manifest)
    paths(i) = fullfile(rootFolder,manifest.Animal(i), ...
        'CombinedImaging',manifest.FileName(i));
    assert(isfile(paths(i)), 'Missing original session: %s',paths(i));
end
assert(numel(unique(paths))==72,'Duplicate session in manifest.');

% The manifest preserves the exact original 72-session selection and order.
files = struct('folder',cell(72,1),'name',cell(72,1));
for i = 1:72
    [files(i).folder,base,ext] = fileparts(char(paths(i)));
    files(i).name = [base ext];
end

if isfile(outputFile)
    rawQC = readtable(outputFile,'Delimiter',',', ...
        'ReadVariableNames',true,'TextType','string');
    expected = {'Session','File','Decision','Comment'};
    assert(isequal(rawQC.Properties.VariableNames,expected), ...
        ['QC CSV columns are not Session, File, Decision, Comment. ' ...
         'Existing file was not changed.']);
    [QC,needsConversion] = normalizeQC(rawQC,manifest,paths);
    if needsConversion
        backupFile = fullfile(rootFolder, ...
            ['PupilTracking_ManualQC_backup_' datestr(now,'yyyymmdd_HHMMSS') '.csv']);
        copyfile(outputFile,backupFile);
        fprintf('Existing QC backed up: %s\n',backupFile);
        writetable(QC,outputFile);
    end
else
    QC = table(strings(0,1),strings(0,1),strings(0,1),strings(0,1), ...
        'VariableNames',{'Session','File','Decision','Comment'});
end

fig = figure('Visible','on','Color','w','Units','inches', ...
    'Position',[1 1 11 8.5], 'PaperUnits','inches', ...
    'PaperSize',[11 8.5], 'PaperPosition',[0 0 11 8.5]);

for i = 1:numel(files)
    path = fullfile(files(i).folder,files(i).name);
    [~,session] = fileparts(path);
    session = erase(string(session),'_ProcData');
    existing = find(strcmpi(QC.Session,session) | ...
        strcmpi(QC.File,string(path)),1);
    if ~isempty(existing) && any(strcmpi(QC.Decision(existing),["Good","Bad","Unsure"]))
        continue
    end

    try
        S = load(path,'ProcData');
        if ~isfield(S,'ProcData') || ~isfield(S.ProcData,'data') || ...
                ~isfield(S.ProcData.data,'Pupil') || ...
                ~isfield(S.ProcData.data.Pupil,'zDiameter')
            warning('Missing Pupil.zDiameter: %s',session);
            pupil = NaN;
        else
            pupil = double(S.ProcData.data.Pupil.zDiameter(:));
        end
        fs = 30;
        if isfield(S.ProcData,'notes') && isfield(S.ProcData.notes,'dsFs') && ...
                isnumeric(S.ProcData.notes.dsFs) && isscalar(S.ProcData.notes.dsFs) && ...
                S.ProcData.notes.dsFs > 0
            fs = double(S.ProcData.notes.dsFs);
        end
        t = (0:numel(pupil)-1)'/fs;
        labels = findSleepLabels(files(i).folder,session);
    catch ME
        warning('Cannot read %s: %s',session,ME.message);
        pupil = NaN; t = 0; labels = strings(0,1);
    end

    clf(fig);
    tl = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
    ax1 = nexttile(tl,1);
    plot(ax1,t,pupil,'Color',[0.15 0.15 0.15],'LineWidth',0.8);
    ylabel(ax1,'Pupil z-diameter');
    title(ax1,sprintf('%d / %d   %s',i,numel(files),char(session)), ...
        'Interpreter','none');
    xlim(ax1,[0 max(1,max(t))]);
    ax1.XMinorTick = 'on'; box(ax1,'off');

    ax2 = nexttile(tl,2);
    showSleepBar(ax2,labels,max(t));
    xlabel(ax2,'Time (s)');
    title(ax2,'Sleep score (5-s bins)');
    xlim(ax2,[0 max(1,max(t))]);
    ax2.XMinorTick = 'on';
    linkaxes([ax1 ax2],'x');
    drawnow;

    fprintf('\n[%d/%d] %s\n',i,numel(files),session);
    fprintf('  G = Good | B = Bad | U = Unsure | S = Skip | Q = Quit\n');
    while true
        response = upper(strtrim(input('Decision: ','s')));
        if ismember(response,{'G','B','U','S','Q'}), break; end
    end
    if strcmp(response,'Q'), break; end
    if strcmp(response,'S'), continue; end

    names = containers.Map({'G','B','U'},{'Good','Bad','Unsure'});
    decision = string(names(response));
    comment = string(input('Optional comment (Enter to leave blank): ','s'));
    if isempty(existing)
        QC(end+1,:) = {session,string(path),decision,comment};
    else
        QC.Session(existing) = session;
        QC.File(existing) = string(path);
        QC.Decision(existing) = decision;
        QC.Comment(existing) = comment;
    end
    writetable(QC,outputFile);
    fprintf('Saved %s: %s\n',session,decision);
end

fprintf('\nQC decisions saved in:\n%s\n',outputFile);
end

function [QC,converted] = normalizeQC(T,manifest,paths)
% Read named or headerless QC tables without losing previous decisions.
vars = string(T.Properties.VariableNames);
canonical = ["Session","File","Decision","Comment"];
converted = ~isequal(vars,canonical);

if all(startsWith(vars,"Var")) && height(T)>0
    firstRow = strings(1,width(T));
    for c = 1:width(T)
        v = string(T.(char(vars(c))));
        firstRow(c) = strtrim(v(1));
    end
    headerHits = sum(ismember(lower(firstRow), ...
        lower([canonical,"SessionID","SessionName","FilePath", ...
               "Status","Classification","Rating","Comments","Notes"])));
    if headerHits>=2
        for c = 1:width(T)
            if ismember(lower(firstRow(c)),lower([canonical,"SessionID", ...
                    "SessionName","FilePath","Path","Status", ...
                    "Classification","Rating","Comments","Notes"]))
                vars(c) = firstRow(c);
            end
        end
        T.Properties.VariableNames = matlab.lang.makeUniqueStrings( ...
            matlab.lang.makeValidName(cellstr(vars)));
        T(1,:) = [];
    end
end

session = getColumn(T,["Session","SessionID","SessionName","Recording","FileName"]);
file = getColumn(T,["File","FilePath","Path","ProcDataPath","FullPath"]);
decision = getColumn(T,["Decision","QC","Status","Classification","Rating"]);
comment = getColumn(T,["Comment","Comments","Notes","Reason"]);

% Older exports may have no usable header (Var1, Var2, ...).
if all(ismissing(decision)) && height(T)>0
    [session,file,decision,comment] = inferHeaderlessQC(T,manifest);
end

n = height(T);
if n>0 && all(ismissing(session)) && all(ismissing(file))
    error(['Cannot identify the session column in the old QC CSV. ' ...
        'The original file was not modified.']);
end
if n>0 && all(ismissing(decision))
    error(['Cannot identify the decision column in the old QC CSV. ' ...
        'The original file was not modified.']);
end

for j = 1:n
    if (ismissing(session(j)) || strlength(session(j))==0) && ...
            ~ismissing(file(j)) && strlength(file(j))>0
        [~,base] = fileparts(char(file(j)));
        session(j) = erase(string(base),'_ProcData');
    end
    if ~ismissing(session(j)) && strlength(session(j))>0
        [~,base] = fileparts(char(session(j)));
        session(j) = erase(string(base),'_ProcData');
    end
    if ismissing(file(j)) || strlength(file(j))==0
        manifestSession = erase(string(manifest.FileName),'_ProcData.mat');
        k = find(strcmpi(manifestSession,session(j)),1);
        if ~isempty(k), file(j) = paths(k); end
    end
end

session(ismissing(session)) = "";
file(ismissing(file)) = "";
decision(ismissing(decision)) = "";
comment(ismissing(comment)) = "";

% Never silently lose or reinterpret completed reviews.
for j = 1:n
    d = upper(strtrim(decision(j)));
    if any(d==["G","GOOD","PASS","ACCEPT"])
        decision(j) = "Good";
    elseif any(d==["B","BAD","FAIL","REJECT"])
        decision(j) = "Bad";
    elseif any(d==["U","UNSURE","UNCERTAIN","REVIEW"])
        decision(j) = "Unsure";
    elseif any(d==["S","SKIP","", "Q","QUIT"])
        % Preserve incomplete rows but do not mark them reviewed.
    else
        error('Unrecognized QC decision on row %d: %s. CSV unchanged.',j,d);
    end
    if strlength(session(j))==0 && strlength(file(j))==0
        error('Missing session and path on QC row %d. CSV unchanged.',j);
    end
end
QC = table(session,file,decision,comment, ...
    'VariableNames',cellstr(canonical));
end

function [session,file,decision,comment] = inferHeaderlessQC(T,manifest)
% Use values, not guessed positions, to identify old column layout.
n = height(T);
p = width(T);
values = strings(n,p);
for c = 1:p
    v = string(T.(T.Properties.VariableNames{c}));
    values(:,c) = strtrim(v(:));
end

valid = ["G","B","U","GOOD","BAD","UNSURE", ...
         "PASS","FAIL","ACCEPT","REJECT","UNCERTAIN","REVIEW"];
score = zeros(1,p);
for c = 1:p
    v = upper(values(:,c));
    nonblank = ~ismissing(v) & strlength(v)>0;
    score(c) = sum(ismember(v(nonblank),valid));
end
best = find(score==max(score) & score>0);
if numel(best)~=1
    showUnknownCSV(T);
    error(['Cannot uniquely identify a Good/Bad/Unsure column in the old QC CSV. ' ...
        'No file was changed.']);
end
decision = values(:,best);

manifestIDs = erase(string(manifest.FileName),'_ProcData.mat');
manifestIDs = lower(manifestIDs);
session = strings(n,1);
file = strings(n,1);
comment = strings(n,1);
for r = 1:n
    hits = strings(0,1);
    for c = 1:p
        if c==best || ismissing(values(r,c)), continue; end
        val = values(r,c);
        % Extract an exact recording identifier from either a path or name.
        m = regexp(char(val), ...
            'NEACh(?:ChR|Gi)?[0-9]+_[0-9]{6}_[0-9]{2}_[0-9]{2}_[0-9]{2}', ...
            'match','once','ignorecase');
        if ~isempty(m) && any(strcmpi(string(m),manifestIDs))
            hits(end+1,1) = string(m); %#ok<AGROW>
            if contains(val,'.mat','IgnoreCase',true) && ...
                    contains(val, '\')
                file(r) = val;
            end
        end
    end
    hits = unique(hits,'stable');
    if numel(hits)~=1
        showUnknownCSV(T);
        error('Cannot uniquely match QC CSV row %d to the 72 sessions. CSV unchanged.',r);
    end
    session(r) = hits(1);
end
end

function showUnknownCSV(T)
fprintf('\nExisting QC CSV fields: %s\n', ...
    strjoin(string(T.Properties.VariableNames),', '));
disp('First rows of existing file (for diagnosis; no changes made):');
disp(T(1:min(5,height(T)),:));
end

function result = getColumn(T,names)
vars = string(T.Properties.VariableNames);
result = strings(height(T),1);
result(:) = missing;
for j = 1:numel(names)
    idx = find(strcmpi(vars,names(j)),1);
    if ~isempty(idx)
        result = string(T.(char(vars(idx))));
        result = result(:);
        return
    end
end
end

function labels = findSleepLabels(folder,session)
labels = strings(0,1);
scoringFiles = dir(fullfile(folder,'*_Manual_ScoringResults.mat'));
if isempty(scoringFiles)
    scoringFiles = dir(fullfile(fileparts(folder),'*_Manual_ScoringResults.mat'));
end
if isempty(scoringFiles)
    return
end
S = load(fullfile(scoringFiles(1).folder,scoringFiles(1).name),'ScoringResults');
if ~isfield(S,'ScoringResults'), return; end
R = S.ScoringResults;
if ~isfield(R,'fileIDs') || ~isfield(R,'labels'), return; end
parts = split(session,'_');
if numel(parts) < 2, return; end
fileID = join(parts(2:end),'_');
ids = string(R.fileIDs);
k = find(ids == fileID | ids == session,1);
if isempty(k), return; end
if iscell(R.labels)
    labels = string(R.labels{k});
else
    labels = string(R.labels(k));
end
labels = labels(:);
end

function showSleepBar(ax,labels,duration)
if isempty(labels)
    text(ax,0.5,0.5,'Sleep scoring not found','Units','normalized', ...
        'HorizontalAlignment','center');
    ylim(ax,[0 1]); yticks(ax,[]); return
end
state = zeros(numel(labels),1);
state(strcmpi(labels,'Not Sleep') | strcmpi(labels,'Awake') | strcmpi(labels,'Wake')) = 1;
state(strcmpi(labels,'NREM Sleep')) = 2;
state(strcmpi(labels,'REM Sleep')) = 3;
state(strcmpi(labels,'NREM')) = 2;
state(strcmpi(labels,'REM')) = 3;
imagesc(ax,[0 numel(state)*5],[0 1],state');
set(ax,'YDir','normal','YTick',[],'TickDir','out');
awakeColor = [0 64 64]/255;
nremColor  = [0 174 239]/255;
remColor   = [254 139 0]/255;
colormap(ax,[0.75 0.75 0.75; awakeColor; nremColor; remColor]);
caxis(ax,[-0.5 3.5]);
ylim(ax,[0 1]);
if abs(numel(state)*5-duration)>10
    warning('Sleep score duration (%.1f s) differs from pupil duration (%.1f s).',numel(state)*5,duration);
end
text(ax,0.01,0.85,'Gray: unknown   Teal: awake   Cyan: NREM   Orange: REM', ...
    'Units','normalized','FontSize',9,'VerticalAlignment','top');
end
