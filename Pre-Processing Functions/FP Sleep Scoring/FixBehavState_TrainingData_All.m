function FixBehavState_TrainingData_All()
% FixBehavState_TrainingData_All
% Scans the current folder for *_TrainingData.mat files, loads trainingTable,
% replaces empty behavState entries with 'Not Sleep', and saves back (append).

folder = pwd;
pattern = '*_TrainingData.mat';
replacementText = 'Not Sleep';

files = dir(fullfile(folder, pattern));
fprintf('Found %d file(s) in %s\n', numel(files), folder);

for k = 1:numel(files)
    fpath = fullfile(files(k).folder, files(k).name);
    fprintf('Processing: %s\n', files(k).name);

    S = load(fpath, 'trainingTable');
    if ~isfield(S, 'trainingTable')
        warning('Variable "trainingTable" not found. Skipping %s.', files(k).name);
        continue
    end
    T = S.trainingTable;
    if ~istable(T)
        warning('"trainingTable" is not a table in %s. Skipping.', files(k).name);
        continue
    end

    vn = 'behavState';
    if ~ismember(vn, T.Properties.VariableNames)
        warning('Column "%s" not found in trainingTable (%s). Skipping.', vn, files(k).name);
        continue
    end

    col = T.(vn);
    nBefore = height(T);

    % ---- fill empties with 'Not Sleep' depending on type ----
    if iscell(col)
        % empty cell, empty char, or empty string cells
        mask = cellfun(@(c) isempty(c) || (isstring(c)&&strlength(c)==0) || (ischar(c)&&isempty(c)), col);
        col(mask) = {replacementText};

    elseif isstring(col)
        mask = (col == "" | ismissing(col));
        col(mask) = string(replacementText);

    elseif iscategorical(col)
        mask = isundefined(col) | ismissing(col);
        if ~any(strcmp(categories(col), replacementText))
            col = addcats(col, replacementText);
        end
        col(mask) = categorical({replacementText});

    else
        % Fallback: try converting to string and replace missings/empties
        scol = string(col);
        mask = (scol == "" | ismissing(scol));
        scol(mask) = string(replacementText);
        col = scol;
    end

    T.(vn) = col;
    trainingTable = T; %#ok<NASGU>
    save(fpath, 'trainingTable', '-append');

    % simple report
    nNotSleep = count_not_sleep(col, replacementText);
    fprintf('  -> Saved (%d rows). "%s" labels now: %d\n', nBefore, replacementText, nNotSleep);
end

fprintf('Done.\n');

end

function n = count_not_sleep(col, replacementText)
if iscell(col)
    n = sum(strcmp(col, replacementText));
elseif isstring(col)
    n = sum(col == replacementText);
elseif iscategorical(col)
    n = sum(col == categorical({replacementText}));
else
    try
        n = sum(string(col) == string(replacementText));
    catch
        n = NaN;
    end
end
end
