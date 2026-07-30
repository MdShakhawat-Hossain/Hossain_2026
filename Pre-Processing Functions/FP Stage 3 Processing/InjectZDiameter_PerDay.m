function summary = InjectZDiameter_PerDay(procDataFileIDs, varargin)
% InjectZDiameter_PerDay
%   Computes per-day z-scores for ProcData.data.Pupil.Diameter across all
%   *_ProcData.mat files and writes ProcData.data.Pupil.zDiameter to each file.
%
% USAGE
%   % If you already have the list of files:
%   summary = InjectZDiameter_PerDay(procDataFileIDs, 'ForceRecompute',false);
%
%   % Or discover files automatically:
%   files = char(string({dir('*_ProcData.mat').name}));
%   summary = InjectZDiameter_PerDay(files);
%
% INPUTS
%   procDataFileIDs : char matrix (n x L) of filenames (like your pipeline uses)
%
% NAME-VALUE ARGS
%   'ForceRecompute' : false (default). If true, overwrite existing zDiameter.
%   'DayKeyFcn'      : function handle that returns a day key string for a file.
%                      Default tries GetFileInfo_FP(file) for date; falls back to file datestamp (yyyy-mm-dd).
%
% OUTPUT
%   summary : struct with fields
%       .dayKeys     : cellstr
%       .mu          : containers.Map(dayKey -> mean)
%       .sigma       : containers.Map(dayKey -> std)
%       .counts      : containers.Map(dayKey -> nSamples)
%       .nFilesSeen  : double
%       .nFilesUpdated : double
%
% NOTES
%   - Uses numerically stable Welford variance to aggregate per day.
%   - If sigma is zero/NaN for a day, zDiameter is set to zeros for those files.
%   - Writes zMeta.dayKey / zMeta.mu_day / zMeta.sigma_day alongside zDiameter.
%
% Shak’s helper — 2025-10

% ---------- Parse inputs ----------
p = inputParser;
p.addRequired('procDataFileIDs', @(x) ischar(x) || isstring(x) || iscellstr(x));
p.addParameter('ForceRecompute', false, @(x) islogical(x) && isscalar(x));
p.addParameter('DayKeyFcn', [], @(f) isempty(f) || isa(f,'function_handle'));
p.parse(procDataFileIDs, varargin{:});

forceRecompute = p.Results.ForceRecompute;
dayKeyFcn = p.Results.DayKeyFcn;

% Normalize file list to char matrix like pipeline
if isstring(procDataFileIDs) || iscellstr(procDataFileIDs)
    procDataFileIDs = char(procDataFileIDs);
end
nFiles = size(procDataFileIDs,1);

% ---------- Default day-key function ----------
if isempty(dayKeyFcn)
    dayKeyFcn = @(fname) defaultDayKey(fname);
end

% ---------- Pass 1: aggregate per-day mean/variance (Welford) ----------
dayKeys = {};                 % list of encountered keys
statsMap = containers.Map();  % key -> struct('n',n,'mean',m,'M2',M2)

nFilesSeen = 0;
for ii = 1:nFiles
    f = strtrim(procDataFileIDs(ii,:));
    if ~isfile(f), warning('InjectZDiameter:MissingFile','Missing %s', f); continue; end
    S = load(f,'ProcData');
    if ~isfield(S,'ProcData') || ~isfield(S.ProcData,'data') || ...
       ~isfield(S.ProcData.data,'Pupil') || ~isfield(S.ProcData.data.Pupil,'Diameter')
        warning('InjectZDiameter:NoDiameter','Skipping %s (no ProcData.data.Pupil.Diameter).', f);
        continue
    end
    x = double(S.ProcData.data.Pupil.Diameter(:));
    x = x(isfinite(x));
    if isempty(x)
        warning('InjectZDiameter:Empty','No finite Pupil.Diameter in %s.', f);
        continue
    end

    key = dayKeyFcn(f);
    if ~isKey(statsMap, key)
        statsMap(key) = struct('n',0,'mean',0,'M2',0);
        dayKeys{end+1} = key; %#ok<AGROW>
    end
    st = statsMap(key);

    % Welford update over this vector (vectorized loop for clarity)
    for k = 1:numel(x)
        st.n = st.n + 1;
        delta = x(k) - st.mean;
        st.mean = st.mean + delta/st.n;
        st.M2 = st.M2 + delta*(x(k) - st.mean);
    end

    statsMap(key) = st;
    nFilesSeen = nFilesSeen + 1;
end

% ---------- Convert to mu/sigma maps ----------
muMap    = containers.Map();
sigmaMap = containers.Map();
countMap = containers.Map();
for k = 1:numel(dayKeys)
    key = dayKeys{k};
    st  = statsMap(key);
    muMap(key) = st.mean;
    if st.n > 1
        sigmaMap(key) = sqrt(st.M2/(st.n-1));
    else
        sigmaMap(key) = NaN;
    end
    countMap(key) = st.n;
    if ~isfinite(sigmaMap(key)) || sigmaMap(key) == 0
        warning('InjectZDiameter:ZeroSigma','Day %s: sigma is zero/NaN. zDiameter will be zeros.', key);
        sigmaMap(key) = NaN; % mark as invalid -> zeros later
    end
end

% ---------- Pass 2: write zDiameter back ----------
nFilesUpdated = 0;
for ii = 1:nFiles
    f = strtrim(procDataFileIDs(ii,:));
    if ~isfile(f), continue; end
    S = load(f,'ProcData');
    if ~isfield(S,'ProcData') || ~isfield(S.ProcData,'data') || ...
       ~isfield(S.ProcData.data,'Pupil') || ~isfield(S.ProcData.data.Pupil,'Diameter')
        continue
    end

    % Skip if present and not forcing
    if isfield(S.ProcData.data.Pupil,'zDiameter') && ~forceRecompute
        continue
    end

    key = dayKeyFcn(f);
    if ~isKey(muMap,key)
        % No stats for this day (e.g., file filtered out in pass 1)
        warning('InjectZDiameter:NoStats','No stats for day of %s. Setting zeros.', f);
        m = 0; s = NaN;
    else
        m = muMap(key);
        s = sigmaMap(key);
    end

    x = double(S.ProcData.data.Pupil.Diameter(:));
    if ~isfinite(s)
        z = zeros(size(x));
    else
        z = (x - m)./s;
        z(~isfinite(z)) = 0;
    end

    % preserve row/col shape of original
    if isrow(S.ProcData.data.Pupil.Diameter)
        z = z(:).';
    end

    S.ProcData.data.Pupil.zDiameter = z;
    S.ProcData.data.Pupil.zMeta = struct('dayKey',key,'mu_day',m,'sigma_day',s);

    save(f,'-struct','S','ProcData','-v7.3','-nocompression');
    nFilesUpdated = nFilesUpdated + 1;
end

% ---------- Summary ----------
summary = struct();
summary.dayKeys       = dayKeys(:);
summary.mu            = muMap;
summary.sigma         = sigmaMap;
summary.counts        = countMap;
summary.nFilesSeen    = nFilesSeen;
summary.nFilesUpdated = nFilesUpdated;

fprintf('[InjectZDiameter] Files seen: %d | Files updated: %d | Days: %d\n', ...
    nFilesSeen, nFilesUpdated, numel(dayKeys));
end

% ======== helpers ========
function key = defaultDayKey(fname)
% Try to use GetFileInfo_FP's date; else fallback to file's datestamp
try
    % Many pipelines: [animalID, fileDate, ~] = GetFileInfo_FP(fname)
    [~, fileDate] = GetFileInfo_FP(fname);
    key = char(fileDate);  % assume it's already a sensible per-day token
    if isempty(key)
        error('empty');
    end
catch
    d = dir(fname);
    % Convert OS datestamp to yyyy-mm-dd (local time)
    try
        dt = datetime(d.date,'InputFormat','dd-MMM-yyyy HH:mm:ss');
    catch
        dt = datetime(d.datenum,'ConvertFrom','datenum');
    end
    key = char(datestr(dateshift(dt,'start','day'),'yyyy-mm-dd'));
end
end
