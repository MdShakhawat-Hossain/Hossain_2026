function RestData = ExtractRestingData_FP_Optimized(procdataFiles, dataTypes, varargin)
% ExtractRestingData_FP_Optimized
% Fast, single-pass extractor for RestData with robust orientation, clamping,
% and optional incremental saving (no compression).
%
% USAGE:
%   RestData = ExtractRestingData_FP_Optimized(procDataFileIDs, dataTypes)
%   RestData = ExtractRestingData_FP_Optimized(..., 'force', false, 'incremental', false)
%
% Options (name/value):
%   'force'        : false (skip days already present), true (rebuild)
%   'incremental'  : false (save once), true (append every file)
%
% Keeps your RestData schema the same.

% ---------------- options ----------------
opt.force       = false;
opt.incremental = false;
if ~isempty(varargin)
    for k = 1:2:numel(varargin)
        opt.(lower(varargin{k})) = varargin{k+1};
    end
end
if ~iscell(dataTypes), dataTypes = {dataTypes}; end

% ---------------- prep -------------------
firstFile = strtrim(procdataFiles(1,:));
[animal, ~, ~] = GetFileInfo_FP(firstFile);
restMat = [animal '_RestData.mat'];

RestData = struct();
if isfile(restMat)
    S = load(restMat,'RestData');
    if isfield(S,'RestData'), RestData = S.RestData; end
end

nFiles = size(procdataFiles,1);
fprintf('[RestData] Extracting resting data for %d files...\n', nFiles);

% Track per-day timing
lastDay = ''; dayTic = tic;

for i = 1:nFiles
    f = strtrim(procdataFiles(i,:));
    if ~isfile(f)
        warning('File not found: %s. Skipping.', f); %#ok<*WNTAG>
        continue
    end

    L = load(f,'ProcData');
    if ~isfield(L,'ProcData'), continue; end
    P = L.ProcData;

    if ~isfield(P,'flags') || ~isfield(P.flags,'rest') || isempty(P.flags.rest)
        continue
    end

    [~, fileDate, fileID] = GetFileInfo_FP(f);
    dayStr = ConvertDate_FP(fileDate);
    if ~strcmp(dayStr,lastDay)
        if i > 1
            fprintf('   ↳ Day %s finished in %.2fs\n', lastDay, toc(dayTic));
        end
        lastDay = dayStr; dayTic = tic;
    end

    Fs = P.notes.dsFs;
    T  = P.notes.trialDuration_sec;

    eTimes = P.flags.rest.eventTime(:);
    durs   = P.flags.rest.duration(:);
    puffs  = P.flags.rest.puffDistance(:);
    nEvt   = numel(eTimes);

    fprintf('  [%d/%d] %s (%s) rests=%d Fs=%.2f\n', i, nFiles, fileID, dayStr, nEvt, Fs);
    if nEvt == 0, continue; end

    for a = 1:numel(dataTypes)
        dataType = dataTypes{a};

        % subtypes
        if strcmp(dataType,'EMG')
            subTypes = {'emg','emgSignal'};
        elseif ismember(dataType,{'CBV','GFP','Isos'})
            subTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
        elseif strcmp(dataType,'Pupil')
            subTypes = {'Diameter','zDiameter'};
        elseif ismember(dataType,{'binWhiskerAngle','whiskerAngle','binForceSensor','forceSensor'})
            subTypes = {'direct'};
        else
            subTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower', ...
                        'corticalPower','EEGPower','deltaBandSignal','thetaBandSignal','alphaBandSignal', ...
                        'betaBandSignal','gammaBandSignal','corticalSignal','EEGSignal'};
        end

        for s = 1:numel(subTypes)
            sDT = subTypes{s};

            % Skip day if already present and not forcing
            if ~opt.force && isDayPresent(RestData, dataType, sDT, dayStr)
                continue
            end

            [getter, ok, Tlen] = makeGetterRest(P, dataType, sDT, Fs, T);
            if ~ok, continue; end

            dCell      = cell(nEvt,1);
            fileIDs    = cell(nEvt,1);
            fileDates  = cell(nEvt,1);
            puffCells  = cell(nEvt,1);

            for j = 1:nEvt
                % per-event clamped window (bin* are often 1 sample shorter)
                t0 = max(floor(eTimes(j)*Fs), 1);
                t1 = min(t0 + round(durs(j)*Fs), Tlen);
                dCell{j} = getter(t0, t1);   % [C x W] or [1 x W]
                fileIDs{j}   = fileID;
                fileDates{j} = dayStr;
                puffCells{j} = puffs{j};
            end

            % append into RestData schema
            node = getLeaf(RestData, dataType, sDT, Fs, T);
            node.data          = [node.data;          dCell];
            node.eventTimes    = [node.eventTimes;    eTimes];
            node.durations     = [node.durations;     durs];
            node.puffDistances = [node.puffDistances; puffCells];
            node.fileIDs       = [node.fileIDs;       fileIDs];
            node.fileDates     = [node.fileDates;     fileDates];

            RestData = putLeaf(RestData, dataType, sDT, node);

            % Optional incremental save after each file
            if opt.incremental
                fastsave_nocomp(restMat, 'RestData', RestData, 'overwrite');  % overwrite variable fast (no compression)
            end

        end
    end
end

% Final save
fastsave_nocomp(restMat, 'RestData', RestData);      % when saving at the end

fprintf('   ↳ Day %s finished in %.2fs\n', lastDay, toc(dayTic));

end

% ====================== helpers (REST) ======================

function tf = isDayPresent(RestData, dataType, sDT, dayStr)
tf = false;
if ~isfield(RestData, dataType), return; end
if strcmp(sDT,'direct')
    R = RestData.(dataType);
else
    if ~isfield(RestData.(dataType), sDT), return; end
    R = RestData.(dataType).(sDT);
end
if ~isfield(R,'fileDates') || isempty(R.fileDates), return; end
fds = R.fileDates;
if iscell(fds)
    tf = any(strcmp(fds, dayStr));
end
end

function [getter, ok, Tlen] = makeGetterRest(P, dataType, sDT, Fs, T)
ok = true; getter = []; Tlen = max(1,round(Fs*T));
try
    if strcmp(sDT,'direct')
        raw = P.data.(dataType);
        raw = toRowTime(raw); Tlen = size(raw,2);
        getter = @(t0,t1) raw(:, t0:t1);
    elseif ismember(dataType,{'CBV','GFP','Isos'})
        raw = P.data.(dataType).(sDT);
        raw = toColTime(raw); Tlen = size(raw,1);     % [T x C]
        getter = @(t0,t1) raw(t0:t1,:).';             % -> [C x W]
    else
        raw = P.data.(dataType).(sDT);
        raw = toRowTime(raw); Tlen = size(raw,2);     % [C x T]
        getter = @(t0,t1) raw(:, t0:t1);
    end
catch
    ok = false;
end
end

function X = toRowTime(raw)
% return [C x T]
if isvector(raw), raw = raw(:)'; end
if size(raw,1) > size(raw,2), raw = raw.'; end
X = raw;
end

function X = toColTime(raw)
% return [T x C]
if isvector(raw), raw = raw(:); end
if size(raw,2) > size(raw,1), raw = raw.'; end
X = raw;
end

function node = getLeaf(RestData, dataType, sDT, Fs, T)
tmpl = struct('data',{{}}, 'eventTimes',[], 'durations',[], ...
              'puffDistances',{{}}, 'fileIDs',{{}}, 'fileDates',{{}}, ...
              'CBVCamSamplingRate', Fs, 'trialDuration_sec', T);
if ~isfield(RestData, dataType)
    RestData.(dataType) = struct();
end
if strcmp(sDT,'direct')
    if isfield(RestData.(dataType),'data')
        node = RestData.(dataType);
    else
        node = tmpl;
    end
else
    if ~isfield(RestData.(dataType), sDT)
        node = tmpl;
    else
        node = RestData.(dataType).(sDT);
    end
end
end

function RestData = putLeaf(RestData, dataType, sDT, node)
if strcmp(sDT,'direct')
    RestData.(dataType) = node;
else
    RestData.(dataType).(sDT) = node;
end
end

function fastsave_nocomp(matname, varname, value, mode)
% Save one variable quickly using -v7.3 with no compression.
% mode: 'overwrite' (default) or 'append' (rarely useful here).
if nargin < 4 || isempty(mode), mode = 'overwrite'; end
S.(varname) = value;
if strcmpi(mode,'append') && isfile(matname)
    save(matname, '-struct', 'S', '-v7.3', '-nocompression', '-append');
else
    save(matname, '-struct', 'S', '-v7.3', '-nocompression');
end
end

