function PopStim = Analyze_FirstHour_LPadSol_NE(mouseIDs, varargin)
% Analyze_FirstHour_LPadSol_NE
% -------------------------------------------------------------------------
% Standalone analysis for:
%   - LPadSol stimulation only
%   - First ProcData file of each recording day only
%   - CBV from EventData.CBV.P_NE.stim
%   - GFP from EventData.GFP.P_NE.stim
%   - Optional Awake versus Asleep split
%   - Population mean and 95% CI calculated across animal mean traces
%
% Run from the experiment root folder containing:
%   animalID\CombinedImaging
%
% OUTPUT:
%   FirstHour_LPadSol_NE_PopulationMeanCI.mat
%
% Saved structure:
%   PopStim.All.CBV / GFP
%   PopStim.Awake.CBV / GFP       when splitSleep = true
%   PopStim.Asleep.CBV / GFP      when splitSleep = true
%
% Each signal contains:
%   timeVector
%   animalMeans       [animals x time]
%   mean              population mean across animals
%   CI                [2 x time], lower and upper 95% CI
%   nAnimals
%   animalIDs
%   eventCountByAnimal
%
% Example:
%   PopStim = Analyze_FirstHour_LPadSol_NE(mouseIDs, ...
%       'splitSleep',true, ...
%       'forceSave',true);
%
% Options:
%   'splitSleep'       true
%   'sleepMode'        '5s'       ('5s' or '1s')
%   'medianFilter'     true
%   'medianWindow'     15         samples
%   'lowpassHz'        1          set [] or 0 to disable
%   'forceSave'        true
%   'outputFile'       'FirstHour_LPadSol_NE_PopulationMeanCI.mat'

%% --------------------------- inputs --------------------------------
p = inputParser;
addParameter(p,'splitSleep',true,@islogical);
addParameter(p,'sleepMode','5s',@(x)ischar(x)||isstring(x));
addParameter(p,'medianFilter',true,@islogical);
addParameter(p,'medianWindow',15,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'lowpassHz',1,@(x)isempty(x)||(isnumeric(x)&&isscalar(x)&&x>=0));
addParameter(p,'forceSave',true,@islogical);
addParameter(p,'outputFile','FirstHour_LPadSol_NE_PopulationMeanCI.mat', ...
    @(x)ischar(x)||isstring(x));
parse(p,varargin{:});
opt = p.Results;

mouseIDs = cellstr(string(mouseIDs));
root = pwd;
outPath = fullfile(root,char(opt.outputFile));

if exist(outPath,'file') && ~opt.forceSave
    error('Output already exists. Use ''forceSave'',true to replace it.');
end

medWin = round(opt.medianWindow);
if mod(medWin,2) == 0
    medWin = medWin + 1;
end

categories = {'All'};
if opt.splitSleep
    categories = {'All','Awake','Asleep'};
end

AnimalResults = struct();

%% ------------------------- animal loop ------------------------------
for m = 1:numel(mouseIDs)
    animalID = mouseIDs{m};
    dataDir = fullfile(root,animalID,'CombinedImaging');

    if ~exist(dataDir,'dir')
        warning('[%s] Missing directory: %s',animalID,dataDir);
        continue
    end

    EventData = loadEventData(dataDir);
    if isempty(EventData)
        warning('[%s] EventData not found.',animalID);
        continue
    end

    % Reference event list comes from CBV P_NE.
    cbvNode = getStimNode(EventData,'CBV','P_NE');
    gfpNode = getStimNode(EventData,'GFP','P_NE');

    if isempty(cbvNode) || isempty(gfpNode)
        warning('[%s] Missing CBV.P_NE.stim or GFP.P_NE.stim.',animalID);
        continue
    end

    requiredFields = {'fileIDs','eventTime','solenoidName','data','epoch'};
    if ~hasFields(cbvNode,requiredFields)
        warning('[%s] CBV P_NE stim node is incomplete.',animalID);
        continue
    end
    if ~hasFields(gfpNode,{'fileIDs','eventTime','data'})
        warning('[%s] GFP P_NE stim node is incomplete.',animalID);
        continue
    end

    refFiles = cbvNode.fileIDs(:);
    refTimes = double(cbvNode.eventTime(:));
    refNames = cbvNode.solenoidName(:);

    % LPadSol only.
    keep = strcmpi(refNames,'LPadSol');
    refFiles = refFiles(keep);
    refTimes = refTimes(keep);

    if isempty(refTimes)
        fprintf('[%s] No LPadSol events.\n',animalID);
        continue
    end

    % First ProcData file of each day only.
    firstMask = eventsFromFirstProcDataOfDay(refFiles,animalID,dataDir);
    refFiles = refFiles(firstMask);
    refTimes = refTimes(firstMask);

    if isempty(refTimes)
        fprintf('[%s] No LPadSol events in first ProcData files.\n',animalID);
        continue
    end

    % Match the selected events independently into CBV and GFP nodes.
    cbvCols = mapColumns(cbvNode,refFiles,refTimes);
    gfpCols = mapColumns(gfpNode,refFiles,refTimes);

    valid = cbvCols > 0 & gfpCols > 0;
    refFiles = refFiles(valid);
    refTimes = refTimes(valid);
    cbvCols = cbvCols(valid);
    gfpCols = gfpCols(valid);

    if isempty(refTimes)
        warning('[%s] Selected LPadSol events could not be matched to both signals.',animalID);
        continue
    end

    Xcbv = takeColumns(cbvNode.data,cbvCols);
    Xgfp = takeColumns(gfpNode.data,gfpCols);

    nCommon = min([size(Xcbv,1),size(Xgfp,1),numel(refFiles)]);
    Xcbv = Xcbv(1:nCommon,:);
    Xgfp = Xgfp(1:nCommon,:);
    refFiles = refFiles(1:nCommon);
    refTimes = refTimes(1:nCommon);

    Fs = getScalar(cbvNode,'samplingRate',30);
    ep = cbvNode.epoch;
    W = size(Xcbv,2);
    tvec = (0:W-1)/Fs - double(ep.offset);

    % Apply the same SingleBaseline and 3 s pre-event zeroing logic.
    Xcbv = normalizeSingleBaseline(Xcbv,refFiles,animalID,dataDir,'CBV_P_NE',tvec);
    Xgfp = normalizeSingleBaseline(Xgfp,refFiles,animalID,dataDir,'GFP_P_NE',tvec);

    % Optional plotting-style filtering before animal means.
    Xcbv = processTraces(Xcbv,Fs,opt.medianFilter,medWin,opt.lowpassHz);
    Xgfp = processTraces(Xgfp,Fs,opt.medianFilter,medWin,opt.lowpassHz);

    masks.All = true(nCommon,1);

    if opt.splitSleep
        sleepState = classifyEventsSleep(refFiles,refTimes,animalID,dataDir,opt.sleepMode);
        masks.Awake  = strcmp(sleepState,'Awake');
        masks.Asleep = strcmp(sleepState,'Asleep');
    end

    A = struct();
    A.timeVector = tvec;
    A.selectedFileIDs = refFiles;
    A.selectedEventTimes = refTimes;

    for c = 1:numel(categories)
        cat = categories{c};
        idx = masks.(cat);

        A.(cat).eventCount = sum(idx);
        A.(cat).CBV.raw = Xcbv(idx,:);
        A.(cat).GFP.raw = Xgfp(idx,:);

        if any(idx)
            A.(cat).CBV.mean = mean(Xcbv(idx,:),1,'omitnan');
            A.(cat).GFP.mean = mean(Xgfp(idx,:),1,'omitnan');
        else
            A.(cat).CBV.mean = nan(1,size(Xcbv,2));
            A.(cat).GFP.mean = nan(1,size(Xgfp,2));
        end
    end

    AnimalResults.(animalID) = A;

    fprintf('[%s] First-hour LPadSol: All=%d',animalID,A.All.eventCount);
    if opt.splitSleep
        fprintf(', Awake=%d, Asleep=%d', ...
            A.Awake.eventCount,A.Asleep.eventCount);
    end
    fprintf('\n');
end

%% ---------------------- population statistics ----------------------
PopStim = struct();
PopStim.analysis = 'First ProcData file per day; LPadSol; CBV P_NE and GFP P_NE';
PopStim.populationUnit = 'animal mean';
PopStim.CIType = '95% t confidence interval across animals';
PopStim.options = opt;
PopStim.AnimalResults = AnimalResults;

availableAnimals = fieldnames(AnimalResults);
if isempty(availableAnimals)
    warning('No animals produced valid results.');
    save(outPath,'PopStim','-v7.3');
    return
end

for c = 1:numel(categories)
    cat = categories{c};

    cbvMeans = [];
    gfpMeans = [];
    cbvIDs = {};
    gfpIDs = {};
    cbvCounts = [];
    gfpCounts = [];
    tvec = [];

    for m = 1:numel(availableAnimals)
        animalID = availableAnimals{m};
        A = AnimalResults.(animalID);

        if isempty(tvec)
            tvec = A.timeVector;
        end

        if A.(cat).eventCount > 0
            cbvMeans(end+1,:) = A.(cat).CBV.mean; %#ok<AGROW>
            gfpMeans(end+1,:) = A.(cat).GFP.mean; %#ok<AGROW>
            cbvIDs{end+1,1} = animalID; %#ok<AGROW>
            gfpIDs{end+1,1} = animalID; %#ok<AGROW>
            cbvCounts(end+1,1) = A.(cat).eventCount; %#ok<AGROW>
            gfpCounts(end+1,1) = A.(cat).eventCount; %#ok<AGROW>
        end
    end

    PopStim.(cat).CBV = makePopulationResult( ...
        cbvMeans,tvec,cbvIDs,cbvCounts);

    PopStim.(cat).GFP = makePopulationResult( ...
        gfpMeans,tvec,gfpIDs,gfpCounts);
end

save(outPath,'PopStim','-v7.3');
fprintf('\nSaved: %s\n',outPath);

end

%% ==================================================================
%                              HELPERS
% ===================================================================

function EventData = loadEventData(dataDir)
EventData = [];
d = dir(fullfile(dataDir,'*_EventData.mat'));
if isempty(d)
    return
end
S = load(fullfile(dataDir,d(1).name),'EventData');
if isfield(S,'EventData')
    EventData = S.EventData;
end
end

function node = getStimNode(EventData,main,sub)
node = [];
if isfield(EventData,main) && ...
        isfield(EventData.(main),sub) && ...
        isfield(EventData.(main).(sub),'stim')
    node = EventData.(main).(sub).stim;
end
end

function tf = hasFields(S,names)
tf = all(cellfun(@(x)isfield(S,x),names));
end

function keepMask = eventsFromFirstProcDataOfDay(eventFileIDs,animalID,dataDir)
keepMask = false(numel(eventFileIDs),1);

procFiles = dir(fullfile(dataDir,sprintf('%s_*_ProcData.mat',animalID)));
if isempty(procFiles)
    warning('[%s] No ProcData files found.',animalID);
    return
end

% Determine each file's actual recording day and acquisition order.
records = struct('name',{},'fileID',{},'day',{},'sortTime',{});

for i = 1:numel(procFiles)
    procPath = fullfile(procFiles(i).folder,procFiles(i).name);

    try
        [~,fileDate,fileTime] = GetFileInfo_FP(procPath);
        day = char(ConvertDate_FP(fileDate));
        sortTime = char(fileTime);
    catch
        % Filename sorting remains a reasonable fallback.
        day = procFiles(i).name;
        sortTime = procFiles(i).name;
    end

    prefix = [animalID '_'];
    suffix = '_ProcData.mat';
    name = procFiles(i).name;

    if ~startsWith(name,prefix) || ~endsWith(name,suffix)
        continue
    end

    fileID = extractBetween(name,strlength(prefix)+1, ...
        strlength(name)-strlength(suffix));

    records(end+1).name = name; %#ok<AGROW>
    records(end).fileID = char(fileID);
    records(end).day = day;
    records(end).sortTime = sortTime;
end

if isempty(records)
    return
end

days = unique({records.day});
firstIDs = cell(numel(days),1);

for d = 1:numel(days)
    idx = find(strcmp({records.day},days{d}));
    names = lower(string({records(idx).name}));
    [~,ord] = sort(names);
    firstIDs{d} = records(idx(ord(1))).fileID;
end

for i = 1:numel(eventFileIDs)
    eventID = char(eventFileIDs{i});
    keepMask(i) = any(strcmp(firstIDs,eventID));

    if ~keepMask(i)
        keepMask(i) = any(cellfun(@(x) ...
            contains(x,eventID) || contains(eventID,x),firstIDs));
    end
end
end

function cols = mapColumns(node,fileIDs,eventTimes)
cols = zeros(numel(eventTimes),1);

nodeTimes = double(node.eventTime(:));
nodeFiles = node.fileIDs(:);
Fs = getScalar(node,'samplingRate',30);
tol = max(1/Fs,1e-3);

for i = 1:numel(eventTimes)
    sameFile = strcmp(nodeFiles,fileIDs{i});
    candidates = find(sameFile);

    if isempty(candidates)
        candidates = find(cellfun(@(x) ...
            contains(char(x),char(fileIDs{i})) || ...
            contains(char(fileIDs{i}),char(x)),nodeFiles));
    end

    if ~isempty(candidates)
        [dt,jj] = min(abs(nodeTimes(candidates)-eventTimes(i)));
        if isfinite(dt) && dt <= tol
            cols(i) = candidates(jj);
            continue
        end
    end

    [dt,jj] = min(abs(nodeTimes-eventTimes(i)));
    if isfinite(dt) && dt <= tol
        cols(i) = jj;
    end
end
end

function X = takeColumns(Mat,cols)
X = nan(numel(cols),size(Mat,1));
for i = 1:numel(cols)
    if cols(i) >= 1 && cols(i) <= size(Mat,2)
        X(i,:) = Mat(:,cols(i)).';
    end
end
end

function val = getScalar(node,field,defaultVal)
val = defaultVal;
if isempty(node) || ~isfield(node,field)
    return
end
v = node.(field);
if iscell(v)
    v = v{1};
end
v = double(v);
if ~isempty(v) && isfinite(v(1))
    val = v(1);
end
end

function states = classifyEventsSleep(fileIDs,eventTimes,animalID,dataDir,sleepMode)
states = repmat({'Unknown'},numel(eventTimes),1);
cache = containers.Map('KeyType','char','ValueType','any');

for i = 1:numel(eventTimes)
    key = char(fileIDs{i});

    if ~isKey(cache,key)
        procPath = findProcDataPath(dataDir,animalID,key);
        if isempty(procPath)
            cache(key) = [];
        else
            try
                S = load(procPath,'ProcData');
                L = S.ProcData.sleep.logicals.Manual;

                awake = logical(L.awakeLogical(:));
                nrem = logical(L.nremLogical(:));
                rem = logical(L.remLogical(:));

                if strcmpi(sleepMode,'1s')
                    awake = repelem(awake,5);
                    nrem = repelem(nrem,5);
                    rem = repelem(rem,5);
                    sleepFs = 1;
                else
                    sleepFs = 0.2;
                end

                cache(key) = struct( ...
                    'awake',awake,'nrem',nrem,'rem',rem,'Fs',sleepFs);
            catch
                cache(key) = [];
            end
        end
    end

    L = cache(key);
    if isempty(L)
        continue
    end

    % Require a stable state for the full 10 seconds before stimulation.
    t = eventTimes(i);
    preN = round(10*L.Fs);
    preEnd = floor((t-1e-9)*L.Fs)+1;
    preIdx = (preEnd-preN+1):preEnd;

    if any(preIdx < 1) || any(preIdx > numel(L.awake))
        continue
    end

    if all(L.awake(preIdx))
        states{i} = 'Awake';
    elseif all(L.nrem(preIdx) | L.rem(preIdx))
        states{i} = 'Asleep';
    end
end
end

function procPath = findProcDataPath(dataDir,animalID,fileID)
procPath = fullfile(dataDir,sprintf('%s_%s_ProcData.mat',animalID,fileID));

if exist(procPath,'file')
    return
end

d = dir(fullfile(dataDir,sprintf('%s_%s*_ProcData.mat',animalID,fileID)));
if isempty(d)
    procPath = '';
else
    procPath = fullfile(d(1).folder,d(1).name);
end
end

function Xout = normalizeSingleBaseline(X,fileIDs,animalID,dataDir,signalTag,tvec)
Xout = X;
preIdx = find(tvec >= -3 & tvec < 0);

for r = 1:size(X,1)
    [mu,~,ok] = lookupSingleBaselineStats( ...
        fileIDs{r},animalID,dataDir,signalTag);

    row = X(r,:);

    if ok && isfinite(mu)
        row = row-mu;
    end

    if ~isempty(preIdx)
        preMu = mean(row(preIdx),'omitnan');
        if isfinite(preMu)
            row = row-preMu;
        end
    end

    Xout(r,:) = row;
end
end

function [mu,sig,ok] = lookupSingleBaselineStats( ...
    fileID,animalID,dataDir,signalTag)

mu = NaN;
sig = NaN;
ok = false;

sbFile = fullfile(dataDir,sprintf('%s_SingleBaseline.mat',animalID));
if ~exist(sbFile,'file')
    return
end

persistent cachedPath cachedData
if isempty(cachedPath) || ~strcmp(cachedPath,sbFile)
    T = load(sbFile,'-mat');
    fn = fieldnames(T);
    cachedData = T.(fn{1});
    cachedPath = sbFile;
end

procPath = findProcDataPath(dataDir,animalID,char(fileID));
if isempty(procPath)
    return
end

try
    [~,fileDate,~] = GetFileInfo_FP(procPath);
    day = ConvertDate_FP(fileDate);
catch
    return
end

if ~isfield(cachedData,'global') || ~isfield(cachedData.global,day)
    return
end

rec = cachedData.global.(day);

if isfield(rec,'stats')
    stats = rec.stats;
elseif isfield(rec,'manualSelection') && ...
        isfield(rec.manualSelection,'stats')
    stats = rec.manualSelection.stats;
else
    return
end

try
    switch signalTag
        case 'CBV_P_NE'
            mu = stats.CBV.P_NE.mean;
            sig = stats.CBV.P_NE.std;
        case 'GFP_P_NE'
            mu = stats.GFP.P_NE.mean;
            sig = stats.GFP.P_NE.std;
        otherwise
            return
    end
    ok = true;
catch
    mu = NaN;
    sig = NaN;
    ok = false;
end
end

function X = processTraces(X,Fs,useMedian,medWin,lowpassHz)
if isempty(X)
    return
end

if useMedian
    X = medfilt1(X,medWin,[],2,'omitnan','truncate');
end

if ~isempty(lowpassHz) && lowpassHz > 0 && lowpassHz < Fs/2
    [b,a] = butter(3,lowpassHz/(Fs/2),'low');

    for i = 1:size(X,1)
        row = X(i,:);
        good = isfinite(row);

        if sum(good) > 3*max(numel(a),numel(b))
            if ~all(good)
                row = fillmissing(row,'linear','EndValues','nearest');
            end
            X(i,:) = filtfilt(b,a,row);
        end
    end
end
end

function R = makePopulationResult(animalMeans,tvec,animalIDs,eventCounts)
R = struct();
R.timeVector = tvec;
R.animalMeans = animalMeans;
R.animalIDs = animalIDs;
R.eventCountByAnimal = eventCounts;
R.nAnimals = size(animalMeans,1);

if isempty(animalMeans)
    R.mean = [];
    R.CI = [];
    return
end

n = sum(isfinite(animalMeans),1);
R.mean = mean(animalMeans,1,'omitnan');
sem = std(animalMeans,0,1,'omitnan')./sqrt(max(n,1));

tcrit = tinv(0.975,max(n-1,1));
tcrit(n < 2) = NaN;

R.CI = [R.mean-tcrit.*sem; R.mean+tcrit.*sem];
end
