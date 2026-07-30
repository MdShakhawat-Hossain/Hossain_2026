function StimData = Extract_FirstHour_CleanStimResponses(mouseIDs,varargin)
% Extract_FirstHour_CleanStimResponses
% -------------------------------------------------------------------------
% Extracts clean first-hour sensory-stimulation responses from EventData:
%
%   LPadSol -> P_NE  : CBV.P_NE and GFP.P_NE
%   RPadSol -> P_ACh : CBV.P_ACh and GFP.P_ACh
%
% Also extracts:
%   Pupil.zDiameter, whiskerAngle, and binWhiskerAngle
%
% An event is rejected when:
%   1) binWhiskerAngle contains movement before stimulus onset, OR
%   2) the longest continuous post-stimulus whisking bout is longer than
%      maxWhiskDurationSec.
%
% Short false gaps inside a whisking bout are bridged before duration is
% measured. Sensory-evoked whisking itself is allowed.
%
% Run from the experiment root containing:
%   animalID\CombinedImaging
%
% Example:
%   mouseIDs = {'NEACh056','NEACh059','NEACh065','NEACh066'};
%   StimData = Extract_FirstHour_CleanStimResponses(mouseIDs, ...
%       'maxWhiskDurationSec',8, ...
%       'forceSave',true);
%
% Main outputs:
%   StimData.AnimalResults.(animalID).LPadSol_P_NE
%   StimData.AnimalResults.(animalID).RPadSol_P_ACh
%   StimData.AnimalResults.(animalID).Combined
%   StimData.Population.<same conditions>
% -------------------------------------------------------------------------

%% User options
p = inputParser;
addParameter(p,'maxWhiskDurationSec',8,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'preWhiskWindowSec',[-5 0],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'eventBaselineWindowSec',[-3 0],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'bridgeWhiskGapSec',0.25,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p,'firstHourSec',3600,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'forceSave',true,@islogical);
addParameter(p,'outputFile','',@(x)ischar(x)||isstring(x));
parse(p,varargin{:});
opt = p.Results;

mouseIDs = cellstr(string(mouseIDs));
rootDir = pwd;

if isempty(opt.outputFile)
    opt.outputFile = sprintf('FirstHour_CleanStim_MaxWhisk%gs.mat', ...
        opt.maxWhiskDurationSec);
end
outPath = fullfile(rootDir,char(opt.outputFile));

if exist(outPath,'file') && ~opt.forceSave
    error('Output exists. Use ''forceSave'',true to overwrite it.');
end

StimData = struct();
StimData.options = opt;
StimData.mouseIDs = mouseIDs;
StimData.populationUnit = 'animal mean';
StimData.AnimalResults = struct();

conditions = struct( ...
    'field',{'LPadSol_P_NE','RPadSol_P_ACh'}, ...
    'stim',{'LPadSol','RPadSol'}, ...
    'side',{'P_NE','P_ACh'}, ...
    'cbvTag',{'CBV_P_NE','CBV_P_ACh'}, ...
    'gfpTag',{'GFP_P_NE','GFP_P_ACh'});

%% Animal loop
for m = 1:numel(mouseIDs)
    animalID = mouseIDs{m};
    animalField = matlab.lang.makeValidName(animalID);
    dataDir = fullfile(rootDir,animalID,'CombinedImaging');

    fprintf('\n[%s]\n',animalID);

    if ~exist(dataDir,'dir')
        warning('Missing folder: %s',dataDir);
        continue
    end

    EventData = loadEventData(dataDir,animalID);
    if isempty(EventData)
        warning('[%s] EventData not found.',animalID);
        continue
    end

    pupilNode = getNode(EventData,{'Pupil','zDiameter','stim'});
    whiskNode = getNode(EventData,{'whiskerAngle','stim'});
    binWhiskNode = getNode(EventData,{'binWhiskerAngle','stim'});

    if isempty(pupilNode) || isempty(whiskNode) || isempty(binWhiskNode)
        warning(['[%s] Missing Pupil.zDiameter.stim, whiskerAngle.stim, ' ...
                 'or binWhiskerAngle.stim.'],animalID);
        continue
    end

    A = struct();

    for c = 1:numel(conditions)
        D = conditions(c);
        cbvNode = getNode(EventData,{'CBV',D.side,'stim'});
        gfpNode = getNode(EventData,{'GFP',D.side,'stim'});

        if isempty(cbvNode) || isempty(gfpNode)
            warning('[%s] Missing CBV/GFP for %s.',animalID,D.field);
            A.(D.field) = emptyCondition(D);
            continue
        end

        A.(D.field) = extractCondition(cbvNode,gfpNode,pupilNode, ...
            whiskNode,binWhiskNode,D,animalID,dataDir,opt);

        Q = A.(D.field).QCcounts;
        fprintf(['  %-16s total=%d | first-hour=%d | matched=%d | ' ...
                 'pre-reject=%d | long-reject=%d | accepted=%d\n'], ...
            D.field,Q.totalStim,Q.firstHour,Q.matched,Q.preWhiskRejected, ...
            Q.longWhiskRejected,Q.accepted);
    end

    A.Combined = combineConditions(A.LPadSol_P_NE,A.RPadSol_P_ACh);
    StimData.AnimalResults.(animalField) = A;
end

%% Population mean and 95% CI across animal means
StimData.Population = makePopulation(StimData.AnimalResults);

save(outPath,'StimData','-v7.3');
fprintf('\nSaved: %s\n',outPath);
end

%% ======================================================================
function R = extractCondition(cbvNode,gfpNode,pupilNode,whiskNode, ...
    binWhiskNode,D,animalID,dataDir,opt)

R = emptyCondition(D);

% Use the requested CBV side as the reference event list.
filesAll = toCellstr(cbvNode.fileIDs);
timesAll = double(cbvNode.eventTime(:));
namesAll = toCellstr(cbvNode.solenoidName);
n = min([numel(filesAll),numel(timesAll),numel(namesAll)]);
filesAll = filesAll(1:n);
timesAll = timesAll(1:n);
namesAll = namesAll(1:n);

stimMask = strcmpi(namesAll,D.stim);
R.QCcounts.totalStim = sum(stimMask);
files = filesAll(stimMask);
times = timesAll(stimMask);

if isempty(times)
    return
end

% First ProcData file of each day and only events at <= 3600 s.
firstFileMask = firstFileOfEachDay(files,animalID,dataDir);
firstHourMask = times >= 0 & times <= opt.firstHourSec;
keepFirstHour = firstFileMask & firstHourMask;
files = files(keepFirstHour);
times = times(keepFirstHour);
R.QCcounts.firstHour = numel(times);

if isempty(times)
    return
end

% Match identical events independently in every EventData node.
cbvCols = mapEvents(cbvNode,files,times);
gfpCols = mapEvents(gfpNode,files,times);
pupilCols = mapEvents(pupilNode,files,times);
whiskCols = mapEvents(whiskNode,files,times);
binCols = mapEvents(binWhiskNode,files,times);

matched = cbvCols>0 & gfpCols>0 & pupilCols>0 & whiskCols>0 & binCols>0;
files = files(matched);
times = times(matched);
cbvCols = cbvCols(matched);
gfpCols = gfpCols(matched);
pupilCols = pupilCols(matched);
whiskCols = whiskCols(matched);
binCols = binCols(matched);
R.QCcounts.matched = numel(times);

if isempty(times)
    return
end

% EventData matrices are time x events. Convert to events x time.
Xcbv = getTrials(cbvNode.data,cbvCols);
Xgfp = getTrials(gfpNode.data,gfpCols);
Xpupil = getTrials(pupilNode.data,pupilCols);
Xwhisk = getTrials(whiskNode.data,whiskCols);
Xbin = getTrials(binWhiskNode.data,binCols);

tCBV = eventTimeVector(cbvNode,size(Xcbv,2));
tGFP = eventTimeVector(gfpNode,size(Xgfp,2));
tPupil = eventTimeVector(pupilNode,size(Xpupil,2));
tWhisk = eventTimeVector(whiskNode,size(Xwhisk,2));
tBin = eventTimeVector(binWhiskNode,size(Xbin,2));

% Reject prestimulus whisking and excessively long evoked whisking.
[keep,preWhisk,longWhisk,durationSec,boutStartSec,boutEndSec] = ...
    whiskerQC(Xbin,tBin,opt);

R.QCcounts.preWhiskRejected = sum(preWhisk);
R.QCcounts.longWhiskRejected = sum(~preWhisk & longWhisk);
R.QCcounts.accepted = sum(keep);

% QC table includes all matched events, including rejected events.
R.QC = table(files,times,preWhisk,longWhisk,durationSec, ...
    boutStartSec,boutEndSec,keep, ...
    'VariableNames',{'fileID','eventTime','preStimWhisk', ...
    'longEvokedWhisk','longestWhiskDurationSec', ...
    'longestWhiskStartSec','longestWhiskEndSec','accepted'});

if ~any(keep)
    return
end

% Apply one common event mask to all signals.
Xcbv = Xcbv(keep,:);
Xgfp = Xgfp(keep,:);
Xpupil = Xpupil(keep,:);
Xwhisk = Xwhisk(keep,:);
Xbin = Xbin(keep,:)>0;
files = files(keep);
times = times(keep);

% Baseline correction.
Xcbv = singleAndEventBaseline(Xcbv,tCBV,files,animalID,dataDir, ...
    D.cbvTag,opt.eventBaselineWindowSec);
Xgfp = singleAndEventBaseline(Xgfp,tGFP,files,animalID,dataDir, ...
    D.gfpTag,opt.eventBaselineWindowSec);
Xpupil = eventBaseline(Xpupil,tPupil,opt.eventBaselineWindowSec);
Xwhisk = eventBaseline(Xwhisk,tWhisk,opt.eventBaselineWindowSec);

R.eventCount = numel(times);
R.fileIDs = files;
R.eventTimes = times;
R.source = repmat({D.field},R.eventCount,1);
R.CBV = packSignal(Xcbv,tCBV);
R.GFP = packSignal(Xgfp,tGFP);
R.Pupil = packSignal(Xpupil,tPupil);
R.WhiskerAngle = packSignal(Xwhisk,tWhisk);
R.BinWhiskerAngle = packSignal(double(Xbin),tBin);
end

%% Whisker rejection
function [keep,preWhisk,longWhisk,durationSec,boutStartSec,boutEndSec] = ...
    whiskerQC(Xbin,t,opt)

BW = Xbin>0;
BW(~isfinite(Xbin)) = false;
preIdx = t>=opt.preWhiskWindowSec(1) & t<opt.preWhiskWindowSec(2);
postIdx = t>=0;

if ~any(preIdx) || ~any(postIdx)
    error('Whisker QC windows do not overlap binWhiskerAngle time.');
end

Fs = 1/median(diff(t),'omitnan');
maxGap = round(opt.bridgeWhiskGapSec*Fs);
postTime = t(postIdx);
nEvents = size(BW,1);

preWhisk = false(nEvents,1);
longWhisk = false(nEvents,1);
durationSec = zeros(nEvents,1);
boutStartSec = nan(nEvents,1);
boutEndSec = nan(nEvents,1);

for e = 1:nEvents
    % preWhisk(e) = any(BW(e,preIdx));
    % Reject only sustained prestimulus whisking
    preRow = BW(e,preIdx);
    
    [preRunLength,~,~] = longestRun(preRow);
    preWhiskDurationSec = preRunLength/Fs;
    
    % Require at least 0.5 s of continuous prestimulus whisking
    preWhisk(e) = preWhiskDurationSec >= 0.5;

    row = bridgeGaps(BW(e,postIdx),maxGap);
    [runLength,runStart,runEnd] = longestRun(row);

    if runLength>0
        durationSec(e) = runLength/Fs;
        boutStartSec(e) = postTime(runStart);
        boutEndSec(e) = postTime(runEnd);
    end

    longWhisk(e) = durationSec(e)>opt.maxWhiskDurationSec;
end

keep = ~preWhisk & ~longWhisk;
end

function row = bridgeGaps(row,maxGap)
row = transpose(logical(row(:)));
if maxGap<1 || nnz(row)<2
    return
end

d = diff([false ~row false]);
starts = find(d==1);
ends = find(d==-1)-1;

for k = 1:numel(starts)
    s = starts(k); e = ends(k);
    if s>1 && e<numel(row) && row(s-1) && row(e+1) && (e-s+1)<=maxGap
        row(s:e) = true;
    end
end
end

function [len,startIdx,endIdx] = longestRun(row)
row = transpose(logical(row(:)));
len = 0; startIdx = NaN; endIdx = NaN;
if ~any(row), return; end

d = diff([false row false]);
starts = find(d==1);
ends = find(d==-1)-1;
[lengths,idx] = max(ends-starts+1);
len = lengths;
startIdx = starts(idx);
endIdx = ends(idx);
end

%% Baseline correction
function X = singleAndEventBaseline(X,t,fileIDs,animalID,dataDir,tag,win)
for r = 1:size(X,1)
    [mu,found] = singleBaselineMean(fileIDs{r},animalID,dataDir,tag);
    if found
        X(r,:) = X(r,:)-mu;
    end
end
X = eventBaseline(X,t,win);
end

function X = eventBaseline(X,t,win)
idx = t>=win(1) & t<win(2);
if ~any(idx)
    error('eventBaselineWindowSec does not overlap the event epoch.');
end
for r = 1:size(X,1)
    mu = mean(X(r,idx),'omitnan');
    if isfinite(mu), X(r,:) = X(r,:)-mu; end
end
end

function [mu,found] = singleBaselineMean(fileID,animalID,dataDir,tag)
mu = NaN; found = false;
sbPath = fullfile(dataDir,sprintf('%s_SingleBaseline.mat',animalID));
if ~exist(sbPath,'file'), return; end

persistent cachePath cacheData
if isempty(cachePath) || ~strcmp(cachePath,sbPath)
    S = load(sbPath,'-mat');
    f = fieldnames(S);
    if isempty(f), return; end
    cacheData = S.(f{1});
    cachePath = sbPath;
end

procPath = findProcFile(dataDir,animalID,fileID);
if isempty(procPath), return; end

try
    [~,fileDate,~] = GetFileInfo_FP(procPath);
    day = ConvertDate_FP(fileDate);
catch
    return
end

if ~isfield(cacheData,'global') || ~isfield(cacheData.global,day), return; end
rec = cacheData.global.(day);
if isfield(rec,'stats')
    stats = rec.stats;
elseif isfield(rec,'manualSelection') && isfield(rec.manualSelection,'stats')
    stats = rec.manualSelection.stats;
else
    return
end

try
    switch tag
        case 'CBV_P_NE',  mu = stats.CBV.P_NE.mean;
        case 'CBV_P_ACh', mu = stats.CBV.P_ACh.mean;
        case 'GFP_P_NE',  mu = stats.GFP.P_NE.mean;
        case 'GFP_P_ACh', mu = stats.GFP.P_ACh.mean;
    end
    found = isfinite(mu);
catch
    mu = NaN;
    found = false;
end
end

%% Separate-side combination
function C = combineConditions(A,B)
C = struct();
C.condition = 'Combined';
C.eventCount = A.eventCount+B.eventCount;
C.fileIDs = [A.fileIDs;B.fileIDs];
C.eventTimes = [A.eventTimes;B.eventTimes];
C.source = [A.source;B.source];
C.CBV = combineSignal(A.CBV,B.CBV);
C.GFP = combineSignal(A.GFP,B.GFP);
C.Pupil = combineSignal(A.Pupil,B.Pupil);
C.WhiskerAngle = combineSignal(A.WhiskerAngle,B.WhiskerAngle);
C.BinWhiskerAngle = combineSignal(A.BinWhiskerAngle,B.BinWhiskerAngle);
C.QCcounts.acceptedLPadSol_P_NE = A.eventCount;
C.QCcounts.acceptedRPadSol_P_ACh = B.eventCount;
C.QCcounts.accepted = C.eventCount;
end

function S = combineSignal(A,B)
if isempty(A.raw), S = B; return; end
if isempty(B.raw), S = A; return; end
n = min([size(A.raw,2),size(B.raw,2),numel(A.timeVector),numel(B.timeVector)]);
S = packSignal([A.raw(:,1:n);B.raw(:,1:n)],A.timeVector(1:n));
end

%% Population result
function Pop = makePopulation(Animals)
Pop = struct();
conds = {'LPadSol_P_NE','RPadSol_P_ACh','Combined'};
sigs = {'CBV','GFP','Pupil','WhiskerAngle','BinWhiskerAngle'};
animalNames = fieldnames(Animals);

for c = 1:numel(conds)
    for s = 1:numel(sigs)
        means = [];
        ids = {};
        counts = [];
        t = [];

        for a = 1:numel(animalNames)
            R = Animals.(animalNames{a}).(conds{c});
            X = R.(sigs{s});
            if R.eventCount<1 || isempty(X.mean), continue; end

            if isempty(means)
                means = X.mean;
                t = X.timeVector;
            else
                n = min([size(means,2),numel(X.mean),numel(t),numel(X.timeVector)]);
                means = means(:,1:n);
                t = t(1:n);
                means(end+1,:) = X.mean(1:n); %#ok<AGROW>
            end
            ids{end+1,1} = animalNames{a}; %#ok<AGROW>
            counts(end+1,1) = R.eventCount; %#ok<AGROW>
        end

        P = packSignal(means,t);
        P.animalMeans = means;
        P.animalIDs = ids;
        P.eventCountByAnimal = counts;
        P.nAnimals = size(means,1);
        P.raw = [];
        P.nEvents = [];
        Pop.(conds{c}).(sigs{s}) = P;
    end
end
end

%% EventData utilities
function E = loadEventData(dataDir,animalID)
E = [];
path = fullfile(dataDir,sprintf('%s_EventData.mat',animalID));
if ~exist(path,'file')
    d = dir(fullfile(dataDir,'*_EventData.mat'));
    if isempty(d), return; end
    path = fullfile(d(1).folder,d(1).name);
end
S = load(path,'EventData');
if isfield(S,'EventData'), E = S.EventData; end
end

function node = getNode(S,path)
node = S;
for k = 1:numel(path)
    if ~isstruct(node) || ~isfield(node,path{k})
        node = [];
        return
    end
    node = node.(path{k});
end
if ~isstruct(node) || ~isfield(node,'data'), node = []; end
end

function cols = mapEvents(node,files,times)
cols = zeros(numel(times),1);
nodeFiles = toCellstr(node.fileIDs);
nodeTimes = double(node.eventTime(:));
n = min(numel(nodeFiles),numel(nodeTimes));
nodeFiles = nodeFiles(1:n);
nodeTimes = nodeTimes(1:n);
tol = max(1/getFs(node),1e-3);

for i = 1:numel(times)
    candidates = find(strcmp(nodeFiles,files{i}));
    if isempty(candidates)
        candidates = find(cellfun(@(x)contains(x,files{i})||contains(files{i},x),nodeFiles));
    end
    if isempty(candidates), continue; end
    [dt,j] = min(abs(nodeTimes(candidates)-times(i)));
    if dt<=tol, cols(i) = candidates(j); end
end
end

function X = getTrials(data,cols)
X = double(data(:,cols))';
end

function t = eventTimeVector(node,nSamples)
Fs = getFs(node);
offset = 15;
if isfield(node,'epoch')
    if isstruct(node.epoch) && isfield(node.epoch,'offset')
        offset = double(node.epoch.offset);
        offset = offset(1);
    elseif isnumeric(node.epoch) && isscalar(node.epoch)
        offset = double(node.epoch);
    end
end
t = (0:nSamples-1)/Fs-offset;
end

function Fs = getFs(node)
Fs = 30;
if isfield(node,'samplingRate')
    x = node.samplingRate;
    if iscell(x), x = x{1}; end
    x = double(x);
    if ~isempty(x) && isfinite(x(1)), Fs = x(1); end
end
end

function c = toCellstr(x)
if iscell(x), c = cellfun(@char,x(:),'UniformOutput',false);
elseif ischar(x), c = cellstr(x);
else, c = cellstr(string(x(:)));
end
end

%% First ProcData file from each recording day
function keep = firstFileOfEachDay(eventFiles,animalID,dataDir)
keep = false(numel(eventFiles),1);
d = dir(fullfile(dataDir,sprintf('%s_*_ProcData.mat',animalID)));
if isempty(d), return; end

rec = struct('id',{},'day',{},'time',{});
for k = 1:numel(d)
    path = fullfile(d(k).folder,d(k).name);
    try
        [~,dateStr,timeStr] = GetFileInfo_FP(path);
        day = char(ConvertDate_FP(dateStr));
        sortTime = char(string(timeStr));
    catch
        day = d(k).name;
        sortTime = d(k).name;
    end

    prefix = [animalID '_'];
    suffix = '_ProcData.mat';
    if ~startsWith(d(k).name,prefix) || ~endsWith(d(k).name,suffix), continue; end
    id = extractBetween(d(k).name,strlength(prefix)+1, ...
        strlength(d(k).name)-strlength(suffix));
    rec(end+1) = struct('id',char(id),'day',day,'time',sortTime); %#ok<AGROW>
end

firstIDs = {};
days = unique({rec.day});
for k = 1:numel(days)
    idx = find(strcmp({rec.day},days{k}));
    [~,ord] = sort(lower(string({rec(idx).time})));
    firstIDs{end+1,1} = rec(idx(ord(1))).id; %#ok<AGROW>
end

for k = 1:numel(eventFiles)
    id = eventFiles{k};
    keep(k) = any(strcmp(firstIDs,id));
    if ~keep(k)
        keep(k) = any(cellfun(@(x)contains(x,id)||contains(id,x),firstIDs));
    end
end
end

function path = findProcFile(dataDir,animalID,fileID)
path = fullfile(dataDir,sprintf('%s_%s_ProcData.mat',animalID,fileID));
if exist(path,'file'), return; end
d = dir(fullfile(dataDir,sprintf('%s_%s*_ProcData.mat',animalID,fileID)));
if isempty(d), path = ''; else, path = fullfile(d(1).folder,d(1).name); end
end

%% Result packaging
function R = emptyCondition(D)
R.condition = D.field;
R.stimName = D.stim;
R.side = D.side;
R.eventCount = 0;
R.fileIDs = cell(0,1);
R.eventTimes = zeros(0,1);
R.source = cell(0,1);
R.CBV = packSignal([],[]);
R.GFP = packSignal([],[]);
R.Pupil = packSignal([],[]);
R.WhiskerAngle = packSignal([],[]);
R.BinWhiskerAngle = packSignal([],[]);
R.QC = table();
R.QCcounts = struct('totalStim',0,'firstHour',0,'matched',0, ...
    'preWhiskRejected',0,'longWhiskRejected',0,'accepted',0);
end

function S = packSignal(X,t)
S.timeVector = t;
S.raw = X;
S.nEvents = size(X,1);
if isempty(X)
    S.mean = [];
    S.CI95 = [];
    return
end
S.mean = mean(X,1,'omitnan');
n = sum(isfinite(X),1);
sem = std(X,0,1,'omitnan')./sqrt(max(n,1));
tcrit = nan(size(n));
idx = n>=2;
tcrit(idx) = tinv(0.975,n(idx)-1);
S.CI95 = [S.mean-tcrit.*sem;S.mean+tcrit.*sem];
end
