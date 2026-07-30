function Results = Compare_DMSO_CNO_EventGroups_RawTracesOnly(animalIDs, varargin)
% Compare_DMSO_CNO_EventGroups_RawTracesOnly
% -------------------------------------------------------------------------
% Standalone raw-trace-only comparison for DMSO vs CNO.
%
% Run from:
%   K:\CaMKIIa_GI_DREADD
%
% Expected folders:
%   K:\CaMKIIa_GI_DREADD\DMSO
%   K:\CaMKIIa_GI_DREADD\CNO
%
% This version plots:
%   - all individual raw event traces
%   - condition mean trace
%   - mean +/- SEM or 95% CI shaded error
%
% It does NOT calculate stats, peaks, AUC, or paired tests.
%
% Example:
%   cd('K:\CaMKIIa_GI_DREADD')
%   animalIDs = {'NEACh083','NEACh084','NEACh085'};
%
%   Results = Compare_DMSO_CNO_EventGroups_RawTracesOnly(animalIDs, ...
%       'saveFigs','y', ...
%       'useSleepCats',true, ...
%       'sleepCat','All', ...
%       'errorType','SEM', ...
%       'applyFilteringToRaw',false);
% -------------------------------------------------------------------------

%% -------------------- options --------------------
if nargin < 1 || isempty(animalIDs)
    animalIDs = {};
end
animalIDs = cellstr(string(animalIDs));

p = inputParser;
addParameter(p,'rootFolder',pwd,@(s)ischar(s)||isstring(s));
addParameter(p,'controlFolder','DMSO',@(s)ischar(s)||isstring(s));
addParameter(p,'drugFolder','CNO',@(s)ischar(s)||isstring(s));
addParameter(p,'saveFigs','y',@(s)ischar(s)||isstring(s));
addParameter(p,'useSleepCats',true,@islogical);
addParameter(p,'sleepCat','All',@(s)ischar(s)||isstring(s));
addParameter(p,'Fs',30,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'xLim',[-5 15],@(x)isnumeric(x)&&numel(x)==2);

% Raw trace plotting options
addParameter(p,'errorType','SEM',@(s)ischar(s)||isstring(s)); % 'SEM' or 'CI95'
addParameter(p,'plotRawTraces',true,@islogical);
addParameter(p,'rawLineWidth',0.25,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'meanLineWidth',2.4,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'errorAlpha',0.22,@(x)isnumeric(x)&&isscalar(x));

% Keep false for true raw traces from the result structure.
% Set true only if you want to filter the displayed raw traces.
addParameter(p,'applyFilteringToRaw',false,@islogical);

% Filtering options, only used if applyFilteringToRaw = true
addParameter(p,'useMedianFilter',true,@islogical);
addParameter(p,'medFiltWin',15,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'useLPF',true,@islogical);
addParameter(p,'lpCutoff',1,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'lpOrder',3,@(x)isnumeric(x)&&isscalar(x));

parse(p,varargin{:});
opts = p.Results;

opts.rootFolder = char(string(opts.rootFolder));
opts.controlFolder = char(string(opts.controlFolder));
opts.drugFolder = char(string(opts.drugFolder));
opts.sleepCat = char(string(opts.sleepCat));
opts.saveFigs = char(string(opts.saveFigs));
opts.errorType = char(string(opts.errorType));

opts.medFiltWin = round(opts.medFiltWin);
if mod(opts.medFiltWin,2)==0
    opts.medFiltWin = opts.medFiltWin + 1;
end

%% -------------------- colors and style --------------------
% DMSO = blue/gray
% CNO  = red/pink
COL.DMSO.mean  = [0.05 0.25 0.65];
COL.DMSO.raw   = [0.72 0.80 0.92];
COL.DMSO.error = [0.30 0.50 0.85];

COL.CNO.mean   = [0.80 0.05 0.05];
COL.CNO.raw    = [0.95 0.70 0.70];
COL.CNO.error  = [0.90 0.35 0.35];

fontName = 'Arial';
fontSizeAx = 14;
fontSizeLab = 16;
fontSizeTitle = 16;

outDir = fullfile(opts.rootFolder,'DMSO_vs_CNO_RawTracesOnly');
if ~exist(outDir,'dir')
    mkdir(outDir);
end

%% -------------------- load result files --------------------
condNames = {'DMSO','CNO'};
condFolders = {opts.controlFolder, opts.drugFolder};

Data = struct();

for cc = 1:numel(condNames)

    cName = condNames{cc};
    cRoot = fullfile(opts.rootFolder, condFolders{cc});

    Data.(cName).root = cRoot;
    Data.(cName).stim     = loadEventResult(cRoot,'stim',opts.useSleepCats);
    Data.(cName).whisk    = loadEventResult(cRoot,'whisk',opts.useSleepCats);
    Data.(cName).movement = loadEventResult(cRoot,'movement',opts.useSleepCats);

end

% If animalIDs is empty, use common animals from DMSO and CNO.
if isempty(animalIDs)
    ids1 = allAnimalIDs(Data.DMSO);
    ids2 = allAnimalIDs(Data.CNO);
    animalIDs = intersect(ids1, ids2, 'stable');
end

if isempty(animalIDs)
    error('No animalIDs supplied and no common animals found between DMSO and CNO.');
end

fprintf('\nPlotting DMSO vs CNO raw traces for %d selected animals:\n', numel(animalIDs));
fprintf('  %s\n', strjoin(animalIDs, ', '));
fprintf('Root folder: %s\n\n', opts.rootFolder);

%% -------------------- output structure --------------------
Results = struct();
Results.opts = opts;
Results.animalIDsRequested = animalIDs;
Results.outDir = outDir;

%% -------------------- STIM --------------------
stimPanels = {'Ipsi','Contra','Auditory'};

for pp = 1:numel(stimPanels)

    panelName = stimPanels{pp};

    C = struct();

    for cc = 1:numel(condNames)
        cName = condNames{cc};
        C.(cName) = collectStimPanelByAnimal(Data.(cName).stim.R, animalIDs, panelName, opts.sleepCat);
    end

    ttl = sprintf('Stim - %s', panelName);
    figName = sprintf('Stim_%s_DMSO_vs_CNO_RawTracesOnly', panelName);

    Results.stim.(panelName) = plotRawTraceComparison(C, ttl, figName, outDir, opts, COL, ...
        fontName, fontSizeAx, fontSizeLab, fontSizeTitle);

end

%% -------------------- WHISK --------------------
whiskBins = union(listSubgroups(Data.DMSO.whisk.R, animalIDs), ...
                  listSubgroups(Data.CNO.whisk.R, animalIDs), 'stable');

whiskBins = sortWhiskBins(whiskBins);

for bb = 1:numel(whiskBins)

    binName = whiskBins{bb};

    C = struct();

    for cc = 1:numel(condNames)
        cName = condNames{cc};
        C.(cName) = collectSubgroupByAnimal(Data.(cName).whisk.R, animalIDs, binName, opts.sleepCat);
    end

    cleanBin = matlab.lang.makeValidName(binName);
    ttl = sprintf('Whisk - %s', prettyBinName(binName));
    figName = sprintf('Whisk_%s_DMSO_vs_CNO_RawTracesOnly', cleanBin);

    Results.whisk.(cleanBin) = plotRawTraceComparison(C, ttl, figName, outDir, opts, COL, ...
        fontName, fontSizeAx, fontSizeLab, fontSizeTitle);

end

%% -------------------- MOVEMENT --------------------
moveBins = union(listSubgroups(Data.DMSO.movement.R, animalIDs), ...
                 listSubgroups(Data.CNO.movement.R, animalIDs), 'stable');

moveBins = sortMovementBins(moveBins);

for bb = 1:numel(moveBins)

    binName = moveBins{bb};

    C = struct();

    for cc = 1:numel(condNames)
        cName = condNames{cc};
        C.(cName) = collectSubgroupByAnimal(Data.(cName).movement.R, animalIDs, binName, opts.sleepCat);
    end

    cleanBin = matlab.lang.makeValidName(binName);
    ttl = sprintf('Movement - %s', prettyBinName(binName));
    figName = sprintf('Movement_%s_DMSO_vs_CNO_RawTracesOnly', cleanBin);

    Results.movement.(cleanBin) = plotRawTraceComparison(C, ttl, figName, outDir, opts, COL, ...
        fontName, fontSizeAx, fontSizeLab, fontSizeTitle);

end

%% -------------------- save Results --------------------
save(fullfile(outDir,'DMSO_vs_CNO_RawTracesOnly_Results.mat'),'Results','-v7.3');

fprintf('\nDone. Raw trace figures saved in:\n  %s\n', outDir);

end

%% =====================================================================
%                              LOADERS
% =====================================================================
function S = loadEventResult(rootFolder, whichCat, useSleepCats)

S = struct('R',struct(),'path','','varName','');

switch lower(whichCat)

    case 'stim'
        if useSleepCats
            files = {'Stim_results_sleep_SingleBaseline.mat','Stim_results_sleep.mat'};
        else
            files = {'Stim_results_SingleBaseline.mat','Stim_results.mat'};
        end
        varName = 'Stim_results';

    case 'whisk'
        if useSleepCats
            files = {'Whisk_results_sleep_SingleBaseline.mat','Whisk_results_sleep.mat'};
        else
            files = {'Whisk_results_SingleBaseline.mat','Whisk_results.mat'};
        end
        varName = 'Whisk_results';

    case 'movement'
        if useSleepCats
            files = {'Movement_results_sleep_SingleBaseline.mat','Movement_results_sleep.mat'};
        else
            files = {'Movement_results_SingleBaseline.mat','Movement_results.mat'};
        end
        varName = 'Movement_results';

    otherwise
        error('Unknown event category: %s', whichCat);
end

resPath = '';

for ii = 1:numel(files)
    pth = fullfile(rootFolder, files{ii});
    if exist(pth,'file') == 2
        resPath = pth;
        break
    end
end

if isempty(resPath)
    warning('No %s result file found in %s', whichCat, rootFolder);
    return
end

M = load(resPath);

if isfield(M, varName)
    R = M.(varName);
else
    fns = fieldnames(M);
    R = struct();

    for ii = 1:numel(fns)
        if isstruct(M.(fns{ii}))
            R = M.(fns{ii});
            varName = fns{ii};
            break
        end
    end
end

S.R = R;
S.path = resPath;
S.varName = varName;

fprintf('Loaded %s\n', resPath);

end

function ids = allAnimalIDs(S)

ids = {};
fns = fieldnames(S);

for ii = 1:numel(fns)

    v = S.(fns{ii});

    if isstruct(v) && isfield(v,'R') && isstruct(v.R)
        ids = union(ids, fieldnames(v.R), 'stable');
    end

end

end

%% =====================================================================
%                         COLLECTION: STIM
% =====================================================================
function A = collectStimPanelByAnimal(R, animalIDs, panelName, catName)
% Mapping:
%
%   P_ACh side / left-side CBV:
%       Ipsi     = LPadSol
%       Contra   = RPadSol
%       Auditory = AudSol
%
%   P_NE side / right-side CBV:
%       Ipsi     = RPadSol
%       Contra   = LPadSol
%       Auditory = AudSol

A = initAnimalStruct(animalIDs);

if isempty(R) || ~isstruct(R)
    return
end

for i = 1:numel(animalIDs)

    id = animalIDs{i};

    if ~isfield(R,id)
        continue
    end

    m = R.(id);

    switch lower(panelName)

        case 'ipsi'
            solLH = 'LPadSol';
            solRH = 'RPadSol';

        case 'contra'
            solLH = 'RPadSol';
            solRH = 'LPadSol';

        case 'auditory'
            solLH = 'AudSol';
            solRH = 'AudSol';

        otherwise
            error('Unknown stim panel: %s', panelName);
    end

    if isfield(m, solLH)

        SS = chooseCatNode(m.(solLH), catName);

        A.(id).CBV_LH      = getSignalMatrix(SS, 'CBV', 'P_ACh');
        A.(id).CaMKIIa_RH  = getSignalMatrix(SS, 'GFP', 'P_ACh');

    end

    if isfield(m, solRH)

        SS = chooseCatNode(m.(solRH), catName);

        A.(id).CBV_RH      = getSignalMatrix(SS, 'CBV', 'P_NE');
        A.(id).CaMKIIa_LH  = getSignalMatrix(SS, 'GFP', 'P_NE');

    end

end

end

%% =====================================================================
%                    COLLECTION: WHISK / MOVEMENT
% =====================================================================
function A = collectSubgroupByAnimal(R, animalIDs, subgroupName, catName)

A = initAnimalStruct(animalIDs);

if isempty(R) || ~isstruct(R)
    return
end

for i = 1:numel(animalIDs)

    id = animalIDs{i};

    if ~isfield(R,id)
        continue
    end

    if ~isfield(R.(id), subgroupName)
        continue
    end

    SS = chooseCatNode(R.(id).(subgroupName), catName);

    A.(id).CBV_LH      = getSignalMatrix(SS, 'CBV', 'P_ACh');
    A.(id).CBV_RH      = getSignalMatrix(SS, 'CBV', 'P_NE');
    A.(id).CaMKIIa_LH  = getSignalMatrix(SS, 'GFP', 'P_NE');
    A.(id).CaMKIIa_RH  = getSignalMatrix(SS, 'GFP', 'P_ACh');

end

end

function A = initAnimalStruct(animalIDs)

A = struct();

for i = 1:numel(animalIDs)

    id = animalIDs{i};

    A.(id) = struct( ...
        'CBV_LH',[], ...
        'CBV_RH',[], ...
        'CaMKIIa_LH',[], ...
        'CaMKIIa_RH',[]);

end

end

function SS = chooseCatNode(node, catName)

SS = node;

if isstruct(node) && isfield(node, catName) && isstruct(node.(catName))
    SS = node.(catName);
elseif isstruct(node) && isfield(node,'All') && strcmpi(catName,'All') && isstruct(node.All)
    SS = node.All;
end

end

function groups = listSubgroups(R, animalIDs)

groups = {};

if isempty(R) || ~isstruct(R)
    return
end

for i = 1:numel(animalIDs)

    id = animalIDs{i};

    if ~isfield(R,id)
        continue
    end

    fns = fieldnames(R.(id));

    for k = 1:numel(fns)

        v = R.(id).(fns{k});

        if isstruct(v)
            groups = union(groups, fns(k), 'stable');
        end

    end

end

bad = {'All','Awake','NREM','REM','NREM_nW','REM_nW','NREM_W','REM_W'};
groups = setdiff(groups, bad, 'stable');

end

function bins = sortWhiskBins(bins)

order = {'0p5_to_2','0_5_to_2','0.5_to_2','2_to_5','5_to_Inf','5_to_inf','gt5','over5'};
bins = sortByPattern(bins, order);

end

function bins = sortMovementBins(bins)

order = {'2p5_to_5','2.5_to_5','2_5_to_5','5_to_10','10_to_Inf','10_to_inf','gt10','over10'};
bins = sortByPattern(bins, order);

end

function out = sortByPattern(in, patterns)

out = {};
used = false(size(in));

for p = 1:numel(patterns)

    for i = 1:numel(in)

        if used(i)
            continue
        end

        if contains(lower(in{i}), lower(patterns{p}))
            out{end+1} = in{i}; %#ok<AGROW>
            used(i) = true;
        end

    end

end

out = [out, in(~used)];

end

function s = prettyBinName(s)

s = strrep(s,'p','.');
s = strrep(s,'_to_',' to ');
s = strrep(s,'_Inf','+');
s = strrep(s,'_inf','+');
s = strrep(s,'_',' ');

end

%% =====================================================================
%                         RAW TRACE PLOTTING
% =====================================================================
function Out = plotRawTraceComparison(C, mainTitle, figName, outDir, opts, COL, ...
                                      fontName, fontSizeAx, fontSizeLab, fontSizeTitle)

signals = {'CBV_LH','CBV_RH','CaMKIIa_LH','CaMKIIa_RH'};
signalTitles = {'CBV LH','CBV RH','CaMKIIa LH','CaMKIIa RH'};
condNames = {'DMSO','CNO'};

Out = struct();
Out.title = mainTitle;
Out.figName = figName;
Out.rawSummary = struct();

f = figure('Name',figName,'Color','w','Position',[100 100 1000 820]);

tlo = tiledlayout(f,2,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

sgtitle(tlo, mainTitle, ...
    'FontName',fontName, ...
    'FontSize',fontSizeTitle+2, ...
    'FontWeight','bold');

for ss = 1:numel(signals)

    sig = signals{ss};

    ax = nexttile(tlo);
    hold(ax,'on');

    for cc = 1:numel(condNames)

        cName = condNames{cc};

        [Xall, t, animalIDsUsed, nEventsByAnimal] = pooledRawEventTraces(C.(cName), sig, opts);

        Out.rawSummary.(sig).(cName).animalIDs = animalIDsUsed;
        Out.rawSummary.(sig).(cName).nEventsByAnimal = nEventsByAnimal;
        Out.rawSummary.(sig).(cName).nTotalEvents = size(Xall,1);

        if isempty(Xall) || isempty(t)
            continue
        end

        % -------------------------------------------------------------
        % Plot ONLY individual raw traces.
        % No mean.
        % No SEM.
        % No CI.
        % -------------------------------------------------------------
        hRaw = plot(ax, t, Xall', '-', ...
            'LineWidth', opts.rawLineWidth, ...
            'Color', COL.(cName).raw);

        % Only show one legend entry per condition.
        if ~isempty(hRaw)
            set(hRaw, 'HandleVisibility','off');
            set(hRaw(1), ...
                'HandleVisibility','on', ...
                'DisplayName', sprintf('%s raw traces, n=%d events', cName, size(Xall,1)));
        end

    end

    title(ax, signalTitles{ss}, ...
        'FontName',fontName, ...
        'FontSize',fontSizeTitle);

    xlabel(ax,'Time (s)', ...
        'FontName',fontName, ...
        'FontSize',fontSizeLab);

    ylabel(ax,'\DeltaF/F or \DeltaCBV (%)', ...
        'FontName',fontName, ...
        'FontSize',fontSizeLab);

    xlim(ax, opts.xLim);

    xline(ax,0,'k-', ...
        'LineWidth',1, ...
        'HandleVisibility','off');

    yline(ax,0,'k-', ...
        'LineWidth',0.5, ...
        'HandleVisibility','off');

    box(ax,'off');
    axis(ax,'square');

    set(ax, ...
        'FontName',fontName, ...
        'FontSize',fontSizeAx, ...
        'TickDir','out');

    if ss == 1
        L = legend(ax,'Location','best');
        set(L,'Box','off','FontName',fontName,'FontSize',11);
    end

end

if strcmpi(opts.saveFigs,'y')

    savefig(f, fullfile(outDir,[figName '.fig']));

    print(f, fullfile(outDir,[figName '.png']), ...
        '-dpng','-r300');

    print(f, fullfile(outDir,[figName '.pdf']), ...
        '-dpdf','-vector','-bestfit');

end

end

function [Xall, t, animalIDsUsed, nEventsByAnimal] = pooledRawEventTraces(A, sig, opts)

Xcells = {};
animalIDsUsed = {};
nEventsByAnimal = [];

t = [];

if isempty(A) || ~isstruct(A)
    Xall = [];
    return
end

ids = fieldnames(A);

for i = 1:numel(ids)

    id = ids{i};

    if ~isfield(A.(id), sig)
        continue
    end

    X = A.(id).(sig);

    % Clean matrix only.
    % This keeps every row as an individual event trace.
    X = cleanMatrix(X);

    if isempty(X)
        continue
    end

    % Optional filtering.
    % Default is false so traces remain raw.
    if opts.applyFilteringToRaw
        X = preprocessEvents(X, opts);
    end

    if isempty(X)
        continue
    end

    Xcells{end+1} = X; %#ok<AGROW>
    animalIDsUsed{end+1,1} = id; %#ok<AGROW>
    nEventsByAnimal(end+1,1) = size(X,1); %#ok<AGROW>

end

if isempty(Xcells)
    Xall = [];
    t = [];
    return
end

% Concatenate only if all traces have the same sample length.
nSamples = cellfun(@(x) size(x,2), Xcells);

if numel(unique(nSamples)) == 1

    Xall = vertcat(Xcells{:});
    t = buildTimeVec(size(Xall,2), opts.Fs);

else

    % If trace lengths differ, center crop all traces to the shortest length.
    nTarget = min(nSamples);

    for k = 1:numel(Xcells)
        Xcells{k} = centerCropEvents(Xcells{k}, nTarget);
    end

    Xall = vertcat(Xcells{:});
    t = buildTimeVec(size(Xall,2), opts.Fs);

    warning('%s had unequal trace lengths across animals. Center-cropped to %d samples.', sig, nTarget);

end

end

function Xcrop = centerCropEvents(X, nTarget)

n = size(X,2);

if n == nTarget
    Xcrop = X;
    return
end

centerIdx = ceil(n/2);
halfWin = floor(nTarget/2);

startIdx = centerIdx - halfWin;
endIdx = startIdx + nTarget - 1;

if startIdx < 1
    startIdx = 1;
    endIdx = nTarget;
end

if endIdx > n
    endIdx = n;
    startIdx = n - nTarget + 1;
end

Xcrop = X(:,startIdx:endIdx);

end

function [mu, errLow, errHigh] = meanErrorTrace(X, errorType)

if isempty(X)

    mu = [];
    errLow = [];
    errHigh = [];
    return

end

Neff = sum(~isnan(X),1);

mu = mean(X,1,'omitnan');
sd = std(X,0,1,'omitnan');
sem = sd ./ sqrt(max(Neff,1));

switch lower(errorType)

    case 'sem'

        errLow = mu - sem;
        errHigh = mu + sem;

    case {'ci','ci95','95ci'}

        tcrit = tinv(0.975, max(Neff-1,1));
        tcrit(Neff < 2) = NaN;

        ci = tcrit .* sem;

        errLow = mu - ci;
        errHigh = mu + ci;

    otherwise

        warning('Unknown errorType "%s". Using SEM.', errorType);

        errLow = mu - sem;
        errHigh = mu + sem;

end

end

function errorPatch(ax, t, errLow, errHigh, colorRGB, alphaVal)

if isempty(t) || isempty(errLow) || isempty(errHigh)
    return
end

patch(ax, ...
    [t fliplr(t)], ...
    [errLow fliplr(errHigh)], ...
    colorRGB, ...
    'FaceAlpha', alphaVal, ...
    'EdgeColor','none', ...
    'HandleVisibility','off', ...
    'HitTest','off', ...
    'PickableParts','none');

end

%% =====================================================================
%                         SIGNAL EXTRACTION HELPERS
% =====================================================================
function X = getSignalMatrix(SS, blockName, hemiTag)
% Flexible extractor for layouts such as:
%   SS.CBV.P_NE.data
%   SS.GFP.P_ACh.data
%   SS.P_NE.CBV.data
%   SS.P_ACh.GFP.data
% and nested structures containing numeric event x sample matrices.

X = [];

if isempty(SS) || ~isstruct(SS)
    return
end

tryPaths = {
    {blockName, hemiTag, 'data'}
    {blockName, hemiTag}
    {hemiTag, blockName, 'data'}
    {hemiTag, blockName}
    {[blockName '_' hemiTag], 'data'}
    {[blockName '_' hemiTag]}
    };

for p = 1:numel(tryPaths)

    v = getPathValue(SS, tryPaths{p});
    X = matrixFromValue(v);

    if ~isempty(X)
        return
    end

end

allCandidates = {};
allCandidates = searchStruct(SS, '', blockName, hemiTag, allCandidates);

if ~isempty(allCandidates)

    scores = zeros(numel(allCandidates),1);

    for i = 1:numel(allCandidates)

        M = allCandidates{i};
        scores(i) = size(M,2) + 0.01*size(M,1);

    end

    [~,best] = max(scores);
    X = allCandidates{best};

end

end

function v = getPathValue(S, pathParts)

v = S;

for i = 1:numel(pathParts)

    key = pathParts{i};

    if isstruct(v) && isfield(v, key)
        v = v.(key);
    else
        v = [];
        return
    end

end

end

function X = matrixFromValue(v)

X = [];

if isnumeric(v) && ~isempty(v)

    X = cleanMatrix(v);

elseif isstruct(v)

    preferred = {'data','Data','traces','Traces','eventData','EventData','mean','Mean'};

    for i = 1:numel(preferred)

        if isfield(v, preferred{i}) && isnumeric(v.(preferred{i}))

            X = cleanMatrix(v.(preferred{i}));

            if ~isempty(X)
                return
            end

        end

    end

end

end

function candidates = searchStruct(S, path, blockName, hemiTag, candidates)

fns = fieldnames(S);

for i = 1:numel(fns)

    key = fns{i};
    v = S.(key);

    newPath = [path '/' key]; %#ok<AGROW>

    if isnumeric(v)

        if contains(lower(newPath), lower(blockName)) && contains(lower(newPath), lower(hemiTag))

            M = cleanMatrix(v);

            if ~isempty(M)
                candidates{end+1} = M; %#ok<AGROW>
            end

        end

    elseif isstruct(v)

        if contains(lower(newPath), lower(blockName)) && contains(lower(newPath), lower(hemiTag))

            M = matrixFromValue(v);

            if ~isempty(M)
                candidates{end+1} = M; %#ok<AGROW>
            end

        end

        candidates = searchStruct(v, newPath, blockName, hemiTag, candidates);

    end

end

end

function X = cleanMatrix(X)

if isempty(X) || ~isnumeric(X)
    X = [];
    return
end

X = double(X);
X = squeeze(X);

if isempty(X)
    return
end

if isvector(X)
    X = X(:).';
end

% Event matrices should be events x time.
% If it looks transposed, flip it.
if size(X,1) > size(X,2) && size(X,1) > 100 && size(X,2) < 100
    X = X.';
end

% Reject scalars or very small arrays.
if size(X,2) < 10
    X = [];
end

end

%% =====================================================================
%                         PREPROCESSING HELPERS
% =====================================================================
function X = preprocessEvents(X, opts)

if isempty(X)
    return
end

X = cleanMatrix(X);

if isempty(X)
    return
end

if opts.useMedianFilter && size(X,2) >= opts.medFiltWin

    try
        X = medfilt1(X, opts.medFiltWin, [], 2, 'omitnan','truncate');
    catch
        X = medfilt1(X, opts.medFiltWin, [], 2);
    end

end

if opts.useLPF

    try

        [b,a] = butter(opts.lpOrder, opts.lpCutoff/(opts.Fs/2), 'low');

        minLen = 3 * max(numel(a),numel(b));

        if size(X,2) > minLen
            X = filtfilt(b,a,X')';
        end

    catch ME

        warning('LPF skipped: %s', ME.message);

    end

end

end

function t = buildTimeVec(nSamples, Fs)
% Matches common 30 s event window convention: -15 to +15 s.
% For other lengths, event is centered at t = 0.

t = ((1:nSamples) - ceil(nSamples/2)) / Fs;

end