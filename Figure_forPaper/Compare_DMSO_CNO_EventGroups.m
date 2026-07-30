function Results = Compare_DMSO_CNO_EventGroups(animalIDs, varargin)
% Compare_DMSO_CNO_EventGroups
% -------------------------------------------------------------------------
% Run this from: K:\CaMKIIa_GI_DREADD
%
% This compares two conditions stored in:
%   K:\CaMKIIa_GI_DREADD\DMSO
%   K:\CaMKIIa_GI_DREADD\CNO
%
% It makes separate 2x2 figures for:
%   STIM: Ipsi, Contra, Auditory
%   WHISK: each whisk duration bin
%   MOVEMENT: each movement duration bin
%
% Each 2x2 figure is:
%   top left     = CBV LH  (CBV from P_ACh side in the original code)
%   top right    = CBV RH  (CBV from P_NE side in the original code)
%   bottom left  = CaMKIIa LH (GFP_NE in the original code)
%   bottom right = CaMKIIa RH (GFP_ACh in the original code)
%
% For stats, the code calculates animal-level metrics first, then performs
% paired t-tests between DMSO and CNO using the animals present in both.
%
% Metrics:
%   CBV: peak value, peak time, negative peak value, negative peak time, AUC 0-5 s
%   GFP: peak value, peak time, AUC 0-5 s
%
% Example:
%   cd('K:\CaMKIIa_GI_DREADD')
%   animalIDs = {'NEACh083','NEACh084','NEACh085'};
%   Results = Compare_DMSO_CNO_EventGroups(animalIDs, ...
%       'saveFigs','y', ...
%       'useSleepCats',true, ...
%       'sleepCat','All');
%
% Optional selected animals:
%   Results = Compare_DMSO_CNO_EventGroups({'NEACh083','NEACh085'});
%
% Notes:
%   This is intentionally standalone. It does not require the plotting
%   helper subfunctions from Plot_Events_Sleep_Categories_SingleBaseline.
% -------------------------------------------------------------------------

%% -------------------- options --------------------
if nargin < 1 || isempty(animalIDs)
    animalIDs = {}; % if empty, use common animals found in both folders
end
animalIDs = cellstr(string(animalIDs));

p = inputParser;
addParameter(p,'rootFolder',pwd,@(s)ischar(s)||isstring(s));
addParameter(p,'controlFolder','DMSO',@(s)ischar(s)||isstring(s));
addParameter(p,'drugFolder','CNO',@(s)ischar(s)||isstring(s));
addParameter(p,'saveFigs','y',@(s)ischar(s)||isstring(s));
addParameter(p,'saveStats','y',@(s)ischar(s)||isstring(s));
addParameter(p,'useSleepCats',true,@islogical);
addParameter(p,'sleepCat','All',@(s)ischar(s)||isstring(s));
addParameter(p,'Fs',30,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'xLim',[-5 15],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'statWindow',[0 5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'peakWindow',[0 5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'negPeakWindow',[0 10],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'useMedianFilter',true,@islogical);
addParameter(p,'medFiltWin',15,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'useLPF',true,@islogical);
addParameter(p,'lpCutoff',1,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'lpOrder',3,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'plotIndividualAnimals',false,@islogical); % animal mean traces as thin lines
addParameter(p,'statsAlpha',0.05,@(x)isnumeric(x)&&isscalar(x));
parse(p,varargin{:});
opts = p.Results;
opts.rootFolder = char(string(opts.rootFolder));
opts.controlFolder = char(string(opts.controlFolder));
opts.drugFolder = char(string(opts.drugFolder));
opts.sleepCat = char(string(opts.sleepCat));
opts.saveFigs = char(string(opts.saveFigs));
opts.saveStats = char(string(opts.saveStats));

opts.medFiltWin = round(opts.medFiltWin);
if mod(opts.medFiltWin,2)==0
    opts.medFiltWin = opts.medFiltWin + 1;
end

%% -------------------- colors and style --------------------
COL.DMSO = [0.15 0.15 0.15];
COL.CNO  = [0.85 0.10 0.10];
COL.CIalpha = 0.18;
fontName = 'Arial';
fontSizeAx = 14;
fontSizeLab = 16;
fontSizeTitle = 16;

outDir = fullfile(opts.rootFolder,'DMSO_vs_CNO_GroupComparison');
if ~exist(outDir,'dir'), mkdir(outDir); end

%% -------------------- load all result files --------------------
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

% If animalIDs is empty, use animals common to DMSO and CNO across any loaded result.
if isempty(animalIDs)
    ids1 = allAnimalIDs(Data.DMSO);
    ids2 = allAnimalIDs(Data.CNO);
    animalIDs = intersect(ids1, ids2, 'stable');
end
if isempty(animalIDs)
    error('No animalIDs supplied and no common animals found between DMSO and CNO.');
end

fprintf('\nRunning DMSO vs CNO comparison for %d selected animals:\n', numel(animalIDs));
fprintf('  %s\n', strjoin(animalIDs, ', '));
fprintf('Root: %s\n\n', opts.rootFolder);

%% -------------------- organize comparisons --------------------
Results = struct();
Results.opts = opts;
Results.animalIDsRequested = animalIDs;
Results.outDir = outDir;

% STIM: exactly 3 figures, one each for Ipsi, Contra, Auditory.
stimPanels = {'Ipsi','Contra','Auditory'};
for pp = 1:numel(stimPanels)
    panelName = stimPanels{pp};
    C = struct();
    for cc = 1:numel(condNames)
        cName = condNames{cc};
        C.(cName) = collectStimPanelByAnimal(Data.(cName).stim.R, animalIDs, panelName, opts.sleepCat);
    end
    ttl = sprintf('Stim - %s', panelName);
    figName = sprintf('Stim_%s_DMSO_vs_CNO', panelName);
    Results.stim.(panelName) = analyzeAndPlotComparison(C, ttl, figName, outDir, opts, COL, fontName, fontSizeAx, fontSizeLab, fontSizeTitle);
end

% WHISK: all bins detected from either condition.
whiskBins = union(listSubgroups(Data.DMSO.whisk.R, animalIDs), listSubgroups(Data.CNO.whisk.R, animalIDs), 'stable');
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
    figName = sprintf('Whisk_%s_DMSO_vs_CNO', cleanBin);
    Results.whisk.(cleanBin) = analyzeAndPlotComparison(C, ttl, figName, outDir, opts, COL, fontName, fontSizeAx, fontSizeLab, fontSizeTitle);
end

% MOVEMENT: all bins detected from either condition.
moveBins = union(listSubgroups(Data.DMSO.movement.R, animalIDs), listSubgroups(Data.CNO.movement.R, animalIDs), 'stable');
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
    figName = sprintf('Movement_%s_DMSO_vs_CNO', cleanBin);
    Results.movement.(cleanBin) = analyzeAndPlotComparison(C, ttl, figName, outDir, opts, COL, fontName, fontSizeAx, fontSizeLab, fontSizeTitle);
end

%% -------------------- save stats/output --------------------
if strcmpi(opts.saveStats,'y')
    save(fullfile(outDir,'DMSO_vs_CNO_ComparisonResults.mat'),'Results','-v7.3');

    % Also make one easy-to-open CSV table.
    T = flattenStatsToTable(Results);
    if ~isempty(T)
        writetable(T, fullfile(outDir,'DMSO_vs_CNO_PairedStats.csv'));
    end
end

fprintf('\nDone. Outputs saved in:\n  %s\n', outDir);
end

%% =====================================================================
%                        LOADERS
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
%                        COLLECTION: STIM
% =====================================================================
function A = collectStimPanelByAnimal(R, animalIDs, panelName, catName)
% Replicates the key mapping from the original single-condition function:
%   P_ACh side / left hemisphere:
%       Ipsi=LPadSol, Contra=RPadSol, Auditory=AudSol
%   P_NE side / right hemisphere:
%       Ipsi=RPadSol, Contra=LPadSol, Auditory=AudSol
A = initAnimalStruct(animalIDs);

for i = 1:numel(animalIDs)
    id = animalIDs{i};
    if ~isfield(R,id), continue; end
    m = R.(id);

    switch lower(panelName)
        case 'ipsi'
            solLH = 'LPadSol'; solRH = 'RPadSol';
        case 'contra'
            solLH = 'RPadSol'; solRH = 'LPadSol';
        case 'auditory'
            solLH = 'AudSol';  solRH = 'AudSol';
        otherwise
            error('Unknown stim panel: %s', panelName);
    end

    if isfield(m, solLH)
        SS = chooseCatNode(m.(solLH), catName);
        A.(id).CBV_LH    = getSignalMatrix(SS, 'CBV', 'P_ACh');
        A.(id).CaMKIIa_RH = getSignalMatrix(SS, 'GFP', 'P_ACh');
    end
    if isfield(m, solRH)
        SS = chooseCatNode(m.(solRH), catName);
        A.(id).CBV_RH    = getSignalMatrix(SS, 'CBV', 'P_NE');
        A.(id).CaMKIIa_LH = getSignalMatrix(SS, 'GFP', 'P_NE');
    end
end
end

%% =====================================================================
%                        COLLECTION: WHISK/MOVEMENT
% =====================================================================
function A = collectSubgroupByAnimal(R, animalIDs, subgroupName, catName)
A = initAnimalStruct(animalIDs);
for i = 1:numel(animalIDs)
    id = animalIDs{i};
    if ~isfield(R,id) || ~isfield(R.(id), subgroupName), continue; end
    SS = chooseCatNode(R.(id).(subgroupName), catName);
    A.(id).CBV_LH     = getSignalMatrix(SS, 'CBV', 'P_ACh');
    A.(id).CBV_RH     = getSignalMatrix(SS, 'CBV', 'P_NE');
    A.(id).CaMKIIa_LH = getSignalMatrix(SS, 'GFP', 'P_NE');
    A.(id).CaMKIIa_RH = getSignalMatrix(SS, 'GFP', 'P_ACh');
end
end

function A = initAnimalStruct(animalIDs)
A = struct();
for i = 1:numel(animalIDs)
    id = animalIDs{i};
    A.(id) = struct('CBV_LH',[],'CBV_RH',[],'CaMKIIa_LH',[],'CaMKIIa_RH',[]);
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
if isempty(R) || ~isstruct(R), return; end
for i = 1:numel(animalIDs)
    id = animalIDs{i};
    if ~isfield(R,id), continue; end
    fns = fieldnames(R.(id));
    for k = 1:numel(fns)
        v = R.(id).(fns{k});
        if isstruct(v)
            groups = union(groups, fns(k), 'stable');
        end
    end
end
% Remove obvious non-duration fields if they exist.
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
        if used(i), continue; end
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
%                        ANALYZE + PLOT
% =====================================================================
function Out = analyzeAndPlotComparison(C, mainTitle, figName, outDir, opts, COL, fontName, fontSizeAx, fontSizeLab, fontSizeTitle)
signals = {'CBV_LH','CBV_RH','CaMKIIa_LH','CaMKIIa_RH'};
signalTitles = {'CBV LH','CBV RH','CaMKIIa LH','CaMKIIa RH'};
condNames = {'DMSO','CNO'};

Out = struct();
Out.title = mainTitle;
Out.figName = figName;
Out.stats = struct();
Out.animalMetrics = struct();

f = figure('Name',figName,'Color','w','Position',[100 100 1000 820]);
tlo = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
sgtitle(tlo, mainTitle, 'FontName',fontName,'FontSize',fontSizeTitle+2,'FontWeight','bold');

for ss = 1:numel(signals)
    sig = signals{ss};
    ax = nexttile(tlo); hold(ax,'on');

    % Animal-level traces and population mean/CI.
    P = struct();
    for cc = 1:numel(condNames)
        cName = condNames{cc};
        [animalMeans, animalIDsUsed, t] = animalMeanTraces(C.(cName), sig, opts);
        P.(cName).animalMeans = animalMeans;
        P.(cName).animalIDs = animalIDsUsed;
        P.(cName).t = t;
        if ~isempty(animalMeans)
            [mu, ci] = meanCI(animalMeans);
            ciPatch(ax, t, ci, COL.(cName), COL.CIalpha);
            plot(ax, t, mu, '-', 'LineWidth', 2.2, 'Color', COL.(cName), 'DisplayName', cName);
            if opts.plotIndividualAnimals
                plot(ax, t, animalMeans', '-', 'LineWidth', 0.5, 'Color', 0.65*COL.(cName) + 0.35*[1 1 1], 'HandleVisibility','off');
            end
        end
    end

    title(ax, signalTitles{ss}, 'FontName',fontName,'FontSize',fontSizeTitle);
    xlabel(ax,'Time (s)','FontName',fontName,'FontSize',fontSizeLab);
    ylabel(ax,'\DeltaF/F (%)','FontName',fontName,'FontSize',fontSizeLab);
    xlim(ax, opts.xLim);
    xline(ax,0,'k-','LineWidth',1,'HandleVisibility','off');
    yline(ax,0,'k-','LineWidth',0.5,'HandleVisibility','off');
    box(ax,'off'); axis(ax,'square'); set(ax,'FontName',fontName,'FontSize',fontSizeAx);
    if ss == 1
        L = legend(ax,'Location','best');
        set(L,'Box','off','FontName',fontName,'FontSize',12);
    end

    % Metrics and paired t-tests.
    [metricTable, statTable] = pairedStatsForSignal(P.DMSO, P.CNO, sig, opts);
    Out.animalMetrics.(sig) = metricTable;
    Out.stats.(sig) = statTable;

    % Add compact p-values to the axis.
    addStatsText(ax, statTable, sig);
end

if strcmpi(opts.saveFigs,'y')
    savefig(f, fullfile(outDir,[figName '.fig']));
    print(f, fullfile(outDir,[figName '.png']), '-dpng','-r300');
    print(f, fullfile(outDir,[figName '.pdf']), '-dpdf','-vector','-bestfit');
end
end

function [animalMeans, animalIDsUsed, t] = animalMeanTraces(A, sig, opts)
animalMeans = [];
animalIDsUsed = {};
t = [];
ids = fieldnames(A);
for i = 1:numel(ids)
    id = ids{i};
    if ~isfield(A.(id), sig), continue; end
    X = A.(id).(sig);
    X = preprocessEvents(X, opts);
    if isempty(X), continue; end
    mu = mean(X,1,'omitnan');
    if isempty(t), t = buildTimeVec(size(X,2), opts.Fs); end
    animalMeans(end+1,:) = mu; %#ok<AGROW>
    animalIDsUsed{end+1,1} = id; %#ok<AGROW>
end
end

function [metricTable, statTable] = pairedStatsForSignal(DMSO, CNO, sig, opts)
commonIDs = intersect(DMSO.animalIDs, CNO.animalIDs, 'stable');

isCBV = startsWith(sig,'CBV');
rows = {};
for i = 1:numel(commonIDs)
    id = commonIDs{i};
    idxD = find(strcmp(DMSO.animalIDs,id),1,'first');
    idxC = find(strcmp(CNO.animalIDs,id),1,'first');
    tD = DMSO.t; tC = CNO.t;
    yD = DMSO.animalMeans(idxD,:);
    yC = CNO.animalMeans(idxC,:);

    mD = computeMetrics(yD, tD, isCBV, opts);
    mC = computeMetrics(yC, tC, isCBV, opts);

    fields = fieldnames(mD);
    for ff = 1:numel(fields)
        metric = fields{ff};
        rows(end+1,:) = {id, sig, metric, mD.(metric), mC.(metric), mC.(metric)-mD.(metric)}; %#ok<AGROW>
    end
end

if isempty(rows)
    metricTable = table();
    statTable = table();
    return
end
metricTable = cell2table(rows, 'VariableNames', {'AnimalID','Signal','Metric','DMSO','CNO','CNO_minus_DMSO'});

metrics = unique(metricTable.Metric, 'stable');
statRows = {};
for mm = 1:numel(metrics)
    metric = metrics{mm};
    idx = strcmp(metricTable.Metric, metric);
    x = metricTable.DMSO(idx);
    y = metricTable.CNO(idx);
    good = isfinite(x) & isfinite(y);
    x = x(good); y = y(good);
    n = numel(x);
    if n >= 2
        [~,p,ci,stats] = ttest(y, x); % paired: CNO vs DMSO
        tstat = stats.tstat;
        df = stats.df;
        meanDiff = mean(y-x,'omitnan');
        semDiff = std(y-x,0,'omitnan')/sqrt(n);
        ciLow = ci(1); ciHigh = ci(2);
    else
        p = NaN; tstat = NaN; df = NaN; meanDiff = NaN; semDiff = NaN; ciLow = NaN; ciHigh = NaN;
    end
    statRows(end+1,:) = {sig, metric, n, mean(x,'omitnan'), mean(y,'omitnan'), meanDiff, semDiff, tstat, df, p, ciLow, ciHigh}; %#ok<AGROW>
end
statTable = cell2table(statRows, 'VariableNames', {'Signal','Metric','N','DMSO_mean','CNO_mean','MeanDiff_CNOminusDMSO','SEMDiff','tstat','df','pValue','CI95_low','CI95_high'});
end

function m = computeMetrics(y, t, isCBV, opts)
m = struct();
if isempty(y) || isempty(t) || all(isnan(y))
    if isCBV
        names = {'PeakValue','PeakTime','NegativePeakValue','NegativePeakTime','AUC_0to5'};
    else
        names = {'PeakValue','PeakTime','AUC_0to5'};
    end
    for i = 1:numel(names), m.(names{i}) = NaN; end
    return
end

idxPeak = t >= opts.peakWindow(1) & t <= opts.peakWindow(2);
idxAUC  = t >= opts.statWindow(1) & t <= opts.statWindow(2);

if any(idxPeak)
    [pk,ii] = max(y(idxPeak), [], 'omitnan');
    tt = t(idxPeak);
    m.PeakValue = pk;
    m.PeakTime  = tt(ii);
else
    m.PeakValue = NaN; m.PeakTime = NaN;
end

if isCBV
    idxNeg = t >= opts.negPeakWindow(1) & t <= opts.negPeakWindow(2);
    if any(idxNeg)
        [npk,ii] = min(y(idxNeg), [], 'omitnan');
        tt = t(idxNeg);
        m.NegativePeakValue = npk;
        m.NegativePeakTime  = tt(ii);
    else
        m.NegativePeakValue = NaN; m.NegativePeakTime = NaN;
    end
end

if any(idxAUC)
    m.AUC_0to5 = trapz(t(idxAUC), y(idxAUC));
else
    m.AUC_0to5 = NaN;
end
end

function addStatsText(ax, statTable, sig)
if isempty(statTable), return; end
if startsWith(sig,'CBV')
    keep = {'PeakValue','PeakTime','NegativePeakValue','NegativePeakTime','AUC_0to5'};
else
    keep = {'PeakValue','PeakTime','AUC_0to5'};
end
lines = cell(1,numel(keep));
for i = 1:numel(keep)
    idx = strcmp(statTable.Metric, keep{i});
    if any(idx)
        p = statTable.pValue(find(idx,1));
        lines{i} = sprintf('%s p=%.3g', shortMetricName(keep{i}), p);
    end
end
lines = lines(~cellfun('isempty',lines));
if isempty(lines), return; end
text(ax, 0.02, 0.98, strjoin(lines, '\n'), 'Units','normalized', ...
    'VerticalAlignment','top','HorizontalAlignment','left', ...
    'FontName','Arial','FontSize',9,'Color',[0 0 0], ...
    'BackgroundColor',[1 1 1], 'Margin',3);
end

function s = shortMetricName(s)
s = strrep(s,'PeakValue','Pk');
s = strrep(s,'PeakTime','PkT');
s = strrep(s,'NegativePeakValue','NegPk');
s = strrep(s,'NegativePeakTime','NegT');
s = strrep(s,'AUC_0to5','AUC');
end

%% =====================================================================
%                        SIGNAL EXTRACTION HELPERS
% =====================================================================
function X = getSignalMatrix(SS, blockName, hemiTag)
% Flexible extractor for layouts such as:
%   SS.CBV.P_NE.data
%   SS.GFP.P_ACh.data
%   SS.P_NE.CBV.data
%   SS.P_ACh.GFP.data
% and other nested structures containing numeric event x sample matrices.
X = [];
if isempty(SS) || ~isstruct(SS), return; end

% First try high-confidence direct paths.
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
    if ~isempty(X), return; end
end

% Then recursively search. Require both blockName and hemiTag somewhere in path.
allCandidates = {};
allCandidates = searchStruct(SS, '', blockName, hemiTag, allCandidates);
if ~isempty(allCandidates)
    % Prefer matrices that look like trial x time with a reasonable length.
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
            if ~isempty(X), return; end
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
        % If this node path matches, try common numeric fields immediately.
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
if isempty(X) || ~isnumeric(X), X = []; return; end
X = double(X);
X = squeeze(X);
if isempty(X), return; end
if isvector(X)
    X = X(:).';
end
% Event matrices should be events x time. If it looks transposed, flip it.
if size(X,1) > size(X,2) && size(X,1) > 100 && size(X,2) < 100
    X = X.';
end
% Reject scalars or tiny arrays.
if size(X,2) < 10
    X = [];
end
end

%% =====================================================================
%                        PREPROCESSING + STATS HELPERS
% =====================================================================
function X = preprocessEvents(X, opts)
if isempty(X), return; end
X = cleanMatrix(X);
if isempty(X), return; end

if opts.useMedianFilter && size(X,2) >= opts.medFiltWin
    X = medfilt1(X, opts.medFiltWin, [], 2, 'omitnan','truncate');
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
% Matches your common 30 s event window convention: -15 to +15 s.
% If samples are not exactly 30 s long, this still centers the event at t=0.
t = ((1:nSamples) - ceil(nSamples/2)) / Fs;
end

function [mu, yCI] = meanCI(X)
if isempty(X), mu=[]; yCI=[]; return; end
if isvector(X), X = X(:).'; end
Neff = sum(~isnan(X),1);
mu = mean(X,1,'omitnan');
sem = std(X,0,1,'omitnan') ./ sqrt(max(Neff,1));
tcrit = tinv(0.975, max(Neff-1,1));
tcrit(Neff < 2) = NaN;
yCI = [mu - tcrit.*sem; mu + tcrit.*sem];
end

function ciPatch(ax, t, yCI, colorRGB, alphaVal)
if isempty(t) || isempty(yCI), return; end
patch(ax, [t fliplr(t)], [yCI(1,:) fliplr(yCI(2,:))], colorRGB, ...
    'FaceAlpha',alphaVal, 'EdgeColor','none', 'HandleVisibility','off', ...
    'HitTest','off','PickableParts','none');
end

function T = flattenStatsToTable(Results)
rows = {};
eventTypes = {'stim','whisk','movement'};
for e = 1:numel(eventTypes)
    ev = eventTypes{e};
    if ~isfield(Results,ev), continue; end
    panels = fieldnames(Results.(ev));
    for p = 1:numel(panels)
        panel = panels{p};
        if ~isfield(Results.(ev).(panel),'stats'), continue; end
        sigs = fieldnames(Results.(ev).(panel).stats);
        for s = 1:numel(sigs)
            sig = sigs{s};
            ST = Results.(ev).(panel).stats.(sig);
            if isempty(ST), continue; end
            for r = 1:height(ST)
                rows(end+1,:) = {ev, panel, ST.Signal{r}, ST.Metric{r}, ST.N(r), ...
                    ST.DMSO_mean(r), ST.CNO_mean(r), ST.MeanDiff_CNOminusDMSO(r), ...
                    ST.SEMDiff(r), ST.tstat(r), ST.df(r), ST.pValue(r), ST.CI95_low(r), ST.CI95_high(r)}; %#ok<AGROW>
            end
        end
    end
end
if isempty(rows)
    T = table();
else
    T = cell2table(rows, 'VariableNames', {'EventType','Panel','Signal','Metric','N','DMSO_mean','CNO_mean','MeanDiff_CNOminusDMSO','SEMDiff','tstat','df','pValue','CI95_low','CI95_high'});
end
end
