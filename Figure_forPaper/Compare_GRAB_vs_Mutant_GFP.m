%% Compare_GRAB_vs_Mutant_GFP.m
% Compares actual GRAB sensors vs mutant sensors.
%
% GRAB file   : D:\NEACh\AnalysisResults.mat
% Mutant file : D:\NEAChM\AnalysisResults.mat
%
% Comparisons:
%   1) State/event GFP values: NE_GFP and ACh_GFP only
%   2) Sleep-transition GFP traces and transition-triggered changes
%
% The code does NOT compare across states.
% For each state/transition, it compares GRAB vs mutant.
%
% Updated:
%   - NE and ACh are plotted together in the transition trace figure.
%   - Four traces per transition tile:
%       GRAB NE, Mutant NE, GRAB ACh, Mutant ACh
%   - Transition xlim is [-30 30].
%   - Per-transition y-limits can be set using transitionYLim.
%   - Sleep-state bar is added at the top of each transition plot.
%   - Two stats figures:
%       1) State/event feature stats figure
%       2) Transition change stats figure

clear; clc;
close all

%% ===================== USER SETTINGS =====================

rootGRAB   = 'D:\NEACh';
rootMutant = 'D:\NEAChM';

analysisResultsFileName = 'AnalysisResults.mat';

grabFile = fullfile(rootGRAB, analysisResultsFileName);
mutFile  = fullfile(rootMutant, analysisResultsFileName);

% Select animals for each group
grabAnimalIDs = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};

mutantAnimalIDs = { ...
    'NEAChM002', ...
    'NEAChM003' ...
    };

% State/event feature options
featureName  = 'mean';      % 'mean' | 'peak' | 'p2p' | 'median' | 'std'
baselineMode = 'BoutBL';    % 'BoutBL' | 'EventBL' | 'RawFeats'

eventsOrder = {'Stim','NREM','REM'}; % {'Rest','Whisk','Movement','Stim','NREM','REM'}

% Transition options
Fs = 30;
winSec = 60;

transitionList = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

% Transition plot x-limit
transitionXLim = [-30 30];

% Transition plot y-limits.
% Use [] to auto-scale a specific transition.
transitionYLim = struct();
transitionYLim.AWAKEtoNREM = [-3 2];
transitionYLim.NREMtoAWAKE = [-3 2];
transitionYLim.NREMtoREM   = [-10 2];
transitionYLim.REMtoAWAKE  = [-10 2];

% Alternative: use one common y-limit for all transition plots:
% transitionYLim = [-1 4];

% Sleep-state bar
plotSleepBar = true;
sleepBarHeightFrac = 0.035;   % fraction of y-axis range
sleepBarMarginFrac = 0.008;   % small top margin

% Transition statistics:
% Compares animal-level post-pre change between GRAB and mutant.
preWindowSec  = [-20 -10];
postWindowSec = [10 20];

% 'absdiff' compares magnitude of transition-triggered change.
% 'signeddiff' keeps the sign of post-pre.
transitionStatsMode = 'signeddiff';   % 'absdiff' | 'signeddiff'

alpha = 0.05;

showMouseScatter = true;
saveFigs = true;

saveRoot = fullfile(rootGRAB, 'GRAB_vs_Mutant_GFP_Comparison');

%% ===================== STYLE =====================

fontName      = 'Arial';
fontSizeAx    = 14;
fontSizeLab   = 18;
fontSizeTitle = 18;
fontSizeLeg   = 14;
lwTrace       = 2;

% Darker = GRAB, lighter = mutant
colNE_GRAB    = [0.4660 0.6740 0.1880];
colNE_Mutant  = [54 172 113]/255;

colACh_GRAB   = [0 0.4470 0.7410];
colACh_Mutant = [0 232 220]/255;

if saveFigs && ~exist(saveRoot,'dir')
    mkdir(saveRoot);
end

%% ===================== LOAD ANALYSIS RESULTS =====================

fprintf('\nLoading GRAB AnalysisResults:\n%s\n', grabFile);
Sg = load(grabFile);

fprintf('\nLoading mutant AnalysisResults:\n%s\n', mutFile);
Sm = load(mutFile);

if ~isfield(Sg,'AnalysisResults')
    error('GRAB file does not contain variable named AnalysisResults.');
end

if ~isfield(Sm,'AnalysisResults')
    error('Mutant file does not contain variable named AnalysisResults.');
end

AnalysisResults_GRAB   = Sg.AnalysisResults;
AnalysisResults_Mutant = Sm.AnalysisResults;

%% ===================== STATE / EVENT FEATURE COMPARISON =====================

fprintf('\nCollecting state/event GFP features...\n');

StateTable = collectStateGFPTable( ...
    AnalysisResults_GRAB, AnalysisResults_Mutant, ...
    grabAnimalIDs, mutantAnimalIDs, ...
    eventsOrder, baselineMode, featureName);

if isempty(StateTable)
    warning('No state/event GFP data found. Check animal IDs, baselineMode, featureName, and EventFeatures.');
else
    fprintf('\nRunning GRAB vs mutant state/event statistics...\n');

    StateStatsTable = runGroupStatsByEventSignal(StateTable, alpha);

    disp(StateStatsTable);

    figStateStats = plotStateComparisonBarsCombined( ...
        StateTable, StateStatsTable, eventsOrder, ...
        colNE_GRAB, colNE_Mutant, ...
        colACh_GRAB, colACh_Mutant, ...
        showMouseScatter, fontName, fontSizeAx, fontSizeLab, fontSizeTitle, fontSizeLeg);

    sgtitle(sprintf('State/event GFP feature comparison: %s | %s', featureName, baselineMode), ...
        'FontName',fontName,'FontSize',fontSizeTitle);

    if saveFigs
        base = fullfile(saveRoot, sprintf('GRAB_vs_Mutant_StateFeatures_%s_%s', featureName, baselineMode));

        savefig(figStateStats, [base '_StatsFigure.fig']);
        set(figStateStats,'Renderer','painters','PaperPositionMode','auto');
        print(figStateStats, [base '_StatsFigure.pdf'], '-dpdf','-bestfit');
        print(figStateStats, [base '_StatsFigure.png'], '-dpng','-r300');

        writetable(StateTable,      [base '_Values.csv']);
        writetable(StateStatsTable, [base '_Stats.csv']);

        save([base '_Results.mat'], ...
            'StateTable','StateStatsTable','featureName','baselineMode','eventsOrder', ...
            'grabAnimalIDs','mutantAnimalIDs');
    end
end

%% ===================== TRANSITION COMPARISON =====================

fprintf('\nCollecting transition GFP traces and animal-level changes...\n');

Transition = collectTransitionGFPData( ...
    AnalysisResults_GRAB, AnalysisResults_Mutant, ...
    grabAnimalIDs, mutantAnimalIDs, ...
    transitionList, Fs, winSec, ...
    preWindowSec, postWindowSec, transitionStatsMode);

if isempty(Transition.traceTable)
    warning('No transition GFP data found. Check animal IDs and Transitions fields.');
else
    fprintf('\nRunning GRAB vs mutant transition statistics...\n');

    TransitionStatsTable = runGroupStatsByTransitionSignal(Transition.changeTable, alpha);

    disp(TransitionStatsTable);

    % -------- Combined NE + ACh transition trace figure --------
    figTransCombined = plotTransitionTraceFigureCombined( ...
        Transition, transitionList, transitionXLim, transitionYLim, ...
        plotSleepBar, sleepBarHeightFrac, sleepBarMarginFrac, ...
        colNE_GRAB, colNE_Mutant, ...
        colACh_GRAB, colACh_Mutant, ...
        fontName, fontSizeAx, fontSizeLab, fontSizeTitle, fontSizeLeg, lwTrace);

    sgtitle('Sleep transition GFP traces: GRAB vs mutant', ...
        'FontName',fontName,'FontSize',fontSizeTitle);

    % -------- Combined transition stats figure --------
    figTransStats = plotTransitionChangeBarsCombined( ...
        Transition.changeTable, TransitionStatsTable, transitionList, transitionStatsMode, ...
        colNE_GRAB, colNE_Mutant, ...
        colACh_GRAB, colACh_Mutant, ...
        showMouseScatter, fontName, fontSizeAx, fontSizeLab, fontSizeTitle, fontSizeLeg);

    sgtitle(sprintf('Transition-triggered GFP change: GRAB vs mutant | %s', transitionStatsMode), ...
        'FontName',fontName,'FontSize',fontSizeTitle);

    if saveFigs
        base = fullfile(saveRoot, sprintf('GRAB_vs_Mutant_Transitions_%s', transitionStatsMode));

        savefig(figTransCombined, [base '_Combined_NE_ACh_Traces.fig']);
        set(figTransCombined,'Renderer','painters','PaperPositionMode','auto');
        print(figTransCombined, [base '_Combined_NE_ACh_Traces.pdf'], '-dpdf','-bestfit');
        print(figTransCombined, [base '_Combined_NE_ACh_Traces.png'], '-dpng','-r300');

        savefig(figTransStats, [base '_ChangeStatsFigure.fig']);
        set(figTransStats,'Renderer','painters','PaperPositionMode','auto');
        print(figTransStats, [base '_ChangeStatsFigure.pdf'], '-dpdf','-bestfit');
        print(figTransStats, [base '_ChangeStatsFigure.png'], '-dpng','-r300');

        writetable(Transition.traceTable,  [base '_TraceAnimalMeans.csv']);
        writetable(Transition.changeTable, [base '_ChangeValues.csv']);
        writetable(TransitionStatsTable,   [base '_ChangeStats.csv']);

        save([base '_Results.mat'], ...
            'Transition','TransitionStatsTable','transitionList','preWindowSec','postWindowSec', ...
            'transitionStatsMode','transitionXLim','transitionYLim', ...
            'plotSleepBar','sleepBarHeightFrac','sleepBarMarginFrac', ...
            'grabAnimalIDs','mutantAnimalIDs','Fs','winSec','-v7.3');
    end
end

fprintf('\nDone.\n');

%% ========================================================================
%% LOCAL FUNCTIONS
%% ========================================================================

function StateTable = collectStateGFPTable(AR_GRAB, AR_Mutant, grabIDs, mutantIDs, eventsOrder, baselineMode, featureName)

rows = {};

groupNames = {'GRAB','Mutant'};
ARs = {AR_GRAB, AR_Mutant};
animalGroups = {grabIDs, mutantIDs};

for gg = 1:2
    groupName = groupNames{gg};
    AR = ARs{gg};
    animalIDs = animalGroups{gg};

    for aa = 1:numel(animalIDs)
        animalID = animalIDs{aa};

        if ~isfield(AR, animalID)
            warning('%s animal %s not found in AnalysisResults.', groupName, animalID);
            continue
        end

        if ~isfield(AR.(animalID),'EventFeatures')
            warning('%s animal %s does not have EventFeatures.', groupName, animalID);
            continue
        end

        for ee = 1:numel(eventsOrder)
            ev = eventsOrder{ee};
            evKey = resolveEventKey(AR.(animalID).EventFeatures, ev);

            if isempty(evKey)
                continue
            end

            EF_event = AR.(animalID).EventFeatures.(evKey);
            EF = getBaselineNode(EF_event, baselineMode);

            if isempty(EF) || ~isfield(EF,'GFP')
                continue
            end

            vNE  = getNestedFeature(EF, {'GFP','P_NE'},  featureName);
            vACh = getNestedFeature(EF, {'GFP','P_ACh'}, featureName);

            if ~isempty(vNE)
                animalVal = mean(vNE(:), 'omitnan');
                rows(end+1,:) = {groupName, animalID, ev, 'NE', animalVal, numel(vNE(:))}; %#ok<AGROW>
            end

            if ~isempty(vACh)
                animalVal = mean(vACh(:), 'omitnan');
                rows(end+1,:) = {groupName, animalID, ev, 'ACh', animalVal, numel(vACh(:))}; %#ok<AGROW>
            end
        end
    end
end

if isempty(rows)
    StateTable = table();
else
    StateTable = cell2table(rows, 'VariableNames', ...
        {'Dataset','Mouse','Event','Signal','Value','N_Trials'});

    StateTable.Dataset = string(StateTable.Dataset);
    StateTable.Mouse   = string(StateTable.Mouse);
    StateTable.Event   = string(StateTable.Event);
    StateTable.Signal  = string(StateTable.Signal);
end

end

function evKey = resolveEventKey(EventFeatures, ev)

evKey = '';

if isfield(EventFeatures, ev)
    evKey = ev;
    return
end

% Common alias from earlier code
if strcmpi(ev,'Stim') && isfield(EventFeatures,'StimContra')
    evKey = 'StimContra';
    return
end

f = fieldnames(EventFeatures);
hit = find(strcmpi(f, ev), 1);

if ~isempty(hit)
    evKey = f{hit};
end

end

function EF = getBaselineNode(EF_event, baselineMode)

EF = [];

if isempty(EF_event) || ~isstruct(EF_event)
    return
end

if isfield(EF_event, baselineMode)
    EF = EF_event.(baselineMode);
    return
end

f = fieldnames(EF_event);
hit = find(strcmpi(f, baselineMode), 1);

if ~isempty(hit)
    EF = EF_event.(f{hit});
    return
end

if strcmpi(baselineMode,'raw') && isfield(EF_event,'RawFeats')
    EF = EF_event.RawFeats;
end

end

function v = getNestedFeature(S, pathCell, featureName)

v = [];

try
    X = S;
    for ii = 1:numel(pathCell)
        if ~isfield(X, pathCell{ii})
            return
        end
        X = X.(pathCell{ii});
    end

    if isfield(X, featureName)
        v = X.(featureName);
    end
catch
    v = [];
end

end

function StatsTable = runGroupStatsByEventSignal(T, alpha)

rows = {};
allP = [];

signals = {'NE','ACh'};
events = unique(string(T.Event), 'stable');

for ss = 1:numel(signals)
    sig = signals{ss};

    for ee = 1:numel(events)
        ev = events(ee);

        idxG = strcmp(string(T.Signal), sig) & strcmp(string(T.Event), ev) & strcmp(string(T.Dataset), 'GRAB');
        idxM = strcmp(string(T.Signal), sig) & strcmp(string(T.Event), ev) & strcmp(string(T.Dataset), 'Mutant');

        yG = T.Value(idxG);
        yM = T.Value(idxM);

        yG = yG(isfinite(yG));
        yM = yM(isfinite(yM));

        nG = numel(yG);
        nM = numel(yM);

        if nG >= 2 && nM >= 2
            [~,p,~,stats] = ttest2(yG, yM, 'Vartype','unequal', 'Alpha',alpha);
            tstat = stats.tstat;
            df = stats.df;
        else
            p = NaN;
            tstat = NaN;
            df = NaN;
        end

        meanG = mean(yG,'omitnan');
        meanM = mean(yM,'omitnan');
        semG  = semOmitNaN(yG);
        semM  = semOmitNaN(yM);

        rows(end+1,:) = { ...
            char(ev), sig, nG, nM, ...
            meanG, meanM, meanG - meanM, ...
            semG, semM, ...
            tstat, df, p, NaN, false, false}; %#ok<AGROW>

        allP(end+1,1) = p; %#ok<AGROW>
    end
end

StatsTable = cell2table(rows, 'VariableNames', ...
    {'Event','Signal','N_GRAB','N_Mutant', ...
     'Mean_GRAB','Mean_Mutant','MeanDiff_GRAB_minus_Mutant', ...
     'SEM_GRAB','SEM_Mutant', ...
     'Tstat','DF','P_raw','P_FDR','Sig_raw','Sig_FDR'});

[pFDR, sigFDR] = bhFDR(allP, alpha);

StatsTable.P_FDR = pFDR;
StatsTable.Sig_raw = StatsTable.P_raw < alpha;
StatsTable.Sig_FDR = sigFDR;

end

%% ========================================================================
%% STATE STATS FIGURE: NE + ACh together
%% ========================================================================

function figH = plotStateComparisonBarsCombined(T, StatsTable, eventsOrder, ...
    colNE_G, colNE_M, colACh_G, colACh_M, showMouseScatter, ...
    fontName, fontSizeAx, fontSizeLab, fontSizeTitle, fontSizeLeg)

figH = figure('Name','State GFP stats: GRAB vs mutant', ...
    'Color','w','Position',[100 100 1250 620]);

ax = axes(figH);
hold(ax,'on');

barWidth = 0.18;
jit = 0.035;

x = 1:numel(eventsOrder);
offsets = [-0.30 -0.10 0.10 0.30];

barLabels = {'GRAB NE','Mutant NE','GRAB ACh','Mutant ACh'};
barColors = {colNE_G, colNE_M, colACh_G, colACh_M};

hBars = gobjects(1,4);

for ee = 1:numel(eventsOrder)
    ev = eventsOrder{ee};

    vals = cell(1,4);

    vals{1} = T.Value(strcmp(string(T.Event),ev) & strcmp(string(T.Signal),'NE')  & strcmp(string(T.Dataset),'GRAB'));
    vals{2} = T.Value(strcmp(string(T.Event),ev) & strcmp(string(T.Signal),'NE')  & strcmp(string(T.Dataset),'Mutant'));
    vals{3} = T.Value(strcmp(string(T.Event),ev) & strcmp(string(T.Signal),'ACh') & strcmp(string(T.Dataset),'GRAB'));
    vals{4} = T.Value(strcmp(string(T.Event),ev) & strcmp(string(T.Signal),'ACh') & strcmp(string(T.Dataset),'Mutant'));

    for kk = 1:4
        y = vals{kk};
        y = y(isfinite(y));

        m  = mean(y,'omitnan');
        se = semOmitNaN(y);

        bx = x(ee) + offsets(kk);

        hb = bar(ax, bx, m, barWidth, ...
            'FaceColor',barColors{kk}, ...
            'EdgeColor','none');

        if ee == 1
            hBars(kk) = hb;
            hBars(kk).DisplayName = barLabels{kk};
        else
            hb.HandleVisibility = 'off';
        end

        errorbar(ax, bx, m, se, 'k', ...
            'LineStyle','none','LineWidth',1.2,'CapSize',7, ...
            'HandleVisibility','off');

        if showMouseScatter && ~isempty(y)
            scatter(ax, bx + (rand(size(y))-0.5)*2*jit, y, ...
                35, 'o', ...
                'MarkerFaceColor','w', ...
                'MarkerEdgeColor',barColors{kk}, ...
                'LineWidth',1.2, ...
                'HandleVisibility','off');
        end
    end

    % p-value labels for NE and ACh
    addPText_State(ax, StatsTable, ev, 'NE',  x(ee)-0.20, vals{1}, vals{2}, fontName, fontSizeAx);
    addPText_State(ax, StatsTable, ev, 'ACh', x(ee)+0.20, vals{3}, vals{4}, fontName, fontSizeAx);
end

set(ax,'XTick',x,'XTickLabel',eventsOrder, ...
    'FontName',fontName,'FontSize',fontSizeAx, ...
    'TickDir','out');

ylabel(ax,'\DeltaF/F (%)','FontName',fontName,'FontSize',fontSizeLab);
title(ax,'State/event GFP features: GRAB vs mutant','FontName',fontName,'FontSize',fontSizeTitle);

legend(ax,hBars,barLabels,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeLeg);

box(ax,'off');
axis(ax,'square');

end

function addPText_State(ax, StatsTable, ev, sig, xpos, y1, y2, fontName, fontSizeAx)

idx = strcmp(string(StatsTable.Event),ev) & strcmp(string(StatsTable.Signal),sig);

if ~any(idx)
    return
end

p = StatsTable.P_raw(find(idx,1,'first'));

if ~isfinite(p)
    return
end

yAll = [y1(:); y2(:)];
yAll = yAll(isfinite(yAll));

if isempty(yAll)
    return
end

yl = ylim(ax);
yr = yl(2) - yl(1);
ypos = max(yAll) + 0.06*yr;

text(ax, xpos, ypos, sprintf('%s p=%.3g', sig, p), ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', ...
    'FontName',fontName, ...
    'FontSize',fontSizeAx-2, ...
    'Rotation',0);

end

%% ========================================================================
%% TRANSITION DATA COLLECTION
%% ========================================================================

function Transition = collectTransitionGFPData(AR_GRAB, AR_Mutant, grabIDs, mutantIDs, transitionList, Fs, winSec, preWin, postWin, statsMode)

T1 = -winSec/2 + (1/Fs) : (1/Fs) : winSec/2;

preIdx  = T1 >= preWin(1)  & T1 < preWin(2);
postIdx = T1 >= postWin(1) & T1 < postWin(2);

traceRows = {};
changeRows = {};

groupNames = {'GRAB','Mutant'};
ARs = {AR_GRAB, AR_Mutant};
animalGroups = {grabIDs, mutantIDs};

for gg = 1:2
    groupName = groupNames{gg};
    AR = ARs{gg};
    animalIDs = animalGroups{gg};

    for aa = 1:numel(animalIDs)
        animalID = animalIDs{aa};

        if ~isfield(AR, animalID)
            warning('%s animal %s not found in AnalysisResults.', groupName, animalID);
            continue
        end

        if ~isfield(AR.(animalID),'Transitions')
            warning('%s animal %s does not have Transitions.', groupName, animalID);
            continue
        end

        for tt = 1:numel(transitionList)
            tr = transitionList{tt};

            if ~isfield(AR.(animalID).Transitions, tr)
                continue
            end

            Tr = AR.(animalID).Transitions.(tr);

            rawNE  = getIfField(Tr,'NEGFPRaw');
            rawACh = getIfField(Tr,'AChGFPRaw');

            [traceRows, changeRows] = appendTransitionSignal( ...
                traceRows, changeRows, rawNE, groupName, animalID, tr, 'NE', T1, preIdx, postIdx, statsMode);

            [traceRows, changeRows] = appendTransitionSignal( ...
                traceRows, changeRows, rawACh, groupName, animalID, tr, 'ACh', T1, preIdx, postIdx, statsMode);
        end
    end
end

if isempty(traceRows)
    traceTable = table();
else
    traceTable = cell2table(traceRows, 'VariableNames', ...
        {'Dataset','Mouse','Transition','Signal','Time','MeanTrace'});

    traceTable.Dataset    = string(traceTable.Dataset);
    traceTable.Mouse      = string(traceTable.Mouse);
    traceTable.Transition = string(traceTable.Transition);
    traceTable.Signal     = string(traceTable.Signal);
end

if isempty(changeRows)
    changeTable = table();
else
    changeTable = cell2table(changeRows, 'VariableNames', ...
        {'Dataset','Mouse','Transition','Signal','PreValue','PostValue','SignedDiff','StatsValue','N_Trials'});

    changeTable.Dataset    = string(changeTable.Dataset);
    changeTable.Mouse      = string(changeTable.Mouse);
    changeTable.Transition = string(changeTable.Transition);
    changeTable.Signal     = string(changeTable.Signal);
end

Transition = struct();
Transition.time = T1;
Transition.traceTable = traceTable;
Transition.changeTable = changeTable;
Transition.preWindowSec = preWin;
Transition.postWindowSec = postWin;
Transition.statsMode = statsMode;

end

function [traceRows, changeRows] = appendTransitionSignal(traceRows, changeRows, X, datasetName, animalID, tr, sig, T1, preIdx, postIdx, statsMode)

if isempty(X)
    return
end

if size(X,2) ~= numel(T1)
    warning('%s %s %s has %d samples, expected %d. Skipping.', ...
        animalID, tr, sig, size(X,2), numel(T1));
    return
end

animalTrace = mean(X, 1, 'omitnan');

traceRows(end+1,:) = {datasetName, animalID, tr, sig, T1, animalTrace}; %#ok<AGROW>

preTrial  = mean(X(:,preIdx),  2, 'omitnan');
postTrial = mean(X(:,postIdx), 2, 'omitnan');

good = isfinite(preTrial) & isfinite(postTrial);
preTrial  = preTrial(good);
postTrial = postTrial(good);

if isempty(preTrial)
    return
end

animalPre  = mean(preTrial,  'omitnan');
animalPost = mean(postTrial, 'omitnan');
signedDiff = animalPost - animalPre;

switch lower(statsMode)
    case 'absdiff'
        statsValue = abs(signedDiff);
    case 'signeddiff'
        statsValue = signedDiff;
    otherwise
        error('Unknown transitionStatsMode: %s. Use absdiff or signeddiff.', statsMode);
end

changeRows(end+1,:) = {datasetName, animalID, tr, sig, animalPre, animalPost, signedDiff, statsValue, numel(preTrial)}; %#ok<AGROW>

end

function StatsTable = runGroupStatsByTransitionSignal(T, alpha)

rows = {};
allP = [];

if isempty(T)
    StatsTable = table();
    return
end

signals = {'NE','ACh'};
transitions = unique(string(T.Transition), 'stable');

for ss = 1:numel(signals)
    sig = signals{ss};

    for tt = 1:numel(transitions)
        tr = transitions(tt);

        yG = T.StatsValue(strcmp(string(T.Signal),sig) & strcmp(string(T.Transition),tr) & strcmp(string(T.Dataset),'GRAB'));
        yM = T.StatsValue(strcmp(string(T.Signal),sig) & strcmp(string(T.Transition),tr) & strcmp(string(T.Dataset),'Mutant'));

        yG = yG(isfinite(yG));
        yM = yM(isfinite(yM));

        nG = numel(yG);
        nM = numel(yM);

        if nG >= 2 && nM >= 2
            [~,p,~,stats] = ttest2(yG, yM, 'Vartype','unequal', 'Alpha',alpha);
            tstat = stats.tstat;
            df = stats.df;
        else
            p = NaN;
            tstat = NaN;
            df = NaN;
        end

        meanG = mean(yG,'omitnan');
        meanM = mean(yM,'omitnan');
        semG  = semOmitNaN(yG);
        semM  = semOmitNaN(yM);

        rows(end+1,:) = { ...
            char(tr), sig, nG, nM, ...
            meanG, meanM, meanG - meanM, ...
            semG, semM, ...
            tstat, df, p, NaN, false, false}; %#ok<AGROW>

        allP(end+1,1) = p; %#ok<AGROW>
    end
end

StatsTable = cell2table(rows, 'VariableNames', ...
    {'Transition','Signal','N_GRAB','N_Mutant', ...
     'Mean_GRAB','Mean_Mutant','MeanDiff_GRAB_minus_Mutant', ...
     'SEM_GRAB','SEM_Mutant', ...
     'Tstat','DF','P_raw','P_FDR','Sig_raw','Sig_FDR'});

[pFDR, sigFDR] = bhFDR(allP, alpha);

StatsTable.P_FDR = pFDR;
StatsTable.Sig_raw = StatsTable.P_raw < alpha;
StatsTable.Sig_FDR = sigFDR;

end

%% ========================================================================
%% COMBINED TRANSITION TRACE FIGURE: NE + ACh together
%% ========================================================================

function figH = plotTransitionTraceFigureCombined(Transition, transitionList, transitionXLim, transitionYLim, ...
    plotSleepBar, sleepBarHeightFrac, sleepBarMarginFrac, ...
    colNE_G, colNE_M, colACh_G, colACh_M, ...
    fontName, fontSizeAx, fontSizeLab, fontSizeTitle, fontSizeLeg, lw)

figH = figure('Name','Transition traces combined: GRAB vs mutant', ...
    'Color','w','Position',[100 100 1100 850]);

tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

for tt = 1:numel(transitionList)
    tr = transitionList{tt};

    ax = nexttile;
    hold(ax,'on');

    plotTransitionMeanSEM(ax, Transition.traceTable, tr, 'NE',  'GRAB',   colNE_G,  lw, 'GRAB NE');
    plotTransitionMeanSEM(ax, Transition.traceTable, tr, 'NE',  'Mutant', colNE_M,  lw, 'Mutant NE');
    plotTransitionMeanSEM(ax, Transition.traceTable, tr, 'ACh', 'GRAB',   colACh_G, lw, 'GRAB ACh');
    plotTransitionMeanSEM(ax, Transition.traceTable, tr, 'ACh', 'Mutant', colACh_M, lw, 'Mutant ACh');

    xline(ax,0,'k--','LineWidth',1,'HandleVisibility','off');

    title(ax, prettyTransitionName(tr), 'FontName',fontName,'FontSize',fontSizeTitle);
    xlabel(ax,'Time from transition (s)','FontName',fontName,'FontSize',fontSizeLab);
    ylabel(ax,'GFP \DeltaF/F (%)','FontName',fontName,'FontSize',fontSizeLab);

    xlim(ax, transitionXLim);

    % Optional y-limits:
    % transitionYLim can be:
    %   1) a numeric vector, e.g. [-1 4], applied to all transitions
    %   2) a struct with one field per transition
    %   3) [] to auto-scale
    if isnumeric(transitionYLim) && numel(transitionYLim) == 2 && all(isfinite(transitionYLim))
        ylim(ax, transitionYLim);
    elseif isstruct(transitionYLim) && isfield(transitionYLim, tr)
        thisYLim = transitionYLim.(tr);
        if isnumeric(thisYLim) && numel(thisYLim) == 2 && all(isfinite(thisYLim))
            ylim(ax, thisYLim);
        end
    end

    % Draw sleep-state bar last so it stays fixed at the top edge
    if plotSleepBar
        drawTransitionSleepBar(ax, tr, transitionXLim, sleepBarHeightFrac, sleepBarMarginFrac);
    end

    set(ax,'FontName',fontName,'FontSize',fontSizeAx,'TickDir','out');
    box(ax,'off');
    axis(ax,'square');

    L = legend(ax,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeLeg);
    try
        L.ItemTokenSize = [10 8];
        L.NumColumns = 2;
    catch
    end
end

end

function plotTransitionMeanSEM(ax, traceTable, tr, sig, datasetName, colorVal, lw, displayName)

idx = strcmp(string(traceTable.Transition), string(tr)) & ...
      strcmp(string(traceTable.Signal), string(sig)) & ...
      strcmp(string(traceTable.Dataset), string(datasetName));

if ~any(idx)
    return
end

subT = traceTable(idx,:);

% Time can be stored as a cell variable or as a numeric matrix.
if iscell(subT.Time)
    time = subT.Time{1};
else
    time = subT.Time(1,:);
end

time = time(:)';

% MeanTrace can be stored as a cell variable or as a numeric matrix.
if iscell(subT.MeanTrace)
    X = nan(height(subT), numel(time));

    for ii = 1:height(subT)
        thisTrace = subT.MeanTrace{ii};
        X(ii,:) = thisTrace(:)';
    end
else
    X = subT.MeanTrace;
end

% Make sure X is animals x time.
if size(X,2) ~= numel(time) && size(X,1) == numel(time)
    X = X';
end

if size(X,2) ~= numel(time)
    warning('Trace size does not match time vector for %s %s %s. Skipping.', ...
        datasetName, tr, sig);
    return
end

mu = mean(X,1,'omitnan');
n  = sum(isfinite(X),1);
se = std(X,0,1,'omitnan') ./ sqrt(n);

fillX = [time, fliplr(time)];
fillY = [mu + se, fliplr(mu - se)];

patch(ax, fillX, fillY, colorVal, ...
    'FaceAlpha',0.14, ...
    'EdgeColor','none', ...
    'HandleVisibility','off');

plot(ax, time, mu, ...
    'Color',colorVal, ...
    'LineWidth',lw, ...
    'DisplayName',displayName);

end

%% ========================================================================
%% SLEEP BAR
%% ========================================================================

function drawTransitionSleepBar(ax, trans, xspan, barFrac, marginFrac)

% Colors copied from the sleep-bar logic:
% Awake = black
% NREM  = cyan/blue
% REM   = red

if nargin < 4 || isempty(barFrac)
    barFrac = 0.035;
end
if nargin < 5 || isempty(marginFrac)
    marginFrac = 0.008;
end

axes(ax);
hold(ax,'on');

yl = ylim(ax);
y_min = yl(1);
y_max = yl(2);

bar_h = barFrac * (y_max - y_min);
margin_h = marginFrac * (y_max - y_min);

yt = y_max - margin_h;
yb = yt - bar_h;

% Keep bar split at transition time 0.
xSplit = 0;
if xSplit <= xspan(1) || xSplit >= xspan(2)
    xSplit = mean(xspan);
end

switch char(trans)
    case 'AWAKEtoNREM'
        c1 = [0 64 64]/255;
        c2 = [0 174 239]/255;

    case 'NREMtoAWAKE'
        c1 = [0 174 239]/255;
        c2 = [0 64 64]/255;

    case 'NREMtoREM'
        c1 = [0 174 239]/255;
        c2 = [254 139 0]/255;

    case 'REMtoAWAKE'
        c1 = [254 139 0]/255;
        c2 = [0 64 64]/255;

    otherwise
        c1 = [0.7 0.7 0.7];
        c2 = [0.7 0.7 0.7];
end

x1 = [xspan(1) xSplit xSplit xspan(1)];
y1 = [yb yb yt yt];

x2 = [xSplit xspan(2) xspan(2) xSplit];
y2 = [yb yb yt yt];

p1 = patch(ax, x1, y1, c1, ...
    'EdgeColor','none', ...
    'HandleVisibility','off', ...
    'Clipping','on');

p2 = patch(ax, x2, y2, c2, ...
    'EdgeColor','none', ...
    'HandleVisibility','off', ...
    'Clipping','on');

try
    uistack(p1,'top');
    uistack(p2,'top');
catch
end

ylim(ax, yl);
ax.YLimMode = 'manual';

end

%% ========================================================================
%% TRANSITION STATS FIGURE: NE + ACh together
%% ========================================================================

function figH = plotTransitionChangeBarsCombined(T, StatsTable, transitionList, statsMode, ...
    colNE_G, colNE_M, colACh_G, colACh_M, showMouseScatter, ...
    fontName, fontSizeAx, fontSizeLab, fontSizeTitle, fontSizeLeg)

figH = figure('Name','Transition GFP stats: GRAB vs mutant', ...
    'Color','w','Position',[100 100 1250 620]);

ax = axes(figH);
hold(ax,'on');

barWidth = 0.18;
jit = 0.035;

x = 1:numel(transitionList);
offsets = [-0.30 -0.10 0.10 0.30];

barLabels = {'GRAB NE','Mutant NE','GRAB ACh','Mutant ACh'};
barColors = {colNE_G, colNE_M, colACh_G, colACh_M};

hBars = gobjects(1,4);

for tt = 1:numel(transitionList)
    tr = transitionList{tt};

    vals = cell(1,4);

    vals{1} = T.StatsValue(strcmp(string(T.Transition),tr) & strcmp(string(T.Signal),'NE')  & strcmp(string(T.Dataset),'GRAB'));
    vals{2} = T.StatsValue(strcmp(string(T.Transition),tr) & strcmp(string(T.Signal),'NE')  & strcmp(string(T.Dataset),'Mutant'));
    vals{3} = T.StatsValue(strcmp(string(T.Transition),tr) & strcmp(string(T.Signal),'ACh') & strcmp(string(T.Dataset),'GRAB'));
    vals{4} = T.StatsValue(strcmp(string(T.Transition),tr) & strcmp(string(T.Signal),'ACh') & strcmp(string(T.Dataset),'Mutant'));

    for kk = 1:4
        y = vals{kk};
        y = y(isfinite(y));

        m  = mean(y,'omitnan');
        se = semOmitNaN(y);

        bx = x(tt) + offsets(kk);

        hb = bar(ax, bx, m, barWidth, ...
            'FaceColor',barColors{kk}, ...
            'EdgeColor','none');

        if tt == 1
            hBars(kk) = hb;
            hBars(kk).DisplayName = barLabels{kk};
        else
            hb.HandleVisibility = 'off';
        end

        errorbar(ax, bx, m, se, 'k', ...
            'LineStyle','none','LineWidth',1.2,'CapSize',7, ...
            'HandleVisibility','off');

        if showMouseScatter && ~isempty(y)
            scatter(ax, bx + (rand(size(y))-0.5)*2*jit, y, ...
                35, 'o', ...
                'MarkerFaceColor','w', ...
                'MarkerEdgeColor',barColors{kk}, ...
                'LineWidth',1.2, ...
                'HandleVisibility','off');
        end
    end

    addPText_Transition(ax, StatsTable, tr, 'NE',  x(tt)-0.20, vals{1}, vals{2}, fontName, fontSizeAx);
    addPText_Transition(ax, StatsTable, tr, 'ACh', x(tt)+0.20, vals{3}, vals{4}, fontName, fontSizeAx);
end

set(ax,'XTick',x,'XTickLabel',cellfun(@prettyTransitionName, transitionList, 'UniformOutput',false), ...
    'FontName',fontName,'FontSize',fontSizeAx, ...
    'TickDir','out');
xtickangle(ax,35);

switch lower(statsMode)
    case 'absdiff'
        ylab = '|Post - Pre| GFP change';
    case 'signeddiff'
        ylab = 'Post - Pre GFP change';
    otherwise
        ylab = 'GFP change';
end

ylabel(ax,ylab,'FontName',fontName,'FontSize',fontSizeLab);
title(ax,'Transition-triggered GFP change: GRAB vs mutant','FontName',fontName,'FontSize',fontSizeTitle);

legend(ax,hBars,barLabels,'Location','best','Box','off','FontName',fontName,'FontSize',fontSizeLeg);

box(ax,'off');
axis(ax,'square');

end

function addPText_Transition(ax, StatsTable, tr, sig, xpos, y1, y2, fontName, fontSizeAx)

idx = strcmp(string(StatsTable.Transition),tr) & strcmp(string(StatsTable.Signal),sig);

if ~any(idx)
    return
end

p = StatsTable.P_raw(find(idx,1,'first'));

if ~isfinite(p)
    return
end

yAll = [y1(:); y2(:)];
yAll = yAll(isfinite(yAll));

if isempty(yAll)
    return
end

yl = ylim(ax);
yr = yl(2) - yl(1);
ypos = max(yAll) + 0.06*yr;

text(ax, xpos, ypos, sprintf('%s p=%.3g', sig, p), ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', ...
    'FontName',fontName, ...
    'FontSize',fontSizeAx-2);

end

%% ========================================================================
%% GENERAL HELPERS
%% ========================================================================

function X = getIfField(S, fieldName)

X = [];

if isstruct(S) && isfield(S, fieldName)
    X = S.(fieldName);
end

end

function se = semOmitNaN(x)

x = x(:);
x = x(isfinite(x));

if isempty(x)
    se = NaN;
else
    se = std(x,0,'omitnan') ./ sqrt(numel(x));
end

end

function [pFDR, sigFDR] = bhFDR(pVals, alpha)

pVals = pVals(:);
pFDR = nan(size(pVals));
sigFDR = false(size(pVals));

valid = isfinite(pVals);
p = pVals(valid);

if isempty(p)
    return
end

[ps, order] = sort(p, 'ascend');
m = numel(ps);

q = (m ./ (1:m)') .* ps;
q = flipud(cummin(flipud(q)));
q = min(q, 1);

qOrig = nan(size(p));
qOrig(order) = q;

pFDR(valid) = qOrig;
sigFDR(valid) = pFDR(valid) < alpha;

end

function c2 = lightenColor(c, amount)

% amount = 0 gives original color
% amount = 1 gives white
c2 = c + (1 - c) .* amount;
c2 = max(min(c2,1),0);

end

function s = prettyTransitionName(tr)

switch char(tr)
    case 'AWAKEtoNREM'
        s = 'Awake to NREM';
    case 'NREMtoAWAKE'
        s = 'NREM to Awake';
    case 'NREMtoREM'
        s = 'NREM to REM';
    case 'REMtoAWAKE'
        s = 'REM to Awake';
    otherwise
        s = strrep(char(tr),'to',' to ');
end

end