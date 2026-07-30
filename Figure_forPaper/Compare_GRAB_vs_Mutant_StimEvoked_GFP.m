%% Compare_GRAB_vs_Mutant_StimEvoked_GFP.m
% Compare stimulus-evoked GFP responses between actual GRAB sensors and mutant sensors.
%
% Loads:
%   D:\NEACh\Stim_results_sleep_SingleBaseline.mat
%   D:\NEAChM\Stim_results_sleep_SingleBaseline.mat
%
% If primary file is missing, it falls back to:
%   Stim_results.mat
%
% Plots:
%   1) Contralateral stimulation
%   2) Auditory control stimulation
%
% Signals:
%   NE GFP only
%   ACh GFP only
%
% No CBV.
%
% New:
%   - No xline at time 0.
%   - Stim bar is thinner and lighter.
%   - Extracts animal-level post-stim peak values.
%   - Compares GRAB vs mutant using Welch two-sample t-test.
%   - Saves peak stats table and peak value table.

clear; clc;
close all

%% ===================== USER SETTINGS =====================

rootGRAB   = 'D:\NEACh';
rootMutant = 'D:\NEAChM';

% Select animals for each group
grabAnimalIDs = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};%
mutantAnimalIDs = { ...
    'NEAChM002', ...
    'NEAChM003' ...
    };

% Result filename options
stimFilePrimary  = 'Stim_results_sleep_SingleBaseline.mat';
stimFileFallback = 'Stim_results.mat';
stimVarName      = 'Stim_results';

% If you are using sleep-specific result files, set this true.
% Otherwise keep false.
useSleepCats = false;
sleepCat     = 'All';     % All | Awake | NREM | REM | NREM_nW | REM_nW | NREM_W | REM_W

% Which panels to plot/analyze
% Options: {'Ipsi','Contra','Auditory'}
plotPanels = {'Contra'};

% Optional filtering
useMedianFilterGFP = true;
medFiltWin         = 15;      % samples, forced odd

useLPF_All = false;
lpCutoff   = 1;               % Hz
lpOrder    = 3;
Fs         = 30;

% Plot window and y-limits
xWin = [-5 15];
yLim = [-1 4];

% Peak analysis
peakWindowSec = [0 10];        % post-stim peak search window
peakMode      = 'max';        % 'max' | 'absmax'

% Stats
alpha = 0.05;

% Save
saveFigs = true;
saveRoot = fullfile(rootGRAB, 'GRAB_vs_Mutant_StimEvoked_GFP');

%% ===================== STYLE =====================

fontName      = 'Arial';
fontSizeAx    = 14;
fontSizeLab   = 18;
fontSizeTitle = 18;
fontSizeLeg   = 14;
lw            = 2;

% Same color family; darker = GRAB, lighter = mutant
colNE_GRAB    = [0.4660 0.6740 0.1880];
colNE_Mutant  = [54 172 113]/255;


colACh_GRAB   = [0 0.4470 0.7410];
colACh_Mutant = [0 232 220]/255;

% Softer stim bar
colRect       = [0.75 0.75 0.75];
alphaRect     = 0.25;
stimBarFrac   = 0.025;   % thinner bar; fraction of y-axis height

if mod(medFiltWin,2)==0
    medFiltWin = medFiltWin + 1;
end

global EVENT_LPF_CFG
EVENT_LPF_CFG = struct();

if useLPF_All
    [bLP,aLP] = butter(lpOrder, lpCutoff/(Fs/2), 'low');
    EVENT_LPF_CFG.use = true;
    EVENT_LPF_CFG.b   = bLP;
    EVENT_LPF_CFG.a   = aLP;
else
    EVENT_LPF_CFG.use = false;
end

if saveFigs && ~exist(saveRoot,'dir')
    mkdir(saveRoot);
end

%% ===================== LOAD STIM RESULTS =====================

fprintf('\nLoading GRAB stim results...\n');
grabStimFile = findStimFile(rootGRAB, stimFilePrimary, stimFileFallback, useSleepCats);
Stim_GRAB = loadResultsStruct(grabStimFile, stimVarName);

fprintf('\nLoading mutant stim results...\n');
mutStimFile = findStimFile(rootMutant, stimFilePrimary, stimFileFallback, useSleepCats);
Stim_Mutant = loadResultsStruct(mutStimFile, stimVarName);

%% ===================== COLLECT GFP DATA =====================

fprintf('\nCollecting stimulus-evoked GFP responses...\n');

D_GRAB = buildStimGFPOnly(Stim_GRAB, grabAnimalIDs, sleepCat);
D_MUT  = buildStimGFPOnly(Stim_Mutant, mutantAnimalIDs, sleepCat);

% Apply median filtering for plotting
D_GRAB = filterStimStruct(D_GRAB, useMedianFilterGFP, medFiltWin);
D_MUT  = filterStimStruct(D_MUT,  useMedianFilterGFP, medFiltWin);

%% ===================== PEAK STATS =====================

fprintf('\nExtracting animal-level post-stim peaks and running t-tests...\n');

PeakValuesTable = collectStimPeakValuesByAnimal( ...
    Stim_GRAB, Stim_Mutant, ...
    grabAnimalIDs, mutantAnimalIDs, ...
    plotPanels, sleepCat, ...
    peakWindowSec, peakMode, ...
    useMedianFilterGFP, medFiltWin);

PeakStatsTable = runPeakStats_GRAB_vs_Mutant(PeakValuesTable, alpha);

disp(PeakStatsTable);


%% ===================== PLOT TRACES + PEAK STATS FIGURE =====================

nPanels = numel(plotPanels);

if nPanels ~= 1
    error('This combined 2x1 figure version is written for one plotPanel at a time. Set plotPanels = {''Contra''}; or {''Ipsi''}; or {''Auditory''}.');
end

panelName = plotPanels{1};

switch lower(panelName)
    case 'ipsi'
        P_GRAB = D_GRAB.Ipsi;
        P_MUT  = D_MUT.Ipsi;
        titleStr = 'Ipsilateral Stimulation';

    case 'contra'
        P_GRAB = D_GRAB.Contra;
        P_MUT  = D_MUT.Contra;
        titleStr = 'Contralateral Stimulation';

    case 'auditory'
        P_GRAB = D_GRAB.Auditory;
        P_MUT  = D_MUT.Auditory;
        titleStr = 'Auditory Control Stimulation';

    otherwise
        error('Unknown panelName: %s', panelName);
end

figH = figure('Name','Stim evoked GFP and peak stats: GRAB vs Mutant', ...
    'Color','w','Position',[100 100 1200 520]);

tlo = tiledlayout(figH,1,2,'TileSpacing','compact','Padding','compact');

if useSleepCats
    sgtitle(tlo, sprintf('Stimulus-evoked GFP responses: GRAB vs mutant (%s)', sleepCat), ...
        'FontName',fontName,'FontSize',fontSizeTitle);
else
    sgtitle(tlo, 'Stimulus-evoked GFP responses: GRAB vs mutant', ...
        'FontName',fontName,'FontSize',fontSizeTitle);
end

% ---------- Left panel: stimulus-evoked traces ----------
axTrace = nexttile(tlo,1);

plotStimPanelGFPOnly(axTrace, P_GRAB, P_MUT, ...
    colNE_GRAB, colNE_Mutant, colACh_GRAB, colACh_Mutant, ...
    colRect, alphaRect, stimBarFrac, titleStr, ...
    xWin, yLim, fontName, fontSizeAx, fontSizeLab, fontSizeTitle, fontSizeLeg, lw);

% ---------- Right panel: peak stats ----------
axStats = nexttile(tlo,2);

plotPeakStatsSinglePanel(axStats, PeakValuesTable, PeakStatsTable, panelName, ...
    colNE_GRAB, colNE_Mutant, colACh_GRAB, colACh_Mutant, ...
    fontName, fontSizeAx, fontSizeLab, fontSizeTitle);

title(axStats, sprintf('Post-stim peak GFP | %.1f to %.1f s', ...
    peakWindowSec(1), peakWindowSec(2)), ...
    'FontName',fontName,'FontSize',fontSizeTitle);

%% ===================== SAVE =====================

if saveFigs
    tag = 'All';
    if useSleepCats
        tag = sleepCat;
    end

    base = fullfile(saveRoot, sprintf('GRAB_vs_Mutant_StimEvoked_GFP_TraceAndStats_%s', tag));

    savefig(figH, [base '.fig']);
    set(figH,'Renderer','painters','PaperPositionMode','auto');
    print(figH, [base '.pdf'], '-dpdf','-bestfit');
    set(figH,'Renderer','opengl');
    print(figH, [base '.png'], '-dpng','-r300');

    basePeak = fullfile(saveRoot, sprintf('GRAB_vs_Mutant_StimEvoked_GFP_PeakStats_%s', tag));

    writetable(PeakValuesTable, [basePeak '_PeakValues.csv']);
    writetable(PeakStatsTable,  [basePeak '_Stats.csv']);

    SaveData = struct();
    SaveData.D_GRAB = D_GRAB;
    SaveData.D_MUT  = D_MUT;
    SaveData.PeakValuesTable = PeakValuesTable;
    SaveData.PeakStatsTable  = PeakStatsTable;
    SaveData.grabAnimalIDs = grabAnimalIDs;
    SaveData.mutantAnimalIDs = mutantAnimalIDs;
    SaveData.grabStimFile = grabStimFile;
    SaveData.mutStimFile  = mutStimFile;
    SaveData.settings.useSleepCats = useSleepCats;
    SaveData.settings.sleepCat = sleepCat;
    SaveData.settings.plotPanels = plotPanels;
    SaveData.settings.useMedianFilterGFP = useMedianFilterGFP;
    SaveData.settings.medFiltWin = medFiltWin;
    SaveData.settings.useLPF_All = useLPF_All;
    SaveData.settings.lpCutoff = lpCutoff;
    SaveData.settings.lpOrder = lpOrder;
    SaveData.settings.Fs = Fs;
    SaveData.settings.peakWindowSec = peakWindowSec;
    SaveData.settings.peakMode = peakMode;
    SaveData.settings.alpha = alpha;

    save([base '_DataAndStats.mat'], 'SaveData', '-v7.3');
end

fprintf('\nDone.\n');
%% ========================================================================
%% LOCAL FUNCTIONS
%% ========================================================================

function stimFile = findStimFile(rootFolder, primaryName, fallbackName, useSleepCats)

if useSleepCats
    primaryNameSleep  = 'Stim_results_sleep_SingleBaseline.mat';
    fallbackNameSleep = 'Stim_results_sleep.mat';

    p1 = fullfile(rootFolder, primaryNameSleep);
    p2 = fullfile(rootFolder, fallbackNameSleep);

    if exist(p1,'file') == 2
        stimFile = p1;
        fprintf('  Using: %s\n', stimFile);
        return
    elseif exist(p2,'file') == 2
        stimFile = p2;
        fprintf('  Using: %s\n', stimFile);
        return
    else
        error('Could not find sleep stim result file in %s.', rootFolder);
    end
else
    p1 = fullfile(rootFolder, primaryName);
    p2 = fullfile(rootFolder, fallbackName);

    if exist(p1,'file') == 2
        stimFile = p1;
        fprintf('  Using: %s\n', stimFile);
        return
    elseif exist(p2,'file') == 2
        stimFile = p2;
        fprintf('  Using: %s\n', stimFile);
        return
    else
        error('Could not find stim result file in %s.', rootFolder);
    end
end

end

function R = loadResultsStruct(matPath, varName)

S = load(matPath);

if isfield(S, varName)
    R = S.(varName);
    return
end

fns = fieldnames(S);
for i = 1:numel(fns)
    if isstruct(S.(fns{i}))
        R = S.(fns{i});
        warning('Variable %s was not found. Using struct variable %s instead.', varName, fns{i});
        return
    end
end

error('No struct variable found in %s.', matPath);

end

function D = buildStimGFPOnly(R, animalIDs, catName)

D.Ipsi     = struct('NE',[],'ACh',[]);
D.Contra   = D.Ipsi;
D.Auditory = D.Ipsi;

animalIDs = cellstr(string(animalIDs));

for i = 1:numel(animalIDs)
    id = animalIDs{i};

    if ~isfield(R,id)
        warning('Animal %s not found in Stim_results.', id);
        continue
    end

    % Ipsilateral mapping:
    %   NE ipsi  = RPadSol
    %   ACh ipsi = LPadSol
    if isfield(R.(id),'RPadSol')
        [NE_i, ~] = pullSolGFPOnly(R.(id).RPadSol, catName);
        D.Ipsi.NE = stackIfAny(D.Ipsi.NE, NE_i);
    end

    if isfield(R.(id),'LPadSol')
        [~, ACh_i] = pullSolGFPOnly(R.(id).LPadSol, catName);
        D.Ipsi.ACh = stackIfAny(D.Ipsi.ACh, ACh_i);
    end

    % Contralateral mapping:
    %   NE contra  = LPadSol
    %   ACh contra = RPadSol
    if isfield(R.(id),'LPadSol')
        [NE_c, ~] = pullSolGFPOnly(R.(id).LPadSol, catName);
        D.Contra.NE = stackIfAny(D.Contra.NE, NE_c);
    end

    if isfield(R.(id),'RPadSol')
        [~, ACh_c] = pullSolGFPOnly(R.(id).RPadSol, catName);
        D.Contra.ACh = stackIfAny(D.Contra.ACh, ACh_c);
    end

    % Auditory control:
    %   both NE and ACh from AudSol
    if isfield(R.(id),'AudSol')
        [NE_a, ACh_a] = pullSolGFPOnly(R.(id).AudSol, catName);
        D.Auditory.NE  = stackIfAny(D.Auditory.NE,  NE_a);
        D.Auditory.ACh = stackIfAny(D.Auditory.ACh, ACh_a);
    end
end

end

function [NEraw, AChraw] = pullSolGFPOnly(Ssol, catName)

NEraw  = [];
AChraw = [];

if ~isstruct(Ssol)
    return
end

SS = [];

if isfield(Ssol, catName)
    SS = Ssol.(catName);
elseif isfield(Ssol,'All')
    SS = Ssol.All;
else
    fns = fieldnames(Ssol);
    for k = 1:numel(fns)
        if isstruct(Ssol.(fns{k}))
            SS = Ssol.(fns{k});
            break
        end
    end
end

if isempty(SS) || ~isstruct(SS)
    return
end

NEraw  = getMatrixAnyGFP(SS,'P_NE');
AChraw = getMatrixAnyGFP(SS,'P_ACh');

end

function D = filterStimStruct(D, useMedianFilterGFP, medFiltWin)

fieldsPanel = {'Ipsi','Contra','Auditory'};
fieldsSig   = {'NE','ACh'};

for pp = 1:numel(fieldsPanel)
    p = fieldsPanel{pp};

    for ss = 1:numel(fieldsSig)
        s = fieldsSig{ss};

        if isfield(D.(p),s)
            D.(p).(s) = maybeMedFilt_eventsBySamples(D.(p).(s), useMedianFilterGFP, medFiltWin);
        end
    end
end

end

function plotStimPanelGFPOnly(ax, P_GRAB, P_MUT, ...
    colNE_G, colNE_M, colACh_G, colACh_M, ...
    colRect, alphaRect, stimBarFrac, titleStr, ...
    xWin, yLim, fontName, fontSizeAx, fontSizeLab, fontSizeTitle, fontSizeLeg, lw)

axes(ax);
cla(ax);
hold(ax,'on');

t = buildTimeVec30(P_GRAB.NE, P_GRAB.ACh, P_MUT.NE, P_MUT.ACh);

if isempty(t)
    axis(ax,'off');
    title(ax,[titleStr ' (no data)'], 'FontName',fontName,'FontSize',fontSizeTitle);
    return
end

[mNE_G,  ciNE_G]  = meanCI(P_GRAB.NE);
[mNE_M,  ciNE_M]  = meanCI(P_MUT.NE);
[mACh_G, ciACh_G] = meanCI(P_GRAB.ACh);
[mACh_M, ciACh_M] = meanCI(P_MUT.ACh);

h = gobjects(0);
labs = {};

if ~isempty(mNE_G)
    ciPatch(ax, t, ciNE_G, colNE_G, 0.13);
    h(end+1) = plot(ax, t, mNE_G, '-', 'Color',colNE_G, 'LineWidth',lw, ...
        'DisplayName','GRAB NE'); %#ok<AGROW>
    labs{end+1} = 'GRAB NE'; %#ok<AGROW>
end

if ~isempty(mNE_M)
    ciPatch(ax, t, ciNE_M, colNE_M, 0.13);
    h(end+1) = plot(ax, t, mNE_M, '-', 'Color',colNE_M, 'LineWidth',lw, ...
        'DisplayName','Mutant NE'); %#ok<AGROW>
    labs{end+1} = 'Mutant NE'; %#ok<AGROW>
end

if ~isempty(mACh_G)
    ciPatch(ax, t, ciACh_G, colACh_G, 0.13);
    h(end+1) = plot(ax, t, mACh_G, '-', 'Color',colACh_G, 'LineWidth',lw, ...
        'DisplayName','GRAB ACh'); %#ok<AGROW>
    labs{end+1} = 'GRAB ACh'; %#ok<AGROW>
end

if ~isempty(mACh_M)
    ciPatch(ax, t, ciACh_M, colACh_M, 0.13);
    h(end+1) = plot(ax, t, mACh_M, '-', 'Color',colACh_M, 'LineWidth',lw, ...
        'DisplayName','Mutant ACh'); %#ok<AGROW>
    labs{end+1} = 'Mutant ACh'; %#ok<AGROW>
end

xlim(ax,xWin);

if ~isempty(yLim)
    ylim(ax,yLim);
end

% Stim bar only. No xline.
addStimBarAtBottom(ax, 0, 1, colRect, alphaRect, stimBarFrac);

xlabel(ax,'Time (s)', 'FontName',fontName,'FontSize',fontSizeLab);
ylabel(ax,'\DeltaF/F (%)', 'FontName',fontName,'FontSize',fontSizeLab);
title(ax,titleStr, 'FontName',fontName,'FontSize',fontSizeTitle);

set(ax,'FontName',fontName,'FontSize',fontSizeAx,'TickDir','out');
box(ax,'off');
axis(ax,'square');

if ~isempty(h)
    L = legend(ax, h, labs, 'Location','best');
    set(L,'Box','off','FontName',fontName,'FontSize',fontSizeLeg);
    try
        L.ItemTokenSize = [10 8];
        L.NumColumns = 2;
    catch
    end
end

end

function hRect = addStimBarAtBottom(ax, x0, x1, faceRGB, alphaVal, stimBarFrac)

yl = ylim(ax);

yrange = yl(2) - yl(1);
barHeight = stimBarFrac * yrange;
y0 = yl(1);
y1 = yl(1) + barHeight;

hRect = patch(ax, ...
    [x0 x1 x1 x0], ...
    [y0 y0 y1 y1], ...
    faceRGB, ...
    'EdgeColor','none', ...
    'FaceAlpha',alphaVal, ...
    'Clipping','on', ...
    'HandleVisibility','off');

try
    uistack(hRect,'bottom');
catch
end

ylim(ax,yl);
ax.YLimMode = 'manual';

end

%% ========================================================================
%% PEAK STATS FUNCTIONS
%% ========================================================================

function PeakValuesTable = collectStimPeakValuesByAnimal( ...
    Stim_GRAB, Stim_MUT, grabIDs, mutIDs, plotPanels, catName, ...
    peakWindowSec, peakMode, useMedianFilterGFP, medFiltWin)

rows = {};

rows = appendGroupPeakRows(rows, Stim_GRAB, grabIDs, 'GRAB', plotPanels, catName, ...
    peakWindowSec, peakMode, useMedianFilterGFP, medFiltWin);

rows = appendGroupPeakRows(rows, Stim_MUT, mutIDs, 'Mutant', plotPanels, catName, ...
    peakWindowSec, peakMode, useMedianFilterGFP, medFiltWin);

if isempty(rows)
    PeakValuesTable = table();
else
    PeakValuesTable = cell2table(rows, 'VariableNames', ...
        {'Dataset','Mouse','Panel','Signal','PeakValue','PeakTime','N_Trials'});

    PeakValuesTable.Dataset = string(PeakValuesTable.Dataset);
    PeakValuesTable.Mouse   = string(PeakValuesTable.Mouse);
    PeakValuesTable.Panel   = string(PeakValuesTable.Panel);
    PeakValuesTable.Signal  = string(PeakValuesTable.Signal);
end

end

function rows = appendGroupPeakRows(rows, R, animalIDs, datasetName, plotPanels, catName, ...
    peakWindowSec, peakMode, useMedianFilterGFP, medFiltWin)

animalIDs = cellstr(string(animalIDs));

for aa = 1:numel(animalIDs)
    id = animalIDs{aa};

    if ~isfield(R,id)
        warning('%s animal %s not found in Stim_results.', datasetName, id);
        continue
    end

    for pp = 1:numel(plotPanels)
        panelName = plotPanels{pp};

        switch lower(panelName)
            case 'ipsi'
                % NE ipsi = RPadSol; ACh ipsi = LPadSol
                NEraw = [];
                AChraw = [];

                if isfield(R.(id),'RPadSol')
                    [NEraw, ~] = pullSolGFPOnly(R.(id).RPadSol, catName);
                end
                if isfield(R.(id),'LPadSol')
                    [~, AChraw] = pullSolGFPOnly(R.(id).LPadSol, catName);
                end

            case 'contra'
                % NE contra = LPadSol; ACh contra = RPadSol
                NEraw = [];
                AChraw = [];

                if isfield(R.(id),'LPadSol')
                    [NEraw, ~] = pullSolGFPOnly(R.(id).LPadSol, catName);
                end
                if isfield(R.(id),'RPadSol')
                    [~, AChraw] = pullSolGFPOnly(R.(id).RPadSol, catName);
                end

            case 'auditory'
                NEraw = [];
                AChraw = [];

                if isfield(R.(id),'AudSol')
                    [NEraw, AChraw] = pullSolGFPOnly(R.(id).AudSol, catName);
                end

            otherwise
                error('Unknown panelName: %s', panelName);
        end

        [pkNE, tNE, nNE] = animalPeakFromTrials(NEraw, peakWindowSec, peakMode, useMedianFilterGFP, medFiltWin);
        if isfinite(pkNE)
            rows(end+1,:) = {datasetName, id, panelName, 'NE', pkNE, tNE, nNE}; %#ok<AGROW>
        end

        [pkACh, tACh, nACh] = animalPeakFromTrials(AChraw, peakWindowSec, peakMode, useMedianFilterGFP, medFiltWin);
        if isfinite(pkACh)
            rows(end+1,:) = {datasetName, id, panelName, 'ACh', pkACh, tACh, nACh}; %#ok<AGROW>
        end
    end
end

end

function [peakVal, peakTime, nTrials] = animalPeakFromTrials(X, peakWindowSec, peakMode, useMedianFilterGFP, medFiltWin)

peakVal = NaN;
peakTime = NaN;
nTrials = 0;

if isempty(X)
    return
end

if isvector(X)
    X = X(:).';
end

X = maybeMedFilt_eventsBySamples(X, useMedianFilterGFP, medFiltWin);
X = maybeLPF_eventsBySamples(X);

t = buildTimeVec30(X);

if isempty(t)
    return
end

idx = t >= peakWindowSec(1) & t <= peakWindowSec(2);

if ~any(idx)
    return
end

nTrials = size(X,1);

meanTrace = mean(X,1,'omitnan');

switch lower(peakMode)
    case 'max'
        [peakVal, localIdx] = max(meanTrace(idx), [], 'omitnan');

    case 'absmax'
        tmp = meanTrace(idx);
        [~, localIdx] = max(abs(tmp), [], 'omitnan');
        peakVal = tmp(localIdx);

    otherwise
        error('Unknown peakMode: %s. Use max or absmax.', peakMode);
end

tWin = t(idx);
peakTime = tWin(localIdx);

end

function StatsTable = runPeakStats_GRAB_vs_Mutant(PeakValuesTable, alpha)

if isempty(PeakValuesTable)
    StatsTable = table();
    return
end

panels = unique(string(PeakValuesTable.Panel), 'stable');
signals = {'NE','ACh'};

rows = {};

for pp = 1:numel(panels)
    panelName = panels(pp);

    for ss = 1:numel(signals)
        sig = signals{ss};

        yG = PeakValuesTable.PeakValue( ...
            strcmp(string(PeakValuesTable.Dataset),'GRAB') & ...
            strcmp(string(PeakValuesTable.Panel),panelName) & ...
            strcmp(string(PeakValuesTable.Signal),sig));

        yM = PeakValuesTable.PeakValue( ...
            strcmp(string(PeakValuesTable.Dataset),'Mutant') & ...
            strcmp(string(PeakValuesTable.Panel),panelName) & ...
            strcmp(string(PeakValuesTable.Signal),sig));

        yG = yG(isfinite(yG));
        yM = yM(isfinite(yM));

        nG = numel(yG);
        nM = numel(yM);

        meanG = mean(yG,'omitnan');
        meanM = mean(yM,'omitnan');
        semG  = semOmitNaN(yG);
        semM  = semOmitNaN(yM);

        if nG >= 2 && nM >= 2
            [h,p,ci,stats] = ttest2(yG, yM, 'Vartype','unequal', 'Alpha',alpha);
            tstat = stats.tstat;
            df = stats.df;
            ciLow = ci(1);
            ciHigh = ci(2);
        else
            h = NaN;
            p = NaN;
            tstat = NaN;
            df = NaN;
            ciLow = NaN;
            ciHigh = NaN;
        end

        rows(end+1,:) = { ...
            char(panelName), sig, ...
            nG, nM, ...
            meanG, meanM, ...
            meanG - meanM, ...
            semG, semM, ...
            tstat, df, p, h, ciLow, ciHigh}; %#ok<AGROW>
    end
end

StatsTable = cell2table(rows, 'VariableNames', ...
    {'Panel','Signal', ...
     'N_GRAB','N_Mutant', ...
     'Mean_GRAB','Mean_Mutant', ...
     'MeanDiff_GRAB_minus_Mutant', ...
     'SEM_GRAB','SEM_Mutant', ...
     'Tstat','DF','P_value','H_sig','CI_low','CI_high'});

end



function r = rangeSafe(yl)
r = yl(2) - yl(1);
if ~isfinite(r) || r == 0
    r = 1;
end
end

%% ========================================================================
%% DATA EXTRACTION HELPERS
%% ========================================================================

function M = getMatrixAnyGFP(S, hemiTag)

M = [];

if ~isstruct(S)
    return
end

% Preferred format:
%   S.GFP.P_NE.Raw
%   S.GFP.P_ACh.Raw
M = tryLeaves(getfield_safe(S, {'GFP', hemiTag}));
if ~isempty(M)
    return
end

% Flat format:
%   S.GFP_P_NE.Raw
%   S.GFP_P_ACh.Raw
flatName = ['GFP_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName));
    if ~isempty(M)
        return
    end
end

% Search one level deeper
fns = fieldnames(S);

for i = 1:numel(fns)
    val = S.(fns{i});

    if ~isstruct(val)
        continue
    end

    M = tryLeaves(getfield_safe(val, {'GFP', hemiTag}));
    if ~isempty(M)
        return
    end

    if isfield(val, flatName)
        M = tryLeaves(val.(flatName));
        if ~isempty(M)
            return
        end
    end
end

end

function M = tryLeaves(node)

M = [];

if isempty(node)
    return
end

if isnumeric(node)
    M = orientEventsBySamples(node);
    return
end

if ~isstruct(node)
    return
end

order = {'Raw','raw','data','Data','NormData','normData','Mean','mean'};

for k = 1:numel(order)
    fn = order{k};

    if isfield(node, fn) && ~isempty(node.(fn))
        X = node.(fn);

        if isnumeric(X)
            M = orientEventsBySamples(X);
            return
        end
    end
end

end

function Xev = orientEventsBySamples(X)

if isempty(X)
    Xev = [];
    return
end

if isvector(X)
    Xev = X(:).';
    return
end

[s1,s2] = size(X);

isSample1 = abs(s1 - 900) <= 6 || abs(s1 - 901) <= 6 || abs(s1 - 899) <= 6;
isSample2 = abs(s2 - 900) <= 6 || abs(s2 - 901) <= 6 || abs(s2 - 899) <= 6;

if isSample1 && ~isSample2
    Xev = X.';
elseif ~isSample1 && isSample2
    Xev = X;
else
    if s1 > s2
        Xev = X.';
    else
        Xev = X;
    end
end

end

function node = getfield_safe(S, path)

node = [];

if ~isstruct(S)
    return
end

node = S;

for i = 1:numel(path)
    p = path{i};

    if ~isfield(node, p)
        node = [];
        return
    end

    node = node.(p);
end

end

function out = stackIfAny(out, M)

if isempty(M)
    return
end

if isempty(out)
    out = M;
    return
end

if isvector(M)
    M = M(:).';
end

if size(out,2) == size(M,2)
    out = [out; M]; %#ok<AGROW>
else
    warning('Skipping matrix because sample count does not match existing data.');
end

end

function t = buildTimeVec30(varargin)

Fs = 30;
N = 0;

for k = 1:numel(varargin)
    M = varargin{k};

    if ~isempty(M)
        N = size(M,2);
        break
    end
end

if N == 0
    t = [];
else
    t = (0:(N-1))/Fs - 15;
end

end

%% ========================================================================
%% MEAN / CI / FILTERING
%% ========================================================================

function [mu, yCI] = meanCI(X)

if isempty(X)
    mu  = [];
    yCI = [];
    return
end

if isvector(X)
    X = X(:).';
end

X = maybeLPF_eventsBySamples(X);

n  = sum(isfinite(X),1);
mu = mean(X,1,'omitnan');
se = std(X,0,1,'omitnan') ./ sqrt(max(n,1));

try
    tcrit = tinv(0.975, max(n - 1, 1));
    tcrit(n < 2) = NaN;
catch
    tcrit = 1.96 .* ones(size(mu));
    tcrit(n < 2) = NaN;
end

yCI = [mu - tcrit .* se; mu + tcrit .* se];

end

function ciPatch(ax, t, yCI, colorRGB, alphaVal)

if isempty(yCI) || isempty(t)
    return
end

patch('Parent',ax, ...
    'XData',[t fliplr(t)], ...
    'YData',[yCI(1,:) fliplr(yCI(2,:))], ...
    'FaceColor',colorRGB, ...
    'FaceAlpha',alphaVal, ...
    'EdgeColor','none', ...
    'HitTest','off', ...
    'PickableParts','none', ...
    'HandleVisibility','off', ...
    'Clipping','on');

end

function Xf = maybeMedFilt_eventsBySamples(X, useMedFilt, winN)

if isempty(X) || ~useMedFilt
    Xf = X;
    return
end

X = double(X);

if isvector(X)
    X = X(:).';
end

winN = max(1, round(winN));
if mod(winN,2)==0
    winN = winN + 1;
end

Xf = X;

for r = 1:size(X,1)
    xr = X(r,:);

    if all(~isfinite(xr))
        continue
    end

    if any(isnan(xr))
        Xf(r,:) = medfiltFiniteSegments(xr, winN);
    else
        try
            Xf(r,:) = medfilt1(xr, winN, 'omitnan', 'truncate');
        catch
            Xf(r,:) = medfilt1(xr, winN);
        end
    end
end

end

function y = medfiltFiniteSegments(x, winN)

y = x;
good = isfinite(x);

if ~any(good)
    return
end

d = diff([false good false]);
starts = find(d == 1);
ends   = find(d == -1) - 1;

for k = 1:numel(starts)
    idx = starts(k):ends(k);

    if numel(idx) < winN
        continue
    end

    seg = x(idx);

    try
        y(idx) = medfilt1(seg, winN, 'omitnan', 'truncate');
    catch
        y(idx) = medfilt1(seg, winN);
    end
end

end

function Xf = maybeLPF_eventsBySamples(X)

global EVENT_LPF_CFG

if isempty(X)
    Xf = X;
    return
end

if ~isstruct(EVENT_LPF_CFG) || ~isfield(EVENT_LPF_CFG,'use') || ~EVENT_LPF_CFG.use
    Xf = X;
    return
end

X = double(X);

if isvector(X)
    X = X(:).';
end

Xf = X;

for r = 1:size(X,1)
    xr = X(r,:);

    if all(~isfinite(xr))
        continue
    end

    good = isfinite(xr);

    if all(good)
        try
            Xf(r,:) = filtfilt(EVENT_LPF_CFG.b, EVENT_LPF_CFG.a, xr);
        catch
            Xf(r,:) = xr;
        end
    else
        Xf(r,:) = filtfiltFiniteSegments(xr, EVENT_LPF_CFG.b, EVENT_LPF_CFG.a);
    end
end

end

function y = filtfiltFiniteSegments(x, b, a)

y = x;
good = isfinite(x);

if ~any(good)
    return
end

d = diff([false good false]);
starts = find(d == 1);
ends   = find(d == -1) - 1;

minN = 3 * max(numel(a), numel(b));

for k = 1:numel(starts)
    idx = starts(k):ends(k);

    if numel(idx) < minN
        continue
    end

    seg = x(idx);

    try
        y(idx) = filtfilt(b, a, seg);
    catch
        y(idx) = seg;
    end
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

function c2 = lightenColor(c, amount)

c2 = c + (1 - c) .* amount;
c2 = max(min(c2,1),0);

end

function plotPeakStatsSinglePanel(ax, T, StatsTable, panelName, ...
    colNE_G, colNE_M, colACh_G, colACh_M, ...
    fontName, fontSizeAx, fontSizeLab, fontSizeTitle)

axes(ax);
cla(ax);
hold(ax,'on');

barWidth = 0.22;
jit = 0.035;

x = [1.00 1.32 2.15 2.47];

barLabels = {'GRAB NE','Mutant NE','GRAB ACh','Mutant ACh'};
barColors = {
    colNE_G
    colNE_M
    colACh_G
    colACh_M
    };

yGRAB_NE = T.PeakValue(strcmp(string(T.Dataset),'GRAB') & ...
    strcmp(string(T.Panel),panelName) & ...
    strcmp(string(T.Signal),'NE'));

yMUT_NE = T.PeakValue(strcmp(string(T.Dataset),'Mutant') & ...
    strcmp(string(T.Panel),panelName) & ...
    strcmp(string(T.Signal),'NE'));

yGRAB_ACh = T.PeakValue(strcmp(string(T.Dataset),'GRAB') & ...
    strcmp(string(T.Panel),panelName) & ...
    strcmp(string(T.Signal),'ACh'));

yMUT_ACh = T.PeakValue(strcmp(string(T.Dataset),'Mutant') & ...
    strcmp(string(T.Panel),panelName) & ...
    strcmp(string(T.Signal),'ACh'));

Y = {yGRAB_NE, yMUT_NE, yGRAB_ACh, yMUT_ACh};

meanVals = nan(1,4);
semVals  = nan(1,4);

for kk = 1:4
    meanVals(kk) = mean(Y{kk},'omitnan');
    semVals(kk)  = semOmitNaN(Y{kk});
end

hBars = gobjects(1,4);

for kk = 1:4
    hBars(kk) = bar(ax, x(kk), meanVals(kk), barWidth, ...
        'FaceColor',barColors{kk}, ...
        'EdgeColor','none', ...
        'DisplayName',barLabels{kk});

    errorbar(ax, x(kk), meanVals(kk), semVals(kk), ...
        'k', ...
        'LineStyle','none', ...
        'LineWidth',1.2, ...
        'CapSize',7, ...
        'HandleVisibility','off');

    y = Y{kk};

    scatter(ax, x(kk) + (rand(size(y))-0.5)*2*jit, y, ...
        35, 'o', ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',barColors{kk}, ...
        'LineWidth',1.2, ...
        'HandleVisibility','off');
end

% NE p-value
rowNE = strcmp(string(StatsTable.Panel),panelName) & ...
        strcmp(string(StatsTable.Signal),'NE');

% ACh p-value
rowACh = strcmp(string(StatsTable.Panel),panelName) & ...
         strcmp(string(StatsTable.Signal),'ACh');

yMax = max([yGRAB_NE(:); yMUT_NE(:); yGRAB_ACh(:); yMUT_ACh(:); ...
    meanVals(:) + semVals(:)], [], 'omitnan');

if isfinite(yMax)

    % Add vertical headroom before placing stats text
    yMinData = min([yGRAB_NE(:); yMUT_NE(:); yGRAB_ACh(:); yMUT_ACh(:); ...
        meanVals(:) - semVals(:)], [], 'omitnan');

    if ~isfinite(yMinData)
        yMinData = 0;
    end

    yRangeData = yMax - yMinData;
    if ~isfinite(yRangeData) || yRangeData == 0
        yRangeData = 1;
    end

    ylim(ax, [yMinData - 0.12*yRangeData, yMax + 0.35*yRangeData]);

    yText = yMax + 0.12*yRangeData;

    if any(rowNE)
        pNE = StatsTable.P_value(find(rowNE,1,'first'));
        if isfinite(pNE)
            text(ax, mean(x(1:2)), yText, sprintf('NE p=%.3g',pNE), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom', ...
                'FontName',fontName, ...
                'FontSize',fontSizeAx-1);
        end
    end

    if any(rowACh)
        pACh = StatsTable.P_value(find(rowACh,1,'first'));
        if isfinite(pACh)
            text(ax, mean(x(3:4)), yText, sprintf('ACh p=%.3g',pACh), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom', ...
                'FontName',fontName, ...
                'FontSize',fontSizeAx-1);
        end
    end
end

set(ax,'XTick',[mean(x(1:2)) mean(x(3:4))], ...
    'XTickLabel',{'NE','ACh'}, ...
    'FontName',fontName, ...
    'FontSize',fontSizeAx, ...
    'TickDir','out');

xlim(ax,[0.65 2.82]);

ylabel(ax,'Peak \DeltaF/F (%)','FontName',fontName,'FontSize',fontSizeLab);

legend(ax,hBars,barLabels, ...
    'Location','best', ...
    'Box','off', ...
    'FontName',fontName, ...
    'FontSize',fontSizeAx-1);

box(ax,'off');
axis(ax,'square');

end