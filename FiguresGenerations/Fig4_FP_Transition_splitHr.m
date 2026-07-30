function [AnalysisResults_splitHr] = Fig4_FP_Transition_splitHr(rootFolder,saveFigs,delim,AnalysisResults_splitHr,FPanimalIDs,legendMode,varargin)
%________________________________________________________________________________________________________________________
% Fig4_FP_Transition_splitHr
%
% Uses ONLY AnalysisResults_splitHr
%
% Original figures use:
%   AnalysisResults_splitHr.(animalID).Transitions.(transition).All
%
% Split comparison figures overlay:
%   hr1, hr2, hr3, hr4
%
% Split comparison figures are SINGLE-SIGNAL only:
%   1) CBV only
%   2) GFP only
%   3) Pupil only
%
% RAW fields expected in each subgroup:
%   AChGFPRaw, NEGFPRaw, AChCBVRaw, NECBVRaw, PupilRaw
%________________________________________________________________________________________________________________________

if nargin < 6 || isempty(legendMode), legendMode = 'CaMKIIa'; end

%% ===================== DEFAULT CFG =====================
cfgDefault = struct();

cfgDefault.useMedianFilterCBV   = false;
cfgDefault.useMedianFilterGFP   = false;
cfgDefault.useMedianFilterPupil = false;
cfgDefault.medFiltWin           = 15;

cfgDefault.plotOnlyCBV = true;
cfgDefault.plotOnlyGFP = false;

cfgDefault.plotMain       = true;
cfgDefault.plotCBVvsPupil = false;
cfgDefault.plotGFPvsPupil = false;

cfgDefault.plotSplitComparisonCBV   = true;
cfgDefault.plotSplitComparisonGFP   = true;
cfgDefault.plotSplitComparisonPupil = true;
cfgDefault.showSplitCI              = false;

cfgDefault.cbvMode = 'combined';   % 'combined' | 'both' | 'ne' | 'ach'
cfgDefault.gfpMode = '';           % '' => legacy plotACh logic
cfgDefault.plotACh = false;

cfgDefault.groups = struct();
cfgDefault.groups.NE_GFP   = {};
cfgDefault.groups.ACh_GFP  = {};
cfgDefault.groups.NE_CBV   = {};
cfgDefault.groups.ACh_CBV  = {};
cfgDefault.groups.CBV_Comb = {};
cfgDefault.groups.Pupil    = {};

p = inputParser;
addParameter(p,'cfg',cfgDefault,@(x)isstruct(x) || isempty(x));
parse(p,varargin{:});

cfg = p.Results.cfg;
if isempty(cfg), cfg = struct(); end
cfg = applyDefaults(cfg, cfgDefault);

if ~isfield(cfg,'groups') || isempty(cfg.groups)
    cfg.groups = struct();
end
cfg.groups = applyDefaults(cfg.groups, cfgDefault.groups);
cfg.groups = normalizeGroupStruct(cfg.groups);

cfg.medFiltWin = round(cfg.medFiltWin);
if mod(cfg.medFiltWin,2)==0
    cfg.medFiltWin = cfg.medFiltWin + 1;
end

plotCBV_main = true;
plotGFP_main = true;
if cfg.plotOnlyCBV || cfg.plotOnlyGFP
    plotCBV_main = logical(cfg.plotOnlyCBV);
    plotGFP_main = logical(cfg.plotOnlyGFP);
end

cbvMode = lower(string(cfg.cbvMode));
if ~any(cbvMode == ["combined","both","ne","ach"])
    cbvMode = "combined";
end

gfpMode = lower(string(cfg.gfpMode));
if gfpMode == ""
    if isfield(cfg,'plotACh') && logical(cfg.plotACh)
        gfpMode = "both";
    else
        gfpMode = "ne";
    end
end
if ~any(gfpMode == ["ne","ach","both"])
    gfpMode = "ne";
end

doMain      = logical(cfg.plotMain);
doCBV_Pupil = logical(cfg.plotCBVvsPupil);
doGFP_Pupil = logical(cfg.plotGFPvsPupil);

doSplitCBV   = logical(cfg.plotSplitComparisonCBV);
doSplitGFP   = logical(cfg.plotSplitComparisonGFP);
doSplitPupil = logical(cfg.plotSplitComparisonPupil);

showSplitCI = logical(cfg.showSplitCI);

HEADROOM = 0.03;

%% ===================== SETUP =====================
FigInital = strfind(rootFolder,'\');
if ~isempty(FigInital)
    ManipulationType = rootFolder(FigInital(end)+1:end);
else
    ManipulationType = 'Results';
end

allTransitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
splitGroups = {'All','hr1','hr2','hr3','hr4'};
comparisonGroups = {'hr1','hr2','hr3','hr4'};

Fs = 30;
winSec = 60;
T1 = -winSec/2 + (1/Fs) : (1/Fs) : winSec/2;

data = struct();
tLen = struct();

for tt = 1:numel(allTransitions)
    tr = allTransitions{tt};
    for gg = 1:numel(splitGroups)
        gName = splitGroups{gg};
        data.(tr).(gName) = initDataBucket();
        tLen.(tr).(gName) = [];
    end
end

%% ===================== GATHER RAW TRIALS =====================
for aa = 1:length(FPanimalIDs)
    animalID = FPanimalIDs{aa};

    if ~isfield(AnalysisResults_splitHr,animalID) || ~isfield(AnalysisResults_splitHr.(animalID),'Transitions')
        continue
    end

    for tt = 1:numel(allTransitions)
        transition = allTransitions{tt};
        if ~isfield(AnalysisResults_splitHr.(animalID).Transitions, transition)
            continue
        end

        for gg = 1:numel(splitGroups)
            gName = splitGroups{gg};

            if ~isfield(AnalysisResults_splitHr.(animalID).Transitions.(transition), gName)
                continue
            end

            T = AnalysisResults_splitHr.(animalID).Transitions.(transition).(gName);

            AChRaw   = getIfField(T, 'AChGFPRaw');
            NERaw    = getIfField(T, 'NEGFPRaw');
            cbvACh   = getIfField(T, 'AChCBVRaw');
            cbvNE    = getIfField(T, 'NECBVRaw');
            PupilRaw = getIfField(T, 'PupilRaw');

            useNE_GFP  = isInGroup(animalID, cfg.groups.NE_GFP,  FPanimalIDs);
            useACh_GFP = isInGroup(animalID, cfg.groups.ACh_GFP, FPanimalIDs);
            useNE_CBV  = isInGroup(animalID, cfg.groups.NE_CBV,  FPanimalIDs);
            useACh_CBV = isInGroup(animalID, cfg.groups.ACh_CBV, FPanimalIDs);
            usePupil   = isInGroup(animalID, cfg.groups.Pupil,   FPanimalIDs);

            if isempty(cfg.groups.CBV_Comb)
                useCBV_Comb = (useNE_CBV || useACh_CBV);
            else
                useCBV_Comb = isInGroup(animalID, cfg.groups.CBV_Comb, FPanimalIDs);
            end

            if ~useACh_GFP, AChRaw = []; end
            if ~useNE_GFP,  NERaw  = []; end
            if ~useACh_CBV, cbvACh = []; end
            if ~useNE_CBV,  cbvNE  = []; end
            if ~usePupil,   PupilRaw = []; end

            if isempty(AChRaw) && isempty(NERaw) && isempty(cbvNE) && isempty(cbvACh) && isempty(PupilRaw)
                continue
            end

            thisLen = firstNonEmptyLen({AChRaw, NERaw, cbvNE, cbvACh, PupilRaw});
            if isempty(thisLen)
                continue
            end

            if isempty(tLen.(transition).(gName))
                tLen.(transition).(gName) = thisLen;
            end
            if thisLen ~= tLen.(transition).(gName)
                continue
            end

            if ~isempty(cbvNE)
                data.(transition).(gName).CBV_NE_trials = [data.(transition).(gName).CBV_NE_trials; cbvNE];
            end
            if ~isempty(cbvACh)
                data.(transition).(gName).CBV_ACh_trials = [data.(transition).(gName).CBV_ACh_trials; cbvACh];
            end

            CBVpooled = [];
            if useCBV_Comb
                bothExist = ~isempty(cbvNE) && ~isempty(cbvACh);
                if bothExist && size(cbvNE,2)==size(cbvACh,2)
                    if size(cbvNE,1)==size(cbvACh,1)
                        CBVpooled = nanmean(cat(3, cbvNE, cbvACh), 3);
                    else
                        CBVpooled = [cbvNE; cbvACh];
                    end
                elseif ~isempty(cbvNE)
                    CBVpooled = cbvNE;
                elseif ~isempty(cbvACh)
                    CBVpooled = cbvACh;
                end
            end

            if ~isempty(AChRaw)
                data.(transition).(gName).ACh_trials = [data.(transition).(gName).ACh_trials; AChRaw];
            end
            if ~isempty(NERaw)
                data.(transition).(gName).NE_trials = [data.(transition).(gName).NE_trials; NERaw];
            end
            if ~isempty(CBVpooled)
                data.(transition).(gName).CBV_trials = [data.(transition).(gName).CBV_trials; CBVpooled];
            end
            if ~isempty(PupilRaw)
                data.(transition).(gName).Pupil_trials = [data.(transition).(gName).Pupil_trials; PupilRaw];
            end
        end
    end
end

%% ===================== OPTIONAL MEDIAN FILTER =====================
for tt = 1:numel(allTransitions)
    tr = allTransitions{tt};
    for gg = 1:numel(splitGroups)
        gName = splitGroups{gg};

        if cfg.useMedianFilterCBV
            data.(tr).(gName).CBV_trials     = maybeMedFilt_eventsBySamples(data.(tr).(gName).CBV_trials,     true, cfg.medFiltWin);
            data.(tr).(gName).CBV_NE_trials  = maybeMedFilt_eventsBySamples(data.(tr).(gName).CBV_NE_trials,  true, cfg.medFiltWin);
            data.(tr).(gName).CBV_ACh_trials = maybeMedFilt_eventsBySamples(data.(tr).(gName).CBV_ACh_trials, true, cfg.medFiltWin);
        end
        if cfg.useMedianFilterGFP
            data.(tr).(gName).NE_trials  = maybeMedFilt_eventsBySamples(data.(tr).(gName).NE_trials,  true, cfg.medFiltWin);
            data.(tr).(gName).ACh_trials = maybeMedFilt_eventsBySamples(data.(tr).(gName).ACh_trials, true, cfg.medFiltWin);
        end
        if cfg.useMedianFilterPupil
            data.(tr).(gName).Pupil_trials = maybeMedFilt_eventsBySamples(data.(tr).(gName).Pupil_trials, true, cfg.medFiltWin);
        end
    end
end

%% ===================== COMPUTE STATS =====================
for tt = 1:numel(allTransitions)
    tr = allTransitions{tt};
    for gg = 1:numel(splitGroups)
        gName = splitGroups{gg};
        dat = data.(tr).(gName);

        if ~isempty(dat.CBV_trials)
            [data.(tr).(gName).CBV_Mean, data.(tr).(gName).CBV_STD, data.(tr).(gName).CBV_SEM, data.(tr).(gName).CBV_yCI95] = meanStdSemCI(dat.CBV_trials);
        end
        if ~isempty(dat.CBV_NE_trials)
            [data.(tr).(gName).CBV_NE_Mean, data.(tr).(gName).CBV_NE_STD, data.(tr).(gName).CBV_NE_SEM, data.(tr).(gName).CBV_NE_yCI95] = meanStdSemCI(dat.CBV_NE_trials);
        end
        if ~isempty(dat.CBV_ACh_trials)
            [data.(tr).(gName).CBV_ACh_Mean, data.(tr).(gName).CBV_ACh_STD, data.(tr).(gName).CBV_ACh_SEM, data.(tr).(gName).CBV_ACh_yCI95] = meanStdSemCI(dat.CBV_ACh_trials);
        end
        if ~isempty(dat.NE_trials)
            [data.(tr).(gName).NEGFP_Mean, data.(tr).(gName).NEGFP_STD, data.(tr).(gName).NEGFP_SEM, data.(tr).(gName).NEGFP_yCI95] = meanStdSemCI(dat.NE_trials);
        end
        if ~isempty(dat.ACh_trials)
            [data.(tr).(gName).AChGFP_Mean, data.(tr).(gName).AChGFP_STD, data.(tr).(gName).AChGFP_SEM, data.(tr).(gName).AChGFP_yCI95] = meanStdSemCI(dat.ACh_trials);
        end
        if ~isempty(dat.Pupil_trials)
            [data.(tr).(gName).Pupil_Mean, data.(tr).(gName).Pupil_STD, data.(tr).(gName).Pupil_SEM, data.(tr).(gName).Pupil_yCI95] = meanStdSemCI(dat.Pupil_trials);
        end
    end
end

%% ===================== FIGURES =====================
cbvColor   = [0.6350 0.0780 0.1840];
neColor    = [0.53    0.3   0.62];
achColor   = [0 0.4470 0.7410];
pupilColor = [0.15 0.15 0.15];

splitColors.hr1 = [0.8500 0.3250 0.0980];
splitColors.hr2 = [0.0000 0.4470 0.7410];
splitColors.hr3 = [0.4660 0.6740 0.1880];
splitColors.hr4 = [0.4940 0.1840 0.5560];

lab = struct();
lab.CBVCombined = 'CBV';
lab.CBVRH       = 'CBV RH';
lab.CBVLH       = 'CBV LH';
lab.NE          = 'NE';
lab.ACh         = 'ACh';
lab.Pupil       = 'Pupil';
if isfield(cfg,'labels')
    if isfield(cfg.labels,'CBVCombined'), lab.CBVCombined = cfg.labels.CBVCombined; end
    if isfield(cfg.labels,'CBVRH'),       lab.CBVRH       = cfg.labels.CBVRH;       end
    if isfield(cfg.labels,'CBVLH'),       lab.CBVLH       = cfg.labels.CBVLH;       end
    if isfield(cfg.labels,'NE'),          lab.NE          = cfg.labels.NE;          end
    if isfield(cfg.labels,'ACh'),         lab.ACh         = cfg.labels.ACh;         end
    if isfield(cfg.labels,'Pupil'),       lab.Pupil       = cfg.labels.Pupil;       end
end

figMain = []; figCBV_Pupil = []; figGFP_Pupil = [];
figSplitCBV = []; figSplitGFP = []; figSplitPupil = [];

if doMain
    figMain = figure('Name','Sleep Transition (CBV vs GFP) - All','Color','w');
    tiledlayout(figMain,2,2,'Padding','compact','TileSpacing','compact');
end
if doCBV_Pupil
    figCBV_Pupil = figure('Name','Sleep Transition (CBV vs Pupil) - All','Color','w');
    tiledlayout(figCBV_Pupil,2,2,'Padding','compact','TileSpacing','compact');
end
if doGFP_Pupil
    figGFP_Pupil = figure('Name','Sleep Transition (GFP vs Pupil) - All','Color','w');
    tiledlayout(figGFP_Pupil,2,2,'Padding','compact','TileSpacing','compact');
end

if doSplitCBV
    figSplitCBV = figure('Name','Sleep Transition (CBV only) - hr1-hr4 comparison','Color','w');
    tiledlayout(figSplitCBV,2,2,'Padding','compact','TileSpacing','compact');
end
if doSplitGFP
    figSplitGFP = figure('Name','Sleep Transition (GFP only) - hr1-hr4 comparison','Color','w');
    tiledlayout(figSplitGFP,2,2,'Padding','compact','TileSpacing','compact');
end
if doSplitPupil
    figSplitPupil = figure('Name','Sleep Transition (Pupil only) - hr1-hr4 comparison','Color','w');
    tiledlayout(figSplitPupil,2,2,'Padding','compact','TileSpacing','compact');
end

plotOneTile('AWAKEtoNREM', 1, 'Awake to NREM', {[0 0 0],[0.3216 0.7373 0.9216]}, 0);
plotOneTile('NREMtoAWAKE', 2, 'NREM to Awake', {[0.3216 0.7373 0.9216],[0 0 0]}, 1);
plotOneTile('NREMtoREM',   3, 'NREM to REM',   {[0.3216 0.7373 0.9216],[0.9176 0.1412 0.1529]}, 2);
plotOneTile('REMtoAWAKE',  4, 'REM to Awake',  {[0.9176 0.1412 0.1529],[0 0 0]}, 3);

%% ===================== SAVE =====================
if strcmpi(saveFigs,'y')
    dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    if ~exist(dirpath,'dir'); mkdir(dirpath); end

    if ~isempty(figMain) && isgraphics(figMain)
        saveOne(figMain, [dirpath ManipulationType '_Transition_CBVvsGFP_ALL_' legendMode]);
    end
    if ~isempty(figCBV_Pupil) && isgraphics(figCBV_Pupil)
        saveOne(figCBV_Pupil, [dirpath ManipulationType '_Transition_CBVvsPupil_ALL_' legendMode]);
    end
    if ~isempty(figGFP_Pupil) && isgraphics(figGFP_Pupil)
        saveOne(figGFP_Pupil, [dirpath ManipulationType '_Transition_GFPvsPupil_ALL_' legendMode]);
    end
    if ~isempty(figSplitCBV) && isgraphics(figSplitCBV)
        saveOne(figSplitCBV, [dirpath ManipulationType '_Transition_CBVOnly_hrCompare_' legendMode]);
    end
    if ~isempty(figSplitGFP) && isgraphics(figSplitGFP)
        saveOne(figSplitGFP, [dirpath ManipulationType '_Transition_GFPOnly_hrCompare_' legendMode]);
    end
    if ~isempty(figSplitPupil) && isgraphics(figSplitPupil)
        saveOne(figSplitPupil, [dirpath ManipulationType '_Transition_PupilOnly_hrCompare_' legendMode]);
    end
end

if ~isempty(figMain) && isgraphics(figMain), close(figMain); end
if ~isempty(figCBV_Pupil) && isgraphics(figCBV_Pupil), close(figCBV_Pupil); end
if ~isempty(figGFP_Pupil) && isgraphics(figGFP_Pupil), close(figGFP_Pupil); end
if ~isempty(figSplitCBV) && isgraphics(figSplitCBV), close(figSplitCBV); end
if ~isempty(figSplitGFP) && isgraphics(figSplitGFP), close(figSplitGFP); end
if ~isempty(figSplitPupil) && isgraphics(figSplitPupil), close(figSplitPupil); end

%% ====================== NESTED FUNCTIONS ======================
    function plotOneTile(trKey, tileIdx, titleStr, transColors, posFlag)
        datAll = data.(trKey).All;

        if doMain
            figure(figMain);
            ax = nexttile(tileIdx);
            if hasAnyTrials(datAll)
                plotTransition_Main(ax, T1, datAll, titleStr, cbvColor, neColor, achColor, ...
                    transColors, posFlag, HEADROOM, legendMode, cfg, trKey, plotCBV_main, plotGFP_main, cbvMode, gfpMode, lab);
            else
                axis(ax,'off');
            end
        end

        if doCBV_Pupil
            figure(figCBV_Pupil);
            ax = nexttile(tileIdx);
            if hasAnyTrials(datAll)
                plotTransition_CBVvsPupil(ax, T1, datAll, titleStr, cbvColor, pupilColor, transColors, ...
                    HEADROOM, cfg, trKey, cbvMode, lab, posFlag);
            else
                axis(ax,'off');
            end
        end

        if doGFP_Pupil
            figure(figGFP_Pupil);
            ax = nexttile(tileIdx);
            if hasAnyTrials(datAll)
                plotTransition_GFPvsPupil(ax, T1, datAll, titleStr, neColor, achColor, pupilColor, transColors, ...
                    HEADROOM, legendMode, cfg, trKey, gfpMode, lab, posFlag);
            else
                axis(ax,'off');
            end
        end

        if doSplitCBV
            figure(figSplitCBV);
            ax = nexttile(tileIdx);
            plotTransition_SingleSignalCompare(ax, T1, data.(trKey), comparisonGroups, titleStr, transColors, ...
                posFlag, HEADROOM, cfg, trKey, 'cbv', cbvMode, gfpMode, lab, splitColors, showSplitCI, legendMode);
        end

        if doSplitGFP
            figure(figSplitGFP);
            ax = nexttile(tileIdx);
            plotTransition_SingleSignalCompare(ax, T1, data.(trKey), comparisonGroups, titleStr, transColors, ...
                posFlag, HEADROOM, cfg, trKey, 'gfp', cbvMode, gfpMode, lab, splitColors, showSplitCI, legendMode);
        end

        if doSplitPupil
            figure(figSplitPupil);
            ax = nexttile(tileIdx);
            plotTransition_SingleSignalCompare(ax, T1, data.(trKey), comparisonGroups, titleStr, transColors, ...
                posFlag, HEADROOM, cfg, trKey, 'pupil', cbvMode, gfpMode, lab, splitColors, showSplitCI, legendMode);
        end
    end

    function saveOne(figH, baseName)
        savefig(figH, [baseName '.fig']);
        set(figH,'Renderer','painters','PaperPositionMode','auto');
        print(figH, [baseName '.pdf'], '-dpdf','-fillpage');
        set(figH,'Renderer','opengl');
        print(figH, [baseName '.png'], '-dpng','-r300');
    end
end

%% ====================== CORE PLOTTING SUBFUNCTIONS ======================

function plotTransition_Main(ax, T1, dat, condName, cbvColor, neColor, achColor, transColors, posFlag, HEADROOM, legendMode, ...
    cfg, transitionKey, plotCBV, plotGFP, cbvMode, gfpMode, lab)

axes(ax); cla(ax); hold on
Tmax = max(abs(T1(:)));

hasCBV_combined = isfield(dat,'CBV_Mean') && ~isempty(dat.CBV_Mean) && isfield(dat,'CBV_yCI95') && ~isempty(dat.CBV_yCI95);
hasCBV_RH       = isfield(dat,'CBV_NE_Mean') && ~isempty(dat.CBV_NE_Mean) && isfield(dat,'CBV_NE_yCI95') && ~isempty(dat.CBV_NE_yCI95);
hasCBV_LH       = isfield(dat,'CBV_ACh_Mean')&& ~isempty(dat.CBV_ACh_Mean)&& isfield(dat,'CBV_ACh_yCI95')&& ~isempty(dat.CBV_ACh_yCI95);

hasNEGFP = isfield(dat,'NEGFP_Mean') && ~isempty(dat.NEGFP_Mean) && isfield(dat,'NEGFP_yCI95') && ~isempty(dat.NEGFP_yCI95);
hasACh   = isfield(dat,'AChGFP_Mean')&& ~isempty(dat.AChGFP_Mean)&& isfield(dat,'AChGFP_yCI95')&& ~isempty(dat.AChGFP_yCI95);

drawNE  = (gfpMode=="ne"  || gfpMode=="both");
drawACh = (gfpMode=="ach" || gfpMode=="both");

lm = strtrim(legendMode);
if strcmpi(lm,'CaMKIIa')
    rightName1 = 'CaMKIIa RH';
    rightName2 = 'CaMKIIa LH';
else
    rightName1 = lab.NE;
    rightName2 = lab.ACh;
end

if ~( (plotCBV && (hasCBV_combined || hasCBV_RH || hasCBV_LH)) || (plotGFP && ((drawNE && hasNEGFP) || (drawACh && hasACh))) )
    axis off; title([condName ' (no data)']); return
end

yyaxis left
cbvHandles = gobjects(0); cbvNames = {};
cbvLo = []; cbvHi = [];

switch cbvMode
    case "both"
        if plotCBV && hasCBV_RH
            pRH = plot(T1, dat.CBV_NE_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
            ci  = dat.CBV_NE_Mean + dat.CBV_NE_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles(end+1)=pRH; cbvNames{end+1}=lab.CBVRH;
            [lo,hi]=boundsFromCI(dat.CBV_NE_Mean, dat.CBV_NE_yCI95); cbvLo(end+1)=lo; cbvHi(end+1)=hi;
        end
        if plotCBV && hasCBV_LH
            cbvColorLH = min(cbvColor + 0.25, 1);
            pLH = plot(T1, dat.CBV_ACh_Mean, '-', 'color', cbvColorLH, 'LineWidth', 2);
            ci  = dat.CBV_ACh_Mean + dat.CBV_ACh_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColorLH, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles(end+1)=pLH; cbvNames{end+1}=lab.CBVLH;
            [lo,hi]=boundsFromCI(dat.CBV_ACh_Mean, dat.CBV_ACh_yCI95); cbvLo(end+1)=lo; cbvHi(end+1)=hi;
        end

    case "ne"
        if plotCBV && hasCBV_RH
            p = plot(T1, dat.CBV_NE_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
            ci = dat.CBV_NE_Mean + dat.CBV_NE_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles = p; cbvNames = {lab.CBVRH};
            [lo,hi]=boundsFromCI(dat.CBV_NE_Mean, dat.CBV_NE_yCI95); cbvLo=lo; cbvHi=hi;
        end

    case "ach"
        if plotCBV && hasCBV_LH
            cbvColorLH = min(cbvColor + 0.25, 1);
            p = plot(T1, dat.CBV_ACh_Mean, '-', 'color', cbvColorLH, 'LineWidth', 2);
            ci = dat.CBV_ACh_Mean + dat.CBV_ACh_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColorLH, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles = p; cbvNames = {lab.CBVLH};
            [lo,hi]=boundsFromCI(dat.CBV_ACh_Mean, dat.CBV_ACh_yCI95); cbvLo=lo; cbvHi=hi;
        end

    otherwise
        if plotCBV && hasCBV_combined
            p = plot(T1, dat.CBV_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
            ci = dat.CBV_Mean + dat.CBV_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles = p; cbvNames = {lab.CBVCombined};
            [lo,hi]=boundsFromCI(dat.CBV_Mean, dat.CBV_yCI95); cbvLo=lo; cbvHi=hi;
        end
end

ylabel('\DeltaF/F CBV (%)');
axh = gca; axh.YAxis(1).Color = cbvColor;

yyaxis right
gfpHandles = gobjects(0); gfpNames = {};
rLo=[]; rHi=[];

if plotGFP && drawNE && hasNEGFP
    p = plot(T1, dat.NEGFP_Mean, '-', 'color', neColor, 'LineWidth', 2);
    ci = dat.NEGFP_Mean + dat.NEGFP_yCI95;
    patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], neColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
    gfpHandles(end+1)=p; gfpNames{end+1}=rightName1;
    [lo,hi]=boundsFromCI(dat.NEGFP_Mean, dat.NEGFP_yCI95); rLo(end+1)=lo; rHi(end+1)=hi;
end
if plotGFP && drawACh && hasACh
    p = plot(T1, dat.AChGFP_Mean, '-', 'color', achColor, 'LineWidth', 2);
    ci = dat.AChGFP_Mean + dat.AChGFP_yCI95;
    patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], achColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
    gfpHandles(end+1)=p; gfpNames{end+1}=rightName2;
    [lo,hi]=boundsFromCI(dat.AChGFP_Mean, dat.AChGFP_yCI95); rLo(end+1)=lo; rHi(end+1)=hi;
end

axh = gca; axh.YAxis(2).Color = neColor;
yyaxis right; ylabel('\DeltaF/F (%)');

[ylL, ylR] = getYLimsForTransition(cfg, transitionKey, "main");

if isempty(ylL)
    if isempty(cbvLo), ylL = [-1 1];
    else
        [a,b]=symmetricFromBounds(min(cbvLo(:)), max(cbvHi(:)));
        span=b-a; add=HEADROOM*span;
        ylL=[a, b+2*add];
    end
end
if isempty(ylR)
    if isempty(rLo), ylR = [-1 1];
    else
        [a,b]=symmetricFromBounds(min(rLo(:)), max(rHi(:)));
        span=b-a; add=HEADROOM*span;
        ylR=[a, b+2*add];
    end
end

yyaxis left;  ylim(ylL);
yyaxis right; ylim(ylR);

xlim([-Tmax Tmax]); xlabel('Time (s)'); title(condName); axis square

yyaxis left
ylNow = ylim;
baseSpan = ylNow(2)-ylNow(1);
add = HEADROOM*baseSpan;
y_bottom = ylNow(2) - 2*add;
y_top    = ylNow(2) - add;
patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, 'EdgeColor','none','HandleVisibility','off','PickableParts','none');
patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], transColors{2}, 'EdgeColor','none','HandleVisibility','off','PickableParts','none');

legH = []; legN = {};
for k=1:numel(cbvHandles), legH(end+1)=cbvHandles(k); legN{end+1}=cbvNames{k}; end
for k=1:numel(gfpHandles), legH(end+1)=gfpHandles(k); legN{end+1}=gfpNames{k}; end

if ~isempty(legH)
    loc = getLegendLocation(cfg, transitionKey, posFlag);
    L = legend(legH, legN, 'Location', loc);
    legend boxoff; set(L,'AutoUpdate','off');
end
end

function plotTransition_CBVvsPupil(ax, T1, dat, condName, cbvColor, pupilColor, transColors, HEADROOM, cfg, transitionKey, cbvMode, lab, posFlag)

axes(ax); cla(ax); hold on
Tmax = max(abs(T1(:)));

hasCBV_combined = isfield(dat,'CBV_Mean') && ~isempty(dat.CBV_Mean) && isfield(dat,'CBV_yCI95') && ~isempty(dat.CBV_yCI95);
hasCBV_RH       = isfield(dat,'CBV_NE_Mean') && ~isempty(dat.CBV_NE_Mean) && isfield(dat,'CBV_NE_yCI95') && ~isempty(dat.CBV_NE_yCI95);
hasCBV_LH       = isfield(dat,'CBV_ACh_Mean')&& ~isempty(dat.CBV_ACh_Mean)&& isfield(dat,'CBV_ACh_yCI95')&& ~isempty(dat.CBV_ACh_yCI95);
hasPupil        = isfield(dat,'Pupil_Mean')  && ~isempty(dat.Pupil_Mean)  && isfield(dat,'Pupil_yCI95')  && ~isempty(dat.Pupil_yCI95);

if ~(hasPupil && (hasCBV_combined || hasCBV_RH || hasCBV_LH))
    axis off; title([condName ' (no data)']); return
end

yyaxis left
cbvHandles = gobjects(0); cbvNames = {};
cbvLo=[]; cbvHi=[];

switch cbvMode
    case "both"
        if hasCBV_RH
            p = plot(T1, dat.CBV_NE_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
            ci = dat.CBV_NE_Mean + dat.CBV_NE_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles(end+1)=p; cbvNames{end+1}=lab.CBVRH;
            [lo,hi]=boundsFromCI(dat.CBV_NE_Mean, dat.CBV_NE_yCI95); cbvLo(end+1)=lo; cbvHi(end+1)=hi;
        end
        if hasCBV_LH
            cbvColorLH = min(cbvColor + 0.25, 1);
            p = plot(T1, dat.CBV_ACh_Mean, '-', 'color', cbvColorLH, 'LineWidth', 2);
            ci = dat.CBV_ACh_Mean + dat.CBV_ACh_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColorLH, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles(end+1)=p; cbvNames{end+1}=lab.CBVLH;
            [lo,hi]=boundsFromCI(dat.CBV_ACh_Mean, dat.CBV_ACh_yCI95); cbvLo(end+1)=lo; cbvHi(end+1)=hi;
        end

    case "ne"
        if hasCBV_RH
            p = plot(T1, dat.CBV_NE_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
            ci = dat.CBV_NE_Mean + dat.CBV_NE_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles=p; cbvNames={lab.CBVRH};
            [lo,hi]=boundsFromCI(dat.CBV_NE_Mean, dat.CBV_NE_yCI95); cbvLo=lo; cbvHi=hi;
        end

    case "ach"
        if hasCBV_LH
            cbvColorLH = min(cbvColor + 0.25, 1);
            p = plot(T1, dat.CBV_ACh_Mean, '-', 'color', cbvColorLH, 'LineWidth', 2);
            ci = dat.CBV_ACh_Mean + dat.CBV_ACh_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColorLH, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles=p; cbvNames={lab.CBVLH};
            [lo,hi]=boundsFromCI(dat.CBV_ACh_Mean, dat.CBV_ACh_yCI95); cbvLo=lo; cbvHi=hi;
        end

    otherwise
        if hasCBV_combined
            p = plot(T1, dat.CBV_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
            ci = dat.CBV_Mean + dat.CBV_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles=p; cbvNames={lab.CBVCombined};
            [lo,hi]=boundsFromCI(dat.CBV_Mean, dat.CBV_yCI95); cbvLo=lo; cbvHi=hi;
        end
end

ylabel('\DeltaF/F CBV (%)');
axh = gca; axh.YAxis(1).Color = cbvColor;

yyaxis right
pP = plot(T1, dat.Pupil_Mean, '-', 'color', pupilColor, 'LineWidth', 2);
ciP = dat.Pupil_Mean + dat.Pupil_yCI95;
patch([T1 fliplr(T1)], [ciP(1,:) fliplr(ciP(2,:))], pupilColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
[pLo,pHi] = boundsFromCI(dat.Pupil_Mean, dat.Pupil_yCI95);
ylabel(lab.Pupil);
axh = gca; axh.YAxis(2).Color = pupilColor;

[ylL, ylR] = getYLimsForTransition(cfg, transitionKey, "cbv_pupil");

if isempty(ylL)
    [a,b]=symmetricFromBounds(min(cbvLo(:)), max(cbvHi(:)));
    span=b-a; add=HEADROOM*span;
    ylL=[a, b+2*add];
end
if isempty(ylR)
    [a,b]=symmetricFromBounds(pLo, pHi);
    span=b-a; add=HEADROOM*span;
    ylR=[a, b+2*add];
end

yyaxis left;  ylim(ylL);
yyaxis right; ylim(ylR);

xlim([-Tmax Tmax]); xlabel('Time (s)'); title(condName); axis square

yyaxis left
ylNow = ylim;
baseSpan = ylNow(2)-ylNow(1);
add = HEADROOM*baseSpan;
y_bottom = ylNow(2) - 2*add;
y_top    = ylNow(2) - add;
patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, 'EdgeColor','none','HandleVisibility','off');
patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], transColors{2}, 'EdgeColor','none','HandleVisibility','off');

loc = getLegendLocation(cfg, transitionKey, posFlag);
legH=[]; legN={};
for k=1:numel(cbvHandles), legH(end+1)=cbvHandles(k); legN{end+1}=cbvNames{k}; end
legH(end+1)=pP; legN{end+1}=lab.Pupil;
L=legend(legH,legN,'Location',loc); legend boxoff; set(L,'AutoUpdate','off');
end

function plotTransition_GFPvsPupil(ax, T1, dat, condName, neColor, achColor, pupilColor, transColors, HEADROOM, legendMode, cfg, transitionKey, gfpMode, lab, posFlag)

axes(ax); cla(ax); hold on
Tmax = max(abs(T1(:)));

hasNEGFP = isfield(dat,'NEGFP_Mean') && ~isempty(dat.NEGFP_Mean) && isfield(dat,'NEGFP_yCI95') && ~isempty(dat.NEGFP_yCI95);
hasACh   = isfield(dat,'AChGFP_Mean')&& ~isempty(dat.AChGFP_Mean)&& isfield(dat,'AChGFP_yCI95')&& ~isempty(dat.AChGFP_yCI95);
hasPupil = isfield(dat,'Pupil_Mean')  && ~isempty(dat.Pupil_Mean)  && isfield(dat,'Pupil_yCI95')  && ~isempty(dat.Pupil_yCI95);

drawNE  = (gfpMode=="ne"  || gfpMode=="both");
drawACh = (gfpMode=="ach" || gfpMode=="both");

if ~(hasPupil && ((drawNE && hasNEGFP) || (drawACh && hasACh)))
    axis off; title([condName ' (no data)']); return
end

lm = strtrim(legendMode);
if strcmpi(lm,'CaMKIIa')
    leftName1 = 'CaMKIIa RH';
    leftName2 = 'CaMKIIa LH';
else
    leftName1 = lab.NE;
    leftName2 = lab.ACh;
end

yyaxis left
gfpHandles=gobjects(0); gfpNames={};
gLo=[]; gHi=[];

if drawNE && hasNEGFP
    p = plot(T1, dat.NEGFP_Mean, '-', 'color', neColor, 'LineWidth', 2);
    ci = dat.NEGFP_Mean + dat.NEGFP_yCI95;
    patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], neColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
    gfpHandles(end+1)=p; gfpNames{end+1}=leftName1;
    [lo,hi]=boundsFromCI(dat.NEGFP_Mean, dat.NEGFP_yCI95); gLo(end+1)=lo; gHi(end+1)=hi;
end
if drawACh && hasACh
    p = plot(T1, dat.AChGFP_Mean, '-', 'color', achColor, 'LineWidth', 2);
    ci = dat.AChGFP_Mean + dat.AChGFP_yCI95;
    patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], achColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
    gfpHandles(end+1)=p; gfpNames{end+1}=leftName2;
    [lo,hi]=boundsFromCI(dat.AChGFP_Mean, dat.AChGFP_yCI95); gLo(end+1)=lo; gHi(end+1)=hi;
end
ylabel('\DeltaF/F (%)');
axh = gca; axh.YAxis(1).Color = neColor;

yyaxis right
pP = plot(T1, dat.Pupil_Mean, '-', 'color', pupilColor, 'LineWidth', 2);
ciP = dat.Pupil_Mean + dat.Pupil_yCI95;
patch([T1 fliplr(T1)], [ciP(1,:) fliplr(ciP(2,:))], pupilColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
[pLo,pHi] = boundsFromCI(dat.Pupil_Mean, dat.Pupil_yCI95);
ylabel(lab.Pupil);
axh = gca; axh.YAxis(2).Color = pupilColor;

[ylL, ylR] = getYLimsForTransition(cfg, transitionKey, "gfp_pupil");

if isempty(ylL)
    [a,b]=symmetricFromBounds(min(gLo(:)), max(gHi(:)));
    span=b-a; add=HEADROOM*span; ylL=[a, b+2*add];
end
if isempty(ylR)
    [a,b]=symmetricFromBounds(pLo, pHi);
    span=b-a; add=HEADROOM*span; ylR=[a, b+2*add];
end

yyaxis left;  ylim(ylL);
yyaxis right; ylim(ylR);

xlim([-Tmax Tmax]); xlabel('Time (s)'); title(condName); axis square

yyaxis left
ylNow = ylim;
baseSpan = ylNow(2)-ylNow(1);
add = HEADROOM*baseSpan;
y_bottom = ylNow(2)-2*add;
y_top    = ylNow(2)-add;
patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, 'EdgeColor','none','HandleVisibility','off');
patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], transColors{2}, 'EdgeColor','none','HandleVisibility','off');

loc = getLegendLocation(cfg, transitionKey, posFlag);
legH=[]; legN={};
for k=1:numel(gfpHandles), legH(end+1)=gfpHandles(k); legN{end+1}=gfpNames{k}; end
legH(end+1)=pP; legN{end+1}=lab.Pupil;
L=legend(legH,legN,'Location',loc); legend boxoff; set(L,'AutoUpdate','off');
end

function plotTransition_SingleSignalCompare(ax, T1, trStruct, groupList, condName, transColors, posFlag, HEADROOM, cfg, transitionKey, whichSignal, cbvMode, gfpMode, lab, splitColors, showCI, legendMode)

axes(ax); cla(ax); hold on
Tmax = max(abs(T1(:)));

ylLo = [];
ylHi = [];
legH = gobjects(0);
legN = {};

lm = strtrim(legendMode);
if strcmpi(lm,'CaMKIIa')
    gfpNEname  = 'CaMKIIa RH';
    gfpAChname = 'CaMKIIa LH';
else
    gfpNEname  = lab.NE;
    gfpAChname = lab.ACh;
end

for gg = 1:numel(groupList)
    gName = groupList{gg};
    dat = trStruct.(gName);
    c = splitColors.(gName);

    switch lower(whichSignal)
        case 'cbv'
            switch cbvMode
                case 'both'
                    if isfield(dat,'CBV_NE_Mean') && ~isempty(dat.CBV_NE_Mean)
                        p = plot(T1, dat.CBV_NE_Mean, '-', 'Color', c, 'LineWidth', 2);
                        if showCI && isfield(dat,'CBV_NE_yCI95') && ~isempty(dat.CBV_NE_yCI95)
                            ci = dat.CBV_NE_Mean + dat.CBV_NE_yCI95;
                            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], c, 'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
                            [lo,hi]=boundsFromCI(dat.CBV_NE_Mean, dat.CBV_NE_yCI95);
                        else
                            [lo,hi]=simpleBounds(dat.CBV_NE_Mean);
                        end
                        ylLo(end+1)=lo; ylHi(end+1)=hi;
                        legH(end+1)=p; legN{end+1}=sprintf('%s %s', upper(gName), lab.CBVRH);
                    end
                    if isfield(dat,'CBV_ACh_Mean') && ~isempty(dat.CBV_ACh_Mean)
                        c2 = lightenColor(c,0.30);
                        p = plot(T1, dat.CBV_ACh_Mean, '--', 'Color', c2, 'LineWidth', 2);
                        if showCI && isfield(dat,'CBV_ACh_yCI95') && ~isempty(dat.CBV_ACh_yCI95)
                            ci = dat.CBV_ACh_Mean + dat.CBV_ACh_yCI95;
                            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], c2, 'FaceAlpha',0.10,'EdgeColor','none','HandleVisibility','off');
                            [lo,hi]=boundsFromCI(dat.CBV_ACh_Mean, dat.CBV_ACh_yCI95);
                        else
                            [lo,hi]=simpleBounds(dat.CBV_ACh_Mean);
                        end
                        ylLo(end+1)=lo; ylHi(end+1)=hi;
                        legH(end+1)=p; legN{end+1}=sprintf('%s %s', upper(gName), lab.CBVLH);
                    end

                case 'ne'
                    if isfield(dat,'CBV_NE_Mean') && ~isempty(dat.CBV_NE_Mean)
                        p = plot(T1, dat.CBV_NE_Mean, '-', 'Color', c, 'LineWidth', 2);
                        if showCI && isfield(dat,'CBV_NE_yCI95') && ~isempty(dat.CBV_NE_yCI95)
                            ci = dat.CBV_NE_Mean + dat.CBV_NE_yCI95;
                            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], c, 'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
                            [lo,hi]=boundsFromCI(dat.CBV_NE_Mean, dat.CBV_NE_yCI95);
                        else
                            [lo,hi]=simpleBounds(dat.CBV_NE_Mean);
                        end
                        ylLo(end+1)=lo; ylHi(end+1)=hi;
                        legH(end+1)=p; legN{end+1}=upper(gName);
                    end

                case 'ach'
                    if isfield(dat,'CBV_ACh_Mean') && ~isempty(dat.CBV_ACh_Mean)
                        p = plot(T1, dat.CBV_ACh_Mean, '-', 'Color', c, 'LineWidth', 2);
                        if showCI && isfield(dat,'CBV_ACh_yCI95') && ~isempty(dat.CBV_ACh_yCI95)
                            ci = dat.CBV_ACh_Mean + dat.CBV_ACh_yCI95;
                            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], c, 'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
                            [lo,hi]=boundsFromCI(dat.CBV_ACh_Mean, dat.CBV_ACh_yCI95);
                        else
                            [lo,hi]=simpleBounds(dat.CBV_ACh_Mean);
                        end
                        ylLo(end+1)=lo; ylHi(end+1)=hi;
                        legH(end+1)=p; legN{end+1}=upper(gName);
                    end

                otherwise
                    if isfield(dat,'CBV_Mean') && ~isempty(dat.CBV_Mean)
                        p = plot(T1, dat.CBV_Mean, '-', 'Color', c, 'LineWidth', 2);
                        if showCI && isfield(dat,'CBV_yCI95') && ~isempty(dat.CBV_yCI95)
                            ci = dat.CBV_Mean + dat.CBV_yCI95;
                            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], c, 'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
                            [lo,hi]=boundsFromCI(dat.CBV_Mean, dat.CBV_yCI95);
                        else
                            [lo,hi]=simpleBounds(dat.CBV_Mean);
                        end
                        ylLo(end+1)=lo; ylHi(end+1)=hi;
                        legH(end+1)=p; legN{end+1}=upper(gName);
                    end
            end
            ylabel('\DeltaF/F CBV (%)');

        case 'gfp'
            drawNE  = (gfpMode=="ne"  || gfpMode=="both");
            drawACh = (gfpMode=="ach" || gfpMode=="both");

            if drawNE && isfield(dat,'NEGFP_Mean') && ~isempty(dat.NEGFP_Mean)
                p = plot(T1, dat.NEGFP_Mean, '-', 'Color', c, 'LineWidth', 2);
                if showCI && isfield(dat,'NEGFP_yCI95') && ~isempty(dat.NEGFP_yCI95)
                    ci = dat.NEGFP_Mean + dat.NEGFP_yCI95;
                    patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], c, 'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
                    [lo,hi]=boundsFromCI(dat.NEGFP_Mean, dat.NEGFP_yCI95);
                else
                    [lo,hi]=simpleBounds(dat.NEGFP_Mean);
                end
                ylLo(end+1)=lo; ylHi(end+1)=hi;
                legH(end+1)=p; legN{end+1}=sprintf('%s %s', upper(gName), gfpNEname);
            end

            if drawACh && isfield(dat,'AChGFP_Mean') && ~isempty(dat.AChGFP_Mean)
                c2 = lightenColor(c,0.30);
                p = plot(T1, dat.AChGFP_Mean, '--', 'Color', c2, 'LineWidth', 2);
                if showCI && isfield(dat,'AChGFP_yCI95') && ~isempty(dat.AChGFP_yCI95)
                    ci = dat.AChGFP_Mean + dat.AChGFP_yCI95;
                    patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], c2, 'FaceAlpha',0.10,'EdgeColor','none','HandleVisibility','off');
                    [lo,hi]=boundsFromCI(dat.AChGFP_Mean, dat.AChGFP_yCI95);
                else
                    [lo,hi]=simpleBounds(dat.AChGFP_Mean);
                end
                ylLo(end+1)=lo; ylHi(end+1)=hi;
                legH(end+1)=p; legN{end+1}=sprintf('%s %s', upper(gName), gfpAChname);
            end
            ylabel('\DeltaF/F (%)');

        case 'pupil'
            if isfield(dat,'Pupil_Mean') && ~isempty(dat.Pupil_Mean)
                p = plot(T1, dat.Pupil_Mean, '-', 'Color', c, 'LineWidth', 2);
                if showCI && isfield(dat,'Pupil_yCI95') && ~isempty(dat.Pupil_yCI95)
                    ci = dat.Pupil_Mean + dat.Pupil_yCI95;
                    patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], c, 'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
                    [lo,hi]=boundsFromCI(dat.Pupil_Mean, dat.Pupil_yCI95);
                else
                    [lo,hi]=simpleBounds(dat.Pupil_Mean);
                end
                ylLo(end+1)=lo; ylHi(end+1)=hi;
                legH(end+1)=p; legN{end+1}=upper(gName);
            end
            ylabel(lab.Pupil);
    end
end

if isempty(legH)
    axis off
    title([condName ' (no data)']);
    return
end

[a,b] = symmetricFromBounds(min(ylLo(:)), max(ylHi(:)));
span = b-a; add = HEADROOM*span;
ylim([a, b+2*add]);

xlim([-Tmax Tmax]);
xlabel('Time (s)');
title([condName ' (' upper(whichSignal) ' hr1-hr4)']);
axis square

ylNow = ylim;
baseSpan = ylNow(2)-ylNow(1);
add = HEADROOM*baseSpan;
y_bottom = ylNow(2) - 2*add;
y_top    = ylNow(2) - add;
patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, 'EdgeColor','none','HandleVisibility','off');
patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], transColors{2}, 'EdgeColor','none','HandleVisibility','off');

loc = getLegendLocation(cfg, transitionKey, posFlag);
L = legend(legH, legN, 'Location', loc);
legend boxoff; set(L,'AutoUpdate','off');
end

%% ====================== HELPERS ======================

function S = initDataBucket()
S = struct();
S.ACh_trials     = [];
S.NE_trials      = [];
S.CBV_trials     = [];
S.CBV_NE_trials  = [];
S.CBV_ACh_trials = [];
S.Pupil_trials   = [];
end

function cfg = applyDefaults(cfg, def)
f = fieldnames(def);
for i = 1:numel(f)
    if ~isfield(cfg,f{i}) || isempty(cfg.(f{i}))
        cfg.(f{i}) = def.(f{i});
    end
end
end

function X = getIfField(S, fname)
if isfield(S, fname) && ~isempty(S.(fname))
    X = S.(fname);
    if isvector(X), X = X(:)'; end
else
    X = [];
end
end

function L = firstNonEmptyLen(list)
L = [];
for k = 1:numel(list)
    x = list{k};
    if ~isempty(x)
        L = size(x,2);
        return
    end
end
end

function tf = hasAnyTrials(dat)
tf = false;
names = {'CBV_trials','CBV_NE_trials','CBV_ACh_trials','NE_trials','ACh_trials','Pupil_trials'};
for i = 1:numel(names)
    if isfield(dat,names{i}) && ~isempty(dat.(names{i})) && size(dat.(names{i}),1) > 0
        tf = true; return
    end
end
end

function [m, s, sem, yCI95] = meanStdSemCI(X)
if isempty(X)
    m = []; s = []; sem = []; yCI95 = [];
    return
end
if isvector(X), X = X(:)'; end

Neff = sum(~isnan(X), 1);
m    = mean(X, 1, 'omitnan');
s    = std(X, 0, 1, 'omitnan');

den  = sqrt(max(Neff, 1));
sem  = s ./ den;

tcrit = tinv(0.975, max(Neff - 1, 1));
tcrit(Neff < 2) = NaN;

yCI95 = [ -tcrit .* sem;  tcrit .* sem ];
end

function [ymin,ymax] = boundsFromCI(meanVec, ciMat)
lo = meanVec + ciMat(1,:);
hi = meanVec + ciMat(2,:);
ymin = min(lo(~isnan(lo)));
ymax = max(hi(~isnan(hi)));
if isempty(ymin), ymin = min(meanVec(~isnan(meanVec))); end
if isempty(ymax), ymax = max(meanVec(~isnan(meanVec))); end
end

function [loSym, hiSym] = symmetricFromBounds(lo, hi)
if isempty(lo) || isempty(hi) || ~isfinite(lo) || ~isfinite(hi)
    loSym = -1; hiSym = 1; return
end
span = max(abs(lo), abs(hi));
if span == 0, span = 1; end
loSym = -span;
hiSym =  span;
end

function [lo,hi] = simpleBounds(y)
yy = y(isfinite(y));
if isempty(yy)
    lo = -1; hi = 1;
else
    lo = min(yy);
    hi = max(yy);
    if lo == hi
        lo = lo - 1;
        hi = hi + 1;
    end
end
end

function loc = getLegendLocation(cfg, transitionKey, posFlag)
loc = '';
try
    if isfield(cfg,'legend') && isfield(cfg.legend,'location') && isfield(cfg.legend.location, transitionKey)
        loc = cfg.legend.location.(transitionKey);
        if isstring(loc), loc = char(loc); end
    end
catch
    loc = '';
end
if isempty(loc)
    switch posFlag
        case 0, loc = 'southwest';
        case 1, loc = 'southeast';
        case 2, loc = 'southwest';
        case 3, loc = 'southeast';
        otherwise, loc = 'best';
    end
end
end

function [ylLeft, ylRight] = getYLimsForTransition(cfg, transitionKey, whichPlot)
ylLeft = [];
ylRight = [];

S = [];
try
    switch lower(string(whichPlot))
        case "cbv_pupil"
            if isfield(cfg,'ylims_CBV_Pupil') && isfield(cfg.ylims_CBV_Pupil, transitionKey)
                S = cfg.ylims_CBV_Pupil.(transitionKey);
            end
        case "gfp_pupil"
            if isfield(cfg,'ylims_GFP_Pupil') && isfield(cfg.ylims_GFP_Pupil, transitionKey)
                S = cfg.ylims_GFP_Pupil.(transitionKey);
            end
        otherwise
    end
catch
    S = [];
end

if isempty(S)
    if isfield(cfg,'ylims') && isfield(cfg.ylims, transitionKey)
        S = cfg.ylims.(transitionKey);
    end
end

if isstruct(S)
    if isfield(S,'left') && isnumeric(S.left) && numel(S.left)==2 && all(isfinite(S.left))
        ylLeft = S.left(:).';
    end
    if isfield(S,'right') && isnumeric(S.right) && numel(S.right)==2 && all(isfinite(S.right))
        ylRight = S.right(:).';
    end
end
end

function Xf = maybeMedFilt_eventsBySamples(X, useMedFilt, winN)
if isempty(X) || ~useMedFilt
    Xf = X;
    return
end

X = double(X);
winN = max(1, round(winN));
if mod(winN,2)==0, winN = winN + 1; end

Xf = X;
for r = 1:size(X,1)
    xr = X(r,:);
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
if ~any(good), return; end

d = diff([false good false]);
starts = find(d==1);
ends   = find(d==-1)-1;

for k = 1:numel(starts)
    idx = starts(k):ends(k);
    if numel(idx) < winN, continue; end
    seg = x(idx);
    try
        y(idx) = medfilt1(seg, winN, 'omitnan', 'truncate');
    catch
        y(idx) = medfilt1(seg, winN);
    end
end
end

function G = normalizeGroupStruct(G)
f = fieldnames(G);
for i = 1:numel(f)
    v = G.(f{i});
    if isempty(v)
        G.(f{i}) = {};
    elseif isstring(v)
        G.(f{i}) = cellstr(v(:)).';
    elseif ischar(v)
        G.(f{i}) = {v};
    elseif iscell(v)
        tmp = v(:);
        for k = 1:numel(tmp)
            if isstring(tmp{k}), tmp{k} = char(tmp{k}); end
        end
        G.(f{i}) = tmp(:).';
    else
        error('cfg.groups.%s must be empty, cellstr, char, or string.', f{i});
    end
end
end

function tf = isInGroup(animalID, groupList, fallbackAll)
if isempty(groupList)
    tf = any(strcmp(animalID, fallbackAll));
else
    tf = any(strcmp(animalID, groupList));
end
end

function c2 = lightenColor(c, frac)
frac = max(0,min(1,frac));
c2 = c + (1-c)*frac;
end