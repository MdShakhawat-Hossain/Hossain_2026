function [AnalysisResults] = OriginalTransitions_CaMKIIa(rootFolder,saveFigs,delim,AnalysisResults,FPanimalIDs,legendMode,varargin)
%________________________________________________________________________________________________________________________
% Fig4_FP_Transition
% Transition figure using RAW trial data (no NaN padding).
% Uses field names (from AnalyzeTransitionalAverages_FP_GRABNE_baseline):
%   AChGFPRaw, NEGFPRaw, AChCBVRaw, NECBVRaw, PupilRaw
%
% NEW STATS ADDED:
%   Animal-level paired t-tests comparing pre vs post transition windows
%   Pre window  = -20 to -10 s
%   Post window = +10 to +20 s
%   Signals tested:
%       - NE
%       - ACh
%       - Combined CBV
%   Multiple-comparison correction:
%       - Benjamini-Hochberg FDR across all transition x signal tests
%
%   Outputs are saved separately (NOT to AnalysisResults):
%       - *_Transition_PrePost_Stats.mat
%       - *_Transition_PrePost_Stats.csv
%       - *_Transition_PrePost_BarScatter.fig/.pdf/.png
%
% Existing main plots are unchanged.
%________________________________________________________________________________________________________________________

if nargin < 7 || isempty(legendMode), legendMode = 'NEACh'; end

%% ===================== USER-DEFINED / OPTIONAL CFG =====================
cfgDefault = struct();
cfgDefault.savePopMeanCI = false;
cfgDefault.makeFigures = true;

cfgDefault.useMedianFilterCBV   = false;
cfgDefault.useMedianFilterGFP   = false;
cfgDefault.useMedianFilterPupil = false;
cfgDefault.medFiltWin           = 15; % legacy setting; median filtering disabled
cfgDefault.plotLowPassHz        = 1;
cfgDefault.plotFs               = 30;
cfgDefault.fileTag              = '';

cfgDefault.plotOnlyCBV = false;
cfgDefault.plotOnlyGFP = false;

cfgDefault.plotMain       = true;
cfgDefault.plotCBVvsPupil = true;
cfgDefault.plotGFPvsPupil = true;

cfgDefault.cbvMode = 'combined';   % 'combined' | 'both' | 'ne' | 'ach'
cfgDefault.gfpMode = '';           % '' => legacy plotACh logic
cfgDefault.plotACh = true;         % legacy

cfgDefault.groups = struct();
cfgDefault.groups.NE_GFP   = {};
cfgDefault.groups.ACh_GFP  = {};
cfgDefault.groups.NE_CBV   = {};
cfgDefault.groups.ACh_CBV  = {};
cfgDefault.groups.CBV_Comb = {};
cfgDefault.groups.Pupil    = {};

% Optional valid-hemisphere combination:
% Both = mean(LH,RH), LH = LH only, RH = RH only.
cfgDefault.combineValidHemispheres = false;
cfgDefault.hemisphereSelection = struct();

% stats config
cfgDefault.runPrePostStats        = true;
cfgDefault.prePostPreWindowSec    = [-20 -10];
cfgDefault.prePostPostWindowSec   = [10 20];
cfgDefault.prePostAlpha           = 0.05;
cfgDefault.prePostRequireComplete = true;   % require both pre/post finite for a mouse
cfgDefault.prePostUseFilteredData = false;  % animal-level stats use unfiltered source trials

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

doMain      = isfield(cfg,'plotMain')       * logical(cfg.plotMain);
doCBV_Pupil = isfield(cfg,'plotCBVvsPupil') * logical(cfg.plotCBVvsPupil);
doGFP_Pupil = isfield(cfg,'plotGFPvsPupil') * logical(cfg.plotGFPvsPupil);
if ~isfield(cfg,'plotMain'),       doMain      = true;  end
if ~isfield(cfg,'plotCBVvsPupil'), doCBV_Pupil = false; end
if ~isfield(cfg,'plotGFPvsPupil'), doGFP_Pupil = false; end

%% Tunables
HEADROOM = 0.03;

%% -------------------- style --------------------
fontName      = 'Arial';
fontSizeAx    = 14;
fontSizeLab   = 18;
fontSizeTitle = 18;
fontSizeLeg   = 15;
legendToken   = [10 8];
lwMain        = 2;

%% set-up and process data
FigInital = strfind(rootFolder,'\');
if ~isempty(FigInital)
    ManipulationType = rootFolder(FigInital(end)+1:end);
else
    ManipulationType = 'Results';
end

allTransitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

Fs = 30; winSec = 60; %#ok<NASGU>
T1 = -winSec/2 + (1/Fs) : (1/Fs) : winSec/2;

data = struct();
tLen = struct();

%% -------- Gather RAW trials across mice; SKIP missing (no NaN padding) --------
for aa = 1:length(FPanimalIDs)
    animalID = FPanimalIDs{aa};

    if ~isfield(AnalysisResults,animalID) || ~isfield(AnalysisResults.(animalID),'Transitions')
        continue
    end

    for tt = 1:numel(allTransitions)
        transition = allTransitions{tt};
        if ~isfield(AnalysisResults.(animalID).Transitions, transition)
            continue
        end

        T = AnalysisResults.(animalID).Transitions.(transition);

        if ~isfield(data,transition)
            data.(transition).ACh_trials      = [];
            data.(transition).NE_trials       = [];
            data.(transition).CBV_trials      = [];
            data.(transition).CBV_NE_trials   = [];
            data.(transition).CBV_ACh_trials  = [];
            data.(transition).Pupil_trials    = [];
            tLen.(transition) = [];
        end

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

        if logical(cfg.combineValidHemispheres)
            [useLeft,useRight] = getSelectedSides_CaMKIIa(animalID,cfg);
            if ~useLeft,  AChRaw=[]; cbvACh=[]; end
            if ~useRight, NERaw=[];  cbvNE=[];  end

            CaMKIIaAnimal = combineSideTrialMeans_CaMKIIa(AChRaw,NERaw);
            CBVAnimal     = combineSideTrialMeans_CaMKIIa(cbvACh,cbvNE);
            PupilAnimal   = trialMeanRow_CaMKIIa(PupilRaw);

            if isempty(CaMKIIaAnimal) && isempty(CBVAnimal) && isempty(PupilAnimal)
                continue
            end
            thisLen = firstNonEmptyLen({CaMKIIaAnimal,CBVAnimal,PupilAnimal});
            if isempty(thisLen), continue; end
            if isempty(tLen.(transition)), tLen.(transition)=thisLen; end
            if thisLen ~= tLen.(transition), continue; end

            if ~isempty(CaMKIIaAnimal), data.(transition).NE_trials = [data.(transition).NE_trials; CaMKIIaAnimal]; end
            if ~isempty(CBVAnimal),     data.(transition).CBV_trials = [data.(transition).CBV_trials; CBVAnimal]; end
            if ~isempty(PupilAnimal),   data.(transition).Pupil_trials = [data.(transition).Pupil_trials; PupilAnimal]; end
        else
            if isempty(AChRaw) && isempty(NERaw) && isempty(cbvNE) && isempty(cbvACh) && isempty(PupilRaw)
                continue
            end

            thisLen = firstNonEmptyLen({AChRaw, NERaw, cbvNE, cbvACh, PupilRaw});
            if isempty(thisLen), continue; end

            if isempty(tLen.(transition))
                tLen.(transition) = thisLen;
            end
            if thisLen ~= tLen.(transition)
                continue
            end

            if ~isempty(cbvNE),  data.(transition).CBV_NE_trials  = [data.(transition).CBV_NE_trials;  cbvNE];  end
            if ~isempty(cbvACh), data.(transition).CBV_ACh_trials = [data.(transition).CBV_ACh_trials; cbvACh]; end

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

            if ~isempty(AChRaw),     data.(transition).ACh_trials   = [data.(transition).ACh_trials; AChRaw]; end
            if ~isempty(NERaw),      data.(transition).NE_trials    = [data.(transition).NE_trials;  NERaw];  end
            if ~isempty(CBVpooled),  data.(transition).CBV_trials   = [data.(transition).CBV_trials; CBVpooled]; end
            if ~isempty(PupilRaw),   data.(transition).Pupil_trials = [data.(transition).Pupil_trials; PupilRaw]; end
        end
    end
end

presentTransitions = allTransitions(cellfun(@(tr) isfield(data,tr) && hasAnyTrials(data.(tr)), allTransitions));

%% -------- Preserve ORIGINAL raw trial matrices before any filtering --------
for cc = 1:numel(presentTransitions)
    tr = presentTransitions{cc};

    data.(tr).CBV_trials_raw_orig     = data.(tr).CBV_trials;
    data.(tr).CBV_NE_trials_raw_orig  = data.(tr).CBV_NE_trials;
    data.(tr).CBV_ACh_trials_raw_orig = data.(tr).CBV_ACh_trials;
    data.(tr).NE_trials_raw_orig      = data.(tr).NE_trials;
    data.(tr).ACh_trials_raw_orig     = data.(tr).ACh_trials;
    data.(tr).Pupil_trials_raw_orig   = data.(tr).Pupil_trials;
end

%% -------- Simple plotting low-pass filter (< 1 Hz) --------
% No median filtering is applied. The only display filter is a zero-phase
% low-pass at cfg.plotLowPassHz (default 1 Hz), applied to each animal/trial
% row before population mean/CI traces are generated.
for cc = 1:numel(presentTransitions)
    tr = presentTransitions{cc};

    data.(tr).CBV_trials     = lowpassRowsFinite_CaMKIIa(data.(tr).CBV_trials,     cfg.plotLowPassHz, cfg.plotFs);
    data.(tr).CBV_NE_trials  = lowpassRowsFinite_CaMKIIa(data.(tr).CBV_NE_trials,  cfg.plotLowPassHz, cfg.plotFs);
    data.(tr).CBV_ACh_trials = lowpassRowsFinite_CaMKIIa(data.(tr).CBV_ACh_trials, cfg.plotLowPassHz, cfg.plotFs);
    data.(tr).NE_trials      = lowpassRowsFinite_CaMKIIa(data.(tr).NE_trials,      cfg.plotLowPassHz, cfg.plotFs);
    data.(tr).ACh_trials     = lowpassRowsFinite_CaMKIIa(data.(tr).ACh_trials,     cfg.plotLowPassHz, cfg.plotFs);
    data.(tr).Pupil_trials   = lowpassRowsFinite_CaMKIIa(data.(tr).Pupil_trials,   cfg.plotLowPassHz, cfg.plotFs);
end

%% -------- Compute population stats (existing pooled-trial means for plotting) --------
for cc = 1:numel(presentTransitions)
    tr = presentTransitions{cc};

    if ~isempty(data.(tr).CBV_trials)
        [data.(tr).CBV_Mean, data.(tr).CBV_STD, data.(tr).CBV_SEM, data.(tr).CBV_yCI95] = meanStdSemCI(data.(tr).CBV_trials);
    end
    if ~isempty(data.(tr).CBV_NE_trials)
        [data.(tr).CBV_NE_Mean, data.(tr).CBV_NE_STD, data.(tr).CBV_NE_SEM, data.(tr).CBV_NE_yCI95] = meanStdSemCI(data.(tr).CBV_NE_trials);
    end
    if ~isempty(data.(tr).CBV_ACh_trials)
        [data.(tr).CBV_ACh_Mean, data.(tr).CBV_ACh_STD, data.(tr).CBV_ACh_SEM, data.(tr).CBV_ACh_yCI95] = meanStdSemCI(data.(tr).CBV_ACh_trials);
    end

    if ~isempty(data.(tr).NE_trials)
        [data.(tr).NEGFP_Mean, data.(tr).NEGFP_STD, data.(tr).NEGFP_SEM, data.(tr).NEGFP_yCI95] = meanStdSemCI(data.(tr).NE_trials);
    end
    if ~isempty(data.(tr).ACh_trials)
        [data.(tr).AChGFP_Mean, data.(tr).AChGFP_STD, data.(tr).AChGFP_SEM, data.(tr).AChGFP_yCI95] = meanStdSemCI(data.(tr).ACh_trials);
    end

    if ~isempty(data.(tr).Pupil_trials)
        [data.(tr).Pupil_Mean, data.(tr).Pupil_STD, data.(tr).Pupil_SEM, data.(tr).Pupil_yCI95] = meanStdSemCI(data.(tr).Pupil_trials);
    end
end

%% -------- Optional: save population mean + 95% CI + raw trials --------
if isfield(cfg,'savePopMeanCI') && cfg.savePopMeanCI
    PopTransitionStats = struct();
    PopTransitionStats.time = T1;
    PopTransitionStats.transitions = struct();

    PopTransitionStats.settings.useMedianFilterCBV   = cfg.useMedianFilterCBV;
    PopTransitionStats.settings.useMedianFilterGFP   = cfg.useMedianFilterGFP;
    PopTransitionStats.settings.useMedianFilterPupil = cfg.useMedianFilterPupil;
    PopTransitionStats.settings.medFiltWin           = cfg.medFiltWin;
    PopTransitionStats.settings.cbvMode              = char(cbvMode);
    PopTransitionStats.settings.gfpMode              = char(gfpMode);

    for cc = 1:numel(presentTransitions)
        tr = presentTransitions{cc};

        PopTransitionStats.transitions.(tr) = struct();

        if isfield(data.(tr),'CBV_Mean') && ~isempty(data.(tr).CBV_Mean)
            PopTransitionStats.transitions.(tr).CBV.mean    = data.(tr).CBV_Mean;
            PopTransitionStats.transitions.(tr).CBV.ci95    = data.(tr).CBV_yCI95;
            PopTransitionStats.transitions.(tr).CBV.raw     = data.(tr).CBV_trials_raw_orig;
            PopTransitionStats.transitions.(tr).CBV.rawUsed = data.(tr).CBV_trials;
            PopTransitionStats.transitions.(tr).CBV.N       = sum(~isnan(data.(tr).CBV_trials),1);
        end

        if isfield(data.(tr),'CBV_NE_Mean') && ~isempty(data.(tr).CBV_NE_Mean)
            PopTransitionStats.transitions.(tr).CBV_NE.mean    = data.(tr).CBV_NE_Mean;
            PopTransitionStats.transitions.(tr).CBV_NE.ci95    = data.(tr).CBV_NE_yCI95;
            PopTransitionStats.transitions.(tr).CBV_NE.raw     = data.(tr).CBV_NE_trials_raw_orig;
            PopTransitionStats.transitions.(tr).CBV_NE.rawUsed = data.(tr).CBV_NE_trials;
            PopTransitionStats.transitions.(tr).CBV_NE.N       = sum(~isnan(data.(tr).CBV_NE_trials),1);
        end

        if isfield(data.(tr),'CBV_ACh_Mean') && ~isempty(data.(tr).CBV_ACh_Mean)
            PopTransitionStats.transitions.(tr).CBV_ACh.mean    = data.(tr).CBV_ACh_Mean;
            PopTransitionStats.transitions.(tr).CBV_ACh.ci95    = data.(tr).CBV_ACh_yCI95;
            PopTransitionStats.transitions.(tr).CBV_ACh.raw     = data.(tr).CBV_ACh_trials_raw_orig;
            PopTransitionStats.transitions.(tr).CBV_ACh.rawUsed = data.(tr).CBV_ACh_trials;
            PopTransitionStats.transitions.(tr).CBV_ACh.N       = sum(~isnan(data.(tr).CBV_ACh_trials),1);
        end

        if isfield(data.(tr),'NEGFP_Mean') && ~isempty(data.(tr).NEGFP_Mean)
            PopTransitionStats.transitions.(tr).GFP_NE.mean    = data.(tr).NEGFP_Mean;
            PopTransitionStats.transitions.(tr).GFP_NE.ci95    = data.(tr).NEGFP_yCI95;
            PopTransitionStats.transitions.(tr).GFP_NE.raw     = data.(tr).NE_trials_raw_orig;
            PopTransitionStats.transitions.(tr).GFP_NE.rawUsed = data.(tr).NE_trials;
            PopTransitionStats.transitions.(tr).GFP_NE.N       = sum(~isnan(data.(tr).NE_trials),1);
        end

        if isfield(data.(tr),'AChGFP_Mean') && ~isempty(data.(tr).AChGFP_Mean)
            PopTransitionStats.transitions.(tr).GFP_ACh.mean    = data.(tr).AChGFP_Mean;
            PopTransitionStats.transitions.(tr).GFP_ACh.ci95    = data.(tr).AChGFP_yCI95;
            PopTransitionStats.transitions.(tr).GFP_ACh.raw     = data.(tr).ACh_trials_raw_orig;
            PopTransitionStats.transitions.(tr).GFP_ACh.rawUsed = data.(tr).ACh_trials;
            PopTransitionStats.transitions.(tr).GFP_ACh.N       = sum(~isnan(data.(tr).ACh_trials),1);
        end

        if isfield(data.(tr),'Pupil_Mean') && ~isempty(data.(tr).Pupil_Mean)
            PopTransitionStats.transitions.(tr).Pupil.mean    = data.(tr).Pupil_Mean;
            PopTransitionStats.transitions.(tr).Pupil.ci95    = data.(tr).Pupil_yCI95;
            PopTransitionStats.transitions.(tr).Pupil.raw     = data.(tr).Pupil_trials_raw_orig;
            PopTransitionStats.transitions.(tr).Pupil.rawUsed = data.(tr).Pupil_trials;
            PopTransitionStats.transitions.(tr).Pupil.N       = sum(~isnan(data.(tr).Pupil_trials),1);
        end
    end

    saveDir = [rootFolder delim 'Means' delim];
    if ~exist(saveDir,'dir')
        mkdir(saveDir);
    end

    % Always retain physical-side matched model entries, even when display is combined.
    if true
        PopTransitionStats=AddModelMeans_CaMKIIa(PopTransitionStats,AnalysisResults,FPanimalIDs, ...
            intersect(cfg.groups.ACh_GFP,cfg.groups.ACh_CBV),intersect(cfg.groups.NE_GFP,cfg.groups.NE_CBV), ...
            'transitions','All',[cfg.useMedianFilterGFP cfg.useMedianFilterCBV cfg.useMedianFilterPupil],cfg.medFiltWin);
    end
    save([saveDir ManipulationType '_PopulationMeanCI_Transition.mat'], 'PopTransitionStats', '-v7.3');
end

%% ===================== NEW: ANIMAL-LEVEL PRE/POST STATS =====================
if isfield(cfg,'runPrePostStats') && cfg.runPrePostStats
    saveDir = [rootFolder delim 'Means' delim];
    if ~exist(saveDir,'dir')
        mkdir(saveDir);
    end

    % choose which source data stats should use
    useFiltered = logical(cfg.prePostUseFilteredData);

    preWin  = cfg.prePostPreWindowSec;
    postWin = cfg.prePostPostWindowSec;
    alpha0  = cfg.prePostAlpha;

    preIdx  = T1 >= preWin(1)  & T1 < preWin(2);
    postIdx = T1 >= postWin(1) & T1 < postWin(2);

    TransitionPrePostStats = struct();
    TransitionPrePostStats.settings.preWindowSec  = preWin;
    TransitionPrePostStats.settings.postWindowSec = postWin;
    TransitionPrePostStats.settings.alphaRaw      = alpha0;
    TransitionPrePostStats.settings.correction    = 'Benjamini-Hochberg FDR';
    TransitionPrePostStats.settings.useFilteredData = useFiltered;
    TransitionPrePostStats.settings.useMedianFilterCBV = cfg.useMedianFilterCBV;
    TransitionPrePostStats.settings.useMedianFilterGFP = cfg.useMedianFilterGFP;
    TransitionPrePostStats.settings.medFiltWin = cfg.medFiltWin;
    TransitionPrePostStats.time = T1;

    statsRows = {};
    allP = [];
    allKeys = {};

    for tt = 1:numel(allTransitions)
        transition = allTransitions{tt};
        TransitionPrePostStats.transitions.(transition) = struct();

        % choose which GFP stats to compute
        if logical(cfg.combineValidHemispheres)
            statsSignals = {'CaMKIIa','CBV'};
        else
            switch lower(char(gfpMode))
                case 'ne'
                    statsSignals = {'NE','CBV'};
                case 'ach'
                    statsSignals = {'ACh','CBV'};
                otherwise
                    statsSignals = {'NE','ACh','CBV'};
            end
        end

        for sigName = statsSignals
            signal = sigName{1};

            animalList = {};
            preValsAll  = [];
            postValsAll = [];
            diffValsAll = [];

            for aa = 1:length(FPanimalIDs)
                animalID = FPanimalIDs{aa};

                if ~isfield(AnalysisResults,animalID) || ...
                   ~isfield(AnalysisResults.(animalID),'Transitions') || ...
                   ~isfield(AnalysisResults.(animalID).Transitions,transition)
                    continue
                end

                T = AnalysisResults.(animalID).Transitions.(transition);

                switch signal
                    case 'CaMKIIa'
                        [useLeft,useRight] = getSelectedSides_CaMKIIa(animalID,cfg);
                        Xleft = getIfField(T,'AChGFPRaw');
                        Xright = getIfField(T,'NEGFPRaw');
                        if ~useLeft, Xleft=[]; end
                        if ~useRight, Xright=[]; end
                        if useFiltered && cfg.useMedianFilterGFP
                            Xleft  = maybeMedFilt_eventsBySamples(Xleft,  true, cfg.medFiltWin);
                            Xright = maybeMedFilt_eventsBySamples(Xright, true, cfg.medFiltWin);
                        end
                        X = combineSideTrialMeans_CaMKIIa(Xleft,Xright);

                    case 'NE'
                        if ~isInGroup(animalID, cfg.groups.NE_GFP, FPanimalIDs)
                            continue
                        end
                        X = getIfField(T,'NEGFPRaw');
                        if useFiltered && cfg.useMedianFilterGFP
                            X = maybeMedFilt_eventsBySamples(X, true, cfg.medFiltWin);
                        end

                    case 'ACh'
                        if ~isInGroup(animalID, cfg.groups.ACh_GFP, FPanimalIDs)
                            continue
                        end
                        X = getIfField(T,'AChGFPRaw');
                        if useFiltered && cfg.useMedianFilterGFP
                            X = maybeMedFilt_eventsBySamples(X, true, cfg.medFiltWin);
                        end

                    case 'CBV'
                        useNE_CBV  = isInGroup(animalID, cfg.groups.NE_CBV,  FPanimalIDs);
                        useACh_CBV = isInGroup(animalID, cfg.groups.ACh_CBV, FPanimalIDs);
                        if logical(cfg.combineValidHemispheres)
                            [useLeft,useRight] = getSelectedSides_CaMKIIa(animalID,cfg);
                            useACh_CBV = useACh_CBV && useLeft;
                            useNE_CBV  = useNE_CBV  && useRight;
                        end
                        if isempty(cfg.groups.CBV_Comb)
                            useCBV_Comb = (useNE_CBV || useACh_CBV);
                        else
                            useCBV_Comb = isInGroup(animalID, cfg.groups.CBV_Comb, FPanimalIDs);
                        end
                        if ~useCBV_Comb
                            continue
                        end

                        cbvNE  = getIfField(T,'NECBVRaw');
                        cbvACh = getIfField(T,'AChCBVRaw');

                        if ~useNE_CBV,  cbvNE = [];  end
                        if ~useACh_CBV, cbvACh = []; end

                        if useFiltered && cfg.useMedianFilterCBV
                            cbvNE  = maybeMedFilt_eventsBySamples(cbvNE,  true, cfg.medFiltWin);
                            cbvACh = maybeMedFilt_eventsBySamples(cbvACh, true, cfg.medFiltWin);
                        end

                        X = combineCBVForAnimal(cbvNE, cbvACh);
                    otherwise
                        X = [];
                end

                if isempty(X) || size(X,2) ~= numel(T1)
                    continue
                end

                if isCompactSummaryMatrix_CaMKIIa(X)
                    X = X(1,:);
                end

                prePerTrial  = mean(X(:,preIdx),  2, 'omitnan');
                postPerTrial = mean(X(:,postIdx), 2, 'omitnan');

                good = isfinite(prePerTrial) & isfinite(postPerTrial);
                if logical(cfg.prePostRequireComplete)
                    prePerTrial  = prePerTrial(good);
                    postPerTrial = postPerTrial(good);
                end

                if isempty(prePerTrial) || isempty(postPerTrial)
                    continue
                end

                animalPre  = mean(prePerTrial,  'omitnan');
                animalPost = mean(postPerTrial, 'omitnan');

                if ~isfinite(animalPre) || ~isfinite(animalPost)
                    continue
                end

                animalList{end+1,1} = animalID; %#ok<AGROW>
                preValsAll(end+1,1)  = animalPre; %#ok<AGROW>
                postValsAll(end+1,1) = animalPost; %#ok<AGROW>
                diffValsAll(end+1,1) = animalPost - animalPre; %#ok<AGROW>
            end

            S = struct();
            S.animalIDs = animalList;
            S.preValues = preValsAll;
            S.postValues = postValsAll;
            S.diffValues = diffValsAll;
            S.nAnimals = numel(preValsAll);
            S.preWindowSec = preWin;
            S.postWindowSec = postWin;

            if numel(preValsAll) >= 2
                [h,pv,ci,stats] = ttest(postValsAll, preValsAll, 'Alpha', alpha0);
                S.h_raw = h;
                S.p_raw = pv;
                S.ci_raw = ci;
                S.tstat = stats.tstat;
                S.df = stats.df;
                S.sdDiff = std(diffValsAll, 0, 'omitnan');
            else
                S.h_raw = NaN;
                S.p_raw = NaN;
                S.ci_raw = [NaN NaN];
                S.tstat = NaN;
                S.df = NaN;
                S.sdDiff = NaN;
            end

            S.meanPre  = mean(preValsAll,  'omitnan');
            S.meanPost = mean(postValsAll, 'omitnan');
            S.meanDiff = mean(diffValsAll, 'omitnan');
            S.semPre   = std(preValsAll, 0, 'omitnan')  / sqrt(max(sum(isfinite(preValsAll)),1));
            S.semPost  = std(postValsAll,0, 'omitnan')  / sqrt(max(sum(isfinite(postValsAll)),1));
            S.semDiff  = std(diffValsAll,0,'omitnan')   / sqrt(max(sum(isfinite(diffValsAll)),1));

            TransitionPrePostStats.transitions.(transition).(signal) = S;

            allP(end+1,1) = S.p_raw; %#ok<AGROW>
            allKeys{end+1,1} = sprintf('%s__%s',transition,signal); %#ok<AGROW>

            statsRows(end+1,:) = { ...
                transition, ...
                signal, ...
                S.nAnimals, ...
                preWin(1), preWin(2), ...
                postWin(1), postWin(2), ...
                S.meanPre, ...
                S.meanPost, ...
                S.meanDiff, ...
                S.sdDiff, ...
                S.semPre, ...
                S.semPost, ...
                S.semDiff, ...
                S.tstat, ...
                S.df, ...
                S.p_raw, ...
                NaN, ...   % p_fdr placeholder
                false, ... % sig raw
                false};    % sig fdr
        end
    end

    % -------- Benjamini-Hochberg FDR correction --------
    [pFDR, sigFDR] = bhFDR(allP, alpha0);

    for ii = 1:numel(allKeys)
        key = allKeys{ii};
        parts = strsplit(key,'__');
        tr = parts{1};
        sg = parts{2};

        TransitionPrePostStats.transitions.(tr).(sg).p_fdr = pFDR(ii);
        TransitionPrePostStats.transitions.(tr).(sg).sig_raw = isfinite(allP(ii)) && allP(ii) < alpha0;
        TransitionPrePostStats.transitions.(tr).(sg).sig_fdr = sigFDR(ii);
    end

    % write corrected p into table rows
    for ii = 1:size(statsRows,1)
        statsRows{ii,18} = pFDR(ii);
        statsRows{ii,19} = isfinite(statsRows{ii,17}) && statsRows{ii,17} < alpha0;
        statsRows{ii,20} = sigFDR(ii);
    end

    StatsTable = cell2table(statsRows, 'VariableNames', { ...
        'Transition','Signal','N', ...
        'PreWinStart','PreWinEnd', ...
        'PostWinStart','PostWinEnd', ...
        'MeanPre','MeanPost','MeanDiff','SDDiff','SEMPre','SEMPost','SEMDiff', ...
        'Tstat','DF','P_raw','P_FDR','Sig_raw','Sig_FDR'});

    TransitionPrePostStats.table = StatsTable;

    % -------- command window report --------
    fprintf('\n============================================================\n');
    fprintf('Animal-level paired t-tests: pre vs post transition\n');
    fprintf('Pre window : [%g, %g) s\n', preWin(1), preWin(2));
    fprintf('Post window: [%g, %g) s\n', postWin(1), postWin(2));
    fprintf('Correction : Benjamini-Hochberg FDR across %d tests\n', numel(allP));
    fprintf('Alpha      : %.4f\n', alpha0);
    fprintf('============================================================\n');

    for tt = 1:numel(allTransitions)
        tr = allTransitions{tt};

        fprintf('\n%s\n', tr);
        fprintf('------------------------------------------------------------\n');

        % Use the signals that were actually calculated
        if logical(cfg.combineValidHemispheres)
            reportSignals = {'CaMKIIa','CBV'};
        else
            switch lower(char(gfpMode))
                case 'ne'
                    reportSignals = {'NE','CBV'};
                case 'ach'
                    reportSignals = {'ACh','CBV'};
                otherwise
                    reportSignals = {'NE','ACh','CBV'};
            end
        end

        for sigName = reportSignals
            sg = sigName{1};

            % Safety check
            if ~isfield(TransitionPrePostStats.transitions.(tr), sg)
                continue
            end

            S = TransitionPrePostStats.transitions.(tr).(sg);

            fprintf('%-4s | n=%2d | pre=% .5f | post=% .5f | diff=% .5f | t(%g)=% .4f | p=% .4g | pFDR=% .4g\n', ...
                sg, ...
                S.nAnimals, ...
                S.meanPre, ...
                S.meanPost, ...
                S.meanDiff, ...
                S.df, ...
                S.tstat, ...
                S.p_raw, ...
                S.p_fdr);
        end
    end
    fprintf('============================================================\n\n');

    % -------- save files --------
    save([saveDir ManipulationType '_Transition_PrePost_Stats.mat'], ...
        'TransitionPrePostStats','StatsTable','-v7.3');

    try
        writetable(StatsTable, [saveDir ManipulationType '_Transition_PrePost_Stats.csv']);
    catch
        warning('Could not write CSV file for transition pre/post stats.');
    end

    % For the legacy stats plotting helpers, mirror the combined CaMKIIa
    % stats into the NE field so the original figure layout can be reused.
    if logical(cfg.combineValidHemispheres)
        for ttAlias = 1:numel(allTransitions)
            trAlias = allTransitions{ttAlias};
            if isfield(TransitionPrePostStats.transitions.(trAlias),'CaMKIIa')
                TransitionPrePostStats.transitions.(trAlias).NE = ...
                    TransitionPrePostStats.transitions.(trAlias).CaMKIIa;
            end
        end
        gfpMode = "ne";
    end

    % -------- make separate stats figure --------
    if ~cfg.makeFigures, return; end
    figStats = figure('Name','Transition PrePost Stats','Color','w');
    tiledlayout(figStats,2,2,'Padding','compact','TileSpacing','compact');
    set(figStats, 'Color', 'w');

    % -------- compute shared y-limits for stats bar plots --------
    % Pair 1: Awake->NREM and NREM->Awake
    % Pair 2: NREM->REM and REM->Awake
    statsPairYLims = computePrePostPairYLims(TransitionPrePostStats, gfpMode);

    plotTransitionPrePostTile('AWAKEtoNREM', 1, 'Awake to NREM', ...
        TransitionPrePostStats, statsPairYLims.pair1);

    plotTransitionPrePostTile('NREMtoAWAKE', 2, 'NREM to Awake', ...
        TransitionPrePostStats, statsPairYLims.pair1);

    plotTransitionPrePostTile('NREMtoREM',   3, 'NREM to REM', ...
        TransitionPrePostStats, statsPairYLims.pair2);

    plotTransitionPrePostTile('REMtoAWAKE',  4, 'REM to Awake', ...
        TransitionPrePostStats, statsPairYLims.pair2);

    if strcmpi(saveFigs,'y')
        statsBase = [saveDir ManipulationType '_Transition_PrePost_BarScatter'];
        savefig(figStats, [statsBase '.fig']);
        set(figStats,'Renderer','painters','PaperPositionMode','auto');
        print(figStats, [statsBase '.pdf'], '-dpdf','-fillpage');
        set(figStats,'Renderer','opengl');
        print(figStats, [statsBase '.png'], '-dpng','-r300');
    end

    if isgraphics(figStats)
        close(figStats);
    end
end

if ~cfg.makeFigures, return; end
%% -------- Figures --------
cbvColor   = [0.6350 0.0780 0.1840];
neColor    = [0.53 0.30 0.62];%[0.4660 0.6740 0.1880];%
achColor   = [0 0.4470 0.7410];
pupilColor = [0.15 0.15 0.15];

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

if doMain
    figMain = figure('Name','Sleep Transition (CBV vs GFP)','Color','w');
    tiledlayout(figMain,2,2,'Padding','compact','TileSpacing','compact');
end
if doCBV_Pupil
    figCBV_Pupil = figure('Name','Sleep Transition (CBV vs Pupil)','Color','w');
    tiledlayout(figCBV_Pupil,2,2,'Padding','compact','TileSpacing','compact');
end
if doGFP_Pupil
    figGFP_Pupil = figure('Name','Sleep Transition (GFP vs Pupil)','Color','w');
    tiledlayout(figGFP_Pupil,2,2,'Padding','compact','TileSpacing','compact');
end



plotOneTile('AWAKEtoNREM', 1, 'Awake to NREM', {[0 64 64]/255,[0 174 239]/255}, 0);
plotOneTile('NREMtoAWAKE', 2, 'NREM to Awake', {[0 174 239]/255,[0 64 64]/255}, 1);
plotOneTile('NREMtoREM',   3, 'NREM to REM',   {[0 174 239]/255,[254 139 0]/255}, 2);
plotOneTile('REMtoAWAKE',  4, 'REM to Awake',  {[254 139 0]/255,[0 64 64]/255}, 3);

%% save figure(s)
if strcmpi(saveFigs,'y')
    dirpath = [rootFolder delim 'Figures' delim];
    if ~exist(dirpath,'dir'); mkdir(dirpath); end

    fileTag = '';
    if isfield(cfg,'fileTag') && strlength(string(cfg.fileTag)) > 0
        fileTag = ['_' matlab.lang.makeValidName(char(string(cfg.fileTag)))];
    end

    if ~isempty(figMain) && isgraphics(figMain)
        idsMain = getFigureAnimalIDs('main', cfg, FPanimalIDs, cbvMode, gfpMode);
        suffixMain = buildAnimalIDSuffix(idsMain);
        saveOne(figMain, [dirpath ManipulationType '_Transition_CBVvsGFP_' legendMode fileTag suffixMain]);
    end

    if ~isempty(figCBV_Pupil) && isgraphics(figCBV_Pupil)
        idsCBV_Pupil = getFigureAnimalIDs('cbv_pupil', cfg, FPanimalIDs, cbvMode, gfpMode);
        suffixCBV_Pupil = buildAnimalIDSuffix(idsCBV_Pupil);
        saveOne(figCBV_Pupil, [dirpath ManipulationType '_Transition_CBVvsPupil_' legendMode fileTag suffixCBV_Pupil]);
    end

    if ~isempty(figGFP_Pupil) && isgraphics(figGFP_Pupil)
        idsGFP_Pupil = getFigureAnimalIDs('gfp_pupil', cfg, FPanimalIDs, cbvMode, gfpMode);
        suffixGFP_Pupil = buildAnimalIDSuffix(idsGFP_Pupil);
        saveOne(figGFP_Pupil, [dirpath ManipulationType '_Transition_GFPvsPupil_' legendMode fileTag suffixGFP_Pupil]);
    end
end

if ~isempty(figMain)      && isgraphics(figMain),      close(figMain);      end
if ~isempty(figCBV_Pupil) && isgraphics(figCBV_Pupil), close(figCBV_Pupil); end
if ~isempty(figGFP_Pupil) && isgraphics(figGFP_Pupil), close(figGFP_Pupil); end

%% ====================== NESTED FUNCTIONS (SHARE SCOPE) ======================
    function plotOneTile(trKey, tileIdx, titleStr, transColors, posFlag)
        if ~isfield(data,trKey) || ~hasAnyTrials(data.(trKey))
            blankAll(tileIdx);
            return
        end

        if doMain
            figure(figMain);
            ax = nexttile(tileIdx);
            plotTransition_Main(ax, T1, data.(trKey), titleStr, cbvColor, neColor, achColor, ...
                transColors, posFlag, HEADROOM, legendMode, cfg, trKey, plotCBV_main, plotGFP_main, cbvMode, gfpMode, lab);
        end

        if doCBV_Pupil
            figure(figCBV_Pupil);
            ax = nexttile(tileIdx);
            plotTransition_CBVvsPupil(ax, T1, data.(trKey), titleStr, cbvColor, pupilColor, transColors, ...
                HEADROOM, cfg, trKey, cbvMode, lab, posFlag);
        end

        if doGFP_Pupil
            figure(figGFP_Pupil);
            ax = nexttile(tileIdx);
            plotTransition_GFPvsPupil(ax, T1, data.(trKey), titleStr, neColor, achColor, pupilColor, transColors, ...
                HEADROOM, legendMode, cfg, trKey, gfpMode, lab, posFlag);
        end
    end

    function blankAll(tileIdx)
        if doMain
            figure(figMain); ax = nexttile(tileIdx); axis(ax,'off');
        end
        if doCBV_Pupil
            figure(figCBV_Pupil); ax = nexttile(tileIdx); axis(ax,'off');
        end
        if doGFP_Pupil
            figure(figGFP_Pupil); ax = nexttile(tileIdx); axis(ax,'off');
        end
    end

    function saveOne(figH, baseName)
        savefig(figH, [baseName '.fig']);
        set(figH,'Renderer','painters','PaperPositionMode','auto');
        print(figH, [baseName '.pdf'], '-dpdf','-fillpage');
        set(figH,'Renderer','opengl');
        print(figH, [baseName '.png'], '-dpng','-r300');
    end

   function plotTransitionPrePostTile(trKey, tileIdx, titleStr, StatsStruct, fixedYLims)

    if nargin < 5
        fixedYLims = [];
    end

    ax = nexttile(tileIdx);
    cla(ax); hold(ax,'on');

    fontName      = 'Arial';
    fontSizeAx    = 14;
    fontSizeLab   = 18;
    fontSizeTitle = 18;

    dotJit = 0.04;
    barOffset = 0.28;

    % signal colors
    neColor  = [0.53 0.30 0.62];%[0.4660 0.6740 0.1880];%[0.53 0.30 0.62]; %
    achColor = [0      0.4470 0.7410];
    cbvColor = [0.6350 0.0780 0.1840];

    % decide what to show from gfpMode
    switch lower(char(gfpMode))
        case 'ne'
            showNE  = true;
            showACh = false;
        case 'ach'
            showNE  = false;
            showACh = true;
        otherwise
            showNE  = true;
            showACh = true;
    end

    % dynamic x positions
    xPos = [];
    labels = {};

    if showNE
        xPos = [xPos 1];
        labels{end+1} = 'NE';
    end
    if showACh
        xPos = [xPos 3];
        labels{end+1} = 'ACh';
    end
    xPos = [xPos 5];
    labels{end+1} = 'CBV';

    % pull only fields that exist
    hasNE  = isfield(StatsStruct.transitions.(trKey),'NE');
    hasACh = isfield(StatsStruct.transitions.(trKey),'ACh');
    hasCBV = isfield(StatsStruct.transitions.(trKey),'CBV');

    if showNE && hasNE
        S_NE = StatsStruct.transitions.(trKey).NE;
        xNE = xPos(strcmp(labels,'NE'));
    else
        S_NE = [];
        xNE = [];
    end

    if showACh && hasACh
        S_ACh = StatsStruct.transitions.(trKey).ACh;
        xACh = xPos(strcmp(labels,'ACh'));
    else
        S_ACh = [];
        xACh = [];
    end

    if hasCBV
        S_CBV = StatsStruct.transitions.(trKey).CBV;
        xCBV = xPos(strcmp(labels,'CBV'));
    else
        S_CBV = [];
        xCBV = [];
    end

    % ============================================================
    % RIGHT AXIS: GFP / CaMKIIa
    % ============================================================
    yyaxis(ax,'right');
    hold(ax,'on');

    ymaxL = -inf;
    yminL = inf;

    % ---------------- NE ----------------
    if ~isempty(S_NE) && ~isempty(S_NE.preValues) && ~isempty(S_NE.postValues)
        xPre  = xNE - barOffset;
        xPost = xNE + barOffset;

        bar(ax, xPre,  S_NE.meanPre,  0.45, ...
            'FaceColor', neColor, 'FaceAlpha', 0.35, 'EdgeColor', 'none');

        bar(ax, xPost, S_NE.meanPost, 0.45, ...
            'FaceColor', neColor, 'FaceAlpha', 0.85, 'EdgeColor', 'none');

        errorbar(ax, xPre,  S_NE.meanPre,  S_NE.semPre,  ...
            'k', 'LineWidth', 1, 'CapSize', 8);

        errorbar(ax, xPost, S_NE.meanPost, S_NE.semPost, ...
            'k', 'LineWidth', 1, 'CapSize', 8);

        for ii = 1:numel(S_NE.preValues)
            xp1 = xPre  + (rand-0.5)*2*dotJit;
            xp2 = xPost + (rand-0.5)*2*dotJit;

            plot(ax, [xp1 xp2], [S_NE.preValues(ii) S_NE.postValues(ii)], '-', ...
                'Color', [0.5 0.5 0.5], 'LineWidth', 0.75);

            plot(ax, xp1, S_NE.preValues(ii), 'o', ...
                'MarkerSize', 5, ...
                'MarkerFaceColor', 'w', ...
                'MarkerEdgeColor', neColor, ...
                'LineWidth', 1);

            plot(ax, xp2, S_NE.postValues(ii), 'o', ...
                'MarkerSize', 5, ...
                'MarkerFaceColor', neColor, ...
                'MarkerEdgeColor', neColor, ...
                'LineWidth', 1);
        end

        ymaxL = max([ymaxL; S_NE.preValues(:); S_NE.postValues(:); ...
            S_NE.meanPre + S_NE.semPre; S_NE.meanPost + S_NE.semPost]);

        yminL = min([yminL; S_NE.preValues(:); S_NE.postValues(:); ...
            S_NE.meanPre - S_NE.semPre; S_NE.meanPost - S_NE.semPost]);
    end

    % ---------------- ACh ----------------
    if ~isempty(S_ACh) && ~isempty(S_ACh.preValues) && ~isempty(S_ACh.postValues)
        xPre  = xACh - barOffset;
        xPost = xACh + barOffset;

        bar(ax, xPre,  S_ACh.meanPre,  0.45, ...
            'FaceColor', achColor, 'FaceAlpha', 0.35, 'EdgeColor', 'none');

        bar(ax, xPost, S_ACh.meanPost, 0.45, ...
            'FaceColor', achColor, 'FaceAlpha', 0.85, 'EdgeColor', 'none');

        errorbar(ax, xPre,  S_ACh.meanPre,  S_ACh.semPre, ...
            'k', 'LineWidth', 1, 'CapSize', 8);

        errorbar(ax, xPost, S_ACh.meanPost, S_ACh.semPost, ...
            'k', 'LineWidth', 1, 'CapSize', 8);

        for ii = 1:numel(S_ACh.preValues)
            xp1 = xPre  + (rand-0.5)*2*dotJit;
            xp2 = xPost + (rand-0.5)*2*dotJit;

            plot(ax, [xp1 xp2], [S_ACh.preValues(ii) S_ACh.postValues(ii)], '-', ...
                'Color', [0.5 0.5 0.5], 'LineWidth', 0.75);

            plot(ax, xp1, S_ACh.preValues(ii), 'o', ...
                'MarkerSize', 5, ...
                'MarkerFaceColor', 'w', ...
                'MarkerEdgeColor', achColor, ...
                'LineWidth', 1);

            plot(ax, xp2, S_ACh.postValues(ii), 'o', ...
                'MarkerSize', 5, ...
                'MarkerFaceColor', achColor, ...
                'MarkerEdgeColor', achColor, ...
                'LineWidth', 1);
        end

        ymaxL = max([ymaxL; S_ACh.preValues(:); S_ACh.postValues(:); ...
            S_ACh.meanPre + S_ACh.semPre; S_ACh.meanPost + S_ACh.semPost]);

        yminL = min([yminL; S_ACh.preValues(:); S_ACh.postValues(:); ...
            S_ACh.meanPre - S_ACh.semPre; S_ACh.meanPost - S_ACh.semPost]);
    end

    % ============================================================
    % Automatically determine GFP y-axis label from cfg.labels
    % Uses only the first word and removes duplicate names
    % ============================================================

    gfpLabelParts = {};

    % NE-side GFP label
    if showNE
        if isfield(cfg,'labels') && isfield(cfg.labels,'NE') && ~isempty(cfg.labels.NE)
            thisLabel = char(cfg.labels.NE);
        else
            thisLabel = 'NE';
        end

        firstWord = regexp(strtrim(thisLabel), '^\S+', 'match', 'once');

        if ~isempty(firstWord)
            gfpLabelParts{end+1} = firstWord;
        end
    end

    % ACh-side GFP label
    if showACh
        if isfield(cfg,'labels') && isfield(cfg.labels,'ACh') && ~isempty(cfg.labels.ACh)
            thisLabel = char(cfg.labels.ACh);
        else
            thisLabel = 'ACh';
        end

        firstWord = regexp(strtrim(thisLabel), '^\S+', 'match', 'once');

        if ~isempty(firstWord)
            gfpLabelParts{end+1} = firstWord;
        end
    end

    % Remove duplicates while preserving order
    gfpLabelParts = unique(gfpLabelParts, 'stable');

    % Build final label
    if isempty(gfpLabelParts)
        gfpAxisLabel = 'GFP';
    else
        gfpAxisLabel = strjoin(gfpLabelParts, ' / ');
    end

    ylabel(ax, [gfpAxisLabel ' \DeltaF/F (%)']);

    % ============================================================
    % Left AXIS: CBV
    % ============================================================
    yyaxis(ax,'left');
    hold(ax,'on');

    ymaxR = -inf;
    yminR = inf;

    if ~isempty(S_CBV) && ~isempty(S_CBV.preValues) && ~isempty(S_CBV.postValues)
        xPre  = xCBV - barOffset;
        xPost = xCBV + barOffset;

        bar(ax, xPre,  S_CBV.meanPre,  0.45, ...
            'FaceColor', cbvColor, 'FaceAlpha', 0.35, 'EdgeColor', 'none');

        bar(ax, xPost, S_CBV.meanPost, 0.45, ...
            'FaceColor', cbvColor, 'FaceAlpha', 0.85, 'EdgeColor', 'none');

        errorbar(ax, xPre,  S_CBV.meanPre,  S_CBV.semPre, ...
            'k', 'LineWidth', 1, 'CapSize', 8);

        errorbar(ax, xPost, S_CBV.meanPost, S_CBV.semPost, ...
            'k', 'LineWidth', 1, 'CapSize', 8);

        for ii = 1:numel(S_CBV.preValues)
            xp1 = xPre  + (rand-0.5)*2*dotJit;
            xp2 = xPost + (rand-0.5)*2*dotJit;

            plot(ax, [xp1 xp2], [S_CBV.preValues(ii) S_CBV.postValues(ii)], '-', ...
                'Color', [0.5 0.5 0.5], 'LineWidth', 0.75);

            plot(ax, xp1, S_CBV.preValues(ii), 'o', ...
                'MarkerSize', 5, ...
                'MarkerFaceColor', 'w', ...
                'MarkerEdgeColor', cbvColor, ...
                'LineWidth', 1);

            plot(ax, xp2, S_CBV.postValues(ii), 'o', ...
                'MarkerSize', 5, ...
                'MarkerFaceColor', cbvColor, ...
                'MarkerEdgeColor', cbvColor, ...
                'LineWidth', 1);
        end

        ymaxR = max([ymaxR; S_CBV.preValues(:); S_CBV.postValues(:); ...
            S_CBV.meanPre + S_CBV.semPre; S_CBV.meanPost + S_CBV.semPost]);

        yminR = min([yminR; S_CBV.preValues(:); S_CBV.postValues(:); ...
            S_CBV.meanPre - S_CBV.semPre; S_CBV.meanPost - S_CBV.semPost]);
    end

    ylabel(ax,'CBV \DeltaF/F (%)');

    % ============================================================
    % INITIAL DATA-BASED LIMITS FOR THIS TILE
    % ============================================================
    padFrac = 0.15;

    if ~isfinite(yminL) || ~isfinite(ymaxL) || yminL == ymaxL
        ylL = [-1 1];
    else
        ylL = make_data_ylim([yminL ymaxL], padFrac);
    end

    if ~isfinite(yminR) || ~isfinite(ymaxR) || yminR == ymaxR
        ylR = [-1 1];
    else
        ylR = make_data_ylim([yminR ymaxR], padFrac);
    end

    [ylL, ylR] = align_zero_yyaxis_limits(ylL, ylR);

    % ============================================================
    % APPLY SHARED PAIR LIMITS IF PROVIDED
    % ============================================================
    if ~isempty(fixedYLims)
        if isfield(fixedYLims,'left') && numel(fixedYLims.left) == 2 && all(isfinite(fixedYLims.left))
            ylL = fixedYLims.left;
        end

        if isfield(fixedYLims,'right') && numel(fixedYLims.right) == 2 && all(isfinite(fixedYLims.right))
            ylR = fixedYLims.right;
        end
    end

    % CBV on LEFT
    yyaxis(ax,'left');
    ylim(ax, ylR);
    
    % CaMKIIa / GFP on RIGHT
    yyaxis(ax,'right');
    ylim(ax, ylL);

    % ============================================================
    % FDR SIGNIFICANCE ANNOTATIONS
    % ============================================================
    
    % CBV on LEFT axis
    if ~isempty(S_CBV) && ~isempty(xCBV)
        drawPrePostFDRAnnotation(ax, S_CBV, xCBV, ...
            barOffset, 'left');
    end
    
    % CaMKIIa / NE on RIGHT axis
    if ~isempty(S_NE) && ~isempty(xNE)
        drawPrePostFDRAnnotation(ax, S_NE, xNE, ...
            barOffset, 'right');
    end
    
    % ACh, if separately plotted, also uses RIGHT axis
    if ~isempty(S_ACh) && ~isempty(xACh)
        drawPrePostFDRAnnotation(ax, S_ACh, xACh, ...
            barOffset, 'right');
    end

    % ============================================================
    % X AXIS / FINAL FORMATTING
    % ============================================================
    set(ax,'XTick',[],'XTickLabel',[]);
    xlim(ax,[0 6]);

    title(ax,titleStr);
    axis(ax,'square');

    % Text removed:
    % - no p_FDR text
    % - no Pre/Post text

    styleAxisYY(ax, cbvColor, neColor, fontName, fontSizeAx, fontSizeLab, fontSizeTitle);
end
end % ===== END MAIN FUNCTION =====

%% ====================== SUBFUNCTIONS (NO SCOPE SHARING) ======================

function drawPrePostFDRAnnotation(ax, S, xCenter, barOffset, axisSide)
% FDR-corrected significance annotation for paired pre/post data.
% Places bracket, asterisks and actual adjusted p-value above all points.
%
% Requires axis headroom reserved by computeOnePairYLims.

    if ~isfield(S,'p_fdr') || ~isfinite(S.p_fdr)
        return
    end

    if ~isfield(S,'preValues') || ~isfield(S,'postValues') || ...
            isempty(S.preValues) || isempty(S.postValues)
        return
    end

    yyaxis(ax,axisSide);
    hold(ax,'on');

    p = S.p_fdr;

    % ========================================================
    % SIGNIFICANCE STARS BASED ON FDR-CORRECTED P-VALUE
    % ========================================================
    if p < 0.0001
        stars = '****';
    elseif p < 0.001
        stars = '***';
    elseif p < 0.01
        stars = '**';
    elseif p < 0.05
        stars = '*';
    else
        stars = 'ns';
    end

    % ========================================================
    % ANNOTATION POSITIONS
    % Top 30% of the axis is reserved for annotations.
    % ========================================================
    yl = ylim(ax);
    yRange = diff(yl);

    yBracket = yl(1) + 0.80*yRange;
    yStars   = yl(1) + 0.86*yRange;
    yPValue  = yl(1) + 0.93*yRange;

    % Pre/post x positions
    xPre  = xCenter - barOffset;
    xPost = xCenter + barOffset;

    % Bracket height
    tickHeight = 0.018*yRange;

    annotationColor = [0.15 0.15 0.15];

    % ========================================================
    % DRAW SIGNIFICANCE BRACKET
    % ========================================================
    plot(ax, ...
        [xPre xPre xPost xPost], ...
        [yBracket-tickHeight yBracket ...
         yBracket yBracket-tickHeight], ...
        '-', 'Color',annotationColor, ...
        'LineWidth',1.1, ...
        'HandleVisibility','off', ...
        'Clipping','on');

    % ========================================================
    % DRAW SIGNIFICANCE ASTERISKS
    % ========================================================
    text(ax,xCenter,yStars,stars, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'FontName','Arial', ...
        'FontSize',12, ...
        'FontWeight','bold', ...
        'Color',annotationColor, ...
        'Interpreter','none', ...
        'Clipping','on');

    % ========================================================
    % DRAW ACTUAL FDR-CORRECTED P-VALUE
    % ========================================================
    pText = sprintf('pFDR = %.3g',p);

    text(ax,xCenter,yPValue,pText, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'FontName','Arial', ...
        'FontSize',9, ...
        'Color',annotationColor, ...
        'Interpreter','none', ...
        'Clipping','on');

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

function [useLeft,useRight] = getSelectedSides_CaMKIIa(animalID,cfg)
useLeft = isInGroup(animalID,cfg.groups.ACh_GFP,{animalID});
useRight = isInGroup(animalID,cfg.groups.NE_GFP,{animalID});
if isfield(cfg,'hemisphereSelection') && isstruct(cfg.hemisphereSelection) && ...
        isfield(cfg.hemisphereSelection,animalID)
    side = upper(string(cfg.hemisphereSelection.(animalID)));
    useLeft  = side=="LH" || side=="BOTH";
    useRight = side=="RH" || side=="BOTH";
end
end

function row = trialMeanRow_CaMKIIa(X)
if isempty(X), row=[]; return; end
X = double(X);
if isCompactSummaryMatrix_CaMKIIa(X)
    row = X(1,:);
elseif isvector(X)
    row = X(:).';
else
    row = mean(X,1,'omitnan');
end
end

function row = combineSideTrialMeans_CaMKIIa(leftTrials,rightTrials)
leftRow = trialMeanRow_CaMKIIa(leftTrials);
rightRow = trialMeanRow_CaMKIIa(rightTrials);
if ~isempty(leftRow) && ~isempty(rightRow)
    n=min(numel(leftRow),numel(rightRow));
    row=mean([leftRow(1:n);rightRow(1:n)],1,'omitnan');
elseif ~isempty(leftRow)
    row=leftRow;
elseif ~isempty(rightRow)
    row=rightRow;
else
    row=[];
end
end

function [m, s, sem, yCI95] = meanStdSemCI(X)
if isempty(X)
    m = []; s = []; sem = []; yCI95 = [];
    return
end
X = double(X);

if isCompactSummaryMatrix_CaMKIIa(X)
    m = X(1,:);
    s = X(2,:);
    sem = X(3,:);
    yCI95 = [X(4,:) - m; X(5,:) - m];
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

function tf = isCompactSummaryMatrix_CaMKIIa(X)
tf = isnumeric(X) && size(X,1)==7 && ~isempty(X) && all(isnan(X(7,:)));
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
loSym = -span; hiSym =  span;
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

%% ====================== PLOTTING: MAIN (CBV vs GFP) ======================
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
    rightName1 = 'CaMKIIa';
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
y_bottom = ylNow(2) - add;
y_top    = ylNow(2);
patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, 'EdgeColor','none','HandleVisibility','off','PickableParts','none');
patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], transColors{2}, 'EdgeColor','none','HandleVisibility','off','PickableParts','none');

legH = []; legN = {};
if ~isempty(cbvHandles)
    if numel(cbvHandles)==1
        legH=[legH cbvHandles]; legN=[legN cbvNames];
    else
        for k=1:numel(cbvHandles), legH(end+1)=cbvHandles(k); legN{end+1}=cbvNames{k}; end
    end
end
for k=1:numel(gfpHandles), legH(end+1)=gfpHandles(k); legN{end+1}=gfpNames{k}; end

if ~isempty(legH)
    loc = getLegendLocation(cfg, transitionKey, posFlag);
    L = legend(legH, legN, 'Location', loc);
    set(L,'AutoUpdate','off');
    styleLegendOneLine(L, [10 8], 'Arial', 15);
end

styleAxisYY(ax, ax.YAxis(1).Color, ax.YAxis(2).Color, 'Arial', 14, 18, 18);
end

%% ====================== PLOTTING: CBV vs PUPIL ======================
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
axh = gca;
axh.YAxis(1).Color = cbvColor;

yyaxis right
pP = plot(T1, dat.Pupil_Mean, '-', 'color', pupilColor, 'LineWidth', 2);
ciP = dat.Pupil_Mean + dat.Pupil_yCI95;
patch([T1 fliplr(T1)], [ciP(1,:) fliplr(ciP(2,:))], pupilColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
[pLo,pHi] = boundsFromCI(dat.Pupil_Mean, dat.Pupil_yCI95);
ylabel(lab.Pupil);

axh = gca;
axh.YAxis(2).Color = pupilColor;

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
y_bottom = ylNow(2) - add;
y_top    = ylNow(2);
patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, 'EdgeColor','none','HandleVisibility','off','PickableParts','none');
patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], transColors{2}, 'EdgeColor','none','HandleVisibility','off','PickableParts','none');

loc = getLegendLocation(cfg, transitionKey, posFlag);
legH=[]; legN={};
if ~isempty(cbvHandles)
    if numel(cbvHandles)==1
        legH=[legH cbvHandles]; legN=[legN cbvNames];
    else
        for k=1:numel(cbvHandles), legH(end+1)=cbvHandles(k); legN{end+1}=cbvNames{k}; end
    end
end
legH(end+1)=pP; legN{end+1}=lab.Pupil;
L = legend(legH, legN, 'Location', loc);
set(L,'AutoUpdate','off');
styleLegendOneLine(L, [10 8], 'Arial', 15);

styleAxisYY(ax, ax.YAxis(1).Color, ax.YAxis(2).Color, 'Arial', 14, 18, 18);
end

%% ====================== PLOTTING: GFP vs PUPIL ======================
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
    leftName1 = 'CaMKIIa';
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

axh = gca;
axh.YAxis(1).Color = neColor;

yyaxis right
pP = plot(T1, dat.Pupil_Mean, '-', 'color', pupilColor, 'LineWidth', 2);
ciP = dat.Pupil_Mean + dat.Pupil_yCI95;
patch([T1 fliplr(T1)], [ciP(1,:) fliplr(ciP(2,:))], pupilColor, 'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
[pLo,pHi] = boundsFromCI(dat.Pupil_Mean, dat.Pupil_yCI95);
ylabel(lab.Pupil);

axh = gca;
axh.YAxis(2).Color = pupilColor;

[ylL, ylR] = getYLimsForTransition(cfg, transitionKey, "gfp_pupil");

if isempty(ylL)
    [a,b]=symmetricFromBounds(min(gLo(:)), max(gHi(:)));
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
y_bottom = ylNow(2) - add;
y_top    = ylNow(2);
patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, 'EdgeColor','none','HandleVisibility','off','PickableParts','none');
patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], transColors{2}, 'EdgeColor','none','HandleVisibility','off','PickableParts','none');

loc = getLegendLocation(cfg, transitionKey, posFlag);
legH=[]; legN={};
for k=1:numel(gfpHandles), legH(end+1)=gfpHandles(k); legN{end+1}=gfpNames{k}; end
legH(end+1)=pP; legN{end+1}=lab.Pupil;
L = legend(legH, legN, 'Location', loc);
set(L,'AutoUpdate','off');
styleLegendOneLine(L, [10 8], 'Arial', 15);

styleAxisYY(ax, ax.YAxis(1).Color, ax.YAxis(2).Color, 'Arial', 14, 18, 18);
end

%% ====================== PLOT FILTER HELPERS ======================
function Xf = lowpassRowsFinite_CaMKIIa(X, cutoffHz, Fs)
if isempty(X) || isempty(cutoffHz) || cutoffHz <= 0
    Xf = X;
    return
end
X = double(X);
Xf = X;
Wn = cutoffHz/(Fs/2);
if Wn <= 0 || Wn >= 1
    return
end
[b,a] = butter(4,Wn,'low');
minLen = 3*max(numel(a),numel(b));

for rr = 1:size(X,1)
    x = X(rr,:);
    good = isfinite(x);
    if ~any(good), continue; end

    d = diff([false good false]);
    starts = find(d==1);
    stops  = find(d==-1)-1;

    for kk = 1:numel(starts)
        ii = starts(kk):stops(kk);
        if numel(ii) <= minLen
            continue
        end
        Xf(rr,ii) = filtfilt(b,a,x(ii));
    end
end
end

function Xf = maybeMedFilt_eventsBySamples(X, useMedFilt, winN) %#ok<INUSD>
% Legacy compatibility helper. Median filtering has been removed.
Xf = X;
end

%% ====================== NEW GROUP HELPERS ======================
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
tf = any(strcmp(animalID, groupList)); % Explicit empty group excludes it.
end

function ids = getFigureAnimalIDs(figType, cfg, allIDs, cbvMode, gfpMode)
allIDs = normalizeIDList(allIDs);

switch lower(char(cbvMode))
    case 'ne'
        cbvIDs = getGroupOrAll(cfg.groups.NE_CBV, allIDs);
    case 'ach'
        cbvIDs = getGroupOrAll(cfg.groups.ACh_CBV, allIDs);
    case 'both'
        cbvNE  = getGroupOrAll(cfg.groups.NE_CBV,  allIDs);
        cbvACh = getGroupOrAll(cfg.groups.ACh_CBV, allIDs);
        cbvIDs = unique([cbvNE, cbvACh], 'stable');
    otherwise
        if ~isempty(cfg.groups.CBV_Comb)
            cbvIDs = getGroupOrAll(cfg.groups.CBV_Comb, allIDs);
        else
            cbvNE  = getGroupOrAll(cfg.groups.NE_CBV,  allIDs);
            cbvACh = getGroupOrAll(cfg.groups.ACh_CBV, allIDs);
            cbvIDs = unique([cbvNE, cbvACh], 'stable');
        end
end

switch lower(char(gfpMode))
    case 'ne'
        gfpIDs = getGroupOrAll(cfg.groups.NE_GFP, allIDs);
    case 'ach'
        gfpIDs = getGroupOrAll(cfg.groups.ACh_GFP, allIDs);
    case 'both'
        gfpNE  = getGroupOrAll(cfg.groups.NE_GFP,  allIDs);
        gfpACh = getGroupOrAll(cfg.groups.ACh_GFP, allIDs);
        gfpIDs = unique([gfpNE, gfpACh], 'stable');
    otherwise
        gfpIDs = getGroupOrAll(cfg.groups.NE_GFP, allIDs);
end

pupilIDs = getGroupOrAll(cfg.groups.Pupil, allIDs);

switch lower(figType)
    case 'main'
        ids = unique([cbvIDs, gfpIDs], 'stable');
    case 'cbv_pupil'
        ids = unique([cbvIDs, pupilIDs], 'stable');
    case 'gfp_pupil'
        ids = unique([gfpIDs, pupilIDs], 'stable');
    otherwise
        ids = allIDs;
end
end

function ids = getGroupOrAll(groupList, allIDs)
groupList = normalizeIDList(groupList);
allIDs    = normalizeIDList(allIDs);

if isempty(groupList)
    ids = allIDs;
else
    ids = groupList;
end
end

function ids = normalizeIDList(idsIn)
if isempty(idsIn)
    ids = {};
elseif isstring(idsIn)
    ids = cellstr(idsIn(:)).';
elseif ischar(idsIn)
    ids = {idsIn};
elseif iscell(idsIn)
    ids = idsIn(:).';
    for k = 1:numel(ids)
        if isstring(ids{k})
            ids{k} = char(ids{k});
        end
    end
else
    error('Animal ID list must be empty, char, string, or cell array.');
end

ids = ids(~cellfun(@isempty, ids));
end

function suffix = buildAnimalIDSuffix(ids)
ids = normalizeIDList(ids);

if isempty(ids)
    suffix = '_Animals_None';
    return
end

ids = unique(ids, 'stable');

for k = 1:numel(ids)
    ids{k} = regexprep(ids{k}, '[^\w-]', '');
end

suffix = ['_Animals_' strjoin(ids, '_')];
end

%% ====================== NEW STATS HELPERS ======================
function X = combineCBVForAnimal(cbvNE, cbvACh)
X = [];
bothExist = ~isempty(cbvNE) && ~isempty(cbvACh);

if bothExist && size(cbvNE,2)==size(cbvACh,2)
    if size(cbvNE,1)==size(cbvACh,1)
        X = nanmean(cat(3, cbvNE, cbvACh), 3);
    else
        X = [cbvNE; cbvACh];
    end
elseif ~isempty(cbvNE)
    X = cbvNE;
elseif ~isempty(cbvACh)
    X = cbvACh;
end
end

function [pAdj, sig] = bhFDR(pVals, alpha)
pVals = pVals(:);
m = numel(pVals);

pAdj = NaN(size(pVals));
sig  = false(size(pVals));

good = isfinite(pVals);
p = pVals(good);

if isempty(p)
    return
end

[pSorted, sortIdx] = sort(p);
ranks = (1:numel(pSorted))';

% significance threshold
thresh = ranks/numel(pSorted) * alpha;
pass = pSorted <= thresh;
if any(pass)
    kmax = find(pass,1,'last');
    sigSorted = false(size(pSorted));
    sigSorted(1:kmax) = true;
else
    sigSorted = false(size(pSorted));
end

% adjusted p-values
adjSorted = pSorted .* numel(pSorted) ./ ranks;
adjSorted = flipud(cummin(flipud(adjSorted)));
adjSorted(adjSorted > 1) = 1;

pAdjGood = NaN(size(p));
sigGood  = false(size(p));
pAdjGood(sortIdx) = adjSorted;
sigGood(sortIdx)  = sigSorted;

pAdj(good) = pAdjGood;
sig(good)  = sigGood;
end

function styleAxisSingle(ax, yColor, fontName, fontSizeAx, fontSizeLab, fontSizeTitle)
set(ax, ...
    'FontName', fontName, ...
    'FontSize', fontSizeAx, ...
    'LineWidth', 1, ...
    'Box', 'off', ...
    'TickDir', 'in', ...
    'XColor', [0 0 0], ...
    'YColor', yColor);

ax.Title.FontName  = fontName;
ax.Title.FontSize  = fontSizeTitle;
ax.XLabel.FontName = fontName;
ax.XLabel.FontSize = fontSizeLab;
ax.XLabel.Color    = [0 0 0];
ax.YLabel.FontName = fontName;
ax.YLabel.FontSize = fontSizeLab;
ax.YLabel.Color    = yColor;
end

function styleAxisYY(ax, leftColor, rightColor, fontName, fontSizeAx, fontSizeLab, fontSizeTitle)
set(ax, ...
    'FontName', fontName, ...
    'FontSize', fontSizeAx, ...
    'LineWidth', 1, ...
    'Box', 'off', ...
    'TickDir', 'in', ...
    'XColor', [0 0 0]);

ax.Title.FontName  = fontName;
ax.Title.FontSize  = fontSizeTitle;
ax.XLabel.FontName = fontName;
ax.XLabel.FontSize = fontSizeLab;
ax.XLabel.Color    = [0 0 0];

yyaxis(ax,'left');
ax.YColor = leftColor;
ax.YLabel.FontName = fontName;
ax.YLabel.FontSize = fontSizeLab;
ax.YLabel.Color    = leftColor;

yyaxis(ax,'right');
ax.YColor = rightColor;
ax.YLabel.FontName = fontName;
ax.YLabel.FontSize = fontSizeLab;
ax.YLabel.Color    = rightColor;
end

function styleLegendOneLine(L, tokenSize, fontName, fontSizeLeg)
if isempty(L) || ~isgraphics(L), return; end
set(L, ...
    'Box', 'off', ...
    'FontName', fontName, ...
    'FontSize', fontSizeLeg, ...
    'Orientation', 'horizontal');
try
    L.NumColumns = numel(L.String);
catch
end
try
    L.ItemTokenSize = tokenSize;
catch
end
end
function statsPairYLims = computePrePostPairYLims(StatsStruct, gfpMode)

% Pair 1: Awake->NREM and NREM->Awake
pair1 = {'AWAKEtoNREM','NREMtoAWAKE'};

% Pair 2: NREM->REM and REM->Awake
pair2 = {'NREMtoREM','REMtoAWAKE'};

statsPairYLims = struct();
statsPairYLims.pair1 = computeOnePairYLims(StatsStruct, pair1, gfpMode);
statsPairYLims.pair2 = computeOnePairYLims(StatsStruct, pair2, gfpMode);

end

function yl = computeOnePairYLims(StatsStruct, pairTransitions, gfpMode)

padFrac = 0.15;

leftVals  = [];
rightVals = [];

% Decide which GFP signals are being plotted
switch lower(char(gfpMode))
    case 'ne'
        gfpSignals = {'NE'};
    case 'ach'
        gfpSignals = {'ACh'};
    otherwise
        gfpSignals = {'NE','ACh'};
end

for tt = 1:numel(pairTransitions)
    trKey = pairTransitions{tt};

    if ~isfield(StatsStruct.transitions, trKey)
        continue
    end

    % ============================================================
    % GFP LEFT AXIS VALUES: NE and/or ACh only
    % ============================================================
    for ss = 1:numel(gfpSignals)
        sig = gfpSignals{ss};

        if isfield(StatsStruct.transitions.(trKey), sig)
            S = StatsStruct.transitions.(trKey).(sig);

            if isfield(S,'preValues') && isfield(S,'postValues') && ...
                    ~isempty(S.preValues) && ~isempty(S.postValues)

                leftVals = [leftVals; ...
                    S.preValues(:); ...
                    S.postValues(:); ...
                    S.meanPre + S.semPre; ...
                    S.meanPre - S.semPre; ...
                    S.meanPost + S.semPost; ...
                    S.meanPost - S.semPost]; %#ok<AGROW>
            end
        end
    end

    % ============================================================
    % CBV RIGHT AXIS VALUES: CBV only
    % ============================================================
    if isfield(StatsStruct.transitions.(trKey), 'CBV')
        S = StatsStruct.transitions.(trKey).CBV;

        if isfield(S,'preValues') && isfield(S,'postValues') && ...
                ~isempty(S.preValues) && ~isempty(S.postValues)

            rightVals = [rightVals; ...
                S.preValues(:); ...
                S.postValues(:); ...
                S.meanPre + S.semPre; ...
                S.meanPre - S.semPre; ...
                S.meanPost + S.semPost; ...
                S.meanPost - S.semPost]; %#ok<AGROW>
        end
    end
end

% ============================================================
% DATA-BASED LIMITS
% ============================================================
leftVals  = leftVals(isfinite(leftVals));
rightVals = rightVals(isfinite(rightVals));

if isempty(leftVals)
    yl.left = [-1 1];
else
    yl.left = make_data_ylim(leftVals, padFrac);
end

if isempty(rightVals)
    yl.right = [-1 1];
else
    yl.right = make_data_ylim(rightVals, padFrac);
end

% ============================================================
% RESERVE SPACE FOR FDR SIGNIFICANCE ANNOTATIONS
% Internal convention in this helper:
% left  = GFP / CaMKIIa data
% right = CBV data
%
% Reserve the upper 30% of each plotting axis for annotations.
% ============================================================

annotationDataFraction = 0.70;

if ~isempty(leftVals)
    lo = yl.left(1);
    requiredTop = lo + ...
        (max(leftVals) - lo) / annotationDataFraction;
    yl.left(2) = max(yl.left(2), requiredTop);
end

if ~isempty(rightVals)
    lo = yl.right(1);
    requiredTop = lo + ...
        (max(rightVals) - lo) / annotationDataFraction;
    yl.right(2) = max(yl.right(2), requiredTop);
end

% Preserve common zero alignment
[yl.left, yl.right] = align_zero_yyaxis_limits(yl.left, yl.right);

% Alignment can expand the CBV lower limit, so check its
% annotation headroom again.
if ~isempty(rightVals)
    lo = yl.right(1);
    requiredTop = lo + ...
        (max(rightVals) - lo) / annotationDataFraction;
    yl.right(2) = max(yl.right(2), requiredTop);
end

% Re-align zero without reducing the reserved CBV upper limit.
[yl.left, yl.right] = align_zero_yyaxis_limits(yl.left, yl.right);

end

function yl = make_data_ylim(vals, padFrac)

vals = vals(isfinite(vals));

if isempty(vals)
    yl = [-1 1];
    return
end

ymin = min(vals);
ymax = max(vals);

if ymin == ymax
    if ymin == 0
        ymin = -1;
        ymax = 1;
    else
        pad0 = 0.15 * abs(ymin);
        ymin = ymin - pad0;
        ymax = ymax + pad0;
    end
end

rangeY = ymax - ymin;
if rangeY == 0
    rangeY = max(abs(ymax), 1);
end

yl = [ymin - 1.35*padFrac*rangeY, ...
      ymax + 1.80*padFrac*rangeY];

% Keep zero included so yyaxis alignment is meaningful
yl(1) = min(yl(1), 0);
yl(2) = max(yl(2), 0);

end
function [ylL, ylR] = align_zero_yyaxis_limits(ylL, ylR)

% Fractional zero position on left axis
fracL = (0 - ylL(1)) / (ylL(2) - ylL(1));
fracL = min(max(fracL, 0), 1);

% Current CBV needs
posNeedR = max(0, ylR(2));
negNeedR = max(0, -ylR(1));

if fracL <= 0
    ylR = [0, max(posNeedR, 1)];
elseif fracL >= 1
    ylR = [-max(negNeedR, 1), 0];
else
    totalFromPos = posNeedR / (1 - fracL);
    totalFromNeg = negNeedR / fracL;
    totalR = max([totalFromPos, totalFromNeg, eps]);

    ylR = [-fracL * totalR, ...
            (1 - fracL) * totalR];
end

end
