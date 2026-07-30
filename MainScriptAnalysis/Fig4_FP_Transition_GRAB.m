function [AnalysisResults] = Fig4_FP_Transition_GRAB(rootFolder,saveFigs,delim,AnalysisResults,FPanimalIDs,legendMode,varargin)
%________________________________________________________________________________________________________________________
% Fig4_FP_Transition
% Transition figure using RAW trial data (no NaN padding).
% Uses field names (from AnalyzeTransitionalAverages_FP_GRABNE_baseline):
%   AChGFPRaw, NEGFPRaw, AChCBVRaw, NECBVRaw, PupilRaw
%
% NEW (OPTIONAL): per-signal animal inclusion lists (keeps SAME pooled-trials averaging)
%   cfg.groups.NE_GFP   = {mouseIDs...}   -> include these mice for NEGFPRaw only
%   cfg.groups.ACh_GFP  = {mouseIDs...}   -> include these mice for AChGFPRaw only
%   cfg.groups.NE_CBV   = {mouseIDs...}   -> include these mice for NECBVRaw only
%   cfg.groups.ACh_CBV  = {mouseIDs...}   -> include these mice for AChCBVRaw only
%   cfg.groups.CBV_Comb = {mouseIDs...}   -> include these mice for pooled/combined CBV_trials only
%                                           (if empty: union of NE_CBV and ACh_CBV groups)
%   cfg.groups.Pupil    = {mouseIDs...}   -> include these mice for PupilRaw only
%
% If any cfg.groups.<field> is empty or not provided, it defaults to ALL FPanimalIDs (current behavior).
%
% FEATURES (all optional; defaults preserve prior behavior):
%   1) Median filter flags (trials, before stats):
%        - useMedianFilterCBV   (default false)
%        - useMedianFilterGFP   (default false)
%        - useMedianFilterPupil (default false)
%        - medFiltWin           (default 15, forced odd)
%   2) Which figures to make:
%        - plotMain            (default true)   : CBV (left) vs GFP (right)
%        - plotCBVvsPupil      (default false)  : CBV (left) vs Pupil (right)
%        - plotGFPvsPupil      (default false)  : GFP (left) vs Pupil (right)
%   3) CBV selection:
%        cfg.cbvMode = 'combined' (default) | 'both' | 'ne' | 'ach'
%   4) GFP selection:
%        cfg.gfpMode = 'ne' (default) | 'ach' | 'both'
%
%   Back-compat:
%     - cfg.plotOnlyCBV / cfg.plotOnlyGFP still work for MAIN figure.
%     - cfg.plotACh is still honored if cfg.gfpMode is not provided (old behavior: ACh OFF by default).
%
%   5) Legends + y-lims per subplot via cfg:
%        cfg.labels.CBVCombined / CBVLH / CBVRH / NE / ACh / Pupil
%        cfg.legend.location.<TransitionName>
%        cfg.ylims.<TransitionName>.left/right               (MAIN figure)
%        cfg.ylims_CBV_Pupil.<TransitionName>.left/right     (CBV vs Pupil figure)  [optional]
%        cfg.ylims_GFP_Pupil.<TransitionName>.left/right     (GFP vs Pupil figure)  [optional]
%
%   TransitionName keys:
%     'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'
%________________________________________________________________________________________________________________________

if nargin < 7 || isempty(legendMode), legendMode = 'NEACh'; end

%% ===================== USER-DEFINED / OPTIONAL CFG =====================
cfgDefault = struct();
% ------------------ save the mean and 95%CI for modeling ----------------
cfgDefault.savePopMeanCI = false;
% ------------------ Median filter defaults ------------------
cfgDefault.useMedianFilterCBV   = false;
cfgDefault.useMedianFilterGFP   = false;
cfgDefault.useMedianFilterPupil = false;
cfgDefault.medFiltWin           = 15;

% ------------------ MAIN figure selection ------------------
cfgDefault.plotOnlyCBV = false;
cfgDefault.plotOnlyGFP = false;

% ------------------ Which figures to generate ------------------
cfgDefault.plotMain       = true;
cfgDefault.plotCBVvsPupil = true;
cfgDefault.plotGFPvsPupil = true;

% ------------------ Signal plotting modes ------------------
cfgDefault.cbvMode = 'combined';   % 'combined' | 'both' | 'ne' | 'ach'
cfgDefault.gfpMode = '';           % '' => legacy plotACh logic
cfgDefault.plotACh = true;        % legacy

% ------------------ NEW: Optional per-signal animal inclusion lists ------------------
% If empty/not provided -> include ALL FPanimalIDs (current behavior)
cfgDefault.groups = struct();
cfgDefault.groups.NE_GFP   = {};
cfgDefault.groups.ACh_GFP  = {};
cfgDefault.groups.NE_CBV   = {};
cfgDefault.groups.ACh_CBV  = {};
cfgDefault.groups.CBV_Comb = {};
cfgDefault.groups.Pupil    = {};

% ------------------ Parse cfg ------------------
p = inputParser;
addParameter(p,'cfg',cfgDefault,@(x)isstruct(x) || isempty(x));
parse(p,varargin{:});

cfg = p.Results.cfg;
if isempty(cfg), cfg = struct(); end
cfg = applyDefaults(cfg, cfgDefault);

% Ensure cfg.groups exists and has all fields
if ~isfield(cfg,'groups') || isempty(cfg.groups)
    cfg.groups = struct();
end
cfg.groups = applyDefaults(cfg.groups, cfgDefault.groups);
cfg.groups = normalizeGroupStruct(cfg.groups);

% Enforce odd median window
cfg.medFiltWin = round(cfg.medFiltWin);
if mod(cfg.medFiltWin,2)==0
    cfg.medFiltWin = cfg.medFiltWin + 1;
end

% MAIN enables (legacy logic)
plotCBV_main = true;
plotGFP_main = true;
if cfg.plotOnlyCBV || cfg.plotOnlyGFP
    plotCBV_main = logical(cfg.plotOnlyCBV);
    plotGFP_main = logical(cfg.plotOnlyGFP);
end

% Normalize CBV mode
cbvMode = lower(string(cfg.cbvMode));
if ~any(cbvMode == ["combined","both","ne","ach"])
    cbvMode = "combined";
end

% Normalize GFP mode (with legacy fallback)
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

% Which figures to generate
doMain      = isfield(cfg,'plotMain')       * logical(cfg.plotMain);
doCBV_Pupil = isfield(cfg,'plotCBVvsPupil') * logical(cfg.plotCBVvsPupil);
doGFP_Pupil = isfield(cfg,'plotGFPvsPupil') * logical(cfg.plotGFPvsPupil);
if ~isfield(cfg,'plotMain'),       doMain      = true;  end
if ~isfield(cfg,'plotCBVvsPupil'), doCBV_Pupil = false; end
if ~isfield(cfg,'plotGFPvsPupil'), doGFP_Pupil = false; end

%% Tunables
HEADROOM = 0.03;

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

        % ---------------- NEW: apply per-signal animal inclusion lists ----------------
        useNE_GFP  = isInGroup(animalID, cfg.groups.NE_GFP,  FPanimalIDs);
        useACh_GFP = isInGroup(animalID, cfg.groups.ACh_GFP, FPanimalIDs);
        useNE_CBV  = isInGroup(animalID, cfg.groups.NE_CBV,  FPanimalIDs);
        useACh_CBV = isInGroup(animalID, cfg.groups.ACh_CBV, FPanimalIDs);
        usePupil   = isInGroup(animalID, cfg.groups.Pupil,   FPanimalIDs);

        % Combined CBV contributors: if empty -> union of NE_CBV/ACh_CBV
        if isempty(cfg.groups.CBV_Comb)
            useCBV_Comb = (useNE_CBV || useACh_CBV);
        else
            useCBV_Comb = isInGroup(animalID, cfg.groups.CBV_Comb, FPanimalIDs);
        end

        % Gate by group membership
        if ~useACh_GFP, AChRaw = []; end
        if ~useNE_GFP,  NERaw  = []; end
        if ~useACh_CBV, cbvACh = []; end
        if ~useNE_CBV,  cbvNE  = []; end
        if ~usePupil,   PupilRaw = []; end

        if isempty(AChRaw) && isempty(NERaw) && isempty(cbvNE) && isempty(cbvACh) && isempty(PupilRaw)
            continue
        end

        % Only check length among INCLUDED non-empty signals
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

        % pooled/combined CBV (only if allowed for combined)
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
%% -------- Optional median filtering on TRIAL MATRICES (before stats) --------
for cc = 1:numel(presentTransitions)
    tr = presentTransitions{cc};

    if cfg.useMedianFilterCBV
        data.(tr).CBV_trials     = maybeMedFilt_eventsBySamples(data.(tr).CBV_trials,     true, cfg.medFiltWin);
        data.(tr).CBV_NE_trials  = maybeMedFilt_eventsBySamples(data.(tr).CBV_NE_trials,  true, cfg.medFiltWin);
        data.(tr).CBV_ACh_trials = maybeMedFilt_eventsBySamples(data.(tr).CBV_ACh_trials, true, cfg.medFiltWin);
    end
    if cfg.useMedianFilterGFP
        data.(tr).NE_trials  = maybeMedFilt_eventsBySamples(data.(tr).NE_trials,  true, cfg.medFiltWin);
        data.(tr).ACh_trials = maybeMedFilt_eventsBySamples(data.(tr).ACh_trials, true, cfg.medFiltWin);
    end
    if cfg.useMedianFilterPupil
        data.(tr).Pupil_trials = maybeMedFilt_eventsBySamples(data.(tr).Pupil_trials, true, cfg.medFiltWin);
    end
end

%% -------- Compute population stats (SAME technique: pooled trials across included mice) --------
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

    % Save settings used to generate the saved stats
    PopTransitionStats.settings.useMedianFilterCBV   = cfg.useMedianFilterCBV;
    PopTransitionStats.settings.useMedianFilterGFP   = cfg.useMedianFilterGFP;
    PopTransitionStats.settings.useMedianFilterPupil = cfg.useMedianFilterPupil;
    PopTransitionStats.settings.medFiltWin           = cfg.medFiltWin;
    PopTransitionStats.settings.cbvMode              = char(cbvMode);
    PopTransitionStats.settings.gfpMode              = char(gfpMode);

    for cc = 1:numel(presentTransitions)
        tr = presentTransitions{cc};

        PopTransitionStats.transitions.(tr) = struct();

        % =========================
        % Combined CBV
        % =========================
        if isfield(data.(tr),'CBV_Mean') && ~isempty(data.(tr).CBV_Mean)
            PopTransitionStats.transitions.(tr).CBV.mean    = data.(tr).CBV_Mean;
            PopTransitionStats.transitions.(tr).CBV.ci95    = data.(tr).CBV_yCI95;
            PopTransitionStats.transitions.(tr).CBV.raw     = data.(tr).CBV_trials_raw_orig;
            PopTransitionStats.transitions.(tr).CBV.rawUsed = data.(tr).CBV_trials;
            PopTransitionStats.transitions.(tr).CBV.N       = sum(~isnan(data.(tr).CBV_trials),1);
        end

        % =========================
        % CBV NE
        % =========================
        if isfield(data.(tr),'CBV_NE_Mean') && ~isempty(data.(tr).CBV_NE_Mean)
            PopTransitionStats.transitions.(tr).CBV_NE.mean    = data.(tr).CBV_NE_Mean;
            PopTransitionStats.transitions.(tr).CBV_NE.ci95    = data.(tr).CBV_NE_yCI95;
            PopTransitionStats.transitions.(tr).CBV_NE.raw     = data.(tr).CBV_NE_trials_raw_orig;
            PopTransitionStats.transitions.(tr).CBV_NE.rawUsed = data.(tr).CBV_NE_trials;
            PopTransitionStats.transitions.(tr).CBV_NE.N       = sum(~isnan(data.(tr).CBV_NE_trials),1);
        end

        % =========================
        % CBV ACh
        % =========================
        if isfield(data.(tr),'CBV_ACh_Mean') && ~isempty(data.(tr).CBV_ACh_Mean)
            PopTransitionStats.transitions.(tr).CBV_ACh.mean    = data.(tr).CBV_ACh_Mean;
            PopTransitionStats.transitions.(tr).CBV_ACh.ci95    = data.(tr).CBV_ACh_yCI95;
            PopTransitionStats.transitions.(tr).CBV_ACh.raw     = data.(tr).CBV_ACh_trials_raw_orig;
            PopTransitionStats.transitions.(tr).CBV_ACh.rawUsed = data.(tr).CBV_ACh_trials;
            PopTransitionStats.transitions.(tr).CBV_ACh.N       = sum(~isnan(data.(tr).CBV_ACh_trials),1);
        end

        % =========================
        % GFP NE
        % =========================
        if isfield(data.(tr),'NEGFP_Mean') && ~isempty(data.(tr).NEGFP_Mean)
            PopTransitionStats.transitions.(tr).GFP_NE.mean    = data.(tr).NEGFP_Mean;
            PopTransitionStats.transitions.(tr).GFP_NE.ci95    = data.(tr).NEGFP_yCI95;
            PopTransitionStats.transitions.(tr).GFP_NE.raw     = data.(tr).NE_trials_raw_orig;
            PopTransitionStats.transitions.(tr).GFP_NE.rawUsed = data.(tr).NE_trials;
            PopTransitionStats.transitions.(tr).GFP_NE.N       = sum(~isnan(data.(tr).NE_trials),1);
        end

        % =========================
        % GFP ACh
        % =========================
        if isfield(data.(tr),'AChGFP_Mean') && ~isempty(data.(tr).AChGFP_Mean)
            PopTransitionStats.transitions.(tr).GFP_ACh.mean    = data.(tr).AChGFP_Mean;
            PopTransitionStats.transitions.(tr).GFP_ACh.ci95    = data.(tr).AChGFP_yCI95;
            PopTransitionStats.transitions.(tr).GFP_ACh.raw     = data.(tr).ACh_trials_raw_orig;
            PopTransitionStats.transitions.(tr).GFP_ACh.rawUsed = data.(tr).ACh_trials;
            PopTransitionStats.transitions.(tr).GFP_ACh.N       = sum(~isnan(data.(tr).ACh_trials),1);
        end

        % =========================
        % Pupil
        % =========================
        if isfield(data.(tr),'Pupil_Mean') && ~isempty(data.(tr).Pupil_Mean)
            PopTransitionStats.transitions.(tr).Pupil.mean    = data.(tr).Pupil_Mean;
            PopTransitionStats.transitions.(tr).Pupil.ci95    = data.(tr).Pupil_yCI95;
            PopTransitionStats.transitions.(tr).Pupil.raw     = data.(tr).Pupil_trials_raw_orig;
            PopTransitionStats.transitions.(tr).Pupil.rawUsed = data.(tr).Pupil_trials;
            PopTransitionStats.transitions.(tr).Pupil.N       = sum(~isnan(data.(tr).Pupil_trials),1);
        end
    end

    saveDir = [rootFolder delim 'Summary Figures and Structures' delim];
    if ~exist(saveDir,'dir')
        mkdir(saveDir);
    end

    save([saveDir ManipulationType '_PopulationMeanCI_Transition.mat'], 'PopTransitionStats', '-v7.3');
end
%% -------- Figures --------
cbvColor   = [0.6350 0.0780 0.1840];
neColor    = [0.4660 0.6740 0.1880]; % for GRAB NE
% neColor    = [0.53    0.3   0.62]; % for CaMKIIa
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

% ---- Plot each tile (nested functions below see everything) ----
plotOneTile('AWAKEtoNREM', 1, 'Awake to NREM', {[0 0 0],[0.3216 0.7373 0.9216]}, 0);
plotOneTile('NREMtoAWAKE', 2, 'NREM to Awake', {[0.3216 0.7373 0.9216],[0 0 0]}, 1);
plotOneTile('NREMtoREM',   3, 'NREM to REM',   {[0.3216 0.7373 0.9216],[0.9176 0.1412 0.1529]}, 2);
plotOneTile('REMtoAWAKE',  4, 'REM to Awake',  {[0.9176 0.1412 0.1529],[0 0 0]}, 3);

%% save figure(s)
if strcmpi(saveFigs,'y')
    dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    if ~exist(dirpath,'dir'); mkdir(dirpath); end

    if ~isempty(figMain) && isgraphics(figMain)
        idsMain = getFigureAnimalIDs('main', cfg, FPanimalIDs, cbvMode, gfpMode);
        suffixMain = buildAnimalIDSuffix(idsMain);
        saveOne(figMain, [dirpath ManipulationType '_Transition_CBVvsGFP_' legendMode suffixMain]);
    end

    if ~isempty(figCBV_Pupil) && isgraphics(figCBV_Pupil)
        idsCBV_Pupil = getFigureAnimalIDs('cbv_pupil', cfg, FPanimalIDs, cbvMode, gfpMode);
        suffixCBV_Pupil = buildAnimalIDSuffix(idsCBV_Pupil);
        saveOne(figCBV_Pupil, [dirpath ManipulationType '_Transition_CBVvsPupil_' legendMode suffixCBV_Pupil]);
    end

    if ~isempty(figGFP_Pupil) && isgraphics(figGFP_Pupil)
        idsGFP_Pupil = getFigureAnimalIDs('gfp_pupil', cfg, FPanimalIDs, cbvMode, gfpMode);
        suffixGFP_Pupil = buildAnimalIDSuffix(idsGFP_Pupil);
        saveOne(figGFP_Pupil, [dirpath ManipulationType '_Transition_GFPvsPupil_' legendMode suffixGFP_Pupil]);
    end
end

% close figures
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

end % ===== END MAIN FUNCTION =====


%% ====================== SUBFUNCTIONS (NO SCOPE SHARING) ======================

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
            % main handled below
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
    rightName1 = 'CaMKIIa RH';
    rightName2 = 'CaMKIIa LH';
else
    rightName1 = lab.NE;
    rightName2 = lab.ACh;
end

if ~( (plotCBV && (hasCBV_combined || hasCBV_RH || hasCBV_LH)) || (plotGFP && ((drawNE && hasNEGFP) || (drawACh && hasACh))) )
    axis off; title([condName ' (no data)']); return
end

% LEFT: CBV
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

    otherwise % combined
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

% RIGHT: GFP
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

% y-lims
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

% transition bar on LEFT axis
yyaxis left
ylNow = ylim;
baseSpan = ylNow(2)-ylNow(1);
add = HEADROOM*baseSpan;
y_bottom = ylNow(2) - 2*add;
y_top    = ylNow(2) - add;
patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, 'EdgeColor','none','HandleVisibility','off','PickableParts','none');
patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], transColors{2}, 'EdgeColor','none','HandleVisibility','off','PickableParts','none');

% legend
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
    legend boxoff; set(L,'AutoUpdate','off');
end
end

%% ====================== PLOTTING: CBV vs PUPIL (Pupil RIGHT) ======================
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

% ---------------- LEFT: CBV ----------------
yyaxis left
cbvHandles = gobjects(0); cbvNames = {};
cbvLo=[]; cbvHi=[];

switch cbvMode
    case "both"
        if hasCBV_RH
            p = plot(T1, dat.CBV_NE_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
            ci = dat.CBV_NE_Mean + dat.CBV_NE_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColor, ...
                'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles(end+1)=p; cbvNames{end+1}=lab.CBVRH;
            [lo,hi]=boundsFromCI(dat.CBV_NE_Mean, dat.CBV_NE_yCI95); cbvLo(end+1)=lo; cbvHi(end+1)=hi;
        end
        if hasCBV_LH
            cbvColorLH = min(cbvColor + 0.25, 1);
            p = plot(T1, dat.CBV_ACh_Mean, '-', 'color', cbvColorLH, 'LineWidth', 2);
            ci = dat.CBV_ACh_Mean + dat.CBV_ACh_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColorLH, ...
                'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles(end+1)=p; cbvNames{end+1}=lab.CBVLH;
            [lo,hi]=boundsFromCI(dat.CBV_ACh_Mean, dat.CBV_ACh_yCI95); cbvLo(end+1)=lo; cbvHi(end+1)=hi;
        end

    case "ne"
        if hasCBV_RH
            p = plot(T1, dat.CBV_NE_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
            ci = dat.CBV_NE_Mean + dat.CBV_NE_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColor, ...
                'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles=p; cbvNames={lab.CBVRH};
            [lo,hi]=boundsFromCI(dat.CBV_NE_Mean, dat.CBV_NE_yCI95); cbvLo=lo; cbvHi=hi;
        end

    case "ach"
        if hasCBV_LH
            cbvColorLH = min(cbvColor + 0.25, 1);
            p = plot(T1, dat.CBV_ACh_Mean, '-', 'color', cbvColorLH, 'LineWidth', 2);
            ci = dat.CBV_ACh_Mean + dat.CBV_ACh_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColorLH, ...
                'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles=p; cbvNames={lab.CBVLH};
            [lo,hi]=boundsFromCI(dat.CBV_ACh_Mean, dat.CBV_ACh_yCI95); cbvLo=lo; cbvHi=hi;
        end

    otherwise % combined
        if hasCBV_combined
            p = plot(T1, dat.CBV_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
            ci = dat.CBV_Mean + dat.CBV_yCI95;
            patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], cbvColor, ...
                'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
            cbvHandles=p; cbvNames={lab.CBVCombined};
            [lo,hi]=boundsFromCI(dat.CBV_Mean, dat.CBV_yCI95); cbvLo=lo; cbvHi=hi;
        end
end

ylabel('\DeltaF/F CBV (%)');

% Force axis tick/label color to match CBV
axh = gca;
axh.YAxis(1).Color = cbvColor;

% ---------------- RIGHT: Pupil ----------------
yyaxis right
pP = plot(T1, dat.Pupil_Mean, '-', 'color', pupilColor, 'LineWidth', 2);
ciP = dat.Pupil_Mean + dat.Pupil_yCI95;
patch([T1 fliplr(T1)], [ciP(1,:) fliplr(ciP(2,:))], pupilColor, ...
    'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
[pLo,pHi] = boundsFromCI(dat.Pupil_Mean, dat.Pupil_yCI95);
ylabel(lab.Pupil);

% Force axis tick/label color to match Pupil
axh = gca;
axh.YAxis(2).Color = pupilColor;

% ---------------- y-lims ----------------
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

% transition bar on LEFT axis
yyaxis left
ylNow = ylim;
baseSpan = ylNow(2)-ylNow(1);
add = HEADROOM*baseSpan;
y_bottom = ylNow(2) - 2*add;
y_top    = ylNow(2) - add;
patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, ...
    'EdgeColor','none','HandleVisibility','off','PickableParts','none');
patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], transColors{2}, ...
    'EdgeColor','none','HandleVisibility','off','PickableParts','none');

% legend location (shared across all plot types)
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
L=legend(legH,legN,'Location',loc); legend boxoff; set(L,'AutoUpdate','off');
end

%% ====================== PLOTTING: GFP vs PUPIL (Pupil RIGHT) ======================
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

% ---------------- LEFT: GFP ----------------
yyaxis left
gfpHandles=gobjects(0); gfpNames={};
gLo=[]; gHi=[];

if drawNE && hasNEGFP
    p = plot(T1, dat.NEGFP_Mean, '-', 'color', neColor, 'LineWidth', 2);
    ci = dat.NEGFP_Mean + dat.NEGFP_yCI95;
    patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], neColor, ...
        'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
    gfpHandles(end+1)=p; gfpNames{end+1}=leftName1;
    [lo,hi]=boundsFromCI(dat.NEGFP_Mean, dat.NEGFP_yCI95); gLo(end+1)=lo; gHi(end+1)=hi;
end
if drawACh && hasACh
    p = plot(T1, dat.AChGFP_Mean, '-', 'color', achColor, 'LineWidth', 2);
    ci = dat.AChGFP_Mean + dat.AChGFP_yCI95;
    patch([T1 fliplr(T1)], [ci(1,:) fliplr(ci(2,:))], achColor, ...
        'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
    gfpHandles(end+1)=p; gfpNames{end+1}=leftName2;
    [lo,hi]=boundsFromCI(dat.AChGFP_Mean, dat.AChGFP_yCI95); gLo(end+1)=lo; gHi(end+1)=hi;
end
ylabel('\DeltaF/F (%)');

% Force LEFT axis tick/label color to NE GFP color (your request)
axh = gca;
axh.YAxis(1).Color = neColor;

% ---------------- RIGHT: Pupil ----------------
yyaxis right
pP = plot(T1, dat.Pupil_Mean, '-', 'color', pupilColor, 'LineWidth', 2);
ciP = dat.Pupil_Mean + dat.Pupil_yCI95;
patch([T1 fliplr(T1)], [ciP(1,:) fliplr(ciP(2,:))], pupilColor, ...
    'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
[pLo,pHi] = boundsFromCI(dat.Pupil_Mean, dat.Pupil_yCI95);
ylabel(lab.Pupil);

% Force RIGHT axis tick/label color to pupil color
axh = gca;
axh.YAxis(2).Color = pupilColor;

% ---------------- y-lims ----------------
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

% transition bar on LEFT axis
yyaxis left
ylNow = ylim;
baseSpan = ylNow(2)-ylNow(1);
add = HEADROOM*baseSpan;
y_bottom = ylNow(2) - 2*add;
y_top    = ylNow(2) - add;
patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, ...
    'EdgeColor','none','HandleVisibility','off','PickableParts','none');
patch([0 Tmax Tmax 0],   [y_bottom y_bottom y_top y_top], transColors{2}, ...
    'EdgeColor','none','HandleVisibility','off','PickableParts','none');

% legend location (shared across all plot types)
loc = getLegendLocation(cfg, transitionKey, posFlag);
legH=[]; legN={};
for k=1:numel(gfpHandles), legH(end+1)=gfpHandles(k); legN{end+1}=gfpNames{k}; end
legH(end+1)=pP; legN{end+1}=lab.Pupil;
L=legend(legH,legN,'Location',loc); legend boxoff; set(L,'AutoUpdate','off');
end

%% ====================== MEDIAN FILTER HELPERS ======================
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

%% ====================== NEW GROUP HELPERS ======================
function G = normalizeGroupStruct(G)
% Ensure every group field is a cellstr row vector (or empty)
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
% If groupList empty => include by default (current behavior)
if isempty(groupList)
    tf = any(strcmp(animalID, fallbackAll));
else
    tf = any(strcmp(animalID, groupList));
end
end

function ids = getFigureAnimalIDs(figType, cfg, allIDs, cbvMode, gfpMode)
% Returns the animal IDs contributing to a given figure type

allIDs = normalizeIDList(allIDs);

% ---------- CBV contributors ----------
switch lower(char(cbvMode))
    case 'ne'
        cbvIDs = getGroupOrAll(cfg.groups.NE_CBV, allIDs);

    case 'ach'
        cbvIDs = getGroupOrAll(cfg.groups.ACh_CBV, allIDs);

    case 'both'
        cbvNE  = getGroupOrAll(cfg.groups.NE_CBV,  allIDs);
        cbvACh = getGroupOrAll(cfg.groups.ACh_CBV, allIDs);
        cbvIDs = unique([cbvNE, cbvACh], 'stable');

    otherwise % 'combined'
        if ~isempty(cfg.groups.CBV_Comb)
            cbvIDs = getGroupOrAll(cfg.groups.CBV_Comb, allIDs);
        else
            cbvNE  = getGroupOrAll(cfg.groups.NE_CBV,  allIDs);
            cbvACh = getGroupOrAll(cfg.groups.ACh_CBV, allIDs);
            cbvIDs = unique([cbvNE, cbvACh], 'stable');
        end
end

% ---------- GFP contributors ----------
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

% ---------- Pupil contributors ----------
pupilIDs = getGroupOrAll(cfg.groups.Pupil, allIDs);

% ---------- Figure-specific union ----------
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
% If group list is empty, fall back to all IDs
groupList = normalizeIDList(groupList);
allIDs    = normalizeIDList(allIDs);

if isempty(groupList)
    ids = allIDs;
else
    ids = groupList;
end
end

function ids = normalizeIDList(idsIn)
% Convert char/string/cellstr -> row cellstr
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
% Build filename-safe suffix like:
% _Animals_NEACh011_NEACh012_NEACh013

ids = normalizeIDList(ids);

if isempty(ids)
    suffix = '_Animals_None';
    return
end

ids = unique(ids, 'stable');

% sanitize each ID for filename safety
for k = 1:numel(ids)
    ids{k} = regexprep(ids{k}, '[^\w-]', '');
end

suffix = ['_Animals_' strjoin(ids, '_')];
end