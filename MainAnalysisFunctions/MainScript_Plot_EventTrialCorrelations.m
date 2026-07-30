clear; clc;

rootFolder = pwd;
% ,'NEAChGi001','NEAChGi002','NEAChChR2002' 
animalIDs = { ...
    'NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'...
};

% whichCats = {'stim','whisk','movement','optostim'};  % run all 4
whichCats = {'stim'};  
%% -------------------- CONFIG (EDIT THIS) --------------------
cfg = struct();

% --- combine options ---
% Combined CBV = mean(CBV_NE, CBV_ACh) per trial (aligned by min trials)
cfg.combine.useCombinedCBV = false;

% Combined GFP = mean(GFP_NE, GFP_ACh) per trial (aligned by min trials)
cfg.combine.useCombinedGFP = false;   % set false if you don't want GFP_Combined

% --- minimum trials per mouse to compute correlation ---
cfg.minTrialsForMouse = 1;

% --- global defaults (used if you don't specify a specific panel/signal) ---
cfg.defaults.win    = [0 5];     % seconds relative to event onset
cfg.defaults.metric = "auc";    % "auc" or "auc"

% -------------------------------------------------------------------------
% Metrics overrides:
% cfg.metrics.<cat>.<panel>.<signal>.win    = [t0 t1]
% cfg.metrics.<cat>.<panel>.<signal>.metric = "auc" | "auc"
%
% Signals:
%   "CBV_NE","CBV_ACh","GFP_NE","GFP_ACh","Pupil","CBV_Combined","GFP_Combined"
% Panels:
%   stim     : "Contra","Auditory"
%   whisk    : "Whisk_2to5"
%   movement : "Move_2p5to5"
%   optostim : "All","Awake","NREM_nW","NREM_W"
% -------------------------------------------------------------------------

% -------- STIM --------
% Contra
cfg.metrics.stim.Contra.CBV_NE.win    = [5 10];
cfg.metrics.stim.Contra.CBV_NE.metric = "auc";
cfg.metrics.stim.Contra.GFP_NE.win    = [3 8];
cfg.metrics.stim.Contra.GFP_NE.metric = "auc";
cfg.metrics.stim.Contra.CBV_ACh.win    = [0 3];
cfg.metrics.stim.Contra.CBV_ACh.metric = "auc";
cfg.metrics.stim.Contra.GFP_ACh.win    = [0 3];
cfg.metrics.stim.Contra.GFP_ACh.metric = "auc";

cfg.metrics.stim.Contra.Pupil.win     = [0 4];
cfg.metrics.stim.Contra.Pupil.metric  = "auc";

% If using combined signals, you can override them too:
cfg.metrics.stim.Contra.CBV_Combined.win    = [0 5];
cfg.metrics.stim.Contra.CBV_Combined.metric = "auc";
cfg.metrics.stim.Contra.GFP_Combined.win    = [0 5];
cfg.metrics.stim.Contra.GFP_Combined.metric = "auc";

% Ipsi
cfg.metrics.stim.Ipsi.CBV_NE.win    = [4 6];
cfg.metrics.stim.Ipsi.CBV_NE.metric = "auc";
cfg.metrics.stim.Ipsi.GFP_NE.win    = [3 5];
cfg.metrics.stim.Ipsi.GFP_NE.metric = "auc";
cfg.metrics.stim.Ipsi.CBV_ACh.win    = [0 3];
cfg.metrics.stim.Ipsi.CBV_ACh.metric = "auc";
cfg.metrics.stim.Ipsi.GFP_ACh.win    = [0 2];
cfg.metrics.stim.Ipsi.GFP_ACh.metric = "auc";

cfg.metrics.stim.Ipsi.Pupil.win     = [0 3];
cfg.metrics.stim.Ipsi.Pupil.metric  = "auc";

% If using combined signals, you can override them too:
cfg.metrics.stim.Ipsi.CBV_Combined.win    = [0 5];
cfg.metrics.stim.Ipsi.CBV_Combined.metric = "auc";
cfg.metrics.stim.Ipsi.GFP_Combined.win    = [0 5];
cfg.metrics.stim.Ipsi.GFP_Combined.metric = "auc";

% Auditory
cfg.metrics.stim.Auditory.CBV_NE.win    = [4 6];
cfg.metrics.stim.Auditory.CBV_NE.metric = "auc";
cfg.metrics.stim.Auditory.GFP_NE.win    = [3 5];
cfg.metrics.stim.Auditory.GFP_NE.metric = "auc";
cfg.metrics.stim.Auditory.CBV_ACh.win    = [0 3];
cfg.metrics.stim.Auditory.CBV_ACh.metric = "auc";
cfg.metrics.stim.Auditory.GFP_ACh.win    = [0 2];
cfg.metrics.stim.Auditory.GFP_ACh.metric = "auc";

cfg.metrics.stim.Auditory.Pupil.win     = [0 3];
cfg.metrics.stim.Auditory.Pupil.metric  = "auc";

cfg.metrics.stim.Auditory.CBV_Combined.win    = [0 5];
cfg.metrics.stim.Auditory.CBV_Combined.metric = "auc";
cfg.metrics.stim.Auditory.GFP_Combined.win    = [0 5];
cfg.metrics.stim.Auditory.GFP_Combined.metric = "auc";

% -------- WHISK (2–5s) --------
cfg.metrics.whisk.Whisk_2to5.CBV_NE.win    = [0 3];
cfg.metrics.whisk.Whisk_2to5.CBV_NE.metric = "auc";
cfg.metrics.whisk.Whisk_2to5.GFP_NE.win    = [0 5];
cfg.metrics.whisk.Whisk_2to5.GFP_NE.metric = "auc";

cfg.metrics.whisk.Whisk_2to5.CBV_ACh.win    = [0 3];
cfg.metrics.whisk.Whisk_2to5.CBV_ACh.metric = "auc";
cfg.metrics.whisk.Whisk_2to5.GFP_ACh.win    = [0 3];
cfg.metrics.whisk.Whisk_2to5.GFP_ACh.metric = "auc";

cfg.metrics.whisk.Whisk_2to5.Pupil.win     = [0 3];
cfg.metrics.whisk.Whisk_2to5.Pupil.metric  = "auc";

cfg.metrics.whisk.Whisk_2to5.CBV_Combined.win    = [0 5];
cfg.metrics.whisk.Whisk_2to5.CBV_Combined.metric = "auc";
cfg.metrics.whisk.Whisk_2to5.GFP_Combined.win    = [0 5];
cfg.metrics.whisk.Whisk_2to5.GFP_Combined.metric = "auc";

% -------- MOVEMENT (2.5–5s) --------
cfg.metrics.movement.Move_2p5to5.CBV_NE.win    = [3 7];
cfg.metrics.movement.Move_2p5to5.CBV_NE.metric = "auc";
cfg.metrics.movement.Move_2p5to5.GFP_NE.win    = [2 6];
cfg.metrics.movement.Move_2p5to5.GFP_NE.metric = "auc";
cfg.metrics.movement.Move_2p5to5.CBV_ACh.win    = [0 3];
cfg.metrics.movement.Move_2p5to5.CBV_ACh.metric = "auc";
cfg.metrics.movement.Move_2p5to5.GFP_ACh.win    = [0 3];
cfg.metrics.movement.Move_2p5to5.GFP_ACh.metric = "auc";

cfg.metrics.movement.Move_2p5to5.Pupil.win     = [0 3];
cfg.metrics.movement.Move_2p5to5.Pupil.metric  = "auc";

cfg.metrics.movement.Move_2p5to5.CBV_Combined.win    = [0 5];
cfg.metrics.movement.Move_2p5to5.CBV_Combined.metric = "auc";
cfg.metrics.movement.Move_2p5to5.GFP_Combined.win    = [0 5];
cfg.metrics.movement.Move_2p5to5.GFP_Combined.metric = "auc";

% -------- OPTOSTIM sleep categories --------
optoPanels = {'All','Awake','NREM_nW','NREM_W'};
for i = 1:numel(optoPanels)
    P = optoPanels{i};

    % Example: CBV use AUC, GFP/Pupil use mean
    cfg.metrics.optostim.(P).CBV_NE.win     = [3 7];
    cfg.metrics.optostim.(P).CBV_NE.metric  = "auc";
    cfg.metrics.optostim.(P).CBV_ACh.win    = [3 7];
    cfg.metrics.optostim.(P).CBV_ACh.metric = "auc";

    cfg.metrics.optostim.(P).GFP_NE.win     = [2 6];
    cfg.metrics.optostim.(P).GFP_NE.metric  = "auc";
    cfg.metrics.optostim.(P).GFP_ACh.win    = [2 6];
    cfg.metrics.optostim.(P).GFP_ACh.metric = "auc";

    cfg.metrics.optostim.(P).Pupil.win      = [2 6];
    cfg.metrics.optostim.(P).Pupil.metric   = "auc";

    % combined optional
    cfg.metrics.optostim.(P).CBV_Combined.win     = [0 5];
    cfg.metrics.optostim.(P).CBV_Combined.metric  = "auc";
    cfg.metrics.optostim.(P).GFP_Combined.win     = [0 5];
    cfg.metrics.optostim.(P).GFP_Combined.metric  = "auc";
end

cfg.stats.primaryCorr  = "spearman";  % or "pearson"
cfg.stats.useRobustFit = false;        % robust slope/intercept
cfg.stats.useWinsorize = false;        % clip extremes before corr/fit
cfg.stats.winsorPrct   = 5;           % 5th-95th

cfg.stim.onlyPanels = {'Contra'};   % only Contra stim panels
% cfg.stim.onlyPanels = {'Ipsi'};   % only Ipsi
% cfg.stim.onlyPanels = {'Contra','Auditory'}; % etc
cfg.trimNegGFP = true;
cfg.trimNegGFP_threshold = 5;
cfg.trimNegGFP_mode = "either";
%% -------------------- RUN --------------------
Out = Plot_EventTrialCorrelations(whichCats, animalIDs, cfg, ...
    'saveFigs','y', ...
    'rootFolder', rootFolder, ...
    'Fs', 30, ...
    't0', -15, ...
    't1',  15);

disp('Done. Results in Out struct and figures saved (if saveFigs==y).');