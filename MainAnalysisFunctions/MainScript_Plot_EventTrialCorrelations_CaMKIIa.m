clear; clc;

rootFolder = pwd;

animalIDs = { ...
    'NEACh076','NEACh077','NEACh078','NEACh079'...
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
cfg.defaults.metric = "auc";    % "mean" or "auc"

% -------------------------------------------------------------------------
% Metrics overrides:
% cfg.metrics.<cat>.<panel>.<signal>.win    = [t0 t1]
% cfg.metrics.<cat>.<panel>.<signal>.metric = "mean" | "auc"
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
cfg.metrics.stim.Contra.CBV_NE.win    = [1 3];
cfg.metrics.stim.Contra.CBV_NE.metric = "mean";
cfg.metrics.stim.Contra.GFP_NE.win    = [0 2];
cfg.metrics.stim.Contra.GFP_NE.metric = "mean";
cfg.metrics.stim.Contra.CBV_ACh.win    = [1 3];
cfg.metrics.stim.Contra.CBV_ACh.metric = "mean";
cfg.metrics.stim.Contra.GFP_ACh.win    = [0 2];
cfg.metrics.stim.Contra.GFP_ACh.metric = "mean";

cfg.metrics.stim.Contra.Pupil.win     = [0 2];
cfg.metrics.stim.Contra.Pupil.metric  = "mean";

% If using combined signals, you can override them too:
cfg.metrics.stim.Contra.CBV_Combined.win    = [0 5];
cfg.metrics.stim.Contra.CBV_Combined.metric = "mean";
cfg.metrics.stim.Contra.GFP_Combined.win    = [0 5];
cfg.metrics.stim.Contra.GFP_Combined.metric = "mean";

% Auditory
cfg.metrics.stim.Auditory.CBV_NE.win    = [1 3];
cfg.metrics.stim.Auditory.CBV_NE.metric = "mean";
cfg.metrics.stim.Auditory.GFP_NE.win    = [0 2];
cfg.metrics.stim.Auditory.GFP_NE.metric = "mean";
cfg.metrics.stim.Auditory.CBV_ACh.win    = [1 3];
cfg.metrics.stim.Auditory.CBV_ACh.metric = "mean";
cfg.metrics.stim.Auditory.GFP_ACh.win    = [0 2];
cfg.metrics.stim.Auditory.GFP_ACh.metric = "mean";

cfg.metrics.stim.Auditory.Pupil.win     = [0 3];
cfg.metrics.stim.Auditory.Pupil.metric  = "mean";

cfg.metrics.stim.Auditory.CBV_Combined.win    = [0 5];
cfg.metrics.stim.Auditory.CBV_Combined.metric = "mean";
cfg.metrics.stim.Auditory.GFP_Combined.win    = [0 5];
cfg.metrics.stim.Auditory.GFP_Combined.metric = "mean";

% -------- WHISK (2–5s) --------
cfg.metrics.whisk.Whisk_2to5.CBV_NE.win    = [0 3];
cfg.metrics.whisk.Whisk_2to5.CBV_NE.metric = "mean";
cfg.metrics.whisk.Whisk_2to5.GFP_NE.win    = [0 3];
cfg.metrics.whisk.Whisk_2to5.GFP_NE.metric = "mean";

cfg.metrics.whisk.Whisk_2to5.CBV_ACh.win    = [0 3];
cfg.metrics.whisk.Whisk_2to5.CBV_ACh.metric = "mean";
cfg.metrics.whisk.Whisk_2to5.GFP_ACh.win    = [0 3];
cfg.metrics.whisk.Whisk_2to5.GFP_ACh.metric = "mean";

cfg.metrics.whisk.Whisk_2to5.Pupil.win     = [0 3];
cfg.metrics.whisk.Whisk_2to5.Pupil.metric  = "mean";

cfg.metrics.whisk.Whisk_2to5.CBV_Combined.win    = [0 5];
cfg.metrics.whisk.Whisk_2to5.CBV_Combined.metric = "mean";
cfg.metrics.whisk.Whisk_2to5.GFP_Combined.win    = [0 5];
cfg.metrics.whisk.Whisk_2to5.GFP_Combined.metric = "mean";

% -------- MOVEMENT (2.5–5s) --------
cfg.metrics.movement.Move_2p5to5.CBV_NE.win    = [0 3];
cfg.metrics.movement.Move_2p5to5.CBV_NE.metric = "mean";
cfg.metrics.movement.Move_2p5to5.GFP_NE.win    = [0 3];
cfg.metrics.movement.Move_2p5to5.GFP_NE.metric = "mean";
cfg.metrics.movement.Move_2p5to5.CBV_ACh.win    = [0 3];
cfg.metrics.movement.Move_2p5to5.CBV_ACh.metric = "mean";
cfg.metrics.movement.Move_2p5to5.GFP_ACh.win    = [0 3];
cfg.metrics.movement.Move_2p5to5.GFP_ACh.metric = "mean";

cfg.metrics.movement.Move_2p5to5.Pupil.win     = [0 3];
cfg.metrics.movement.Move_2p5to5.Pupil.metric  = "mean";

cfg.metrics.movement.Move_2p5to5.CBV_Combined.win    = [0 5];
cfg.metrics.movement.Move_2p5to5.CBV_Combined.metric = "auc";
cfg.metrics.movement.Move_2p5to5.GFP_Combined.win    = [0 5];
cfg.metrics.movement.Move_2p5to5.GFP_Combined.metric = "mean";

% -------- OPTOSTIM sleep categories --------
optoPanels = {'All','Awake','NREM_nW','NREM_W'};
for i = 1:numel(optoPanels)
    P = optoPanels{i};

    % Example: CBV use AUC, GFP/Pupil use mean
    cfg.metrics.optostim.(P).CBV_NE.win     = [3 7];
    cfg.metrics.optostim.(P).CBV_NE.metric  = "mean";
    cfg.metrics.optostim.(P).CBV_ACh.win    = [3 7];
    cfg.metrics.optostim.(P).CBV_ACh.metric = "mean";

    cfg.metrics.optostim.(P).GFP_NE.win     = [2 6];
    cfg.metrics.optostim.(P).GFP_NE.metric  = "mean";
    cfg.metrics.optostim.(P).GFP_ACh.win    = [2 6];
    cfg.metrics.optostim.(P).GFP_ACh.metric = "mean";

    cfg.metrics.optostim.(P).Pupil.win      = [2 6];
    cfg.metrics.optostim.(P).Pupil.metric   = "mean";

    % combined optional
    cfg.metrics.optostim.(P).CBV_Combined.win     = [0 5];
    cfg.metrics.optostim.(P).CBV_Combined.metric  = "auc";
    cfg.metrics.optostim.(P).GFP_Combined.win     = [0 5];
    cfg.metrics.optostim.(P).GFP_Combined.metric  = "mean";
end

%% -------------------- RUN --------------------
Out = Plot_EventTrialCorrelations(whichCats, animalIDs, cfg, ...
    'saveFigs','y', ...
    'rootFolder', rootFolder, ...
    'Fs', 30, ...
    't0', -15, ...
    't1',  15);

disp('Done. Results in Out struct and figures saved (if saveFigs==y).');