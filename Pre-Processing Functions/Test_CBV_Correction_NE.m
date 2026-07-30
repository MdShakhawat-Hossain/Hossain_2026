%% ===============================================================
% State-dependent robust GLM (early & late) with deterministic blend
% Onset preserved by construction (no onset searching)
% ===============================================================
clear; clc;

%% --- Load data ---
load('Whisk_GFP_Data.mat');  
load('WhiskData.mat');     



GFP       = Whisk_GFP_Data.ShortWhisks.GFP.GFP(:);
CBV_GFP   = Whisk_GFP_Data.ShortWhisks.CBV.CBV(:);
GCaMP     = WhiskData.Whisk_CaMk(:);
CBV_GCaMP = WhiskData.Whisk_CaMk_CBV(:);

%% --- Parameters ---
fs             = 30;        % Hz
tG             = (0:length(GFP)-1)/fs;
tC             = (0:length(GCaMP)-1)/fs;

% Fixed training windows for state-dependent GLMs (seconds)
win_early      = [0 10];
win_late       = [13 22];

% Known stimulus start (no search) and baseline window BEFORE it
stim_start_sec = 13.0;      % set to your known whisk onset
baseline_pre   = 2.0;       % seconds before stim_start used for referencing

% Derivative smoothing (physiological scale ~100 ms)
d_smooth_sec   = 0.10;      % seconds
dwin           = max(3, round(d_smooth_sec*fs));

% Blending weights (deterministic, from CBV features only)
k1 = 1.0;   % weight on CBV amplitude (z-scored)
k2 = 0.0015;   % weight on -dCBV (post-peak descent, z-scored)
blend_smooth = max(3, round(0.15*fs));  % smoothing for CBV used in slope

%% --- Precompute derivatives (smoothed) ---
CBV_GFP_s   = movmean(CBV_GFP,   dwin);
CBV_GCaMP_s = movmean(CBV_GCaMP, dwin);
dCBV_GFP    = [0; diff(CBV_GFP_s)]   * fs;
dCBV_GCaMP  = [0; diff(CBV_GCaMP_s)] * fs;

%% --- Helper: robust GLM fit (IRLS; Huber) ---
robust_glm = @(x1, x2, y) deal( ...
    robustfit([x1, x2], y) ... % returns [intercept; beta1; beta2]
);

%% --- 1) Train EARLY & LATE robust GLMs on GFP ---
idxE = tG >= win_early(1) & tG < win_early(2);
idxL = tG >= win_late(1)  & tG < win_late(2);

if ~any(idxE) || ~any(idxL)
    error('Training windows contain no samples. Check fs and window definitions.');
end

% Early
be = robust_glm(CBV_GFP(idxE), dCBV_GFP(idxE), GFP(idxE));
b_e = be(1); a_e = be(2); c_e = be(3);

% Late
bl = robust_glm(CBV_GFP(idxL), dCBV_GFP(idxL), GFP(idxL));
b_l = bl(1); a_l = bl(2); c_l = bl(3);

% Sanity on GFP fits (full-trace projections)
GFP_fit_E = a_e*CBV_GFP + c_e*dCBV_GFP + b_e;
GFP_fit_L = a_l*CBV_GFP + c_l*dCBV_GFP + b_l;

fprintf('EARLY  GFP ~ %.4f*CBV + %.4f*dCBV + %.4f\n', a_e, c_e, b_e);
fprintf('LATE   GFP ~ %.4f*CBV + %.4f*dCBV + %.4f\n', a_l, c_l, b_l);

%% --- 2) Deterministic blend weights from CBV features (GCaMP channel) ---
CBV_s = movmean(CBV_GCaMP, blend_smooth);
dCBV  = [0; diff(CBV_s)] * fs;

% z-scores
amp_z   = (CBV_s - mean(CBV_s)) / max(eps, std(CBV_s));
negdz   = max(0, -dCBV);
negdz_z = (negdz - mean(negdz)) / max(eps, std(negdz));

% Logistic weights in [0,1]
w_late  = 1 ./ (1 + exp(-(k1*amp_z + k2*negdz_z)));
w_early = 1 - w_late;

%% --- 3) Onset-preserving baseline referencing (no searching) ---
% Baseline indices BEFORE stim_start_sec
idx_base = tC >= (stim_start_sec - baseline_pre) & tC < stim_start_sec;
if ~any(idx_base)
    warning('Baseline window empty; using first %.1f s as baseline.', baseline_pre);
    idx_base = 1 : min(round(baseline_pre*fs), length(GCaMP));
end

CBV0   = mean(CBV_GCaMP(idx_base));
dCBV0  = mean(dCBV_GCaMP(idx_base));

% Index nearest to the known stimulus start time
[~, on_ix] = min(abs(tC - stim_start_sec));

%% --- 4) Build artifact regressor for GCaMP (state-dependent GLM inside the model) ---
% Baseline-referenced features
X1 = (CBV_GCaMP - CBV0);
X2 = (dCBV_GCaMP - dCBV0);

% State-dependent coefficients (convex combo of early/late)
Acoef = w_early .* a_e + w_late .* a_l;   % time-varying a(t)
Ccoef = w_early .* c_e + w_late .* c_l;   % time-varying c(t)

% Artifact before onset-preserving shift
Artifact_rel = Acoef .* X1 + Ccoef .* X2;

% Enforce Artifact=0 exactly at stim_start_sec (onset preserved by construction)
Artifact_gc  = Artifact_rel - Artifact_rel(on_ix);

%% --- 5) Fit a single post-stimulus gain g (channel scaling), cannot shift onset ---
X_post = Artifact_gc(on_ix:end);
y_post = GCaMP(on_ix:end);
if sum(X_post.^2) > eps
    g = (X_post' * y_post) / (X_post' * X_post);
else
    g = 0;
end
fprintf('Post-stimulus gain g = %.3f\n', g);

% Correct GCaMP
GCaMP_corr = GCaMP - g * Artifact_gc;

%% --- 6) Plots (axis square, single-axis overlays) ---
rescale_to = @(x, ref) ((x - min(x)) / max(eps,(max(x)-min(x))) * (max(ref)-min(ref)) + min(ref));

% GFP visualization: measured, CBV, early & late projections
figure('Name','GFP projections of early/late GLMs','Position',[80 80 980 360]);
hold on; axis square;
plot(tG, GFP, 'Color',[0.2 0.8 0.2], 'LineWidth',1.2);
plot(tG, rescale_to(CBV_GFP, GFP), 'Color',[0.9 0.2 0.2], 'LineWidth',1.0);
plot(tG, GFP_fit_E, 'b--', 'LineWidth',1.2);
plot(tG, GFP_fit_L, 'r--', 'LineWidth',1.2);
xlabel('Time (s)'); ylabel('a.u.');
legend('GFP (measured)','CBV (scaled)','Early GLM projection','Late GLM projection','Location','best');
title('Robust GLMs trained on GFP: early (0–10 s) vs late (10–25 s)');

% GCaMP correction plot
figure('Name','GCaMP correction (state-dependent GLM, onset preserved)','Position',[80 480 980 380]);
hold on; axis square;
plot(tC, GCaMP, 'Color',[0.2 0.8 0.2], 'LineWidth',1.3);
plot(tC, rescale_to(CBV_GCaMP, GCaMP), 'Color',[0.9 0.2 0.2], 'LineWidth',1.0);
plot(tC, GCaMP_corr, 'k', 'LineWidth',1.8);
xline(stim_start_sec, 'b:', 'Stim start', 'LineWidth',1.2);
xlabel('Time (s)'); ylabel('a.u.');
legend('GCaMP (measured)','CBV (scaled)','GCaMP corrected','Location','best');
title(sprintf('State-dependent GLM (g=%.3f) with onset preserved at %.1f s', g, stim_start_sec));

% Optional: visualize weights
figure('Name','Blend weights (deterministic)','Position',[1100 80 520 300]);
hold on; axis square;
plot(tC, w_early, 'b', 'LineWidth',1.4);
plot(tC, w_late,  'r', 'LineWidth',1.4);
xlabel('Time (s)'); ylabel('weight');
legend('w_{early}(t)','w_{late}(t)','Location','best');
title('Deterministic blend from CBV amplitude & post-peak slope');

%% --- 7) Quick checks ---
fprintf('Artifact at stim start (%.2f s): %.5f (should be 0)\n', stim_start_sec, Artifact_gc(on_ix));
fprintf('Std raw: %.4f | Std corrected: %.4f | Corr(raw, corrected): %.3f\n', ...
    std(GCaMP), std(GCaMP_corr), corr(GCaMP, GCaMP_corr, 'rows','complete'));
