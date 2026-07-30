%% ===============================================================
% Onset-preserved hemodynamic correction with onset search in 10–25 s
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
fs = 30;                           % Hz
tG = (0:length(GFP)-1)/fs;
tC = (0:length(GCaMP)-1)/fs;

% time windows for linear fits on GFP↔CBV
seg1 = [0 10];                     % early fit window (s)
seg2 = [13 20];                    % late  fit window  (s)

% adaptive blend hyperparams
k1 = 1.0;                          % weight on CBV amplitude
k2 = 0.5;                          % weight on -d(CBV)/dt
smooth_win = max(3, round(0.15*fs));

% onset detection window (your request)
onset_search = [12 16];            % seconds
baseline_sec = 2.0;                % use 2 s **before 10 s** for baseline stats
z_thr = 2.0;                       % z-score threshold in window
dthr  = 0.5;                       % derivative threshold (a.u./s)
sustain_samples = round(0.10*fs);  % 100 ms sustain
ramp_sec = 0.10;                   % ramp after onset

%% --- 1) Time-segmented models on GFP↔CBV ---
idx1 = tG >= seg1(1) & tG < seg1(2);
idx2 = tG >= seg2(1) & tG < seg2(2);

mdl_early = fitlm(CBV_GFP(idx1), GFP(idx1));
mdl_late  = fitlm(CBV_GFP(idx2), GFP(idx2));

a_e = mdl_early.Coefficients.Estimate(2); b_e = mdl_early.Coefficients.Estimate(1);
a_l = mdl_late.Coefficients.Estimate(2);  b_l = mdl_late.Coefficients.Estimate(1);

fprintf('Early [%.1f–%.1f s]:  GFP = %.4f*CBV + %.4f (R^2=%.3f)\n', seg1(1), seg1(2), a_e, b_e, mdl_early.Rsquared.Ordinary);
fprintf('Late  [%.1f–%.1f s]:  GFP = %.4f*CBV + %.4f (R^2=%.3f)\n', seg2(1), seg2(2), a_l, b_l, mdl_late.Rsquared.Ordinary);

%% --- 2) Adaptive blend weights from CBV_GCaMP dynamics ---
CBV_s = movmean(CBV_GCaMP, smooth_win);
dCBV  = [0; diff(CBV_s)] * fs;

amp_z   = (CBV_s - mean(CBV_s)) / max(eps, std(CBV_s));
negdz   = max(0, -dCBV);
negdz_z = (negdz - mean(negdz)) / max(eps, std(negdz));

w_late  = 1 ./ (1 + exp(-(k1*amp_z + k2*negdz_z)));
w_early = 1 - w_late;

% artifact predictions over full trace
A_early = a_e*CBV_GCaMP + b_e;
A_late  = a_l*CBV_GCaMP + b_l;
Artifact_blend = w_early .* A_early + w_late .* A_late;

%% --- 3) Onset detection constrained to 10–25 s window ---
% indices for search window
iw = find(tC >= onset_search(1) & tC <= onset_search(2));
if isempty(iw), error('Onset search window has no samples.'); end

% baseline window is the 2 s before onset_search(1), if available
b0 = max(1, find(tC >= (onset_search(1)-baseline_sec), 1, 'first'));
b1 = max(1, find(tC <  onset_search(1), 1, 'last'));
if isempty(b1) || b1 <= b0
    % fallback: use first 2 s of data
    b0 = 1; b1 = min(length(GCaMP), round(baseline_sec*fs));
end
mu0 = mean(GCaMP(b0:b1));
sd0 = std(GCaMP(b0:b1));  sd0 = max(sd0, eps);

% z-score and derivative computed on full trace (then restricted to window)
zG  = (GCaMP - mu0) / sd0;
dGC = [0; diff(movmean(GCaMP, max(3,round(0.05*fs))))] * fs;

% find first sustained crossing inside 10–25 s
cand = iw(zG(iw) > z_thr & dGC(iw) > dthr);
on_ix = iw(1);  % default to window start
if ~isempty(cand)
    % require sustain
    ok = false;
    for jj = 1:numel(cand)
        ix = cand(jj);
        iend = min(ix + sustain_samples, length(GCaMP));
        if all(zG(ix:iend) > z_thr) && all(dGC(ix:iend) > 0)
            on_ix = ix; ok = true; break;
        end
    end
    if ~ok
        on_ix = cand(1); % fallback to first crossing
    end
else
    % final fallback: max slope point within window
    [~,kmax] = max(dGC(iw));
    on_ix = iw(kmax);
end
t_on = (on_ix-1)/fs;
fprintf('Detected onset (constrained to %.1f–%.1f s): t = %.3f s (idx %d)\n', onset_search(1), onset_search(2), t_on, on_ix);

%% --- 4) Onset-aware ramp and onset-safe subtraction ---
ramp_samples = max(1, round(ramp_sec*fs));
r = zeros(size(GCaMP));
if on_ix + ramp_samples <= length(GCaMP)
    rr = 0.5*(1 - cos(pi*(0:ramp_samples)/ramp_samples)); % half-cosine
    r(on_ix:on_ix+ramp_samples) = rr;
    r(on_ix + ramp_samples + 1:end) = 1;
else
    r(on_ix:end) = linspace(0,1,length(GCaMP)-on_ix+1);
end

% slope-only near onset to avoid baseline shift
A_early_slopeOnly = a_e * CBV_GCaMP;  % no intercept near onset

Artifact_onset_safe = r .* Artifact_blend + (1 - r) .* A_early_slopeOnly;

% corrected signal before anchoring
GCaMP_corr_pre = GCaMP - Artifact_onset_safe;

% anchor amplitude at onset: corrected(onset) == raw(onset)
offset = GCaMP_corr_pre(on_ix) - GCaMP(on_ix);
GCaMP_corr = GCaMP_corr_pre - offset;

%% --- Plots (axis square + same-axis overlays) ---
rescale_to = @(x, ref) ((x - min(x)) / max(eps,(max(x)-min(x))) * ...
                        (max(ref)-min(ref)) + min(ref));
CBV_GFP_vis   = rescale_to(CBV_GFP, GFP);
CBV_GCaMP_vis = rescale_to(CBV_GCaMP, GCaMP);

% scatter with early/late fit lines (training windows)
xg = linspace(min(CBV_GFP), max(CBV_GFP), 200)';
figure('Name','CBV vs GFP: early/late fits','Position',[60 60 680 620]);
hold on; axis square;
scatter(CBV_GFP(tG>=seg1(1) & tG<seg1(2)), GFP(tG>=seg1(1) & tG<seg1(2)), 15, [0 0.6 1], 'filled');
scatter(CBV_GFP(tG>=seg2(1) & tG<seg2(2)), GFP(tG>=seg2(1) & tG<seg2(2)), 15, [1 0.5 0], 'filled');
plot(xg, a_e*xg + b_e, 'b-', 'LineWidth',2);
plot(xg, a_l*xg + b_l, 'r-', 'LineWidth',2);
xlabel('CBV'); ylabel('GFP'); title('Time-segmented linear models');
legend('Early window','Late window','Early fit','Late fit','Location','best'); grid on;

% final GCaMP correction plot
figure('Name','GCaMP correction (onset constrained to 10–25 s)','Position',[800 80 980 420]);
hold on; axis square;
plot(tC, GCaMP, 'Color',[0.2 0.8 0.2], 'LineWidth',1.3);
plot(tC, CBV_GCaMP_vis, 'Color',[0.9 0.2 0.2], 'LineWidth',1.0);
plot(tC, GCaMP - (w_early.*A_early + w_late.*A_late), 'k--', 'LineWidth',1.1); % blended (no onset safeguard)
plot(tC, GCaMP_corr, 'k', 'LineWidth',1.9);                                   % onset-preserved correction
xline(t_on,'b:','Onset','LineWidth',1.2);
xlabel('Time (s)'); ylabel('a.u.');
legend('GCaMP (measured)','CBV (scaled)','Blended (no onset guard)','Corrected (onset-preserved)','Location','best');
title('Onset-preserved hemodynamic correction (onset forced to 10–25 s)');

% (optional) show ramp and weights
figure('Name','Weights & ramp','Position',[800 540 980 320]);
hold on; axis square;
plot(tC, w_early, 'b', 'LineWidth',1.2);
plot(tC, w_late,  'r', 'LineWidth',1.2);
plot(tC, r, 'k', 'LineWidth',1.6);
xlabel('Time (s)'); ylabel('weight');
legend('w_{early}(t)','w_{late}(t)','onset ramp r(t)','Location','best');
title('Adaptive blend and onset ramp');
