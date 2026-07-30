% ========================================================================
% Plot variable-length RAW traces aligned to the END, with TIME axis (Fs=30)
% Top row: GFP (P_NE, P_ACh)   -> SleepData.Manual.NREM.data.GFP
% Bottom row: CBV (P_NE, P_ACh)-> SleepData.Manual.NREM.data.CBV
%
% - Each trace is END-aligned (NaNs padded in FRONT).
% - Mean is computed with NaN-robust nanmean across timepoints.
% - X-axis is time (seconds) using Fs = 30 Hz.
% ========================================================================
clc; close all
Fs = 30;                     % Hz (sampling rate)
useMedFilt = true;           % median filter each trace before plotting/averaging
medWin     = 15;             % samples; forced odd
plotSEM    = false;          % optional +/- SEM dashed lines

% enforce odd window
medWin = round(medWin);
if mod(medWin,2)==0
    medWin = medWin + 1;
end

% -------------------- grab signals --------------------
% GFP
GNE  = SleepData.Manual.NREM.data.GFP.P_NE(:,1);    % cell array of vectors
GACh = SleepData.Manual.NREM.data.GFP.P_ACh(:,1);   % cell array of vectors

% CBV
CNE  = SleepData.Manual.NREM.data.CBV.P_NE(:,1);    % cell array of vectors
CACh = SleepData.Manual.NREM.data.CBV.P_ACh(:,1);   % cell array of vectors

% -------------------- preprocessing --------------------
if useMedFilt
    fTrace = @(x) medfilt1(double(x(:))', medWin, 'truncate');
else
    fTrace = @(x) double(x(:))';
end

GNEf  = cellfun(@(x) fTrace(x), GNE,  'UniformOutput', false);
GAChf = cellfun(@(x) fTrace(x), GACh, 'UniformOutput', false);
CNEf  = cellfun(@(x) fTrace(x), CNE,  'UniformOutput', false);
CAChf = cellfun(@(x) fTrace(x), CACh, 'UniformOutput', false);

% -------------------- helper: stack RIGHT-aligned (NaNs in front) --------------------
stackRight = @(cellVecs) cell2mat( cellfun(@(x) ...
    padarray(double(x(:))', [0, max(cellfun(@numel,cellVecs)) - numel(x)], NaN, 'pre'), ...
    cellVecs, 'UniformOutput', false) );

% -------------------- build matrices + means --------------------
M_GNE  = stackRight(GNEf);   mu_GNE  = nanmean(M_GNE,  1);
M_GACh = stackRight(GAChf);  mu_GACh = nanmean(M_GACh, 1);

M_CNE  = stackRight(CNEf);   mu_CNE  = nanmean(M_CNE,  1);
M_CACh = stackRight(CAChf);  mu_CACh = nanmean(M_CACh, 1);

% SEM (optional)
if plotSEM
    N = sum(isfinite(M_GNE),1);  sem_GNE  = nanstd(M_GNE,0,1)./sqrt(max(N,1));
    N = sum(isfinite(M_GACh),1); sem_GACh = nanstd(M_GACh,0,1)./sqrt(max(N,1));
    N = sum(isfinite(M_CNE),1);  sem_CNE  = nanstd(M_CNE,0,1)./sqrt(max(N,1));
    N = sum(isfinite(M_CACh),1); sem_CACh = nanstd(M_CACh,0,1)./sqrt(max(N,1));
end

% -------------------- time vectors (END-aligned) --------------------
% Since traces are END-aligned, define time so that t=0 at the END.
t_GNE  = ((1:size(M_GNE,2))  - size(M_GNE,2))  / Fs;   % ends at 0
t_GACh = ((1:size(M_GACh,2)) - size(M_GACh,2)) / Fs;

t_CNE  = ((1:size(M_CNE,2))  - size(M_CNE,2))  / Fs;
t_CACh = ((1:size(M_CACh,2)) - size(M_CACh,2)) / Fs;

% -------------------- plot --------------------
figure('Color','w');

% ========== (1,1) GFP P_NE (end-aligned) ==========
subplot(2,2,1); hold on
maxLen = max(cellfun(@numel, GNEf));
t = ((1:maxLen) - maxLen) / Fs;
for k = 1:numel(GNEf)
    x = GNEf{k};
    n = numel(x);
    idx = (maxLen - n + 1):maxLen;          % end-aligned indices
    plot(t(idx), x, 'Color', [0.4660 0.6740 0.1880]);   % NE-ish
end
plot(t_GNE, mu_GNE, 'k', 'LineWidth', 3);
if plotSEM
    plot(t_GNE, mu_GNE + sem_GNE, 'k--'); plot(t_GNE, mu_GNE - sem_GNE, 'k--');
end
title('GFP (P\_NE) — end-aligned');
ylabel('\DeltaF/F (%)'); xlabel('Time (s) (end = 0)');
box off
axis square
% ========== (1,2) GFP P_ACh (end-aligned) ==========
subplot(2,2,2); hold on
maxLen = max(cellfun(@numel, GAChf));
t = ((1:maxLen) - maxLen) / Fs;
for k = 1:numel(GAChf)
    x = GAChf{k};
    n = numel(x);
    idx = (maxLen - n + 1):maxLen;
    plot(t(idx), x, 'Color', [0 0.4470 0.7410]);        % ACh-ish
end
plot(t_GACh, mu_GACh, 'k', 'LineWidth', 3);
if plotSEM
    plot(t_GACh, mu_GACh + sem_GACh, 'k--'); plot(t_GACh, mu_GACh - sem_GACh, 'k--');
end
title('GFP (P\_ACh) — end-aligned');
ylabel('\DeltaF/F (%)'); xlabel('Time (s) (end = 0)');
box off
axis square
% ========== (2,1) CBV P_NE (end-aligned) ==========
subplot(2,2,3); hold on
maxLen = max(cellfun(@numel, CNEf));
t = ((1:maxLen) - maxLen) / Fs;
for k = 1:numel(CNEf)
    x = CNEf{k};
    n = numel(x);
    idx = (maxLen - n + 1):maxLen;
    plot(t(idx), x, 'r');
end
plot(t_CNE, mu_CNE, 'k', 'LineWidth', 3);
if plotSEM
    plot(t_CNE, mu_CNE + sem_CNE, 'k--'); plot(t_CNE, mu_CNE - sem_CNE, 'k--');
end
title('CBV (P\_NE) — end-aligned');
ylabel('\DeltaF/F (%)'); xlabel('Time (s) (end = 0)');
box off
axis square
% ========== (2,2) CBV P_ACh (end-aligned) ==========
subplot(2,2,4); hold on
maxLen = max(cellfun(@numel, CAChf));
t = ((1:maxLen) - maxLen) / Fs;
for k = 1:numel(CAChf)
    x = CAChf{k};
    n = numel(x);
    idx = (maxLen - n + 1):maxLen;
    plot(t(idx), x, 'm');
end
plot(t_CACh, mu_CACh, 'k', 'LineWidth', 3);
if plotSEM
    plot(t_CACh, mu_CACh + sem_CACh, 'k--'); plot(t_CACh, mu_CACh - sem_CACh, 'k--');
end
title('CBV (P\_ACh) — end-aligned');
ylabel('\DeltaF/F (%)'); xlabel('Time (s) (end = 0)');
box off
axis square