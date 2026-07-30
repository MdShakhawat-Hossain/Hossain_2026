% ========================================================================
% NEW FIGURE: End-aligned traces, but ONLY keep timepoints where
%            CBV P_NE > 0 (per-trial mask). Everything else -> NaN.
%
% Screening rule:
%   - Build mask from CBV P_NE for each trial: mask = (CBV_PNE > 0)
%   - Apply SAME trial mask to ALL other signals for that same trial number
%     (GFP P_NE, GFP P_ACh, CBV P_ACh), END-ALIGNED for length mismatches.
%
% Plot:
%   Top row: GFP (P_NE, P_ACh) end-aligned, masked by CBV P_NE > 0
%   Bottom row: CBV (P_NE, P_ACh) end-aligned, masked by CBV P_NE > 0
%
% X-axis is TIME (s) at Fs = 30 Hz, with t=0 at the END.
% ========================================================================

Fs = 30;                     % Hz
useMedFilt = true;
medWin     = 15;             % samples (forced odd)
plotSEM    = false;          % optional +/- SEM lines

% enforce odd window
medWin = round(medWin);
if mod(medWin,2)==0
    medWin = medWin + 1;
end

% -------------------- pull groups (cells of vectors) --------------------
% GFP
GNE  = SleepData.Manual.NREM.data.GFP.P_NE(:,1);
GACh = SleepData.Manual.NREM.data.GFP.P_ACh(:,1);

% CBV
CNE  = SleepData.Manual.NREM.data.CBV.P_NE(:,1);     % <-- mask source
CACh = SleepData.Manual.NREM.data.CBV.P_ACh(:,1);

% -------------------- preprocessing (optional median filter) --------------------
if useMedFilt
    fTrace = @(x) medfilt1(double(x(:))', medWin, 'truncate');
else
    fTrace = @(x) double(x(:))';
end

GNEf  = cellfun(@(x) fTrace(x), GNE,  'UniformOutput', false);
GAChf = cellfun(@(x) fTrace(x), GACh, 'UniformOutput', false);
CNEf  = cellfun(@(x) fTrace(x), CNE,  'UniformOutput', false);
CAChf = cellfun(@(x) fTrace(x), CACh, 'UniformOutput', false);

% -------------------- apply CBV(P_NE)>0 mask per-trial to EVERYTHING --------------------
nTrials = numel(CNEf);   % "use trial numbers from CBV P_NE" -> drive by this list

GNE_keep  = cell(nTrials,1);
GACh_keep = cell(nTrials,1);
CNE_keep  = cell(nTrials,1);
CACh_keep = cell(nTrials,1);

for k = 1:nTrials
    cbv = CNEf{k};
    if isempty(cbv)
        % if CBV trial missing, keep empty for all
        GNE_keep{k}  = [];
        GACh_keep{k} = [];
        CNE_keep{k}  = [];
        CACh_keep{k} = [];
        continue
    end

    % mask from CBV P_NE
    mask = (cbv > 0);

    % CBV P_NE itself: discard <=0
    cbvMasked = cbv;
    cbvMasked(~mask) = NaN;
    CNE_keep{k} = cbvMasked;

    % Apply same trial mask to other signals (end-aligned)
    % If a modality has fewer trials than CBV list, treat as empty.
    if k <= numel(GNEf),  GNE_keep{k}  = applyMaskEndAligned(mask, GNEf{k});  else, GNE_keep{k}  = []; end
    if k <= numel(GAChf), GACh_keep{k} = applyMaskEndAligned(mask, GAChf{k}); else, GACh_keep{k} = []; end
    if k <= numel(CAChf), CACh_keep{k} = applyMaskEndAligned(mask, CAChf{k}); else, CACh_keep{k} = []; end
end

% -------------------- helper: stack RIGHT-aligned (NaNs in front) --------------------
stackRight = @(cellVecs) cell2mat( cellfun(@(x) ...
    padarray(double(x(:))', [0, max(cellfun(@numel,cellVecs)) - numel(x)], NaN, 'pre'), ...
    cellVecs, 'UniformOutput', false) );

% Remove empties safely (keep indices consistent only for stacking)
GNE_keep  = GNE_keep(~cellfun(@isempty,GNE_keep));
GACh_keep = GACh_keep(~cellfun(@isempty,GACh_keep));
CNE_keep  = CNE_keep(~cellfun(@isempty,CNE_keep));
CACh_keep = CACh_keep(~cellfun(@isempty,CACh_keep));

% -------------------- build matrices + means --------------------
M_GNE  = stackRight(GNE_keep);   mu_GNE  = nanmean(M_GNE,  1);
M_GACh = stackRight(GACh_keep);  mu_GACh = nanmean(M_GACh, 1);

M_CNE  = stackRight(CNE_keep);   mu_CNE  = nanmean(M_CNE,  1);
M_CACh = stackRight(CACh_keep);  mu_CACh = nanmean(M_CACh, 1);

% SEM (optional)
if plotSEM
    N = sum(isfinite(M_GNE),1);  sem_GNE  = nanstd(M_GNE,0,1)./sqrt(max(N,1));
    N = sum(isfinite(M_GACh),1); sem_GACh = nanstd(M_GACh,0,1)./sqrt(max(N,1));
    N = sum(isfinite(M_CNE),1);  sem_CNE  = nanstd(M_CNE,0,1)./sqrt(max(N,1));
    N = sum(isfinite(M_CACh),1); sem_CACh = nanstd(M_CACh,0,1)./sqrt(max(N,1));
end

% -------------------- time vectors (end-aligned; t=0 at end) --------------------
t_GNE  = ((1:size(M_GNE,2))  - size(M_GNE,2))  / Fs;
t_GACh = ((1:size(M_GACh,2)) - size(M_GACh,2)) / Fs;
t_CNE  = ((1:size(M_CNE,2))  - size(M_CNE,2))  / Fs;
t_CACh = ((1:size(M_CACh,2)) - size(M_CACh,2)) / Fs;

% -------------------- plot NEW masked figure --------------------
figure('Color','w','Name','Masked: keep only where CBV(P_NE) > 0 (end-aligned)');

% (1,1) GFP P_NE masked
subplot(2,2,1); hold on
maxLen = max(cellfun(@numel, GNE_keep));
t = ((1:maxLen) - maxLen) / Fs;
for k = 1:numel(GNE_keep)
    x = GNE_keep{k};
    n = numel(x);
    idx = (maxLen - n + 1):maxLen;
    plot(t(idx), x, 'Color', [0.4660 0.6740 0.1880]); % NE-ish
end
plot(t_GNE, mu_GNE, 'k', 'LineWidth', 3);
if plotSEM
    plot(t_GNE, mu_GNE + sem_GNE, 'k--'); plot(t_GNE, mu_GNE - sem_GNE, 'k--');
end
title('GFP (P\_NE) masked by CBV(P\_NE)>0');
ylabel('\DeltaF/F (%)'); xlabel('Time (s) (end = 0)');
box off

% (1,2) GFP P_ACh masked
subplot(2,2,2); hold on
maxLen = max(cellfun(@numel, GACh_keep));
t = ((1:maxLen) - maxLen) / Fs;
for k = 1:numel(GACh_keep)
    x = GACh_keep{k};
    n = numel(x);
    idx = (maxLen - n + 1):maxLen;
    plot(t(idx), x, 'Color', [0 0.4470 0.7410]); % ACh-ish
end
plot(t_GACh, mu_GACh, 'k', 'LineWidth', 3);
if plotSEM
    plot(t_GACh, mu_GACh + sem_GACh, 'k--'); plot(t_GACh, mu_GACh - sem_GACh, 'k--');
end
title('GFP (P\_ACh) masked by CBV(P\_NE)>0');
ylabel('\DeltaF/F (%)'); xlabel('Time (s) (end = 0)');
box off

% (2,1) CBV P_NE masked (this is the mask source)
subplot(2,2,3); hold on
maxLen = max(cellfun(@numel, CNE_keep));
t = ((1:maxLen) - maxLen) / Fs;
for k = 1:numel(CNE_keep)
    x = CNE_keep{k};
    n = numel(x);
    idx = (maxLen - n + 1):maxLen;
    plot(t(idx), x, 'r');
end
plot(t_CNE, mu_CNE, 'k', 'LineWidth', 3);
if plotSEM
    plot(t_CNE, mu_CNE + sem_CNE, 'k--'); plot(t_CNE, mu_CNE - sem_CNE, 'k--');
end
title('CBV (P\_NE) KEEP ONLY > 0 (mask source)');
ylabel('\DeltaF/F (%)'); xlabel('Time (s) (end = 0)');
box off

% (2,2) CBV P_ACh masked (by CBV P_NE mask)
subplot(2,2,4); hold on
maxLen = max(cellfun(@numel, CACh_keep));
t = ((1:maxLen) - maxLen) / Fs;
for k = 1:numel(CACh_keep)
    x = CACh_keep{k};
    n = numel(x);
    idx = (maxLen - n + 1):maxLen;
    plot(t(idx), x, 'm');
end
plot(t_CACh, mu_CACh, 'k', 'LineWidth', 3);
if plotSEM
    plot(t_CACh, mu_CACh + sem_CACh, 'k--'); plot(t_CACh, mu_CACh - sem_CACh, 'k--');
end
title('CBV (P\_ACh) masked by CBV(P\_NE)>0');
ylabel('\DeltaF/F (%)'); xlabel('Time (s) (end = 0)');
box off

% ========================================================================
% Local helper: apply a reference logical mask to another vector END-aligned
% ========================================================================
function y = applyMaskEndAligned(refMask, x)
% refMask: logical row vector from CBV(P_NE)>0, length Lref
% x:       row vector for another modality, length Lx
% Output y: same length as x, with samples not supported by the CBV mask -> NaN,
%           and samples where mask is false -> NaN.
if isempty(x)
    y = [];
    return
end

refMask = logical(refMask(:).');   % row
x = double(x(:).');               % row

Lref = numel(refMask);
Lx   = numel(x);

y = x;

if Lx <= Lref
    % apply mask to the last Lx samples of refMask
    m = refMask(end-Lx+1:end);
    y(~m) = NaN;
else
    % x longer than refMask: leading part has no mask -> discard
    y(1:(Lx-Lref)) = NaN;
    m = refMask; % applies to last Lref samples of y
    tailIdx = (Lx-Lref+1):Lx;
    y(tailIdx(~m)) = NaN;
end
end


