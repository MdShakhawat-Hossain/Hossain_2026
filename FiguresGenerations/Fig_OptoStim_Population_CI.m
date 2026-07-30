function [AnalysisResults] = Fig_OptoStim_Population_CI(rootFolder, saveFigs, delim, AnalysisResults, firstHrs, FPanimalIDs)
% Population figure for OptoStim responses
% Uses per-subject means under: AnalysisResults.(animalID).OptoStim.Stim.All.<Signal>.Mean
% Signals: P_NE_CBV, P_ACh_CBV, P_NE_GFP, P_ACh_GFP, Pupil

% ---------- Collect per-subject means ----------
subIDs = FPanimalIDs(:)';   % cellstr (1 x N)
nSub = numel(subIDs);
if nSub == 0
    warning('No subjects provided.'); return
end

% Find first subject with a time vector
t = [];
for i = 1:nSub
    sid = subIDs{i};
    if ~isfield(AnalysisResults, sid) || ~isfield(AnalysisResults.(sid),'OptoStim') ...
            || ~isfield(AnalysisResults.(sid).OptoStim,'Stim')
        continue
    end
    Stim = AnalysisResults.(sid).OptoStim.Stim;
    if isfield(Stim,'Time') && ~isempty(Stim.Time)
        t = Stim.Time(:)';
        break
    end
end
if isempty(t)
    % Fallback: try to infer from a mean vector
    for i = 1:nSub
        sid = subIDs{i};
        ok = isfield(AnalysisResults, sid) && isfield(AnalysisResults.(sid),'OptoStim') && isfield(AnalysisResults.(sid).OptoStim,'Stim');
        if ~ok, continue, end
        S = AnalysisResults.(sid).OptoStim.Stim;
        if isfield(S,'All') && isfield(S.All,'P_NE_CBV') && isfield(S.All.P_NE_CBV,'Mean') && ~isempty(S.All.P_NE_CBV.Mean)
            N = numel(S.All.P_NE_CBV.Mean);
            t = ((1:N)/30) - 15;   % assume 30 Hz, ±15 s
            break
        end
    end
end
if isempty(t)
    warning('Cannot establish time base. Aborting plot.'); return
end

% Prepare holders: each is [nSub x numel(t)]
mk = @(n) nan(n, numel(t));
P_NE_CBV  = mk(nSub);
P_ACh_CBV = mk(nSub);
P_NE_GFP  = mk(nSub);
P_ACh_GFP = mk(nSub);
PUPIL     = mk(nSub);

for s = 1:nSub
    sid = subIDs{s};
    if ~isfield(AnalysisResults, sid) || ~isfield(AnalysisResults.(sid),'OptoStim') ...
            || ~isfield(AnalysisResults.(sid).OptoStim,'Stim')
        continue
    end
    Stim = AnalysisResults.(sid).OptoStim.Stim;
    if ~isfield(Stim,'All')
        continue
    end

    % Helper to safely pull and align (interp if needed)
    P_NE_CBV(s,:)  = local_pull_align(Stim, 'P_NE_CBV',  t);
    P_ACh_CBV(s,:) = local_pull_align(Stim, 'P_ACh_CBV', t);
    P_NE_GFP(s,:)  = local_pull_align(Stim, 'P_NE_GFP',  t);
    P_ACh_GFP(s,:) = local_pull_align(Stim, 'P_ACh_GFP', t);
    PUPIL(s,:)     = local_pull_align(Stim, 'Pupil',     t);
end

% Remove subjects with all-NaN rows across all signals
validSub = ~(all(isnan(P_NE_CBV),2) & all(isnan(P_ACh_CBV),2) & all(isnan(P_NE_GFP),2) & all(isnan(P_ACh_GFP),2) & all(isnan(PUPIL),2));
P_NE_CBV  = P_NE_CBV(validSub,:); 
P_ACh_CBV = P_ACh_CBV(validSub,:);
P_NE_GFP  = P_NE_GFP(validSub,:);
P_ACh_GFP = P_ACh_GFP(validSub,:);
PUPIL     = PUPIL(validSub,:);
nSubEff = sum(validSub);

if nSubEff == 0
    warning('No valid subjects with data.'); return
end

% ---------- Mean + 95% CI across subjects ----------
[mu_NECBV,  yci_NECBV]  = mean_ci(P_NE_CBV);
[mu_AChCBV, yci_AChCBV] = mean_ci(P_ACh_CBV);
[mu_NEGFP,  yci_NEGFP]  = mean_ci(P_NE_GFP);
[mu_AChGFP, yci_AChGFP] = mean_ci(P_ACh_GFP);
[mu_Pupil,  yci_Pupil]  = mean_ci(PUPIL);

% ---------- Colors & plotting ----------
c_AChCBV = [0.8500 0.3250 0.0980]; % orange (ACh CBV)
c_NECBV  = [0.6350 0.0780 0.1840]; % dark red (NE CBV)
c_NEGFP  = [0.4660 0.6740 0.1880]; % green  (NE GFP)
c_AChGFP = [0.0000 0.4470 0.7410]; % blue   (ACh GFP)
c_Pupil  = [0 0 0];                % black
LW = 2;

% Figure
summaryFigure = figure('Color','w','Position',[100 100 1100 500]);
ax = axes(summaryFigure); hold(ax,'on');

% Left Y: CBV (%)
yyaxis left
plot(t, mu_AChCBV, 'Color', c_AChCBV, 'LineWidth', LW);
patch_ci(ax, t, mu_AChCBV, yci_AChCBV, c_AChCBV);
plot(t, mu_NECBV,  'Color', c_NECBV,  'LineWidth', LW);
patch_ci(ax, t, mu_NECBV,  yci_NECBV,  c_NECBV);
ylabel('CBV \DeltaF/F (%)')
ylim(ax, [-0.4 0.4])

% Right Y: Pupil + GFP (%)
yyaxis right
plot(t, mu_Pupil,  'Color', c_Pupil,  'LineWidth', LW);
patch_ci(ax, t, mu_Pupil,  yci_Pupil,  c_Pupil);

plot(t, mu_NEGFP,  'Color', c_NEGFP,  'LineWidth', LW);
patch_ci(ax, t, mu_NEGFP,  yci_NEGFP,  c_NEGFP);

plot(t, mu_AChGFP, 'Color', c_AChGFP, 'LineWidth', LW);
patch_ci(ax, t, mu_AChGFP, yci_AChGFP, c_AChGFP);

ylabel('\DeltaF/F (GFP), Pupil (z)')
ylim(ax, [-2 5])

% Common decorations
xline(0,'-','Start'); xline(5,'-','End');
title('OptoStimulus Evoked Response (Population)')
xlabel('Peri-stimulus time (s)')
xlim([-5 15]); axis square
set(ax,'Box','off')
ax.YAxis(1).Color = [0.3 0.3 0.3];
ax.YAxis(2).Color = [0.3 0.3 0.3];

legend({'ACh CBV','', 'NE CBV','', 'Pupil','', 'NE GFP','', 'ACh GFP',''}, ...
    'Location','best'); legend boxoff

% ---------- Save ----------
FigInital = strfind(rootFolder,'\');
ManipulationType = rootFolder(FigInital(end)+1:end);
if strcmp(saveFigs,'y')
    
    dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    if ~exist(dirpath,'dir'), mkdir(dirpath); end
    savefig(summaryFigure, [dirpath ManipulationType '_OptoStim_Population_CI']);
    set(summaryFigure,'PaperPositionMode','auto');
    print('-painters','-dpdf','-fillpage', [dirpath ManipulationType '_OptoStim_Population_CI'])
    close(summaryFigure)
end

end % ===== main =====


% ==================== local helpers (kept simple) ====================

function y = local_pull_align(Stim, signalName, tRef)
% Returns 1 x T mean vector for Stim.All.(signalName).Mean aligned to tRef.
y = nan(1, numel(tRef));
if ~isfield(Stim,'All') || ~isfield(Stim.All, signalName) || ~isfield(Stim.All.(signalName),'Mean')
    return
end
src = Stim.All.(signalName).Mean(:)';

% get time from Stim or assume same as ref
if isfield(Stim,'Time') && ~isempty(Stim.Time)
    ts = Stim.Time(:)';
else
    % fallback: assume same length/ref sampling (30Hz, ±15s) → just rescale if sizes match
    if numel(src) == numel(tRef)
        y = src;
        return
    end
    % else create a rough default matching ref length via interpolation over ref
    ts = linspace(tRef(1), tRef(end), numel(src));
end

% interpolate onto reference time vector
try
    y = interp1(ts, src, tRef, 'linear', 'extrap');
catch
    % if interp fails, best-effort size match
    if numel(src) == numel(tRef)
        y = src;
    else
        y = nan(1, numel(tRef));
    end
end
end

function [mu, yCI] = mean_ci(M)
% M: [nSub x nTime]; returns mean (1 x T) and 2xT CI bounds offset (±)
mu  = mean(M, 1, 'omitnan');
sem = std(M, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(M),1));
n   = max(sum(~isnan(M),1), 2);               % at least 2 to avoid tinv NaN
tvalLow  = tinv(0.025, n-1);
tvalHigh = tinv(0.975, n-1);
yCI = [tvalLow .* sem; tvalHigh .* sem];      % 2 x T
end

function patch_ci(ax, x, mu, yci, baseColor)
% Draw ±CI patch around the line (on current yyaxis)
upper = mu + yci(2,:);
lower = mu + yci(1,:);
patch(ax, [x fliplr(x)], [upper fliplr(lower)], baseColor, ...
    'FaceAlpha', 0.20, 'EdgeColor', 'none', 'HandleVisibility','off');
end
