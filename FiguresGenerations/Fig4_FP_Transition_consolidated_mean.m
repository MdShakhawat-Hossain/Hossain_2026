function [AnalysisResults] = Fig4_FP_Transition_consolidated_mean(rootFolder,saveFigs,delim,AnalysisResults,firstHrs,FPanimalIDs)
%________________________________________________________________________________________________________________________
% Transition figure using MEAN per-mouse traces.
% - Includes a mouse only for transitions it actually has (NO NaN padding).
% - Uses mean GFP: GRAB_ACh, GRAB_NE
% - Pooled bilateral CBV: nanmean( [NE_CBV; ACh_CBV], 1 ) using available sides.
% - NaN-robust population mean/SEM/95% CI across mice per timepoint.
%________________________________________________________________________________________________________________________

%% ====================== FIXED Y-LIMITS ======================
CBV_lim_aw   = [-0.5, 0.5];   % Awake<->NREM CBV
NEACh_lim_aw = [-3, 2];       % Awake<->NREM GFP (NE/ACh)
CBV_lim_rem  = [-0.5, 1.0];   % NREM<->REM CBV
NEACh_lim_rem= [-5, 3];       % NREM<->REM GFP (NE/ACh)
HEADROOM = 0.05;              % headroom for the state bar
%% ============================================================

%% set-up and process data
FigInital = strfind(rootFolder,'\');
if ~isempty(FigInital)
    ManipulationType = rootFolder(FigInital(end)+1:end);
else
    ManipulationType = 'Results';
end

% Transition categories we will consider
allTransitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

% Time base: 60 s window at 30 Hz (1800 samples)
Fs = 30; winSec = 60; nSamp = Fs*winSec;                 % expected 1800 samples
T1 = -winSec/2 + (1/Fs) : (1/Fs) : winSec/2;             % 1 x nSamp

% Containers
data = struct();              % holds per-transition stacked rows across mice
tLen = struct();              % per-transition expected length guard

%% -------- Gather MEAN traces across mice; SKIP missing (no NaN padding) --------
for aa = 1:length(FPanimalIDs)
    animalID = FPanimalIDs{aa};

    % mouse-level structure check
    hasMouse = isfield(AnalysisResults,animalID) && isfield(AnalysisResults.(animalID),'Transitions');
    if ~hasMouse
        continue
    end

    for tt = 1:numel(allTransitions)
        transition = allTransitions{tt};

        if ~isfield(AnalysisResults.(animalID).Transitions, transition)
            % mouse does not have this transition -> skip
            continue
        end

        T = AnalysisResults.(animalID).Transitions.(transition);

        % Initialize store on first sight of this transition
        if ~isfield(data,transition)
            data.(transition).AChGFP = [];   % rows = mice
            data.(transition).NEGFP  = [];
            data.(transition).CBV    = [];   % pooled bilateral CBV per mouse
            tLen.(transition) = [];          % to enforce consistent length within transition
        end

        % ---- Fetch per-mouse MEAN traces ----
        AChGFP = getIfField(T, 'GRAB_ACh');    % 1 x T
        NEGFP  = getIfField(T, 'GRAB_NE');     % 1 x T
        cbvNE  = getIfField(T, 'NE_CBV');      % 1 x T
        cbvACh = getIfField(T, 'ACh_CBV');     % 1 x T

        % Pool bilateral CBV using available sides only
        CBVpooled = [];
        if ~isempty(cbvNE) || ~isempty(cbvACh)
            stack = [];
            if ~isempty(cbvNE),  stack = [stack; cbvNE];  end %#ok<AGROW>
            if ~isempty(cbvACh), stack = [stack; cbvACh]; end %#ok<AGROW>
            CBVpooled = nanmean(stack, 1);
        end

        % If nothing exists for this mouse in this transition, skip entirely
        if isempty(AChGFP) && isempty(NEGFP) && isempty(CBVpooled)
            continue
        end

        % --- Length guard per transition (avoid mixing different lengths) ---
        thisLen = firstNonEmptyLen({AChGFP, NEGFP, CBVpooled});
        if isempty(tLen.(transition))
            % First accepted sample sets the expected length for this transition
            tLen.(transition) = thisLen;
        end
        if thisLen ~= tLen.(transition)
            % Length mismatch -> skip this mouse for this transition
            % (avoids padding; keeps population traces aligned)
            continue
        end

        % Append only what exists (no NaN padding)
        if ~isempty(AChGFP), data.(transition).AChGFP = [data.(transition).AChGFP; AChGFP]; end
        if ~isempty(NEGFP),  data.(transition).NEGFP  = [data.(transition).NEGFP;  NEGFP];  end
        if ~isempty(CBVpooled), data.(transition).CBV = [data.(transition).CBV; CBVpooled]; end
    end
end

%% Keep only transitions with at least one contributing mouse
presentTransitions = allTransitions(cellfun(@(tr) isfield(data,tr) && hasAnySeries(data.(tr)), allTransitions));

%% -------- Compute population stats (NaN-robust, per-timepoint N) --------
for cc = 1:numel(presentTransitions)
    tr = presentTransitions{cc};

    if isfield(data.(tr),'CBV') && ~isempty(data.(tr).CBV)
        [data.(tr).CBV_Mean, data.(tr).CBV_STD, data.(tr).CBV_SEM, data.(tr).CBV_yCI95, data.(tr).CBV_Neff] = meanStdSemCI(data.(tr).CBV);
    end

    if isfield(data.(tr),'NEGFP') && ~isempty(data.(tr).NEGFP)
        [data.(tr).NEGFP_Mean, data.(tr).NEGFP_STD, data.(tr).NEGFP_SEM, data.(tr).NEGFP_yCI95, data.(tr).NEGFP_Neff] = meanStdSemCI(data.(tr).NEGFP);
    end

    if isfield(data.(tr),'AChGFP') && ~isempty(data.(tr).AChGFP)
        [data.(tr).AChGFP_Mean, data.(tr).AChGFP_STD, data.(tr).AChGFP_SEM, data.(tr).AChGFP_yCI95, data.(tr).AChGFP_Neff] = meanStdSemCI(data.(tr).AChGFP);
    end
end

%% -------- Figure --------
summaryFigure_D = figure('Name','Sleep Transition (MEAN traces across mice)');

% Colors
cbvColor = [0.6350 0.0780 0.1840];  % CBV (left)
neColor  = [0.4660 0.6740 0.1880];  % NE GFP (right)
achColor = [0 0.4470 0.7410];       % ACh GFP

% (1,1) Awake→NREM (legend SW)
if isfield(data,'AWAKEtoNREM') && hasAnySeries(data.AWAKEtoNREM)
    ax1 = subplot(2,2,1);
    plotTransition(ax1,T1,data.AWAKEtoNREM,'Awake to NREM',cbvColor,neColor,achColor, ...
                   CBV_lim_aw,NEACh_lim_aw,{[0 0 0],[0.3216 0.7373 0.9216]},true,0,HEADROOM);
else
    subplot(2,2,1); axis off
end

% (1,2) NREM→Awake (legend SE)
if isfield(data,'NREMtoAWAKE') && hasAnySeries(data.NREMtoAWAKE)
    ax2 = subplot(2,2,2);
    plotTransition(ax2,T1,data.NREMtoAWAKE,'NREM to Awake',cbvColor,neColor,achColor, ...
                   CBV_lim_aw,NEACh_lim_aw,{[0.3216 0.7373 0.9216],[0 0 0]},true,1,HEADROOM);
else
    subplot(2,2,2); axis off
end

% (2,1) NREM→REM (legend NW)
if isfield(data,'NREMtoREM') && hasAnySeries(data.NREMtoREM)
    ax3 = subplot(2,2,3);
    plotTransition(ax3,T1,data.NREMtoREM,'NREM to REM',cbvColor,neColor,achColor, ...
                   CBV_lim_rem,NEACh_lim_rem,{[0.3216 0.7373 0.9216],[0.9176 0.1412 0.1529]},true,2,HEADROOM);
else
    subplot(2,2,3); axis off
end

% (2,2) REM→Awake (legend NE)
if isfield(data,'REMtoAWAKE') && hasAnySeries(data.REMtoAWAKE)
    ax4 = subplot(2,2,4);
    plotTransition(ax4,T1,data.REMtoAWAKE,'REM to Awake',cbvColor,neColor,achColor, ...
                   CBV_lim_rem,NEACh_lim_rem,{[0.9176 0.1412 0.1529],[0 0 0]},true,3,HEADROOM);
else
    subplot(2,2,4); axis off
end

%% save figure(s)
if strcmpi(saveFigs,'y')
    dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    if ~exist(dirpath,'dir'); mkdir(dirpath); end
    savefig(summaryFigure_D,[dirpath ManipulationType '_Transition_CBV_ACh_NE_MEAN_noNaNPad']);
    set(summaryFigure_D,'Renderer','painters','PaperPositionMode','auto');
    print('-painters','-dpdf','-fillpage',[dirpath ManipulationType '_Transition_CBV_ACh_NE_MEAN_noNaNPad'])
end

close
end


%% ====================== HELPERS ======================

function X = getIfField(S, fname)
% Safe extractor: returns [] if field missing/empty; ensures 1×T row
if isfield(S, fname) && ~isempty(S.(fname))
    X = S.(fname);
    if isvector(X), X = X(:)'; end
else
    X = [];
end
end

function L = firstNonEmptyLen(list)
% Return length of the first non-empty row vector in cell array 'list'
L = [];
for k = 1:numel(list)
    x = list{k};
    if ~isempty(x)
        L = size(x,2);
        return
    end
end
end

function tf = hasAnySeries(dat)
% True if any plotted series has >=1 row
tf = false;
names = {'CBV','NEGFP','AChGFP'};
for i = 1:numel(names)
    if isfield(dat,names{i}) && ~isempty(dat.(names{i})) && size(dat.(names{i}),1) > 0
        tf = true; return
    end
end
end

function [m, s, sem, yCI95, Neff] = meanStdSemCI(X)
% NaN-robust stats per sample (columns) across mice
% m: mean (1×T), s: std (1×T), sem: SEM (1×T), yCI95: 2×T (lower; upper), Neff: per-column N
if isempty(X)
    m = []; s = []; sem = []; yCI95 = []; Neff = [];
    return
end
if isvector(X), X = X(:)'; end

Neff = sum(~isnan(X), 1);                           % effective N per timepoint
m    = mean(X, 1, 'omitnan');
s    = std(X, 0, 1, 'omitnan');

den  = sqrt(max(Neff, 1));
sem  = s ./ den;

tcrit = tinv(0.975, max(Neff - 1, 1));
tcrit(Neff < 2) = NaN;

yCI95 = [ -tcrit .* sem;  tcrit .* sem ];
end


%% -------- Helper: plot one transition (series-aware) --------
function plotTransition(ax, T1, dat, condName, cbvColor, neColor, achColor, ...
                        CBV_lim, NEACh_lim, transColors, legendFlag, posFlag, HEADROOM)

    axes(ax); cla(ax); hold on
    Tmax = max(abs(T1(:)));

    % Which series are present (means exist and non-empty)
    hasCBV   = isfield(dat,'CBV_Mean')   && ~isempty(dat.CBV_Mean);
    hasNEGFP = isfield(dat,'NEGFP_Mean') && ~isempty(dat.NEGFP_Mean);
    hasACh   = isfield(dat,'AChGFP_Mean')&& ~isempty(dat.AChGFP_Mean);

    if ~(hasCBV || hasNEGFP || hasACh)
        axis off; title([condName ' (no data)']); return
    end

    % --- CBV (yyaxis left) ---
    yyaxis left
    if hasCBV
        pCBV = plot(T1, dat.CBV_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
        ciCBV = dat.CBV_Mean + dat.CBV_yCI95;
        if ~isempty(ciCBV)
            patch([T1 fliplr(T1)], [ciCBV(1,:) fliplr(ciCBV(2,:))], cbvColor, ...
                'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
        end
    end
    ylabel('\DeltaF/F CBV (%)'); ylim(CBV_lim); ax.YAxis(1).Color = cbvColor;

    % --- NE/ACh (yyaxis right) ---
    yyaxis right
    lines = []; names = {};
    if hasNEGFP
        pNE = plot(T1, dat.NEGFP_Mean, '-', 'color', neColor, 'LineWidth', 2);
        ciNE = dat.NEGFP_Mean + dat.NEGFP_yCI95;
        if ~isempty(ciNE)
            patch([T1 fliplr(T1)], [ciNE(1,:) fliplr(ciNE(2,:))], neColor, ...
                'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
        end
        lines(end+1) = pNE; names{end+1} = 'NE'; %#ok<AGROW>
    end
    if hasACh
        pACh = plot(T1, dat.AChGFP_Mean, '-', 'color', achColor, 'LineWidth', 2);
        ciA = dat.AChGFP_Mean + dat.AChGFP_yCI95;
        if ~isempty(ciA)
            patch([T1 fliplr(T1)], [ciA(1,:) fliplr(ciA(2,:))], achColor, ...
                'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
        end
        lines(end+1) = pACh; names{end+1} = 'ACh'; %#ok<AGROW>
    end
    ylabel('\DeltaF/F NE/ACh (%)'); ylim(NEACh_lim); ax.YAxis(2).Color = neColor;

    % Align zero across axes (asymmetric ranges)
    yyaxis right;  yr = ylim; yyaxis left; yl = ylim;
    if diff(yl) > 0 && diff(yr) > 0
        fracL = (0 - yl(1))/diff(yl); fracR = (0 - yr(1))/diff(yr);
        if isfinite(fracL) && isfinite(fracR) && abs(fracL - fracR) > 1e-6
            span = diff(yl) * (fracR / max(fracL,eps));
            newMin = 0 - fracR*span; newMax = 0 + (1-fracR)*span;
            yyaxis left; ylim([newMin newMax])
        end
    end

    % X / title
    xlim([-Tmax Tmax]); xlabel('Time (s)'); title(condName); axis square

    % Transition color bar (top)
    yyaxis left
    yl0 = ylim; y_min = yl0(1); y_max = yl0(2);
    add = HEADROOM*(y_max - y_min);
    y_bottom = y_max + add; y_top = y_max + 2*add;

    patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, ...
          'EdgeColor','none','HandleVisibility','off','PickableParts','none');
    patch([0 Tmax Tmax 0], [y_bottom y_bottom y_top y_top], transColors{2}, ...
          'EdgeColor','none','HandleVisibility','off','PickableParts','none');
    ylim([y_min y_top])

    % Legend
    if ~isempty(lines)
        switch posFlag
            case 0, loc = 'southwest';
            case 1, loc = 'southeast';
            case 2, loc = 'northwest';
            case 3, loc = 'northeast';
            otherwise, loc = 'best';
        end
        L = legend(lines, names, 'Location', loc);
        legend('boxoff'); set(L,'AutoUpdate','off');
    end
end
