function [AnalysisResults] = Fig4_FP_Transition_GRABNE_consolidated_CI(rootFolder,saveFigs,delim,AnalysisResults,firstHrs,FPanimalIDs,legendMode)
%________________________________________________________________________________________________________________________
% Transition figure using RAW trial data (no NaN padding).
% Uses field names:
%   AChGFPRaw, NEGFPRaw, AChCBVRaw, NECBVRaw
% - Include a mouse only for transitions it actually has.
% - Single CBV trials matrix by combining bilateral CBV:
%     * If both sides exist with same trials & length -> per-trial side-mean
%     * Else concatenate available trials
% - NaN-robust population mean/SEM/95% CI across all trials per timepoint.
% - AUTO y-limits from data+CI (per axis), legend includes CBV + right-axis traces.
% - legendMode: 'NEACh' (default) or 'CaMKIIa' to rename right-axis legend entries.
%________________________________________________________________________________________________________________________

% if nargin < 7 || isempty(legendMode), legendMode = 'NEACh'; end

%% Tunables
HEADROOM = 0.05;     % extra space for the state bar (computed on CBV axis after fitting to data+CI)

%% set-up and process data
FigInital = strfind(rootFolder,'\');
if ~isempty(FigInital)
    ManipulationType = rootFolder(FigInital(end)+1:end);
else
    ManipulationType = 'Results';
end

% Transition categories we will consider
allTransitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

% Expected time base: 60 s window at 30 Hz (1800 samples)
Fs = 30; winSec = 60; nSamp = Fs*winSec;          % 1800
T1 = -winSec/2 + (1/Fs) : (1/Fs) : winSec/2;      % 1 x nSamp

% Containers
data = struct();       % per-transition trial stacks across mice
tLen = struct();       % per-transition accepted length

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

        % Initialize store on first sight of this transition
        if ~isfield(data,transition)
            data.(transition).ACh_trials = [];   % rows = trials (all mice pooled)
            data.(transition).NE_trials  = [];
            data.(transition).CBV_trials = [];   % combined bilateral CBV trials
            tLen.(transition) = [];              % accepted length for this transition
        end

        % ---- Fetch RAW trial matrices (nTrials x T) ----
        AChRaw = getIfField(T, 'AChGFPRaw');   % nACh x T  or []
        NERaw  = getIfField(T, 'NEGFPRaw');    % nNE  x T  or []
        cbvACh = getIfField(T, 'AChCBVRaw');   % nAChcvb x T or []
        cbvNE  = getIfField(T, 'NECBVRaw');    % nNEcvb x T  or []

        if isempty(AChRaw) && isempty(NERaw) && isempty(cbvNE) && isempty(cbvACh)
            continue
        end

        % --- Determine this mouse's valid T length for this transition ---
        thisLen = firstNonEmptyLen({AChRaw, NERaw, cbvNE, cbvACh});
        if isempty(thisLen)
            continue
        end

        % Enforce consistent length for this transition
        if isempty(tLen.(transition))
            tLen.(transition) = thisLen;    % set accepted length
        end
        if thisLen ~= tLen.(transition)
            % length mismatch -> skip this mouse for this transition
            continue
        end

        % --- Combine bilateral CBV into a single trials matrix ---
        CBVpooled = [];
        bothExist = ~isempty(cbvNE) && ~isempty(cbvACh);
        if bothExist && size(cbvNE,2)==size(cbvACh,2)
            if size(cbvNE,1)==size(cbvACh,1)
                % Same # trials and same length -> per-trial side-mean
                CBVpooled = nanmean(cat(3, cbvNE, cbvACh), 3);
            else
                % Different trial counts -> concatenate available trials
                CBVpooled = [cbvNE; cbvACh];
            end
        elseif ~isempty(cbvNE)
            CBVpooled = cbvNE;
        elseif ~isempty(cbvACh)
            CBVpooled = cbvACh;
        end

        % --- Append available modalities (no NaN padding) ---
        if ~isempty(AChRaw), data.(transition).ACh_trials = [data.(transition).ACh_trials; AChRaw]; end
        if ~isempty(NERaw),  data.(transition).NE_trials  = [data.(transition).NE_trials;  NERaw];  end
        if ~isempty(CBVpooled), data.(transition).CBV_trials = [data.(transition).CBV_trials; CBVpooled]; end
    end
end

%% Keep only transitions with at least one contributing set of trials
presentTransitions = allTransitions(cellfun(@(tr) isfield(data,tr) && hasAnyTrials(data.(tr)), allTransitions));

%% -------- Compute population stats (NaN-robust, per-timepoint) over TRIALS --------
for cc = 1:numel(presentTransitions)
    tr = presentTransitions{cc};

    if ~isempty(data.(tr).CBV_trials)
        [data.(tr).CBV_Mean, data.(tr).CBV_STD, data.(tr).CBV_SEM, data.(tr).CBV_yCI95, data.(tr).CBV_Neff] = meanStdSemCI(data.(tr).CBV_trials);
    end
    if ~isempty(data.(tr).NE_trials)
        [data.(tr).NEGFP_Mean, data.(tr).NEGFP_STD, data.(tr).NEGFP_SEM, data.(tr).NEGFP_yCI95, data.(tr).NEGFP_Neff] = meanStdSemCI(data.(tr).NE_trials);
    end
    if ~isempty(data.(tr).ACh_trials)
        [data.(tr).AChGFP_Mean, data.(tr).AChGFP_STD, data.(tr).AChGFP_SEM, data.(tr).AChGFP_yCI95, data.(tr).AChGFP_Neff] = meanStdSemCI(data.(tr).ACh_trials);
    end
end

%% -------- Figure --------
summaryFigure_D = figure('Name','Sleep Transition (RAW trials, no NaN padding)');

% Colors
cbvColor = [0.6350 0.0780 0.1840];  % CBV (left)
neColor  = [0.4660 0.6740 0.1880];  % NE GFP (right)
CaMKColor = [43 52 122]/255; % CaMK GFP (right)
neColor = CaMKColor;
achColor = [0 0.4470 0.7410];       % ACh GFP
% achColor = [0 0 0 0];
% (1,1) Awake→NREM (legend SW)
if isfield(data,'AWAKEtoNREM') && hasAnyTrials(data.AWAKEtoNREM)
    ax1 = subplot(2,2,1);
    plotTransition(ax1,T1,data.AWAKEtoNREM,'Awake to NREM',cbvColor,neColor,achColor, ...
                   {[0 0 0],[0.3216 0.7373 0.9216]},0,HEADROOM,legendMode);
else
    subplot(2,2,1); axis off
end

% (1,2) NREM→Awake (legend SE)
if isfield(data,'NREMtoAWAKE') && hasAnyTrials(data.NREMtoAWAKE)
    ax2 = subplot(2,2,2);
    plotTransition(ax2,T1,data.NREMtoAWAKE,'NREM to Awake',cbvColor,neColor,achColor, ...
                   {[0.3216 0.7373 0.9216],[0 0 0]},1,HEADROOM,legendMode);
else
    subplot(2,2,2); axis off
end

% (2,1) NREM→REM (legend NW)
if isfield(data,'NREMtoREM') && hasAnyTrials(data.NREMtoREM)
    ax3 = subplot(2,2,3);
    plotTransition(ax3,T1,data.NREMtoREM,'NREM to REM',cbvColor,neColor,achColor, ...
                   {[0.3216 0.7373 0.9216],[0.9176 0.1412 0.1529]},2,HEADROOM,legendMode);
else
    subplot(2,2,3); axis off
end

% (2,2) REM→Awake (legend NE)
if isfield(data,'REMtoAWAKE') && hasAnyTrials(data.REMtoAWAKE)
    ax4 = subplot(2,2,4);
    plotTransition(ax4,T1,data.REMtoAWAKE,'REM to Awake',cbvColor,neColor,achColor, ...
                   {[0.9176 0.1412 0.1529],[0 0 0]},3,HEADROOM,legendMode);
else
    subplot(2,2,4); axis off
end

%% save figure(s)
if strcmpi(saveFigs,'y')
    dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    if ~exist(dirpath,'dir'); mkdir(dirpath); end
    savefig(summaryFigure_D,[dirpath ManipulationType '_Transition_CBV_' legendMode]);
    set(summaryFigure_D,'Renderer','painters','PaperPositionMode','auto');
    print('-painters','-dpdf','-fillpage',[dirpath ManipulationType '_Transition_CBV_' legendMode])
end

close
end


%% ====================== HELPERS ======================

function X = getIfField(S, fname)
% Safe extractor: returns [] if field missing/empty; ensures 2-D (rows x T)
if isfield(S, fname) && ~isempty(S.(fname))
    X = S.(fname);
    if isvector(X), X = X(:)'; end
else
    X = [];
end
end

function L = firstNonEmptyLen(list)
% Return length (num columns) of the first non-empty 2-D item in cell 'list'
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
% True if any trials matrix has >=1 row
tf = false;
names = {'CBV_trials','NE_trials','ACh_trials'};
for i = 1:numel(names)
    if isfield(dat,names{i}) && ~isempty(dat.(names{i})) && size(dat.(names{i}),1) > 0
        tf = true; return
    end
end
end

function [m, s, sem, yCI95, Neff] = meanStdSemCI(X)
% NaN-robust stats per time sample (columns) over TRIALS
% m: mean (1×T), s: std (1×T), sem: SEM (1×T), yCI95: 2×T (lower; upper), Neff: per-column N
if isempty(X)
    m = []; s = []; sem = []; yCI95 = []; Neff = [];
    return
end
if isvector(X), X = X(:)'; end

Neff = sum(~isnan(X), 1);                           % trials contributing per timepoint
m    = mean(X, 1, 'omitnan');
s    = std(X, 0, 1, 'omitnan');

den  = sqrt(max(Neff, 1));
sem  = s ./ den;

tcrit = tinv(0.975, max(Neff - 1, 1));
tcrit(Neff < 2) = NaN;

yCI95 = [ -tcrit .* sem;  tcrit .* sem ];
end


%% -------- Helper: plot one transition (auto-ylim + CBV in legend + rename right + zero-aligned) --------
function plotTransition(ax, T1, dat, condName, cbvColor, neColor, achColor, transColors, posFlag, HEADROOM, legendMode)

    axes(ax); cla(ax); hold on
    Tmax = max(abs(T1(:)));

    % Which series are present
    hasCBV   = isfield(dat,'CBV_Mean')   && ~isempty(dat.CBV_Mean)   && ~isempty(dat.CBV_yCI95);
    hasNEGFP = isfield(dat,'NEGFP_Mean') && ~isempty(dat.NEGFP_Mean) && ~isempty(dat.NEGFP_yCI95);
    hasACh   = isfield(dat,'AChGFP_Mean')&& ~isempty(dat.AChGFP_Mean)&& ~isempty(dat.AChGFP_yCI95);

    if ~(hasCBV || hasNEGFP || hasACh)
        axis off; title([condName ' (no data)']); return
    end

    % ----- CHANGE #1: robust legend-mode labeling -----
    lm = strtrim(legendMode);
    if strcmpi(lm,'CaMKIIa')
        rightName1 = 'CaMKIIa RH';
        rightName2 = 'CaMKIIa LH';
    else
        rightName1 = 'NE';
        rightName2 = 'ACh';
    end
    % --------------------------------------------------

    % ===== Left axis (CBV) =====
    yyaxis left
    cbvHandle = gobjects(0);
    cbvLo = []; cbvHi = [];
    if hasCBV
        pCBV = plot(T1, dat.CBV_Mean, '-', 'color', cbvColor, 'LineWidth', 2);
        ciCBV = dat.CBV_Mean + dat.CBV_yCI95;   % 2xT -> [lower; upper]
        if ~isempty(ciCBV)
            patch([T1 fliplr(T1)], [ciCBV(1,:) fliplr(ciCBV(2,:))], cbvColor, ...
                'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
        end
        cbvHandle = pCBV;
        [cbvLo, cbvHi] = boundsFromCI(dat.CBV_Mean, dat.CBV_yCI95);
    end
    ylabel('\DeltaF/F CBV (%)'); ax = gca; ax.YAxis(1).Color = cbvColor;  % left axis color = CBV

    % ===== Right axis (NE/ACh or CaMKIIa RH/LH) =====
    yyaxis right
    lines = []; names = {};
    rightLo = []; rightHi = [];

    if hasNEGFP
        pNE = plot(T1, dat.NEGFP_Mean, '-', 'color', neColor, 'LineWidth', 2);
        ciNE = dat.NEGFP_Mean + dat.NEGFP_yCI95;
        if ~isempty(ciNE)
            patch([T1 fliplr(T1)], [ciNE(1,:) fliplr(ciNE(2,:))], neColor, ...
                'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
        end
        lines(end+1) = pNE; names{end+1} = rightName1; %#ok<AGROW>
        [lo,hi] = boundsFromCI(dat.NEGFP_Mean, dat.NEGFP_yCI95); rightLo(end+1)=lo; rightHi(end+1)=hi; %#ok<AGROW>
    end
    % if hasACh
    %     pACh = plot(T1, dat.AChGFP_Mean, '-', 'color', achColor, 'LineWidth', 2);
    %     ciA = dat.AChGFP_Mean + dat.AChGFP_yCI95;
    %     if ~isempty(ciA)
    %         patch([T1 fliplr(T1)], [ciA(1,:) fliplr(ciA(2,:))], achColor, ...
    %             'FaceAlpha',0.2,'EdgeColor','none','HandleVisibility','off');
    %     end
    %     lines(end+1) = pACh; names{end+1} = rightName2; %#ok<AGROW>
    %     [lo,hi] = boundsFromCI(dat.AChGFP_Mean, dat.AChGFP_yCI95); rightLo(end+1)=lo; rightHi(end+1)=hi; %#ok<AGROW>
    % end

    % ----- CHANGE #2: force right axis color to NE (and left already CBV) -----
    ax = gca;
    ax.YAxis(2).Color = neColor;   % right axis color = NE (always)
    yyaxis right; ylabel('\DeltaF/F (%)');
    % ------------------------------------------------------------------------

    % ===== Auto y-lims (mean±CI) with ZERO ALIGNMENT across axes =====
    % Compute symmetric limits around zero for each axis to align 0 at the same position (center).
    % If an axis doesn't have data, give it a small default span so alignment math stays stable.
    [yl_l, yl_u] = symmetricFromBounds(cbvLo, cbvHi);    % left axis base (CBV)
    if isempty(rightLo)
        [yr_l, yr_u] = deal(-1, 1);                      % fallback if no right data
    else
        [yr_l, yr_u] = symmetricFromBounds(min(rightLo), max(rightHi));
    end

    % Apply headroom by expanding the TOP of BOTH axes proportionally to keep zeros aligned.
    spanL = yl_u - yl_l;  addL = HEADROOM * spanL;
    spanR = yr_u - yr_l;  addR = HEADROOM * spanR;
    yl = [yl_l, yl_u + 2*addL];
    yr = [yr_l, yr_u + 2*addR];

    % Now set the limits (left first so we can draw the state bar relative to left)
    yyaxis left;  ylim(yl);
    yyaxis right; ylim(yr);

    % ===== X / title =====
    xlim([-Tmax Tmax]); xlabel('Time (s)'); title(condName); axis square

    % ===== Transition color bar (top) on left axis =====
    yyaxis left
    yl0 = ylim; y_min = yl0(1); y_max = yl0(2);
    add = HEADROOM*(yl_u - yl_l);               % use base span (pre-headroom) for bar height
    y_bottom = yl_u + add; 
    y_top    = yl_u + 2*add;

    patch([-Tmax 0 0 -Tmax], [y_bottom y_bottom y_top y_top], transColors{1}, ...
          'EdgeColor','none','HandleVisibility','off','PickableParts','none');
    patch([0 Tmax Tmax 0], [y_bottom y_bottom y_top y_top], transColors{2}, ...
          'EdgeColor','none','HandleVisibility','off','PickableParts','none');

    % ===== Legend (CBV + right-axis traces) =====
    legHandles = []; legNames = {};
    if ~isempty(cbvHandle), legHandles(end+1) = cbvHandle; legNames{end+1} = 'CBV'; end %#ok<AGROW>
    if ~isempty(lines),     legHandles = [legHandles, lines]; legNames = [legNames, names]; end %#ok<AGROW>

    if ~isempty(legHandles)
        switch posFlag
            case 0, loc = 'southwest';
            case 1, loc = 'southeast';
            case 2, loc = 'northwest';
            case 3, loc = 'northeast';
            otherwise, loc = 'best';
        end
        L = legend(legHandles, legNames, 'Location', loc);
        legend('boxoff'); set(L,'AutoUpdate','off');
    end
end

function [ymin,ymax] = boundsFromCI(meanVec, ciMat)
% meanVec: 1xT, ciMat: 2xT where rows are [-tcrit*SEM ; +tcrit*SEM]
lo = meanVec + ciMat(1,:);
hi = meanVec + ciMat(2,:);
ymin = min(lo(~isnan(lo)));
ymax = max(hi(~isnan(hi)));
if isempty(ymin), ymin = min(meanVec(~isnan(meanVec))); end
if isempty(ymax), ymax = max(meanVec(~isnan(meanVec))); end
end

function [loSym, hiSym] = symmetricFromBounds(lo, hi)
% Make symmetric limits around zero from given bounds; add small pad if degenerate.
if isempty(lo) || isempty(hi) || ~isfinite(lo) || ~isfinite(hi)
    loSym = -1; hiSym = 1; return
end
span = max(abs(lo), abs(hi));
if span == 0, span = 1; end
loSym = -span; hiSym =  span;
end
