function [AnalysisResults] = Fig_OptoStim_Population_Categories(rootFolder, saveFigs, delim, AnalysisResults, firstHrs, FP_animalIDs)
% Simple population plot for OptoStim categories
% Expects per-subject means saved like:
%   AnalysisResults.(animal).OptoStim.<Category>.<SignalPath>.Mean
% with an optional .timeVector at AnalysisResults.(animal).OptoStim.<Category>.timeVector

REBASE_ON_LOAD = false;      % set false if all Means were recomputed from zeroed trials
PRE_WIN        = [-7, -2];   % seconds for pre-event baseline

% -------- dynamic GFP labeling (CaMK vs NEACh) --------
if contains(rootFolder,'CaMK','IgnoreCase',true)
    gfpPanelTitle = 'CaMKIIa GCaMP7s (NE-aligned)';
    gfpYlab       = 'GCaMP (%)';
elseif contains(rootFolder,'NEACh','IgnoreCase',true)
    gfpPanelTitle = 'NE (GRABNE, NE-aligned)';
    gfpYlab       = 'GRABNE (%)';
else
    gfpPanelTitle = 'GFP (NE-aligned)';
    gfpYlab       = 'GFP (%)';
end

subIDs = FP_animalIDs(:)'; 
if isempty(subIDs), warning('No subjects provided.'); return; end

% Candidate categories (will filter to what actually exists)
allCats = {'PreActive','PreInactive','InactiveToActive','Inactive','AllOptostim'};
% Signals we’ll plot (label -> {field path list})
sigDefs = struct( ...
    'P_NE_CBV',      {{'CBV','P_NE'}}, ...
    'P_NE_GFP',      {{'GFP','P_NE'}}, ...
    'Pupil',         {{'Pupil','zDiameter'; 'Pupil','Diameter'}}, ... % try zDiameter then Diameter
    'whiskerAngle',  {{'whiskerAngle',''}} ...
);

% ---------- discover existing categories & a reference time vector ----------
catsPresent = {};
tRef = [];
for i = 1:numel(subIDs)
    sid = subIDs{i};
    if ~isfield(AnalysisResults, sid) || ~isfield(AnalysisResults.(sid),'OptoStim'), continue; end
    OS = AnalysisResults.(sid).OptoStim;
    catsHere = intersect(allCats, fieldnames(OS));
    if isempty(catsHere), continue; end
    catsPresent = unique([catsPresent, catsHere], 'stable');
    % grab a time vector if available
    for c = 1:numel(catsHere)
        ck = catsHere{c};
        if isfield(OS.(ck), 'timeVector') && ~isempty(OS.(ck).timeVector)
            tRef = OS.(ck).timeVector(:)'; break;
        end
    end
    if ~isempty(tRef), break; end
end

if isempty(catsPresent)
    warning('No OptoStim categories found in AnalysisResults for the provided subjects.'); 
    return;
end

% If still no time vector, infer from the first available mean length
if isempty(tRef)
    for i = 1:numel(subIDs)
        sid = subIDs{i};
        if ~isfield(AnalysisResults, sid) || ~isfield(AnalysisResults.(sid),'OptoStim'), continue; end
        OS = AnalysisResults.(sid).OptoStim;
        for c = 1:numel(catsPresent)
            S = OS.(catsPresent{c});
            L = local_first_mean_length(S, sigDefs);
            if ~isempty(L)
                Fs = 30; dur = (L-1)/Fs;  % typical 30 Hz, ~901 samples => 30 s window
                tRef = linspace(-dur/2, +dur/2, L);
                break;
            end
        end
        if ~isempty(tRef), break; end
    end
end

if isempty(tRef)
    warning('Cannot establish time base for population plot.'); 
    return;
end

% ---------- gather per-subject data into G.(sig).(cat) [nSub x T] ----------
T = numel(tRef);
sigNames = fieldnames(sigDefs);
for s = 1:numel(sigNames)
    for c = 1:numel(catsPresent)
        G.(sigNames{s}).(catsPresent{c}) = nan(numel(subIDs), T);
    end
end

for i = 1:numel(subIDs)
    sid = subIDs{i};
    if ~isfield(AnalysisResults, sid) || ~isfield(AnalysisResults.(sid),'OptoStim'), continue; end
    OS = AnalysisResults.(sid).OptoStim;
    for c = 1:numel(catsPresent)
        ck = catsPresent{c};
        if ~isfield(OS, ck), continue; end
        S = OS.(ck);

        % category time base (fallback to tRef)
        if isfield(S, 'timeVector') && ~isempty(S.timeVector)
            ts = S.timeVector(:)'; 
        else
            ts = tRef;
        end

        % each signal
        for s = 1:numel(sigNames)
            sName = sigNames{s};
            % try the paths in order
            m = [];
            paths = sigDefs.(sName);
            for p = 1:size(paths,1)
                main = paths{p,1}; sub = paths{p,2};
                if ~isfield(S, main), continue; end
                node = S.(main);
                if isempty(sub)
                    if isfield(node,'Mean'), m = node.Mean; end
                else
                    if isfield(node, sub) && isfield(node.(sub),'Mean'), m = node.(sub).Mean; end
                end
                if ~isempty(m), break; end
            end
            if isempty(m), continue; end
            m = m(:)';

            % optional re-basing
            if REBASE_ON_LOAD && ~isempty(m)
                if numel(ts) ~= numel(m)
                    ts = linspace(tRef(1), tRef(end), numel(m));  % fallback if needed
                end
                mask = ts >= PRE_WIN(1) & ts <= PRE_WIN(2);
                if ~any(mask)
                    [~,ix] = min(abs(ts - mean(PRE_WIN)));
                    mask = false(size(ts)); mask(ix) = true;
                end
                m = m - mean(m(mask), 'omitnan');
            end

            % align to tRef (only if needed)
            if numel(m) == T && numel(ts) == T && max(abs(ts - tRef)) < 1e-9
                G.(sName).(ck)(i,:) = m;
            else
                try
                    if numel(ts) ~= numel(m)
                        % assume uniform coverage over [tRef(1), tRef(end)]
                        ts = linspace(tRef(1), tRef(end), numel(m));
                    end
                    G.(sName).(ck)(i,:) = interp1(ts, m, tRef, 'linear', 'extrap');
                catch
                    % leave as NaN
                end
            end
        end
    end
end

% ---------- subject means ----------
for s = 1:numel(sigNames)
    for c = 1:numel(catsPresent)
        M.(sigNames{s}).(catsPresent{c}) = mean(G.(sigNames{s}).(catsPresent{c}), 1, 'omitnan');
        N.(sigNames{s}).(catsPresent{c}) = sum(~isnan(G.(sigNames{s}).(catsPresent{c})(:,1)));
    end
end

% ---------- plot ----------
summaryFigure = figure('Name','OptoStim Population (Categories)','Color','w','Position',[100 100 1100 850]);

% pick colors for up to 4 categories (recycle if fewer)
colors = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.50 0.50 0.50];
LW = 1.6;

% dynamic titles & ylabels
panels = {'P_NE_CBV','P_NE_GFP','Pupil','whiskerAngle'};
titles = { ...
    'CBV (NE-aligned)', ...
    gfpPanelTitle, ...
    'Pupil (z)', ...
    'Whisker' ...
};
ylabs  = {'CBV (%)', gfpYlab, 'z-score', 'Angle'};

for p = 1:numel(panels)
    sp = subplot(2,2,p); hold(sp,'on');
    sName = panels{p};
    if ~isfield(M, sName)
        title(sp,[titles{p} ' (no data)']); axis(sp,'square'); continue;
    end
    leg = {};
    for c = 1:numel(catsPresent)
        cName = catsPresent{c};
        y = M.(sName).(cName);
        if isempty(y) || all(isnan(y)), continue; end
        plot(tRef, y, 'LineWidth', LW, 'Color', colors(mod(c-1,size(colors,1))+1,:));
        leg{end+1} = sprintf('%s (N=%d)', cName, N.(sName).(cName)); %#ok<AGROW>
    end
    xline(0,':','Color',[0.3 0.3 0.3]);
    xlim([tRef(1) tRef(end)]);
    xlabel('Time (s)'); ylabel(ylabs{p}); title(titles{p}); axis square
    if ~isempty(leg), legend(leg,'Location','best'); legend boxoff; end
end

% ---------- save ----------
FigInital = strfind(rootFolder,'\');
ManipulationType = rootFolder(FigInital(end)+1:end);
if strcmpi(saveFigs,'y')
    dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    if ~exist(dirpath,'dir'), mkdir(dirpath); end
    savefig(summaryFigure, [dirpath ManipulationType '_OptoStim_Population_Categories.fig']);
    print('-painters','-dpdf','-fillpage', [dirpath ManipulationType '_OptoStim_Population_Categories'])
    saveas(summaryFigure, fullfile(dirpath, [ManipulationType '_OptoStim_Population_Categories.png']));
    close(summaryFigure)
end
end

% ---------- helpers ----------
function L = local_first_mean_length(S, sigDefs)
L = [];
sigNames = fieldnames(sigDefs);
for s = 1:numel(sigNames)
    paths = sigDefs.(sigNames{s});
    for p = 1:size(paths,1)
        main = paths{p,1}; sub = paths{p,2};
        if ~isfield(S, main), continue; end
        node = S.(main);
        if isempty(sub)
            if isfield(node,'Mean'), L = numel(node.Mean); return; end
        else
            if isfield(node, sub) && isfield(node.(sub),'Mean')
                L = numel(node.(sub).Mean); return;
            end
        end
    end
end
end
