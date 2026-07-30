function PlotCoherence_AnimalAverage_Overlay(AnalysisResults, animalIDs, pairType, saveFigs, rootFolder, delim)
% PlotCoherence_AnimalAverage_Overlay
% -------------------------------------------------------------------------
% Plot animal-average coherence overlaying:
%   - Alert
%   - All
%   - Asleep
%
% INPUTS
%   AnalysisResults : results struct
%   animalIDs       : cell array of animal IDs
%   pairType        : 'NE_CBV_NE_GFP' | 'ACh_CBV_ACh_GFP' | ...
%   saveFigs        : true/false
%   rootFolder      : root save folder
%   delim           : file separator
%
% EXAMPLE
%   PlotCoherence_AnimalAverage_Overlay(AnalysisResults, FPanimalIDs, ...
%       'NE_CBV_NE_GFP', true, rootFolder, delim)
% -------------------------------------------------------------------------

if nargin < 4 || isempty(saveFigs)
    saveFigs = false;
end
if nargin < 5
    rootFolder = pwd;
end
if nargin < 6
    delim = filesep;
end

[pairLabel1, pairLabel2] = resolvePairTypeLocal(pairType);

states = {'Alert','All','Asleep'};
stateColors.Alert  = [0.00, 0.45, 0.74];
stateColors.All    = [0.85, 0.33, 0.10];
stateColors.Asleep = [0.47, 0.67, 0.19];

stateData = struct();

for ss = 1:numel(states)
    state = states{ss};
    allC = {};
    allF = {};

    for aa = 1:numel(animalIDs)
        animalID = animalIDs{aa};

        if ~isfield(AnalysisResults, animalID)
            continue
        end
        if ~isfield(AnalysisResults.(animalID), 'Coherence')
            continue
        end
        if ~isfield(AnalysisResults.(animalID).Coherence, state)
            continue
        end
        if ~isfield(AnalysisResults.(animalID).Coherence.(state), pairLabel1)
            continue
        end
        if ~isfield(AnalysisResults.(animalID).Coherence.(state).(pairLabel1), pairLabel2)
            continue
        end

        node = AnalysisResults.(animalID).Coherence.(state).(pairLabel1).(pairLabel2);

        if ~isfield(node,'C') || ~isfield(node,'f')
            continue
        end
        if isempty(node.C) || isempty(node.f)
            continue
        end

        C = node.C(:);
        f = node.f(:);

        if any(isnan(C)) || any(isnan(f))
            continue
        end

        allC{end+1,1} = C; %#ok<AGROW>
        allF{end+1,1} = f; %#ok<AGROW>
    end

    if isempty(allC)
        stateData.(state).f = [];
        stateData.(state).meanC = [];
        stateData.(state).semC = [];
        stateData.(state).n = 0;
        continue
    end

    % use common frequency axis from shortest valid vector
    minLen = inf;
    minIdx = 1;
    for ii = 1:numel(allF)
        thisLen = min(numel(allF{ii}), numel(allC{ii}));
        if thisLen < minLen
            minLen = thisLen;
            minIdx = ii;
        end
    end

    fCommon = allF{minIdx}(1:minLen);
    cMat = nan(minLen, numel(allC));

    for ii = 1:numel(allC)
        thisC = allC{ii};
        thisF = allF{ii};

        L = min([numel(thisC), numel(thisF), minLen]);
        if L < minLen
            continue
        end

        % if frequency vectors differ slightly, interpolate
        if numel(thisF) >= L && max(abs(thisF(1:minLen) - fCommon)) > 1e-10
            try
                cInterp = interp1(thisF(:), thisC(:), fCommon(:), 'linear', nan);
                cMat(:,ii) = cInterp(:);
            catch
                cMat(:,ii) = thisC(1:minLen);
            end
        else
            cMat(:,ii) = thisC(1:minLen);
        end
    end

    meanC = mean(cMat, 2, 'omitnan');
    nPerFreq = sum(~isnan(cMat), 2);
    semC = std(cMat, 0, 2, 'omitnan') ./ sqrt(max(nPerFreq,1));

    stateData.(state).f = fCommon;
    stateData.(state).meanC = meanC;
    stateData.(state).semC = semC;
    stateData.(state).n = size(cMat,2);
    stateData.(state).animalMat = cMat;
end

%% plot
fig = figure('Color','w');
ax = axes(fig);
hold(ax,'on');

legendHandles = [];
legendText = {};

for ss = 1:numel(states)
    state = states{ss};

    f = stateData.(state).f;
    meanC = stateData.(state).meanC;
    semC = stateData.(state).semC;
    nAnimals = stateData.(state).n;

    if isempty(f) || isempty(meanC)
        continue
    end

    upper = meanC + semC;
    lower = meanC - semC;

    patch([f; flipud(f)], [upper; flipud(lower)], stateColors.(state), ...
        'FaceAlpha', 0.20, 'EdgeColor', 'none', 'Parent', ax);

    h = plot(ax, f, meanC, 'LineWidth', 2);
    h.Color = stateColors.(state);

    legendHandles(end+1) = h; %#ok<AGROW>
    legendText{end+1} = sprintf('%s (n=%d)', state, nAnimals); %#ok<AGROW>
end

xlabel(ax,'Frequency (Hz)');
ylabel(ax,'Coherence');
title(ax, sprintf('%s vs %s coherence', strrep(pairLabel1,'_',' '), strrep(pairLabel2,'_',' ')));

xlim(ax,[0 1]);
ylim(ax,[0 1]);
axis(ax,'square');
box(ax,'off');
set(ax,'FontSize',12,'LineWidth',1);

if ~isempty(legendHandles)
    legend(ax, legendHandles, legendText, 'Box','off', 'Location','best');
end

%% optional save
if saveFigs
    saveDir = fullfile(rootFolder, 'Summary Figures', 'Coherence');
    if ~exist(saveDir,'dir')
        mkdir(saveDir);
    end

    fileBase = sprintf('Coherence_Overlay_%s_%s_vs_%s', pairType, pairLabel1, pairLabel2);
    savefig(fig, fullfile(saveDir, [fileBase '.fig']));
    print(fig, fullfile(saveDir, [fileBase '.png']), '-dpng', '-r300');
end

end

%% ========================================================================
function [sig1Type, sig2Type] = resolvePairTypeLocal(pairType)
switch char(pairType)
    case 'NE_CBV_NE_GFP'
        sig1Type = 'NE_CBV';
        sig2Type = 'NE_GFP';
    case 'ACh_CBV_ACh_GFP'
        sig1Type = 'ACh_CBV';
        sig2Type = 'ACh_GFP';
    case 'NE_GFP_Pupil'
        sig1Type = 'NE_GFP';
        sig2Type = 'Pupil';
    case 'ACh_GFP_Pupil'
        sig1Type = 'ACh_GFP';
        sig2Type = 'Pupil';
    otherwise
        error('Unknown pairType: %s', pairType);
end
end