function [StatsResults, figBarCBV, figBarPupil] = StatsCoherence_ChunkedSingleBaseline_MultiPair(rootFolder, FP_animalIDs, SpectralResults, varargin)
% StatsCoherence_ChunkedSingleBaseline_MultiPair
% -------------------------------------------------------------------------
% Band-averaged coherence stats and grouped bar plots with animal dots.
% Uses ACTUAL saved pair keys from SpectralResults.
% -------------------------------------------------------------------------

p = inputParser;
addParameter(p,'band',[0 0.5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'includeRest',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'saveFigs',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'fontName','Arial',@(s)ischar(s)||isstring(s));
addParameter(p,'fontSize',14,@(x)isnumeric(x)&&isscalar(x));
parse(p,varargin{:});
opt = p.Results;

stateNames = {'Alert','Asleep','All','NREM','REM'};
if logical(opt.includeRest)
    stateNames = [{'Rest'}, stateNames];
end

pairGroups.CBV = {'NE_CBV_vs_NE_GFP','ACh_CBV_vs_ACh_GFP','NE_CBV_vs_Pupil'};
pairGroups.Pupil = {'NE_GFP_vs_Pupil','ACh_GFP_vs_Pupil'};
pairLabels = getPairLabels();

saveDir = fullfile(rootFolder,'PSD_Coherence_ChunkedSingleBaseline');
if ~exist(saveDir,'dir')
    mkdir(saveDir);
end

StatsResults = struct();
StatsResults.CBV.tbl = buildBandTable(FP_animalIDs, SpectralResults, pairGroups.CBV, stateNames, opt.band, pairLabels);
StatsResults.Pupil.tbl = buildBandTable(FP_animalIDs, SpectralResults, pairGroups.Pupil, stateNames, opt.band, pairLabels);

StatsResults.CBV.glme = [];
StatsResults.Pupil.glme = [];
if ~isempty(StatsResults.CBV.tbl) && height(StatsResults.CBV.tbl) > 0
    StatsResults.CBV.glme = fitglme(StatsResults.CBV.tbl, 'Value ~ 1 + Pair*State + (1|Animal)');
end
if ~isempty(StatsResults.Pupil.tbl) && height(StatsResults.Pupil.tbl) > 0
    StatsResults.Pupil.glme = fitglme(StatsResults.Pupil.tbl, 'Value ~ 1 + Pair*State + (1|Animal)');
end

StatsResults.CBV.posthoc = runPosthocPairedT(StatsResults.CBV.tbl);
StatsResults.Pupil.posthoc = runPosthocPairedT(StatsResults.Pupil.tbl);

figBarCBV = makeBarFigure(StatsResults.CBV.tbl, pairGroups.CBV, stateNames, 'CBV coherence', pairLabels, opt);
figBarPupil = makeBarFigure(StatsResults.Pupil.tbl, pairGroups.Pupil, stateNames, 'Pupil coherence', pairLabels, opt);

if logical(opt.saveFigs)
    saveFigureSet(figBarCBV, fullfile(saveDir,'BandCoherence_Bars_CBV'));
    saveFigureSet(figBarPupil, fullfile(saveDir,'BandCoherence_Bars_Pupil'));
    save(fullfile(saveDir,'BandCoherence_Stats.mat'),'StatsResults','-v7.3');
end
end

function tbl = buildBandTable(FP_animalIDs, SpectralResults, pairKeys, stateNames, band, pairLabels)
Animal = {}; Pair = {}; State = {}; Value = [];
for aa = 1:numel(FP_animalIDs)
    animalID = FP_animalIDs{aa};
    if ~isfield(SpectralResults,animalID) || ~isfield(SpectralResults.(animalID),'pairs')
        continue
    end
    for pp = 1:numel(pairKeys)
        pairKey = pairKeys{pp};
        if ~isfield(SpectralResults.(animalID).pairs,pairKey)
            continue
        end
        for ss = 1:numel(stateNames)
            stateName = stateNames{ss};
            if ~isfield(SpectralResults.(animalID).pairs.(pairKey).states,stateName)
                continue
            end
            S = SpectralResults.(animalID).pairs.(pairKey).states.(stateName);
            if isempty(S.f) || isempty(S.C_mean)
                continue
            end
            use = S.f >= band(1) & S.f <= band(2);
            if ~any(use)
                continue
            end
            val = mean(S.C_mean(use),'omitnan');
            if ~isfinite(val)
                continue
            end
            Animal{end+1,1} = animalID; %#ok<AGROW>
            Pair{end+1,1} = pairLabels.(pairKey); %#ok<AGROW>
            State{end+1,1} = stateName; %#ok<AGROW>
            Value(end+1,1) = val; %#ok<AGROW>
        end
    end
end

if isempty(Value)
    tbl = table(categorical.empty(0,1), categorical.empty(0,1), categorical.empty(0,1), zeros(0,1), ...
        'VariableNames', {'Animal','Pair','State','Value'});
else
    tbl = table(categorical(Animal), categorical(Pair), categorical(State), Value, ...
        'VariableNames', {'Animal','Pair','State','Value'});
end
end

function posthocTbl = runPosthocPairedT(tbl)
if isempty(tbl) || height(tbl) == 0
    posthocTbl = table();
    return
end

pairs = categories(tbl.Pair);
states = categories(tbl.State);
rows = {};

for ss = 1:numel(states)
    stateName = states{ss};
    sub = tbl(tbl.State == stateName, :);
    for p1 = 1:numel(pairs)-1
        for p2 = p1+1:numel(pairs)
            A = sub(sub.Pair == pairs{p1}, {'Animal','Value'});
            B = sub(sub.Pair == pairs{p2}, {'Animal','Value'});
            [commonAnimals, ia, ib] = intersect(string(A.Animal), string(B.Animal), 'stable');
            if numel(commonAnimals) < 2
                continue
            end
            x = A.Value(ia);
            y = B.Value(ib);
            [~,p,~,stats] = ttest(x,y);
            rows(end+1,:) = {stateName, pairs{p1}, pairs{p2}, numel(commonAnimals), mean(x,'omitnan'), mean(y,'omitnan'), mean(x-y,'omitnan'), stats.tstat, stats.df, p}; %#ok<AGROW>
        end
    end
end

if isempty(rows)
    posthocTbl = table();
    return
end

posthocTbl = cell2table(rows, 'VariableNames', {'State','Pair1','Pair2','N','Mean1','Mean2','MeanDiff','Tstat','DF','P'});
m = height(posthocTbl);
posthocTbl.P_Bonf = min(posthocTbl.P * m, 1);
end

function fig = makeBarFigure(tbl, pairKeys, stateNames, figName, pairLabels, opt)
fig = figure('Name',figName,'NumberTitle','off','Color','w');
ax = axes(fig); hold(ax,'on'); axis(ax,'square');

if isempty(tbl) || height(tbl) == 0
    title(ax,[figName ' (no data)'],'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');
    set(ax,'FontName',opt.fontName,'FontSize',opt.fontSize,'LineWidth',1.2,'Box','off','TickDir','out');
    return
end

pairLabelList = cell(size(pairKeys));
for ii = 1:numel(pairKeys)
    pairLabelList{ii} = pairLabels.(pairKeys{ii});
end

nStates = numel(stateNames);
nPairs = numel(pairKeys);
xCenters = 1:nStates;
barWidth = 0.75;
offsets = linspace(-barWidth/2, barWidth/2, nPairs+1);
offsets = offsets(1:end-1) + diff(offsets(1:2))/2;

pairColors = getPairColors();
legendHandles = gobjects(1,nPairs);

for pp = 1:nPairs
    means = nan(1,nStates);
    sems = nan(1,nStates);
    for ss = 1:nStates
        stateName = stateNames{ss};
        pairName = pairLabelList{pp};
        sub = tbl(tbl.Pair == categorical({pairName}) & tbl.State == categorical({stateName}), :);
        vals = sub.Value;
        means(ss) = mean(vals,'omitnan');
        if numel(vals) > 1
            sems(ss) = std(vals,0,'omitnan')/sqrt(numel(vals));
        end
    end

    x = xCenters + offsets(pp);
    legendHandles(pp) = bar(ax, x, means, 0.22, 'FaceColor', pairColors(pp,:), 'EdgeColor', 'none');
    errorbar(ax, x, means, sems, 'k', 'LineStyle', 'none', 'LineWidth', 1.2, 'CapSize', 8);

    for ss = 1:nStates
        stateName = stateNames{ss};
        pairName = pairLabelList{pp};
        sub = tbl(tbl.Pair == categorical({pairName}) & tbl.State == categorical({stateName}), :);
        vals = sub.Value;
        if isempty(vals)
            continue
        end
        jitter = linspace(-0.03,0.03,numel(vals));
        if numel(vals) == 1
            jitter = 0;
        end
        plot(ax, x(ss) + jitter, vals, 'o', 'MarkerSize', 5.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pairColors(pp,:), 'LineWidth', 1.0);
    end
end

set(ax,'XTick',xCenters,'XTickLabel',stateNames,'FontName',opt.fontName,'FontSize',opt.fontSize,'LineWidth',1.2,'Box','off','TickDir','out','XColor',[0 0 0],'YColor',[0 0 0]);
ylabel(ax, sprintf('Mean coherence (%.2f-%.2f Hz)', opt.band(1), opt.band(2)), 'FontName',opt.fontName,'FontSize',opt.fontSize);
title(ax, figName, 'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');
legend(ax, legendHandles, pairLabelList, 'Location','best', 'Box','off', 'FontName',opt.fontName,'FontSize',opt.fontSize);
xlim(ax,[0.5, nStates+0.5]);
end

function pairLabels = getPairLabels()
pairLabels = struct();
pairLabels.NE_CBV_vs_NE_GFP = 'NE vs CBV';
pairLabels.ACh_CBV_vs_ACh_GFP = 'ACh vs CBV';
pairLabels.NE_CBV_vs_Pupil = 'Pupil vs CBV';
pairLabels.NE_GFP_vs_Pupil = 'NE vs Pupil';
pairLabels.ACh_GFP_vs_Pupil = 'ACh vs Pupil';
end

function colors = getPairColors()
colors = [ ...
    0.85 0.15 0.15; ...
    0.10 0.45 0.90; ...
    0.55 0.20 0.80; ...
    0.15 0.65 0.20; ...
    0.95 0.55 0.05];
end

function saveFigureSet(fig, basePath)
set(fig,'Units','pixels','Position',get(0,'ScreenSize'),'PaperPositionMode','auto');
drawnow;
exportgraphics(fig,[basePath '.pdf'],'ContentType','vector');
exportgraphics(fig,[basePath '.png'],'Resolution',300);
savefig(fig,[basePath '.fig']);
end
