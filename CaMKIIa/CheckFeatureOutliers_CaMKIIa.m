function Report = CheckFeatureOutliers_CaMKIIa(AnalysisResults,animalIDs,varargin)
% CheckFeatureOutliers_CaMKIIa
%
% Find which animals / which individual events drive absurdly large values in
% the event-feature bar plots (OriginalFeatures_CaMKIIa).
%
% INPUT
%   AnalysisResults : struct with AnalysisResults.(animalID).EventFeatures
%                     (from features_compact.mat or features_full.mat)
%   animalIDs       : cellstr, e.g. FP_animalIDs
%
% EXAMPLE (run from the data root)
%   S = load(fullfile('CaMKIIa_Analysis','features_compact.mat'),'BlockResults');
%   ids = fieldnames(S.BlockResults)';
%   for ii = 1:numel(ids), AR.(ids{ii}).EventFeatures = S.BlockResults.(ids{ii}); end
%   R = CheckFeatureOutliers_CaMKIIa(AR,ids,'featureName','peak','baselineMode','BoutBL');
%
% OPTIONS (name/value)
%   featureName     'peak' | 'p2p' | 'mean' | 'median' | 'std'    (default 'peak')
%   baselineMode    'BoutBL' | 'EventBL' | 'RawFeats'              (default 'BoutBL')
%   eventThreshold  flag an event if |robust z| within its animal > this  (default 6)
%   animalThreshold flag an animal if |robust z| of its mean across animals > this (default 3.5)
%   absLimit        optional hard limit: flag any |value| > absLimit        (default [])
%   normMinDenom    same value used by OriginalFeatures for stim normalization (default 1e-6)
%   signalFilter    cellstr of signal names to keep, e.g. {'GFP.P_NE','CBV.P_ACh'} (default all)
%   plotRawTraces   plot Raw epochs of flagged events when a FULL cache is used (default true)
%   makeFigures     true/false (default true)
%   outputFolder    where CSV/PNG files are written (default pwd)
%
% OUTPUT  Report struct (also written as CSV):
%   AnimalSummary   one row per Event x Signal x Animal (n, mean, median, min, max, z-scores,
%                   mean without flagged events, share of the mean carried by the largest event)
%   EventOutliers   every flagged event with its index inside that animal's vector
%   StimDenominator per-animal Stim mean used by the stim-NORMALIZED bar plot; tiny values
%                   there create absurdly large normalized bars
%
% NOTE EventIndex = position of the event inside that animal/event/signal vector (same order as
% the event list used by CalculateFeatures). Per-event file IDs/onset times are not stored in
% the feature cache. With a FULL cache the Raw epochs are available (see plotRawTraces).

p = inputParser;
p.addParameter('featureName','peak',@(x)ischar(x)||isstring(x));
p.addParameter('baselineMode','BoutBL',@(x)ischar(x)||isstring(x));
p.addParameter('eventThreshold',6,@isnumeric);
p.addParameter('animalThreshold',3.5,@isnumeric);
p.addParameter('absLimit',[],@isnumeric);
p.addParameter('normMinDenom',1e-6,@isnumeric);
p.addParameter('signalFilter',{},@iscell);
p.addParameter('plotRawTraces',true,@islogical);
p.addParameter('makeFigures',true,@islogical);
p.addParameter('outputFolder',pwd,@(x)ischar(x)||isstring(x));
p.parse(varargin{:});
o = p.Results;
o.featureName = char(o.featureName); o.baselineMode = char(o.baselineMode);
o.outputFolder = char(o.outputFolder);
if ~isfolder(o.outputFolder), mkdir(o.outputFolder); end

%% 1) Collect every per-event value into one long table
A = strings(0,1); EV = strings(0,1); SG = strings(0,1); IDX = zeros(0,1); VAL = zeros(0,1);
for aa = 1:numel(animalIDs)
    id = animalIDs{aa};
    if ~isfield(AnalysisResults,id) || ~isfield(AnalysisResults.(id),'EventFeatures')
        warning('CheckFeatureOutliers:NoFeatures','No EventFeatures for %s; skipped.',id);
        continue
    end
    hits = collectFeature(AnalysisResults.(id).EventFeatures,{},o.featureName,o.baselineMode);
    for hh = 1:numel(hits)
        path = hits{hh}.path; v = hits{hh}.values;
        rest = path(2:end); rest(strcmpi(rest,o.baselineMode)) = [];
        sig = strjoin(rest,'.'); if isempty(sig), sig = '(root)'; end
        if ~isempty(o.signalFilter) && ~any(strcmp(sig,o.signalFilter)), continue; end
        n = numel(v);
        A(end+1:end+n,1) = string(id); %#ok<AGROW>
        EV(end+1:end+n,1) = string(path{1}); %#ok<AGROW>
        SG(end+1:end+n,1) = string(sig); %#ok<AGROW>
        IDX(end+1:end+n,1) = (1:n)'; %#ok<AGROW>
        VAL(end+1:end+n,1) = v; %#ok<AGROW>
    end
end
assert(~isempty(VAL),['No values found for feature "%s" under baseline mode "%s". ' ...
    'Check the names (EventFeatures.<event>.<baselineMode>.<signal>.<feature>).'], ...
    o.featureName,o.baselineMode);
T = table(A,EV,SG,IDX,VAL,'VariableNames',{'Animal','Event','Signal','EventIndex','Value'});
T.RobustZ = nan(height(T),1);
T.Flag = false(height(T),1);
T.NonFinite = ~isfinite(T.Value);

%% 2) Event-level outliers (inside each animal, per Event x Signal)
groupKey = T.Event + "|" + T.Signal;
groups = unique(groupKey,'stable');
for gg = 1:numel(groups)
    for aa = 1:numel(animalIDs)
        idx = find(groupKey==groups(gg) & T.Animal==string(animalIDs{aa}));
        if isempty(idx), continue; end
        v = T.Value(idx);
        flag = ~isfinite(v);
        if numel(idx) >= 5
            z = robustZ(v);
            T.RobustZ(idx) = z;
            flag = flag | abs(z) > o.eventThreshold;
        end
        if ~isempty(o.absLimit)
            flag = flag | abs(v) > o.absLimit;
        end
        T.Flag(idx) = flag;
    end
end

%% 3) Animal-level summary (what the bar plot actually averages)
rows = {};
for gg = 1:numel(groups)
    gIdx = find(groupKey==groups(gg));
    animalsHere = unique(T.Animal(gIdx),'stable');
    means = nan(numel(animalsHere),1);
    for kk = 1:numel(animalsHere)
        means(kk) = mean(T.Value(gIdx(T.Animal(gIdx)==animalsHere(kk))),'omitnan');
    end
    zAnimal = nan(size(means));
    if numel(means) >= 4, zAnimal = robustZ(means); end
    for kk = 1:numel(animalsHere)
        idx = gIdx(T.Animal(gIdx)==animalsHere(kk));
        v = T.Value(idx); good = isfinite(v);
        mu = mean(v,'omitnan'); md = median(v,'omitnan');
        keep = good & ~T.Flag(idx);
        muClean = mean(v(keep),'omitnan');
        share = NaN;
        if any(good) && sum(abs(v(good)))>0, share = max(abs(v(good)))/sum(abs(v(good))); end
        parts = split(groups(gg),'|');
        rows(end+1,:) = {char(animalsHere(kk)),char(parts(1)),char(parts(2)),numel(v), ...
            nnz(~good),mu,md,min(v,[],'omitnan'),max(v,[],'omitnan'), ...
            nnz(T.Flag(idx)),muClean,share,zAnimal(kk), ...
            isfinite(zAnimal(kk)) && abs(zAnimal(kk))>o.animalThreshold}; %#ok<AGROW>
    end
end
AnimalSummary = cell2table(rows,'VariableNames',{'Animal','Event','Signal','N', ...
    'NNonFinite','Mean','Median','Min','Max','NFlaggedEvents','MeanWithoutFlagged', ...
    'ShareOfLargestEvent','AnimalRobustZ','AnimalFlag'});
AnimalSummary = sortrows(AnimalSummary,{'AnimalFlag','NFlaggedEvents'},{'descend','descend'});

EventOutliers = T(T.Flag,:);
[~,ord] = sort(abs(EventOutliers.Value),'descend','MissingPlacement','last');
EventOutliers = EventOutliers(ord,:);

%% 4) Stim-normalized plot check (OriginalFeatures divides each mouse by its own Stim mean)
StimDenominator = table();
isStim = T.Event=="Stim";
if any(isStim)
    sigs = unique(T.Signal(isStim),'stable');
    drows = {};
    for ss = 1:numel(sigs)
        idxS = find(isStim & T.Signal==sigs(ss));
        an = unique(T.Animal(idxS),'stable');
        den = nan(numel(an),1);
        for kk = 1:numel(an)
            den(kk) = mean(T.Value(idxS(T.Animal(idxS)==an(kk))),'omitnan');
        end
        medAbs = median(abs(den),'omitnan');
        for kk = 1:numel(an)
            tiny = abs(den(kk)) <= o.normMinDenom || abs(den(kk)) < 0.05*medAbs;
            drows(end+1,:) = {char(an(kk)),char(sigs(ss)),den(kk),medAbs,tiny}; %#ok<AGROW>
        end
    end
    StimDenominator = cell2table(drows,'VariableNames', ...
        {'Animal','Signal','StimMean','MedianAbsStimMeanAcrossAnimals','TinyDenominator'});
    StimDenominator = sortrows(StimDenominator,'TinyDenominator','descend');
end

Report = struct('Values',T,'AnimalSummary',AnimalSummary,'EventOutliers',EventOutliers, ...
    'StimDenominator',StimDenominator,'options',o);

%% 5) Save + print
tag = sprintf('%s_%s',o.featureName,o.baselineMode);
writetable(AnimalSummary,fullfile(o.outputFolder,['OutlierCheck_AnimalSummary_' tag '.csv']));
writetable(EventOutliers,fullfile(o.outputFolder,['OutlierCheck_EventOutliers_' tag '.csv']));
if ~isempty(StimDenominator)
    writetable(StimDenominator,fullfile(o.outputFolder,['OutlierCheck_StimDenominator_' tag '.csv']));
end

fprintf('\n=== Feature outlier check: %s | %s ===\n',o.featureName,o.baselineMode);
fprintf('%d values, %d flagged events, %d non-finite values.\n',height(T),nnz(T.Flag),nnz(T.NonFinite));
bad = AnimalSummary(AnimalSummary.AnimalFlag,:);
if isempty(bad)
    fprintf('No animal mean is a robust outlier across animals (threshold %.1f).\n',o.animalThreshold);
else
    fprintf('Animals whose MEAN is an outlier across animals:\n'); disp(bad(:,{'Animal','Event','Signal','N','Mean','Median','MeanWithoutFlagged','ShareOfLargestEvent','AnimalRobustZ'}));
end
if ~isempty(EventOutliers)
    fprintf('Largest flagged events (full list in the CSV):\n');
    disp(EventOutliers(1:min(15,height(EventOutliers)),{'Animal','Event','Signal','EventIndex','Value','RobustZ'}));
end
if ~isempty(StimDenominator) && any(StimDenominator.TinyDenominator)
    fprintf(['WARNING: tiny Stim means found. The Stim-NORMALIZED bar plot divides by these, ' ...
        'so they create huge normalized bars:\n']);
    disp(StimDenominator(StimDenominator.TinyDenominator,:));
end

%% 6) Figures
if o.makeFigures
    sigList = unique(T.Signal,'stable');
    for ss = 1:numel(sigList)
        evs = unique(T.Event(T.Signal==sigList(ss)),'stable');
        fig = figure('Color','w','Name',char(sigList(ss)),'Position',[80 80 1500 850]);
        tl = tiledlayout(fig,'flow','TileSpacing','compact','Padding','compact');
        title(tl,sprintf('%s | %s | %s   (red = flagged event, black diamond = animal mean)', ...
            sigList(ss),o.featureName,o.baselineMode),'Interpreter','none');
        for ee = 1:numel(evs)
            ax = nexttile(tl); hold(ax,'on');
            m = T.Signal==sigList(ss) & T.Event==evs(ee);
            for aa = 1:numel(animalIDs)
                ma = m & T.Animal==string(animalIDs{aa});
                if ~any(ma), continue; end
                v = T.Value(ma); fl = T.Flag(ma);
                x = aa + (rand(size(v))-0.5)*0.5;
                scatter(ax,x(~fl),v(~fl),12,[0.45 0.45 0.45],'filled','MarkerFaceAlpha',0.5);
                scatter(ax,x(fl),v(fl),30,[0.85 0.1 0.1],'filled');
                plot(ax,aa,mean(v,'omitnan'),'kd','MarkerFaceColor','k','MarkerSize',7);
            end
            set(ax,'XTick',1:numel(animalIDs),'XTickLabel',animalIDs,'XTickLabelRotation',60, ...
                'FontSize',9,'Box','off');
            title(ax,char(evs(ee)),'Interpreter','none'); ylabel(ax,o.featureName);
            xlim(ax,[0.3 numel(animalIDs)+0.7]);
        end
        safe = regexprep(char(sigList(ss)),'[^\w]','_');
        exportgraphics(fig,fullfile(o.outputFolder,['OutlierCheck_' tag '_' safe '.png']),'Resolution',200);
    end
end

%% 7) Raw epochs of flagged events (FULL cache only)
if o.plotRawTraces && ~isempty(EventOutliers)
    plotted = 0;
    keys = unique(EventOutliers.Animal + "|" + EventOutliers.Event + "|" + EventOutliers.Signal,'stable');
    for kk = 1:numel(keys)
        parts = split(keys(kk),'|'); id = char(parts(1)); evn = char(parts(2)); sig = char(parts(3));
        X = getRawMatrix(AnalysisResults,id,evn,sig);
        if isempty(X), continue; end
        sel = EventOutliers.Animal==parts(1) & EventOutliers.Event==parts(2) & EventOutliers.Signal==parts(3);
        ii = EventOutliers.EventIndex(sel); ii = ii(ii<=size(X,1));
        if isempty(ii), continue; end
        fig = figure('Color','w','Name',sprintf('%s %s %s raw',id,evn,sig),'Position',[100 100 900 500]);
        ax = axes(fig); hold(ax,'on');
        plot(ax,X','Color',[0.8 0.8 0.8]);
        plot(ax,X(ii,:)','r','LineWidth',1.2);
        title(ax,sprintf('%s | %s | %s: raw epochs (red = flagged, before baseline subtraction)',id,evn,sig),'Interpreter','none');
        xlabel(ax,'sample within epoch'); ylabel(ax,'raw signal'); box(ax,'off');
        exportgraphics(fig,fullfile(o.outputFolder,sprintf('OutlierCheck_Raw_%s_%s_%s.png',id,evn,regexprep(sig,'[^\w]','_'))),'Resolution',200);
        plotted = plotted + 1; if plotted >= 12, break; end
    end
    if plotted == 0
        fprintf('No Raw epochs available (compact cache). Use features_full.mat to plot flagged raw traces.\n');
    end
end
end

%% ============================ helpers ============================
function hits = collectFeature(node,path,feat,baselineMode)
hits = {};
if ~isstruct(node) || numel(node)~=1, return; end
f = fieldnames(node);
for k = 1:numel(f)
    nm = f{k}; v = node.(nm);
    if isstruct(v)
        hits = [hits collectFeature(v,[path {nm}],feat,baselineMode)]; %#ok<AGROW>
    elseif isnumeric(v) && strcmpi(nm,feat) && ~isempty(v) && any(strcmpi(path,baselineMode))
        hits{end+1} = struct('path',{path},'values',double(v(:))); %#ok<AGROW>
    end
end
end

function z = robustZ(x)
x = x(:); m = median(x,'omitnan');
s = 1.4826*median(abs(x-m),'omitnan');
if ~isfinite(s) || s==0, s = std(x,'omitnan'); end
if ~isfinite(s) || s==0
    z = zeros(size(x));
else
    z = (x-m)./s;
end
end

function X = getRawMatrix(AR,id,evn,sig)
% EventFeatures.<event>.Raw.<signal path> (only present in the FULL feature cache)
X = [];
try
    node = AR.(id).EventFeatures.(evn).Raw;
    for part = strsplit(sig,'.')
        node = node.(part{1});
    end
    if isnumeric(node) && ismatrix(node), X = double(node); end
catch
    X = [];
end
end
