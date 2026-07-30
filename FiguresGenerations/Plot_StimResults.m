function Plot_StimResults(mouseIDs, poolAcrossMice)
if nargin < 2, poolAcrossMice = false; end
rootFolder = pwd;
sols = {'LPadSol','RPadSol','AudSol'};
labels = sols;
cbvColor = [0.6350 0.0780 0.1840];
neColor  = [0.4660 0.6740 0.1880];
achColor = [0 0.4470 0.7410];

dataFilePerMouse = fullfile(rootFolder, mouseIDs{1}, 'CombinedImaging', 'Stim_results.mat'); %#ok<NASGU>
% per-mouse figures
if ~poolAcrossMice
    for m = 1:numel(mouseIDs)
        mid = mouseIDs{m};
        Sfile = fullfile(rootFolder, mid, 'CombinedImaging', 'Stim_results.mat');
        if ~exist(Sfile,'file'), warning('Missing %s', Sfile); continue; end
        S = load(Sfile); S = S.Stim_results;
        if ~isfield(S, mid), warning('Stim_results has no %s', mid); continue; end
        Ms = S.(mid);

        figure('Name',['Stim: ' mid],'Color','w','Position',[100 100 1100 360]);
        tiledlayout(1,3,'TileSpacing','compact','Padding','compact')
        for s = 1:numel(sols)
            nexttile; hold on
            if ~isfield(Ms, sols{s}), title([labels{s} ' (no data)']); axis off; continue; end
            R = Ms.(sols{s});
            t = R.timeVector(:)';
            CBV = []; if isfield(R,'CBV')
                if isfield(R.CBV,'P_NE')  && isfield(R.CBV.P_NE,'Zeroed'),  CBV=[CBV;R.CBV.P_NE.Zeroed]; end %#ok<AGROW>
                if isfield(R.CBV,'P_ACh') && isfield(R.CBV.P_ACh,'Zeroed'), CBV=[CBV;R.CBV.P_ACh.Zeroed]; end %#ok<AGROW>
            end
            NE  = iff(isfield(R,'GFP') && isfield(R.GFP,'P_NE')  && isfield(R.GFP.P_NE,'Zeroed'),  R.GFP.P_NE.Zeroed,  []);
            ACh = iff(isfield(R,'GFP') && isfield(R.GFP,'P_ACh') && isfield(R.GFP.P_ACh,'Zeroed'), R.GFP.P_ACh.Zeroed, []);
            plotMeanCI(t, CBV, cbvColor, 'left');  ylabel('\DeltaF/F CBV (%)');
            plotMeanCI(t, NE,  neColor,  'right');
            plotMeanCI(t, ACh, achColor, 'right'); ylabel('\DeltaF/F GFP (%)');
            title(labels{s}); xlim([min(t) max(t)]); axis square; box off
            legend({'CBV','NE','ACh'},'Location','best'); legend boxoff
        end
        sgtitle(['Stim — ' mid])
    end
% pooled across mice (per category)
else
    agg = struct();
    for s = 1:numel(sols)
        agg.(sols{s}).t=[]; agg.(sols{s}).CBV=[]; agg.(sols{s}).NE=[]; agg.(sols{s}).ACh=[];
    end

    for m = 1:numel(mouseIDs)
        mid = mouseIDs{m};
        Sfile = fullfile(rootFolder, mid, 'CombinedImaging', 'Stim_results.mat');
        if ~exist(Sfile,'file'), warning('Missing %s', Sfile); continue; end
        S = load(Sfile); S = S.Stim_results;
        if ~isfield(S, mid), continue; end
        Ms = S.(mid);
        for s = 1:numel(sols)
            if ~isfield(Ms, sols{s}), continue; end
            R = Ms.(sols{s});
            t = R.timeVector(:)'; if isempty(agg.(sols{s}).t), agg.(sols{s}).t=t; end
            CB=[]; if isfield(R,'CBV')
                if isfield(R.CBV,'P_NE')  && isfield(R.CBV.P_NE,'Zeroed'),  CB=[CB;R.CBV.P_NE.Zeroed]; end %#ok<AGROW>
                if isfield(R.CBV,'P_ACh') && isfield(R.CBV.P_ACh,'Zeroed'), CB=[CB;R.CBV.P_ACh.Zeroed]; end %#ok<AGROW>
            end
            if ~isempty(CB), agg.(sols{s}).CBV = cat(1, agg.(sols{s}).CBV, mean(CB,1,'omitnan')); end
            if isfield(R,'GFP') && isfield(R.GFP,'P_NE')  && isfield(R.GFP.P_NE,'Zeroed'),  agg.(sols{s}).NE  = cat(1, agg.(sols{s}).NE,  mean(R.GFP.P_NE.Zeroed,1,'omitnan')); end
            if isfield(R,'GFP') && isfield(R.GFP,'P_ACh') && isfield(R.GFP.P_ACh,'Zeroed'), agg.(sols{s}).ACh = cat(1, agg.(sols{s}).ACh, mean(R.GFP.P_ACh.Zeroed,1,'omitnan')); end
        end
    end

    figure('Name','Stim (pooled)','Color','w','Position',[100 100 1100 360]);
    tiledlayout(1,3,'TileSpacing','compact','Padding','compact')
    for s = 1:numel(sols)
        nexttile; hold on
        t = agg.(sols{s}).t;
        if isempty(t), title([labels{s} ' (no data)']); axis off; continue; end
        plotMeanCI(t, agg.(sols{s}).CBV, [0.6350 0.0780 0.1840], 'left');  ylabel('\DeltaF/F CBV (%)');
        plotMeanCI(t, agg.(sols{s}).NE,  [0.4660 0.6740 0.1880], 'right');
        plotMeanCI(t, agg.(sols{s}).ACh, [0 0.4470 0.7410],      'right'); ylabel('\DeltaF/F GFP (%)');
        title(labels{s}); xlim([min(t) max(t)]); axis square; box off
        legend({'CBV','NE','ACh'},'Location','best'); legend boxoff
    end
    sgtitle('Stim — pooled across mice')
end
end

function plotMeanCI(t, mat, col, whichAxis)
if isempty(mat), return; end
m = mean(mat,1,'omitnan');
N = sum(any(isfinite(mat),2));
se = std(mat,0,1,'omitnan')/max(1,sqrt(N));
ci = tinv([0.025 0.975], max(N-1,1));
y1 = m + ci(1).*se; y2 = m + ci(2).*se;
switch lower(whichAxis), case 'right', yyaxis right; otherwise, yyaxis left; end
plot(t, m, 'LineWidth',2, 'Color', col);
patch([t, fliplr(t)], [y1, fliplr(y2)], col, 'EdgeColor','none', 'FaceAlpha',0.18, 'HandleVisibility','off');
end

function out = iff(cond, a, b)
if cond, out = a; else, out = b; end
end
