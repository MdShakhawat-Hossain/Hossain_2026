function Plot_StimResults_Separated(mouseIDs, varargin)
% Plot per-stim-category responses (LPadSol, RPadSol, AudSol) pooled across mice.
p = inputParser;
addParameter(p,'poolAcrossMice',true,@islogical);
parse(p,varargin{:});
poolAcrossMice = p.Results.poolAcrossMice;

MainDirectory = pwd;
stimCats = {'LPadSol','RPadSol','AudSol'};
labels = {'Ipsi','Contra','Auditory'}; % only affects figure titles (not mixing)

% collect per category
dat = struct();
for m = 1:numel(mouseIDs)
    animalID = mouseIDs{m};
    combinedDir = fullfile(MainDirectory, animalID, 'CombinedImaging');
    f = fullfile(combinedDir,'Stim_results.mat');
    if ~exist(f,'file')
        warning('Missing %s', f); continue;
    end
    S=load(f,'Stim_results'); if ~isfield(S,'Stim_results')||~isfield(S.Stim_results,animalID), continue; end
    R=S.Stim_results.(animalID);
    for s=1:numel(stimCats)
        nm=stimCats{s};
        if ~isfield(R,nm), continue; end
        if ~isfield(dat,nm), dat.(nm)=struct('t',R.(nm).timeVector,'CBV_NE',[],'CBV_ACh',[],'GFP_NE',[],'GFP_ACh',[]); end
        dat.(nm).CBV_NE  = [dat.(nm).CBV_NE;   R.(nm).CBV.P_NE.Zeroed];
        dat.(nm).CBV_ACh = [dat.(nm).CBV_ACh;  R.(nm).CBV.P_ACh.Zeroed];
        dat.(nm).GFP_NE  = [dat.(nm).GFP_NE;   R.(nm).GFP.P_NE.Zeroed];
        dat.(nm).GFP_ACh = [dat.(nm).GFP_ACh;  R.(nm).GFP.P_ACh.Zeroed];
    end
end

% plot one figure with 3 panels
figure('Name','Stim (separated)','Color','w'); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
for s=1:numel(stimCats)
    nm=stimCats{s};
    nexttile; hold on; title(nm);
    if ~isfield(dat,nm), text(0.5,0.5,'No data','HorizontalAlignment','center'); axis off; continue; end
    t=dat.(nm).t;
    % CBV pooled (NE & ACh) shown separately (no mixing categories)
    left_color=[0.7 0 0]; right_color_NE=[0.2 0.6 0.2]; right_color_ACh=[0 0.45 0.74];

    yyaxis left
    plot_ci(t, nanmean(dat.(nm).CBV_NE,1),  dat.(nm).CBV_NE,  left_color);   % NE CBV
    plot_ci(t, nanmean(dat.(nm).CBV_ACh,1), dat.(nm).CBV_ACh, [0.85 0.33 0.1]); % ACh CBV
    ylabel('\DeltaF/F CBV (%)')

    yyaxis right
    plot_ci(t, nanmean(dat.(nm).GFP_NE,1),  dat.(nm).GFP_NE,  right_color_NE);
    plot_ci(t, nanmean(dat.(nm).GFP_ACh,1), dat.(nm).GFP_ACh, right_color_ACh);
    ylabel('\DeltaF/F GFP (%)'); xlabel('Time (s)'); xlim([t(1) t(end)]); axis square; box off
    legend({'CBV NE','CBV ACh','GFP NE','GFP ACh'},'Location','best'); legend boxoff
end

    function plot_ci(t, meanVec, mat, col)
        % simple 95% CI across EVENTS (rows)
        if isempty(mat), plot(t, meanVec,'-','Color',col,'LineWidth',2); return; end
        se = std(mat,0,1,'omitnan')./sqrt(size(mat,1));
        ci = tinv([0.025 0.975], max(size(mat,1)-1,1));
        y1 = meanVec + ci(1).*se; y2 = meanVec + ci(2).*se;
        fill([t fliplr(t)], [y1 fliplr(y2)], col,'FaceAlpha',0.15,'EdgeColor','none');
        plot(t, meanVec,'-','Color',col,'LineWidth',2);
    end
end
