function Plot_OptoResults(mouseIDs, varargin)
% Plots AllOptostim + the 4 categories in one figure
p = inputParser; addParameter(p,'poolAcrossMice',true,@islogical); parse(p,varargin{:});
MainDirectory = pwd;
cats = {'AllOptostim','PreActive','PreInactive','InactiveToActive','Inactive'};

figure('Name','OptoStim','Color','w'); tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

for c=1:numel(cats)
    nm=cats{c};
    t=[]; CBV_NE=[]; CBV_ACh=[]; GFP_NE=[]; GFP_ACh=[];
    for m=1:numel(mouseIDs)
        animalID=mouseIDs{m};
        f=fullfile(MainDirectory,animalID,'CombinedImaging','OptoStim_results.mat');
        if ~exist(f,'file'), warning('Missing %s', f); continue; end
        S=load(f,'OptoStim_results'); if ~isfield(S,'OptoStim_results')||~isfield(S.OptoStim_results,animalID), continue; end
        R=S.OptoStim_results.(animalID); if ~isfield(R,nm), continue; end
        t=R.(nm).timeVector;
        if isfield(R.(nm),'CBV') && isfield(R.(nm).CBV,'P_NE')
            CBV_NE  = [CBV_NE;  R.(nm).CBV.P_NE.Zeroed];
        end
        if isfield(R.(nm),'CBV') && isfield(R.(nm).CBV,'P_ACh')
            CBV_ACh = [CBV_ACh; R.(nm).CBV.P_ACh.Zeroed];
        end
        if isfield(R.(nm),'GFP') && isfield(R.(nm).GFP,'P_NE')
            GFP_NE  = [GFP_NE;  R.(nm).GFP.P_NE.Zeroed];
        end
        if isfield(R.(nm),'GFP') && isfield(R.(nm).GFP,'P_ACh')
            GFP_ACh = [GFP_ACh; R.(nm).GFP.P_ACh.Zeroed];
        end
    end
    nexttile; hold on; title(['Opto - ' nm]);
    if isempty(t), text(0.5,0.5,'No data','HorizontalAlignment','center'); axis off; continue; end
    yyaxis left
    if ~isempty(CBV_NE),  plot_ci(t, nanmean(CBV_NE,1),  CBV_NE,  [0.7 0 0]); end
    if ~isempty(CBV_ACh), plot_ci(t, nanmean(CBV_ACh,1), CBV_ACh, [0.85 0.33 0.1]); end
    ylabel('\DeltaF/F CBV (%)')
    yyaxis right
    if ~isempty(GFP_NE),  plot_ci(t, nanmean(GFP_NE,1),  GFP_NE,  [0.2 0.6 0.2]); end
    if ~isempty(GFP_ACh), plot_ci(t, nanmean(GFP_ACh,1), GFP_ACh, [0 0.45 0.74]); end
    ylabel('\DeltaF/F GFP (%)'); xlabel('Time (s)'); xlim([t(1) t(end)]); axis square; box off
    legend({'CBV NE','CBV ACh','GFP NE','GFP ACh'},'Location','best'); legend boxoff
end

    function plot_ci(t, meanVec, mat, col)
        if isempty(mat), plot(t, meanVec,'-','Color',col,'LineWidth',2); return; end
        se = std(mat,0,1,'omitnan')./sqrt(size(mat,1));
        ci = tinv([0.025 0.975], max(size(mat,1)-1,1));
        y1 = meanVec + ci(1).*se; y2 = meanVec + ci(2).*se;
        fill([t fliplr(t)], [y1 fliplr(y2)], col,'FaceAlpha',0.15,'EdgeColor','none');
        plot(t, meanVec,'-','Color',col,'LineWidth',2);
    end
end
