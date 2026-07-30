function Plot_WhiskResults(mouseIDs, varargin)
p = inputParser; addParameter(p,'poolAcrossMice',true,@islogical); parse(p,varargin{:});
poolAcrossMice = p.Results.poolAcrossMice; %#ok<NASGU>

MainDirectory = pwd;
cats = {'Short','Intermediate','Long'};
figure('Name','Whisk','Color','w'); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

for c=1:numel(cats)
    nm=cats{c};
    t=[]; CBV_NE=[]; CBV_ACh=[]; GFP_NE=[]; GFP_ACh=[];
    for m=1:numel(mouseIDs)
        animalID=mouseIDs{m};
        f=fullfile(MainDirectory,animalID,'CombinedImaging','Whisk_results.mat');
        if ~exist(f,'file'), warning('Missing %s', f); continue; end
        S=load(f,'Whisk_results'); if ~isfield(S,'Whisk_results')||~isfield(S.Whisk_results,animalID), continue; end
        R=S.Whisk_results.(animalID); if ~isfield(R,nm), continue; end
        t=R.(nm).timeVector;
        CBV_NE  = [CBV_NE;  R.(nm).CBV.P_NE.Zeroed];
        CBV_ACh = [CBV_ACh; R.(nm).CBV.P_ACh.Zeroed];
        GFP_NE  = [GFP_NE;  R.(nm).GFP.P_NE.Zeroed];
        GFP_ACh = [GFP_ACh; R.(nm).GFP.P_ACh.Zeroed];
    end
    nexttile; hold on; title(['Whisk - ' nm]);
    if isempty(t), text(0.5,0.5,'No data','HorizontalAlignment','center'); axis off; continue; end
    yyaxis left
    plot_ci(t, nanmean(CBV_NE,1),  CBV_NE,  [0.7 0 0]);
    plot_ci(t, nanmean(CBV_ACh,1), CBV_ACh, [0.85 0.33 0.1]);
    ylabel('\DeltaF/F CBV (%)')
    yyaxis right
    plot_ci(t, nanmean(GFP_NE,1),  GFP_NE,  [0.2 0.6 0.2]);
    plot_ci(t, nanmean(GFP_ACh,1), GFP_ACh, [0 0.45 0.74]);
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
