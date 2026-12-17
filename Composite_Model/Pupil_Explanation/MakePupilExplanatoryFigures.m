function MakePupilExplanatoryFigures(R,P,folder,mode)
% Condition-specific within-cohort pupil explanation. Output as legible pages.
if ~isfolder(folder),mkdir(folder);end
keys=CombinedPlotUtils('keys');sc=CombinedPlotUtils('signalcolors');cols=[sc(1,:);sc(2,:);.00 .55 .60];
if strcmpi(mode,'Main'),prefix='MainFig_PupilExplained';else,prefix='S7_PupilExplained';end

for group=1:2
    if group==1,ids=1:5;label='StimulationAndVolitional';else,ids=6:9;label='StateTransitions';end
    [f,tl]=CombinedPlotUtils('figure',2,3);
    if group==1
        ax=nexttile(tl);CombinedPlotUtils('inputs',ax,R.training,[1 2],'Pupil_NEACh');CombinedPlotUtils('fitlimits',ax,R.training.time,R.cfg.fitWindowSec);title(ax,'Pupil / NE / ACh inputs | Contra fit','FontSize',8,'FontWeight','normal');
    end
    for ii=ids
        ax=nexttile(tl);[D,~]=CombinedPlotUtils('data',R,keys{ii});hold(ax,'on');
        plot(ax,D.time,D.Pupil_NEACh,'Color',[0 0 0],'LineWidth',1.7,'LineStyle','-','DisplayName','Obs pupil');
        for j=1:3,plot(ax,D.time,P.results{ii,j}.prediction,'Color',cols(j,:),'LineWidth',1.3,'LineStyle','-','DisplayName',P.models{j});end
        title(ax,CombinedPlotUtils('shortlabel',keys{ii}),'FontSize',8,'FontWeight','normal');xlabel(ax,'Time (s)');ylabel(ax,'Pupil z-diameter');
        if ii==1,CombinedPlotUtils('fitlimits',ax,D.time,R.cfg.fitWindowSec);else,CombinedPlotUtils('limits',ax,D.time);end
        CombinedPlotUtils('style',ax);
        if ii==ids(1),CombinedPlotUtils('legend',tl,ax);end
    end
    CombinedPlotUtils('save',f,folder,[prefix '_Predictions_' label]);
end

for signal=1:2
    for group=1:2
        if group==1,ids=1:5;groupLabel='StimulationAndVolitional';else,ids=6:9;groupLabel='StateTransitions';end
        if signal==1,nm='NE';else,nm='ACh';end
        [f,tl]=CombinedPlotUtils('figure',2,3);
        for jj=1:numel(ids)
            c=ids(jj);ax=nexttile(tl);h=P.results{c,3}.kernels.(nm);t=(0:numel(h)-1)'/P.fs;
            plot(ax,t,h,'Color',cols(signal,:),'LineWidth',1.8,'LineStyle','-','DisplayName',[nm ' kernel']);
            xlim(ax,[0 P.kernelLengthSec]);xticks(ax,0:1:P.kernelLengthSec);xtickangle(ax,0);xlabel(ax,'Lag (s)');ylabel(ax,'Kernel amplitude');
            title(ax,CombinedPlotUtils('shortlabel',keys{c}),'FontSize',8,'FontWeight','normal');CombinedPlotUtils('style',ax);
        end
        CombinedPlotUtils('save',f,folder,[prefix '_Kernels_' nm '_' groupLabel]);
    end
end

[f,tl]=CombinedPlotUtils('figure',2,2);
for metric=1:4
    ax=nexttile(tl);hold(ax,'on');
    if metric==1
        vals=nan(9,3);for i=1:9,for j=1:3,vals(i,j)=P.results{i,j}.metrics.R2;end,end
        xpos=1:1.35:1+1.35*(size(vals,1)-1);b=bar(ax,xpos,asinh(vals),'grouped','BarWidth',0.72);for j=1:3,b(j).FaceColor=cols(j,:);b(j).EdgeColor='none';b(j).DisplayName=P.models{j};end;tv=[-100 -25 -10 -5 -1 0 1 5 10 25 100];tv=tv(abs(tv)<=max(2,1.2*max(abs(vals(:)))));yticks(ax,asinh(tv));yticklabels(ax,compose('%g',tv));ylabel(ax,'R²');title(ax,'Explained variance','FontWeight','normal');xticks(ax,xpos);
    elseif metric==2
        vals=nan(9,3);for i=1:9,for j=1:3,vals(i,j)=P.results{i,j}.metrics.r;end,end
        xpos=1:1.35:1+1.35*(size(vals,1)-1);b=bar(ax,xpos,vals,'grouped','BarWidth',0.72);for j=1:3,b(j).FaceColor=cols(j,:);b(j).EdgeColor='none';b(j).DisplayName=P.models{j};end;ylabel(ax,'Pearson r');title(ax,'Response waveform agreement','FontWeight','normal');xticks(ax,xpos);
    elseif metric==3
        vals=P.shapley;xpos=1:1.35:1+1.35*(size(vals,1)-1);b=bar(ax,xpos,vals,'grouped','BarWidth',0.72);for j=1:2,b(j).FaceColor=cols(j,:);b(j).EdgeColor='none';b(j).DisplayName=P.models{j};end;ylabel(ax,'Shapley R²');title(ax,'Predictive attribution','FontWeight','normal');xticks(ax,xpos);
    else
        vals=P.dropOne;xpos=1:1.35:1+1.35*(size(vals,1)-1);b=bar(ax,xpos,vals,'grouped','BarWidth',0.72);for j=1:2,b(j).FaceColor=cols(j,:);b(j).EdgeColor='none';b(j).DisplayName=P.models{j};end;ylabel(ax,'ΔR²');title(ax,'Drop-one model comparison','FontWeight','normal');xticks(ax,xpos);
    end
    xticklabels(ax,cellfun(@(x)CombinedPlotUtils('shortlabel',x),keys,'UniformOutput',false));xtickangle(ax,30);CombinedPlotUtils('style',ax);
    if metric==1,CombinedPlotUtils('legend',tl,ax);end
end
CombinedPlotUtils('save',f,folder,[prefix '_PerformanceAndAttribution']);

[f,tl]=CombinedPlotUtils('figure',1,2);
ax=nexttile(tl);xpos=1:1.35:1+1.35*8;b=bar(ax,xpos,P.predictorCorrelation,0.6,'FaceColor',[.27 .54 .70],'EdgeColor','none');xticks(ax,xpos);xticklabels(ax,cellfun(@(x)CombinedPlotUtils('shortlabel',x),keys,'UniformOutput',false));xtickangle(ax,30);ylabel(ax,'NE–ACh Pearson r');title(ax,'Input similarity within condition','FontWeight','normal');CombinedPlotUtils('style',ax);
ax=nexttile(tl);xpos=1:1.35:1+1.35*8;b=bar(ax,xpos,P.componentRMS,'grouped','BarWidth',0.72);b(1).FaceColor=cols(1,:);b(2).FaceColor=cols(2,:);b(1).EdgeColor='none';b(2).EdgeColor='none';b(1).DisplayName='NE';b(2).DisplayName='ACh';xticks(ax,xpos);xticklabels(ax,cellfun(@(x)CombinedPlotUtils('shortlabel',x),keys,'UniformOutput',false));xtickangle(ax,30);ylabel(ax,'RMS signed component magnitude');title(ax,'Fitted term sizes','FontWeight','normal');CombinedPlotUtils('style',ax);CombinedPlotUtils('legend',tl,ax);
CombinedPlotUtils('save',f,folder,[prefix '_PredictorSimilarityAndComponentSize']);

[f,tl]=CombinedPlotUtils('figure',2,2);
for gp=1:2
    ax=nexttile(tl);if gp==1,ids=1:5;else,ids=6:9;end
    vals=nan(numel(ids),3);for ii=1:numel(ids),for j=1:3,vals(ii,j)=P.results{ids(ii),j}.metrics.AICc;end,end
    vals=vals-min(vals,[],2);xpos=1:1.35:1+1.35*(size(vals,1)-1);b=bar(ax,xpos,vals,'grouped','BarWidth',0.72);for j=1:3,b(j).FaceColor=cols(j,:);b(j).EdgeColor='none';end
    xticks(ax,xpos);xticklabels(ax,cellfun(@(x)CombinedPlotUtils('shortlabel',x),keys(ids),'UniformOutput',false));xtickangle(ax,30);ylabel(ax,'ΔAICc within condition');title(ax,sprintf('Conditions %d–%d',ids(1),ids(end)),'FontWeight','normal');CombinedPlotUtils('style',ax);
    if gp==1,CombinedPlotUtils('legend',tl,ax);end
end
CombinedPlotUtils('save',f,folder,[prefix '_DeltaAICc']);

for gp=1:2
    if gp==1,ids=1:5;nm='BehaviorAndStimulation';else,ids=6:9;nm='StateTransitions';end
    [f,tl]=CombinedPlotUtils('figure',2,3);
    for c=ids
        [D,~]=CombinedPlotUtils('data',R,keys{c});p=P.results{c,3};ax=nexttile(tl);hold(ax,'on');
        plot(ax,D.time,D.Pupil_NEACh,'k','LineWidth',1.65,'LineStyle','-','DisplayName','Obs pupil');
        plot(ax,D.time,p.prediction,'Color',cols(3,:),'LineWidth',1.55,'LineStyle','-','DisplayName','NE+ACh');
        plot(ax,D.time,p.parts.NE,'Color',cols(1,:),'LineWidth',1.1,'LineStyle','-','DisplayName','NE');
        plot(ax,D.time,p.parts.ACh,'Color',cols(2,:),'LineWidth',1.1,'LineStyle','-','DisplayName','ACh');
        xlabel(ax,'Time (s)');ylabel(ax,'Pupil / fitted terms');title(ax,CombinedPlotUtils('shortlabel',keys{c}),'FontWeight','normal');
        if c==1,CombinedPlotUtils('fitlimits',ax,D.time,R.cfg.fitWindowSec);else,CombinedPlotUtils('limits',ax,D.time);end
        CombinedPlotUtils('style',ax);if c==ids(1),CombinedPlotUtils('legend',tl,ax);end
    end
    CombinedPlotUtils('save',f,folder,[prefix '_SignedComponents_' nm]);
end
end
