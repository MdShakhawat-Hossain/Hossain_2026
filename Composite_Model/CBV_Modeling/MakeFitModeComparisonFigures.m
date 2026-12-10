function MakeFitModeComparisonFigures(Joint,Sequential,folder)
% S6: joint/sequential performance AND differences in fitted gamma kernels.
if ~isfolder(folder),mkdir(folder);end
keys=CBVPlotUtils('keys');
vals=nan(15,9,2);aicc=nan(15,2);
for mi=1:15
    vals(mi,1,1)=Joint.models(mi).trainMetrics.R2;vals(mi,1,2)=Sequential.models(mi).trainMetrics.R2;aicc(mi,:)=[Joint.models(mi).trainMetrics.AICc Sequential.models(mi).trainMetrics.AICc];
    for c=2:9
        ji=find(strcmp({Joint.transfers.name},keys{c}),1);si=find(strcmp({Sequential.transfers.name},keys{c}),1);
        if ~isempty(ji)&&strcmp(Joint.transfers(ji).models(mi).status,'TESTED'),vals(mi,c,1)=Joint.transfers(ji).models(mi).metrics.R2;end
        if ~isempty(si)&&strcmp(Sequential.transfers(si).models(mi).status,'TESTED'),vals(mi,c,2)=Sequential.transfers(si).models(mi).metrics.R2;end
    end
end
rows=cell(135,5);z=0;for c=1:9,for mi=1:15,z=z+1;rows(z,:)={keys{c},Sequential.models(mi).name,vals(mi,c,1),vals(mi,c,2),vals(mi,c,2)-vals(mi,c,1)};end,end
writetable(cell2table(rows,'VariableNames',{'Condition','Model','Joint_R2','Sequential_R2','SequentialMinusJoint_R2'}),fullfile(folder,'JointVsSequential_AllModels.csv'));
[f,tl]=CBVPlotUtils('figure',2,2);
for k=1:4
    ax=nexttile(tl);
    switch k
        case 1,plotvals=reshape(vals(:,1,1:2),15,2);label='Training R²';
        case 2,plotvals=aicc;label='Training AICc';
        case 3,plotvals=reshape(vals(:,7,1:2),15,2);label='NREM→Awake R²';
        case 4,plotvals=reshape(vals(:,8,1:2),15,2);label='NREM→REM R²';
    end
    if k~=2
        orig=plotvals;plotvals=asinh(plotvals);ticks=[-100 -25 -10 -5 -1 0 1 5 10 25 100];ticks=ticks(abs(ticks)<=max(2,1.2*max(abs(orig(:)))));xticks(ax,asinh(ticks));xticklabels(ax,compose('%g',ticks));
    end
    b=barh(ax,plotvals,0.58,'grouped');b(1).FaceColor=[.15 .49 .72];b(2).FaceColor=[.92 .49 .13];b(1).EdgeColor='none';b(2).EdgeColor='none';b(1).DisplayName='Joint';b(2).DisplayName='Sequential';
    yticks(ax,1:15);yticklabels(ax,arrayfun(@(v)sprintf('M%02d',v),1:15,'UniformOutput',false));set(ax,'YDir','reverse');xlabel(ax,label);CBVPlotUtils('style',ax);if k==1,CBVPlotUtils('legend',tl,ax);end
end
CBVPlotUtils('save',f,folder,'S6_JointVsSequential_Performance');

names={'NE','ACh','CaMKIIa','Pupil'};
for mi=1:15
    if numel(Joint.models(mi).keys)<2,continue;end
    [f,tl]=CBVPlotUtils('figure',2,2);
    for j=1:numel(Joint.models(mi).keys)
        id=Joint.models(mi).keys(j);nm=names{id};ax=nexttile(tl);hold(ax,'on');
        hJ=Joint.models(mi).kernels.(nm);hS=Sequential.models(mi).kernels.(nm);tj=(0:numel(hJ)-1)'/Joint.cfg.fs;ts=(0:numel(hS)-1)'/Sequential.cfg.fs;
        plot(ax,tj,hJ,'Color',[.15 .49 .72],'LineWidth',1.6,'LineStyle','-','DisplayName','Joint');
        plot(ax,ts,hS,'Color',[.92 .49 .13],'LineWidth',1.6,'LineStyle','-','DisplayName','Sequential');
        xlim(ax,[0 Joint.cfg.kernelLengthSec]);xticks(ax,0:1:Joint.cfg.kernelLengthSec);xtickangle(ax,0);xlabel(ax,'Lag (s)');ylabel(ax,'Gamma kernel');title(ax,nm,'FontWeight','normal');CBVPlotUtils('style',ax);if j==1,CBVPlotUtils('legend',tl,ax);end
    end
    CBVPlotUtils('save',f,folder,sprintf('S6_KernelComparison_Model_%02d',mi));
end
end
