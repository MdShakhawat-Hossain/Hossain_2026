function MakeCBVSupplementFigures(R,folder)
% Supplement figures only: S1 inputs, S2 one page per CBV model,
% S3 model families, S4 quantitative metrics, S5 attributions.
% Joint/order/refinement explorations are Additional Analysis, not Supplement.
keys=CBVPlotUtils('keys');cc=CBVPlotUtils('colors');sig={'NE','ACh','CaMKIIa','Pupil'};
sub=@(x)fullfile(folder,x);

for version=1:2
    [f,tl]=CBVPlotUtils('figure',3,3);
    for c=1:9
        ax=nexttile(tl);[D,~]=CBVPlotUtils('data',R,keys{c});if version==1,which=1:4;else,which=1:3;end
        CBVPlotUtils('inputs',ax,D,which,'CBV');title(ax,CBVPlotUtils('label',keys{c}),'FontSize',8,'FontWeight','normal');if c==1,CBVPlotUtils('legend',tl,ax);end;if c==1,CBVPlotUtils('fitlimits',ax,D.time,R.cfg.fitWindowSec);else,CBVPlotUtils('limits',ax,D.time);end
    end
    if version==1,name='S1_InputOverview_WithPupil';else,name='S1_InputOverview_NeuralOnly';end
    CBVPlotUtils('save',f,sub('S1_InputOverview'),name);
end

for mi=1:15
    [f,tl]=CBVPlotUtils('figure',4,3);
    ax=nexttile(tl);CBVPlotUtils('prediction',ax,R,'Contra',mi,false);CBVPlotUtils('legend',tl,ax);
    ax=nexttile(tl);CBVPlotUtils('kernels',ax,R,mi);title(ax,'Fitted kernels','FontSize',8,'FontWeight','normal');
    for c=2:9,ax=nexttile(tl);CBVPlotUtils('prediction',ax,R,keys{c},mi,false);end
    ax=nexttile(tl);axis(ax,'off');text(ax,.05,.82,{'Model',R.models(mi).name,'Contra = fit','Others = frozen prediction'},'Units','normalized','FontSize',8,'Interpreter','none');
    ax=nexttile(tl);axis(ax,'off');text(ax,.05,.82,sprintf('Training\nR2 = %.3f\nr = %.3f\nAICc = %.1f',R.models(mi).trainMetrics.R2,R.models(mi).trainMetrics.r,R.models(mi).trainMetrics.AICc),'Units','normalized','FontSize',8);
    name=sprintf('S2_Model_%02d_%s',mi,matlab.lang.makeValidName(R.models(mi).name));
    CBVPlotUtils('save',f,sub('S2_AllModels'),name);
end

for g=1:numel(R.cfg.groups)+1
    if g<=numel(R.cfg.groups),names=R.cfg.groups{g};label=R.cfg.groupTitles{g};else,names={'NE','ACh','CaMKIIa','Pupil','NE+CaMKIIa','NE+ACh+CaMKIIa','CaMKIIa+Pupil','NE+ACh+CaMKIIa+Pupil'};label='Selected model comparison';end
    mi=cellfun(@(x)find(strcmp({R.models.name},x),1),names);
    [f,tl]=CBVPlotUtils('figure',3,3);
    for c=1:9
        ax=nexttile(tl);CBVPlotUtils('prediction',ax,R,keys{c},mi,false);if c==1,CBVPlotUtils('legend',tl,ax);end
    end
    if g<=numel(R.cfg.groups),name=sprintf('S3_Group_%d_%s',g,matlab.lang.makeValidName(label));else,name='S3_SelectedModels_AllConditions';end
    CBVPlotUtils('save',f,sub('S3_ModelGroups'),name);
end

metricRows=cell(15*9,9);idxRow=0;
for c=1:9
    [D,idx]=CBVPlotUtils('data',R,keys{c});values=nan(15,4);
    for mi=1:15
        [yp,met]=CBVPlotUtils('model',R,mi,idx);if idx==0,mask=R.trainMask(:);else,mask=R.transfers(idx).evaluationMask(:);end
        v=yp(mask);y=D.CBV(mask);slope=NaN;if sum(v.^2)>0,slope=(v'*y)/(v'*v);end
        values(mi,:)=[met.R2 met.r met.RMSE slope];idxRow=idxRow+1;metricRows(idxRow,:)={keys{c},R.models(mi).name,met.R2,met.r,met.RMSE,slope,met.AIC,met.AICc,mi};
    end
    [f,tl]=CBVPlotUtils('figure',2,2);
    if c==1,fields={'R2','Pearson r','RMSE','AICc (fitting only)'};values(:,4)=arrayfun(@(m)m.trainMetrics.AICc,R.models);else,fields={'R2','Pearson r','RMSE','Obs/pred slope'};end
    for k=1:4
        ax=nexttile(tl);hold(ax,'on');plotVals=values(:,k);if k==1,plotVals=asinh(plotVals);end;b=barh(ax,plotVals,.55,'FaceColor','flat','EdgeColor','none');b.CData=cc;if k==1,rr=[-100 -25 -10 -5 -1 0 1 5 10 25 100];rr=rr(abs(rr)<=max(2,1.2*max(abs(values(:,1)))));xticks(ax,asinh(rr));xticklabels(ax,compose('%g',rr));end
        set(ax,'YDir','reverse','YTick',1:15,'YTickLabel',arrayfun(@(v)sprintf('M%02d',v),1:15,'UniformOutput',false),'FontSize',8);if k==1,xlabel(ax,'R²');else,xlabel(ax,fields{k});end;ylim(ax,[.2 15.8]);title(ax,fields{k},'FontWeight','normal','FontSize',9);CBVPlotUtils('style',ax);
    end
    name=sprintf('S4_All15_ModelColorBars_%s',keys{c});CBVPlotUtils('save',f,sub('S4_Metrics'),name);
end
mt=cell2table(metricRows(1:idxRow,:),'VariableNames',{'Condition','Model','R2','PearsonR','RMSE','AmplitudeSlope','AIC','AICc','ModelIndex'});writetable(mt,fullfile(sub('S4_Metrics'),'S4_AllModelMetrics.csv'));
writetable(table((1:15)',string({R.models.name})','VariableNames',{'ModelIndex','ModelName'}),fullfile(sub('S4_Metrics'),'S4_ModelNameKey.csv'));

[f,tl]=CBVPlotUtils('figure',2,2);
for kind=1:2
    ax=nexttile(tl);if kind==1,v=R.trainingShapley.phi;lab='Training Shapley (R2)';else,v=R.trainingShapley.dropOne;lab='Training drop-one delta R2';end
    b=bar(ax,1:1.4:1+1.4*3,v,0.6,'FaceColor','flat','EdgeColor','none');b.CData=CBVPlotUtils('signalcolors');xticks(ax,1:1.4:1+1.4*3);xticklabels(ax,sig);ylabel(ax,lab);title(ax,lab,'FontWeight','normal');CBVPlotUtils('style',ax);
end
for kind=1:2
    ax=nexttile(tl);hold(ax,'on');v=nan(numel(R.transfers),4);for c=1:numel(R.transfers),if kind==1,v(c,:)=R.transfers(c).shapleyMSEImprovement.phi;else,v(c,:)=R.transfers(c).shapleyMSEImprovement.dropOne;end,end
    xpos=1:1.35:1+1.35*(size(v,1)-1);b=bar(ax,xpos,v,'grouped','BarWidth',0.72);for j=1:numel(b),signalIDs=[1 2 4 8];b(j).FaceColor=cc(signalIDs(j),:);b(j).EdgeColor='none';b(j).DisplayName=sig{j};end
    xticks(ax,xpos);xticklabels(ax,cellfun(@(x)CBVPlotUtils('shortlabel',x),{R.transfers.name},'UniformOutput',false));xtickangle(ax,30);if kind==1,title(ax,'Prediction Shapley','FontWeight','normal');else,title(ax,'Prediction drop-one','FontWeight','normal');end
ylabel(ax,'Signed improvement');CBVPlotUtils('legend',tl,ax);CBVPlotUtils('style',ax);
end
CBVPlotUtils('save',f,sub('S5_Attribution'),'S5_ShapleyAndDropOne_AllConditions');
for mi=find(arrayfun(@(m)numel(m.keys)>1,R.models))
    [f,tl]=CBVPlotUtils('figure',2,2);selection={'Contra','Ipsi','Whisk_2_to_5','NREMtoAWAKE'};
    for c=1:4
        ax=nexttile(tl);[D,idx]=CBVPlotUtils('data',R,selection{c});[yp,~,parts]=CBVPlotUtils('model',R,mi,idx);hold(ax,'on');
        plot(ax,D.time,D.CBV,'Color',CBVPlotUtils('cbvcolor'),'LineWidth',1.6,'LineStyle','-','DisplayName','Obs CBV');plot(ax,D.time,yp,'Color',cc(mi,:),'LineWidth',1.4,'LineStyle','-','DisplayName','Pred CBV');sc=CBVPlotUtils('signalcolors');for j=R.models(mi).keys,plot(ax,D.time,parts.(sig{j}),'Color',sc(j,:),'LineWidth',1.15,'LineStyle','-','DisplayName',sig{j});end
        title(ax,CBVPlotUtils('label',selection{c}),'FontSize',8,'FontWeight','normal');xlabel(ax,'Time (s)');ylabel(ax,'CBV / components');if idx==0,CBVPlotUtils('fitlimits',ax,D.time,R.cfg.fitWindowSec);else,CBVPlotUtils('limits',ax,D.time);end;CBVPlotUtils('style',ax);if c==1,CBVPlotUtils('legend',tl,ax);end
    end
    name=sprintf('S5_Components_Model_%02d',mi);CBVPlotUtils('save',f,sub('S5_Attribution'),name);
end


end
