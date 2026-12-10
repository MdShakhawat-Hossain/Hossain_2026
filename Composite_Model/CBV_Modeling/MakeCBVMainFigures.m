function MakeCBVMainFigures(R,folder)
% Two separate scientific comparisons. The CBV plot source is independent
% of pupil explanation modeling. Main pages have a limited number of panels.
if ~isfolder(folder),mkdir(folder);end
makeOne(R,folder,[1 2 4 5],5,'NeuralCBV',[1 2 3]);
makeOne(R,folder,[8 12],12,'PupilCBV',[3 4]);
end
function makeOne(R,folder,modelIDs,fullID,tag,inputIDs)
keys=CBVPlotUtils('keys');cols=CBVPlotUtils('colors');sig=CBVPlotUtils('signalcolors');red=CBVPlotUtils('cbvcolor');names={'NE','ACh','CaMKIIa','Pupil'};
[fig,tl]=CBVPlotUtils('figure',2,2);
ax=nexttile(tl);CBVPlotUtils('inputs',ax,R.training,inputIDs,'CBV');CBVPlotUtils('fitlimits',ax,R.training.time,R.cfg.fitWindowSec);title(ax,'A | Contra stimulation: fitting inputs','FontWeight','normal');CBVPlotUtils('legend',tl,ax);
ax=nexttile(tl);CBVPlotUtils('kernels',ax,R,modelIDs(1:end-1));title(ax,'B | Individual model kernels','FontWeight','normal');
ax=nexttile(tl);CBVPlotUtils('kernels',ax,R,fullID);title(ax,'C | Combined-model kernels','FontWeight','normal');
ax=nexttile(tl);hold(ax,'on');m=R.models(fullID);plot(ax,R.training.time,R.training.CBV,'Color',red,'LineWidth',1.7,'LineStyle','-','DisplayName','Obs CBV');plot(ax,R.training.time,m.trainPrediction,'Color',cols(fullID,:),'LineWidth',1.5,'LineStyle','-','DisplayName','Pred CBV');for i=m.keys,plot(ax,R.training.time,m.trainParts.(names{i}),'Color',sig(i,:),'LineWidth',1.15,'LineStyle','-','DisplayName',names{i});end
CBVPlotUtils('fitlimits',ax,R.training.time,R.cfg.fitWindowSec);xlabel(ax,'Time (s)');ylabel(ax,'CBV / signed components');title(ax,'D | Fitted CBV contributions','FontWeight','normal');CBVPlotUtils('style',ax);lg=legend(ax,'show','Location','eastoutside','Box','off','FontSize',6.5);if isprop(lg,'ItemTokenSize'),lg.ItemTokenSize=[8 6];end
CBVPlotUtils('save',fig,folder,['Main_' tag '_InputsKernelsComponents']);
% Predictions: 5 stimulus/volitional panels, 4 state-transition panels.
for gp=1:2
    if gp==1,ids=1:5;page='StimulusVolitional';else,ids=6:9;page='StateTransitions';end
    [fig,tl]=CBVPlotUtils('figure',2,3);
    for c=ids
        ax=nexttile(tl);CBVPlotUtils('prediction',ax,R,keys{c},modelIDs,false);if c==ids(1),CBVPlotUtils('legend',tl,ax);end
    end
    CBVPlotUtils('save',fig,folder,['Main_' tag '_Predictions_' page]);
end
% Compact standard bars. No giant negative AICc bars in the main figure.
[fig,tl]=CBVPlotUtils('figure',2,2);n=numel(modelIDs);v=nan(9,n,3);
for c=1:9,[~,idx]=CBVPlotUtils('data',R,keys{c});for j=1:n,[~,mt]=CBVPlotUtils('model',R,modelIDs(j),idx);v(c,j,:)=[mt.R2 mt.r mt.RMSE];end,end
x=1:1.40:1+1.4*(numel(keys)-1);
for i=1:3
    ax=nexttile(tl);vals=squeeze(v(:,:,i));if i==1,values=asinh(vals);else,values=vals;end
    b=bar(ax,x,values,'grouped','BarWidth',0.43);for j=1:n,b(j).FaceColor=cols(modelIDs(j),:);b(j).EdgeColor='none';b(j).DisplayName=R.models(modelIDs(j)).name;end
    xticks(ax,x);xlim(ax,[x(1)-.8 x(end)+.8]);xticklabels(ax,cellfun(@(s)CBVPlotUtils('shortlabel',s),keys,'UniformOutput',false));xtickangle(ax,30);
    if i==1,ylabel(ax,'R² (signed compressed scale)');title(ax,'R²','FontWeight','normal');valmax=max(abs(vals(:)),[],'omitnan');tt=[-100 -25 -10 -5 -2 -1 0 .5 1];tt=tt(abs(tt)<=max(2,valmax*1.05));yticks(ax,asinh(tt));yticklabels(ax,compose('%g',tt));elseif i==2,ylabel(ax,'Pearson r');title(ax,'Waveform correlation','FontWeight','normal');else,ylabel(ax,'RMSE');title(ax,'Absolute error','FontWeight','normal');end
    CBVPlotUtils('style',ax);if i==1,CBVPlotUtils('legend',tl,ax);end
end
ax=nexttile(tl);
if n==2
    delta=v(:,2,1)-v(:,1,1);ylabel(ax,'ΔR²');bar(ax,x,asinh(delta),0.22,'FaceColor',cols(modelIDs(2),:),'EdgeColor','none');xticks(ax,x);xlim(ax,[x(1)-.8 x(end)+.8]);xticklabels(ax,cellfun(@(s)CBVPlotUtils('shortlabel',s),keys,'UniformOutput',false));xtickangle(ax,30);title(ax,'Added value beyond pupil: ΔR²','FontWeight','normal');tt=[-10 -5 -2 -1 0 .5 1 2 5 10];tt=tt(abs(tt)<=max(2,max(abs(delta))*1.05));yticks(ax,asinh(tt));yticklabels(ax,compose('%g',tt));
else
    bestSingle=max(v(:,1:3,1),[],2);delta=v(:,4,1)-bestSingle;bar(ax,x,asinh(delta),0.22,'FaceColor',cols(modelIDs(end),:),'EdgeColor','none');xticks(ax,x);xlim(ax,[x(1)-.8 x(end)+.8]);xticklabels(ax,cellfun(@(s)CBVPlotUtils('shortlabel',s),keys,'UniformOutput',false));xtickangle(ax,30);ylabel(ax,'ΔR² (signed compressed)');title(ax,'NE+CaMKIIa versus best single','FontWeight','normal');tt=[-10 -5 -2 -1 0 .5 1 2 5 10];tt=tt(abs(tt)<=max(2,max(abs(delta))*1.05));yticks(ax,asinh(tt));yticklabels(ax,compose('%g',tt));
end
CBVPlotUtils('style',ax);CBVPlotUtils('save',fig,folder,['Main_' tag '_Performance']);
end
