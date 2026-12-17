function MakePupilValidationFigures(P,folder)
% Pupil model adequacy / identifiability figures. No model refitting.
% Cross-condition scores are NOT independent-animal or independent-event validation.
if ~isfolder(folder),mkdir(folder);end
V=P.sensitivity;lengths=V.lengths;keys=V.condition;short=cellfun(@(x)CombinedPlotUtils('shortlabel',x),keys,'UniformOutput',false);
modelColors=[.20 .62 .22;.10 .45 .82;.00 .55 .60];
lengthColors=[.20 .46 .80;.85 .52 .11;.31 .64 .40;.56 .32 .71];
assert(numel(lengths)<=size(lengthColors,1),'Add distinct colors for extra durations.');
numL=numel(lengths);numC=numel(keys);
for model=1:3
    same=zeros(numC,numL);cross=zeros(numC,numL);peaks=zeros(numC,numL,2);width=zeros(numC,numL,2);varn=zeros(numC,numL);
    for li=1:numL
        for c=1:numC
            F=V.fits{li,c,model};same(c,li)=F.metrics.R2;peaks(c,li,1)=F.kernelPeak(1);width(c,li,1)=F.kernelSD(1);varn(c,li)=F.stabilityNearBest;
            if model==3,peaks(c,li,2)=F.kernelPeak(2);width(c,li,2)=F.kernelSD(2);end
            z=squeeze(V.crossConditionR2(li,:,c,model));z(c)=NaN;
            cross(c,li)=median(z,'omitnan');
        end
    end
    [fig,tl]=CombinedPlotUtils('figure',2,2);
    x=1:1.30:1+1.3*(numC-1);
    ax=nexttile(tl);b=bar(ax,x,asinh(same),'grouped','BarWidth',.7);
    setupBars(b,lengthColors,numL);setupConditionAxes(ax,x,short);r2Ticks(ax,same);title(ax,'Within-condition reconstruction (not validation)','FontSize',9,'FontWeight','normal');ylabel(ax,'In-sample R² (signed compressed)');CombinedPlotUtils('style',ax);
    lg=legend(ax,arrayfun(@(z)sprintf('%g s',z),lengths,'UniformOutput',false),'Box','off','Location','southoutside','Orientation','horizontal','FontSize',7);lg.Layout.Tile='south';if isprop(lg,'ItemTokenSize'),lg.ItemTokenSize=[10 6];end
    ax=nexttile(tl);b=bar(ax,x,asinh(cross),'grouped','BarWidth',.7);setupBars(b,lengthColors,numL);setupConditionAxes(ax,x,short);r2Ticks(ax,cross);title(ax,'Other-condition kernels predicting target','FontSize',9,'FontWeight','normal');ylabel(ax,'Median cross-condition R² (signed)');CombinedPlotUtils('style',ax);
    ax=nexttile(tl);b=bar(ax,x,peaks(:,:,1),'grouped','BarWidth',.7);setupBars(b,lengthColors,numL);setupConditionAxes(ax,x,short);title(ax,'Fitted gamma peak time: first predictor','FontSize',9,'FontWeight','normal');ylabel(ax,'Peak (s)');CombinedPlotUtils('style',ax);
    ax=nexttile(tl);b=bar(ax,x,width(:,:,1),'grouped','BarWidth',.7);setupBars(b,lengthColors,numL);setupConditionAxes(ax,x,short);title(ax,'Gamma width: first predictor','FontSize',9,'FontWeight','normal');ylabel(ax,'Gamma SD (s)');CombinedPlotUtils('style',ax);
    CombinedPlotUtils('save',fig,folder,['PupilValidation_Duration_Model_' matlab.lang.makeValidName(P.models{model})]);
end
% The joint model can fit with NE/ACh terms that nearly cancel.
[fig,tl]=CombinedPlotUtils('figure',2,2);x=1:1.30:1+1.3*(numC-1);
idx=find(abs(lengths-P.kernelLengthSec)<1e-9,1);assert(~isempty(idx),'Selected pupil kernel length missing from sensitivity collection.');
for signal=1:2
    ax=nexttile(tl);a=zeros(numC,1);pks=zeros(numC,1);
    for c=1:numC,F=V.fits{idx,c,3};a(c)=F.kernelSD(signal);pks(c)=F.kernelPeak(signal);end
    bar(ax,x,a,.6,'FaceColor',modelColors(signal,:),'EdgeColor','none');setupConditionAxes(ax,x,short);ylabel(ax,'Gamma SD (s)');title(ax,[P.models{signal} ' width | selected duration'],'FontWeight','normal');CombinedPlotUtils('style',ax);
    ax=nexttile(tl);bar(ax,x,pks,.6,'FaceColor',modelColors(signal,:),'EdgeColor','none');setupConditionAxes(ax,x,short);ylabel(ax,'Peak time (s)');title(ax,[P.models{signal} ' peak time'],'FontWeight','normal');CombinedPlotUtils('style',ax);
end
CombinedPlotUtils('save',fig,folder,'PupilValidation_CombinedKernelWidthsAndPeaks');

% Dense out-of-condition transfer matrices: numeric values only, no heatmaps.
for m=1:3
    vals=squeeze(V.crossConditionR2(idx,:,:,m));
    [fig,tl]=CombinedPlotUtils('figure',1,1);ax=nexttile(tl);axis(ax,'off');
    shortSmall=cellfun(@(s)strrep(s,' ',''),short,'UniformOutput',false);
    for i=1:numC
        for j=1:numC
            if i==j,txt='FIT';else,txt=sprintf('%.2g',vals(i,j));end
            text(ax,.16+.082*(j-1),.84-.075*(i-1),txt,'Units','normalized','HorizontalAlignment','center','FontSize',7,'Interpreter','none');
        end
        text(ax,.01,.84-.075*(i-1),shortSmall{i},'Units','normalized','FontSize',6.5,'Interpreter','none');
        text(ax,.16+.082*(i-1),.92,shortSmall{i},'Units','normalized','FontSize',6,'Rotation',55,'Interpreter','none');
    end
    text(ax,.02,.08,'Rows = fitted condition; columns = predicted condition; FIT = same-condition reconstruction','Units','normalized','FontSize',8,'Interpreter','none');
    CombinedPlotUtils('save',fig,folder,['PupilValidation_CrossConditionTable_' matlab.lang.makeValidName(P.models{m})]);
end
end

function setupBars(b,pal,n)
for i=1:n,b(i).FaceColor=pal(i,:);b(i).EdgeColor='none';end
end
function setupConditionAxes(ax,x,short)
xticks(ax,x);xticklabels(ax,short);xtickangle(ax,30);
end
function r2Ticks(ax,values)
mx=max(abs(values(:)),[],'omitnan');ticks=[-1e5 -1e4 -1e3 -100 -25 -10 -5 -1 0 .5 1 2 5 10 25 100];ticks=ticks(abs(ticks)<=max(2,mx*1.05));yticks(ax,asinh(ticks));yticklabels(ax,compose('%g',ticks));
end
