function MakePupilExplanatoryFigures(Data,P,folder,mode)
% NE/ACh -> pupil, independent of the CBV pipeline.
% MAIN: Contra fit -> frozen-kernel Ipsi prediction -> cross-condition matrix.
% SUPPLEMENT: every condition-specific fit, kernel, and Contra-frozen prediction.
if nargin<4,mode='Main';end
keys=PupilPlotUtils('keys');cols=[.20 .62 .22;.10 .45 .82;.00 .55 .60];
if ~isfolder(folder),mkdir(folder);end
if strcmpi(mode,'Main')
    % MAIN PART 1: explanatory fits, each model fitted independently in
    % that condition. These are in-sample reconstructions, not predictions.
    mainConditions=[1 2 4 5 6 7];
    [fig,tl]=PupilPlotUtils('figure',2,3);
    for q=1:numel(mainConditions)
        c=mainConditions(q);[D,~]=PupilPlotUtils('data',Data,keys{c});ax=nexttile(tl);hold(ax,'on');
        plot(ax,D.time,D.Pupil_NEACh,'k','LineWidth',1.7,'DisplayName','Observed pupil');
        for m=1:3,plot(ax,D.time,P.results{c,m}.prediction,'Color',cols(m,:),'LineWidth',1.35,'DisplayName',P.models{m});end
        if c==1,PupilPlotUtils('fitlimits',ax,D.time,Data.cfg.fitWindowSec);else,PupilPlotUtils('limits',ax,D.time);end
        xlabel(ax,'Time (s)');ylabel(ax,'Pupil z');title(ax,[PupilPlotUtils('shortlabel',keys{c}) ' | in-sample fit'],'FontWeight','normal');PupilPlotUtils('style',ax);
        if q==1,PupilPlotUtils('legend',ax,tl);end
    end
    PupilPlotUtils('save',fig,folder,'MainPupil_ExplanatoryFits');

    % Input data, per-condition kernels, and explanatory performance.
    [fig,tl]=PupilPlotUtils('figure',2,2);
    ax=nexttile(tl);D=Data.training;yyaxis(ax,'left');hold(ax,'on');plot(ax,D.time,D.Pupil_NEACh,'k','LineWidth',1.7,'DisplayName','Observed pupil');ylabel(ax,'Pupil z');yyaxis(ax,'right');hold(ax,'on');plot(ax,D.time,D.NE,'Color',cols(1,:),'LineWidth',1.3,'DisplayName','NE');plot(ax,D.time,D.ACh,'Color',cols(2,:),'LineWidth',1.3,'DisplayName','ACh');ylabel(ax,'NE / ACh');PupilPlotUtils('fitlimits',ax,D.time,Data.cfg.fitWindowSec);zeroAlign(ax);title(ax,'Contra: explanatory inputs','FontWeight','normal');xlabel(ax,'Time (s)');PupilPlotUtils('style',ax);
    ax=nexttile(tl);hold(ax,'on');for m=1:2,h=P.results{1,3}.kernels.(P.models{m});t=(0:numel(h)-1)'/P.fs;plot(ax,t,h,'Color',cols(m,:),'LineWidth',1.6,'DisplayName',[P.models{m} ' kernel']);end;xlim(ax,[0 P.kernelLengthSec]);xticks(ax,0:2:P.kernelLengthSec);xlabel(ax,'Lag (s)');ylabel(ax,'Gamma kernel');title(ax,'Contra-fitted NE+ACh kernels','FontWeight','normal');PupilPlotUtils('style',ax);
    for metric=1:2
        ax=nexttile(tl);vals=nan(numel(mainConditions),3);
        for q=1:numel(mainConditions),for m=1:3,z=P.results{mainConditions(q),m}.metrics;if metric==1,vals(q,m)=z.R2;else,vals(q,m)=z.r;end,end,end
        xx=1:1.5:1+1.5*(numel(mainConditions)-1);b=bar(ax,xx,vals,'grouped','BarWidth',.45);for m=1:3,b(m).FaceColor=cols(m,:);b(m).EdgeColor='none';b(m).DisplayName=P.models{m};end
        xticks(ax,xx);xticklabels(ax,cellfun(@(q)PupilPlotUtils('shortlabel',q),keys(mainConditions),'UniformOutput',false));xtickangle(ax,25);xlim(ax,[.25 xx(end)+.75]);
        if metric==1,ylabel(ax,'R²');title(ax,'Condition-specific fit: R²','FontWeight','normal');PupilPlotUtils('legend',ax,tl);else,ylabel(ax,'Pearson r');title(ax,'Condition-specific fit: r','FontWeight','normal');end
        PupilPlotUtils('style',ax);
    end
    PupilPlotUtils('save',fig,folder,'MainPupil_ExplanatoryKernelsAndMetrics');

    % MAIN PART 2: Contra-fitted kernels frozen; one example trace only.
    [fig,tl]=PupilPlotUtils('figure',1,2);
    ax=nexttile(tl);hold(ax,'on');for m=1:2,h=P.results{1,3}.kernels.(P.models{m});t=(0:numel(h)-1)'/P.fs;plot(ax,t,h,'Color',cols(m,:),'LineWidth',1.6,'DisplayName',P.models{m});end;xlim(ax,[0 P.kernelLengthSec]);xticks(ax,0:2:P.kernelLengthSec);xlabel(ax,'Lag (s)');ylabel(ax,'Fitted kernel');title(ax,'Frozen Contra kernels','FontWeight','normal');PupilPlotUtils('style',ax);
    ax=nexttile(tl);[D,~]=PupilPlotUtils('data',Data,'Ipsi');hold(ax,'on');plot(ax,D.time,D.Pupil_NEACh,'k','LineWidth',1.8,'DisplayName','Observed pupil');for m=1:3,plot(ax,D.time,P.contraPredictions{2,m},'Color',cols(m,:),'LineWidth',1.4,'DisplayName',P.models{m});end;PupilPlotUtils('limits',ax,D.time);xlabel(ax,'Time (s)');ylabel(ax,'Pupil z');title(ax,'Ipsilateral: prediction (no refitting)','FontWeight','normal');PupilPlotUtils('style',ax);PupilPlotUtils('legend',ax,tl);
    PupilPlotUtils('save',fig,folder,'MainPupil_ContraFrozenIpsiPrediction');

    % Main R² and r matrix: ignore auditory and the two rare transitions.
    for metric=1:2
        M=nan(3,numel(mainConditions));for q=1:numel(mainConditions),for m=1:3,z=P.contraMetrics{mainConditions(q),m};if metric==1,M(m,q)=z.R2;else,M(m,q)=z.r;end,end,end
        if metric==1,filename='MainPupil_ContraFrozen_R2';label='R²';else,filename='MainPupil_ContraFrozen_PearsonR';label='Pearson r';end
        plotContraMatrix(M,keys(mainConditions),P.models,folder,filename,['Contra-trained, no refitting: ' label]);
    end

else
    % Both metrics matter: correlation is offset/scale insensitive, R² is not.
    [fig,tl]=PupilPlotUtils('figure',1,2);
    for j=1:2
        ax=nexttile(tl);vals=nan(numel(keys),3);for c=1:numel(keys),for m=1:3,mt=P.contraMetrics{c,m};if j==1,vals(c,m)=mt.R2;else,vals(c,m)=mt.r;end,end,end
        barvals=vals;if j==1,barvals=asinh(vals);end
        b=bar(ax,1:1.4:1+1.4*(numel(keys)-1),barvals,'grouped','BarWidth',.46);for m=1:3,b(m).FaceColor=cols(m,:);b(m).EdgeColor='none';b(m).DisplayName=P.models{m};end
        xticks(ax,1:1.4:1+1.4*(numel(keys)-1));xticklabels(ax,cellfun(@(k)PupilPlotUtils('shortlabel',k),keys,'UniformOutput',false));xtickangle(ax,30);xlim(ax,[.0 1+1.4*(numel(keys)-1)+1]);if j==1,ylabel(ax,'R² (signed compressed display)');v=[-100 -25 -10 -5 -2 -1 0 .5 1];yticks(ax,asinh(v));yticklabels(ax,compose('%g',v));else,ylabel(ax,'Pearson r');end
        if j==1,title(ax,'Contra fit / frozen-kernel predictions: R²','FontWeight','normal');PupilPlotUtils('legend',ax,tl);else,title(ax,'Contra fit / frozen-kernel predictions: r','FontWeight','normal');end;PupilPlotUtils('style',ax);
    end
    PupilPlotUtils('save',fig,folder,'PupilSupp_ContraFrozenPredictionMetrics');
    % All nine condition-wise independent explanatory fits (NOT held out).
    for gp=1:2
        if gp==1,idx=1:5;tag='StimulationVolitional';else,idx=6:9;tag='StateTransitions';end
        [fig,tl]=PupilPlotUtils('figure',2,3);
        for c=idx
            [D,~]=PupilPlotUtils('data',Data,keys{c});ax=nexttile(tl);hold(ax,'on');plot(ax,D.time,D.Pupil_NEACh,'k','LineWidth',1.7,'DisplayName','Observed pupil');for m=1:3,plot(ax,D.time,P.results{c,m}.prediction,'Color',cols(m,:),'LineWidth',1.35,'DisplayName',P.models{m});end
            xlabel(ax,'Time (s)');ylabel(ax,'Pupil z-diameter');title(ax,[PupilPlotUtils('shortlabel',keys{c}) ' | condition fit'],'FontWeight','normal');if c==1,PupilPlotUtils('fitlimits',ax,D.time,Data.cfg.fitWindowSec);else,PupilPlotUtils('limits',ax,D.time);end;PupilPlotUtils('style',ax);if c==idx(1),PupilPlotUtils('legend',ax,tl);end
        end
        PupilPlotUtils('save',fig,folder,['PupilSupp_ConditionFits_' tag]);
        [fig,tl]=PupilPlotUtils('figure',2,3);
        for c=idx
            [D,~]=PupilPlotUtils('data',Data,keys{c});ax=nexttile(tl);hold(ax,'on');plot(ax,D.time,D.Pupil_NEACh,'k','LineWidth',1.7,'DisplayName','Observed pupil');for m=1:3,plot(ax,D.time,P.contraPredictions{c,m},'Color',cols(m,:),'LineWidth',1.35,'DisplayName',P.models{m});end
            xlabel(ax,'Time (s)');ylabel(ax,'Pupil z-diameter');title(ax,[PupilPlotUtils('shortlabel',keys{c}) ' | Contra kernels'],'FontWeight','normal');if c==1,PupilPlotUtils('fitlimits',ax,D.time,Data.cfg.fitWindowSec);else,PupilPlotUtils('limits',ax,D.time);end;PupilPlotUtils('style',ax);if c==idx(1),PupilPlotUtils('legend',ax,tl);end
        end
        PupilPlotUtils('save',fig,folder,['PupilSupp_ContraFrozenPredictions_' tag]);
        for m=1:2
            [fig,tl]=PupilPlotUtils('figure',2,3);
            for c=idx
                ax=nexttile(tl);nm=P.models{m};h=P.results{c,3}.kernels.(nm);t=(0:numel(h)-1)'/P.fs;plot(ax,t,h,'Color',cols(m,:),'LineWidth',1.6);xlim(ax,[0 P.kernelLengthSec]);xticks(ax,0:2:P.kernelLengthSec);xlabel(ax,'Lag (s)');ylabel(ax,'Kernel amplitude');title(ax,[PupilPlotUtils('shortlabel',keys{c}) ' | ' nm],'FontWeight','normal');PupilPlotUtils('style',ax);
            end
            PupilPlotUtils('save',fig,folder,['PupilSupp_ConditionKernels_' P.models{m} '_' tag]);
        end
    end
    selected=find(abs(P.sensitivity.lengths-P.kernelLengthSec)<1e-10,1);
    for m=1:3
        plotMatrix(squeeze(P.sensitivity.crossConditionR2(selected,:,:,m)),keys,folder,['PupilSupp_Matrix_R2_' matlab.lang.makeValidName(P.models{m})],['Cross-condition R² | ' P.models{m}]);
        plotMatrix(squeeze(P.sensitivity.crossConditionR(selected,:,:,m)),keys,folder,['PupilSupp_Matrix_r_' matlab.lang.makeValidName(P.models{m})],['Cross-condition Pearson r | ' P.models{m}]);
    end
    [fig,tl]=PupilPlotUtils('figure',1,2);
    for j=1:2
        ax=nexttile(tl);vals=nan(9,3);for c=1:9,for m=1:3,if j==1,vals(c,m)=P.results{c,m}.metrics.R2;else,vals(c,m)=P.results{c,m}.metrics.r;end,end,end
        if j==1,plotvals=asinh(vals);else,plotvals=vals;end
        b=bar(ax,1:1.4:1+1.4*(numel(keys)-1),plotvals,'grouped','BarWidth',.46);for m=1:3,b(m).FaceColor=cols(m,:);b(m).EdgeColor='none';b(m).DisplayName=P.models{m};end
        xticks(ax,1:1.4:1+1.4*(numel(keys)-1));xticklabels(ax,cellfun(@(k)PupilPlotUtils('shortlabel',k),keys,'UniformOutput',false));xtickangle(ax,30);xlim(ax,[.0 1+1.4*(numel(keys)-1)+1]);if j==1,ylabel(ax,'In-sample R² (signed compressed)');else,ylabel(ax,'In-sample Pearson r');end;PupilPlotUtils('style',ax);if j==1,PupilPlotUtils('legend',ax,tl);end
    end
    PupilPlotUtils('save',fig,folder,'PupilSupp_ConditionSpecificMetrics');
end
end
function plotMatrix(M,keys,folder,file,titleText)
% Numbers are real metrics, not colors. Gray and grid shading avoided.
[fig,tl]=PupilPlotUtils('figure',1,1);ax=nexttile(tl);axis(ax,[0 10 0 10]);axis(ax,'off');hold(ax,'on');n=numel(keys);
for r=1:n
    for c=1:n
        if r==c,txt=sprintf('FIT %.2g',M(r,c));else,txt=sprintf('%.2g',M(r,c));end
        text(ax,c+.4,9.4-r,txt,'FontSize',7.5,'HorizontalAlignment','center','Interpreter','none');
    end
    text(ax,.65,9.4-r,PupilPlotUtils('shortlabel',keys{r}),'FontSize',7.5,'HorizontalAlignment','right','Interpreter','none');
    text(ax,r+.4,9.7,PupilPlotUtils('shortlabel',keys{r}),'FontSize',7,'Rotation',45,'HorizontalAlignment','left','Interpreter','none');
end
text(ax,.8,.10,'Rows: fitted condition  |  Columns: predicted condition  |  Diagonal: in-sample fit','FontSize',8,'Interpreter','none');title(ax,titleText,'FontSize',11,'FontWeight','normal');
PupilPlotUtils('save',fig,folder,file);
end
function zeroAlign(ax)
yyaxis(ax,'left');a=ylim(ax);v=max(abs(a));ylim(ax,[-v v]);yyaxis(ax,'right');b=ylim(ax);v=max(abs(b));ylim(ax,[-v v]);
end

function plotContraMatrix(M,keys,modelNames,folder,file,titleText)
% No shading; raw R² can be negative, Pearson r preserves waveform agreement.
[fig,tl]=PupilPlotUtils('figure',1,1);ax=nexttile(tl);axis(ax,[0 10 0 7]);axis(ax,'off');hold(ax,'on');
n=numel(keys);x=2.15+(0:n-1)*(7.35/max(n-1,1));
for c=1:n
    text(ax,x(c),5.3,PupilPlotUtils('shortlabel',keys{c}),'FontSize',9,'HorizontalAlignment','center','Interpreter','none');
    for m=1:3
        if strcmp(keys{c},'Contra'),txt=sprintf('FIT %.2f',M(m,c));else,txt=sprintf('%.2f',M(m,c));end
        text(ax,x(c),5.05-m,txt,'FontSize',10,'HorizontalAlignment','center','Interpreter','none');
    end
end
for m=1:3,text(ax,1.45,5.05-m,modelNames{m},'FontSize',10,'HorizontalAlignment','right','Interpreter','none');end
text(ax,.35,.8,'Contra pupil target used for fitting; other pupil targets used for evaluation only.','FontSize',8,'Interpreter','none');
title(ax,titleText,'FontSize',11,'FontWeight','normal');PupilPlotUtils('save',fig,folder,file);
end
