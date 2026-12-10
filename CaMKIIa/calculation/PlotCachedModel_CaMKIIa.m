function PlotCachedModel_CaMKIIa(inputResults, outputDir)
% NE/ACh-inspired 2x3 figures for selected-hemisphere CaMKIIa/Pupil models.
% PlotCachedModel_CaMKIIa(Results,outputDir)
% PlotCachedModel_CaMKIIa('.../models/Combined/ModelResults.mat')
% No fitting or reprocessing occurs here.
if ischar(inputResults)||isstring(inputResults)
    modelFile=char(inputResults);
    if isfolder(modelFile),modelFile=fullfile(modelFile,'ModelResults.mat');end
    S=load(modelFile,'Results'); Results=S.Results;
    if nargin<2||isempty(outputDir),outputDir=fileparts(modelFile);end
else
    Results=inputResults;
    if nargin<2||isempty(outputDir),outputDir=pwd;end
end
if ~isfolder(outputDir),mkdir(outputDir);end
D=Results.training;
order={'CaMKOnly','PupilOnly','CaMKPlusPupil'};
labels={'CaMKIIa','Pupil','CaMKIIa + Pupil'};
colors=[0.54 0.34 0.68; 0.32 0.32 0.32; 0.13 0.55 0.71];
colCBV=[0.635 0.078 0.184];
colCaMK=[0.54 0.34 0.68];
colPupil=[0.28 0.28 0.28];
trans={'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
% Per-model figures: training, kernel, 4 transfers.
for mm=1:numel(order)
    name=order{mm};
    if ~isfield(Results.models,name),continue;end
    F=Results.models.(name);
    if ~strcmp(F.status,'FITTED'),continue;end
    fig=newFig();tlo=tiledlayout(fig,2,3,'Padding','compact','TileSpacing','loose');
    a=nexttile(tlo,1);hold(a,'on');
    plot(a,D.time,D.CBV,'Color',colCBV,'LineWidth',1.8,'DisplayName','Observed CBV');
    plot(a,D.time,F.prediction.prediction,'k','LineWidth',1.6,'DisplayName','Predicted CBV');
    styleAx(a,'Stimulus fit','CBV \DeltaF/F (%)');
    if isfield(Results,'settings'),xlim(a,Results.settings.fitWindow);end
    statsTitle(a,F.metrics);
    legend(a,'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8);
    a=nexttile(tlo,2);hold(a,'on');
    signals=F.model.signals;
    for j=1:numel(signals)
        s=signals{j};c=colCaMK;if strcmp(s,'PupilZ'),c=colPupil;end
        plot(a,F.prediction.kernelTime,F.prediction.kernels.(s), ...
            'LineWidth',1.8,'Color',c,'DisplayName',displaySig(s));
    end
    styleAx(a,'Learned kernels','Kernel amplitude');
    legend(a,'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8);
    for j=1:4
        a=nexttile(tlo,j+2);hold(a,'on');
        T=findTest(Results,trans{j});
        if isempty(T)
            emptyPlot(a,'No matched transfer data');
        elseif ~isfield(T.models,name)||~isfield(T.models.(name),'status')|| ...
                ~strcmp(T.models.(name).status,'TESTED')
            emptyPlot(a,'Predictor unavailable');
        else
            plot(a,T.data.time,T.data.CBV,'Color',colCBV,'LineWidth',1.8);
            plot(a,T.data.time,T.models.(name).prediction.prediction,'k','LineWidth',1.6);
            statsTitle(a,T.models.(name).metrics);
        end
        styleAx(a,prettyTrans(trans{j}),'CBV \DeltaF/F (%)');
    end
    title(tlo,['Model: ' labels{mm}],'FontSize',12,'FontWeight','bold');
    saveFigure(fig,outputDir,['Model_' name]);
end
% All-model prediction comparison on the same 2x3 panels.
fig=newFig(7.8,8.7);tlo=tiledlayout(fig,2,3,'Padding','compact','TileSpacing','loose');
for tile=1:6
    a=nexttile(tlo,tile);hold(a,'on');
    if tile==1
        plot(a,D.time,D.CBV,'Color',colCBV,'LineWidth',2.1,'DisplayName','Observed CBV');
        for mm=1:numel(order)
            name=order{mm};if ~isfield(Results.models,name),continue;end
            F=Results.models.(name);if ~strcmp(F.status,'FITTED'),continue;end
            plot(a,D.time,F.prediction.prediction,'Color',colors(mm,:), ...
                'LineWidth',1.4,'DisplayName',labels{mm});
        end
        styleAx(a,'Stimulus fit','CBV \DeltaF/F (%)');
        if isfield(Results,'settings'),xlim(a,Results.settings.fitWindow);end
        legend(a,'Location','southoutside','NumColumns',2,'Box','off','FontSize',8);
    elseif tile==2
        for mm=1:numel(order)
            name=order{mm};if ~isfield(Results.models,name),continue;end
            F=Results.models.(name);if ~strcmp(F.status,'FITTED'),continue;end
            s=fieldnames(F.prediction.kernels);h=zeros(size(F.prediction.kernelTime));
            for k=1:numel(s),h=h+F.prediction.kernels.(s{k});end
            plot(a,F.prediction.kernelTime,h,'Color',colors(mm,:), ...
                'LineWidth',1.5,'DisplayName',labels{mm});
        end
        styleAx(a,'Summed kernels','Kernel amplitude');
        legend(a,'Location','southoutside','NumColumns',2,'Box','off','FontSize',8);
    else
        T=findTest(Results,trans{tile-2});
        if isempty(T),emptyPlot(a,'No matched transfer data');
        else
            plot(a,T.data.time,T.data.CBV,'Color',colCBV,'LineWidth',2);
            for mm=1:numel(order)
                name=order{mm};
                if ~isfield(T.models,name),continue;end
                F=T.models.(name);
                if ~isfield(F,'status')||~strcmp(F.status,'TESTED'),continue;end
                plot(a,T.data.time,F.prediction.prediction,'Color',colors(mm,:), ...
                    'LineWidth',1.4);
            end
        end
        styleAx(a,prettyTrans(trans{tile-2}),'CBV \DeltaF/F (%)');
    end
end
title(tlo,'CBV prediction | three-model comparison','FontSize',12);
saveFigure(fig,outputDir,'AllModels_TrainingAndTransitions');
% Kernel comparison: standalone vs combined (2x2, no repeated empty tiles).
fig=newFig(7.3,7.3);tlo=tiledlayout(fig,2,2,'Padding','compact','TileSpacing','loose');
keys={'CaMKIIa','PupilZ'};
for i=1:2
    sig=keys{i};
    for j=1:2
        a=nexttile(tlo,(j-1)*2+i);hold(a,'on');
        if j==1,these=order(1:2);else,these=order(3);end
        nplotted=0;
        for mm=1:numel(these)
            nm=these{mm}; if ~isfield(Results.models,nm),continue;end
            F=Results.models.(nm);if ~strcmp(F.status,'FITTED'),continue;end
            if ~isfield(F.prediction.kernels,sig),continue;end
            originalIdx=find(strcmp(order,nm),1);
            plot(a,F.prediction.kernelTime,F.prediction.kernels.(sig), ...
                'LineWidth',2,'Color',colors(originalIdx,:),'DisplayName',labels{originalIdx});
            nplotted=nplotted+1;
        end
        if nplotted==0,emptyPlot(a,'Kernel unavailable');end
        part='Standalone';if j==2,part='Combined model';end
        styleAx(a,[displaySig(sig) ' | ' part],'Kernel amplitude');
        if nplotted>0,legend(a,'Location','southoutside','Box','off','FontSize',8);end
        yline(a,0,':','HandleVisibility','off');
    end
end
title(tlo,'Gamma kernels by predictor and model','FontSize',12);
saveFigure(fig,outputDir,'AllModels_KernelComparison');
% One 2x2 transfer comparison figure: two spontaneous behaviors and
% two sensory controls, always using the stimulus-trained FROZEN kernels.
% Whisking/movement exports contain separate duration subgroups. Select a
% specific default, matching the first group used by the prior figures.
% Change these two fields if you want a different event-duration group.
transfer=struct('base',{'Whisk_0p5_to_2','Movement_gt10','Ipsi','Auditory'}, ...
    'title',{'Whisking (0.5-2 s)','Movement (>10 s)', ...
             'Ipsilateral stimulation','Auditory stimulation'});
fig=newFig(7.8,7.2);
tlo=tiledlayout(fig,2,2,'Padding','compact','TileSpacing','loose');
for ii=1:numel(transfer)
    a=nexttile(tlo,ii); hold(a,'on');
    T=findTransferBase(Results,transfer(ii).base);
    if isempty(T)
        emptyPlot(a,'No matched transfer data');
    else
        plot(a,T.data.time,T.data.CBV,'Color',colCBV,'LineWidth',2, ...
            'DisplayName','Observed CBV');
        nModels=0;
        for mm=1:numel(order)
            name=order{mm};
            if ~isfield(T.models,name),continue;end
            F=T.models.(name);
            if ~isfield(F,'status') || ~strcmp(F.status,'TESTED'),continue;end
            pred=F.prediction.prediction;
            if numel(pred)~=numel(T.data.time),continue;end
            plot(a,T.data.time,pred,'Color',colors(mm,:), ...
                'LineWidth',1.6,'DisplayName',labels{mm});
            nModels=nModels+1;
        end
        if nModels==0
            text(a,0.5,0.9,'No valid model predictions', ...
                'Units','normalized','HorizontalAlignment','center', ...
                'FontSize',8,'Interpreter','none');
        end
        xlim(a,[min(T.data.time) max(T.data.time)]);
    end
    styleAx(a,transfer(ii).title,'CBV \DeltaF/F (%)');
end
% Shared legend outside the four axes, without covering traces.
axLegend=nexttile(tlo,1);
legendHandles=gobjects(4,1);
legendHandles(1)=plot(axLegend,nan,nan,'Color',colCBV, ...
    'LineWidth',2,'DisplayName','Observed CBV');
for mm=1:numel(order)
    legendHandles(mm+1)=plot(axLegend,nan,nan,'Color',colors(mm,:), ...
        'LineWidth',1.6,'DisplayName',labels{mm});
end
lgd=legend(axLegend,legendHandles, ...
    {'Observed CBV',labels{:}},'Orientation','horizontal', ...
    'NumColumns',4,'FontSize',8,'Box','off');
lgd.Layout.Tile='south';
title(tlo,'Frozen-kernel transfer | behavior and sensory controls', ...
    'FontSize',12);
saveFigure(fig,outputDir,'AllModels_TransferBehaviorsAndStimuli');
end

function T=findTest(R,needle)
T=[];
if ~isfield(R,'tests')||isempty(R.tests),return;end
for j=1:numel(R.tests)
    panel=upper(string(R.tests(j).panel));
    if contains(panel,upper(string(needle)))
        T=R.tests(j);return
    end
end
end
function T=findTransferBase(R,base)
% Exact event-base match to prevent selecting Contra or the wrong subgroup.
T=[];
if ~isfield(R,'tests') || isempty(R.tests),return;end
suffix=['_' char(R.Hemisphere)];
expected=[char(base) suffix];
for k=1:numel(R.tests)
    if strcmp(R.tests(k).panel,expected)
        T=R.tests(k);
        return
    end
end
end
function s=displaySig(key)
if strcmp(key,'PupilZ'),s='Pupil';else,s='CaMKIIa';end
end
function s=prettyTrans(key)
switch key
    case 'AWAKEtoNREM',s='Awake to NREM';
    case 'NREMtoAWAKE',s='NREM to Awake';
    case 'NREMtoREM',s='NREM to REM';
    case 'REMtoAWAKE',s='REM to Awake';
    otherwise,s=key;
end
end
function fig=newFig(w,h)
if nargin<1,w=7.3;end
if nargin<2,h=6.4;end
fig=figure('Color','w','Visible','off','Units','inches','Position',[1 1 w h]);
end
function styleAx(ax,heading,ylabelString)
xlabel(ax,'Time / lag (s)');ylabel(ax,ylabelString);
title(ax,heading,'FontSize',10,'FontWeight','bold','Interpreter','none');
set(ax,'FontName','Arial','FontSize',9,'Box','off');
axis(ax,'square');
end
function statsTitle(ax,M)
subtitle(ax,sprintf('r = %.2f    R^2 = %.2f',M.r,M.R2), ...
    'FontSize',8,'FontWeight','normal');
end
function emptyPlot(ax,msg)
text(ax,0.5,0.5,msg,'Units','normalized', ...
    'HorizontalAlignment','center','FontSize',9);
end
function saveFigure(fig,folder,stub)
if ~isfolder(folder),mkdir(folder);end
savefig(fig,fullfile(folder,[stub '.fig']));
pos=get(fig,'Position');w=pos(3);h=pos(4);
assert(w<=8.5 && h<=11,'Figure exceeds Letter portrait page.');
set(fig,'PaperUnits','inches','PaperSize',[8.5 11], ...
    'PaperOrientation','portrait','PaperPositionMode','manual', ...
    'PaperPosition',[(8.5-w)/2 (11-h)/2 w h]);
print(fig,fullfile(folder,[stub '.pdf']),'-dpdf','-painters');
exportgraphics(fig,fullfile(folder,[stub '.png']),'Resolution',300);
close(fig);
end
