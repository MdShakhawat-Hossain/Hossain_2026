function MakeFinalCBVFigures(R,root)
% All figures use saved model predictions. No refitting.
C = FinalCBVColors();
keys = {'Contra','Ipsi','Auditory','Whisk_2_to_5','Movement_gt10', ...
        'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
labels = {'Contra (fitting)','Ipsilateral','Auditory', ...
    'Whisking 2–5 s','Movement >10 s','Awake → NREM', ...
    'NREM → Awake','NREM → REM','REM → Awake'};

assert(numel(R.models)==15,'Expected all 15 models.');
assert(numel(R.transfers)==8,'Expected eight transfer conditions.');
if ~isfolder(root),mkdir(root);end

mainFigure(R,C,keys,labels,fullfile(root,'Main'));
performanceFigure(R,C,keys,labels,fullfile(root,'S1_All15_Performance'));
kernelFigures(R,C,fullfile(root,'S2_All_Kernels'));
conditionGrid(R,C,keys,labels,[5 12], ...
    fullfile(root,'S3_SelectedModels'),'S3_Selected_TwoModels');
for mi=[1 2 4 8]
    name=safeName(R.models(mi).name);
    conditionGrid(R,C,keys,labels,mi, ...
        fullfile(root,'S4_Standalone'),['S4_' name]);
end
for mi=[3 7]
    name=safeName(R.models(mi).name);
    conditionGrid(R,C,keys,labels,mi, ...
        fullfile(root,'S5_NEACh_Combinations'),['S5_' name]);
end
for mi=1:15
    name=safeName(R.models(mi).name);
    conditionGrid(R,C,keys,labels,mi, ...
        fullfile(root,'All15_Prediction_Pages'),sprintf('Model_%02d_%s',mi,name));
end
writeTables(R,keys,fullfile(root,'Source_Data'));
end

function mainFigure(R,C,keys,labels,folder)
[f,t] = newFigure(3,3,12,11);

ax1 = nexttile(t); plotKernels(ax1,R,C,5);  title(ax1,'A  CaMKIIa + NE kernels');
ax2 = nexttile(t); plotKernels(ax2,R,C,12); title(ax2,'B  CaMKIIa + Pupil kernels');
sharedY = [min([ylim(ax1) ylim(ax2)]) max([ylim(ax1) ylim(ax2)])];
sharedY = [min(sharedY(1),0) max(sharedY(2),0)];
if sharedY(1)==sharedY(2),sharedY=sharedY+[-1 1]*max(1,abs(sharedY(1)));end
ylim(ax1,sharedY);ylim(ax2,sharedY);
ax = nexttile(t); plotDecomposition(ax,R,C,5); title(ax,'C  CaMKIIa + NE: fitting');
ax = nexttile(t); plotDecomposition(ax,R,C,12);title(ax,'D  CaMKIIa + Pupil: fitting');
ax = nexttile(t); plotPrediction(ax,R,C,keys{2},labels{2},[5 12]); title(ax,'E  Ipsilateral');
ax = nexttile(t); plotPrediction(ax,R,C,keys{4},labels{4},[5 12]); title(ax,'F  Whisking 2–5 s');
ax = nexttile(t); plotPrediction(ax,R,C,keys{6},labels{6},[5 12]); title(ax,'G  Awake → NREM');
ax = nexttile(t); plotScores(ax,R,C,keys,labels,[5 12],'R2'); title(ax,'H  Model R²');
legend(ax,'Location','southoutside','Orientation','horizontal','Box','off','FontSize',7);
ax = nexttile(t); plotScores(ax,R,C,keys,labels,[5 12],'RMSE'); title(ax,'I  Model RMSE');
legend(ax,'Location','southoutside','Orientation','horizontal','Box','off','FontSize',7);
exportFigure(f,folder,'Main_CaMKIIa_NE_vs_CaMKIIa_Pupil');
end

function conditionGrid(R,C,keys,labels,modelIDs,folder,fileName)
[f,t] = newFigure(3,3,12,11);
for c=1:9
    ax=nexttile(t);
    plotPrediction(ax,R,C,keys{c},labels{c},modelIDs);
    title(ax,sprintf('%s  %s',char('A'+c-1),labels{c}));
end
exportFigure(f,folder,fileName);
end

function performanceFigure(R,C,keys,labels,folder)
training = nan(15,1);
transfer = nan(15,8);
rmse = nan(15,8);
for mi=1:15
    training(mi)=R.models(mi).trainMetrics.R2;
    for c=2:9
        [~,idx]=conditionData(R,keys{c});
        met = R.transfers(idx).models(mi);
        if strcmp(met.status,'TESTED')
            transfer(mi,c-1)=met.metrics.R2;
            rmse(mi,c-1)=met.metrics.RMSE;
        end
    end
end

[f,t] = newFigure(2,2,17,12);
ax=nexttile(t); hold(ax,'on');
for mi=1:15
    barh(ax,mi,training(mi),0.65,'FaceColor',C.Models(mi,:),'EdgeColor','none');
end
set(ax,'YDir','reverse','YTick',1:15,'YTickLabel',shortNames(R));
xlabel(ax,'Fitting R²');title(ax,'A  Fitting: all 15 models');style(ax);

ax=nexttile(t);hold(ax,'on');
med=median(transfer,2,'omitnan');
for mi=1:15
    barh(ax,mi,med(mi),0.65,'FaceColor',C.Models(mi,:),'EdgeColor','none');
end
set(ax,'YDir','reverse','YTick',1:15,'YTickLabel',shortNames(R));
xlabel(ax,'Median transfer R²');title(ax,'B  Transfer: all 15 models');style(ax);

ax=nexttile(t);
imagesc(ax,transfer);
colormap(ax,parula(256));
clim(ax,[-0.5 1]);  % Extreme negative R² values are clipped for display only.
cb=colorbar(ax);cb.Label.String='Transfer R² (values below -0.5 clipped)';
cb.Ticks=[-0.5 0 0.25 0.5 0.75 1];
xticks(ax,1:8);xticklabels(ax,labels(2:end));xtickangle(ax,55);
yticks(ax,1:15);yticklabels(ax,shortNames(R));
title(ax,'C  Transfer performance by condition');style(ax);

ax=nexttile(t);hold(ax,'on');
for mi=1:15
    scatter(ax,training(mi),med(mi),48,C.Models(mi,:),'filled');
    if ismember(mi,[5 12])
        text(ax,training(mi),med(mi),['  ' R.models(mi).name],'FontSize',8);
    end
end
xlabel(ax,'Fitting R²');ylabel(ax,'Median transfer R²');
title(ax,'D  Fitting versus transfer');style(ax);
exportFigure(f,folder,'S1_All15_ModelPerformance');

T=table(string({R.models.name})',training,med, ...
    'VariableNames',{'Model','TrainingR2','MedianTransferR2'});
if ~isfolder(folder),mkdir(folder);end
writetable(T,fullfile(folder,'S1_ModelRanking.csv'));
end

function kernelFigures(R,C,folder)
% Full-range kernels and focused views use identical saved curves.
[f,t] = newFigure(2,3,18,11);

plotKernelPanel(nexttile(t),R,C,'NE',[0 15],true,'A  NE (8 fitted kernels)');
axNE = nexttile(t);
plotKernelPanel(axNE,R,C,'NE',[2 3],false,'B  NE (detail)');
labelNEFamilies(axNE,R);
plotKernelPanel(nexttile(t),R,C,'ACh',[0 15],true,'C  ACh (8 fitted kernels)');
plotKernelPanel(nexttile(t),R,C,'CaMKIIa',[0 15],true,'D  CaMKIIa (8 fitted kernels)');
plotKernelPanel(nexttile(t),R,C,'CaMKIIa',[0.3 0.8],false,'E  CaMKIIa (detail)');
plotKernelPanel(nexttile(t),R,C,'Pupil',[0 15],true,'F  Pupil (8 fitted kernels)');

exportFigure(f,folder,'S2_All15_Kernels_2x3');
end

function plotKernelPanel(ax,R,C,predictor,window,showLegend,panelTitle)
models = find(arrayfun(@(m)isfield(m.kernels,predictor),R.models));
assert(numel(models)==8,'Expected eight %s-containing models.',predictor);

% Group NE labels according to model membership, never by model index text.
if strcmp(predictor,'NE')
    withCaMKIIa = arrayfun(@(mi)ismember(3,R.models(mi).keys),models);
    models = [models(~withCaMKIIa) models(withCaMKIIa)];
end

hold(ax,'on');
handles = gobjects(1,numel(models));
labels = cell(1,numel(models));
for j=1:numel(models)
    mi=models(j);
    kernel=R.models(mi).kernels.(predictor)(:);
    lag=(0:numel(kernel)-1)'/R.cfg.fs;
    handles(j)=plot(ax,lag,kernel,'-', ...
        'Color',C.Models(mi,:),'LineWidth',1.65, ...
        'DisplayName',R.models(mi).name);
    labels{j}=R.models(mi).name;
end

xlim(ax,window);
if diff(window)>=10
    ax.XTick=0:5:R.cfg.kernelLengthSec;
    ax.XAxis.MinorTickValues=0:1:R.cfg.kernelLengthSec;
elseif strcmp(predictor,'NE')
    ax.XTick=2:0.25:3;
    ax.XAxis.MinorTickValues=2:0.125:3;
else
    ax.XTick=0.3:0.1:0.8;
    ax.XAxis.MinorTickValues=0.3:0.05:0.8;
end
ax.XMinorTick='on';
xlabel(ax,'Lag (s)');
ylabel(ax,'Signed kernel');
title(ax,panelTitle);
style(ax);

if showLegend
    % Explicit line handles prevent mismatches between text and curves.
    legend(ax,handles,labels,'Location','southoutside','NumColumns',2, ...
        'FontSize',6.4,'Box','off','Interpreter','none');
end
end

function labelNEFamilies(ax,R)
% Locate family peaks from fitted data instead of making assumptions.
models=find(arrayfun(@(m)isfield(m.kernels,'NE'),R.models));
withCaMKIIa=arrayfun(@(mi)ismember(3,R.models(mi).keys),models);
sets={models(withCaMKIIa),models(~withCaMKIIa)};
labels={'With CaMKIIa (4 models)','Without CaMKIIa (4 models)'};

for g=1:2
    times=zeros(1,numel(sets{g}));
    amplitudes=zeros(1,numel(sets{g}));
    for j=1:numel(sets{g})
        kernel=R.models(sets{g}(j)).kernels.NE(:);
        [amplitudes(j),idx]=min(kernel);
        times(j)=(idx-1)/R.cfg.fs;
    end
    % Use the fitted family trough; keep labels within the narrowed zoom window.
    y=median(amplitudes);
    x=median(times);
    plot(ax,x,y,'o','MarkerSize',4,'MarkerFaceColor',[0.25 0.25 0.25], ...
        'MarkerEdgeColor',[0.25 0.25 0.25],'HandleVisibility','off');
    if g==1
        text(ax,2.98,y,labels{g},'FontSize',7.5,'Color',[0.2 0.2 0.2],'Interpreter','none','HorizontalAlignment','right');
    else
        text(ax,2.50,y,labels{g},'FontSize',7.5,'Color',[0.2 0.2 0.2],'Interpreter','none','HorizontalAlignment','right');
    end
end
end

function plotKernels(ax,R,C,mi)
names={'NE','ACh','CaMKIIa','Pupil'};
hold(ax,'on');
for id=R.models(mi).keys
    name=names{id};h=R.models(mi).kernels.(name)(:);
    tm=(0:numel(h)-1)'/R.cfg.fs;
    plot(ax,tm,h,'Color',C.(name),'LineWidth',1.8,'DisplayName',name);
end
xlim(ax,[0 R.cfg.kernelLengthSec]);xlabel(ax,'Lag (s)');
ylabel(ax,'Signed kernel');legend(ax,'show','Box','off','Location','southoutside');style(ax);
end

function plotDecomposition(ax,R,C,mi)
assert(ismember(mi,[5 12]),'Main decompositions use the two selected models.');
names={'NE','ACh','CaMKIIa','Pupil'};
D=R.training;m=R.models(mi);hold(ax,'on');
plot(ax,D.time,D.CBV,'Color',C.CBV,'LineWidth',2, ...
    'DisplayName','Observed CBV');
plot(ax,D.time,m.trainPrediction,'Color',C.Models(mi,:), ...
    'LineWidth',1.8,'DisplayName',[m.name ' predicted']);
for id=m.keys
    name=names{id};
    plot(ax,D.time,m.trainParts.(name),'Color',C.(name), ...
        'LineWidth',1.35,'DisplayName',[name ' contribution']);
end
xlim(ax,R.cfg.fitWindowSec);xlabel(ax,'Time (s)');
ylabel(ax,'CBV / signed components');
legend(ax,'show','Box','off','FontSize',7,'Location','southoutside');style(ax);
end

function plotPrediction(ax,R,C,key,~,models)
[D,idx] = conditionData(R,key);
hold(ax,'on');
plot(ax,D.time,D.CBV,'Color',C.CBV,'LineWidth',2, ...
    'DisplayName','Observed CBV');
for mi=models
    if idx==0
        y=R.models(mi).trainPrediction;
    else
        q=R.transfers(idx).models(mi);
        if ~strcmp(q.status,'TESTED'),continue;end
        y=q.prediction;
    end
    plot(ax,D.time,y,'Color',C.Models(mi,:),'LineWidth',1.6, ...
        'DisplayName',[R.models(mi).name ' predicted']);
end
if ismember(key,{'Contra','Ipsi','Auditory','Whisk_2_to_5','Movement_gt10'}), xlim(ax,R.cfg.fitWindowSec);
else,xlim(ax,[D.time(1) D.time(end)]);end
xlabel(ax,'Time (s)');ylabel(ax,'CBV');
legend(ax,'show','Box','off','FontSize',6.5,'Location','southoutside');style(ax);
if ismember(key,{'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'}), setappdata(ax,'SleepTransitionKey',key); end
end

function plotScores(ax,R,C,keys,labels,models,field)
hold(ax,'on');
for j=1:numel(models)
    mi=models(j);v=nan(1,9);
    for c=1:9
        if c==1,met=R.models(mi).trainMetrics;
        else
            [~,idx]=conditionData(R,keys{c});q=R.transfers(idx).models(mi);
            if ~strcmp(q.status,'TESTED'),continue;end
            met=q.metrics;
        end
        v(c)=met.(field);
    end
    plot(ax,1:9,v,'-o','MarkerSize',3, ...
        'Color',C.Models(mi,:),'LineWidth',1.6, ...
        'DisplayName',R.models(mi).name);
end
xticks(ax,1:9);xticklabels(ax,labels);xtickangle(ax,60);
xlim(ax,[0.5 9.5]);ylabel(ax,field);
legend(ax,'show','Box','off','Location','southoutside','FontSize',7);style(ax);
end

function writeTables(R,keys,folder)
if ~isfolder(folder),mkdir(folder);end
rows=cell(0,6);
for c=1:9
    [D,idx]=conditionData(R,keys{c});
    for mi=1:15
        if idx==0
            pred=R.models(mi).trainPrediction;
            met=R.models(mi).trainMetrics;
        else
            q=R.transfers(idx).models(mi);
            if ~strcmp(q.status,'TESTED'),continue;end
            pred=q.prediction;met=q.metrics;
        end
        rows(end+1,:)={keys{c},R.models(mi).name,mi,met.R2,met.r,met.RMSE}; %#ok<AGROW>
        T=table(D.time(:),D.CBV(:),pred(:), ...
            'VariableNames',{'TimeSeconds','ObservedCBV','PredictedCBV'});
        out=fullfile(folder,'Predictions',sprintf('%02d_%s',mi,safeName(R.models(mi).name)));
        if ~isfolder(out),mkdir(out);end
        writetable(T,fullfile(out,[keys{c} '.csv']));
    end
end
T=cell2table(rows,'VariableNames',{'Condition','Model','ModelIndex','R2','PearsonR','RMSE'});
writetable(T,fullfile(folder,'All15_ConditionMetrics.csv'));

names={'NE','ACh','CaMKIIa','Pupil'};
for mi=1:15
    m=R.models(mi);
    kdir=fullfile(folder,'Kernels',sprintf('%02d_%s',mi,safeName(m.name)));
    if ~isfolder(kdir),mkdir(kdir);end
    for id=m.keys
        nm=names{id};h=m.kernels.(nm)(:);
        tm=(0:numel(h)-1)'/R.cfg.fs;
        writetable(table(tm,h,'VariableNames',{'LagSeconds','SignedKernel'}), ...
            fullfile(kdir,[nm '.csv']));
    end
end
for mi=[5 12]
    m=R.models(mi);
    d=R.training;T=table(d.time(:),d.CBV(:),m.trainPrediction(:), ...
        'VariableNames',{'TimeSeconds','ObservedCBV','TotalPrediction'});
    for id=m.keys
        nm=names{id};T.(nm)=m.trainParts.(nm)(:);
    end
    writetable(T,fullfile(folder,sprintf('TrainingDecomposition_%s.csv',safeName(m.name))));
end
end

function [D,idx]=conditionData(R,key)
if strcmp(key,'Contra')
    D=R.training;idx=0;
else
    idx=find(strcmp({R.transfers.name},key),1);
    assert(~isempty(idx),'Missing condition: %s',key);
    D=R.transfers(idx).data;
end
end

function names=shortNames(R)
names=arrayfun(@(k)R.models(k).name,1:15,'UniformOutput',false);
end

function txt=safeName(txt)
txt=regexprep(txt,'[^A-Za-z0-9]','_');
end

function [f,t]=newFigure(nr,nc,~,~)
f=figure('Visible','on','Color','white','Units','inches', ...
    'Position',[0.5 0.5 11 8.5], ...
    'PaperUnits','inches','PaperSize',[11 8.5], ...
    'PaperPositionMode','manual', ...
    'PaperPosition',[0.15 0.15 10.7 8.2]);
t=tiledlayout(f,nr,nc,'TileSpacing','compact','Padding','compact');
end

function style(ax)
set(ax,'FontName','Arial','FontSize',8,'Box','off', ...
    'TickDir','out','LineWidth',0.85,'XGrid','off','YGrid','off');
axis(ax,'square');
end

function exportFigure(f,folder,name)
if ~isfolder(folder),mkdir(folder);end
set(f,'Visible','on');
L=findall(f,'Type','legend');
set(L,'ItemTokenSize',[10 8],'AutoUpdate','off');
drawnow;
A=findall(f,'Type','axes');
for j=1:numel(A)
    if isappdata(A(j),'SleepTransitionKey'), addSleepStateBar(A(j),getappdata(A(j),'SleepTransitionKey')); end
end
drawnow;
savefig(f,fullfile(folder,[name '.fig']));
print(f,fullfile(folder,[name '.pdf']),'-dpdf','-painters');
exportgraphics(f,fullfile(folder,[name '.png']), ...
    'Resolution',300,'BackgroundColor','white');
close(f);
end

function addSleepStateBar(ax,key)
% Original sleep-state RGB values from Fig4_FP_Transition_GRAB_withStats.
awake=[0 64 64]/255; nrem=[0 174 239]/255; rem=[254 139 0]/255;
switch key
    case 'AWAKEtoNREM', colors={awake,nrem}; labels={'Awake','NREM'};
    case 'NREMtoAWAKE', colors={nrem,awake}; labels={'NREM','Awake'};
    case 'NREMtoREM', colors={nrem,rem}; labels={'NREM','REM'};
    case 'REMtoAWAKE', colors={rem,awake}; labels={'REM','Awake'};
end
xl=xlim(ax); yl=ylim(ax); span=diff(yl);
% Place the strip outside the data area without changing either axis limit.
xlim(ax,xl); ylim(ax,yl);
y0=yl(2)+0.015*span; y1=yl(2)+0.075*span;
edges=[xl(1) 0 xl(2)];
for j=1:2
    x0=edges(j); x1=edges(j+1);
    patch(ax,[x0 x1 x1 x0],[y0 y0 y1 y1],colors{j},'EdgeColor','none','Clipping','off','HandleVisibility','off','PickableParts','none');
    text(ax,mean([x0 x1]),mean([y0 y1]),labels{j},'Color','white','FontSize',6,'FontName','Arial','HorizontalAlignment','center','VerticalAlignment','middle','Clipping','off','HandleVisibility','off','Interpreter','none');
end
ax.Title.Units='normalized';
p=ax.Title.Position; p(2)=1.09; ax.Title.Position=p;
end
