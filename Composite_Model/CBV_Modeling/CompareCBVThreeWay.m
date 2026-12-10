function CompareCBVThreeWay(Old,Seq,Joint,outFolder,historicalCSV)
% Compare trained models WITHOUT adjusting predictions or their parameters.
% Old can be [] if the historical .mat file has not been preserved.
% A historical CSV compares R2 only; it CANNOT compare kernels or inputs.
if nargin<5,historicalCSV='';end
if ~isfolder(outFolder),mkdir(outFolder);end
assert(Seq.zeroDelay && Joint.zeroDelay,'Both models must use zero delay.');
assert(Seq.cfg.kernelLengthSec==15 && Joint.cfg.kernelLengthSec==15,'Expected 15 s kernels');
assert(Seq.cfg.fs==Joint.cfg.fs,'Sampling frequencies differ');
assert(strcmpi(Seq.cfg.fitMode,'sequential') && strcmpi(Joint.cfg.fitMode,'joint'),'Wrong fit modes');
assert(isequal({Seq.models.name},{Joint.models.name}),'Model list/order changed');
assert(isequal(Seq.trainMask(:),Joint.trainMask(:)),'Training masks differ');
assert(isequal(Seq.cfg.fitWindowSec,Joint.cfg.fitWindowSec),'Training windows differ');
fields={'time','CBV','NE','ACh','CaMKIIa','Pupil'};
labels={'CurrentSeq_vs_Joint'}; pairs={Seq,Joint};
if ~isempty(Old),labels{end+1}='OldSeq_vs_CurrentSeq';pairs(end+1,:)={Old,Seq};end %#ok<AGROW>
inputRows={};
for q=1:size(pairs,1)
    a=pairs{q,1};b=pairs{q,2};
    for f=1:numel(fields)
        v=fields{f};x=a.training.(v)(:);y=b.training.(v)(:);
        nEqual=numel(x)==numel(y);
        delta=NaN;if nEqual,delta=max(abs(x-y));end
        inputRows(end+1,:)={labels{q},'Contra',v,nEqual,delta}; %#ok<AGROW>
    end
    keys=allConditions(b);
    for k=2:numel(keys)
        key=keys{k};[da,okA]=getData(a,key);[db,okB]=getData(b,key);
        for f=1:numel(fields)
            nEqual=false;delta=NaN;
            if okA&&okB
                x=da.(fields{f})(:);y=db.(fields{f})(:);nEqual=numel(x)==numel(y);
                if nEqual,delta=max(abs(x-y));end
            end
            inputRows(end+1,:)={labels{q},key,fields{f},nEqual,delta}; %#ok<AGROW>
        end
    end
end
T=cell2table(inputRows,'VariableNames',{'Comparison','Condition','Signal','SameLength','MaxAbsDifference'});
writetable(T,fullfile(outFolder,'Input_Identity_Audit.csv'));
assert(all(T.SameLength(strcmp(T.Comparison,'CurrentSeq_vs_Joint'))), 'Joint/seq data sizes differ. Stop.');
assert(all(T.MaxAbsDifference(strcmp(T.Comparison,'CurrentSeq_vs_Joint'))<1e-12), 'Joint and sequential inputs differ. Stop.');
if ~isempty(Old)
    diffOld=T.MaxAbsDifference(strcmp(T.Comparison,'OldSeq_vs_CurrentSeq'));
    fprintf('Old->current largest input difference: %.12g\n',max(diffOld));
end

models=string({Seq.models.name})';n=numel(models);
R2Seq=arrayfun(@(m)m.trainMetrics.R2,Seq.models)';
R2Joint=arrayfun(@(m)m.trainMetrics.R2,Joint.models)';
rSeq=arrayfun(@(m)m.trainMetrics.r,Seq.models)';
rJoint=arrayfun(@(m)m.trainMetrics.r,Joint.models)';
rmseSeq=arrayfun(@(m)m.trainMetrics.RMSE,Seq.models)';
rmseJoint=arrayfun(@(m)m.trainMetrics.RMSE,Joint.models)';
R2Old=nan(n,1);rOld=nan(n,1);rmseOld=nan(n,1);oldProvenance=repmat("Unavailable",n,1);
if ~isempty(Old)
    assert(isequal({Old.models.name},{Seq.models.name}),'Archived model list differs.');
    R2Old=arrayfun(@(m)m.trainMetrics.R2,Old.models)';
    rOld=arrayfun(@(m)m.trainMetrics.r,Old.models)';
    rmseOld=arrayfun(@(m)m.trainMetrics.RMSE,Old.models)';
    oldProvenance(:)="Archived MAT";
elseif ~isempty(historicalCSV) && isfile(historicalCSV)
    H=readtable(historicalCSV,'TextType','string');
    assert(all(ismember({'Model','Zero_R2'},H.Properties.VariableNames)), ...
       'Historical CSV needs Model and Zero_R2');
    for i=1:n
        row=find(H.Model==models(i),1);
        if ~isempty(row),R2Old(i)=H.Zero_R2(row);oldProvenance(i)="Historical Zero_R2 CSV";end
    end
end
A=table(models,oldProvenance,R2Old,R2Seq,R2Joint,R2Seq-R2Old,R2Joint-R2Seq, ...
    rOld,rSeq,rJoint,rmseOld,rmseSeq,rmseJoint, ...
    'VariableNames',{'Model','OldSource','OldR2','SequentialR2','JointR2','CurrentMinusOldR2','JointMinusSequentialR2', ...
    'OldPearsonR','SequentialPearsonR','JointPearsonR','OldRMSE','SequentialRMSE','JointRMSE'});
writetable(A,fullfile(outFolder,'Training_ThreeWay_All15.csv'));

keys=allConditions(Seq);transferRows={};
for c=1:numel(keys)
    key=keys{c};
    for i=1:n
        [os,rs]=getMetrics(Old,key,i);[ss,ms]=getMetrics(Seq,key,i);[js,mj]=getMetrics(Joint,key,i);
        transferRows(end+1,:)={key,models(i),os,rs.R2,rs.r,rs.RMSE,ss,ms.R2,ms.r,ms.RMSE,js,mj.R2,mj.r,mj.RMSE,mj.R2-ms.R2}; %#ok<AGROW>
    end
end
M=cell2table(transferRows,'VariableNames',{'Condition','Model','OldStatus','OldR2','OldPearsonR','OldRMSE', ...
    'SeqStatus','SeqR2','SeqPearsonR','SeqRMSE','JointStatus','JointR2','JointPearsonR','JointRMSE','JointMinusSeqR2'});
writetable(M,fullfile(outFolder,'Performance_AllConditions_All15.csv'));

signal={'NE','ACh','CaMKIIa','Pupil'};kernelRows={};
for i=1:n
    for j=1:numel(Seq.models(i).keys)
        id=Seq.models(i).keys(j);nm=signal{id};
        ps=Seq.models(i).parameters((j-1)*4+(1:3));
        pj=Joint.models(i).parameters((j-1)*4+(1:3));
        oldp=nan(1,3);oldDiff=NaN;
        if ~isempty(Old)
            oldp=Old.models(i).parameters((j-1)*4+(1:3));
            if numel(oldp)==3,oldDiff=max(abs(oldp-ps));end
        end
        hs=Seq.models(i).kernels.(nm)(:);hj=Joint.models(i).kernels.(nm)(:);
        assert(numel(hs)==numel(hj),'Kernel sample length mismatch');
        dk=max(abs(hj-hs));
        kernelRows(end+1,:)={models(i),nm,oldp(1),ps(1),pj(1),oldp(2),ps(2),pj(2), ...
            oldp(3),ps(3),pj(3),oldDiff,max(abs(ps-pj)),dk}; %#ok<AGROW>
    end
end
K=cell2table(kernelRows,'VariableNames',{'Model','Predictor','OldAmplitude','SeqAmplitude','JointAmplitude', ...
    'OldShape','SeqShape','JointShape','OldScale','SeqScale','JointScale', ...
    'OldVsSeqMaxParamDifference','JointVsSeqMaxParamDifference','JointVsSeqMaxKernelDifference'});
writetable(K,fullfile(outFolder,'FittedGammaParameters_All15.csv'));

% Visual overlays for representative primary models; numeric CSV covers all 15.
selection=[1 2 4 5 7 8 12 15];
for i=selection
    makeKernelFigure(Old,Seq,Joint,i,outFolder);
end
makePerformanceFigure(A,outFolder);
makeTransferFigure(M,Seq,outFolder);
makePredictionFigure(Old,Seq,Joint,outFolder);
if isempty(Old)
    fprintf('Archived MAT missing: historical kernel and input comparison unavailable.\n');
end
fprintf('Joint versus sequential: training R2 changes for %d models; max |delta|=%.5g.\n', ...
    nnz(abs(R2Joint-R2Seq)>1e-8),max(abs(R2Joint-R2Seq)));
end

function keys=allConditions(R)
keys={'Contra'};
for i=1:numel(R.transfers),keys{end+1}=R.transfers(i).name;end %#ok<AGROW>
end
function [D,ok]=getData(R,key)
D=[];ok=false;if isempty(R),return;end
if strcmp(key,'Contra'),D=R.training;ok=true;return;end
idx=find(strcmp({R.transfers.name},key),1);
if ~isempty(idx),D=R.transfers(idx).data;ok=true;end
end
function [status,metric]=getMetrics(R,key,mi)
metric=struct('R2',NaN,'r',NaN,'RMSE',NaN);status='UNAVAILABLE';
if isempty(R),return;end
if strcmp(key,'Contra')
    if mi<=numel(R.models),metric=R.models(mi).trainMetrics;status='FITTED';end
else
    idx=find(strcmp({R.transfers.name},key),1);
    if isempty(idx)||mi>numel(R.transfers(idx).models),return;end
    item=R.transfers(idx).models(mi);status=item.status;
    if strcmp(item.status,'TESTED'),metric=item.metrics;end
end
end
function [y,D,ok]=getPrediction(R,key,mi)
y=[];[D,ok]=getData(R,key);if ~ok,return;end
if strcmp(key,'Contra'),y=R.models(mi).trainPrediction;
else
    idx=find(strcmp({R.transfers.name},key),1);
    if strcmp(R.transfers(idx).models(mi).status,'TESTED'),y=R.transfers(idx).models(mi).prediction;
    else,ok=false;end
end
end
function makeKernelFigure(Old,Seq,Joint,mi,out)
cols=[.10 .45 .78;.92 .49 .13;.35 .35 .35];sig={'NE','ACh','CaMKIIa','Pupil'};
n=numel(Seq.models(mi).keys);fig=figure('Color','w','Visible','off','Units','inches','Position',[.2 .2 8 10]);
tl=tiledlayout(fig,ceil(n/2),2,'TileSpacing','compact','Padding','compact');
for j=1:n
    ax=nexttile(tl);hold(ax,'on');id=Seq.models(mi).keys(j);name=sig{id};
    h=Seq.models(mi).kernels.(name);t=(0:numel(h)-1)'/Seq.cfg.fs;
    plot(ax,t,h,'Color',cols(1,:),'LineWidth',1.5,'DisplayName','Sequential residual');
    h=Joint.models(mi).kernels.(name);plot(ax,t,h,'Color',cols(2,:),'LineWidth',1.5,'DisplayName','Joint');
    if ~isempty(Old)
        h=Old.models(mi).kernels.(name);
        plot(ax,t,h,'Color',cols(3,:),'LineWidth',1.2,'DisplayName','Archived sequential');
    end
    xlim(ax,[0 15]);xlabel(ax,'Lag (s)');ylabel(ax,'Kernel');title(ax,name,'Interpreter','none');style(ax);
    if j==1,legend(ax,'Location','best','Box','off');end
end
sgtitle(tl,['CBV gamma kernel comparison | ' Seq.models(mi).name],'Interpreter','none');
savePlot(fig,out,sprintf('Kernels_Model_%02d',mi));
end
function makePerformanceFigure(T,out)
fig=figure('Color','w','Visible','off','Units','inches','Position',[.2 .2 8 10]);tl=tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
for panel=1:2
 ax=nexttile(tl);hold(ax,'on');
 if panel==1
     v=[T.SequentialR2 T.JointR2];cols=[.10 .45 .78;.92 .49 .13];leg={'Sequential','Joint'};
 else
     v=[T.SequentialPearsonR T.JointPearsonR];cols=[.10 .45 .78;.92 .49 .13];leg={'Sequential','Joint'};
 end
 if panel==1,vPlot=asinh(v);else,vPlot=v;end
 b=bar(ax,1:15,vPlot,'grouped','BarWidth',.6);
 for j=1:2,b(j).FaceColor=cols(j,:);b(j).EdgeColor='none';end
 set(ax,'XTick',1:15,'XTickLabel',arrayfun(@(i)sprintf('M%02d',i),1:15,'UniformOutput',false));
 if panel==1
  xlabel(ax,'Model index (see CSV)');ylabel(ax,'Training R² (signed asinh)');
  vals=[-10 -5 -2 -1 0 .25 .5 1 2 5 10];yticks(ax,asinh(vals));yticklabels(ax,compose('%g',vals));
 else,xlabel(ax,'Model index');ylabel(ax,'Pearson r');ylim(ax,[-1 1]);end
 if panel==1,legend(ax,leg,'Location','best','Box','off');end
 style(ax);
end
savePlot(fig,out,'Training_SequentialVsJoint');
end
function makeTransferFigure(M,Seq,out)
keys=allConditions(Seq);selection=[5 12];
fig=figure('Color','w','Visible','off','Units','inches','Position',[.2 .2 8 10]);tl=tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
for j=1:2
 ax=nexttile(tl);model=string(Seq.models(selection(j)).name);idx=string(M.Model)==model;
 s=M.SeqR2(idx);z=M.JointR2(idx);labs=string(M.Condition(idx));
 bars=bar(ax,1:numel(s),asinh([s z]),'grouped','BarWidth',.58);
 bars(1).FaceColor=[.1 .45 .78];bars(2).FaceColor=[.92 .49 .13];
 bars(1).EdgeColor='none';bars(2).EdgeColor='none';
 xticks(ax,1:numel(s));xticklabels(ax,labs);xtickangle(ax,25);
 values=[-100 -25 -10 -5 -1 0 .25 .5 1];yticks(ax,asinh(values));yticklabels(ax,compose('%g',values));
 xlabel(ax,'Condition');ylabel(ax,'R² (signed asinh)');title(ax,model,'Interpreter','none');style(ax);
 if j==1,legend(ax,{'Sequential','Joint'},'Location','best','Box','off');end
end
savePlot(fig,out,'SelectedModel_TransferR2');
end
function makePredictionFigure(Old,Seq,Joint,out)
keys={'Contra','Ipsi','AWAKEtoNREM','NREMtoAWAKE'};mi=5;
fig=figure('Color','w','Visible','off','Units','inches','Position',[.2 .2 8 10]);tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
for j=1:numel(keys)
 ax=nexttile(tl);hold(ax,'on');[s,D,ok]=getPrediction(Seq,keys{j},mi);assert(ok,'Missing sequential prediction');
 [z,~,ok]=getPrediction(Joint,keys{j},mi);assert(ok,'Missing joint prediction');
 plot(ax,D.time,D.CBV,'Color',[.635 .078 .184],'LineWidth',1.6,'DisplayName','Observed CBV');
 plot(ax,D.time,s,'Color',[.1 .45 .78],'LineWidth',1.3,'DisplayName','Sequential');
 plot(ax,D.time,z,'Color',[.92 .49 .13],'LineWidth',1.3,'DisplayName','Joint');
 if ~isempty(Old)
    [o,~,ok]=getPrediction(Old,keys{j},mi);
    if ok,plot(ax,D.time,o,'Color',[.35 .35 .35],'LineWidth',1.1,'DisplayName','Archived');end
 end
 if j==1,xlim(ax,Seq.cfg.fitWindowSec);else,xlim(ax,[D.time(1) D.time(end)]);end
 xlabel(ax,'Time (s)');ylabel(ax,'CBV');title(ax,keys{j},'Interpreter','none');style(ax);
 if j==1,legend(ax,'Location','best','Box','off');end
end
sgtitle(tl,'NE+CaMKIIa: observed CBV versus sequential and joint');
savePlot(fig,out,'SelectedModel_Predictions');
end
function style(ax)
set(ax,'FontName','Arial','FontSize',8,'Box','off','TickDir','out','LineWidth',.7);axis(ax,'square');
if isprop(ax.YAxis,'Exponent'),ax.YAxis.Exponent=0;end
end
function savePlot(fig,folder,name)
set(fig,'Renderer','painters','RendererMode','manual','PaperUnits','inches','PaperSize',[8.5 11], ...
    'PaperPosition',[.25 .25 8 10.5],'PaperPositionMode','manual');
savefig(fig,fullfile(folder,[name '.fig']));
print(fig,fullfile(folder,[name '.pdf']),'-dpdf','-painters');
exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',300);
close(fig);
end
