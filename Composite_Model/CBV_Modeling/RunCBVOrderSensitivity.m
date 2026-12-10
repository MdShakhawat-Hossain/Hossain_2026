function RunCBVOrderSensitivity()
% Compare predictor priority orders with identical cached inputs and
% original residual-sequential gamma fitting. NO saved base model is overwritten.
% Requires fmincon and the existing D:\CombinedModel\Cache data.
clc;
parentFolder = 'D:\';
all24 = false; % true: all 24 global priorities (computationally expensive)
% Targeted priorities: original, NE-first, ACh-first, and pupil-first.
orders = {
    {'CaMKIIa','NE','ACh','Pupil'}; % baseline
    {'NE','CaMKIIa','ACh','Pupil'}; % NE first
    {'CaMKIIa','ACh','NE','Pupil'}; % ACh before NE
    {'Pupil','CaMKIIa','NE','ACh'}; % Pupil first
    {'CaMKIIa','Pupil','NE','ACh'}; % Pupil second
    {'NE','ACh','CaMKIIa','Pupil'}  % both neuromodulators first
};
if all24
    base={'NE','ACh','CaMKIIa','Pupil'};
    ii=perms(1:4); orders=cell(size(ii,1),1);
    for j=1:size(ii,1),orders{j}=base(ii(j,:));end
end
addpath(fileparts(mfilename('fullpath')));
resultsRoot=fullfile(parentFolder,'CombinedModel','Results');
cacheFile=fullfile(parentFolder,'CombinedModel','Cache','CombinedFilteredInputs.mat');
assert(isfile(cacheFile),'Missing cached input file: %s',cacheFile);
outputRoot=fullfile(resultsRoot,'CBV_OrderSensitivity_K15');
if ~isfolder(outputRoot),mkdir(outputRoot);end
originalFile=fullfile(resultsRoot,'Sequential_K15_residual_ZeroDelay','CombinedCBVResults.mat');
assert(isfile(originalFile),'Missing reference sequential fit: %s',originalFile);
S=load(originalFile,'Results'); original=S.Results;
assert(strcmpi(original.cfg.sequentialMethod,'residual') && original.cfg.kernelLengthSec==15,...
    'Reference fit is not the K15 residual-sequential model.');
assert(isequal(original.cfg.sequentialOrder,orders{1}), 'Reference uses a different priority order.');
referenceInput=original.training;
cacheBefore=dir(cacheFile);
fits=cell(numel(orders)+2,1);
labels=strings(numel(fits),1);
fits{1}=original;labels(1)="Original_saved";
jointFile=fullfile(resultsRoot,'Joint_K15_residual_ZeroDelay','CombinedCBVResults.mat');
if isfile(jointFile)
    S=load(jointFile,'Results');fits{2}=S.Results; labels(2)="Joint_saved";
    assert(isequaln(fits{2}.training,referenceInput), 'Joint and sequential input arrays differ.');
else
    warning('Joint saved result missing; joint rows omitted.');
    labels(2)="Joint_missing";
end
for i=1:numel(orders)
    o=orders{i}; name=strjoin(o,'_');
    fprintf('\nOrder %d/%d: %s\n',i,numel(orders),strjoin(o,' -> '));
    fit=FitCBVSequentialOrderIsolated(parentFolder,'sequential',o,15,'residual',false);
    assert(isequaln(fit.training,referenceInput),'Input changed in %s; STOP.',name);
    assert(isequal(fit.trainMask,original.trainMask), 'Training mask changed in %s.',name);
    fits{i+2}=fit;labels(i+2)=string(name);
end
cacheAfter=dir(cacheFile);
assert(cacheAfter.bytes==cacheBefore.bytes && cacheAfter.datenum==cacheBefore.datenum,...
    'Cached input file changed unexpectedly.');

% Long-form comparisons: every model and every condition.
rows={};paramrows={};
for i=1:numel(fits)
    F=fits{i};if isempty(F),continue;end
    for m=1:15
        md=F.models(m);
        if strcmpi(md.status,'FITTED')
            q=md.trainMetrics;
            rows(end+1,:)={char(labels(i)),md.name,'Contra_FIT',q.R2,q.r,q.RMSE,md.exitflag}; %#ok<AGROW>
            for k=1:numel(md.keys)
                v=md.parameters(4*(k-1)+(1:4));
                pName={'NE','ACh','CaMKIIa','Pupil'};
                paramrows(end+1,:)={char(labels(i)),md.name,pName{md.keys(k)},v(1),v(2),v(3),v(4)}; %#ok<AGROW>
            end
        end
        for q=1:numel(F.transfers)
            tr=F.transfers(q).models(m);
            if strcmpi(tr.status,'TESTED')
                mm=tr.metrics;
                rows(end+1,:)={char(labels(i)),md.name,F.transfers(q).name,mm.R2,mm.r,mm.RMSE,md.exitflag}; %#ok<AGROW>
            end
        end
    end
end
T=cell2table(rows,'VariableNames',{'Order','Model','Condition','R2','PearsonR','RMSE','ExitFlag'});
P=cell2table(paramrows,'VariableNames',{'Order','Model','Predictor','Amplitude','Shape','Scale','Delay'});
writetable(T,fullfile(outputRoot,'OrderSensitivity_AllModels_AllConditions.csv'));
writetable(P,fullfile(outputRoot,'OrderSensitivity_GammaParameters.csv'));

% Key outcomes in main manuscript: emphasize held-out conditions, never
% choose an order based solely on Contra FIT.
keyModels={'NE+CaMKIIa','CaMKIIa+Pupil','NE+ACh+CaMKIIa','NE+ACh+CaMKIIa+Pupil'};
heldOut={'Ipsi','Whisk_2_to_5','Movement_gt10','AWAKEtoNREM','NREMtoAWAKE'};
summary={};
for i=1:numel(fits)
    if isempty(fits{i}),continue;end
    for m=1:numel(keyModels)
        ix=strcmp(T.Order,char(labels(i))) & strcmp(T.Model,keyModels{m});
        allRows=T(ix,:);train=allRows(strcmp(allRows.Condition,'Contra_FIT'),:);
        tested=allRows(ismember(allRows.Condition,heldOut),:);
        if isempty(train),continue;end
        summary(end+1,:)={char(labels(i)),keyModels{m},train.R2(1), ...
            median(tested.R2,'omitnan'),mean(tested.R2,'omitnan'), ...
            median(tested.PearsonR,'omitnan'),height(tested)}; %#ok<AGROW>
    end
end
U=cell2table(summary,'VariableNames',{'Order','Model','ContraFitR2','HeldOutMedianR2','HeldOutMeanR2','HeldOutMedianR','NumHeldOut'});
writetable(U,fullfile(outputRoot,'OrderSensitivity_ManuscriptModels.csv'));

% R2 by condition / order for two central models.
for mi=1:2
    model=keyModels{mi}; ff=figure('Color','w','Position',[100 100 1100 650]);
    hold on;names={'Contra_FIT','Ipsi','Whisk_2_to_5','Movement_gt10','AWAKEtoNREM','NREMtoAWAKE'};
    x=1:numel(names);
    plotNames=["Original_saved";"Joint_saved";labels(3:end)];
    for k=1:numel(plotNames)
        y=nan(1,numel(names));
        for z=1:numel(names)
            a=T(strcmp(T.Order,char(plotNames(k))) & strcmp(T.Model,model) & strcmp(T.Condition,names{z}),:);
            if ~isempty(a),y(z)=a.R2(1);end
        end
        plot(x,y,'-o','LineWidth',1.25,'MarkerSize',4,'DisplayName',char(plotNames(k)));
    end
    yline(0,'k:');xticks(x);xticklabels(names);xtickangle(25);ylabel('R^2 (untransformed)');
    title(['Order sensitivity | ' model]);legend('Location','eastoutside','Interpreter','none');
    grid on;box off;set(gca,'TickLabelInterpreter','none');
    exportgraphics(ff,fullfile(outputRoot,['OrderSensitivity_' strrep(model,'+','_') '.pdf']),'ContentType','vector');
    savefig(ff,fullfile(outputRoot,['OrderSensitivity_' strrep(model,'+','_') '.fig']));close(ff);
end
fprintf('\nSaved order sensitivity outputs: %s\n',outputRoot);
fprintf('Review OrderSensitivity_ManuscriptModels.csv, then all-conditions table.\n');
end
