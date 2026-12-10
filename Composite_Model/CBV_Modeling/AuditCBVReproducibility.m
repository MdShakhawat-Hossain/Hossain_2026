function AuditCBVReproducibility(R,outputFolder,referenceMatFile)
% CBV reproducibility audit. NEVER refits or alters a model/figure.
% Optional referenceMatFile: old result file preserved at DIFFERENT path.
if nargin<3,referenceMatFile='';end
if ~isfolder(outputFolder),mkdir(outputFolder);end
names=string({R.models.name})';
n=numel(R.models);R2=nan(n,1);r=R2;RMSE=R2;AICc=R2;ExitFlag=R2;
for i=1:n
    x=R.models(i);R2(i)=x.trainMetrics.R2;r(i)=x.trainMetrics.r;RMSE(i)=x.trainMetrics.RMSE;AICc(i)=x.trainMetrics.AICc;ExitFlag(i)=x.exitflag;
end
T=table(names,R2,r,RMSE,AICc,ExitFlag,'VariableNames',{'Model','TrainingR2','TrainingPearsonR','TrainingRMSE','TrainingAICc','ExitFlag'});
writetable(T,fullfile(outputFolder,'CBV_CurrentModelAudit.csv'));
fprintf('CBV audit: %d models, training fit window [%g %g] s, %d shared samples.\n',n,R.cfg.fitWindowSec(1),R.cfg.fitWindowSec(2),nnz(R.trainMask));
assert(R.cfg.kernelLengthSec==15 && R.zeroDelay && strcmpi(R.cfg.fitMode,'sequential') && strcmpi(R.cfg.sequentialMethod,'residual'),'Unexpected CBV model configuration.');
assert(isequal(R.cfg.sequentialOrder,{'CaMKIIa','NE','ACh','Pupil'}),'Changed CBV sequential fitting order.');
assert(numel(R.models)==15,'Expected 15 fitted CBV models.');
assert(strcmp(R.models(5).name,'NE+CaMKIIa'),'Model 5 must be NE+CaMKIIa.');
assert(strcmp(R.models(12).name,'CaMKIIa+Pupil'),'Model 12 must be CaMKIIa+Pupil.');
if isempty(referenceMatFile)
    fprintf('No reference model supplied; saved current metrics only. Earlier numerical accuracy cannot be established from figures.\n');
    return
end
assert(isfile(referenceMatFile),'Reference result not found: %s',referenceMatFile);
S=load(referenceMatFile,'Results');assert(isfield(S,'Results'),'Reference must contain Results.');Old=S.Results;
fields={'time','CBV','NE','ACh','CaMKIIa','Pupil'};
inputError=nan(numel(fields),1);
for j=1:numel(fields)
    key=fields{j};a=R.training.(key);b=Old.training.(key);
    assert(numel(a)==numel(b),'Training input size changed for %s',key);
    inputError(j)=max(abs(a(:)-b(:)));
end
writetable(table(string(fields(:)),inputError,'VariableNames',{'TrainingInput','MaximumAbsoluteDifference'}),fullfile(outputFolder,'CBV_ReferenceInputComparison.csv'));
assert(all(inputError<1e-12),'Reference vs current training inputs differ. Read CBV_ReferenceInputComparison.csv.');
oldR2=arrayfun(@(m)m.trainMetrics.R2,Old.models)';
newR2=arrayfun(@(m)m.trainMetrics.R2,R.models)';
maxParameterDifference=nan(n,1);maxPredDifference=nan(n,1);
for i=1:n
    a=R.models(i).parameters;b=Old.models(i).parameters;
    if numel(a)==numel(b),maxParameterDifference(i)=max(abs(a(:)-b(:)));end
    a=R.models(i).trainPrediction;b=Old.models(i).trainPrediction;
    if numel(a)==numel(b),maxPredDifference(i)=max(abs(a(:)-b(:)));end
end
C=table(names,oldR2,newR2,newR2-oldR2,maxParameterDifference,maxPredDifference,'VariableNames',{'Model','ReferenceR2','CurrentR2','DeltaR2','MaxParameterDifference','MaxPredictionDifference'});
writetable(C,fullfile(outputFolder,'CBV_ReferenceModelComparison.csv'));
fprintf('CBV audit: max absolute training input difference = %.12g; max absolute delta training R2 = %.12g.\n',max(inputError),max(abs(newR2-oldR2)));
end
