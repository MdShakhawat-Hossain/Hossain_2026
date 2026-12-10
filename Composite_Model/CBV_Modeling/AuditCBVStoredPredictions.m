function AuditCBVStoredPredictions(R,outFolder)
% Audit numerical agreement between stored predictions and reported metrics.
% This does not change model parameters, source arrays, or predictions.
if ~isfolder(outFolder),mkdir(outFolder);end
keys=CBVPlotUtils('keys');subset=[1 2 4 5 8 12];
names=string({R.models(subset).name});rows=cell(numel(keys)*numel(subset),13);ii=0;
for c=1:numel(keys)
    [D,idx]=CBVPlotUtils('data',R,keys{c});
    if idx==0,mask=logical(R.trainMask(:));else,mask=logical(R.transfers(idx).evaluationMask(:));end
    y=D.CBV(:);assert(numel(y)==numel(mask),'CBV/mask mismatch: %s',keys{c});
    for j=1:numel(subset)
        mi=subset(j);[yp,met]=CBVPlotUtils('model',R,mi,idx);yp=yp(:);assert(numel(yp)==numel(y),'Prediction length mismatch: %s / %s',keys{c},R.models(mi).name);
        yy=y(mask);pp=yp(mask);n=numel(yy);sse=sum((yy-pp).^2);sst=sum((yy-mean(yy)).^2);
        rr=NaN;if std(yy)>0&&std(pp)>0,rr=corr(yy,pp);end
        r2=1-sse/sst;rmse=sqrt(sse/n);
        ii=ii+1;rows(ii,:)={keys{c},R.models(mi).name,n,met.R2,r2,met.r,rr,met.RMSE,rmse,max(yy),max(pp),max(yy)-max(pp),sum((yy-pp).^2)};
        assert(abs(r2-met.R2)<1e-8*max(1,abs(r2)), 'Stored R2 inconsistent: %s, %s',keys{c},R.models(mi).name);
        assert(abs(rmse-met.RMSE)<1e-8*max(1,abs(rmse)), 'Stored RMSE inconsistent: %s, %s',keys{c},R.models(mi).name);
        if isfinite(rr)&&isfinite(met.r),assert(abs(rr-met.r)<1e-7,'Stored r inconsistent: %s, %s',keys{c},R.models(mi).name);end
    end
end
T=cell2table(rows(1:ii,:),'VariableNames',{'Condition','Model','N','SavedR2','RecalculatedR2','SavedR','RecalculatedR','SavedRMSE','RecalculatedRMSE','ObservedMaximum','PredictedMaximum','PeakDifference','SSE'});
writetable(T,fullfile(outFolder,'CBV_PredictionAndPeakAudit.csv'));
fprintf('CBV stored-prediction audit passed for %d model/condition pairs.\n',ii);
end
