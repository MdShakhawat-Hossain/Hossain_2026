function R=CC_EventMeanCI(X)
% Exact pointwise Student-t CI formula from the original manuscript code.
% X = observations (individual events) x time samples. Filter BEFORE calling.
% NaN handling is pointwise; upstream Phase 2 currently rejects incomplete trials.
R=struct('mean',[],'sd',[],'sem',[],'lower',[],'upper',[],'Neff',[],'nEvents',0);
if isempty(X), return; end
assert(ismatrix(X) && isnumeric(X),'Expected numeric events-by-samples matrix');
% Do not transpose a column of multiple observations.
Neff=sum(~isnan(X),1);
mu=mean(X,1,'omitnan');
sd=std(X,0,1,'omitnan');
sem=sd./sqrt(max(Neff,1));
tcrit=tinv(0.975,max(Neff-1,1));
tcrit(Neff<2)=NaN;
R.mean=mu; R.sd=sd; R.sem=sem;
R.lower=mu-tcrit.*sem; R.upper=mu+tcrit.*sem;
R.Neff=Neff; R.nEvents=sum(any(~isnan(X),2));
end
