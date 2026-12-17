function [Z,D]=GFP_ApplyModels(R,b,cfg)
% Apply the selected correction models to native FiberData-derived signals.
% Output columns:
%   1 = GFP before correction
%   2 = Saved slow-fast CBV correction from the original pipeline
%   3 = Histogram-based CBV correction (Echagarruga adaptation)
%   4 = 405-only regression correction
%   5 = Joint slow-fast CBV + 405 correction

y=R.Y(:,1); i=R.Y(:,3); Fs=R.Fs;
L=GFP_LP(R.Y(:,1:3),Fs,1);
V=GFP_Resample(L,Fs,cfg.fitFs); V=V(31:end-30,:);
bi=[ones(size(V,1),1) V(:,3)]\V(:,1);

xn=rescale(L(:,2),0,1);
beta=b.(sprintf('Hist%d',cfg.histogramBins));
D.drew = range(L(:,1))*beta*xn;
D.iso = bi(1) + bi(2)*i;
D.isoCoef = bi;
D.jointSF = [b.Slow*(R.slow-mean(R.slow)), b.Fast*(R.fast-mean(R.fast)), b.SF405*(i-mean(i))];
D.original = y - R.Y(:,4);
D.beta = b;
D.histSlope = beta;

Z = [y, R.Y(:,4), L(:,1) - D.drew, y - D.iso, y - sum(D.jointSF,2)];
assert(all(isfinite(Z(:))) && abs(mean(Z(:,5))-mean(y))<1e-8,'Invalid corrected signals generated.');
end
