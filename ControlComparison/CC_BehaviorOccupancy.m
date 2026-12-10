function [wp,mp,wk,mk,detail]=CC_BehaviorOccupancy(R,B,A)
% Same processed sample origin as legacy event/transition code. Permit only
% a short endpoint discrepancy; do not shift, resample, extrapolate or pad.
Fs=R.Fs; n=min(numel(R.states),floor(R.duration/B)); b=round(B*Fs);
expected=round(R.duration*Fs); tol=2;
if isfield(A,'endpointToleranceSamples'),tol=A.endpointToleranceSamples;end
[wp,wk,nw]=one(R.whisk,n,b,expected,tol);
[mp,mk,nm]=one(R.force,n,b,expected,tol);
detail=[expected,numel(R.whisk),numel(R.force),nw,nm,sum(isfinite(wp)&isfinite(mp))];
end
function [p,ok,nfull]=one(x,n,b,expected,tol)
p=nan(n,1); x=x(:); nfull=0;
ok=~isempty(x)&&abs(numel(x)-expected)<=tol;
if ~ok,return;end
nfull=min(n,floor(numel(x)/b));
if nfull==0,return;end
y=reshape(x(1:nfull*b),b,nfull);
good=all(isfinite(y)&y>=0&y<=1,1);
v=mean(y>.5,1)';v(~good)=NaN;p(1:nfull)=v;
end
