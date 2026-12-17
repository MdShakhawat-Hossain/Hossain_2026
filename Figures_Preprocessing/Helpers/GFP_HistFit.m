function [beta,N,centers,xx,yy,intercept]=GFP_HistFit(x,y,bins)
% Histogram mode adaptation, not the unavailable original eLife fitting code.
x=rescale(x,0,1); y=rescale(y,0,1);
edges=linspace(0,1,bins+1); centers=(edges(1:end-1)+edges(2:end))/2;
N=histcounts2(x,y,edges,edges); [peak,j]=max(N,[],2); keep=peak>0;
assert(nnz(keep)>=3,'Insufficient occupied histogram columns');
xx=centers(keep); yy=centers(j(keep)); p=polyfit(xx(:),yy(:),1);
beta=p(1); intercept=p(2);
end
