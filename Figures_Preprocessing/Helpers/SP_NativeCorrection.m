function N=SP_NativeCorrection(cfg,Fd,hemi,model)
% Native-rate pipeline; never writes source data. Both channels use same filters.
Fs=double(Fd.params.DataFs); raw=double(Fd.RawData.(['Raw_' hemi])); raw=raw(:,2:3);
n=size(raw,1); assert(Fs>100 && all(isfinite(raw(:))),'Invalid native input');
front=round(cfg.frontTransientSec*Fs); assert(2*front<n,'Invalid front replacement');
prepared=raw; prepared(1:front,:)=raw(front+1:2*front,:);
[prepared,mask,winN]=SP_ClipSpikes(prepared,Fs,Fs);
head=floor(cfg.trimStartSec*Fs); tail=floor(cfg.trimEndSec*Fs);
idx=(head+1):(n-tail); assert(numel(idx)>2,'Invalid retained interval');
N.Fs=Fs; N.rawN=n; N.idx=idx; N.prepared=prepared(idx,:); N.spikeCount=sum(mask,1)'; N.retainedSpikeCount=sum(mask(idx,:),1)'; N.winN=winN;
[z,p,k]=butter(3,5/(Fs/2),'low'); [sos,g]=zp2sos(z,p,k); N.F=filtfilt(sos,g,N.prepared);
[z,p,k]=butter(3,.001/(Fs/2),'low'); [sos,g]=zp2sos(z,p,k); N.F0=filtfilt(sos,g,N.F);
assert(all(isfinite(N.F0(:)))&&all(N.F0(:)~=0),'Invalid baseline');
N.DeltaF=N.F-N.F0; N.pct=100*N.DeltaF./N.F0;
tag='ACh'; if strcmp(hemi,'RH'), tag='NE'; end
S=Fd.(tag); saved=[S.expC_p.F465(:) S.expC_p.F560(:) S.dFF0_p.F465(:)];
assert(size(saved,1)==n,'Saved native arrays do not match raw length'); N.saved=double(saved(idx,:));
N.corrected=[]; N.correction=[];
if ~isempty(model)
 hp=model.HemoParams; fac=model.Percent.(hemi); w=max(3,round(hp.slowWinSec*Fs)); if mod(w,2)==0, w=w+1; end
 x=N.pct(:,2); switch lower(string(hp.slowMethod))
 case "movmedian", slow=movmedian(x,w,'omitnan');
 case "movmean", slow=movmean(x,w,'omitnan');
 otherwise, error('Unknown saved slow method'); end
 fast=x-slow; N.correction=fac.Slow.Inter+fac.Slow.Slope.*slow;
 if ~isfield(hp,'useFast') || hp.useFast, N.correction=N.correction+fac.Fast.Inter+fac.Fast.Slope.*fast; end
 N.corrected=N.pct(:,1)-N.correction;
end
fprintf('Native Fs %.3f Hz; raw %d/channel; retained %d/channel; clipped GFP %d, CBV %d\n',Fs,n,numel(idx),N.spikeCount(1),N.spikeCount(2));
end
