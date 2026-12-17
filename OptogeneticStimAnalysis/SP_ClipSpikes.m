function [cleaned,mask,winN]=SP_ClipSpikes(data,Fs,~)
% Agreed figure-local artifact clipping; window is in samples, not seconds.
% Same 2-second nominal neighborhood and threshold for both channels.
assert(isscalar(Fs)&&isfinite(Fs)&&Fs>0,'Invalid signal rate');
assert(all(isfinite(data(:))),'Nonfinite data in spike clipping');
winSec=2;
thresholdFactor=4;
winN=max(11,2*floor((winSec*Fs)/2)+1);
[cleaned,mask]=filloutliers(data,"clip","movmedian",winN, ...
    "ThresholdFactor",thresholdFactor);
fprintf('Spike clipping: %d of %d samples (%.4f%%)\n', ...
    nnz(mask),numel(data),100*nnz(mask)/numel(data));
end
