function [tPlot,yPlot,actualFs]=SP_PreparePlotTrace(y,Fs,targetFs,startMin)
% Plot-only anti-aliased rational resampling of already corrected columns.
% startMin is the time of the first input sample in minutes.
% Reflective extension reduces artificial endpoint transients in the FIR.
assert(isscalar(Fs)&&isfinite(Fs)&&Fs>0,'Invalid native sampling rate');
assert(isscalar(targetFs)&&isfinite(targetFs)&&targetFs>0,'Invalid plot sampling rate');
assert(size(y,1)>1&&all(isfinite(y(:))),'Plot input must be finite and sample-by-channel');
if targetFs>=Fs
    yPlot=y; actualFs=Fs;
else
    [p,q]=rat(targetFs/Fs,1e-10);
    actualFs=Fs*p/q;
    n=size(y,1); nKeep=floor((n-1)*p/q)+1;
    pad=q*floor(min(n-1,max(q,ceil(2*Fs)))/q);
    if pad>0
        yExt=[y(pad+1:-1:2,:);y;y(end-1:-1:end-pad,:)];
        v=resample(yExt,p,q);
        offset=pad*p/q;
        yPlot=v(offset+(1:nKeep),:);
    else
        v=resample(y,p,q); yPlot=v(1:nKeep,:);
    end
end
tPlot=startMin+(0:size(yPlot,1)-1)'/actualFs/60;
end
