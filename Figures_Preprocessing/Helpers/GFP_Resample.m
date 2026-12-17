function [Y,actualFs]=GFP_Resample(X,Fs,target)
% Bounded rational approximation avoids enormous polyphase filters.
[p,q]=rat(target/Fs,1e-7); actualFs=Fs*p/q;
% Reflection reduces endpoint transients; trim using the same sample clock.
n=size(X,1); pad=min(n-1,ceil(3*Fs));
% Align pad to denominator for an exact integer output offset if possible.
pad=floor(pad/q)*q;
if pad>0
    U=resample([X(pad+1:-1:2,:);X;X(end-1:-1:end-pad,:)],p,q);
    start=pad*p/q+1; Y=U(start:start+ceil(n*p/q)-1,:);
else
    Y=resample(X,p,q);
end
end
