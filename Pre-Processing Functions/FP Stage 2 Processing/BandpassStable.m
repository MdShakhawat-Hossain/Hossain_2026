function [y_bp, b] = BandpassStable(y, band, Fs)
% BandpassStable
% Numerically stable zero-phase FIR bandpass via fir1 + hamming + filtfilt.
y = y(:);
lo = max(band(1), 0.005);         % avoid DC
hi = min(band(2), 0.95*(Fs/2));   % avoid Nyquist
if hi <= lo
    hi = max(lo*2, 0.05); 
    lo = hi/2;
end
Wn = [lo hi] / (Fs/2);
trans = max(0.01, 0.25*(Wn(2)-Wn(1)));  % normalized transition width
ord = min(max(ceil(3/trans), 101), max(1001, floor(numel(y)/3)*2-1));
if mod(ord,2)==0, ord = ord+1; end
b = fir1(ord, Wn, 'bandpass', hamming(ord+1));
y_bp = filtfilt(b, 1, y);
end
