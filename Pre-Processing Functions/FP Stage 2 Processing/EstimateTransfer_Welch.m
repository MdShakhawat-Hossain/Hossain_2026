function [h, Hf_pos, f_pos] = EstimateTransfer_Welch(x, y, Fs, varargin)
% EstimateTransfer_Welch
% Learn transfer H(f) (x->y) via Welch spectra on provided samples (use REST).
% Returns:
%   h      : real impulse response (non-causal, zero-phase), length ~ IRSec*Fs (odd)
%   Hf_pos : one-sided frequency response (0..Fs/2)
%   f_pos  : corresponding frequency vector
%
% Name-Value:
%   'Band'   (default [0 Fs/2*0.95]) - limit H(f) learning to this band (Hz)
%   'Nfft'   (default nextpow2)      - FFT size for spectral estimation
%   'IRSec'  (default 30)            - target impulse response seconds
%   'EpsReg' (default 1e-10)         - small floor for S_xx to avoid blowups

p = inputParser;
p.addParameter('Band',   [0 Fs/2*0.95]);
p.addParameter('Nfft',   []);
p.addParameter('IRSec',  30);
p.addParameter('EpsReg', 1e-10);
p.parse(varargin{:});
Band   = p.Results.Band;
Nfft   = p.Results.Nfft;
IRSec  = p.Results.IRSec;
epsreg = p.Results.EpsReg;

x = x(:); y = y(:);
N = numel(x);
if isempty(Nfft), Nfft = 2^nextpow2(max(N, round(IRSec*Fs)*4)); end

% Welch parameters (sensible defaults for hemo scale)
win_sec = min(20, max(5, IRSec/3));
win = hann(round(win_sec*Fs));
nover = round(0.5*numel(win));

% One-sided autospectrum & cross-spectrum
[pxx, f_pos] = pwelch(x, win, nover, Nfft, Fs, 'onesided');
[pyx, ~]     = cpsd(y, x, win, nover, Nfft, Fs, 'onesided');

% Transfer estimate
pxx = max(pxx, epsreg);
Hf_pos = pyx ./ pxx;  % one-sided estimate

% Band-limit H(f)
Hmask = (f_pos >= Band(1)) & (f_pos <= Band(2));
Hf_pos = Hf_pos .* Hmask;

% Build two-sided spectrum for real IR
Hf_two = [Hf_pos; conj(Hf_pos(end-1:-1:2))];  % DC..Nyq..(mirror)
h_full = real(ifft(Hf_two, 'symmetric'));

% Centered, windowed non-causal IR of desired length
Lh = max(3, 2*round(IRSec*Fs/2)+1); % odd length around center
if Lh > numel(h_full), Lh = numel(h_full); end
mid = floor(numel(h_full)/2)+1;
half = floor(Lh/2);
h = h_full(mid-half:mid+half);

% Smooth truncation (Hann)
h = h .* hann(numel(h));

% Normalize for stability (not strictly necessary)
% (Do nothing here to preserve scale learned from spectra)
end
