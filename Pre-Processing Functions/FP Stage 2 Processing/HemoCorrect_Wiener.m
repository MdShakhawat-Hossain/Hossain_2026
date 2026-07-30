function out = HemoCorrect_Wiener(gfp, cbv, Fs, restMask, varargin)
% HemoCorrect_Wiener
% Frequency-domain (Wiener) hemodynamic correction:
%   1) Estimate transfer function H(f) from CBV->GFP on REST (Welch CPSD/APSD)
%   2) Build real-valued FIR h(t) (non-causal, zero-phase) from H(f)
%   3) Predict contamination by convolving full CBV with h; subtract
%   4) Optionally run two-path (slow/venous + fast/arterial) and sum
%   5) Enforce corrected mean == 0 on REST or ALL
%
% Name-Value:
%   'TwoPath'   (default true)   - split CBV: low-pass (slow) + complementary (fast)
%   'FcSplit'   (default 0.2)    - Hz split between slow/fast
%   'SlowIRSec' (default 60)     - FIR length (sec) for slow path
%   'FastIRSec' (default 6)      - FIR length (sec) for fast path
%   'BandSlow'  (default [0 0.25])   - freq band (Hz) to learn H_slow(f)
%   'BandFast'  (default [0.2 1.5])  - freq band (Hz) to learn H_fast(f)
%   'ZeroMeanOn'(default 'rest') - 'rest' or 'all'
%   'MakePlots' (default true)

p = inputParser;
p.addParameter('TwoPath',   true, @(x)islogical(x)||ismember(x,[0 1]));
p.addParameter('FcSplit',   0.2,  @isscalar);
p.addParameter('SlowIRSec', 60,   @isscalar);
p.addParameter('FastIRSec', 6,    @isscalar);
p.addParameter('BandSlow',  [0 0.25], @(v)isvector(v)&&numel(v)==2);
p.addParameter('BandFast',  [0.2 1.5], @(v)isvector(v)&&numel(v)==2);
p.addParameter('ZeroMeanOn','rest', @(s)any(strcmpi(s,{'rest','all'})));
p.addParameter('MakePlots', true, @(x)islogical(x)||ismember(x,[0 1]));
p.parse(varargin{:});
TwoPath   = p.Results.TwoPath;
FcSplit   = p.Results.FcSplit;
SlowIRSec = p.Results.SlowIRSec;
FastIRSec = p.Results.FastIRSec;
BandSlow  = p.Results.BandSlow;
BandFast  = p.Results.BandFast;
zeroOn    = lower(p.Results.ZeroMeanOn);
makePlots = p.Results.MakePlots;

gfp = gfp(:); cbv = cbv(:); restMask = logical(restMask(:));
L = min([numel(gfp), numel(cbv), numel(restMask)]);
gfp = gfp(1:L); cbv = cbv(1:L); restMask = restMask(1:L);
tmin = (0:L-1)/Fs/60;

% ----- split CBV into slow/fast if requested -----
if TwoPath
    [cbv_slow, b_lp] = LowpassStable(cbv, FcSplit, Fs);
    cbv_fast         = cbv - filtfilt(b_lp, 1, cbv); % complementary high-pass
else
    cbv_slow = cbv;  % single path uses full band
    cbv_fast = [];
end

% ----- learn transfer(s) on REST via Welch CPSD/APSD -----
% Choose Nfft large enough for good IR resolution
Nfft_base = 2^nextpow2(max(L, round(Fs*max(SlowIRSec, FastIRSec))*4));
eps_reg = 1e-10;

if TwoPath
    % slow path
    [hs, Hfs, fs_s] = EstimateTransfer_Welch(cbv_slow(restMask), gfp(restMask), Fs, ...
                                'Band', BandSlow, 'Nfft', Nfft_base, ...
                                'IRSec', SlowIRSec, 'EpsReg', eps_reg);
    % fast path
    [hf, Hff, fs_f] = EstimateTransfer_Welch(cbv_fast(restMask), gfp(restMask), Fs, ...
                                'Band', BandFast, 'Nfft', Nfft_base, ...
                                'IRSec', FastIRSec, 'EpsReg', eps_reg);
else
    % single full-band path (use BandSlow range by default)
    [hs, Hfs, fs_s] = EstimateTransfer_Welch(cbv(restMask), gfp(restMask), Fs, ...
                                'Band', BandSlow, 'Nfft', Nfft_base, ...
                                'IRSec', SlowIRSec, 'EpsReg', eps_reg);
    hf = []; Hff = []; fs_f = [];
end

% ----- predict contamination by convolution on FULL trace -----
pred_slow = conv(cbv_slow, hs, 'same');
if TwoPath
    pred_fast = conv(cbv_fast, hf, 'same');
else
    pred_fast = zeros(L,1);
end
pred_hemo = pred_slow + pred_fast;

% ----- enforce mean(corrected)=0 on chosen set -----
switch zeroOn
    case 'rest', idx = restMask;
    case 'all',  idx = true(L,1);
end
bias = mean(gfp(idx),'omitnan') - mean(pred_hemo(idx),'omitnan');
pred_hemo = pred_hemo + bias;

% ----- subtract -----
gfp_corr = gfp - pred_hemo;

% ----- z-score corrected on REST for convenience -----
if any(restMask)
    mu_r = mean(gfp_corr(restMask),'omitnan');
    sd_r = std(gfp_corr(restMask),0,'omitnan'); if sd_r==0||isnan(sd_r), sd_r=1; end
else
    mu_r = mean(gfp_corr,'omitnan'); sd_r = std(gfp_corr,0,'omitnan'); if sd_r==0||isnan(sd_r), sd_r=1; end
end
gfp_corr_z = (gfp_corr - mu_r) ./ sd_r;

% ----- plots -----
if makePlots
    figure('Color','w','Position',[80 60 1300 980]);
    tiledlayout(5,1,'TileSpacing','compact','Padding','compact');

    nexttile
    plot(tmin, gfp, 'g'); hold on; plot(tmin, cbv, 'r');
    ylabel('z'); title('Raw GFP & CBV'); legend({'GFP','CBV'}); box off

    nexttile
    plot(tmin, pred_slow, 'b'); ylabel('z');
    title(sprintf('Predicted venous (slow) component (Fc_{split}=%.3g Hz)', FcSplit)); box off

    nexttile
    if TwoPath, plot(tmin, pred_fast, 'm'); title('Predicted arterial (fast) component'); else, plot(tmin, zeros(size(tmin))); title('Fast path disabled'); end
    ylabel('z'); box off

    nexttile
    plot(tmin, pred_hemo, 'k'); ylabel('z'); title('Total predicted hemodynamic contamination'); box off

    nexttile
    plot(tmin, gfp - mean(gfp(restMask),'omitnan'), 'g'); hold on
    plot(tmin, gfp_corr, 'Color',[0 0.6 0]);
    plot(tmin, double(restMask) * max(gfp_corr)*0.9, 'k');
    xlabel('time (min)'); ylabel('z');
    title(sprintf('Raw GFP (demeaned REST) vs Corrected  |  Zero-mean on: %s', upper(zeroOn)));
    legend({'GFP raw (demeaned REST)','Corrected','Rest mask scaled'}); box off

    % (Optional) show transfer magnitudes
    figure('Color','w','Position',[80 60 900 400]); hold on
    if ~isempty(Hfs), plot(fs_s, abs(Hfs), 'b'); end
    if ~isempty(Hff), plot(fs_f, abs(Hff), 'm'); end
    xlim([0 min(2, Fs/2*0.95)]); grid on; box off
    xlabel('Frequency (Hz)'); ylabel('|H(f)|');
    title('Estimated transfer magnitude(s)');
    legend({'Slow','Fast'});
end

% ----- package -----
out = struct();
out.method     = 'wiener_spectral_two_path';
out.gfp_corr   = gfp_corr;
out.gfp_corr_z = gfp_corr_z;
out.pred_hemo  = pred_hemo;
out.pred_slow  = pred_slow;
out.pred_fast  = pred_fast;
out.bias       = bias;
out.restMask   = logical(restMask);
out.transfer   = struct('Hslow_f', Hfs, 'fslow', fs_s, 'Hfast_f', Hff, 'ffast', fs_f, ...
                        'hs', hs, 'hf', hf, 'FcSplit', FcSplit, ...
                        'BandSlow', BandSlow, 'BandFast', BandFast);
out.params     = struct('Fs', Fs, 'TwoPath', TwoPath, 'SlowIRSec', SlowIRSec, 'FastIRSec', FastIRSec, ...
                        'ZeroMeanOn', zeroOn);
end
