clc; close all;


GFPData_C = FiberData.ACh.expC_p.F465(:);
CBVData_C = FiberData.ACh.expC_p.F560(:);
Fs = FiberData.params.DataFs;
FigTime =  (0:length(GFPData_C)-1)./(Fs*60);

ForceData = FiberData.pressureSensor;%(TrimSample:end);

% ---------- FORCE MASK ----------
forceThreshold = FiberData.params.ArtifactMask.forceThreshold;

padSec = FiberData.params.forceMask.padSec;
padN = round(padSec * Fs);

moveMask = conv(double(ForceData > forceThreshold), ones(padN,1), 'same') > 0;

% weights (quiet = 1, movement = downweighted)
w = ones(size(GFPData_C));
w(moveMask) = 0.25;

% ---------- SLOW / FAST ----------
slowWinSec = 5;
win = round(slowWinSec * Fs);
if mod(win,2)==0, win = win+1; end

CBV_slow = movmedian(CBVData_C, win, 'omitnan');
GFP_slow = movmedian(GFPData_C, win, 'omitnan');

CBV_fast = CBVData_C - CBV_slow;
GFP_fast = GFPData_C - GFP_slow;

% ---------- FIT MASK (OUTLIER TRIM ONLY) ----------
m = isfinite(CBV_slow) & isfinite(GFP_slow) & isfinite(w);

x = CBV_slow(m);
y = GFP_slow(m);
w_fit = w(m);

lo = prctile(x,0.5);
hi = prctile(x,99.5);

keep = x >= lo & x <= hi;

x = x(keep);
y = y(keep);
w_fit = w_fit(keep);

% ---------- PENALIZED SLOW FIT ----------
X = [x ones(size(x))];

% initial weighted fit
beta = (X' * (w_fit .* X)) \ (X' * (w_fit .* y));

kAsym = 4;
nIter = 12;

for i = 1:nIter
    yhat = X * beta;
    r = y - yhat;

    wAsym = ones(size(r));
    wAsym(r < 0) = kAsym;   % emphasize negative residuals

    wTot = w_fit .* wAsym;

    beta = (X' * (wTot .* X)) \ (X' * (wTot .* y));
end

p_slow = [beta(1) beta(2)];

GFP_slow_fit = polyval(p_slow, CBV_slow);

% ---------- FAST FIT ----------
m2 = isfinite(CBV_fast) & isfinite(GFP_fast);

p_fast = polyfit(CBV_fast(m2), GFP_fast(m2), 1);
GFP_fast_fit = polyval(p_fast, CBV_fast);

% ---------- FINAL CORRECTION ----------
GFP_corrected = GFPData_C - GFP_slow_fit - GFP_fast_fit;

% plot correction
figure;
subplot(5,1,2:3)
plot(FigTime,GFPData_C,'b'); hold on
plot(FigTime,GFP_corrected,'g')
legend('Raw GFP','Corrected GFP');legend("boxoff")
xlim([FigTime(1) FigTime(end)])
title('Hemodynamic Correction')
xlabel('Samples')
ylabel('\Delta F/F0(%)')


% histogram before
figure;

subplot(121)
m = isfinite(CBVData_C) & isfinite(GFPData_C);

x = CBVData_C(m);
y = GFPData_C(m);

histogram2(x, y, 60, 'DisplayStyle','tile','ShowEmptyBins','on')
axis square
xlabel('CBV')
ylabel('GFP')
title('Before correction')
hold on
xlim([-2.5 2.5]); ylim([-3 3]);

xLine = linspace(prctile(x,1), prctile(x,99), 200);
plot(xLine, polyval(p_slow,xLine), 'w', 'LineWidth', 2)
grid off

% histogram after
subplot(122)
m = isfinite(CBVData_C) & isfinite(GFP_corrected);

histogram2(CBVData_C(m), GFP_corrected(m), 60, 'DisplayStyle','tile','ShowEmptyBins','on')
xlim([-2.5 2.5]);ylim([-3 3]);
axis square
xlabel('CBV')
ylabel('Corrected GFP')
title('After correction')
grid off
