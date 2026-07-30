%% ---------- TRIM FIRST 15 s ----------

% GFPData_C = expCorrected_GFP_percentage(:);
% CBVData_C = expCorrected_CBV_percentage(:);
% 
% ForceData = FiberData.pressureSensor(TrimSample:end);

GFPData_C = FiberData.ACh.expC_p.F465(:);
CBVData_C = FiberData.ACh.expC_p.F560(:);
Fs = FiberData.params.DataFs;
FigTime =  (0:length(GFPData_C)-1)./(Fs*60);

ForceData = FiberData.pressureSensor;%(TrimSample:end);

% make sure all are column vectors
CBVData_C = CBVData_C(:);
GFPData_C = GFPData_C(:);
ForceData = ForceData(:);

% force exact same length
N = min([numel(CBVData_C), numel(GFPData_C), numel(ForceData)]);
CBVData_C = CBVData_C(1:N);
GFPData_C = GFPData_C(1:N);
ForceData = ForceData(1:N);

FigTime =  (0:length(GFPData_C)-1)./(Fs*60);

%% ---------- FORCE / MOVEMENT MASK ----------
forceThreshold = FiberData.params.ArtifactMask.forceThreshold;

% movement detection
moveMask = ForceData > forceThreshold;

% pad around movement
padSec = 2;
padN = round(padSec * Fs);
moveMask = conv(double(moveMask), ones(padN,1), 'same') > 0;

% add 15 s post-movement exclusion
postMoveSec = 15;
postMoveN = round(postMoveSec * Fs);
moveMask_post = conv(double(moveMask), [1; zeros(postMoveN,1)], 'same') > 0;

%% ----- low-pass < 1 Hz -----
[bLP,aLP] = butter(2, 1/(Fs/2), 'low');

CBV_lp = filtfilt(bLP, aLP, CBVData_C);
GFP_lp = filtfilt(bLP, aLP, GFPData_C);

%% ----- linear attenuation fit (EXCLUDE MOVEMENT) -----
m = isfinite(CBV_lp) & isfinite(GFP_lp) & ~moveMask_post;

x = CBV_lp(m);
y = GFP_lp(m);

p = polyfit(x, y, 1);

%% ----- correction (apply to ALL data) -----
GFP_corrected = GFP_lp - polyval(p, CBV_lp);

%% ----- plot GFP vs corrected -----
figure;
plot(FigTime,GFP_lp,'b'); hold on
plot(FigTime,GFP_corrected,'g')
legend('GFP','GFP corrected');legend('boxoff')
title('GFP and corrected GFP')
xlabel('Samples')
ylabel('GFP')

%% ----- BEFORE histogram -----
figure;
subplot(121)
histogram2(x, y, 60, 'DisplayStyle','tile','ShowEmptyBins','on')
axis square
xlabel('CBV')
ylabel('GFP')
title('Before correction')
hold on
grid off
xLine = linspace(prctile(x,1), prctile(x,99), 200);
yLine = polyval(p, xLine);
plot(xLine, yLine, 'w', 'LineWidth', 2)

% ----- AFTER histogram -----
subplot(122)
m2 = isfinite(CBV_lp) & isfinite(GFP_corrected);

histogram2(CBV_lp(m2), GFP_corrected(m2), 60, ...
    'DisplayStyle','tile','ShowEmptyBins','on')
axis square
xlabel('CBV')
ylabel('Corrected GFP')
title('After correction')
grid off