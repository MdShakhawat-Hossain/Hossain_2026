function [expCorrected_percentage, expCorrected_ZScored, Params,ForceT] = Correct_Decay_Percentage_Change(FiberData, Forcesensor, Params, ChannelName, trimStart, trimEnd)
% Correct_Decay_Percentage_Change
%
% TRIM FIRST -> robust double-exponential baseline fit (F0) on TRIMMED data
% excluding MOVEMENT (force sensor) only during the fit -> compute %dF/F0.
%
% IMPORTANT:
%   - NO spike detection / removal
%   - NO modification of FiberData other than trimming
%   - Force sensor used ONLY to exclude movement samples from baseline fit
%
% FORCE THRESHOLD CACHING (per your request):
%   - Saved as:  [Params.savepath '_ForceThreshold.mat']
%     i.e. AnimalID_Date_ForceThreshold.mat (since Params.savepath is AnimalID_Date_...)
%   - Stored in ../Figures/Corrections/ (same convention as your figures)
%   - Reused automatically unless Params.forceMask.forceRerun = true
%   - Optional verification UI: Params.forceMask.verifyEachRun = true

Fs = Params.DataFs;

%% ------------------------------------------------------------
% 0) Force-mask config defaults
%% ------------------------------------------------------------
if ~isfield(Params,'forceMask'); Params.forceMask = struct(); end
if ~isfield(Params.forceMask,'padSec');        Params.forceMask.padSec = 2.0; end
if ~isfield(Params.forceMask,'forceRerun');    Params.forceMask.forceRerun = false; end
if ~isfield(Params.forceMask,'verifyEachRun'); Params.forceMask.verifyEachRun = false; end

% Make sure Params.savepath is a char for concatenation
saveStem = char(string(Params.savepath));
saveStem = strrep(saveStem,' ',''); % avoid spaces if any

% Threshold file name: AnimalID_Date_ForceThreshold.mat
thrDir  = '../Figures/Corrections/';
% thrFile = fullfile(thrDir, [saveStem '_ForceThreshold.mat']);
thrFile = fullfile(pwd, [saveStem '_ForceThreshold.mat']);

%% ------------------------------------------------------------
% 1) Full inputs, then TRIM FIRST
%% ------------------------------------------------------------
FiberDataFull   = double(FiberData);     % [N x 3] -> columns: 405, 465, 560
ForcesensorFull = Forcesensor;
Nfull = size(FiberDataFull,1);

sampleStart = max(0, floor(trimStart*Fs));
sampleEnd   = max(0, floor(trimEnd*Fs));
if sampleStart + sampleEnd >= Nfull-1
    error('trimStart+trimEnd removes too much data.');
end

idxKeepFull = (sampleStart+1):(Nfull-sampleEnd);

FiberDataT = FiberDataFull(idxKeepFull,:);
if ~isempty(ForcesensorFull)
    ForceT = double(ForcesensorFull(idxKeepFull,:));
else
    ForceT = [];
end

Nt = size(FiberDataT,1);
t  = (0:Nt-1)'/Fs;  % seconds (trimmed time axis)

%% ------------------------------------------------------------
% 2) Movement mask from force sensor (USER-DEFINED, cached per file stem)
%% ------------------------------------------------------------
moveMask = false(Nt,1);

Params.ArtifactMask = struct();
Params.ArtifactMask.usedForce = ~isempty(ForceT);

if ~isempty(ForceT)
    [moveMask, forceThreshold, forceInfo] = BuildForceMovementMask_User( ...
        ForceT(:,1), Fs, thrFile, ...
        Params.forceMask.padSec, Params.forceMask.forceRerun, Params.forceMask.verifyEachRun);

    Params.ArtifactMask.forceThresholdFile = thrFile;
    Params.ArtifactMask.forceThreshold = forceThreshold;
    Params.ArtifactMask.forceExcludedFrac = forceInfo.excludedFraction;
else
    Params.ArtifactMask.forceExcludedFrac = 0;
end

goodFitMask = ~moveMask;
if nnz(goodFitMask) < 2000
    error('Too many samples excluded by movement mask to fit exponential baseline.');
end

%% ------------------------------------------------------------
% 3) Robust double-exponential fit for F0 on TRIMMED data
%    using ONLY non-movement samples (no spike removal)
% ------------------------------------------------------------
FsFit = 2;                               % Hz for fitting (fast; indexing only)
kStep = max(1, round(Fs/FsFit));

idxFitAll = 1:kStep:Nt;
idxFit    = idxFitAll(goodFitMask(idxFitAll));
tFit      = t(idxFit);

LowPassFitData = nan(Nt,3);
Params.DecayFit = struct();

for ch = 1:3
    y = FiberDataT(:,ch);
    yFit = y(idxFit);

    nEarly = min(200, numel(yFit));
    nLate  = min(200, numel(yFit));
    y0     = median(yFit(1:nEarly),'omitnan');
    yEnd   = median(yFit(end-nLate+1:end),'omitnan');

    c0   = yEnd;
    a10  = y0 - yEnd;
    a20  = 0.25*a10;
    tau1_0 = 60;
    tau2_0 = 600;
    p0 = [c0, a10, tau1_0, a20, tau2_0];

    tauMin = 5;
    tauMax = 3600*3;

    res0 = abs(yFit - median(yFit,'omitnan'));
    res0 = res0(isfinite(res0));
    if isempty(res0), res0 = 1; end
    aLim = 10*max(res0) + eps;

    w = ones(size(yFit));
    for iter = 1:6
        obj = @(p) robust_obj_decay(p, tFit, yFit, w, tauMin, tauMax, aLim);
        opts = optimset('Display','off', 'MaxIter', 2000, 'MaxFunEvals', 20000);
        pHat = fminsearch(obj, p0, opts);

        r = yFit - decay_model(pHat, tFit);
        s = 1.4826*median(abs(r - median(r,'omitnan')),'omitnan') + eps;
        kHuber = 1.5*s;

        w = ones(size(r));
        big = abs(r) > kHuber;
        w(big) = kHuber ./ abs(r(big));

        p0 = pHat;
    end

    LowPassFitData(:,ch) = decay_model(pHat, t);

    Params.DecayFit(ch).c    = pHat(1);
    Params.DecayFit(ch).a1   = pHat(2);
    Params.DecayFit(ch).tau1 = pHat(3);
    Params.DecayFit(ch).a2   = pHat(4);
    Params.DecayFit(ch).tau2 = pHat(5);
    Params.DecayFit(ch).FsFit = FsFit;
    Params.DecayFit(ch).ExcludedFrac = mean(moveMask);
end

%% ------------------------------------------------------------
% 4) dF/F0, %dF/F0
%% ------------------------------------------------------------
dFF.F405 = (FiberDataT(:,1) - LowPassFitData(:,1)) ./ LowPassFitData(:,1);
dFF.F465 = (FiberDataT(:,2) - LowPassFitData(:,2)) ./ LowPassFitData(:,2);
dFF.F560 = (FiberDataT(:,3) - LowPassFitData(:,3)) ./ LowPassFitData(:,3);

expCorrected_percentage.F405 = 100*dFF.F405;
expCorrected_percentage.F465 = 100*dFF.F465;
expCorrected_percentage.F560 = 100*dFF.F560;

%% ------------------------------------------------------------
% 5) Plotting
%% ------------------------------------------------------------
figTime = (1:Nt)'/(Fs*60);
Forcesensor = ForceT;

% -------- 405 --------
PercentImage405 = figure;
ax(1) = subplot(5,1,1);
plot(figTime, Forcesensor);
ylabel('movement'); title('Force sensor movement');
legend('force sensor'); legend('boxoff');
set(gca,'Xticklabel',[])

ax(2) = subplot(5,1,2:3);
plot(figTime, FiberDataT(:,1)); hold on;
plot(figTime, LowPassFitData(:,1));
ylabel('fluoresence value'); title('Fluoresence decay correction (exp fit; no spike removal)');
legend('Raw Data','F0'); legend('boxoff');
set(gca,'Xticklabel',[])

ax(3) = subplot(5,1,4:5);
plot(figTime, expCorrected_percentage.F405);
xlabel('time (min)');
ylabel('\Delta F/F (%)'); title('Percentage fluoresence change');
linkaxes(ax,'x');
xlim([figTime(1) figTime(end)]);

PercentImage405.WindowState = 'minimized';
drawnow;
saveas(gcf, ['../Figures/Corrections/' saveStem 'expcorrected_percentage' ChannelName '405' '.png'], 'png');
close(PercentImage405)

% -------- 465 --------
PercentImage465 = figure;
ax2(1) = subplot(5,1,1);
plot(figTime, Forcesensor);
ylabel('movement'); title('Force sensor movement');
legend('force sensor'); legend('boxoff');
set(gca,'Xticklabel',[])

ax2(2) = subplot(5,1,2:3);
plot(figTime, FiberDataT(:,2)); hold on;
plot(figTime, LowPassFitData(:,2));
ylabel('fluoresence value'); title('Fluoresence decay correction (exp fit; no spike removal)');
legend('Raw Data','F0'); legend('boxoff');
set(gca,'Xticklabel',[])

ax2(3) = subplot(5,1,4:5);
plot(figTime, expCorrected_percentage.F465);
xlabel('time (min)');
ylabel('\Delta F/F (%)'); title('Percentage fluoresence change');
linkaxes(ax2,'x');
xlim([figTime(1) figTime(end)]);

PercentImage465.WindowState = 'minimized';
drawnow;
saveas(gcf, ['../Figures/Corrections/' saveStem 'expcorrected_percentage' ChannelName '465' '.png'], 'png');
close(PercentImage465)

% -------- 560 --------
PercentImage560 = figure;
ax3(1) = subplot(5,1,1);
plot(figTime, Forcesensor);
ylabel('movement'); title('Force sensor movement');
legend('force sensor'); legend('boxoff');
set(gca,'Xticklabel',[])

ax3(2) = subplot(5,1,2:3);
plot(figTime, FiberDataT(:,3)); hold on;
plot(figTime, LowPassFitData(:,3));
ylabel('fluoresence value'); title('Fluoresence decay correction (exp fit; no spike removal)');
legend('Raw Data','F0'); legend('boxoff');
set(gca,'Xticklabel',[])

ax3(3) = subplot(5,1,4:5);
plot(figTime, expCorrected_percentage.F560);
xlabel('time (min)');
ylabel('\Delta F/F (%)'); title('Percentage fluoresence change');
linkaxes(ax3,'x');
xlim([figTime(1) figTime(end)]);

PercentImage560.WindowState = 'minimized';
drawnow;
saveas(gcf, ['../Figures/Corrections/' saveStem 'expcorrected_percentage' ChannelName '560' '.png'], 'png');
close(PercentImage560)

%% Figure 4: middle 10 minutes only, linked subplots
midDurMin = 10;
midDurSamp = round(midDurMin*60*Fs);

N = numel(figTime);
midCenter = round(N/2);
idxMid = (midCenter - floor(midDurSamp/2)) : (midCenter + ceil(midDurSamp/2) - 1);
idxMid = idxMid(idxMid >= 1 & idxMid <= N);

Fig4 = figure;

ax4(1) = subplot(2,1,1);
h465 = plot(figTime(idxMid), expCorrected_percentage.F465(idxMid), 'LineWidth', 1);
h465.Color = [0.29 0.33 0.13];
ylabel('\Delta F/F (%) 465');
title('dF/F (465) – middle 10 min');
grid on
set(gca,'XTickLabel',[])

ax4(2) = subplot(2,1,2);
h560 = plot(figTime(idxMid), expCorrected_percentage.F560(idxMid), 'LineWidth', 1);
h560.Color = [0.64 0.00 0.00];
ylabel('\Delta F/F (%) 560');
xlabel('Time (min)');
title('dF/F (560) – middle 10 min');
grid on

linkaxes(ax4,'x');
xlim([figTime(idxMid(1)) figTime(idxMid(end))]);

Fig4.WindowState = 'minimized';
drawnow;

saveas(gcf, ...
    ['../Figures/Corrections/' saveStem ...
     'expcorrected_percentage' ChannelName '465_560_middle10min.png'], ...
    'png');

close(Fig4)

%% ------------------------------------------------------------
% 6) Z-score
%% ------------------------------------------------------------
expCorrected_ZScored = struct();
expCorrected_ZScored.F405 = (expCorrected_percentage.F405 - mean(expCorrected_percentage.F405,'omitnan')) ./ std(expCorrected_percentage.F405,0,'omitnan');
expCorrected_ZScored.F465 = (expCorrected_percentage.F465 - mean(expCorrected_percentage.F465,'omitnan')) ./ std(expCorrected_percentage.F465,0,'omitnan');
expCorrected_ZScored.F560 = (expCorrected_percentage.F560 - mean(expCorrected_percentage.F560,'omitnan')) ./ std(expCorrected_percentage.F560,0,'omitnan');

end

%% ===== local helpers =====
function yhat = decay_model(p, t)
c = p(1); a1 = p(2); tau1 = p(3); a2 = p(4); tau2 = p(5);
yhat = c + a1*exp(-t./max(tau1,eps)) + a2*exp(-t./max(tau2,eps));
end

function J = robust_obj_decay(p, t, y, w, tauMin, tauMax, aLim)
c = p(1); a1 = p(2); tau1 = p(3); a2 = p(4); tau2 = p(5);
if ~(isfinite(c) && isfinite(a1) && isfinite(a2) && isfinite(tau1) && isfinite(tau2))
    J = 1e30; return
end
pen = 0;
if tau1 < tauMin, pen = pen + (tauMin - tau1)^2 * 1e6; end
if tau2 < tauMin, pen = pen + (tauMin - tau2)^2 * 1e6; end
if tau1 > tauMax, pen = pen + (tau1 - tauMax)^2 * 1e6; end
if tau2 > tauMax, pen = pen + (tau2 - tauMax)^2 * 1e6; end
if abs(a1) > aLim, pen = pen + (abs(a1)-aLim)^2 * 1e3; end
if abs(a2) > aLim, pen = pen + (abs(a2)-aLim)^2 * 1e3; end
r = y - decay_model(p,t);
J = sum(w .* (r.^2)) + pen;
end

function [moveMask, forceThreshold, info] = BuildForceMovementMask_User(force, Fs, saveFile, padSec, forceRerun, verifyEachRun)
% BuildForceMovementMask_User
% - loads saved threshold from saveFile if exists and not forceRerun
% - if loaded and ~verifyEachRun: no prompt
% - otherwise, plot + user accept loop
% - ALWAYS saves accepted threshold to saveFile (ensures caching works)

if nargin < 6 || isempty(verifyEachRun), verifyEachRun = false; end

force = double(force(:));
N = numel(force);
padN = max(1, round(padSec*Fs));

% ensure folder exists
saveDir = fileparts(saveFile);
if ~isempty(saveDir) && ~exist(saveDir,'dir')
    mkdir(saveDir);
end

% load existing threshold
forceThreshold = [];
loaded = false;
if exist(saveFile,'file') && ~forceRerun
    S = load(saveFile);
    if isfield(S,'forceThreshold') && isfinite(S.forceThreshold)
        forceThreshold = S.forceThreshold;
        loaded = true;
    end
end

% if loaded and no verification requested -> return immediately
if loaded && ~verifyEachRun
    % === CHANGE: threshold on abs(force) ===
    moveMask = conv(double(abs(force) > forceThreshold), ones(padN,1), 'same') > 0;
    info.excludedFraction = mean(moveMask);
    info.loadedFromFile = true;
    info.saveFile = saveFile;
    info.padSec = padSec;
    info.padN = padN;
    return
end

% interactive accept loop
accepted = false;
while ~accepted
    plotFs = 20;
    step   = max(1, round(Fs/plotFs));
    tMin   = (0:step:N-1)'/Fs/60;

    h = figure('Color','w','Name','Force threshold selection');
    plot(tMin, force(1:step:end),'k'); hold on
    xlabel('Time (min)'); ylabel('Force (raw units)'); grid on

    if ~isempty(forceThreshold)
        yline(forceThreshold,'r','LineWidth',2);
        title({'Loaded threshold from file (red line)'; 'Accept (y) or redo (n)'});
    else
        fMed = median(force,'omitnan');
        fMAD = 1.4826*median(abs(force - fMed),'omitnan');
        guess = fMed + 4*fMAD;

        forceThreshold = input(sprintf('Enter FORCE threshold (raw units, suggested ~ %.3f): ', guess));
        if isempty(forceThreshold) || ~isfinite(forceThreshold)
            close(h); forceThreshold = []; continue
        end
        yline(forceThreshold,'r','LineWidth',2);
        title('Red line = movement threshold');
    end
    drawnow

    % === CHANGE: threshold on abs(force) ===
    moveMaskTmp = conv(double(abs(force) > forceThreshold), ones(padN,1), 'same') > 0;
    fprintf('Excluded fraction (after %.2f s padding): %.2f %%\n', padSec, 100*mean(moveMaskTmp));

    resp = input('Accept this threshold? (y/n): ','s');
    accepted = strcmpi(resp,'y');

    if ~accepted
        forceThreshold = [];
        close(h);
    end
end
close(h);

% final mask
% === CHANGE: threshold on abs(force) ===
moveMask = conv(double(abs(force) > forceThreshold), ones(padN,1), 'same') > 0;

% SAVE (guaranteed)
forceThreshold = double(forceThreshold); %#ok<NASGU>
savedOn = datestr(now); %#ok<NASGU>
save(saveFile,'forceThreshold','savedOn','padSec','Fs');

info.excludedFraction = mean(moveMask);
info.loadedFromFile = loaded;
info.saveFile = saveFile;
info.padSec = padSec;
info.padN = padN;

end
