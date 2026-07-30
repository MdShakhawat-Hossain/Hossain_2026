clc;
figure;

%% ================= USER FLAG =================
plotStim = false;   % <<< SET false if you do NOT want to plot stimulation
%% ============================================

analogFs = RawData.notes.analogSamplingRate;
tdtFs    = RawData.notes.TDT.DataFs;

% --- Time vectors ---
tA   = (0:numel(RawData.data.stimulations)-1)./analogFs;   % analog time
tTDT = (0:numel(RawData.data.NE.dFF0_p.F465)-1)./tdtFs;    % TDT time

% --- Plot only this 2-minute window ---
tStart = 393;
tEnd   = 397;

idxA   = (tA   >= tStart) & (tA   <= tEnd);
idxTDT = (tTDT >= tStart) & (tTDT <= tEnd);

tA_w   = tA(idxA);
stim_w = RawData.data.stimulations(idxA);

tT_w   = tTDT(idxTDT);
raw_w  = RawData.data.NE.dFF0_p.F465(idxTDT);
z_w    = RawData.data.NE.dFF0_z.F465(idxTDT);

%% =========================
% Subplot 1: Raw + (optional) Stim + Z
%% =========================
ax1 = subplot(2,1,1);

yyaxis left
pRaw = plot(tT_w, raw_w, 'g-', 'LineWidth', 1); hold on

if plotStim
    stimRange = max(stim_w) - min(stim_w);
    rawRange  = max(raw_w)  - min(raw_w);
    if stimRange == 0 || ~isfinite(stimRange) || ~isfinite(rawRange) || rawRange == 0
        stimScaled = stim_w;
    else
        stimNorm   = (stim_w - min(stim_w)) ./ stimRange;
        stimScaled = min(raw_w) + stimNorm .* (0.20 * rawRange);
    end
    pStim1 = plot(tA_w, stimScaled, 'k-', 'LineWidth', 1);
end

ylabel('Raw (left)')
ax1.YAxis(1).Color = [0 0.5 0];

yyaxis right
pZ = plot(tT_w, z_w, 'b-', 'LineWidth', 1);
ylabel('Z-score (right)')
ax1.YAxis(2).Color = 'b';

title('F465 Comparison')

if plotStim
    legend([pRaw pStim1 pZ], {'Raw','Stimulation','Z-scored'}, ...
        'Location','northwest'); legend boxoff
else
    legend([pRaw pZ], {'Raw','Z-scored'}, ...
        'Location','northwest'); legend boxoff
end
xlim([tT_w(1) tT_w(end)])
axis square

%% =========================
% Subplot 2: Force vs Pressure (z-scored)
%% =========================
ax2 = subplot(2,1,2);

forceA = RawData.data.forceSensor(:);     
pressT = RawData.data.pressureSensor(:);  

% Resample pressure -> analogFs
pressA = resample(pressT, analogFs, tdtFs);

% Match lengths
L = min(numel(forceA), numel(pressA));
forceA = forceA(1:L);
pressA = pressA(1:L);
tA2    = tA(1:L);

% Window
idxA2   = (tA2 >= tStart) & (tA2 <= tEnd);
tA2_w   = tA2(idxA2);
force_w = forceA(idxA2);
press_w = pressA(idxA2);

% z-score
forceZ = (force_w - mean(force_w,'omitnan')) ./ std(force_w,[],'omitnan');
pressZ = (press_w - mean(press_w,'omitnan')) ./ std(press_w,[],'omitnan');

yyaxis left
hold on

if plotStim
    stim_w2 = RawData.data.stimulations(idxA2);
    stimRange2 = max(stim_w2) - min(stim_w2);
    zRange = max([forceZ; pressZ],[],'omitnan') - ...
             min([forceZ; pressZ],[],'omitnan');

    if stimRange2 == 0 || ~isfinite(stimRange2) || ~isfinite(zRange) || zRange == 0
        stimScaled2 = stim_w2;
    else
        stimNorm2   = (stim_w2 - min(stim_w2)) ./ stimRange2;
        stimScaled2 = min([forceZ; pressZ],[],'omitnan') + ...
                      stimNorm2 .* (0.25 * zRange);
    end

    pStim2 = plot(tA2_w, stimScaled2, 'k', 'LineWidth', 1);
end

pForce = plot(tA2_w, forceZ, 'g-', 'LineWidth', 1);
pPress = plot(tA2_w, pressZ, 'r-', 'LineWidth', 1);

xlim([tA2_w(1) tA2_w(end)]);
title('LabView vs TDT force sensor')

if plotStim
    legend([pStim2 pForce pPress], {'Stimulation','LabView','TDT'}, ...
        'Location','southwest'); legend boxoff
else
    legend([pForce pPress], {'LabView','TDT'}, ...
        'Location','southwest'); legend boxoff
end

axis square

%% =========================
% Link + Save
%% =========================
linkaxes([ax1 ax2], 'x');

outName = sprintf('Fig121_122_NE_F465_%ds_%ds.png', tStart, tEnd);
exportgraphics(gcf, outName, 'Resolution', 300);
