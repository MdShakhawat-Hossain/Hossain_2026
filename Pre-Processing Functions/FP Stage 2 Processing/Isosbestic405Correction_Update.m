function [dF, info] = Isosbestic405Correction_Update(ExpCorrected, Params, ChannelName)
% Isosbestic405Correction_Update
% 405 (isosbestic) regression-based artifact correction
% Works on %dF/F0 or z-scored data

Fs = Params.DataFs;

%% -------------------------------
% Parameters
%% -------------------------------
prcLo = 0.5;        % percentile mask for 405
prcHi = 99.5;
minKeepFrac = 0.20; % safety
plotDurMin = 10;    % minutes to plot (middle)

% colors
col465 = [0.29 0.33 0.13];   % army green
col560 = [0.64 0.00 0.00];   % dark candy apple red
colBefore = [0.7 0.7 0.7];   % light gray

%% -------------------------------
% Inputs
%% -------------------------------
x405 = ExpCorrected.F405(:);
y465 = ExpCorrected.F465(:);
y560 = ExpCorrected.F560(:);

N = numel(x405);
t = (0:N-1)'/Fs/60;  % minutes

%% -------------------------------
% Build keep mask (stable)
%% -------------------------------
lo = prctile(x405, prcLo);
hi = prctile(x405, prcHi);

keepIdx = isfinite(x405) & isfinite(y465) & isfinite(y560) & ...
          (x405 >= lo) & (x405 <= hi);

if nnz(keepIdx) < round(minKeepFrac*N)
    lo = prctile(x405, 1);
    hi = prctile(x405, 99);
    keepIdx = isfinite(x405) & isfinite(y465) & isfinite(y560) & ...
              (x405 >= lo) & (x405 <= hi);
end

%% -------------------------------
% Robust regression (preferred)
%% -------------------------------
useRobust = exist('robustfit','file') == 2;

if useRobust
    b465 = robustfit(x405(keepIdx), y465(keepIdx));
    b560 = robustfit(x405(keepIdx), y560(keepIdx));
    a465 = b465(2); c465 = b465(1);
    a560 = b560(2); c560 = b560(1);
else
    p465 = polyfit(x405(keepIdx), y465(keepIdx), 1);
    p560 = polyfit(x405(keepIdx), y560(keepIdx), 1);
    a465 = p465(1); c465 = p465(2);
    a560 = p560(1); c560 = p560(2);
end

%% -------------------------------
% Apply correction
%% -------------------------------
pred465 = a465*x405 + c465;
pred560 = a560*x405 + c560;

dF.F405 = x405;
dF.F465 = y465 - pred465;
dF.F560 = y560 - pred560;

%% -------------------------------
% Info struct (for QA/debug)
%% -------------------------------
info.fit465.slope = a465;
info.fit465.intercept = c465;
info.fit560.slope = a560;
info.fit560.intercept = c560;
info.keepIdx = keepIdx;
info.usedRobustfit = useRobust;

%% -------------------------------
% Diagnostic plot (middle 10 min)
%% -------------------------------
plotNSamp = round(plotDurMin*60*Fs);
midIdx = round(N/2);
idxPlot = (midIdx-floor(plotNSamp/2)) : (midIdx+ceil(plotNSamp/2)-1);
idxPlot = idxPlot(idxPlot>=1 & idxPlot<=N);

Fig = figure;

% --- 465 ---
ax(1) = subplot(2,1,1);
plot(t(idxPlot), y465(idxPlot), 'Color', colBefore, 'LineWidth', 0.8); hold on
plot(t(idxPlot), dF.F465(idxPlot), 'Color', col465, 'LineWidth', 1.2);
ylabel('\Delta F/F (%) 465');
title('465: before vs after 405 correction');
legend('Before','After','boxoff');
grid on

% --- 560 ---
ax(2) = subplot(2,1,2);
plot(t(idxPlot), y560(idxPlot), 'Color', colBefore, 'LineWidth', 0.8); hold on
plot(t(idxPlot), dF.F560(idxPlot), 'Color', col560, 'LineWidth', 1.2);
ylabel('\Delta F/F (%) 560');
xlabel('Time (min)');
title('560: before vs after 405 correction');
legend('Before','After','boxoff');
grid on

linkaxes(ax,'x');
xlim([t(idxPlot(1)) t(idxPlot(end))]);

Fig.WindowState = 'minimized';
drawnow;

saveas(Fig, ...
    ['../Figures/Corrections/' Params.savepath ...
     'IsosbesticCorrection_BeforeAfter_' ChannelName '.png'], ...
    'png');

close(Fig)

end
