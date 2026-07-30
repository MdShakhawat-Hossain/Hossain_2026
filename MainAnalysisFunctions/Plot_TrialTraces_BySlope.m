function Plot_TrialTraces_BySlope(X, t, slopeWindow, figTitle)

if nargin < 4
    figTitle = 'Trial traces sorted by slope';
end

if isempty(X)
    error('X is empty');
end

if isempty(t)
    Fs = 30;
    t = (0:size(X,2)-1)/Fs - 15;
end

nTrials = size(X,1);
slopes = nan(nTrials,1);

for tr = 1:nTrials
    y = X(tr,:);
    slopes(tr) = localSlopeInWindow(t, y, slopeWindow(1), slopeWindow(2));
end

[slopesSorted, idx] = sort(slopes, 'ascend');
Xsorted = X(idx,:);

fig = figure('Color','w','Position',[100 100 1500 900]);
tlo = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');

% -------------------------------------------------
% Panel 1: all traces
ax1 = nexttile(tlo,1); hold(ax1,'on'); box(ax1,'off');
for tr = 1:nTrials
    plot(ax1, t, X(tr,:), 'LineWidth', 0.5);
end
xline(ax1, 0, 'k:');
xline(ax1, slopeWindow(1), 'r--');
xline(ax1, slopeWindow(2), 'r--');
title(ax1, 'All trials');
xlabel(ax1, 'Time (s)');
ylabel(ax1, 'Signal');
axis(ax1, 'square');

% -------------------------------------------------
% Panel 2: heatmap sorted by slope
ax2 = nexttile(tlo,2);
imagesc(ax2, t, 1:nTrials, Xsorted);
set(ax2, 'YDir', 'normal');
xline(ax2, 0, 'k:');
xline(ax2, slopeWindow(1), 'w--');
xline(ax2, slopeWindow(2), 'w--');
title(ax2, 'Trials sorted by slope');
xlabel(ax2, 'Time (s)');
ylabel(ax2, 'Sorted trial #');
axis(ax2, 'square');
colorbar(ax2);

% -------------------------------------------------
% Panel 3: mean traces for low/mid/high slope groups
ax3 = nexttile(tlo,3); hold(ax3,'on'); box(ax3,'off');
q1 = floor(nTrials/3);
q2 = floor(2*nTrials/3);

idxLow = idx(1:max(q1,1));
idxMid = idx(max(q1+1,1):max(q2,1));
idxHigh = idx(max(q2+1,1):nTrials);

plot(ax3, t, mean(X(idxLow,:),1,'omitnan'), 'LineWidth', 2);
if ~isempty(idxMid)
    plot(ax3, t, mean(X(idxMid,:),1,'omitnan'), 'LineWidth', 2);
end
plot(ax3, t, mean(X(idxHigh,:),1,'omitnan'), 'LineWidth', 2);

xline(ax3, 0, 'k:');
xline(ax3, slopeWindow(1), 'r--');
xline(ax3, slopeWindow(2), 'r--');
title(ax3, 'Mean traces: low / mid / high slope');
xlabel(ax3, 'Time (s)');
ylabel(ax3, 'Signal');
legend(ax3, {'Low slope','Mid slope','High slope'}, 'Location','best', 'Box','off');
axis(ax3, 'square');

% -------------------------------------------------
% Panel 4: slope histogram
ax4 = nexttile(tlo,4); hold(ax4,'on'); box(ax4,'off');
histogram(ax4, slopes, 40);
title(ax4, 'Slope histogram');
xlabel(ax4, sprintf('Slope (%.1f-%.1f s)', slopeWindow(1), slopeWindow(2)));
ylabel(ax4, 'Count');
axis(ax4, 'square');

sgtitle(tlo, figTitle);

end

function slopeVal = localSlopeInWindow(t, y, tStart, tEnd)

slopeVal = NaN;

t = t(:);
y = y(:);

idx = t >= tStart & t <= tEnd & ~isnan(y);
tt = t(idx);
yy = y(idx);

if numel(tt) < 2
    return
end

pp = polyfit(tt, yy, 1);
slopeVal = pp(1);

end