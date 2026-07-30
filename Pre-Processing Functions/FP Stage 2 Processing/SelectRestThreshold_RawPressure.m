function [restMask, threshold_abs] = SelectRestThreshold_RawPressure(press, Fs, varargin)
% SelectRestThreshold_RawPressure
% Interactive RAW-pressure rest mask via |press| < threshold (±threshold).
% Shows a 2×1 plot: top = raw pressure + ±threshold lines, bottom = binary mask.
%
% Usage:
%   [restMask, thr] = SelectRestThreshold_RawPressure(press, Fs, 'InitPercentile',30);
%
% Name-Value:
%   'InitPercentile'   (default 30)  % percentile of |press| for initial threshold
%   'SmoothMaskSec'    (default 1.0) % moving-mean smoothing of mask (sec)
%   'MaskLogicThr'     (default 0.8) % after smoothing, > thr => rest
%   'MinRestSec'       (default 2.0) % drop TRUE runs shorter than this (sec)

p = inputParser;
p.addParameter('InitPercentile', 30, @isscalar);
p.addParameter('SmoothMaskSec',  1.0, @isscalar);
p.addParameter('MaskLogicThr',   0.8, @isscalar);
p.addParameter('MinRestSec',     2.0, @isscalar);
p.parse(varargin{:});
initPct       = p.Results.InitPercentile;
smoothSec     = p.Results.SmoothMaskSec;
logicThr      = p.Results.MaskLogicThr;
minRestSec    = p.Results.MinRestSec;

press = press(:);
L = numel(press);
tmin = (0:L-1)/Fs/60;

threshold_abs = prctile(abs(press), initPct);
accepted = false;

while ~accepted
    baseMask = abs(press) < threshold_abs;

    % smooth + logic
    win = max(1, round(Fs * smoothSec));
    maskSm = movmean(double(baseMask), win);
    restMask = maskSm > logicThr;

    % drop short runs
    minLen = max(1, round(Fs * minRestSec));
    d = diff([false; restMask; false]);
    s = find(d == 1);
    e = find(d == -1) - 1;
    for k = 1:numel(s)
        if (e(k) - s(k) + 1) < minLen
            restMask(s(k):e(k)) = false;
        end
    end

    % plots
    figure('Color','w','Position',[100 100 1200 600]);
    subplot(2,1,1);
    plot(tmin, press, 'k'); hold on
    yline(+threshold_abs,'r--','LineWidth',1.5);
    yline(-threshold_abs,'r--','LineWidth',1.5);
    xlabel('time (min)'); ylabel('pressure');
    title(sprintf('RAW pressure with ±threshold (thr=%.4g, init pct=%d)', threshold_abs, initPct));
    box off

    subplot(2,1,2);
    plot(tmin, double(restMask), 'LineWidth',1.2);
    ylim([-0.1 1.1]); xlabel('time (min)'); ylabel('restMask (1=rest)');
    title('Thresholded binary rest mask'); box off
    drawnow;

    resp = input('Accept this RAW-pressure threshold? [y/N] (or enter ABS numeric): ', 's');
    if isempty(resp), resp = 'N'; end
    if any(strcmpi(resp, {'y','yes'}))
        accepted = true;
    else
        val = str2double(resp);
        if ~isnan(val)
            threshold_abs = val;
        else
            val2 = input('Enter ABS threshold for |pressure|: ');
            if ~isempty(val2) && isscalar(val2) && isfinite(val2)
                threshold_abs = val2;
            else
                fprintf('Invalid input; keeping previous threshold %.6g.\n', threshold_abs);
            end
        end
    end
    close(gcf);
end

restMask = logical(restMask(:));
end
