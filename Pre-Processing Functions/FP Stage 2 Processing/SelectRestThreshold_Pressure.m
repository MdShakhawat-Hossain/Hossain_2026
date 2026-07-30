function out = SelectRestThreshold_Pressure(FiberData, varargin)
% Interactively choose a rest (motion-free) mask from pressure sensor data.
% Now supports thresholding on RAW pressure (default) or on moving STD.
%
% FLOW:
%   - Starts with percentile threshold (on chosen metric).
%   - Shows 2x1 plot: top = raw pressure + threshold line(s), bottom = binary mask.
%   - You accept or type a manual ABS threshold (same units as chosen metric).
%   - Repeats until accepted.
%
% RETURNS: struct with .restMask, .threshold_value, .threshold_origin, etc.
%
% NAME-VALUE:
%   'Metric', 'raw' or 'std'     % default 'raw'
%   'StdWindowSec', 1.0          % only used if Metric='std'
%   'InitPercentile', 30         % lower => stricter rest
%   'SmoothMaskSec', 1.0
%   'MaskLogicThr', 0.8
%   'MinRestSec', 2.0

p = inputParser;
p.addParameter('Metric', 'raw', @(s)ischar(s)||isstring(s));
p.addParameter('StdWindowSec', 1.0, @isscalar);
p.addParameter('InitPercentile', 30, @isscalar);
p.addParameter('SmoothMaskSec', 1.0, @isscalar);
p.addParameter('MaskLogicThr', 0.8, @isscalar);
p.addParameter('MinRestSec', 2.0, @isscalar);
p.parse(varargin{:});
Metric        = lower(string(p.Results.Metric));
StdWindowSec  = p.Results.StdWindowSec;
InitPct       = p.Results.InitPercentile;
SmoothMaskSec = p.Results.SmoothMaskSec;
MaskLogicThr  = p.Results.MaskLogicThr;
MinRestSec    = p.Results.MinRestSec;

Fs     = FiberData.params.DataFs;
press  = to_col(FiberData.pressureSensor);
N      = numel(press);
t_min  = (0:N-1)/Fs/60;

% Build metric
switch Metric
    case "raw"
        metric = abs(press);          % two-sided tolerance around 0
        metric_label = 'abs(pressure)';
        plot_yline = @(thr) (yline(+thr,'r--','LineWidth',1.5); yline(-thr,'r--','LineWidth',1.5));
        thr_auto = prctile(metric, InitPct);
        mask_from_thr = @(thr) abs(press) < thr;  % REST = within ±thr
    case "std"
        win_std = max(1, round(Fs*StdWindowSec));
        metric = movstd(press, win_std, 'omitnan');
        metric_label = sprintf('press-std (%.1fs)', StdWindowSec);
        plot_yline = @(thr) yline(thr,'r--','LineWidth',1.5);
        thr_auto = prctile(metric, InitPct);
        mask_from_thr = @(thr) metric < thr;      % REST = below threshold
    otherwise
        error('Metric must be ''raw'' or ''std''.');
end

thr_abs  = thr_auto;
thr_from = sprintf('percentile-%d', InitPct);

accepted = false; hFig = [];

while ~accepted
    % Binary mask from threshold
    restMask0 = mask_from_thr(thr_abs);
    % Smooth/dilate slightly and remove short runs
    win_smth  = max(1, round(Fs*SmoothMaskSec));
    rest_sm   = movmean(double(restMask0), win_smth);
    restMask  = rest_sm > MaskLogicThr;
    min_len   = max(1, round(MinRestSec*Fs));
    restMask  = drop_short_runs(restMask, min_len);

    % ---- Plots (2x1) ----
    if isempty(hFig) || ~isvalid(hFig)
        hFig = figure('Color','w','Position',[100 100 1200 600]);
    else
        clf(hFig);
    end
    tiledlayout(hFig,2,1,'TileSpacing','compact','Padding','compact');

    % Top: raw pressure + threshold line(s)
    nexttile;
    plot(t_min, press, 'k'); hold on
    plot_yline(thr_abs);                            % draw ±thr or single thr
    xlabel('time (min)'); ylabel('pressure');
    title(sprintf('Raw pressure with threshold on %s (thr=%.4g, %s)', metric_label, thr_abs, thr_from));
    box off

    % Bottom: binary mask
    nexttile;
    plot(t_min, double(restMask), 'LineWidth', 1.2);
    ylim([-0.1 1.1]); xlabel('time (min)'); ylabel('restMask (1=rest)');
    title('Thresholded binary rest mask'); box off
    drawnow;

    % Prompt
    resp = input(sprintf('Accept this %s threshold? [y/N] (or enter ABS numeric): ', Metric), 's');
    if isempty(resp), resp = 'N'; end
    if any(strcmpi(resp, {'y','yes'}))
        accepted = true;
        if startsWith(thr_from,'percentile'), thr_from = 'percentile'; end
    else
        val = str2double(resp);
        if ~isnan(val)
            thr_abs  = val;
            thr_from = 'manual';
        else
            val2 = input(sprintf('Enter ABS threshold for %s: ', metric_label));
            if isempty(val2) || ~isscalar(val2) || ~isfinite(val2)
                fprintf('Invalid input. Keeping previous threshold %.6g.\n', thr_abs);
            else
                thr_abs  = val2;
                thr_from = 'manual';
            end
        end
    end
end

% Package output
out = struct();
out.restMask             = logical(restMask);
out.threshold_value      = thr_abs;
out.threshold_origin     = thr_from;
out.metric               = char(Metric);
out.std_window_sec       = (Metric=="std")*StdWindowSec;
out.rest_mask_smooth_sec = SmoothMaskSec;
out.rest_mask_logic_thr  = MaskLogicThr;
out.min_rest_sec         = MinRestSec;
out.metric_trace         = metric;        % abs(press) or press-std
out.figure_handle        = hFig;

end

% ---- helpers ----
function x = to_col(x)
    if isrow(x), x = x(:); end
end

function mask_out = drop_short_runs(mask_in, min_len)
    mask_in = logical(mask_in(:));
    [s,e] = contiguous_runs(mask_in);
    keep = true(size(s));
    for k = 1:numel(s)
        if (e(k)-s(k)+1) < min_len, keep(k) = false; end
    end
    mask_out = mask_in;
    for k = 1:numel(s)
        if ~keep(k), mask_out(s(k):e(k)) = false; end
    end
end

function [s,e] = contiguous_runs(mask)
    mask = logical(mask(:));
    d = diff([false; mask; false]);
    s = find(d==1); e = find(d==-1)-1;
end
