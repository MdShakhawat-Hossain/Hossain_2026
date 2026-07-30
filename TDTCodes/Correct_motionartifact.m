function Data = Correct_motionartifact(Data, Params)
% Correct_motionartifact
% Robust spike removal (incl. negative spikes) to protect downstream fits.
%
% INPUTS
%   Data   : [N x 3] raw channels (e.g., 405/465/560)
%   Params : struct with Params.DataFs (Hz)
%
% OUTPUT
%   Data   : same size, with impulsive spikes replaced by local median
%
% NOTES
% - This replaces your old global-range thresholding (which misses negative spikes).
% - Uses a Hampel-style detector: local median + local MAD (robust scale).
% - Designed specifically for 1–2 sample “skyscraper” spikes at high Fs.

    if size(Data,2) ~= 3
        error('Correct_motionartifact expects Data to be [N x 3] (405/465/560).');
    end
    if ~isfield(Params,'DataFs') || isempty(Params.DataFs) || Params.DataFs <= 0
        error('Params.DataFs must be provided and > 0.');
    end

    Fs = Params.DataFs;

    % --- Tunable parameters (good defaults for Fs~1017 Hz) ---
    winSec = 0.05;                  % 50 ms window targets 1–2 sample spikes robustly
    winN   = max(11, round(winSec*Fs));
    if mod(winN,2) == 0, winN = winN + 1; end   % force odd

    k = 15;                          % threshold in robust sigmas (5–8 typical for spike-only)
    minSigma = eps;                 % prevent divide-by-zero in flat segments

    % If you want debug prints, set this true:
    doPrint = false;

    % --- Spike removal per channel ---
    for ch = 1:3
        x = Data(:,ch);

        % Local median baseline
        medx = movmedian(x, winN, 'omitnan');

        % Residual and local MAD-based scale
        res  = x - medx;
        madx = movmedian(abs(res), winN, 'omitnan');  % local MAD proxy
        sigma = 1.4826 * madx;                        % MAD->sigma approx (normal assumption)
        sigma(sigma < minSigma) = minSigma;

        % Detect BOTH positive and negative spikes
        spikeIdx = abs(res) > (k * sigma);

        % Replace spikes with local median
        x(spikeIdx) = medx(spikeIdx);

        Data(:,ch) = x;

        if doPrint && any(spikeIdx)
            fprintf('Spike removal: channel %d -> %d samples replaced (win=%d, k=%.1f)\n', ...
                ch, nnz(spikeIdx), winN, k);
        end
    end
end
