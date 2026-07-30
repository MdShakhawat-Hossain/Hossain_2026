function [hrf, delay] = estimate_hrf(calcium, cbv, fs, noise_level)
    % Estimate HRF via Wiener deconvolution.
    % Inputs:
    %   calcium: vector, calcium signal (input)
    %   cbv: vector, CBV signal (output)
    %   fs: scalar, sampling rate in Hz
    %   noise_level: scalar, regularization (tune based on SNR)
    % Outputs:
    %   hrf: vector, estimated HRF
    %   delay: scalar, delay in seconds (time to peak)

    if nargin < 4
        noise_level = 0.1;
    end

    n = length(calcium);
    % Pad signals to avoid edge effects
    pad_len = floor(n / 2);
    calcium_padded = [zeros(pad_len, 1); calcium; zeros(pad_len, 1)];
    cbv_padded = [zeros(pad_len, 1); cbv; zeros(pad_len, 1)];

    % FFT
    Calcium = fft(calcium_padded);
    Cbv = fft(cbv_padded);

    % Wiener filter: |Calcium|^2 / (|Calcium|^2 + noise_level * max(|Calcium|^2))
    power_calcium = abs(Calcium).^2;
    max_power = max(power_calcium);
    wiener_filter = power_calcium ./ (power_calcium + noise_level * max_power);

    % Deconvolve in freq domain (avoid div by zero via regularization)
    Hrf_freq = Cbv .* wiener_filter ./ Calcium;

    % Inverse FFT, take real part, trim padding
    hrf = real(ifft(Hrf_freq));
    hrf = hrf(pad_len + 1 : pad_len + n);

    % Optional: smooth HRF with Gaussian window for noise reduction
    window = gausswin(10, 2);  % Adjust width based on fs (alpha=2 for std~2)
    window = window / sum(window);
    hrf = conv(hrf, window, 'same');

    % Delay: time to peak
    [~, peak_idx] = max(hrf);
    delay = (peak_idx - 1) / fs;  % -1 since indexing starts at 1
end

