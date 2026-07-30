function [hrf, delay, params] = estimate_hrf_double_gamma(calcium, cbv, t, fs)
    % Estimate double-gamma HRF via least-squares fitting.
    % Models HRF as gamma1 - ratio * gamma2, for peak and undershoot.
    % Inputs:
    %   calcium: vector (nx1), calcium signal
    %   cbv: vector (nx1), CBV signal
    %   t: vector (nx1), time in seconds
    %   fs: scalar, sampling rate in Hz
    % Outputs:
    %   hrf: vector, fitted HRF on input t grid
    %   delay: scalar, delay in seconds (time to peak of HRF)
    %   params: vector, fitted [p1, u1, p2, u2, ratio, amp, baseline]

    % Verify time vector matches sampling rate
    dt = mean(diff(t));
    if abs(dt - 1/fs) > 1e-6
        warning('Time vector step size (%.4f s) does not match 1/fs (%.4f s)', dt, 1/fs);
    end

    % Model function: convolved calcium with double-gamma HRF + baseline
    model_fun = @(params, x) conv(calcium, double_gamma_hrf(x, params(1), params(2), params(3), params(4), params(5), params(6), fs), 'same') + params(7);

    % Initial params: [p1, u1, p2, u2, ratio, amp, baseline]
    % Tuned for rodent CBV: peak ~2-3 s, undershoot ~5-10 s
    amp_init = max(cbv) / max(calcium);
    baseline_init = mean(cbv);
    init_params = [3, 1, 6, 1, 0.5, amp_init, baseline_init];

    % Bounds: lb [p1>1, u1>0, p2>1, u2>0, ratio>0, amp>0, baseline free]
    lb = [1, 0.1, 1, 0.1, 0, 0, -Inf];
    ub = [Inf, Inf, Inf, Inf, Inf, Inf, Inf];

    % Fit using lsqcurvefit (requires Optimization Toolbox)
    options = optimoptions('lsqcurvefit', 'Display', 'iter', 'MaxIterations', 200);
    params = lsqcurvefit(model_fun, init_params, t, cbv, lb, ub, options);

    % Compute HRF on input t grid using fs
    hrf = double_gamma_hrf(t, params(1), params(2), params(3), params(4), params(5), params(6), fs);

    % Delay: time to peak (numerical, using time vector)
    [~, peak_idx] = max(hrf);
    delay = t(peak_idx);  % Direct use of t for accuracy
end

function hrf = double_gamma_hrf(t, p1, u1, p2, u2, ratio, amp, fs)
    % Double-gamma HRF: gamma1 - ratio * gamma2, sampled to match fs
    % Inputs:
    %   t: time vector (seconds)
    %   p1, u1: shape, scale for first gamma (main peak)
    %   p2, u2: shape, scale for second gamma (undershoot)
    %   ratio: amplitude ratio of undershoot to peak
    %   amp: overall amplitude
    %   fs: sampling rate in Hz
    % Output:
    %   hrf: HRF sampled on t grid

    % Ensure HRF time grid matches fs for convolution
    dt = 1/fs;
    t_hrf = 0:dt:max(t);  % HRF grid from 0 to max(t) at fs
    hrf_temp = zeros(size(t_hrf));
    valid = t_hrf > 0;
    gamma1 = (t_hrf(valid).^(p1-1) .* exp(-t_hrf(valid)/u1)) / (u1^p1 * gamma(p1));
    gamma2 = (t_hrf(valid).^(p2-1) .* exp(-t_hrf(valid)/u2)) / (u2^p2 * gamma(p2));
    hrf_temp(valid) = amp * (gamma1 - ratio * gamma2);

    % Interpolate HRF onto input t grid
    hrf = interp1(t_hrf, hrf_temp, t, 'linear', 0);  % Zero for t outside t_hrf
end

