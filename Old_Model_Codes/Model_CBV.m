%% Inputs
% t      : time vector
% NE     : norepinephrine signal (1 x N)
% CBV    : measured CBV signal (1 x N)
clc; close all;

Fs = 30; % sampling frequency (Hz)
StartIdx =  10*Fs + 1;
EndIdx =  25*Fs;

NE  = ModelData.NEACh.WhiskerStim.NE_GFP (StartIdx:  EndIdx) ;   % example NE signal (30 sec @ 30Hz)
CBV = ModelData.NEACh.WhiskerStim.NE_CBV (StartIdx:  EndIdx) ; % example CBV with ~0.5s delay

t = (1:length(NE))/Fs;

figure;
plot(t,NE); hold on; plot(t,CBV);legend('NE','CBV')
%%
%% Inputs
% t   : time vector (1 x N)
% NE  : norepinephrine signal (1 x N)
% CBV : measured CBV signal (1 x N)

dt = t(2)-t(1);  % sampling interval

%% Parameters
lag_sec = 1;  % initial guess of lag between NE and CBV in seconds
lag_samples = round(lag_sec/dt);  % convert to samples

na = 2;  % number of autoregressive terms (CBV past)
nb = 2;  % number of input terms (NE past)
nk = lag_samples;  % input delay in samples

%% Build ARX regression matrix
N = length(CBV);
X = zeros(N, na + nb);
Y = CBV(:);

for i = 1:N
    % AR terms (CBV past)
    for j = 1:na
        if i-j > 0
            X(i,j) = CBV(i-j);
        else
            X(i,j) = 0;  % zero padding
        end
    end
    
    % Exogenous input terms (NE past with delay)
    for j = 1:nb
        idx = i - nk - (j-1);
        if idx > 0
            X(i, na+j) = NE(idx);
        else
            X(i, na+j) = 0;
        end
    end
end

%% Fit linear ARX model (least squares)
theta = X\Y;

%% Extract coefficients
a_coeff = theta(1:na);     % CBV AR coefficients
b_coeff = theta(na+1:end); % NE input coefficients

disp('AR coefficients (CBV):'); disp(a_coeff');
disp('Exogenous coefficients (NE):'); disp(b_coeff');

%% Predict CBV
CBV_pred = X*theta;

%% Plot results
figure;
plot(t, CBV, 'b', 'LineWidth', 1.5); hold on;
plot(t, CBV_pred, 'r--', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('CBV');
legend('Actual CBV','Predicted CBV');
title('CBV Prediction using Linear ARX with Time-delayed NE');
grid on;
%%
% %% Define Gamma HRF function
% hrf = @(t, tau, n) ((t.^(n-1)) .* exp(-t/tau)) / (tau^n * gamma(n));
% 
% %% Prediction function for lsqcurvefit
% % params = [lag_sec, scale, tau, n]
% predictCBV = @(params, NE) conv_shifted_HRF(NE, dt, params, hrf);
% 
% %% Initial guess: [lag_sec, scale, tau, n]
% p0 = [1, 1, 2, 3];
% 
% %% Bounds (physiological ranges)
% lb = [0, 0, 0.5, 1];   % min lag=0s, scale>0, tau>0.5s, n>=1
% ub = [10, 5, 10, 10];  % max lag=10s, scale<=5, tau<=10s, n<=10
% 
% %% Fit parameters using lsqcurvefit
% options = optimoptions('lsqcurvefit','Display','iter');
% [p_opt,resnorm] = lsqcurvefit(predictCBV, p0, NE, CBV, lb, ub, options);
% 
% %% Display optimized parameters
% disp(['Optimal lag (s): ', num2str(p_opt(1))]);
% disp(['Scaling factor : ', num2str(p_opt(2))]);
% disp(['HRF tau        : ', num2str(p_opt(3))]);
% disp(['HRF n          : ', num2str(p_opt(4))]);
% 
% %% Compute predicted CBV using optimized parameters
% CBV_pred = conv_shifted_HRF(NE, dt, p_opt, hrf);
% 
% %% Plot results
% figure;
% plot(t, CBV, 'b', 'LineWidth', 1.5); hold on;
% plot(t, CBV_pred, 'r--', 'LineWidth', 1.5);
% xlabel('Time (s)'); ylabel('CBV');
% legend('Actual CBV','Predicted CBV');
% title('CBV Prediction from NE (Bounded HRF & Lag)');
% grid on;
% 
% %% --- Helper function ---
% function CBV_pred = conv_shifted_HRF(NE, dt, params, hrf)
%     lag_sec = params(1);
%     scale   = params(2);
%     tau     = params(3);
%     n       = params(4);
% 
%     % Shift NE by lag
%     lag_samples = round(lag_sec/dt);
%     NE_shifted = [zeros(1,lag_samples), NE(1:end-lag_samples)];
% 
%     % Convolve with HRF
%     t_hrf = 0:dt:20;  % HRF duration
%     h = hrf(t_hrf, tau, n);
% 
%     CBV_pred = conv(NE_shifted, h, 'same') * scale;
% end
