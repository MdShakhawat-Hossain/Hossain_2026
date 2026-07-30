%% Automatic lag window selection based on cross-correlation

clc; close all;

fs = 30; % sampling rate
maxLag_sec = 10; % maximum lag to consider (seconds)
maxLag_samples = round(maxLag_sec*fs);
lags = -maxLag_samples:maxLag_samples;

% Assume train_NE{1}, train_ACh{1}, train_CBV{1} exist
NE = train_NE{1}(:);
ACh = train_ACh{1}(:);
CBV = train_CBV{1}(:);

%% --- Step 1: Cross-correlation
[cc_NE, lags_NE] = xcorr(NE-mean(NE), CBV-mean(CBV), maxLag_samples, 'coeff');
[cc_ACh, lags_ACh] = xcorr(ACh-mean(ACh), CBV-mean(CBV), maxLag_samples, 'coeff');

% Find peak correlation lag
[~, idx_NE] = max(abs(cc_NE));
avg_lag_NE = lags_NE(idx_NE);

[~, idx_ACh] = max(abs(cc_ACh));
avg_lag_ACh = lags_ACh(idx_ACh);

% Average lag across signals
avg_lag = round((avg_lag_NE + avg_lag_ACh)/2);
fprintf('Average lag = %d samples (%.3f s)\n', avg_lag, avg_lag/fs);

%% --- Step 2: Estimate width of peak at half maximum
% NE
cc_half_NE = max(cc_NE)/2;
peak_idx_NE = idx_NE;
left_idx_NE = find(cc_NE(1:peak_idx_NE) < cc_half_NE, 1, 'last');
right_idx_NE = find(cc_NE(peak_idx_NE:end) < cc_half_NE, 1, 'first') + peak_idx_NE -1;
width_NE = lags_NE(right_idx_NE) - lags_NE(left_idx_NE);

% ACh
cc_half_ACh = max(cc_ACh)/2;
peak_idx_ACh = idx_ACh;
left_idx_ACh = find(cc_ACh(1:peak_idx_ACh) < cc_half_ACh, 1, 'last');
right_idx_ACh = find(cc_ACh(peak_idx_ACh:end) < cc_half_ACh, 1, 'first') + peak_idx_ACh -1;
width_ACh = lags_ACh(right_idx_ACh) - lags_ACh(left_idx_ACh);

% Average width
avg_width = round((width_NE + width_ACh)/2);

% Suggest lag window: half before, half after
lag_window_before = round(avg_width/2);
lag_window_after  = round(avg_width/2);
fprintf('Suggested lag_window_before = %d samples (%.2f s)\n', lag_window_before, lag_window_before/fs);
fprintf('Suggested lag_window_after  = %d samples (%.2f s)\n', lag_window_after, lag_window_after/fs);

%% --- Step 3: Plot cross-correlation
figure;
plot(lags_NE/fs, cc_NE,'b','LineWidth',2); hold on;
plot(lags_ACh/fs, cc_ACh,'g','LineWidth',2);
xlabel('Lag (s)'); ylabel('Cross-correlation');
xline(avg_lag/fs,'r--','LineWidth',1.5); % average lag
legend('NE → CBV','ACh → CBV','Average lag');
title('Cross-correlation with CBV');
grid on;

% Highlight half-max width
xline((avg_lag - lag_window_before)/fs,'k--','LineWidth',1);
xline((avg_lag + lag_window_after)/fs,'k--','LineWidth',1);
text((avg_lag - lag_window_before)/fs,0.5,'Lag start','HorizontalAlignment','right');
text((avg_lag + lag_window_after)/fs,0.5,'Lag end','HorizontalAlignment','left');
