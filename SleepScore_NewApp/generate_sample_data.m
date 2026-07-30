% --- generate_sample_data_v2.m ---
% This script creates an updated sample data file for the SleepScorer app,
% now with 6 distinct channels for multi-panel plotting.

disp('Generating updated sample data (v2)...');

% Parameters
fs = 500;  % Sampling rate in Hz
duration_minutes = 55; % Duration of the session
duration_seconds = duration_minutes * 60;
num_samples = fs * duration_seconds;
time = (0:num_samples-1)' / fs; % Time vector in seconds

% --- Create 6 synthetic data signals ---

% 1. Movement (Activity Monitor)
activity = movmean(abs(randn(num_samples, 1)), fs) * 2; 
% Add some larger, sparse movement artifacts
for i = 1:15
    start_idx = randi(num_samples - 2*fs);
    activity(start_idx:start_idx+fs) = activity(start_idx:start_idx+fs) + rand()*5;
end

% 2. Whisker Movement
whisker_movement = movmean(abs(randn(num_samples, 1)), fs * 0.5);

% 3. Pupil Diameter
pupil_diameter = 2 + sin(2 * pi * 0.01 * time) + randn(num_samples, 1) * 0.1;

% 4. EMG: Generally low amplitude with some high-amplitude bursts
emg = randn(num_samples, 1) * 0.1;
burst_indices = randi(num_samples, 20, 1); % Add 20 random bursts
for i = 1:length(burst_indices)
    start_idx = burst_indices(i);
    end_idx = min(start_idx + fs, num_samples); % 1-second burst
    emg(start_idx:end_idx) = emg(start_idx:end_idx) + (rand(end_idx-start_idx+1, 1) - 0.5) * 5;
end

% 5. EEG: Mix of low-frequency (delta) and high-frequency (gamma) noise
eeg_delta = 0.5 * sin(2 * pi * 2 * time) + randn(num_samples, 1) * 0.2;
eeg_gamma = 0.2 * sin(2 * pi * 40 * time) + randn(num_samples, 1) * 0.1;
eeg = eeg_delta + eeg_gamma;

% 6. Other Signal (e.g., Heart Rate)
other_signal = 120 + 5 * sin(2 * pi * 0.05 * time) + randn(num_samples, 1);


% --- Save to a .mat file ---
data.activity = activity;
data.whisker_movement = whisker_movement;
data.pupil_diameter = pupil_diameter;
data.emg = emg;
data.eeg = eeg;
data.other_signal = other_signal;
data.time = time;
data.fs = fs;

save('sample_data_v2.mat', 'data');

disp('Sample data file "sample_data_v2.mat" created successfully.');
disp('You can now run the SleepScorer App and load this file.');
