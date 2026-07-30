clear all; clc; close all;
load('NEACh044_250130_14_00_04_ProcData.mat')
nremLogical = double(ProcData.sleep.logicals.Manual.nremLogical);
%% plot the hypnogram
% convert the 5 seconds bin to 30 samples per second data
figure;

original_window_size = 5; % Each value represents 5s
new_sampling_rate = 30;   % Convert to 30 samples per second
samples_per_window = original_window_size * new_sampling_rate; % 5s * 30 = 150

% Expand each window to 150 samples
expanded_sleep_data = repelem(nremLogical, samples_per_window);

time_nrem =  ((1:length(nremLogical)))/(60*30);
nremLogical_plot = nremLogical;
nremLogical_plot (nremLogical == 0) = nan;
plot(time_nrem,nremLogical_plot)
%% Count total number of 5s sleep windows
total_sleep_windows = sum(nremLogical);
Total_Sleep_Duration = total_sleep_windows * 5;

% Find sleep event transitions
sleep_starts = find(diff([0, nremLogical]) == 1); % Start of sleep events
sleep_ends = find(diff([nremLogical, 0]) == -1);  % End of sleep events

if length(sleep_ends) > length(sleep_starts) % remove any data where the session started with the mouse already in sleep
    sleep_ends = sleep_ends(2:end);
end


if length(sleep_ends) < length(sleep_starts) % remove any data where the session ended with the mouse already in sleep
    sleep_starts = sleep_starts(1:end-1);
end

% Number of sleep events
num_sleep_events = length(sleep_starts);

% Calculate sleep event durations
sleep_durations = (sleep_ends - sleep_starts + 1) * 5; % Convert to seconds

% Store sleep events (start, end, duration)
% Store sleep events in a cell array
sleep_events = cell(num_sleep_events, 3);
for i = 1:num_sleep_events
    sleep_events{i, 1} = sleep_starts(i);  % Start index
    sleep_events{i, 2} = sleep_ends(i);    % End index
    sleep_events{i, 3} = sleep_durations(i); % Duration in seconds
end
%% go to each sleep events and calculate NE surges
for SE = 1:length(sleep_events)

    if sleep_events(SE,3) >= 30

    end

end
