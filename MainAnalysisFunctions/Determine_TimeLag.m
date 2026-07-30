
clc; close all; 

GCaMP = AnalysisResults.NEACh065.Stim.P_NE.RPadSol.GFP.GFP  ;
CBV = AnalysisResults.NEACh065.Stim.P_NE.RPadSol.CBV.CBV  ;

sample_rate = 30;
plot_time = (1:length(GCaMP))./sample_rate;

% Ensure signals are same length
minLen = min(length(GCaMP), length(CBV));
GCaMP = GCaMP(1:minLen);
CBV = CBV(1:minLen);

%% Compute cross-correlation
[xcorr_vals, lags] = xcorr(GCaMP - mean(GCaMP), CBV - mean(CBV), 'coeff');

% Find maximum absolute correlation and corresponding lag
[~, maxIdx] = max(abs(xcorr_vals));
bestLag = lags(maxIdx);
maxcorr = xcorr_vals(maxIdx);

if bestLag > 0
    fprintf('GCaMP leads CBV by %d samples (~%.2f seconds)\n', bestLag, bestLag/sample_rate);
elseif bestLag < 0
    fprintf('GCaMP lags behind CBV by %d samples (~%.2f seconds)\n', abs(bestLag), abs(bestLag)/sample_rate);
else
    fprintf('GCaMP and CBV are synchronized (no lag)\n');
end
%% Align signals by shifting CBV only (GCaMP always stays fixed)
if bestLag > 0
    % CBV lags GCaMP -> shift CBV left
    CBV_shifted = [CBV(bestLag+1:end), zeros(1, bestLag)];
elseif bestLag < 0
    % CBV leads GCaMP -> shift CBV right
    CBV_shifted = [zeros(1, -bestLag), CBV(1:end+bestLag)];
else
    % No lag
    CBV_shifted = CBV;
end
GCaMP_shifted = GCaMP;  % Always keep GCaMP unchanged
%% --- Plotting ---
figure;

subplot(3,1,1);
plot(plot_time,GCaMP, 'b', 'LineWidth', 1.5); hold on; yyaxis right
plot(plot_time,CBV, 'r', 'LineWidth', 1.5);
title('Original Signals');
legend('GCaMP', 'CBV');
xlim([0 30])
grid on;

subplot(3,1,2);
plot(lags/sample_rate, xcorr_vals, 'k', 'LineWidth', 1.5);
title('Cross-Correlation');
xlabel('Lag (seconds)');
ylabel('Correlation Coefficient');
% xlim([0 30])

grid on;

subplot(3,1,3);
plot(plot_time,GCaMP_shifted, 'b', 'LineWidth', 1.5); hold on; yyaxis right
plot(plot_time,CBV_shifted, 'r', 'LineWidth', 1.5);
title(sprintf('Shifted CBV by %d samples (~%.2f seconds)', bestLag, bestLag/sample_rate));
xlim([0 30])

legend('GCaMP Signal', 'CBV Shifted');
grid on;

%% Scatter plot of original (unshifted) signals used for cross-correlation
figure;
subplot(221)
scatter(GCaMP, CBV, 20, 'k', 'filled');
xlabel('GCaMP (original)');
ylabel('CBV (original)');
title('Scatter Plot of Original Signals (Before Shift)');
grid on;

subplot(222)
scatter(GCaMP_shifted, CBV_shifted, 20, 'k', 'filled');
xlabel('GCaMP (original)');
ylabel('CBV (original)');
title('Scatter Plot of the shifted Signals (After Shift)');
grid on;
%% shift sleep transition signals based on the lag calculated


% New signals (should be same length)
GCaMP_new = AnalysisResults.NEACh065.Transitions.NREMtoAWAKE.GRAB_NE  ;  % GCaMP
CBV_new = AnalysisResults.NEACh065.Transitions.NREMtoAWAKE.NE_CBV  ;    % CBV 
% brain_state = ...; % Vector of 'A', 'N', 'R' (same length as signals)

% Apply previously computed bestLag to CBV_new
if bestLag > 0
    CBV_shifted = [CBV_new(bestLag+1:end), zeros(1, bestLag)];
elseif bestLag < 0
    CBV_shifted = [zeros(1, -bestLag), CBV_new(1:end+bestLag)];
else
    CBV_shifted = CBV_new;
end


figure;
scatter(GCaMP_new, CBV_shifted,20,'filled');
xlabel('GCaMP');
ylabel('CBV');

% Crop all to same length (in case of shift padding)
minLen = min([length(GCaMP_new), length(CBV_shifted), length(brain_state)]);
GCaMP_new = GCaMP_new(1:minLen);
CBV_shifted = CBV_shifted(1:minLen);
brain_state = brain_state(1:minLen);

% Convert brain_state to categorical for color mapping
brain_state = categorical(brain_state, {'A', 'N', 'R'});

% Define colors for each state
state_colors = containers.Map({'A', 'N', 'R'}, {'r', 'g', 'b'});  % red, green, blue

% Create scatter plot
figure; hold on;
unique_states = categories(brain_state);
for i = 1:length(unique_states)
    state = unique_states{i};
    idx = brain_state == state;
    scatter(GCaMP_new(idx), CBV_shifted(idx), 25, state_colors(state), 'filled', 'DisplayName', state);
end
xlabel('GCaMP');
ylabel('CBV (shifted)');
legend('Location', 'best');
title(sprintf('GCaMP vs Shifted CBV by %d samples (~%.2f s)', bestLag, bestLag/sample_rate));
grid on;
