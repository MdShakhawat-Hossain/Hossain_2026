clc; clear all; close all;

% --- Parameters (Chronux Style) ---
params.Fs = 30;         
params.fpass = [0 0.5]; 
params.tapers = [2 3]; 
params.pad = 1;         
params.trialave = 0;    
params.err = [2 0.05]; % [1 p] = Theoretical; [2 p] = Jackknife

% --- 1. Get List of All ProcData Files ---
fileStruct = dir('*ProcData.mat');
fileList = {fileStruct.name};
numFiles = length(fileList);
if numFiles == 0, error('No *ProcData.mat files found.'); end

% --- 2. Initialize Data Storage ---
all_Coherence = [];
all_ConfC = []; 
f_vec = [];
foundTags = {}; % To store signal types (NE vs ACh)

% --- 3. Process Selected Files ---
% Adjust your range here (e.g., 9:numFiles)
processIdx = 9:numFiles; 

for i = processIdx
    fName = fileList{i};
    load(fName);
    
    % --- Dynamic Signal Tagging Logic ---
    % We check which field exists and is populated in the GFP structure
    if isfield(ProcData.data.GFP, 'P_NE') && ~isempty(ProcData.data.GFP.P_NE)
        dataGCaMP = detrend(ProcData.data.GFP.P_NE(:));
        foundTags{end+1} = 'NE';
    elseif isfield(ProcData.data.GFP, 'P_ACh') && ~isempty(ProcData.data.GFP.P_ACh)
        dataGCaMP = detrend(ProcData.data.GFP.P_ACh(:));
        foundTags{end+1} = 'ACh';
    else
        warning('File %s contains neither NE nor ACh signals. Skipping.', fName);
        continue;
    end
    
    dataCBV = detrend(ProcData.data.CBV.P_NE(:));
    
    % Calculate Coherence
    [C, ~, ~, ~, ~, f_vec, confC, ~, ~] = coherencyc(dataGCaMP, dataCBV, params);
    
    all_Coherence = [all_Coherence, C(:)];
    all_ConfC = [all_ConfC, confC];
end

% Accurate count of processed files
actual_n = size(all_Coherence, 2);

% Determine final signal tag for the figure title and filename
uniqueTags = unique(foundTags);
if numel(uniqueTags) == 1
    finalSignalTag = uniqueTags{1};
elseif numel(uniqueTags) > 1
    finalSignalTag = 'Mixed-NE-ACh';
else
    finalSignalTag = 'Unknown';
end

% --- 4. Define Visuals ---
colorMean = [0, 0, 0];       
colorIndiv = [0.7, 0.7, 0.7]; 
figure('Color', 'w', 'Units', 'normalized', 'Position', [0.3, 0.3, 0.4, 0.4]);
hold on;

% --- 5. Pre-plot background markers ---
xline(0.02, 'k', 'LineWidth', 0.5, 'HandleVisibility', 'off'); 
xline(1/3, 'k', 'LineWidth', 0.5, 'HandleVisibility', 'off');  

% --- 6. Calculate Stats ---
mu = mean(all_Coherence, 2);
sem = std(all_Coherence, 0, 2) ./ sqrt(actual_n);
mean_confC = mean(all_ConfC);

% Force column vectors for compatibility with 'fill'
f_col = f_vec(:);
mu_col = mu(:);
sem_col = sem(:);

% --- 7. Plotting ---
% A. Individual Lines
plot(f_col, all_Coherence, 'Color', [colorIndiv, 0.3], 'LineWidth', 0.5, 'HandleVisibility', 'off');

% B. Shaded SEM Area
fill([f_col; flipud(f_col)], [mu_col + sem_col; flipud(mu_col - sem_col)], ...
    colorMean, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');

% C. Significance Threshold
yline(mean_confC, 'r--', 'Sig. Threshold', 'LineWidth', 1.2, 'DisplayName', 'Sig. Threshold');

% D. Bold Mean Line
plot(f_col, mu_col, 'Color', colorMean, 'LineWidth', 2.5, 'DisplayName', 'Mean Coherence');

% --- 8. Final Formatting ---
title(sprintf('GCaMP(%s)-CBV Coherence (n = %d)', finalSignalTag, actual_n));
xlabel('Frequency (Hz)'); 
ylabel('Coherence Magnitude (0-1)');
ylim([0 1]); xlim([0 0.5]); 
grid off; axis square;
legend('show', 'Location', 'northeast');
legend('boxoff');

%% --- Step 9: Save final figure ---
saveDir = fullfile(pwd, 'FinalFigures');
if ~exist(saveDir, 'dir'), mkdir(saveDir); end

taperTag = sprintf('Tapers_%d-%d', params.tapers(1), params.tapers(2));
figName = sprintf('PopulationCoherence_%s_%s_n%d', taperTag, finalSignalTag, actual_n);

% Large view for export
set(gcf, 'Units', 'normalized', 'OuterPosition', [0 0 1 1], 'Color', 'w');
drawnow;

exportgraphics(gcf, fullfile(saveDir, [figName '.png']), 'Resolution', 300);
exportgraphics(gcf, fullfile(saveDir, [figName '.pdf']), 'ContentType', 'vector');
fprintf('Final figure saved for signal: %s with n = %d\n', finalSignalTag, actual_n);