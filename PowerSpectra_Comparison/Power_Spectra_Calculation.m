clc; clear all; 
%close all;

% --- Parameters (Chronux Style) ---
params.Fs = 30;         
params.fpass = [0 0.5]; 
params.tapers = [9 17]; 
params.pad = 1;         
params.trialave = 0;    

% --- 1. Get List of All ProcData Files ---
fileStruct = dir('*ProcData.mat');
fileList = {fileStruct.name};
numFiles = length(fileList);

if numFiles == 0, error('No *ProcData.mat files found.'); end

fprintf('Processing %d files as a single group...\n', numFiles);

% --- 2. Initialize Data Storage ---
all_GCaMP_S = [];
all_CBV_S = [];
f_vec = [];

% --- 3. Process All Files ---
for i = 1:numFiles
    fName = fileList{i};
    load(fName);
    
    % Extract and detrend signals
    dataGCaMP = detrend(ProcData.data.GFP.P_ACh(:));
    dataCBV = detrend(ProcData.data.CBV.P_ACh(:));
    
    % Calculate Multitaper PSD for each
    [S_gcamp, f_vec] = mtspectrumc(dataGCaMP, params);
    [S_cbv, ~] = mtspectrumc(dataCBV, params);
    
    % Convert to dB and store in columns
    all_GCaMP_S = [all_GCaMP_S, 10*log10(S_gcamp)];
    all_CBV_S = [all_CBV_S, 10*log10(S_cbv)];
end

% --- 4. Define Visuals ---
colorMean = [0, 0, 0];       % Bold Black for Mean
colorIndiv = [0.7, 0.7, 0.7]; % Light Gray for Individuals
panelTitles = {'GCaMP Power Spectrum', 'CBV Power Spectrum'};

figure('Color', 'w', 'Units', 'normalized', 'Position', [0.1, 0.1, 0.8, 0.4]);

% --- 5. Plotting Loop (1x2 Layout) ---
for p = 1:2
    subplot(1, 2, p); hold on;
    
    % A. Pre-plot background markers (Solid Black)
    xline(0.02, 'k', 'LineWidth', 0.5, 'HandleVisibility', 'off'); 
    xline(1/3, 'k', 'LineWidth', 0.5, 'HandleVisibility', 'off');  

    % Select data for current panel
    if p == 1, currentData = all_GCaMP_S; 
    else,      currentData = all_CBV_S; 
    end
    
    % B. Calculate Stats
    mu = mean(currentData, 2);
    sem = std(currentData, 0, 2) ./ sqrt(numFiles);
    
    % --- THE FIX: Force everything to column vectors for the fill command ---
    f_col = f_vec(:);
    mu_col = mu(:);
    sem_col = sem(:);
    
    % C. Plot Individual Thin Lines (Transparent Ghost Lines)
    plot(f_col, currentData, 'Color', [colorIndiv, 0.3], 'LineWidth', 0.5, 'HandleVisibility', 'off');
    
    % D. Plot Shaded SEM Area
    % Using the forced column vectors here prevents the length error
    fill([f_col; flipud(f_col)], [mu_col + sem_col; flipud(mu_col - sem_col)], ...
        colorMean, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    
    % E. Plot Bold Mean Line
    plot(f_col, mu_col, 'Color', colorMean, 'LineWidth', 2.5, 'DisplayName', 'Mean Response');
    
    % Final Formatting
    title(panelTitles{p});
    xlabel('Frequency (Hz)'); 
    ylabel('PSD (dB/Hz)');
    xlim([0 0.5]); 
    grid off; 
    axis square;
    
    if p == 2
        lgd = legend('show', 'Location', 'northeast');
        legend('boxoff'); 
    end
end

sgtitle(['Population Power Spectra (n = ' num2str(numFiles) ' recordings)'], 'FontWeight', 'bold');