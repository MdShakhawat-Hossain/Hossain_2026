function [AnalysisResults] = Fig1_S3_Whisk_GRABNE_Response_New(rootFolder,saveFigs,delim,AnalysisResults,firstHrs,animalIDs)
%________________________________________________________________________________________________________________________
% Written by Kevin L. Turner (original) | Revised to fix CI + plotting logic
% The Pennsylvania State University, Dept. of Biomedical Engineering
% https://github.com/KL-Turner
%________________________________________________________________________________________________________________________
% Fixes:
%  - Compute SEM along dim 2 (columns = experiments), not with X'
%  - Build 95% CI as explicit upper/lower bands (scalar t)
%  - Use flipud for patch polygons (column-safe)
%  - Average timeVector across animals (or take first if only one)
%  - Concatenate pooled CBV across experiments along dim 2 (not dim 1)
%________________________________________________________________________________________________________________________

FigInital = strfind(rootFolder,'\');
ManipulationType = rootFolder(FigInital(end)+1:end);

%% set-up and process data
whiskDataTypes = {'ShortWhisks','IntermediateWhisks'}; % ,'LongWhisks'

% Build pooled matrices across animals for each whisk type
for aa = 1:length(animalIDs)
    animalID = animalIDs{1,aa};

    for cc = 1:length(whiskDataTypes)
        whiskDataType = whiskDataTypes{1,cc};

        % --- Determine how many trials (columns) we will add for this animal
        MatLength = size(AnalysisResults.(animalID).Whisk.P_NE.(whiskDataType).CBV.CBVRaw, 2);

        % --- Current column count already pooled
        if ~isfield(data, whiskDataType) || ~isfield(data.(whiskDataType), 'P_NE') || ~isfield(data.(whiskDataType).P_NE, 'CBVRaw')
            DataLength = 0;
        else
            DataLength = size(data.(whiskDataType).P_NE.CBVRaw, 2);
        end

        % --- Pool CBV / GFP across animals by concatenating columns
        data.(whiskDataType).P_NE.CBVRaw(:, DataLength+1:DataLength+MatLength) = AnalysisResults.(animalID).Whisk.P_NE.(whiskDataType).CBV.CBVRaw;
        data.(whiskDataType).P_ACh.CBVRaw(:, DataLength+1:DataLength+MatLength) = AnalysisResults.(animalID).Whisk.P_ACh.(whiskDataType).CBV.CBVRaw;

        data.(whiskDataType).P_NE.GFPRaw(:, DataLength+1:DataLength+MatLength) = AnalysisResults.(animalID).Whisk.P_NE.(whiskDataType).GFP.GFPRaw;
        data.(whiskDataType).P_ACh.GFPRaw(:, DataLength+1:DataLength+MatLength) = AnalysisResults.(animalID).Whisk.P_ACh.(whiskDataType).GFP.GFPRaw;

        % --- Collect time vectors per animal (columns=animals)
        try
            data.(whiskDataType).timeVector(:, aa) = AnalysisResults.(animalID).Whisk.cortical_LH.(whiskDataType).timeVector;
        catch
            data.(whiskDataType).timeVector(:, aa) = AnalysisResults.(animalID).Whisk.cortical.(whiskDataType).timeVector;
        end
    end
end

%% Copy raw pools + create pooled CBV across both photometry lines (columns = experiments)
for ee = 1:length(whiskDataTypes)
    whiskDataType = whiskDataTypes{1,ee};

    % Direct copies for readability
    data.(whiskDataType).P_AChCBVRaw = data.(whiskDataType).P_ACh.CBVRaw;
    data.(whiskDataType).P_AChGFPRaw = data.(whiskDataType).P_ACh.GFPRaw;
    data.(whiskDataType).P_NECBVRaw  = data.(whiskDataType).P_NE.CBVRaw;
    data.(whiskDataType).P_NEGFPRaw  = data.(whiskDataType).P_NE.GFPRaw;

    % IMPORTANT: pool across experiments by concatenating along columns (dim 2)
    data.(whiskDataType).P_CBVRaw    = cat(2, data.(whiskDataType).P_NE.CBVRaw, ...
                                               data.(whiskDataType).P_ACh.CBVRaw);

    % Mean time vector across animals (or first if just one)
    if size(data.(whiskDataType).timeVector,2) > 1
        data.(whiskDataType).meanTimeVector = mean(data.(whiskDataType).timeVector, 2);
    else
        data.(whiskDataType).meanTimeVector = data.(whiskDataType).timeVector(:,1);
    end
end

%% Compute means and 95% CI (Upper/Lower) for each signal
computeStats = @(X) deal( ...
    size(X,2), ...
    mean(X, 2), ...
    std(X, 0, 2) ./ sqrt(max(1,size(X,2))), ...    % SEM guarded for N>=1
    tinv(0.975, max(1,size(X,2)-1)) ...            % scalar t (df = N-1; clamp at >=1)
);

for ee = 1:length(whiskDataTypes)
    whiskDataType = whiskDataTypes{1,ee};

    % ACh-CBV
    [N, mu, se, tval] = computeStats(data.(whiskDataType).P_AChCBVRaw);
    data.(whiskDataType).P_AChCBV_N_Exp = N;
    data.(whiskDataType).P_AChCBV_Mean  = mu;
    data.(whiskDataType).P_AChCBV_yU    = mu + tval.*se;
    data.(whiskDataType).P_AChCBV_yL    = mu - tval.*se;

    % NE-CBV
    [N, mu, se, tval] = computeStats(data.(whiskDataType).P_NECBVRaw);
    data.(whiskDataType).P_NECBV_N_Exp = N;
    data.(whiskDataType).P_NECBV_Mean  = mu;
    data.(whiskDataType).P_NECBV_yU    = mu + tval.*se;
    data.(whiskDataType).P_NECBV_yL    = mu - tval.*se;

    % ACh-GFP
    [N, mu, se, tval] = computeStats(data.(whiskDataType).P_AChGFPRaw);
    data.(whiskDataType).P_AChGFP_N_Exp = N;
    data.(whiskDataType).P_AChGFP_Mean  = mu;
    data.(whiskDataType).P_AChGFP_yU    = mu + tval.*se;
    data.(whiskDataType).P_AChGFP_yL    = mu - tval.*se;

    % NE-GFP
    [N, mu, se, tval] = computeStats(data.(whiskDataType).P_NEGFPRaw);
    data.(whiskDataType).P_NEGFP_N_Exp = N;
    data.(whiskDataType).P_NEGFP_Mean  = mu;
    data.(whiskDataType).P_NEGFP_yU    = mu + tval.*se;
    data.(whiskDataType).P_NEGFP_yL    = mu - tval.*se;

    % (Optional) pooled CBV across lines
    [N, mu, se, tval] = computeStats(data.(whiskDataType).P_CBVRaw);
    data.(whiskDataType).P_CBV_N_Exp = N;
    data.(whiskDataType).P_CBV_Mean  = mu;
    data.(whiskDataType).P_CBV_yU    = mu + tval.*se;
    data.(whiskDataType).P_CBV_yL    = mu - tval.*se;
end

%% Colors
cAChCBV = [0.8500 0.3250 0.0980];
cNECBV  = [0.6350 0.0780 0.1840];
cAChGFP = [0 0.4470 0.7410];
cNEGFP  = [0.4660 0.6740 0.1880];

%% Plot
summaryFigureN = figure('Name','Whisk_fiber_consolidated');
sgtitle('Whisking evoked responses in fiber photometry signals')

% ---------- Short Whisks ----------
ax1 = subplot(1,2,1); hold on
x  = data.ShortWhisks.meanTimeVector(:);

% Left y-axis (CBV)
yyaxis left
pCBV_ACh = plot(x, data.ShortWhisks.P_AChCBV_Mean, '-', 'Color', cAChCBV, 'LineWidth', 2);
patch([x; flipud(x)]', [data.ShortWhisks.P_AChCBV_Mean + 0*(x); flipud(data.ShortWhisks.P_AChCBV_Mean + 0*(x))]', 'w', 'Visible','off'); % keep axes happy
patch([x; flipud(x)]', [data.ShortWhisks.P_AChCBV_yU; flipud(data.ShortWhisks.P_AChCBV_yL)]', ...
      cAChCBV, 'EdgeColor','none', 'FaceAlpha', 0.2);

pCBV_NE  = plot(x, data.ShortWhisks.P_NECBV_Mean,  '-', 'Color', cNECBV,  'LineWidth', 2);
patch([x; flipud(x)]', [data.ShortWhisks.P_NECBV_yU;  flipud(data.ShortWhisks.P_NECBV_yL)]', ...
      cNECBV,  'EdgeColor','none', 'FaceAlpha', 0.2);

ylabel('\DeltaF/F (%)')
ylim([-0.5 1])

% Right y-axis (GFP)
yyaxis right
pGFP_ACh = plot(x, data.ShortWhisks.P_AChGFP_Mean, '-', 'Color', cAChGFP, 'LineWidth', 2);
patch([x; flipud(x)]', [data.ShortWhisks.P_AChGFP_yU; flipud(data.ShortWhisks.P_AChGFP_yL)]', ...
      cAChGFP, 'EdgeColor','none', 'FaceAlpha', 0.2);

pGFP_NE  = plot(x, data.ShortWhisks.P_NEGFP_Mean,  '-', 'Color', cNEGFP,  'LineWidth', 2);
patch([x; flipud(x)]', [data.ShortWhisks.P_NEGFP_yU;  flipud(data.ShortWhisks.P_NEGFP_yL)]', ...
      cNEGFP,  'EdgeColor','none', 'FaceAlpha', 0.2);

ylabel('\DeltaF/F (%)')
title('Short Whisks')
xlabel('Peri-Whisks time (s)')
axis square; set(gca,'box','off')
ylim([-1.5 3])
xlim([-5 15])
legend([pCBV_ACh, pGFP_ACh, pCBV_NE, pGFP_NE], ...
       {'CBV ACh-line','GFP ACh-line','CBV NE-line','GFP NE-line'}, ...
       'Location','best')

% ---------- Intermediate Whisks ----------
ax2 = subplot(1,2,2); hold on
x  = data.IntermediateWhisks.meanTimeVector(:);

% Left y-axis (CBV)
yyaxis left
pCBV_ACh2 = plot(x, data.IntermediateWhisks.P_AChCBV_Mean, '-', 'Color', cAChCBV, 'LineWidth', 2);
patch([x; flipud(x)]', [data.IntermediateWhisks.P_AChCBV_yU; flipud(data.IntermediateWhisks.P_AChCBV_yL)]', ...
      cAChCBV, 'EdgeColor','none', 'FaceAlpha', 0.2);

pCBV_NE2  = plot(x, data.IntermediateWhisks.P_NECBV_Mean,  '-', 'Color', cNECBV,  'LineWidth', 2);
patch([x; flipud(x)]', [data.IntermediateWhisks.P_NECBV_yU;  flipud(data.IntermediateWhisks.P_NECBV_yL)]', ...
      cNECBV,  'EdgeColor','none', 'FaceAlpha', 0.2);

ylabel('\DeltaF/F (%)')
ylim([-0.5 1])

% Right y-axis (GFP)
yyaxis right
pGFP_ACh2 = plot(x, data.IntermediateWhisks.P_AChGFP_Mean, '-', 'Color', cAChGFP, 'LineWidth', 2);
patch([x; flipud(x)]', [data.IntermediateWhisks.P_AChGFP_yU; flipud(data.IntermediateWhisks.P_AChGFP_yL)]', ...
      cAChGFP, 'EdgeColor','none', 'FaceAlpha', 0.2);

pGFP_NE2  = plot(x, data.IntermediateWhisks.P_NEGFP_Mean,  '-', 'Color', cNEGFP,  'LineWidth', 2);
patch([x; flipud(x)]', [data.IntermediateWhisks.P_NEGFP_yU;  flipud(data.IntermediateWhisks.P_NEGFP_yL)]', ...
      cNEGFP,  'EdgeColor','none', 'FaceAlpha', 0.2);

title('Moderate Whisks')
ylabel('\DeltaF/F (%)')
xlabel('Peri-Whisks time (s)')
axis square; set(gca,'box','off')
ylim([-1.5 3])
xlim([-5 15])
legend([pCBV_ACh2, pGFP_ACh2, pCBV_NE2, pGFP_NE2], ...
       {'CBV ACh-line','GFP ACh-line','CBV NE-line','GFP NE-line'}, ...
       'Location','best')

% Link x-limits for both subplots
linkaxes([ax1,ax2],'x');

%% Save figure(s)
if strcmp(saveFigs,'y')
    if firstHrs == "false"
        dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    elseif firstHrs == "true"
        dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    else
        dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    end
    if ~exist(dirpath,'dir')
        mkdir(dirpath);
    end
    savefig(summaryFigureN,[dirpath ManipulationType '_Whisk_Response_CI_ACh_NE_All']);
    set(summaryFigureN,'PaperPositionMode','auto');
    print('-painters','-dpdf','-fillpage',[dirpath  ManipulationType '_Whisk_Response_CI_ACh_NE_All'])
    close(summaryFigureN)
end

end
