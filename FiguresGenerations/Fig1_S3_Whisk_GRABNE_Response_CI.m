function [AnalysisResults] = Fig1_S3_Whisk_GRABNE_Response_CI(rootFolder,saveFigs,delim,AnalysisResults,firstHrs,animalIDs)

FigInital = strfind(rootFolder,'\');
ManipulationType = rootFolder(FigInital(end)+1:end);

% ---------- Legend label logic ----------
if contains(rootFolder,'CaMK','IgnoreCase',true)
    labGFP_ACh = 'CaMKIIa LH';   % GFP P_ACh
    labGFP_NE  = 'CaMKIIa RH';   % GFP P_NE
elseif contains(rootFolder,'NEACh','IgnoreCase',true)
    labGFP_ACh = 'ACh';          % GFP P_ACh
    labGFP_NE  = 'NE';           % GFP P_NE
else
    labGFP_ACh = 'ACh';
    labGFP_NE  = 'NE';
end
labCBV_ACh = 'CBV LH';           % CBV P_ACh
labCBV_NE  = 'CBV RH';           % CBV P_NE

%% set-up and process data
whiskDataTypes = {'ShortWhisks','IntermediateWhisks'};%,'LongWhisks'};
getZeroed = @(node) (isfield(node,'Zeroed') && ~isempty(node.Zeroed)) .* node.Zeroed + ...
                    (~(isfield(node,'Zeroed') && ~isempty(node.Zeroed))) .* node.Raw;

% cd through each animal's directory and extract the appropriate analysis results
for aa = 1:length(animalIDs)
    animalID = animalIDs{1,aa};
    for cc = 1:length(whiskDataTypes)
        whiskDataType = whiskDataTypes{1,cc};
        % Prefer Zeroed if present, else Raw
        P_NE_CBV  = getZeroed(AnalysisResults.(animalID).Whisk.(whiskDataType).CBV.P_NE);
        P_ACh_CBV = getZeroed(AnalysisResults.(animalID).Whisk.(whiskDataType).CBV.P_ACh);
        P_NE_GFP  = getZeroed(AnalysisResults.(animalID).Whisk.(whiskDataType).GFP.P_NE);
        P_ACh_GFP = getZeroed(AnalysisResults.(animalID).Whisk.(whiskDataType).GFP.P_ACh);

        % Size of the matrix (rows = events)
        MatLength = size(P_NE_CBV, 1);
        if aa == 1
            DataLength = 0;
        else
            DataLength = size(data.(whiskDataType).P_NE.CBVRaw, 1);
        end

        % Concatenate data along rows (N x T)
        data.(whiskDataType).P_NE.CBVRaw(DataLength+1:DataLength+MatLength,:) = P_NE_CBV;
        data.(whiskDataType).P_ACh.CBVRaw(DataLength+1:DataLength+MatLength,:) = P_ACh_CBV;
        data.(whiskDataType).P_NE.GFPRaw(DataLength+1:DataLength+MatLength,:) = P_NE_GFP;
        data.(whiskDataType).P_ACh.GFPRaw(DataLength+1:DataLength+MatLength,:) = P_ACh_GFP;

        % Time vector per animal (rows = animals)
        timeVec = AnalysisResults.(animalID).Whisk.(whiskDataType).timeVector;
        data.(whiskDataType).timeVector(aa,:) = timeVec;
    end
end

%% raw data
for ee = 1:length(whiskDataTypes)
    whiskDataType = whiskDataTypes{1,ee};
    data.(whiskDataType).P_AChCBVRaw = data.(whiskDataType).P_ACh.CBVRaw;
    data.(whiskDataType).P_AChGFPRaw = data.(whiskDataType).P_ACh.GFPRaw;
    data.(whiskDataType).P_NECBVRaw  = data.(whiskDataType).P_NE.CBVRaw;
    data.(whiskDataType).P_NEGFPRaw  = data.(whiskDataType).P_NE.GFPRaw;

    data.(whiskDataType).P_CBVRaw = cat(1,data.(whiskDataType).P_NE.CBVRaw, data.(whiskDataType).P_ACh.CBVRaw);
end

% stats
for ee = 1:length(whiskDataTypes)
    whiskDataType = whiskDataTypes{1,ee};
      
    data.(whiskDataType).P_AChCBV_N_Exp = size(data.(whiskDataType).P_AChCBVRaw,1);
    data.(whiskDataType).P_AChCBV_Mean  = mean(data.(whiskDataType).P_AChCBVRaw,1);
    data.(whiskDataType).P_AChCBV_SEM   = std(data.(whiskDataType).P_AChCBVRaw,1)/sqrt(data.(whiskDataType).P_AChCBV_N_Exp);
    data.(whiskDataType).P_AChCBV_CI95  = tinv([0.025 0.975], data.(whiskDataType).P_AChCBV_N_Exp-1);
    data.(whiskDataType).P_AChCBV_yCI95 = bsxfun(@times, data.(whiskDataType).P_AChCBV_SEM, data.(whiskDataType).P_AChCBV_CI95(:));

    data.(whiskDataType).P_NECBV_N_Exp = size(data.(whiskDataType).P_NECBVRaw,1);
    data.(whiskDataType).P_NECBV_Mean  = mean(data.(whiskDataType).P_NECBVRaw,1);
    data.(whiskDataType).P_NECBV_SEM   = std(data.(whiskDataType).P_NECBVRaw,1)/sqrt(data.(whiskDataType).P_NECBV_N_Exp);
    data.(whiskDataType).P_NECBV_CI95  = tinv([0.025 0.975], data.(whiskDataType).P_NECBV_N_Exp-1);
    data.(whiskDataType).P_NECBV_yCI95 = bsxfun(@times, data.(whiskDataType).P_NECBV_SEM, data.(whiskDataType).P_NECBV_CI95(:));

    data.(whiskDataType).P_AChGFP_N_Exp = size(data.(whiskDataType).P_AChGFPRaw,1);
    data.(whiskDataType).P_AChGFP_Mean  = mean(data.(whiskDataType).P_AChGFPRaw,1);
    data.(whiskDataType).P_AChGFP_SEM   = std(data.(whiskDataType).P_AChGFPRaw,1)/sqrt(data.(whiskDataType).P_AChGFP_N_Exp);
    data.(whiskDataType).P_AChGFP_CI95  = tinv([0.025 0.975], data.(whiskDataType).P_AChGFP_N_Exp-1);
    data.(whiskDataType).P_AChGFP_yCI95 = bsxfun(@times, data.(whiskDataType).P_AChGFP_SEM, data.(whiskDataType).P_AChGFP_CI95(:));

    data.(whiskDataType).P_NEGFP_N_Exp = size(data.(whiskDataType).P_NEGFPRaw,1);
    data.(whiskDataType).P_NEGFP_Mean  = mean(data.(whiskDataType).P_NEGFPRaw,1);
    data.(whiskDataType).P_NEGFP_SEM   = std(data.(whiskDataType).P_NEGFPRaw,1)/sqrt(data.(whiskDataType).P_NEGFP_N_Exp);
    data.(whiskDataType).P_NEGFP_CI95  = tinv([0.025 0.975], data.(whiskDataType).P_NEGFP_N_Exp-1);
    data.(whiskDataType).P_NEGFP_yCI95 = bsxfun(@times, data.(whiskDataType).P_NEGFP_SEM, data.(whiskDataType).P_NEGFP_CI95(:));
    
    data.(whiskDataType).P_CBV_N_Exp = size(data.(whiskDataType).P_CBVRaw,1);
    data.(whiskDataType).P_CBV_Mean  = mean(data.(whiskDataType).P_CBVRaw,1);
    data.(whiskDataType).P_CBV_SEM   = std(data.(whiskDataType).P_CBVRaw,1)/sqrt(data.(whiskDataType).P_CBV_N_Exp);
    data.(whiskDataType).P_CBV_CI95  = tinv([0.025 0.975], data.(whiskDataType).P_CBV_N_Exp-1);
    data.(whiskDataType).P_CBV_yCI95 = bsxfun(@times, data.(whiskDataType).P_CBV_SEM, data.(whiskDataType).P_CBV_CI95(:));

    data.(whiskDataType).meanTimeVector = mean(data.(whiskDataType).timeVector,1);
end

%% Only the fiber signals consolidated
summaryFigureN = figure('Name','Whisk_fiber_consolidated');
sgtitle('Whisking evoked responses in fiber photometry signals')

% Short Whisks
ax1 = subplot(1,2,1);
p1 = plot(data.ShortWhisks.meanTimeVector, data.ShortWhisks.P_AChCBV_Mean, '-', 'color', [0.8500 0.3250 0.0980], 'LineWidth', 2);
hold on
patchX = [data.ShortWhisks.meanTimeVector, fliplr(data.ShortWhisks.meanTimeVector)];
patchY = [data.ShortWhisks.P_AChCBV_Mean + data.ShortWhisks.P_AChCBV_yCI95(1,:), ...
          fliplr(data.ShortWhisks.P_AChCBV_Mean + data.ShortWhisks.P_AChCBV_yCI95(2,:))];
patch(patchX, patchY, [0.8500 0.3250 0.0980], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

k1 = plot(data.ShortWhisks.meanTimeVector, data.ShortWhisks.P_NECBV_Mean, '-', 'color', [0.6350 0.0780 0.1840], 'LineWidth', 2);
patchY = [data.ShortWhisks.P_NECBV_Mean + data.ShortWhisks.P_NECBV_yCI95(1,:), ...
          fliplr(data.ShortWhisks.P_NECBV_Mean + data.ShortWhisks.P_NECBV_yCI95(2,:))];
patch(patchX, patchY, [0.6350 0.0780 0.1840], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

ylabel('\DeltaF/F (%)')

yyaxis right
p2 = plot(data.ShortWhisks.meanTimeVector, data.ShortWhisks.P_AChGFP_Mean, '-', 'color', [0 0.4470 0.7410], 'LineWidth', 2);
patchY = [data.ShortWhisks.P_AChGFP_Mean + data.ShortWhisks.P_AChGFP_yCI95(1,:), ...
          fliplr(data.ShortWhisks.P_AChGFP_Mean + data.ShortWhisks.P_AChGFP_yCI95(2,:))];
patch(patchX, patchY, [0 0.4470 0.7410], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

k2 = plot(data.ShortWhisks.meanTimeVector, data.ShortWhisks.P_NEGFP_Mean, '-', 'color', [0.4660 0.6740 0.1880], 'LineWidth', 2);
patchY = [data.ShortWhisks.P_NEGFP_Mean + data.ShortWhisks.P_NEGFP_yCI95(1,:), ...
          fliplr(data.ShortWhisks.P_NEGFP_Mean + data.ShortWhisks.P_NEGFP_yCI95(2,:))];
patch(patchX, patchY, [0.4660 0.6740 0.1880], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

ylabel('\DeltaF/F (%)')
title('Short Whisk')
xlabel('Peri-Whisks time (s)')
axis square
set(gca, 'box', 'off')
xlim([-5 15])

% ----- Dynamic legend -----
legend([p1, k1, p2, k2], {labCBV_ACh, labCBV_NE, labGFP_ACh, labGFP_NE})

% Intermediate Whisks
ax2 = subplot(1,2,2);
p1 = plot(data.IntermediateWhisks.meanTimeVector, data.IntermediateWhisks.P_AChCBV_Mean, '-', 'color', [0.8500 0.3250 0.0980], 'LineWidth', 2);
hold on
patchX = [data.IntermediateWhisks.meanTimeVector, fliplr(data.IntermediateWhisks.meanTimeVector)];
patchY = [data.IntermediateWhisks.P_AChCBV_Mean + data.IntermediateWhisks.P_AChCBV_yCI95(1,:), ...
          fliplr(data.IntermediateWhisks.P_AChCBV_Mean + data.IntermediateWhisks.P_AChCBV_yCI95(2,:))];
patch(patchX, patchY, [0.8500 0.3250 0.0980], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

k1 = plot(data.IntermediateWhisks.meanTimeVector, data.IntermediateWhisks.P_NECBV_Mean, '-', 'color', [0.6350 0.0780 0.1840], 'LineWidth', 2);
patchY = [data.IntermediateWhisks.P_NECBV_Mean + data.IntermediateWhisks.P_NECBV_yCI95(1,:), ...
          fliplr(data.IntermediateWhisks.P_NECBV_Mean + data.IntermediateWhisks.P_NECBV_yCI95(2,:))];
patch(patchX, patchY, [0.6350 0.0780 0.1840], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

ylabel('\DeltaF/F (%)')

yyaxis right
p2 = plot(data.IntermediateWhisks.meanTimeVector, data.IntermediateWhisks.P_AChGFP_Mean, '-', 'color', [0 0.4470 0.7410], 'LineWidth', 2);
patchY = [data.IntermediateWhisks.P_AChGFP_Mean + data.IntermediateWhisks.P_AChGFP_yCI95(1,:), ...
          fliplr(data.IntermediateWhisks.P_AChGFP_Mean + data.IntermediateWhisks.P_AChGFP_yCI95(2,:))];
patch(patchX, patchY, [0 0.4470 0.7410], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

k2 = plot(data.IntermediateWhisks.meanTimeVector, data.IntermediateWhisks.P_NEGFP_Mean, '-', 'color', [0.4660 0.6740 0.1880], 'LineWidth', 2);
patchY = [data.IntermediateWhisks.P_NEGFP_Mean + data.IntermediateWhisks.P_NEGFP_yCI95(1,:), ...
          fliplr(data.IntermediateWhisks.P_NEGFP_Mean + data.IntermediateWhisks.P_NEGFP_yCI95(2,:))];
patch(patchX, patchY, [0.4660 0.6740 0.1880], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

title('Moderate Whisks')
ylabel('\DeltaF/F (%)')
xlabel('Peri-Whisks time (s)')
axis square
set(gca, 'box', 'off')
xlim([-5 15])

% ----- Dynamic legend -----
legend([p1, k1, p2, k2], {labCBV_ACh, labCBV_NE, labGFP_ACh, labGFP_NE})

% save figure(s)
if strcmp(saveFigs, 'y') == true
    if firstHrs == "false"
        dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    elseif firstHrs == "true"
        dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    end
    if ~exist(dirpath, 'dir')
        mkdir(dirpath);
    end
    savefig(summaryFigureN, [dirpath ManipulationType '_Whisk_Response_CI_ACh_NE_All']);
    set(summaryFigureN, 'PaperPositionMode', 'auto');
    print('-painters', '-dpdf', '-fillpage', [dirpath ManipulationType '_Whisk_Response_CI_ACh_NE_All'])
    close 
end
end
