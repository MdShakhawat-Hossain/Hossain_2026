function [AnalysisResults] = Fig1_S5_Movement_GRABNE_Response_CI(rootFolder,saveFigs,delim,AnalysisResults,firstHrs,animalIDs)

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
movementDataTypes = {'ShortMovement','IntermediateMovement'}; % ,'LongMovement'
getZeroed = @(node) (isfield(node,'Zeroed') && ~isempty(node.Zeroed)) .* node.Zeroed + ...
                    (~(isfield(node,'Zeroed') && ~isempty(node.Zeroed))) .* node.Raw;

% cd through each animal's directory and extract the appropriate analysis results
for aa = 1:length(animalIDs)
    animalID = animalIDs{1,aa};
    for cc = 1:length(movementDataTypes)
        movementDataType = movementDataTypes{1,cc};

        % Prefer Zeroed if present, else Raw
        P_NE_CBV  = getZeroed(AnalysisResults.(animalID).Movement.(movementDataType).CBV.P_NE);
        P_ACh_CBV = getZeroed(AnalysisResults.(animalID).Movement.(movementDataType).CBV.P_ACh);
        P_NE_GFP  = getZeroed(AnalysisResults.(animalID).Movement.(movementDataType).GFP.P_NE);
        P_ACh_GFP = getZeroed(AnalysisResults.(animalID).Movement.(movementDataType).GFP.P_ACh);

        % Size of the matrix (rows = events)
        MatLength = size(P_NE_CBV, 1);
        if aa == 1
            DataLength = 0;
        else
            DataLength = size(data.(movementDataType).P_NE.CBVRaw, 1);
        end

        % Concatenate data along rows (N x T)
        data.(movementDataType).P_NE.CBVRaw(DataLength+1:DataLength+MatLength,:) = P_NE_CBV;
        data.(movementDataType).P_ACh.CBVRaw(DataLength+1:DataLength+MatLength,:) = P_ACh_CBV;
        data.(movementDataType).P_NE.GFPRaw(DataLength+1:DataLength+MatLength,:) = P_NE_GFP;
        data.(movementDataType).P_ACh.GFPRaw(DataLength+1:DataLength+MatLength,:) = P_ACh_GFP;

        % Time vector per animal (rows = animals)
        timeVec = AnalysisResults.(animalID).Movement.(movementDataType).timeVector;
        data.(movementDataType).timeVector(aa,:) = timeVec;
    end
end

%% Raw data aliases + pooled CBV (concat along rows, same as Whisk)
for ee = 1:length(movementDataTypes)
    movementDataType = movementDataTypes{1,ee};
    data.(movementDataType).P_AChCBVRaw = data.(movementDataType).P_ACh.CBVRaw;
    data.(movementDataType).P_AChGFPRaw = data.(movementDataType).P_ACh.GFPRaw;
    data.(movementDataType).P_NECBVRaw  = data.(movementDataType).P_NE.CBVRaw;
    data.(movementDataType).P_NEGFPRaw  = data.(movementDataType).P_NE.GFPRaw;
    % Pool experiments by concatenating along DIM 1 (rows)
    data.(movementDataType).P_CBVRaw    = cat(1, data.(movementDataType).P_NE.CBVRaw, data.(movementDataType).P_ACh.CBVRaw);
end

%% Means/SEM/CI
for ee = 1:length(movementDataTypes)
    movementDataType = movementDataTypes{1,ee};

    % ACh-CBV
    data.(movementDataType).P_AChCBV_N_Exp = size(data.(movementDataType).P_AChCBVRaw, 1);
    data.(movementDataType).P_AChCBV_Mean  = mean(data.(movementDataType).P_AChCBVRaw, 1);
    data.(movementDataType).P_AChCBV_SEM   = std(data.(movementDataType).P_AChCBVRaw, 1) / sqrt(data.(movementDataType).P_AChCBV_N_Exp);
    data.(movementDataType).P_AChCBV_CI95  = tinv([0.025 0.975], data.(movementDataType).P_AChCBV_N_Exp-1);
    data.(movementDataType).P_AChCBV_yCI95 = bsxfun(@times, data.(movementDataType).P_AChCBV_SEM, data.(movementDataType).P_AChCBV_CI95(:));

    % NE-CBV
    data.(movementDataType).P_NECBV_N_Exp = size(data.(movementDataType).P_NECBVRaw, 1);
    data.(movementDataType).P_NECBV_Mean  = mean(data.(movementDataType).P_NECBVRaw, 1);
    data.(movementDataType).P_NECBV_SEM   = std(data.(movementDataType).P_NECBVRaw, 1) / sqrt(data.(movementDataType).P_NECBV_N_Exp);
    data.(movementDataType).P_NECBV_CI95  = tinv([0.025 0.975], data.(movementDataType).P_NECBV_N_Exp-1);
    data.(movementDataType).P_NECBV_yCI95 = bsxfun(@times, data.(movementDataType).P_NECBV_SEM, data.(movementDataType).P_NECBV_CI95(:));

    % ACh-GFP
    data.(movementDataType).P_AChGFP_N_Exp = size(data.(movementDataType).P_AChGFPRaw, 1);
    data.(movementDataType).P_AChGFP_Mean  = mean(data.(movementDataType).P_AChGFPRaw, 1);
    data.(movementDataType).P_AChGFP_SEM   = std(data.(movementDataType).P_AChGFPRaw, 1) / sqrt(data.(movementDataType).P_AChGFP_N_Exp);
    data.(movementDataType).P_AChGFP_CI95  = tinv([0.025 0.975], data.(movementDataType).P_AChGFP_N_Exp-1);
    data.(movementDataType).P_AChGFP_yCI95 = bsxfun(@times, data.(movementDataType).P_AChGFP_SEM, data.(movementDataType).P_AChGFP_CI95(:));

    % NE-GFP
    data.(movementDataType).P_NEGFP_N_Exp = size(data.(movementDataType).P_NEGFPRaw, 1);
    data.(movementDataType).P_NEGFP_Mean  = mean(data.(movementDataType).P_NEGFPRaw, 1);
    data.(movementDataType).P_NEGFP_SEM   = std(data.(movementDataType).P_NEGFPRaw, 1) / sqrt(data.(movementDataType).P_NEGFP_N_Exp);
    data.(movementDataType).P_NEGFP_CI95  = tinv([0.025 0.975], data.(movementDataType).P_NEGFP_N_Exp-1);
    data.(movementDataType).P_NEGFP_yCI95 = bsxfun(@times, data.(movementDataType).P_NEGFP_SEM, data.(movementDataType).P_NEGFP_CI95(:));

    % Pooled CBV
    data.(movementDataType).P_CBV_N_Exp = size(data.(movementDataType).P_CBVRaw, 1);
    data.(movementDataType).P_CBV_Mean  = mean(data.(movementDataType).P_CBVRaw, 1);
    data.(movementDataType).P_CBV_SEM   = std(data.(movementDataType).P_CBVRaw, 1) / sqrt(data.(movementDataType).P_CBV_N_Exp);
    data.(movementDataType).P_CBV_CI95  = tinv([0.025 0.975], data.(movementDataType).P_CBV_N_Exp-1);
    data.(movementDataType).P_CBV_yCI95 = bsxfun(@times, data.(movementDataType).P_CBV_SEM, data.(movementDataType).P_CBV_CI95(:));

    % Mean time vector (across animals)
    data.(movementDataType).meanTimeVector = mean(data.(movementDataType).timeVector, 1);
end

%% Plot — dual y-axes, CBV on left, GFP on right
summaryFigureN = figure('Name','Movement_fiber_consolidated');
sgtitle('Movement evoked responses in fiber photometry signals')

% ---------- Short Movement ----------
ax1 = subplot(1,2,1);
p1 = plot(data.ShortMovement.meanTimeVector, data.ShortMovement.P_AChCBV_Mean, '-', 'color', [0.8500 0.3250 0.0980], 'LineWidth', 2);
hold on
patchX = [data.ShortMovement.meanTimeVector, fliplr(data.ShortMovement.meanTimeVector)];
patchY = [data.ShortMovement.P_AChCBV_Mean + data.ShortMovement.P_AChCBV_yCI95(1,:), ...
          fliplr(data.ShortMovement.P_AChCBV_Mean + data.ShortMovement.P_AChCBV_yCI95(2,:))];
patch(patchX, patchY, [0.8500 0.3250 0.0980], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

k1 = plot(data.ShortMovement.meanTimeVector, data.ShortMovement.P_NECBV_Mean, '-', 'color', [0.6350 0.0780 0.1840], 'LineWidth', 2);
patchY = [data.ShortMovement.P_NECBV_Mean + data.ShortMovement.P_NECBV_yCI95(1,:), ...
          fliplr(data.ShortMovement.P_NECBV_Mean + data.ShortMovement.P_NECBV_yCI95(2,:))];
patch(patchX, patchY, [0.6350 0.0780 0.1840], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

ylabel('\DeltaF/F (%)')

yyaxis right
p2 = plot(data.ShortMovement.meanTimeVector, data.ShortMovement.P_AChGFP_Mean, '-', 'color', [0 0.4470 0.7410], 'LineWidth', 2);
patchY = [data.ShortMovement.P_AChGFP_Mean + data.ShortMovement.P_AChGFP_yCI95(1,:), ...
          fliplr(data.ShortMovement.P_AChGFP_Mean + data.ShortMovement.P_AChGFP_yCI95(2,:))];
patch(patchX, patchY, [0 0.4470 0.7410], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

k2 = plot(data.ShortMovement.meanTimeVector, data.ShortMovement.P_NEGFP_Mean, '-', 'color', [0.4660 0.6740 0.1880], 'LineWidth', 2);
patchY = [data.ShortMovement.P_NEGFP_Mean + data.ShortMovement.P_NEGFP_yCI95(1,:), ...
          fliplr(data.ShortMovement.P_NEGFP_Mean + data.ShortMovement.P_NEGFP_yCI95(2,:))];
patch(patchX, patchY, [0.4660 0.6740 0.1880], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

ylabel('\DeltaF/F (%)')
title('Short Movement')
xlabel('Peri-movement time (s)')
axis square
set(gca, 'box', 'off')
xlim([-5 15])

% ---- Dynamic legend ----
legend([p1, k1, p2, k2], {labCBV_ACh, labCBV_NE, labGFP_ACh, labGFP_NE})

% ---------- Intermediate Movement ----------
ax2 = subplot(1,2,2);
p1 = plot(data.IntermediateMovement.meanTimeVector, data.IntermediateMovement.P_AChCBV_Mean, '-', 'color', [0.8500 0.3250 0.0980], 'LineWidth', 2);
hold on
patchX = [data.IntermediateMovement.meanTimeVector, fliplr(data.IntermediateMovement.meanTimeVector)];
patchY = [data.IntermediateMovement.P_AChCBV_Mean + data.IntermediateMovement.P_AChCBV_yCI95(1,:), ...
          fliplr(data.IntermediateMovement.P_AChCBV_Mean + data.IntermediateMovement.P_AChCBV_yCI95(2,:))];
patch(patchX, patchY, [0.8500 0.3250 0.0980], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

k1 = plot(data.IntermediateMovement.meanTimeVector, data.IntermediateMovement.P_NECBV_Mean, '-', 'color', [0.6350 0.0780 0.1840], 'LineWidth', 2);
patchY = [data.IntermediateMovement.P_NECBV_Mean + data.IntermediateMovement.P_NECBV_yCI95(1,:), ...
          fliplr(data.IntermediateMovement.P_NECBV_Mean + data.IntermediateMovement.P_NECBV_yCI95(2,:))];
patch(patchX, patchY, [0.6350 0.0780 0.1840], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

ylabel('\DeltaF/F (%)')

yyaxis right
p2 = plot(data.IntermediateMovement.meanTimeVector, data.IntermediateMovement.P_AChGFP_Mean, '-', 'color', [0 0.4470 0.7410], 'LineWidth', 2);
patchY = [data.IntermediateMovement.P_AChGFP_Mean + data.IntermediateMovement.P_AChGFP_yCI95(1,:), ...
          fliplr(data.IntermediateMovement.P_AChGFP_Mean + data.IntermediateMovement.P_AChGFP_yCI95(2,:))];
patch(patchX, patchY, [0 0.4470 0.7410], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

k2 = plot(data.IntermediateMovement.meanTimeVector, data.IntermediateMovement.P_NEGFP_Mean, '-', 'color', [0.4660 0.6740 0.1880], 'LineWidth', 2);
patchY = [data.IntermediateMovement.P_NEGFP_Mean + data.IntermediateMovement.P_NEGFP_yCI95(1,:), ...
          fliplr(data.IntermediateMovement.P_NEGFP_Mean + data.IntermediateMovement.P_NEGFP_yCI95(2,:))];
patch(patchX, patchY, [0.4660 0.6740 0.1880], 'FaceAlpha', 0.2, 'EdgeColor', 'none');

title('Moderate Movement')
ylabel('\DeltaF/F (%)')
xlabel('Peri-movement time (s)')
axis square
set(gca, 'box', 'off')
xlim([-5 15])

% ---- Dynamic legend ----
legend([p1, k1, p2, k2], {labCBV_ACh, labCBV_NE, labGFP_ACh, labGFP_NE})

%% Save figure(s)
if strcmp(saveFigs, 'y') == true
    if firstHrs == "false"
        dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    elseif firstHrs == "true"
        dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    end
    if ~exist(dirpath, 'dir')
        mkdir(dirpath);
    end
    savefig(summaryFigureN, [dirpath ManipulationType '_Movement_Response_CI_ACh_NE_All']);
    set(summaryFigureN, 'PaperPositionMode', 'auto');
    print('-painters', '-dpdf', '-fillpage', [dirpath ManipulationType '_Movement_Response_CI_ACh_NE_All'])
    close
end
end
