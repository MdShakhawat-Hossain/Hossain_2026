function [AnalysisResults] = Fig4_FP_Transition_GRABNE_SingleMouse_consolidated_CI(rootFolder,saveFigs,delim,AnalysisResults,firstHrs,FPanimalIDs)
%________________________________________________________________________________________________________________________
% Written by Kevin L. Turner
% The Pennsylvania State University, Dept. of Biomedical Engineering
% https://github.com/KL-Turner
%
% Purpose: Generate figure panel 4 for Turner_Gheres_Proctor_Drew
%________________________________________________________________________________________________________________________

%% set-up and process data
FigInital = strfind(rootFolder,'\');
ManipulationType = rootFolder(FigInital(end)+1:end);
%% check if there is any REM transitions
    transitionsCount = 0;
    
    for aa = 1:length(FPanimalIDs)
        animalID = FPanimalIDs{1,aa};
    
            if isfield(AnalysisResults.(animalID).Transitions,'NREMtoREM') || isfield(AnalysisResults.(animalID).Transitions,'REMtoAwake') % there is REM transitions
                transitionsCount = transitionsCount + 1;
            end
    end
%% decide what transitions are available
    if transitionsCount == length(FPanimalIDs) % there is REM transitions
        transitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
    end
    
    if transitionsCount == 0 % there is no REM transitions
        transitions = {'AWAKEtoNREM','NREMtoAWAKE'};
    end
%% IOS mean transitions between each arousal-state
% cd through each animal's directory and extract the appropriate analysis results
for aa = 1:length(FPanimalIDs)
    animalID = FPanimalIDs{1,aa};
    
    if (isfield(AnalysisResults.(animalID).Transitions,'NREMtoREM') && transitionsCount == length(FPanimalIDs) )
        transitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
    end

    if ~isfield(AnalysisResults.(animalID).Transitions,'REMtoAWAKE')
        transitions = {'AWAKEtoNREM','NREMtoAWAKE'};
    end

    for bb = 1:length(transitions)
        transition = transitions{1,bb};

        % the size of the matrix
        MatLength = size(AnalysisResults.(animalID).Transitions.(transition).ACh_CBVRaw,1);
        MatLength2 = 2*size(AnalysisResults.(animalID).Transitions.(transition).ACh_CBVRaw,1);
        if aa == 1
            DataLength = 0;
            DataLength2 = 0;
        else
            DataLength = size(data.(transition).AChCBVRaw,1);
            DataLength2 = 2*size(data.(transition).AChCBVRaw,1);
        end           

        % data.(transition).EMG(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).EMG;

        % data.(transition).T = AnalysisResults.(animalID).Transitions.(transition).T;
        % data.(transition).F = AnalysisResults.(animalID).Transitions.(transition).F;
        % data.(transition).LH_Cort(:,:,DataLength+1:DataLength+MatLength) = AnalysisResults.(animalID).Transitions.(transition).LH_Cort;

        data.(transition).AChCBVRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).ACh_CBVRaw;
        data.(transition).AChGFPRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).GRAB_AChRaw;
        
        data.(transition).NECBVRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).NE_CBVRaw;
        data.(transition).NEGFPRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).GRAB_NERaw;

        data.(transition).CBVRaw(DataLength2+1:DataLength2+MatLength2,:) = cat(1,AnalysisResults.(animalID).Transitions.(transition).NE_CBVRaw,AnalysisResults.(animalID).Transitions.(transition).ACh_CBVRaw);

    end
end
% take average for each behavioral transition
    if isfield(data,'NREMtoREM')
        transitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
    end

    if ~isfield(data,'NREMtoREM')
        transitions = {'AWAKEtoNREM','NREMtoAWAKE'};
    end

for cc = 1:length(transitions)
    transition = transitions{1,cc};
    % data.(transition).meanEMG = mean(data.(transition).EMG,1);
    data.(transition).AChCBV_N_Exp = size(data.(transition).AChCBVRaw,1);                                      % Number of _ExperimentsE In Data Set
    data.(transition).AChCBV_Mean = mean(data.(transition).AChCBVRaw,1);                                   % Mean Of All Experiments At Each Value Of _x’
    data.(transition).AChCBV_SEM = std(data.(transition).AChCBVRaw,1)/sqrt(data.(transition).AChCBV_N_Exp);                              % Compute tStandard Error Of The Meand Of All Experiments At Each Value Of _x’
    data.(transition).AChCBV_CI95 = tinv([0.025 0.975], data.(transition).AChCBV_N_Exp-1);                    % Calculate 95% Probability Intervals Of t-Distribution
    data.(transition).AChCBV_yCI95 = bsxfun(@times, data.(transition).AChCBV_SEM, data.(transition).AChCBV_CI95(:));              % Calculate 95% Confidence Intervals Of All Experiments At Each Value Of _x’
    
    data.(transition).NECBV_N_Exp = size(data.(transition).NECBVRaw,1);                                      % Number of _ExperimentsE In Data Set
    data.(transition).NECBV_Mean = mean(data.(transition).NECBVRaw,1);                                   % Mean Of All Experiments At Each Value Of _x’
    data.(transition).NECBV_SEM = std(data.(transition).NECBVRaw,1)/sqrt(data.(transition).NECBV_N_Exp);                              % Compute tStandard Error Of The Meand Of All Experiments At Each Value Of _x’
    data.(transition).NECBV_CI95 = tinv([0.025 0.975], data.(transition).NECBV_N_Exp-1);                    % Calculate 95% Probability Intervals Of t-Distribution
    data.(transition).NECBV_yCI95 = bsxfun(@times, data.(transition).NECBV_SEM, data.(transition).NECBV_CI95(:));              % Calculate 95% Confidence Intervals Of All Experiments At Each Value Of _x’

    data.(transition).AChGFP_N_Exp = size(data.(transition).AChGFPRaw,1);                                      % Number of _ExperimentsE In Data Set
    data.(transition).AChGFP_Mean = mean(data.(transition).AChGFPRaw,1);                                   % Mean Of All Experiments At Each Value Of _x’
    data.(transition).AChGFP_SEM = std(data.(transition).AChGFPRaw,1)/sqrt(data.(transition).AChGFP_N_Exp);                              % Compute tStandard Error Of The Meand Of All Experiments At Each Value Of _x’
    data.(transition).AChGFP_CI95 = tinv([0.025 0.975], data.(transition).AChGFP_N_Exp-1);                    % Calculate 95% Probability Intervals Of t-Distribution
    data.(transition).AChGFP_yCI95 = bsxfun(@times, data.(transition).AChGFP_SEM, data.(transition).AChGFP_CI95(:));              % Calculate 95% Confidence Intervals Of All Experiments At Each Value Of _x’

    data.(transition).NEGFP_N_Exp = size(data.(transition).NEGFPRaw,1);                                      % Number of _ExperimentsE In Data Set
    data.(transition).NEGFP_Mean = mean(data.(transition).NEGFPRaw,1);                                   % Mean Of All Experiments At Each Value Of _x’
    data.(transition).NEGFP_SEM = std(data.(transition).NEGFPRaw,1)/sqrt(data.(transition).NEGFP_N_Exp);                              % Compute tStandard Error Of The Meand Of All Experiments At Each Value Of _x’
    data.(transition).NEGFP_CI95 = tinv([0.025 0.975], data.(transition).NEGFP_N_Exp-1);                    % Calculate 95% Probability Intervals Of t-Distribution
    data.(transition).NEGFP_yCI95 = bsxfun(@times, data.(transition).NEGFP_SEM, data.(transition).NEGFP_CI95(:));              % Calculate 95% Confidence Intervals Of All Experiments At Each Value Of _x’

    data.(transition).CBV_N_Exp = size(data.(transition).CBVRaw,1);                                      % Number of _ExperimentsE In Data Set
    data.(transition).CBV_Mean = mean(data.(transition).CBVRaw,1);                                   % Mean Of All Experiments At Each Value Of _x’
    data.(transition).CBV_SEM = std(data.(transition).CBVRaw,1)/sqrt(data.(transition).CBV_N_Exp);                              % Compute tStandard Error Of The Meand Of All Experiments At Each Value Of _x’
    data.(transition).CBV_CI95 = tinv([0.025 0.975], data.(transition).CBV_N_Exp-1);                    % Calculate 95% Probability Intervals Of t-Distribution
    data.(transition).CBV_yCI95 = bsxfun(@times, data.(transition).CBV_SEM, data.(transition).CBV_CI95(:));              % Calculate 95% Confidence Intervals Of All Experiments At Each Value Of _x’

    % data.(transition).mean_LH_Cort = mean(data.(transition).LH_Cort,3)*100;
end
T1 = -30 + (1/30):(1/30):30;
%% Plot CBV and GFP Transition with Cortical LFPs
summaryFigure_D = figure('Name','Sleep Transition');
%% Utility function
symmetric_ylim = @(data) [-1,1]*max(abs(data(:)));
%% --------- Precompute shared y-limits ---------
% Awake <-> NREM
CBV_lim_aw = symmetric_ylim([data.AWAKEtoNREM.CBV_Mean + data.AWAKEtoNREM.CBV_yCI95, ...
                             data.NREMtoAWAKE.CBV_Mean + data.NREMtoAWAKE.CBV_yCI95]);
NEACh_lim_aw = symmetric_ylim([data.AWAKEtoNREM.NEGFP_Mean + data.AWAKEtoNREM.NEGFP_yCI95, ...
                               data.AWAKEtoNREM.AChGFP_Mean + data.AWAKEtoNREM.AChGFP_yCI95, ...
                               data.NREMtoAWAKE.NEGFP_Mean + data.NREMtoAWAKE.NEGFP_yCI95, ...
                               data.NREMtoAWAKE.AChGFP_Mean + data.NREMtoAWAKE.AChGFP_yCI95]);

% NREM <-> REM
CBV_lim_rem = symmetric_ylim([data.NREMtoREM.CBV_Mean + data.NREMtoREM.CBV_yCI95, ...
                              data.REMtoAWAKE.CBV_Mean + data.REMtoAWAKE.CBV_yCI95]);
NEACh_lim_rem = symmetric_ylim([data.NREMtoREM.NEGFP_Mean + data.NREMtoREM.NEGFP_yCI95, ...
                                data.NREMtoREM.AChGFP_Mean + data.NREMtoREM.AChGFP_yCI95, ...
                                data.REMtoAWAKE.NEGFP_Mean + data.REMtoAWAKE.NEGFP_yCI95, ...
                                data.REMtoAWAKE.AChGFP_Mean + data.REMtoAWAKE.AChGFP_yCI95]);
%% -------- Subplots --------
cbvColor = [0.6350 0.0780 0.1840];
neColor  = [0.4660 0.6740 0.1880];
achColor = [0 0.4470 0.7410];

% (1,1) Awake→NREM
ax1 = subplot(2,2,1);
plotTransition(ax1,T1,data.AWAKEtoNREM,'Awake to NREM',cbvColor,neColor,achColor, ...
               CBV_lim_aw,NEACh_lim_aw,{[0 0 0],[0.3216 0.7373 0.9216]},true,0);

% (1,2) NREM→Awake
ax2 = subplot(2,2,2);
plotTransition(ax2,T1,data.NREMtoAWAKE,'NREM to Awake',cbvColor,neColor,achColor, ...
               CBV_lim_aw,NEACh_lim_aw,{[0.3216 0.7373 0.9216],[0 0 0]},true,1);

% (2,1) NREM→REM
if isfield(data,'NREMtoREM')
    ax3 = subplot(2,2,3);
    plotTransition(ax3,T1,data.NREMtoREM,'NREM to REM',cbvColor,neColor,achColor, ...
                   CBV_lim_rem,NEACh_lim_rem,{[0.3216 0.7373 0.9216],[0.9176 0.1412 0.1529]},true,0);
end

% (2,2) REM→Awake
if isfield(data,'REMtoAWAKE')
    ax4 = subplot(2,2,4);
    plotTransition(ax4,T1,data.REMtoAWAKE,'REM to Awake',cbvColor,neColor,achColor, ...
                   CBV_lim_rem,NEACh_lim_rem,{[0.9176 0.1412 0.1529],[0 0 0]},true,1);
end
%% save figure(s)
if strcmp(saveFigs,'y') == true
    if firstHrs == "false"
        dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    elseif firstHrs == "true"
        dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];
    end
    if ~exist(dirpath,'dir')
        mkdir(dirpath);
    end
    savefig(summaryFigure_D,[dirpath ManipulationType '_Transition_CBV_ACh_NE']);
    set(summaryFigure_D,'Renderer','painters','PaperPositionMode','auto');  % force vector renderer
    print('-painters','-dpdf','-fillpage',[dirpath ManipulationType '_Transition_CBV_ACh_NE'])
end

close
end
%% -------- Helper: plot one transition --------
function plotTransition(ax, T1, dat, condName, cbvColor, neColor, achColor, ...
                        CBV_lim, NEACh_lim, transColors, legendFlag, posFlag)

    axes(ax); hold on
    Tmax = 30;

    % --- CBV (yyaxis left) ---
    yyaxis left
    pc = plot(T1,dat.CBV_Mean,'-','color',cbvColor,'LineWidth',2);
    kn = dat.CBV_Mean + dat.CBV_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], cbvColor, ...
        'FaceColor',cbvColor,'EdgeColor','none','FaceAlpha',0.2);
    ylabel('\DeltaF/F CBV (%)')
    
    % Instead of symmetric, use data-driven min/max for CBV
    cbv_min = min(kn(:));
    cbv_max = max(kn(:));
    ylim([cbv_min cbv_max])
    ax.YAxis(1).Color = cbvColor;

    % --- NE & ACh (yyaxis right) ---
    yyaxis right
    pn = plot(T1,dat.NEGFP_Mean,'-','color',neColor,'LineWidth',2);
    kn = dat.NEGFP_Mean + dat.NEGFP_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], neColor, ...
        'FaceColor',neColor,'EdgeColor','none','FaceAlpha',0.2,'HandleVisibility','off');

    pa = plot(T1,dat.AChGFP_Mean,'-','color',achColor,'LineWidth',2);
    kn = dat.AChGFP_Mean + dat.AChGFP_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], achColor, ...
        'FaceColor',achColor,'EdgeColor','none','FaceAlpha',0.2,'HandleVisibility','off');

    ylabel('\DeltaF/F NE/ACh (%)')
    ylim(NEACh_lim)        % symmetric ± for NE/ACh
    ax.YAxis(2).Color = neColor;

    % ---- Align 0 between axes ----
    yyaxis left
    yl_left = ylim;  % current CBV
    yyaxis right
    yl_right = ylim; % current NE/ACh

    % Find relative zero position in each axis
    frac_left  = (0 - yl_left(1))  / diff(yl_left);
    frac_right = (0 - yl_right(1)) / diff(yl_right);

    % Adjust CBV ylim so its 0 matches NE/ACh 0
    if abs(frac_left - frac_right) > 1e-6
        target_span = diff(yl_left) * (frac_right/frac_left);
        new_min = 0 - frac_right * target_span;
        new_max = 0 + (1-frac_right) * target_span;
        yyaxis left
        ylim([new_min new_max])
    end

    % ---- X axis & title ----
    xlim([-Tmax Tmax])
    xlabel('Time (s)')
    title(condName)
    axis square

    % --- Transition color bar ---
    yyaxis left
    yl = ylim; y_min = yl(1); y_max = yl(2);
    bar_height = 0.05*(y_max - y_min);
    y_bottom = y_max + bar_height;
    y_top    = y_max + 2*bar_height;

    x1 = [-Tmax, 0, 0, -Tmax];
    y1 = [y_bottom, y_bottom, y_top, y_top];
    patch(x1,y1,transColors{1},'EdgeColor','none', ...
          'HandleVisibility','off','PickableParts','none');

    x2 = [0, Tmax, Tmax, 0];
    y2 = [y_bottom, y_bottom, y_top, y_top];
    patch(x2,y2,transColors{2},'EdgeColor','none', ...
          'HandleVisibility','off','PickableParts','none');

    % extend ylim so bar fits
    ylim([y_min y_top])

    % --- Legend ---
    if legendFlag
        if posFlag == 0
            L = legend([pn,pa,pc],'NE','ACh','CBV','Location','southwest');
        else
            L = legend([pn,pa,pc],'NE','ACh','CBV','Location','southeast');
        end
        legend('boxoff');
        set(L,'AutoUpdate','off');
    end
end


