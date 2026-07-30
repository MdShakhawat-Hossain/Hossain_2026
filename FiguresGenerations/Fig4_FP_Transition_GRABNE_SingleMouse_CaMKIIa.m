function [AnalysisResults] = Fig4_FP_Transition_GRABNE_SingleMouse_CaMKIIa(rootFolder,saveFigs,delim,AnalysisResults,firstHrs,FPanimalIDs)
%________________________________________________________________________________________________________________________
% Written by Kevin L. Turner
% The Pennsylvania State University, Dept. of Biomedical Engineering
% https://github.com/KL-Turner
%
% Purpose: Generate figure panel 4 for Turner_Gheres_Proctor_Drew
%________________________________________________________________________________________________________________________

%%
FP_animalIDs_CBV = FPanimalIDs;%{'NEACh036','NEACh037','NEACh059','NEACh061','NEACh065','NEACh066'};
FP_animalIDs_GFP = FPanimalIDs;%{'NEACh066','NEACh057','NEACh059','NEACh061','NEACh065'};%,}; % 'NEACh057',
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
    if transitionsCount > 0 % there is REM transitions
        transitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
    end
    
    if transitionsCount == 0 % there is no REM transitions
        transitions = {'AWAKEtoNREM','NREMtoAWAKE'};
    end
%% mean transitions between each arousal-state
% CBV
% cd through each animal's directory and extract the appropriate analysis results
for aa = 1:length(FP_animalIDs_CBV)
    animalID = FP_animalIDs_CBV{1,aa};
    
    if isfield(AnalysisResults.(animalID).Transitions,'NREMtoREM')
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
        % data.(transition).AChGFPRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).GRAB_AChRaw;
        
        data.(transition).NECBVRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).NE_CBVRaw;
        % data.(transition).NEGFPRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).GRAB_NERaw;

        data.(transition).CBVRaw(DataLength2+1:DataLength2+MatLength2,:) = cat(1,AnalysisResults.(animalID).Transitions.(transition).NE_CBVRaw,AnalysisResults.(animalID).Transitions.(transition).ACh_CBVRaw);
        % data.(transition).GFPRaw(DataLength2+1:DataLength2+MatLength2,:) = cat(1,AnalysisResults.(animalID).Transitions.(transition).GRAB_NERaw,AnalysisResults.(animalID).Transitions.(transition).GRAB_AChRaw);
    end
end
%% GFP
for aa = 1:length(FP_animalIDs_GFP)
    animalID = FP_animalIDs_GFP{1,aa};
    
    if isfield(AnalysisResults.(animalID).Transitions,'NREMtoREM')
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

        % data.(transition).AChCBVRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).ACh_CBVRaw;
        data.(transition).AChGFPRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).GRAB_AChRaw;
        
        % data.(transition).NECBVRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).NE_CBVRaw;
        data.(transition).NEGFPRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Transitions.(transition).GRAB_NERaw;

        % data.(transition).CBVRaw(DataLength2+1:DataLength2+MatLength2,:) = cat(1,AnalysisResults.(animalID).Transitions.(transition).NE_CBVRaw,AnalysisResults.(animalID).Transitions.(transition).ACh_CBVRaw);
        data.(transition).GFPRaw(DataLength2+1:DataLength2+MatLength2,:) = cat(1,AnalysisResults.(animalID).Transitions.(transition).GRAB_NERaw,AnalysisResults.(animalID).Transitions.(transition).GRAB_AChRaw);
    end
end
%% take average for each behavioral transition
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

    data.(transition).GFP_N_Exp = size(data.(transition).GFPRaw,1);                                      % Number of _ExperimentsE In Data Set
    data.(transition).GFP_Mean = mean(data.(transition).GFPRaw,1);                                   % Mean Of All Experiments At Each Value Of _x’
    data.(transition).GFP_SEM = std(data.(transition).GFPRaw,1)/sqrt(data.(transition).GFP_N_Exp);                              % Compute tStandard Error Of The Meand Of All Experiments At Each Value Of _x’
    data.(transition).GFP_CI95 = tinv([0.025 0.975], data.(transition).GFP_N_Exp-1);                    % Calculate 95% Probability Intervals Of t-Distribution
    data.(transition).GFP_yCI95 = bsxfun(@times, data.(transition).GFP_SEM, data.(transition).GFP_CI95(:));              % Calculate 95% Confidence Intervals Of All Experiments At Each Value Of _x’

    % data.(transition).mean_LH_Cort = mean(data.(transition).LH_Cort,3)*100;
end
T1 = -30 + (1/30):(1/30):30;
%% Plot average CBV and CaMKIIa GCaMP Changes

%% Fig. 4 Plot CBV and GFP Transition with Cortical LFPs
summaryFigure_D = figure('Name','Fig4 GFP vs CBV');
sgtitle('Blood Volume and Neuromodulators Transition')
%% Awake to NREM
    ax1 = subplot(2,2,1);
    
    p1 = plot(T1,data.AWAKEtoNREM.CBV_Mean,'-','color','red','LineWidth',2);
    hold on
    kn =  data.AWAKEtoNREM.CBV_Mean + data.AWAKEtoNREM.CBV_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], 'red','FaceColor','red','EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    
    ylabel({'\DeltaF/F (%)'})
    ylim([-0.3 0.3])
    % yticks([-0.4 -0.2 0 0.2 0.4 0.5])
        
    yyaxis right
    p2 =  plot(T1,data.AWAKEtoNREM.GFP_Mean,'-','color',[0 .5 0],'LineWidth',2);
    hold on
    NEn =  data.AWAKEtoNREM.GFP_Mean+ data.AWAKEtoNREM.GFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0 .5 0],'FaceColor',[0 .5 0],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    ylim([-2 2])
    % yticks(-4:1:4)
    xline(0);
        
    ylabel({'\DeltaF/F (%)'})
    xlabel({'Time (s)'})
        
    legend([p1,p2],'CBV','CaMKIIa','Location','northeast','FontSize',5)
    xlim([-30,30])
    title('Awake to NREM')
    % set(gca,'box','off')
    ax1.YAxis(1).Color = 'r';
    ax1.YAxis(2).Color = [0 .5 0];
    axis square
%% NREM to Awake
    ax2 = subplot(2,2,2);
    
    p1 = plot(T1,data.NREMtoAWAKE.CBV_Mean,'-','color','red','LineWidth',2);
    hold on
    kn =  data.NREMtoAWAKE.CBV_Mean + data.NREMtoAWAKE.CBV_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], 'red','FaceColor','red','EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);
  
    ylabel({'\DeltaF/F (%)'})
    ylim([-0.3 0.3])
    % yticks([-0.4 -0.2 0 0.2 0.4 0.5])
        
    yyaxis right
    p2 =  plot(T1,data.NREMtoAWAKE.GFP_Mean,'-','color',[0 .5 0],'LineWidth',2);
    hold on
    NEn =  data.NREMtoAWAKE.GFP_Mean+ data.NREMtoAWAKE.GFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0 .5 0],'FaceColor',[0 .5 0],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    ylim([-2 2])
    xline(0);
        
    ylabel({'\DeltaF/F (%)'})
    xlabel({'Time (s)'})

    xlim([-30,30])
    title('NREM to Awake')
    % set(gca,'box','off')
    ax2.YAxis(1).Color = 'r';
    ax2.YAxis(2).Color = [0 .5 0];
    axis square
%% if REM transitions are available plot those data
%% NREM to REM
if isfield(data,'NREMtoREM')
    
    ax3 = subplot(2,2,3);

    p1 = plot(T1,data.NREMtoREM.CBV_Mean,'-','color','red','LineWidth',2);
    hold on
    kn =  data.NREMtoREM.CBV_Mean + data.NREMtoREM.CBV_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], 'red','FaceColor','red','EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);
    
    ylabel({'\DeltaF/F (%)'})
    ylim([-0.75 0.75])
    % yticks([-0.4 -0.2 0 0.2 0.4 0  1 1.2 1.5])
        
    yyaxis right
    p2 =  plot(T1,data.NREMtoREM.GFP_Mean,'-','color',[0 .5 0],'LineWidth',2);
    hold on
    NEn =  data.NREMtoREM.GFP_Mean+ data.NREMtoREM.GFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0 .5 0],'FaceColor',[0 .5 0],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    ylim([-2 2])
    % yticks(-3:1:3)
    xline(0);
        
    ylabel({'\DeltaF/F (%)'})
    xlabel({'Time (s)'})

    xlim([-30,30])
    title('NREM to REM')
    % set(gca,'box','off')
    ax3.YAxis(1).Color = 'r';
    ax3.YAxis(2).Color = [0 .5 0];
    axis square
end
%% REM to Awake
if isfield(data,'REMtoAWAKE')
    
    ax4 = subplot(2,2,4);

    p1 = plot(T1,data.REMtoAWAKE.CBV_Mean,'-','color','red','LineWidth',2);
    hold on
    kn =  data.REMtoAWAKE.CBV_Mean + data.REMtoAWAKE.CBV_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], 'red','FaceColor','red','EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    
    ylabel({'\DeltaF/F (%)'})
    ylim([-0.5 1.5])
    % yticks(-0.:.2:1)
        
    yyaxis right
    p2 =  plot(T1,data.REMtoAWAKE.GFP_Mean,'-','color',[0 .5 0],'LineWidth',2);
    hold on
    NEn =  data.REMtoAWAKE.GFP_Mean+ data.REMtoAWAKE.GFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0 .5 0],'FaceColor',[0 .5 0],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    ylim([-2 2])
    % yticks(-3:1:3)
    xline(0);
        
    ylabel({'\DeltaF/F (%)'})
    xlabel({'Time (s)'})

    xlim([-30,30])
    title('REM to Awake')
    % set(gca,'box','off')
    ax4.YAxis(1).Color = 'r';
    ax4.YAxis(2).Color = [0 .5 0];
    axis square
end

%%
%{
%% Fig. 4 Plot CBV and GFP Transition with Cortical LFPs
summaryFigure_D = figure('Name','Fig4 GFP vs CBV');
sgtitle('Blood Volume and Neuromodulators Transition')
%% Awake to NREM

% Blood Volume and NE, ACh
    ax1 = subplot(2,2,1);
    p1 = plot(T1,data.AWAKEtoNREM.AChCBV_Mean,'-','color',[0.8500 0.3250 0.0980],'LineWidth',2);
    kn =  data.AWAKEtoNREM.AChCBV_Mean + data.AWAKEtoNREM.AChCBV_yCI95;

    hold on
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], [0.8500 0.3250 0.0980],'FaceColor',[0.8500 0.3250 0.0980],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);    ylabel({'\DeltaF/F (%)'})
    % 
    p4 = plot(T1,data.AWAKEtoNREM.NECBV_Mean,'-','color',[0.6350 0.0780 0.1840],'LineWidth',2);
    hold on
    kn =  data.AWAKEtoNREM.NECBV_Mean + data.AWAKEtoNREM.NECBV_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], [0.6350 0.0780 0.1840],'FaceColor',[0.6350 0.0780 0.1840],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    ylabel({'\DeltaF/F (%)'})
    
    % pC = plot(T1,data.AWAKEtoNREM.CBV_Mean,'-','color','red','LineWidth',2);
    % hold on
    % kn =  data.AWAKEtoNREM.CBV_Mean + data.AWAKEtoNREM.CBV_yCI95;
    % patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], 'red','FaceColor','red','EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    % plot(T1,data.AWAKEtoNREM.CBV_Mean + data.AWAKEtoNREM.CBV_yCI95,'-','color','red','LineWidth',0.1);
    
    ylabel({'\DeltaF/F (%)'})
    ylim([-0.4 0.4])
    yticks(-0.4:.2:.4)
        
    yyaxis right
    p2 =  plot(T1,data.AWAKEtoNREM.NEGFP_Mean,'-','color',[0.4660 0.6740 0.1880],'LineWidth',2);
    hold on
    NEn =  data.AWAKEtoNREM.NEGFP_Mean+ data.AWAKEtoNREM.NEGFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0.4660 0.6740 0.1880],'FaceColor',[0.4660 0.6740 0.1880],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    p3 =  plot(T1,data.AWAKEtoNREM.AChGFP_Mean,'-','color',[0 0.4470 0.7410],'LineWidth',2);
    hold on
    NEn =  data.AWAKEtoNREM.AChGFP_Mean+ data.AWAKEtoNREM.AChGFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0 0.4470 0.7410],'FaceColor',[0 0.4470 0.7410],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    ylim([-2 2])
    yticks(-4:1:4)
    xline(0);
        
    ylabel({'\DeltaF/F (%)'})
    xlabel({'Time (s)'})
        
    legend([p1,p4,p3,p2],'CBV LH','CBV RH','CaMKIIa LH','CaMKIIa RH','Location','northeast','FontSize',5)
    xlim([-30,30])
    title('Awake to NREM')
    set(gca,'box','off')
    ax1.YAxis(1).Color = [0.6350 0.0780 0.1840];
    ax1.YAxis(2).Color = [0.4660 0.6740 0.1880];
    axis square
%% NREM to Awake
    ax2 = subplot(2,2,2);

    p1 = plot(T1,data.NREMtoAWAKE.AChCBV_Mean,'-','color',[0.8500 0.3250 0.0980],'LineWidth',2);
    kn =  data.NREMtoAWAKE.AChCBV_Mean + data.NREMtoAWAKE.AChCBV_yCI95;

    hold on
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], [0.8500 0.3250 0.0980],'FaceColor',[0.8500 0.3250 0.0980],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);    ylabel({'\DeltaF/F (%)'})
    % 
    p4 = plot(T1,data.NREMtoAWAKE.NECBV_Mean,'-','color',[0.6350 0.0780 0.1840],'LineWidth',2);
    hold on
    kn =  data.NREMtoAWAKE.NECBV_Mean + data.NREMtoAWAKE.NECBV_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], [0.6350 0.0780 0.1840],'FaceColor',[0.6350 0.0780 0.1840],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    ylabel({'\DeltaF/F (%)'})
    
    % pC = plot(T1,data.NREMtoAWAKE.CBV_Mean,'-','color','red','LineWidth',2);
    % hold on
    % kn =  data.NREMtoAWAKE.CBV_Mean + data.NREMtoAWAKE.CBV_yCI95;
    % patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], 'red','FaceColor','red','EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    % plot(T1,data.NREMtoAWAKE.CBV_Mean + data.NREMtoAWAKE.CBV_yCI95,'-','color','red','LineWidth',0.1);
    
    ylabel({'\DeltaF/F (%)'})
    ylim([-0.4 0.4])
    yticks(-0.4:.2:.4)
        
    yyaxis right
    p2 =  plot(T1,data.NREMtoAWAKE.NEGFP_Mean,'-','color',[0.4660 0.6740 0.1880],'LineWidth',2);
    hold on
    NEn =  data.NREMtoAWAKE.NEGFP_Mean+ data.NREMtoAWAKE.NEGFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0.4660 0.6740 0.1880],'FaceColor',[0.4660 0.6740 0.1880],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    p3 =  plot(T1,data.NREMtoAWAKE.AChGFP_Mean,'-','color',[0 0.4470 0.7410],'LineWidth',2);
    hold on
    NEn =  data.NREMtoAWAKE.AChGFP_Mean+ data.NREMtoAWAKE.AChGFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0 0.4470 0.7410],'FaceColor',[0 0.4470 0.7410],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);
    ylim([-2 2])
    yticks(-4:1:4)
    xline(0);
        
    ylabel({'\DeltaF/F (%)'})
    xlabel({'Time (s)'})

    % pq = plot(T1,data.NREMtoAWAKE.AChGFP_Mean - data.NREMtoAWAKE.NEGFP_Mean,'-','color',[0 0.2 0.1],'LineWidth',2);
        
    % legend([p2,p3,pC],'NE','ACh','CBV','Location','northeast','FontSize',5)
        % legend([p1,p4,p2,p3,pq,pC],'CBV LH','CBV RH','NE','ACh','ACh-NE','CBV','Location','northeast','FontSize',5)
    xlim([-30,30])
    title('NREM to Awake')
    set(gca,'box','off')
    ax2.YAxis(1).Color = [0.6350 0.0780 0.1840];
    ax2.YAxis(2).Color = [0.4660 0.6740 0.1880];
    axis square
%% if REM transitions are available plot those data
if isfield(data,'NREMtoREM')
    % NREM to REM
    
    % Blood Volume and NE, ACh
    ax3 = subplot(2,2,3);
    p1 = plot(T1,data.NREMtoREM.AChCBV_Mean,'-','color',[0.8500 0.3250 0.0980],'LineWidth',2);
    kn =  data.NREMtoREM.AChCBV_Mean + data.NREMtoREM.AChCBV_yCI95;

    hold on
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], [0.8500 0.3250 0.0980],'FaceColor',[0.8500 0.3250 0.0980],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);    ylabel({'\DeltaF/F (%)'})
    % 
    p4 = plot(T1,data.NREMtoREM.NECBV_Mean,'-','color',[0.6350 0.0780 0.1840],'LineWidth',2);
    hold on
    kn =  data.NREMtoREM.NECBV_Mean + data.NREMtoREM.NECBV_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], [0.6350 0.0780 0.1840],'FaceColor',[0.6350 0.0780 0.1840],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    ylabel({'\DeltaF/F (%)'})
    
    % pC = plot(T1,data.NREMtoREM.CBV_Mean,'-','color','red','LineWidth',2);
    % hold on
    % kn =  data.NREMtoREM.CBV_Mean + data.NREMtoREM.CBV_yCI95;
    % patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], 'red','FaceColor','red','EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    % plot(T1,data.NREMtoREM.CBV_Mean + data.NREMtoREM.CBV_yCI95,'-','color','red','LineWidth',0.1);
    
    ylabel({'\DeltaF/F (%)'})
    ylim([-0.4 0.6])
    yticks(-.5:.5:1)
        
    yyaxis right
    p2 =  plot(T1,data.NREMtoREM.NEGFP_Mean,'-','color',[0.4660 0.6740 0.1880],'LineWidth',2);
    hold on
    NEn =  data.NREMtoREM.NEGFP_Mean+ data.NREMtoREM.NEGFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0.4660 0.6740 0.1880],'FaceColor',[0.4660 0.6740 0.1880],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    p3 =  plot(T1,data.NREMtoREM.AChGFP_Mean,'-','color',[0 0.4470 0.7410],'LineWidth',2);
    hold on
    NEn =  data.NREMtoREM.AChGFP_Mean+ data.NREMtoREM.AChGFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0 0.4470 0.7410],'FaceColor',[0 0.4470 0.7410],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);
    ylim([-2 2])
    yticks(-4:1:4)
    xline(0);
        
    ylabel({'\DeltaF/F (%)'})
    xlabel({'Time (s)'})
    % pq = plot(T1,data.NREMtoREM.AChGFP_Mean - data.NREMtoREM.NEGFP_Mean,'-','color',[0 0.2 0.1],'LineWidth',2);
        
    % legend([p2,p3,pC],'NE','ACh','CBV','Location','northeast','FontSize',5)
        % legend([p1,p4,p2,p3,pq,pC],'CBV LH','CBV RH','NE','ACh','ACh-NE','CBV','Location','northeast','FontSize',5)
    xlim([-30,30])
    title('NREM to REM')
    set(gca,'box','off')
    ax3.YAxis(1).Color = [0.6350 0.0780 0.1840];
    ax3.YAxis(2).Color = [0.4660 0.6740 0.1880];
    axis square
    % px =  plot(T1,data.NREMtoREM.AChGFP_Mean - data.NREMtoREM.NEGFP_Mean,'-','color',[0 0.2 0.1],'LineWidth',2);
end
if isfield(data,'REMtoAWAKE')
    %% REM to Awake
    ax4 = subplot(2,2,4);
    
    p1 = plot(T1,data.REMtoAWAKE.AChCBV_Mean,'-','color',[0.8500 0.3250 0.0980],'LineWidth',2);
    kn =  data.REMtoAWAKE.AChCBV_Mean + data.REMtoAWAKE.AChCBV_yCI95;

    hold on
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], [0.8500 0.3250 0.0980],'FaceColor',[0.8500 0.3250 0.0980],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);    ylabel({'\DeltaF/F (%)'})
    % 
    p4 = plot(T1,data.REMtoAWAKE.NECBV_Mean,'-','color',[0.6350 0.0780 0.1840],'LineWidth',2);
    hold on
    kn =  data.REMtoAWAKE.NECBV_Mean + data.REMtoAWAKE.NECBV_yCI95;
    patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], [0.6350 0.0780 0.1840],'FaceColor',[0.6350 0.0780 0.1840],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    ylabel({'\DeltaF/F (%)'})
    
    % pC = plot(T1,data.REMtoAWAKE.CBV_Mean,'-','color','red','LineWidth',2);
    % hold on
    % kn =  data.REMtoAWAKE.CBV_Mean + data.REMtoAWAKE.CBV_yCI95;
    % patch([T1 fliplr(T1)], [kn(1,:) fliplr(kn(2,:))], 'red','FaceColor','red','EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    % plot(T1,data.REMtoAWAKE.CBV_Mean + data.REMtoAWAKE.CBV_yCI95,'-','color','red','LineWidth',0.1);
    
    ylabel({'\DeltaF/F (%)'})
    ylim([-0.4 0.6])
    yticks(-.5:.5:1)
        
    yyaxis right
    p2 =  plot(T1,data.REMtoAWAKE.NEGFP_Mean,'-','color',[0.4660 0.6740 0.1880],'LineWidth',2);
    hold on
    NEn =  data.REMtoAWAKE.NEGFP_Mean+ data.REMtoAWAKE.NEGFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0.4660 0.6740 0.1880],'FaceColor',[0.4660 0.6740 0.1880],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

    p3 =  plot(T1,data.REMtoAWAKE.AChGFP_Mean,'-','color',[0 0.4470 0.7410],'LineWidth',2);
    hold on
    NEn =  data.REMtoAWAKE.AChGFP_Mean+ data.REMtoAWAKE.AChGFP_yCI95;
    patch([T1 fliplr(T1)], [NEn(1,:) fliplr(NEn(2,:))],[0 0.4470 0.7410],'FaceColor',[0 0.4470 0.7410],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);
    ylim([-2 2])
    yticks(-4:1:4)
    xline(0);
        
    ylabel({'\DeltaF/F (%)'})
    xlabel({'Time (s)'})
    % pq = plot(T1,data.REMtoAWAKE.AChGFP_Mean - data.REMtoAWAKE.NEGFP_Mean,'-','color',[0 0.2 0.1],'LineWidth',2);
        
    % legend([p2,p3,pC],'NE','ACh','CBV','Location','northeast','FontSize',5)
        % legend([p1,p4,p2,p3,pq,pC],'CBV LH','CBV RH','NE','ACh','ACh-NE','CBV','Location','northeast','FontSize',5)
    xlim([-30,30])
    title('REM to Awake')
    set(gca,'box','off')
    ax4.YAxis(1).Color = [0.6350 0.0780 0.1840];
    ax4.YAxis(2).Color = [0.4660 0.6740 0.1880];
    axis square
end
    %}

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
    savefig(summaryFigure_D,[dirpath ManipulationType '_Transition_CBV_vs_GFP_Sleep_CI_CaMKIIa']);
    set(summaryFigure_D,'PaperPositionMode','auto');
    print('-painters','-dpdf','-fillpage',[dirpath ManipulationType '_Transition_CBV_vs_GFP_Sleep_CI_CaMKIIa'])
end
close

end
