function [AnalysisResults] = Fig1_S2_Stim_GRABNE_Response_CI(rootFolder,saveFigs,delim,AnalysisResults,firstHrs,FPanimalIDs)
%________________________________________________________________________________________________________________________
% Written by Kevin L. Turner
% The Pennsylvania State University, Dept. of Biomedical Engineering
% https://github.com/KL-Turner
%
% Purpose: Generate figure panel 1-S2 for Turner_Gheres_Proctor_Drew
%________________________________________________________________________________________________________________________
% load('S:\NEACh\AnalysisResults_firstHrs.mat');
% AnalysisResults = AnalysisResults_firstHrs;
FigInital = strfind(rootFolder,'\');
ManipulationType = rootFolder(FigInital(end)+1:end);

% ---------- Legend label logic (GFP only), CBV is pooled here ----------
if contains(rootFolder,'CaMK','IgnoreCase',true)
    labGFP_ACh = 'CaMKIIa LH';  % P_ACh
    labGFP_NE  = 'CaMKIIa RH';  % P_NE
elseif contains(rootFolder,'NEACh','IgnoreCase',true)
    labGFP_ACh = 'ACh';         % P_ACh
    labGFP_NE  = 'NE';          % P_NE
else
    labGFP_ACh = 'ACh';
    labGFP_NE  = 'NE';
end
labCBV = 'CBV';  % pooled CBV in this figure

%% set-up and process data
solenoidNames = {'LPadSol','RPadSol','AudSol'};
compDataTypes = {'Ipsi','Contra','Auditory'};
% cd through each animal's directory and extract the appropriate analysis results
for aa = 1:length(FPanimalIDs)
    animalID = FPanimalIDs{1,aa};
    for dd = 1:length(solenoidNames)
        solenoidName = solenoidNames{1,dd};
        % mean
        data.P_NE.(solenoidName).CBV(:,aa) = AnalysisResults.(animalID).Stim.(solenoidName).CBV.P_NE.Mean;
        data.P_ACh.(solenoidName).CBV(:,aa) = AnalysisResults.(animalID).Stim.(solenoidName).CBV.P_ACh.Mean;
        data.P_NE.(solenoidName).GFP(:,aa) = AnalysisResults.(animalID).Stim.(solenoidName).GFP.P_NE.Mean;
        data.P_ACh.(solenoidName).GFP(:,aa) = AnalysisResults.(animalID).Stim.(solenoidName).GFP.P_ACh.Mean;
        % std
        data.P_NE.(solenoidName).CBV_std(:,aa) = AnalysisResults.(animalID).Stim.(solenoidName).CBV.P_NE.StD;
        data.P_ACh.(solenoidName).CBV_std(:,aa) = AnalysisResults.(animalID).Stim.(solenoidName).CBV.P_ACh.StD;
        data.P_NE.(solenoidName).GFP_std(:,aa) = AnalysisResults.(animalID).Stim.(solenoidName).GFP.P_NE.StD;
        data.P_ACh.(solenoidName).GFP_std(:,aa) = AnalysisResults.(animalID).Stim.(solenoidName).GFP.P_ACh.StD;

        data.P_ACh.(solenoidName).timeVector(:,aa) = AnalysisResults.(animalID).Stim.(solenoidName).timeVector;
    end
end

for aa = 1:length(FPanimalIDs)
    animalID = FPanimalIDs{1,aa};
    for dd = 1:length(solenoidNames)
        solenoidName = solenoidNames{1,dd};
        % the size of the matrix
        MatLength = size(AnalysisResults.(animalID).Stim.(solenoidName).CBV.P_NE.Raw,1);
        if aa == 1
            DataLength = 0;
        else
            DataLength = size(data.P_NE.(solenoidName).CBVRaw,2);
        end
        % use Zeroed trials
        data.P_NE.(solenoidName).CBVRaw(DataLength+1:DataLength+MatLength,:)  = AnalysisResults.(animalID).Stim.(solenoidName).CBV.P_NE.Zeroed;
        data.P_ACh.(solenoidName).CBVRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Stim.(solenoidName).CBV.P_ACh.Zeroed;
        data.P_NE.(solenoidName).GFPRaw(DataLength+1:DataLength+MatLength,:)  = AnalysisResults.(animalID).Stim.(solenoidName).GFP.P_NE.Zeroed;
        data.P_ACh.(solenoidName).GFPRaw(DataLength+1:DataLength+MatLength,:) = AnalysisResults.(animalID).Stim.(solenoidName).GFP.P_ACh.Zeroed;
    end
end

% concatenate the data from the contra and ipsi data
% Contra
data.Contra.P_AChCBV = data.P_ACh.RPadSol.CBV;
data.Contra.P_AChGFP = data.P_ACh.RPadSol.GFP;
data.Contra.P_NECBV  = data.P_NE.LPadSol.CBV;
data.Contra.P_NEGFP  = data.P_NE.LPadSol.GFP;

data.Contra.P_AChCBV_std = data.P_ACh.RPadSol.CBV_std;
data.Contra.P_AChGFP_std = data.P_ACh.RPadSol.GFP_std;
data.Contra.P_NECBV_std  = data.P_NE.LPadSol.CBV_std;
data.Contra.P_NEGFP_std  = data.P_NE.LPadSol.GFP_std;
data.Contra.timeVector   = data.P_ACh.LPadSol.timeVector;

% Ipsi
data.Ipsi.P_AChCBV_std = data.P_ACh.LPadSol.CBV_std; 
data.Ipsi.P_AChGFP_std = data.P_ACh.LPadSol.GFP_std;
data.Ipsi.P_NECBV_std  = data.P_NE.RPadSol.CBV_std;
data.Ipsi.P_NEGFP_std  = data.P_NE.RPadSol.GFP_std; 

data.Ipsi.P_AChCBV = data.P_ACh.LPadSol.CBV; 
data.Ipsi.P_AChGFP = data.P_ACh.LPadSol.GFP;
data.Ipsi.P_NECBV  = data.P_NE.RPadSol.CBV;
data.Ipsi.P_NEGFP  = data.P_NE.RPadSol.GFP; 
data.Ipsi.timeVector = data.P_ACh.RPadSol.timeVector;

% Auditory
data.Auditory.P_NECBV  = data.P_NE.AudSol.CBV;
data.Auditory.P_AChCBV = data.P_ACh.AudSol.CBV;
data.Auditory.P_NEGFP  = data.P_NE.AudSol.GFP;
data.Auditory.P_AChGFP = data.P_ACh.AudSol.GFP;

data.Auditory.P_NECBV_std  = data.P_NE.AudSol.CBV_std;
data.Auditory.P_AChCBV_std = data.P_ACh.AudSol.CBV_std;
data.Auditory.P_NEGFP_std  = data.P_NE.AudSol.GFP_std;
data.Auditory.P_AChGFP_std = data.P_ACh.AudSol.GFP_std;
data.Auditory.timeVector   = data.P_ACh.AudSol.timeVector;

% take the averages of each field through the proper dimension
for ff = 1:length(compDataTypes)
    compDataType = compDataTypes{1,ff};
    data.(compDataType).P_AChmean_CBV = mean(data.(compDataType).P_AChCBV,2);
    data.(compDataType).P_AChstd_CBV  = std(data.(compDataType).P_AChCBV,0,2);

    data.(compDataType).P_NEmean_CBV = mean(data.(compDataType).P_NECBV,2);
    data.(compDataType).P_NEstd_CBV  = std(data.(compDataType).P_NECBV,0,2);

    data.(compDataType).P_AChmean_GFP = mean(data.(compDataType).P_AChGFP,2);
    data.(compDataType).P_AChstd_GFP  = std(data.(compDataType).P_AChGFP,0,2);

    data.(compDataType).P_NEmean_GFP = mean(data.(compDataType).P_NEGFP,2);
    data.(compDataType).P_NEstd_GFP  = std(data.(compDataType).P_NEGFP,0,2);

    data.(compDataType).P_AChmean_CBV_std = mean(data.(compDataType).P_AChCBV_std,2);
    data.(compDataType).P_NEmean_CBV_std  = mean(data.(compDataType).P_NECBV_std,2);

    data.(compDataType).P_AChmean_GFP_std = mean(data.(compDataType).P_AChGFP_std,2);
    data.(compDataType).P_NEmean_GFP_std  = mean(data.(compDataType).P_NEGFP_std,2);

    data.(compDataType).mean_timeVector = mean(data.(compDataType).timeVector,2);
end

%% raw data
% Contra
data.Contra.P_AChCBVRaw = data.P_ACh.RPadSol.CBVRaw;
data.Contra.P_AChGFPRaw = data.P_ACh.RPadSol.GFPRaw;
data.Contra.P_NECBVRaw  = data.P_NE.LPadSol.CBVRaw;
data.Contra.P_NEGFPRaw  = data.P_NE.LPadSol.GFPRaw;

% Ipsi
data.Ipsi.P_AChCBVRaw = data.P_ACh.LPadSol.CBVRaw; 
data.Ipsi.P_AChGFPRaw = data.P_ACh.LPadSol.GFPRaw;
data.Ipsi.P_NECBVRaw  = data.P_NE.RPadSol.CBVRaw;
data.Ipsi.P_NEGFPRaw  = data.P_NE.RPadSol.GFPRaw; 

% Auditory
data.Auditory.P_NECBVRaw  = data.P_NE.AudSol.CBVRaw;
data.Auditory.P_AChCBVRaw = data.P_ACh.AudSol.CBVRaw;
data.Auditory.P_NEGFPRaw  = data.P_NE.AudSol.GFPRaw;
data.Auditory.P_AChGFPRaw = data.P_ACh.AudSol.GFPRaw;

% CBV combined (pooled)
data.Ipsi.P_CBVRaw     = cat(1,data.Ipsi.P_NECBVRaw,     data.Ipsi.P_AChCBVRaw);
data.Contra.P_CBVRaw   = cat(1,data.Contra.P_AChCBVRaw,  data.Contra.P_NECBVRaw);
data.Auditory.P_CBVRaw = cat(1,data.Auditory.P_AChCBVRaw,data.Auditory.P_NECBVRaw);

% stats
for ff = 1:length(compDataTypes)
    compDataType = compDataTypes{1,ff};

    data.(compDataType).P_AChCBV_N_Exp = size(data.(compDataType).P_AChCBVRaw,1);
    data.(compDataType).P_AChCBV_Mean  = mean(data.(compDataType).P_AChCBVRaw,1);
    data.(compDataType).P_AChCBV_SEM   = std(data.(compDataType).P_AChCBVRaw,1)/sqrt(data.(compDataType).P_AChCBV_N_Exp);
    data.(compDataType).P_AChCBV_CI95  = tinv([0.025 0.975], data.(compDataType).P_AChCBV_N_Exp-1);
    data.(compDataType).P_AChCBV_yCI95 = bsxfun(@times, data.(compDataType).P_AChCBV_SEM, data.(compDataType).P_AChCBV_CI95(:));

    data.(compDataType).P_NECBV_N_Exp = size(data.(compDataType).P_NECBVRaw,1);
    data.(compDataType).P_NECBV_Mean  = mean(data.(compDataType).P_NECBVRaw,1);
    data.(compDataType).P_NECBV_SEM   = std(data.(compDataType).P_NECBVRaw,1)/sqrt(data.(compDataType).P_NECBV_N_Exp);
    data.(compDataType).P_NECBV_CI95  = tinv([0.025 0.975], data.(compDataType).P_NECBV_N_Exp-1);
    data.(compDataType).P_NECBV_yCI95 = bsxfun(@times, data.(compDataType).P_NECBV_SEM, data.(compDataType).P_NECBV_CI95(:));

    data.(compDataType).P_AChGFP_N_Exp = size(data.(compDataType).P_AChGFPRaw,1);
    data.(compDataType).P_AChGFP_Mean  = mean(data.(compDataType).P_AChGFPRaw,1);
    data.(compDataType).P_AChGFP_SEM   = std(data.(compDataType).P_AChGFPRaw,1)/sqrt(data.(compDataType).P_AChGFP_N_Exp);
    data.(compDataType).P_AChGFP_CI95  = tinv([0.025 0.975], data.(compDataType).P_AChGFP_N_Exp-1);
    data.(compDataType).P_AChGFP_yCI95 = bsxfun(@times, data.(compDataType).P_AChGFP_SEM, data.(compDataType).P_AChGFP_CI95(:));

    data.(compDataType).P_NEGFP_N_Exp = size(data.(compDataType).P_NEGFPRaw,1);
    data.(compDataType).P_NEGFP_Mean  = mean(data.(compDataType).P_NEGFPRaw,1);
    data.(compDataType).P_NEGFP_SEM   = std(data.(compDataType).P_NEGFPRaw,1)/sqrt(data.(compDataType).P_NEGFP_N_Exp);
    data.(compDataType).P_NEGFP_CI95  = tinv([0.025 0.975], data.(compDataType).P_NEGFP_N_Exp-1);
    data.(compDataType).P_NEGFP_yCI95 = bsxfun(@times, data.(compDataType).P_NEGFP_SEM, data.(compDataType).P_NEGFP_CI95(:));

    data.(compDataType).P_CBV_N_Exp = size(data.(compDataType).P_CBVRaw,1);
    data.(compDataType).P_CBV_Mean  = mean(data.(compDataType).P_CBVRaw,1);
    data.(compDataType).P_CBV_SEM   = std(data.(compDataType).P_CBVRaw,1)/sqrt(data.(compDataType).P_CBV_N_Exp);
    data.(compDataType).P_CBV_CI95  = tinv([0.025 0.975], data.(compDataType).P_CBV_N_Exp-1);
    data.(compDataType).P_CBV_yCI95 = bsxfun(@times, data.(compDataType).P_CBV_SEM, data.(compDataType).P_CBV_CI95(:));
end

%% plot the response
summaryFigureN = figure ;

%% Plot — Ipsi
ax1 = subplot(1,2,1);

p1 = plot(data.Ipsi.mean_timeVector, data.Ipsi.P_CBV_Mean,'-','color','red','LineWidth',2); hold on
AChn = data.Ipsi.P_CBV_Mean + data.Ipsi.P_CBV_yCI95;
patch([data.Ipsi.mean_timeVector' fliplr(data.Ipsi.mean_timeVector')], ...
      [AChn(1,:) fliplr(AChn(2,:))], 'red', 'FaceColor','red','EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

xlim([-5 15])
title('Stimulus Evoked Response')
ylabel('\DeltaF/F (%)')

% GFP
yyaxis right
p3 = plot(data.Ipsi.mean_timeVector, data.Ipsi.P_NEGFP_Mean,'-','color',[0.4660 0.6740 0.1880],'LineWidth',2); hold on
NEn = data.Ipsi.P_NEGFP_Mean + data.Ipsi.P_NEGFP_yCI95;
patch([data.Ipsi.mean_timeVector' fliplr(data.Ipsi.mean_timeVector')], ...
      [NEn(1,:) fliplr(NEn(2,:))], [0.4660 0.6740 0.1880], 'FaceColor',[0.4660 0.6740 0.1880],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

p4 = plot(data.Ipsi.mean_timeVector, data.Ipsi.P_AChGFP_Mean,'-','color',[0 0.4470 0.7410],'LineWidth',2); hold on
AChn = data.Ipsi.P_AChGFP_Mean + data.Ipsi.P_AChGFP_yCI95;
patch([data.Ipsi.mean_timeVector' fliplr(data.Ipsi.mean_timeVector')], ...
      [AChn(1,:) fliplr(AChn(2,:))], [0 0.4470 0.7410], 'FaceColor',[0 0.4470 0.7410],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

ylabel('\DeltaF/F (%)')
ax1.YAxis(1).Color = 'r';
ax1.YAxis(2).Color = [0.4660 0.6740 0.1880];
xlabel('Peri-stimulus time (s)')

% ----- Dynamic legend -----
legend([p1,p3,p4], {labCBV, labGFP_NE, labGFP_ACh}, 'Location','best')

ax=gca; set(ax,'ClippingStyle','3dbox'); axis square

%% Plot — Contra
ax2 = subplot(1,2,2);

p1 = plot(data.Contra.mean_timeVector, data.Contra.P_CBV_Mean,'-','color','red','LineWidth',2); hold on
AChn = data.Contra.P_CBV_Mean + data.Contra.P_CBV_yCI95;
patch([data.Contra.mean_timeVector' fliplr(data.Contra.mean_timeVector')], ...
      [AChn(1,:) fliplr(AChn(2,:))], 'red', 'FaceColor','red','EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

ylabel('\DeltaF/F (%)')
xlim([-5 15])

% GFP
yyaxis right
p3 = plot(data.Contra.mean_timeVector, data.Contra.P_NEGFP_Mean,'-','color',[0.4660 0.6740 0.1880],'LineWidth',2); hold on
NEn = data.Contra.P_NEGFP_Mean + data.Contra.P_NEGFP_yCI95;
patch([data.Contra.mean_timeVector' fliplr(data.Contra.mean_timeVector')], ...
      [NEn(1,:) fliplr(NEn(2,:))], [0.4660 0.6740 0.1880], 'FaceColor',[0.4660 0.6740 0.1880],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

p4 = plot(data.Contra.mean_timeVector, data.Contra.P_AChGFP_Mean,'-','color',[0 0.4470 0.7410],'LineWidth',2); hold on
AChn = data.Contra.P_AChGFP_Mean + data.Contra.P_AChGFP_yCI95;
patch([data.Contra.mean_timeVector' fliplr(data.Contra.mean_timeVector')], ...
      [AChn(1,:) fliplr(AChn(2,:))], [0 0.4470 0.7410], 'FaceColor',[0 0.4470 0.7410],'EdgeColor','none','LineWidth',0.1,'FaceAlpha',0.2);

ylabel('\DeltaF/F (%)')
title('Stimulus Evoked Response')

ax2.YAxis(1).Color = 'r';
ax2.YAxis(2).Color = [0.4660 0.6740 0.1880];
xlabel('Peri-stimulus time (s)')

% ----- Dynamic legend -----
legend([p1,p3,p4], {labCBV, labGFP_NE, labGFP_ACh}, 'Location','best')

ax=gca; set(ax,'ClippingStyle','3dbox'); axis square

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
    
    savefig(summaryFigureN,[dirpath ManipulationType '_' 'Stim_Response_CI_ACh_NE_All']); %animalID   
    set(summaryFigureN,'PaperPositionMode','auto');
    print('-vector','-dpdf','-fillpage',[dirpath ManipulationType '_'  'Stim_Response_CI_ACh_NE_All'])
    close 
end
end
