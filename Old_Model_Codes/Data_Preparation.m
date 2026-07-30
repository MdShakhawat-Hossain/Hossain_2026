clc; clear all; close all

load('AnalysisResults_NEACh.mat')

animalIDs = {'NEACh010'}; %, 'NEACh010', 'NEACh011'

ModelData.NEACh.AnimalID = animalIDs;
%% Extract the Stimulation Data
for AiD = 1:1:length(animalIDs)
    animalID = animalIDs{AiD};

    NE_GFP(AiD,:) = AnalysisResults.(animalID).Stim.P_NE.RPadSol.GFP.GFP;
    NE_CBV (AiD,:) = AnalysisResults.(animalID).Stim.P_NE.RPadSol.CBV.CBV;
    
    ACh_GFP (AiD,:) = AnalysisResults.(animalID).Stim.P_ACh.RPadSol.GFP.GFP;
    ACh_CBV (AiD,:) = AnalysisResults.(animalID).Stim.P_ACh.RPadSol.CBV.CBV;
    
    Combined_CBV (AiD,:) = mean( cat(1,NE_CBV (AiD,:), ACh_CBV (AiD,:)) );
end

ModelData.NEACh.WhiskerStim.NE_GFP = mean(NE_GFP,1);
ModelData.NEACh.WhiskerStim.NE_CBV = mean(NE_CBV,1);
ModelData.NEACh.WhiskerStim.ACh_GFP = mean(ACh_GFP,1);
ModelData.NEACh.WhiskerStim.ACh_CBV = mean(ACh_CBV,1);
ModelData.NEACh.WhiskerStim.Combined_CBV = mean(Combined_CBV,1);

clear NE_GFP NE_CBV ACh_GFP ACh_CBV Combined_CBV
%% Extract the Sleep Data

transitionNames = {'AWAKEtoNREM', 'NREMtoAWAKE', 'NREMtoREM', 'REMtoAWAKE'};

for TiD = 1:1:length(transitionNames)
    TransitionID = transitionNames{TiD};

    for AiD = 1:1:length(animalIDs)
        animalID = animalIDs{AiD};
        % fprintf('Processing data for %s...\n', animalID);    
    
        Sleep_NE_GFP(AiD,:) = AnalysisResults.(animalID).Transitions.(TransitionID).GRAB_NE;
        Sleep_NE_CBV (AiD,:) = AnalysisResults.(animalID).Transitions.(TransitionID).NE_CBV;
        
        Sleep_ACh_GFP (AiD,:) = AnalysisResults.(animalID).Transitions.(TransitionID).GRAB_ACh;
        Sleep_ACh_CBV (AiD,:) = AnalysisResults.(animalID).Transitions.(TransitionID).ACh_CBV;
        
        Sleep_Combined_CBV (AiD,:) = mean(cat(1, Sleep_NE_CBV (AiD,:), Sleep_ACh_CBV (AiD,:)) );
    end
    ModelData.NEACh.Sleep.(TransitionID).NE_GFP = mean(Sleep_NE_GFP,1);
    ModelData.NEACh.Sleep.(TransitionID).NE_CBV = mean(Sleep_NE_CBV,1);
    ModelData.NEACh.Sleep.(TransitionID).ACh_GFP = mean(Sleep_ACh_GFP,1);
    ModelData.NEACh.Sleep.(TransitionID).ACh_CBV = mean(Sleep_ACh_CBV,1);
    ModelData.NEACh.Sleep.(TransitionID).Combined_CBV = mean(Sleep_Combined_CBV,1);
    clear Sleep_NE_GFP Sleep_NE_CBV Sleep_ACh_GFP Sleep_ACh_CBV Sleep_Combined_CBV
end

clear animalIDs animalID
clear AnalysisResults
%% Extract CaMKIIA Whisker Stim Data
load('AnalysisResults_CaMKIIa.mat')

animalIDs = {'NEACh065'}; % , 'NEACh066', 'NEACh061'
ModelData.CaMKIIa.AnimalID = animalIDs;

for AiD = 1:1:length(animalIDs)
    animalID = animalIDs{AiD};
    % fprintf('Processing data for %s...\n', animalID);    

    RH_GFP(AiD,:) = AnalysisResults.(animalID).Stim.P_NE.RPadSol.GFP.GFP;
    RH_CBV (AiD,:) = AnalysisResults.(animalID).Stim.P_NE.RPadSol.CBV.CBV;
    
    LH_GFP (AiD,:) = AnalysisResults.(animalID).Stim.P_ACh.RPadSol.GFP.GFP;
    LH_CBV (AiD,:) = AnalysisResults.(animalID).Stim.P_ACh.RPadSol.CBV.CBV;
    
    Combined_CBV (AiD,:) = mean( cat(1,RH_CBV (AiD,:), LH_CBV (AiD,:)) );
end

ModelData.CaMKIIa.WhiskerStim.RH_GCaMP = mean(RH_GFP,1);
ModelData.CaMKIIa.WhiskerStim.RH_CBV = mean(RH_CBV,1);
ModelData.CaMKIIa.WhiskerStim.LH_GCaMP = mean(LH_GFP,1);
ModelData.CaMKIIa.WhiskerStim.LH_CBV = mean(LH_CBV,1);
ModelData.CaMKIIa.WhiskerStim.Combined_CBV = mean(Combined_CBV,1);

clear RH_GFP RH_CBV LH_GFP LH_CBV Combined_CBV
%% Extract CaMKIIa Sleep Data

transitionNames = {'AWAKEtoNREM', 'NREMtoAWAKE', 'NREMtoREM', 'REMtoAWAKE'};

for TiD = 1:1:length(transitionNames)
    TransitionID = transitionNames{TiD};

    for AiD = 1:1:length(animalIDs)
        animalID = animalIDs{AiD};
        % fprintf('Processing data for %s...\n', animalID);    
    
        Sleep_RH_GFP(AiD,:) = AnalysisResults.(animalID).Transitions.(TransitionID).GRAB_NE;
        Sleep_RH_CBV (AiD,:) = AnalysisResults.(animalID).Transitions.(TransitionID).NE_CBV;
        
        Sleep_LH_GFP (AiD,:) = AnalysisResults.(animalID).Transitions.(TransitionID).GRAB_ACh;
        Sleep_LH_CBV (AiD,:) = AnalysisResults.(animalID).Transitions.(TransitionID).ACh_CBV;
        
        Sleep_Combined_CBV (AiD,:) = mean( cat(1,Sleep_RH_CBV (AiD,:), Sleep_LH_CBV (AiD,:)) );
    end
    ModelData.CaMKIIa.Sleep.(TransitionID).RH_GCaMP = mean(Sleep_RH_GFP,1);
    ModelData.CaMKIIa.Sleep.(TransitionID).RH_CBV = mean(Sleep_RH_CBV,1);
    ModelData.CaMKIIa.Sleep.(TransitionID).LH_GCaMP = mean(Sleep_LH_GFP,1);
    ModelData.CaMKIIa.Sleep.(TransitionID).LH_CBV = mean(Sleep_LH_CBV,1);
    ModelData.CaMKIIa.Sleep.(TransitionID).Combined_CBV = mean(Sleep_Combined_CBV,1);
    clear Sleep_RH_GFP Sleep_RH_CBV Sleep_LH_GFP Sleep_LH_CBV Sleep_Combined_CBV
end

%% Extract Optostim Data

for AiD = 1:1:length(animalIDs)
    animalID = animalIDs{AiD};
    % fprintf('Processing data for %s...\n', animalID);    

    Opto_RH_GFP(AiD,:) = AnalysisResults.(animalID).OptoStim.Stim.P_NE.OptoStim.CBV.CBV;
    Opto_RH_CBV (AiD,:) = AnalysisResults.(animalID).OptoStim.Stim.P_NE.OptoStim.CBV.CBV;
    
    Opto_LH_GFP (AiD,:) = AnalysisResults.(animalID).OptoStim.Stim.P_ACh.OptoStim.CBV.CBV;
    Opto_LH_CBV (AiD,:) = AnalysisResults.(animalID).OptoStim.Stim.P_ACh.OptoStim.CBV.CBV;
    
    Opto_Combined_CBV (AiD,:) = mean( cat(1,Opto_RH_CBV (AiD,:), Opto_LH_CBV (AiD,:)) );
end

ModelData.CaMKIIa.OptoStim.RH_GCaMP = mean(Opto_RH_GFP,1);
ModelData.CaMKIIa.OptoStim.RH_CBV = mean(Opto_RH_CBV,1);
ModelData.CaMKIIa.OptoStim.LH_GCaMP = mean(Opto_LH_GFP,1);
ModelData.CaMKIIa.OptoStim.LH_CBV = mean(Opto_LH_CBV,1);
ModelData.CaMKIIa.OptoStim.Combined_CBV = mean(Opto_Combined_CBV,1);

clear Opto_RH_GFP Opto_RH_CBV Opto_LH_GFP Opto_LH_CBV Opto_Combined_CBV

clear animalIDs animalID
clear AnalysisResults

%% Save the data

save('ModelData.mat','ModelData','-v7.3')
