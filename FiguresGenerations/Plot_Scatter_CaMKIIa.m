clc; clear all; close all

load('AnalysisResults.mat');
FP_animalIDs = {'NEACh056','NEACh057','NEACh059','NEACh060','NEACh061','NEACh066'};
%%
figure;
hold on;

for aa = 1:length(FP_animalIDs)
    animalID = FP_animalIDs{1,aa};

    scatter(AnalysisResults.(animalID).Transitions.AWAKEtoNREM.NE_CBVRaw(:,1:900),AnalysisResults.(animalID).Transitions.AWAKEtoNREM.GRAB_NERaw(:,1:900),3,"green");
    scatter(AnalysisResults.(animalID).Transitions.AWAKEtoNREM.NE_CBVRaw(:,901:1800),AnalysisResults.(animalID).Transitions.AWAKEtoNREM.GRAB_NERaw(:,901:1800),3,"blue");
    
    scatter(AnalysisResults.(animalID).Transitions.NREMtoAWAKE.NE_CBVRaw(:,1:900),AnalysisResults.(animalID).Transitions.NREMtoAWAKE.GRAB_NERaw(:,1:900),3,"blue");
    scatter(AnalysisResults.(animalID).Transitions.NREMtoAWAKE.NE_CBVRaw(:,901:1800),AnalysisResults.(animalID).Transitions.NREMtoAWAKE.GRAB_NERaw(:,901:1800),3,"green");
     
    % scatter(AnalysisResults.(animalID).Transitions.NREMtoREM.NE_CBVRaw(:,1:900),AnalysisResults.(animalID).Transitions.NREMtoREM.GRAB_NERaw(:,1:900),3,"blue");
    % scatter(AnalysisResults.(animalID).Transitions.NREMtoREM.NE_CBVRaw(:,901:1800),AnalysisResults.(animalID).Transitions.NREMtoREM.GRAB_NERaw(:,901:1800),3,"red");
    % 
    % scatter(AnalysisResults.(animalID).Transitions.REMtoAWAKE.NE_CBVRaw(:,1:900),AnalysisResults.(animalID).Transitions.REMtoAWAKE.GRAB_NERaw(:,1:900),3,"red");
    % scatter(AnalysisResults.(animalID).Transitions.REMtoAWAKE.NE_CBVRaw(:,901:1800),AnalysisResults.(animalID).Transitions.REMtoAWAKE.GRAB_NERaw(:,901:1800),3,"green");
end

    ylabel('CaMKIIa');xlabel('CBV');
    title('CaMKIIa vs CBV');
