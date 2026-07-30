    clc; clear all; close all;

    %% ---------------- Collect data from multiple mice ----------------
    CaMK_mice = {'NEACh056','NEACh059','NEACh065','NEACh066'};

    % load('K:\GRABNE_Opto\NoManipulation\AnalysisResults.mat')
    % ----------------- NE
    load('AnalysisResults_OptoNE.mat')
    CBV_NE = NEOptoData.CBV(:);
    opto_NE = NEOptoData.NE(:);

    load('AnalysisResults_CaMKIIa.mat');

    % ---------------- CaMKIIa ----------------
    CaMK_all = [];
    CBV_CaMK_all = [];
    Pupil_all = [];
    n_CaMK = 0;
    for i = 1:length(CaMK_mice)
        mouse_name = CaMK_mice{i};
                
        eventNumber_CaMK = size(AnalysisResults.(mouse_name).OptoStim.Stim.P_NE.OptoStim.CBV.CBVRaw,1);


        CaMK_all(:,i)     = AnalysisResults.(mouse_name).OptoStim.Stim.P_NE.OptoStim.GFP.GFP;
        CBV_CaMK_all(:,n_CaMK+1:n_CaMK+eventNumber_CaMK) = AnalysisResults.(mouse_name).OptoStim.Stim.P_NE.OptoStim.CBV.CBVRaw';

        Pupil_all(:,i)     = AnalysisResults.(mouse_name).OptoStim.Stim.Pupil.OptoStim.Diameter.DiameterData;
            
        n_CaMK = n_CaMK+eventNumber_CaMK;
    end

    opto_CaMK = mean(CaMK_all,2);
    opto_Pupil = mean(Pupil_all,2);

    opto_CBV   = mean(CBV_CaMK_all,2); 

    N = size(CBV_CaMK_all,2);
    % Standard error of the mean
    semVals = std(CBV_CaMK_all,0,2) ./ sqrt(N);
    t_val = tinv(0.975, N-1);   % 95% CI, df = S-1
    CI95 = t_val * semVals;

    opto_CaMK = opto_CaMK(:);
    % Save the training data
    optoData.opto_NE   = opto_NE;
    optoData.opto_Pupil   = opto_Pupil;
    optoData.opto_CaMK = opto_CaMK;
    optoData.opto_CBV  = opto_CBV;
    optoData.opto_CBV_CI95  = CI95;
    save('optoData.mat','optoData');
