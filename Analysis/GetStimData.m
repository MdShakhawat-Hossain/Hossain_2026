clc; clear all; close all   
fs = 30; % Sampling rate [Hz]
    time_segment = ((13*fs)+1):(26*fs);    

    %% ---------------- Collect data from multiple mice ----------------
    NE_mice   = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};
    CaMK_mice = {'NEACh056','NEACh059','NEACh065','NEACh066'};

    % Initialize matrices
    NE_all = [];
    ACh_all = [];
    CBV_NE_all = [];
    CBV_ACh_all = [];

    load('AnalysisResults_NEACh.mat');
    n_NE = 0; n_ACh = 0;
    for i = 1:length(NE_mice)
        mouse_name = NE_mice{i};
                
        eventNumber_NE = size(AnalysisResults.(mouse_name).Stim.LPadSol.CBV.P_NE.Raw,1);  
        eventNumber_ACh = size(AnalysisResults.(mouse_name).Stim.RPadSol.CBV.P_ACh.Raw,1);

        NE_all(:,n_NE+1:n_NE+eventNumber_NE)  = AnalysisResults.(mouse_name).Stim.LPadSol.CBV.P_NE.Raw(:,time_segment)';
        ACh_all(:,n_ACh+1:n_ACh+eventNumber_ACh) = AnalysisResults.(mouse_name).Stim.RPadSol.CBV.P_ACh.Raw(:,time_segment)';

        CBV_NE_all(:,n_NE+1:n_NE+eventNumber_NE) = AnalysisResults.(mouse_name).Stim.LPadSol.GFP.P_NE.Raw(:,time_segment)';
        CBV_ACh_all(:,n_ACh+1:n_ACh+eventNumber_ACh) = AnalysisResults.(mouse_name).Stim.RPadSol.GFP.P_ACh.Raw(:,time_segment)';

        n_NE = n_NE+eventNumber_NE;
        n_ACh = n_ACh+eventNumber_ACh;
    end

    % Take mean across mice
    train_NE  = mean(NE_all,2);
    train_ACh = mean(ACh_all,2);
    % CBV_NE    = mean(CBV_NE_all,2);
    % CBV_ACh   = mean(CBV_ACh_all,2); 

    load('AnalysisResults_CaMKIIa.mat');

    % ---------------- CaMKIIa ----------------
    CaMK_all = [];
    CBV_CaMK_all = [];
    Pupil_CaMk_all = [];
    n_CaMK = 0;
    for i = 1:length(CaMK_mice)
        mouse_name = CaMK_mice{i};

        eventNumber_CaMK = size(AnalysisResults.(mouse_name).Stim.LPadSol.CBV.P_NE.Raw,1);
                
        CaMK_all(:,n_CaMK+1:n_CaMK+eventNumber_CaMK)     = AnalysisResults.(mouse_name).Stim.LPadSol.GFP.P_NE.Raw(:,time_segment)';
        Pupil_CaMk_all(:,n_CaMK+1:n_CaMK+eventNumber_CaMK)     = AnalysisResults.(mouse_name).Stim.LPadSol.Pupil.zDiameter.Raw(:,time_segment)';

        CBV_CaMK_all(:,n_CaMK+1:n_CaMK+eventNumber_CaMK) = AnalysisResults.(mouse_name).Stim.LPadSol.CBV.P_NE.Raw(:,time_segment)';
        n_CaMK = n_CaMK+eventNumber_CaMK;
    end
    train_CaMK = mean(CaMK_all,2);
    train_Pupil = mean(Pupil_CaMk_all,2);
    CBV_CaMk   = mean(CBV_CaMK_all,2); 

    CBV_all = cat(2,CBV_NE_all,CBV_ACh_all,CBV_CaMK_all);
    % CBV_all = CBV_NE_all;
    train_CBV = mean(CBV_all,2);


    N = size(CBV_all,2);
    % Standard error of the mean
    semVals = std(CBV_all,0,2) ./ sqrt(N);
    t_val = tinv(0.975, N-1);   % 95% CI, df = S-1
    CI95 = t_val * semVals;

    % Save the training data
    modelData.train_NE   = train_NE;
    modelData.train_ACh  = train_ACh;
    modelData.train_CaMk = train_CaMK;
    modelData.train_Pupil = train_Pupil;
    modelData.train_CBV  = train_CBV;
    modelData.train_CBV_CI95  = CI95;
    save('modelData_N.mat','modelData');
    fprintf('Training data calculated and saved to modelData.mat\n');