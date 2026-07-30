clc; clear all; close all   
fs = 30; % Sampling rate [Hz]
    time_segment = ((0*fs)+1):(30*fs);    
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
                
        eventNumber_NE = size(AnalysisResults.(mouse_name).Whisk.IntermediateWhisks.CBV.P_NE.Raw,1);
        eventNumber_ACh = size(AnalysisResults.(mouse_name).Whisk.IntermediateWhisks.CBV.P_ACh.Raw,1);

        NE_all(:,n_NE+1:n_NE+eventNumber_NE)  = AnalysisResults.(mouse_name).Whisk.IntermediateWhisks.GFP.P_NE.Raw(:,time_segment)';
        ACh_all(:,n_ACh+1:n_ACh+eventNumber_ACh) = AnalysisResults.(mouse_name).Whisk.IntermediateWhisks.GFP.P_NE.Raw(:,time_segment)';

        CBV_NE_all(:,n_NE+1:n_NE+eventNumber_NE) = AnalysisResults.(mouse_name).Whisk.IntermediateWhisks.CBV.P_NE.Raw(:,time_segment)';
        CBV_ACh_all(:,n_ACh+1:n_ACh+eventNumber_ACh) = AnalysisResults.(mouse_name).Whisk.IntermediateWhisks.CBV.P_ACh.Raw(:,time_segment)';

        n_NE = n_NE+eventNumber_NE;
        n_ACh = n_ACh+eventNumber_ACh;
    end

    % Take mean across mice
    whisk_NE  = mean(NE_all,2);
    whisk_ACh = mean(ACh_all,2);
    CBV_NE    = mean(CBV_NE_all,2);
    % CBV_ACh   = mean(CBV_ACh_all,2); 

    load('AnalysisResults_CaMKIIa.mat');

    % ---------------- CaMKIIa ----------------
    CaMK_all = [];
    CBV_CaMK_all = [];
    n_CaMK = 0;
    for i = 1:length(CaMK_mice)
        mouse_name = CaMK_mice{i};

        eventNumber_CaMK = size(AnalysisResults.(mouse_name).Whisk.IntermediateWhisks.CBV.P_NE.Raw,1);
                
        CaMK_all(:,n_CaMK+1:n_CaMK+eventNumber_CaMK)     = AnalysisResults.(mouse_name).Whisk.IntermediateWhisks.GFP.P_NE.Raw(:,time_segment)';
        CBV_CaMK_all(:,n_CaMK+1:n_CaMK+eventNumber_CaMK) = AnalysisResults.(mouse_name).Whisk.IntermediateWhisks.CBV.P_NE.Raw(:,time_segment)';
        n_CaMK = n_CaMK+eventNumber_CaMK;
    end
    whisk_CaMK = mean(CaMK_all,2);
    CBV_CaMk   = mean(CBV_CaMK_all,2); 

    CBV_all = cat(2,CBV_NE_all,CBV_CaMK_all);
    % CBV_all = CBV_NE_all;
    whisk_CBV = mean(CBV_all,2);


    N = size(CBV_all,2);
    % Standard error of the mean
    semVals = std(CBV_all,0,2) ./ sqrt(N);
    t_val = tinv(0.975, N-1);   % 95% CI, df = S-1
    CI95 = t_val * semVals;

    % Save the whisking data
    WhiskData.Whisk_NE   = whisk_NE;
    WhiskData.Whisk_NE_CBV   = CBV_NE;
    WhiskData.Whisk_ACh  = whisk_ACh;
    WhiskData.Whisk_CaMk = whisk_CaMK;
    WhiskData.Whisk_CaMk_CBV =  CBV_CaMk;
    WhiskData.Whisk_CBV  = whisk_CBV;
    WhiskData.Whisk_CBV_CI95  = CI95;
    save('WhiskData.mat','WhiskData');
    fprintf('Volitional Whisk data calculated and saved to WhiskData.mat\n');