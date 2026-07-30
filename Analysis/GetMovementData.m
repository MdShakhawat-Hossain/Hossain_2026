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

    load('AnalysisResults.mat');
    n_NE = 0; n_ACh = 0;
    for i = 1:length(NE_mice)
        mouse_name = NE_mice{i};
                
        eventNumber_NE = size(AnalysisResults.(mouse_name).Movement.P_NE.IntermediateMovement.CBV.CBVRaw,1);
        eventNumber_ACh = size(AnalysisResults.(mouse_name).Movement.P_ACh.IntermediateMovement.CBV.CBVRaw,1);

        NE_all(:,n_NE+1:n_NE+eventNumber_NE)  = AnalysisResults.(mouse_name).Movement.P_NE.IntermediateMovement.GFP.GFPRaw(:,time_segment)';
        ACh_all(:,n_ACh+1:n_ACh+eventNumber_ACh) = AnalysisResults.(mouse_name).Movement.P_ACh.IntermediateMovement.GFP.GFPRaw(:,time_segment)';

        CBV_NE_all(:,n_NE+1:n_NE+eventNumber_NE) = AnalysisResults.(mouse_name).Movement.P_NE.IntermediateMovement.CBV.CBVRaw(:,time_segment)';
        CBV_ACh_all(:,n_ACh+1:n_ACh+eventNumber_ACh) = AnalysisResults.(mouse_name).Movement.P_ACh.IntermediateMovement.CBV.CBVRaw(:,time_segment)';

        n_NE = n_NE+eventNumber_NE;
        n_ACh = n_ACh+eventNumber_ACh;
    end

    % Take mean across mice
    Movement_NE  = mean(NE_all,2);
    Movement_ACh = mean(ACh_all,2);
    % CBV_NE    = mean(CBV_NE_all,2);
    % CBV_ACh   = mean(CBV_ACh_all,2); 

    load('AnalysisResults_CaMKIIa_Movement.mat');

    % ---------------- CaMKIIa ----------------
    CaMK_all = [];
    CBV_CaMK_all = [];
    n_CaMK = 0;
    for i = 1:length(CaMK_mice)
        mouse_name = CaMK_mice{i};

        eventNumber_CaMK = size(AnalysisResults.(mouse_name).Movement.P_NE.IntermediateMovement.CBV.CBVRaw,1);
                
        CaMK_all(:,n_CaMK+1:n_CaMK+eventNumber_CaMK)     = AnalysisResults.(mouse_name).Movement.P_NE.IntermediateMovement.GFP.GFPRaw(:,time_segment)';
        CBV_CaMK_all(:,n_CaMK+1:n_CaMK+eventNumber_CaMK) = AnalysisResults.(mouse_name).Movement.P_NE.IntermediateMovement.CBV.CBVRaw(:,time_segment)';
        n_CaMK = n_CaMK+eventNumber_CaMK;
    end
    Movement_CaMK = mean(CaMK_all,2);
    CBV_CaMk   = mean(CBV_CaMK_all,2); 

    % CBV_all = cat(2,CBV_NE_all);%,CBV_CaMK_all);
    CBV_all = CBV_NE_all;
    Movement_CBV = mean(CBV_all,2);


    N = size(CBV_all,2);
    % Standard error of the mean
    semVals = std(CBV_all,0,2) ./ sqrt(N);
    t_val = tinv(0.975, N-1);   % 95% CI, df = S-1
    CI95 = t_val * semVals;

    % x = 1:size(CBV_all,1);
    % 
    % % Plot mean ± 95% CI
    % figure; hold on;
    % 
    % % Shaded confidence interval
    % fill([x fliplr(x)], ...
    %      [Movement_CBV+CI95; flipud(Movement_CBV-CI95)]', ...
    %      [0.7 0.7 0.9], ...
    %      'EdgeColor','none','FaceAlpha',0.3);
    % 
    % % Mean line
    % plot(x, Movement_CBV, 'b-', 'LineWidth', 2);
    % 
    % xlabel('Sample #');
    % ylabel('Signal');
    % title('Mean across events ± 95% CI');
    % axis tight;
% plot(NE_all,'g');

    % Save the Movementing data
    MovementData.Movement_NE   = Movement_NE;
    MovementData.Movement_ACh  = Movement_ACh;
    MovementData.Movement_CaMk = Movement_CaMK;
    MovementData.Movement_CBV  = Movement_CBV;
    MovementData.Movement_CBV_CI95  = CI95;
    save('MovementData.mat','MovementData');
    fprintf('Volitional Movement data calculated and saved to MovementData.mat\n');