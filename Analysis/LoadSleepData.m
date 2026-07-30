clear all; close all; clc
%% ---------------- Extract sleep transition data ----------------
fs = 30;  % sampling rate

% Define mice
NE_mice = {'NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};
CaMK_mice = {'NEACh056','NEACh059','NEACh065','NEACh066'};

% Define transitions
trans_types = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

% Initialize structure
testData = struct();

for tt = 1:length(trans_types)
    trans = trans_types{tt};
    
    % ---------------- NE/ACh ----------------
    load('AnalysisResults_NEACh.mat');
    
    NE_all = [];
    ACh_all = [];
    CaMK_all  = [];
    CBV_CaMK_all = [];
    Pupil_CaMk_all = [];
    CBV_ACh_all = [];
    CBV_NE_all = [];
    CBV_all = [];
    
    n_NE = 0; n_ACh = 0;

    for i = 1:length(NE_mice)
        mouse_name = NE_mice{i};
        if ~isfield(AnalysisResults.(mouse_name).Transitions, trans)
            continue
        end
        
        NE_all(:,i)    = AnalysisResults.(mouse_name).Transitions.(trans).GRAB_NE';
        ACh_all(:,i)   = AnalysisResults.(mouse_name).Transitions.(trans).GRAB_ACh';
        CBV_NE      = AnalysisResults.(mouse_name).Transitions.(trans).NE_CBV;
        CBV_ACh     = AnalysisResults.(mouse_name).Transitions.(trans).ACh_CBV;
 
        eventNumber_NE = size(AnalysisResults.(mouse_name).Transitions.(trans).NE_CBVRaw,1);
        eventNumber_ACh = size(AnalysisResults.(mouse_name).Transitions.(trans).ACh_CBVRaw,1);

        CBV_NE_all(:,n_NE+1:n_NE+eventNumber_NE) = AnalysisResults.(mouse_name).Transitions.(trans).NE_CBVRaw';
        CBV_ACh_all(:,n_ACh+1:n_ACh+eventNumber_ACh) = AnalysisResults.(mouse_name).Transitions.(trans).NE_CBVRaw';
                
        n_NE = n_NE+eventNumber_NE;
        n_ACh = n_ACh+eventNumber_ACh;
    end
    

    testData.(trans).CBV_NE   = mean(CBV_NE_all,2);
    testData.(trans).CBV_ACh  = mean(CBV_ACh_all,2);
    
    % ---------------- CaMKIIa ----------------
    load('AnalysisResults_CaMKIIa.mat');

    n_CaMK = 0;

    for i = 1:length(CaMK_mice)
        mouse_name = CaMK_mice{i};
        if ~isfield(AnalysisResults.(mouse_name).Transitions, trans)
            continue
        end
        
        CaMK_all(:,i)  = AnalysisResults.(mouse_name).Transitions.(trans).GRAB_NE'; % CaMKIIa signal
        Pupil_CaMk_all(:,i)  = AnalysisResults.(mouse_name).Transitions.(trans).Pupil'; % Pupil signal
        CBV_CaMK    = AnalysisResults.(mouse_name).Transitions.(trans).NE_CBV;   % CaMKIIa CBV

        eventNumber_CaMK = size(AnalysisResults.(mouse_name).Transitions.(trans).NE_CBVRaw,1);

        CBV_CaMK_all(:,n_CaMK+1:n_CaMK+eventNumber_CaMK) = AnalysisResults.(mouse_name).Transitions.(trans).NE_CBVRaw';
                
        n_CaMK = n_CaMK+eventNumber_CaMK;

    end

    % Average across trials for this mouse
    NE  = mean(NE_all,2);
    ACh = mean(ACh_all,2);
    CaMK = mean(CaMK_all,2);
    Pupil = mean(Pupil_CaMk_all,2);
    CBV_all = cat(2,CBV_NE_all,CBV_ACh_all,CBV_CaMK_all);
    % CBV_all = CBV_NE_all;
    CBV = mean(CBV_all,2);


    N = size(CBV_all,2);
    % Standard error of the mean
    semVals = std(CBV_all,0,2) ./ sqrt(N);
    t_val = tinv(0.975, N-1);   % 95% CI, df = S-1
    CI95 = t_val * semVals;

    % Store averages across mice
    testData.(trans).NE   = NE;
    testData.(trans).ACh  = ACh;
    testData.(trans).CaMK = CaMK;
    testData.(trans).CBV = CBV;
    testData.(trans).Pupil = Pupil;
    testData.(trans).CBV_CI95 = CI95;
    clear n_NE n_ACh n_CaMK
end

%% ---------------- Save structure ----------------
save('testData_N.mat','testData');
fprintf('Transition data saved to testData_N.mat\n');
