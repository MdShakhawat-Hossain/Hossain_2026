clearvars -EXCEPT AnalysisResults;
close all; 
clc;

% load('AnalysisResults.mat')
fs = 30;                  % sampling rate [Hz]
time_segment = ((10*fs)+1) : (25*fs);

NEStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP(time_segment);
CBVStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV(time_segment);

NEStimL = AnalysisResults.NEACh009.Stim.P_NE.LPadSol.GFP.GFP(1:900);
CBVStimL = AnalysisResults.NEACh009.Stim.P_NE.LPadSol.CBV.CBV(1:900);

AWAKEtoNREM_CBV = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.NE_CBV;
AWAKEtoNREM_NE = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_NE;

NREMtoAWAKE_CBV = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
NREMtoAWAKE_NE = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;

NREMtoREM_CBV = AnalysisResults.NEACh009.Transitions.NREMtoREM.NE_CBV;
NREMtoREM_NE = AnalysisResults.NEACh009.Transitions.NREMtoREM.GRAB_NE;

REMtoAWAKE_CBV = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
REMtoAWAKE_NE = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;

% AWAKEtoNREM_CBV2 = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.NE_CBV;
% AWAKEtoNREM_NE2 = AnalysisResults.NEACh009.Transitions.AWAKEtoNREM.GRAB_NE;
% 
% NREMtoAWAKE_CBV2 = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.NE_CBV;
% NREMtoAWAKE_NE2 = AnalysisResults.NEACh009.Transitions.NREMtoAWAKE.GRAB_NE;
% 
% NREMtoREM_CBV2 = AnalysisResults.NEACh009.Transitions.NREMtoREM.NE_CBV;
% NREMtoREM_NE2 = AnalysisResults.NEACh009.Transitions.NREMtoREM.GRAB_NE;
% 
% REMtoAWAKE_CBV2 = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
% REMtoAWAKE_NE2 = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;

% AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFPRaw;
% AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBVRaw;

train_NE = cell(1,1);
% train_NE{1} = NEStimL;
% train_NE{1} = NEStimR(time_segment);
% train_NE{2} = AWAKEtoNREM_NE;
% train_NE{3} = NREMtoAWAKE_NE;
% train_NE{4} = NREMtoREM_NE;
% train_NE{6} = REMtoAWAKE_NE;

train_CBV = cell(1,1);
% train_CBV{1} = CBVStimL;
% train_CBV{1} = CBVStimR(time_segment);
% train_CBV{2} = AWAKEtoNREM_CBV;
% train_CBV{3} = NREMtoAWAKE_CBV;
% train_CBV{4} = NREMtoREM_CBV;
% train_CBV{6} = REMtoAWAKE_CBV;

% NEStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP;
% CBVStim_L = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV;

REMtoAWAKE_CBV_Test = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.NE_CBV;
REMtoAWAKE_NE_Test = AnalysisResults.NEACh009.Transitions.REMtoAWAKE.GRAB_NE;

test_NE = NEStimR;%REMtoAWAKE_NE_Test;
test_CBV = CBVStimR;%REMtoAWAKE_CBV_Test;

% stimNE = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFPRaw;%(:,time_segment);
% stimCBV = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBVRaw;%(:,time_segment);
% cellSize = ones(size(stimNE,1),1); cellSize = cellSize(:);
% stim_NE = mat2cell(stimNE,cellSize);
% stim_CBV = mat2cell(stimCBV,cellSize);
% train_NE = cellfun(@(x) x(:), stim_NE, 'UniformOutput', false);
% train_CBV = cellfun(@(x) x(:), stim_CBV, 'UniformOutput', false);
% % hold on;
% % for k = 1:1:numel(train_CBV)
% %     train_NE{k} = (train_NE{k} - mean(train_NE{k}(1:2*fs)))./std(train_NE{k}(1:2*fs));
% %     figure(7); hozld on;plot(train_NE{k});
% %     train_CBV{k} = (train_CBV{k} - mean(train_CBV{k}(1:2*fs)))./std(train_CBV{k}(1:2*fs));
% %     figure(8);hold on; plot(train_CBV{k});
% % end

%% NE → CBV HRF estimation (deconvolution vs gamma fit)
% clear; clc;

% ---------------------------
% Replace with your data
% ---------------------------
% Must be column vectors of same length
% load('yourTrainingData.mat','train_NE','train_CBV','fs');

Data1 = NEStimR(:);   % Input (NE)
Data2 = CBVStimR(:);  % Output (CBV)
Fs = fs;

% ---------------------------
% Parameters
% ---------------------------
HRFParams.offset = 2;   % shift (s)
HRFParams.dur    = 5;  % HRF length (s)
tshift = HRFParams.offset * Fs;
IR_length = HRFParams.dur * Fs;

%% Step 1: Estimate IR using analytic deconvolution
IR_est = IR_analytic(Data1, Data2, tshift, IR_length);

% Smooth the raw IR
HRF = sgolayfilt(IR_est.IR',3,Fs+1);
timevec = (1:length(HRF))/Fs - HRFParams.offset;

figure;
plot(timevec, HRF, 'k', 'LineWidth', 2);
xlabel('Time (s)'); ylabel('IR amplitude');
title('Estimated IR (linear deconvolution)');

% Predict CBV using IR
CBV_pred_IR = conv(Data1, HRF, 'full');
CBV_pred_IR = CBV_pred_IR(1:length(Data2));

%% Step 2: Fit a Gamma HRF to match CBV
options = optimset('MaxFunEvals',2e3,'MaxIter',2e3,'TolFun',1e-7,'TolX',1e-7);
initvals = [-1e-3,0.75, 1];  % [amp, tau, sigma]
HRFDur = 5; % seconds

[gam_params,~,~] = fminsearch(@(x) gammaconvolve(x, Data1, Data2, Fs, HRFDur), initvals, options);

% Construct Gamma HRF
t = 0:1/Fs:HRFDur;
a = ((gam_params(2)/gam_params(3))^2*8*log10(2));
beta = ((gam_params(3)^2)/gam_params(2)/8/log10(2));
gamma = gam_params(1)*(t/gam_params(2)).^a .* exp((t-gam_params(2))/(-1*beta));

figure;
plot(t, gamma, 'r', 'LineWidth', 2);
xlabel('Time (s)'); ylabel('Gamma HRF amplitude');
title('Fitted Gamma HRF');

% Predict CBV using gamma HRF
CBV_pred_gamma = conv(Data1, gamma, 'full');
CBV_pred_gamma = CBV_pred_gamma(1:length(Data2));

%% Step 3: Compare performance
% IR-based model
[r_IR, ~] = corr(CBV_pred_IR(:), Data2(:), 'rows', 'complete');
R2_IR = 1 - sum((Data2(:)-CBV_pred_IR(:)).^2) / sum((Data2(:)-mean(Data2(:))).^2);

% Gamma-based model
[r_gamma, ~] = corr(CBV_pred_gamma(:), Data2(:), 'rows', 'complete');
R2_gamma = 1 - sum((Data2(:)-CBV_pred_gamma(:)).^2) / sum((Data2(:)-mean(Data2(:))).^2);

fprintf('--- Model Comparison ---\n');
fprintf('IR model:     R² = %.3f, r = %.3f\n', R2_IR, r_IR);
fprintf('Gamma model:  R² = %.3f, r = %.3f\n', R2_gamma, r_gamma);

%% Step 4: Plot predictions
figure;
subplot(2,1,1);
plot((1:length(Data2))/Fs, Data2, 'k', 'LineWidth', 1.5); hold on;
plot((1:length(Data2))/Fs, CBV_pred_IR, 'b', 'LineWidth', 1.5);
yyaxis right
plot((1:length(Data1))/Fs, Data1, 'k', 'LineWidth', 1.5); 
xlabel('Time (s)'); ylabel('CBV');
title(sprintf('IR prediction (R²=%.3f, r=%.3f)', R2_IR, r_IR));
legend('True CBV','Predicted CBV (IR)','NE');

subplot(2,1,2);
plot((1:length(Data2))/Fs, Data2, 'k', 'LineWidth', 1.5); hold on;
plot((1:length(Data2))/Fs, CBV_pred_gamma, 'r', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('CBV');
title(sprintf('Gamma prediction (R²=%.3f, r=%.3f)', R2_gamma, r_gamma));
legend('True CBV','Predicted CBV (Gamma)');

% ---------------------------
% Helper functions
% ---------------------------
function IR_est = IR_analytic(datain, dataout, tshift, IR_length)
    if size(datain,1) ~= size(dataout,1)
        error('Input and output must have same length.');
    end
    datain = datain(tshift+1:end);      % shift input forward
    dataout = dataout(1:end-tshift);    % truncate output
    N = length(datain);
    TL = (1:N);

    if nargin<4
        N_IR = round(N/5);
    else
        if isempty(IR_length==1)
            N_IR = round(N/5); 
        else
            N_IR = IR_length;
        end
    end

    channels = size(dataout,2);
    % Toeplitz matrix
    datain_col = zeros(2*N-1,1);
    datain_col(TL) = datain;
    datain_row = zeros(N_IR,1);
    datain_row(1) = datain_col(1);
    datainM = toeplitz(datain_col,datain_row);

    response = zeros(2*N-1,channels);
    response(TL,:) = dataout(TL,:);
    IR_est.IR = (datainM'*datainM) \ (datainM'*response);
    IR_est.tshift = tshift;
end

function err = gammaconvolve(params, datain, dataout, Fs, HRFDur)
    t = 0:1/Fs:HRFDur;
    a = ((params(2)/params(3))^2*8*log10(2));
    beta = ((params(3)^2)/params(2)/8/log10(2));
    gamma = params(1)*(t/params(2)).^a .* exp((t-params(2))/(-1*beta));

    pred = conv(datain, gamma);
    pred = pred(1:length(dataout));
    err = sum((dataout - pred).^2);
end
