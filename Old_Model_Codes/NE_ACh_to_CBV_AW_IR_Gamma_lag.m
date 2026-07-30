clearvars -EXCEPT AnalysisResults;
close all; 
clc;

fs = 30;                  % sampling rate [Hz]
time_segment = ((5*fs)+1) : (25*fs);

NEStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.GFP.GFP(time_segment);
CBVStimR = AnalysisResults.NEACh009.Stim.P_NE.RPadSol.CBV.CBV(time_segment);
train_NE = NEStimR(:);   % Input (NE)
train_CBV = CBVStimR(:);  % Output (CBV)

%% --- PARAMETERS ---
HRFParams.offset = 0;   % seconds (IR/gamma captures lag)
HRFParams.dur    = 15;  % HRF duration in seconds

lead_sec = 1;          % positive: NE leads CBV by 2 sec
% lead_samples = round(lead_sec*fs);

%% --- Step 1: Estimate HRF using analytic deconvolution ---
IR_est = IR_analytic(train_NE, train_CBV, ...
    HRFParams.offset*fs, HRFParams.dur*fs);

HRF_est = sgolayfilt(IR_est.IR', 3, fs+1); % smooth
timevec = (1:length(HRF_est))/fs - HRFParams.offset;

figure;
plot(timevec, HRF_est, 'k', 'LineWidth', 2);
xlabel('Time (s)'); ylabel('HRF (a.u.)');
title('Estimated HRF (IR analytic)');

%% --- Step 2: Fit Gamma kernel to estimated HRF ---
options = optimset('MaxFunEvals',2e3,'MaxIter',2e3,'TolFun',1e-7,'TolX',1e-7);
initvals = [0.5, 1, 1];    % [amplitude, peak, width]
HRFDur   = HRFParams.dur;  % seconds

[gam_params,~,~] = fminsearch(@(x) gamma_fit_error(x, HRF_est, fs, HRFDur), ...
    initvals, options);

t_hrf = 0:1/fs:HRFDur;
a     = ((gam_params(2)/gam_params(3))^2*8*log10(2));
beta  = ((gam_params(3)^2)/gam_params(2)/8/log10(2));
gamma_HRF = gam_params(1) * (t_hrf/gam_params(2)).^a .* exp((t_hrf-gam_params(2))/(-1*beta));

figure;
plot(timevec, HRF_est/max(HRF_est), 'k', 'LineWidth', 2); hold on;
plot(t_hrf, gamma_HRF/max(gamma_HRF), 'r', 'LineWidth', 2);
xlabel('Time (s)'); ylabel('Normalized HRF');
legend('IR analytic','Gamma fit');
title('Gamma fit to estimated HRF');

%% --- Step 3: Shift NE signal to lead CBV ---
lead_samples = round(lead_sec * fs); 
NE_shifted = shift_signal(train_NE, lead_samples);

%% --- Step 4: Predict CBV using Gamma kernel ---
CBV_pred = conv(NE_shifted, gamma_HRF, 'full');
CBV_pred = CBV_pred(1:length(train_NE)); % truncate

t = (1:length(CBV_pred))/fs;
figure;
% plot(t, zscore(train_CBV), 'k', 'LineWidth', 2); yyaxis right
plot(t, zscore(CBV_pred), 'r', 'LineWidth', 2);
yyaxis right 
plot(t, zscore(NE_shifted), 'b', 'LineWidth', 2);
xlabel('Time (s)'); ylabel('CBV (z-score)');
legend('True CBV','Predicted CBV','NE (shifted)');
title(sprintf('NE → CBV prediction using Gamma kernel (lead %0.1fs)', lead_sec));

%% --- Helper functions ---

function x_shifted = shift_signal(x, s)
    N = length(x);
    
    if s >= N
        % Positive shift bigger than vector -> all zeros
        x_shifted = zeros(N,1);
    elseif s <= -N
        % Negative shift bigger than vector -> all zeros
        x_shifted = zeros(N,1);
    elseif s >= 0
        % Positive shift: prepend s zeros, remove last s samples
        x_shifted = [zeros(s,1); x(1:end-s)];
    else
        % Negative shift: remove first -s samples, append -s zeros
        x_shifted = [x(-s+1:end); zeros(-s,1)];
    end
end

function IR_est=IR_analytic(datain,dataout,tshift,IR_length)
    if size(datain,1)~=size(dataout,1)
        error('Input and output should be of same lengths.');
    end
    datain=datain(tshift+1:end); % shift input forward
    dataout=dataout(1:end-tshift); % truncate output
    N=length(datain);
    TL=1:N;
    if nargin<4
        N_IR=round(N/5);
    else
        if isempty(IR_length)
            N_IR=round(N/5);
        else
            N_IR=IR_length;
        end
    end
    channels=size(dataout,2);
    datain_col=zeros(2*N-1,1);
    datain_col(TL)=datain;
    datain_row=zeros(N_IR,1);
    datain_row(1)=datain_col(1);
    datainM=toeplitz(datain_col,datain_row);
    response=zeros(2*N-1,channels);
    response(TL,:)=dataout(TL,:);
    IR_est.IR = (datainM'*datainM)\(datainM'*response);
    IR_est.tshift=tshift;
end

function err = gamma_fit_error(params, HRFest, fs, HRFDur)
    t = 0:1/fs:HRFDur;
    a = ((params(2)/params(3))^2*8*log10(2));
    beta = ((params(3)^2)/params(2)/8/log10(2));
    gamma = params(1)*(t/params(2)).^a .* exp((t-params(2))/(-1*beta));
    gamma = gamma(:);

    HRFest = HRFest(:);
    len = min(length(HRFest), length(gamma));
    HRFest = HRFest(1:len);
    gamma = gamma(1:len);

    err = sum((zscore(HRFest) - zscore(gamma)).^2); 
end
