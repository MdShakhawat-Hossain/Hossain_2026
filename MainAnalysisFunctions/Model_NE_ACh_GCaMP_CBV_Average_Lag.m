clc; close all

% === INPUT ===
subjectIDs = {'NEACh061', 'NEACh062', 'NEACh065'};
transitions = {'AWAKEtoNREM', 'NREMtoREM', 'NREMtoAWAKE', 'REMtoAWAKE'};

% === COMPUTE AVERAGE LAG ACROSS SUBJECTS ===
subject_lags = zeros(size(subjectIDs));
for s = 1:numel(subjectIDs)
    subjID = subjectIDs{s};
    
    stimNE    = AnalysisResults.(subjID).Stim.P_NE.LPadSol.GFP.GFP(:);
    stimACh   = AnalysisResults.(subjID).Stim.P_ACh.LPadSol.GFP.GFP(:);
    stimGCaMP = AnalysisResults.(subjID).Stim.P_ACh.LPadSol.GFP.GFP(:);  % replace with correct GCaMP field if different
    stimCBV   = AnalysisResults.(subjID).Stim.P_ACh.LPadSol.CBV.CBV(:);

    [cNE, lags] = xcorr(stimNE, stimCBV, 300, 'coeff');
    [cACh, ~]   = xcorr(stimACh, stimCBV, 300, 'coeff');
    [cG, ~]     = xcorr(stimGCaMP, stimCBV, 300, 'coeff');

    [~, idxNE]  = max(abs(cNE));
    [~, idxACh] = max(abs(cACh));
    [~, idxG]   = max(abs(cG));

    lagNE  = abs(lags(idxNE));
    lagACh = abs(lags(idxACh));
    lagG   = abs(lags(idxG));

    subject_lags(s) = round(mean([lagNE, lagACh, lagG]));
end

mean_L = round(mean(subject_lags));
fprintf('Average lag used across subjects: %d samples\n', mean_L);

% === SETUP PLOT ===
nSubjects = numel(subjectIDs);
nTrans = numel(transitions);
figure;
plotCount = 1;

for s = 1:nSubjects
    subjID = subjectIDs{s};

    for t = 1:nTrans
        trans = transitions{t};
        try
            NE    = AnalysisResults.(subjID).Transitions.(trans).GRAB_NE(:);
            ACh   = AnalysisResults.(subjID).Transitions.(trans).GRAB_ACh(:);
            GCaMP = AnalysisResults.(subjID).Transitions.(trans).GCaMP(:);  % replace if needed
            CBV   = AnalysisResults.(subjID).Transitions.(trans).NE_CBV(:);
        catch
            fprintf('Missing data for %s - %s\n', subjID, trans);
            continue
        end

        if ~isequal(length(NE), length(ACh), length(GCaMP), length(CBV)), continue; end

        T = length(CBV);
        valid_start = mean_L + 1;
        Y = CBV(valid_start:end);

        % Design matrix: lagged NE, ACh, GCaMP
        X = zeros(T - mean_L, 3*(mean_L + 1));
        for lag = 0:mean_L
            X(:, lag + 1)                   = NE(valid_start - lag : T - lag);          % NE
            X(:, mean_L + 1 + lag)          = ACh(valid_start - lag : T - lag);         % ACh
            X(:, 2*(mean_L + 1) + lag)      = GCaMP(valid_start - lag : T - lag);       % GCaMP
        end

        % Add intercept
        X = [X, ones(size(X,1),1)];

        % Fit linear model
        beta = pinv(X) * Y;
        Y_pred = X * beta;
        R2 = 1 - sum((Y - Y_pred).^2) / sum((Y - mean(Y)).^2);

        % Plot
        subplot(nSubjects, nTrans, plotCount);
        plot(Y, 'k'); hold on; plot(Y_pred, 'r');
        title(sprintf('%s-%s\nR² = %.3f', subjID, trans, R2));
        axis tight; xticks([]); yticks([]);
        plotCount = plotCount + 1;
    end
end

sgtitle('CBV Prediction from Lagged NE + ACh + GCaMP (Avg Lag)');
