clc; close all
subjectIDs = {'NEACh066', 'NEACh065'};
transitions = {'AWAKEtoNREM', 'NREMtoREM', 'NREMtoAWAKE', 'REMtoAWAKE'};

nSubjects = numel(subjectIDs);
nTrans = numel(transitions);
figure;
plotCount = 1;

for s = 1:nSubjects
    subjID = subjectIDs{s};

    % --- Estimate best lag for this subject from stim data ---
    stimGCaMP = AnalysisResults.(subjID).Stim.P_ACh.LPadSol.GFP.GFP;
    stimCBV   = AnalysisResults.(subjID).Stim.P_ACh.LPadSol.CBV.CBV;
    [xcorr_vals, lags] = xcorr(stimGCaMP(:), stimCBV(:), 300, 'coeff');
    [~, idx] = max(abs(xcorr_vals));
    best_lag = lags(idx);
    L = abs(best_lag);

    for t = 1:nTrans
        trans = transitions{t};
        try
            GCaMP = AnalysisResults.(subjID).Transitions.(trans).GRAB_NE(:);
            CBV   = AnalysisResults.(subjID).Transitions.(trans).NE_CBV(:);
        catch
            fprintf('Missing data: %s - %s\n', subjID, trans); continue
        end

        if length(GCaMP) ~= length(CBV), continue, end
        T = length(CBV);
        valid_start = L + 1;

        Y = CBV(valid_start:end);
        X = zeros(T - L, L + 1);
        for lag = 0:L
            X(:, lag + 1) = GCaMP(valid_start - lag : T - lag);
        end
        X = [X, ones(size(X,1),1)];
        beta = pinv(X) * Y;
        Y_pred = X * beta;
        R2 = 1 - sum((Y - Y_pred).^2) / sum((Y - mean(Y)).^2);

        subplot(nSubjects, nTrans, plotCount);
        plot(Y, 'k'); hold on; plot(Y_pred, 'r');
        title(sprintf('%s-%s\nR²=%.3f', subjID, trans, R2));
        axis tight; xticks([]); yticks([]);
        plotCount = plotCount + 1;
    end
end
sgtitle('CBV Prediction | Subject-wise Lags');
