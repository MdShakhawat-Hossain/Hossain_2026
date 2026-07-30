clc; close all
subjectIDs = {'NEACh061'};
transitions = {'AWAKEtoNREM', 'NREMtoREM', 'NREMtoAWAKE', 'REMtoAWAKE'};

% --- Get subject-specific lags ---
subject_lags = zeros(size(subjectIDs));
for s = 1:numel(subjectIDs)
    stimGCaMP = AnalysisResults.(subjectIDs{s}).Stim.P_NE.LPadSol.GFP.GFP;
    stimCBV   = AnalysisResults.(subjectIDs{s}).Stim.P_NE.LPadSol.CBV.CBV;
    [c, l] = xcorr(stimGCaMP(:), stimCBV(:), 300, 'coeff');
    [~, idx] = max(abs(c));
    subject_lags(s) = abs(l(idx));
end
mean_L = round(mean(subject_lags));
fprintf('Average lag used: %d\n', mean_L);

nSubjects = numel(subjectIDs);
nTrans = numel(transitions);
hPredict = figure;
plotCount = 1;

for s = 1:nSubjects
    subjID = subjectIDs{s};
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
        valid_start = mean_L + 1;

        Y = CBV(valid_start:end);
        X = zeros(T - mean_L, mean_L + 1);
        for lag = 0:mean_L
            X(:, lag + 1) = GCaMP(valid_start - lag : T - lag);
        end
        X = [X, ones(size(X,1),1)];
        beta = pinv(X) * Y;
        Y_pred = X * beta;
        R2 = 1 - sum((Y - Y_pred).^2) / sum((Y - mean(Y)).^2);

        subplot(nSubjects, nTrans, plotCount);
        plot_time =  (1:length(Y))./30;
        plot(plot_time,Y, 'k'); hold on; plot(plot_time,Y_pred, 'r');
        title(sprintf('%s\nR²=%.3f', trans, R2));
        axis square; 
        xlabel('time (seconds)');
        ylabel('CBV \Delta F/F');
        legend('Original CBV','Predicted CBV','Location','best')
        plotCount = plotCount + 1;
    end
end
sgtitle('CBV Prediction from Lagged CaMKIIa');

    %% Save Transition Scatter figure
    dirpath = fullfile(pwd,sprintf('AnalysisFigure'));
    if ~exist(dirpath,'dir')
        mkdir(dirpath);
    end
    savefig(hPredict, fullfile(dirpath, sprintf('CaMKIIa_Predict_CBV.fig')));
    set(hPredict,'PaperPositionMode','auto');
    print(hPredict, fullfile(dirpath, sprintf('CaMKIIa_Predict_CBV.pdf')), '-dpdf','-fillpage', '-painters');
