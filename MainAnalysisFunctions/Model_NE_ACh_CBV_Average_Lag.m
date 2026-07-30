% clc; close all
clearvars -except AnalysisResults
% === INPUT ===
subjectIDs = {'NEACh011'};
transitions = {'AWAKEtoNREM', 'NREMtoREM', 'NREMtoAWAKE', 'REMtoAWAKE'};

% === COMPUTE AVERAGE LAG ACROSS SUBJECTS ===
subject_lags = zeros(size(subjectIDs));
for s = 1:numel(subjectIDs)
    subjID = subjectIDs{s};
    stimNE  = AnalysisResults.(subjID).Stim.P_NE.LPadSol.GFP.GFP;
    stimACh = AnalysisResults.(subjID).Stim.P_ACh.LPadSol.GFP.GFP;
    stimCBV = AnalysisResults.(subjID).Stim.P_NE.LPadSol.CBV.CBV;

    % Cross-correlation for each predictor
    [cNE, lags]  = xcorr(stimNE(:), stimCBV(:), 300, 'coeff');
    [cACh, ~] = xcorr(stimACh(:), stimCBV(:), 300, 'coeff');

    % Use average of best NE and ACh lags
    [~, idxNE] = max(abs(cNE));
    [~, idxACh] = max(abs(cACh));
    lagNE = abs(lags(idxNE));
    lagACh = abs(lags(idxACh));

    subject_lags(s) = round(mean([lagNE, lagACh]));
end

mean_L = round(mean(subject_lags));
fprintf('Average lag used across subjects: %d samples\n', mean_L);

% === SETUP PLOT ===
nSubjects = numel(subjectIDs);
nTrans = numel(transitions);
hPredict = figure;
plotCount = 1;

for s = 1:nSubjects
    subjID = subjectIDs{s};

    for t = 1:nTrans
        trans = transitions{t};
        try
            NE  = AnalysisResults.(subjID).Transitions.(trans).GRAB_NE(:);
            ACh = AnalysisResults.(subjID).Transitions.(trans).GRAB_ACh(:);
            CBV = AnalysisResults.(subjID).Transitions.(trans).NE_CBV(:);
        catch
            fprintf('Missing data for %s - %s\n', subjID, trans);
            continue
        end

        if ~isequal(length(NE), length(ACh), length(CBV)), continue; end

        T = length(CBV);
        valid_start = mean_L + 1;
        Y = CBV(valid_start:end);

        % Design matrix: lagged NE and ACh
        X = zeros(T - mean_L, 2*(mean_L + 1));
        for lag = 0:mean_L
            X(:, lag + 1) = NE(valid_start - lag : T - lag);                     % NE lags
            X(:, mean_L + 1 + lag) = ACh(valid_start - lag : T - lag);          % ACh lags
        end

        X = [X, ones(size(X,1),1)];  % Add intercept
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

sgtitle('CBV Prediction from Lagged NE & ACh');

    %% Save Transition Scatter figure
    dirpath = fullfile(pwd,sprintf('AnalysisFigure'));
    if ~exist(dirpath,'dir')
        mkdir(dirpath);
    end
    savefig(hPredict, fullfile(dirpath, sprintf('NE_ACh_Predict_CBV.fig')));
    set(hPredict,'PaperPositionMode','auto');
    print(hPredict, fullfile(dirpath, sprintf('NE_ACh_Predict_CBV.pdf')), '-dpdf','-fillpage', '-painters');
