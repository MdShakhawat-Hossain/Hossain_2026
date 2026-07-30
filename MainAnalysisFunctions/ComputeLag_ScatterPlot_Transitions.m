% CombiAChd Code: Compute lag, shift signals, and plot transition scatter plots for selected subjects
clc; close all;
clearvars -except AnalysisResults
% Configuration
sample_rate = 30;
selectedSubjects = {'NEACh059','NEACh061','NEACh065','NEACh066'}; %{'NEACh009','NEACh010','NEACh011','NEAChChR2002','NEAChGi001','NEAChGi002'};%
saveLags = struct();

% Colors and transitions
transitionNames = {'AWAKEtoNREM','NREMtoREM','NREMtoAWAKE','REMtoAWAKE'};
transitionColors = struct( ...
    'AWAKEtoNREM', {{'k','c'}}, ...
    'NREMtoREM', {{'c','r'}}, ...
    'NREMtoAWAKE', {{'c','k'}}, ...  % early, late
    'REMtoAWAKE', {{'r','k'}});

% Legend mapping based on early/late portions of transitions
legendLabels = struct( ...
    'AWAKEtoNREM', {{'AWAKE', 'NREM'}}, ...
    'NREMtoREM', {{'NREM', 'REM'}}, ...
    'NREMtoAWAKE', {{'NREM', 'AWAKE'}}, ...
    'REMtoAWAKE', {{'REM', 'AWAKE'}});

hScatter = figure('Name', 'Transition Scatter Plots (Shifted CBV)', 'NumberTitle','off');
legendDrawn = false(1, length(transitionNames));

for s = 1:length(selectedSubjects)
    subjID = selectedSubjects{s};

    %% ---- 1. Compute lag using Stim signals ----
    try
        GCaMP = AnalysisResults.(subjID).Stim.P_NE.RPadSol.GFP.GFP;
        CBV   = AnalysisResults.(subjID).Stim.P_NE.RPadSol.CBV.CBV;
    catch
        warning('Skipping %s: missing Stim data', subjID);
        continue;
    end

    minLen = min(length(GCaMP), length(CBV));
    GCaMP = GCaMP(1:minLen);
    CBV = CBV(1:minLen);
    plot_time = (1:length(GCaMP))./sample_rate;

    [xcorr_vals, lags] = xcorr(GCaMP - mean(GCaMP), CBV - mean(CBV), 'coeff');
    [~, maxIdx] = max(abs(xcorr_vals));
    bestLag = lags(maxIdx);
    maxcorr = xcorr_vals(maxIdx);

    saveLags.(subjID).bestLag = bestLag;
    saveLags.(subjID).maxcorr = maxcorr;

    %% ---- 2. Plot original and shifted signals ----
    %{
    hLag = figure('Name', sprintf('Lag Analysis: %s', subjID), 'NumberTitle', 'off');

    subplot(3,1,1);
    plot(plot_time, GCaMP, 'b'); yyaxis right; plot(plot_time, CBV, 'r');
    title(sprintf('%s - Original', subjID)); grid on; xlim([0 30]);

    subplot(3,1,2);
    plot(lags/sample_rate, xcorr_vals, 'k');
    title('Cross-correlation'); grid on;

     % Shift CBV
    if bestLag > 0
        CBV_shifted = [CBV(bestLag+1:end), nan(1,bestLag)];
    elseif bestLag < 0
        CBV_shifted = [nan(1,-bestLag), CBV(1:end+bestLag)];
    else
        CBV_shifted = CBV;
    end

    subplot(3,1,3);
    plot(plot_time, GCaMP, 'b'); yyaxis right; plot(plot_time, CBV_shifted, 'r');
    title(sprintf('Shifted CBV by %d samples', bestLag)); grid on; xlim([0 30]);
       
    % Save Lag Analysis figure
    % savefig(hLag, fullfile(pwd, sprintf('%s_LagAnalysis.fig', subjID)));
    % print(hLag, fullfile(pwd, sprintf('%s_LagAnalysis.pdf', subjID)), '-dpdf', '-painters');
    %}

    %% ---- 3. Scatter plots for transitions using lag ----
    for t = 1:length(transitionNames)
        transName = transitionNames{t};
        colors = transitionColors.(transName);
        labels = legendLabels.(transName);

        try
            GCaMP_trans = AnalysisResults.(subjID).Transitions.(transName).GRAB_ACh;
            CBV_trans = AnalysisResults.(subjID).Transitions.(transName).ACh_CBV;
        catch
            warning('%s missing transition %s', subjID, transName);
            continue;
        end

        % Apply shift to CBV_trans
        if bestLag > 0
            CBV_shifted_trans = [CBV_trans(bestLag+1:end), nan(1, bestLag)];
        elseif bestLag < 0
            CBV_shifted_trans = [nan(1, -bestLag), CBV_trans(1:end+bestLag)];
        else
            CBV_shifted_trans = CBV_trans;
        end

        subplot(2,2,t);
        hold on;
        h1 = scatter(GCaMP_trans(1:900), CBV_shifted_trans(1:900), 5, colors{1}, 'filled');
        h2 = scatter(GCaMP_trans(901:1800), CBV_shifted_trans(901:1800), 5, colors{2}, 'filled');
        title(transName, 'Interpreter','none');
        xlabel('CaMKIIa'); ylabel('CBV'); axis square;

        % Only add legend for first subject
        if s == 4 && ~legendDrawn(t)
            legend([h1, h2], labels, 'Location','best');
            legendDrawn(t) = true;
        end
    end
end
    %% Save Transition Scatter figure
    dirpath = fullfile(pwd,sprintf('AnalysisFigure'));
    if ~exist(dirpath,'dir')
        mkdir(dirpath);
    end
    savefig(hScatter, fullfile(dirpath, sprintf('CaMKIIa_CBV_Scatter.fig')));
    set(hScatter,'PaperPositionMode','auto');
    print(hScatter, fullfile(dirpath, sprintf('CaMKIIa_CBV_Scatter.pdf')), '-dpdf','-fillpage', '-painters');
    % 
    %     savefig(summaryFigure_D,[dirpath ManipulationType '_Transition_CBV_vs_GFP_Sleep_CI_CaMKIIa']);
    % set(summaryFigure_D,'PaperPositionMode','auto');
    % print('-painters','-dpdf','-fillpage',[dirpath ManipulationType '_Transition_CBV_vs_GFP_Sleep_CI_CaMKIIa'])
