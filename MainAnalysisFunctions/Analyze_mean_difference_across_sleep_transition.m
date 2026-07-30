close all; clc
clearvars -except AnalysisResults
% load('AnalysisResults.mat')
%% SETTINGS
subjects = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};
transitions = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};
nSubj = numel(subjects);
nTrans = numel(transitions);

Fs = 30;
win1_idx = round(15*Fs) : round(25*Fs);   % 15-25s
win2_idx = round(35*Fs) : round(45*Fs);   % 35-45s
%% PREALLOCATE
diff_NE      = nan(nSubj, nTrans);
diff_ACh     = nan(nSubj, nTrans);
diff_CBV     = nan(nSubj, nTrans); 
%% EXTRACT & COMPUTE (average LH+RH into a single CBV time series first)
for s = 1:nSubj
    subj = subjects{s};
    for t = 1:nTrans
        trans = transitions{t};

        % ---- load signals (assumes these fields exist) ----
        NE = AnalysisResults.(subj).Transitions.(trans).GRAB_NE;    
        ACh = AnalysisResults.(subj).Transitions.(trans).GRAB_ACh;
        CBV_NE = AnalysisResults.(subj).Transitions.(trans).NE_CBV;  
        CBV_ACh = AnalysisResults.(subj).Transitions.(trans).ACh_CBV;

        % for CBV we will load the raw values for NEACh009
        if subj == "NEACh009" && trans == "NREMtoREM"
            CBV_NE = mean(AnalysisResults.(subj).Transitions.(trans).NE_CBVRaw([1,3],:));
            CBV_ACh = mean(AnalysisResults.(subj).Transitions.(trans).ACh_CBVRaw([1,3,5],:));
            NE = mean(AnalysisResults.(subj).Transitions.(trans).GRAB_NERaw([1,3],:));  
            ACh = mean(AnalysisResults.(subj).Transitions.(trans).GRAB_AChRaw([1,3,5],:));
        end


        % ---- Ensure vectors are row time-series where needed ----
        NE = sgolayfilt(NE,3,17);
        ACh = sgolayfilt(ACh,3,17);
        CBV_NE =  sgolayfilt(CBV_NE,3,17);
        CBV_ACh =  sgolayfilt(CBV_ACh,3,17);
        CBV = mean(cat(1,CBV_NE,CBV_ACh),1);
        
        % ---- compute window means and difference (35-45 minus 15-25) ----
        diff_NE(s,t)  = mean(NE(win2_idx),'omitnan') - mean(NE(win1_idx),'omitnan');
        diff_ACh(s,t) = mean(ACh(win2_idx),'omitnan') - mean(ACh(win1_idx),'omitnan');
        diff_CBV(s,t)  = mean(CBV(win2_idx),'omitnan') - mean(CBV(win1_idx),'omitnan');
    end
end
%% Prepare data for grouped bar plot
signals = {'NE','ACh','CBV'};
data_all = {diff_NE, diff_ACh, diff_CBV};  
nSig = numel(signals);

% Group means and std
means = nan(nSig, nTrans);
errs  = nan(nSig, nTrans);
for k = 1:nSig
    means(k,:) = mean(data_all{k},1,'omitnan');
    errs(k,:)  = std(data_all{k},0,1,'omitnan');
end

%% Plot grouped bar + subject overlay
scatter_plot = figure('Color','w','Position',[200 200 900 500]); hold on;

% Define custom colors
customColors = [0.4660 0.6740 0.1880;   % NE (greenish)
                0       0.4470 0.7410;  % ACh (blue)
                1       0       0];     % CBV (red)

% Make grouped bars
b = bar(means','grouped'); % trans × signals
for k = 1:nSig
    b(k).FaceColor = customColors(k,:);
end

% Error bars
ngroups = nTrans; nbars = nSig;
groupwidth = min(0.8, nbars/(nbars+1.5));
for t = 1:ngroups
    for k = 1:nbars
        % X coordinate for this bar group
        x = (t - groupwidth/2) + (2*k-1) * groupwidth / (2*nbars);
        errorbar(x, means(k,t), errs(k,t), 'k', 'linestyle','none','LineWidth',1);
    end
end

% Scatter overlay of individuals with jitter + subject-linked lines
jitterAmount = 0.025; % adjust for spread
for s = 1:nSubj
    for t = 1:nTrans
        xvals = zeros(1,nSig);
        yvals = zeros(1,nSig);
        for k = 1:nSig
            % Add small random jitter for scatter points
            xvals(k) = (t - groupwidth/2) + (2*k-1) * groupwidth / (2*nbars) ...
                       + (randn* jitterAmount);
            yvals(k) = data_all{k}(s,t);
        end
        % line linking NE, ACh, CBV for this subject & transition
        plot(xvals, yvals, '-', 'Color',[0.5 0.5 0.5 0.3], 'LineWidth',0.8);

        % scatter points with subject-specific colors
        for k = 1:nSig
            scatter(xvals(k), yvals(k), 40, ...
                'MarkerFaceColor', customColors(k,:), ...
                'MarkerEdgeColor', [0 0 0], ...   % black edge
                'MarkerFaceAlpha', 0.8, ...
                'LineWidth',0.6);
        end
    end
end

set(gca,'XTick',1:nTrans,'XTickLabel',transitions,'XTickLabelRotation',20);
ylabel('\Delta (postTransition - preTransition)');
legend(signals,'Location','Best');
title('State Transition Differences (NE, ACh, CBV)');
box on;
axis square;
rootFolder = pwd;
delim = '\';
    dirpath = [rootFolder delim 'Summary Figures and Structures' delim 'MATLAB Analysis Figures' delim];

    if ~exist(dirpath,'dir')
        mkdir(dirpath);
    end
savefig(scatter_plot,[dirpath '_transition_mean_diference_bar_combined']);
set(scatter_plot,'PaperPositionMode','auto');
print('-painters','-dpdf','-fillpage',[dirpath '_transition_mean_diference_bar_combined'])
close(scatter_plot)
%% Subplot version: one panel per signal
scatter_plot = figure('Color','w','Position',[200 200 1000 800]);

customColors = [0.4660 0.6740 0.1880;   % NE (greenish)
                0       0.4470 0.7410;  % ACh (blue)
                1       0       0];     % CBV (red)

jitterAmount = 0.05; % horizontal jitter for scatter points
ngroups = nTrans; 
nbars = 1; % single signal per subplot
groupwidth = 0.6;

for k = 1:nSig
    subplot(2,2,k); hold on;
    
    % Bar
    bar(1:nTrans, means(k,:), 'FaceColor', customColors(k,:), ...
        'BarWidth', 0.6);
    
    % Error bars
    for t = 1:nTrans
        errorbar(t, means(k,t), errs(k,t), 'k', 'linestyle','none','LineWidth',1);
    end
    
    % Scatter overlay with jitter
    for s = 1:nSubj
        for t = 1:nTrans
            xval = t + randn*jitterAmount; % jitter around bar center
            yval = data_all{k}(s,t);
            
            scatter(xval, yval, 40, ...
                'MarkerFaceColor', customColors(k,:), ...
                'MarkerEdgeColor', [0 0 0], ...
                'MarkerFaceAlpha', 0.8, ...
                'LineWidth', 0.6);
        end
    end
    
    set(gca,'XTick',1:nTrans,'XTickLabel',transitions,'XTickLabelRotation',20);
    ylabel('\Delta (postTransition - preTransition)');
    title(signals{k});
    axis square;
    box on;
end
    savefig(scatter_plot,[dirpath '_transition_mean_diference_scatter']);
    set(scatter_plot,'PaperPositionMode','auto');
    print('-painters','-dpdf','-fillpage',[dirpath '_transition_mean_diference_scatter'])
    close(scatter_plot)
%% Stats with GLME (for NE, ACh, CBV)
fprintf('\n===== GLME (Normal, identity link) for NE, ACh, CBV =====\n\n');
for k = 1:nSig
    data = data_all{k};

    [sub_idx, trans_idx] = ndgrid(1:nSubj, 1:nTrans);
    tbl = table;
    tbl.Subject = categorical(sub_idx(:));
    tbl.Transition = categorical(transitions(trans_idx(:))');
    tbl.Delta = data(:);

    glme = fitglme(tbl, 'Delta ~ Transition + (1|Subject)', ...
                   'Distribution','Normal','Link','identity');

    % fprintf('---- %s ----\n', signals{k});
    % disp(anova(glme));

   % Capture GLME output as string
    coefStr = evalc('disp(glme)');
    
    % Create figure
    glmefig = figure('Color','w','Name',signals{k}, 'Units','normalized', 'OuterPosition',[0 0 1 1]);
    
    % Add textbox
    annotation('textbox', [0 0 1 1], 'String', coefStr, ...
        'Interpreter','none', 'FontName','Courier', 'FontSize',12, ...
        'EdgeColor','none', 'Color',[0 0 0]);  % black text
    
    % Use Painters renderer for vector graphics (good for PDF)
    set(glmefig, 'Renderer', 'painters');
    
    

    savefig(glmefig,[dirpath signals{k} '_GLME_Stats']);
    set(glmefig,'PaperPositionMode','auto');
    print('-painters','-dpdf','-fillpage',[dirpath signals{k} '_GLME_Stats'])

    % Save as PDF
    close(glmefig)


end
%% Save results to workspace
results.diff_NE = diff_NE;
results.diff_ACh = diff_ACh;
results.diff_CBV = diff_CBV;
% assignin('base','TransitionDiffResults',results);  % puts 'TransitionDiffResults' in base workspace