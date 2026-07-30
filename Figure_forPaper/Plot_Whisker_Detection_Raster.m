%% ===================== Dot raster: detected whisker movement =====================
clc; close all
Fs = 30;

fileDates = EventData.whiskerAngle.stim.fileDates;
solNames  = EventData.whiskerAngle.stim.solenoidName;

Day_idx = strcmp(fileDates, 'Sep24'); %'Sep28' 'Sep28' 'Sep28' 'Sep28'

idx.RPadSol = find(Day_idx & strcmp(solNames, 'RPadSol'));
idx.LPadSol = find(Day_idx & strcmp(solNames, 'LPadSol'));
idx.AudSol  = find(Day_idx & strcmp(solNames, 'AudSol'));

% stimNames  = {'RPadSol','LPadSol','AudSol'};
% stimTitles = {'RPadSol','LPadSol','AudSol'};

% stimNames  = {'AudSol'};
% stimTitles = {'AudSol'};

stimNames  = {'LPadSol'};
stimTitles = {'Sensory Stimulation'};

preWin = [-5 -1];
thresh = 2;
xWin = [-15 15];
colWhisk = [237 184 32]/255;

fontName = 'Arial';
fontSizeAx = 16;
fontSizeLab = 18;
fontSizeTitle = 18;

figH = figure('Color','w','Position',[100 100 850 950]);
tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

for s = 1:numel(stimNames)

    thisIdx = idx.(stimNames{s});

    % EventData is time x trials → convert to trials x time
    WA = EventData.whiskerAngle.stim.data(:,thisIdx)';

    nT = size(WA,2);

    % 30 s epoch with stim at 15 s
    t = (0:nT-1)/Fs - 15;

    preIdx = t >= preWin(1) & t < preWin(2);

    % Movement (frame-to-frame change)
    dWA = [zeros(size(WA,1),1), abs(diff(WA,1,2))];

    % Baseline stats
    baseMean = mean(dWA(:,preIdx),2,'omitnan');
    baseStd  = std(dWA(:,preIdx),0,2,'omitnan');
    baseStd(baseStd == 0 | isnan(baseStd)) = NaN;

    % Z-score movement
    moveZ = (dWA - baseMean) ./ baseStd;

    % Binary movement detection
    BW = moveZ > thresh;

    %% -------- Dot raster --------
    ax = nexttile(tlo); hold(ax,'on');

    [trialIdx, timeIdx] = find(BW);

    t_events = t(timeIdx);
    trial_events = trialIdx;

    % Focus on peri-stim window like paper
    keep = t_events >= -15 & t_events <= 15;
    t_events = t_events(keep);
    trial_events = trial_events(keep);

    scatter(ax, t_events, trial_events, ...
        9, colWhisk, ...
        'filled', ...
        'MarkerFaceAlpha',0.85, ...
        'MarkerEdgeAlpha',0.85);

    xlim(ax,xWin); xticks(ax, xWin(1):5:xWin(2)); ax.XAxis.TickLabelRotation = 0;
    % ylim(ax,[1 size(BW,1)]); yticks(ax, 1:2:size(BW,1));
    
    ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
    title(ax,stimTitles{s},'FontName',fontName,'FontSize',fontSizeTitle);

    if s == numel(stimNames)
        xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab);
    end

    box(ax,'off');
    grid(ax,'off');
    axis(ax,'square');
    set(ax,'FontName',fontName,'FontSize',fontSizeAx,'TickDir','out');
end

sgtitle(tlo,'Detected whisker movement', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

% Optional save
saveDir = pwd;
stub = 'DetectedWhiskerMovement_DotRaster_Sep24';

print(figH, fullfile(saveDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
savefig(figH, fullfile(saveDir,[stub '.fig']));