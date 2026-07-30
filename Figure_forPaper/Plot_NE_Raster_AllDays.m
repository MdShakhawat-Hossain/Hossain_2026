%% ===================== GRAB-NE trial-by-trial raster/imagesc, all days =====================
clc; close all
Fs = 30;

fileDates = EventData.GFP.P_NE.stim.fileDates;
solNames  = EventData.GFP.P_NE.stim.solenoidName;

% Use all days
AllDays_idx = true(size(fileDates));

idx.RPadSol = find(AllDays_idx & strcmp(solNames, 'RPadSol'));
idx.LPadSol = find(AllDays_idx & strcmp(solNames, 'LPadSol'));
idx.AudSol  = find(AllDays_idx & strcmp(solNames, 'AudSol'));

% stimNames  = {'RPadSol','LPadSol','AudSol'};
% stimTitles = {'RPadSol','LPadSol','AudSol'};

% stimNames  = {'AudSol'};
% stimTitles = {'AudSol'};

stimNames  = {'RPadSol'};
stimTitles = {'Sensory Stimulation'};

fontName = 'Arial';
fontSizeAx = 16;
fontSizeLab = 18;
fontSizeTitle = 18;

xWin = [-15 15];

% 3rd-order low-pass filter for NE signal (<1 Hz)
lpCutoff = 1;   % Hz
lpOrder  = 3;
[bLP,aLP] = butter(lpOrder, lpCutoff/(Fs/2), 'low');

figH = figure('Color','w','Position',[100 100 850 950]);
tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

for s = 1:numel(stimNames)

    thisIdx = idx.(stimNames{s});

    ax = nexttile(tlo); hold(ax,'on');

    if isempty(thisIdx)
        title(ax,[stimTitles{s} ': no events'], ...
            'FontName',fontName,'FontSize',fontSizeTitle);
        axis(ax,'off');
        continue
    end

    % EventData is time x trials → convert to trials x time
    NE = EventData.GFP.P_NE.stim.data(:,thisIdx)';
    % Low-pass filter each trial along time dimension
    NE = filtfilt(bLP, aLP, NE')';
    
    nT = size(NE,2);

    % 30 s epoch with stim at 15 s
    t = (0:nT-1)/Fs - 15;

    keepT = t >= xWin(1) & t <= xWin(2);

    imagesc(ax, t(keepT), [1 size(NE,1)], NE(:,keepT));
        
    clim(ax, [-2 6]);  
    colormap(ax,'parula');
    colorbar(ax);

    xlim(ax,xWin);
    xticks(ax, xWin(1):5:xWin(2));
    ax.XAxis.TickLabelRotation = 0;

    ylim(ax,[1 size(NE,1)]);
    yticks(ax, 1:5:size(NE,1));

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

sgtitle(tlo,'GRAB-NE trial-by-trial response - all days', ...
    'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

saveDir = pwd;
stub = 'GRABNE_TrialRaster_AllDays';

print(figH, fullfile(saveDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
savefig(figH, fullfile(saveDir,[stub '.fig']));