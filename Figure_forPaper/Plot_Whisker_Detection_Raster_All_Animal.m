%% ===================== Dot raster for all animals and all days =====================
clc; close all

rootDir = 'D:\NEACh';

animalIDs = { ...
    'NEACh009', ...
    'NEACh010', ...
    'NEACh011' ...
    };  % <-- edit this list

Fs = 30;

preWin = [-5 -1];
thresh = 1;

stimNames  = {'RPadSol','LPadSol','AudSol'};
stimTitles = {'RPadSol','LPadSol','AudSol'};

colWhisk = [237 184 32]/255;

fontName = 'Arial';
fontSizeAx = 16;
fontSizeLab = 18;
fontSizeTitle = 18;

for aa = 1:numel(animalIDs)

    animalID = animalIDs{aa};
    dataDir = fullfile(rootDir, animalID, 'CombinedImaging');

    eventFile = fullfile(dataDir, [animalID '_EventData.mat']);

    if exist(eventFile,'file') ~= 2
        warning('Missing EventData file: %s', eventFile);
        continue
    end

    fprintf('Loading %s\n', eventFile);
    S = load(eventFile,'EventData');

    if ~isfield(S,'EventData')
        warning('No EventData variable in %s', eventFile);
        continue
    end

    EventData = S.EventData;

    if ~isfield(EventData,'whiskerAngle') || ...
       ~isfield(EventData.whiskerAngle,'stim') || ...
       ~isfield(EventData.whiskerAngle.stim,'fileDates') || ...
       ~isfield(EventData.whiskerAngle.stim,'solenoidName') || ...
       ~isfield(EventData.whiskerAngle.stim,'data')

        warning('%s missing EventData.whiskerAngle.stim fields.', animalID);
        continue
    end

    fileDates = EventData.whiskerAngle.stim.fileDates;
    solNames  = EventData.whiskerAngle.stim.solenoidName;

    uniqueDays = unique(fileDates);

    saveDir = fullfile(dataDir, 'DetectedWhiskerMovement_DotRaster');

    if ~exist(saveDir,'dir')
        mkdir(saveDir);
    end

    for dd = 1:numel(uniqueDays)

        thisDay = uniqueDays{dd};
        Day_idx = strcmp(fileDates, thisDay);

        figH = figure('Color','w','Position',[100 100 850 950]);
        tlo = tiledlayout(figH,3,1,'TileSpacing','compact','Padding','compact');

        anyData = false;

        for s = 1:numel(stimNames)

            thisIdx = find(Day_idx & strcmp(solNames, stimNames{s}));

            ax = nexttile(tlo); hold(ax,'on');

            if isempty(thisIdx)
                title(ax, sprintf('%s: no events', stimTitles{s}), ...
                    'FontName',fontName,'FontSize',fontSizeTitle);
                axis(ax,'off');
                continue
            end

            % EventData is time x trials -> convert to trials x time
            WA = EventData.whiskerAngle.stim.data(:,thisIdx)';

            nT = size(WA,2);

            % 30 s epoch with stim at 15 s
            t = (0:nT-1)/Fs - 15;

            preIdx = t >= preWin(1) & t < preWin(2);

            if ~any(preIdx)
                title(ax, sprintf('%s: no baseline window', stimTitles{s}), ...
                    'FontName',fontName,'FontSize',fontSizeTitle);
                axis(ax,'off');
                continue
            end

            % Movement: frame-to-frame change
            dWA = [zeros(size(WA,1),1), abs(diff(WA,1,2))];

            % Baseline stats per trial
            baseMean = mean(dWA(:,preIdx),2,'omitnan');
            baseStd  = std(dWA(:,preIdx),0,2,'omitnan');
            baseStd(baseStd == 0 | isnan(baseStd)) = NaN;

            % Z-score movement relative to baseline
            moveZ = (dWA - baseMean) ./ baseStd;

            % Binary movement detection
            BW = moveZ > thresh;

            [trialIdx, timeIdx] = find(BW);

            t_events = t(timeIdx);
            trial_events = trialIdx;

            keep = t_events >= -1 & t_events <= 4;
            t_events = t_events(keep);
            trial_events = trial_events(keep);

            scatter(ax, t_events, trial_events, ...
                9, colWhisk, ...
                'filled', ...
                'MarkerFaceAlpha',0.85, ...
                'MarkerEdgeAlpha',0.85);

            xlim(ax,[-1 4]);
            ylim(ax,[0 size(BW,1)+1]);

            ylabel(ax,'Event Number','FontName',fontName,'FontSize',fontSizeLab);
            title(ax,stimTitles{s},'FontName',fontName,'FontSize',fontSizeTitle);

            if s == numel(stimNames)
                xlabel(ax,'Peri-stimulus time (s)','FontName',fontName,'FontSize',fontSizeLab);
            end

            box(ax,'off');
            grid(ax,'off');
            axis(ax,'square');
            set(ax,'FontName',fontName,'FontSize',fontSizeAx,'TickDir','out');

            anyData = true;
        end

        sgtitle(tlo, sprintf('%s %s detected whisker movement', animalID, thisDay), ...
            'FontName',fontName,'FontSize',fontSizeTitle,'FontWeight','bold');

        if anyData
            stub = sprintf('%s_DetectedWhiskerMovement_DotRaster_%s', animalID, thisDay);

            print(figH, fullfile(saveDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
            savefig(figH, fullfile(saveDir,[stub '.fig']));

            fprintf('Saved %s\n', fullfile(saveDir,[stub '.pdf']));
        else
            close(figH);
            fprintf('No data for %s %s. Figure not saved.\n', animalID, thisDay);
        end

    end
end