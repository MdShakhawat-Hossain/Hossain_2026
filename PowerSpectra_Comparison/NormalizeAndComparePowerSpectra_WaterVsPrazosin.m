function ComparePSD = NormalizeAndComparePowerSpectra_WaterVsPrazosin(waterMatFile, prazosinMatFile, saveFolder)
% NormalizeAndComparePowerSpectra_WaterVsPrazosin
% -------------------------------------------------------------------------
% Load saved Hourly PSD files from Water and Prazosin experiments.
% Normalize Prazosin by Water using the mean Water PSD of the matching hour.
%
% Produces 1x2 subplot per signal:
%   subplot 1: raw Water vs Prazosin
%   subplot 2: normalized Prazosin / Water
%
% Saves .fig, .png, .pdf
%
% Example:
%   waterMatFile = 'H:\CaMKIIa_Pharmacology\Water\HourlyPowerSpectra.mat';
%   prazosinMatFile = 'H:\CaMKIIa_Pharmacology\Prazosin\HourlyPowerSpectra.mat';
%   saveFolder = 'H:\CaMKIIa_Pharmacology\Compare_Water_vs_Prazosin';
%   ComparePSD = NormalizeAndComparePowerSpectra_WaterVsPrazosin(waterMatFile,prazosinMatFile,saveFolder);
% -------------------------------------------------------------------------

if exist(saveFolder,'dir') ~= 7
    mkdir(saveFolder);
end

tmpW = load(waterMatFile,'HourlyPSD');
tmpP = load(prazosinMatFile,'HourlyPSD');

HourlyPSD_Water = tmpW.HourlyPSD;
HourlyPSD_Prazosin = tmpP.HourlyPSD;

signalNames = HourlyPSD_Water.meta.signalNames;
ComparePSD = struct();
ComparePSD.meta.waterMatFile = waterMatFile;
ComparePSD.meta.prazosinMatFile = prazosinMatFile;
ComparePSD.meta.created = datestr(now);

for ss = 1:numel(signalNames)
    signalName = signalNames{ss};

    if ~isfield(HourlyPSD_Water.hourly,signalName) || ~isfield(HourlyPSD_Prazosin.hourly,signalName)
        continue
    end

    waterEntries = HourlyPSD_Water.hourly.(signalName).entries;
    prazEntries  = HourlyPSD_Prazosin.hourly.(signalName).entries;

    if isempty(waterEntries) || isempty(prazEntries)
        continue
    end

    waterHours = [waterEntries.relHour];
    prazHours  = [prazEntries.relHour];
    commonHours = intersect(unique(waterHours), unique(prazHours));

    if isempty(commonHours)
        continue
    end

    ComparePSD.(signalName).hours = commonHours;
    ComparePSD.(signalName).Water = struct();
    ComparePSD.(signalName).Prazosin = struct();
    ComparePSD.(signalName).Normalized = struct();

    fig = figure('Color','w','WindowState','maximized');

    ax1 = subplot(1,2,1); hold(ax1,'on');
    ax2 = subplot(1,2,2); hold(ax2,'on');

    cmap = lines(max(numel(commonHours),1));

    for hh = 1:numel(commonHours)
        thisHour = commonHours(hh);

        wMask = [waterEntries.relHour] == thisHour;
        pMask = [prazEntries.relHour] == thisHour;

        wHourEntries = waterEntries(wMask);
        pHourEntries = prazEntries(pMask);

        if isempty(wHourEntries) || isempty(pHourEntries)
            continue
        end

        % mean across all day-level entries for this hour
        Wmat = [];
        Pmat = [];
        for ii = 1:numel(wHourEntries)
            Wmat(:,ii) = wHourEntries(ii).meanS_smooth(:); %#ok<SAGROW>
        end
        for ii = 1:numel(pHourEntries)
            Pmat(:,ii) = pHourEntries(ii).meanS_smooth(:); %#ok<SAGROW>
        end

        f = wHourEntries(1).f(:);
        meanWater = mean(Wmat,2,'omitnan');
        meanPraz  = mean(Pmat,2,'omitnan');

        % normalize prazosin using water of matching hour
        normPraz = meanPraz ./ meanWater;

        ComparePSD.(signalName).Water(hh).relhour = thisHour;
        ComparePSD.(signalName).Water(hh).f = f;
        ComparePSD.(signalName).Water(hh).meanS = meanWater;

        ComparePSD.(signalName).Prazosin(hh).relhour = thisHour;
        ComparePSD.(signalName).Prazosin(hh).f = f;
        ComparePSD.(signalName).Prazosin(hh).meanS = meanPraz;

        ComparePSD.(signalName).Normalized(hh).relhour = thisHour;
        ComparePSD.(signalName).Normalized(hh).f = f;
        ComparePSD.(signalName).Normalized(hh).ratio = normPraz;

        colorNow = cmap(hh,:);

        plot(ax1, f, meanWater, 'Color', colorNow, 'LineWidth', 2);
        plot(ax1, f, meanPraz,  'Color', colorNow*0.6, 'LineWidth', 2);

        plot(ax2, f, normPraz, 'Color', colorNow, 'LineWidth', 2);
    end

    xlabel(ax1,'Frequency (Hz)');
    ylabel(ax1,'Power');
    title(ax1,sprintf('%s | Water vs Prazosin', strrep(signalName,'_',' ')), 'Interpreter','none');
    xlim(ax1,[0 0.5]);
    set(ax1,'YScale','log');
    box(ax1,'off');
    grid(ax1,'on');

    xlabel(ax2,'Frequency (Hz)');
    ylabel(ax2,'Prazosin / Water');
    title(ax2,sprintf('%s | Normalized', strrep(signalName,'_',' ')), 'Interpreter','none');
    xlim(ax2,[0 0.5]);
    box(ax2,'off');
    grid(ax2,'on');

    % build legend
    rawLegend = {};
    for hh = 1:numel(commonHours)
        rawLegend{end+1} = sprintf('Water RelHr %02d', commonHours(hh));
        rawLegend{end+1} = sprintf('Prazosin RelHr %02d', commonHours(hh));
    end
    legend(ax1, rawLegend, 'Interpreter','none', 'Location','bestoutside');

    normLegend = cell(1,numel(commonHours));
    for hh = 1:numel(commonHours)
        normLegend{hh} = sprintf('RelHr %02d', commonHours(hh));
    end
    legend(ax2, normLegend, 'Interpreter','none', 'Location','bestoutside');

    baseName = sprintf('Compare_Water_vs_Prazosin_%s', signalName);
    savefig(fig, fullfile(saveFolder,[baseName '.fig']));
    exportgraphics(fig, fullfile(saveFolder,[baseName '.png']), 'Resolution', 300);
    exportgraphics(fig, fullfile(saveFolder,[baseName '.pdf']), 'ContentType','vector');
    close(fig);
end

save(fullfile(saveFolder,'ComparePSD_WaterVsPrazosin.mat'),'ComparePSD','-v7.3');
end