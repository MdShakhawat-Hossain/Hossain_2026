function PopPSD = PlotPopulationHourlyPSD_BaselinePharm(HourlyPSD, rootFolder, varargin)
% PlotPopulationHourlyPSD_BaselinePharm
% -------------------------------------------------------------------------
% Make two 2x2 population PSD figures across mice from HourlyPSD structure.
%
% Figure 1:
%   All mouse PSDs for each relative hour
%
% Figure 2:
%   Per-mouse mean and population mean for each relative hour
%
% Same color is used for the same relative hour across all panels.
% -------------------------------------------------------------------------

%% -------------------- parse inputs --------------------
p = inputParser;
addParameter(p,'saveFigures',true,@islogical);
addParameter(p,'figFolder','HourlyPowerSpectrumFigures',@(s)ischar(s)||isstring(s));
addParameter(p,'baseNameAll','PopulationHourlyPSD_AllMouseTraces_2x2',@(s)ischar(s)||isstring(s));
addParameter(p,'baseNameMean','PopulationHourlyPSD_MouseMeanAndGroupMean_2x2',@(s)ischar(s)||isstring(s));
addParameter(p,'lineWidthAll',1,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'lineWidthMouseMean',0.75,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'lineWidthGroupMean',1.5,@(x)isnumeric(x)&&isscalar(x)&&x>0);
parse(p,varargin{:});
opt = p.Results;

signalNames = {'CBV_P_ACh','CBV_P_NE','GFP_P_ACh','GFP_P_NE'};
animalIDs = HourlyPSD.meta.animalIDs;
fpass = HourlyPSD.meta.fpass;

PopPSD = struct();
PopPSD.meta = HourlyPSD.meta;

%% -------------------- collect all relative hours --------------------
allHours = [];
for ss = 1:numel(signalNames)
    signalName = signalNames{ss};
    if isfield(HourlyPSD.hourly,signalName) && isfield(HourlyPSD.hourly.(signalName),'entries') ...
            && ~isempty(HourlyPSD.hourly.(signalName).entries)
        allHours = [allHours, [HourlyPSD.hourly.(signalName).entries.relHour]]; %#ok<AGROW>
    end
end
uniqueHours = unique(allHours(~isnan(allHours)));
cmap = lines(max(numel(uniqueHours),1));

%% -------------------- organize data --------------------
for ss = 1:numel(signalNames)
    signalName = signalNames{ss};
    PopPSD.(signalName) = struct();

    if ~isfield(HourlyPSD.hourly,signalName) || ~isfield(HourlyPSD.hourly.(signalName),'entries') ...
            || isempty(HourlyPSD.hourly.(signalName).entries)
        continue
    end

    entries = HourlyPSD.hourly.(signalName).entries;

    for hh = 1:numel(uniqueHours)
        thisHour = uniqueHours(hh);

        allMouseTraces = struct('animalID',{},'day',{},'f',{},'trace',{});
        mouseMeanStruct = struct('animalID',{},'f',{},'meanTrace',{});
        mouseMeanMat = [];
        f_ref = [];

        % collect all traces and mouse means
        for aa = 1:numel(animalIDs)
            animalID = animalIDs{aa};

            keep = strcmp({entries.animalID},animalID) & [entries.relHour] == thisHour;
            thisEntries = entries(keep);

            if isempty(thisEntries)
                continue
            end

            tmpMouseMat = [];

            for ee = 1:numel(thisEntries)
                if isempty(f_ref)
                    f_ref = thisEntries(ee).f(:);
                end

                traceNow = thisEntries(ee).meanS_smooth(:);

                allMouseTraces(end+1).animalID = animalID; %#ok<SAGROW>
                allMouseTraces(end).day = thisEntries(ee).day;
                allMouseTraces(end).f = f_ref;
                allMouseTraces(end).trace = traceNow;

                tmpMouseMat(:,end+1) = traceNow; %#ok<SAGROW>
            end

            mouseMeanTrace = mean(tmpMouseMat,2,'omitnan');
            mouseMeanMat(:,end+1) = mouseMeanTrace; %#ok<SAGROW>

            mouseMeanStruct(end+1).animalID = animalID; %#ok<SAGROW>
            mouseMeanStruct(end).f = f_ref;
            mouseMeanStruct(end).meanTrace = mouseMeanTrace;
        end

        if isempty(allMouseTraces)
            continue
        end

        PopPSD.(signalName).hour(hh).relHour = thisHour;
        PopPSD.(signalName).hour(hh).f = f_ref;
        PopPSD.(signalName).hour(hh).allMouseTraces = allMouseTraces;
        PopPSD.(signalName).hour(hh).mouseMeans = mouseMeanStruct;
        PopPSD.(signalName).hour(hh).mouseMeanMat = mouseMeanMat;
        PopPSD.(signalName).hour(hh).groupMean = mean(mouseMeanMat,2,'omitnan');
        PopPSD.(signalName).hour(hh).groupSEM = std(mouseMeanMat,0,2,'omitnan') ./ sqrt(size(mouseMeanMat,2));
        PopPSD.(signalName).hour(hh).nMice = size(mouseMeanMat,2);
        PopPSD.(signalName).hour(hh).nTraces = numel(allMouseTraces);
    end
end

%% =====================================================================
% FIGURE 1: all PSDs from every mouse
% ======================================================================
fig1 = figure('Color','w','WindowState','maximized');
t1 = tiledlayout(fig1,2,2,'TileSpacing','compact','Padding','compact');

for ss = 1:numel(signalNames)
    signalName = signalNames{ss};
    ax = nexttile(t1,ss);
    hold(ax,'on');

    if isfield(PopPSD,signalName) && isfield(PopPSD.(signalName),'hour')
        for hh = 1:numel(PopPSD.(signalName).hour)
            relHour = PopPSD.(signalName).hour(hh).relHour;
            colorIdx = find(uniqueHours == relHour,1,'first');
            if isempty(colorIdx)
                colorNow = [0 0 0];
            else
                colorNow = cmap(colorIdx,:);
            end

            allTraces = PopPSD.(signalName).hour(hh).allMouseTraces;
            for tt = 1:numel(allTraces)
                plot(ax, allTraces(tt).f, allTraces(tt).trace, ...
                    'Color', colorNow, 'LineWidth', opt.lineWidthAll);
            end
        end
    end

    xlabel(ax,'Frequency (Hz)');
    ylabel(ax,'Power');
    title(ax,strrep(signalName,'_',' '),'Interpreter','none');
    xlim(ax,fpass);
    set(ax,'YScale','log');
    axis(ax,'square');
    box(ax,'off');
    grid(ax,'on');
end

title(t1,'Population PSD | All mouse traces by relative hour','Interpreter','none');

dummyLines1 = gobjects(1,numel(uniqueHours));
lgdStrings1 = cell(1,numel(uniqueHours));
for hh = 1:numel(uniqueHours)
    dummyLines1(hh) = plot(nan,nan,'Color',cmap(hh,:),'LineWidth',1);
    lgdStrings1{hh} = sprintf('RelHr %02d',uniqueHours(hh));
end
if ~isempty(dummyLines1)
    lgd1 = legend(dummyLines1,lgdStrings1,'Location','eastoutside');
    lgd1.Interpreter = 'none';
end

%% =====================================================================
% FIGURE 2: per mouse mean + group mean
% ======================================================================
fig2 = figure('Color','w','WindowState','maximized');
t2 = tiledlayout(fig2,2,2,'TileSpacing','compact','Padding','compact');

for ss = 1:numel(signalNames)
    signalName = signalNames{ss};
    ax = nexttile(t2,ss);
    hold(ax,'on');

    if isfield(PopPSD,signalName) && isfield(PopPSD.(signalName),'hour')
        for hh = 1:numel(PopPSD.(signalName).hour)
            relHour = PopPSD.(signalName).hour(hh).relHour;
            colorIdx = find(uniqueHours == relHour,1,'first');
            if isempty(colorIdx)
                colorNow = [0 0 0];
            else
                colorNow = cmap(colorIdx,:);
            end

            % per-mouse means
            mouseMeans = PopPSD.(signalName).hour(hh).mouseMeans;
            for mm = 1:numel(mouseMeans)
                plot(ax, mouseMeans(mm).f, mouseMeans(mm).meanTrace, ...
                    'Color', colorNow, 'LineWidth', opt.lineWidthMouseMean);
            end

            % group mean
            plot(ax, PopPSD.(signalName).hour(hh).f, PopPSD.(signalName).hour(hh).groupMean, ...
                'Color', colorNow, 'LineWidth', opt.lineWidthGroupMean);
        end
    end

    xlabel(ax,'Frequency (Hz)');
    ylabel(ax,'Power');
    title(ax,strrep(signalName,'_',' '),'Interpreter','none');
    xlim(ax,fpass);
    set(ax,'YScale','log');
    axis(ax,'square');
    box(ax,'off');
    grid(ax,'on');
end

title(t2,'Population PSD | Per mouse mean and group mean by relative hour','Interpreter','none');

dummyLines2 = gobjects(1,numel(uniqueHours));
lgdStrings2 = cell(1,numel(uniqueHours));
for hh = 1:numel(uniqueHours)
    dummyLines2(hh) = plot(nan,nan,'Color',cmap(hh,:),'LineWidth',1);
    lgdStrings2{hh} = sprintf('RelHr %02d',uniqueHours(hh));
end
if ~isempty(dummyLines2)
    lgd2 = legend(dummyLines2,lgdStrings2,'Location','eastoutside');
    lgd2.Interpreter = 'none';
end

%% -------------------- save --------------------
if opt.saveFigures
    figRoot = fullfile(rootFolder,opt.figFolder);
    if exist(figRoot,'dir') ~= 7
        mkdir(figRoot);
    end

    savefig(fig1, fullfile(figRoot,[char(opt.baseNameAll) '.fig']));
    exportgraphics(fig1, fullfile(figRoot,[char(opt.baseNameAll) '.png']), 'Resolution', 300);
    exportgraphics(fig1, fullfile(figRoot,[char(opt.baseNameAll) '.pdf']), 'ContentType','vector');

    savefig(fig2, fullfile(figRoot,[char(opt.baseNameMean) '.fig']));
    exportgraphics(fig2, fullfile(figRoot,[char(opt.baseNameMean) '.png']), 'Resolution', 300);
    exportgraphics(fig2, fullfile(figRoot,[char(opt.baseNameMean) '.pdf']), 'ContentType','vector');
end
end