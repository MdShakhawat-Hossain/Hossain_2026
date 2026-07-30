function Plot_FirstHour_CleanStim_Raw(stimDataFile,varargin)
% Plot_FirstHour_CleanStim_Raw
% -------------------------------------------------------------------------
% Creates one 3 x 2 raw-trial figure for each animal saved by:
%   Extract_FirstHour_CleanStimResponses
%
% Figure layout:
%   Left column  = LPadSol -> P_NE
%   Right column = RPadSol -> P_ACh
%
%   Top row    = whisker angle raw trials + mean
%   Middle row = GFP on left y-axis and CBV on right y-axis
%   Bottom row = pupil zDiameter raw trials + mean
%
% Example:
%   Plot_FirstHour_CleanStim_Raw( ...
%       'FirstHour_CleanStim_MaxWhisk8s.mat', ...
%       'xWindow',[-5 15], ...
%       'saveFigs',true);
%
% Inputs:
%   stimDataFile : saved .mat file containing StimData
%
% Options:
%   'xWindow'    : plotted peri-stimulus window, default [-5 15]
%   'saveFigs'   : save PDF, PNG, and FIG, default true
%   'outputDir'  : output folder, default <data folder>/RawStimFigures
%   'showFigures': display figures, default true
% -------------------------------------------------------------------------

%% --------------------------- inputs ------------------------------------
p = inputParser;
addRequired(p,'stimDataFile',@(x)ischar(x)||isstring(x));
addParameter(p,'xWindow',[-5 15],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'saveFigs',true,@islogical);
addParameter(p,'outputDir','',@(x)ischar(x)||isstring(x));
addParameter(p,'showFigures',true,@islogical);
parse(p,stimDataFile,varargin{:});
opt = p.Results;

stimDataFile = char(stimDataFile);
if ~exist(stimDataFile,'file')
    error('File not found: %s',stimDataFile);
end

S = load(stimDataFile,'StimData');
if ~isfield(S,'StimData')
    error('The selected file does not contain StimData.');
end
StimData = S.StimData;

if ~isfield(StimData,'AnimalResults') || isempty(fieldnames(StimData.AnimalResults))
    error('StimData.AnimalResults is empty.');
end

[dataFolder,~,~] = fileparts(stimDataFile);
if isempty(dataFolder)
    dataFolder = pwd;
end

if isempty(opt.outputDir)
    outputDir = fullfile(dataFolder,'RawStimFigures');
else
    outputDir = char(opt.outputDir);
end

if opt.saveFigs && ~exist(outputDir,'dir')
    mkdir(outputDir);
end

%% ------------------------- plot settings -------------------------------
fontName = 'Arial';
fontSizeAx = 14;
fontSizeLab = 16;
fontSizeTitle = 17;
fontSizeSG = 20;
meanLineWidth = 3;
rawLineWidth = 0.6;

% Main colors
colWhisk = [0 0 0];
colGFP   = [0.53 0.30 0.62];
colCBV   = [255 0 60]/255;
colPupil = [0.10 0.45 0.75];

% Lighter versions for individual trials
rawWhisk = [0.75 0.75 0.75];
rawGFP   = lightenColor(colGFP,0.75);
rawCBV   = lightenColor(colCBV,0.75);
rawPupil = lightenColor(colPupil,0.75);

conditions = {'LPadSol_P_NE','RPadSol_P_ACh'};
conditionTitles = {'LPadSol \rightarrow P_{NE}', ...
                   'RPadSol \rightarrow P_{ACh}'};

animalNames = fieldnames(StimData.AnimalResults);

%% -------------------------- animal loop --------------------------------
for a = 1:numel(animalNames)
    animalField = animalNames{a};
    A = StimData.AnimalResults.(animalField);

    if opt.showFigures
        figVisible = 'on';
    else
        figVisible = 'off';
    end

    figH = figure('Color','w', ...
        'Visible',figVisible, ...
        'Position',[100 50 1250 1050]);

    tlo = tiledlayout(figH,3,2, ...
        'TileSpacing','compact', ...
        'Padding','compact');

    for c = 1:2
        condName = conditions{c};

        if ~isfield(A,condName)
            R = [];
        else
            R = A.(condName);
        end

        %% -------------------- top: whisker angle -----------------------
        ax = nexttile(tlo,c);
        hold(ax,'on');

        if isempty(R) || R.eventCount < 1 || isempty(R.WhiskerAngle.raw)
            showNoData(ax,conditionTitles{c},'Whisker angle');
        else
            plotRawAndMean(ax, ...
                R.WhiskerAngle.timeVector, ...
                R.WhiskerAngle.raw, ...
                opt.xWindow,rawWhisk,colWhisk, ...
                rawLineWidth,meanLineWidth);

            xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');
            xlim(ax,opt.xWindow);
            ylabel(ax,'Whisker angle', ...
                'FontName',fontName,'FontSize',fontSizeLab);
            title(ax,sprintf('%s | Whisker | n = %d', ...
                conditionTitles{c},R.eventCount), ...
                'Interpreter','tex', ...
                'FontName',fontName,'FontSize',fontSizeTitle);
            formatAxis(ax,fontName,fontSizeAx);
        end

        %% ---------------- middle: GFP and CBV --------------------------
        ax = nexttile(tlo,2+c);
        hold(ax,'on');

        if isempty(R) || R.eventCount < 1 || ...
                isempty(R.GFP.raw) || isempty(R.CBV.raw)
            showNoData(ax,conditionTitles{c},'GFP and CBV');
        else
            % GFP: left y-axis
            yyaxis(ax,'left');
            hGFPraw = plotRawTrials(ax,R.GFP.timeVector,R.GFP.raw, ...
                opt.xWindow,rawGFP,rawLineWidth);
            hGFPmean = plotMeanTrace(ax,R.GFP.timeVector,R.GFP.raw, ...
                opt.xWindow,colGFP,meanLineWidth,'GFP mean');
            ylabel(ax,'GFP', ...
                'FontName',fontName,'FontSize',fontSizeLab, ...
                'Color',colGFP);
            ax.YAxis(1).Color = colGFP;

            % CBV: right y-axis
            yyaxis(ax,'right');
            hCBVraw = plotRawTrials(ax,R.CBV.timeVector,R.CBV.raw, ...
                opt.xWindow,rawCBV,rawLineWidth);
            hCBVmean = plotMeanTrace(ax,R.CBV.timeVector,R.CBV.raw, ...
                opt.xWindow,colCBV,meanLineWidth,'CBV mean');
            ylabel(ax,'CBV', ...
                'FontName',fontName,'FontSize',fontSizeLab, ...
                'Color',colCBV);
            ax.YAxis(2).Color = colCBV;

            xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');
            xlim(ax,opt.xWindow);
            title(ax,sprintf('%s | GFP and CBV',conditionTitles{c}), ...
                'Interpreter','tex', ...
                'FontName',fontName,'FontSize',fontSizeTitle);

            % Keep only the two mean traces in the legend.
            legend(ax,[hGFPmean hCBVmean],{'GFP mean','CBV mean'}, ...
                'Location','best','Box','off', ...
                'FontName',fontName,'FontSize',fontSizeAx);

            % Silence unused-handle warnings.
            if ~isempty(hGFPraw), set(hGFPraw,'HandleVisibility','off'); end
            if ~isempty(hCBVraw), set(hCBVraw,'HandleVisibility','off'); end

            formatAxis(ax,fontName,fontSizeAx);
        end

        %% -------------------- bottom: pupil ----------------------------
        ax = nexttile(tlo,4+c);
        hold(ax,'on');

        if isempty(R) || R.eventCount < 1 || isempty(R.Pupil.raw)
            showNoData(ax,conditionTitles{c},'Pupil zDiameter');
        else
            plotRawAndMean(ax, ...
                R.Pupil.timeVector, ...
                R.Pupil.raw, ...
                opt.xWindow,rawPupil,colPupil, ...
                rawLineWidth,meanLineWidth);

            xline(ax,0,'k','LineWidth',1,'HandleVisibility','off');
            xlim(ax,opt.xWindow);
            xlabel(ax,'Peri-stimulus time (s)', ...
                'FontName',fontName,'FontSize',fontSizeLab);
            ylabel(ax,'Pupil zDiameter', ...
                'FontName',fontName,'FontSize',fontSizeLab);
            title(ax,sprintf('%s | Pupil diameter',conditionTitles{c}), ...
                'Interpreter','tex', ...
                'FontName',fontName,'FontSize',fontSizeTitle);
            formatAxis(ax,fontName,fontSizeAx);
        end
    end

    animalLabel = strrep(animalField,'_','\_');
    sgtitle(tlo,sprintf('%s | Accepted first-hour stimulation trials',animalLabel), ...
        'Interpreter','tex', ...
        'FontName',fontName, ...
        'FontSize',fontSizeSG, ...
        'FontWeight','bold');

    %% ---------------------------- save ---------------------------------
    if opt.saveFigs
        fileStub = sprintf('%s_FirstHour_CleanStim_RawTraces',animalField);
        print(figH,fullfile(outputDir,[fileStub '.pdf']), ...
            '-dpdf','-vector','-bestfit');
        print(figH,fullfile(outputDir,[fileStub '.png']), ...
            '-dpng','-r300');
        savefig(figH,fullfile(outputDir,[fileStub '.fig']));
    end

    if ~opt.showFigures
        close(figH);
    end
end

if opt.saveFigs
    fprintf('\nFigures saved in:\n%s\n',outputDir);
end
end

%% ======================================================================
% Local helper functions
% =======================================================================

function plotRawAndMean(ax,t,X,xWindow,rawColor,meanColor,rawLW,meanLW)
plotRawTrials(ax,t,X,xWindow,rawColor,rawLW);
plotMeanTrace(ax,t,X,xWindow,meanColor,meanLW,'Mean');
end

function h = plotRawTrials(ax,t,X,xWindow,lineColor,lineWidth)
h = gobjects(0);
if isempty(X) || isempty(t)
    return
end

n = min(size(X,2),numel(t));
t = t(1:n);
X = X(:,1:n);
keep = t >= xWindow(1) & t <= xWindow(2);

if ~any(keep)
    return
end

h = plot(ax,t(keep),X(:,keep)', ...
    'Color',lineColor, ...
    'LineWidth',lineWidth, ...
    'HandleVisibility','off');
end

function h = plotMeanTrace(ax,t,X,xWindow,lineColor,lineWidth,labelText)
h = gobjects(1);
if isempty(X) || isempty(t)
    h = plot(ax,nan,nan,'Color',lineColor,'LineWidth',lineWidth, ...
        'DisplayName',labelText);
    return
end

n = min(size(X,2),numel(t));
t = t(1:n);
X = X(:,1:n);
keep = t >= xWindow(1) & t <= xWindow(2);
mu = mean(X,1,'omitnan');

h = plot(ax,t(keep),mu(keep), ...
    'Color',lineColor, ...
    'LineWidth',lineWidth, ...
    'DisplayName',labelText);
end

function formatAxis(ax,fontName,fontSize)
set(ax, ...
    'FontName',fontName, ...
    'FontSize',fontSize, ...
    'LineWidth',1, ...
    'Box','off', ...
    'TickDir','out');
grid(ax,'off');
end

function showNoData(ax,conditionTitle,signalTitle)
axis(ax,'off');
title(ax,sprintf('%s | %s | No accepted events', ...
    conditionTitle,signalTitle), ...
    'Interpreter','tex', ...
    'FontName','Arial', ...
    'FontSize',16);
end

function c = lightenColor(c0,amount)
c = c0 + amount*(1-c0);
c = min(max(c,0),1);
end
