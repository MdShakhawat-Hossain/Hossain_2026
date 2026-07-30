function Plot_FirstHour_CleanStim_Raw_Square(stimDataFile,varargin)
% Plot_FirstHour_CleanStim_Raw_Square
% -------------------------------------------------------------------------
% Creates one clean 3 x 2 figure per animal from the StimData structure.
%
% Layout:
%   Left column  : LPadSol -> P_NE
%   Right column : RPadSol -> P_ACh
%
%   Top row      : raw whisker-angle trials + mean
%   Middle row   : raw GFP and CBV trials + means using yyaxis
%   Bottom row   : raw pupil zDiameter trials + mean
%
% Plot style:
%   - every populated axis is square
%   - solid lines only
%   - no markers
%   - no stimulus-onset line
%   - no grid
%   - no legend
%
% Example:
%   Plot_FirstHour_CleanStim_Raw_Square( ...
%       'FirstHour_CleanStim_MaxWhisk8s.mat', ...
%       'xWindow',[-5 15], ...
%       'saveFigs',true);
% -------------------------------------------------------------------------

%% Inputs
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

if ~isfield(StimData,'AnimalResults') || ...
        isempty(fieldnames(StimData.AnimalResults))
    error('StimData.AnimalResults is empty.');
end

[dataFolder,~,~] = fileparts(stimDataFile);
if isempty(dataFolder)
    dataFolder = pwd;
end

if isempty(opt.outputDir)
    outputDir = fullfile(dataFolder,'RawStimFigures_Square');
else
    outputDir = char(opt.outputDir);
end

if opt.saveFigs && ~exist(outputDir,'dir')
    mkdir(outputDir);
end

%% Plot settings
fontName = 'Arial';
fontSizeAx = 13;
fontSizeLabel = 15;
fontSizeTitle = 16;
fontSizeMainTitle = 19;

rawLineWidth = 0.6;
meanLineWidth = 3;

% Mean colors
colWhisk = [0 0 0];
colGFP   = [0.53 0.30 0.62];
colCBV   = [255 0 60]/255;
colPupil = [0.10 0.45 0.75];

% Lighter raw-trial colors
rawWhisk = [0.78 0.78 0.78];
rawGFP   = lightenColor(colGFP,0.78);
rawCBV   = lightenColor(colCBV,0.78);
rawPupil = lightenColor(colPupil,0.78);

conditions = {'LPadSol_P_NE','RPadSol_P_ACh'};
conditionTitles = {'LPadSol to P_{NE}','RPadSol to P_{ACh}'};

animalNames = fieldnames(StimData.AnimalResults);

%% Animal loop
for a = 1:numel(animalNames)
    animalField = animalNames{a};
    A = StimData.AnimalResults.(animalField);

    if opt.showFigures
        figVisible = 'on';
    else
        figVisible = 'off';
    end

    % Two columns and three rows require a tall 2:3 figure.
    figH = figure( ...
        'Color','w', ...
        'Visible',figVisible, ...
        'Units','pixels', ...
        'Position',[100 40 1000 1450]);

    tlo = tiledlayout(figH,3,2, ...
        'TileSpacing','compact', ...
        'Padding','compact');

    for c = 1:2
        condName = conditions{c};

        if isfield(A,condName)
            R = A.(condName);
        else
            R = [];
        end

        %% Top row: whisker angle
        ax = nexttile(tlo,c);

        if hasSignal(R,'WhiskerAngle')
            hold(ax,'on');

            plotRawTrials(ax, ...
                R.WhiskerAngle.timeVector, ...
                R.WhiskerAngle.raw, ...
                opt.xWindow,rawWhisk,rawLineWidth);

            plotMeanTrace(ax, ...
                R.WhiskerAngle.timeVector, ...
                R.WhiskerAngle.raw, ...
                opt.xWindow,colWhisk,meanLineWidth);

            xlim(ax,opt.xWindow);
            ylabel(ax,'Whisker angle', ...
                'FontName',fontName,'FontSize',fontSizeLabel);

            title(ax,sprintf('%s | Whisker | n = %d', ...
                conditionTitles{c},R.eventCount), ...
                'Interpreter','tex', ...
                'FontName',fontName, ...
                'FontSize',fontSizeTitle, ...
                'FontWeight','normal');

            formatSquareAxis(ax,fontName,fontSizeAx);
        else
            showNoData(ax,conditionTitles{c},'Whisker angle');
        end

        %% Middle row: GFP and CBV
        ax = nexttile(tlo,2+c);
        
        if hasSignal(R,'GFP') && hasSignal(R,'CBV')
            hold(ax,'on');
        
            % -------------------------------------------------------------
            % Plot all raw traces first
            % -------------------------------------------------------------
            yyaxis(ax,'left');
            plotRawTrials(ax, ...
                R.GFP.timeVector, ...
                R.GFP.raw, ...
                opt.xWindow,rawGFP,rawLineWidth);
        
            yyaxis(ax,'right');
            plotRawTrials(ax, ...
                R.CBV.timeVector, ...
                R.CBV.raw, ...
                opt.xWindow,rawCBV,rawLineWidth);
        
            % -------------------------------------------------------------
            % Plot both mean traces last so they remain visible
            % -------------------------------------------------------------
            yyaxis(ax,'left');
            plotMeanTrace(ax, ...
                R.GFP.timeVector, ...
                R.GFP.raw, ...
                opt.xWindow,colGFP,meanLineWidth);
        
            ylabel(ax,'GFP', ...
                'FontName',fontName, ...
                'FontSize',fontSizeLabel, ...
                'Color',colGFP);
            ax.YAxis(1).Color = colGFP;
        
            yyaxis(ax,'right');
            plotMeanTrace(ax, ...
                R.CBV.timeVector, ...
                R.CBV.raw, ...
                opt.xWindow,colCBV,meanLineWidth);
        
            ylabel(ax,'CBV', ...
                'FontName',fontName, ...
                'FontSize',fontSizeLabel, ...
                'Color',colCBV);
            ax.YAxis(2).Color = colCBV;
        
            xlim(ax,opt.xWindow);
        
            title(ax,sprintf('%s | GFP and CBV',conditionTitles{c}), ...
                'Interpreter','tex', ...
                'FontName',fontName, ...
                'FontSize',fontSizeTitle, ...
                'FontWeight','normal');
        
            yyaxis(ax,'left');
            formatSquareAxis(ax,fontName,fontSizeAx);
        
        else
            showNoData(ax,conditionTitles{c},'GFP and CBV');
        end
        %% Bottom row: pupil
        ax = nexttile(tlo,4+c);

        if hasSignal(R,'Pupil')
            hold(ax,'on');

            plotRawTrials(ax, ...
                R.Pupil.timeVector, ...
                R.Pupil.raw, ...
                opt.xWindow,rawPupil,rawLineWidth);

            plotMeanTrace(ax, ...
                R.Pupil.timeVector, ...
                R.Pupil.raw, ...
                opt.xWindow,colPupil,meanLineWidth);

            xlim(ax,opt.xWindow);
            xlabel(ax,'Peri-stimulus time (s)', ...
                'FontName',fontName,'FontSize',fontSizeLabel);
            ylabel(ax,'Pupil zDiameter', ...
                'FontName',fontName,'FontSize',fontSizeLabel);

            title(ax,sprintf('%s | Pupil diameter',conditionTitles{c}), ...
                'Interpreter','tex', ...
                'FontName',fontName, ...
                'FontSize',fontSizeTitle, ...
                'FontWeight','normal');

            formatSquareAxis(ax,fontName,fontSizeAx);
        else
            showNoData(ax,conditionTitles{c},'Pupil zDiameter');
        end
    end

    animalLabel = strrep(animalField,'_','\_');
    sgtitle(tlo,sprintf('%s | Accepted first-hour stimulation trials', ...
        animalLabel), ...
        'Interpreter','tex', ...
        'FontName',fontName, ...
        'FontSize',fontSizeMainTitle, ...
        'FontWeight','bold');

    %% Save
    if opt.saveFigs
        fileStub = sprintf('%s_FirstHour_CleanStim_Raw_Square',animalField);

        exportgraphics(figH,fullfile(outputDir,[fileStub '.pdf']), ...
            'ContentType','vector');
        exportgraphics(figH,fullfile(outputDir,[fileStub '.png']), ...
            'Resolution',300);
        savefig(figH,fullfile(outputDir,[fileStub '.fig']));
    end

    if ~opt.showFigures
        close(figH);
    end
end

if opt.saveFigs
    fprintf('\nSquare figures saved in:\n%s\n',outputDir);
end
end

%% ======================================================================
% Helpers
% =======================================================================

function tf = hasSignal(R,signalName)
tf = ~isempty(R) && ...
    isstruct(R) && ...
    isfield(R,'eventCount') && ...
    R.eventCount>0 && ...
    isfield(R,signalName) && ...
    isfield(R.(signalName),'raw') && ...
    ~isempty(R.(signalName).raw) && ...
    isfield(R.(signalName),'timeVector') && ...
    ~isempty(R.(signalName).timeVector);
end

function plotRawTrials(ax,t,X,xWindow,lineColor,lineWidth)
[t,X,keep] = prepareTraceData(t,X,xWindow);
if isempty(t) || ~any(keep)
    return
end

plot(ax,t(keep),X(:,keep)', ...
    'Color',lineColor, ...
    'LineWidth',lineWidth, ...
    'LineStyle','-', ...
    'Marker','none', ...
    'HandleVisibility','off');
end

function plotMeanTrace(ax,t,X,xWindow,lineColor,lineWidth)
[t,X,keep] = prepareTraceData(t,X,xWindow);
if isempty(t) || ~any(keep)
    return
end

mu = mean(X,1,'omitnan');
plot(ax,t(keep),mu(keep), ...
    'Color',lineColor, ...
    'LineWidth',lineWidth, ...
    'LineStyle','-', ...
    'Marker','none', ...
    'HandleVisibility','off');
end

function [t,X,keep] = prepareTraceData(t,X,xWindow)
if isempty(t) || isempty(X)
    t = [];
    X = [];
    keep = false(1,0);
    return
end

n = min(size(X,2),numel(t));
t = double(t(1:n));
X = double(X(:,1:n));
keep = t>=xWindow(1) & t<=xWindow(2);
end

function formatSquareAxis(ax,fontName,fontSize)
set(ax, ...
    'FontName',fontName, ...
    'FontSize',fontSize, ...
    'LineWidth',1, ...
    'Box','off', ...
    'TickDir','out', ...
    'XGrid','off', ...
    'YGrid','off', ...
    'XMinorGrid','off', ...
    'YMinorGrid','off');

% Force a true square plotting box.
axis(ax,'square');
pbaspect(ax,[1 1 1]);
end

function showNoData(ax,conditionTitle,signalTitle)
cla(ax);
axis(ax,'off');
title(ax,sprintf('%s | %s | No accepted events', ...
    conditionTitle,signalTitle), ...
    'Interpreter','tex', ...
    'FontName','Arial', ...
    'FontSize',15, ...
    'FontWeight','normal');
end

function c = lightenColor(c0,amount)
c = c0 + amount*(1-c0);
c = min(max(c,0),1);
end
