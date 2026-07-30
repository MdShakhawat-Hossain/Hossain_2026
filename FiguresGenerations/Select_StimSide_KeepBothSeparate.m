function SelectedData = Select_StimSide_KeepBothSeparate(stimDataFile,varargin)
% Select_StimSide_And_BuildPopulation
% -------------------------------------------------------------------------
% Loads StimData created by Extract_FirstHour_CleanStimResponses.
%
% For each mouse, the function:
%   1) Shows LPadSol and RPadSol responses in a 4 x 2 figure.
%   2) Asks which side to keep:
%          L = LPadSol -> P_NE
%          R = RPadSol -> P_ACh
%          B = keep both sides as separate selected entries
%          N = skip this mouse
%   3) Saves the selected raw trials for later modeling.
%   4) Calculates population mean and 95% CI across animal means.
%   5) Makes one 4 x 1 population figure.
%
% Example:
%   SelectedData = Select_StimSide_And_BuildPopulation( ...
%       'FirstHour_CleanStim_MaxWhisk8s.mat', ...
%       'xWindow',[-5 15]);
%
% Output file:
%   SelectedStimData.mat
% -------------------------------------------------------------------------

%% Inputs
p = inputParser;
addRequired(p,'stimDataFile',@(x)ischar(x)||isstring(x));
addParameter(p,'xWindow',[-5 15],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'outputFile','SelectedStimData.mat',@(x)ischar(x)||isstring(x));
addParameter(p,'savePopulationFigure',true,@islogical);
parse(p,stimDataFile,varargin{:});
opt = p.Results;

stimDataFile = char(stimDataFile);
S = load(stimDataFile,'StimData');
if ~isfield(S,'StimData')
    error('The selected file does not contain StimData.');
end
StimData = S.StimData;

animalNames = fieldnames(StimData.AnimalResults);
if isempty(animalNames)
    error('StimData.AnimalResults is empty.');
end

%% Plot colors
colWhisk = [0 0 0];
colGFP   = [0.53 0.30 0.62];
colCBV   = [255 0 60]/255;
colPupil = [0.10 0.45 0.75];

rawWhisk = lightenColor(colWhisk,0.78);
rawGFP   = lightenColor(colGFP,0.78);
rawCBV   = lightenColor(colCBV,0.78);
rawPupil = lightenColor(colPupil,0.78);

rawLW = 0.5;
meanLW = 3;

%% Select one or both sides for each animal
% When B is selected, LPadSol and RPadSol remain separate population entries.
SelectedData = struct();
SelectedData.sourceFile = stimDataFile;
SelectedData.options = opt;
SelectedData.AnimalResults = struct();

selectedAnimal = {};
selectedSide = {};
selectedCondition = {};
selectedEventCount = [];

for a = 1:numel(animalNames)
    animalID = animalNames{a};
    A = StimData.AnimalResults.(animalID);

    figH = figure('Color','w','Position',[100 50 1000 1450]);
    tlo = tiledlayout(figH,4,2,'TileSpacing','compact','Padding','compact');

    plotConditionColumn(tlo,A.LPadSol_P_NE,1,'LPadSol \rightarrow P_{NE}', ...
        opt.xWindow,rawWhisk,rawGFP,rawCBV,rawPupil, ...
        colWhisk,colGFP,colCBV,colPupil,rawLW,meanLW);

    plotConditionColumn(tlo,A.RPadSol_P_ACh,2,'RPadSol \rightarrow P_{ACh}', ...
        opt.xWindow,rawWhisk,rawGFP,rawCBV,rawPupil, ...
        colWhisk,colGFP,colCBV,colPupil,rawLW,meanLW);

    sgtitle(tlo,strrep(animalID,'_','\_'), ...
        'FontName','Arial','FontSize',20,'FontWeight','bold');

    drawnow;

    choice = '';
    while ~ismember(choice,{'L','R','B','N'})
        choice = upper(strtrim(input(sprintf( ...
            '\n[%s] Keep LPadSol (L), RPadSol (R), both (B), or skip (N)? ', ...
            animalID),'s')));
    end

    close(figH);

    switch choice
        case 'L'
            selectedResults = {A.LPadSol_P_NE};
            sideLabels = {'LPadSol'};
            conditionLabels = {'LPadSol_P_NE'};

        case 'R'
            selectedResults = {A.RPadSol_P_ACh};
            sideLabels = {'RPadSol'};
            conditionLabels = {'RPadSol_P_ACh'};

        case 'B'
            % IMPORTANT: keep both sides as two independent entries.
            selectedResults = {A.LPadSol_P_NE,A.RPadSol_P_ACh};
            sideLabels = {'LPadSol','RPadSol'};
            conditionLabels = {'LPadSol_P_NE','RPadSol_P_ACh'};

        otherwise
            fprintf('[%s] skipped.\n',animalID);
            continue
    end

    for k = 1:numel(selectedResults)
        R = selectedResults{k};
        sideLabel = sideLabels{k};
        conditionLabel = conditionLabels{k};

        if R.eventCount < 1
            warning('[%s] %s has no accepted events and was skipped.', ...
                animalID,sideLabel);
            continue
        end

        % Each selected side receives its own entry.
        entryName = matlab.lang.makeValidName(sprintf('%s_%s', ...
            animalID,sideLabel));

        SelectedData.AnimalResults.(entryName) = R;
        SelectedData.AnimalResults.(entryName).mouseID = animalID;
        SelectedData.AnimalResults.(entryName).entryID = entryName;
        SelectedData.AnimalResults.(entryName).selectedSide = sideLabel;
        SelectedData.AnimalResults.(entryName).selectedCondition = conditionLabel;

        selectedAnimal{end+1,1} = animalID; %#ok<AGROW>
        selectedSide{end+1,1} = sideLabel; %#ok<AGROW>
        selectedCondition{end+1,1} = conditionLabel; %#ok<AGROW>
        selectedEventCount(end+1,1) = R.eventCount; %#ok<AGROW>

        fprintf('[%s] selected %s separately, n = %d events.\n', ...
            animalID,sideLabel,R.eventCount);
    end
end

SelectedData.SelectionTable = table( ...
    selectedAnimal,selectedSide,selectedCondition,selectedEventCount, ...
    'VariableNames',{'animalID','selectedSide','selectedCondition','eventCount'});

if isempty(selectedAnimal)
    warning('No animals were selected.');
    save(char(opt.outputFile),'SelectedData','-v7.3');
    return
end

%% Population statistics across selected animal means
signals = {'WhiskerAngle','GFP','CBV','Pupil'};
for s = 1:numel(signals)
    signalName = signals{s};
    SelectedData.Population.(signalName) = makePopulationSignal( ...
        SelectedData.AnimalResults,signalName);
end

%% Combined raw trials for later modeling
SelectedData.CombinedTrials = combineSelectedTrials(SelectedData.AnimalResults);

%% Population figure
figPop = figure('Color','w','Position',[150 50 700 1300]);
tlo = tiledlayout(figPop,4,1,'TileSpacing','compact','Padding','compact');

plotPopulation(nexttile(tlo),SelectedData.Population.WhiskerAngle, ...
    opt.xWindow,colWhisk,'Whisker angle');
plotPopulation(nexttile(tlo),SelectedData.Population.GFP, ...
    opt.xWindow,colGFP,'GFP');
plotPopulation(nexttile(tlo),SelectedData.Population.CBV, ...
    opt.xWindow,colCBV,'CBV');
plotPopulation(nexttile(tlo),SelectedData.Population.Pupil, ...
    opt.xWindow,colPupil,'Pupil zDiameter');

xlabel(tlo,'Peri-stimulus time (s)','FontName','Arial','FontSize',16);
sgtitle(tlo,sprintf('Selected-side population | n = %d selected responses (%d mice)', ...
    height(SelectedData.SelectionTable),numel(unique(SelectedData.SelectionTable.animalID))), ...
    'FontName','Arial','FontSize',20,'FontWeight','bold');

%% Save
save(char(opt.outputFile),'SelectedData','-v7.3');
fprintf('\nSaved: %s\n',char(opt.outputFile));

if opt.savePopulationFigure
    [outFolder,outName,~] = fileparts(char(opt.outputFile));
    if isempty(outFolder), outFolder = pwd; end
    if isempty(outName), outName = 'SelectedStimData'; end

    print(figPop,fullfile(outFolder,[outName '_Population.pdf']), ...
        '-dpdf','-vector','-bestfit');
    print(figPop,fullfile(outFolder,[outName '_Population.png']), ...
        '-dpng','-r300');
    savefig(figPop,fullfile(outFolder,[outName '_Population.fig']));
end
end

%% ======================================================================
function plotConditionColumn(tlo,R,column,titleText,xWindow, ...
    rawWhisk,rawGFP,rawCBV,rawPupil,colWhisk,colGFP,colCBV,colPupil,rawLW,meanLW)

signals = {'WhiskerAngle','GFP','CBV','Pupil'};
rawColors = {rawWhisk,rawGFP,rawCBV,rawPupil};
meanColors = {colWhisk,colGFP,colCBV,colPupil};
yLabels = {'Whisker angle','GFP','CBV','Pupil zDiameter'};

for row = 1:4
    tileNumber = (row-1)*2 + column;
    ax = nexttile(tlo,tileNumber);

    if isempty(R) || R.eventCount < 1 || ...
            ~isfield(R,signals{row}) || isempty(R.(signals{row}).raw)
        axis(ax,'off');
        title(ax,sprintf('%s | No data',titleText), ...
            'Interpreter','tex','FontName','Arial','FontSize',15);
        continue
    end

    hold(ax,'on');
    t = R.(signals{row}).timeVector;
    X = R.(signals{row}).raw;
    n = min(size(X,2),numel(t));
    t = t(1:n);
    X = X(:,1:n);
    keep = t>=xWindow(1) & t<=xWindow(2);

    plot(ax,t(keep),X(:,keep)', ...
        'Color',rawColors{row},'LineWidth',rawLW, ...
        'LineStyle','-','Marker','none','HandleVisibility','off');

    mu = mean(X,1,'omitnan');
    plot(ax,t(keep),mu(keep), ...
        'Color',meanColors{row},'LineWidth',meanLW, ...
        'LineStyle','-','Marker','none');

    xlim(ax,xWindow);
    ylabel(ax,yLabels{row},'FontName','Arial','FontSize',15);
    title(ax,sprintf('%s | n = %d',titleText,R.eventCount), ...
        'Interpreter','tex','FontName','Arial','FontSize',15);

    set(ax,'FontName','Arial','FontSize',13,'LineWidth',1, ...
        'Box','off','TickDir','out');
    grid(ax,'off');
    axis(ax,'square');
    pbaspect(ax,[1 1 1]);
end
end

function P = makePopulationSignal(Entries,signalName)
entryNames = fieldnames(Entries);
means = [];
entryIDs = {};
mouseIDs = {};
t = [];
counts = [];
sides = {};

for a = 1:numel(entryNames)
    R = Entries.(entryNames{a});
    S = R.(signalName);
    if isempty(S.mean), continue; end

    if isempty(means)
        t = S.timeVector;
        means = S.mean;
    else
        n = min([size(means,2),numel(S.mean),numel(t),numel(S.timeVector)]);
        means = means(:,1:n);
        t = t(1:n);
        means(end+1,:) = S.mean(1:n); %#ok<AGROW>
    end

    entryIDs{end+1,1} = entryNames{a}; %#ok<AGROW>
    mouseIDs{end+1,1} = R.mouseID; %#ok<AGROW>
    counts(end+1,1) = R.eventCount; %#ok<AGROW>
    sides{end+1,1} = R.selectedSide; %#ok<AGROW>
end

P.timeVector = t;
P.entryMeans = means;
P.entryIDs = entryIDs;
P.mouseIDs = mouseIDs;
P.eventCountByEntry = counts;
P.selectedSideByEntry = sides;
P.nEntries = size(means,1);
P.nAnimals = numel(unique(mouseIDs));
P.mean = mean(means,1,'omitnan');

n = sum(isfinite(means),1);
sem = std(means,0,1,'omitnan')./sqrt(max(n,1));
tcrit = nan(size(n));
valid = n>=2;
tcrit(valid) = tinv(0.975,n(valid)-1);
P.CI95 = [P.mean-tcrit.*sem;P.mean+tcrit.*sem];
end

function C = combineSelectedTrials(Entries)
entryNames = fieldnames(Entries);
signals = {'WhiskerAngle','GFP','CBV','Pupil'};
C = struct();

for s = 1:numel(signals)
    C.(signals{s}).raw = [];
    C.(signals{s}).timeVector = [];
end
C.entryID = {};
C.animalID = {};
C.selectedSide = {};
C.sourceCondition = {};
C.eventIndexWithinAnimal = [];

for a = 1:numel(entryNames)
    entryID = entryNames{a};
    R = Entries.(entryID);
    animalID = R.mouseID;

    nEvents = R.eventCount;
    if nEvents < 1, continue; end

    for s = 1:numel(signals)
        X = R.(signals{s}).raw;
        t = R.(signals{s}).timeVector;

        if isempty(C.(signals{s}).raw)
            C.(signals{s}).raw = X;
            C.(signals{s}).timeVector = t;
        else
            n = min([size(C.(signals{s}).raw,2),size(X,2), ...
                numel(C.(signals{s}).timeVector),numel(t)]);
            C.(signals{s}).raw = C.(signals{s}).raw(:,1:n);
            C.(signals{s}).timeVector = C.(signals{s}).timeVector(1:n);
            C.(signals{s}).raw = [C.(signals{s}).raw;X(:,1:n)]; %#ok<AGROW>
        end
    end

    C.entryID = [C.entryID;repmat({entryID},nEvents,1)]; %#ok<AGROW>
    C.animalID = [C.animalID;repmat({animalID},nEvents,1)]; %#ok<AGROW>
    C.selectedSide = [C.selectedSide;repmat({R.selectedSide},nEvents,1)]; %#ok<AGROW>

    if isfield(R,'source') && numel(R.source)==nEvents
        sourceThis = R.source(:);
    else
        sourceThis = repmat({R.selectedCondition},nEvents,1);
    end
    C.sourceCondition = [C.sourceCondition;sourceThis]; %#ok<AGROW>

    C.eventIndexWithinAnimal = [C.eventIndexWithinAnimal;(1:nEvents)']; %#ok<AGROW>
end

C.nTrials = numel(C.animalID);
end

function plotPopulation(ax,P,xWindow,lineColor,yLabelText)
hold(ax,'on');
if isempty(P.mean)
    axis(ax,'off');
    return
end

t = P.timeVector;
keep = t>=xWindow(1) & t<=xWindow(2);

if size(P.CI95,1)==2
    fill(ax,[t(keep) fliplr(t(keep))], ...
        [P.CI95(1,keep) fliplr(P.CI95(2,keep))], ...
        lineColor,'FaceAlpha',0.20,'EdgeColor','none', ...
        'HandleVisibility','off');
end

plot(ax,t(keep),P.mean(keep), ...
    'Color',lineColor,'LineWidth',3, ...
    'LineStyle','-','Marker','none');

xlim(ax,xWindow);
ylabel(ax,yLabelText,'FontName','Arial','FontSize',16);
title(ax,sprintf('%s | n = %d responses (%d mice)', ...
    yLabelText,P.nEntries,P.nAnimals), ...
    'FontName','Arial','FontSize',16);
set(ax,'FontName','Arial','FontSize',14,'LineWidth',1, ...
    'Box','off','TickDir','out');
grid(ax,'off');
axis(ax,'square');
pbaspect(ax,[1 1 1]);
end

function c = lightenColor(c0,amount)
c = c0 + amount*(1-c0);
c = min(max(c,0),1);
end
