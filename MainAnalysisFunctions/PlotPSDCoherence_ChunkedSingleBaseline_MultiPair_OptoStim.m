function [figC_cbv, figC_pupil, figPSD_1, figPSD_2, PopulationSummary, PSDSummary] = PlotPSDCoherence_ChunkedSingleBaseline_MultiPair_OptoStim(rootFolder, FP_animalIDs, SpectralResults, varargin)
% PlotPSDCoherence_ChunkedSingleBaseline_MultiPair_OptoStim
% -------------------------------------------------------------------------
% Population plots for coherence and PSD from OptoStim SpectralResults.
% Uses only the states present in the OptoStim analysis output.
%
% UPDATED:
% 1) States are split into two groups:
%    - WakeSleepOverview: {'Asleep','Alert','All'}
%    - StateSpecificSleep: {'Rest','NREM','REM'}  (or {'NREM','REM'} if Rest excluded)
% 2) Legends are removed from individual subplots and placed only in the
%    final tile of each figure.
% -------------------------------------------------------------------------

p = inputParser;
addParameter(p,'includeRest',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'saveFigs',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'fontName','Arial',@(s)ischar(s)||isstring(s));
addParameter(p,'fontSize',14,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'lineWidth',2.0,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'fpass',[1e-4 1],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'showError',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'errorMode','sem',@(s)ischar(s)||isstring(s));
addParameter(p,'errorAlpha',0.18,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'useCaMKIIaNames',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'splitStates',true,@(x)islogical(x)||isnumeric(x));

parse(p,varargin{:});
opt = p.Results;
opt.errorMode = lower(char(opt.errorMode));

pairMap = getPairMap();

stateNames = {'Asleep','Alert','All','NREM','REM'};
if logical(opt.includeRest)
    stateNames = [stateNames, {'Rest'}];
end

PopulationSummary = struct();
PopulationSummary.states = stateNames;
PopulationSummary.pairs = fieldnames(pairMap);

PSDSummary = struct();
PSDSummary.states = stateNames;
PSDSummary.signals = {'NE','ACh','Pupil','CBV_NE','CBV_ACh'};

saveDir = fullfile(rootFolder,'PSD_Coherence_ChunkedSingleBaseline_OptoStim');
if ~exist(saveDir,'dir')
    mkdir(saveDir);
end

stateColor = getStateColors(opt.includeRest);

% State groups
stateGroups = struct();
stateGroups(1).name = 'WakeSleepOverview';
stateGroups(1).states = {'Asleep','Alert','All'};

stateGroups(2).name = 'StateSpecificSleep';
if logical(opt.includeRest)
    stateGroups(2).states = {'REM','NREM','Rest'};
else
    stateGroups(2).states = {'REM','NREM'};
end

% Active grouping for plotting
if logical(opt.splitStates)
    activeGroups = stateGroups;
else
    activeGroups = struct('name', 'AllStatesOverlay', 'states', {stateNames});
end

%% ------------------------------------------------------------------------
% BUILD PAIR-BASED POPULATION SUMMARY (used for coherence)
% -------------------------------------------------------------------------
pairKeys = fieldnames(pairMap);
for pp = 1:numel(pairKeys)
    pairKey = pairKeys{pp};
    for ss = 1:numel(stateNames)
        stateName = stateNames{ss};

        [fC, Cmat, fP1, P1mat, fP2, P2mat, animalList] = ...
            collectAnimalSpectra(SpectralResults, FP_animalIDs, pairKey, stateName);

        PopulationSummary.(pairKey).(stateName).animalIDs = animalList;
        PopulationSummary.(pairKey).(stateName).nAnimals = size(Cmat,1);

        PopulationSummary.(pairKey).(stateName).fC = fC;
        PopulationSummary.(pairKey).(stateName).C_mean = mean(Cmat,1,'omitnan');
        PopulationSummary.(pairKey).(stateName).C_sem  = semRows(Cmat);
        PopulationSummary.(pairKey).(stateName).C_ci95 = ci95Rows(Cmat);

        PopulationSummary.(pairKey).(stateName).fP1 = fP1;
        PopulationSummary.(pairKey).(stateName).S1_mean = mean(P1mat,1,'omitnan');
        PopulationSummary.(pairKey).(stateName).S1_sem  = semRows(P1mat);
        PopulationSummary.(pairKey).(stateName).S1_ci95 = ci95Rows(P1mat);

        PopulationSummary.(pairKey).(stateName).fP2 = fP2;
        PopulationSummary.(pairKey).(stateName).S2_mean = mean(P2mat,1,'omitnan');
        PopulationSummary.(pairKey).(stateName).S2_sem  = semRows(P2mat);
        PopulationSummary.(pairKey).(stateName).S2_ci95 = ci95Rows(P2mat);
    end
end

%% ------------------------------------------------------------------------
% BUILD SIGNAL-BASED PSD SUMMARY (used only for PSD)
% -------------------------------------------------------------------------
signalDefs = getSignalPSDDefs();

for ss = 1:numel(stateNames)
    stateName = stateNames{ss};

    signalNames = fieldnames(signalDefs);
    for kk = 1:numel(signalNames)
        sigName = signalNames{kk};
        def = signalDefs.(sigName);

        [fSig, Smat, animalList] = collectSignalPSD( ...
            SpectralResults, FP_animalIDs, def.pairKey, def.whichPSD, stateName);

        PSDSummary.(sigName).(stateName).animalIDs = animalList;
        PSDSummary.(sigName).(stateName).f = fSig;
        PSDSummary.(sigName).(stateName).S_mean = mean(Smat,1,'omitnan');
        PSDSummary.(sigName).(stateName).S_sem  = semRows(Smat);
        PSDSummary.(sigName).(stateName).S_ci95 = ci95Rows(Smat);
    end
end

%% ------------------------------------------------------------------------
% COHERENCE BLOCK: CBV
% -------------------------------------------------------------------------
cbvPairs = {'NE_CBV_vs_NE_GFP','ACh_CBV_vs_ACh_GFP','NE_CBV_vs_Pupil'};
figC_cbv = gobjects(numel(activeGroups),1);

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    figC_cbv(gg) = figure( ...
        'Name',['Population_Coherence_CBV_OptoStim_' groupName], ...
        'NumberTitle','off','Color','w');
    tlo = tiledlayout(figC_cbv(gg),2,2,'Padding','compact','TileSpacing','compact');

    legendHandles = gobjects(0);
    legendText = {};

    for ii = 1:numel(cbvPairs)
        ax = nexttile(tlo,ii); hold(ax,'on'); axis(ax,'square');
        pairKey = cbvPairs{ii};

        if ~isfield(PopulationSummary,pairKey)
            title(ax,[pairKey ' missing'],'Interpreter','none');
            axis(ax,'off');
            continue
        end

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};

            if ~isfield(PopulationSummary.(pairKey),stateName)
                continue
            end

            S = PopulationSummary.(pairKey).(stateName);

            if isempty(S.fC) || isempty(S.C_mean)
                continue
            end

            use = S.fC >= opt.fpass(1) & S.fC <= opt.fpass(2) & S.fC > 0;
            if ~any(use)
                continue
            end

            x = S.fC(use);
            y = S.C_mean(use);

            if strcmpi(opt.errorMode,'ci95')
                err = S.C_ci95(use);
            else
                err = S.C_sem(use);
            end

            if logical(opt.showError) && ~isempty(err)
                xx = [x(:); flipud(x(:))];
                yy = [y(:) - err(:); flipud(y(:) + err(:))];
                patch('Parent',ax,'XData',xx,'YData',yy,...
                    'FaceColor',stateColor.(stateName),...
                    'FaceAlpha',opt.errorAlpha,...
                    'EdgeColor','none',...
                    'HandleVisibility','off');
            end

            h = plot(ax, x, y, '-', ...
                'Color', stateColor.(stateName), ...
                'LineWidth', opt.lineWidth);

            if ii == 1
                legendHandles(end+1) = h; %#ok<AGROW>
                legendText{end+1} = stateName; %#ok<AGROW>
            end
        end

        xlabel(ax,'Frequency (Hz)','FontName',opt.fontName,'FontSize',opt.fontSize);
        ylabel(ax,'Coherence','FontName',opt.fontName,'FontSize',opt.fontSize);

        sig1 = pairMap.(pairKey).sig1Label;
        sig2 = pairMap.(pairKey).sig2Label;

        sig1_lbl = mapPairLabel(sig1, opt.useCaMKIIaNames);
        sig2_lbl = mapPairLabel(sig2, opt.useCaMKIIaNames);

        title(ax, [sig2_lbl ' vs ' sig1_lbl], ...
            'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

        set(ax,'FontName',opt.fontName,'FontSize',opt.fontSize,'LineWidth',1.2,...
            'Box','off','TickDir','out','XColor',[0 0 0],'YColor',[0 0 0],...
            'XScale','log');

        xlim(ax,opt.fpass);
        ylim(ax,[0 1]);

        xline(ax, 0.02, '-k', 'LineWidth', .5, 'HandleVisibility','off');
        xline(ax, 0.35, '-k', 'LineWidth', .5, 'HandleVisibility','off');
    end

    % Last tile reserved for legend
    axLeg = nexttile(tlo,4);
    axis(axLeg,'off');
    if ~isempty(legendHandles)
        legend(axLeg, legendHandles, legendText, ...
            'Location','northwest','Box','off', ...
            'FontName',opt.fontName,'FontSize',opt.fontSize);
    end
end

%% ------------------------------------------------------------------------
% COHERENCE BLOCK: PUPIL
% -------------------------------------------------------------------------
pupilPairs = {'NE_GFP_vs_Pupil','ACh_GFP_vs_Pupil'};
figC_pupil = gobjects(numel(activeGroups),1);

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    figC_pupil(gg) = figure( ...
        'Name',['Population_Coherence_Pupil_OptoStim_' groupName], ...
        'NumberTitle','off','Color','w');
    tlo = tiledlayout(figC_pupil(gg),2,2,'Padding','compact','TileSpacing','compact');

    legendHandles = gobjects(0);
    legendText = {};

    for ii = 1:numel(pupilPairs)
        ax = nexttile(tlo,ii); hold(ax,'on'); axis(ax,'square');
        pairKey = pupilPairs{ii};

        if ~isfield(PopulationSummary,pairKey)
            title(ax,[pairKey ' missing'],'Interpreter','none');
            axis(ax,'off');
            continue
        end

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};

            if ~isfield(PopulationSummary.(pairKey),stateName)
                continue
            end

            S = PopulationSummary.(pairKey).(stateName);

            if isempty(S.fC) || isempty(S.C_mean)
                continue
            end

            use = S.fC >= opt.fpass(1) & S.fC <= opt.fpass(2) & S.fC > 0;
            if ~any(use)
                continue
            end

            x = S.fC(use);
            y = S.C_mean(use);

            if strcmpi(opt.errorMode,'ci95')
                err = S.C_ci95(use);
            else
                err = S.C_sem(use);
            end

            if logical(opt.showError) && ~isempty(err)
                xx = [x(:); flipud(x(:))];
                yy = [y(:) - err(:); flipud(y(:) + err(:))];
                patch('Parent',ax,'XData',xx,'YData',yy,...
                    'FaceColor',stateColor.(stateName),...
                    'FaceAlpha',opt.errorAlpha,...
                    'EdgeColor','none',...
                    'HandleVisibility','off');
            end

            h = plot(ax, x, y, '-', ...
                'Color', stateColor.(stateName), ...
                'LineWidth', opt.lineWidth);

            if ii == 1
                legendHandles(end+1) = h; %#ok<AGROW>
                legendText{end+1} = stateName; %#ok<AGROW>
            end
        end

        xlabel(ax,'Frequency (Hz)','FontName',opt.fontName,'FontSize',opt.fontSize);
        ylabel(ax,'Coherence','FontName',opt.fontName,'FontSize',opt.fontSize);

        sig1 = pairMap.(pairKey).sig1Label;
        sig2 = pairMap.(pairKey).sig2Label;

        sig1_lbl = mapPairLabel(sig1, opt.useCaMKIIaNames);
        sig2_lbl = mapPairLabel(sig2, opt.useCaMKIIaNames);

        title(ax, [sig2_lbl ' vs ' sig1_lbl], ...
            'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

        set(ax,'FontName',opt.fontName,'FontSize',opt.fontSize,'LineWidth',1.2,...
            'Box','off','TickDir','out','XColor',[0 0 0],'YColor',[0 0 0],...
            'XScale','log');

        xlim(ax,opt.fpass);
        ylim(ax,[0 1]);

        xline(ax, 0.02, '-k', 'LineWidth', .5, 'HandleVisibility','off');
        xline(ax, 0.35, '-k', 'LineWidth', .5, 'HandleVisibility','off');
    end

    % keep tile 3 empty
    axEmpty = nexttile(tlo,3); %#ok<NASGU>
    axis off

    % Last tile reserved for legend
    axLeg = nexttile(tlo,4);
    axis(axLeg,'off');
    if ~isempty(legendHandles)
        legend(axLeg, legendHandles, legendText, ...
            'Location','northwest','Box','off', ...
            'FontName',opt.fontName,'FontSize',opt.fontSize);
    end
end

%% ------------------------------------------------------------------------
% PSD BLOCK: FIGURE 1 (NE, ACh, Pupil)
% -------------------------------------------------------------------------
figPSD_1 = gobjects(numel(activeGroups),1);
plotOrder1 = {'NE','ACh','Pupil'};

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    figPSD_1(gg) = figure( ...
        'Name',['Population_PSD_Figure1_OptoStim_' groupName], ...
        'NumberTitle','off','Color','w');
    tlo = tiledlayout(figPSD_1(gg),2,2,'Padding','compact','TileSpacing','compact');

    legendHandles = gobjects(0);
    legendText = {};

    for ii = 1:numel(plotOrder1)
        sigName = plotOrder1{ii};
        ax = nexttile(tlo,ii); hold(ax,'on'); axis(ax,'square');

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};

            if ~isfield(PSDSummary.(sigName),stateName)
                continue
            end

            S = PSDSummary.(sigName).(stateName);

            if isempty(S.f) || isempty(S.S_mean)
                continue
            end

            use = S.f >= opt.fpass(1) & S.f <= opt.fpass(2) & S.f > 0 & S.S_mean > 0;
            if ~any(use)
                continue
            end

            x = S.f(use);
            y = S.S_mean(use);

            if strcmpi(opt.errorMode,'ci95')
                err = S.S_ci95(use);
            else
                err = S.S_sem(use);
            end

            if logical(opt.showError) && ~isempty(err)
                xx = [x(:); flipud(x(:))];
                yy = [y(:) - err(:); flipud(y(:) + err(:))];
                patch('Parent',ax,'XData',xx,'YData',yy,...
                    'FaceColor',stateColor.(stateName),...
                    'FaceAlpha',opt.errorAlpha,...
                    'EdgeColor','none',...
                    'HandleVisibility','off');
            end

            h = plot(ax, x, y, '-', ...
                'Color', stateColor.(stateName), ...
                'LineWidth', opt.lineWidth);

            if ii == 1
                legendHandles(end+1) = h; %#ok<AGROW>
                legendText{end+1} = stateName; %#ok<AGROW>
            end
        end

        xlabel(ax,'Frequency (Hz)','FontName',opt.fontName,'FontSize',opt.fontSize);
        ylabel(ax,'PSD','FontName',opt.fontName,'FontSize',opt.fontSize);

        lbl = getSignalLabel(sigName, opt.useCaMKIIaNames);
        title(ax, [lbl ' PSD'], ...
            'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

        set(ax,'FontName',opt.fontName,'FontSize',opt.fontSize,'LineWidth',1.2,...
            'Box','off','TickDir','out','XColor',[0 0 0],'YColor',[0 0 0],...
            'XScale','log','YScale','log');

        xlim(ax,opt.fpass);

        xline(ax, 0.02, '-k', 'LineWidth', .5, 'HandleVisibility','off');
        xline(ax, 0.35, '-k', 'LineWidth', .5, 'HandleVisibility','off');
    end

    % Last tile reserved for legend
    axLeg = nexttile(tlo,4);
    axis(axLeg,'off');
    if ~isempty(legendHandles)
        legend(axLeg, legendHandles, legendText, ...
            'Location','northwest','Box','off', ...
            'FontName',opt.fontName,'FontSize',opt.fontSize);
    end
end

%% ------------------------------------------------------------------------
% PSD BLOCK: FIGURE 2 (CBV_NE, CBV_ACh)
% -------------------------------------------------------------------------
figPSD_2 = gobjects(numel(activeGroups),1);
plotOrder2 = {'CBV_NE','CBV_ACh'};

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    figPSD_2(gg) = figure( ...
        'Name',['Population_PSD_Figure2_OptoStim_' groupName], ...
        'NumberTitle','off','Color','w');
    tlo = tiledlayout(figPSD_2(gg),2,2,'Padding','compact','TileSpacing','compact');

    legendHandles = gobjects(0);
    legendText = {};

    for ii = 1:numel(plotOrder2)
        sigName = plotOrder2{ii};
        ax = nexttile(tlo,ii); hold(ax,'on'); axis(ax,'square');

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};

            if ~isfield(PSDSummary.(sigName),stateName)
                continue
            end

            S = PSDSummary.(sigName).(stateName);

            if isempty(S.f) || isempty(S.S_mean)
                continue
            end

            use = S.f >= opt.fpass(1) & S.f <= opt.fpass(2) & S.f > 0 & S.S_mean > 0;
            if ~any(use)
                continue
            end

            x = S.f(use);
            y = S.S_mean(use);

            if strcmpi(opt.errorMode,'ci95')
                err = S.S_ci95(use);
            else
                err = S.S_sem(use);
            end

            if logical(opt.showError) && ~isempty(err)
                xx = [x(:); flipud(x(:))];
                yy = [y(:) - err(:); flipud(y(:) + err(:))];
                patch('Parent',ax,'XData',xx,'YData',yy,...
                    'FaceColor',stateColor.(stateName),...
                    'FaceAlpha',opt.errorAlpha,...
                    'EdgeColor','none',...
                    'HandleVisibility','off');
            end

            h = plot(ax, x, y, '-', ...
                'Color', stateColor.(stateName), ...
                'LineWidth', opt.lineWidth);

            if ii == 1
                legendHandles(end+1) = h; %#ok<AGROW>
                legendText{end+1} = stateName; %#ok<AGROW>
            end
        end

        xlabel(ax,'Frequency (Hz)','FontName',opt.fontName,'FontSize',opt.fontSize);
        ylabel(ax,'PSD','FontName',opt.fontName,'FontSize',opt.fontSize);

        lbl = getSignalLabel(sigName, opt.useCaMKIIaNames);
        title(ax, [lbl ' PSD'], ...
            'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

        set(ax,'FontName',opt.fontName,'FontSize',opt.fontSize,'LineWidth',1.2,...
            'Box','off','TickDir','out','XColor',[0 0 0],'YColor',[0 0 0],...
            'XScale','log','YScale','log');

        xlim(ax,opt.fpass);

        xline(ax, 0.02, '-k', 'LineWidth', .5, 'HandleVisibility','off');
        xline(ax, 0.35, '-k', 'LineWidth', .5, 'HandleVisibility','off');
    end

    % keep tile 3 empty
    axEmpty = nexttile(tlo,3); %#ok<NASGU>
    axis off

    % Last tile reserved for legend
    axLeg = nexttile(tlo,4);
    axis(axLeg,'off');
    if ~isempty(legendHandles)
        legend(axLeg, legendHandles, legendText, ...
            'Location','northwest','Box','off', ...
            'FontName',opt.fontName,'FontSize',opt.fontSize);
    end
end

%% ------------------------------------------------------------------------
% SAVE
% -------------------------------------------------------------------------
if logical(opt.saveFigs)
    figList = {};

    for gg = 1:numel(activeGroups)
        figList(end+1,:) = {figC_cbv(gg),   ['Population_Coherence_CBV_OptoStim_' activeGroups(gg).name]}; %#ok<AGROW>
        figList(end+1,:) = {figC_pupil(gg), ['Population_Coherence_Pupil_OptoStim_' activeGroups(gg).name]}; %#ok<AGROW>
        figList(end+1,:) = {figPSD_1(gg),   ['Population_PSD_Figure1_OptoStim_' activeGroups(gg).name]}; %#ok<AGROW>
        figList(end+1,:) = {figPSD_2(gg),   ['Population_PSD_Figure2_OptoStim_' activeGroups(gg).name]}; %#ok<AGROW>
    end

    for ii = 1:size(figList,1)
        figH = figList{ii,1};
        stub = figList{ii,2};

        if isempty(figH) || ~ishandle(figH)
            continue
        end

        set(figH,'PaperPositionMode','auto');

        curPos = get(figH,'Position');
        if curPos(3) > curPos(4)
            set(figH,'PaperOrientation','landscape');
        else
            set(figH,'PaperOrientation','portrait');
        end

        drawnow;

        print(figH, fullfile(saveDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
        print(figH, fullfile(saveDir,[stub '.png']), '-dpng', '-r600');
        savefig(figH, fullfile(saveDir,[stub '.fig']));
    end

    save(fullfile(saveDir,'Population_PSD_Coherence_Summary_OptoStim.mat'), ...
        'PopulationSummary','PSDSummary','-v7.3');
end

end

%% =========================================================================
% HELPERS
% =========================================================================
function [fC, Cmat, fP1, P1mat, fP2, P2mat, animalList] = ...
    collectAnimalSpectra(SpectralResults, FP_animalIDs, pairKey, stateName)

fC = [];
Cmat = [];
fP1 = [];
P1mat = [];
fP2 = [];
P2mat = [];
animalList = {};

for aa = 1:numel(FP_animalIDs)
    animalID = FP_animalIDs{aa};

    if ~isfield(SpectralResults,animalID) || ...
       ~isfield(SpectralResults.(animalID),'pairs') || ...
       ~isfield(SpectralResults.(animalID).pairs,pairKey)
        continue
    end

    if ~isfield(SpectralResults.(animalID).pairs.(pairKey),'states') || ...
       ~isfield(SpectralResults.(animalID).pairs.(pairKey).states,stateName)
        continue
    end

    S = SpectralResults.(animalID).pairs.(pairKey).states.(stateName);

    if ~isfield(S,'f') || isempty(S.f) || ~isfield(S,'C_mean') || isempty(S.C_mean)
        continue
    end

    if isempty(fC)
        fC  = S.f(:)';
        fP1 = fC;
        fP2 = fC;
    end

    if numel(S.f) ~= numel(fC) || any(abs(S.f(:)' - fC) > 1e-9)
        Cvec  = interp1(S.f, S.C_mean,  fC,  'linear', nan);
        P1vec = interp1(S.f, S.S1_mean, fP1, 'linear', nan);
        P2vec = interp1(S.f, S.S2_mean, fP2, 'linear', nan);
    else
        Cvec  = S.C_mean(:)';
        P1vec = S.S1_mean(:)';
        P2vec = S.S2_mean(:)';
    end

    Cmat(end+1,:)  = Cvec;  %#ok<AGROW>
    P1mat(end+1,:) = P1vec; %#ok<AGROW>
    P2mat(end+1,:) = P2vec; %#ok<AGROW>
    animalList{end+1,1} = animalID; %#ok<AGROW>
end
end

function [fOut, Smat, animalList] = collectSignalPSD( ...
    SpectralResults, FP_animalIDs, pairKey, whichPSD, stateName)

fOut = [];
Smat = [];
animalList = {};

for aa = 1:numel(FP_animalIDs)
    animalID = FP_animalIDs{aa};

    if ~isfield(SpectralResults,animalID) || ...
       ~isfield(SpectralResults.(animalID),'pairs') || ...
       ~isfield(SpectralResults.(animalID).pairs,pairKey)
        continue
    end

    if ~isfield(SpectralResults.(animalID).pairs.(pairKey),'states') || ...
       ~isfield(SpectralResults.(animalID).pairs.(pairKey).states,stateName)
        continue
    end

    S = SpectralResults.(animalID).pairs.(pairKey).states.(stateName);

    if ~isfield(S,'f') || isempty(S.f)
        continue
    end

    switch lower(whichPSD)
        case 's1'
            if ~isfield(S,'S1_mean') || isempty(S.S1_mean)
                continue
            end
            SvecThis = S.S1_mean(:)';
        case 's2'
            if ~isfield(S,'S2_mean') || isempty(S.S2_mean)
                continue
            end
            SvecThis = S.S2_mean(:)';
        otherwise
            error('whichPSD must be ''S1'' or ''S2''.');
    end

    if isempty(fOut)
        fOut = S.f(:)';
    end

    if numel(S.f) ~= numel(fOut) || any(abs(S.f(:)' - fOut) > 1e-9)
        Svec = interp1(S.f, SvecThis, fOut, 'linear', nan);
    else
        Svec = SvecThis;
    end

    Smat(end+1,:) = Svec; %#ok<AGROW>
    animalList{end+1,1} = animalID; %#ok<AGROW>
end
end

function defs = getSignalPSDDefs()
defs = struct();

defs.NE.pairKey   = 'NE_CBV_vs_NE_GFP';
defs.NE.whichPSD  = 'S2';

defs.ACh.pairKey  = 'ACh_CBV_vs_ACh_GFP';
defs.ACh.whichPSD = 'S2';

defs.Pupil.pairKey  = 'NE_GFP_vs_Pupil';
defs.Pupil.whichPSD = 'S2';

defs.CBV_NE.pairKey  = 'NE_CBV_vs_NE_GFP';
defs.CBV_NE.whichPSD = 'S1';

defs.CBV_ACh.pairKey  = 'ACh_CBV_vs_ACh_GFP';
defs.CBV_ACh.whichPSD = 'S1';
end

function s = semRows(M)
if isempty(M)
    s = [];
elseif size(M,1) > 1
    s = std(M,0,1,'omitnan') ./ sqrt(size(M,1));
else
    s = nan(1,size(M,2));
end
end

function c = ci95Rows(M)
if isempty(M)
    c = [];
elseif size(M,1) > 1
    n = size(M,1);
    sem = std(M,0,1,'omitnan') ./ sqrt(n);
    tcrit = tinv(0.975, n - 1);
    c = tcrit .* sem;
else
    c = nan(1,size(M,2));
end
end

function c = getStateColors(includeRest)
c.Alert  = [30 240 30]/255;
c.NREM   = [0 174 239]/255;
c.REM    = [190 30 45]/255;
c.Asleep = [0.05 0.20 0.55];
c.All    = [0.45 0.45 0.45];

if includeRest
    c.Rest = [0.10 0.10 0.10];
end
end

function pairMap = getPairMap()
pairMap = struct();

pairMap.NE_CBV_vs_NE_GFP.display = 'NE vs CBV';
pairMap.NE_CBV_vs_NE_GFP.sig1Label = 'CBV';
pairMap.NE_CBV_vs_NE_GFP.sig2Label = 'NE';

pairMap.ACh_CBV_vs_ACh_GFP.display = 'ACh vs CBV';
pairMap.ACh_CBV_vs_ACh_GFP.sig1Label = 'CBV';
pairMap.ACh_CBV_vs_ACh_GFP.sig2Label = 'ACh';

pairMap.NE_CBV_vs_Pupil.display = 'Pupil vs CBV';
pairMap.NE_CBV_vs_Pupil.sig1Label = 'CBV';
pairMap.NE_CBV_vs_Pupil.sig2Label = 'Pupil';

pairMap.NE_GFP_vs_Pupil.display = 'NE vs Pupil';
pairMap.NE_GFP_vs_Pupil.sig1Label = 'NE';
pairMap.NE_GFP_vs_Pupil.sig2Label = 'Pupil';

pairMap.ACh_GFP_vs_Pupil.display = 'ACh vs Pupil';
pairMap.ACh_GFP_vs_Pupil.sig1Label = 'ACh';
pairMap.ACh_GFP_vs_Pupil.sig2Label = 'Pupil';
end

function lbl = getSignalLabel(sigName, useCaMKIIaNames)
if ~useCaMKIIaNames
    switch sigName
        case 'NE'
            lbl = 'NE';
        case 'ACh'
            lbl = 'ACh';
        case 'Pupil'
            lbl = 'Pupil';
        case 'CBV_NE'
            lbl = 'CBV (NE)';
        case 'CBV_ACh'
            lbl = 'CBV (ACh)';
        otherwise
            lbl = sigName;
    end
else
    switch sigName
        case 'NE'
            lbl = 'CaMKIIa RH';
        case 'ACh'
            lbl = 'CaMKIIa LH';
        case 'Pupil'
            lbl = 'Pupil';
        case 'CBV_NE'
            lbl = 'CBV (CaMKIIa RH)';
        case 'CBV_ACh'
            lbl = 'CBV (CaMKIIa LH)';
        otherwise
            lbl = sigName;
    end
end
end

function lbl = mapPairLabel(sig, useCaMKIIaNames)
if ~useCaMKIIaNames
    lbl = sig;
    return
end

switch sig
    case 'NE'
        lbl = 'CaMKIIa RH';
    case 'ACh'
        lbl = 'CaMKIIa LH';
    case 'CBV'
        lbl = 'CBV';
    case 'Pupil'
        lbl = 'Pupil';
    otherwise
        lbl = sig;
end
end