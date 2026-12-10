% PURPOSE Preserve the original figure design; no visual redesign.
% SOURCE FiguresGenerations/PlotPSDCoherence_ChunkedSingleBaseline_MultiPair.m (unchanged).
% INPUT cached analysis and a separate new output directory.
% OUTPUT original-style figures/mean exports; no source-data writes.
function [figC_cbv, figC_pupil, figPSD_1, figPSD_2, PopulationSummary, PSDSummary] = OriginalSpectral_CaMKIIa(rootFolder, FP_animalIDs, SpectralResults, varargin)
% PlotPSDCoherence_ChunkedSingleBaseline_MultiPair
% -------------------------------------------------------------------------
% Population plots for coherence and PSD from SpectralResults.
% States can include Asleep, Alert, All, Stim, NREM, REM, and optionally Rest.
%
% UPDATED:
%   1) State traces can be split across two figure groups:
%        - WakeSleepStimOverview: {'Stim','All','Alert','Asleep'}
%        - StateSpecificSleep: {'Rest','NREM','REM'} (or {'NREM','REM'})
%   2) Legends are removed from data subplots and shown only in the last
%      tile of each figure.
%   3) Added splitStates toggle:
%        - true  -> split figures by state groups
%        - false -> overlay all states in one figure
%
% COHERENCE:
%   pair-based
%
% PSD:
%   Signal-based, with exactly 5 PSD panels:
%       1. NE
%       2. ACh
%       3. Pupil
%       4. CBV (NE side)
%       5. CBV (ACh side)
% -------------------------------------------------------------------------

p = inputParser;
addParameter(p,'includeRest',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'saveFigs',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'fontName','Arial',@(s)ischar(s)||isstring(s));
addParameter(p,'fontSize',11,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'lineWidth',2.0,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'fpass',[1e-4 1],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'showError',true,@(x)islogical(x)||isnumeric(x));
addParameter(p,'errorMode','sem',@(s)ischar(s)||isstring(s));
addParameter(p,'errorAlpha',0.18,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'useCaMKIIaNames',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'splitStates',true,@(x)islogical(x)||isnumeric(x));

addParameter(p,'pupilCBVHemi','Right',@(x)ismember(string(x),["Left","Right"]));
addParameter(p,'combineValidHemispheres',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'hemisphereSelection',struct(),@(x)isstruct(x)||isempty(x));
addParameter(p,'showConfCLine',true,@(x)islogical(x)||isnumeric(x));
parse(p,varargin{:});
opt = p.Results;
opt.errorMode = lower(char(opt.errorMode));
if logical(opt.showConfCLine)
    % Per-state pooled segment-count reference, NOT a population-level significance test.
end

if logical(opt.combineValidHemispheres)
    SpectralResults = combineSpectralValidHemispheres(SpectralResults,FP_animalIDs,opt.hemisphereSelection);
end

pairMap = getPairMap();
if logical(opt.combineValidHemispheres)
    pairMap.NE_CBV_vs_NE_GFP.display = 'CaMKIIa vs CBV';
    pairMap.NE_CBV_vs_NE_GFP.sig1Label = 'CBV';
    pairMap.NE_CBV_vs_NE_GFP.sig2Label = 'CaMKIIa';
    pairMap.NE_GFP_vs_Pupil.display = 'CaMKIIa vs Pupil';
    pairMap.NE_GFP_vs_Pupil.sig1Label = 'CaMKIIa';
    pairMap.NE_GFP_vs_Pupil.sig2Label = 'Pupil';
    pairMap.NE_CBV_vs_Pupil.sig1Label = 'CBV';
else
    pairMap.NE_CBV_vs_Pupil.sig1Label = 'CBV RH';
end
pairMap.ACh_CBV_vs_Pupil = pairMap.NE_CBV_vs_Pupil;
pairMap.ACh_CBV_vs_Pupil.sig1Label = 'CBV LH';
pairMap.ACh_CBV_vs_Pupil.display = 'Pupil vs CBV LH';

stateNames = {'Asleep','Stim','All','Alert','NREM','REM'};
if logical(opt.includeRest)
    stateNames = [stateNames, {'Rest'}];
end

stateGroups = struct();
stateGroups(1).name = 'WakeSleepStimOverview';
stateGroups(1).states = {'Asleep','Stim','All','Alert'};

stateGroups(2).name = 'StateSpecificSleep';
if logical(opt.includeRest)
    stateGroups(2).states = {'REM','NREM','Rest'};
else
    stateGroups(2).states = {'REM','NREM'};
end

if logical(opt.splitStates)
    activeGroups = stateGroups;
else
    activeGroups = struct( ...
        'name', 'AllStatesOverlay', ...
        'states', {stateNames});
end

PopulationSummary = struct();
PopulationSummary.states = stateNames;
PopulationSummary.pairs = fieldnames(pairMap);

PSDSummary = struct();
PSDSummary.states = stateNames;
if logical(opt.combineValidHemispheres)
    PSDSummary.signals = {'NE','Pupil','CBV_NE'};
else
    PSDSummary.signals = {'NE','ACh','Pupil','CBV_NE','CBV_ACh'};
end

saveDir = fullfile(rootFolder,'Figures');
if ~exist(saveDir,'dir')
    mkdir(saveDir);
end

stateColor = getStateColors(opt.includeRest);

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
        % Descriptive pooled-segment Chronux reference (not a population significance test).
        PopulationSummary.(pairKey).(stateName).confC_mean = ...
            pooledSegmentConfC(SpectralResults,animalList,pairKey,stateName);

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
if logical(opt.combineValidHemispheres)
    signalDefs = rmfield(signalDefs,{'ACh','CBV_ACh'});
else
    if strcmp(opt.pupilCBVHemi,'Left'), signalDefs.Pupil.pairKey='ACh_GFP_vs_Pupil'; end
end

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
% COHERENCE BLOCK: CBV GROUP
% -------------------------------------------------------------------------
if logical(opt.combineValidHemispheres)
    cbvPairs = {'NE_CBV_vs_NE_GFP','NE_CBV_vs_Pupil'};
else
    cbvPairs = {'NE_CBV_vs_NE_GFP','ACh_CBV_vs_ACh_GFP','NE_CBV_vs_Pupil'};
    if strcmp(opt.pupilCBVHemi,'Left'), cbvPairs{3}='ACh_CBV_vs_Pupil'; end
end
figC_cbv = gobjects(numel(activeGroups),1);

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    figC_cbv(gg) = figure( ...
        'Name',['Population_Coherence_CBV_' groupName], ...
        'NumberTitle','off','Color','w', ...
        'Units','inches','Position',[1 1 7.5 9.5]);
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

            % Pooled-segment reference threshold for this state (descriptive only).
            % This is NOT a population-level significance test.
            if logical(opt.showConfCLine) && isfield(S,'confC_mean') && ...
                    isfinite(S.confC_mean) && S.confC_mean>=0
                yline(ax,S.confC_mean,':', ...
                    'Color',stateColor.(stateName),'LineWidth',0.85, ...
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

        sig1_lbl = mapPairLabel(sig1, opt.useCaMKIIaNames, opt.combineValidHemispheres);
        sig2_lbl = mapPairLabel(sig2, opt.useCaMKIIaNames, opt.combineValidHemispheres);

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

    axLeg = nexttile(tlo,4);
    axis(axLeg,'off');
    if ~isempty(legendHandles)
        legend(axLeg, legendHandles, legendText, ...
            'Location','northwest','Box','off', ...
            'FontName',opt.fontName,'FontSize',opt.fontSize);
    end
end

%% ------------------------------------------------------------------------
% COHERENCE BLOCK: PUPIL GROUP
% -------------------------------------------------------------------------
if logical(opt.combineValidHemispheres)
    pupilPairs = {'NE_GFP_vs_Pupil'};
else
    pupilPairs = {'NE_GFP_vs_Pupil','ACh_GFP_vs_Pupil'};
end
figC_pupil = gobjects(numel(activeGroups),1);

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    figC_pupil(gg) = figure( ...
        'Name',['Population_Coherence_Pupil_' groupName], ...
        'NumberTitle','off','Color','w', ...
        'Units','inches','Position',[1 1 7.5 9.5]);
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

            % Pooled-segment reference threshold for this state (descriptive only).
            % This is NOT a population-level significance test.
            if logical(opt.showConfCLine) && isfield(S,'confC_mean') && ...
                    isfinite(S.confC_mean) && S.confC_mean>=0
                yline(ax,S.confC_mean,':', ...
                    'Color',stateColor.(stateName),'LineWidth',0.85, ...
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

        sig1_lbl = mapPairLabel(sig1, opt.useCaMKIIaNames, opt.combineValidHemispheres);
        sig2_lbl = mapPairLabel(sig2, opt.useCaMKIIaNames, opt.combineValidHemispheres);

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

    axEmpty = nexttile(tlo,3); %#ok<NASGU>
    axis off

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
if logical(opt.combineValidHemispheres)
    plotOrder1 = {'NE','Pupil'};
else
    plotOrder1 = {'NE','ACh','Pupil'};
end

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    figPSD_1(gg) = figure( ...
        'Name',['Population_PSD_Figure1_' groupName], ...
        'NumberTitle','off','Color','w', ...
        'Units','inches','Position',[1 1 7.5 9.5]);
    tlo = tiledlayout(figPSD_1(gg),2,2,'Padding','compact','TileSpacing','compact');

    legendHandles = gobjects(0);
    legendText = {};

    for ii = 1:numel(plotOrder1)
        sigName = plotOrder1{ii};
        ax = nexttile(tlo,ii); hold(ax,'on'); axis(ax,'square');

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};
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

        lbl = getSignalLabel(sigName, opt.useCaMKIIaNames, opt.combineValidHemispheres);
        if logical(opt.combineValidHemispheres)
            if strcmp(sigName,'NE'), lbl='CaMKIIa'; end
            if strcmp(sigName,'CBV_NE'), lbl='CBV'; end
        end
        title(ax, [lbl ' PSD'], ...
            'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

        set(ax,'FontName',opt.fontName,'FontSize',opt.fontSize,'LineWidth',1.2,...
            'Box','off','TickDir','out','XColor',[0 0 0],'YColor',[0 0 0],...
            'XScale','log','YScale','log');

        xlim(ax,opt.fpass);

        xline(ax, 0.02, '-k', 'LineWidth', .5, 'HandleVisibility','off');
        xline(ax, 0.35, '-k', 'LineWidth', .5, 'HandleVisibility','off');
    end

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
if logical(opt.combineValidHemispheres)
    plotOrder2 = {'CBV_NE'};
else
    plotOrder2 = {'CBV_NE','CBV_ACh'};
end

for gg = 1:numel(activeGroups)
    groupName = activeGroups(gg).name;
    theseStates = activeGroups(gg).states;

    figPSD_2(gg) = figure( ...
        'Name',['Population_PSD_Figure2_' groupName], ...
        'NumberTitle','off','Color','w', ...
        'Units','inches','Position',[1 1 7.5 9.5]);
    tlo = tiledlayout(figPSD_2(gg),2,2,'Padding','compact','TileSpacing','compact');

    legendHandles = gobjects(0);
    legendText = {};

    for ii = 1:numel(plotOrder2)
        sigName = plotOrder2{ii};
        ax = nexttile(tlo,ii); hold(ax,'on'); axis(ax,'square');

        for ss = 1:numel(theseStates)
            stateName = theseStates{ss};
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

        lbl = getSignalLabel(sigName, opt.useCaMKIIaNames, opt.combineValidHemispheres);
        if logical(opt.combineValidHemispheres)
            if strcmp(sigName,'NE'), lbl='CaMKIIa'; end
            if strcmp(sigName,'CBV_NE'), lbl='CBV'; end
        end
        title(ax, [lbl ' PSD'], ...
            'FontName',opt.fontName,'FontSize',opt.fontSize,'Interpreter','none');

        set(ax,'FontName',opt.fontName,'FontSize',opt.fontSize,'LineWidth',1.2,...
            'Box','off','TickDir','out','XColor',[0 0 0],'YColor',[0 0 0],...
            'XScale','log','YScale','log');

        xlim(ax,opt.fpass);

        xline(ax, 0.02, '-k', 'LineWidth', .5, 'HandleVisibility','off');
        xline(ax, 0.35, '-k', 'LineWidth', .5, 'HandleVisibility','off');
    end

    axEmpty = nexttile(tlo,3); %#ok<NASGU>
    axis off

    axLeg = nexttile(tlo,4);
    axis(axLeg,'off');
    if ~isempty(legendHandles)
        legend(axLeg, legendHandles, legendText, ...
            'Location','northwest','Box','off', ...
            'FontName',opt.fontName,'FontSize',opt.fontSize);
    end
end

%% Merge the three signal/pair panels in the combined hemisphere mode only.
if logical(opt.combineValidHemispheres)
    for gg=1:numel(activeGroups)
        % Reparent the pupil coherence plot into unused third tile.
        tgt=findobj(figC_cbv(gg),'Type','tiledlayout');
        source=findobj(figC_pupil(gg),'Type','axes');
        for qq=1:numel(source)
            a=source(qq);
            if ~isempty(a.Children) && ~strcmp(a.Visible,'off')
                axNew=nexttile(tgt,3); cla(axNew);
                copyobj(allchild(a),axNew);
                copySpectralAxesStyle(a,axNew);
                break
            end
        end
        close(figC_pupil(gg)); figC_pupil(gg)=gobjects(1);
        % Move CBV PSD from the second PSD figure into unused third tile.
        tgt=findobj(figPSD_1(gg),'Type','tiledlayout');
        source=findobj(figPSD_2(gg),'Type','axes');
        for qq=1:numel(source)
            a=source(qq);
            if ~isempty(a.Children) && ~strcmp(a.Visible,'off')
                axNew=nexttile(tgt,3); cla(axNew);
                copyobj(allchild(a),axNew);
                copySpectralAxesStyle(a,axNew);
                break
            end
        end
        close(figPSD_2(gg)); figPSD_2(gg)=gobjects(1);
    end
end

%% ------------------------------------------------------------------------
% SAVE
% -------------------------------------------------------------------------
if logical(opt.saveFigs)
    figList = {};

    for gg = 1:numel(activeGroups)
        figList(end+1,:) = {figC_cbv(gg),   ['Population_Coherence_CBV_' activeGroups(gg).name]}; %#ok<AGROW>
        if ~logical(opt.combineValidHemispheres)
            figList(end+1,:) = {figC_pupil(gg), ['Population_Coherence_Pupil_' activeGroups(gg).name]}; %#ok<AGROW>
        end
        figList(end+1,:) = {figPSD_1(gg),   ['Population_PSD_Figure1_' activeGroups(gg).name]}; %#ok<AGROW>
        if ~logical(opt.combineValidHemispheres)
            figList(end+1,:) = {figPSD_2(gg), ['Population_PSD_Figure2_' activeGroups(gg).name]}; %#ok<AGROW>
        end
    end

    for ii = 1:size(figList,1)
        figH = figList{ii,1};
        stub = figList{ii,2};

        if isempty(figH) || ~ishandle(figH)
            continue
        end

        SaveFigureLetter_CaMKIIa(figH,saveDir,stub);
    end

    save(fullfile(saveDir,'Population_PSD_Coherence_Summary.mat'), ...
        'PopulationSummary','PSDSummary','-v7.3');
end

end

%% =========================================================================
% HELPERS
% =========================================================================

function R = combineSpectralValidHemispheres(R,animalIDs,hemisphereSelection)
for aa=1:numel(animalIDs)
    id=animalIDs{aa};
    if ~isfield(R,id) || ~isfield(R.(id),'pairs'), continue; end
    [useL,useR]=selectedSidesSpec(id,hemisphereSelection);
    P=R.(id).pairs;
    P.NE_CBV_vs_NE_GFP = chooseAverageSpectralPair(P,'ACh_CBV_vs_ACh_GFP','NE_CBV_vs_NE_GFP',useL,useR,'CBV','CaMKIIa');
    P.NE_GFP_vs_Pupil  = chooseAverageSpectralPair(P,'ACh_GFP_vs_Pupil','NE_GFP_vs_Pupil',useL,useR,'CaMKIIa','Pupil');
    P.NE_CBV_vs_Pupil  = chooseAverageSpectralPair(P,'ACh_CBV_vs_Pupil','NE_CBV_vs_Pupil',useL,useR,'CBV','Pupil');
    rm={'ACh_CBV_vs_ACh_GFP','ACh_GFP_vs_Pupil','ACh_CBV_vs_Pupil'};
    for rr=1:numel(rm), if isfield(P,rm{rr}), P=rmfield(P,rm{rr}); end, end
    R.(id).pairs=P;
end
end

function out=chooseAverageSpectralPair(P,leftKey,rightKey,useL,useR,sig1,sig2)
L=[]; Q=[];
if useL && isfield(P,leftKey), L=P.(leftKey); end
if useR && isfield(P,rightKey), Q=P.(rightKey); end
if isempty(L) && isempty(Q)
    out=struct('sig1Type',sig1,'sig2Type',sig2,'pairType','Combined','states',struct());
elseif isempty(L), out=Q;
elseif isempty(Q), out=L;
else
    out=Q;
    sts=union(fieldnames(L.states),fieldnames(Q.states));
    for ss=1:numel(sts)
        st=sts{ss};
        if isfield(L.states,st) && isfield(Q.states,st)
            out.states.(st)=averageSpectralState(L.states.(st),Q.states.(st));
        elseif isfield(L.states,st)
            out.states.(st)=L.states.(st);
        else
            out.states.(st)=Q.states.(st);
        end
    end
end
out.sig1Type=sig1; out.sig2Type=sig2; out.pairType='Combined';
end

function S=averageSpectralState(A,B)
% If one selected hemisphere has no usable data for this state, use the
% available hemisphere rather than dropping the state for the animal.
validA = isfield(A,'f') && ~isempty(A.f);
validB = isfield(B,'f') && ~isempty(B.f);

if validA && ~validB
    S=A;
    return
elseif validB && ~validA
    S=B;
    return
elseif ~validA && ~validB
    S=A;
    return
end

S=A;
f=A.f(:)';
names={'C_mean','C_sem','C2_mean','C2_sem','phi_mean','S1_mean','S1_sem','S2_mean','S2_sem','confC_mean','confC_sem'};
for kk=1:numel(names)
    nm=names{kk};
    hasA=isfield(A,nm) && ~isempty(A.(nm));
    hasB=isfield(B,nm) && ~isempty(B.(nm));

    if hasA && hasB
        bv=B.(nm);
        if numel(B.f)~=numel(f) || any(abs(B.f(:)'-f)>1e-9)
            if isvector(bv) && numel(bv)==numel(B.f)
                bv=interp1(B.f,bv,f,'linear',nan);
            end
        end
        av=A.(nm);
        if numel(av)==numel(bv)
            if strcmp(nm,'confC_mean')
                S.(nm)=max([av(:)';bv(:)'],[],1,'omitnan');
            else
                S.(nm)=mean([av(:)';bv(:)'],1,'omitnan');
            end
        end
    elseif hasB
        bv=B.(nm);
        if isvector(bv) && (numel(B.f)~=numel(f) || any(abs(B.f(:)'-f)>1e-9))
            bv=interp1(B.f,bv,f,'linear',nan);
        end
        S.(nm)=bv;
    end
end
S.f=f;

if isfield(A,'nSegments') && isfield(B,'nSegments')
    S.nSegments=min(A.nSegments,B.nSegments);
elseif isfield(B,'nSegments')
    S.nSegments=B.nSegments;
end
end

function [useL,useR]=selectedSidesSpec(id,sel)
useL=true; useR=true;
if ~isempty(sel) && isfield(sel,id)
    s=upper(string(sel.(id)));
    useL=s=="LH"||s=="BOTH"; useR=s=="RH"||s=="BOTH";
end
end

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

    if isempty(S.f) || isempty(S.C_mean)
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

    if isempty(S.f)
        continue
    end

    switch lower(whichPSD)
        case 's1'
            if isempty(S.S1_mean)
                continue
            end
            SvecThis = S.S1_mean(:)';
        case 's2'
            if isempty(S.S2_mean)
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
c.Stim   = [0.85 0.55 0.10];

if includeRest
    c.Rest = [0.10 0.10 0.10];
end
end

function lims = expandLimits(limsIn, frac)
if nargin < 2
    frac = 0.08;
end

if isempty(limsIn) || any(~isfinite(limsIn))
    lims = [-1 1];
    return
end

lo = limsIn(1);
hi = limsIn(2);

if lo == hi
    pad = max(1e-6, abs(lo)*0.1);
else
    pad = (hi - lo)*frac;
end

lims = [lo - pad, hi + pad];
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

function lbl = getSignalLabel(sigName, useCaMKIIaNames, combineValidHemispheres)
if nargin < 3
    combineValidHemispheres = false;
end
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
            if logical(combineValidHemispheres), lbl = 'CaMKIIa'; else, lbl = 'CaMKIIa RH'; end
        case 'ACh'
            if logical(combineValidHemispheres), lbl = 'CaMKIIa'; else, lbl = 'CaMKIIa LH'; end
        case 'Pupil'
            lbl = 'Pupil';
        case 'CBV_NE'
            if logical(combineValidHemispheres), lbl = 'CBV'; else, lbl = 'CBV (CaMKIIa RH)'; end
        case 'CBV_ACh'
            if logical(combineValidHemispheres), lbl = 'CBV'; else, lbl = 'CBV (CaMKIIa LH)'; end
        otherwise
            lbl = sigName;
    end
end
end

function lbl = mapPairLabel(sig, useCaMKIIaNames, combineValidHemispheres)
if nargin < 3
    combineValidHemispheres = false;
end
if ~useCaMKIIaNames
    lbl = sig;
    return
end

switch sig
    case 'NE'
        if logical(combineValidHemispheres), lbl = 'CaMKIIa'; else, lbl = 'CaMKIIa RH'; end
    case 'ACh'
        if logical(combineValidHemispheres), lbl = 'CaMKIIa'; else, lbl = 'CaMKIIa LH'; end
    case 'CBV'
        lbl = 'CBV';
    case 'Pupil'
        lbl = 'Pupil';
    otherwise
        lbl = sig;
end
end

function value=pooledSegmentConfC(R,ids,pairKey,stateName)
% DESCRIPTIVE reference only: assumes each animal segment is independent and
% pooled into one trial-averaged Chronux estimate. The plotted C_mean is
% actually the mean of animal estimates, not this pooled estimator.
% Accordingly this line must NOT be interpreted as a population p<0.05 test.
%
% Uses state-specific Chronux settings from CalculateSpectral_CaMKIIa:
% Rest/Alert/Asleep/All/Stim use K=9, NREM/REM use K=5, alpha=0.05.
% Each selected animal contributes nSegments ONCE, even when the LH/RH
% traces have been averaged into one animal's combined representation.
value=NaN;
if any(strcmpi(stateName,{'NREM','REM'}))
    K=5;
else
    K=9;
end
alpha=0.05;
totalSegments=0;
for k=1:numel(ids)
    id=ids{k};
    if ~isfield(R,id) || ~isfield(R.(id),'pairs') || ...
            ~isfield(R.(id).pairs,pairKey), continue; end
    q=R.(id).pairs.(pairKey);
    if ~isfield(q.states,stateName), continue; end
    st=q.states.(stateName);
    if ~isfield(st,'nSegments') || ~isscalar(st.nSegments) || ...
            ~isfinite(st.nSegments) || st.nSegments<1 || ...
            ~isfield(st,'C_mean') || isempty(st.C_mean), continue; end
    totalSegments=totalSegments+floor(st.nSegments);
end
if totalSegments>0 && (K*totalSegments)>1
    value=sqrt(1-alpha^(1/(K*totalSegments-1)));
end
end

function copySpectralAxesStyle(from,to)
set(to,'XScale',from.XScale,'YScale',from.YScale,'XLim',from.XLim, ...
   'YLim',from.YLim,'FontName',from.FontName,'FontSize',from.FontSize, ...
   'Box',from.Box,'TickDir',from.TickDir,'LineWidth',from.LineWidth);
xlabel(to,from.XLabel.String); ylabel(to,from.YLabel.String);
title(to,from.Title.String,'Interpreter','none'); axis(to,'square');
end
