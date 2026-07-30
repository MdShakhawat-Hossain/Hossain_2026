function Plot_Events(whichCat, animalIDs, varargin)
% Plot_Events — plotting for stim|whisk|movement|opto|optopupil
%
% - Accepts a cfg struct via varargin:
%       cfg.labels.data.(CBVLH,CBVRH,NE,ACh,Pupil)
%       cfg.ylims.(stim,whisk,movement) = [ymin ymax]         (single-axis)
%       cfg.ylims.(opto,optopupil).left/right = [ymin ymax]    (yyaxis)
% - If cfg fields are missing, falls back to existing defaults.
% - Median filters for plotting are controlled by USER VARIABLES inside code.
% - NEW: plotOnlyCBV / plotOnlyGFP flags (if both false -> plot everything).

%% ===================== USER-DEFINED PLOT OPTIONS =====================
useMedianFilterCBV = true;    % <-- CBV median filter on/off
useMedianFilterGFP = true;   % <-- GFP (NE/ACh) median filter on/off
medFiltWin         = 15;      % <-- samples (odd)

% NEW: what to plot
plotOnlyCBV = false;          % <-- TRUE: plot CBV only (no GFP)
plotOnlyGFP = false;          % <-- TRUE: plot GFP only (no CBV)
% If BOTH are false -> plot everything (CBV + GFP).
% ======================================================================

% enforce odd window
medFiltWin = round(medFiltWin);
if mod(medFiltWin,2)==0
    medFiltWin = medFiltWin + 1;
end

% derive plot enables (do NOT change this logic)
plotCBV = true;
plotGFP = true;
if plotOnlyCBV || plotOnlyGFP
    plotCBV = plotOnlyCBV;
    plotGFP = plotOnlyGFP;
end

%% -------------------- args --------------------
if nargin < 2, error('Usage: Plot_Events(whichCat, animalIDsCell, ...)'); end

p = inputParser;
addParameter(p,'legendMode','NEACh',@(s)ischar(s)||isstring(s));
addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));

% existing label overrides (still supported, but cfg is preferred)
addParameter(p,'labelCBVLH','CBV LH',@(s)ischar(s)||isstring(s));
addParameter(p,'labelCBVRH','CBV RH',@(s)ischar(s)||isstring(s));
addParameter(p,'labelNE','NE',@(s)ischar(s)||isstring(s));
addParameter(p,'labelACh','ACh',@(s)ischar(s)||isstring(s));

addParameter(p,'labelStim','Stimulation',@(s)ischar(s)||isstring(s));
addParameter(p,'labelWhisk','Whisk',@(s)ischar(s)||isstring(s));
addParameter(p,'labelMovement','Movement',@(s)ischar(s)||isstring(s));
addParameter(p,'labelOptoStim','OptoStim',@(s)ischar(s)||isstring(s));

addParameter(p,'legendItemTokenSize',[10 10],@(x)isnumeric(x) && numel(x)==2);

% NEW: cfg struct
addParameter(p,'cfg',struct(),@(x)isstruct(x) || isempty(x));

parse(p,varargin{:});

legendMode = upper(string(p.Results.legendMode));
saveFigs   = char(p.Results.saveFigs);
cfg        = p.Results.cfg;
if isempty(cfg), cfg = struct(); end

whichCat  = lower(string(whichCat));
animalIDs = cellstr(string(animalIDs));
rootFolder = pwd;

%% -------------------- defaults --------------------
% defaults for labels
labCBVLH = char(p.Results.labelCBVLH);
labCBVRH = char(p.Results.labelCBVRH);

labNE_user  = string(p.Results.labelNE);
labACh_user = string(p.Results.labelACh);

switch legendMode
    case "CAMKIIA"
        labNE_default  = "CaMKIIa RH";
        labACh_default = "CaMKIIa LH";
    otherwise
        labNE_default  = "NE";
        labACh_default = "ACh";
end

if labNE_user == "NE" && legendMode=="CAMKIIA"
    labNE = char(labNE_default);
else
    labNE = char(labNE_user);
end
if labACh_user == "ACh" && legendMode=="CAMKIIA"
    labACh = char(labACh_default);
else
    labACh = char(labACh_user);
end

labPupil = 'Pupil (zD)';  % default if needed

% defaults for rectangles
labStimRect     = char(p.Results.labelStim);
labWhiskRect    = char(p.Results.labelWhisk);
labMoveRect     = char(p.Results.labelMovement);
labOptoStimRect = char(p.Results.labelOptoStim);

legendItemTokenSize = p.Results.legendItemTokenSize;

%% -------------------- apply cfg overrides (labels) --------------------
if isfield(cfg,'labels') && isfield(cfg.labels,'data')
    if isfield(cfg.labels.data,'CBVLH'), labCBVLH = char(cfg.labels.data.CBVLH); end
    if isfield(cfg.labels.data,'CBVRH'), labCBVRH = char(cfg.labels.data.CBVRH); end
    if isfield(cfg.labels.data,'NE'),    labNE    = char(cfg.labels.data.NE);    end
    if isfield(cfg.labels.data,'ACh'),   labACh   = char(cfg.labels.data.ACh);   end
    if isfield(cfg.labels.data,'Pupil'), labPupil = char(cfg.labels.data.Pupil); end
end

%% -------------------- colors --------------------
colCBV_RH = [0.85 0.10 0.10];
colCBV_LH = [1.00 0.40 0.40];
colNE     = [0.4660 0.6740 0.1880];
colACh    = [0 0.4470 0.7410];
colPupil  = [0 0 0];
colRect   = [0.35 0.35 0.35];
alphaRect = 0.28;

%% -------------------- dispatch --------------------
switch whichCat
    case "stim"
        [ok,R] = loadResults(fullfile(rootFolder,'Stim_results.mat'), 'Stim_results');
        if ~ok, return; end
        mice = intersect(animalIDs, fieldnames(R));
        if isempty(mice), warning('No requested animals found in Stim_results.'); return; end
        D = buildStim_IpsiContra_nested(R, mice);

        f = figure('Color','w','Position',[100 100 700 900]);
        tlo = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, 'Sensory stimulus evoked response.');

        yL = getYLimSingle(cfg,'stim',[-1.5 2]);

        ax1 = nexttile(tlo); hold(ax1,'on');
        h1 = plotPanelSingleAxis(ax1, D.Ipsi, colCBV_LH, colCBV_RH, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, plotCBV, plotGFP);
        title(ax1,'Ipsilateral Stimulation');
        xlim(ax1,[-5 15]); axis(ax1,'square');
        xlabel(ax1,'Time (s)'); ylabel(ax1,'\DeltaF/F (%)');
        if ~isempty(yL), ylim(ax1,yL); end
        hRect1 = addRect_singleAxis_freezeY(ax1, 0, 1, colRect, alphaRect, labStimRect);

        ax2 = nexttile(tlo); hold(ax2,'on');
        plotPanelSingleAxis(ax2, D.Contra, colCBV_LH, colCBV_RH, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, plotCBV, plotGFP);
        title(ax2,'Contralateral Stimulation');
        xlim(ax2,[-5 15]); axis(ax2,'square');
        xlabel(ax2,'Time (s)'); ylabel(ax2,'\DeltaF/F (%)');
        if ~isempty(yL), ylim(ax2,yL); end
        addRect_singleAxis_freezeY(ax2, 0, 1, colRect, alphaRect, labStimRect); %#ok<NASGU>

        ax3 = nexttile(tlo); hold(ax3,'on');
        h3 = plotPanelSingleAxis(ax3, D.Auditory, colCBV_LH, colCBV_RH, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, plotCBV, plotGFP);
        title(ax3,'Auditory Control Stimulation');
        xlim(ax3,[-5 15]); axis(ax3,'square');
        xlabel(ax3,'Time (s)'); ylabel(ax3,'\DeltaF/F (%)');
        if ~isempty(yL), ylim(ax3,yL); end
        hRect3 = addRect_singleAxis_freezeY(ax3, 0, 1, colRect, alphaRect, labStimRect);
        addLegendWithRect(ax3, h3, hRect3, labCBVLH, labCBVRH, labNE, labACh, labStimRect, legendItemTokenSize);

        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('Stim_3panel_%s', strjoin(mice,'_')));

    case "whisk"
        [ok,R] = loadResults(fullfile(rootFolder,'Whisk_results.mat'), 'Whisk_results');
        if ~ok, return; end
        mice = intersect(animalIDs, fieldnames(R));
        if isempty(mice), warning('No requested animals found in Whisk_results.'); return; end

        subgroups = listSubgroupsPresent(R, mice);
        if isempty(subgroups)
            warning('No subgroups found in Whisk_results for requested animals.');
            return
        end

        sg_0to2 = findBestSubgroup(subgroups, ["0-2","0to2","0_2","0 2","short","2s"], ["2-5","2to5","2_5","5-10","10","long","5s"]);
        sg_2to5 = findBestSubgroup(subgroups, ["2-5","2to5","2_5","2 5","mid","5s"],   ["0-2","0to2","0_2","10","long","5-10"]);
        sg_gt5  = findBestSubgroup(subgroups, ["5","5+","gt5","greater","long","over5","5s+"], ["0-2","2-5","0to2","2to5","2_5"]);

        f = figure('Color','w','Position',[100 100 700 900]);
        tlo = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, 'Volitional whisking evoked response.');

        yL = getYLimSingle(cfg,'whisk',[-1.5 2]);

        ax1 = nexttile(tlo); hold(ax1,'on');
        P1 = pullSubgroupToPanel(R, mice, sg_0to2);
        h1 = plotPanelSingleAxis(ax1, P1, colCBV_LH, colCBV_RH, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, plotCBV, plotGFP);
        title(ax1,'0 to 2s whisk');
        xlim(ax1,[-5 15]); axis(ax1,'square');
        xlabel(ax1,'Time (s)'); ylabel(ax1,'\DeltaF/F (%)');
        if ~isempty(yL), ylim(ax1,yL); end
        hRect1 = addRect_singleAxis_freezeY(ax1, 0, 2, colRect, alphaRect, labWhiskRect);
        addLegendWithRect(ax1, h1, hRect1, labCBVLH, labCBVRH, labNE, labACh, labWhiskRect, legendItemTokenSize);

        ax2 = nexttile(tlo); hold(ax2,'on');
        P2 = pullSubgroupToPanel(R, mice, sg_2to5);
        plotPanelSingleAxis(ax2, P2, colCBV_LH, colCBV_RH, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, plotCBV, plotGFP);
        title(ax2,'2 to 5s whisk');
        xlim(ax2,[-5 15]); axis(ax2,'square');
        xlabel(ax2,'Time (s)'); ylabel(ax2,'\DeltaF/F (%)');
        if ~isempty(yL), ylim(ax2,yL); end
        addRect_singleAxis_freezeY(ax2, 0, 5, colRect, alphaRect, labWhiskRect);

        ax3 = nexttile(tlo); hold(ax3,'on');
        P3 = pullSubgroupToPanel(R, mice, sg_gt5);
        plotPanelSingleAxis(ax3, P3, colCBV_LH, colCBV_RH, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, plotCBV, plotGFP);
        title(ax3,'Whisking longer than 5s');
        xlim(ax3,[-5 15]); axis(ax3,'square');
        xlabel(ax3,'Time (s)'); ylabel(ax3,'\DeltaF/F (%)');
        if ~isempty(yL), ylim(ax3,yL); end

        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('Whisk_3bins_%s', strjoin(mice,'_')));

    case "movement"
        [ok,R] = loadResults(fullfile(rootFolder,'Movement_results.mat'), 'Movement_results');
        if ~ok, return; end
        mice = intersect(animalIDs, fieldnames(R));
        if isempty(mice), warning('No requested animals found in Movement_results.'); return; end

        subgroups = listSubgroupsPresent(R, mice);
        if isempty(subgroups)
            warning('No subgroups found in Movement_results for requested animals.');
            return
        end

        sg_gt10  = findBestSubgroup(subgroups, ["10","gt10","over10","long","longer","10s","10+"], ["2-5","2to5","5-10","5to10"]);
        sg_2to5  = findBestSubgroup(subgroups, ["2-5","2to5","2_5","2 5","short","5s"],          ["10","gt10","5-10","5to10"]);
        sg_5to10 = findBestSubgroup(subgroups, ["5-10","5to10","5_10","5 10","mid","10s"],       ["2-5","2to5","10","gt10"]);

        f = figure('Color','w','Position',[100 100 700 900]);
        tlo = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, 'Volitional movement evoked response.');

        yL = getYLimSingle(cfg,'movement',[-1.5 2]);

        ax1 = nexttile(tlo); hold(ax1,'on');
        P1 = pullSubgroupToPanel(R, mice, sg_gt10);
        plotPanelSingleAxis(ax1, P1, colCBV_LH, colCBV_RH, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, plotCBV, plotGFP);
        title(ax1,'Movement longer than 10s');
        xlim(ax1,[-5 15]); axis(ax1,'square');
        xlabel(ax1,'Time (s)'); ylabel(ax1,'\DeltaF/F (%)');
        if ~isempty(yL), ylim(ax1,yL); end

        ax2 = nexttile(tlo); hold(ax2,'on');
        P2 = pullSubgroupToPanel(R, mice, sg_2to5);
        h2 = plotPanelSingleAxis(ax2, P2, colCBV_LH, colCBV_RH, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, plotCBV, plotGFP);
        title(ax2,'Movement between 2 to 5s');
        xlim(ax2,[-5 15]); axis(ax2,'square');
        xlabel(ax2,'Time (s)'); ylabel(ax2,'\DeltaF/F (%)');
        if ~isempty(yL), ylim(ax2,yL); end
        hRect2 = addRect_singleAxis_freezeY(ax2, 0, 5, colRect, alphaRect, labMoveRect);
        addLegendWithRect(ax2, h2, hRect2, labCBVLH, labCBVRH, labNE, labACh, labMoveRect, legendItemTokenSize);

        ax3 = nexttile(tlo); hold(ax3,'on');
        P3 = pullSubgroupToPanel(R, mice, sg_5to10);
        plotPanelSingleAxis(ax3, P3, colCBV_LH, colCBV_RH, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, plotCBV, plotGFP);
        title(ax3,'Movement 5 to 10s');
        xlim(ax3,[-5 15]); axis(ax3,'square');
        xlabel(ax3,'Time (s)'); ylabel(ax3,'\DeltaF/F (%)');
        if ~isempty(yL), ylim(ax3,yL); end
        addRect_singleAxis_freezeY(ax3, 0, 10, colRect, alphaRect, labMoveRect);

        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('Movement_3bins_%s', strjoin(mice,'_')));

    case "opto"
        resFile='OptoStim_results.mat'; resVar='OptoStim_results'; ttl='OptoStim';
        [ok,R] = loadResults(fullfile(rootFolder,resFile), resVar);
        if ~ok, return; end

        mice = intersect(animalIDs, fieldnames(R));
        if isempty(mice), warning('No requested animals found in %s.', resVar); return; end

        subgroups = listSubgroupsPresent(R, mice);
        if isempty(subgroups)
            warning('No subgroups with CBV/GFP data were found for the requested animals in %s.', resVar);
            return
        end

        yL = getYLimYY(cfg,'opto',[-1 0.5],[-1.5 1]); % left,right defaults

        nSG = numel(subgroups);
        nCols = ceil(sqrt(nSG)); nRows = ceil(nSG/nCols);
        f = figure('Color','w','Position',[100 100 1300 900]);
        tlo = tiledlayout(f, nRows, nCols, 'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, sprintf('%s — %s', ttl, strjoin(mice,', ')));

        putLegend = true;
        for i = 1:nSG
            sg = subgroups{i};
            [CBV_NEraw, ~, NEraw, ~, ~] = collectGenericNested(R, mice, sg);

            % apply plot selection: drop data you don't want
            if ~plotCBV, CBV_NEraw = []; end
            if ~plotGFP, NEraw = []; end

            % median filters (only apply to the streams that remain)
            CBV_NEraw = maybeMedFilt_eventsBySamples(CBV_NEraw, useMedianFilterCBV && plotCBV, medFiltWin);
            NEraw     = maybeMedFilt_eventsBySamples(NEraw,     useMedianFilterGFP && plotGFP, medFiltWin);

            ax = nexttile(tlo); hold(ax,'on');
            if isempty(CBV_NEraw) && isempty(NEraw)
                axis(ax,'off'); title(ax,[sg ' (no data)'],'Interpreter','none'); continue
            end

            t = buildTimeVec30(CBV_NEraw, NEraw);
            [mCBV_NE, cCBV_NE] = meanCI(CBV_NEraw);
            [mNE,     cNE    ] = meanCI(NEraw);

            yyaxis(ax,'left');
            hCBV = [];
            if plotCBV
                if ~isempty(mCBV_NE)
                    ciPatch(ax, t, cCBV_NE, colCBV_RH, 0.20);
                    hCBV = plot(ax, t, mCBV_NE, '-', 'LineWidth',2, 'Color', colCBV_RH, 'Clipping','on');
                end
                ylabel(ax,'\DeltaF/F (%) CBV');
                if ~isempty(yL.left), ylim(ax,yL.left); end
                ax.YAxis(1).Color = colCBV_RH;
            else
                ylabel(ax,''); ax.YAxis(1).Color = [0 0 0];
            end

            yyaxis(ax,'right');
            hNEh = [];
            if plotGFP
                if ~isempty(mNE)
                    ciPatch(ax, t, cNE, colNE, 0.15);
                    hNEh = plot(ax, t, mNE, '-', 'LineWidth',2, 'Color', colNE, 'Clipping','on');
                end
                ylabel(ax,'\DeltaF/F (%) GFP');
                if ~isempty(yL.right), ylim(ax,yL.right); end
                ax.YAxis(2).Color = colNE;
            else
                ylabel(ax,''); ax.YAxis(2).Color = [0 0 0];
            end

            title(ax, sg, 'Interpreter','none');
            box(ax,'off');
            xlim(ax,[-5 15]);
            axis(ax,'square');
            xlabel(ax,'Time (s)');

            hRect = addRect_yyaxisCombined_freezeY(ax, 0, 5, colRect, alphaRect, labOptoStimRect);

            if putLegend
                hs = [];
                labs = {};
                if plotCBV && ~isempty(hCBV) && isgraphics(hCBV), hs(end+1)=hCBV; labs{end+1}=labCBVRH; end %#ok<AGROW>
                if plotGFP && ~isempty(hNEh) && isgraphics(hNEh), hs(end+1)=hNEh; labs{end+1}=labNE; end %#ok<AGROW>
                if ~isempty(hRect) && isgraphics(hRect), hs(end+1)=hRect; labs{end+1}=labOptoStimRect; end %#ok<AGROW>

                if ~isempty(hs)
                    L = legend(ax, hs, labs, 'Location','northeast');
                    set(L,'Box','off');
                    setLegendTokenSize(L, legendItemTokenSize);
                    putLegend = false;
                end
            end
        end

        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('%s_AllSubgroups_%s', ttl, strjoin(mice,'_')));

        case "optopupil"
        resFile = 'OptoStim_results.mat';
        resVar  = 'OptoStim_results';
        ttl     = 'OptoPupil';

        [ok,R] = loadResults(fullfile(rootFolder,resFile), resVar);
        if ~ok, return; end

        mice = intersect(animalIDs, fieldnames(R));
        if isempty(mice)
            warning('No requested animals found in %s.', resVar);
            return
        end

        subgroups = listSubgroupsPresent(R, mice);
        if isempty(subgroups)
            warning('No subgroups with CBV/Pupil data were found for the requested animals in %s.', resVar);
            return
        end

        % SINGLE-AXIS y-lims for optopupil (one axis only)
        % If you want cfg support: cfg.ylims.optopupil = [ymin ymax]
        yL = getYLimSingle(cfg,'optopupil',[-2.5 2]);  % default can be whatever you prefer

        nSG   = numel(subgroups);
        nCols = ceil(sqrt(nSG));
        nRows = ceil(nSG/nCols);
        f = figure('Color','w','Position',[100 100 1300 900]);
        tlo = tiledlayout(f, nRows, nCols, 'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, sprintf('%s — %s', ttl, strjoin(mice,', ')));

        putLegend = true;
        for i = 1:nSG
            sg = subgroups{i};
            [CBV_NEraw, CBV_AChraw, ~, ~, Pupilraw] = collectGenericNested(R, mice, sg);

            % apply plot selection for CBV
            if ~plotCBV
                CBV_NEraw  = [];
                CBV_AChraw = [];
            end

            % FILTER CBV ONLY (and only if CBV is being plotted)
            CBV_NEraw  = maybeMedFilt_eventsBySamples(CBV_NEraw,  useMedianFilterCBV && plotCBV, medFiltWin);
            CBV_AChraw = maybeMedFilt_eventsBySamples(CBV_AChraw, useMedianFilterCBV && plotCBV, medFiltWin);
            % Pupil left unfiltered

            ax = nexttile(tlo); hold(ax,'on');
            if isempty(CBV_NEraw) && isempty(CBV_AChraw) && isempty(Pupilraw)
                axis(ax,'off'); title(ax,[sg ' (no data)'],'Interpreter','none'); continue
            end

            t = buildTimeVec30(CBV_NEraw, CBV_AChraw, Pupilraw);
            [mCBV_NE,   cCBV_NE ] = meanCI(CBV_NEraw);
            [mCBV_ACh,  cCBV_ACh] = meanCI(CBV_AChraw);
            [mPupil,    cPupil  ] = meanCI(Pupilraw);

            % ---- single axis: plot everything on same axis ----
            hCBV_LH = [];
            hCBV_RH = [];
            hPupil  = [];

            if plotCBV
                if ~isempty(mCBV_NE)
                    ciPatch(ax, t, cCBV_NE,  colCBV_RH, 0.20);
                    hCBV_RH = plot(ax, t, mCBV_NE, '-', 'LineWidth',2, 'Color', colCBV_RH, 'Clipping','on');
                end
                if ~isempty(mCBV_ACh)
                    ciPatch(ax, t, cCBV_ACh, colCBV_LH, 0.20);
                    hCBV_LH = plot(ax, t, mCBV_ACh,'-', 'LineWidth',2, 'Color', colCBV_LH, 'Clipping','on');
                end
            end

            if ~isempty(mPupil)
                ciPatch(ax, t, cPupil, colPupil, 0.12);
                hPupil = plot(ax, t, mPupil, '-', 'LineWidth',2, 'Color', colPupil, 'Clipping','on');
            end

            % labels/limits
            ylabel(ax,'\DeltaZ Diameter');   % single-axis label (change if you want)
            if ~isempty(yL), ylim(ax,yL); end

            title(ax, sg, 'Interpreter','none');
            box(ax,'off');
            xlim(ax,[-5 15]);
            axis(ax,'square');
            xlabel(ax,'Time (s)');

            % rectangle (single-axis version)
            hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, labOptoStimRect);

            if putLegend
                hs = [];
                labs = {};
                if plotCBV && ~isempty(hCBV_LH) && isgraphics(hCBV_LH), hs(end+1)=hCBV_LH; labs{end+1}=labCBVLH; end %#ok<AGROW>
                if plotCBV && ~isempty(hCBV_RH) && isgraphics(hCBV_RH), hs(end+1)=hCBV_RH; labs{end+1}=labCBVRH; end %#ok<AGROW>
                if ~isempty(hPupil) && isgraphics(hPupil),             hs(end+1)=hPupil;   labs{end+1}=labPupil;  end %#ok<AGROW>
                if ~isempty(hRect)  && isgraphics(hRect),              hs(end+1)=hRect;    labs{end+1}=labOptoStimRect; end %#ok<AGROW>

                if ~isempty(hs)
                    L = legend(ax, hs, labs, 'Location','northeast');
                    set(L,'Box','off');
                    setLegendTokenSize(L, legendItemTokenSize);
                    putLegend = false;
                end
            end
        end

        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('%s_CBV_Pupil_%s', ttl, strjoin(mice,'_')));

    otherwise
        error('whichCat must be: stim | whisk | movement | opto | optopupil');
end
end

%% =====================================================================
%                         CFG Y-LIM HELPERS
% =====================================================================
function yL = getYLimSingle(cfg, catName, defaultYLim)
yL = defaultYLim;
if isfield(cfg,'ylims') && isfield(cfg.ylims,catName)
    v = cfg.ylims.(catName);
    if isnumeric(v) && numel(v)==2 && all(isfinite(v))
        yL = v(:).';
    end
end
end

function y = getYLimYY(cfg, catName, defaultLeft, defaultRight)
y = struct('left',defaultLeft,'right',defaultRight);
if isfield(cfg,'ylims') && isfield(cfg.ylims,catName) && isstruct(cfg.ylims.(catName))
    s = cfg.ylims.(catName);
    if isfield(s,'left')  && isnumeric(s.left)  && numel(s.left)==2  && all(isfinite(s.left)),  y.left  = s.left(:).';  end
    if isfield(s,'right') && isnumeric(s.right) && numel(s.right)==2 && all(isfinite(s.right)), y.right = s.right(:).'; end
end
end

%% =====================================================================
%                         LEGEND + RECT HELPERS
% =====================================================================
function addLegendWithRect(ax, hStruct, hRect, labCBVLH, labCBVRH, labNE, labACh, labRect, tokenSize)
hs = [];
labs = {};

if ~isempty(hStruct.CBV_LH) && isgraphics(hStruct.CBV_LH), hs(end+1)=hStruct.CBV_LH; labs{end+1}=labCBVLH; end %#ok<AGROW>
if ~isempty(hStruct.CBV_RH) && isgraphics(hStruct.CBV_RH), hs(end+1)=hStruct.CBV_RH; labs{end+1}=labCBVRH; end %#ok<AGROW>
if ~isempty(hStruct.NE)     && isgraphics(hStruct.NE),     hs(end+1)=hStruct.NE;     labs{end+1}=labNE;     end %#ok<AGROW>
if ~isempty(hStruct.ACh)    && isgraphics(hStruct.ACh),    hs(end+1)=hStruct.ACh;    labs{end+1}=labACh;    end %#ok<AGROW>
if ~isempty(hRect)          && isgraphics(hRect),          hs(end+1)=hRect;          labs{end+1}=labRect;   end %#ok<AGROW>

if ~isempty(hs)
    L = legend(ax, hs, labs, 'Location','northeast');
    set(L,'Box','off');
    setLegendTokenSize(L, tokenSize);
end
end

function setLegendTokenSize(L, tokenSize)
try
    L.ItemTokenSize = tokenSize;
catch
end
end

function hRect = addRect_singleAxis_freezeY(ax, x0, x1, faceRGB, alphaVal, dispName)
drawnow;
yl = ylim(ax);

hRect = patch('Parent',ax, ...
    'XData',[x0 x1 x1 x0], 'YData',[yl(1) yl(1) yl(2) yl(2)], ...
    'FaceColor',faceRGB, 'FaceAlpha',alphaVal, 'EdgeColor','none', ...
    'HitTest','off','PickableParts','none', 'Clipping','on', ...
    'DisplayName',dispName);

uistack(hRect,'bottom');
ylim(ax, yl);
ax.YLimMode = 'manual';
end

function hRect = addRect_yyaxisCombined_freezeY(ax, x0, x1, faceRGB, alphaVal, dispName)
% Robust shaded-rect for yyaxis plots (no uistack; safe Children re-order)

% grab both y-lims BEFORE adding anything
yyaxis(ax,'left');  ylL = ylim(ax);
yyaxis(ax,'right'); ylR = ylim(ax);

ymin = min(ylL(1), ylR(1));
ymax = max(ylL(2), ylR(2));

% draw patch on LEFT side so it exists once, behind everything
yyaxis(ax,'left');
hRect = patch('Parent',ax, ...
    'XData',[x0 x1 x1 x0], ...
    'YData',[ymin ymin ymax ymax], ...
    'FaceColor',faceRGB, ...
    'FaceAlpha',alphaVal, ...
    'EdgeColor','none', ...
    'HitTest','off', ...
    'PickableParts','none', ...
    'Clipping','on', ...
    'DisplayName',dispName);

% ---- SAFE "send to bottom" WITHOUT uistack ----
% In many yyaxis cases, uistack fails because it internally tries to set
% Children in a way MATLAB rejects. We do a clean permutation ourselves.
try
    ch = ax.Children;

    % keep only valid graphics handles
    ch = ch(isgraphics(ch));

    % remove duplicates (can happen transiently)
    % (stable unique by handle)
    [~, ia] = unique(double(ch), 'stable');
    ch = ch(sort(ia));

    % if hRect is among children, move it to the *front* (bottom)
    isR = (ch == hRect);
    if any(isR)
        ch = [hRect; ch(~isR)];
        ax.Children = ch;   % this is a valid permutation of itself
    end
catch
    % If MATLAB still refuses in a weird edge case, just proceed without stacking.
end

% restore BOTH axis limits exactly
ax.YAxis(1).Limits = ylL;
ax.YAxis(2).Limits = ylR;
end


%% =====================================================================
%                         PANEL PLOTTING (SINGLE AXIS)
% =====================================================================
function h = plotPanelSingleAxis(ax, P, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, ...
    useMedianFilterCBV, useMedianFilterGFP, medFiltWin, labCBVLH, labCBVRH, plotCBV, plotGFP)

h = struct('CBV_LH',[],'CBV_RH',[],'NE',[],'ACh',[]);
if isempty(P) || (~isfield(P,'CBV_ACh') && ~isfield(P,'CBV_NE') && ~isfield(P,'NE') && ~isfield(P,'ACh'))
    axis(ax,'off');
    return
end
if ~isfield(P,'CBV_ACh'), P.CBV_ACh=[]; end
if ~isfield(P,'CBV_NE'),  P.CBV_NE=[];  end
if ~isfield(P,'NE'),      P.NE=[];      end
if ~isfield(P,'ACh'),     P.ACh=[];     end

% Apply plot selection (drop what we won't plot)
if ~plotCBV
    P.CBV_NE  = [];
    P.CBV_ACh = [];
end
if ~plotGFP
    P.NE  = [];
    P.ACh = [];
end

% FILTERS (apply only to streams that remain)
CBV_NE  = maybeMedFilt_eventsBySamples(P.CBV_NE,  useMedianFilterCBV && plotCBV, medFiltWin);
CBV_ACh = maybeMedFilt_eventsBySamples(P.CBV_ACh, useMedianFilterCBV && plotCBV, medFiltWin);

NEraw   = maybeMedFilt_eventsBySamples(P.NE,  useMedianFilterGFP && plotGFP, medFiltWin);
AChraw  = maybeMedFilt_eventsBySamples(P.ACh, useMedianFilterGFP && plotGFP, medFiltWin);

t = buildTimeVec30(CBV_NE, CBV_ACh, NEraw, AChraw);

[mCBV_ACh, cCBV_ACh] = meanCI(CBV_ACh);
[mCBV_NE,  cCBV_NE ] = meanCI(CBV_NE);
[mNE,      cNE     ] = meanCI(NEraw);
[mACh,     cACh    ] = meanCI(AChraw);

% Patches
if plotCBV && ~isempty(mCBV_ACh), ciPatch(ax,t,cCBV_ACh,colCBV_LH,0.20); end
if plotCBV && ~isempty(mCBV_NE),  ciPatch(ax,t,cCBV_NE, colCBV_RH,0.20); end
if plotGFP && ~isempty(mNE),      ciPatch(ax,t,cNE,     colNE,     0.15); end
if plotGFP && ~isempty(mACh),     ciPatch(ax,t,cACh,    colACh,    0.15); end

% Lines
if plotCBV && ~isempty(mCBV_ACh), h.CBV_LH = plot(ax,t,mCBV_ACh,'-','LineWidth',2,'Color',colCBV_LH,'Clipping','on','DisplayName',labCBVLH); end
if plotCBV && ~isempty(mCBV_NE),  h.CBV_RH = plot(ax,t,mCBV_NE, '-','LineWidth',2,'Color',colCBV_RH,'Clipping','on','DisplayName',labCBVRH); end
if plotGFP && ~isempty(mNE),      h.NE     = plot(ax,t,mNE,     '-','LineWidth',2,'Color',colNE,    'Clipping','on','DisplayName',labNE);      end
if plotGFP && ~isempty(mACh),     h.ACh    = plot(ax,t,mACh,    '-','LineWidth',2,'Color',colACh,   'Clipping','on','DisplayName',labACh);     end
end

%% =====================================================================
%                         STIM HELPERS
% =====================================================================
function D = buildStim_IpsiContra_nested(R, mice)
D.Ipsi     = struct('CBV_ACh',[],'CBV_NE',[],'NE',[],'ACh',[]);
D.Contra   = D.Ipsi;
D.Auditory = D.Ipsi;
for i = 1:numel(mice)
    id = mice{i};
    [CBV_ACh_i, CBV_NE_i, NE_i, ACh_i] = collectStimOneSide(R, id, 'LPadSol','RPadSol');
    D.Ipsi.CBV_ACh = [D.Ipsi.CBV_ACh; CBV_ACh_i];
    D.Ipsi.CBV_NE  = [D.Ipsi.CBV_NE;  CBV_NE_i ];
    D.Ipsi.NE      = [D.Ipsi.NE;      NE_i      ];
    D.Ipsi.ACh     = [D.Ipsi.ACh;     ACh_i     ];

    [CBV_ACh_c, CBV_NE_c, NE_c, ACh_c] = collectStimOneSide(R, id, 'RPadSol','LPadSol');
    D.Contra.CBV_ACh = [D.Contra.CBV_ACh; CBV_ACh_c];
    D.Contra.CBV_NE  = [D.Contra.CBV_NE;  CBV_NE_c ];
    D.Contra.NE      = [D.Contra.NE;      NE_c      ];
    D.Contra.ACh     = [D.Contra.ACh;     ACh_c     ];

    if isfield(R,id) && isfield(R.(id),'AudSol')
        [CBV_ACh_a, CBV_NE_a, NE_a, ACh_a] = pullAllNested(R.(id).AudSol);
        D.Auditory.CBV_ACh = [D.Auditory.CBV_ACh; CBV_ACh_a];
        D.Auditory.CBV_NE  = [D.Auditory.CBV_NE;  CBV_NE_a ];
        D.Auditory.NE      = [D.Auditory.NE;      NE_a      ];
        D.Auditory.ACh     = [D.Auditory.ACh;     ACh_a     ];
    end
end
end

function [CBV_ACh, CBV_NE, NEraw, AChraw] = collectStimOneSide(R, id, solACh, solNE)
CBV_ACh=[]; CBV_NE=[]; NEraw=[]; AChraw=[];
if ~isfield(R,id), return; end
if isfield(R.(id), solACh)
    [CBV_ACh_side, ~, ~, ACh_side] = pullAllNested(R.(id).(solACh));
    CBV_ACh = [CBV_ACh; CBV_ACh_side];
    AChraw  = [AChraw;  ACh_side   ];
end
if isfield(R.(id), solNE)
    [~, CBV_NE_side, NE_side, ~] = pullAllNested(R.(id).(solNE));
    CBV_NE = [CBV_NE; CBV_NE_side];
    NEraw  = [NEraw;  NE_side    ];
end
end

function [CBV_ACh, CBV_NE, NEraw, AChraw] = pullAllNested(Ssol)
sg = chooseSubgroup(Ssol);
CBV_ACh=[]; CBV_NE=[]; NEraw=[]; AChraw=[];
if sg == "", return; end
SS = Ssol.(sg);
CBV_ACh = getMatrixAnyCBV(SS,'P_ACh');
CBV_NE  = getMatrixAnyCBV(SS,'P_NE');
NEraw   = getMatrixAnyGFP(SS,'P_NE');
AChraw  = getMatrixAnyGFP(SS,'P_ACh');
end

function sg = chooseSubgroup(Ssol)
fns = string(fieldnames(Ssol));
idx = find(strcmpi(fns,'All'),1,'first');
if ~isempty(idx), sg = fns(idx); return; end
for k = 1:numel(fns)
    name = fns{k};
    if hasAnyLeafDeep(Ssol.(name)), sg = name; return; end
end
sg = "";
end

%% =====================================================================
%                         SUBGROUP DISCOVERY + COLLECTORS
% =====================================================================
function subgroups = listSubgroupsPresent(R, mice)
keep = string([]);
for i = 1:numel(mice)
    id = mice{i}; if ~isfield(R,id), continue; end
    fns = fieldnames(R.(id));
    for k = 1:numel(fns)
        fn = string(fns{k});
        val = R.(id).(fns{k});
        if isstruct(val) && hasAnyLeafDeep(val)
            keep(end+1) = fn; %#ok<AGROW>
        end
    end
end
bad = lower(string({'timevector','tvec','fs','params','meta','notes','info'}));
subgroups = unique(cellstr(keep(~ismember(lower(keep), bad))));
end

function tf = hasAnyLeafDeep(S)
tf = false;
if ~isstruct(S), return; end
try
    tf = ~isempty(getMatrixAnyCBV(S,'P_NE'))  || ...
         ~isempty(getMatrixAnyCBV(S,'P_ACh')) || ...
         ~isempty(getMatrixAnyGFP(S,'P_NE'))  || ...
         ~isempty(getMatrixAnyGFP(S,'P_ACh')) || ...
         ~isempty(getMatrixAnyPupil(S));
catch
    tf = false;
end
end

function [CBV_NEraw, CBV_AChraw, NEraw, AChraw, Pupilraw] = collectGenericNested(R, mice, subgroup)
CBV_NEraw=[]; CBV_AChraw=[]; NEraw=[]; AChraw=[]; Pupilraw=[];
for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    SS = R.(id).(subgroup);
    CBV_NEraw  = stackIfAny(CBV_NEraw,  getMatrixAnyCBV(SS,'P_NE'));
    CBV_AChraw = stackIfAny(CBV_AChraw, getMatrixAnyCBV(SS,'P_ACh'));
    NEraw      = stackIfAny(NEraw,      getMatrixAnyGFP(SS,'P_NE'));
    AChraw     = stackIfAny(AChraw,     getMatrixAnyGFP(SS,'P_ACh'));
    Pupilraw   = stackIfAny(Pupilraw,   getMatrixAnyPupil(SS));
end
end

function P = pullSubgroupToPanel(R, mice, subgroupName)
P = struct('CBV_ACh',[],'CBV_NE',[],'NE',[],'ACh',[]);
if subgroupName == "", return; end
[CBV_NEraw, CBV_AChraw, NEraw, AChraw, ~] = collectGenericNested(R, mice, char(subgroupName));
P.CBV_ACh = CBV_AChraw;
P.CBV_NE  = CBV_NEraw;
P.NE      = NEraw;
P.ACh     = AChraw;
end

function sg = findBestSubgroup(subgroups, includeHints, excludeHints)
sg = "";
if isempty(subgroups), return; end
names = lower(string(subgroups));
score = zeros(size(names));
for i = 1:numel(names)
    nm = names(i);
    for h = includeHints
        if contains(nm, lower(h)), score(i) = score(i) + 2; end
    end
    for h = excludeHints
        if contains(nm, lower(h)), score(i) = score(i) - 2; end
    end
end
[best, idx] = max(score);
if best <= 0
    sg = string(subgroups{1});
else
    sg = string(subgroups{idx});
end
end

%% =====================================================================
%                         ROBUST LEAF GETTERS
% =====================================================================
function M = getMatrixAnyCBV(S, hemiTag)
M = [];
M = tryLeaves( getfield_safe(S, {'CBV', hemiTag}) ); if ~isempty(M), return; end
flatName = ['CBV_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName)); if ~isempty(M), return; end
end
fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'CBV', hemiTag})); if ~isempty(M), return; end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName)); if ~isempty(M), return; end
        end
    end
end
end

function M = getMatrixAnyGFP(S, hemiTag)
M = [];
M = tryLeaves( getfield_safe(S, {'GFP', hemiTag}) ); if ~isempty(M), return; end
flatName = ['GFP_' hemiTag];
if isfield(S, flatName)
    M = tryLeaves(S.(flatName)); if ~isempty(M), return; end
end
fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if isstruct(val)
        M = tryLeaves(getfield_safe(val, {'GFP', hemiTag})); if ~isempty(M), return; end
        if isfield(val, flatName)
            M = tryLeaves(val.(flatName)); if ~isempty(M), return; end
        end
    end
end
end

function M = getMatrixAnyPupil(S)
M = [];
if ~isstruct(S), return; end
M = tryLeaves(getfield_safe(S, {'Pupil','zDiameter'})); if ~isempty(M), return; end
M = tryLeaves(getfield_safe(S, {'Pupil','Diameter'}));  if ~isempty(M), return; end
if isfield(S, 'Pupil_zDiameter'), M = tryLeaves(S.Pupil_zDiameter); if ~isempty(M), return; end, end
if isfield(S, 'Pupil_Diameter'),  M = tryLeaves(S.Pupil_Diameter);  if ~isempty(M), return; end, end
fns = fieldnames(S);
for i = 1:numel(fns)
    val = S.(fns{i});
    if ~isstruct(val), continue; end
    M = tryLeaves(getfield_safe(val, {'Pupil','zDiameter'})); if ~isempty(M), return; end
    M = tryLeaves(getfield_safe(val, {'Pupil','Diameter'}));  if ~isempty(M), return; end
    if isfield(val, 'Pupil_zDiameter'), M = tryLeaves(val.Pupil_zDiameter); if ~isempty(M), return; end, end
    if isfield(val, 'Pupil_Diameter'),  M = tryLeaves(val.Pupil_Diameter);  if ~isempty(M), return; end, end
end
end

function M = tryLeaves(node)
M = [];
if isempty(node) || ~isstruct(node), return; end
order = {'Zeroed','Raw','Mean','Std','StD','NormData','data','normData','raw'};
for k = 1:numel(order)
    fn = order{k};
    if isfield(node, fn) && ~isempty(node.(fn))
        X = node.(fn);
        if isvector(X)
            M = X(:).';
        else
            M = orientEventsBySamples(X);
        end
        return
    end
end
end

function Xev = orientEventsBySamples(X)
[s1,s2] = size(X);
isSample1 = abs(s1 - 900) <= 3 || abs(s1 - 901) <= 3 || abs(s1 - 899) <= 3;
isSample2 = abs(s2 - 900) <= 3 || abs(s2 - 901) <= 3 || abs(s2 - 899) <= 3;
if isSample1 && ~isSample2
    Xev = X.';
elseif ~isSample1 && isSample2
    Xev = X;
else
    if s1 > s2, Xev = X.'; else, Xev = X; end
end
end

function node = getfield_safe(S, path)
node = [];
if ~isstruct(S), return; end
node = S;
for i = 1:numel(path)
    p = path{i};
    if ~isfield(node, p), node = []; return; end
    node = node.(p);
end
end

%% =====================================================================
%                         UTILS + IO
% =====================================================================
function out = stackIfAny(out, M)
if isempty(M), return; end
if isvector(M), out = [out; M(:).']; else, out = [out; M]; end %#ok<AGROW>
end

function t = buildTimeVec30(varargin)
Fs = 30; N = 0;
for k = 1:numel(varargin)
    M = varargin{k};
    if ~isempty(M), N = size(M,2); break; end
end
if N==0, t = []; else, t = (0:(N-1))/Fs - 15; end
end

function [ok,R] = loadResults(path, varname)
ok = false; R = struct();
if ~exist(path,'file'), warning('Missing %s', path); return; end
S = load(path);
if isfield(S, varname)
    R = S.(varname); ok = true; return;
end
fns = fieldnames(S);
for i=1:numel(fns)
    v = S.(fns{i});
    if isstruct(v), R = v; ok = true; return; end
end
warning('No struct variable found in %s.', path);
end

function maybeSaveAndClose(f, saveFigs, rootFolder, baseName)
if strcmpi(saveFigs,'y')
    outDir = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
    if ~exist(outDir,'dir'), mkdir(outDir); end

    base = matlab.lang.makeValidName(baseName);

    savefig(f, fullfile(outDir, [base '.fig']));
    set(f,'Renderer','opengl');
    print(f, fullfile(outDir, [base '.png']), '-dpng','-r300');
    close(f);
end
end

%% =====================================================================
%                         STATS + PATCH
% =====================================================================
function [mu, yCI] = meanCI(X)
if isempty(X), mu=[]; yCI=[]; return; end
mu  = mean(X,1);
sem = std(X,0,1) / max(1,sqrt(size(X,1)));
ci  = tinv([0.025 0.975], max(1,size(X,1)-1));
yCI = [mu + ci(1)*sem; mu + ci(2)*sem];
end

function ciPatch(ax, t, yCI, colorRGB, alphaVal)
if isempty(yCI) || isempty(t), return; end
patch('Parent',ax, 'XData',[t fliplr(t)], 'YData',[yCI(1,:) fliplr(yCI(2,:))], ...
      'FaceColor',colorRGB, 'FaceAlpha',alphaVal, 'EdgeColor','none', ...
      'HitTest','off','PickableParts','none', 'Clipping','on');
end

%% =====================================================================
%                         MEDIAN FILTER HELPERS (EVENTS BY SAMPLES)
% =====================================================================
function Xf = maybeMedFilt_eventsBySamples(X, useMedFilt, winN)
if isempty(X) || ~useMedFilt
    Xf = X;
    return
end

X = double(X);
winN = max(1, round(winN));
if mod(winN,2)==0
    winN = winN + 1;
end

Xf = X;
for r = 1:size(X,1)
    xr = X(r,:);
    if any(isnan(xr))
        Xf(r,:) = medfiltFiniteSegments(xr, winN);
    else
        try
            Xf(r,:) = medfilt1(xr, winN, 'omitnan', 'truncate');
        catch
            Xf(r,:) = medfilt1(xr, winN);
        end
    end
end
end

function y = medfiltFiniteSegments(x, winN)
y = x;
good = isfinite(x);
if ~any(good), return; end

d = diff([false good false]);
starts = find(d==1);
ends   = find(d==-1)-1;

for k = 1:numel(starts)
    idx = starts(k):ends(k);
    if numel(idx) < winN
        continue
    end
    seg = x(idx);
    try
        y(idx) = medfilt1(seg, winN, 'omitnan', 'truncate');
    catch
        y(idx) = medfilt1(seg, winN);
    end
end
end
