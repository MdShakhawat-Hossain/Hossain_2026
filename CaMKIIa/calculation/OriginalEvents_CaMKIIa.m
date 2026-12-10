function OriginalEvents_CaMKIIa(inputRoot, outputRoot, whichCat, animalIDs, varargin)
% Plot_Events_Sleep_Categories — plotting for stim|whisk|movement|opto|optopupil
%
% NEW (sleep categories):
%   - Set 'useSleepCats',true to load *_results_sleep.mat and plot a chosen sleep category
%   - Choose category with 'sleepCat' (default 'All'):
%       All | Awake | NREM | REM | NREM_nW | REM_nW | NREM_W | REM_W
%
% NEW:
%   1) Separate animal groups per data type via cfg.groups:
%        cfg.groups.CBV_NE   = {'NEACh001','NEACh007',...}
%        cfg.groups.CBV_ACh  = {...}
%        cfg.groups.GFP_NE   = {...}
%        cfg.groups.GFP_ACh  = {...}
%        cfg.groups.Pupil    = {...}
%      If a field is missing/empty -> uses the input animalIDs.
%
%   2) Optional CBV combine (NOT default):
%        'combineCBV',true  -> plot a single CBV "combined" trace instead of LH/RH
%        'cbvCombineMode' = 'pool' (default) or 'meanOfMeans'
%          - pool: stack LH+RH events before mean/CI (robust, no pairing needed)
%          - meanOfMeans: mean trace = mean([mean(LH); mean(RH)]), CI from pooled events
%
%   3) GFP hemisphere selection:
%        'gfpHemi','both' (default) | 'ne' | 'ach'
%      - stim/whisk/movement: controls whether NE GFP, ACh GFP, or both are plotted
%      - opto: only NE GFP exists in current implementation, so:
%            'ne'   -> plot GFP
%            'both' -> plot GFP
%            'ach'  -> suppress GFP
%
%   4) Optional save of population mean + 95% CI only:
%        'savePopMeanCI',true  -> saves one .mat per event type
%
% IMPORTANT:
%   - Activity-dependent plots are removed/ignored here (no PreActive/PreInactive etc.)
%   - This function supports BOTH legacy result formats and new sleep result formats.

%% ===================== USER-DEFINED PLOT OPTIONS =====================
useMedianFilterCBV = false;   % median filtering disabled; plotting uses only 1 Hz low-pass
useMedianFilterGFP = false;   % median filtering disabled; plotting uses only 1 Hz low-pass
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

%% -------------------- args --------------------
if nargin < 4, error('Usage: Plot_Events_Sleep_Categories(whichCat, animalIDsCell, ...)'); end

p = inputParser;
addParameter(p,'legendMode','NEACh',@(s)ischar(s)||isstring(s));
addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));

% NEW: choose whether to plot sleep categories (loads *_sleep results)
addParameter(p,'useSleepCats',false,@islogical);
addParameter(p,'sleepCat','All',@(s)ischar(s)||isstring(s)); % All|Awake|NREM|REM|NREM_nW|REM_nW|NREM_W|REM_W

% NEW: GFP hemisphere selector
addParameter(p,'gfpHemi','both',@(s)ischar(s)||isstring(s)); % 'ne' | 'ach' | 'both'

% NEW: CBV combine option (NOT default)
addParameter(p,'combineCBV',false,@islogical);
addParameter(p,'cbvCombineMode','pool',@(s)ischar(s)||isstring(s)); % 'pool'|'meanOfMeans'
addParameter(p,'cbvCombineLabel','CBV Combined',@(s)ischar(s)||isstring(s));

% NEW: save population mean + 95% CI
addParameter(p,'savePopMeanCI',false,@islogical);
addParameter(p,'dataVersion','compact',@(s)ischar(s)||isstring(s));
addParameter(p,'makeFigures',true,@islogical);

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

% cfg struct
addParameter(p,'cfg',struct(),@(x)isstruct(x) || isempty(x));
parse(p,varargin{:});

legendMode    = upper(string(p.Results.legendMode));
saveFigs      = char(p.Results.saveFigs);
cfg           = p.Results.cfg; if isempty(cfg), cfg = struct(); end
savePopMeanCI = p.Results.savePopMeanCI;
dataVersion = lower(string(p.Results.dataVersion));

combineValidHemispheres = false;
hemisphereSelection = struct();
if isfield(cfg,'combineValidHemispheres')
    combineValidHemispheres = logical(cfg.combineValidHemispheres);
end
if isfield(cfg,'hemisphereSelection') && isstruct(cfg.hemisphereSelection)
    hemisphereSelection = cfg.hemisphereSelection;
end

useSleepCats = p.Results.useSleepCats;
sleepCat     = char(string(p.Results.sleepCat));  % category name

gfpHemi = lower(string(p.Results.gfpHemi));
if ~any(gfpHemi == ["ne","ach","both"])
    gfpHemi = "both";
end

combineCBV      = p.Results.combineCBV;          % <-- NEW
cbvCombineMode  = lower(string(p.Results.cbvCombineMode));
cbvCombineLabel = char(string(p.Results.cbvCombineLabel));

whichCat   = lower(string(whichCat));
animalIDs  = cellstr(string(animalIDs));
rootFolder = outputRoot;

%% -------------------- defaults --------------------
labCBVLH = char(p.Results.labelCBVLH);
labCBVRH = char(p.Results.labelCBVRH);

labNE_user  = string(p.Results.labelNE);
labACh_user = string(p.Results.labelACh);

switch legendMode
    case "CAMKIIA"
        labNE_default  = "CaMKIIa"; % RH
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

labPupil = 'Pupil (zD)';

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
colCBV_RH   = [0.85 0.10 0.10];
colCBV_LH   = [1.00 0.40 0.40];
colCBV_Comb = [0.85 0.10 0.10];
colNE       = [0.53 0.30 0.62];
colACh      = [0 0.4470 0.7410];
colPupil    = [0 0 0];
colRect     = [0.35 0.35 0.35];
alphaRect   = 0.28;

%% -------------------- derive plot enables --------------------
plotCBV = true;
plotGFP = true;
if plotOnlyCBV || plotOnlyGFP
    plotCBV = plotOnlyCBV;
    plotGFP = plotOnlyGFP;
end

% GFP hemisphere selection
plotGFP_NE  = plotGFP && (gfpHemi == "ne"  || gfpHemi == "both");
plotGFP_ACh = plotGFP && (gfpHemi == "ach" || gfpHemi == "both");

if combineValidHemispheres
    % In this mode each mouse contributes one animal-level trace:
    % Both = mean(LH,RH), LH = LH only, RH = RH only.
    % Store the combined CaMKIIa trace in the legacy NE slot and combined
    % CBV in the legacy CBV_NE slot so the original plotting layout remains.
    gfpHemi = "ne";
    plotGFP_NE = plotGFP;
    plotGFP_ACh = false;
    combineCBV = true;
    cbvCombineMode = "pool";
    cbvCombineLabel = 'CBV';
    labNE = 'CaMKIIa';
    labACh = '';
end

%% -------------------- dispatch --------------------
switch whichCat
    case "stim"
        % choose legacy vs sleep results file
        if useSleepCats
            resPath = pickEventCacheFile_CaMKIIa(inputRoot,'Stim_results_sleep_SingleBaseline',dataVersion);
            resVar  = 'Stim_results';
        else
            resPath = fullfile(rootFolder,'Stim_results.mat');
            resVar  = 'Stim_results';
            sleepCat = 'All'; % legacy: only "All" meaningful
        end

        [ok,R] = loadResults(resPath, resVar);
        if ~ok, return; end

        % ---------- separate mice per datatype ----------
        miceBase = intersect(cellstr(string(animalIDs)), fieldnames(R));
        if isempty(miceBase), warning('No requested animals found in Stim_results.'); return; end
        miceCBV_NE  = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'CBV_NE');
        miceCBV_ACh = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'CBV_ACh');
        miceGFP_NE  = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'GFP_NE');
        miceGFP_ACh = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'GFP_ACh');
        miceForTitle = unique([miceCBV_NE(:); miceCBV_ACh(:); miceGFP_NE(:); miceGFP_ACh(:)]);
        if isempty(miceForTitle), miceForTitle = miceBase; end

        if combineValidHemispheres
            D = buildStim_AnimalCombined(R, animalIDs, cfg, hemisphereSelection, sleepCat);
        else
            D = buildStim_IpsiContra_nested_separate(R, miceCBV_ACh, miceCBV_NE, miceGFP_NE, miceGFP_ACh, sleepCat);
        end

        if savePopMeanCI
            PopEventStats = struct();
            PopEventStats.eventType     = 'stim';
            PopEventStats.sleepCategory = sleepCat;
            PopEventStats.panels.Ipsi     = buildPopStatsStruct(D.Ipsi,     useMedianFilterCBV, useMedianFilterGFP, medFiltWin, combineCBV, cbvCombineMode);
            PopEventStats.panels.Contra   = buildPopStatsStruct(D.Contra,   useMedianFilterCBV, useMedianFilterGFP, medFiltWin, combineCBV, cbvCombineMode);
            PopEventStats.panels.Auditory = buildPopStatsStruct(D.Auditory, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, combineCBV, cbvCombineMode);

            tag = 'All';
            if useSleepCats, tag = sleepCat; end
            % Preserve physical-side matched model entries in combined display mode.
            if true
                PopEventStats=AddModelMeans_CaMKIIa(PopEventStats,R,animalIDs, ...
                    intersect(miceGFP_ACh,miceCBV_ACh),intersect(miceGFP_NE,miceCBV_NE), ...
                    'stim',sleepCat,[useMedianFilterGFP useMedianFilterCBV true],medFiltWin);
            end
            savePopEventStats(rootFolder, 'stim', tag, PopEventStats);
        end

        if ~p.Results.makeFigures, return; end
        f = figure('Color','w','Position',[100 100 700 900]);
        tlo = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
        if useSleepCats
            sgtitle(tlo, sprintf('Sensory stimulus evoked response (%s).', sleepCat));
        else
            sgtitle(tlo, 'Sensory stimulus evoked response.');
        end

        yL = getYLimYY(cfg,'stim',[-0.3 0.3],[-1.5 6]);

        ax1 = nexttile(tlo); hold(ax1,'on');
        h1 = plotPanelSingleAxis(ax1, D.Ipsi, colCBV_LH, colCBV_RH, colCBV_Comb, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, cbvCombineLabel, plotCBV, plotGFP_NE, plotGFP_ACh, combineCBV, cbvCombineMode);
        title(ax1,'Ipsilateral Stimulation');
        xlim(ax1,[-5 15]); axis(ax1,'square');
        xlabel(ax1,'Time (s)'); ylabel(ax1,'CBV \DeltaF/F (%)');
        yyaxis(ax1,'left');
        if ~isempty(yL.left), ylim(ax1,yL.left); end
        
        yyaxis(ax1,'right');
        if ~isempty(yL.right), ylim(ax1,yL.right); end
        
        yyaxis(ax1,'left');
        hRect1 = addRect_singleAxis_freezeY(ax1, 0, 1, colRect, alphaRect, labStimRect); %#ok<NASGU>
        if combineCBV
            addLegendWithRect(ax1, h1, hRect1, cbvCombineLabel, '', labNE, labACh, labStimRect, legendItemTokenSize);
        else
            addLegendWithRect(ax1, h1, hRect1, labCBVLH, labCBVRH, labNE, labACh, labStimRect, legendItemTokenSize);
        end

        ax2 = nexttile(tlo); hold(ax2,'on');
        h2 = plotPanelSingleAxis(ax2, D.Contra, colCBV_LH, colCBV_RH, colCBV_Comb, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, cbvCombineLabel, plotCBV, plotGFP_NE, plotGFP_ACh, combineCBV, cbvCombineMode);
        title(ax2,'Contralateral Stimulation');
        xlim(ax2,[-5 15]); axis(ax2,'square');
        xlabel(ax2,'Time (s)'); ylabel(ax2,'CBV \DeltaF/F (%)');
        
        yyaxis(ax2,'left');
        if ~isempty(yL.left), ylim(ax2,yL.left); end
        
        yyaxis(ax2,'right');
        if ~isempty(yL.right), ylim(ax2,yL.right); end
        
        yyaxis(ax2,'left');
        hRect2 = addRect_singleAxis_freezeY(ax2, 0, 1, colRect, alphaRect, labStimRect); %#ok<NASGU>
        if combineCBV
            addLegendWithRect(ax2, h2, hRect2, cbvCombineLabel, '', labNE, labACh, labStimRect, legendItemTokenSize);
        else
            addLegendWithRect(ax2, h2, hRect2, labCBVLH, labCBVRH, labNE, labACh, labStimRect, legendItemTokenSize);
        end

        ax3 = nexttile(tlo); hold(ax3,'on');
        h3 = plotPanelSingleAxis(ax3, D.Auditory, colCBV_LH, colCBV_RH, colCBV_Comb, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, cbvCombineLabel, plotCBV, plotGFP_NE, plotGFP_ACh, combineCBV, cbvCombineMode);
        title(ax3,'Auditory Control Stimulation');
        xlim(ax3,[-5 15]); axis(ax3,'square');
        xlabel(ax3,'Time (s)'); ylabel(ax3,'CBV \DeltaF/F (%)');

        yyaxis(ax3,'left');
        if ~isempty(yL.left), ylim(ax3,yL.left); end
        
        yyaxis(ax3,'right');
        if ~isempty(yL.right), ylim(ax3,yL.right); end
        
        yyaxis(ax3,'left');
        hRect3 = addRect_singleAxis_freezeY(ax3, 0, 1, colRect, alphaRect, labStimRect);
        if combineCBV
            addLegendWithRect(ax3, h3, hRect3, cbvCombineLabel, '', labNE, labACh, labStimRect, legendItemTokenSize);
        else
            addLegendWithRect(ax3, h3, hRect3, labCBVLH, labCBVRH, labNE, labACh, labStimRect, legendItemTokenSize);
        end

        tag = 'All';
        if useSleepCats, tag = sleepCat; end
        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('Stim_3panel_%s_%s_GFP%s', tag, strjoin(miceForTitle,'_'), upper(char(gfpHemi))));

    case "whisk"
        if useSleepCats
            resPath = pickEventCacheFile_CaMKIIa(inputRoot,'Whisk_results_sleep_SingleBaseline',dataVersion);
            resVar  = 'Whisk_results';
        else
            resPath = fullfile(rootFolder,'Whisk_results.mat');
            resVar  = 'Whisk_results';
            sleepCat = 'All';
        end

        [ok,R] = loadResults(resPath, resVar);
        if ~ok, return; end

        miceBase = intersect(cellstr(string(animalIDs)), fieldnames(R));
        if isempty(miceBase), warning('No requested animals found in Whisk_results.'); return; end

        % separate datatype groups
        miceCBV_NE  = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'CBV_NE');
        miceCBV_ACh = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'CBV_ACh');
        miceGFP_NE  = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'GFP_NE');
        miceGFP_ACh = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'GFP_ACh');
        miceForTitle = unique([miceCBV_NE(:); miceCBV_ACh(:); miceGFP_NE(:); miceGFP_ACh(:)]);
        if isempty(miceForTitle), miceForTitle = miceBase; end

        % bins are still top-level fields; inside each bin may be category struct (sleep) or direct result (legacy)
        subgroups = listSubgroupsPresent(R, miceBase);
        if isempty(subgroups), warning('No subgroups found in Whisk_results for requested animals.'); return; end

        sg_0to2 = findBestSubgroup(subgroups, ["0p5_to_2","0.5_to_2","0p5","0_5_to_2","0to2","0_2"], ["2_to_5","5_to_Inf"]);
        sg_2to5 = findBestSubgroup(subgroups, ["2_to_5","2to5","2_5"],                     ["0p5_to_2","5_to_Inf"]);
        sg_gt5  = findBestSubgroup(subgroups, ["5_to_Inf","gt5","over5","5_to_inf"],       ["0p5_to_2","2_to_5"]);

        if combineValidHemispheres
            P1 = pullSubgroupToPanel_AnimalCombined(R, animalIDs, cfg, hemisphereSelection, sg_0to2, sleepCat);
            P2 = pullSubgroupToPanel_AnimalCombined(R, animalIDs, cfg, hemisphereSelection, sg_2to5, sleepCat);
            P3 = pullSubgroupToPanel_AnimalCombined(R, animalIDs, cfg, hemisphereSelection, sg_gt5,  sleepCat);
        else
            P1 = pullSubgroupToPanel_separate(R, miceCBV_NE, miceCBV_ACh, miceGFP_NE, miceGFP_ACh, sg_0to2, sleepCat);
            P2 = pullSubgroupToPanel_separate(R, miceCBV_NE, miceCBV_ACh, miceGFP_NE, miceGFP_ACh, sg_2to5, sleepCat);
            P3 = pullSubgroupToPanel_separate(R, miceCBV_NE, miceCBV_ACh, miceGFP_NE, miceGFP_ACh, sg_gt5,  sleepCat);
        end

        if savePopMeanCI
            PopEventStats = struct();
            PopEventStats.eventType     = 'whisk';
            PopEventStats.sleepCategory = sleepCat;
            PopEventStats.panels.Whisk_0p5_to_2 = buildPopStatsStruct(P1, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, combineCBV, cbvCombineMode);
            PopEventStats.panels.Whisk_2_to_5   = buildPopStatsStruct(P2, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, combineCBV, cbvCombineMode);
            PopEventStats.panels.Whisk_gt5      = buildPopStatsStruct(P3, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, combineCBV, cbvCombineMode);

            tag = 'All';
            if useSleepCats, tag = sleepCat; end
            % Preserve physical-side matched model entries in combined display mode.
            if true
                PopEventStats=AddModelMeans_CaMKIIa(PopEventStats,R,animalIDs, ...
                    intersect(miceGFP_ACh,miceCBV_ACh),intersect(miceGFP_NE,miceCBV_NE), ...
                    'whisk',sleepCat,[useMedianFilterGFP useMedianFilterCBV true],medFiltWin);
            end
            savePopEventStats(rootFolder, 'whisk', tag, PopEventStats);
        end

        if ~p.Results.makeFigures, return; end
        f = figure('Color','w','Position',[100 100 700 900]);
        tlo = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
        if useSleepCats
            sgtitle(tlo, sprintf('Volitional whisking evoked response (%s).', sleepCat));
        else
            sgtitle(tlo, 'Volitional whisking evoked response.');
        end

        yL = getYLimYY(cfg,'whisk',[-0.3 0.3],[-1.5 6]);

        ax1 = nexttile(tlo); hold(ax1,'on');
        h1 = plotPanelSingleAxis(ax1, P1, colCBV_LH, colCBV_RH, colCBV_Comb, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, cbvCombineLabel, plotCBV, plotGFP_NE, plotGFP_ACh, combineCBV, cbvCombineMode);
        title(ax1,'0.5 to 2s whisk');
        xlim(ax1,[-5 15]); axis(ax1,'square');
        xlabel(ax1,'Time (s)'); ylabel(ax1,'CBV \DeltaF/F (%)');
        yyaxis(ax1,'left');
        if ~isempty(yL.left), ylim(ax1,yL.left); end
        
        yyaxis(ax1,'right');
        if ~isempty(yL.right), ylim(ax1,yL.right); end
        
        yyaxis(ax1,'left');
        hRect1 = addRect_singleAxis_freezeY(ax1, 0, 2, colRect, alphaRect, labWhiskRect);
        if combineCBV
            addLegendWithRect(ax1, h1, hRect1, cbvCombineLabel, '', labNE, labACh, labWhiskRect, legendItemTokenSize);
        else
            addLegendWithRect(ax1, h1, hRect1, labCBVLH, labCBVRH, labNE, labACh, labWhiskRect, legendItemTokenSize);
        end

        ax2 = nexttile(tlo); hold(ax2,'on');
        plotPanelSingleAxis(ax2, P2, colCBV_LH, colCBV_RH, colCBV_Comb, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, cbvCombineLabel, plotCBV, plotGFP_NE, plotGFP_ACh, combineCBV, cbvCombineMode);
        title(ax2,'2 to 5s whisk');
        xlim(ax2,[-5 15]); axis(ax2,'square');
        xlabel(ax2,'Time (s)'); ylabel(ax2,'CBV \DeltaF/F (%)');

        yyaxis(ax2,'left');
        if ~isempty(yL.left), ylim(ax2,yL.left); end
        
        yyaxis(ax2,'right');
        if ~isempty(yL.right), ylim(ax2,yL.right); end
        
        yyaxis(ax2,'left');
        addRect_singleAxis_freezeY(ax2, 0, 5, colRect, alphaRect, labWhiskRect); %#ok<NASGU>

        ax3 = nexttile(tlo); hold(ax3,'on');
        plotPanelSingleAxis(ax3, P3, colCBV_LH, colCBV_RH, colCBV_Comb, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, cbvCombineLabel, plotCBV, plotGFP_NE, plotGFP_ACh, combineCBV, cbvCombineMode);
        title(ax3,'Whisking longer than 5s');
        xlim(ax3,[-5 15]); axis(ax3,'square');
        xlabel(ax3,'Time (s)'); ylabel(ax3,'CBV \DeltaF/F (%)');

        yyaxis(ax3,'left');
        if ~isempty(yL.left), ylim(ax3,yL.left); end
        
        yyaxis(ax3,'right');
        if ~isempty(yL.right), ylim(ax3,yL.right); end
        
        yyaxis(ax3,'left');

        tag = 'All';
        if useSleepCats, tag = sleepCat; end
        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('Whisk_3bins_%s_%s_GFP%s', tag, strjoin(miceForTitle,'_'), upper(char(gfpHemi))));

    case "movement"
        if useSleepCats
            resPath = pickEventCacheFile_CaMKIIa(inputRoot,'Movement_results_sleep_SingleBaseline',dataVersion);
            resVar  = 'Movement_results';
        else
            resPath = fullfile(rootFolder,'Movement_results.mat');
            resVar  = 'Movement_results';
            sleepCat = 'All';
        end

        [ok,R] = loadResults(resPath, resVar);
        if ~ok, return; end

        miceBase = intersect(cellstr(string(animalIDs)), fieldnames(R));
        if isempty(miceBase), warning('No requested animals found in Movement_results.'); return; end

        % separate datatype groups
        miceCBV_NE  = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'CBV_NE');
        miceCBV_ACh = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'CBV_ACh');
        miceGFP_NE  = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'GFP_NE');
        miceGFP_ACh = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'GFP_ACh');
        miceForTitle = unique([miceCBV_NE(:); miceCBV_ACh(:); miceGFP_NE(:); miceGFP_ACh(:)]);
        if isempty(miceForTitle), miceForTitle = miceBase; end

        subgroups = listSubgroupsPresent(R, miceBase);
        if isempty(subgroups), warning('No subgroups found in Movement_results for requested animals.'); return; end

        sg_gt10  = findBestSubgroup(subgroups, ["10_to_Inf","gt10","over10","10_to_inf"], ["2p5_to_5","5_to_10"]);
        sg_2to5  = findBestSubgroup(subgroups, ["2p5_to_5","2.5_to_5","2p5","2_5"],       ["5_to_10","10_to_Inf"]);
        sg_5to10 = findBestSubgroup(subgroups, ["5_to_10","5to10","5_10"],                 ["2p5_to_5","10_to_Inf"]);

        if combineValidHemispheres
            P1 = pullSubgroupToPanel_AnimalCombined(R, animalIDs, cfg, hemisphereSelection, sg_gt10,  sleepCat);
            P2 = pullSubgroupToPanel_AnimalCombined(R, animalIDs, cfg, hemisphereSelection, sg_2to5,  sleepCat);
            P3 = pullSubgroupToPanel_AnimalCombined(R, animalIDs, cfg, hemisphereSelection, sg_5to10, sleepCat);
        else
            P1 = pullSubgroupToPanel_separate(R, miceCBV_NE, miceCBV_ACh, miceGFP_NE, miceGFP_ACh, sg_gt10,  sleepCat);
            P2 = pullSubgroupToPanel_separate(R, miceCBV_NE, miceCBV_ACh, miceGFP_NE, miceGFP_ACh, sg_2to5,  sleepCat);
            P3 = pullSubgroupToPanel_separate(R, miceCBV_NE, miceCBV_ACh, miceGFP_NE, miceGFP_ACh, sg_5to10, sleepCat);
        end

        if savePopMeanCI
            PopEventStats = struct();
            PopEventStats.eventType     = 'movement';
            PopEventStats.sleepCategory = sleepCat;
            PopEventStats.panels.Movement_gt10     = buildPopStatsStruct(P1, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, combineCBV, cbvCombineMode);
            PopEventStats.panels.Movement_2p5_to_5 = buildPopStatsStruct(P2, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, combineCBV, cbvCombineMode);
            PopEventStats.panels.Movement_5_to_10  = buildPopStatsStruct(P3, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, combineCBV, cbvCombineMode);

            tag = 'All';
            if useSleepCats, tag = sleepCat; end
            % Preserve physical-side matched model entries in combined display mode.
            if true
                PopEventStats=AddModelMeans_CaMKIIa(PopEventStats,R,animalIDs, ...
                    intersect(miceGFP_ACh,miceCBV_ACh),intersect(miceGFP_NE,miceCBV_NE), ...
                    'movement',sleepCat,[useMedianFilterGFP useMedianFilterCBV true],medFiltWin);
            end
            savePopEventStats(rootFolder, 'movement', tag, PopEventStats);
        end

        if ~p.Results.makeFigures, return; end
        f = figure('Color','w','Position',[100 100 700 900]);
        tlo = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
        if useSleepCats
            sgtitle(tlo, sprintf('Volitional movement evoked response (%s).', sleepCat));
        else
            sgtitle(tlo, 'Volitional movement evoked response.');
        end

        yL = getYLimYY(cfg,'movement',[-0.3 0.3],[-1.5 6]);

        ax1 = nexttile(tlo); hold(ax1,'on');
        plotPanelSingleAxis(ax1, P1, colCBV_LH, colCBV_RH, colCBV_Comb, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, cbvCombineLabel, plotCBV, plotGFP_NE, plotGFP_ACh, combineCBV, cbvCombineMode);
        title(ax1,'Movement longer than 10s');
        xlim(ax1,[-5 15]); axis(ax1,'square');
        xlabel(ax1,'Time (s)'); ylabel(ax1,'CBV \DeltaF/F (%)');
        yyaxis(ax1,'left');
        if ~isempty(yL.left), ylim(ax1,yL.left); end
        
        yyaxis(ax1,'right');
        if ~isempty(yL.right), ylim(ax1,yL.right); end
        
        yyaxis(ax1,'left');

        ax2 = nexttile(tlo); hold(ax2,'on');
        h2 = plotPanelSingleAxis(ax2, P2, colCBV_LH, colCBV_RH, colCBV_Comb, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, cbvCombineLabel, plotCBV, plotGFP_NE, plotGFP_ACh, combineCBV, cbvCombineMode);
        title(ax2,'Movement between 2.5 to 5s');
        xlim(ax2,[-5 15]); axis(ax2,'square');
        xlabel(ax2,'Time (s)'); ylabel(ax2,'CBV \DeltaF/F (%)');

        yyaxis(ax2,'left');
        if ~isempty(yL.left), ylim(ax2,yL.left); end
        
        yyaxis(ax2,'right');
        if ~isempty(yL.right), ylim(ax2,yL.right); end
        
        yyaxis(ax2,'left');
        hRect2 = addRect_singleAxis_freezeY(ax2, 0, 5, colRect, alphaRect, labMoveRect);
        if combineCBV
            addLegendWithRect(ax2, h2, hRect2, cbvCombineLabel, '', labNE, labACh, labMoveRect, legendItemTokenSize);
        else
            addLegendWithRect(ax2, h2, hRect2, labCBVLH, labCBVRH, labNE, labACh, labMoveRect, legendItemTokenSize);
        end

        ax3 = nexttile(tlo); hold(ax3,'on');
        plotPanelSingleAxis(ax3, P3, colCBV_LH, colCBV_RH, colCBV_Comb, colNE, colACh, ...
            labNE, labACh, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, ...
            labCBVLH, labCBVRH, cbvCombineLabel, plotCBV, plotGFP_NE, plotGFP_ACh, combineCBV, cbvCombineMode);
        title(ax3,'Movement 5 to 10s');
        xlim(ax3,[-5 15]); axis(ax3,'square');
        xlabel(ax3,'Time (s)'); ylabel(ax3,'CBV \DeltaF/F (%)');

        yyaxis(ax3,'left');
        if ~isempty(yL.left), ylim(ax3,yL.left); end
        
        yyaxis(ax3,'right');
        if ~isempty(yL.right), ylim(ax3,yL.right); end
        
        yyaxis(ax3,'left');
        addRect_singleAxis_freezeY(ax3, 0, 10, colRect, alphaRect, labMoveRect); %#ok<NASGU>

        tag = 'All';
        if useSleepCats, tag = sleepCat; end
        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('Movement_3bins_%s_%s_GFP%s', tag, strjoin(miceForTitle,'_'), upper(char(gfpHemi))));

    case "opto"
        % ---- load results ----
        if useSleepCats
            resFile = char(pickEventCacheFile_CaMKIIa(inputRoot,'OptoStim_results_sleep_SingleBaseline',dataVersion));
            resVar  = 'OptoStim_results';
        else
            resFile = 'OptoStim_results.mat';
            resVar  = 'OptoStim_results';
        end

        ttl = 'OptoStim';

        if isfile(resFile)
            loadPath = resFile;
        else
            loadPath = fullfile(inputRoot,strrep(resFile,'_sleep.mat','_sleep_SingleBaseline.mat'));
        end
        [ok,R] = loadResults(loadPath, resVar);
        if ~ok, return; end

        miceBase = intersect(cellstr(string(animalIDs)), fieldnames(R));
        if isempty(miceBase)
            warning('No requested animals found in %s.', resVar);
            return
        end

        % separate datatype groups (opto uses CBV_NE + GFP_NE)
        miceCBV_NE  = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'CBV_NE');
        miceGFP_NE  = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'GFP_NE');
        miceForTitle = unique([miceCBV_NE(:); miceGFP_NE(:)]);
        if isempty(miceForTitle), miceForTitle = miceBase; end

        % y-lims for yyaxis
        yL = getYLimYY(cfg,'opto',[-1 0.5],[-1.5 1]); % left,right defaults

        if ~useSleepCats
            % ================= LEGACY: "all subgroups" grid =================
            subgroups = listSubgroupsPresent(R, miceBase);
            if isempty(subgroups)
                warning('No subgroups with CBV/GFP data were found for requested animals in %s.', resVar);
                return
            end

            if savePopMeanCI
                PopEventStats = struct();
                PopEventStats.eventType     = 'opto';
                PopEventStats.sleepCategory = 'All';
                PopEventStats.panels = struct();

                for ii = 1:numel(subgroups)
                    sg = subgroups{ii};
                    [CBV_NEraw, ~, NEraw, ~, ~] = collectGenericNested_separateGroups(R, miceCBV_NE, {}, miceGFP_NE, {}, {}, sg);
                    Ptmp = struct('CBV_NE',CBV_NEraw,'CBV_ACh',[],'NE',NEraw,'ACh',[],'Pupil',[]);
                    fld = matlab.lang.makeValidName(char(sg));
                    PopEventStats.panels.(fld) = buildPopStatsStruct(Ptmp, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, false, "pool");
                end

                savePopEventStats(rootFolder, 'opto', 'AllSubgroups', PopEventStats);
            end

            nSG = numel(subgroups);
            nCols = ceil(sqrt(nSG)); nRows = ceil(nSG/nCols);

            f = figure('Color','w','Position',[100 100 1300 900]);
            tlo = tiledlayout(f, nRows, nCols, 'TileSpacing','compact','Padding','compact');
            sgtitle(tlo, sprintf('%s — %s', ttl, strjoin(miceForTitle,', ')));

            putLegend = true;

            for i = 1:nSG
                sg = subgroups{i};

                % collect CBV from CBV group, GFP from GFP group
                [CBV_NEraw, ~, NEraw, ~, ~] = collectGenericNested_separateGroups(R, miceCBV_NE, {}, miceGFP_NE, {}, {}, sg);

                % apply plot selection
                if ~plotCBV,    CBV_NEraw = []; end
                if ~plotGFP_NE, NEraw     = []; end

                % median filters
                CBV_NEraw = maybeMedFilt_eventsBySamples(CBV_NEraw, useMedianFilterCBV && plotCBV,    medFiltWin);
                NEraw     = maybeMedFilt_eventsBySamples(NEraw,     useMedianFilterGFP && plotGFP_NE, medFiltWin);

                ax = nexttile(tlo); hold(ax,'on');
                if isempty(CBV_NEraw) && isempty(NEraw)
                    axis(ax,'off'); title(ax,[sg ' (no data)'],'Interpreter','none'); continue
                end

                t = buildTimeVec30(CBV_NEraw, NEraw);
                [mCBV, cCBV] = meanCI(CBV_NEraw);
                [mNE,  cNE ] = meanCI(NEraw);

                % if only one signal is being plotted -> NO yyaxis
                useYY = (plotCBV && plotGFP_NE && ~isempty(mCBV) && ~isempty(mNE));

                hCBV = gobjects(0);
                hNEh = gobjects(0);

                if useYY
                    % ----- CBV left -----
                    yyaxis(ax,'left');
                    if plotCBV && ~isempty(mCBV)
                        ciPatch(ax, t, cCBV, colCBV_RH, 0.20);
                        hCBV = plot(ax, t, mCBV, '-', 'LineWidth',2, 'Color', colCBV_RH, 'Clipping','on');
                        ylabel(ax,'CBV \DeltaF/F (%)');
                        if ~isempty(yL.left), ylim(ax,yL.left); end
                        ax.YAxis(1).Color = colCBV_RH;
                    else
                        ylabel(ax,'');
                    end

                    % ----- CaMKIIa right -----
                    yyaxis(ax,'right');
                    if plotGFP_NE && ~isempty(mNE)
                        ciPatch(ax, t, cNE, colNE, 0.15);
                        hNEh = plot(ax, t, mNE, '-', 'LineWidth',2, 'Color', colNE, 'Clipping','on');
                        ylabel(ax,'CaMKIIa \DeltaF/F (%)');
                        if ~isempty(yL.right), ylim(ax,yL.right); end
                        ax.YAxis(2).Color = colNE;
                    else
                        ylabel(ax,'');
                    end

                    hRect = addRect_yyaxisCombined_freezeY(ax, 0, 5, colRect, alphaRect, labOptoStimRect);

                else
                    % ----- SINGLE AXIS MODE -----
                    if plotCBV && ~isempty(mCBV)
                        ciPatch(ax, t, cCBV, colCBV_RH, 0.20);
                        hCBV = plot(ax, t, mCBV, '-', 'LineWidth',2, 'Color', colCBV_RH, 'Clipping','on');
                        ylabel(ax,'CBV \DeltaF/F (%)');
                        if ~isempty(yL.left), ylim(ax, yL.left); end
                        ax.YColor = colCBV_RH;

                    elseif plotGFP_NE && ~isempty(mNE)
                        ciPatch(ax, t, cNE, colNE, 0.15);
                        hNEh = plot(ax, t, mNE, '-', 'LineWidth',2, 'Color', colNE, 'Clipping','on');
                        ylabel(ax,'CaMKIIa \DeltaF/F (%)');
                        if ~isempty(yL.right), ylim(ax, yL.right); end
                        ax.YColor = colNE;

                    else
                        axis(ax,'off'); title(ax,[sg ' (no plotted signal)'],'Interpreter','none'); continue
                    end

                    hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, labOptoStimRect);
                end

                title(ax, sg, 'Interpreter','none');
                box(ax,'off');
                xlim(ax,[-5 15]); axis(ax,'square');
                xlabel(ax,'Time (s)');

                if putLegend
                    hs = [];
                    labs = {};
                    if isgraphics(hCBV), hs(end+1)=hCBV; labs{end+1}=labCBVRH; end %#ok<AGROW>
                    if isgraphics(hNEh), hs(end+1)=hNEh; labs{end+1}=labNE;    end %#ok<AGROW>
                    if isgraphics(hRect),hs(end+1)=hRect;labs{end+1}=labOptoStimRect; end %#ok<AGROW>

                    if ~isempty(hs)
                        L = legend(ax, hs, labs, 'Location','southwest');
                        set(L,'Box','off');
                        setLegendTokenSize(L, legendItemTokenSize);
                        putLegend = false;
                    end
                end
            end

            maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('%s_AllSubgroups_%s_GFP%s', ttl, strjoin(miceForTitle,'_'), upper(char(gfpHemi))));
            return
        end

        % ================= SLEEP: 2x2 panels =================
        cats_all   = {'All'};
        cats_awake = {'Awake'};
        cats_nrem  = {'NREM_nW','NREM_W'};
        cats_rem   = {'REM_nW','REM_W'};

        if savePopMeanCI
            PopEventStats = struct();
            PopEventStats.eventType     = 'opto';
            PopEventStats.sleepCategory = 'Sleep2x2';

            P_all = struct( ...
                'CBV_NE',  collectOptoSleepCategory_oneSignal(R, miceCBV_NE, 'All',   'CBV', 'P_NE'), ...
                'CBV_ACh', [], ...
                'NE',      collectOptoSleepCategory_oneSignal(R, miceGFP_NE, 'All',   'GFP', 'P_NE'), ...
                'ACh',     [], ...
                'Pupil',   []);

            P_awake = struct( ...
                'CBV_NE',  collectOptoSleepCategory_oneSignal(R, miceCBV_NE, 'Awake', 'CBV', 'P_NE'), ...
                'CBV_ACh', [], ...
                'NE',      collectOptoSleepCategory_oneSignal(R, miceGFP_NE, 'Awake', 'GFP', 'P_NE'), ...
                'ACh',     [], ...
                'Pupil',   []);

            P_nrem = struct( ...
                'CBV_NE',  [collectOptoSleepCategory_oneSignal(R, miceCBV_NE, 'NREM_nW', 'CBV', 'P_NE'); ...
                            collectOptoSleepCategory_oneSignal(R, miceCBV_NE, 'NREM_W',  'CBV', 'P_NE')], ...
                'CBV_ACh', [], ...
                'NE',      [collectOptoSleepCategory_oneSignal(R, miceGFP_NE, 'NREM_nW', 'GFP', 'P_NE'); ...
                            collectOptoSleepCategory_oneSignal(R, miceGFP_NE, 'NREM_W',  'GFP', 'P_NE')], ...
                'ACh',     [], ...
                'Pupil',   []);

            P_rem = struct( ...
                'CBV_NE',  [collectOptoSleepCategory_oneSignal(R, miceCBV_NE, 'REM_nW', 'CBV', 'P_NE'); ...
                            collectOptoSleepCategory_oneSignal(R, miceCBV_NE, 'REM_W',  'CBV', 'P_NE')], ...
                'CBV_ACh', [], ...
                'NE',      [collectOptoSleepCategory_oneSignal(R, miceGFP_NE, 'REM_nW', 'GFP', 'P_NE'); ...
                            collectOptoSleepCategory_oneSignal(R, miceGFP_NE, 'REM_W',  'GFP', 'P_NE')], ...
                'ACh',     [], ...
                'Pupil',   []);

            PopEventStats.panels.All   = buildPopStatsStruct(P_all,   useMedianFilterCBV, useMedianFilterGFP, medFiltWin, false, "pool");
            PopEventStats.panels.Awake = buildPopStatsStruct(P_awake, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, false, "pool");
            PopEventStats.panels.NREM  = buildPopStatsStruct(P_nrem,  useMedianFilterCBV, useMedianFilterGFP, medFiltWin, false, "pool");
            PopEventStats.panels.REM   = buildPopStatsStruct(P_rem,   useMedianFilterCBV, useMedianFilterGFP, medFiltWin, false, "pool");

            savePopEventStats(rootFolder, 'opto', 'Sleep2x2', PopEventStats);
        end

        f = figure('Color','w','Position',[100 100 900 750]);
        tlo = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, sprintf('%s (sleep cats) — %s', ttl, strjoin(miceForTitle,', ')));

        ax1 = nexttile(tlo); hold(ax1,'on');
        [hCBV1, hGFP1, labs1, hRect1] = plotOptoCatsOnAxisMaybeYY_separateGroups(ax1, R, miceCBV_NE, miceGFP_NE, cats_all, plotCBV, plotGFP_NE, ...
            useMedianFilterCBV, useMedianFilterGFP, medFiltWin, yL, colRect, alphaRect, labOptoStimRect);
        title(ax1,'All'); xlabel(ax1,'Time (s)'); xlim(ax1,[-5 15]); axis(ax1,'square'); box(ax1,'off');

        if ~isempty(labs1)
            hs1  = [hCBV1(:).' hGFP1(:).' hRect1];
            lab1 = [strcat(labs1,' (CBV)') strcat(labs1,' (GFP)') {labOptoStimRect}];
            L1 = legend(ax1, hs1, lab1, 'Location','southwest');
            set(L1,'Box','off'); setLegendTokenSize(L1, legendItemTokenSize);
        end

        ax2 = nexttile(tlo); hold(ax2,'on');
        [hCBV2, hGFP2, labs2, hRect2] = plotOptoCatsOnAxisMaybeYY_separateGroups(ax2, R, miceCBV_NE, miceGFP_NE, cats_awake, plotCBV, plotGFP_NE, ...
            useMedianFilterCBV, useMedianFilterGFP, medFiltWin, yL, colRect, alphaRect, labOptoStimRect);
        title(ax2,'Awake'); xlabel(ax2,'Time (s)'); xlim(ax2,[-5 15]); axis(ax2,'square'); box(ax2,'off');

        if ~isempty(labs2)
            hs2  = [hCBV2(:).' hGFP2(:).' hRect2];
            lab2 = [strcat(labs2,' (CBV)') strcat(labs2,' (GFP)') {labOptoStimRect}];
            L2 = legend(ax2, hs2, lab2, 'Location','southwest');
            set(L2,'Box','off'); setLegendTokenSize(L2, legendItemTokenSize);
        end

        ax3 = nexttile(tlo); hold(ax3,'on');
        [hCBV3, hGFP3, labs3, hRect3] = plotOptoCatsOnAxisMaybeYY_separateGroups(ax3, R, miceCBV_NE, miceGFP_NE, cats_nrem, plotCBV, plotGFP_NE, ...
            useMedianFilterCBV, useMedianFilterGFP, medFiltWin, yL, colRect, alphaRect, labOptoStimRect);
        title(ax3,'NREM'); xlabel(ax3,'Time (s)'); xlim(ax3,[-5 15]); axis(ax3,'square'); box(ax3,'off');

        if ~isempty(labs3)
            hs3  = [hCBV3(:).' hGFP3(:).' hRect3];
            lab3 = [strcat(labs3,' (CBV)') strcat(labs3,' (GFP)') {labOptoStimRect}];
            L3 = legend(ax3, hs3, lab3, 'Location','southwest');
            set(L3,'Box','off'); setLegendTokenSize(L3, legendItemTokenSize);
        end

        ax4 = nexttile(tlo); hold(ax4,'on');
        [hCBV4, hGFP4, labs4, hRect4] = plotOptoCatsOnAxisMaybeYY_separateGroups(ax4, R, miceCBV_NE, miceGFP_NE, cats_rem, plotCBV, plotGFP_NE, ...
            useMedianFilterCBV, useMedianFilterGFP, medFiltWin, yL, colRect, alphaRect, labOptoStimRect);
        title(ax4,'REM'); xlabel(ax4,'Time (s)'); xlim(ax4,[-5 15]); axis(ax4,'square'); box(ax4,'off');

        if ~isempty(labs4)
            hs4  = [hCBV4(:).' hGFP4(:).' hRect4];
            lab4 = [strcat(labs4,' (CBV)') strcat(labs4,' (GFP)') {labOptoStimRect}];
            L4 = legend(ax4, hs4, lab4, 'Location','southwest');
            set(L4,'Box','off'); setLegendTokenSize(L4, legendItemTokenSize);
        end

        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('%s_Sleep2x2_%s_GFP%s', ttl, strjoin(miceForTitle,'_'), upper(char(gfpHemi))));

    case "optopupil"
        % ---- load results ----
        if useSleepCats
            resFile = char(pickEventCacheFile_CaMKIIa(inputRoot,'OptoStim_results_sleep_SingleBaseline',dataVersion));
            resVar  = 'OptoStim_results';
        else
            resFile = 'OptoStim_results.mat';
            resVar  = 'OptoStim_results';
        end

        if isfile(resFile)
            loadPath = resFile;
        else
            loadPath = fullfile(inputRoot,strrep(resFile,'_sleep.mat','_sleep_SingleBaseline.mat'));
        end
        [ok,R] = loadResults(loadPath, resVar);
        if ~ok, return; end

        miceBase = intersect(cellstr(string(animalIDs)), fieldnames(R));
        if isempty(miceBase)
            warning('No requested animals found in %s.', resVar);
            return
        end

        % pupil group
        micePupil = resolveMiceByType(cfg, animalIDs, fieldnames(R), 'Pupil');
        miceForTitle = micePupil; if isempty(miceForTitle), miceForTitle = miceBase; end

        yL = getYLimSingle(cfg,'optopupil',[-2.5 2]);

        if ~useSleepCats
            f = figure('Color','w','Position',[100 100 650 550]);
            ax = axes(f); hold(ax,'on');

            sg = "";
            if isfield(R.(miceForTitle{1}),'AllOptostim')
                sg = "AllOptostim";
            elseif isfield(R.(miceForTitle{1}),'All')
                sg = "All";
            else
                sgs = listSubgroupsPresent(R, miceBase);
                if ~isempty(sgs), sg = string(sgs{1}); end
            end
            if sg == ""
                warning('Could not find legacy opto subgroup to plot for optopupil.');
                return
            end

            [~,~,~,~,Pupilraw] = collectGenericNested_separateGroups(R, {}, {}, {}, {}, micePupil, char(sg));
            if isempty(Pupilraw)
                warning('No Pupil data found for legacy optopupil.');
                return
            end

            if savePopMeanCI
                PopEventStats = struct();
                PopEventStats.eventType     = 'optopupil';
                PopEventStats.sleepCategory = 'All';
                Ptmp = struct('CBV_NE',[],'CBV_ACh',[],'NE',[],'ACh',[],'Pupil',Pupilraw);
                PopEventStats.panels.PupilOnly = buildPopStatsStruct(Ptmp, false, false, medFiltWin, false, "pool");
                savePopEventStats(rootFolder, 'optopupil', 'PupilOnly', PopEventStats);
            end

            t = buildTimeVec30(Pupilraw);
            [mP, cP] = meanCI(Pupilraw);

            ciPatch(ax, t, cP, colPupil, 0.12);
            hP = plot(ax, t, mP, '-', 'LineWidth',2, 'Color', colPupil);

            title(ax, sprintf('OptoPupil — %s', strjoin(miceForTitle,', ')), 'Interpreter','none');
            xlabel(ax,'Time (s)'); ylabel(ax, labPupil);
            xlim(ax,[-5 15]); axis(ax,'square'); box(ax,'off');
            if ~isempty(yL), ylim(ax,yL); end

            hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, labOptoStimRect);
            L = legend(ax, [hP hRect], {labPupil, labOptoStimRect}, 'Location','southwest');
            set(L,'Box','off'); setLegendTokenSize(L, legendItemTokenSize);

            maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('OptoPupil_PupilOnly_%s', strjoin(miceForTitle,'_')));
            return
        end

        % ================= SLEEP: 2x2 panels =================
        if savePopMeanCI
            PopEventStats = struct();
            PopEventStats.eventType     = 'optopupil';
            PopEventStats.sleepCategory = 'Sleep2x2';

            P_all = struct( ...
                'CBV_NE',[],'CBV_ACh',[],'NE',[],'ACh',[], ...
                'Pupil',collectPupilSleepCategory(R, micePupil, 'All'));

            P_awake = struct( ...
                'CBV_NE',[],'CBV_ACh',[],'NE',[],'ACh',[], ...
                'Pupil',collectPupilSleepCategory(R, micePupil, 'Awake'));

            P_nrem = struct( ...
                'CBV_NE',[],'CBV_ACh',[],'NE',[],'ACh',[], ...
                'Pupil',[collectPupilSleepCategory(R, micePupil, 'NREM_nW'); collectPupilSleepCategory(R, micePupil, 'NREM_W')]);

            P_rem = struct( ...
                'CBV_NE',[],'CBV_ACh',[],'NE',[],'ACh',[], ...
                'Pupil',[collectPupilSleepCategory(R, micePupil, 'REM_nW'); collectPupilSleepCategory(R, micePupil, 'REM_W')]);

            PopEventStats.panels.All   = buildPopStatsStruct(P_all,   false, false, medFiltWin, false, "pool");
            PopEventStats.panels.Awake = buildPopStatsStruct(P_awake, false, false, medFiltWin, false, "pool");
            PopEventStats.panels.NREM  = buildPopStatsStruct(P_nrem,  false, false, medFiltWin, false, "pool");
            PopEventStats.panels.REM   = buildPopStatsStruct(P_rem,   false, false, medFiltWin, false, "pool");

            savePopEventStats(rootFolder, 'optopupil', 'Sleep2x2', PopEventStats);
        end

        f = figure('Color','w','Position',[100 100 900 750]);
        tlo = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, sprintf('OptoPupil (Pupil only) — %s', strjoin(miceForTitle,', ')));

        cats_all   = {'All'};
        cats_awake = {'Awake'};
        cats_nrem  = {'NREM_nW','NREM_W'};
        cats_rem   = {'REM_nW','REM_W'};

        ax1 = nexttile(tlo); hold(ax1,'on');
        [hLines1, labs1, hRect1] = plotPupilCatsOnAxis_separateGroup(ax1, R, micePupil, cats_all, labPupil, labOptoStimRect, colRect, alphaRect, yL);
        title(ax1,'All'); xlabel(ax1,'Time (s)'); ylabel(ax1, labPupil); xlim(ax1,[-5 15]); axis(ax1,'square'); box(ax1,'off');
        if ~isempty(hLines1)
            L = legend(ax1, [hLines1(:).' hRect1], [labs1 {labOptoStimRect}], 'Location','southeast');
            set(L,'Box','off'); setLegendTokenSize(L, legendItemTokenSize);
        end

        ax2 = nexttile(tlo); hold(ax2,'on');
        [hLines2, labs2, hRect2] = plotPupilCatsOnAxis_separateGroup(ax2, R, micePupil, cats_awake, labPupil, labOptoStimRect, colRect, alphaRect, yL);
        title(ax2,'Awake'); xlabel(ax2,'Time (s)'); ylabel(ax2, labPupil); xlim(ax2,[-5 15]); axis(ax2,'square'); box(ax2,'off');
        if ~isempty(hLines2)
            L = legend(ax2, [hLines2(:).' hRect2], [labs2 {labOptoStimRect}], 'Location','southeast');
            set(L,'Box','off'); setLegendTokenSize(L, legendItemTokenSize);
        end

        ax3 = nexttile(tlo); hold(ax3,'on');
        [hLines3, labs3, hRect3] = plotPupilCatsOnAxis_separateGroup(ax3, R, micePupil, cats_nrem, labPupil, labOptoStimRect, colRect, alphaRect, yL);
        title(ax3,'NREM'); xlabel(ax3,'Time (s)'); ylabel(ax3, labPupil);
        xlim(ax3,[-5 15]); axis(ax3,'square'); box(ax3,'off');
        if ~isempty(hLines3)
            L3 = legend(ax3, [hLines3(:).' hRect3], [labs3 {labOptoStimRect}], 'Location','northwest');
            set(L3,'Box','off'); setLegendTokenSize(L3, legendItemTokenSize);
        end

        ax4 = nexttile(tlo); hold(ax4,'on');
        [hLines4, labs4, hRect4] = plotPupilCatsOnAxis_separateGroup(ax4, R, micePupil, cats_rem, labPupil, labOptoStimRect, colRect, alphaRect, yL);
        title(ax4,'REM'); xlabel(ax4,'Time (s)'); ylabel(ax4, labPupil);
        xlim(ax4,[-5 15]); axis(ax4,'square'); box(ax4,'off');
        if ~isempty(hLines4)
            L4 = legend(ax4, [hLines4(:).' hRect4], [labs4 {labOptoStimRect}], 'Location','northeast');
            set(L4,'Box','off'); setLegendTokenSize(L4, legendItemTokenSize);
        end

        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('OptoPupil_PupilOnly_Sleep2x2_%s', strjoin(miceForTitle,'_')));

    otherwise
        error('whichCat must be: stim | whisk | movement | opto | optopupil');
end
end

%% =====================================================================
%                         CFG: GROUP RESOLUTION
% =====================================================================
function mice = resolveMiceByType(cfg, animalIDsDefault, availMouseNames, key)
% key: 'CBV_NE','CBV_ACh','GFP_NE','GFP_ACh','Pupil'
base = cellstr(string(animalIDsDefault));
want = base;

if isfield(cfg,'groups') && isstruct(cfg.groups) && isfield(cfg.groups, key)
    v = cfg.groups.(key);
    % Explicit empty selection means excluded, not "all animals".
    want = cellstr(string(v));
end

mice = intersect(want, cellstr(string(availMouseNames)));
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

% NOTE: when using combined CBV, we store it in hStruct.CBV_LH (for convenience)
if ~isempty(hStruct.CBV_LH) && isgraphics(hStruct.CBV_LH), hs(end+1)=hStruct.CBV_LH; labs{end+1}=labCBVLH; end %#ok<AGROW>
if ~isempty(hStruct.CBV_RH) && isgraphics(hStruct.CBV_RH) && ~isempty(labCBVRH), hs(end+1)=hStruct.CBV_RH; labs{end+1}=labCBVRH; end %#ok<AGROW>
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
try, L.ItemTokenSize = tokenSize; catch, end
end

function hRect = addRect_singleAxis_freezeY(ax, x0, x1, faceRGB, alphaVal, dispName)
drawnow;
yl = ylim(ax);
hRect = patch('Parent',ax, ...
    'XData',[x0 x1 x1 x0], 'YData',[yl(1) yl(1) yl(2) yl(2)], ...
    'FaceColor',faceRGB, 'FaceAlpha',alphaVal, 'EdgeColor','none', ...
    'HitTest','off','PickableParts','none', 'Clipping','on', ...
    'DisplayName',dispName);
try, uistack(hRect,'bottom'); catch, end
ylim(ax, yl); ax.YLimMode = 'manual';
end

function hRect = addRect_yyaxisCombined_freezeY(ax, x0, x1, faceRGB, alphaVal, dispName)
yyaxis(ax,'left');  ylL = ylim(ax);
yyaxis(ax,'right'); ylR = ylim(ax);
ymin = min(ylL(1), ylR(1));
ymax = max(ylL(2), ylR(2));
yyaxis(ax,'left');
hRect = patch('Parent',ax, ...
    'XData',[x0 x1 x1 x0], 'YData',[ymin ymin ymax ymax], ...
    'FaceColor',faceRGB, 'FaceAlpha',alphaVal, 'EdgeColor','none', ...
    'HitTest','off','PickableParts','none', 'Clipping','on', 'DisplayName',dispName);
try
    ch = ax.Children; ch = ch(isgraphics(ch));
    isR = (ch == hRect);
    if any(isR)
        ax.Children = [hRect; ch(~isR)];
    end
catch
end
ax.YAxis(1).Limits = ylL;
ax.YAxis(2).Limits = ylR;
end

%% =====================================================================
%                         PANEL PLOTTING (SINGLE AXIS)
% =====================================================================
function h = plotPanelSingleAxis(ax, P, colCBV_LH, colCBV_RH, colCBV_Comb, colNE, colACh, labNE, labACh, ...
    useMedianFilterCBV, useMedianFilterGFP, medFiltWin, labCBVLH, labCBVRH, labCBVComb, ...
    plotCBV, plotGFP_NE, plotGFP_ACh, combineCBV, cbvCombineMode)

h = struct('CBV_LH',[],'CBV_RH',[],'NE',[],'ACh',[]);
if isempty(P) || (~isfield(P,'CBV_ACh') && ~isfield(P,'CBV_NE') && ~isfield(P,'NE') && ~isfield(P,'ACh'))
    axis(ax,'off'); return
end
if ~isfield(P,'CBV_ACh'), P.CBV_ACh=[]; end
if ~isfield(P,'CBV_NE'),  P.CBV_NE=[];  end
if ~isfield(P,'NE'),      P.NE=[];      end
if ~isfield(P,'ACh'),     P.ACh=[];     end
if ~isfield(P,'Pupil'),   P.Pupil=[];   end

if ~plotCBV
    P.CBV_NE  = [];
    P.CBV_ACh = [];
end
if ~plotGFP_NE
    P.NE = [];
end
if ~plotGFP_ACh
    P.ACh = [];
end

CBV_NE  = maybeMedFilt_eventsBySamples(P.CBV_NE,  useMedianFilterCBV && plotCBV,    medFiltWin);
CBV_ACh = maybeMedFilt_eventsBySamples(P.CBV_ACh, useMedianFilterCBV && plotCBV,    medFiltWin);
NEraw   = maybeMedFilt_eventsBySamples(P.NE,      useMedianFilterGFP && plotGFP_NE,  medFiltWin);
AChraw  = maybeMedFilt_eventsBySamples(P.ACh,     useMedianFilterGFP && plotGFP_ACh, medFiltWin);

t = buildTimeVec30(CBV_NE, CBV_ACh, NEraw, AChraw);

[mCBV_ACh, cCBV_ACh] = meanCI(CBV_ACh);
[mCBV_NE,  cCBV_NE ] = meanCI(CBV_NE);
[mNE,      cNE     ] = meanCI(NEraw);
[mACh,     cACh    ] = meanCI(AChraw);

% --- CBV on LEFT y-axis ---
yyaxis(ax, 'left');
ax.YAxis(1).Color = colCBV_Comb;  % Red, matching CBV

% --- CBV combine (NOT default) ---
if combineCBV && plotCBV

    Xpool = [CBV_ACh; CBV_NE];
    [mPool, cPool] = meanCI(Xpool);

    mComb = [];
    if cbvCombineMode == "meanofmeans"
        if ~isempty(mCBV_ACh) && ~isempty(mCBV_NE)
            mComb = mean([mCBV_ACh; mCBV_NE],1,'omitnan');
        elseif ~isempty(mCBV_ACh)
            mComb = mCBV_ACh;
        elseif ~isempty(mCBV_NE)
            mComb = mCBV_NE;
        end
        if isempty(mComb), mComb = mPool; end
    else
        % default: 'pool'
        mComb = mPool;
    end

    if ~isempty(mComb)
        if ~isempty(cPool), ciPatch(ax,t,cPool,colCBV_Comb,0.20); end
        h.CBV_LH = plot(ax,t,mComb,'-','LineWidth',2,'Color',colCBV_Comb,'Clipping','on','DisplayName',labCBVComb);
    end
else
    if plotCBV && ~isempty(mCBV_ACh), ciPatch(ax,t,cCBV_ACh,colCBV_LH,0.20); end
    if plotCBV && ~isempty(mCBV_NE),  ciPatch(ax,t,cCBV_NE, colCBV_RH,0.20); end

    if plotCBV && ~isempty(mCBV_ACh), h.CBV_LH = plot(ax,t,mCBV_ACh,'-','LineWidth',2,'Color',colCBV_LH,'Clipping','on','DisplayName',labCBVLH); end
    if plotCBV && ~isempty(mCBV_NE),  h.CBV_RH = plot(ax,t,mCBV_NE, '-','LineWidth',2,'Color',colCBV_RH,'Clipping','on','DisplayName',labCBVRH); end
end

% --- CaMKIIa / GFP on RIGHT y-axis ---
yyaxis(ax, 'right');
ax.YAxis(2).Color = colNE;  % Purple, matching CaMKIIa

if plotGFP_NE && ~isempty(mNE)
    ciPatch(ax,t,cNE,colNE,0.15);
    h.NE = plot(ax,t,mNE,'-','LineWidth',2, ...
        'Color',colNE,'Clipping','on','DisplayName',labNE);
end

if plotGFP_ACh && ~isempty(mACh)
    ciPatch(ax,t,cACh,colACh,0.15);
    h.ACh = plot(ax,t,mACh,'-','LineWidth',2, ...
        'Color',colACh,'Clipping','on','DisplayName',labACh);
end

ylabel(ax, 'CaMKIIa \DeltaF/F (%)');

% Return to LEFT axis for caller y-limits and event shading
yyaxis(ax, 'left');

end
%% =====================================================================
%                VALID-HEMISPHERE ANIMAL-LEVEL HELPERS
% =====================================================================
function D = buildStim_AnimalCombined(R, animalIDs, cfg, hemisphereSelection, catName)
D.Ipsi     = struct('CBV_ACh',[],'CBV_NE',[],'NE',[],'ACh',[],'Pupil',[]);
D.Contra   = D.Ipsi;
D.Auditory = D.Ipsi;

for ii = 1:numel(animalIDs)
    id = animalIDs{ii};
    if ~isfield(R,id), continue; end
    [useLeft,useRight] = selectedSides(id,cfg,hemisphereSelection);

    leftList = {}; rightList = {};
    if useLeft,  leftList = {id};  end
    if useRight, rightList = {id}; end

    one = buildStim_IpsiContra_nested_separate(R,leftList,rightList,rightList,leftList,catName);
    names = {'Ipsi','Contra','Auditory'};
    for jj = 1:numel(names)
        nm = names{jj};
        row = combinePanelToOneAnimal(one.(nm),useLeft,useRight);
        D.(nm).CBV_NE = stackIfAny(D.(nm).CBV_NE,row.CBV_NE);
        D.(nm).NE     = stackIfAny(D.(nm).NE,row.NE);
    end
end
end

function P = pullSubgroupToPanel_AnimalCombined(R, animalIDs, cfg, hemisphereSelection, subgroupName, catName)
P = struct('CBV_ACh',[],'CBV_NE',[],'NE',[],'ACh',[],'Pupil',[]);
if subgroupName == "", return; end

for ii = 1:numel(animalIDs)
    id = animalIDs{ii};
    if ~isfield(R,id), continue; end
    [useLeft,useRight] = selectedSides(id,cfg,hemisphereSelection);

    leftList = {}; rightList = {};
    if useLeft,  leftList = {id};  end
    if useRight, rightList = {id}; end

    one = pullSubgroupToPanel_separate(R,rightList,leftList,rightList,leftList,subgroupName,catName);
    row = combinePanelToOneAnimal(one,useLeft,useRight);
    P.CBV_NE = stackIfAny(P.CBV_NE,row.CBV_NE);
    P.NE     = stackIfAny(P.NE,row.NE);
end
end

function out = combinePanelToOneAnimal(P,useLeft,useRight)
out = struct('CBV_NE',[],'NE',[]);
lhCBV = []; rhCBV = []; lhGFP = []; rhGFP = [];
if useLeft
    if isfield(P,'CBV_ACh'), lhCBV = meanTrials(P.CBV_ACh); end
    if isfield(P,'ACh'),     lhGFP = meanTrials(P.ACh);     end
end
if useRight
    if isfield(P,'CBV_NE'), rhCBV = meanTrials(P.CBV_NE); end
    if isfield(P,'NE'),     rhGFP = meanTrials(P.NE);     end
end
out.CBV_NE = averageAvailableRows(lhCBV,rhCBV);
out.NE     = averageAvailableRows(lhGFP,rhGFP);
end

function row = meanTrials(X)
if isempty(X), row = []; return; end
X = double(X);
if isCompactSummaryMatrix_CaMKIIa(X)
    row = X(1,:);
elseif isvector(X)
    row = X(:).';
else
    row = mean(X,1,'omitnan');
end
end

function row = averageAvailableRows(a,b)
if ~isempty(a) && ~isempty(b)
    n = min(numel(a),numel(b));
    row = mean([a(1:n); b(1:n)],1,'omitnan');
elseif ~isempty(a)
    row = a;
elseif ~isempty(b)
    row = b;
else
    row = [];
end
end

function [useLeft,useRight] = selectedSides(id,cfg,hemisphereSelection)
useLeft = true; useRight = true;
if ~isempty(hemisphereSelection) && isfield(hemisphereSelection,id)
    side = upper(string(hemisphereSelection.(id)));
    useLeft  = side=="LH" || side=="BOTH";
    useRight = side=="RH" || side=="BOTH";
    return
end
if isfield(cfg,'groups')
    if isfield(cfg.groups,'GFP_ACh'), useLeft  = any(strcmp(id,cellstr(string(cfg.groups.GFP_ACh)))); end
    if isfield(cfg.groups,'GFP_NE'),  useRight = any(strcmp(id,cellstr(string(cfg.groups.GFP_NE))));  end
end
end

%% =====================================================================
%                         STIM HELPERS (SEPARATE GROUPS)
% =====================================================================
function D = buildStim_IpsiContra_nested_separate(R, miceCBV_ACh, miceCBV_NE, miceGFP_NE, miceGFP_ACh, catName)
D.Ipsi     = struct('CBV_ACh',[],'CBV_NE',[],'NE',[],'ACh',[],'Pupil',[]);
D.Contra   = D.Ipsi;
D.Auditory = D.Ipsi;

% ---- CBV_ACh (LH) comes from solACh list ----
for i = 1:numel(miceCBV_ACh)
    id = miceCBV_ACh{i};
    if ~isfield(R,id), continue; end
    % ipsi ACh-CBV
    if isfield(R.(id),'LPadSol')
        [CBV_ACh_i, ~, ~, ~] = pullSolCategory(R.(id).LPadSol, catName);
        D.Ipsi.CBV_ACh = [D.Ipsi.CBV_ACh; CBV_ACh_i];
    end
    % contra ACh-CBV
    if isfield(R.(id),'RPadSol')
        [CBV_ACh_c, ~, ~, ~] = pullSolCategory(R.(id).RPadSol, catName);
        D.Contra.CBV_ACh = [D.Contra.CBV_ACh; CBV_ACh_c];
    end
    % auditory ACh-CBV
    if isfield(R.(id),'AudSol')
        [CBV_ACh_a, ~, ~, ~] = pullSolCategory(R.(id).AudSol, catName);
        D.Auditory.CBV_ACh = [D.Auditory.CBV_ACh; CBV_ACh_a];
    end
end

% ---- CBV_NE (RH) comes from solNE list ----
for i = 1:numel(miceCBV_NE)
    id = miceCBV_NE{i};
    if ~isfield(R,id), continue; end
    if isfield(R.(id),'RPadSol')
        [~, CBV_NE_i, ~, ~] = pullSolCategory(R.(id).RPadSol, catName);
        D.Ipsi.CBV_NE = [D.Ipsi.CBV_NE; CBV_NE_i];
    end
    if isfield(R.(id),'LPadSol')
        [~, CBV_NE_c, ~, ~] = pullSolCategory(R.(id).LPadSol, catName);
        D.Contra.CBV_NE = [D.Contra.CBV_NE; CBV_NE_c];
    end
    if isfield(R.(id),'AudSol')
        [~, CBV_NE_a, ~, ~] = pullSolCategory(R.(id).AudSol, catName);
        D.Auditory.CBV_NE = [D.Auditory.CBV_NE; CBV_NE_a];
    end
end

% ---- GFP_NE comes from GFP_NE list ----
for i = 1:numel(miceGFP_NE)
    id = miceGFP_NE{i};
    if ~isfield(R,id), continue; end
    if isfield(R.(id),'RPadSol')
        [~, ~, NE_i, ~] = pullSolCategory(R.(id).RPadSol, catName);
        D.Ipsi.NE = [D.Ipsi.NE; NE_i];
    end
    if isfield(R.(id),'LPadSol')
        [~, ~, NE_c, ~] = pullSolCategory(R.(id).LPadSol, catName);
        D.Contra.NE = [D.Contra.NE; NE_c];
    end
    if isfield(R.(id),'AudSol')
        [~, ~, NE_a, ~] = pullSolCategory(R.(id).AudSol, catName);
        D.Auditory.NE = [D.Auditory.NE; NE_a];
    end
end

% ---- GFP_ACh comes from GFP_ACh list ----
for i = 1:numel(miceGFP_ACh)
    id = miceGFP_ACh{i};
    if ~isfield(R,id), continue; end
    if isfield(R.(id),'LPadSol')
        [~, ~, ~, ACh_i] = pullSolCategory(R.(id).LPadSol, catName);
        D.Ipsi.ACh = [D.Ipsi.ACh; ACh_i];
    end
    if isfield(R.(id),'RPadSol')
        [~, ~, ~, ACh_c] = pullSolCategory(R.(id).RPadSol, catName);
        D.Contra.ACh = [D.Contra.ACh; ACh_c];
    end
    if isfield(R.(id),'AudSol')
        [~, ~, ~, ACh_a] = pullSolCategory(R.(id).AudSol, catName);
        D.Auditory.ACh = [D.Auditory.ACh; ACh_a];
    end
end
end

function [CBV_ACh, CBV_NE, NEraw, AChraw] = pullSolCategory(Ssol, catName)
CBV_ACh=[]; CBV_NE=[]; NEraw=[]; AChraw=[];
if ~isstruct(Ssol), return; end

SS = [];
if isfield(Ssol, catName)
    SS = Ssol.(catName);
elseif isfield(Ssol,'All')
    SS = Ssol.All;
else
    fns = fieldnames(Ssol);
    for k = 1:numel(fns)
        if isstruct(Ssol.(fns{k}))
            SS = Ssol.(fns{k});
            break;
        end
    end
end
if isempty(SS) || ~isstruct(SS), return; end

CBV_ACh = getMatrixAnyCBV(SS,'P_ACh');
CBV_NE  = getMatrixAnyCBV(SS,'P_NE');
NEraw   = getMatrixAnyGFP(SS,'P_NE');
AChraw  = getMatrixAnyGFP(SS,'P_ACh');
end

%% =====================================================================
%                         WHISK/MOVE: pull subgroup + category (SEPARATE)
% =====================================================================
function P = pullSubgroupToPanel_separate(R, miceCBV_NE, miceCBV_ACh, miceGFP_NE, miceGFP_ACh, subgroupName, catName)
P = struct('CBV_ACh',[],'CBV_NE',[],'NE',[],'ACh',[],'Pupil',[]);
if subgroupName == "", return; end
[CBV_NEraw, CBV_AChraw, NEraw, AChraw, ~] = collectGenericNestedByCategory_separateGroups(R, miceCBV_NE, miceCBV_ACh, miceGFP_NE, miceGFP_ACh, {}, char(subgroupName), catName);
P.CBV_ACh = CBV_AChraw;
P.CBV_NE  = CBV_NEraw;
P.NE      = NEraw;
P.ACh     = AChraw;
end

function [CBV_NEraw, CBV_AChraw, NEraw, AChraw, Pupilraw] = collectGenericNestedByCategory_separateGroups(R, miceCBV_NE, miceCBV_ACh, miceGFP_NE, miceGFP_ACh, micePupil, subgroup, catName)
CBV_NEraw=[]; CBV_AChraw=[]; NEraw=[]; AChraw=[]; Pupilraw=[];

% --- CBV_NE ---
for i = 1:numel(miceCBV_NE)
    id = miceCBV_NE{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    node = R.(id).(subgroup);
    SS = node;
    if isstruct(node) && isfield(node, catName) && isstruct(node.(catName))
        SS = node.(catName);
    end
    CBV_NEraw = stackIfAny(CBV_NEraw, getMatrixAnyCBV(SS,'P_NE'));
end

% --- CBV_ACh ---
for i = 1:numel(miceCBV_ACh)
    id = miceCBV_ACh{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    node = R.(id).(subgroup);
    SS = node;
    if isstruct(node) && isfield(node, catName) && isstruct(node.(catName))
        SS = node.(catName);
    end
    CBV_AChraw = stackIfAny(CBV_AChraw, getMatrixAnyCBV(SS,'P_ACh'));
end

% --- GFP_NE ---
for i = 1:numel(miceGFP_NE)
    id = miceGFP_NE{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    node = R.(id).(subgroup);
    SS = node;
    if isstruct(node) && isfield(node, catName) && isstruct(node.(catName))
        SS = node.(catName);
    end
    NEraw = stackIfAny(NEraw, getMatrixAnyGFP(SS,'P_NE'));
end

% --- GFP_ACh ---
for i = 1:numel(miceGFP_ACh)
    id = miceGFP_ACh{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    node = R.(id).(subgroup);
    SS = node;
    if isstruct(node) && isfield(node, catName) && isstruct(node.(catName))
        SS = node.(catName);
    end
    AChraw = stackIfAny(AChraw, getMatrixAnyGFP(SS,'P_ACh'));
end

% --- Pupil (if needed) ---
for i = 1:numel(micePupil)
    id = micePupil{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    node = R.(id).(subgroup);
    SS = node;
    if isstruct(node) && isfield(node, catName) && isstruct(node.(catName))
        SS = node.(catName);
    end
    Pupilraw = stackIfAny(Pupilraw, getMatrixAnyPupil(SS));
end
end

%% =====================================================================
%                         GENERIC COLLECT (LEGACY GRID, SEPARATE GROUPS)
% =====================================================================
function [CBV_NEraw, CBV_AChraw, NEraw, AChraw, Pupilraw] = collectGenericNested_separateGroups(R, miceCBV_NE, miceCBV_ACh, miceGFP_NE, miceGFP_ACh, micePupil, subgroup)
CBV_NEraw=[]; CBV_AChraw=[]; NEraw=[]; AChraw=[]; Pupilraw=[];

for i = 1:numel(miceCBV_NE)
    id = miceCBV_NE{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    SS = R.(id).(subgroup);
    CBV_NEraw = stackIfAny(CBV_NEraw, getMatrixAnyCBV(SS,'P_NE'));
end
for i = 1:numel(miceCBV_ACh)
    id = miceCBV_ACh{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    SS = R.(id).(subgroup);
    CBV_AChraw = stackIfAny(CBV_AChraw, getMatrixAnyCBV(SS,'P_ACh'));
end
for i = 1:numel(miceGFP_NE)
    id = miceGFP_NE{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    SS = R.(id).(subgroup);
    NEraw = stackIfAny(NEraw, getMatrixAnyGFP(SS,'P_NE'));
end
for i = 1:numel(miceGFP_ACh)
    id = miceGFP_ACh{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    SS = R.(id).(subgroup);
    AChraw = stackIfAny(AChraw, getMatrixAnyGFP(SS,'P_ACh'));
end
for i = 1:numel(micePupil)
    id = micePupil{i};
    if ~isfield(R,id) || ~isfield(R.(id),subgroup), continue; end
    SS = R.(id).(subgroup);
    Pupilraw = stackIfAny(Pupilraw, getMatrixAnyPupil(SS));
end
end

%% =====================================================================
%                         OPTO: sleep cats YY (SEPARATE GROUPS)
% =====================================================================
function [hCBVcats, hGFPcats, labs, hRect] = plotOptoCatsOnAxisMaybeYY_separateGroups(ax, R, miceCBV_NE, miceGFP_NE, catList, plotCBV, plotGFP_NE, ...
    useMedCBV, useMedGFP, medWin, yL, colRect, alphaRect, labRect)

hCBVcats = gobjects(0);
hGFPcats = gobjects(0);
labs     = {};

redShades = [
    0.85 0.10 0.10
    1    0.55 0
    0.85 0.10 0.10
];

greenShades = [
    0.53 0.3  0.62
    0.33 0.8  0.12
    0.53 0.3  0.62
];

wantBoth = plotCBV && plotGFP_NE;

didCBV = false;
didGFP = false;

for kk = 1:numel(catList)
    catName = catList{kk};

    CBV_NEraw = collectOptoSleepCategory_oneSignal(R, miceCBV_NE, catName, 'CBV', 'P_NE');
    GFP_NEraw = collectOptoSleepCategory_oneSignal(R, miceGFP_NE, catName, 'GFP', 'P_NE');

    if ~plotCBV,    CBV_NEraw = []; end
    if ~plotGFP_NE, GFP_NEraw = []; end
    if isempty(CBV_NEraw) && isempty(GFP_NEraw)
        continue
    end

    CBV_NEraw = maybeMedFilt_eventsBySamples(CBV_NEraw, useMedCBV && plotCBV,    medWin);
    GFP_NEraw = maybeMedFilt_eventsBySamples(GFP_NEraw, useMedGFP && plotGFP_NE, medWin);

    t = buildTimeVec30(CBV_NEraw, GFP_NEraw);

    [mCBV, cCBV] = meanCI(CBV_NEraw);
    [mGFP, cGFP] = meanCI(GFP_NEraw);

    idx = min(kk, size(redShades,1));
    cbvCol = redShades(idx,:);
    gfpCol = greenShades(idx,:);

    useYY_thisCat = wantBoth && ~isempty(mCBV) && ~isempty(mGFP);

    if useYY_thisCat
        % ----- CBV left -----
        yyaxis(ax,'left');
        ciPatch(ax, t, cCBV, cbvCol, 0.10);
        hL = plot(ax, t, mCBV, '-', 'LineWidth', 2, 'Color', cbvCol, 'Clipping','on');
        ylabel(ax,'CBV \DeltaF/F (%)');
        if ~isempty(yL.left), ylim(ax, yL.left); end
        didCBV = true;

        % ----- CaMKIIa right -----
        yyaxis(ax,'right');
        ciPatch(ax, t, cGFP, gfpCol, 0.08);
        hR = plot(ax, t, mGFP, '-', 'LineWidth', 2, 'Color', gfpCol, 'Clipping','on');
        ylabel(ax,'CaMKIIa \DeltaF/F (%)');
        if ~isempty(yL.right), ylim(ax, yL.right); end
        didGFP = true;

        if isgraphics(hL), hCBVcats(end+1) = hL; end %#ok<AGROW>
        if isgraphics(hR), hGFPcats(end+1) = hR; end %#ok<AGROW>
        labs{end+1} = catName; %#ok<AGROW>

    else
        % ----- SINGLE AXIS MODE -----
        if plotCBV && ~isempty(mCBV)
            ciPatch(ax, t, cCBV, cbvCol, 0.10);
            hL = plot(ax, t, mCBV, '-', 'LineWidth', 2, 'Color', cbvCol, 'Clipping','on');
            ylabel(ax,'CBV \DeltaF/F (%)');
            if ~isempty(yL.left), ylim(ax, yL.left); end
            didCBV = true;
            if isgraphics(hL), hCBVcats(end+1) = hL; end %#ok<AGROW>
            labs{end+1} = catName; %#ok<AGROW>

        elseif plotGFP_NE && ~isempty(mGFP)
            ciPatch(ax, t, cGFP, gfpCol, 0.08);
            hR = plot(ax, t, mGFP, '-', 'LineWidth', 2, 'Color', gfpCol, 'Clipping','on');
            ylabel(ax,'CaMKIIa \DeltaF/F (%)');
            if ~isempty(yL.right), ylim(ax, yL.right); end
            didGFP = true;
            if isgraphics(hR), hGFPcats(end+1) = hR; end %#ok<AGROW>
            labs{end+1} = catName; %#ok<AGROW>
        end
    end
end

if isempty(hCBVcats) && isempty(hGFPcats)
    axis(ax,'off');
    hRect = gobjects(0);
    return
end

if wantBoth && didCBV && didGFP
    yyaxis(ax,'left');  ax.YAxis(1).Color = redShades(1,:);
    yyaxis(ax,'right'); ax.YAxis(2).Color = greenShades(1,:);
    hRect = addRect_yyaxisCombined_freezeY(ax, 0, 5, colRect, alphaRect, labRect);
else
    if didCBV
        ax.YColor = redShades(1,:);
        if ~isempty(yL.left), ylim(ax, yL.left); end
    elseif didGFP
        ax.YColor = greenShades(1,:);
        if ~isempty(yL.right), ylim(ax, yL.right); end
    end
    hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, labRect);
end
end

function M = collectOptoSleepCategory_oneSignal(R, mice, catName, blockName, hemiTag)
% blockName: 'CBV' or 'GFP'
% hemiTag: 'P_NE' etc
M = [];
for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id), continue; end

    % Layout A: R.(mouse).(catName)
    if isfield(R.(id), catName) && isstruct(R.(id).(catName))
        SS = R.(id).(catName);
        if strcmpi(blockName,'CBV')
            X = getMatrixAnyCBV(SS, hemiTag);
        else
            X = getMatrixAnyGFP(SS, hemiTag);
        end
        if ~isempty(X), M = [M; X]; end %#ok<AGROW>
        continue
    end

    % Layout B: R.(mouse).(subgroup).(catName)
    fns = fieldnames(R.(id));
    for k = 1:numel(fns)
        sg = fns{k};
        node = R.(id).(sg);
        if ~isstruct(node), continue; end
        if isfield(node, catName) && isstruct(node.(catName))
            SS = node.(catName);
            if strcmpi(blockName,'CBV')
                X = getMatrixAnyCBV(SS, hemiTag);
            else
                X = getMatrixAnyGFP(SS, hemiTag);
            end
            if ~isempty(X), M = [M; X]; end %#ok<AGROW>
        end
    end
end
end

%% =====================================================================
%                         PUPIL PLOTTERS (SEPARATE GROUP)
% =====================================================================
function [hLines, labs, hRect] = plotPupilCatsOnAxis_separateGroup(ax, R, micePupil, catList, labPupil, labRect, colRect, alphaRect, yL)
hLines = gobjects(0);
labs   = {};

for kk = 1:numel(catList)
    catName = catList{kk};

    P = collectPupilSleepCategory(R, micePupil, catName);
    if isempty(P), continue; end

    t = buildTimeVec30(P);
    [mP, cP] = meanCI(P);

    h = plot(ax, t, mP, '-', 'LineWidth', 2, 'DisplayName', catName);
    thisCol = h.Color;
    ciPatch(ax, t, cP, thisCol, 0.12);

    hLines(end+1) = h; %#ok<AGROW>
    labs{end+1}   = catName; %#ok<AGROW>
end

ylabel(ax, labPupil);
if ~isempty(yL), ylim(ax, yL); end
hRect = addRect_singleAxis_freezeY(ax, 0, 5, colRect, alphaRect, labRect);

if isempty(hLines)
    axis(ax,'off');
end
end

%% =====================================================================
%                         SUBGROUP DISCOVERY + COLLECTORS (legacy)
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
order = {'PlotSummary','Raw','Mean','Std','StD','NormData','data','normData','raw'};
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
isSample1 = abs(s1 - 900) <= 6 || abs(s1 - 901) <= 6 || abs(s1 - 899) <= 6;
isSample2 = abs(s2 - 900) <= 6 || abs(s2 - 901) <= 6 || abs(s2 - 899) <= 6;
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
S = loadMatMemo_CaMKIIa(path);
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
    outDir = fullfile(rootFolder,'Figures');
    if ~exist(outDir,'dir')
        mkdir(outDir);
    end

    base = matlab.lang.makeValidName(baseName);

    savefig(f, fullfile(outDir, [base '.fig']));

    set(f,'Renderer','opengl');
    print(f, fullfile(outDir, [base '.png']), '-dpng','-r300');

    set(f,'Renderer','painters');
    print(f, fullfile(outDir, [base '.pdf']), '-dpdf','-bestfit');

    close(f);
end
end

function savePopEventStats(rootFolder, whichCat, tag, PopEventStats)
outDir = fullfile(rootFolder,'Means');
if ~exist(outDir,'dir')
    mkdir(outDir);
end
baseName = matlab.lang.makeValidName(sprintf('%s_PopulationMeanCI_%s', char(whichCat), char(tag)));
save(fullfile(outDir, [baseName '.mat']), 'PopEventStats', '-v7.3');
end

%% =====================================================================
%                         STATS + PATCH
% =====================================================================
function [mu, yCI] = meanCI(X)
if isempty(X), mu=[]; yCI=[]; return; end
X = double(X);

% Compact event caches store a 7-row summary matrix:
% mean, SD, SEM, CIlo, CIhi, N, NaN sentinel.
if isCompactSummaryMatrix_CaMKIIa(X)
    mu = X(1,:);
    yCI = X(4:5,:);
    return
end

if isvector(X), X = X(:).'; end

Neff = sum(~isnan(X),1);
mu   = mean(X,1,'omitnan');
sem  = std(X,0,1,'omitnan') ./ sqrt(max(Neff,1));

tcrit = tinv(0.975, max(Neff - 1, 1));
tcrit(Neff < 2) = NaN;

yCI = [mu - tcrit .* sem; mu + tcrit .* sem];
end

function tf = isCompactSummaryMatrix_CaMKIIa(X)
tf = isnumeric(X) && size(X,1)==7 && ~isempty(X) && all(isnan(X(7,:)));
end

function ciPatch(ax, t, yCI, colorRGB, alphaVal)
if isempty(yCI) || isempty(t), return; end
patch('Parent',ax, 'XData',[t fliplr(t)], 'YData',[yCI(1,:) fliplr(yCI(2,:))], ...
      'FaceColor',colorRGB, 'FaceAlpha',alphaVal, 'EdgeColor','none', ...
      'HitTest','off','PickableParts','none', 'Clipping','on');
end

function S = buildPopStatsStruct(P, useMedianFilterCBV, useMedianFilterGFP, medFiltWin, combineCBV, cbvCombineMode)
S = struct();

if ~isfield(P,'CBV_NE'),  P.CBV_NE  = []; end
if ~isfield(P,'CBV_ACh'), P.CBV_ACh = []; end
if ~isfield(P,'NE'),      P.NE      = []; end
if ~isfield(P,'ACh'),     P.ACh     = []; end
if ~isfield(P,'Pupil'),   P.Pupil   = []; end

% ---------------------------------------------------------------------
% Save ORIGINAL raw traces (unfiltered)
% ---------------------------------------------------------------------
CBV_NE_raw_orig  = P.CBV_NE;
CBV_ACh_raw_orig = P.CBV_ACh;
NE_raw_orig      = P.NE;
ACh_raw_orig     = P.ACh;
Pupil_raw_orig   = P.Pupil;

% ---------------------------------------------------------------------
% Apply filtering for the traces actually used in mean/CI computation
% ---------------------------------------------------------------------
CBV_NE  = maybeMedFilt_eventsBySamples(P.CBV_NE,  useMedianFilterCBV, medFiltWin);
CBV_ACh = maybeMedFilt_eventsBySamples(P.CBV_ACh, useMedianFilterCBV, medFiltWin);
NEraw   = maybeMedFilt_eventsBySamples(P.NE,      useMedianFilterGFP, medFiltWin);
AChraw  = maybeMedFilt_eventsBySamples(P.ACh,     useMedianFilterGFP, medFiltWin);
Pupil   = maybeMedFilt_eventsBySamples(P.Pupil, false, medFiltWin);

S.time = buildTimeVec30(CBV_NE, CBV_ACh, NEraw, AChraw, Pupil);

% Save settings used to generate these stats
S.settings.useMedianFilterCBV = useMedianFilterCBV;
S.settings.useMedianFilterGFP = useMedianFilterGFP;
S.settings.medFiltWin         = medFiltWin;
S.settings.combineCBV         = combineCBV;
S.settings.cbvCombineMode     = char(string(cbvCombineMode));

% =========================
% CBV_NE
% =========================
if ~isempty(CBV_NE_raw_orig)
    S.CBV_NE.raw = CBV_NE_raw_orig;      % original raw traces
end
if ~isempty(CBV_NE)
    S.CBV_NE.rawUsed = CBV_NE;           % traces actually used for stats
    S.CBV_NE.N = sum(~isnan(CBV_NE),1);  % per-timepoint N
    [mu, ci] = meanCI(CBV_NE);
    S.CBV_NE.mean = mu;
    S.CBV_NE.ci95 = ci - mu;             % row1 negative, row2 positive
end

% =========================
% CBV_ACh
% =========================
if ~isempty(CBV_ACh_raw_orig)
    S.CBV_ACh.raw = CBV_ACh_raw_orig;
end
if ~isempty(CBV_ACh)
    S.CBV_ACh.rawUsed = CBV_ACh;
    S.CBV_ACh.N = sum(~isnan(CBV_ACh),1);
    [mu, ci] = meanCI(CBV_ACh);
    S.CBV_ACh.mean = mu;
    S.CBV_ACh.ci95 = ci - mu;
end

% =========================
% Combined CBV
% =========================
if combineCBV
    Xpool_raw = [CBV_ACh_raw_orig; CBV_NE_raw_orig];
    Xpool     = [CBV_ACh; CBV_NE];

    [mPool, ciPool] = meanCI(Xpool);

    mComb = [];
    if cbvCombineMode == "meanofmeans"
        mA = []; mN = [];
        if ~isempty(CBV_ACh), [mA,~] = meanCI(CBV_ACh); end
        if ~isempty(CBV_NE),  [mN,~] = meanCI(CBV_NE);  end

        if ~isempty(mA) && ~isempty(mN)
            mComb = mean([mA; mN],1,'omitnan');
        elseif ~isempty(mA)
            mComb = mA;
        elseif ~isempty(mN)
            mComb = mN;
        end

        if isempty(mComb)
            mComb = mPool;
        end
    else
        mComb = mPool;
    end

    if ~isempty(Xpool_raw)
        S.CBV_Combined.raw = Xpool_raw;      % original pooled raw traces
    end
    if ~isempty(Xpool)
        S.CBV_Combined.rawUsed = Xpool;      % pooled traces used for stats
        S.CBV_Combined.N = sum(~isnan(Xpool),1);
        S.CBV_Combined.mean = mComb;
        S.CBV_Combined.ci95 = ciPool - mPool;
    end
end

% =========================
% GFP_NE
% =========================
if ~isempty(NE_raw_orig)
    S.GFP_NE.raw = NE_raw_orig;
end
if ~isempty(NEraw)
    S.GFP_NE.rawUsed = NEraw;
    S.GFP_NE.N = sum(~isnan(NEraw),1);
    [mu, ci] = meanCI(NEraw);
    S.GFP_NE.mean = mu;
    S.GFP_NE.ci95 = ci - mu;
end

% =========================
% GFP_ACh
% =========================
if ~isempty(ACh_raw_orig)
    S.GFP_ACh.raw = ACh_raw_orig;
end
if ~isempty(AChraw)
    S.GFP_ACh.rawUsed = AChraw;
    S.GFP_ACh.N = sum(~isnan(AChraw),1);
    [mu, ci] = meanCI(AChraw);
    S.GFP_ACh.mean = mu;
    S.GFP_ACh.ci95 = ci - mu;
end

% =========================
% Pupil
% =========================
if ~isempty(Pupil_raw_orig)
    S.Pupil.raw = Pupil_raw_orig;
end
if ~isempty(Pupil)
    S.Pupil.rawUsed = Pupil;
    S.Pupil.N = sum(~isnan(Pupil),1);
    [mu, ci] = meanCI(Pupil);
    S.Pupil.mean = mu;
    S.Pupil.ci95 = ci - mu;
end
end

%% =====================================================================
%                         PLOT FILTER HELPERS
% =====================================================================
function Xf = maybeMedFilt_eventsBySamples(X, useMedFilt, winN) %#ok<INUSD>
% Legacy helper name retained to avoid touching every plotting call.
% Median filtering has been removed. The only plot filter is a zero-phase
% 1 Hz low-pass at the known 30 Hz sampling rate.
Xf = lowpassRowsFinite_CaMKIIa(X,1,30);
end

function Xf = lowpassRowsFinite_CaMKIIa(X, cutoffHz, Fs)
if isempty(X)
    Xf = X;
    return
end

X = double(X);
Xf = X;
Wn = cutoffHz/(Fs/2);
if Wn <= 0 || Wn >= 1
    return
end

[b,a] = butter(4,Wn,'low');
minLen = 3*max(numel(a),numel(b));

for rr = 1:size(X,1)
    x = X(rr,:);
    good = isfinite(x);
    if ~any(good), continue; end

    d = diff([false good false]);
    starts = find(d==1);
    stops  = find(d==-1)-1;

    for kk = 1:numel(starts)
        ii = starts(kk):stops(kk);
        if numel(ii) <= minLen
            continue
        end
        Xf(rr,ii) = filtfilt(b,a,x(ii));
    end
end
end

%% =====================================================================
%                         EXISTING PUPIL COLLECTOR (unchanged)
% =====================================================================
function P = collectPupilSleepCategory(R, mice, catName)
P = [];
for i = 1:numel(mice)
    id = mice{i};
    if ~isfield(R,id), continue; end

    if isfield(R.(id), catName) && isstruct(R.(id).(catName))
        SS = R.(id).(catName);
        Mp = getMatrixAnyPupil(SS);
        if ~isempty(Mp), P = [P; Mp]; end %#ok<AGROW>
        continue
    end

    fns = fieldnames(R.(id));
    for k = 1:numel(fns)
        sg = fns{k};
        node = R.(id).(sg);
        if ~isstruct(node), continue; end
        if isfield(node, catName) && isstruct(node.(catName))
            SS = node.(catName);
            Mp = getMatrixAnyPupil(SS);
            if ~isempty(Mp), P = [P; Mp]; end %#ok<AGROW>
        end
    end
end
end


function fileName = pickEventCacheFile_CaMKIIa(inputRoot,baseName,dataVersion)
compactFile = fullfile(inputRoot,[baseName '_compact.mat']);
fullFile    = fullfile(inputRoot,[baseName '_full.mat']);

if dataVersion == "full"
    preferred = fullFile;
    fallback  = compactFile;
else
    preferred = compactFile;
    fallback  = fullFile;
end

if isfile(preferred)
    fileName = preferred;
elseif isfile(fallback)
    fileName = fallback;
else
    fileName = preferred;
end
end

function S = loadMatMemo_CaMKIIa(path)
% Session memo for event cache files: the QC loops call the plotting function
% dozens of times with the same files. Entries are keyed on path + size + date,
% so a rewritten cache is always re-read. Only the 3 most recent files are kept.
persistent keys vals
if isempty(keys), keys = {}; vals = {}; end
d = dir(path);
key = sprintf('%s|%d|%.8f',path,d(1).bytes,d(1).datenum);
idx = find(strcmp(keys,key),1);
if ~isempty(idx)
    S = vals{idx};
    return
end
S = load(path);
keys{end+1} = key; vals{end+1} = S;
if numel(keys) > 3
    keys(1) = []; vals(1) = [];
end
end
