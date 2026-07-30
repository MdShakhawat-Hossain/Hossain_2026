function Plot_Events_SleepState(whichCat, animalIDs, varargin)
% Plot_Events_SleepState — plotting for stim|whisk|movement|opto|optopupil
% Sleep-state subgroup plotting (AWK/NREM/REM/AR/NoAR) for stim/opto.
%
% Key options:
%   'sleepCat' : (default 'All')
%       Stim:   'All' or 'AWK'|'NREM'|'REM'|'AR'|'NoAR' or 'ALL5'
%       Opto:   'All' -> uses 'AllOptostim' internally, or 'AWK'|'NREM'|'REM'|'AR'|'NoAR' or 'ALL5'
%   'useLPF'   : true/false (LPF events before plotting)
%   'saveFigs' : 'y'/'n'
%
% NOTE: Robust fix for yyaxis rectangles:
% - DOES NOT use uistack (avoids "Children may only be set..." error)

%% -------------------- args --------------------
if nargin < 2, error('Usage: Plot_Events_SleepState(whichCat, animalIDsCell, ...)'); end

p = inputParser;
addParameter(p,'legendMode','NEACh',@(s)ischar(s)||isstring(s));
addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));
addParameter(p,'useLPF',true,@(x)islogical(x) || isnumeric(x) || ischar(x) || isstring(x));

% Sleep subgroup selector
addParameter(p,'sleepCat','All',@(s)ischar(s)||isstring(s));

% User-definable legend labels (data traces)
addParameter(p,'labelCBVLH','CBV LH',@(s)ischar(s)||isstring(s));
addParameter(p,'labelCBVRH','CBV RH',@(s)ischar(s)||isstring(s));
addParameter(p,'labelNE','NE',@(s)ischar(s)||isstring(s));
addParameter(p,'labelACh','ACh',@(s)ischar(s)||isstring(s));

% Rectangle legend labels (event windows)
addParameter(p,'labelStim','Stimulation',@(s)ischar(s)||isstring(s));
addParameter(p,'labelWhisk','Whisk',@(s)ischar(s)||isstring(s));
addParameter(p,'labelMovement','Movement',@(s)ischar(s)||isstring(s));
addParameter(p,'labelOptoStim','OptoStim',@(s)ischar(s)||isstring(s));

% Legend token size
addParameter(p,'legendItemTokenSize',[10 10],@(x)isnumeric(x) && numel(x)==2);

parse(p,varargin{:});

legendMode = upper(string(p.Results.legendMode));
saveFigs   = char(p.Results.saveFigs);
sleepCat   = upper(string(p.Results.sleepCat));

% normalize useLPF to logical
useLPF = p.Results.useLPF;
if ischar(useLPF) || isstring(useLPF)
    useLPF = any(strcmpi(string(useLPF), ["y","yes","true","1","on"]));
else
    useLPF = logical(useLPF);
end

% Labels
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

labStimRect     = char(p.Results.labelStim);
labWhiskRect    = char(p.Results.labelWhisk);
labMoveRect     = char(p.Results.labelMovement);
labOptoStimRect = char(p.Results.labelOptoStim);

legendItemTokenSize = p.Results.legendItemTokenSize;

whichCat  = lower(string(whichCat));
animalIDs = cellstr(string(animalIDs));
rootFolder = pwd;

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

        if sleepCat == "ALL5"
            cats = ["AWK","NREM","REM","AR","NOAR"];
            for cc = 1:numel(cats)
                plotStimOneCat(R, mice, cats(cc));
            end
            return
        end

        plotStimOneCat(R, mice, sleepCat);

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
        sg_2to5 = findBestSubgroup(subgroups, ["2-5","2to5","2_5","2 5","mid","5s"], ["0-2","0to2","0_2","10","long","5-10"]);
        sg_gt5  = findBestSubgroup(subgroups, ["5","5+","gt5","greater","long","over5","5s+"], ["0-2","2-5","0to2","2to5","2_5"]);

        f = figure('Color','w','Position',[100 100 700 900]);
        tlo = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, 'Volitional whisking evoked response.');

        ax1 = nexttile(tlo); hold(ax1,'on');
        P1 = pullSubgroupToPanel(R, mice, sg_0to2);
        h1 = plotPanelSingleAxis(ax1, P1, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, useLPF, labCBVLH, labCBVRH);
        title(ax1,'0 to 2s whisk');
        xlim(ax1,[-5 15]); axis(ax1,'square');
        xlabel(ax1,'Time (s)'); ylabel(ax1,'\DeltaF/F (%)');
        hRect1 = addRect_singleAxis_freezeY(ax1, 0, 2, colRect, alphaRect, labWhiskRect);
        addLegendWithRect(ax1, h1, hRect1, labCBVLH, labCBVRH, labNE, labACh, labWhiskRect, legendItemTokenSize);

        ax2 = nexttile(tlo); hold(ax2,'on');
        P2 = pullSubgroupToPanel(R, mice, sg_2to5);
        plotPanelSingleAxis(ax2, P2, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, useLPF, labCBVLH, labCBVRH);
        title(ax2,'2 to 5s whisk');
        xlim(ax2,[-5 15]); axis(ax2,'square');
        xlabel(ax2,'Time (s)'); ylabel(ax2,'\DeltaF/F (%)');
        addRect_singleAxis_freezeY(ax2, 0, 5, colRect, alphaRect, labWhiskRect);

        ax3 = nexttile(tlo); hold(ax3,'on');
        P3 = pullSubgroupToPanel(R, mice, sg_gt5);
        plotPanelSingleAxis(ax3, P3, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, useLPF, labCBVLH, labCBVRH);
        title(ax3,'Whisking longer than 5s');
        xlim(ax3,[-5 15]); axis(ax3,'square');
        xlabel(ax3,'Time (s)'); ylabel(ax3,'\DeltaF/F (%)');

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
        sg_2to5  = findBestSubgroup(subgroups, ["2-5","2to5","2_5","2 5","short","5s"], ["10","gt10","5-10","5to10"]);
        sg_5to10 = findBestSubgroup(subgroups, ["5-10","5to10","5_10","5 10","mid","10s"], ["2-5","2to5","10","gt10"]);

        f = figure('Color','w','Position',[100 100 700 900]);
        tlo = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
        sgtitle(tlo, 'Volitional movement evoked response.');

        ax1 = nexttile(tlo); hold(ax1,'on');
        P1 = pullSubgroupToPanel(R, mice, sg_gt10);
        plotPanelSingleAxis(ax1, P1, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, useLPF, labCBVLH, labCBVRH);
        title(ax1,'Movement longer than 10s');
        xlim(ax1,[-5 15]); axis(ax1,'square');
        xlabel(ax1,'Time (s)'); ylabel(ax1,'\DeltaF/F (%)');

        ax2 = nexttile(tlo); hold(ax2,'on');
        P2 = pullSubgroupToPanel(R, mice, sg_2to5);
        h2 = plotPanelSingleAxis(ax2, P2, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, useLPF, labCBVLH, labCBVRH);
        title(ax2,'Movement between 2 to 5s');
        xlim(ax2,[-5 15]); axis(ax2,'square');
        xlabel(ax2,'Time (s)'); ylabel(ax2,'\DeltaF/F (%)');
        hRect2 = addRect_singleAxis_freezeY(ax2, 0, 5, colRect, alphaRect, labMoveRect);
        addLegendWithRect(ax2, h2, hRect2, labCBVLH, labCBVRH, labNE, labACh, labMoveRect, legendItemTokenSize);

        ax3 = nexttile(tlo); hold(ax3,'on');
        P3 = pullSubgroupToPanel(R, mice, sg_5to10);
        plotPanelSingleAxis(ax3, P3, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, useLPF, labCBVLH, labCBVRH);
        title(ax3,'Movement 5 to 10s');
        xlim(ax3,[-5 15]); axis(ax3,'square');
        xlabel(ax3,'Time (s)'); ylabel(ax3,'\DeltaF/F (%)');
        addRect_singleAxis_freezeY(ax3, 0, 10, colRect, alphaRect, labMoveRect);

        maybeSaveAndClose(f, saveFigs, rootFolder, sprintf('Movement_3bins_%s', strjoin(mice,'_')));

    case "opto"
        resFile='OptoStim_results.mat'; resVar='OptoStim_results'; ttl='OptoStim';
        [ok,R] = loadResults(fullfile(rootFolder,resFile), resVar);
        if ~ok, return; end
        mice = intersect(animalIDs, fieldnames(R));
        if isempty(mice), warning('No requested animals found in %s.', resVar); return; end

        if sleepCat == "ALL5"
            cats = ["AWK","NREM","REM","AR","NOAR"];
            for cc = 1:numel(cats)
                plotOptoGeneric(R, mice, cats(cc), ttl, false);
            end
            return
        end
        plotOptoGeneric(R, mice, sleepCat, ttl, false);

    case "optopupil"
        resFile='OptoStim_results.mat'; resVar='OptoStim_results'; ttl='OptoPupil';
        [ok,R] = loadResults(fullfile(rootFolder,resFile), resVar);
        if ~ok, return; end
        mice = intersect(animalIDs, fieldnames(R));
        if isempty(mice), warning('No requested animals found in %s.', resVar); return; end

        if sleepCat == "ALL5"
            cats = ["AWK","NREM","REM","AR","NOAR"];
            for cc = 1:numel(cats)
                plotOptoGeneric(R, mice, cats(cc), ttl, true);
            end
            return
        end
        plotOptoGeneric(R, mice, sleepCat, ttl, true);

    otherwise
        error('whichCat must be: stim | whisk | movement | opto | optopupil');
end

%% ===================== nested plotters =====================
    function plotStimOneCat(Rstim, miceLocal, catName)
        catName = upper(string(catName));
        D = buildStim_IpsiContra_nested_sleep(Rstim, miceLocal, catName);

        f = figure('Color','w','Position',[100 100 700 900]);
        tlo = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');

        if catName == "ALL"
            st = "All events";
        else
            st = char(catName);
        end
        sgtitle(tlo, sprintf('Sensory stimulus evoked response — %s', st));

        ax1 = nexttile(tlo); hold(ax1,'on');
        h1 = plotPanelSingleAxis(ax1, D.Ipsi, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, useLPF, labCBVLH, labCBVRH);
        title(ax1,'Ipsilateral Stimulation');
        xlim(ax1,[-5 15]); axis(ax1,'square');
        xlabel(ax1,'Time (s)'); ylabel(ax1,'\DeltaF/F (%)');
        hRect1 = addRect_singleAxis_freezeY(ax1, 0, 1, colRect, alphaRect, labStimRect);
        addLegendWithRect(ax1, h1, hRect1, labCBVLH, labCBVRH, labNE, labACh, labStimRect, legendItemTokenSize);

        ax2 = nexttile(tlo); hold(ax2,'on');
        plotPanelSingleAxis(ax2, D.Contra, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, useLPF, labCBVLH, labCBVRH);
        title(ax2,'Contralateral Stimulation');
        xlim(ax2,[-5 15]); axis(ax2,'square');
        xlabel(ax2,'Time (s)'); ylabel(ax2,'\DeltaF/F (%)');
        addRect_singleAxis_freezeY(ax2, 0, 1, colRect, alphaRect, labStimRect);

        ax3 = nexttile(tlo); hold(ax3,'on');
        plotPanelSingleAxis(ax3, D.Auditory, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, useLPF, labCBVLH, labCBVRH);
        title(ax3,'Auditory Control Stimulation');
        xlim(ax3,[-5 15]); axis(ax3,'square');
        xlabel(ax3,'Time (s)'); ylabel(ax3,'\DeltaF/F (%)');
        addRect_singleAxis_freezeY(ax3, 0, 1, colRect, alphaRect, labStimRect);

        baseTag = sprintf('Stim_3panel_%s_%s', char(catName), strjoin(miceLocal,'_'));
        maybeSaveAndClose(f, saveFigs, rootFolder, baseTag);
    end

    function plotOptoGeneric(Rop, miceLocal, catName, ttlLocal, wantPupil)
        catName = upper(string(catName));

        if catName == "ALL"
            subgroup = "AllOptostim";
        else
            subgroup = catName;
        end

        if wantPupil
            [CBV_NEraw, CBV_AChraw, ~, ~, Pupilraw] = collectGenericNested(Rop, miceLocal, char(subgroup));
            NEraw = [];
        else
            [CBV_NEraw, ~, NEraw, ~, ~] = collectGenericNested(Rop, miceLocal, char(subgroup));
            CBV_AChraw = [];
            Pupilraw   = [];
        end

        if isempty(CBV_NEraw) && isempty(CBV_AChraw) && isempty(NEraw) && isempty(Pupilraw)
            warning('[%s] Opto subgroup "%s" has no data for requested mice.', ttlLocal, subgroup);
            return
        end

        f = figure('Color','w','Position',[100 100 700 500]);
        ax = axes(f); hold(ax,'on');

        FsPlot = 30;
        CBV_NEraw  = maybeLPF_eventsBySamples(CBV_NEraw,  FsPlot, useLPF);
        CBV_AChraw = maybeLPF_eventsBySamples(CBV_AChraw, FsPlot, useLPF);
        NEraw      = maybeLPF_eventsBySamples(NEraw,      FsPlot, useLPF);
        Pupilraw   = maybeLPF_eventsBySamples(Pupilraw,   FsPlot, useLPF);

        t = buildTimeVec30(CBV_NEraw, CBV_AChraw, NEraw, Pupilraw);

        if wantPupil
            [mCBV_NE,  cCBV_NE ] = meanCI(CBV_NEraw);
            [mCBV_ACh, cCBV_ACh] = meanCI(CBV_AChraw);
            [mPupil,   cPupil  ] = meanCI(Pupilraw);

            yyaxis(ax,'left');
            hCBV_LH=[]; hCBV_RH=[];
            if ~isempty(mCBV_NE)
                ciPatch(ax, t, cCBV_NE, colCBV_RH, 0.20);
                hCBV_RH = plot(ax, t, mCBV_NE, '-', 'LineWidth',2, 'Color', colCBV_RH, 'Clipping','on');
            end
            if ~isempty(mCBV_ACh)
                ciPatch(ax, t, cCBV_ACh, colCBV_LH, 0.20);
                hCBV_LH = plot(ax, t, mCBV_ACh, '-', 'LineWidth',2, 'Color', colCBV_LH, 'Clipping','on');
            end
            ylabel(ax,'\DeltaF/F (%) CBV'); ax.YAxis(1).Color = colCBV_RH;

            yyaxis(ax,'right');
            hPupil=[];
            if ~isempty(mPupil)
                ciPatch(ax, t, cPupil, colPupil, 0.12);
                hPupil = plot(ax, t, mPupil, '-', 'LineWidth',2, 'Color', colPupil, 'Clipping','on');
            end
            ylabel(ax,'Pupil (zDiameter)'); ax.YAxis(2).Color = colPupil;

            title(ax, sprintf('%s — %s', ttlLocal, char(subgroup)), 'Interpreter','none');
            box(ax,'off'); xlim(ax,[-5 15]); axis(ax,'square'); xlabel(ax,'Time (s)');

            hRect = addRect_yyaxisCombined_freezeY(ax, 0, 5, colRect, alphaRect, labOptoStimRect);

            hs = [hCBV_LH, hCBV_RH, hPupil, hRect];
            labs = {labCBVLH, labCBVRH, 'Pupil (zD)', labOptoStimRect};
            keep = arrayfun(@(h) ~isempty(h) && isgraphics(h), hs);
            hs = hs(keep); labs = labs(keep);
            if ~isempty(hs)
                L = legend(ax, hs, labs, 'Location','northeast'); set(L,'Box','off'); setLegendTokenSize(L, legendItemTokenSize);
            end
        else
            [mCBV_NE, cCBV_NE] = meanCI(CBV_NEraw);
            [mNE,     cNE    ] = meanCI(NEraw);

            yyaxis(ax,'left');
            hCBV=[];
            if ~isempty(mCBV_NE)
                ciPatch(ax, t, cCBV_NE, colCBV_RH, 0.20);
                hCBV = plot(ax, t, mCBV_NE, '-', 'LineWidth',2, 'Color', colCBV_RH, 'Clipping','on');
            end
            ylabel(ax,'\DeltaF/F (%) CBV'); ax.YAxis(1).Color = colCBV_RH;

            yyaxis(ax,'right');
            hNE=[];
            if ~isempty(mNE)
                ciPatch(ax, t, cNE, colNE, 0.15);
                hNE = plot(ax, t, mNE, '-', 'LineWidth',2, 'Color', colNE, 'Clipping','on');
            end
            ylabel(ax,'\DeltaF/F (%) GFP'); ax.YAxis(2).Color = colNE;

            title(ax, sprintf('%s — %s', ttlLocal, char(subgroup)), 'Interpreter','none');
            box(ax,'off'); xlim(ax,[-5 15]); axis(ax,'square'); xlabel(ax,'Time (s)');

            hRect = addRect_yyaxisCombined_freezeY(ax, 0, 5, colRect, alphaRect, labOptoStimRect);

            hs = [hCBV, hNE, hRect];
            labs = {labCBVRH, labNE, labOptoStimRect};
            keep = arrayfun(@(h) ~isempty(h) && isgraphics(h), hs);
            hs = hs(keep); labs = labs(keep);
            if ~isempty(hs)
                L = legend(ax, hs, labs, 'Location','northeast'); set(L,'Box','off'); setLegendTokenSize(L, legendItemTokenSize);
            end
        end

        baseTag = sprintf('%s_%s_%s', ttlLocal, char(subgroup), strjoin(miceLocal,'_'));
        maybeSaveAndClose(f, saveFigs, rootFolder, baseTag);
    end

end % end main function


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

% No uistack here; ensure patch is created before freezing limits.
ylim(ax, yl);
ax.YLimMode = 'manual';
end

function hRect = addRect_yyaxisCombined_freezeY(ax, x0, x1, faceRGB, alphaVal, dispName)
% Robust yyaxis rectangle: NO uistack (prevents "Children may only be set..." error)

yyaxis(ax,'left');  ylL = ylim(ax);
yyaxis(ax,'right'); ylR = ylim(ax);

ymin = min(ylL(1), ylR(1));
ymax = max(ylL(2), ylR(2));

yyaxis(ax,'left');
hRect = patch('Parent',ax, ...
    'XData',[x0 x1 x1 x0], 'YData',[ymin ymin ymax ymax], ...
    'FaceColor',faceRGB, 'FaceAlpha',alphaVal, 'EdgeColor','none', ...
    'HitTest','off','PickableParts','none', 'Clipping','on', ...
    'DisplayName',dispName);

% Try (safe) child reordering; if MATLAB disallows, ignore silently.
try
    ch = ax.Children;
    idx = find(ch == hRect, 1, 'first');
    if ~isempty(idx)
        ch(idx) = [];
        ax.Children = [ch; hRect]; % put patch last (background in many versions)
    end
catch
end

% Freeze both sides to their existing limits
ax.YAxis(1).Limits = ylL;
ax.YAxis(2).Limits = ylR;
end


%% =====================================================================
%                         PANEL PLOTTING (SINGLE AXIS)
% =====================================================================
function h = plotPanelSingleAxis(ax, P, colCBV_LH, colCBV_RH, colNE, colACh, labNE, labACh, useLPF, labCBVLH, labCBVRH)
h = struct('CBV_LH',[],'CBV_RH',[],'NE',[],'ACh',[]);
if isempty(P) || (~isfield(P,'CBV_ACh') && ~isfield(P,'CBV_NE') && ~isfield(P,'NE') && ~isfield(P,'ACh'))
    axis(ax,'off');
    return
end
if ~isfield(P,'CBV_ACh'), P.CBV_ACh=[]; end
if ~isfield(P,'CBV_NE'),  P.CBV_NE=[];  end
if ~isfield(P,'NE'),      P.NE=[];      end
if ~isfield(P,'ACh'),     P.ACh=[];     end

FsPlot = 30;
CBV_NE  = maybeLPF_eventsBySamples(P.CBV_NE,  FsPlot, useLPF);
CBV_ACh = maybeLPF_eventsBySamples(P.CBV_ACh, FsPlot, useLPF);
NEraw   = maybeLPF_eventsBySamples(P.NE,      FsPlot, useLPF);
AChraw  = maybeLPF_eventsBySamples(P.ACh,     FsPlot, useLPF);

t = buildTimeVec30(CBV_NE, CBV_ACh, NEraw, AChraw);

[mCBV_ACh, cCBV_ACh] = meanCI(CBV_ACh);
[mCBV_NE,  cCBV_NE ] = meanCI(CBV_NE);
[mNE,      cNE     ] = meanCI(NEraw);
[mACh,     cACh    ] = meanCI(AChraw);

if ~isempty(mCBV_ACh), ciPatch(ax,t,cCBV_ACh,colCBV_LH,0.20); end
if ~isempty(mCBV_NE),  ciPatch(ax,t,cCBV_NE, colCBV_RH,0.20); end
if ~isempty(mNE),      ciPatch(ax,t,cNE,     colNE,     0.15); end
if ~isempty(mACh),     ciPatch(ax,t,cACh,    colACh,    0.15); end

if ~isempty(mCBV_ACh), h.CBV_LH = plot(ax,t,mCBV_ACh,'-','LineWidth',2,'Color',colCBV_LH,'Clipping','on','DisplayName',labCBVLH); end
if ~isempty(mCBV_NE),  h.CBV_RH = plot(ax,t,mCBV_NE, '-','LineWidth',2,'Color',colCBV_RH,'Clipping','on','DisplayName',labCBVRH); end
if ~isempty(mNE),      h.NE     = plot(ax,t,mNE,     '-','LineWidth',2,'Color',colNE,    'Clipping','on','DisplayName',labNE);      end
if ~isempty(mACh),     h.ACh    = plot(ax,t,mACh,    '-','LineWidth',2,'Color',colACh,   'Clipping','on','DisplayName',labACh);     end
end


%% =====================================================================
%                         STIM HELPERS (sleep subgroups)
% =====================================================================
function D = buildStim_IpsiContra_nested_sleep(R, mice, sleepCat)
D.Ipsi     = struct('CBV_ACh',[],'CBV_NE',[],'NE',[],'ACh',[]);
D.Contra   = D.Ipsi;
D.Auditory = D.Ipsi;

sleepCat = upper(string(sleepCat));

for i = 1:numel(mice)
    id = mice{i};
    [CBV_ACh_i, CBV_NE_i, NE_i, ACh_i] = collectStimOneSide_sleep(R, id, 'LPadSol','RPadSol', sleepCat);
    D.Ipsi.CBV_ACh = [D.Ipsi.CBV_ACh; CBV_ACh_i];
    D.Ipsi.CBV_NE  = [D.Ipsi.CBV_NE;  CBV_NE_i ];
    D.Ipsi.NE      = [D.Ipsi.NE;      NE_i      ];
    D.Ipsi.ACh     = [D.Ipsi.ACh;     ACh_i     ];

    [CBV_ACh_c, CBV_NE_c, NE_c, ACh_c] = collectStimOneSide_sleep(R, id, 'RPadSol','LPadSol', sleepCat);
    D.Contra.CBV_ACh = [D.Contra.CBV_ACh; CBV_ACh_c];
    D.Contra.CBV_NE  = [D.Contra.CBV_NE;  CBV_NE_c ];
    D.Contra.NE      = [D.Contra.NE;      NE_c      ];
    D.Contra.ACh     = [D.Contra.ACh;     ACh_c     ];

    if isfield(R,id) && isfield(R.(id),'AudSol')
        [CBV_ACh_a, CBV_NE_a, NE_a, ACh_a] = pullSolenoidBySleepCat(R.(id).AudSol, sleepCat);
        D.Auditory.CBV_ACh = [D.Auditory.CBV_ACh; CBV_ACh_a];
        D.Auditory.CBV_NE  = [D.Auditory.CBV_NE;  CBV_NE_a ];
        D.Auditory.NE      = [D.Auditory.NE;      NE_a      ];
        D.Auditory.ACh     = [D.Auditory.ACh;     ACh_a     ];
    end
end
end

function [CBV_ACh, CBV_NE, NEraw, AChraw] = collectStimOneSide_sleep(R, id, solACh, solNE, sleepCat)
CBV_ACh=[]; CBV_NE=[]; NEraw=[]; AChraw=[];
if ~isfield(R,id), return; end
if isfield(R.(id), solACh)
    [CBV_ACh_side, ~, ~, ACh_side] = pullSolenoidBySleepCat(R.(id).(solACh), sleepCat);
    CBV_ACh = [CBV_ACh; CBV_ACh_side];
    AChraw  = [AChraw;  ACh_side   ];
end
if isfield(R.(id), solNE)
    [~, CBV_NE_side, NE_side, ~] = pullSolenoidBySleepCat(R.(id).(solNE), sleepCat);
    CBV_NE = [CBV_NE; CBV_NE_side];
    NEraw  = [NEraw;  NE_side    ];
end
end

function [CBV_ACh, CBV_NE, NEraw, AChraw] = pullSolenoidBySleepCat(Ssol, sleepCat)
CBV_ACh=[]; CBV_NE=[]; NEraw=[]; AChraw=[];
sg = chooseSubgroupSleep(Ssol, sleepCat);
if sg == "", return; end
SS = Ssol.(sg);
CBV_ACh = getMatrixAnyCBV(SS,'P_ACh');
CBV_NE  = getMatrixAnyCBV(SS,'P_NE');
NEraw   = getMatrixAnyGFP(SS,'P_NE');
AChraw  = getMatrixAnyGFP(SS,'P_ACh');
end

function sg = chooseSubgroupSleep(Ssol, sleepCat)
if ~isstruct(Ssol), sg=""; return; end
fns = string(fieldnames(Ssol));
sleepCat = upper(string(sleepCat));

if sleepCat ~= "ALL"
    idx = find(strcmpi(fns, sleepCat), 1, 'first');
    if ~isempty(idx), sg = fns(idx); return; end
end

idx = find(strcmpi(fns,'All'),1,'first');
if ~isempty(idx), sg = fns(idx); return; end

for k = 1:numel(fns)
    name = fns(k);
    if any(strcmpi(name, ["meta","params","info","notes"])), continue; end
    if isstruct(Ssol.(name)) && hasAnyLeafDeep(Ssol.(name))
        sg = name; return;
    end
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
M = tryLeaves(getfield_safe(S, {'CBV', hemiTag})); if ~isempty(M), return; end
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
M = tryLeaves(getfield_safe(S, {'GFP', hemiTag})); if ~isempty(M), return; end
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
    pth = path{i};
    if ~isfield(node, pth), node = []; return; end
    node = node.(pth);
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
    set(f,'Renderer','opengl');
    base = matlab.lang.makeValidName(baseName);
    savefig(f, fullfile(outDir, [base '.fig']));
    print(f, fullfile(outDir, [base '.pdf']), '-dpdf','-bestfit','-painters');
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
%                         LPF HELPERS
% =====================================================================
function Xf = maybeLPF_eventsBySamples(X, Fs, useLPF)
if isempty(X) || ~useLPF
    Xf = X;
    return
end
X = double(X);
[b,a] = butter(3, 1/(Fs/2), 'low');
Xf = X;
for r = 1:size(X,1)
    xr = X(r,:);
    if any(isnan(xr))
        Xf(r,:) = filtfiltFiniteSegments(xr, b, a);
    else
        Xf(r,:) = filtfilt(b, a, xr);
    end
end
end

function y = filtfiltFiniteSegments(x, b, a)
y = x;
good = isfinite(x);
if ~any(good), return; end
d = diff([false good false]);
starts = find(d==1);
ends   = find(d==-1)-1;
for k = 1:numel(starts)
    idx = starts(k):ends(k);
    if numel(idx) < 8, continue; end
    y(idx) = filtfilt(b, a, x(idx));
end
end
