function [AnalysisResults] = AnalyzeOptoStimEvokedResponses_GRABNE_Activity(animalID,rootFolder,AnalysisResults,firstHrs,saveFigs)
% Simple opto-stim analysis for EventData with:
%   - per-event metadata (fileIDs, eventTime)
%   - per-file trial data in node.data (either cell array OR numeric array)
% Steps:
%   1) Select OptoStim events on CBV.P_NE.stim (base stream)
%   2) Build selected-trial matrices for each signal by walking files
%   3) Keep only events inside ManualTimes (curated windows)
%   4) Classify pre/post activity (2-of-3: whisk bins, force bins, pupil)
%   5) Save Raw/Mean/Std for All/PreActive/PreInactive/PostActive/PostInactive/Caused/NoChange
%
% All numerical arrays are coerced to double.

%% -------- Locate & load --------
if firstHrs == "false"
    dataLocation = fullfile(rootFolder, animalID, 'CombinedImaging');
else
    dataLocation = fullfile(rootFolder, animalID, 'FirstHours');
end
cd(dataLocation)

load(dir('*_EventData.mat').name, '-mat');
load(dir('*_RestingBaselines.mat').name, '-mat');  %#ok<NASGU> (not used here)
manualTimesFile = [animalID '_ManualBaselineTimes_ONLY.mat'];
if ~isfile(manualTimesFile)
    error('Missing %s (needed for manual keep windows).', manualTimesFile);
end
S = load(manualTimesFile,'ManualTimes');
ManualTimes = S.ManualTimes;

%% -------- Criteria (OptoStim on base stream) --------
StimCriteriaO.Value = {'OptoStim'};
StimCriteriaO.Fieldname = {'solenoidName'};
StimCriteriaO.Comparison = {'equal'};

baseNode = EventData.CBV.P_NE.stim;

% Build mask directly from per-event solenoidName (length == numel(eventTime))
stimMask = local_equal_mask_(baseNode, StimCriteriaO);
stimMask = local_fit_mask(stimMask, numel(baseNode.eventTime)); % guard length

selIdx      = find(stimMask);
fileIDs_sel = baseNode.fileIDs(selIdx);
times_sel   = double(baseNode.eventTime(selIdx));

% per-file run-length sequence for selected events (order preserved)
seq = local_event_counts_by_file(fileIDs_sel);
% sampling & epoch (assume constant Fs)
sr_cell = baseNode.samplingRate;
if iscell(sr_cell)
    Fs = double(sr_cell{1});
else
    Fs = double(sr_cell);
end
if numel(Fs)>1, Fs = Fs(1); end
if isempty(Fs) || ~isfinite(Fs) || Fs <= 0, Fs = 30; end
epoch  = baseNode.epoch;
offset = double(epoch.offset);
if isempty(offset) || ~isfinite(offset), offset = 5; end

%% -------- Stack trials (walk files; average channels if present) --------
NEcbv_all   = local_stack_by_filewalk_simple(EventData.CBV.P_NE.stim,   seq, Fs, epoch);
AChcbv_all  = local_stack_by_filewalk_simple(EventData.CBV.P_ACh.stim,  seq, Fs, epoch);
NEgfp_all   = local_stack_by_filewalk_simple(EventData.GFP.P_NE.stim,   seq, Fs, epoch);
AChgfp_all  = local_stack_by_filewalk_simple(EventData.GFP.P_ACh.stim,  seq, Fs, epoch);

NEisos_all  = [];
if isfield(EventData,'Isos') && isfield(EventData.Isos,'P_NE') && isfield(EventData.Isos.P_NE,'stim')
    NEisos_all = local_stack_by_filewalk_simple(EventData.Isos.P_NE.stim,  seq, Fs, epoch);
end
AChisos_all = [];
if isfield(EventData,'Isos') && isfield(EventData.Isos,'P_ACh') && isfield(EventData.Isos.P_ACh,'stim')
    AChisos_all = local_stack_by_filewalk_simple(EventData.Isos.P_ACh.stim, seq, Fs, epoch);
end

EMG_all = [];
if isfield(EventData,'EMG')
    if isfield(EventData.EMG,'emg') && isfield(EventData.EMG.emg,'stim')
        EMG_all = local_stack_by_filewalk_simple(EventData.EMG.emg.stim,       seq, Fs, epoch);
    elseif isfield(EventData.EMG,'emgSignal') && isfield(EventData.EMG.emgSignal,'stim')
        EMG_all = local_stack_by_filewalk_simple(EventData.EMG.emgSignal.stim, seq, Fs, epoch);
    end
end

pupil_all = local_stack_by_filewalk_simple(EventData.Pupil.zDiameter.stim, seq, Fs, epoch);
whisk_all = local_stack_by_filewalk_simple(EventData.whiskerAngle.stim,    seq, Fs, epoch);
force_all = local_stack_by_filewalk_simple(EventData.forceSensor.stim,     seq, Fs, epoch);

% time vector (double)
W = size(NEcbv_all,2);
timeVector = ((0:W-1)/Fs) - offset;

%% -------- Manual keep (tiny & simple) --------
keepMask = keepMask_ManualTimes(fileIDs_sel, times_sel, ManualTimes);

% apply keep
NEcbv  = NE_keep(NEcbv_all,  keepMask);
AChcbv = NE_keep(AChcbv_all, keepMask);
NEgfp  = NE_keep(NEgfp_all,  keepMask);
AChgfp = NE_keep(AChgfp_all, keepMask);
NEisos = NE_keep(NEisos_all, keepMask);
AChisos= NE_keep(AChisos_all,keepMask);
EMG    = NE_keep(EMG_all,    keepMask);
pupil  = NE_keep(pupil_all,  keepMask);
whisk  = NE_keep(whisk_all,  keepMask);
force  = NE_keep(force_all,  keepMask);

finalFiles = fileIDs_sel(keepMask);
finalTimes = times_sel(keepMask);

%% -------- Baseline ([-offset, 0)) --------
preBase = (timeVector >= -offset) & (timeVector < 0);
NEcbv  = local_baseline(NEcbv,  preBase);
AChcbv = local_baseline(AChcbv, preBase);
NEgfp  = local_baseline(NEgfp,  preBase);
AChgfp = local_baseline(AChgfp, preBase);
if ~isempty(NEisos),  NEisos  = local_baseline(NEisos,  preBase); end
if ~isempty(AChisos), AChisos = local_baseline(AChisos, preBase); end
if ~isempty(EMG),     EMG     = local_baseline(EMG,     preBase); end
pupil  = local_baseline(pupil, preBase);
whisk  = local_baseline(whisk, preBase);
force  = local_baseline(force, preBase);

%% -------- Activity classification (2-of-3 rule) --------
preMask  = timeVector >= -5  & timeVector <= -0.5;
postMask = timeVector >= 0.5 & timeVector <= 5;

% pupil threshold from all trials' pre window
if isempty(pupil)
    pupilThr = 0;
else
    pupil_pre_all = pupil(:, preMask);
    pupilThr = mean(pupil_pre_all(:), 'omitnan') + 0.25*std(pupil_pre_all(:), 0, 'omitnan');
end

% synthesize 1 Hz bins from analog
[binWhisk, binForce, binCenters] = local_fix_bins_from_analog(whisk, force, timeVector);
preBinIdx  = binCenters >= -5  & binCenters <= -0.5;
postBinIdx = binCenters >= 0.5 & binCenters <= 5;

nT = size(NEcbv,1);
preActive  = false(nT,1);
postActive = false(nT,1);
for t = 1:nT
    w_pre  = ~isempty(binWhisk) && sum(binWhisk(t, preBinIdx))  >= 2;
    f_pre  = ~isempty(binForce) && sum(binForce(t, preBinIdx))  >= 2;
    p_pre  = ~isempty(pupil)    && mean(pupil(t, preMask),'omitnan') > pupilThr;
    preActive(t) = (w_pre + f_pre + p_pre) >= 2;

    w_post = ~isempty(binWhisk) && sum(binWhisk(t, postBinIdx)) >= 2;
    f_post = ~isempty(binForce) && sum(binForce(t, postBinIdx)) >= 2;
    p_post = ~isempty(pupil)    && mean(pupil(t, postMask),'omitnan') > pupilThr;
    postActive(t) = (w_post + f_post + p_post) >= 2;
end

% categories
idxAll      = true(nT,1);
idxPreA     = preActive;
idxPreI     = ~preActive;
idxPostA    = postActive;
idxPostI    = ~postActive;
idxCaused   = ~preActive &  postActive;
idxNoChange = ~preActive & ~postActive;

%% -------- Save Raw/Mean/Std --------
cats = struct('All',idxAll,'PreActive',idxPreA,'PreInactive',idxPreI, ...
              'PostActive',idxPostA,'PostInactive',idxPostI, ...
              'Caused',idxCaused,'NoChange',idxNoChange);

sigTbl = {
    'whiskerAngle', whisk;
    'forceSensor',  force;
    'Pupil',        pupil;
    'P_NE_CBV',     NEcbv;
    'P_ACh_CBV',    AChcbv;
    'P_NE_GFP',     NEgfp;
    'P_ACh_GFP',    AChgfp;
    'P_NE_Isos',    NEisos;
    'P_ACh_Isos',   AChisos;
    'EMG',          EMG;
};

if ~isfield(AnalysisResults, animalID) || ~isfield(AnalysisResults.(animalID),'OptoStim')
    AnalysisResults.(animalID).OptoStim = struct();
end
if ~isfield(AnalysisResults.(animalID).OptoStim,'Stim')
    AnalysisResults.(animalID).OptoStim.Stim = struct();
end
stimPath = AnalysisResults.(animalID).OptoStim.Stim;

stimPath.Time = timeVector;
stimPath.OptoStim.Active.Pre   = preActive(:)';
stimPath.OptoStim.Active.Post  = postActive(:)';
stimPath.OptoStim.Files        = finalFiles(:)';
stimPath.OptoStim.EventTimes   = finalTimes(:)';

catNames = fieldnames(cats);
for c = 1:numel(catNames)
    cname = catNames{c};
    cmask = cats.(cname);
    for r = 1:size(sigTbl,1)
        sname = sigTbl{r,1};
        Smat  = sigTbl{r,2};
        if isempty(Smat)
            continue
        end
        rawCell = local_rows_to_cell(Smat(cmask,:));
        mu = mean(Smat(cmask,:),1,'omitnan');
        sd = std( Smat(cmask,:),0,1,'omitnan');
        stimPath.(cname).(sname).Raw  = rawCell;
        stimPath.(cname).(sname).Mean = mu;
        stimPath.(cname).(sname).Std  = sd;
    end
end

AnalysisResults.(animalID).OptoStim.Stim = stimPath;

%% -------- Plot per animal --------
sid = animalID;
if ~isfield(AnalysisResults, sid) || ~isfield(AnalysisResults.(sid),'OptoStim') ...
        || ~isfield(AnalysisResults.(sid).OptoStim,'Stim')
    warning('No OptoStim.Stim for %s', sid);
else
    S = AnalysisResults.(sid).OptoStim.Stim;

    outDir = fullfile(rootFolder, 'Summary Figures and Structures', 'MATLAB Analysis Figures');
    if ~exist(outDir,'dir'), mkdir(outDir); end

    cActive   = [0.00 0.45 0.74];
    cInactive = [0.85 0.33 0.10];
    cAwake    = [0.47 0.67 0.19];
    cRest     = [0.50 0.50 0.50];
    LW = 1.5;

    if isfield(S,'Time') && ~isempty(S.Time)
        t = double(S.Time(:)');
    else
        t = [];
        tryListSig = {'P_NE_CBV','P_NE_GFP','Pupil','whiskerAngle'};
        tryListCat = {'PreActive','PreInactive','Caused','NoChange'};
        for ii = 1:numel(tryListSig)
            for jj = 1:numel(tryListCat)
                if isfield(S,tryListCat{jj}) && isfield(S.(tryListCat{jj}), tryListSig{ii}) ...
                        && isfield(S.(tryListCat{jj}).(tryListSig{ii}),'Mean') ...
                        && ~isempty(S.(tryListCat{jj}).(tryListSig{ii}).Mean)
                    N = numel(S.(tryListCat{jj}).(tryListSig{ii}).Mean);
                    t = ((0:N-1)/30) - 15;
                    break
                end
            end
            if ~isempty(t), break; end
        end
        if isempty(t)
            warning('No usable time or signal length for %s; skipping plot.', sid);
            cd(rootFolder); save('AnalysisResults.mat','AnalysisResults','-v7.3'); return
        end
    end

    f = figure('Name',[sid ' OptoStim'],'Color','w','Position',[100 100 1100 850]);

    subplot(2,2,1); hold on
    plot_if_(S,'PreActive','P_NE_CBV',t,cActive,LW);
    plot_if_(S,'PreInactive','P_NE_CBV',t,cInactive,LW);
    plot_if_(S,'Caused','P_NE_CBV',t,cAwake,LW);
    plot_if_(S,'NoChange','P_NE_CBV',t,cRest,LW);
    xline(0,':','Color',[0.2 0.2 0.2]); xlim([min(t) max(t)]);
    xlabel('Time (s)'); ylabel('CBV (%)'); title('CBV'); axis square
    legend({'Active','InActive','Awake','Rest'},'Location','southwest'); legend boxoff

    subplot(2,2,2); hold on
    plot_if_(S,'PreActive','P_NE_GFP',t,cActive,LW);
    plot_if_(S,'PreInactive','P_NE_GFP',t,cInactive,LW);
    plot_if_(S,'Caused','P_NE_GFP',t,cAwake,LW);
    plot_if_(S,'NoChange','P_NE_GFP',t,cRest,LW);
    xline(0,':','Color',[0.2 0.2 0.2]); xlim([min(t) max(t)]);
    xlabel('Time (s)'); ylabel('GCaMP (%)'); title('CaMKIIa GCaMP7s'); axis square
    legend({'Active','InActive','Awake','Rest'},'Location','northwest'); legend boxoff

    subplot(2,2,3); hold on
    plot_if_(S,'PreActive','Pupil',t,cActive,LW);
    plot_if_(S,'PreInactive','Pupil',t,cInactive,LW);
    plot_if_(S,'Caused','Pupil',t,cAwake,LW);
    plot_if_(S,'NoChange','Pupil',t,cRest,LW);
    xline(0,':','Color',[0.2 0.2 0.2]); xlim([min(t) max(t)]);
    xlabel('Time (s)'); ylabel('PupilDiameter'); title('Pupil'); axis square
    legend({'Active','InActive','Awake','Rest'},'Location','southwest'); legend boxoff

    subplot(2,2,4); hold on
    plot_if_(S,'PreActive','whiskerAngle',t,cActive,LW);
    plot_if_(S,'PreInactive','whiskerAngle',t,cInactive,LW);
    plot_if_(S,'Caused','whiskerAngle',t,cAwake,LW);
    plot_if_(S,'NoChange','whiskerAngle',t,cRest,LW);
    xline(0,':','Color',[0.2 0.2 0.2]); xlim([min(t) max(t)]);
    xlabel('Time (s)'); ylabel('Angle'); title('Whisker'); axis square
    legend({'Active','InActive','Awake','Rest'},'Location','northwest'); legend boxoff

    outDir = fullfile(rootFolder, 'Summary Figures and Structures', 'MATLAB Analysis Figures');
    savefig(f, fullfile(outDir, [sid '_OptoStim_Traces.fig']));
    saveas(f,  fullfile(outDir, [sid '_OptoStim_Traces.png']));
    close(f);
end

%% -------- Save --------
cd(rootFolder)
save('AnalysisResults.mat','AnalysisResults','-v7.3')
end

% ============================ helpers ============================

function plot_if_(S,catName,sigName,t,cc, LW)
if isfield(S,catName) && isfield(S.(catName),sigName) && isfield(S.(catName).(sigName),'Mean') && ~isempty(S.(catName).(sigName).Mean)
    plot(t, double(S.(catName).(sigName).Mean), 'Color', cc, 'LineWidth', LW);
end
end

function mask = local_equal_mask_(node, crit)
% Build per-event mask for 'equal' comparison on a string/cell field (e.g., solenoidName).
field = crit.Fieldname{1};
target = crit.Value{1};
vals = node.(field);
if iscell(vals)
    mask = strcmp(vals, target);
elseif isstring(vals)
    mask = vals == string(target);
elseif ischar(vals)
    if numel(node.eventTime) == 1
        mask = strcmp({vals}, target);
    else
        mask = false(numel(node.eventTime),1);
    end
else
    try
        mask = vals == target;
        mask = mask(:);
    catch
        error('local_equal_mask_: unsupported type for %s', field);
    end
end
mask = local_fit_mask(mask, numel(node.eventTime));
end

function mask = local_fit_mask(maskIn, n)
% Ensure logical column of length n (truncate/pad false).
if isempty(maskIn)
    mask = false(n,1);
    return
end
maskIn = logical(maskIn(:));
L = min(numel(maskIn), n);
mask = false(n,1);
if L > 0
    mask(1:L) = maskIn(1:L);
end
end

function seq = local_event_counts_by_file(fileIDs_sel)
% Build run-length counts per file (in order encountered).
if isrow(fileIDs_sel)
    fileIDs_sel = fileIDs_sel(:);
end
seq = struct('file', {}, 'n', {});
if isempty(fileIDs_sel), return, end
cur = fileIDs_sel{1}; cnt = 1;
for i = 2:numel(fileIDs_sel)
    if strcmp(fileIDs_sel{i}, cur)
        cnt = cnt + 1;
    else
        seq(end+1) = struct('file',cur,'n',cnt); %#ok<AGROW>
        cur = fileIDs_sel{i}; cnt = 1;
    end
end
seq(end+1) = struct('file',cur,'n',cnt);
end

function M = local_stack_by_filewalk_simple(node, seq, Fs, epoch)
% Build [nSel x W_epoch] matrix by walking node.data (cell OR numeric).
% - If node.data is a cell array: each cell is one file (W x nE x C or variants)
% - If node.data is numeric: represents all events (W x N x C OR N x W OR W x N)
% Coerces to double.

% ---- sizes ----
if iscell(Fs), Fs = Fs{1}; end
if numel(Fs)>1, Fs = Fs(1); end
Fs = double(Fs); if isempty(Fs) || ~isfinite(Fs) || Fs <= 0, Fs = 30; end

dur = [];
if isstruct(epoch) && isfield(epoch,'duration'), dur = epoch.duration; end
if isempty(dur), dur = 30; end
if numel(dur) > 1, dur = dur(1); end
dur = double(dur); if ~isfinite(dur) || dur <= 0, dur = 30; end

W_epoch = max(1, round(dur*Fs) + 1);
nSel    = double(sum([seq.n]));
M = nan(nSel, W_epoch);  % double

% no data
if ~isfield(node,'data') || isempty(node.data) || nSel == 0
    return
end

D = node.data;

% ------------ CASE A: cell array per file ------------
if iscell(D)
    cells = D(:);
    Fnode = numel(cells);
    rowPos = 1;
    d = 1;
    for k = 1:numel(seq)
        need = seq(k).n;
        if need <= 0, continue, end

        if d > Fnode || isempty(cells{d})
            rowPos = rowPos + need;
            d = d + 1;
            continue
        end

        X = double(cells{d});
        X2 = normalize_to_WxN_(X, W_epoch);  % [W x nE], double

        take = min(need, size(X2,2));
        if take > 0
            M(rowPos:rowPos+take-1, :) = X2(:,1:take).';  % [take x W]
        end

        rowPos = rowPos + need;
        d = d + 1;
    end
    return
end

% ------------ CASE B: numeric array for all events ------------
if isnumeric(D)
    X = double(D);
    X2 = normalize_to_WxN_(X, W_epoch);  % [W x Nall]
    evPtr = 0;
    rowPos = 1;
    for k = 1:numel(seq)
        need = seq(k).n;
        if need <= 0, continue, end
        remaining = size(X2,2) - evPtr;
        take = min(need, remaining);
        if take > 0
            M(rowPos:rowPos+take-1, :) = X2(:, evPtr+(1:take)).';
            evPtr = evPtr + take;
        end
        rowPos = rowPos + need;
    end
    return
end

error('local_stack_by_filewalk_simple: node.data must be cell or numeric.');
end

function X2 = normalize_to_WxN_(X, W_epoch)
% Normalize input X into [W_epoch x N] (double), averaging channels if needed
% Accepts:
%   - [W x N]
%   - [N x W]  (transpose)
%   - [W x N x C]
%   - [W x C x N] or [C x W x N] (will try to permute sanely)

sz = size(X);
nd = ndims(X);
switch nd
    case 2
        if size(X,1) == W_epoch
            Xw = X;          % [W x N]
        elseif size(X,2) == W_epoch
            Xw = X.';        % [W x N]
        else
            % assume rows are W; if not, pad/crop later
            Xw = X;
            if size(Xw,1) ~= W_epoch
                Xw = fix_width_(Xw, W_epoch);
            end
        end
    otherwise
        % try [W x N x C] first
        if size(X,1) == W_epoch
            W = size(X,1); N = size(X,2);
            if nd == 3
                C = size(X,3);
                if C > 1
                    Xw = mean(X,3,'omitnan');  % [W x N]
                else
                    Xw = X(:,:,1);
                end
            else
                % collapse trailing dims as channels then mean
                tail = prod(sz(3:end));
                Xr = reshape(X, W, N, tail);
                Xw = mean(Xr,3,'omitnan');
            end
        else
            % attempt to permute to [W x N x C]
            if nd == 3 && size(X,2) == W_epoch
                Xp = permute(X, [2 1 3]);   % [W x ? x C]
            elseif nd == 3 && size(X,3) == W_epoch
                Xp = permute(X, [3 1 2]);   % [W x ? x C]
            else
                % as last resort, put first dim as W (pad/crop) and collapse others as N
                Xp = X;
            end
            if size(Xp,1) ~= W_epoch
                % fix width to W_epoch
                Xp = fix_width_nd_(Xp, W_epoch);
            end
            if ndims(Xp) == 3
                Xw = mean(Xp,3,'omitnan');
            else
                % collapse everything after first dim into N
                s = size(Xp);
                Xw = reshape(Xp, s(1), []);
            end
        end
end

% final width adjust
if size(Xw,1) ~= W_epoch
    Xw = fix_width_(Xw, W_epoch);
end

X2 = double(Xw);
end

function Xout = fix_width_(X, W_epoch)
% Pad or crop rows to W_epoch
if size(X,1) > W_epoch
    Xout = X(1:W_epoch, :);
else
    Xout = zeros(W_epoch, size(X,2));
    Xout(1:size(X,1), :) = X;
end
end

function Xout = fix_width_nd_(X, W_epoch)
% Pad/crop first dimension of an N-D array to W_epoch
s = size(X);
if s(1) > W_epoch
    idx = repmat({':'},1,ndims(X));
    idx{1} = 1:W_epoch;
    Xout = X(idx{:});
else
    s2 = s; s2(1) = W_epoch;
    Xout = zeros(s2);
    idx = repmat({':'},1,ndims(X));
    idxFill = idx; idxFill{1} = 1:s(1);
    Xout(idxFill{:}) = X;
end
end

function Xb = local_baseline(X, preMask)
if isempty(X)
    Xb = X;
    return
end
mu = mean(X(:, preMask), 2, 'omitnan');
Xb = X - mu;
end

function [binWhisk, binForce, centers] = local_fix_bins_from_analog(whisk, force, tv)
% 1 Hz bins from analog (mean>0 per second).
tmin = ceil(min(tv));
tmax = floor(max(tv));
if tmax <= tmin
    centers = zeros(1,0);
    binWhisk = zeros(size(whisk,1),0);
    binForce = zeros(size(force,1),0);
    return
end
edges   = tmin:1:tmax;
centers = edges(1:end-1) + 0.5;

binWhisk = local_bin_from_analog(whisk, tv, edges);
binForce = local_bin_from_analog(force, tv, edges);
end

function B = local_bin_from_analog(X, tv, edges)
if isempty(X)
    B = zeros(0, max(0,numel(edges)-1));
    return
end
B = zeros(size(X,1), numel(edges)-1);
for b = 1:(numel(edges)-1)
    inb = tv >= edges(b) & tv < edges(b+1);
    if any(inb)
        seg = X(:, inb);
        B(:, b) = mean(seg, 2, 'omitnan') > 0;
    end
end
end

function keep = keepMask_ManualTimes(fileIDs, eventTimes, ManualTimes)
% keep(i)=true if eventTimes(i) lies in any allowed window for its fileID.
fileIDs    = fileIDs(:);
eventTimes = eventTimes(:);
keep = false(numel(fileIDs),1);

if ~isfield(ManualTimes,'global')
    return
end

days = fieldnames(ManualTimes.global);
winMap = containers.Map('KeyType','char','ValueType','any');

% build map: fileID -> [nWin x 2] windows
for di = 1:numel(days)
    MT = ManualTimes.global.(days{di});
    if ~isfield(MT,'fileIDs') || ~isfield(MT,'timeWindows')
        continue
    end
    for r = 1:numel(MT.fileIDs)
        fid = MT.fileIDs{r};
        TW  = MT.timeWindows;
        if iscell(TW)
            w = TW{r};
        else
            w = TW(r,:);
        end
        if isempty(w)
            continue
        end
        if isvector(w) && numel(w) == 2
            w = reshape(w, 1, 2);
        end
        if size(w,2) > 2
            w = reshape(w, [], 2);
        end
        winMap(fid) = w;
    end
end

% check each event
for i = 1:numel(fileIDs)
    fid = fileIDs{i};
    if ~isKey(winMap, fid)
        continue
    end
    w = winMap(fid);  % [nWin x 2]
    t = eventTimes(i);
    keep(i) = any(t >= w(:,1) & t <= w(:,2));
end
end

function out = NE_keep(in, keepMask)
if isempty(in)
    out = in;
    return
end
out = in(keepMask,:);
end

function C = local_rows_to_cell(M)
if isempty(M)
    C = {};
else
    M = double(M);
    C = arrayfun(@(i) M(i,:), 1:size(M,1), 'UniformOutput', false);
end
end
