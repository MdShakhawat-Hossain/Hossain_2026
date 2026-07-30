function [SingleBaseline, SingleBaselineFile] = SelectManualBaselineWindow_SingleBaseline(~, procDataFileIDs, override)
% SelectManualBaselineWindow_SingleBaseline
% -------------------------------------------------------------------------
% Manual single-baseline selector for fiber photometry / CBV analyses.
%
% UPDATED VERSION:
%   - plots FULL file
%   - x-axis in MINUTES
%   - separate panels for Pupil / EMG / Whisker / Pressure
%   - adds ECoG panel
%   - selection by NUMERIC INPUT (minutes), not ginput
%   - quiet mask uses:
%       * manual sleep score (Awake only, when available)
%       * binWhiskerAngle
%       * binForceSensor
%       * stim exclusion
%
% WORKFLOW
%   1) Uses the FIRST ProcData file from each day.
%   2) Plots the FULL file so you can inspect the whole session.
%   3) You manually type one ACCEPTABLE 10-minute candidate window.
%   4) Within that 10-minute window, the code extracts quiet samples
%      using behavioral bins + sleep state.
%   5) It computes mean/std for each signal and saves them PER DAY.
%
% SAVES
%   <animalID>_SingleBaseline.mat
% -------------------------------------------------------------------------

if nargin < 3 || isempty(override)
    override = false;
end

if nargin < 2 || isempty(procDataFileIDs)
    P = dir('*_ProcData.mat');
    if isempty(P)
        error('No *_ProcData.mat files found in the current directory.');
    end
    procDataFileIDs = char({P.name}');
end

[animalID, ~, ~] = GetFileInfo_FP(strtrim(procDataFileIDs(1,:)));
SingleBaselineFile = [animalID '_SingleBaseline.mat'];

% ------------------------ Load existing ------------------------
SingleBaseline = struct();
SingleBaseline.global = struct();

if exist(SingleBaselineFile,'file') == 2
    S = load(SingleBaselineFile);
    fns = fieldnames(S);
    if ~isempty(fns)
        tmp = S.(fns{1});
        if isstruct(tmp) && isfield(tmp,'global')
            SingleBaseline = tmp;
        end
    end
end

% -------------------- Select first file per day -----------------
DayMap = struct();
for i = 1:size(procDataFileIDs,1)
    f = strtrim(procDataFileIDs(i,:));
    [~, fdate, fid] = GetFileInfo_FP(f); %#ok<ASGLU>
    day = ConvertDate_FP(fdate);
    if ~isfield(DayMap, day)
        DayMap.(day) = struct('procFile', f, 'fileID', fid, 'idx', i);
    end
end

days = fieldnames(DayMap);
fprintf('\n=== Single baseline selection (one day-level baseline per day) ===\n');

for d = 1:numel(days)
    day = days{d};
    rec = DayMap.(day);
    procFile = rec.procFile;
    fileID   = rec.fileID;

    if isfield(SingleBaseline.global, day) && ~override
        fprintf('  %s: already exists -> skipping\n', day);
        continue;
    end

    fprintf('  %s: using %s\n', day, procFile);
    S = load(procFile,'-mat');
    if ~isfield(S,'ProcData') || isempty(S.ProcData)
        warning('Missing ProcData in %s. Skipping day %s.', procFile, day);
        continue;
    end
    ProcData = S.ProcData;

    Fs = getProcFs(ProcData);
    tSec = buildTimeVector(ProcData, Fs);
    tMin = tSec ./ 60;

    fig = figure('Name', sprintf('%s | %s', animalID, day), ...
                 'Color','w', 'Units','normalized', 'Position',[0.03 0.04 0.94 0.90]);

    plotFullProcOverview(fig, ProcData, tMin, animalID, day, fileID);

    fprintf('\n%s | %s\n', animalID, day);
    fprintf('Enter baseline window START and END in MINUTES.\n');
    fprintf('Window should be ~10 minutes. If you enter only one value, 10 min will be added automatically.\n');
    fprintf('Example: 12 22\n');
    fprintf('Type q to quit this selection.\n');

    userStr = strtrim(input('Enter startMin endMin: ','s'));
    if any(strcmpi(userStr, {'q','quit','exit'}))
        if isvalid(fig), close(fig); end
        fprintf('  -> quitting selection.\n');
        break
    end

    vals = sscanf(userStr,'%f %f');
    if isempty(vals)
        if isvalid(fig), close(fig); end
        warning('No valid numeric input for %s. Skipping.', day);
        continue
    elseif numel(vals) == 1
        t0Min = vals(1);
        t1Min = t0Min + 10;
    else
        vals = sort(vals(:)');
        t0Min = vals(1);
        t1Min = vals(2);
    end

    % enforce 10-minute window
    desiredLenMin = 10;
    if (t1Min - t0Min) <= 0
        t1Min = t0Min + desiredLenMin;
    end
    if abs((t1Min - t0Min) - desiredLenMin) > 1e-6
        t1Min = t0Min + desiredLenMin;
    end
    if t1Min > tMin(end)
        t1Min = tMin(end);
        t0Min = max(0, t1Min - desiredLenMin);
    end

    t0 = t0Min * 60;
    t1 = t1Min * 60;

    quietMask = buildQuietMaskOptionB(ProcData, Fs);
    winMask   = (tSec >= t0) & (tSec <= t1);
    baseMask  = winMask(:) & quietMask(:);

    nQuiet = nnz(baseMask);
    if nQuiet < round(5*Fs)
        warning('%s: very few quiet samples found (%d). Saving anyway, but inspect this day.', day, nQuiet);
    end

    stats = computeBaselineStatsFromMask(ProcData, baseMask);

    SingleBaseline.global.(day) = struct();
    SingleBaseline.global.(day).sourceFileID       = fileID;
    SingleBaseline.global.(day).sourceProcDataFile = procFile;
    SingleBaseline.global.(day).timeWindow         = [t0 t1];
    SingleBaseline.global.(day).timeWindowMin      = [t0Min t1Min];
    SingleBaseline.global.(day).nQuietSamples      = nQuiet;
    SingleBaseline.global.(day).quietFraction      = nnz(baseMask) / max(nnz(winMask),1);
    SingleBaseline.global.(day).Fs                 = Fs;
    SingleBaseline.global.(day).stats              = stats;

    save(SingleBaselineFile,'SingleBaseline','-v7.3');
    fprintf('    saved %s  window=[%.2f %.2f] min  quiet=%d samples  frac=%.3f\n', ...
        day, t0Min, t1Min, nQuiet, SingleBaseline.global.(day).quietFraction);

    if isvalid(fig)
        close(fig);
    end
end

fprintf('\nSaved to: %s\n', SingleBaselineFile);
end

% =========================================================================
% Helpers
% =========================================================================
function Fs = getProcFs(ProcData)
Fs = 30;
try
    if isfield(ProcData,'notes') && isfield(ProcData.notes,'dsFs') && ~isempty(ProcData.notes.dsFs)
        Fs = double(ProcData.notes.dsFs);
    elseif isfield(ProcData,'notes') && isfield(ProcData.notes,'samplingRate') && ~isempty(ProcData.notes.samplingRate)
        Fs = double(ProcData.notes.samplingRate);
    elseif isfield(ProcData,'data') && isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_NE')
        Fs = 30;
    end
catch
    Fs = 30;
end
end

function t = buildTimeVector(ProcData, Fs)
N = inferSignalLength(ProcData);
t = (0:(N-1)).'/Fs;
end

function N = inferSignalLength(ProcData)
N = [];
candidates = { ...
    {'data','CBV','P_NE'}, ...
    {'data','CBV','P_ACh'}, ...
    {'data','GFP','P_NE'}, ...
    {'data','GFP','P_ACh'}, ...
    {'data','whiskerAngle'}, ...
    {'data','forceSensor'} ...
    };
for i = 1:numel(candidates)
    try
        x = getNestedField(ProcData, candidates{i});
        if isnumeric(x) && ~isempty(x)
            N = numel(x);
            break
        end
    catch
    end
end
if isempty(N)
    error('Could not infer ProcData signal length.');
end
end

function plotFullProcOverview(fig, ProcData, tMin, animalID, day, fileID)
clf(fig);

ax = gobjects(8,1);

ax(1) = subplot(8,1,1);
plotOneIfExists(tMin, ProcData, {'data','CBV','P_NE'}, 'CBV P_NE');
hold on
plotOneIfExists(tMin, ProcData, {'data','CBV','P_ACh'}, 'CBV P_ACh');
ylabel('%\Delta')
legend('show');
title(sprintf('%s | %s | %s', animalID, day, fileID), 'Interpreter','none');

ax(2) = subplot(8,1,2);
plotOneIfExists(tMin, ProcData, {'data','GFP','P_NE'}, 'GFP P_NE');
hold on
plotOneIfExists(tMin, ProcData, {'data','GFP','P_ACh'}, 'GFP P_ACh');
ylabel('%\Delta')
legend('show');

ax(3) = subplot(8,1,3);
plotOneIfExists(tMin, ProcData, {'data','Pupil','zDiameter'}, 'Pupil zDiameter');
hold on
plotOneIfExists(tMin, ProcData, {'data','Pupil','Diameter'}, 'Pupil Diameter');
ylabel('Pupil')
legend('show');

ax(4) = subplot(8,1,4);
plotOneIfExists(tMin, ProcData, {'data','EMG','emg'}, 'EMG');
ylabel('EMG')
legend('show');

ax(5) = subplot(8,1,5);
plotOneIfExists(tMin, ProcData, {'data','whiskerAngle'}, 'Whisker');
ylabel('Whisk')
legend('show');

ax(6) = subplot(8,1,6);
plotOneIfExists(tMin, ProcData, {'data','forceSensor'}, 'Pressure / Force');
ylabel('Force')
legend('show');

ax(7) = subplot(8,1,7);
plotEcogIfExists(tMin, ProcData);
ylabel('ECoG')
legend('show');

ax(8) = subplot(8,1,8);
plotStimSummary(tMin, ProcData);
xlabel('Time (min)');
ylabel('State/Stim');

linkaxes(ax,'x');
end

function plotOneIfExists(t, ProcData, pathCell, dispName)
try
    x = getNestedField(ProcData, pathCell);
    if isnumeric(x) && ~isempty(x)
        x = double(x(:));
        n = min(numel(t), numel(x));
        plot(t(1:n), x(1:n), 'DisplayName', dispName);
    end
catch
end
end

function plotEcogIfExists(t, ProcData)
hold on
plotted = false;

candidatePaths = { ...
    {'data','cortical_LH'}, ...
    {'data','cortical_RH'}, ...
    {'data','ECoG'}, ...
    {'data','cortical'}, ...
    {'data','LFP'} ...
    };

for i = 1:numel(candidatePaths)
    try
        x = getNestedField(ProcData, candidatePaths{i});
        if isnumeric(x) && ~isempty(x)
            x = double(x(:));
            n = min(numel(x), numel(t));
            if n > 0
                plot(t(1:n), x(1:n), 'DisplayName', strjoin(candidatePaths{i}, '.'));
                plotted = true;
                return
            end
        elseif isstruct(x)
            [sig, name] = findEcogNumericField(x);
            if ~isempty(sig)
                sig = double(sig(:));
                n = min(numel(sig), numel(t));
                if n > 0
                    plot(t(1:n), sig(1:n), 'DisplayName', ['ECoG ' name]);
                    plotted = true;
                    return
                end
            end
        end
    catch
    end
end

[x, ok, nm] = findNumericFieldByHintsForEcog(ProcData, {'ecog','cortical','lfp'});
if ok
    x = double(x(:));
    n = min(numel(x), numel(t));
    if n > 0
        plot(t(1:n), x(1:n), 'DisplayName', nm);
        plotted = true;
    end
end

if ~plotted
    plot(t, nan(size(t)), 'DisplayName', 'ECoG not found');
end
end

function [sig, name] = findEcogNumericField(S)
sig = [];
name = '';
if ~isstruct(S), return; end
fns = fieldnames(S);
for i = 1:numel(fns)
    v = S.(fns{i});
    if isnumeric(v) && ~isempty(v)
        sig = v;
        name = fns{i};
        return
    elseif isstruct(v)
        [sig, name] = findEcogNumericField(v);
        if ~isempty(sig), return; end
    end
end
end

function [x, ok, name] = findNumericFieldByHintsForEcog(S, hints)
x = [];
ok = false;
name = '';
if ~isstruct(S), return; end
fns = fieldnames(S);
for i = 1:numel(fns)
    fn = fns{i};
    v = S.(fn);
    for h = 1:numel(hints)
        if contains(lower(fn), lower(hints{h}))
            if isnumeric(v) && ~isempty(v)
                x = v;
                ok = true;
                name = fn;
                return
            elseif isstruct(v)
                [x, ok, subname] = findEcogNumericField(v);
                if ok
                    name = [fn '.' subname];
                    return
                end
            end
        end
    end
end
for i = 1:numel(fns)
    v = S.(fns{i});
    if isstruct(v)
        [x, ok, name] = findNumericFieldByHintsForEcog(v, hints);
        if ok, return; end
    end
end
end

function plotStimSummary(t, ProcData)
hold on

didPlot = false;
N = numel(t);

try
    if isfield(ProcData.data,'binWhiskerAngle') && ~isempty(ProcData.data.binWhiskerAngle)
        bw = makeColumnLikeTime(ProcData.data.binWhiskerAngle, N);
        if ~isempty(bw)
            if size(bw,2) > 1
                bw = any(double(bw) > 0, 2);
            else
                bw = double(bw) > 0;
            end
            plot(t, bw, 'DisplayName','binWhisk');
            didPlot = true;
        end
    end
catch
end

try
    if isfield(ProcData.data,'binForceSensor') && ~isempty(ProcData.data.binForceSensor)
        bf = makeColumnLikeTime(ProcData.data.binForceSensor, N);
        if ~isempty(bf)
            if size(bf,2) > 1
                bf = any(double(bf) > 0, 2);
            else
                bf = double(bf) > 0;
            end
            plot(t, bf, 'DisplayName','binForce');
            didPlot = true;
        end
    end
catch
end

% Awake/NREM/REM if available
try
    A = getAwakeMaskFromProc(ProcData, N);
    if ~isempty(A)
        plot(t, 1.1 + 0.2*double(A), 'DisplayName','Awake');
        didPlot = true;
    end
catch
end
try
    NREM = getStateMaskFromProc(ProcData, 'NREM', N);
    if ~isempty(NREM)
        plot(t, 1.4 + 0.2*double(NREM), 'DisplayName','NREM');
        didPlot = true;
    end
catch
end
try
    REM = getStateMaskFromProc(ProcData, 'REM', N);
    if ~isempty(REM)
        plot(t, 1.7 + 0.2*double(REM), 'DisplayName','REM');
        didPlot = true;
    end
catch
end

% stim
hints = {'solenoid','solenoids','LPadSol','RPadSol','AudSol','OptoStim','opto'};
stimActive = false(numel(t),1);
foundStim = false;
for i = 1:numel(hints)
    [x, ok] = findNumericFieldByHint(ProcData.data, hints{i});
    if ok && isnumeric(x) && ~isempty(x)
        x = makeColumnLikeTime(x, numel(t));
        if ~isempty(x)
            stimActive = stimActive | any(double(x) ~= 0, 2);
            foundStim = true;
        end
    end
end
if foundStim
    plot(t, 2.0 + double(stimActive), 'DisplayName','Stim');
    didPlot = true;
end

if ~didPlot
    plot(t, zeros(size(t)), 'k', 'DisplayName','No binary/stim found');
end

ylim([-0.1 3.2]);
legend('show');
end

function quietMask = buildQuietMaskOptionB(ProcData, Fs)
N = inferSignalLength(ProcData);
quietMask = true(N,1);

% -------------------------------------------------------------------------
% 1) Keep only Awake samples using manual sleep scoring
% -------------------------------------------------------------------------
awakeMask = getAwakeMaskFromProc(ProcData, N);
if isempty(awakeMask)
    awakeMask = true(N,1);
end
quietMask = quietMask & awakeMask;

% -------------------------------------------------------------------------
% 2) Exclude whisking using BINARIZED whisk
% -------------------------------------------------------------------------
if isfield(ProcData.data,'binWhiskerAngle') && ~isempty(ProcData.data.binWhiskerAngle)
    w = makeColumnLikeTime(ProcData.data.binWhiskerAngle, N);
    if ~isempty(w)
        if size(w,2) > 1
            w = any(double(w) > 0.5, 2);
        else
            w = double(w) > 0.5;
        end
        quietMask = quietMask & ~logical(w);
    end
end

% -------------------------------------------------------------------------
% 3) Exclude force / body movement using BINARIZED force
% -------------------------------------------------------------------------
if isfield(ProcData.data,'binForceSensor') && ~isempty(ProcData.data.binForceSensor)
    f = makeColumnLikeTime(ProcData.data.binForceSensor, N);
    if ~isempty(f)
        if size(f,2) > 1
            f = any(double(f) > 0.5, 2);
        else
            f = double(f) > 0.5;
        end
        quietMask = quietMask & ~logical(f);
    end
end

% -------------------------------------------------------------------------
% 4) Exclude stimulation
% -------------------------------------------------------------------------
hints = {'solenoid','solenoids','LPadSol','RPadSol','AudSol','OptoStim','opto'};
stimActive = false(N,1);

for i = 1:numel(hints)
    [x, ok] = findNumericFieldByHint(ProcData.data, hints{i});
    if ok && isnumeric(x) && ~isempty(x)
        x = makeColumnLikeTime(x, N);
        if ~isempty(x)
            stimActive = stimActive | any(double(x) ~= 0, 2);
        end
    end
end

quietMask = quietMask & ~stimActive;

% -------------------------------------------------------------------------
% 5) Clean tiny fragments
% -------------------------------------------------------------------------
quietMask = logical(quietMask(:));
quietMask = removeShortRuns(quietMask, round(1*Fs), true);
quietMask = removeShortRuns(quietMask, round(0.5*Fs), false);
end

function A = getAwakeMaskFromProc(ProcData, N)
A = [];

try
    if isfield(ProcData,'sleep') && isfield(ProcData.sleep,'logicals') && ...
       isfield(ProcData.sleep.logicals,'Manual')

        M = ProcData.sleep.logicals.Manual;

        if isfield(M,'Awake') && ~isempty(M.Awake)
            A = stateFieldToMask(M.Awake, N);
            return
        end

        if isfield(M,'NotSleep') && ~isempty(M.NotSleep)
            A = stateFieldToMask(M.NotSleep, N);
            return
        end

        nremMask = [];
        remMask  = [];

        if isfield(M,'NREM') && ~isempty(M.NREM)
            nremMask = stateFieldToMask(M.NREM, N);
        end
        if isfield(M,'REM') && ~isempty(M.REM)
            remMask = stateFieldToMask(M.REM, N);
        end

        if ~isempty(nremMask) || ~isempty(remMask)
            if isempty(nremMask), nremMask = false(N,1); end
            if isempty(remMask),  remMask  = false(N,1); end
            A = ~(nremMask | remMask);
            return
        end
    end
catch
    A = [];
end
end

function X = getStateMaskFromProc(ProcData, stateName, N)
X = [];
try
    if isfield(ProcData,'sleep') && isfield(ProcData.sleep,'logicals') && ...
       isfield(ProcData.sleep.logicals,'Manual') && ...
       isfield(ProcData.sleep.logicals.Manual, stateName)

        X = stateFieldToMask(ProcData.sleep.logicals.Manual.(stateName), N);
    end
catch
    X = [];
end
end

function x = stateFieldToMask(x, N)
x = makeColumnLikeTime(x, N);
if isempty(x)
    x = [];
    return
end
if size(x,2) > 1
    x = any(double(x) > 0.5, 2);
else
    x = double(x) > 0.5;
end
x = logical(x(:));
end

function stats = computeBaselineStatsFromMask(ProcData, mask)
stats = struct();

stats.CBV.P_NE  = calcMeanStd(getSafeSignal(ProcData, {'data','CBV','P_NE'}), mask);
stats.CBV.P_ACh = calcMeanStd(getSafeSignal(ProcData, {'data','CBV','P_ACh'}), mask);

stats.GFP.P_NE  = calcMeanStd(getSafeSignal(ProcData, {'data','GFP','P_NE'}), mask);
stats.GFP.P_ACh = calcMeanStd(getSafeSignal(ProcData, {'data','GFP','P_ACh'}), mask);

x = getSafeSignal(ProcData, {'data','Pupil','zDiameter'});
if isempty(x), x = getSafeSignal(ProcData, {'data','Pupil','Diameter'}); end
if ~isempty(x)
    if isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'zDiameter')
        stats.Pupil.zDiameter = calcMeanStd(x, mask);
    else
        stats.Pupil.Diameter = calcMeanStd(x, mask);
    end
end

x = getSafeSignal(ProcData, {'data','EMG','emg'});
if ~isempty(x)
    stats.EMG.emg = calcMeanStd(x, mask);
end

stats.whiskerAngle = calcMeanStd(getSafeSignal(ProcData, {'data','whiskerAngle'}), mask);
stats.forceSensor  = calcMeanStd(getSafeSignal(ProcData, {'data','forceSensor'}), mask);

x = getSafeSignal(ProcData, {'data','cortical_LH'});
if isempty(x), x = getSafeSignal(ProcData, {'data','cortical_RH'}); end
if isempty(x), x = getSafeSignal(ProcData, {'data','ECoG'}); end
if ~isempty(x)
    stats.ECoG = calcMeanStd(x, mask);
end
end

function S = calcMeanStd(x, mask)
S = struct('mean',NaN,'std',NaN,'n',0);
if isempty(x), return; end
x = double(x(:));
mask = logical(mask(:));
n = min(numel(x), numel(mask));
x = x(1:n);
mask = mask(1:n);
x = x(mask);
if isempty(x), return; end
S.mean = mean(x,'omitnan');
S.std  = std(x,0,'omitnan');
S.n    = sum(~isnan(x));
end

function x = getSafeSignal(ProcData, pathCell)
x = [];
try
    x = getNestedField(ProcData, pathCell);
    if isempty(x) || ~isnumeric(x)
        x = [];
    else
        x = x(:);
    end
catch
    x = [];
end
end

function val = getNestedField(S, pathCell)
val = S;
for i = 1:numel(pathCell)
    val = val.(pathCell{i});
end
end

function [x, ok] = findNumericFieldByHint(S, hint)
x = [];
ok = false;
if ~isstruct(S), return; end

fns = fieldnames(S);
for i = 1:numel(fns)
    fn = fns{i};
    if contains(lower(fn), lower(hint))
        v = S.(fn);
        if isnumeric(v)
            x = v; ok = true; return;
        elseif isstruct(v)
            [x, ok] = findFirstNumeric(v);
            if ok, return; end
        end
    end
end

for i = 1:numel(fns)
    v = S.(fns{i});
    if isstruct(v)
        [x, ok] = findNumericFieldByHint(v, hint);
        if ok, return; end
    end
end
end

function [x, ok] = findFirstNumeric(S)
x = [];
ok = false;
if ~isstruct(S), return; end
fns = fieldnames(S);
for i = 1:numel(fns)
    v = S.(fns{i});
    if isnumeric(v)
        x = v; ok = true; return;
    elseif isstruct(v)
        [x, ok] = findFirstNumeric(v);
        if ok, return; end
    end
end
end

function x = makeColumnLikeTime(x, N)
if isempty(x) || ~isnumeric(x)
    x = [];
    return
end

if isvector(x)
    x = x(:);
else
    sz = size(x);
    if sz(1) == N
        % fine
    elseif sz(2) == N
        x = x.';
    else
        x = squeeze(x);
        if isvector(x)
            x = x(:);
        elseif size(x,1) ~= N && size(x,2) == N
            x = x.';
        elseif size(x,1) ~= N
            x = [];
            return
        end
    end
end

if size(x,1) ~= N
    n = min(size(x,1), N);
    x = x(1:n,:);
    if n < N
        x(end+1:N,:) = 0;
    end
end
end

function mask = removeShortRuns(mask, minLen, removeTrueRuns)
if nargin < 3
    removeTrueRuns = true;
end
mask = logical(mask(:));
if isempty(mask) || minLen <= 1, return; end

d = diff([false; mask; false]);
starts = find(d == 1);
stops  = find(d == -1) - 1;

for i = 1:numel(starts)
    runLen = stops(i) - starts(i) + 1;
    if runLen < minLen
        if removeTrueRuns
            mask(starts(i):stops(i)) = false;
        end
    end
end

if ~removeTrueRuns
    invMask = ~mask;
    d = diff([false; invMask; false]);
    starts = find(d == 1);
    stops  = find(d == -1) - 1;
    for i = 1:numel(starts)
        runLen = stops(i) - starts(i) + 1;
        if runLen < minLen
            invMask(starts(i):stops(i)) = false;
        end
    end
    mask = ~invMask;
end
end