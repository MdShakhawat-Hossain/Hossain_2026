function [tWindow, used] = PlotProcSignalsAndSelectWindow_FP(procDataFile)
% PlotProcSignalsAndSelectWindow_FP
% -------------------------------------------------------------------------
% PURPOSE:
%   Show key signals from a *_ProcData.mat file for context, then prompt the
%   user to enter a single manual baseline window [tStart, tEnd] in seconds.
%
% OUTPUTS:
%   tWindow : [tStart tEnd] (seconds) or [] if skipped/cancelled
%   used    : true if a valid window was provided; false otherwise
%
% NOTES:
%   - Default values in the input dialog are set to 10 (start) and 3100 (end)
%   - Signals are auto-aligned/clipped to the time vector to prevent
%     "Vectors must be the same length" errors.
% -------------------------------------------------------------------------

tWindow = [];
used    = false;

if ~isfile(procDataFile)
    warning('PlotProcSignalsAndSelectWindow_FP:FileMissing','File not found: %s', procDataFile);
    return
end

S = load(procDataFile,'ProcData');
if ~isfield(S,'ProcData')
    warning('PlotProcSignalsAndSelectWindow_FP:NoProcData','No ProcData in %s', procDataFile);
    return
end
ProcData = S.ProcData;

% Basic timing
Fs = ProcData.notes.dsFs;
T  = ProcData.notes.trialDuration_sec;

% Build a canonical time vector; some signals might be +/- a sample
tvec = (0:1/Fs:T-1/Fs);

% Helper for safe alignment
    function [tt, yy] = alignToTvec(sig)
        if isempty(sig)
            yy = zeros(1, numel(tvec));
            tt = tvec;
            return
        end
        sig = sig(:)';                   % row
        n   = min(numel(sig), numel(tvec));
        if n == 0
            yy = zeros(1, numel(tvec));
            tt = tvec;
            return
        end
        yy = sig(1:n);
        tt = tvec(1:n);
    end

% Create context figure (non-blocking)
fh = figure('Name',['Manual baseline: ' procDataFile], 'NumberTitle','off');
tiledlayout(5,1,'Padding','compact','TileSpacing','compact');

% 1) Whisker angle (continuous) + binary
nexttile
haveWhisk = isfield(ProcData.data,'whiskerAngle');
if haveWhisk
    [tw, w] = alignToTvec(ProcData.data.whiskerAngle);
    plot(tw, w, 'LineWidth', 0.5); hold on
else
    [tw, w] = deal(tvec, zeros(1, numel(tvec)));
    plot(tw, w, 'LineWidth', 0.5); hold on
end
ylabel('Whisker (deg)'); title('whiskerAngle & binWhiskerAngle'); set(gca,'Box','off'); xlim([0, max(tw)])

if isfield(ProcData.data,'binWhiskerAngle')
    [tbw, bw] = alignToTvec(ProcData.data.binWhiskerAngle);
    yyaxis right
    plot(tbw, bw, ':'); ylabel('binWhisk');
    yyaxis left
end

% 2) Force sensor (continuous) + binary
nexttile
haveForce = isfield(ProcData.data,'forceSensor');
if haveForce
    [tf, f] = alignToTvec(ProcData.data.forceSensor);
    plot(tf, f, 'LineWidth', 0.5); hold on
else
    [tf, f] = deal(tvec, zeros(1, numel(tvec)));
    plot(tf, f, 'LineWidth', 0.5); hold on
end
ylabel('Force (a.u.)'); title('forceSensor & binForceSensor'); set(gca,'Box','off'); xlim([0, max(tf)])

if isfield(ProcData.data,'binForceSensor')
    [tbf, bf] = alignToTvec(ProcData.data.binForceSensor);
    yyaxis right
    plot(tbf, bf, ':'); ylabel('binForce');
    yyaxis left
end

% 3) Pupil diameter (if present)
nexttile
havePupil = isfield(ProcData.data,'Pupil') && isfield(ProcData.data.Pupil,'Diameter');
if havePupil
    [tp, pd] = alignToTvec(ProcData.data.Pupil.Diameter);
    plot(tp, pd, 'LineWidth', 0.5);
else
    [tp, pd] = deal(tvec, zeros(1, numel(tvec)));
    plot(tp, pd, 'LineWidth', 0.5);
end
title('Pupil Diameter'); ylabel('Diam.'); set(gca,'Box','off'); xlim([0, max(tp)])

% 4) CBV: P_NE / P_ACh if present
nexttile
legendStrings = {};
plotted = false;
if isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_NE')
    [tne, pne] = alignToTvec(ProcData.data.CBV.P_NE);
    plot(tne, pne, 'LineWidth', 0.5); hold on; plotted = true; legendStrings{end+1} = 'P\_NE'; %#ok<AGROW>
end
if isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_ACh')
    [tac, pach] = alignToTvec(ProcData.data.CBV.P_ACh);
    plot(tac, pach, 'LineWidth', 0.5); plotted = true; legendStrings{end+1} = 'P\_ACh'; %#ok<AGROW>
end
if ~plotted
    [t0, z0] = deal(tvec, zeros(1, numel(tvec)));
    plot(t0, z0, 'LineWidth', 0.5);
end
title('CBV (P\_NE / P\_ACh)'); ylabel('\DeltaCBV'); set(gca,'Box','off');
if ~isempty(legendStrings), legend(legendStrings,'Location','best'); end
xlim([0, max(tvec)])

% 5) EMG (if present)
nexttile
if isfield(ProcData.data,'EMG') && isfield(ProcData.data.EMG,'emg')
    [te, emg] = alignToTvec(ProcData.data.EMG.emg);
    plot(te, emg, 'LineWidth', 0.5);
else
    [te, emg] = deal(tvec, zeros(1, numel(tvec)));
    plot(te, emg, 'LineWidth', 0.5);
end
title('EMG'); ylabel('V^2'); xlabel('Time (s)'); set(gca,'Box','off'); xlim([0, max(te)])

drawnow;

% ---- Prompt for numeric window (defaults = 10 and 3100) ----
defaultStart = '10';
defaultEnd   = '3100';
answer = inputdlg( ...
    {sprintf('Start time (sec) [0..%g]', T), sprintf('End time (sec) [0..%g]', T)}, ...
    'Manual baseline window', ...
    [1 55], ...
    {defaultStart, defaultEnd} ...
);

% Handle cancel/close
if isempty(answer)
    if ishghandle(fh), close(fh); end
    return
end

% Parse/validate
tStart = str2double(answer{1});
tEnd   = str2double(answer{2});

if any(~isfinite([tStart,tEnd]))
    if ishghandle(fh), close(fh); end
    warndlg('Invalid numeric input. Skipping this file.','Invalid Input','modal');
    return
end

% Clamp to trial bounds and sort
tStart = max(0, min(T, tStart));
tEnd   = max(0, min(T, tEnd));
if tEnd < tStart
    tmp = tStart; tStart = tEnd; tEnd = tmp;
end

tWindow = [tStart, tEnd];
used    = true;

if ishghandle(fh), close(fh); end
end
