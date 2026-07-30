function [] = TemplateMatchFiberData_FP_Optimized_TDTfs(FiberDataFileIDs,rawDataFileIDs,trimTime)
%________________________________________________________________________________________________________________________
% Purpose (XCORR ONLY, NO REFINEMENT):
%   Sync TDT (FiberData) with LabVIEW (RawData) using duplicated force/pressure sensor.
%
% REQUIRED BEHAVIOR (per your constraints):
%   - XCORR is done at analogFs (LabVIEW Fs) so the applied shift is EXACT integer samples @ analogFs.
%   - NEVER auto-window. Manual window is REQUIRED.
%   - If a saved manual window exists: reuse it (do NOT reselect) unless forceReselectWindow = true.
%   - Pick the best lag ALWAYS using max(r) (NOT max(abs(r))).
%   - Apply ADVANCE/DELAY to LabVIEW ONLY based on lag sign.
%   - No subsample refinement, no interpolation shifting (only integer sample indexing).
%   - Verification plots: RAW (selected window), CORRECTED overlay (same window), XCORR curve.
%   - Do NOT show diff segment plot.
%
% Notes:
%   - Because TDT pressure Fs is lower than analogFs, we resample TDT pressure -> analogFs
%     for xcorr and plotting comparisons in the LabVIEW grid.
%________________________________________________________________________________________________________________________

% --------------------------- USER TUNABLES ------------------------------
maxLag_sec              = 10;

useManualWindow          = true;   %#ok<NASGU>  % kept for readability; must be true
reuseSavedManualWin      = true;
forceReselectWindow      = false;  % set true to reselect even if a saved window exists
minWindow_sec            = 5;

useCoeffNorm             = true;
detrendConst             = true;

useDiffForXCorr           = true;   % your "diff is intentional"
saveVerifyFig             = true;
% ------------------------------------------------------------------------

for aa = 1:size(rawDataFileIDs,1)
    rawDataFileID   = strtrim(rawDataFileIDs(aa,:));
    fiberDataFileID = strtrim(FiberDataFileIDs(aa,:));

    load(fiberDataFileID,'FiberData');
    load(rawDataFileID,'RawData');

    disp(['Correcting offset in file ' num2str(aa) ' of ' num2str(size(rawDataFileIDs,1)) '...']); disp(' ');

    [animalID,~,fileID] = GetFileInfo_FP(rawDataFileID);

    analogFs = RawData.notes.analogSamplingRate;
    whiskFs  = RawData.notes.whiskCamSamplingRate;
    pupilFs  = RawData.notes.pupilCamSamplingRate;
    tdtFs    = FiberData.params.DataFs;

    trialDuration = RawData.notes.trialDuration_long;

    % =====================================================================================
    % Optional: keep your original "zero stim during removed window"
    % =====================================================================================
    if isfield(FiberData.params,'WData') == 1
        startSample = (analogFs*(FiberData.params.WData.StartDataRemove + trimTime)) + 1;
        endSample   = (analogFs*(FiberData.params.WData.EndDataRemove   + trimTime));
        startSample = max(1,round(startSample));
        endSample   = min(length(RawData.data.stimulations_long),round(endSample));
        if startSample < endSample
            stimLong = RawData.data.stimulations_long;
            stimLong(startSample:endSample) = 0;
            RawData.data.stimulations_long = stimLong;
        end
    end

    % =====================================================================================
    % Build sync signals in ANALOG GRID (analogFs)
    % =====================================================================================
    if ~isfield(FiberData,'pressureSensor')
        error('Missing FiberData.pressureSensor in %s', fiberDataFileID);
    end
    if ~isfield(RawData,'data') || ~isfield(RawData.data,'forceSensor_long')
        error('Missing RawData.data.forceSensor_long in %s', rawDataFileID);
    end

    % TDT pressure (low Fs) -> resample to analogFs for xcorr
    tdtPressure_native = FiberData.pressureSensor(:);
    tdtPressure_rs     = resample(tdtPressure_native, analogFs, tdtFs);  % now @ analogFs

    lvForce_native     = RawData.data.forceSensor_long(:);              % already @ analogFs

    % Clip to common length
    L = min(numel(tdtPressure_rs), numel(lvForce_native));
    tdtPressure = tdtPressure_rs(1:L);
    lvForce     = lvForce_native(1:L);

    tSync = (0:L-1).'/analogFs;

    % =====================================================================================
    % Manual window (MUST exist; never auto)
    % =====================================================================================
    loadedWindow = false;
    sidecarFile  = [rawDataFileID '_XCorrManualWindow.mat'];

    if reuseSavedManualWin && ~forceReselectWindow
        if exist(sidecarFile,'file') == 2
            S = load(sidecarFile,'xcorrWindow');
            if isfield(S,'xcorrWindow') && isfield(S.xcorrWindow,'startT') && isfield(S.xcorrWindow,'endT')
                startT = S.xcorrWindow.startT;
                endT   = S.xcorrWindow.endT;
                loadedWindow = true;
            end
        end

        if ~loadedWindow && isfield(RawData,'notes') && isfield(RawData.notes,'xcorr_manualWindow')
            MW = RawData.notes.xcorr_manualWindow;
            if isfield(MW,'startT') && isfield(MW,'endT')
                startT = MW.startT;
                endT   = MW.endT;
                loadedWindow = true;
            end
        end

        if loadedWindow
            startT = max(0, min(startT, tSync(end)));
            endT   = max(0, min(endT,   tSync(end)));
            if endT <= startT
                error('Saved manual window is invalid (endT <= startT). Delete sidecar or set forceReselectWindow=true.');
            end
            if (endT - startT) < minWindow_sec
                error('Saved manual window is too short (%.3f s < %.3f s). Delete sidecar or set forceReselectWindow=true.', ...
                    (endT-startT), minWindow_sec);
            end
            disp(sprintf('Reusing saved manual window: startT=%.3f s, endT=%.3f s', startT, endT));
        end
    end

    if ~loadedWindow
        % No fallback allowed: force manual selection
        hSel  = figure('Name',[animalID ' ' fileID ' - SELECT SYNC WINDOW (ANALOG FS)'], 'Color','w');
        axSel = axes('Parent',hSel); %#ok<LAXES>
        plot(axSel, tSync, tdtPressure, 'k'); hold(axSel,'on')
        plot(axSel, tSync, lvForce, 'r');
        xlabel(axSel,'Time (s)'); ylabel(axSel,'A.U.');
        title(axSel, {'HORIZONTAL zoom ON (x-only).', ...
                      'Zoom/pan to isolate ONE event, press ENTER, then click START and END.'});
        axis(axSel,'tight')
        legend(axSel, {'TDT pressure (resampled->analogFs)','LV force (analogFs)'}, 'Location','best');

        z = zoom(hSel); set(z,'Enable','on','Direction','in','Motion','horizontal');
        p = pan(hSel);  set(p,'Enable','on');

        disp('Selection figure: horizontal zoom ON.');
        disp('When ready, press ENTER in the Command Window, then click START and END on the plot.');
        pause;

        set(z,'Enable','off');
        set(p,'Enable','off');

        [xClick,~] = ginput(2);
        if numel(xClick) ~= 2
            if isvalid(hSel); close(hSel); end
            error('Manual window selection failed (need exactly 2 clicks). No fallback.');
        end
        xClick = sort(xClick(:));

        startT = max(0, xClick(1));
        endT   = min(tSync(end), xClick(2));

        if isvalid(hSel); close(hSel); end

        if (endT - startT) < minWindow_sec
            error('Selected window too short (%.3f s). No fallback.', (endT-startT));
        end

        xcorrWindow = struct();
        xcorrWindow.startT = startT;
        xcorrWindow.endT   = endT;
        xcorrWindow.fsUsed = analogFs;
        xcorrWindow.createdOn = datestr(now, 31);
        xcorrWindow.rawDataFileID   = rawDataFileID;
        xcorrWindow.fiberDataFileID = fiberDataFileID;

        RawData.notes.xcorr_manualWindow = xcorrWindow;

        try
            save(sidecarFile,'xcorrWindow','-v7');
        catch ME
            warning('Could not save sidecar manual-window file: %s', ME.message);
        end
    end

    % Window indices at analogFs
    q1 = max(1, round(startT*analogFs)+1);
    q2 = min(L, round(endT*analogFs)+1);
    if q2 <= q1
        error('Window indices invalid after conversion (q2<=q1).');
    end

    % =====================================================================================
    % Extract segment (RAW for plotting; PROC for xcorr)
    % =====================================================================================
    lvSeg_raw = lvForce(q1:q2);
    tdSeg_raw = tdtPressure(q1:q2);
    tSeg      = (0:numel(tdSeg_raw)-1).'/analogFs;

    lvSeg = lvSeg_raw;
    tdSeg = tdSeg_raw;

    if detrendConst
        lvSeg = detrend(lvSeg,'constant');
        tdSeg = detrend(tdSeg,'constant');
    end

    if useDiffForXCorr
        lvSeg = diff(lvSeg);
        tdSeg = diff(tdSeg);
    end

    % =====================================================================================
    % XCORR lag at ANALOG FS (INTEGER lag in the same grid we will shift)
    % =====================================================================================
    maxLag = round(maxLag_sec*analogFs);
    if useCoeffNorm
        [r,lags] = xcorr(lvSeg, tdSeg, maxLag, 'coeff');
    else
        [r,lags] = xcorr(lvSeg, tdSeg, maxLag);
    end

    % Pick the best lag ALWAYS (actual correlation peak)
    [~, idx] = max(r);
    lag_samp_analog = lags(idx);              % integer samples @ analogFs
    lag_sec         = lag_samp_analog/analogFs;

    if abs(lag_samp_analog) >= maxLag
        warning('XCorr lag hit maxLag boundary (%.3fs). Increase maxLag_sec.', maxLag_sec);
    end

    fprintf('\n=== %s %s (XCorr @ analogFs=%.6f Hz) ===\n', animalID, fileID, analogFs);
    fprintf('XCORR lag: %8d samp  (%+.6f s)\n', lag_samp_analog, lag_sec);

    % Interpretation for xcorr(lv, td):
    %   lag > 0  => LV lags TDT => ADVANCE LV by lag samples
    %   lag < 0  => LV leads TDT => DELAY   LV by |lag| samples
    if lag_samp_analog >= 0
        shiftMode = 'advance';
        shift_samp_analog = lag_samp_analog;
    else
        shiftMode = 'delay';
        shift_samp_analog = abs(lag_samp_analog);
    end

    fprintf('Applying shift to LabVIEW ONLY: %s by %d samples @ analogFs (%.3f ms)\n', ...
        shiftMode, shift_samp_analog, 1000*(shift_samp_analog/analogFs));

    % =====================================================================================
    % SHIFT LabVIEW streams by EXACT integer samples @ each Fs (no interpolation shifting)
    % =====================================================================================
    % Analog streams
    labviewFields = {'cortical_LH','cortical_RH','EMG','forceSensor','stimulations'};
    for cc = 1:numel(labviewFields)
        longField = [labviewFields{cc} '_long'];
        if ~isfield(RawData.data, longField)
            warning('Missing RawData.data.%s, skipping.', longField);
            continue;
        end

        x = asrow(RawData.data.(longField));
        x = shift_by_samples(x, shift_samp_analog, shiftMode, 0);

        if strcmpi(labviewFields{cc},'stimulations')
            x = round(x);
        end

        RawData.data.(labviewFields{cc}) = trim_to_duration(x, analogFs, trimTime, trialDuration);
    end

    % Whisker: convert applied seconds to whiskFs samples (still integer)
    if isfield(RawData.data,'whiskerAngle_long')
        x = asrow(RawData.data.whiskerAngle_long);
        shift_samp_whisk = round((shift_samp_analog/analogFs) * whiskFs);
        x = shift_by_samples(x, shift_samp_whisk, shiftMode, 0);
        RawData.data.whiskerAngle = trim_to_duration(x, whiskFs, trimTime, trialDuration);
    end

    % Pupil: convert applied seconds to pupilFs samples (still integer)
    if isfield(RawData.data,'Pupil') && isfield(RawData.data.Pupil,'diameter')
        shift_samp_pupil = round((shift_samp_analog/analogFs) * pupilFs);

        x = asrow(RawData.data.Pupil.diameter);
        x = shift_by_samples(x, shift_samp_pupil, shiftMode, 0);
        RawData.data.pupilDiameter = trim_to_duration(x, pupilFs, trimTime, trialDuration);

        if isfield(RawData.data.Pupil,'movement')
            xm = asrow(RawData.data.Pupil.movement);
            xm = shift_by_samples(xm, shift_samp_pupil, shiftMode, 0);
            RawData.data.pupilMovement = trim_to_duration(xm, pupilFs, trimTime, trialDuration);
        end
    end

    % =====================================================================================
    % Insert TDT signals (no shifting)
    % =====================================================================================
    if isfield(RawData.data,'NE');  RawData.data = rmfield(RawData.data,'NE');  end
    if isfield(RawData.data,'ACh'); RawData.data = rmfield(RawData.data,'ACh'); end

    tdtFields = {'NE','ACh'};
    tdtSub    = {'dFF0_p','dFF0_z'};
    for cc = 1:numel(tdtFields)
        if ~isfield(FiberData, tdtFields{cc}), continue; end
        for dd = 1:numel(tdtSub)
            if ~isfield(FiberData.(tdtFields{cc}), tdtSub{dd}), continue; end
            subsub = fieldnames(FiberData.(tdtFields{cc}).(tdtSub{dd}))';
            for nn = 1:numel(subsub)
                sig = FiberData.(tdtFields{cc}).(tdtSub{dd}).(subsub{nn});
                RawData.data.(tdtFields{cc}).(tdtSub{dd}).(subsub{nn}) = ...
                    trim_to_duration(asrow(sig), tdtFs, trimTime, trialDuration);
            end
        end
    end

    if isfield(FiberData,'pressureSensor')
        RawData.data.pressureSensor = trim_to_duration(asrow(FiberData.pressureSensor), tdtFs, trimTime, trialDuration);
    end

    % =====================================================================================
    % Notes + save RawData
    % =====================================================================================
    RawData.notes.offsetCorrect = true;
    RawData.notes.trimTime      = trimTime;

    RawData.notes.xcorrFs_used          = analogFs;
    RawData.notes.maxLag_sec_xcorr      = maxLag_sec;
    RawData.notes.manualWindow_xcorr    = true;
    RawData.notes.segment_startEndT_sec = [startT endT];

    RawData.notes.useDiffForXCorr       = useDiffForXCorr;
    RawData.notes.detrendConst_xcorr    = detrendConst;
    RawData.notes.useCoeffNorm_xcorr    = useCoeffNorm;

    RawData.notes.lag_xcorr_samp_analog = lag_samp_analog;
    RawData.notes.lag_xcorr_sec         = lag_sec;

    RawData.notes.shift_mode            = shiftMode;
    RawData.notes.shift_samp_analog     = shift_samp_analog;
    RawData.notes.shift_sec_applied     = shift_samp_analog/analogFs;

    save(rawDataFileID,'RawData','-v7.3');

    % =====================================================================================
    % Verification figure (RAW overlay + CORRECTED overlay + xcorr curve)
    % =====================================================================================
    if saveVerifyFig
        % Build corrected force in analog grid for direct comparison to resampled pressure
        lvCorr = RawData.data.forceSensor(:);                     % trimmed @ analogFs
        tdCorr = resample(RawData.data.pressureSensor(:), analogFs, tdtFs); % trimmed pressure -> analogFs

        Lc = min(numel(lvCorr), numel(tdCorr));
        lvCorr = lvCorr(1:Lc);
        tdCorr = tdCorr(1:Lc);

        % Convert original window into trimmed-time window:
        % trimmed vectors start at t = trimTime in original clock, so subtract trimTime
        startT_corr = max(0, startT - trimTime);
        endT_corr   = max(0, endT   - trimTime);

        q1c = max(1, round(startT_corr*analogFs)+1);
        q2c = min(Lc, round(endT_corr*analogFs)+1);
        if q2c <= q1c
            error('Trim-adjusted window invalid for verification plot (q2c<=q1c).');
        end

        lvCorr_seg = lvCorr(q1c:q2c);
        tdCorr_seg = tdCorr(q1c:q2c);
        tCorr_seg  = (0:numel(tdCorr_seg)-1).'/analogFs;

        hFig = figure('Name',[animalID ' ' fileID ' - XCorr Sync Verify (analogFs)'], 'Color','w');

        subplot(3,1,1);
        plot(tSeg, tdSeg_raw, 'k'); hold on
        plot(tSeg, lvSeg_raw, 'r');
        xlabel('Time (s)'); ylabel('A.U.');
        title('RAW selected window (both @ analogFs; TDT pressure resampled)');
        axis tight; legend('TDT pressure (rs->analogFs)','LV force (analogFs)','Location','best'); set(gca,'TickLength',[0,0])

        subplot(3,1,2);
        plot(tCorr_seg, tdCorr_seg, 'k'); hold on
        plot(tCorr_seg, lvCorr_seg, 'r');
        xlabel('Time (s)'); ylabel('A.U.');
        title(sprintf('CORRECTED overlay (same window) | applied %s by %d samp (%.3f ms)', ...
            shiftMode, shift_samp_analog, 1000*(shift_samp_analog/analogFs)));
        axis tight; legend('TDT pressure (trimmed, rs->analogFs)','LV force (shifted+trimmed)','Location','best');
        set(gca,'TickLength',[0,0])

        subplot(3,1,3);
        plot(lags/analogFs, r, 'k'); hold on
        xline(lag_sec,'b--');
        xlabel('Lag (s)'); ylabel('xcorr');
        title(sprintf('xcorr (analogFs) | lag=%+.6f s (%+d samp)', lag_sec, lag_samp_analog));
        axis tight; legend('xcorr','chosen lag','Location','best'); set(gca,'TickLength',[0,0])

        drawnow;

        % --- Save to <AnimalID>/Figures/XCorr Shift ---
        basePath = '';
        try
            basePath = fileparts(rawDataFileID);
        catch
            basePath = pwd;
        end
        if isempty(basePath) || ~isfolder(basePath)
            basePath = pwd;
        end

        pathParts = strsplit(basePath, filesep);
        idxA = find(strcmpi(pathParts, animalID), 1, 'last');

        if isempty(idxA)
            warning('Could not locate AnimalID folder "%s" in path: %s. Saving figure next to rawDataFileID instead.', animalID, basePath);
            figDir = fullfile(fileparts(rawDataFileID), 'Figures', 'XCorr Shift');
        else
            animalRoot = strjoin(pathParts(1:idxA), filesep);
            figDir = fullfile(animalRoot, 'Figures', 'XCorr Shift');
        end

        if ~exist(figDir,'dir'); mkdir(figDir); end

        figName = sprintf('%s_%s_XCorrShift_AnalogXCorr.fig', animalID, fileID);
        figPath = fullfile(figDir, figName);

        try
            savefig(hFig, figPath);
        catch ME
            warning('savefig failed (%s). Trying saveas fallback...', ME.message);
            try
                saveas(hFig, figPath);
            catch ME2
                warning('saveas also failed: %s', ME2.message);
            end
        end
        close(hFig);
    end

end

end

%% ===================== helpers =====================

function y = asrow(x)
if isempty(x), y = x; return; end
y = reshape(x,1,[]);
end

function y = trim_to_duration(x, Fs, trimTime, trialDuration)
x = asrow(x);
startIdx = max(1, round(trimTime*Fs) + 1);
endIdx   = min(numel(x), round((trialDuration - trimTime)*Fs));
if endIdx < startIdx
    idx = min(startIdx, numel(x));
    y = x(idx);
else
    y = x(startIdx:endIdx);
end
y = asrow(y);
end

function y = shift_by_samples(x, shift_samp, shiftMode, fillVal)
% Shift a vector by an integer number of samples (NO interpolation).
% fillVal defaults to 0.
%
% advance: y(t) = x(t + shift_samp)
% delay:   y(t) = x(t - shift_samp)

if nargin < 4 || isempty(fillVal)
    fillVal = 0;
end

x = asrow(x);
N = numel(x);

shift_samp = round(abs(shift_samp));

if shift_samp == 0
    y = x;
    return;
end

switch lower(shiftMode)
    case 'advance'
        if shift_samp >= N
            y = fillVal * ones(1,N);
        else
            y = [x(1+shift_samp:end), fillVal * ones(1,shift_samp)];
        end

    case 'delay'
        if shift_samp >= N
            y = fillVal * ones(1,N);
        else
            y = [fillVal * ones(1,shift_samp), x(1:end-shift_samp)];
        end

    otherwise
        error('shiftMode must be ''advance'' or ''delay''.');
end

y = asrow(y);
end
