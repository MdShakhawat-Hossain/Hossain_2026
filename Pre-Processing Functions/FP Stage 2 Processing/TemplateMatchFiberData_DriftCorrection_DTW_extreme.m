function [] = TemplateMatchFiberData_DriftCorrection_DTW_extreme(FiberDataFileIDs,rawDataFileIDs,trimTime,varargin)
%==========================================================================================
% Synchronize LabVIEW (RawData) and TDT (FiberData) using duplicated force/pressure sensor.
%
% Core behavior (UNCHANGED when useNonlinearDriftFit=false):
%   1) Coarse XCorr at analogFs (LabVIEW sampling rate).
%      - TDT pressure is resampled to analogFs only for xcorr + verification.
%      - XCorr uses LOW-PASS FILTERED signals (zero-phase), not diff.
%      - Best lag is chosen using max(abs(r)) by default (handles polarity inversion).
%      - Manual window is required. Reuse saved window unless forceReselectWindow = true.
%   2) Apply integer-sample ADVANCE/DELAY shift to LabVIEW streams only (no interpolation).
%      - Shift is applied before trimming; trimming is applied afterward.
%   3) Insert TDT signals (NE/ACh/pressure) trimmed to the same duration.
%   4) Drift correction using DTW:
%      - Default: DTW every 5 minutes on 60s windows, robust linear dt~t.
%      - Extreme mode (useNonlinearDriftFit=true):
%           * DTW every 2 minutes on 60s windows
%           * ALWAYS include DTW window using the very first samples AND the very last samples
%           * piecewise LINEAR drift segments based on DTW dot jumps (>=300ms)
%             + fill gaps for warping, but record where gaps were (gapMaskA)
%   5) Figures saved as PNG. RawData saved ONLY AFTER figures are saved.
%
% IMPORTANT FIXES (vs your posted extreme code):
%   - Remove "fake anchoring" (no endpoint overwrites inside segments).
%   - Use the SAME stable warp as your working version:
%         * clamp dt support (no dt extrap runaway)
%         * reflect padding to prevent endpoint pinning -> avoids flat/straight-line output
%         * linear interpolation (predictable)
%   - Keep "no NaNs in applied warp"; gaps are recorded in dtModel.gapMaskA.
%==========================================================================================

% ---------------- parse optional args ----------------
pNV = inputParser;
pNV.addParameter('useNonlinearDriftFit', false, @(x)islogical(x) || isnumeric(x));
pNV.addParameter('nonlinearStep_sec', 120, @(x)isnumeric(x) && isscalar(x) && x>0); % DTW step when extreme mode
pNV.addParameter('rejectHighDist_prct', 80, @(x)isnumeric(x) && isscalar(x) && x>=50 && x<=100); %#ok<NASGU>
pNV.addParameter('rejectHighIQR_prct', 80, @(x)isnumeric(x) && isscalar(x) && x>=50 && x<=100);  %#ok<NASGU>
pNV.addParameter('maxNumChangePts', 4, @(x)isnumeric(x) && isscalar(x) && x>=0); %#ok<NASGU>
pNV.addParameter('minKeepFrac', 0.60, @(x)isnumeric(x) && isscalar(x) && x>0 && x<=1);
pNV.parse(varargin{:});
useNonlinearDriftFit  = logical(pNV.Results.useNonlinearDriftFit);
nonlinearStep_sec     = pNV.Results.nonlinearStep_sec;
minKeepFrac           = pNV.Results.minKeepFrac;

% --------------------------- USER TUNABLES ------------------------------
% XCORR (coarse)
maxLag_sec              = 10;
reuseSavedManualWin      = true;
forceReselectWindow      = false;
minWindow_sec            = 5;
useCoeffNorm             = true;
detrendConst             = true;

% XCORR preprocessing (LPF for clearer peak)
xcorr_lpfOrder           = 3;
xcorr_lpfCutoff_Hz       = 12;
chooseAbsPeak_coarse     = true;

% Drift correction (DTW)
doDriftCorrection        = true;

dtwFs                    = 30;
dtw_winDur_sec           = 60;
dtw_step_sec             = 300;    % default every 5 minutes (overridden by extreme mode)
dtw_lpfOrder             = 3;
dtw_lpfCutoff_Hz         = 3;

dtw_radius_sec           = 6;      % optional constraint
dtw_useZscore            = true;

% Drift model / application controls
drift_strength           = 1.0;
drift_max_ppm            = 400;    % clamp slope magnitude (ppm). Set inf to disable.

% Figures
makeFig1_xcorr           = true;
makeFig2_drift           = true;
makeFig3_overlays        = true;
makeFig4_NE_ACh          = true;

saveFigFiles             = true;

% Fig3
fig3_show_sec            = 30;
fig3_plotFs              = 1000;
fig3_pick_spacing_sec    = 12*60;
fig3_avoidAnchor_sec     = 120;

% Fig4
fig4_win_sec    = 30;
fig4_plotFs     = 30;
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

    %======================================================================================
    % Optional: keep your original "zero stim during removed window"
    %======================================================================================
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

    %======================================================================================
    % Build sync signals on ANALOG grid (analogFs)
    %======================================================================================
    if ~isfield(FiberData,'pressureSensor')
        error('Missing FiberData.pressureSensor in %s', fiberDataFileID);
    end
    if ~isfield(RawData,'data') || ~isfield(RawData.data,'forceSensor_long')
        error('Missing RawData.data.forceSensor_long in %s', rawDataFileID);
    end

    lvForce_native   = double(RawData.data.forceSensor_long(:));      % analogFs
    tdtPress_native  = double(FiberData.pressureSensor(:));           % tdtFs

    % resample TDT pressure -> analogFs for xcorr
    tdtPress_rs = resample(tdtPress_native, analogFs, tdtFs);

    L = min(numel(lvForce_native), numel(tdtPress_rs));
    lvForce = lvForce_native(1:L);
    tdPress = tdtPress_rs(1:L);
    tSync   = (0:L-1).'/analogFs;

    %======================================================================================
    % Manual window: reuse saved unless forceReselectWindow = true
    %======================================================================================
    sidecarFile  = [rawDataFileID '_XCorrManualWindow.mat'];
    loadedWindow = false;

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

            if endT <= startT || (endT-startT) < minWindow_sec
                warning('Saved manual window invalid/too short. Reselecting now.');
                loadedWindow = false;
            else
                disp(sprintf('Reusing saved manual window: startT=%.3f s, endT=%.3f s', startT, endT));
            end
        end
    end

    if ~loadedWindow
        maxAttempts = 3;
        attempt = 0;
        gotValid = false;

        while ~gotValid && attempt < maxAttempts
            attempt = attempt + 1;

            hSel = figure('Name',[animalID ' ' fileID ' - SELECT XCORR WINDOW (analogFs)'], 'Color','w');
            axSel = axes('Parent',hSel); %#ok<LAXES>
            plot(axSel, tSync, tdPress, 'k'); hold(axSel,'on');
            plot(axSel, tSync, lvForce, 'r');
            xlabel(axSel,'Time (s)'); ylabel(axSel,'A.U.');
            title(axSel, {'Horizontal zoom ON (x-only).', ...
                'Zoom/pan to isolate ONE event, press ENTER in Command Window, then click START and END.'});
            axis(axSel,'tight');
            lgd1 = legend(axSel, {'TDT pressure (resampled->analogFs)','LabView force (analogFs)'}, 'Location','best');
            lgd1.ItemTokenSize = [10, 18];

            z = zoom(hSel); set(z,'Enable','on','Direction','in','Motion','horizontal');
            pz = pan(hSel); set(pz,'Enable','on');

            disp('Selection figure: horizontal zoom ON. Press ENTER, then click START and END.');
            pause;

            set(z,'Enable','off'); set(pz,'Enable','off');

            [xClick,~] = ginput(2);

            if numel(xClick) ~= 2
                if isvalid(hSel), close(hSel); end
                fprintf(2, 'Need exactly 2 clicks. Try again. (Attempt %d/%d)\n', attempt, maxAttempts);
                if attempt >= maxAttempts
                    error('Manual window selection failed after %d attempts.', maxAttempts);
                end
                continue;
            end

            xClick = sort(xClick(:));
            startT_try = max(0, xClick(1));
            endT_try   = min(tSync(end), xClick(2));

            if isvalid(hSel), close(hSel); end

            if (endT_try-startT_try) < minWindow_sec
                fprintf(2, 'Selected window too short (%.3f s). Must be >= %.3f s. (Attempt %d/%d)\n', ...
                    (endT_try-startT_try), minWindow_sec, attempt, maxAttempts);
                if attempt >= maxAttempts
                    error('Selected window too short after %d attempts.', maxAttempts);
                end
                continue;
            end

            startT = startT_try;
            endT   = endT_try;
            gotValid = true;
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

    q1 = max(1, round(startT*analogFs)+1);
    q2 = min(L, round(endT*analogFs)+1);
    if q2 <= q1
        error('Window indices invalid (q2<=q1).');
    end

    %======================================================================================
    % Extract RAW segment (for plotting) + LPF segment (for xcorr)
    %======================================================================================
    lvSeg_raw = lvForce(q1:q2);
    tdSeg_raw = tdPress(q1:q2);
    tSeg      = (0:numel(tdSeg_raw)-1).'/analogFs;

    lvSeg = lvSeg_raw;
    tdSeg = tdSeg_raw;

    if detrendConst
        lvSeg = detrend(lvSeg,'constant');
        tdSeg = detrend(tdSeg,'constant');
    end

    lvSeg_f = lowpass_filtfilt(lvSeg, analogFs, xcorr_lpfCutoff_Hz, xcorr_lpfOrder);
    tdSeg_f = lowpass_filtfilt(tdSeg, analogFs, xcorr_lpfCutoff_Hz, xcorr_lpfOrder);

    %======================================================================================
    % XCORR (analogFs): choose best lag
    %======================================================================================
    maxLag = round(maxLag_sec*analogFs);
    if useCoeffNorm
        [r,lags] = xcorr(lvSeg_f, tdSeg_f, maxLag, 'coeff');
    else
        [r,lags] = xcorr(lvSeg_f, tdSeg_f, maxLag);
    end

    if chooseAbsPeak_coarse
        [~, idx] = max(abs(r));
    else
        [~, idx] = max(r);
    end

    lag_samp_analog = lags(idx);
    lag_sec         = lag_samp_analog/analogFs;
    peakSign        = sign(r(idx)); if peakSign==0, peakSign=1; end

    fprintf('\n=== %s %s (XCorr @ analogFs=%.6f Hz) ===\n', animalID, fileID, analogFs);
    fprintf('XCORR lag: %8d samp  (%+.6f s) | peak sign: %+d\n', lag_samp_analog, lag_sec, peakSign);

    if lag_samp_analog >= 0
        shiftMode = 'advance';
        shift_samp_analog = lag_samp_analog;
    else
        shiftMode = 'delay';
        shift_samp_analog = abs(lag_samp_analog);
    end

    fprintf('Applying coarse shift to LabVIEW ONLY: %s by %d samples @ analogFs (%.3f ms)\n', ...
        shiftMode, shift_samp_analog, 1000*(shift_samp_analog/analogFs));

    %======================================================================================
    % SHIFT LabVIEW streams by integer samples, then trim
    %======================================================================================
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

    % Whisker
    if isfield(RawData.data,'whiskerAngle_long')
        x = asrow(RawData.data.whiskerAngle_long);
        shift_samp_whisk = round((shift_samp_analog/analogFs) * whiskFs);
        x = shift_by_samples(x, shift_samp_whisk, shiftMode, 0);
        RawData.data.whiskerAngle = trim_to_duration(x, whiskFs, trimTime, trialDuration);
    end

    % Pupil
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

    %======================================================================================
    % Insert TDT signals (trim only)
    %======================================================================================
    if isfield(RawData.data,'NE');  RawData.data = rmfield(RawData.data,'NE');  end
    if isfield(RawData.data,'ACh'); RawData.data = rmfield(RawData.data,'ACh'); end

    tdtFields = {'NE','ACh'};
    tdtSub    = {'dFF0_p','dFF0_z','expC_p'};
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

    % Store uncorrected trimmed pressure
    pressU_TDT_trim = trim_to_duration(asrow(FiberData.pressureSensor), tdtFs, trimTime, trialDuration);
    RawData.data.pressureSensor = pressU_TDT_trim(:);

    %======================================================================================
    % DRIFT correction using DTW
    %======================================================================================
    driftInfo = struct();
    dtwInfo   = struct();

    if doDriftCorrection
        RawData.data.pressureSensor_preDrift = RawData.data.pressureSensor;

        NE_pre  = [];
        ACh_pre = [];
        if isfield(RawData.data,'NE') && isfield(RawData.data.NE,'dFF0_p') && isfield(RawData.data.NE.dFF0_p,'F465')
            NE_pre = double(RawData.data.NE.dFF0_p.F465(:));
        end
        if isfield(RawData.data,'ACh') && isfield(RawData.data.ACh,'dFF0_p') && isfield(RawData.data.ACh.dFF0_p,'F465')
            ACh_pre = double(RawData.data.ACh.dFF0_p.F465(:));
        end

        force_trim = double(RawData.data.forceSensor(:));         % analogFs (trimmed)
        pressU_TDT  = double(RawData.data.pressureSensor(:));     % tdtFs (trimmed)

        % DTW step override in extreme mode
        dtw_step_eff = dtw_step_sec;
        if useNonlinearDriftFit
            dtw_step_eff = nonlinearStep_sec;
        end

        [pressCorr_TDT, dtModel, dtwInfo] = correct_tdt_by_dtw_drift( ...
            force_trim, analogFs, pressU_TDT, tdtFs, ...
            dtwFs, dtw_winDur_sec, dtw_step_eff, ...
            dtw_lpfOrder, dtw_lpfCutoff_Hz, dtw_useZscore, ...
            dtw_radius_sec, drift_strength, drift_max_ppm, ...
            'useNonlinearFit', useNonlinearDriftFit, ...
            'nonlinearStep_sec', nonlinearStep_sec, ...
            'robustIters', 3, ...
            'minKeepFrac', minKeepFrac, ...
            'forceDtwEndpoints', true, ...
            'segmentOnLagJumps', useNonlinearDriftFit, ...
            'lagJumpThresh_sec', 0.200); % 300 ms

        RawData.data.pressureSensor = pressCorr_TDT(:);

        % Apply same warp to ALL TDT signals (including NE/ACh)
        tA_drift  = dtModel.tA(:);
        dtA_drift = dtModel.dt_full(:);
        warpTDT = @(xT) apply_timevarying_shift_to_TDT_singlepass_stable(double(xT(:)), tdtFs, tA_drift, dtA_drift);

        tdtFields = {'NE','ACh'};
        tdtSub    = {'dFF0_p','dFF0_z','expC_p'};
        for cc = 1:numel(tdtFields)
            f1 = tdtFields{cc};
            if ~isfield(RawData.data, f1), continue; end
            for dd = 1:numel(tdtSub)
                f2 = tdtSub{dd};
                if ~isfield(RawData.data.(f1), f2), continue; end
                chans = fieldnames(RawData.data.(f1).(f2))';
                for nn = 1:numel(chans)
                    ch = chans{nn};
                    sig = RawData.data.(f1).(f2).(ch);
                    RawData.data.(f1).(f2).(ch) = warpTDT(sig);
                end
            end
        end

        NE_post  = [];
        ACh_post = [];
        if isfield(RawData.data,'NE') && isfield(RawData.data.NE,'dFF0_p') && isfield(RawData.data.NE.dFF0_p,'F465')
            NE_post = double(RawData.data.NE.dFF0_p.F465(:));
        end
        if isfield(RawData.data,'ACh') && isfield(RawData.data.ACh,'dFF0_p') && isfield(RawData.data.ACh.dFF0_p,'F465')
            ACh_post = double(RawData.data.ACh.dFF0_p.F465(:));
        end

        driftInfo.enabled = true;
        driftInfo.dtModel = dtModel;
        driftInfo.dtwInfo = dtwInfo;
        driftInfo.useNonlinearDriftFit = useNonlinearDriftFit;
        driftInfo.description = 'DTW drift: LPF+resample, DTW windows, piecewise-linear dt(t) in extreme mode, apply stable reflect-padded warp on TDT grid.';
    else
        driftInfo.enabled = false;
        NE_pre=[]; ACh_pre=[]; NE_post=[]; ACh_post=[];
    end

    %======================================================================================
    % Notes
    %======================================================================================
    RawData.notes.offsetCorrect         = true;
    RawData.notes.trimTime              = trimTime;
    RawData.notes.trialDuration_sec     = trialDuration - 2*trimTime;

    RawData.notes.xcorrFs_used          = analogFs;
    RawData.notes.maxLag_sec_xcorr      = maxLag_sec;
    RawData.notes.manualWindow_xcorr    = true;
    RawData.notes.segment_startEndT_sec = [startT endT];

    RawData.notes.xcorr_preprocess = struct( ...
        'method','LPF', ...
        'order',xcorr_lpfOrder, ...
        'cutoff_Hz',xcorr_lpfCutoff_Hz, ...
        'detrendConst',detrendConst, ...
        'useCoeffNorm',useCoeffNorm, ...
        'chooseAbsPeak',chooseAbsPeak_coarse);

    RawData.notes.lag_xcorr_samp_analog = lag_samp_analog;
    RawData.notes.lag_xcorr_sec         = lag_sec;

    RawData.notes.shift_mode            = shiftMode;
    RawData.notes.shift_samp_analog     = shift_samp_analog;
    RawData.notes.shift_sec_applied     = shift_samp_analog/analogFs;

    RawData.notes.driftCorrection = driftInfo;
    RawData.notes.TDT = FiberData.params;

    %======================================================================================
    % Figures (save PNG). RawData saved only after these.
    %======================================================================================
    figDir = find_fig_dir_animalRoot(rawDataFileID, animalID);

    % -------- Fig1: XCorr verification --------
    if makeFig1_xcorr
        h1 = figure('Name',[animalID ' ' fileID ' - Fig1 XCorr Verify'], 'Color','w');

        startT_corr = startT - trimTime;
        endT_corr   = endT   - trimTime;

        force_trimA = double(RawData.data.forceSensor(:)); % analogFs
        if isfield(RawData.data,'pressureSensor_preDrift')
            press_for_fig1 = double(RawData.data.pressureSensor_preDrift(:));
        else
            press_for_fig1 = double(RawData.data.pressureSensor(:));
        end
        press_trim_rs = resample(press_for_fig1, analogFs, tdtFs);

        Lc = min(numel(force_trimA), numel(press_trim_rs));
        force_trimA   = force_trimA(1:Lc);
        press_trim_rs = press_trim_rs(1:Lc);

        q1c = max(1, round(max(0,startT_corr)*analogFs)+1);
        q2c = min(Lc, round(max(0,endT_corr)*analogFs)+1);
        if q2c <= q1c
            q1c = 1; q2c = min(Lc, q1c + round((endT-startT)*analogFs));
        end

        force_corr_seg = force_trimA(q1c:q2c);
        press_corr_seg = press_trim_rs(q1c:q2c);
        tCorr_seg      = (0:numel(force_corr_seg)-1).'/analogFs;

        subplot(3,1,1);
        plot(tSeg, tdSeg_raw, 'k'); hold on
        plot(tSeg, lvSeg_raw, 'r');
        xlabel('Time (s)'); ylabel('Volts');
        title('Force sensors in selected window');
        lgd2 = legend('TDT','LabView','Location','best'); axis tight; set(gca,'TickLength',[0,0]); legend('boxoff');
        lgd2.ItemTokenSize = [10, 18];

        subplot(3,1,2);
        plot(tCorr_seg, press_corr_seg, 'k'); hold on
        plot(tCorr_seg, force_corr_seg, 'r');
        xlabel('Time (s)'); ylabel('Volts');
        title(sprintf('AFTER XCorr shift | LabVIEW %s %d samp', shiftMode, shift_samp_analog));
        lgd3 = legend('TDT','LabView','Location','best'); axis tight; set(gca,'TickLength',[0,0]); legend('boxoff');
        lgd3.ItemTokenSize = [10, 18];

        subplot(3,1,3);
        plot(lags/analogFs, r, 'k-'); hold on
        xline(lag_sec,'b-');
        xlabel('Lag (s)'); ylabel('xcorr');
        title(sprintf('xcorr | lag=%+.6f s (%+d samp) | peak sign %+d', lag_sec, lag_samp_analog, peakSign));
        lgd4 = legend('xcorr','chosen lag','Location','best'); axis tight; set(gca,'TickLength',[0,0]); legend('boxoff');
        lgd4.ItemTokenSize = [10, 18];

        drawnow;

        if saveFigFiles
            if ~exist(figDir,'dir'); mkdir(figDir); end
            save_fig_safely(h1, fullfile(figDir, sprintf('%s_%s_Fig1_XCorr.png', animalID, fileID)));
        end
        close(h1);
    end

    % -------- Fig2: DTW diagnostics --------
    if doDriftCorrection && makeFig2_drift
        dtModel2 = RawData.notes.driftCorrection.dtModel;
        dtwInfo2 = RawData.notes.driftCorrection.dtwInfo;

        h2 = figure('Name',[animalID ' ' fileID ' - Fig2 DTW Drift'], 'Color','w');

        if isfield(dtwInfo2,'fit_keep_mask')
            keep = dtwInfo2.fit_keep_mask(:);
            rej  = ~keep;
            plot(dtwInfo2.t_center_sec(keep), 1000*dtwInfo2.dt_window_sec(keep), 'ko', 'MarkerFaceColor','k'); hold on
            if any(rej)
                plot(dtwInfo2.t_center_sec(rej),  1000*dtwInfo2.dt_window_sec(rej),  'o', ...
                    'Color',[1 0.4 0.7], 'MarkerFaceColor',[1 0.4 0.7]); % pink
                lgdNames = {'DTW dt (fit-used)','DTW dt (fit-dropped)','Applied dt(t) fit'};
            else
                lgdNames = {'DTW dt','Applied dt(t) fit'};
            end
        else
            plot(dtwInfo2.t_center_sec, 1000*dtwInfo2.dt_window_sec, 'ko', 'MarkerFaceColor','k'); hold on
            lgdNames = {'dt per DTW window','Applied dt(t) fit'};
        end

        if isfield(dtModel2,'segFits') && ~isempty(dtModel2.segFits)
            for ss = 1:numel(dtModel2.segFits)
                idxA = dtModel2.segFits(ss).idxA;
                dt_raw_seg = dtModel2.segFits(ss).dt_fit_raw_seg(:);
                plot(dtModel2.tA(idxA), 1000*(-dtModel2.strength*dt_raw_seg), 'r-', 'LineWidth',2); hold on
            end
        else
            plot(dtModel2.tA, 1000*dtModel2.dt_full, 'r-', 'LineWidth',2);
        end

        if isfield(dtModel2,'gapMaskA') && any(dtModel2.gapMaskA(:))
            yL = ylim;
            gap = dtModel2.gapMaskA(:);
            tA2 = dtModel2.tA(:);
            d = diff([0; gap; 0]);
            starts = find(d==1);
            stops  = find(d==-1)-1;
            for k = 1:numel(starts)
                xs = [tA2(starts(k)) tA2(stops(k)) tA2(stops(k)) tA2(starts(k))];
                ys = [yL(1) yL(1) yL(2) yL(2)];
                patch(xs, ys, [0.9 0.9 0.9], 'EdgeColor','none', 'FaceAlpha',0.25);
            end
            uistack(findobj(gca,'Type','line'),'top');
        end

        ylabel('DTW-derived dt(t) (ms)');
        xlabel('Time (s)');
        title('Drift calculation using DTW (piecewise linear in extreme mode)');
        lgd5 = legend(lgdNames{:}, 'Location','northeast'); legend('boxoff');
        lgd5.ItemTokenSize = [10, 18];
        % set(gca,'TickLength',[0,0]);
        xlim([dtModel2.tA(1) dtModel2.tA(end)]);
        axis square
        grid on
        % ----- custom ticks -----
        % Y ticks every 200 ms
        yL = ylim;
        yStart = 200 * floor(yL(1)/200);
        yEnd   = 200 * ceil(yL(2)/200);
        yticks(yStart:200:yEnd);
        
        % X ticks every 300 s
        xL = xlim;
        xStart = 300 * floor(xL(1)/300);
        xEnd   = 300 * ceil(xL(2)/300);
        xticks(xStart:300:xEnd);

        if saveFigFiles
            if ~exist(figDir,'dir'); mkdir(figDir); end
            save_fig_safely(h2, fullfile(figDir, sprintf('%s_%s_Fig2_DTW_Drift.png', animalID, fileID)));
        end
        close(h2);
    end

    % -------- Fig3: overlays (~30 s, downsampled for plotting) --------
    if doDriftCorrection && makeFig3_overlays

        forceA = double(RawData.data.forceSensor(:)); % analogFs
        pressU = double(RawData.data.pressureSensor_preDrift(:)); % tdtFs
        pressC = double(RawData.data.pressureSensor(:));          % tdtFs

        forceP   = resample(forceA(:), fig3_plotFs, analogFs);
        pressU_P = resample(pressU(:), fig3_plotFs, tdtFs);
        pressC_P = resample(pressC(:), fig3_plotFs, tdtFs);

        Lp = min([numel(forceP), numel(pressU_P), numel(pressC_P)]);
        forceP   = forceP(1:Lp);
        pressU_P = pressU_P(1:Lp);
        pressC_P = pressC_P(1:Lp);
        tP       = (0:Lp-1).'/fig3_plotFs;

        tCenters = dtwInfo.t_center_sec(:);

        tPickAll = pick_timepoints_nonanchor(forceP, fig3_plotFs, tCenters, 2, ...
            fig3_pick_spacing_sec, fig3_avoidAnchor_sec, fig3_show_sec);

        if numel(tPickAll) < 2
            tFallback = linspace(fig3_show_sec/2, max(fig3_show_sec/2, tP(end)-fig3_show_sec/2), 2).';
            tPickAll = unique([tPickAll(:); tFallback(:)], 'stable');
            if numel(tPickAll) > 2, tPickAll = tPickAll(1:2); end
        end

        h3 = figure('Name',[animalID ' ' fileID ' - Fig3 DTW Verify 2x'], 'Color','w');
        set(h3,'Units','normalized','OuterPosition',[0 0 1 1]);
        sgtitle(sprintf('Representative overlays (%d s windows)', fig3_show_sec));

        for k = 1:2
            tc = tPickAll(k);

            i1 = max(1, round((tc - fig3_show_sec/2)*fig3_plotFs)+1);
            i2 = min(Lp, round((tc + fig3_show_sec/2)*fig3_plotFs)+1);

            tt    = tP(i1:i2);
            fSeg  = forceP(i1:i2);
            puSeg = pressU_P(i1:i2);
            pcSeg = pressC_P(i1:i2);

            subplot(1,2,k);
            plot(tt, fSeg ,  'k', 'LineWidth',0.8); hold on
            plot(tt, puSeg, 'Color',[0.6 0.6 0.6], 'LineWidth',0.8);
            plot(tt, pcSeg, 'r', 'LineWidth',0.8);

            xlabel('Time (s)'); ylabel('Volts');
            title(sprintf('t=%.0f s', tc));
            lgd6 = legend('LabView','TDT U','TDT corr','Location','northwest'); legend('boxoff');
            lgd6.ItemTokenSize = [10, 18];

            axis square; box off;
        end

        if saveFigFiles
            if ~exist(figDir,'dir'); mkdir(figDir); end
            print(h3, fullfile(figDir, sprintf('%s_%s_Fig3_DTWVerify_1x2.png', animalID, fileID)), '-dpng','-r300');
        end
        close(h3);
    end

    % -------- remove the pre drift correction copy from RawData --------
    if isfield(RawData.data,'pressureSensor_preDrift')
        RawData.data = rmfield(RawData.data,'pressureSensor_preDrift');
    end

    % -------- Fig4: NE/ACh F465 pre vs post drift correction --------
    if makeFig4_NE_ACh && exist('NE_pre','var') && ~isempty(NE_pre) && ~isempty(NE_post) && ~isempty(ACh_pre) && ~isempty(ACh_post)

        NEpreP  = resample(double(NE_pre),  fig4_plotFs, tdtFs);
        NEpostP = resample(double(NE_post), fig4_plotFs, tdtFs);
        ApreP   = resample(double(ACh_pre), fig4_plotFs, tdtFs);
        ApostP  = resample(double(ACh_post),fig4_plotFs, tdtFs);

        Lp2 = min([numel(NEpreP), numel(NEpostP), numel(ApreP), numel(ApostP)]);
        NEpreP  = NEpreP(1:Lp2);  NEpostP = NEpostP(1:Lp2);
        ApreP   = ApreP(1:Lp2);   ApostP  = ApostP(1:Lp2);
        tP2     = (0:Lp2-1).'/fig4_plotFs;

        avoid_sec = 120;
        winHalf   = fig4_win_sec/2;
        valid = (tP2 > winHalf) & (tP2 < (tP2(end)-winHalf));

        if exist('dtwInfo','var') && isfield(dtwInfo,'t_center_sec') && ~isempty(dtwInfo.t_center_sec)
            for i = 1:numel(dtwInfo.t_center_sec)
                valid = valid & (abs(tP2 - dtwInfo.t_center_sec(i)) > avoid_sec);
            end
        end

        cand = find(valid);
        if numel(cand) < 2
            cand = find((tP2 > winHalf) & (tP2 < (tP2(end)-winHalf)));
        end

        rng(0);
        cand = cand(randperm(numel(cand)));
        cIdx = sort(cand(1:min(2,numel(cand))));
        tCenters2 = tP2(cIdx);
        if numel(tCenters2) < 2
            tCenters2 = [median(tP2); min(tP2(end)-winHalf, median(tP2)+300)];
        end

        h4 = figure('Name',[animalID ' ' fileID ' - Fig4 NE/ACh Pre vs Post Drift Correction'], 'Color','w');
        set(h4,'Units','normalized','OuterPosition',[0 0 1 1]);
        sgtitle(sprintf('Pre vs Post drift correction (%.0fs windows) | plotFs=%d Hz', fig4_win_sec, fig4_plotFs));

        tc = tCenters2(1);
        i1 = max(1, round((tc - winHalf)*fig4_plotFs)+1);
        i2 = min(Lp2, round((tc + winHalf)*fig4_plotFs)+1);
        tt = tP2(i1:i2);

        subplot(1,2,1);
        plot(tt, NEpreP(i1:i2),  'Color',[0.6 0.6 0.6], 'LineWidth',0.8); hold on
        plot(tt, NEpostP(i1:i2), 'r', 'LineWidth',0.8);
        xlabel('Time (s)'); ylabel('\DeltaF/F0 (%)');
        title(sprintf('Right F465 | t=%.0f s', tc));
        lgd7 = legend('pre-drift','post-drift','Location','northwest'); legend('boxoff');
        lgd7.ItemTokenSize = [10, 18];
        axis square; box off;

        tc = tCenters2(2);
        i1 = max(1, round((tc - winHalf)*fig4_plotFs)+1);
        i2 = min(Lp2, round((tc + winHalf)*fig4_plotFs)+1);
        tt = tP2(i1:i2);

        subplot(1,2,2);
        plot(tt, zscore_local(ApreP(i1:i2)),  'Color',[0.6 0.6 0.6], 'LineWidth',0.8); hold on
        plot(tt, zscore_local(ApostP(i1:i2)), 'r', 'LineWidth',0.8);
        xlabel('Time (s)'); ylabel('\DeltaF/F0 (%)');
        title(sprintf('Left F465 | t=%.0f s', tc));
        lgd8 = legend('pre-drift','post-drift','Location','northwest'); legend('boxoff');
        lgd8.ItemTokenSize = [10, 18];
        axis square; box off;

        if saveFigFiles
            if ~exist(figDir,'dir'); mkdir(figDir); end
            print(h4, fullfile(figDir, sprintf('%s_%s_Fig4_NE_ACh_PrePostDrift_1x2.png', animalID, fileID)), '-dpng','-r300');
        end
        close(h4);
    end

    %======================================================================================
    % SAVE RAWDATA
    %======================================================================================
    save(rawDataFileID,'RawData','-v7.3');

end

end

%% ===================== helper functions =====================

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
if nargin < 4 || isempty(fillVal), fillVal = 0; end
x = asrow(x);
N = numel(x);
shift_samp = round(abs(shift_samp));
if shift_samp == 0, y = x; return; end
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

function y = lowpass_filtfilt(x, Fs, cutoff_Hz, order)
x = double(x(:));
Wn = cutoff_Hz/(Fs/2);
Wn = min(max(Wn, 1e-6), 0.999);
[b,a] = butter(order, Wn, 'low');
y = filtfilt(b,a,x);
end

function z = zscore_local(x)
x = double(x(:));
mu = mean(x,'omitnan');
sd = std(x,'omitnan');
if sd < eps
    z = x - mu;
else
    z = (x - mu)./sd;
end
end

function [pressCorr_TDT, dtModel, dtwInfo] = correct_tdt_by_dtw_drift( ...
    forceA, analogFs, pressT, tdtFs, ...
    dtwFs, winDur_sec, step_sec, ...
    lpfOrder, lpfCutoff_Hz, useZ, ...
    radius_sec, drift_strength, drift_max_ppm, varargin)
% Default: robust linear dt~t
% Extreme mode (useNonlinearFit=true): piecewise LINEAR segments based on DTW dot jumps
% (>= lagJumpThresh_sec), record gaps, fill for warp (no NaNs applied).

p = inputParser;
p.addParameter('useNonlinearFit', false, @(x)islogical(x) || isnumeric(x));
p.addParameter('nonlinearStep_sec', 120, @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('robustIters', 3, @(x)isnumeric(x) && isscalar(x) && x>=0); %#ok<NASGU>
p.addParameter('minKeepFrac', 0.6, @(x)isnumeric(x) && isscalar(x) && x>0 && x<=1);
p.addParameter('forceDtwEndpoints', true, @(x)islogical(x) || isnumeric(x));
p.addParameter('segmentOnLagJumps', false, @(x)islogical(x) || isnumeric(x));
p.addParameter('lagJumpThresh_sec', 0.300, @(x)isnumeric(x) && isscalar(x) && x>0);
p.parse(varargin{:});
opt = p.Results;
opt.useNonlinearFit   = logical(opt.useNonlinearFit);
opt.forceDtwEndpoints = logical(opt.forceDtwEndpoints);
opt.segmentOnLagJumps = logical(opt.segmentOnLagJumps);

step_sec_used = step_sec;
if opt.useNonlinearFit
    step_sec_used = opt.nonlinearStep_sec;
end

% --- preprocess: LPF then resample to dtwFs ---
forceA = double(forceA(:));
pressT = double(pressT(:));

forceF = lowpass_filtfilt(forceA, analogFs, lpfCutoff_Hz, lpfOrder);
pressF = lowpass_filtfilt(pressT, tdtFs,  lpfCutoff_Hz, lpfOrder);

forceD = resample(forceF, dtwFs, analogFs);
pressD = resample(pressF, dtwFs, tdtFs);

L = min(numel(forceD), numel(pressD));
forceD = forceD(1:L);
pressD = pressD(1:L);
tD = (0:L-1).'/dtwFs;

% --- DTW windows ---
winS  = round(winDur_sec*dtwFs);
stepS = round(step_sec_used*dtwFs);
half  = floor(winS/2);

if (winS < 3) || (L < winS + 2)
    error('DTWDrift:BadWindow','Window too small or signal too short for DTW.');
end

firstCenter = 1 + half;
lastCenter  = L - half;

centers = (1+half) : stepS : (L-half);
if opt.forceDtwEndpoints
    centers = unique([firstCenter; centers(:); lastCenter], 'stable');
end
centers = centers(:);
centers = centers(centers - half >= 1 & centers + half <= L);

nW = numel(centers);
t_center = nan(nW,1);
dt_win   = nan(nW,1);
dist_win = nan(nW,1);

if ~isempty(radius_sec) && isfinite(radius_sec) && radius_sec > 0
    radiusS = max(1, round(radius_sec*dtwFs));
else
    radiusS = [];
end

for ii = 1:nW
    c = centers(ii);
    idx = (c-half):(c+half);
    if idx(1) < 1 || idx(end) > L, continue; end

    x = forceD(idx);
    y = pressD(idx);

    if useZ
        x = zscore_local(x);
        y = zscore_local(y);
    else
        x = x - mean(x,'omitnan');
        y = y - mean(y,'omitnan');
    end

    t_center(ii) = tD(c);

    try
        if ~isempty(radiusS)
            [dist, ix, iy] = dtw(x, y, 'Radius', radiusS);
        else
            [dist, ix, iy] = dtw(x, y);
        end
    catch
        [dist, ix, iy] = dtw(x, y);
    end

    dist_win(ii) = dist;
    dt_path = (ix(:) - iy(:)) / dtwFs;
    dt_win(ii) = median(dt_path, 'omitnan');
end

ok = isfinite(t_center) & isfinite(dt_win) & isfinite(dist_win);
if nnz(ok) < 3
    error('DTWDrift:TooFewWindows','Too few valid DTW windows. Try smaller winDur, smaller radius_sec, or check signals.');
end

tK0  = t_center(ok);
dtK0 = dt_win(ok);
dK0  = dist_win(ok);

[tK0, ord] = sort(tK0(:));
dtK0 = dtK0(ord);
dK0  = dK0(ord);

tA = (0:numel(forceA)-1).'/analogFs;

% ---------------- fit dt(t) ----------------
if ~opt.useNonlinearFit
    Ttbl = table(tK0(:), dtK0(:), 'VariableNames', {'t','dt'});
    mdl  = fitlm(Ttbl, 'dt ~ t', 'RobustOpts','on');

    b0 = mdl.Coefficients.Estimate(1);
    b1 = mdl.Coefficients.Estimate(2);

    if isfinite(drift_max_ppm)
        maxB1 = drift_max_ppm / 1e6;
        b1 = max(-maxB1, min(maxB1, b1));
    end

    dt_fit_raw_full = b0 + b1*tA;

    dtModel = struct();
    dtModel.modelType = 'dtw_linear';
    dtModel.b0_sec = b0;
    dtModel.b1_sec_per_sec = b1;
    dtModel.ppm = 1e6*b1;
    dtModel.segFits = [];
    dtModel.gapMaskA = false(size(tA));
    fit_keep = true(size(tK0));

else
    % --- EXTREME: piecewise linear segments on dt jumps ---
    segId = ones(size(dtK0));
    breakAfterIdx = [];

    if opt.segmentOnLagJumps && numel(dtK0) >= 2
        jump = abs(diff(dtK0)) > opt.lagJumpThresh_sec;
        breakAfterIdx = find(jump);
        for b = 1:numel(breakAfterIdx)
            segId(breakAfterIdx(b)+1:end) = segId(breakAfterIdx(b)+1:end) + 1;
        end
    end

    nSeg = max(segId);
    segFits = struct('seg',{},'tMin',{},'tMax',{},'b0',{},'b1',{},'ppm',{},'idxA',{},'dt_fit_raw_seg',{});

    dt_fit_piecewise = nan(size(tA)); % NaNs define gaps
    fit_keep = false(size(tK0));

    for s = 1:nSeg
        idxS = find(segId == s);
        if numel(idxS) < 2
            continue;
        end

        tS  = tK0(idxS);
        dtS = dtK0(idxS);

        if numel(idxS) == 2
            b1 = (dtS(2) - dtS(1)) / max((tS(2) - tS(1)), eps);
            b0 = dtS(1) - b1*tS(1);
        else
            Tseg = table(tS(:), dtS(:), 'VariableNames', {'t','dt'});
            mdlS = fitlm(Tseg, 'dt ~ t', 'RobustOpts','on');
            b0 = mdlS.Coefficients.Estimate(1);
            b1 = mdlS.Coefficients.Estimate(2);
        end

        if isfinite(drift_max_ppm)
            maxB1 = drift_max_ppm / 1e6;
            b1 = max(-maxB1, min(maxB1, b1));
        end

        tMin = tS(1);
        tMax = tS(end);
        idxA = find(tA >= tMin & tA <= tMax);
        if isempty(idxA), continue; end

        dt_seg = b0 + b1*tA(idxA); % seconds (NO endpoint overwrites; no fake anchoring)

        dt_fit_piecewise(idxA) = dt_seg(:);
        fit_keep(idxS) = true;

        segFits(end+1).seg = s; %#ok<AGROW>
        segFits(end).tMin = tMin;
        segFits(end).tMax = tMax;
        segFits(end).b0 = b0;
        segFits(end).b1 = b1;
        segFits(end).ppm = 1e6*b1;
        segFits(end).idxA = idxA;
        segFits(end).dt_fit_raw_seg = dt_seg(:);
    end

    gapMaskA = ~isfinite(dt_fit_piecewise);

    good = isfinite(dt_fit_piecewise);
    if nnz(good) >= 2
        dt_fit_raw_full = interp1(tA(good), dt_fit_piecewise(good), tA, 'linear', 'extrap');
    elseif nnz(good) == 1
        dt_fit_raw_full = dt_fit_piecewise;
        dt_fit_raw_full(~good) = dt_fit_piecewise(good);
    else
        dt_fit_raw_full = zeros(size(tA));
        gapMaskA(:) = true;
    end

    dtModel = struct();
    dtModel.modelType = 'dtw_piecewise_linear_segments';
    dtModel.segFits = segFits;
    dtModel.segmentOnLagJumps = opt.segmentOnLagJumps;
    dtModel.lagJumpThresh_sec = opt.lagJumpThresh_sec;
    dtModel.segment_id = segId(:);
    dtModel.segment_break_after_idx = breakAfterIdx(:);
    dtModel.gapMaskA = gapMaskA(:);
end

% Apply strength scaling; correct by opposite sign
dt_corr = -drift_strength * dt_fit_raw_full(:);

% Apply warp using STABLE reflect-padded linear interpolation warp
pressCorr_TDT = apply_timevarying_shift_to_TDT_singlepass_stable(pressT, tdtFs, tA, dt_corr);

% Pack outputs
dtModel.strength = drift_strength;
dtModel.tA       = tA;
dtModel.dt_full  = dt_corr;
dtModel.notes    = sprintf('DTW drift: dtwFs=%gHz win=%gs step=%gs LPF=%.2fHz nonlinear=%d piecewiseLinear=%d lagJumpThr=%.3fs.', ...
    dtwFs, winDur_sec, step_sec_used, lpfCutoff_Hz, opt.useNonlinearFit, opt.segmentOnLagJumps, opt.lagJumpThresh_sec);

dtwInfo = struct();
dtwInfo.t_center_sec  = tK0;
dtwInfo.dt_window_sec = dtK0;
dtwInfo.dtw_dist      = dK0;
dtwInfo.winDur_sec    = winDur_sec;
dtwInfo.step_sec      = step_sec_used;
dtwInfo.dtwFs         = dtwFs;
dtwInfo.radius_sec    = radius_sec;
dtwInfo.fit_keep_mask = fit_keep(:);

if opt.useNonlinearFit
    dtwInfo.segment_id = dtModel.segment_id;
    dtwInfo.segment_break_after_idx = dtModel.segment_break_after_idx;
    dtwInfo.lagJumpThresh_sec = opt.lagJumpThresh_sec;
    dtwInfo.gapMaskA = dtModel.gapMaskA;
end

end

function xT_corr = apply_timevarying_shift_to_TDT_singlepass_stable(xT, tdtFs, tA, dtA)
% Stable single-pass warp (copied conceptually from your WORKING function):
%   - clamp dt interpolation support to [tA(1), tA(end)] (no extrap runaway)
%   - reflect pad the signal to prevent endpoint pinning/flatline
%   - linear interpolation

xT = double(xT(:));
Nt = numel(xT);
tT = (0:Nt-1).'/tdtFs;

tA = double(tA(:));
dtA = double(dtA(:));

% Clamp dt sampling support (no extrap)
tTc = min(max(tT, tA(1)), tA(end));
dtT = interp1(tA, dtA, tTc, 'linear');

tTq = tT + dtT;

% Reflect pad (seconds)
pad_sec = 5;
padN = max(1, round(pad_sec*tdtFs));
padN = min(padN, Nt-1);

xPre  = flipud(xT(1:padN));
xPost = flipud(xT(end-padN+1:end));
xPad  = [xPre; xT; xPost];

tPad = ((-padN):(Nt+padN-1)).'/tdtFs;

% Clamp query times to padded support (prevents endpoint pinning artifacts)
tTq(tTq < tPad(1))   = tPad(1);
tTq(tTq > tPad(end)) = tPad(end);

xT_corr = interp1(tPad, xPad, tTq, 'linear');

bad = ~isfinite(xT_corr);
if any(bad)
    xT_corr(bad) = interp1(tPad, xPad, tTq(bad), 'linear', 'extrap');
end
end

function tPick = pick_timepoints_nonanchor(sig, Fs, tK, nPick, spacing_sec, avoid_sec, segShow_sec)
sig = double(sig(:));
tA = (0:numel(sig)-1).'/Fs;

half = segShow_sec/2;
iMin = max(1, round((0+half)*Fs)+1);
iMax = min(numel(sig), round((tA(end)-half)*Fs)+1);
candidates = (iMin:iMax).';

ok = true(size(candidates));
for i = 1:numel(tK)
    ok = ok & (abs(tA(candidates) - tK(i)) > avoid_sec);
end
candidates = candidates(ok);

act = movstd(sig, max(3,round(5*Fs)), 0, 'omitnan');
score = act(candidates);
[~,ord] = sort(score,'descend');

tPick = [];
for ii = 1:numel(ord)
    tc = tA(candidates(ord(ii)));
    if isempty(tPick)
        tPick(end+1,1) = tc; %#ok<AGROW>
    else
        if all(abs(tc - tPick) >= spacing_sec)
            tPick(end+1,1) = tc; %#ok<AGROW>
        end
    end
    if numel(tPick) >= nPick, break; end
end

if isempty(tPick)
    tPick = median(tA);
end
tPick = sort(tPick);
end

function figDir = find_fig_dir_animalRoot(rawDataFileID, animalID)
basePath = fileparts(rawDataFileID);
if isempty(basePath) || ~isfolder(basePath), basePath = pwd; end
pathParts = strsplit(basePath, filesep);
idxA = find(strcmpi(pathParts, animalID), 1, 'last');
if isempty(idxA)
    figDir = fullfile(fileparts(rawDataFileID), 'Figures', 'XCorr Shift');
else
    animalRoot = strjoin(pathParts(1:idxA), filesep);
    figDir = fullfile(animalRoot, 'Figures', 'XCorr Shift');
end
end

function save_fig_safely(hFig, fullpathPng)
saveas(hFig, fullpathPng);
end
