function [] = TemplateMatchFiberData_DriftCorrection_DTW(FiberDataFileIDs,rawDataFileIDs,trimTime)
%==========================================================================================
% Synchronize LabVIEW (RawData) and TDT (FiberData) using duplicated force/pressure sensor.
%
% Core behavior:
%   1) Coarse XCorr at analogFs (LabVIEW sampling rate).
%      - TDT pressure is resampled to analogFs only for xcorr + verification.
%      - XCorr uses LOW-PASS FILTERED signals (zero-phase), not diff.
%      - Best lag is chosen using max(abs(r)) by default (handles polarity inversion).
%      - Manual window is required. Reuse saved window unless forceReselectWindow = true.
%   2) Apply integer-sample ADVANCE/DELAY shift to LabVIEW streams only (no interpolation).
%      - Shift is applied before trimming; trimming is applied afterward.
%   3) Insert TDT signals (NE/ACh/pressure) trimmed to the same duration.
%   4) Drift correction using DTW:
%      - Low-pass both signals, resample to dtwFs (default 30 Hz).
%      - Run DTW every step_sec (default 300 s) on winDur_sec windows (default 60 s),
%        PLUS force FIRST window anchored to start and LAST window anchored to end.
%      - Extract DTW-based dt per window from warping path.
%      - Fit robust linear dt ~ t and apply time warp to TDT pressure + all TDT signals.
%   5) Figures saved as PNG. RawData is saved ONLY AFTER figures are saved.
%
% IMPORTANT:
%   - No NaN arrays are created (prealloc uses zeros + logical valid mask).
%   - Warping uses reflect padding and avoids edge pinning artifacts.
%==========================================================================================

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
xcorr_lpfCutoff_Hz       = 12;    % depends on waveform
chooseAbsPeak_coarse     = true;  % handles polarity inversion

% Drift correction (DTW)
doDriftCorrection        = true;

dtwFs                    = 30;     % DTW working Fs
dtw_winDur_sec           = 60;     % DTW window duration
dtw_step_sec             = 300;    % DTW step (5 minutes)
dtw_lpfOrder             = 3;
dtw_lpfCutoff_Hz         = 3;

dtw_radius_sec           = 6;      % optional Sakoe–Chiba-like radius constraint; set [] to disable
dtw_useZscore            = true;

% Drift model / application controls
drift_strength           = 1.0;    % scale fitted dt(t) before applying
drift_max_ppm            = 400;    % clamp slope magnitude (ppm). Set inf to disable clamp.

% Figures
makeFig1_xcorr           = true;
makeFig2_drift           = true;
makeFig3_overlays        = true;
makeFig4_NE_ACh          = true;

saveFigFiles             = true;   % save .png files

% Fig3: show ~0.5 minutes of data (downsample for plotting so it is fast)
fig3_show_sec            = 30;
fig3_plotFs              = 1000;
fig3_pick_spacing_sec    = 12*60;
fig3_avoidAnchor_sec     = 120;

% Fig4: show ~0.5 minutes of NE/ACh F465 pre vs post drift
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

    analogFs = RawData.notes.analogSamplingRate;   % e.g., 20000
    whiskFs  = RawData.notes.whiskCamSamplingRate;
    pupilFs  = RawData.notes.pupilCamSamplingRate;
    tdtFs    = FiberData.params.DataFs;            % e.g., 1017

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
                warning('Saved manual window invalid/too short. Reselecting now. Minimum length %.3f s.', minWindow_sec);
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
            p = pan(hSel);  set(p,'Enable','on');

            disp('Selection figure: horizontal zoom ON. Press ENTER, then click START and END.');
            pause;

            set(z,'Enable','off'); set(p,'Enable','off');

            [xClick,~] = ginput(2);

            if numel(xClick) ~= 2
                if isvalid(hSel), close(hSel); end
                fprintf(2, 'Need exactly 2 clicks. Try again. (Attempt %d/%d)\n', attempt, maxAttempts);
                if attempt < maxAttempts, continue; else, error('Manual window selection failed.'); end
            end

            xClick = sort(xClick(:));
            startT_try = max(0, xClick(1));
            endT_try   = min(tSync(end), xClick(2));

            if isvalid(hSel), close(hSel); end

            if (endT_try-startT_try) < minWindow_sec
                fprintf(2, 'Window too short (%.3f s). Must be >= %.3f s. (Attempt %d/%d)\n', ...
                    (endT_try-startT_try), minWindow_sec, attempt, maxAttempts);
                if attempt < maxAttempts, continue; else, error('Selected window too short.'); end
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

        
            save(sidecarFile,'xcorrWindow','-v7');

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

        % Keep copy after coarse+trim but before drift
        RawData.data.pressureSensor_preDrift = RawData.data.pressureSensor;

        % Save PRE drift NE/ACh F465 as local variables (no RawData additions)
        NE_pre  = [];
        ACh_pre = [];
        if isfield(RawData.data,'NE') && isfield(RawData.data.NE,'dFF0_p') && isfield(RawData.data.NE.dFF0_p,'F465')
            NE_pre = double(RawData.data.NE.dFF0_p.F465(:));
        end
        if isfield(RawData.data,'ACh') && isfield(RawData.data.ACh,'dFF0_p') && isfield(RawData.data.ACh.dFF0_p,'F465')
            ACh_pre = double(RawData.data.ACh.dFF0_p.F465(:));
        end

        force_trim = double(RawData.data.forceSensor(:));        % analogFs (trimmed)
        pressU_TDT = double(RawData.data.pressureSensor(:));     % tdtFs (trimmed)

        % Fix drift using DTW measurement (first + every 5 min + last)
        [pressCorr_TDT, dtModel, dtwInfo] = correct_tdt_by_dtw_drift( ...
            force_trim, analogFs, pressU_TDT, tdtFs, ...
            dtwFs, dtw_winDur_sec, dtw_step_sec, ...
            dtw_lpfOrder, dtw_lpfCutoff_Hz, dtw_useZscore, ...
            dtw_radius_sec, drift_strength, drift_max_ppm);

        RawData.data.pressureSensor = pressCorr_TDT(:);

        % Apply same drift warp to ALL TDT signals (including NE/ACh)
        tA_drift  = dtModel.tA(:);
        dtA_drift = dtModel.dt_full(:);
        warpTDT = @(xT) apply_timevarying_shift_to_TDT_singlepass(double(xT(:)), tdtFs, tA_drift, dtA_drift);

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

        % Save POST drift NE/ACh F465 as local variables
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
        driftInfo.description = 'DTW drift: first+every step+last window. LPF+resample, dt from DTW path median, robust linear dt~t, reflect-padded warp.';
    else
        driftInfo.enabled = false;
        NE_pre=[]; NE_post=[]; ACh_pre=[]; ACh_post=[]; %#ok<NASGU>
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

    % TDT notes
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
        force_trimA = force_trimA(1:Lc);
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
        plot(dtwInfo2.t_center_sec, 1000*dtwInfo2.dt_window_sec, 'ko', 'MarkerFaceColor','k'); hold on
        plot(dtModel2.tA, 1000*dtModel2.dt_full, 'r-', 'LineWidth',2);
        ylabel('DTW-derived dt(t) (ms)');
        xlabel('Time (s)');
        title('Drift calculation using DTW (first + step + last)');
        lgd5 = legend('dt per DTW window','Applied dt(t) fit','Location','northeast'); legend('boxoff');
        lgd5.ItemTokenSize = [10, 18];
        box off;
        set(gca,'TickLength',[0,0]);
        xlim([dtModel2.tA(1) dtModel2.tA(end)])
        axis square
        if saveFigFiles
            if ~exist(figDir,'dir'); mkdir(figDir); end
            save_fig_safely(h2, fullfile(figDir, sprintf('%s_%s_Fig2_DTW_Drift.png', animalID, fileID)));
        end
        close(h2);
    end

    % -------- Fig3: overlays (~0.5 minutes, downsampled for plotting) --------
    if doDriftCorrection && makeFig3_overlays

        forceA = double(RawData.data.forceSensor(:)); % analogFs
        pressU = double(RawData.data.pressureSensor_preDrift(:)); % tdtFs (uncorrected)
        pressC = double(RawData.data.pressureSensor(:));          % tdtFs (corrected)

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
            if numel(tPickAll) > 2
                tPickAll = tPickAll(1:2);
            end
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

            xlabel('Time (s)');
            ylabel('Volts');
            title(sprintf('t=%.0f s', tc));

            lgd6 = legend('LabView','TDT U','TDT corr','Location','northwest');
            legend('boxoff');
            lgd6.ItemTokenSize = [10, 18];

            axis square;
            box off;
        end

        if saveFigFiles
            if ~exist(figDir,'dir'); mkdir(figDir); end
            print(h3, fullfile(figDir, sprintf('%s_%s_Fig3_DTWVerify_1x2.png', animalID, fileID)), ...
                '-dpng','-r300');
        end

        close(h3);
    end

    % -------- remove the pre drift correction copy of the pressure sensor from the RawData --------
    if isfield(RawData.data,'pressureSensor_preDrift')
        RawData.data = rmfield(RawData.data,'pressureSensor_preDrift');
    end

    % -------- Fig4: NE/ACh F465 pre vs post drift (2 random 30s windows, 1x2) --------
    if makeFig4_NE_ACh && exist('NE_pre','var') && exist('NE_post','var') && exist('ACh_pre','var') && exist('ACh_post','var') ...
            && ~isempty(NE_pre) && ~isempty(NE_post) && ~isempty(ACh_pre) && ~isempty(ACh_post)

        NEpreP  = resample(double(NE_pre),  fig4_plotFs, tdtFs);
        NEpostP = resample(double(NE_post), fig4_plotFs, tdtFs);
        ApreP   = resample(double(ACh_pre), fig4_plotFs, tdtFs);
        ApostP  = resample(double(ACh_post),fig4_plotFs, tdtFs);

        Lp4 = min([numel(NEpreP), numel(NEpostP), numel(ApreP), numel(ApostP)]);
        NEpreP  = NEpreP(1:Lp4);  NEpostP = NEpostP(1:Lp4);
        ApreP   = ApreP(1:Lp4);   ApostP  = ApostP(1:Lp4);
        tP4     = (0:Lp4-1).'/fig4_plotFs;

        avoid_sec = 120;
        winHalf   = fig4_win_sec/2;

        valid = (tP4 > winHalf) & (tP4 < (tP4(end)-winHalf));

        if exist('dtwInfo','var') && isfield(dtwInfo,'t_center_sec') && ~isempty(dtwInfo.t_center_sec)
            for i = 1:numel(dtwInfo.t_center_sec)
                valid = valid & (abs(tP4 - dtwInfo.t_center_sec(i)) > avoid_sec);
            end
        end

        cand = find(valid);
        if numel(cand) < 2
            cand = find((tP4 > winHalf) & (tP4 < (tP4(end)-winHalf)));
        end

        rng(0);
        cand = cand(randperm(numel(cand)));
        cIdx = sort(cand(1:min(2,numel(cand))));
        tCenters4 = tP4(cIdx);

        if numel(tCenters4) < 2
            tCenters4 = [median(tP4); min(tP4(end)-winHalf, median(tP4)+300)];
        end

        h4 = figure('Name',[animalID ' ' fileID ' - Fig4 NE/ACh Pre vs Post Drift Correction'], 'Color','w');
        set(h4,'Units','normalized','OuterPosition',[0 0 1 1]);
        sgtitle(sprintf('Pre vs Post drift correction (%.0fs windows) | plotFs=%d Hz', fig4_win_sec, fig4_plotFs));

        % Panel 1: NE at window 1
        tc = tCenters4(1);
        i1 = max(1, round((tc - winHalf)*fig4_plotFs)+1);
        i2 = min(Lp4, round((tc + winHalf)*fig4_plotFs)+1);
        tt = tP4(i1:i2);

        subplot(1,2,1);
        plot(tt, NEpreP(i1:i2),  'Color',[0.6 0.6 0.6], 'LineWidth',0.8); hold on
        plot(tt, NEpostP(i1:i2), 'r', 'LineWidth',0.8);
        xlabel('Time (s)'); ylabel('\DeltaF/F0 (%)');
        title(sprintf('Right F465 | t=%.0f s', tc));
        lgd7 = legend('pre-drift','post-drift','Location','northwest'); legend('boxoff');
        lgd7.ItemTokenSize = [10, 18];
        axis square;
        box off;

        % Panel 2: ACh at window 2
        tc = tCenters4(2);
        i1 = max(1, round((tc - winHalf)*fig4_plotFs)+1);
        i2 = min(Lp4, round((tc + winHalf)*fig4_plotFs)+1);
        tt = tP4(i1:i2);

        subplot(1,2,2);
        plot(tt, zscore_local(ApreP(i1:i2)),  'Color',[0.6 0.6 0.6], 'LineWidth',0.8); hold on
        plot(tt, zscore_local(ApostP(i1:i2)), 'r', 'LineWidth',0.8);
        xlabel('Time (s)'); ylabel('\DeltaF/F0 (%)');
        title(sprintf('Left F465 | t=%.0f s', tc));
        lgd8 = legend('pre-drift','post-drift','Location','northwest'); legend('boxoff');
        lgd8.ItemTokenSize = [10, 18];
        axis square;
        box off;

        if saveFigFiles
            if ~exist(figDir,'dir'); mkdir(figDir); end
            print(h4, fullfile(figDir, sprintf('%s_%s_Fig4_NE_ACh_PrePostDrift_1x2.png', animalID, fileID)), ...
                '-dpng','-r300');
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
mu = mean(x);
sd = std(x);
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
    radius_sec, drift_strength, drift_max_ppm)

% --- preprocess (LPF then resample to dtwFs) ---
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

% --- DTW windows: first (anchored to start) + every step + last (anchored to end) ---
winS  = max(10, round(winDur_sec*dtwFs));
stepS = max(1,  round(step_sec*dtwFs));
half  = floor(winS/2);

% Regular full-window centers
centers_reg = (1+half) : stepS : (L-half);

% Forced first + forced last centers (guarantee first uses earliest data; last uses latest data)
c_first = 1 + half;
c_last  = L - half;

% Combine (this adds at most one extra window at the end, given step grid)
centers = unique([c_first; centers_reg(:); c_last], 'stable');
nW = numel(centers);

% Preallocate WITHOUT NaNs
t_center = zeros(nW,1);
dt_win   = zeros(nW,1);
dist_win = zeros(nW,1);
valid    = false(nW,1);

% Optional radius constraint
if ~isempty(radius_sec) && isfinite(radius_sec) && radius_sec > 0
    radiusS = max(1, round(radius_sec*dtwFs));
else
    radiusS = [];
end

for ii = 1:nW
    c = centers(ii);

    idx1 = c - half;
    idx2 = c + half;

    % Safety clamp (should be unnecessary with c_first/c_last, but keep it robust)
    if idx1 < 1
        idx1 = 1;
        idx2 = min(L, winS);
    end
    if idx2 > L
        idx2 = L;
        idx1 = max(1, L-winS+1);
    end

    idx = idx1:idx2;
    if numel(idx) < 10
        continue;
    end

    x = forceD(idx);
    y = pressD(idx);

    if useZ
        x = zscore_local(x);
        y = zscore_local(y);
    else
        x = x - mean(x);
        y = y - mean(y);
    end

    t_center(ii) = tD(round(0.5*(idx1+idx2)));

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
    dt_win(ii) = median(dt_path);

    valid(ii) = true;
end

if nnz(valid) < 3
    error('DTWDrift:TooFewWindows','Too few valid DTW windows. Reduce winDur/step or check sync signals.');
end

tK  = t_center(valid);
dtK = dt_win(valid);
dK  = dist_win(valid);

% Robust linear fit dt ~ t (seconds)
T = table(tK(:), dtK(:), 'VariableNames', {'t','dt'});
mdl = fitlm(T, 'dt ~ t', 'RobustOpts','on');

b0 = mdl.Coefficients.Estimate(1);
b1 = mdl.Coefficients.Estimate(2); % s/s

% Clamp slope in ppm if requested
if isfinite(drift_max_ppm)
    maxB1 = drift_max_ppm / 1e6;
    b1 = max(-maxB1, min(maxB1, b1));
end

tA  = (0:numel(forceA)-1).'/analogFs;
dt_fit = b0 + b1*tA;

% Apply strength scaling (note sign)
dt_corr = -drift_strength * dt_fit;

% Apply to TDT signal using reflect-padded warp
pressCorr_TDT = apply_timevarying_shift_to_TDT_singlepass(pressT, tdtFs, tA, dt_corr);

% Pack outputs
dtModel = struct();
dtModel.modelType = 'dtw_linear_first_step_last';
dtModel.b0_sec = b0;
dtModel.b1_sec_per_sec = b1;
dtModel.ppm = 1e6*b1;
dtModel.strength = drift_strength;
dtModel.tA = tA;
dtModel.dt_full = dt_corr;
dtModel.notes = sprintf('DTW drift: first+every %ds+last windows. Fs=%dHz win=%ds LPF=%.2fHz radius=%s. Fit dt=b0+b1*t (ppm=%.1f). strength=%.2f.', ...
    step_sec, dtwFs, winDur_sec, lpfCutoff_Hz, mat2str(radius_sec), 1e6*b1, drift_strength);

dtwInfo = struct();
dtwInfo.t_center_sec   = tK;
dtwInfo.dt_window_sec  = dtK;
dtwInfo.dtw_dist       = dK;
dtwInfo.winDur_sec     = winDur_sec;
dtwInfo.step_sec       = step_sec;
dtwInfo.dtwFs          = dtwFs;
dtwInfo.radius_sec     = radius_sec;

end

function xT_corr = apply_timevarying_shift_to_TDT_singlepass(xT, tdtFs, tA, dtA)
% Reflect-padded warping to avoid edge flat/step artifacts.
% No NaNs used.

xT = double(xT(:));
Nt = numel(xT);
tT = (0:Nt-1).'/tdtFs;

% dt(t) sampled on TDT time (clamp to dtA support; no extrap)
tTc = min(max(tT, tA(1)), tA(end));
dtT = interp1(tA(:), dtA(:), tTc, 'linear');

tTq = tT + dtT;

% reflect pad (seconds)
pad_sec = 5;
padN = max(1, round(pad_sec*tdtFs));
padN = min(padN, Nt-1);

xPre  = flipud(xT(1:padN));
xPost = flipud(xT(end-padN+1:end));
xPad = [xPre; xT; xPost];

tPad = ((-padN):(Nt+padN-1)).'/tdtFs;

% clamp to padded support
tTq(tTq < tPad(1))   = tPad(1);
tTq(tTq > tPad(end)) = tPad(end);

% interpolate
xT_corr = interp1(tPad, xPad, tTq, 'linear');
end

function tPick = pick_timepoints_nonanchor(sig, Fs, tK, nPick, spacing_sec, avoid_sec, segShow_sec)
sig = double(sig(:));
tA = (0:numel(sig)-1).'/Fs;

half = segShow_sec/2;
iMin = max(1, round((0+half)*Fs)+1);
iMax = min(numel(sig), round((tA(end)-half)*Fs)+1);
candidates = (iMin:iMax).';

% exclude near anchors
ok = true(size(candidates));
for i = 1:numel(tK)
    ok = ok & (abs(tA(candidates) - tK(i)) > avoid_sec);
end
candidates = candidates(ok);

% activity score
w = max(3, round(5*Fs));
act = movstd(sig, w, 0);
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
