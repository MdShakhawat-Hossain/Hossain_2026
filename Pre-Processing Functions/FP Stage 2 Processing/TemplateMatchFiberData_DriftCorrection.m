function [] = TemplateMatchFiberData_DriftCorrection(FiberDataFileIDs,rawDataFileIDs,trimTime)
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
%   4) Optional drift correction:
%      - Estimate residual offset dt(t) from multiple windows.
%      - Fit robust linear model dt ~ t, clamp slope (ppm), and apply mildness factor.
%      - Apply time-warp to TDT pressure (single-pass warp on TDT grid).
%   5) Figures saved as PNG. RawData is saved ONLY AFTER figures are saved.
%
% Figures:
%   - Fig1: xcorr window + corrected overlay + xcorr curve (3x1)
%   - Fig2: drift anchors + applied dt(t) curve
%   - Fig3: representative overlays BUT ONLY "panel 1 and panel 4" (1x2 subplot)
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
xcorr_lpfCutoff_Hz       = 12;    % 2–8 Hz sometimes better depending on waveform
chooseAbsPeak_coarse     = true; % <-- FIX for polarity inversion (recommended)

% Drift correction
doDriftCorrection        = true;

drift_winDur_sec         = 60;
drift_step_sec           = 300;
drift_maxLag_sec         = 8;

drift_lpfOrder           = 3;
drift_lpfCutoff_Hz       = 3;
drift_useZscore          = true;

drift_jitter_sec         = 1.0;
drift_agree_ms           = 50;
drift_keep_rMax_prct     = 20;   % keep top 80% by |rPeak|
drift_keep_peakRatio_prct= 20;   % keep top 80% by peak uniqueness

% Mild drift correction controls (NEW)
drift_strength           = 3; % 0=no drift correction, 1=full correction
drift_max_ppm            = 250;   % clamp drift slope magnitude to avoid over-warping

% Fig3 representative overlays (non-anchor)
fig3_spacing_sec         = 12*60;  % ~12 minutes apart
fig3_segShow_sec         = 8;      % seconds shown per panel
fig3_avoidAnchor_sec     = 120;    % do not pick segments within ±this of any kept anchor

% Figures
makeFig1_xcorr           = true;
makeFig2_drift           = true;
makeFig3_overlays        = true;

saveFigFiles             = true;  % save .png files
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
    % Manual window: reuse saved unless forceReselectWindow = true (no auto fallback)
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
            if endT <= startT
                error('Saved manual window invalid (endT<=startT). Delete sidecar or set forceReselectWindow=true.');
            end
            if (endT-startT) < minWindow_sec
                error('Saved manual window too short (%.3f s). Delete sidecar or set forceReselectWindow=true.', endT-startT);
            end
            disp(sprintf('Reusing saved manual window: startT=%.3f s, endT=%.3f s', startT, endT));
        end
    end

    if ~loadedWindow
        hSel = figure('Name',[animalID ' ' fileID ' - SELECT XCORR WINDOW (analogFs)'], 'Color','w');

        axSel = axes('Parent',hSel); %#ok<LAXES>
        plot(axSel, tSync, tdPress, 'k'); hold(axSel,'on');
        plot(axSel, tSync, lvForce, 'r');
        xlabel(axSel,'Time (s)'); ylabel(axSel,'A.U.');
        title(axSel, {'Horizontal zoom ON (x-only).', ...
            'Zoom/pan to isolate ONE event, press ENTER in Command Window, then click START and END.'});
        axis(axSel,'tight');
        legend(axSel, {'TDT pressure (resampled->analogFs)','LV force (analogFs)'}, 'Location','best');

        z = zoom(hSel); set(z,'Enable','on','Direction','in','Motion','horizontal');
        p = pan(hSel);  set(p,'Enable','on');

        disp('Selection figure: horizontal zoom ON. Press ENTER, then click START and END.');
        pause;

        set(z,'Enable','off'); set(p,'Enable','off');

        [xClick,~] = ginput(2);
        if numel(xClick) ~= 2
            if isvalid(hSel), close(hSel); end
            error('Manual window selection failed (need exactly 2 clicks).');
        end
        xClick = sort(xClick(:));
        startT = max(0, xClick(1));
        endT   = min(tSync(end), xClick(2));
        if isvalid(hSel), close(hSel); end

        if (endT-startT) < minWindow_sec
            error('Selected window too short (%.3f s).', endT-startT);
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
    peakSign        = sign(r(idx));
    if peakSign == 0, peakSign = 1; end

    fprintf('\n=== %s %s (XCorr @ analogFs=%.6f Hz) ===\n', animalID, fileID, analogFs);
    fprintf('XCORR lag: %8d samp  (%+.6f s) | peak sign: %+d\n', lag_samp_analog, lag_sec, peakSign);

    % xcorr(force, pressure):
    %   lag > 0 => force lags pressure => ADVANCE LabVIEW by lag samples
    %   lag < 0 => force leads pressure => DELAY   LabVIEW by |lag| samples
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

    % Store uncorrected trimmed pressure for Fig3
    pressU_TDT_trim = trim_to_duration(asrow(FiberData.pressureSensor), tdtFs, trimTime, trialDuration);
    RawData.data.pressureSensor = pressU_TDT_trim(:);

    %======================================================================================
    % DRIFT correction (after coarse shift + trimming)
    %======================================================================================
    driftInfo = struct();
    if doDriftCorrection
        
                % Keep a copy of TDT pressure AFTER coarse xcorr + trim but BEFORE drift correction
        RawData.data.pressureSensor_preDrift = RawData.data.pressureSensor;

        force_trim = double(RawData.data.forceSensor(:));        % analogFs
        pressU_TDT = double(RawData.data.pressureSensor(:));     % tdtFs

        
        [pressCorr_TDT, dtModel, anchors] = correct_tdt_by_timevarying_shift( ...
            force_trim, analogFs, pressU_TDT, tdtFs, ...
            drift_winDur_sec, drift_step_sec, drift_maxLag_sec, ...
            drift_lpfOrder, drift_lpfCutoff_Hz, drift_useZscore, ...
            drift_jitter_sec, drift_agree_ms, ...
            drift_keep_rMax_prct, drift_keep_peakRatio_prct, ...
            drift_strength, drift_max_ppm);

        RawData.data.pressureSensor = pressCorr_TDT(:);


        driftInfo.enabled = true;
        driftInfo.dtModel = dtModel;
        driftInfo.anchors = anchors;
        driftInfo.description = 'TDT pressure time-warp: pressCorr(t)=pressU(t + dt(t)); dt(t) clamped to anchor range; single-pass warp on TDT grid.';
    else
        driftInfo.enabled = false;
    end

    %======================================================================================
    % Notes
    %======================================================================================
    RawData.notes.offsetCorrect = true;
    RawData.notes.trimTime      = trimTime;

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

    %======================================================================================
    % Figures (save PNG). RawData saved only after these.
    %======================================================================================
    figDir = find_fig_dir_animalRoot(rawDataFileID, animalID);

    % -------- Fig1: XCorr verification --------
    if makeFig1_xcorr
        h1 = figure('Name',[animalID ' ' fileID ' - Fig1 XCorr Verify'], 'Color','w');

        % Convert original window [startT,endT] (pre-trim) to trimmed time base:
        startT_corr = startT - trimTime;
        endT_corr   = endT   - trimTime;

        % Signals after coarse shift + trim:
        force_trimA = double(RawData.data.forceSensor(:)); % analogFs
        % Plot pressure AFTER coarse xcorr (pre-drift), so Fig1 diagnoses coarse alignment only
        if isfield(RawData.data,'pressureSensor_preDrift')
            press_for_fig1 = double(RawData.data.pressureSensor_preDrift(:));
        else
            press_for_fig1 = double(RawData.data.pressureSensor(:)); % fallback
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
        xlabel('Time (s)'); ylabel('A.U.');
        title('Selected window');
        legend('TDT pressure (rs)','LV force','Location','best'); axis tight; set(gca,'TickLength',[0,0]); legend('boxoff');

        subplot(3,1,2);
        plot(tCorr_seg, press_corr_seg, 'k'); hold on
        plot(tCorr_seg, force_corr_seg, 'r');
        xlabel('Time (s)'); ylabel('A.U.');
        title(sprintf('AFTER coarse shift + trim | LabVIEW %s %d samp', shiftMode, shift_samp_analog));
        legend('TDT pressure','LV force','Location','best'); axis tight; set(gca,'TickLength',[0,0]); legend('boxoff');

        subplot(3,1,3);
        plot(lags/analogFs, r, 'k'); hold on
        xline(lag_sec,'b--');
        xlabel('Lag (s)'); ylabel('xcorr');
        title(sprintf('xcorr (LPF %.2f Hz) | lag=%+.6f s (%+d samp) | peak sign %+d', xcorr_lpfCutoff_Hz, lag_sec, lag_samp_analog, peakSign));
        legend('xcorr','chosen lag','Location','best'); axis tight; set(gca,'TickLength',[0,0]); legend('boxoff');

        drawnow;

        if saveFigFiles
            if ~exist(figDir,'dir'); mkdir(figDir); end
            save_fig_safely(h1, fullfile(figDir, sprintf('%s_%s_Fig1_XCorr.png', animalID, fileID)));
        end
        close(h1);
    end

    % -------- Fig2: Drift dt(t) + anchors --------
    if doDriftCorrection && makeFig2_drift
        dtModel = RawData.notes.driftCorrection.dtModel;
        anchors = RawData.notes.driftCorrection.anchors;

        h2 = figure('Name',[animalID ' ' fileID ' - Fig2 Drift dt(t)'], 'Color','w');

        plot(anchors.t_kept, 1000*anchors.dt_kept, 'ko', 'MarkerFaceColor','k'); hold on
        plot(dtModel.tA, 1000*dtModel.dt_full, 'r-', 'LineWidth',2);

        xlabel('Time after trim (s)');
        ylabel('dt(t) (ms)');
        title(sprintf('Time-varying offset dt(t) | LPF %.2f Hz | win=%ds | strength=%.2f | clamp=%d ppm', ...
            drift_lpfCutoff_Hz, drift_winDur_sec, drift_strength, drift_max_ppm));
        legend('Measured residual lag', 'Applied correction dt(t)', 'Location','best'); legend('boxoff');
        grid on; box off; axis square

        if saveFigFiles
            if ~exist(figDir,'dir'); mkdir(figDir); end
            save_fig_safely(h2, fullfile(figDir, sprintf('%s_%s_Fig2_Drift_dt.png', animalID, fileID)));
        end
        close(h2);
    end

    % -------- Fig3: overlays (ONLY old subplot 1 and 4) as 1x2 --------
    if doDriftCorrection && makeFig3_overlays
        force_trim = double(RawData.data.forceSensor(:));                % analogFs

        % uncorrected trimmed pressure (from FiberData)
        pressU_TDT = double(trim_to_duration(asrow(FiberData.pressureSensor), tdtFs, trimTime, trialDuration));
        pressU_rs  = resample(pressU_TDT(:), analogFs, tdtFs);

        % corrected pressure (from RawData)
        pressC_TDT = double(RawData.data.pressureSensor(:));
        pressC_rs  = resample(pressC_TDT(:), analogFs, tdtFs);

        Lc = min([numel(force_trim), numel(pressU_rs), numel(pressC_rs)]);
        force_trim = force_trim(1:Lc);
        pressU_rs  = pressU_rs(1:Lc);
        pressC_rs  = pressC_rs(1:Lc);
        tA_trim    = (0:Lc-1).'/analogFs;

        anchors = RawData.notes.driftCorrection.anchors;

        % pick 4 timepoints but only plot #1 and #4
        tPickAll = pick_fig3_timepoints_nonanchor(force_trim, analogFs, anchors.t_kept, 4, ...
            fig3_spacing_sec, fig3_avoidAnchor_sec, fig3_segShow_sec);

        if numel(tPickAll) >= 4
            tPick = [tPickAll(1); tPickAll(4)];
        elseif numel(tPickAll) >= 2
            tPick = [tPickAll(1); tPickAll(end)];
        elseif numel(tPickAll) == 1
            tPick = tPickAll(1);
        else
            tPick = tA_trim(round(numel(tA_trim)/2));
        end

        h3 = figure('Name',[animalID ' ' fileID ' - Fig3 Drift Verify'], 'Color','w');
        % sgtitle('Representative overlays after dt(t) correction | showing only panels 1 and 4');

        for k = 1:numel(tPick)
            tc = tPick(k);
            i1 = max(1, round((tc - fig3_segShow_sec/2)*analogFs)+1);
            i2 = min(Lc, round((tc + fig3_segShow_sec/2)*analogFs)+1);

            tt   = tA_trim(i1:i2);

            fSeg  = force_trim(i1:i2);
            puSeg = pressU_rs(i1:i2);
            pcSeg = pressC_rs(i1:i2);

            fz  = zscore_local(fSeg);
            puz = zscore_local(puSeg);
            pcz = zscore_local(pcSeg);

            subplot(1,2,k);
            plot(tt, fz,  'k', 'LineWidth',0.8); hold on
            plot(tt, puz, 'Color',[0.6 0.6 0.6], 'LineWidth',0.8);
            plot(tt, pcz, 'r', 'LineWidth',0.8);
            xlabel('Time (s after trim)'); ylabel('z');
            if numel(tPickAll) >= 4
                title(sprintf('t=%.0f s', tc, (k==1)*1 + (k==2)*4));
            else
                title(sprintf('t=%.0f s', tc));
            end
            legend('Force','Press U','Press corr','Location','best'); legend('boxoff');
            axis tight; box off;
            set(gca,'TickLength',[0,0]);
            axis square
        end

        if saveFigFiles
            if ~exist(figDir,'dir'); mkdir(figDir); end
            save_fig_safely(h3, fullfile(figDir, sprintf('%s_%s_Fig3_DriftVerify_1and4.png', animalID, fileID)));
        end
        close(h3);
    end

    %======================================================================================
    % SAVE RAWDATA (ONLY AFTER FIGURES)
    %======================================================================================
    if isfield(RawData.data,'pressureSensor_preDrift')
    RawData.data = rmfield(RawData.data,'pressureSensor_preDrift');
    end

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
% Integer-sample shift (no interpolation)
if nargin < 4 || isempty(fillVal), fillVal = 0; end
x = asrow(x);
N = numel(x);
shift_samp = round(abs(shift_samp));

if shift_samp == 0
    y = x; return;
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

function [lagSamp, rPeak, peakRatio] = lag_lpf_xcorr(x, y, Fs, maxLag, lpfOrder, lpfCutoff_Hz, useZ, excl)
x = double(x(:));
y = double(y(:));

% LPF (zero-phase)
xF = lowpass_filtfilt(x, Fs, lpfCutoff_Hz, lpfOrder);
yF = lowpass_filtfilt(y, Fs, lpfCutoff_Hz, lpfOrder);

if useZ
    xF = zscore_local(xF);
    yF = zscore_local(yF);
else
    xF = xF - mean(xF,'omitnan');
    yF = yF - mean(yF,'omitnan');
end

[r,lags] = xcorr(xF, yF, maxLag, 'coeff');

% Use abs peak for robustness (polarity inversion)
[~, ix] = max(abs(r));
rPeak   = r(ix);
lagSamp = lags(ix);

mask = true(size(r));
i1 = max(1, ix-excl);
i2 = min(numel(r), ix+excl);
mask(i1:i2) = false;

r2 = r(mask);
if isempty(r2) || all(~isfinite(r2))
    peakRatio = 1;
else
    secondMax = max(abs(r2));
    if secondMax <= 0
        peakRatio = inf;
    else
        peakRatio = abs(rPeak) / secondMax;
    end
end
end

function [pressCorr_TDT, dtModel, anchors] = correct_tdt_by_timevarying_shift(varargin)
% correct_tdt_by_timevarying_shift
%
% Drift correction using duplicated force/pressure:
%   - compute stable residual lags (anchors) over windows on ANALOG grid
%   - build dt(t) from anchors using shape-preserving interpolation (pchip) + clamp
%   - optionally smooth dt(t) mildly
%   - apply a PARTIAL reference removal to avoid early over-correction while still
%     moving early samples (your "something in between" requirement)
%   - apply time-warp on TDT grid: pressCorr(t) = pressU(t + dt_corr(t))
%
% Expected inputs (in your call order):
%   1  forceA                  (trimmed force @ analogFs)
%   2  analogFs
%   3  pressT                  (trimmed TDT pressure @ tdtFs, UNCORRECTED)
%   4  tdtFs
%   5  winDur_sec
%   6  step_sec
%   7  maxLag_sec
%   8  lpfOrder
%   9  lpfCutoff_Hz
%  10  useZ
%  11  jitter_sec
%  12  agree_ms
%  13  keep_rMax_prct          (percentile; keep top by |rPeak|)
%  14  keep_peakRatio_prct     (percentile; keep top by peak uniqueness)
%
% Optional additional inputs (recommended):
%  15  drift_strength          (>=0; 1 = full, can be >1 if you want)
%  16  drift_ref_time_sec      (reference time on trimmed axis, e.g. 0 or median(tK))
%  17  drift_ref_fraction      (0..1; subtract this fraction of dtRef; 0.3–0.7 typical)
%  18  smooth_sec              (seconds; 0 disables; 120–600 typical)
%
% Outputs:
%   pressCorr_TDT  - corrected TDT pressure (tdtFs)
%   dtModel        - struct containing dt(t) used for correction (on analog grid)
%   anchors        - struct containing kept anchors + thresholds

% -------------------- Parse inputs (version tolerant) --------------------
if numel(varargin) < 14
    error('correct_tdt_by_timevarying_shift:NotEnoughArgs', ...
        'Need at least 14 inputs, got %d.', numel(varargin));
end

forceA             = varargin{1};
analogFs           = varargin{2};
pressT             = varargin{3};
tdtFs              = varargin{4};
winDur_sec         = varargin{5};
step_sec           = varargin{6};
maxLag_sec         = varargin{7};
lpfOrder           = varargin{8};
lpfCutoff_Hz       = varargin{9};
useZ               = varargin{10};
jitter_sec         = varargin{11};
agree_ms           = varargin{12};
keep_rMax_prct     = varargin{13};
keep_peakRatio_prct= varargin{14};

% Optional
if numel(varargin) >= 15 && ~isempty(varargin{15}), drift_strength = varargin{15}; else, drift_strength = 1; end
if numel(varargin) >= 16 && ~isempty(varargin{16}), drift_ref_time_sec = varargin{16}; else, drift_ref_time_sec = 0; end
if numel(varargin) >= 17 && ~isempty(varargin{17}), drift_ref_fraction = varargin{17}; else, drift_ref_fraction = 0.5; end
if numel(varargin) >= 18 && ~isempty(varargin{18}), smooth_sec = varargin{18}; else, smooth_sec = 300; end

drift_strength     = max(0, drift_strength);            % allow >1
drift_ref_fraction = max(0, min(1, drift_ref_fraction));% keep sane

% --------------------------- Prepare signals ---------------------------
forceA = double(forceA(:));
pressT = double(pressT(:));

% resample TDT pressure onto analog grid for lag estimation
pressA = resample(pressT, analogFs, tdtFs);

L = min(numel(forceA), numel(pressA));
forceA = forceA(1:L);
pressA = pressA(1:L);
tA     = (0:L-1).'/analogFs;

% -------------------- Windowing / stability criteria --------------------
winDur_samp = round(winDur_sec * analogFs);
step_samp   = round(step_sec   * analogFs);
maxLag      = round(maxLag_sec * analogFs);

jitter_samp = round(jitter_sec * analogFs);
agree_samp  = round((agree_ms/1000) * analogFs);
excl_samp   = round(0.5 * analogFs);    % exclude ±0.5 s around peak to measure uniqueness

centers = (1+winDur_samp) : step_samp : (L-winDur_samp);
nW = numel(centers);

t_mid  = nan(nW,1);
lag_s  = nan(nW,1);
rPk    = nan(nW,1);
pRat   = nan(nW,1);
stable = false(nW,1);

for ii = 1:nW
    c = centers(ii);
    t_mid(ii) = tA(c);

    c3 = [c-jitter_samp, c, c+jitter_samp];
    lag3 = nan(3,1); r3 = nan(3,1); pr3 = nan(3,1);

    for kk = 1:3
        ck = c3(kk);
        idx = (ck-floor(winDur_samp/2)):(ck+floor(winDur_samp/2));
        if idx(1) < 1 || idx(end) > L, continue; end

        [lagSamp, rPeak, prTmp] = lag_lpf_xcorr( ...
            forceA(idx), pressA(idx), analogFs, maxLag, ...
            lpfOrder, lpfCutoff_Hz, useZ, excl_samp);

        lag3(kk) = lagSamp;
        r3(kk)   = rPeak;
        pr3(kk)  = prTmp;
    end

    if any(isnan(lag3)), continue; end

    % stability: three nearby windows agree
    if (max(lag3) - min(lag3)) <= agree_samp
        stable(ii) = true;
        lag_s(ii)  = lag3(2) / analogFs;  % seconds
        rPk(ii)    = r3(2);               % signed peak corr
        pRat(ii)   = pr3(2);              % peak uniqueness
    end
end

ok = stable & isfinite(lag_s) & isfinite(rPk) & isfinite(pRat);
if nnz(ok) < 4
    error('DriftCorr:TooFewStable','Too few stable drift windows.');
end

% Keep anchors by quality thresholds
rThr = prctile(abs(rPk(ok)), keep_rMax_prct);
pThr = prctile(pRat(ok),     keep_peakRatio_prct);
good = ok & (abs(rPk) >= rThr) & (pRat >= pThr);

if nnz(good) < 4
    error('DriftCorr:TooFewKept','Too few kept drift anchors.');
end

tK  = t_mid(good);
dtK = lag_s(good);
rK  = rPk(good);
pK  = pRat(good);

[tK, sidx] = sort(tK);
dtK = dtK(sidx);
rK  = rK(sidx);
pK  = pK(sidx);

% -------------------- Build dt(t) from anchors (pchip) -------------------
% dt_meas(t) = measured residual lag on ANALOG grid, seconds
dt_meas = interp1(tK, dtK, tA, 'pchip');

% clamp outside anchor support (no extrap)
dt_meas(tA < tK(1)) = dtK(1);
dt_meas(tA > tK(end)) = dtK(end);

% mild smoothing (optional)
if isfinite(smooth_sec) && smooth_sec > 0
    smooth_samp = max(3, round(smooth_sec*analogFs));
    smooth_samp = smooth_samp + mod(smooth_samp+1,2); % force odd
    dt_meas = movmedian(dt_meas, smooth_samp, 'omitnan');
end

% ---------------- Partial reference removal (moves early SOME) -----------
% dtRef evaluated at a chosen time (often 0 or first anchor)
dtRef = interp1(tA, dt_meas, drift_ref_time_sec, 'linear', 'extrap');

% effective dt: subtract only a fraction of dtRef
dt_effective = dt_meas - drift_ref_fraction * dtRef;

% correction to APPLY:
%   pressCorr(t) = pressU(t + dt_corr(t))
% If force lags press by +dt_effective, we want to shift press forward by dt_effective,
% so dt_corr = -dt_effective (same sign convention as earlier code).
dt_corr = -drift_strength * dt_effective;

% -------------------- Apply time-varying shift on TDT --------------------
pressCorr_TDT = apply_timevarying_shift_to_TDT_singlepass(pressT, tdtFs, tA, dt_corr);

% --------------------------- Outputs / structs ---------------------------
dtModel = struct();
dtModel.modelType = 'anchor_pchip';
dtModel.tA = tA;
dtModel.dt_meas = dt_meas;           % seconds (measured)
dtModel.dt_effective = dt_effective; % seconds (after partial ref removal)
dtModel.dt_corr = dt_corr;           % seconds (applied)
dtModel.dt_full = dt_corr;           % for your Fig2 plotting
dtModel.strength = drift_strength;
dtModel.ref_time_sec = drift_ref_time_sec;
dtModel.ref_fraction = drift_ref_fraction;
dtModel.smooth_sec = smooth_sec;
dtModel.notes = sprintf(['Anchor-based pchip drift model + clamp + movmedian(%gs). ' ...
    'Partial ref removal: frac=%.2f at t=%.1fs. strength=%.2f.'], ...
    smooth_sec, drift_ref_fraction, drift_ref_time_sec, drift_strength);

anchors = struct();
anchors.t_kept = tK;
anchors.dt_kept = dtK;
anchors.rPeak_kept = rK;
anchors.pr_kept = pK;
anchors.rThr = rThr;
anchors.pThr = pThr;

end


function xT_corr = apply_timevarying_shift_to_TDT_singlepass(xT, tdtFs, tA, dtA)
% Single-pass time warp on TDT grid:
%   x_corr(tT) = x(tT + dt(tT))
xT = double(xT(:));
Nt = numel(xT);
tT = (0:Nt-1).'/tdtFs;

% Clamp time to anchor support before interp (no extrap)
tTc = tT;
tTc(tTc < tA(1)) = tA(1);
tTc(tTc > tA(end)) = tA(end);

dtT = interp1(tA, dtA(:), tTc, 'linear');

tTq = tT + dtT;

% clamp query times to signal support
tTq(tTq < tT(1)) = tT(1);
tTq(tTq > tT(end)) = tT(end);

xT_corr = interp1(tT, xT, tTq, 'linear');
end

function tPick = pick_fig3_timepoints_nonanchor(forceA, Fs, tK, nPick, spacing_sec, avoid_sec, segShow_sec)
forceA = double(forceA(:));
tA = (0:numel(forceA)-1).'/Fs;

half = segShow_sec/2;
iMin = max(1, round((0+half)*Fs)+1);
iMax = min(numel(forceA), round((tA(end)-half)*Fs)+1);
candidates = (iMin:iMax).';

% exclude near anchors
ok = true(size(candidates));
for i = 1:numel(tK)
    ok = ok & (abs(tA(candidates) - tK(i)) > avoid_sec);
end
candidates = candidates(ok);

% activity score: movstd(5s)
act = movstd(forceA, max(1,round(5*Fs)), 0, 'omitnan');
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

% fallback: relax spacing slightly if needed
if numel(tPick) < nPick
    for ii = 1:numel(ord)
        tc = tA(candidates(ord(ii)));
        if all(abs(tc - tPick) >= 0.6*spacing_sec)
            tPick(end+1,1) = tc; %#ok<AGROW>
        end
        if numel(tPick) >= nPick, break; end
    end
end

tPick = sort(tPick);
end

function figDir = find_fig_dir_animalRoot(rawDataFileID, animalID)
% Save under <AnimalID>/Figures/XCorr Shift regardless of current working folder
basePath = fileparts(rawDataFileID);
if isempty(basePath) || ~isfolder(basePath)
    basePath = pwd;
end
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
