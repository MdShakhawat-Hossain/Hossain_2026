function [] = TemplateMatchFiberData_FP_Optimized(FiberDataFileIDs,rawDataFileIDs,trimTime)
%________________________________________________________________________________________________________________________
% Purpose:
%   Sync TDT (FiberData) with LabVIEW (RawData) using duplicated force sensor / pressure sensor.
%   - Resamples both sync signals to dsFs, selects a segment (manual or automatic),
%   - Computes xcorr(labviewSeg, fiberSeg),
%   - Picks BEST peak anywhere (positive or negative) using MAX ABS correlation magnitude,
%   - Uses SIGN of lag to shift ONLY LabVIEW:
%         lag > 0  => LabVIEW lags TDT  => ADVANCE LabVIEW (drop samples)
%         lag < 0  => LabVIEW leads TDT => DELAY   LabVIEW (pad zeros)
%   - Trims both streams to the same duration and inserts TDT fiber signals into RawData.data.
%
% Added feature:
%   - Save manual window (startT/endT) and reuse it next run for the SAME file.
%________________________________________________________________________________________________________________________

% --------------------------- USER TUNABLES ------------------------------
dsFs            = 100;      % xcorr working rate (Hz)
maxLag_sec      = 20;       % max lag searched in xcorr (seconds)
useManualWindow = true;     % true = you click start/end of segment
autoWindow_sec  = 30;       % if manual=false, window length in seconds
minWindow_sec   = 5;        % sanity: minimum window for xcorr
useCoeffNorm    = true;     % xcorr normalization ('coeff') to reduce scale issues
zscoreSync      = true;     % z-score segments before xcorr (often helps)
detrendConst    = true;     % remove DC from sync

% reuse any previously-saved manual window if present
reuseSavedManualWindow = true;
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

    trialDuration = RawData.notes.trialDuration_long;   % seconds (nominal)

    %% Optional: if weird dynamics were removed, zero stim during removed window (kept from your original)
    if isfield(FiberData.params,'WData') == 1
        startSample = (analogFs*(FiberData.params.WData.StartDataRemove + trimTime)) + 1;
        endSample   = (analogFs*(FiberData.params.WData.EndDataRemove   + trimTime));
        startSample = max(1,round(startSample));
        endSample   = min(length(RawData.data.stimulations_long),round(endSample));
        if startSample < endSample
            % keep stimulations_long as row if it is row
            stimLong = RawData.data.stimulations_long;
            stimLong(startSample:endSample) = 0;
            RawData.data.stimulations_long = stimLong;
        end
    end

    %% Build sync signals (force sensor) and resample to dsFs
    % Use column vectors internally for resample/xcorr
    labviewSync = resample(RawData.data.forceSensor_long(:), dsFs, analogFs);
    fiberSync   = resample(FiberData.pressureSensor(:),     dsFs, tdtFs);

    if detrendConst
        labviewSync = detrend(labviewSync,'constant');
        fiberSync   = detrend(fiberSync,'constant');
    end

    % Match lengths for display/selection convenience
    L = min(length(labviewSync), length(fiberSync));
    labviewSync = labviewSync(1:L);
    fiberSync   = fiberSync(1:L);
    tSync       = (0:L-1).'/dsFs;

    %% ---------------- Try to load a previously-saved manual window ----------------
    loadedWindow = false;
    savedStartT = [];
    savedEndT   = [];

    sidecarFile = [rawDataFileID '_XCorrManualWindow.mat'];

    if reuseSavedManualWindow
        % (A) Prefer sidecar if it exists
        if exist(sidecarFile,'file') == 2
            S = load(sidecarFile,'xcorrWindow');
            if isfield(S,'xcorrWindow') && isfield(S.xcorrWindow,'startT') && isfield(S.xcorrWindow,'endT')
                savedStartT = S.xcorrWindow.startT;
                savedEndT   = S.xcorrWindow.endT;
                loadedWindow = true;
            end
        end

        % (B) Fallback: RawData.notes
        if ~loadedWindow && isfield(RawData,'notes') && isfield(RawData.notes,'xcorr_manualWindow')
            MW = RawData.notes.xcorr_manualWindow;
            if isfield(MW,'startT') && isfield(MW,'endT')
                savedStartT = MW.startT;
                savedEndT   = MW.endT;
                loadedWindow = true;
            end
        end

        % Validate loaded window against current tSync length
        if loadedWindow
            if isempty(savedStartT) || isempty(savedEndT) || ~isfinite(savedStartT) || ~isfinite(savedEndT)
                loadedWindow = false;
            else
                savedStartT = max(0, min(savedStartT, tSync(end)));
                savedEndT   = max(0, min(savedEndT,   tSync(end)));
                if savedEndT <= savedStartT || (savedEndT - savedStartT) < minWindow_sec
                    loadedWindow = false;
                end
            end
        end

        if loadedWindow
            startT = savedStartT;
            endT   = savedEndT;
            useManualWindow_effective = true;  % for notes
            disp(sprintf('Reusing saved manual window: startT=%.3f s, endT=%.3f s', startT, endT));
        else
            useManualWindow_effective = useManualWindow;
        end
    else
        useManualWindow_effective = useManualWindow;
    end
    %% Segment selection (manual recommended)
    if useManualWindow_effective && ~loadedWindow
        hSel = figure('Name',[animalID ' ' fileID ' - SELECT SYNC WINDOW (click start then end)'], ...
            'Color','w'); %#ok<NASGU>
        plot(tSync, fiberSync, 'k'); hold on
        plot(tSync, labviewSync, 'r');
        xlabel('Time (s)'); ylabel('A.U.'); title('Click START then END of a clean force event segment'); axis tight
        legend('TDT sync','LabVIEW sync','Location','best');

        [xClick,~] = ginput(2);
        xClick = sort(xClick(:));
        if numel(xClick) < 2
            warning('Manual selection failed; falling back to automatic middle window.');
            useManualWindow_effective = false;
            close(gcf);
        else
            startT = max(0, xClick(1));
            endT   = min(tSync(end), xClick(2));
            close(gcf);

            if (endT-startT) < minWindow_sec
                warning('Selected window too short. Falling back to automatic middle window.');
                useManualWindow_effective = false;
            else
                % save the chosen manual window
                xcorrWindow = struct();
                xcorrWindow.startT = startT;
                xcorrWindow.endT   = endT;
                xcorrWindow.dsFs   = dsFs;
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
        end
    end

    if ~useManualWindow_effective
        winL = max(round(autoWindow_sec*dsFs), round(minWindow_sec*dsFs));
        mid  = round(L/2);
        q1   = max(1, mid - floor(winL/2));
        q2   = min(L, q1 + winL - 1);
        q1   = max(1, q2 - winL + 1);
    else
        q1 = max(1, round(startT*dsFs)+1);
        q2 = min(L, round(endT*dsFs)+1);
    end

    labviewSeg = labviewSync(q1:q2);
    fiberSeg   = fiberSync(q1:q2);
    tSeg       = (0:length(fiberSeg)-1).'/dsFs;

    if zscoreSync
        labviewSeg = safe_zscore(labviewSeg);
        fiberSeg   = safe_zscore(fiberSeg);
    end

    %% Cross-correlation
    maxLag = round(maxLag_sec*dsFs);

    if useCoeffNorm
        [r,lags] = xcorr(labviewSeg, fiberSeg, maxLag, 'coeff');
    end

    % pick best lag ANYWHERE by maximum absolute correlation magnitude
    [~, idx] = max(abs(r));
    bestLag_ds  = lags(idx);              % signed lag (dsFs samples)
    bestLag_sec = bestLag_ds/dsFs;        % signed seconds

    % MATLAB xcorr(labview, fiber):
    %   bestLag > 0 => LabVIEW lags fiber => ADVANCE LabVIEW by bestLag
    %   bestLag < 0 => LabVIEW leads fiber => DELAY   LabVIEW by abs(bestLag)
    if bestLag_ds >= 0
        shiftMode = 'advance';
        shift_ds  = bestLag_ds;                 % >=0
    else
        shiftMode = 'delay';
        shift_ds  = abs(bestLag_ds);            % >=0
    end
    shift_sec = shift_ds/dsFs;

    disp(['xcorr peak lag (LabVIEW vs TDT): ' num2str(bestLag_sec,'%0.4f') ' s.']);
    disp(['Applying shift to LabVIEW ONLY: ' shiftMode ' by ' num2str(shift_sec,'%0.4f') ' s.']); disp(' ');

    %% Plot: raw segment, xcorr, matched segment (VISIBLE, live)
    hFig = figure('Name',[animalID ' ' fileID ' - XCorr Sync Verify'], 'Color','w');

    subplot(3,1,1);
    plot(tSeg, fiberSeg, 'k'); hold on
    plot(tSeg, labviewSeg, 'r');
    xlabel('Time (s)'); ylabel('A.U.');
    title('Raw sync segment (resampled to dsFs)');
    axis tight; legend('TDT seg','LabVIEW seg','Location','best'); set(gca,'TickLength',[0,0])

    subplot(3,1,2);
    plot(lags/dsFs, r, 'k'); hold on
    xline(bestLag_sec,'--');
    xlabel('Lag (s)'); ylabel('xcorr');
    title(sprintf('xcorr(labviewSeg, fiberSeg) | chosen lag = %.4f s', bestLag_sec));
    axis tight; set(gca,'TickLength',[0,0])

    % Apply the segment shift for visualization
    if strcmpi(shiftMode,'advance')
        labviewSegShift = advance_by_samples(labviewSeg, shift_ds);
    else
        labviewSegShift = delay_by_samples(labviewSeg, shift_ds);
    end
    L3 = min(length(fiberSeg), length(labviewSegShift));
    fiberSeg3 = fiberSeg(1:L3);
    labviewSeg3 = labviewSegShift(1:L3);
    tSeg3 = (0:L3-1).'/dsFs;

    subplot(3,1,3);
    plot(tSeg3, fiberSeg3, 'k'); hold on
    plot(tSeg3, labviewSeg3, 'b');
    xlabel('Time (s)'); ylabel('A.U.');
    title(['After alignment (LabVIEW ' shiftMode ' by ' num2str(shift_sec,'%0.4f') ' s)']);
    axis tight; legend('TDT seg','LabVIEW shifted','Location','best'); set(gca,'TickLength',[0,0])

    drawnow;

    %% Apply the SAME signed shift to all LabVIEW streams (TDT stays fixed)
    offA = round(shift_sec * analogFs);
    offW = round(shift_sec * whiskFs);
    offP = round(shift_sec * pupilFs);

    labviewFields = {'cortical_LH','cortical_RH','EMG','forceSensor','stimulations'};
    for cc = 1:length(labviewFields)
        x = RawData.data.([labviewFields{cc} '_long']);
        x = asrow(x);  % <-- keep row orientation
        if strcmpi(shiftMode,'advance')
            x = advance_by_samples(x, offA);
        else
            x = delay_by_samples(x, offA);
        end
        RawData.data.(labviewFields{cc}) = trim_to_duration(x, analogFs, trimTime, trialDuration); % returns row
    end

    if isfield(RawData.data,'whiskerAngle_long')
        x = asrow(RawData.data.whiskerAngle_long);
        if strcmpi(shiftMode,'advance')
            x = advance_by_samples(x, offW);
        else
            x = delay_by_samples(x, offW);
        end
        RawData.data.whiskerAngle = trim_to_duration(x, whiskFs, trimTime, trialDuration); % row
    end

    if isfield(RawData.data,'Pupil') == 1 && isfield(RawData.data.Pupil,'diameter') == 1
        x = asrow(RawData.data.Pupil.diameter);
        if strcmpi(shiftMode,'advance')
            x = advance_by_samples(x, offP);
        else
            x = delay_by_samples(x, offP);
        end
        RawData.data.pupilDiameter = trim_to_duration(x, pupilFs, trimTime, trialDuration); % row

        if isfield(RawData.data.Pupil,'movement') == 1
            xm = asrow(RawData.data.Pupil.movement);
            if strcmpi(shiftMode,'advance')
                xm = advance_by_samples(xm, offP);
            else
                xm = delay_by_samples(xm, offP);
            end
            RawData.data.pupilMovement = trim_to_duration(xm, pupilFs, trimTime, trialDuration); % row
        end
    end

    %% Apply trim to TDT signals and write into RawData.data (NO shifting here)
    if isfield(RawData.data,'NE');  RawData.data = rmfield(RawData.data,'NE');  end
    if isfield(RawData.data,'Ach'); RawData.data = rmfield(RawData.data,'Ach'); end
    if isfield(RawData.data,'ACh'); RawData.data = rmfield(RawData.data,'ACh'); end

    tdtFields = {'NE','ACh'};
    tdtSub    = {'dFF0_p','dFF0_z'};
    for cc = 1:length(tdtFields)
        for dd = 1:length(tdtSub)
            subsub = fieldnames(FiberData.(tdtFields{cc}).(tdtSub{dd}))';
            for nn = 1:length(subsub)
                sig = FiberData.(tdtFields{cc}).(tdtSub{dd}).(subsub{nn});
                sig = asrow(sig); % <-- keep row
                RawData.data.(tdtFields{cc}).(tdtSub{dd}).(subsub{nn}) = ...
                    trim_to_duration(sig, tdtFs, trimTime, trialDuration); % row
            end
        end
    end

    if isfield(FiberData,'pressureSensor')
        ps = asrow(FiberData.pressureSensor);
        RawData.data.pressureSensor = trim_to_duration(ps, tdtFs, trimTime, trialDuration); % row
    end

    %% Notes + save
    RawData.notes.offsetCorrect      = true;
    RawData.notes.trimTime           = trimTime;
    RawData.notes.xcorr_bestLag_sec  = bestLag_sec;     % signed lag from xcorr
    RawData.notes.appliedShift_sec   = shift_sec;       % magnitude applied
    RawData.notes.appliedShift_mode  = shiftMode;       % 'advance' or 'delay'
    RawData.notes.dsFs_xcorr         = dsFs;
    RawData.notes.maxLag_sec_xcorr   = maxLag_sec;
    RawData.notes.manualWindow_xcorr = useManualWindow_effective;

    RawData.notes.xcorr_window_q1q2_dsFs = [q1 q2];
    RawData.notes.xcorr_window_startEndT_sec = [tSync(q1) tSync(q2)];

    save(rawDataFileID,'RawData','-v7.3')

    %% Save verification plot
    [pathstr,~,~] = fileparts(cd);
    dirpath = [pathstr filesep 'Figures' filesep 'XCorr Shift' filesep];
    if ~exist(dirpath,'dir'); mkdir(dirpath); end
    savefig(hFig, [dirpath animalID '_' fileID '_XCorrShift_Verify_SIGNED']);
    close(hFig);
end

end

%% ===================== helpers =====================

function y = asrow(x)
% Force 1xN row vector. Preserves class.
if isempty(x)
    y = x;
    return
end
y = reshape(x,1,[]);
end

function y = advance_by_samples(x, nAdvance)
% Advance signal by dropping first nAdvance samples (no padding).
x = asrow(x);
if nAdvance <= 0
    y = x;
    return
end
if nAdvance >= numel(x)
    y = x(end); % degenerate safeguard (still 1x1)
    return
end
y = x(nAdvance+1:end);
end

function y = delay_by_samples(x, nDelay)
% Delay signal by padding nDelay samples at the beginning (zeros).
x = asrow(x);
if nDelay <= 0
    y = x;
    return
end
pad = zeros(1,nDelay,'like',x);
y = [pad x];
end

function y = trim_to_duration(x, Fs, trimTime, trialDuration)
% Trim to [trimTime, trialDuration-trimTime] window based on available samples.
x = asrow(x);
startIdx = max(1, round(trimTime*Fs) + 1);
endIdx   = min(numel(x), round((trialDuration - trimTime)*Fs));
if endIdx < startIdx
    idx = min(startIdx, numel(x));
    y = x(idx);          % 1x1
else
    y = x(startIdx:endIdx);
end
y = asrow(y);            % guarantee row
end

function z = safe_zscore(x)
% zscore for column vectors used in xcorr domain
x = x(:);
sx = std(x);
if sx < eps
    z = x - mean(x);
else
    z = (x - mean(x))./sx;
end
end
