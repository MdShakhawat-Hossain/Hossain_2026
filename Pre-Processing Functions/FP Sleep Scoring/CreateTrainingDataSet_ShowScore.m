function [] = CreateTrainingDataSet_ShowScore(procDataFileIDs, NBins)
%CREATETRAININGDATASET_SLEEPSCORE  Interactive manual sleep scoring and training-label export.
%   CreateTrainingDataSet_SleepScore(PROCDATAFILEIDs, NBINS) launches an
%   interactive workflow to generate per-5-second sleep state labels for one or
%   more processed data files. It saves the labels as a table named
%   'trainingTable' into a companion *TrainingData.mat* file for each input.
%
%   ───────────────────────────────────────────────────────────────────────────
%   SYNTAX
%       CreateTrainingDataSet_SleepScore(procDataFileIDs, NBins)
%
%   INPUTS
%       procDataFileIDs  Char array (N×M) or cellstr, each row/element the path
%                        to a *ProcData.mat* file to score. For each file:
%                          • The function expects a sibling *ModelData.mat*
%                            (same prefix) and will create a *TrainingData.mat*
%                            (same prefix).
%                          • File naming convention: the string before the final
%                            12 characters (e.g., 'ProcData.mat') is used as the
%                            base; the function replaces it with 'ModelData.mat'
%                            and 'TrainingData.mat'. Example:
%                              'AnimalA_2023-08-01_ProcData.mat'
%                              → 'AnimalA_2023-08-01_ModelData.mat'
%                              → 'AnimalA_2023-08-01_TrainingData.mat'
%
%       NBins            Positive integer. Number of 5-second bins to label for
%                        each file (i.e., NBins = round(totalDurationSeconds/5)).
%
%   OUTPUTS
%       None returned. For each input file, a new file
%       <prefix>TrainingData.mat is written containing:
%
%           trainingTable              % MATLAB table
%             .behavState (NBins×1)   % cellstr per 5-s bin:
%                                      'Not Sleep' | 'NREM Sleep' | 'REM Sleep'
%                                      (Any bins left empty [] during scoring
%                                       are filled as 'Not Sleep' at save time.)
%
%   QUICK START
%       % One file, 1 hour at 5-s bins → 720 bins
%       CreateTrainingDataSet_SleepScore('AnimalA_ProcData.mat', 720)
%
%       % Multiple files (char array with one path per row)
%       files = char( ...
%           'AnimalA_2023-08-01_ProcData.mat', ...
%           'AnimalA_2023-08-02_ProcData.mat');
%       CreateTrainingDataSet_SleepScore(files, 720)
%
%   WHAT THIS DOES
%       • Loads the selected *ProcData.mat* and *ModelData.mat* files.
%       • Opens a multi-panel figure for visual inspection
%         (via GenerateSingleFigures_for_SleepScoring).
%       • Provides a non-blocking control panel with fast actions:
%            Continue        – accept the selection and advance one bin
%            End here        – stop scoring now (rest of active region left empty)
%            Finish window   – set all empty bins in current view to 'Not Sleep'
%            View remainder  – inspect the rest quickly (click-to-zoom enabled)
%            Bulk label (plot) – label an interval by clicking start/end
%            Bulk label (time) – label an interval by typing start/end seconds
%            Jump in plot    – jump the cursor by clicking a time on the plot
%            Jump in time    – jump the cursor by typing a time (s)
%       • Supports two scoring scopes per file:
%            1) Full-file scoring (optionally pass a start time in seconds)
%            2) Windowed scoring (score only specific time ranges)
%       • Enforces ≥500-second viewing windows in windowed mode for context.
%       • Skips files that already have a *TrainingData.mat* (no overwrite).
%
%   INTERACTION MODEL
%       Per 5-s bin (or when bulk labeling), select one of:
%         'Not Sleep'  |  'NREM Sleep'  |  'REM Sleep'
%       The main figure supports horizontal zooming; the control panel can be
%       used at any time without blocking (actions are polled during GUI wait).
%
%   ROBUSTNESS & EDGE CASES
%       • Existing *TrainingData.mat*: function prints a message and continues.
%       • Windowed mode: overlapping/touching windows are merged automatically.
%       • View logic ensures the plotted window is at least 500 s wide (or 200 s
%         if middle-click in the special view mode) and keeps the active bin in
%         view.
%       • Any bins left unlabeled ([]) at the end are set to 'Not Sleep' before
%         saving, guaranteeing a complete label vector of length NBins.
%
%   DEPENDENCIES (must exist on path)
%       • GenerateSingleFigures_for_SleepScoring
%           – Creates the per-file overview figure used during scoring.
%       • SelectSleepState_GUI
%           – Modal-style mini-GUI that captures a single bin label
%             (Not Sleep / NREM Sleep / REM Sleep).
%       • colors (utility) – Provides named RGB triplets (e.g., 'electric purple').
%
%   FILES CREATED
%       <prefix>TrainingData.mat   % contains 'trainingTable' with 'behavState'
%
%   NAMING CONVENTION
%       Given input '<prefix>ProcData.mat':
%         Loads:  '<prefix>ModelData.mat'
%         Saves:  '<prefix>TrainingData.mat'
%       The function derives <prefix> by removing the last 12 characters from the
%       input filename and appending the new suffix.
%
%   NOTES & BEST PRACTICES
%       • NBins should match the underlying data duration at 5-s resolution. If
%         unsure, compute NBins = floor(total_seconds / 5).
%       • For long sessions, prefer bulk labeling for obvious blocks (e.g., long
%         continuous NREM), then refine individual bins.
%       • Use 'View remainder' to quickly inspect the rest without committing
%         labels; click-to-zoom is enabled in that mode:
%             left-click = center 500 s
%             double-click = zoom in
%             right-click = zoom out
%             middle-click 200 s
%
%   EXAMPLE (FULL WORKFLOW)
%       % Score only two windows inside a 1-hour file, label the rest as Not Sleep:
%       NBins = 3600/5;  % 720
%       CreateTrainingDataSet_SleepScore('AnimalA_ProcData.mat', NBins)
%       % In the prompts:
%       %   → Choose '2) Specific time windows only'
%       %   → Provide windows, e.g., [600 1200; 2400 2700]
%       %   → Use bulk labeling + per-bin corrections as needed
%       %   → 'Finish window' to fill remaining empty bins in view as Not Sleep
%       %   → Save occurs automatically at the end
%
%   TROUBLESHOOTING
%       • If the control panel does not appear: ensure figure creation is not
%         suppressed and the function is not running in 'nogui' mode.
%       • If SelectSleepState_GUI does not open: confirm it is on the MATLAB path.
%       • If colors('electric purple') errors: ensure the 'colors' helper is on
%         the path or replace with a hard-coded RGB triplet.
%
%   SEE ALSO
%       GenerateSingleFigures_for_SleepScoring, SelectSleepState_GUI
%
%   Copyright (c) <Md Shakhawat Hossain / 2025>.
clc;
%% Load the data and other information
for a = 1:size(procDataFileIDs,1)
    procDataFileID      = procDataFileIDs(a,:);
    modelDataFileID     = [procDataFileID(1:end-12) 'ModelData.mat'];
    trainingDataFileID  = [procDataFileID(1:end-12) 'TrainingData.mat'];

    if ~exist(trainingDataFileID,'file')
        disp(['Loading ' procDataFileID ' for manual sleep scoring. (' num2str(a) '/' num2str(size(procDataFileIDs,1)) ')' ]); disp(' ')
        S = load(procDataFileID); %#ok<NASGU>
        M = load(modelDataFileID); %#ok<NASGU>
        saveFigs = 'n';

        %------ Plot (ECoG forced true) ------
        [figHandle,ax1,ax2,ax3,ax4,ax6] = GenerateSingleFigures_for_SleepScoring(procDataFileID,saveFigs); %#ok<ASGLU>

        figure(figHandle); 
        freezeLegends(figHandle);
        drawnow;
        try
            pan(figHandle,'off');
            z = zoom(figHandle);
            z.Motion = 'horizontal';   % horizontal zoom by default
            z.Enable = 'on';
        catch
            pan off; zoom xon;
        end

        %------ Control panel ------
        cpFig = createControlPanel(figHandle);
        setappdata(figHandle,'cpFig',cpFig);
        % actions: '', 'view', 'end', 'jump_plot', 'jump_time', 'continue', 'bulk_plot', 'bulk_time', 'finishwin'
        setappdata(figHandle,'cpAction','');

        disp('Explore plots (zoom/pan). Press ENTER in the command window when ready to decide...');
        ~input('','s'); % wait for ENTER

        %------ High-level decision ------
        disp('Decision options:');
        disp('  1) Mark ENTIRE FILE as AWAKE (Not Sleep) and skip to next file');
        disp('  2) Proceed to manual scoring');
        choice1 = input('Enter 1 or 2: ');
        numBins = NBins;
        behavioralState = cell(numBins,1);   % <-- no prefill
        allDur_s = numBins*5;

        % Store scoring state on main figure for external viewers (e.g., Plot scores button)
        setappdata(figHandle,'behavioralState',behavioralState);
        setappdata(figHandle,'numBins',numBins);
        setappdata(figHandle,'binWidth_s',5);
        setappdata(figHandle,'allDur_s',allDur_s);
        setappdata(figHandle,'procDataFileID',procDataFileID);

        if choice1 == 1
            % all awake
            for b = 1:numBins, behavioralState{b,1} = 'Not Sleep'; end
            if ishghandle(cpFig), try, close(cpFig); catch, end, end
            close(figHandle)
            if exist('paramsTable','var') ~= 1, paramsTable = table; end %#ok<NASGU>
            paramsTable.behavState = behavioralState; %#ok<STRNU>
            trainingTable = paramsTable; %#ok<NASGU>
            save(trainingDataFileID, 'trainingTable')
            disp('Saved file as all AWAKE (Not Sleep). Moving to next file...'); disp(' ')
            continue
        end

        %------ Manual scope ------
        disp('Manual scoring scope:');
        disp('  1) Full file');
        disp('  2) Specific time windows only');
        scopeChoice = input('Enter 1 or 2: ');

        binsToScore = 1:numBins;  % default
        windows = [];

        if scopeChoice == 1
            % Full-file with optional late start
            startFrom_s = input('Full file START time in seconds (default 0): ');
            if isempty(startFrom_s) || ~isnumeric(startFrom_s), startFrom_s = 0; end
            startFrom_s = max(0, min(startFrom_s, allDur_s));
            startBin = max(1, ceil(startFrom_s/5));
            binsToScore = startBin:numBins;

            % BEFORE start -> leave [] (explicit)
            for b = 1:(startBin-1)
                behavioralState{b,1} = [];
            end

        else
            disp('Provide time windows:');
            disp('  A) Type start/end in seconds, e.g., [100 380; 1200 1600]');
            disp('  B) Click start/end pairs on the plot (ENTER when finished)');
            how = lower(input('Choose A or B: ','s'));

            if strcmpi(how,'a')
                windows = input('Enter Nx2 numeric array of [start_s end_s], in SECONDS: ');
                if isempty(windows) || size(windows,2)~=2, error('Invalid windows array.'); end
            else
                disp('Click START then END for each window. Press ENTER when finished.');
                figure(figHandle);
                windows = [];
                while true
                    [x,~,btn] = ginput(1);
                    if isempty(x) || (~isempty(btn) && btn==13), break, end % ENTER
                    s = x;
                    [x2,~,btn2] = ginput(1);
                    if isempty(x2) || (~isempty(btn2) && btn2==13), break, end
                    e = x2;
                    if e < s, tmp=s; s=e; e=tmp; end
                    windows = [windows; [max(0,s) min(allDur_s,e)]]; %#ok<AGROW>
                    hold(ax4,'on'); hold(ax6,'on');
                    xline(ax4,s,'--','Color',[0 0 0],'HandleVisibility','off'); xline(ax4,e,'--','Color',[0 0 0],'HandleVisibility','off');
                    xline(ax6,s,'--','Color',[0 0 0],'HandleVisibility','off'); xline(ax6,e,'--','Color',[0 0 0],'HandleVisibility','off');
                    drawnow;
                end
                if isempty(windows), error('No windows selected.'); end
            end

            windows = max(windows,0);
            windows(:,2) = min(windows(:,2), allDur_s);
            windows = windows(windows(:,2) > windows(:,1), :);
            windows = sortrows(windows,1);
            windows = mergeTouchingWindows(windows);

            binsToScore = [];
            for k = 1:size(windows,1)
                s = windows(k,1); e = windows(k,2);
                bStart = max(1, floor((s-1)/5)+1);
                bEnd   = min(numBins, ceil(e/5));
                binsToScore = [binsToScore, bStart:bEnd]; %#ok<AGROW>
            end
            binsToScore = unique(binsToScore);

            % Outside windows -> []
            for b = 1:numBins
                if ~ismember(b, binsToScore)
                    behavioralState{b,1} = [];
                end
            end
        end

        % Map bins to windows for view logic (if applicable)
        binWindowIdx = [];
        if ~isempty(windows)
            binWindowIdx = zeros(1,numBins);
            for k = 1:size(windows,1)
                s = windows(k,1); e = windows(k,2);
                bStart = max(1, floor((s-1)/5)+1);
                bEnd   = min(numBins, ceil(e/5));
                binWindowIdx(bStart:bEnd) = k;
            end
        end

        %------ Manual scoring loop ------
        bi = 1;
        breakOutAll = false; % outer-loop breaker flag

        % immediate jump controls (prevent flicker)
        doJumpNow = false;
        targetBi  = [];

        while bi <= numel(binsToScore)
            b = binsToScore(bi);

            % your globals / GUI flags
            global buttonState %#ok<TLEV>
            buttonState = 0;
            global ButtonValue %#ok<TLEV>
            ButtonValue = 0;
            global closeButtonState %#ok<TLEV>
            closeButtonState = 0;

            xStartVal = (b*5) - 4;
            xEndVal   = b*5;
            xInds     = xStartVal:1:xEndVal;

            % bin markers
            subplot(ax4); hold on
            leftEdge3  = xline(xInds(1),'color',colors('electric purple'),'LineWidth',2,'HandleVisibility','off');
            rightEdge3 = xline(xInds(5),'color',colors('electric purple'),'LineWidth',2,'HandleVisibility','off');

            subplot(ax6); hold on
            leftEdge6  = xline(xInds(1),'color',colors('electric purple'),'LineWidth',2,'HandleVisibility','off');
            rightEdge6 = xline(xInds(5),'color',colors('electric purple'),'LineWidth',2,'HandleVisibility','off');

            % view window (full-file vs windowed ≥500 s)
            if ~isempty(binWindowIdx) && binWindowIdx(b)~=0
                k = binWindowIdx(b);
                wStart = windows(k,1); wEnd = windows(k,2);
                desiredLen = max(500, wEnd - wStart);
                x1 = wStart; x2 = min(wStart + desiredLen, allDur_s);
                if xEndVal > x2
                    shift = xEndVal - x2 + 1;
                    x1 = max(0, x1 - shift); x2 = min(allDur_s, x2 + shift);
                end
            else
                if b <= 600, x1 = (ceil(b/100)-1)*500; x2 = (ceil(b/100))*500;
                else,        x1 = 3000;                 x2 = 3120;
                end
            end
            xlim(ax4,[x1 x2]); xlim(ax6,[x1 x2]);

            if mod(b,100)==0 || bi==numel(binsToScore)
                closeButtonState = 1;
            end

            % === Your GUI (UNCHANGED call) ===
            openSleepSelectorAndCapture(figHandle);

            % === Allow the control panel to break in while GUI waits ===
            earlyAction = '';   % '', 'view', 'end', 'jump_plot', 'jump_time', 'finishwin', 'bulk_plot', 'bulk_time'
            while buttonState == 0
                drawnow()

                % poll panel
                if ishghandle(figHandle) && isappdata(figHandle,'cpAction')
                    action = getappdata(figHandle,'cpAction');
                else
                    action = '';
                end

                if ~isempty(action) && ~strcmp(action,'continue')
                    % request GUI to close immediately
                    closeButtonState = 1;   % your GUI should respect this flag
                    earlyAction = action;   % remember what to do next
                    setappdata(figHandle,'cpAction','');  % consume it
                    break
                end
            end

            % if GUI provided a choice before earlyAction triggered
            if buttonState == 1 && isempty(earlyAction)
                if     ButtonValue == 1, behavioralState{b,1} = 'Not Sleep';
                elseif ButtonValue == 2, behavioralState{b,1} = 'NREM Sleep';
                elseif ButtonValue == 3, behavioralState{b,1} = 'REM Sleep';
                elseif ButtonValue == 0
                    warndlg('Please select one of the buttons or type an appropriate letter','Warning');
                    openSleepSelectorAndCapture(figHandle);
                end
            end

            % If control panel interrupted before labeling, resolve the action now.
            if ~isempty(earlyAction)
                switch earlyAction
                    case 'end'
                        closeButtonState = 1;  %#ok<TLEV>
                        drawnow; pause(0.05);
                        forceCloseSelector(figHandle);   % <- uses selGUIsCaptured
                        behavioralState = markBinsAsEmpty(bi+1, binsToScore, behavioralState);  % remainder => []
                        breakOutAll = true;

                    case 'view'
                        % show remainder now
                        try
                            pan(figHandle,'off');
                            zoom(figHandle,'off');   % ensure no active mode before custom click-zoom
                        catch
                            pan off; zoom off;
                        end
                        xlim(ax4,[xEndVal allDur_s]); xlim(ax6,[xEndVal allDur_s]); drawnow;

                        % ---- ENABLE CLICK-TO-ZOOM DURING VIEW MODE ----
                        enableClickZoom(figHandle, ax4, ax6, allDur_s, true);

                        % small modal choice (Continue / End / Jump in plot / Jump in time)
                        choice = questdlg( ...
                            sprintf(['Viewing remainder.\n\nClick to center window (500 s). ', ...
                                     'Double-click to zoom in. Right-click to zoom out. ', ...
                                     'Middle-click 200 s.\n\nWhat next?']), ...
                            'View remainder', 'Continue','End here','Jump in plot','Continue');
                        if strcmp(choice,'Continue')
                            % do nothing
                        elseif strcmp(choice,'End here')
                            behavioralState = markBinsAsEmpty(bi+1, binsToScore, behavioralState);
                            breakOutAll = true;
                        elseif strcmp(choice,'Jump in plot')
                            [targetBi, betweenIdx] = pickJumpOnPlot(figHandle, allDur_s, binsToScore, bi);
                            if ~isempty(targetBi) && targetBi > bi
                                behavioralState = setBetweenAsEmpty(betweenIdx, binsToScore, behavioralState);
                            end
                            doJumpNow = true;
                        end

                        % DISABLE CLICK-TO-ZOOM after decision
                        enableClickZoom(figHandle, ax4, ax6, allDur_s, false);

                    case 'jump_plot'
                        [targetBi, betweenIdx] = pickJumpOnPlot(figHandle, allDur_s, binsToScore, bi);
                        if ~isempty(targetBi) && targetBi > bi
                            behavioralState = setBetweenAsEmpty(betweenIdx, binsToScore, behavioralState);
                        end
                        doJumpNow = true;

                    case 'jump_time'
                        [targetBi, betweenIdx] = pickJumpByTime(figHandle, allDur_s, binsToScore, bi);
                        if ~isempty(targetBi) && targetBi > bi
                            behavioralState = setBetweenAsEmpty(betweenIdx, binsToScore, behavioralState);
                        end
                        doJumpNow = true;

                    case 'finishwin'
                        % Label all currently empty bins in the CURRENT view window as 'Not Sleep'
                        % and advance to the first bin AFTER the window (immediate, no flicker).
                        xl = get(ax4,'XLim');  % use ax4 as canonical
                        sW = max(0, xl(1)); eW = min(allDur_s, xl(2));
                        % map to bins
                        bStartW = max(1, floor((sW-1)/5)+1);
                        bEndW   = min(numBins, ceil(eW/5));
                        % intersect with active scoring set
                        activeMask = ismember(bStartW:bEndW, binsToScore);
                        tgtBins = (bStartW:bEndW); tgtBins = tgtBins(activeMask);
                        % label only currently empty bins
                        for bb = tgtBins
                            if isempty(behavioralState{bb,1})
                                behavioralState{bb,1} = 'Not Sleep';
                            end
                        end
                        % compute next window index
                        nextStartBin = min(numBins, bEndW+1);
                        % find index into binsToScore
                        tBi = find(binsToScore >= nextStartBin, 1, 'first');
                        if ~isempty(tBi)
                            targetBi = tBi;
                            doJumpNow = true;  % immediate jump to next window
                        else
                            breakOutAll = true; % at/past end
                        end

                    case 'bulk_plot'
                        % Bulk label: choose label + window via PLOT CLICKS
                        [okBulk, selLabel, sBulk, eBulk] = bulkLabelPlotDialog(figHandle, ax4, ax6, allDur_s);
                        if okBulk
                            behavioralState = applyBulkLabel(behavioralState, sBulk, eBulk, binsToScore, numBins, selLabel);

                            % NEW: mark selected region persistently on main figure
                            markBulkRegion(figHandle, ax4, ax6, sBulk, eBulk, allDur_s);

                            % Move cursor to the end of the bulk-labeled window (immediate)
                            bStartBulk = max(1, floor((sBulk-1)/5)+1);
                            bEndBulk   = min(numBins, ceil(eBulk/5));
                            lastIdxInSet = find(ismember(binsToScore, bStartBulk:bEndBulk), 1, 'last');
                            if ~isempty(lastIdxInSet)
                                targetBi = lastIdxInSet + 1;
                                if targetBi <= numel(binsToScore)
                                    doJumpNow = true;
                                else
                                    breakOutAll = true;
                                end
                            end
                        end

                    case 'bulk_time'
                        % Bulk label: choose label + window via TYPED seconds
                        [okBulk, selLabel, sBulk, eBulk] = bulkLabelTimeDialog(figHandle, allDur_s);
                        if okBulk
                            behavioralState = applyBulkLabel(behavioralState, sBulk, eBulk, binsToScore, numBins, selLabel);

                            % NEW: mark selected region persistently on main figure
                            markBulkRegion(figHandle, ax4, ax6, sBulk, eBulk, allDur_s);

                            % Move cursor to the end of the bulk-labeled window (immediate)
                            bStartBulk = max(1, floor((sBulk-1)/5)+1);
                            bEndBulk   = min(numBins, ceil(eBulk/5));
                            lastIdxInSet = find(ismember(binsToScore, bStartBulk:bEndBulk), 1, 'last');
                            if ~isempty(lastIdxInSet)
                                targetBi = lastIdxInSet + 1;
                                if targetBi <= numel(binsToScore)
                                    doJumpNow = true;
                                else
                                    breakOutAll = true;
                                end
                            end
                        end
                end
            end

            % clean markers
            delete(leftEdge3); delete(rightEdge3);
            delete(leftEdge6); delete(rightEdge6);
            closeButtonState = 0;

            % Update appdata so Plot scores can see the latest labels
            setappdata(figHandle,'behavioralState',behavioralState);

            % ---- Immediate jump resolution (prevents flicker/lag) ----
            if doJumpNow
                doJumpNow = false;            % consume
                if ~isempty(targetBi) && targetBi >= 1 && targetBi <= numel(binsToScore)
                    bi = targetBi;            % jump now
                    pause(0.05);
                    continue
                else
                    break
                end
            end

            % --- honor any early end decided above ---
            if breakOutAll
                break
            end

            % default advance
            bi = bi + 1;
            pause(0.300);
        end

        % tidy UI
        if ishghandle(cpFig), try, close(cpFig); catch, end, end
        close(figHandle)

        %------ FINAL PASS: convert ALL remaining [] -> 'Not Sleep' ------
        for b = 1:numBins
            if isempty(behavioralState{b,1})
                behavioralState{b,1} = 'Not Sleep';
            end
        end

        %------ Save ------
        if exist('paramsTable','var') ~= 1, paramsTable = table; end %#ok<NASGU>
        paramsTable.behavState = behavioralState; %#ok<STRNU>
        trainingTable = paramsTable; %#ok<NASGU>
        save(trainingDataFileID, 'trainingTable')

    else
        disp([trainingDataFileID ' already exists. Continuing...']); disp(' ')
    end
end
close all
end

% ===== Control panel factory =====
function cpFig = createControlPanel(mainFig)
% 3 rows, 3 columns (justified)
% Top: Continue | End here | Finish window
% Mid: View remainder | Bulk label (plot) | Bulk label (time)
% Bot: Jump in plot | Plot scores | Jump in time

cpFig = figure('Name','Scoring Controls',...
    'NumberTitle','off','MenuBar','none','ToolBar','none',...
    'HandleVisibility','off','Color',[0.97 0.97 0.97],...
    'Position',localPanelPos(mainFig),...
    'Resize','off','WindowStyle','normal','DockControls','off');

% Colors
blue      = [0.00 0.45 0.90];
red       = [0.85 0.10 0.10];
black     = [0.10 0.10 0.10];
orange    = [0.93 0.49 0.19];
purple    = [0.50 0.10 0.70];
purpleBlu = [0.35 0.45 0.95];       % purple-blue for "Jump in time"
green     = [0.20 0.65 0.20];
cyan      = [0.00 0.70 0.85];       % cyan-ish for Bulk label (time)
white     = [1 1 1];

% Geometry (3 columns) — no label text columns now
pad   = 10;         % outer + inner padding
btnW  = 150;        % a bit wider to fit new labels
btnH  = 32;
vpad  = 10;         % vertical space between rows

panelW = pad + 3*btnW + 2*pad + pad;    % left pad + 3*btnW + 2 gaps + right pad
panelH = pad + 3*btnH + 2*vpad + pad;   % top pad + 3 rows + 2 gaps + bottom pad

% Place control panel at the top-right of the monitor containing mainFig
set(cpFig,'Units','pixels');  % ensure pixel math
mf   = get(mainFig,'OuterPosition');       % [x y w h]
mons = get(groot,'MonitorPositions');      % one row per monitor: [x y w h]

% find which monitor contains the center of mainFig
mfCenter = [mf(1)+mf(3)/2, mf(2)+mf(4)/2];
mIdx = 1;
for i = 1:size(mons,1)
    m = mons(i,:);
    if mfCenter(1) >= m(1) && mfCenter(1) <= m(1)+m(3) && ...
       mfCenter(2) >= m(2) && mfCenter(2) <= m(2)+m(4)
        mIdx = i; break
    end
end
m = mons(mIdx,:);

margin = 10;  % pixels from the edges
newX = m(1) + m(3) - panelW - margin;
% 5% gap from the top of the monitor
topGap = 0.05;
newY = m(2) + m(4)*(1 - topGap) - panelH;
set(cpFig,'Position',[newX newY panelW panelH]);

% Column x positions
col1 = pad;
col2 = pad + btnW + pad;
col3 = pad + 2*(btnW + pad);

% Row y positions (top-down)
row1 = panelH - pad - btnH;                       % top row
row2 = row1 - (btnH + vpad);                      % middle row
row3 = row2 - (btnH + vpad);                      % bottom row

% ---------- Row 1 (Continue | End here | Finish window) ----------
uicontrol(cpFig,'Style','pushbutton','String','Continue',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',blue,...
    'Position',[col1 row1 btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'continue'));

uicontrol(cpFig,'Style','pushbutton','String','End here',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',red,...
    'Position',[col2 row1 btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'end'));

uicontrol(cpFig,'Style','pushbutton','String','Finish window',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',orange,...
    'Position',[col3 row1 btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'finishwin'));

% ---------- Row 2 (View remainder | Bulk label (plot) | Bulk label (time)) ----------
uicontrol(cpFig,'Style','pushbutton','String','View remainder',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',black,...
    'Position',[col1 row2 btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'view'));

uicontrol(cpFig,'Style','pushbutton','String','Bulk label (plot)',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',green,...
    'Position',[col2 row2 btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'bulk_plot'));

uicontrol(cpFig,'Style','pushbutton','String','Bulk label (time)',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',cyan,...
    'Position',[col3 row2 btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'bulk_time'));

% ---------- Row 3 (Jump in plot | Plot scores | Jump in time) ----------
uicontrol(cpFig,'Style','pushbutton','String','Jump in plot',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',purple,...
    'Position',[col1 row3 btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'jump_plot'));

uicontrol(cpFig,'Style','pushbutton','String','Plot scores',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',[0.95 0.25 0.85],...
    'Position',[col2 row3 btnW btnH],...
    'Callback',@(h,~)plotScoresFromPanel(h));

uicontrol(cpFig,'Style','pushbutton','String','Jump in time',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',purpleBlu,...
    'Position',[col3 row3 btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'jump_time'));

setappdata(cpFig,'mainFig',mainFig);
end

function panelSetAction(btn,action)
cpFig = ancestor(btn,'figure');
mainFig = getappdata(cpFig,'mainFig');
if ishghandle(mainFig)
    setappdata(mainFig,'cpAction',action);
end
end

function pos = localPanelPos(mainFig)
try
    mfpos = get(mainFig,'Position'); % [left bottom width height]
    pos = [mfpos(1)+mfpos(3)+10, mfpos(2)+mfpos(4)-180, 360, 160];
catch
    pos = [100 100 360 160];
end
end

function plotScoresFromPanel(btn)
% Callback for the "Plot scores" button on the control panel.
% It pulls behavioralState and metadata from the main figure and
% opens/updates a separate summary figure with pupil + spectrogram.

cpFig   = ancestor(btn,'figure');
mainFig = getappdata(cpFig,'mainFig');

if ~ishghandle(mainFig)
    warndlg('Main figure not found.','Plot scores');
    return;
end

if ~isappdata(mainFig,'behavioralState')
    warndlg('No sleep scores available yet for this file.','Plot scores');
    return;
end

behavioralState = getappdata(mainFig,'behavioralState');
numBins         = getappdata(mainFig,'numBins');
binWidth_s      = getappdata(mainFig,'binWidth_s');
procDataFileID  = '';
if isappdata(mainFig,'procDataFileID')
    procDataFileID = getappdata(mainFig,'procDataFileID');
end

showSleepScoreOverview(behavioralState, numBins, binWidth_s, procDataFileID);
end

function showSleepScoreOverview(behavioralState, numBins, binWidth_s, procDataFileID)
% Create/update a 2x1 overview:
%   Top: pupil diameter (z or filtered units)
%   Bottom: EEG spectrogram
% Sleep-state color bars are shown in thin axes just above each subplot.

if nargin < 2 || isempty(numBins)
    numBins = numel(behavioralState);
end
if nargin < 3 || isempty(binWidth_s)
    binWidth_s = 5;
end

% Convert labels -> numeric codes
% 0 = Not Sleep, 1 = NREM, 2 = REM, NaN = unlabeled
stateNum = nan(1,numBins);
for b = 1:min(numBins, numel(behavioralState))
    lab = behavioralState{b,1};
    if isempty(lab)
        continue;
    end
    switch lab
        case 'Not Sleep'
            stateNum(b) = 0;
        case 'NREM Sleep'
            stateNum(b) = 1;
        case 'REM Sleep'
            stateNum(b) = 2;
        otherwise
            % unknown label, leave as NaN
    end
end

tEdges   = (0:numBins)*binWidth_s;          % bin edges for bands
trialDuration= numBins*binWidth_s;

% Load ProcData and SpecData to reconstruct pupil + spectrogram
pupil_t = [];
pupil_y = [];
T = []; F = []; Sspec = [];

if ~isempty(procDataFileID) && exist(procDataFileID,'file')
    try
        load(procDataFileID,'ProcData');
        fs  = ProcData.notes.dsFs;
        trialDuration = ProcData.notes.trialDuration_sec;

        % Pupil (same processing as in GenerateSingleFigures_for_SleepScoring)
        pd = ProcData.data.Pupil.zDiameter(:);
        pd = fillmissing(pd,'linear','MaxGap',round(2*fs));
        absZ   = abs(pd);
        d1     = [0; diff(pd,1,1)];
        wMed   = max(5, round(1*fs));
        locMed = movmedian(pd, wMed, 'omitnan');
        locDev = abs(pd - locMed);
        isGross  = absZ > 10;
        isJump   = abs(d1) > 5;
        isOut    = locDev > 4;
        spikeIdx = isGross | isJump | isOut;
        pd(spikeIdx) = NaN;
        pd = fillmissing(pd,'linear','MaxGap',round(2*fs));
        pd = fillmissing(pd,'nearest');
        pd = medfilt1(pd, max(3, round(0.20*fs)), 'omitnan', 'truncate');
        [zp,pp,kp] = butter(4, 2/(fs/2), 'low');
        [sosP,gP]  = zp2sos(zp,pp,kp);
        pd = filtfilt(sosP,gP, pd);
        pd = max(min(pd, 6), -6);
        pupil_y = pd;
        pupil_t = (0:length(pd)-1)/fs;

        [animalID,fileDate,fileID] = GetFileInfo_FP(procDataFileID); %#ok<ASGLU>
        specDataFile = [animalID '_' fileID '_SpecDataA.mat'];
        if exist(specDataFile,'file')
            load(specDataFile,'SpecData');
            Sspec = SpecData.cortical_LH.normS .* 100;
            T     = SpecData.cortical_LH.T;
            F     = SpecData.cortical_LH.F;
        end
    catch
        pupil_t = [];
        pupil_y = [];
        T = []; F = []; Sspec = [];
    end
end

% Create/reuse overview figure
overviewFig = findall(0,'Type','figure','Tag','SleepScoreOverviewFig');
if isempty(overviewFig)
    overviewFig = figure('Name','Sleep score overview',...
                         'NumberTitle','off',...
                         'Color','w',...
                         'Tag','SleepScoreOverviewFig');
else
    figure(overviewFig); clf(overviewFig);
end

ax1 = subplot(2,1,1,'Parent',overviewFig);
ax2 = subplot(2,1,2,'Parent',overviewFig);

% Top panel: pupil + sleep-state band
axes(ax1); hold(ax1,'on');
if ~isempty(pupil_t)
    plot(ax1, pupil_t, pupil_y, 'Color',[0.2 0.2 0.2], 'LineWidth',1);
    xlim(ax1,[0, trialDuration]);
    ylabel(ax1,'Pupil (Z)');
else
    xlim(ax1,[0, trialDuration]);
    ylabel(ax1,'Pupil');
    text(ax1, trialDuration*0.5, 0.5, 'Pupil data not available', ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'Color',[0.5 0.5 0.5],'FontAngle','italic');
end
set(ax1,'XTickLabel',[]);
box(ax1,'on');
addSleepBandsOutsideAxis(ax1, stateNum, tEdges, trialDuration);

% Bottom panel: spectrogram + sleep-state band
axes(ax2); hold(ax2,'on');
if ~isempty(Sspec) && ~isempty(T) && ~isempty(F)
    try
        Semilog_ImageSC(T,F,Sspec,'y');
    catch
        imagesc(ax2, T, F, Sspec);
        set(ax2,'YScale','log');
    end
    axis(ax2,'xy');
    caxis(ax2,[-100,100]);
    ylabel(ax2,'Frequency (Hz)');
    yticks(ax2,[1 4 8 15 30 100]);
    xlim(ax2,[0, trialDuration]);
    xlabel(ax2,'Time (s)');
else
    xlim(ax2,[0, trialDuration]);
    xlabel(ax2,'Time (s)');
    ylabel(ax2,'Frequency (Hz)');
    text(ax2, trialDuration*0.5, 0.5, 'Spectrogram not available', ...
        'HorizontalAlignment','center','VerticalAlignment','middle', ...
        'Color',[0.5 0.5 0.5],'FontAngle','italic');
end
box(ax2,'on');
addSleepBandsOutsideAxis(ax2, stateNum, tEdges, trialDuration);

% Link x-axes and enforce same width
linkaxes([ax1,ax2],'x');
xlim(ax1,[0 trialDuration]);
ax1Pos = get(ax1,'Position');
ax2Pos = get(ax2,'Position');
ax2Pos(1) = ax1Pos(1);
ax2Pos(3) = ax1Pos(3);
set(ax2,'Position',ax2Pos);

% Summary stats in title
validMask = ~isnan(stateNum);
nValid    = sum(validMask);
pctNot = NaN; pctNREM = NaN; pctREM = NaN;
if nValid > 0
    pctNot  = 100*sum(stateNum(validMask) == 0)/nValid;
    pctNREM = 100*sum(stateNum(validMask) == 1)/nValid;
    pctREM  = 100*sum(stateNum(validMask) == 2)/nValid;
end

if ~isempty(procDataFileID)
    [~,baseName,~] = fileparts(strtrim(procDataFileID));
else
    baseName = 'Current file';
end

if nValid > 0
    sgtitle(overviewFig, sprintf('%s  |  Not Sleep: %.1f%%   NREM: %.1f%%   REM: %.1f%%', ...
        baseName, pctNot, pctNREM, pctREM));
else
    sgtitle(overviewFig, sprintf('%s  |  No bins labeled yet.', baseName));
end
end

function addSleepBandsOutsideAxis(ax, stateNum, tEdges, trialDuration)
% Create a thin axis above 'ax' and draw colored rectangles
% representing sleep states across time.

if isempty(stateNum) || isempty(tEdges)
    return;
end

fig = ancestor(ax,'figure');
axPos = get(ax,'Position');  % normalized [x y w h]

bandFrac = 0.08;
bandH    = bandFrac*axPos(4);
bandY = axPos(2) + axPos(4) + 0.01;
if bandY + bandH > 0.98
    bandY = min(bandY, 0.98 - bandH);
end
bandPos = [axPos(1), bandY, axPos(3), bandH];

bandAx = axes('Parent',fig, 'Position',bandPos);
hold(bandAx,'on');
xlim(bandAx,[0 trialDuration]);
ylim(bandAx,[0 1]);
axis(bandAx,'off');

cNot  = [0.80 0.80 0.80];
cNREM = [0.30 0.70 1.00];
cREM  = [1.00 0.40 0.40];

currState = NaN;
segStart  = 1;

for i = 1:numel(stateNum)+1
    if i <= numel(stateNum)
        sVal = stateNum(i);
    else
        sVal = NaN;
    end

    if i == 1
        currState = sVal;
        segStart  = 1;
    else
        if sVal ~= currState
            if ~isnan(currState)
                t1 = tEdges(segStart);
                t2 = tEdges(i);
                switch currState
                    case 0, c = cNot;
                    case 1, c = cNREM;
                    case 2, c = cREM;
                    otherwise, c = [];
                end
                if ~isempty(c)
                    patch(bandAx, [t1 t2 t2 t1], [0 0 1 1], c, ...
                        'FaceAlpha',0.7, 'EdgeColor','none', ...
                        'HitTest','off','PickableParts','none');
                end
            end
            currState = sVal;
            segStart  = i;
        end
    end
end

linkaxes([ax bandAx],'x');
end

% ===== NEW: persistent highlight for last bulk-labeled region =====
function markBulkRegion(figHandle, ax4, ax6, s, e, allDur_s)
% Mark [s,e] seconds on ax4 and ax6 with a semi-transparent patch.
% Only the last region is kept (previous ones are deleted).

if e < s
    tmp = s; s = e; e = tmp;
end
s = max(0, s);
e = min(allDur_s, e);
if e <= s, return; end

% delete any previous bulk region patches
oldPatches = findall(figHandle,'Tag','BulkLabelRegion');
if ~isempty(oldPatches)
    delete(oldPatches);
end

% colors
c4 = [0.1 0.7 0.9];   % light cyan
c6 = [0.9 0.6 0.1];   % light orange

if ishghandle(ax4)
    axes(ax4); hold(ax4,'on');
    yl4 = get(ax4,'YLim');
    patch('Parent',ax4, ...
          'XData',[s e e s], ...
          'YData',[yl4(1) yl4(1) yl4(2) yl4(2)], ...
          'FaceColor',c4, 'FaceAlpha',0.12, ...
          'EdgeColor','none', ...
          'Tag','BulkLabelRegion', ...
          'HitTest','off','PickableParts','none');
end

if ishghandle(ax6)
    axes(ax6); hold(ax6,'on');
    yl6 = get(ax6,'YLim');
    patch('Parent',ax6, ...
          'XData',[s e e s], ...
          'YData',[yl6(1) yl6(1) yl6(2) yl6(2)], ...
          'FaceColor',c6, 'FaceAlpha',0.10, ...
          'EdgeColor','none', ...
          'Tag','BulkLabelRegion', ...
          'HitTest','off','PickableParts','none');
end
end

% ===== Click-to-zoom enabler/handler =====
function enableClickZoom(figHandle, ax4, ax6, allDur_s, turnOn)
if turnOn
    try
        zoom(figHandle,'off'); 
        pan(figHandle,'off'); 
        brush(figHandle,'off'); 
        datacursormode(figHandle,'off');
    catch
    end
    if ~isappdata(figHandle,'oldWbdf')
        setappdata(figHandle,'oldWbdf', get(figHandle,'WindowButtonDownFcn'));
    end
    set(figHandle,'WindowButtonDownFcn', @(src,evt) clickZoomHandler(src, ax4, ax6, allDur_s));
else
    if isappdata(figHandle,'oldWbdf')
        oldf = getappdata(figHandle,'oldWbdf');
        set(figHandle,'WindowButtonDownFcn', oldf);
        rmappdata(figHandle,'oldWbdf');
    else
        set(figHandle,'WindowButtonDownFcn', '');
    end
    try
        z = zoom(figHandle); 
        z.Motion = 'horizontal'; 
        z.Enable = 'on';
    catch
    end
end
end

function clickZoomHandler(src, ax4, ax6, allDur_s)
stype = get(src,'SelectionType');
ax = ancestor(hittest(src),'axes');
if isempty(ax) || (~isequal(ax,ax4) && ~isequal(ax,ax6))
    ax = ax4;
end
cp = get(ax,'CurrentPoint');  cx = cp(1,1);

xl = get(ax4,'XLim'); currW = diff(xl);

switch stype
    case 'normal', w = 500;
    case 'open',   w = max(100, currW/2);
    case 'alt',    w = min(allDur_s, currW*2);
    case 'extend', w = 200;
    otherwise,     w = currW;
end

x1 = max(0, cx - w/2);
x2 = min(allDur_s, cx + w/2);
if x1 == 0, x2 = min(allDur_s, x1 + w); end
if x2 == allDur_s, x1 = max(0, x2 - w); end
set(ax4,'XLim',[x1 x2]);
set(ax6,'XLim',[x1 x2]);
drawnow;
end

% ===== Helpers =====
function W = mergeTouchingWindows(W)
if isempty(W), return; end
W = sortrows(W,1);
out = W(1,:);
for i = 2:size(W,1)
    last = out(end,:); curr = W(i,:);
    if curr(1) <= last(2)
        out(end,2) = max(last(2), curr(2));
    else
        out = [out; curr]; %#ok<AGROW>
    end
end
W = out;
end

function behavioralState = markBinsAsEmpty(startIdx, binsToScore, behavioralState)
for ii = startIdx:numel(binsToScore)
    brem = binsToScore(ii);
    behavioralState{brem,1} = [];
end
end

function behavioralState = setBetweenAsEmpty(betweenIdx, binsToScore, behavioralState)
for idx = betweenIdx
    bmid = binsToScore(idx);
    behavioralState{bmid,1} = [];
end
end

function [jumpBi, betweenIdx] = pickJumpOnPlot(figHandle, allDur_s, binsToScore, bi)
figure(figHandle);
[t,~,~] = ginput(1);
if isempty(t), jumpBi = []; betweenIdx = []; return; end
t = max(0, min(t, allDur_s));
targetBin = max(1, ceil(t/5));
jumpBi = find(binsToScore >= targetBin, 1, 'first');
if isempty(jumpBi)
    betweenIdx = (bi+1):numel(binsToScore);
    return
end
if jumpBi > bi
    betweenIdx = (bi+1):(jumpBi-1);
else
    betweenIdx = [];
end
end

function [jumpBi, betweenIdx] = pickJumpByTime(figHandle, allDur_s, binsToScore, bi)
defaultT = num2str(binsToScore(bi)*5);
answer = inputdlg('Jump start time (seconds):','Jump',[1 35],{defaultT});
if isempty(answer), jumpBi = []; betweenIdx = []; return; end
t = str2double(answer{1});
if isnan(t), jumpBi = []; betweenIdx = []; return; end
t = max(0, min(t, allDur_s));
targetBin = max(1, ceil(t/5));
jumpBi = find(binsToScore >= targetBin, 1, 'first');
if isempty(jumpBi)
    betweenIdx = (bi+1):numel(binsToScore);
    return
end
if jumpBi > bi
    betweenIdx = (bi+1):(jumpBi-1);
else
    betweenIdx = [];
end
end

function [ok, selLabel, s, e] = bulkLabelPlotDialog(figHandle, ax4, ax6, allDur_s)
ok = false; selLabel = ''; s = []; e = [];

[indx, tf] = listdlg('PromptString','Choose label:', ...
    'SelectionMode','single', ...
    'ListString',{'Not Sleep','NREM Sleep','REM Sleep'}, ...
    'InitialValue',1,'ListSize',[180 90]);
if ~tf, return; end
labels = {'Not Sleep','NREM Sleep','REM Sleep'};
selLabel = labels{indx};

figure(figHandle);
[x1,~,~] = ginput(1); if isempty(x1), return; end
[x2,~,~] = ginput(1); if isempty(x2), return; end
s = x1; e = x2;
if e < s, tmp = s; s = e; e = tmp; end
s = max(0, s); e = min(allDur_s, e);

try
    axes(ax4); hold(ax4,'on');
    yl = get(ax4,'YLim');
    p = patch([s e e s],[yl(1) yl(1) yl(2) yl(2)], [0 0 0], ...
              'FaceAlpha',0.07, 'EdgeColor','none','HandleVisibility','off');
    drawnow; pause(0.15); if isgraphics(p), delete(p); end
catch
end

ok = true;
end

function [ok, selLabel, s, e] = bulkLabelTimeDialog(figHandle, allDur_s)
ok = false; selLabel = ''; s = []; e = [];

[indx, tf] = listdlg('PromptString','Choose label:', ...
    'SelectionMode','single', ...
    'ListString',{'Not Sleep','NREM Sleep','REM Sleep'}, ...
    'InitialValue',1,'ListSize',[180 90]);
if ~tf, return; end
labels = {'Not Sleep','NREM Sleep','REM Sleep'};
selLabel = labels{indx};

answ = inputdlg({'Start time (s):','End time (s):'}, ...
                'Bulk label (time)',[1 28], {'0', num2str(allDur_s)});
if isempty(answ), return; end
s = str2double(answ{1}); e = str2double(answ{2});
if isnan(s) || isnan(e), return; end
if e < s, tmp = s; s = e; e = tmp; end
s = max(0, s); e = min(allDur_s, e);

ok = true;
end

function behavioralState = applyBulkLabel(behavioralState, s, e, binsToScore, numBins, selLabel)
bStart = max(1, floor((s-1)/5)+1);
bEnd   = min(numBins, ceil(e/5));

if ~isempty(binsToScore) && numel(binsToScore) < numBins
    mask = ismember(bStart:bEnd, binsToScore);
    targetBins = (bStart:bEnd);
    targetBins = targetBins(mask);
else
    targetBins = bStart:bEnd;
end

for bb = targetBins
    behavioralState{bb,1} = selLabel;
end
end

function forceCloseSelector(figHandle)
try
    if ishghandle(figHandle) && isappdata(figHandle,'selGUIsCaptured')
        h = getappdata(figHandle,'selGUIsCaptured');
        h = h(ishghandle(h));
        for k = 1:numel(h)
            try
                set(h(k),'CloseRequestFcn','');
                delete(h(k));
            catch
            end
        end
        rmappdata(figHandle,'selGUIsCaptured');
    end

    strayTag = findall(0,'Type','figure','Tag','SelectSleepStateGUI');
    strayTag = strayTag(ishghandle(strayTag));
    arrayfun(@(hh) delete(hh), strayTag);

    strayName = findall(0,'Type','figure','-regexp','Name','Select.*Sleep|Sleep.*State');
    strayName = strayName(ishghandle(strayName));
    arrayfun(@(hh) delete(hh), strayName);
catch
end
end

function openSleepSelectorAndCapture(figHandle)
preFigs  = findall(0,'Type','figure');
SelectSleepState_GUI;
drawnow; pause(0.05);
postFigs = findall(0,'Type','figure');
selGUIs  = setdiff(postFigs, preFigs);

if ~isempty(selGUIs)
    if isappdata(figHandle,'selGUIsCaptured')
        old = getappdata(figHandle,'selGUIsCaptured');
        selGUIs = [old(:); selGUIs(:)];
        selGUIs = selGUIs(ishghandle(selGUIs));
        selGUIs = unique(selGUIs,'stable');
    end
    setappdata(figHandle,'selGUIsCaptured', selGUIs);
end
end

function freezeLegends(figHandle)
try
    L = findobj(figHandle,'Type','Legend');
    for k = 1:numel(L)
        if isprop(L(k),'AutoUpdate')
            set(L(k),'AutoUpdate','off');
        end
    end
    try
        set(groot,'defaultLegendAutoUpdate','off');
    catch
    end
catch
end
end
