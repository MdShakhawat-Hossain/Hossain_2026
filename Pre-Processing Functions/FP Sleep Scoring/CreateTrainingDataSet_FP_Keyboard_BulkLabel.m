function [] = CreateTrainingDataSet_FP_Keyboard_BulkLabel(procDataFileIDs, NBins)
% Manual sleep scoring with:
%  - All-AWAKE shortcut
%  - Full-file (optional START time) or time-window scoring
%  - ≥500 s viewing in windowed mode
%  - Non-blocking CONTROL PANEL:
%       Continue | End here
%       Jump | View remainder
%       Bulk label
%  - View remainder: click-to-zoom (left=center 500s, double=in, right=out, middle=200s)
%  - Bulk label: choose label (Not Sleep/NREM/REM), select big window (typed or click-pair),
%    bins inside get that label (intersected with binsToScore if in windowed mode).
%
% IMPORTANT:
%   • Do NOT prefill. Leave skipped/auto-skipped bins as [] during the run.
%   • At the very end (before saving), convert ALL remaining [] to 'Not Sleep'.
%
% Sleep scoring GUI (SelectSleepState_GUI) and ButtonValue mapping are unchanged.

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
        [figHandle,ax1,ax2,ax3,ax4,ax6] = GenerateSingleFigures_Sleep_FP_GRABNE(procDataFileID,saveFigs); %#ok<ASGLU>
        figure(figHandle); drawnow;
        try
            pan(figHandle,'off');
            z = zoom(figHandle);
            z.Motion = 'horizontal';   % same as 'xon'
            z.Enable = 'on';
        catch
            pan off; zoom xon;
        end


        %------ Control panel ------
        cpFig = createControlPanel(figHandle);
        setappdata(figHandle,'cpFig',cpFig);
        setappdata(figHandle,'cpAction','');   % '', 'view', 'end', 'jump', 'continue', 'bulk'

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
        disp('  1) Full file (unchanged per-bin logic; choose optional start time)');
        disp('  2) Specific time windows only');
        scopeChoice = input('Enter 1 or 2: ');

        binsToScore = 1:numBins;  % default
        windows = [];

        if scopeChoice == 1
            % Full-file with optional late start
            startFrom_s = input('Full-file START time in seconds (default 0): ');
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
                    xline(ax4,s,'--','Color',[0 0 0]); xline(ax4,e,'--','Color',[0 0 0]);
                    xline(ax6,s,'--','Color',[0 0 0]); xline(ax6,e,'--','Color',[0 0 0]);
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
            leftEdge3  = xline(xInds(1),'color',colors('electric purple'),'LineWidth',2);
            rightEdge3 = xline(xInds(5),'color',colors('electric purple'),'LineWidth',2);

            subplot(ax6); hold on
            leftEdge6  = xline(xInds(1),'color',colors('electric purple'),'LineWidth',2);
            rightEdge6 = xline(xInds(5),'color',colors('electric purple'),'LineWidth',2);

            % view window (full-file vs windowed ≥500 s)
            if exist('binWindowIdx','var') && ~isempty(windows) && binWindowIdx(b)~=0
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
            earlyAction = '';   % '', 'view', 'end', 'jump', 'bulk'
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

            % If control panel interrupted before labeling, we leave this bin as []
            % and resolve the action now.
            if ~isempty(earlyAction)
                switch earlyAction
                    case 'end'
                        % Ask any listening GUI to close, then HARD-close captured selector(s)
                        closeButtonState = 1;  %#ok<TLEV>
                            drawnow; pause(0.05);
                            forceCloseSelector(figHandle);   % <- uses selGUIsCaptured
                        
                            markBinsAsEmpty(bi+1, binsToScore, behavioralState);  % or assign if your fn returns
                            breakOutAll = true;


                    case 'view'
                        % show remainder now
                        try
                            pan(figHandle,'off');
                            z = zoom(figHandle);
                            z.Motion = 'horizontal';   % same as 'xon'
                            z.Enable = 'on';
                        catch
                            pan off; zoom xon;
                        end
                        xlim(ax4,[xEndVal allDur_s]); xlim(ax6,[xEndVal allDur_s]); drawnow;

                        % ---- ENABLE CLICK-TO-ZOOM DURING VIEW MODE ----
                        enableClickZoom(figHandle, ax4, ax6, allDur_s, true);

                        % small modal choice (Continue / End / Jump)
                        choice = questdlg( ...
                            sprintf(['Viewing remainder.\n\nClick to center window (500 s). ', ...
                                     'Double-click to zoom in.\nRight-click to zoom out. ', ...
                                     'Middle-click 200 s.\n\nWhat next?']), ...
                            'View remainder', 'Continue','End here','Jump','Continue');

                        % DISABLE CLICK-TO-ZOOM after decision
                        enableClickZoom(figHandle, ax4, ax6, allDur_s, false);

                        if strcmp(choice,'End here')
                            behavioralState = markBinsAsEmpty(bi+1, binsToScore, behavioralState); % remainder => []
                            breakOutAll = true;
                        elseif strcmp(choice,'Jump')
                            [jumpBi, betweenIdx] = askAndComputeJump(figHandle, allDur_s, binsToScore, bi);
                            behavioralState = setBetweenAsEmpty(betweenIdx, binsToScore, behavioralState); % between => []
                            if ~isempty(jumpBi)
                                setappdata(figHandle,'setNextBi',jumpBi);
                            else
                                breakOutAll = true;
                            end
                        else
                            % Continue
                        end

                    case 'jump'
                        [jumpBi, betweenIdx] = askAndComputeJump(figHandle, allDur_s, binsToScore, bi);
                        behavioralState = setBetweenAsEmpty(betweenIdx, binsToScore, behavioralState); % between => []
                        if ~isempty(jumpBi)
                            setappdata(figHandle,'setNextBi',jumpBi);
                        else
                            breakOutAll = true;
                        end

                    case 'bulk'
                        % Bulk labeling: choose label + window (typed or clicked), then write bins
                        [okBulk, selLabel, sBulk, eBulk] = bulkLabelDialog(figHandle, ax4, ax6, allDur_s);
                        if okBulk
                            behavioralState = applyBulkLabel(behavioralState, sBulk, eBulk, binsToScore, numBins, selLabel);
                    
                            % >>> MOVE CURSOR to the end of the bulk-labeled window <<<
                            bStartBulk = max(1, floor((sBulk-1)/5)+1);
                            bEndBulk   = min(numBins, ceil(eBulk/5));
                    
                            % Find last labeled bin within the active scoring set
                            lastIdxInSet = find(ismember(binsToScore, bStartBulk:bEndBulk), 1, 'last');
                    
                            if ~isempty(lastIdxInSet)
                                nextIdx = lastIdxInSet + 1;          % first bin AFTER the bulk range
                                if nextIdx <= numel(binsToScore)
                                    setappdata(figHandle,'setNextBi',nextIdx);  % main loop will jump here
                                else
                                    % bulk window ended at or past the last bin in this file/scope
                                    breakOutAll = true;               % finish this file cleanly
                                end
                            end
                            % <<< end cursor move >>>
                        end
                        % current bin remains [] if unlabeled; loop continues

                end
            end

            % clean markers
            delete(leftEdge3); delete(rightEdge3);
            delete(leftEdge6); delete(rightEdge6);
            closeButtonState = 0;

            % --- honor any early end/jump decided above ---
            if breakOutAll
                break
            end
            if isappdata(figHandle,'setNextBi')
                jumpBi = getappdata(figHandle,'setNextBi');
                rmappdata(figHandle,'setNextBi');
                if ~isempty(jumpBi)
                    bi = jumpBi; pause(0.300); continue
                else
                    break
                end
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
% Three rows:
%   Row 1: Continue (blue, bold, white) | End here (red, bold, white)
%   Row 2: Jump (purple, bold, white)   | View remainder (black, white)
%   Row 3: Bulk label (green, bold, white)
cpFig = figure('Name','Scoring Controls',...
    'NumberTitle','off','MenuBar','none','ToolBar','none',...
    'HandleVisibility','off','Color',[0.97 0.97 0.97],...
    'Position',localPanelPos(mainFig),...
    'Resize','off','WindowStyle','normal','DockControls','off');

% Colors
blue   = [0.00 0.45 0.90];
red    = [0.85 0.10 0.10];
purple = [0.50 0.10 0.70];
black  = [0.10 0.10 0.10];
green  = [0.20 0.65 0.20];
white  = [1 1 1];

% Layout
leftX   = 10;  rightX = 160;
row1Y   = 110; row2Y  = 70; row3Y = 30;
btnW    = 140; btnH   = 32;

% Row 1
uicontrol(cpFig,'Style','pushbutton','String','Continue',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',blue,...
    'Position',[leftX row1Y btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'continue'));
uicontrol(cpFig,'Style','pushbutton','String','End here',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',red,...
    'Position',[rightX row1Y btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'end'));

% Row 2
uicontrol(cpFig,'Style','pushbutton','String','Jump',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',purple,...
    'Position',[leftX row2Y btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'jump'));
uicontrol(cpFig,'Style','pushbutton','String','View remainder',...
    'ForegroundColor',white,'BackgroundColor',black,...
    'Position',[rightX row2Y btnW btnH],...
    'Callback',@(h,~)panelSetAction(h,'view'));

% Row 3 (centered across)
uicontrol(cpFig,'Style','pushbutton','String','Bulk label',...
    'FontWeight','bold','ForegroundColor',white,'BackgroundColor',green,...
    'Position',[leftX row3Y btnW*2+10 btnH],...
    'Callback',@(h,~)panelSetAction(h,'bulk'));

% Hint
uicontrol(cpFig,'Style','text','String','Use at any time; actions apply immediately.',...
    'BackgroundColor',[0.97 0.97 0.97],'HorizontalAlignment','left',...
    'Position',[10 5 290 18]);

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
    pos = [mfpos(1)+mfpos(3)+10, mfpos(2)+mfpos(4)-170, 310, 150];
catch
    pos = [100 100 310 150];
end
end

% ===== Click-to-zoom enabler/handler =====
function enableClickZoom(figHandle, ax4, ax6, allDur_s, turnOn)
if turnOn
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
end
end

function clickZoomHandler(src, ax4, ax6, allDur_s)
stype = get(src,'SelectionType'); % 'normal','open','alt','extend'
ax = ancestor(hittest(src),'axes');
if isempty(ax) || (~isequal(ax,ax4) && ~isequal(ax,ax6))
    ax = ax4; % fallback
end
cp = get(ax,'CurrentPoint');  cx = cp(1,1);

xl = get(ax4,'XLim'); currW = diff(xl);

switch stype
    case 'normal', w = 500;                         % left click
    case 'open',   w = max(100, currW/2);           % double click
    case 'alt',    w = min(allDur_s, currW*2);      % right click
    case 'extend', w = 200;                         % middle click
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
% Mark remainder (startIdx..end) as []
for ii = startIdx:numel(binsToScore)
    brem = binsToScore(ii);
    behavioralState{brem,1} = [];
end
end

function behavioralState = setBetweenAsEmpty(betweenIdx, binsToScore, behavioralState)
% Mark between current and jump as []
for idx = betweenIdx
    bmid = binsToScore(idx);
    behavioralState{bmid,1} = [];
end
end

function [jumpBi, betweenIdx] = askAndComputeJump(figHandle, allDur_s, binsToScore, bi)
currBin  = binsToScore(bi);
currTend = currBin * 5; % seconds
choice = questdlg('Choose how to pick jump time:', 'Jump to time',...
                  'Type seconds','Click on plot','Cancel','Click on plot');
if isempty(choice) || strcmp(choice,'Cancel')
    jumpBi = bi+1; betweenIdx = []; return
end

if strcmp(choice,'Type seconds')
    answer = inputdlg('Jump start time (seconds):','Jump',[1 35],{num2str(currTend)});
    if isempty(answer), t = currTend; else, t = str2double(answer{1}); end
    if isnan(t), t = currTend; end
else
    figure(figHandle);
    [t,~,~] = ginput(1);
    if isempty(t), t = currTend; end
end

t = max(currTend, min(t, allDur_s));  % clamp; no backward jumps
targetBin = max(1, ceil(t/5));
jumpBi = find(binsToScore >= targetBin, 1, 'first');

if isempty(jumpBi)
    betweenIdx = (bi+1):numel(binsToScore);
else
    betweenIdx = (bi+1):(jumpBi-1);
end
end

% ===== BULK LABEL UI =====
function [ok, selLabel, s, e] = bulkLabelDialog(figHandle, ax4, ax6, allDur_s)
% Pick label (Not Sleep / NREM Sleep / REM Sleep) and a time window (typed or clicked)
ok = false; selLabel = ''; s = []; e = [];

[indx, tf] = listdlg('PromptString','Choose label:', ...
    'SelectionMode','single', ...
    'ListString',{'Not Sleep','NREM Sleep','REM Sleep'}, ...
    'InitialValue',1,'ListSize',[180 90]);
if ~tf, return; end
labels = {'Not Sleep','NREM Sleep','REM Sleep'};
selLabel = labels{indx};

choice = questdlg('Select the time window by:', 'Bulk label', ...
                  'Click on plot','Type seconds','Cancel','Click on plot');
if isempty(choice) || strcmp(choice,'Cancel'), return; end

if strcmp(choice,'Type seconds')
    answ = inputdlg({'Start time (s):','End time (s):'}, 'Bulk label',[1 28], {'0', num2str(allDur_s)});
    if isempty(answ), return; end
    s = str2double(answ{1}); e = str2double(answ{2});
else
    figure(figHandle);
    [x1,~,~] = ginput(1); if isempty(x1), return; end
    [x2,~,~] = ginput(1); if isempty(x2), return; end
    s = x1; e = x2;
end
if isnan(s) || isnan(e), return; end
if e < s, tmp = s; s = e; e = tmp; end
s = max(0, s); e = min(allDur_s, e);

% quick translucent highlight to confirm
try
    axes(ax4); hold(ax4,'on');
    yl = get(ax4,'YLim');
    p = patch([s e e s],[yl(1) yl(1) yl(2) yl(2)], [0 0 0], 'FaceAlpha',0.07, 'EdgeColor','none');
    drawnow; pause(0.15); if isgraphics(p), delete(p); end
catch
end

ok = true;
end

function behavioralState = applyBulkLabel(behavioralState, s, e, binsToScore, numBins, selLabel)
% Map [s,e] seconds to 5-s bins and set label; respect binsToScore if it's a subset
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
    behavioralState{bb,1} = selLabel;   % 'Not Sleep' | 'NREM Sleep' | 'REM Sleep'
end
end


function forceCloseSelector(figHandle)
% Close any open SelectSleepState GUI by captured handle(s), tag, or name
try
    % 1) Close the exact GUI(s) captured when you opened it
    if ishghandle(figHandle) && isappdata(figHandle,'selGUIsCaptured')
        h = getappdata(figHandle,'selGUIsCaptured');
        h = h(ishghandle(h));
        for k = 1:numel(h)
            try
                set(h(k),'CloseRequestFcn','');  % neutralize any custom close handler
                delete(h(k));                    % delete is safest for modal figures
            catch
            end
        end
        rmappdata(figHandle,'selGUIsCaptured');
    end

    % 2) Extra safety: close by tag and by name pattern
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
% Open your selector and remember the figure(s) it creates.
preFigs  = findall(0,'Type','figure');

SelectSleepState_GUI;          % <-- your original call

drawnow; pause(0.05);          % let it appear
postFigs = findall(0,'Type','figure');
selGUIs  = setdiff(postFigs, preFigs);   % new figure(s)

% Append to any existing captured list (in case you open multiple times)
if ~isempty(selGUIs)
    if isappdata(figHandle,'selGUIsCaptured')
        old = getappdata(figHandle,'selGUIsCaptured');
        selGUIs = [old(:); selGUIs(:)];
        selGUIs = selGUIs(ishghandle(selGUIs));      % keep valid only
        selGUIs = unique(selGUIs,'stable');          % de-dup
    end
    setappdata(figHandle,'selGUIsCaptured', selGUIs);
end
end

