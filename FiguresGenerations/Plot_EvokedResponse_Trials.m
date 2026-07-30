function Plot_EvokedResponse_Trials(mouseIDs, varargin)
% Plot_EvokedResponse_Trials (SIMPLE)
% ONLY:
%   - Contra stim (RH CBV + NE only)
%   - Day grouping from EventData stim.fileIDs (date tokens)
%   - 1 figure per mouse, 1 subplot per day, yyaxis, axis square
%   - Raw traces only, plot -5 to +15 s
%   - Saves NEW results file (separate from Stim_results)
%
% Usage:
%   % redo analysis + plot + save figs
%   Plot_EvokedResponse_Trials({'NEACh011'}, 'redo', true, 'saveFigs','y');
%
%   % just plot from saved results
%   Plot_EvokedResponse_Trials({'NEACh011'}, 'redo', false);

p = inputParser;
addParameter(p,'redo',false,@(x)islogical(x)||isnumeric(x));
addParameter(p,'saveFigs','n',@(s)ischar(s)||isstring(s));
addParameter(p,'outDir','',@(s)ischar(s)||isstring(s));
addParameter(p,'resultsFile','StimTrials_contra_NE_CBV_RH_withDay.mat',@(s)ischar(s)||isstring(s));
parse(p,varargin{:});
opt = p.Results;

root = pwd;
if strlength(string(opt.outDir))==0
    opt.outDir = fullfile(root,'Summary Figures and Structures','MATLAB Analysis Figures');
end
if strcmpi(opt.saveFigs,'y') && ~exist(opt.outDir,'dir')
    mkdir(opt.outDir);
end

mouseIDs = cellstr(string(mouseIDs));

% ===================== REDO (extract from EventData) or LOAD =====================
if logical(opt.redo)
    StimTrials = struct();
    for m = 1:numel(mouseIDs)
        id = mouseIDs{m};
        dataDir = fullfile(root, id, 'CombinedImaging');
        ev = dir(fullfile(dataDir,'*_EventData.mat'));
        if isempty(ev)
            warning('[%s] Missing EventData in %s', id, dataDir);
            continue
        end
        tmp = load(fullfile(dataDir,ev(1).name),'-mat');
        if ~isfield(tmp,'EventData') || isempty(tmp.EventData)
            warning('[%s] EventData not found in file.', id);
            continue
        end
        EventData = tmp.EventData;

        % ---- get contra stim events from CBV.P_NE.stim (solenoidName == LPadSol) ----
        if ~isfield(EventData,'CBV') || ~isfield(EventData.CBV,'P_NE') || ~isfield(EventData.CBV.P_NE,'stim')
            warning('[%s] Missing EventData.CBV.P_NE.stim', id);
            continue
        end
        st = EventData.CBV.P_NE.stim;
        if ~isfield(st,'fileIDs') || ~isfield(st,'eventTime') || ~isfield(st,'solenoidName')
            warning('[%s] stim missing fileIDs/eventTime/solenoidName', id);
            continue
        end

        isContra = strcmpi(st.solenoidName,'LPadSol'); % contra (your convention)
        fids = st.fileIDs(isContra);
        et   = double(st.eventTime(isContra));

        if isempty(et)
            warning('[%s] No contra stims found (LPadSol).', id);
            continue
        end

        % ---- time vector from epoch ----
        Fs = 30;
        if isfield(st,'samplingRate') && ~isempty(st.samplingRate)
            Fs = double(st.samplingRate(1));
        end
        if isfield(st,'epoch') && isfield(st.epoch,'duration') && isfield(st.epoch,'offset')
            W = max(1, round(double(st.epoch.duration)*Fs) + 1);
            tvec = (0:(W-1))/Fs - double(st.epoch.offset);
        else
            % fallback assume 30s window with 15s pre
            tvec = (0:(round(30*Fs)))/Fs - 15;
        end

        % ---- extract NE (GFP.P_NE.stim) and RH CBV (CBV.P_NE.stim) ----
        NE  = extractTrials(EventData,'GFP','P_NE',fids,et,Fs);
        CBV = extractTrials(EventData,'CBV','P_NE',fids,et,Fs);

        % ---- synchronize lengths & drop empties ----
        n = min([size(NE,1), size(CBV,1), numel(fids), numel(et)]);
        NE = NE(1:n,:); CBV = CBV(1:n,:);
        fids = fids(1:n); et = et(1:n);

        % ---- day labels from fileIDs ----
        dayLabel = parseDay(fids);

        StimTrials.(id).timeVector = tvec(:).';
        StimTrials.(id).Fs = Fs;
        StimTrials.(id).fileIDs = cellstr(string(fids(:)));
        StimTrials.(id).eventTimes = et(:);
        StimTrials.(id).dayLabel = cellstr(string(dayLabel(:)));
        StimTrials.(id).NE = NE;
        StimTrials.(id).CBV_RH = CBV;

        fprintf('[%s] Built %d trials (%d days)\n', id, n, numel(unique(dayLabel,'stable')));
    end

    save(fullfile(root, char(opt.resultsFile)), 'StimTrials','-v7.3');

else
    fpath = fullfile(root, char(opt.resultsFile));
    if ~exist(fpath,'file')
        error('Results file not found: %s (run with redo=true once).', fpath);
    end
    tmp = load(fpath,'-mat');
    if isfield(tmp,'StimTrials')
        StimTrials = tmp.StimTrials;
    else
        fns = fieldnames(tmp);
        StimTrials = tmp.(fns{1});
    end
end

% ===================== PLOT: 1 figure per mouse, 1 subplot per day =====================
for m = 1:numel(mouseIDs)
    id = mouseIDs{m};
    if ~isfield(StimTrials,id), warning('[%s] Not in results.', id); continue; end

    S = StimTrials.(id);
    t = S.timeVector(:).';
    NE  = double(S.NE);
    CBV = double(S.CBV_RH);
    dayLabel = cellstr(string(S.dayLabel));

    plotMask = (t >= -5) & (t <= 15);
    tp = t(plotMask);

    days = unique(dayLabel,'stable');
    if isempty(days), days = {'Unknown'}; end
    nD = numel(days);

    nRows = ceil(sqrt(nD));
    nCols = ceil(nD/nRows);

    f = figure('Color','w','Units','pixels','Position',[80 80 1400 900]);
    sgtitle(sprintf('%s — Contra Stim (LPadSol) — NE vs RH CBV', id), 'Interpreter','none');

    for d = 1:nD
        thisDay = days{d};
        idxDay = find(strcmp(dayLabel,thisDay));

        ax = subplot(nRows,nCols,d);
        hold(ax,'on');
        title(ax, thisDay, 'Interpreter','none');
        axis(ax,'square'); box(ax,'off');

        if isempty(idxDay)
            axis(ax,'off');
            continue
        end

        nT = numel(idxDay);

        % simple color ramps (light->dark)
        reds   = colorRamp([0.85 0.10 0.10], nT);
        greens = colorRamp([0.4660 0.6740 0.1880], nT);

        for k = 1:nT
            tr = idxDay(k);

            yyaxis(ax,'left');
            plot(ax, tp, CBV(tr,plotMask), '-', 'Color', reds(k,:), 'LineWidth', 1.0);

            yyaxis(ax,'right');
            plot(ax, tp, NE(tr,plotMask), '-', 'Color', greens(k,:), 'LineWidth', 1.0);
        end

        xlim(ax,[tp(1) tp(end)]);
        yyaxis(ax,'left');  ax.YAxis(1).Color = [0.85 0.10 0.10];
        yyaxis(ax,'right'); ax.YAxis(2).Color = [0.4660 0.6740 0.1880];
    end

    if strcmpi(opt.saveFigs,'y')
        base = matlab.lang.makeValidName(sprintf('%s_ContraStim_NE_CBV_RH_byDay', id));
        saveFigurePDFPNG(f, opt.outDir, base);
        close(f);
    end
end
end

% ===================== helper: extract trials for a node =====================
function X = extractTrials(EventData, main, sub, fids, et, Fs)
X = [];
if ~isfield(EventData,main), return; end
if ~isfield(EventData.(main),sub), return; end
if ~isfield(EventData.(main).(sub),'stim'), return; end
node = EventData.(main).(sub).stim;

% choose data field
if isfield(node,'NormData') && ~isempty(node.NormData)
    Mat = node.NormData;
elseif isfield(node,'data') && ~isempty(node.data)
    Mat = node.data;
else
    return
end

% map columns by time/fileID
cols = zeros(numel(et),1);
nodeTimes = []; nodeFiles = {};
if isfield(node,'eventTime') && ~isempty(node.eventTime), nodeTimes = double(node.eventTime(:)); end
if isfield(node,'fileIDs') && ~isempty(node.fileIDs), nodeFiles = node.fileIDs(:); end
tol = max(1/double(Fs), 1e-3);

for i = 1:numel(et)
    j = 0;
    if ~isempty(nodeTimes)
        d = abs(nodeTimes - double(et(i)));
        k = find(d <= tol, 1, 'first');
        if ~isempty(k), j = k; end
    end
    if j==0 && ~isempty(nodeFiles)
        k = find(strcmp(nodeFiles, fids{i}), 1, 'first');
        if isempty(k)
            k = find(cellfun(@(c) ~isempty(c) && contains(string(c), string(fids{i})), nodeFiles), 1, 'first');
        end
        if ~isempty(k), j = k; end
    end
    cols(i) = j;
end

pick = cols(cols>0);
if isempty(pick), return; end

rows = cell(numel(pick),1);
for k = 1:numel(pick)
    c = pick(k);
    if c <= size(Mat,2)
        rows{k} = Mat(:,c).'; % 1 x W
    end
end
rows = rows(~cellfun('isempty',rows));
if isempty(rows), return; end
X = cell2mat(rows);
end

% ===================== helper: parse day token from fileIDs =====================
function dayLabel = parseDay(fileIDs)
n = numel(fileIDs);
dayLabel = repmat({'Unknown'}, n, 1);
for i = 1:n
    s = string(fileIDs{i});
    tok = regexp(s,'(\d{8})','tokens','once');
    if ~isempty(tok)
        dayLabel{i} = tok{1};
        continue
    end
    tok2 = regexp(s,'(\d{4}-\d{2}-\d{2})','tokens','once');
    if ~isempty(tok2)
        dayLabel{i} = tok2{1};
    end
end
end

% ===================== helper: simple color ramp =====================
function C = colorRamp(baseRGB, n)
n = max(1,n);
baseRGB = baseRGB(:).';
w = linspace(0.85, 0, n)';     % white -> base
C = w.*ones(n,1) + (1-w).*baseRGB;
C = max(0,min(1,C));
end

% ===================== helper: save pdf+png (bestfit pdf) =====================
function saveFigurePDFPNG(figH, outDir, base)
if ~exist(outDir,'dir'), mkdir(outDir); end

set(figH,'Renderer','opengl');
print(figH, fullfile(outDir,[base '.png']), '-dpng','-r300');

set(figH,'Renderer','painters');
print(figH, fullfile(outDir,[base '.pdf']), '-dpdf','-bestfit','-painters');
end
