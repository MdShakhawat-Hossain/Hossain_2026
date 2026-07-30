function AnalyzeCrossCorrelation(animalID,rootFolder,varargin)
% AnalyzeCrossCorrelation(animalID, rootFolder, 'forceRerun', true/false)
% - State-overlaid (Rest, NREM, REM) xcorr per comparison (subplot).
% - CBV hemispheres combined by PER-EVENT MEAN (fallback to single side).
% - No truncation unless needed (overlap only); per-trial xcorr -> mean±95%CI.

% -------------------- args --------------------
ip = inputParser;
addParameter(ip,'forceRerun',false,@(x)islogical(x)||ismember(x,[0 1]));
parse(ip,varargin{:});
forceRerun = logical(ip.Results.forceRerun);

% -------------------- destinations & rerun gating --------------------
outDir = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
if ~exist(outDir,'dir'); mkdir(outDir); end
matPath = fullfile(rootFolder,'CrossCorrelationResults.mat');
figPath = fullfile(outDir,sprintf('CrossCorr_%s.fig',animalID));
pdfPath = fullfile(outDir,sprintf('CrossCorr_%s.pdf',animalID));

if exist(matPath,'file') && ~forceRerun
    S = load(matPath,'CrossCorrelationResults');
    if isfield(S,'CrossCorrelationResults') && isfield(S.CrossCorrelationResults,animalID)
        return
    end
end

% -------------------- paths & loads --------------------
dataLocation = fullfile(rootFolder,animalID,'CombinedImaging');
cd(dataLocation)
restDataFile = dir('*_RestData.mat');      load(restDataFile(1).name,'-mat','RestData')
sleepDataFile = dir('*_SleepData.mat');    load(sleepDataFile(1).name,'-mat','SleepData')
modelType = 'Manual';

% Sampling rate
try
    Fs = RestData.Pupil.zDiameter.CBVCamSamplingRate;
catch
    try
        Fs = RestData.CBV.P_NE.CBVCamSamplingRate;
    catch
        Fs = RestData.CBV.P_ACh.CBVCamSamplingRate;
    end
end

% Preproc filter (1 Hz LP)
[z,p,k] = butter(4, 1/(Fs/2), 'low');
[sos,g] = zp2sos(z,p,k);

% Max lag (common axis)
maxLagSec  = 30;
fullMaxLag = round(maxLagSec*Fs);
commonLags = -fullMaxLag:fullMaxLag;

% -------------------- state colors (rest black, NREM ocean blue, REM red) --------------------
stateColor  = containers.Map( ...
    {'Rest','NREM','REM'}, ...
    { [0 0 0], [0 119 190]/255, [220 50 47]/255 } );

% -------------------- comparisons (left vs right) --------------------
% CBV side is 'COMBINED' = mean of hemispheres per event
compList = { ...
    {'NE_CBV',     'GFP','P_NE',       'CBV','COMBINED'}, ...
    {'ACh_CBV',    'GFP','P_ACh',      'CBV','COMBINED'}, ...
    {'NE_ACh',     'GFP','P_NE',       'GFP','P_ACh'}, ...
    {'Pupil_CBV',  'Pupil','zDiameter','CBV','COMBINED'}, ...
    {'Pupil_NE',   'Pupil','zDiameter','GFP','P_NE'}, ...
    {'Pupil_ACh',  'Pupil','zDiameter','GFP','P_ACh'} ...
    };

titleMap = containers.Map( ...
    {'NE_CBV','ACh_CBV','NE_ACh','Pupil_CBV','Pupil_NE','Pupil_ACh'}, ...
    {'NE – CBV','ACh – CBV','NE – ACh','Pupil – CBV','Pupil – NE','Pupil – ACh'} );

CrossCorrelationResults = struct;

% -------------------- REST (events > 15 s) --------------------
minRestDur = 15; % s
for k = 1:numel(compList)
    cname = compList{k}{1};
    Lgrp  = compList{k}{2}; Lsig = compList{k}{3};
    Rgrp  = compList{k}{4}; Rsig = compList{k}{5};

    [Lcells, Ldur] = get_rest_cells_meanCBV(RestData, Lgrp, Lsig);  % mean CBV if requested
    [Rcells, Rdur] = get_rest_cells_meanCBV(RestData, Rgrp, Rsig);

    % Align lengths BEFORE logical filtering (prevents size mismatch)
    [Lcells,Ldur,Rcells,Rdur] = crop_to_common_length(Lcells,Ldur,Rcells,Rdur);

    useL = (~cellfun(@isempty,Lcells)) & (~isnan(Ldur)) & (Ldur > minRestDur);
    useR = (~cellfun(@isempty,Rcells)) & (~isnan(Rdur)) & (Rdur > minRestDur);
    use  = useL & useR;

    Lcells = Lcells(use);  Rcells = Rcells(use);

    [m, s, N, lags] = xcorr_eventwise_average(Lcells, Rcells, Fs, fullMaxLag, commonLags, sos, g);
    CrossCorrelationResults.(animalID).CrossCorrelation.Rest.(cname).lags   = lags(:)'/Fs;
    CrossCorrelationResults.(animalID).CrossCorrelation.Rest.(cname).xcMean = m(:)';
    CrossCorrelationResults.(animalID).CrossCorrelation.Rest.(cname).xcSEM  = s(:)';
    CrossCorrelationResults.(animalID).CrossCorrelation.Rest.(cname).N      = N(:)';
end

% -------------------- NREM --------------------
for k = 1:numel(compList)
    cname = compList{k}{1};
    if isfield(SleepData.(modelType),'NREM')
        NREM = SleepData.(modelType).NREM;
        Lcells = get_sleep_cells_meanCBV(NREM, compList{k}{2}, compList{k}{3});
        Rcells = get_sleep_cells_meanCBV(NREM, compList{k}{4}, compList{k}{5});
        n = min(numel(Lcells), numel(Rcells));
        Lcells = Lcells(1:n); Rcells = Rcells(1:n);
        [m, s, N, lags] = xcorr_eventwise_average(Lcells, Rcells, Fs, fullMaxLag, commonLags, sos, g);
    else
        m = []; s = []; N = 0; lags = commonLags;
    end
    CrossCorrelationResults.(animalID).CrossCorrelation.NREM.(cname).lags   = lags(:)'/Fs;
    CrossCorrelationResults.(animalID).CrossCorrelation.NREM.(cname).xcMean = m(:)';
    CrossCorrelationResults.(animalID).CrossCorrelation.NREM.(cname).xcSEM  = s(:)';
    CrossCorrelationResults.(animalID).CrossCorrelation.NREM.(cname).N      = N(:)';
end

% -------------------- REM --------------------
for k = 1:numel(compList)
    cname = compList{k}{1};
    if isfield(SleepData.(modelType),'REM')
        REM = SleepData.(modelType).REM;
        Lcells = get_sleep_cells_meanCBV(REM, compList{k}{2}, compList{k}{3});
        Rcells = get_sleep_cells_meanCBV(REM, compList{k}{4}, compList{k}{5});
        n = min(numel(Lcells), numel(Rcells));
        Lcells = Lcells(1:n); Rcells = Rcells(1:n);
        [m, s, N, lags] = xcorr_eventwise_average(Lcells, Rcells, Fs, fullMaxLag, commonLags, sos, g);
    else
        m = []; s = []; N = 0; lags = commonLags;
    end
    CrossCorrelationResults.(animalID).CrossCorrelation.REM.(cname).lags   = lags(:)'/Fs;
    CrossCorrelationResults.(animalID).CrossCorrelation.REM.(cname).xcMean = m(:)';
    CrossCorrelationResults.(animalID).CrossCorrelation.REM.(cname).xcSEM  = s(:)';
    CrossCorrelationResults.(animalID).CrossCorrelation.REM.(cname).N      = N(:)';
end

% -------------------- plot: one subplot per comparison; states overlaid --------------------
f = figure('Color','w','Position',[100 100 1300 900]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

states = {'Rest','NREM','REM'};
for k = 1:numel(compList)
    cname = compList{k}{1};
    nexttile; hold on
    hList = []; legTxt = {};
    for si = 1:numel(states)
        st = states{si};
        if ~isfield(CrossCorrelationResults.(animalID).CrossCorrelation.(st),cname), continue; end

        lags = CrossCorrelationResults.(animalID).CrossCorrelation.(st).(cname).lags(:);
        mu   = CrossCorrelationResults.(animalID).CrossCorrelation.(st).(cname).xcMean(:);
        se   = CrossCorrelationResults.(animalID).CrossCorrelation.(st).(cname).xcSEM(:);

        % ---- make vectors the same length & finite ----
        [lags, mu, se] = makeSameLengthAndFinite(lags, mu, se);
        if numel(lags)<2 || isempty(mu), continue; end

        col = stateColor(st);

        % 95% CI (safe fill)
        if ~isempty(se) && any(~isnan(se))
            lower = mu - 1.96.*se;
            upper = mu + 1.96.*se;
            [xpoly, ypoly] = safeFillCI(lags, lower, upper);
            if ~isempty(xpoly)
                fill(xpoly, ypoly, col, 'FaceAlpha',0.14, 'EdgeColor','none');
            end
        end

        % Safe line plot (prevents x/y length mismatch)
        safeLineXY(lags, mu, col, 1.9);
        hList(end+1) = plot(NaN,NaN,'-','LineWidth',1.9,'Color',col); %#ok<AGROW> % legend proxy
        legTxt{end+1} = st; %#ok<AGROW>
    end
    yline(0,'k:'); xline(0,'k:');
    axis square
    xlabel('Lag (s)'); ylabel('xcorr (coeff)')
    title(titleMap(cname))
    box off
    if ~isempty(hList)
        legend(hList, legTxt, 'Location','best'); legend boxoff
    end
end
sgtitle(sprintf('%s cross-correlation (Rest/NREM/REM overlaid; 95%% CI)',animalID))

% Save figure + MAT and close
saveas(f, figPath);
set(f,'PaperPositionMode','auto');
print(f, pdfPath, '-dpdf','-painters','-bestfit');
close(f)

% Append/merge
if exist(matPath,'file')
    try
        S = load(matPath,'CrossCorrelationResults');
        if isfield(S,'CrossCorrelationResults')
            CrossCorrelationResults = merge_structs(S.CrossCorrelationResults, CrossCorrelationResults);
        end
    catch
    end
end
save(matPath,'CrossCorrelationResults','-v7.3')

end

% ==================== helpers ====================

function [cells, durs] = get_rest_cells_meanCBV(RestData, group, sig)
% REST getter with CBV hemispheres combined by MEAN per event.
switch group
    case 'CBV'
        [c1, d1] = safe_rest(RestData,'CBV','P_NE');
        [c2, d2] = safe_rest(RestData,'CBV','P_ACh');
        [cells, durs] = mean_cells_pairwise(c1,d1,c2,d2);  % mean combine
    otherwise
        [cells, durs] = safe_rest(RestData, group, sig);
end
end

function out = get_sleep_cells_meanCBV(StateStruct, group, sig)
% NREM/REM getter with CBV hemispheres combined by MEAN per event.
switch group
    case 'CBV'
        c1 = safe_sleep(StateStruct,'CBV','P_NE');
        c2 = safe_sleep(StateStruct,'CBV','P_ACh');
        out = mean_cells_pairwise_sleep(c1,c2);
    otherwise
        out = safe_sleep(StateStruct, group, sig);
end
end

function [cells, durs] = safe_rest(RestData, group, sig)
cells = {}; durs = [];
try
    S = RestData.(group).(sig);
    [cells, durs] = deal(S.data, S.durations);
catch
end
end

function cells = safe_sleep(StateStruct, group, sig)
cells = {};
try
    cells = StateStruct.data.(group).(sig);
catch
end
end

function [cells, durs] = mean_cells_pairwise(c1,d1,c2,d2)
% Per-event mean of two cell arrays; fallback to whichever exists.
n = max(numel(c1), numel(c2));
cells = cell(n,1);
durs  = nan(n,1);
for i = 1:n
    a = iff(i<=numel(c1), c1{i}, []);
    b = iff(i<=numel(c2), c2{i}, []);
    if ~isempty(a) && ~isempty(b)
        m = min(numel(a), numel(b));  % overlap only
        if m>=1
            cells{i} = 0.5*(a(1:m) + b(1:m));
        else
            cells{i} = [];
        end
        durs(i) = min( iff(i<=numel(d1), d1(i), NaN), iff(i<=numel(d2), d2(i), NaN) );
    elseif ~isempty(a)
        cells{i} = a; durs(i) = iff(i<=numel(d1), d1(i), NaN);
    elseif ~isempty(b)
        cells{i} = b; durs(i) = iff(i<=numel(d2), d2(i), NaN);
    else
        cells{i} = []; durs(i) = NaN;
    end
end
keep = ~cellfun(@isempty,cells);
cells = cells(keep);
durs  = durs(keep);
end

function out = mean_cells_pairwise_sleep(c1,c2)
% Like mean_cells_pairwise but no durations in sleep structures.
n = max(numel(c1), numel(c2));
out = cell(n,1);
for i = 1:n
    a = iff(i<=numel(c1), c1{i}, []);
    b = iff(i<=numel(c2), c2{i}, []);
    if ~isempty(a) && ~isempty(b)
        m = min(numel(a), numel(b));
        if m>=1, out{i} = 0.5*(a(1:m) + b(1:m)); else, out{i} = []; end
    elseif ~isempty(a)
        out{i} = a;
    elseif ~isempty(b)
        out{i} = b;
    else
        out{i} = [];
    end
end
out = out(~cellfun(@isempty,out));
end

function [Lcells,Ldur,Rcells,Rdur] = crop_to_common_length(Lcells,Ldur,Rcells,Rdur)
% Ensure both sides have the same number of events before logical ops.
nL = numel(Lcells); nR = numel(Rcells);
n  = min(nL,nR);
Lcells = Lcells(1:n);  Rcells = Rcells(1:n);
Ldur   = Ldur(1:min(numel(Ldur),n)); 
Rdur   = Rdur(1:min(numel(Rdur),n));
if numel(Ldur)<n, Ldur(end+1:n) = NaN; end
if numel(Rdur)<n, Rdur(end+1:n) = NaN; end
end

function y = iff(cond, a, b)
if cond, y = a; else, y = b; end
end

function [xcMean, xcSEM, N, lagsOut] = xcorr_eventwise_average(Lcells, Rcells, Fs, fullMaxLag, commonLags, sos, g)
% Per-trial filtered/detrended xcorr; accumulate onto common lag grid
nEv = min(numel(Lcells), numel(Rcells));
if nEv==0
    xcMean=[]; xcSEM=[]; N=0; lagsOut=commonLags; return
end
accum = nan(nEv, numel(commonLags));
for i = 1:nEv
    Li = Lcells{i}; Ri = Rcells{i};
    if isempty(Li) || isempty(Ri) || any(isnan(Li)) || any(isnan(Ri)), continue; end
    Li = Li(:)'; Ri = Ri(:)';

    Li = filtfilt(sos, g, detrend(Li, 'constant'));
    Ri = filtfilt(sos, g, detrend(Ri, 'constant'));

    thisMaxLag = min([fullMaxLag, numel(Li)-1, numel(Ri)-1]);
    if thisMaxLag < 1, continue; end

    [xc, lags] = xcorr(Li, Ri, thisMaxLag, 'coeff');
    [isIn, idxCommon] = ismember(lags, commonLags);
    row = nan(1, numel(commonLags));
    row(idxCommon(isIn)) = xc(isIn);
    accum(i,:) = row;
end
xcMean = nanmean(accum, 1);
N      = sum(~isnan(accum), 1);
xcSEM  = nanstd(accum, [], 1) ./ sqrt(max(N,1));
lagsOut = commonLags;
end

function S = merge_structs(S1,S2)
S = S1;
f = fieldnames(S2);
for i = 1:numel(f)
    k = f{i};
    if isstruct(S2.(k))
        if isfield(S,k) && isstruct(S.(k))
            S.(k) = merge_structs(S.(k), S2.(k));
        else
            S.(k) = S2.(k);
        end
    else
        S.(k) = S2.(k);
    end
end
end

% ---------- plotting safety helpers ----------
function [x, y, s] = makeSameLengthAndFinite(x, y, s)
% columnize, trim to min common length, drop non-finite
x = x(:); y = y(:);
n = min(numel(x), numel(y));
x = x(1:n); y = y(1:n);
if nargin<3 || isempty(s)
    s = [];
else
    s = s(:);
    s = s(1:min(numel(s),n));
end
valid = isfinite(x) & isfinite(y);
if ~isempty(s), valid = valid & isfinite(s); end
x = x(valid); y = y(valid);
if ~isempty(s), s = s(valid); end
end

function [xpoly, ypoly] = safeFillCI(x, lower, upper)
x = x(:); lower = lower(:); upper = upper(:);
valid = isfinite(x) & isfinite(lower) & isfinite(upper);
x = x(valid); lower = lower(valid); upper = upper(valid);
if numel(x) < 2
    xpoly = []; ypoly = []; return
end
% Ensure strictly increasing x for fill
inc = [true; diff(x) > 0];
x = x(inc); lower = lower(inc); upper = upper(inc);
if numel(x) < 2
    xpoly = []; ypoly = []; return
end
xpoly = [x; flipud(x)];
ypoly = [lower; flipud(upper)];
end

function safeLineXY(x, y, col, lw)
% Plots only if x & y have >=2 points and matched length
x = x(:); y = y(:);
n = min(numel(x), numel(y));
if n < 2, return; end
plot(x(1:n), y(1:n), 'LineWidth', lw, 'Color', col);
end
