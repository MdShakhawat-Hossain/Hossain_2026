function cross_correlation_binned(animalID, rootFolder, varargin)
% cross_correlation_binned(animalID, rootFolder, ...
%   'forceRerun',false, 'forceSelectFiles',false, ...
%   'binMinutes',10, 'awakeCutoff',0.70, 'sleepCutoff',0.70, 'maxLagSec',30)
%
% CHANGES vs prior:
% - File-level confirmation (one dialog per *_ProcData.mat). Cached in
%     <CombinedImaging>/Selections/FileInclude_<AnimalID>.mat
%   Set 'forceSelectFiles', true to re-ask.
% - No ylim used for any preview plots.
% - "Cancel run" option exits early and saves partial results safely.
% - Prints/labels EXACT paths so you see where data are loaded from.

% ---------- args ----------
ip = inputParser;
addParameter(ip,'forceRerun',false,@(x)islogical(x)||ismember(x,[0 1]));
addParameter(ip,'forceSelectFiles',false,@(x)islogical(x)||ismember(x,[0 1]));
addParameter(ip,'binMinutes',10,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(ip,'awakeCutoff',0.70,@(x)isnumeric(x)&&x>=0&&x<=1);
addParameter(ip,'sleepCutoff',0.70,@(x)isnumeric(x)&&x>=0&&x<=1);
addParameter(ip,'maxLagSec',30,@(x)isnumeric(x)&&isscalar(x)&&x>0);
parse(ip,varargin{:});

forceRerun       = logical(ip.Results.forceRerun);
forceSelectFiles = logical(ip.Results.forceSelectFiles);
binMinutes       = ip.Results.binMinutes;
awakeCutoff      = ip.Results.awakeCutoff;
sleepCutoff      = ip.Results.sleepCutoff;
maxLagSec        = ip.Results.maxLagSec;

% ---------- destinations & early exit check ----------
dataLocation = fullfile(rootFolder,animalID,'CombinedImaging');
if ~exist(dataLocation,'dir')
    error('Data folder not found: %s',dataLocation);
end
fprintf('[%s] Data folder: %s\n', animalID, dataLocation);

matOut = fullfile(rootFolder,'cross_correlation_fullfile.mat');
if ~forceRerun && exist(matOut,'file')
    try
        S = load(matOut,'cross_correlation_fullfile');
        if isfield(S,'cross_correlation_fullfile') && isfield(S.cross_correlation_fullfile,animalID)
            hasAwake  = isfield(S.cross_correlation_fullfile.(animalID),'Awake')  && isfield(S.cross_correlation_fullfile.(animalID).Awake,'meta');
            hasAsleep = isfield(S.cross_correlation_fullfile.(animalID),'Asleep') && isfield(S.cross_correlation_fullfile.(animalID).Asleep,'meta');
            if hasAwake || hasAsleep
                fprintf('[%s] Existing results found. Skipping (forceRerun=false).\n', animalID);
                return
            end
        end
    catch
    end
end

% ---------- load sidecars ----------
cd(dataLocation);
scoringFile = dir('*Manual_ScoringResults.mat');
if isempty(scoringFile), error('Manual_ScoringResults.mat not found in %s',dataLocation); end
S = load(scoringFile(1).name,'-mat','ScoringResults'); ScoringResults = S.ScoringResults;

procList = dir('*_ProcData.mat');
if isempty(procList), error('No *_ProcData.mat files in %s',dataLocation); end
fprintf('[%s] Found %d ProcData files.\n', animalID, numel(procList));

% ---------- file-level inclusion cache ----------
selDir  = fullfile(dataLocation,'Selections');
if ~exist(selDir,'dir'), mkdir(selDir); end
fileSelPath = fullfile(selDir, sprintf('FileInclude_%s.mat',animalID));
if exist(fileSelPath,'file')
    Cfi = load(fileSelPath,'FileInclude'); FileInclude = Cfi.FileInclude;
else
    FileInclude = struct('key',{},'include',{});
end

% ---------- pass 1: choose files (with cancel option) ----------
userCanceled = false;
chosenFiles = false(1,numel(procList));

for p = 1:numel(procList)
    fName = procList(p).name;
    fullPath = fullfile(dataLocation,fName);
    fprintf('[%s] Considering: %s\n', animalID, fullPath);

    % find cache or ask
    [~,~,fileBase] = GetFileInfo_JNeurosci2022(fName);
    cacheIdx = find(arrayfun(@(z)strcmp(z.key,fileBase), FileInclude), 1);

    if forceSelectFiles || isempty(cacheIdx)
        % Load once for preview
        P = load(fName,'-mat','ProcData'); ProcData = P.ProcData;
        Fs = ProcData.notes.dsFs;
        idx = 1:numel(ProcData.data.Pupil.zDiameter);

        % quick full-file preview (no ylim anywhere)
        fig = figure('Color','w','Position',[100 100 1100 750], ...
                     'Name',sprintf('Preview FILE: %s', fullPath));
        tiledlayout(5,1,'TileSpacing','compact','Padding','compact');

        s = pullSignals(ProcData, idx);

        nexttile; plot_if_present((s.NE_GFP), Fs, [0 0.6 0], 'NE GFP'); 
        nexttile; plot_if_present((s.ACh_GFP),Fs, [0.60 0.20 0.80], 'ACh GFP');
        nexttile; plot_if_present((s.NE_CBV), Fs, [0.7 0 0], 'NE CBV');
        nexttile; plot_if_present((s.ACh_CBV),Fs, [0.9 0.3 0.1], 'ACh CBV');
        nexttile; plot_if_present((s.Pupil),  Fs, [0.1 0.1 0.1], 'Pupil zDiameter');
        sgtitle(sprintf('File: %s\nPath: %s', fileBase, fullPath),'Interpreter','none');

        drawnow;
        choice = questdlg(sprintf('Include ENTIRE file?\n\n%s', fullPath), ...
                          'Include file', ...
                          'Include','Skip','Cancel run', ...
                          'Include');
        try, close(fig); end

        if strcmp(choice,'Cancel run')
            userCanceled = true;
            % Save cache so far
            save(fileSelPath,'FileInclude','-v7.3');
            fprintf('[%s] User canceled run. Exiting early.\n', animalID);
            % Save partial MAT if anything computed (none yet, so just exit)
            return
        end

        include = strcmp(choice,'Include');
        entry.key = fileBase; entry.include = include;
        if isempty(cacheIdx), FileInclude(end+1) = entry; else, FileInclude(cacheIdx) = entry; end %#ok<AGROW>
        save(fileSelPath,'FileInclude','-v7.3');
        chosenFiles(p) = include;
    else
        chosenFiles(p) = FileInclude(cacheIdx).include;
    end
end

if userCanceled
    return
end

% ---------- pass 2: binning + xcorr over included files ----------
allBins = []; kbin = 0;
binDurS = binMinutes*60;
N5sPerMin = 12;              % scoring at 5 s
epochsPerBin = binMinutes*N5sPerMin;

Fs_first = [];
for p = 1:numel(procList)
    if ~chosenFiles(p), continue; end   % skip whole file if not chosen

    fName = procList(p).name;
    fullPath = fullfile(dataLocation,fName);

    P = load(fName,'-mat','ProcData'); ProcData = P.ProcData;

    % skip files with stimulations
    try, puffs = ProcData.data.stimulations.LPadSol; catch, puffs = ProcData.data.solenoids.LPadSol; end
    if ~isempty(puffs)
        fprintf('[%s] Skipping (stimulation present): %s\n', animalID, fullPath);
        continue
    end

    if any(isnan(ProcData.data.Pupil.zDiameter))
        fprintf('[%s] Skipping (NaNs in pupil): %s\n', animalID, fullPath);
        continue
    end

    Fs = ProcData.notes.dsFs;
    if isempty(Fs_first), Fs_first = Fs; end

    nSamp = numel(ProcData.data.Pupil.zDiameter);

    % scoring for this file
    [~,~,fileBase] = GetFileInfo_JNeurosci2022(fName);
    lab = [];
    for j = 1:numel(ScoringResults.fileIDs)
        if strcmp(fileBase, ScoringResults.fileIDs{j}), lab = ScoringResults.labels{j}; break; end
    end
    if isempty(lab)
        fprintf('[%s] Skipping (no scoring labels): %s\n', animalID, fullPath);
        continue
    end

    binSamples = binDurS*Fs;
    nBins = floor(nSamp/binSamples);
    for b = 1:nBins
        kbin = kbin + 1;
        sIdx = (b-1)*binSamples + 1;
        eIdx = b*binSamples;
        t0   = (sIdx-1)/Fs;

        eStart = (b-1)*epochsPerBin + 1;
        eEnd   = min(b*epochsPerBin, numel(lab));
        segLab = lab(eStart:eEnd);

        fracNotSleep = sum(strcmp(segLab,'Not Sleep')) / numel(segLab);
        fracSleep    = 1 - fracNotSleep;

        stateClass = 'Ignore';
        if fracNotSleep >= awakeCutoff
            stateClass = 'Awake';
        elseif fracSleep >= sleepCutoff
            stateClass = 'Asleep';
        end

        allBins(kbin).fileBase = fileBase; %#ok<AGROW>
        allBins(kbin).procName = fName;
        allBins(kbin).fullPath = fullPath;
        allBins(kbin).binIdx   = b;
        allBins(kbin).t0_sec   = t0;
        allBins(kbin).Fs       = Fs;
        allBins(kbin).state    = stateClass;
        allBins(kbin).sRange   = [sIdx eIdx];
        allBins(kbin).fracNotSleep = fracNotSleep;
    end
end

if isempty(allBins)
    warning('[%s] No valid bins after file selection.', animalID);
    return
end

Fs = Fs_first;

% ---------- xcorr setup ----------
[z,p,k] = butter(4,1/(Fs/2),'low'); [sos,g] = zp2sos(z,p,k);
fullMaxLag = round(maxLagSec*Fs);
commonLags = -fullMaxLag:fullMaxLag;
lagsSec    = commonLags/Fs;

cmpOrder = {'NE_CBV','ACh_CBV','Pupil_CBV','Pupil_NE','Pupil_ACh'};
titleMap = containers.Map( ...
    {'NE_CBV','ACh_CBV','Pupil_CBV','Pupil_NE','Pupil_ACh'}, ...
    {'NE – CBV','ACh – CBV','Pupil – CBV','Pupil – NE','Pupil – ACh'} );
states = {'Awake','Asleep'};

for si = 1:2
    Sacc.(states{si}).meta = struct('binMinutes',binMinutes,'awakeCutoff',awakeCutoff, ...
                                    'sleepCutoff',sleepCutoff,'Fs',Fs,'maxLagSec',maxLagSec);
    for c = 1:numel(cmpOrder)
        cname = cmpOrder{c};
        Sacc.(states{si}).(cname).lags_s = lagsSec;
        Sacc.(states{si}).(cname).raw = [];
        Sacc.(states{si}).(cname).binKeys = strings(0,1);
    end
end

% ---------- compute per-bin xcorr ----------
for i = 1:numel(allBins)
    st = allBins(i).state;
    if ~ismember(st,states), continue; end

    P = load(allBins(i).procName,'-mat','ProcData'); ProcData = P.ProcData;
    idx = allBins(i).sRange(1):allBins(i).sRange(2);

    Ssig = pullSignals(ProcData, idx);
    CBV_combined = combineCBV(Ssig.NE_CBV, Ssig.ACh_CBV);

    pairs = struct( ...
        'NE_CBV'   , {{Ssig.NE_GFP,  CBV_combined}}, ...
        'ACh_CBV'  , {{Ssig.ACh_GFP, CBV_combined}}, ...
        'Pupil_CBV', {{Ssig.Pupil ,  CBV_combined}}, ...
        'Pupil_NE' , {{Ssig.Pupil ,  Ssig.NE_GFP}}, ...
        'Pupil_ACh', {{Ssig.Pupil ,  Ssig.ACh_GFP}} );

    keys = fieldnames(pairs);
    for k = 1:numel(keys)
        cname = keys{k};
        A = pairs.(cname){1}; B = pairs.(cname){2};
        if isempty(A) || isempty(B), continue; end

        A = filtfilt(sos,g,detrend(A(:)','constant'));
        B = filtfilt(sos,g,detrend(B(:)','constant'));

        thisMaxLag = min([fullMaxLag, numel(A)-1, numel(B)-1]);
        if thisMaxLag < 1, continue; end

        [xc,lags] = xcorr(A,B,thisMaxLag,'coeff');
        row = nan(1,numel(commonLags));
        [isIn, idxCommon] = ismember(lags, commonLags);
        row(idxCommon(isIn)) = xc(isIn);

        Sacc.(st).(cname).raw(end+1,:) = row; %#ok<AGROW>
        Sacc.(st).(cname).binKeys(end+1,1) = string(sprintf('%s#%d',allBins(i).fileBase,allBins(i).binIdx)); %#ok<AGROW>
    end
end

% ---------- compute means ----------
for si = 1:2
    st = states{si};
    for c = 1:numel(cmpOrder)
        cname = cmpOrder{c};
        R = Sacc.(st).(cname).raw;
        if isempty(R)
            Sacc.(st).(cname).meanXc = [];
            Sacc.(st).(cname).semXc  = [];
            Sacc.(st).(cname).N      = 0;
        else
            Sacc.(st).(cname).meanXc = nanmean(R,1);
            N = sum(~isnan(R),1);
            Sacc.(st).(cname).N = N;
            Sacc.(st).(cname).semXc  = nanstd(R,[],1) ./ sqrt(max(N,1));
        end
    end
end

% ---------- save MAT (merge if exists) ----------
cd(rootFolder);
binTable = struct2table(allBins);
cross_correlation_fullfile = struct;
cross_correlation_fullfile.(animalID).Awake    = Sacc.Awake;
cross_correlation_fullfile.(animalID).Asleep   = Sacc.Asleep;
cross_correlation_fullfile.(animalID).binTable = binTable;

if exist(matOut,'file')
    try
        L = load(matOut,'cross_correlation_fullfile');
        cross_correlation_fullfile = merge_structs(L.cross_correlation_fullfile, cross_correlation_fullfile);
    catch
    end
end
save(matOut,'cross_correlation_fullfile','-v7.3');
fprintf('[%s] Saved: %s\n', animalID, matOut);

% ---------- per-animal figure (Awake vs Asleep) ----------
outDirFig = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
if ~exist(outDirFig,'dir'), mkdir(outDirFig); end
figPath = fullfile(outDirFig,sprintf('CrossCorr_Bins_%s.fig',animalID));
pdfPath = fullfile(outDirFig,sprintf('CrossCorr_Bins_%s.pdf',animalID));

stateClr = struct('Awake',[0 119 190]/255, 'Asleep',[197 27 125]/255);

f = figure('Color','w','Position',[100 100 1350 720], 'Name',sprintf('Cross-correlation: %s', animalID));
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

for i = 1:numel(cmpOrder)
    cname = cmpOrder{i};
    nexttile; hold on
    for si = 1:2
        st = states{si};
        lags = Sacc.(st).(cname).lags_s;
        mu   = Sacc.(st).(cname).meanXc;
        se   = Sacc.(st).(cname).semXc;
        if isempty(mu), continue; end
        [lags, mu, se] = makeSameLengthAndFinite(lags(:), mu(:), se(:));
        if numel(lags)<2, continue; end
        lower = mu - 1.96*se; upper = mu + 1.96*se;
        [xp, yp] = safeFillCI(lags,lower,upper);
        if ~isempty(xp), fill(xp,yp,stateClr.(st),'FaceAlpha',0.15,'EdgeColor','none'); end
        plot(lags,mu,'LineWidth',2,'Color',stateClr.(st));
    end
    xline(0,'k:'); yline(0,'k:'); axis square; box off
    xlabel('Lag (s)'); ylabel('corr');
    title(titleMap(cname));
    legend({'Asleep 95%CI','Asleep mean','Awake 95%CI','Awake mean'},'Location','best'); legend boxoff
end
nexttile; axis off
sgtitle(sprintf('%s  (bins=%d min; Awake≥%.0f%% Not-Sleep; Asleep≥%.0f%% Sleep; maxLag=%ds)', ...
    animalID, binMinutes, 100*awakeCutoff, 100*sleepCutoff, maxLagSec));

saveas(f,figPath);
set(f,'PaperPositionMode','auto');
print(f,pdfPath,'-dpdf','-painters','-bestfit');
close(f);
fprintf('[%s] Figure saved: %s\n', animalID, pdfPath);

end % === main ===


% ================= helpers =================
function S = pullSignals(ProcData, idx)
S = struct('NE_GFP',[], 'ACh_GFP',[], 'NE_CBV',[], 'ACh_CBV',[], 'Pupil',[]);
try, S.NE_GFP  = ProcData.data.GFP.P_NE(idx);  end
try, S.ACh_GFP = ProcData.data.GFP.P_ACh(idx); end
try, S.NE_CBV  = ProcData.data.CBV.P_NE(idx);  end
try, S.ACh_CBV = ProcData.data.CBV.P_ACh(idx); end
try, S.Pupil   = ProcData.data.Pupil.zDiameter(idx); end
end

function Y = combineCBV(ne_cbv, ach_cbv)
if ~isempty(ne_cbv) && ~isempty(ach_cbv)
    m = min(numel(ne_cbv), numel(ach_cbv));
    Y = 0.5*(ne_cbv(1:m) + ach_cbv(1:m));
elseif ~isempty(ne_cbv)
    Y = ne_cbv;
else
    Y = ach_cbv;
end
Y = Y(:)';
end

function plot_if_present(x,Fs,colorStr,ttl)
hold on
if ~isempty(x)
    t = (0:numel(x)-1)/Fs;
    plot(t, x, 'LineWidth',1.2,'Color',colorStr);
else
    text(0.5,0.5,'(missing)','HorizontalAlignment','center');
end
title(ttl); box off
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

function [x, y, s] = makeSameLengthAndFinite(x, y, s)
x = x(:); y = y(:);
n = min(numel(x), numel(y));
x = x(1:n); y = y(1:n);
if nargin<3 || isempty(s), s = []; else, s = s(:); s = s(1:min(numel(s),n)); end
v = isfinite(x) & isfinite(y);
if ~isempty(s), v = v & isfinite(s); end
x = x(v); y = y(v); if ~isempty(s), s = s(v); end
end

function [xpoly, ypoly] = safeFillCI(x, lower, upper)
x = x(:); lower = lower(:); upper = upper(:);
v = isfinite(x) & isfinite(lower) & isfinite(upper);
x = x(v); lower = lower(v); upper = upper(v);
if numel(x) < 2, xpoly=[]; ypoly=[]; return
end
inc = [true; diff(x) > 0];
x = x(inc); lower = lower(inc); upper = upper(inc);
if numel(x) < 2, xpoly=[]; ypoly=[]; return
end
xpoly = [x; flipud(x)]; ypoly = [lower; flipud(upper)];
end
