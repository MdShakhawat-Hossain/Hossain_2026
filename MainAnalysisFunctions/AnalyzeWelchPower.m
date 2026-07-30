function AnalyzeWelchPower(animalID,rootFolder,varargin)
% AnalyzeWelchPower(animalID, rootFolder, 'forceRerun', true/false)
% - Welch PSD per signal (NE, ACh, CBV-mean, Pupil)
% - No truncation unless unavoidable; per-trial PSD then mean ±95% CI (1.96*SEM)
% - Rest gated to >15 s but not forcibly truncated
% - Colors: Rest=black, NREM=ocean blue, REM=red
% - Subplot(2x2): states overlaid; legend best; legend box off

% -------------------- args --------------------
ip = inputParser;
addParameter(ip,'forceRerun',false,@(x)islogical(x)||ismember(x,[0 1]));
parse(ip,varargin{:});
forceRerun = logical(ip.Results.forceRerun);

% -------------------- destinations & rerun gating --------------------
outDir  = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
if ~exist(outDir,'dir'); mkdir(outDir); end
matPath = fullfile(rootFolder,'PowerSpectraResults.mat');
figPath = fullfile(outDir,sprintf('PowerWelch_%s.fig',animalID));
pdfPath = fullfile(outDir,sprintf('PowerWelch_%s.pdf',animalID));

if exist(matPath,'file') && ~forceRerun
    try
        S = load(matPath,'PowerSpectraResults');
        if isfield(S,'PowerSpectraResults') && isfield(S.PowerSpectraResults,animalID)
            return
        end
    catch
    end
end

% -------------------- load --------------------
dataLocation = fullfile(rootFolder,animalID,'CombinedImaging');
cd(dataLocation)
restDataFile  = dir('*_RestData.mat');   load(restDataFile(1).name,'-mat','RestData')
sleepDataFile = dir('*_SleepData.mat');  load(sleepDataFile(1).name,'-mat','SleepData')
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

% Colors
stateColor = containers.Map( ...
    {'Rest','NREM','REM'}, ...
    { [0 0 0], [0 119 190]/255, [220 50 47]/255 } );

% Helpers
getRest = @(S) deal(S.data, S.durations);
minRestDur = 15;  % gating only

% -------------------- Collect events --------------------
% Rest single-signal cells
[neR, neDurR]   = getRest(RestData.GFP.P_NE);
[achR, achDurR] = getRest(RestData.GFP.P_ACh);
[pupR, pupDurR] = getRest(RestData.Pupil.zDiameter);

% Rest CBV both sides
[cbvNER, cbvNERdur]   = getRest(RestData.CBV.P_NE);
[cbvAChR, cbvAChRdur] = getRest(RestData.CBV.P_ACh);

NE_rest   = select_by_duration(neR,   neDurR,   minRestDur);
ACh_rest  = select_by_duration(achR,  achDurR,  minRestDur);
Pup_rest  = select_by_duration(pupR,  pupDurR,  minRestDur);
CBV_rest  = cbv_mean_rest(cbvNER, cbvNERdur, cbvAChR, cbvAChRdur, minRestDur);

% NREM/REM
NE_nrem={}; ACh_nrem={}; Pup_nrem={}; CBV_nrem={};
if isfield(SleepData.(modelType),'NREM')
    ND = SleepData.(modelType).NREM.data;
    NE_nrem  = safe_get(ND,'GFP','P_NE');
    ACh_nrem = safe_get(ND,'GFP','P_ACh');
    Pup_nrem = safe_get(ND,'Pupil','zDiameter');
    CBV_nrem = cbv_mean_sleep( safe_get(ND,'CBV','P_NE'), safe_get(ND,'CBV','P_ACh') );
end

NE_rem={}; ACh_rem={}; Pup_rem={}; CBV_rem={};
if isfield(SleepData.(modelType),'REM')
    RD = SleepData.(modelType).REM.data;
    NE_rem  = safe_get(RD,'GFP','P_NE');
    ACh_rem = safe_get(RD,'GFP','P_ACh');
    Pup_rem = safe_get(RD,'Pupil','zDiameter');
    CBV_rem = cbv_mean_sleep( safe_get(RD,'CBV','P_NE'), safe_get(RD,'CBV','P_ACh') );
end

% -------------------- Welch settings --------------------
fpass = [0 1];      % Hz
baseWinSec = 10;    % aim; window adapts if signal is short
minWin = 4;         % minimum samples

% -------------------- Compute PSDs (per-trial then avg) --------------------
PowerSpectraResults = struct;
PowerSpectraResults.(animalID).Power.Rest = psd_block_full(NE_rest, ACh_rest, CBV_rest, Pup_rest, Fs, fpass, baseWinSec, minWin);
PowerSpectraResults.(animalID).Power.NREM = psd_block_full(NE_nrem, ACh_nrem, CBV_nrem, Pup_nrem, Fs, fpass, baseWinSec, minWin);
PowerSpectraResults.(animalID).Power.REM  = psd_block_full(NE_rem,  ACh_rem,  CBV_rem,  Pup_rem,  Fs, fpass, baseWinSec, minWin);

% -------------------- Plot --------------------
sigList = {'NE','ACh','CBV','Pupil'};
f = figure('Color','w','Position',[100 100 1200 900]);
for ci = 1:numel(sigList)
    sig = sigList{ci};
    subplot(2,2,ci); hold on
    hList = []; legTxt = {};
    for st = {'NREM','REM'} %'Rest',
        st = st{1};
        if ~isfield(PowerSpectraResults.(animalID).Power,st), continue; end
        if ~isfield(PowerSpectraResults.(animalID).Power.(st),sig), continue; end
        Fh  = PowerSpectraResults.(animalID).Power.(st).(sig).f;
        mu  = PowerSpectraResults.(animalID).Power.(st).(sig).psdMean;
        se  = PowerSpectraResults.(animalID).Power.(st).(sig).psdSEM;
        N   = PowerSpectraResults.(animalID).Power.(st).(sig).N;
        if isempty(Fh) || isempty(mu), continue; end
        keep = Fh>0 & isfinite(mu);
        Fh = Fh(keep); mu = mu(keep); if ~isempty(se), se = se(keep); end
        col = stateColor(st);

        % Safe CI fill
        if ~isempty(se) && N>1
            fcol  = Fh(:); muc = mu(:); ci95 = 1.96.*se(:);
            lower = muc - ci95; upper = muc + ci95;
            valid = isfinite(fcol) & isfinite(lower) & isfinite(upper);
            if any(valid)
                xpoly = [fcol(valid); flipud(fcol(valid))];
                ypoly = [lower(valid);  flipud(upper(valid))];
                fill(xpoly, ypoly, col, 'FaceAlpha',0.14, 'EdgeColor','none');
            end
        end
        h = plot(Fh, mu, 'LineWidth',2, 'Color', col);
        hList(end+1) = h; %#ok<AGROW>
        legTxt{end+1} = sprintf('%s (N=%d)',st,N); %#ok<AGROW>
    end
    set(gca,'XScale','log'); box off; axis square
    xlabel('Frequency (Hz, log)'); ylabel('PSD (power/Hz)'); title(sig)
    if ~isempty(hList), L=legend(hList,legTxt,'Location','best'); set(L,'Box','off'); end
end
sgtitle(sprintf('%s Welch power (mean \\pm 95%% CI)',animalID))

% -------------------- Save --------------------
saveas(f, figPath); set(f,'PaperPositionMode','auto');
print(f, pdfPath, '-dpdf','-painters','-bestfit'); close(f)

if exist(matPath,'file')
    try
        S = load(matPath,'PowerSpectraResults');
        if isfield(S,'PowerSpectraResults'), PowerSpectraResults = merge_structs(S.PowerSpectraResults, PowerSpectraResults); end
    catch
    end
end
save(matPath,'PowerSpectraResults','-v7.3')

end

% ===== Helpers (Welch) =====
function OUT = psd_block_full(NEc, AChc, CBVc, Pupc, Fs, fpass, baseWinSec, minWin)
OUT = struct;
OUT.NE    = psd_trials(NEc,  Fs, fpass, baseWinSec, minWin);
OUT.ACh   = psd_trials(AChc, Fs, fpass, baseWinSec, minWin);
OUT.CBV   = psd_trials(CBVc, Fs, fpass, baseWinSec, minWin);
OUT.Pupil = psd_trials(Pupc, Fs, fpass, baseWinSec, minWin);
end

function S = psd_trials(Ecells, Fs, fpass, baseWinSec, minWin)
S = struct('f',[],'psdMean',[],'psdSEM',[],'N',0);
if isempty(Ecells), return; end
Pall = {}; fRef = [];
for i=1:numel(Ecells)
    x = Ecells{i}; if isempty(x) || any(isnan(x)), continue; end
    x = double(detrend(x(:),'constant'));
    W  = max(minWin, min(numel(x), round(baseWinSec*Fs)));  % adapt, no forced truncation
    NO = min(floor(W/2), W-1);
    [Pxx,f] = pwelch(x, hamming(W), NO, [], Fs);
    keep = f>=fpass(1) & f<=fpass(2); f=f(keep); Pxx=Pxx(keep);
    if isempty(fRef), fRef=f(:); else
        if numel(f)~=numel(fRef) || any(abs(f-fRef)>eps)
            Pxx = interp1(f,Pxx,fRef,'linear','extrap'); f=fRef;
        end
    end
    Pall{end+1,1} = Pxx(:); %#ok<AGROW>
end
if isempty(Pall), return; end
Mat = cell2mat(Pall'); M = size(Mat,2);
S.f = fRef(:);
S.psdMean = mean(Mat,2);
S.psdSEM  = std(Mat,0,2)./sqrt(max(M,1));
S.N = M;
end

function cells = select_by_duration(cellsIn, durs, thr)
cells = {};
if isempty(cellsIn), return; end
use = ~cellfun(@isempty,cellsIn) & ~isnan(durs) & (durs>thr);
cells = cellsIn(use);
end

function out = safe_get(S,grp,sig)
out = {}; try, out = S.(grp).(sig); catch, end
end

function CBV = cbv_mean_rest(cbvNE, durNE, cbvACh, durACh, thr)
keepNE  = ~cellfun(@isempty,cbvNE)  & ~isnan(durNE)  & (durNE>thr);
keepACh = ~cellfun(@isempty,cbvACh) & ~isnan(durACh) & (durACh>thr);
cbvNE   = cbvNE(keepNE); cbvACh = cbvACh(keepACh);
CBV = cbv_mean_sleep(cbvNE, cbvACh);
end

function CBV = cbv_mean_sleep(c1,c2)
CBV = {}; N = max(numel(c1),numel(c2));
for i=1:N
    a = iff(i<=numel(c1), c1{i}, []);
    b = iff(i<=numel(c2), c2{i}, []);
    if isempty(a)&&isempty(b), continue; end
    if isempty(a), CBV{end+1,1}=b(:); continue; end %#ok<AGROW>
    if isempty(b), CBV{end+1,1}=a(:); continue; end %#ok<AGROW>
    m = min(numel(a),numel(b));
    CBV{end+1,1} = 0.5*(a(1:m)+b(1:m)); %#ok<AGROW>
end
end

function y=iff(c,a,b); if c, y=a; else, y=b; end, end

function S=merge_structs(S1,S2)
S=S1; f=fieldnames(S2);
for i=1:numel(f)
    k=f{i};
    if isstruct(S2.(k))
        if isfield(S,k)&&isstruct(S.(k)), S.(k)=merge_structs(S.(k),S2.(k)); else, S.(k)=S2.(k); end
    else, S.(k)=S2.(k);
    end
end
end
