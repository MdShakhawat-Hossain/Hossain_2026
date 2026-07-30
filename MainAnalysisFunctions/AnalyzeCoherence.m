function AnalyzeCoherence(animalID,rootFolder,varargin)
% AnalyzeCoherence(animalID, rootFolder, 'forceRerun', true/false)
% - Per-comparison coherence; Rest/NREM/REM overlaid, log-log
% - No truncation unless unavoidable (per-trial full overlap)
% - Per-trial coherencyc then mean ±95% CI (1.96*SEM) after aligning to a common f-grid
% - CBV hemispheres averaged per-event on overlap
% - Colors: Rest=black, NREM=ocean blue, REM=red
% - Subplot(2x3); legend best; legend box off

% -------------------- args --------------------
ip = inputParser;
addParameter(ip,'forceRerun',false,@(x)islogical(x)||ismember(x,[0 1]));
parse(ip,varargin{:});
forceRerun = logical(ip.Results.forceRerun);

% -------------------- destinations & rerun gating --------------------
outDir = fullfile(rootFolder,'Summary Figures and Structures','MATLAB Analysis Figures');
if ~exist(outDir,'dir'); mkdir(outDir); end
matPath = fullfile(rootFolder,'CoherenceResults.mat');
figPath = fullfile(outDir,sprintf('Coherence_%s.fig',animalID));
pdfPath = fullfile(outDir,sprintf('Coherence_%s.pdf',animalID));

if exist(matPath,'file') && ~forceRerun
    try
        S = load(matPath,'CoherenceResults');
        if isfield(S,'CoherenceResults') && isfield(S.CoherenceResults,animalID), return; end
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

% Comparisons (CBV is mean of hemispheres)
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

CoherenceResults = struct;
minRestDur = 15;

% -------------------- REST --------------------
for k=1:numel(compList)
    cname=compList{k}{1}; Lg=compList{k}{2}; Ls=compList{k}{3}; Rg=compList{k}{4}; Rs=compList{k}{5};
    [Lc,Ldur] = get_rest_meanCBV(RestData,Lg,Ls);
    [Rc,Rdur] = get_rest_meanCBV(RestData,Rg,Rs);
    [Lc,Ldur,Rc,Rdur] = align_counts(Lc,Ldur,Rc,Rdur);
    use = ~cellfun(@isempty,Lc) & ~cellfun(@isempty,Rc) & ~isnan(Ldur) & ~isnan(Rdur) & (Ldur>minRestDur) & (Rdur>minRestDur);
    Lc=Lc(use); Rc=Rc(use);
    [fC, Cmean, Csem, Ntr] = coherency_trials(Lc, Rc, Fs, 'rest');
    CoherenceResults.(animalID).Coherence.Rest.(cname) = packC(fC,Cmean,Csem,Ntr);
end

% -------------------- NREM --------------------
for k=1:numel(compList)
    cname=compList{k}{1}; Lg=compList{k}{2}; Ls=compList{k}{3}; Rg=compList{k}{4}; Rs=compList{k}{5};
    if isfield(SleepData.(modelType),'NREM')
        NREM=SleepData.(modelType).NREM;
        Lc=get_sleep_meanCBV(NREM,Lg,Ls); Rc=get_sleep_meanCBV(NREM,Rg,Rs);
        [fC,Cmean,Csem,Ntr]=coherency_trials(Lc,Rc,Fs,'nrem');
    else
        [fC,Cmean,Csem,Ntr]=deal([],[],[],0);
    end
    CoherenceResults.(animalID).Coherence.NREM.(cname)=packC(fC,Cmean,Csem,Ntr);
end

% -------------------- REM --------------------
for k=1:numel(compList)
    cname=compList{k}{1}; Lg=compList{k}{2}; Ls=compList{k}{3}; Rg=compList{k}{4}; Rs=compList{k}{5};
    if isfield(SleepData.(modelType),'REM')
        REM=SleepData.(modelType).REM;
        Lc=get_sleep_meanCBV(REM,Lg,Ls); Rc=get_sleep_meanCBV(REM,Rg,Rs);
        [fC,Cmean,Csem,Ntr]=coherency_trials(Lc,Rc,Fs,'rem');
    else
        [fC,Cmean,Csem,Ntr]=deal([],[],[],0);
    end
    CoherenceResults.(animalID).Coherence.REM.(cname)=packC(fC,Cmean,Csem,Ntr);
end

% -------------------- Plot --------------------
f = figure('Color','w','Position',[100 100 1300 900]);
yEps = 1e-4;
for k=1:numel(compList)
    cname = compList{k}{1};
    subplot(2,3,k); hold on
    hList=[]; legTxt={};
    for st = {'NREM','REM'} %'Rest',
        st = st{1};
        if ~isfield(CoherenceResults.(animalID).Coherence,st), continue; end
        D = CoherenceResults.(animalID).Coherence.(st).(cname);
        if isempty(D.f), continue; end
        fHz = D.f(:); Cm = D.Cmean(:); Cs = D.Csem(:);
        idx = (fHz>0) & isfinite(Cm);
        fHz = fHz(idx); Cm = min(max(Cm(idx),yEps),1-1e-12);
        if ~isempty(Cs), Cs = Cs(idx); end
        col = stateColor(st);

        % Safe CI fill
        if ~isempty(Cs) && any(~isnan(Cs))
            ci95 = 1.96.*Cs;
            lower = max(min(Cm - ci95,1-1e-12),yEps);
            upper = max(min(Cm + ci95,1-1e-12),yEps);
            valid = isfinite(fHz) & isfinite(lower) & isfinite(upper);
            if any(valid)
                xpoly = [fHz(valid); flipud(fHz(valid))];
                ypoly = [lower(valid); flipud(upper(valid))];
                fill(xpoly, ypoly, col, 'FaceAlpha',0.14, 'EdgeColor','none');
            end
        end

        plot(fHz, Cm, 'LineWidth',1.9, 'Color', col);
        hList(end+1)=plot(NaN,NaN,'-','LineWidth',1.9,'Color',col); %#ok<AGROW>
        legTxt{end+1}=sprintf('%s (N=%d)',st,D.N); %#ok<AGROW>
    end
    set(gca,'XScale','log','YScale','linear');  box off; axis square
    xlabel('Frequency (Hz)'); ylabel('Coherence'); title(titleMap(cname))
    if ~isempty(hList), L=legend(hList,legTxt,'Location','best'); set(L,'Box','off'); end
end
sgtitle(sprintf('%s coherence (mean \\pm 95%% CI, log-log)',animalID))

% -------------------- Save --------------------
saveas(f, figPath); set(f,'PaperPositionMode','auto');
print(f, pdfPath, '-dpdf','-painters','-bestfit'); close(f)

if exist(matPath,'file')
    try
        S = load(matPath,'CoherenceResults');
        if isfield(S,'CoherenceResults'), CoherenceResults = merge_structs(S.CoherenceResults, CoherenceResults); end
    catch
    end
end
save(matPath,'CoherenceResults','-v7.3')

end

% ===== Helpers (Coherence) =====
function D = packC(f,Cm,Cs,N); D=struct('f',f,'Cmean',Cm,'Csem',Cs,'N',N); end

function [fCommon, Cmean, Csem, Ntr] = coherency_trials(Lcells, Rcells, Fs, stateTag)
keep = ~cellfun(@isempty,Lcells) & ~cellfun(@isempty,Rcells);
Lcells=Lcells(keep); Rcells=Rcells(keep);
if isempty(Lcells), [fCommon,Cmean,Csem,Ntr]=deal([],[],[],0); return; end
params.Fs=Fs; params.pad=1; params.trialave=0; params.err=0;
switch lower(stateTag)
    case 'rest', params.tapers=[1,1]; params.fpass=[0,1];
    case 'nrem', params.tapers=[3,5]; params.fpass=[0,1];
    case 'rem',  params.tapers=[5,9]; params.fpass=[0,1];
    otherwise,   params.tapers=[3,5]; params.fpass=[0,1];
end
allF = {}; allC = {};
for i=1:min(numel(Lcells),numel(Rcells))
    a=Lcells{i}; b=Rcells{i};
    if isempty(a)||isempty(b)||any(isnan(a))||any(isnan(b)), continue; end
    m = min(numel(a),numel(b)); if m<2, continue; end
    a = detrend(a(1:m),'constant'); b = detrend(b(1:m),'constant');
    [C,~,~,~,~,f] = coherencyc(a(:),b(:),params);
    allF{end+1}=f(:)'; allC{end+1}=C(:)'; %#ok<AGROW>
end
Ntr = numel(allC); if Ntr==0, [fCommon,Cmean,Csem,Ntr]=deal([],[],[],0); return; end
[~,ix]=max(cellfun(@numel,allF)); fCommon=allF{ix};
Cstack = nan(Ntr,numel(fCommon));
for t=1:Ntr
    f_t=allF{t}; C_t=allC{t};
    lo=max(min(f_t),min(fCommon)); hi=min(max(f_t),max(fCommon));
    mask=(fCommon>=lo)&(fCommon<=hi);
    if any(mask), Cstack(t,mask)=interp1(f_t,C_t,fCommon(mask),'linear'); end
end
validCols = sum(~isnan(Cstack),1)>=1;
fCommon=fCommon(validCols); Cstack=Cstack(:,validCols);
Cmean = nanmean(Cstack,1);
nPerF = sum(~isnan(Cstack),1);
Csem  = nanstd(Cstack,[],1) ./ sqrt(max(nPerF,1));
end

function [Lc,Ld,Rc,Rd]=align_counts(Lc,Ld,Rc,Rd)
n=min(numel(Lc),numel(Rc)); Lc=Lc(1:n); Rc=Rc(1:n);
Ld=Ld(1:min(numel(Ld),n)); if numel(Ld)<n, Ld(end+1:n)=NaN; end
Rd=Rd(1:min(numel(Rd),n)); if numel(Rd)<n, Rd(end+1:n)=NaN; end
end

function [cells,durs]=get_rest_meanCBV(RestData, grp, sig)
switch grp
    case 'CBV'
        [c1,d1]=safe_rest(RestData,'CBV','P_NE');
        [c2,d2]=safe_rest(RestData,'CBV','P_ACh');
        [cells,durs]=mean_pair_rest(c1,d1,c2,d2);
    otherwise
        [cells,durs]=safe_rest(RestData,grp,sig);
end
end

function out=get_sleep_meanCBV(StateStruct, grp, sig)
switch grp
    case 'CBV'
        c1=safe_sleep(StateStruct,'CBV','P_NE');
        c2=safe_sleep(StateStruct,'CBV','P_ACh');
        out=mean_pair_sleep(c1,c2);
    otherwise
        out=safe_sleep(StateStruct,grp,sig);
end
end

function [cells,durs]=safe_rest(RestData,grp,sig)
cells={}; durs=[]; try, S=RestData.(grp).(sig); [cells,durs]=deal(S.data,S.durations); catch, end
end

function cells=safe_sleep(StateStruct,grp,sig)
cells={}; try, cells=StateStruct.data.(grp).(sig); catch, end
end

function [cells,durs]=mean_pair_rest(c1,d1,c2,d2)
n=max(numel(c1),numel(c2)); cells=cell(n,1); durs=nan(n,1);
for i=1:n
    a=iff(i<=numel(c1),c1{i},[]); b=iff(i<=numel(c2),c2{i},[]);
    if ~isempty(a)&&~isempty(b)
        m=min(numel(a),numel(b)); if m>=1, cells{i}=0.5*(a(1:m)+b(1:m)); else, cells{i}=[]; end
        durs(i)=min(iff(i<=numel(d1),d1(i),NaN), iff(i<=numel(d2),d2(i),NaN));
    elseif ~isempty(a)
        cells{i}=a; durs=iif(i<=numel(d1),d1(i),NaN);
    elseif ~isempty(b)
        cells{i}=b; durs=iif(i<=numel(d2),d2(i),NaN);
    else
        cells{i}=[]; durs(i)=NaN;
    end
end
keep=~cellfun(@isempty,cells); cells=cells(keep); durs=durs(keep);
end

function out=mean_pair_sleep(c1,c2)
n=max(numel(c1),numel(c2)); out=cell(n,1);
for i=1:n
    a=iff(i<=numel(c1),c1{i},[]); b=iff(i<=numel(c2),c2{i},[]);
    if isempty(a)&&isempty(b), out{i}=[]; continue; end
    if isempty(a), out{i}=b; continue; end
    if isempty(b), out{i}=a; continue; end
    m=min(numel(a),numel(b)); out{i}=0.5*(a(1:m)+b(1:m));
end
out=out(~cellfun(@isempty,out));
end

function y=iff(c,a,b); if c, y=a; else, y=b; end, end
function y=iif(c,a,b); if c, y=a; else, y=b; end, end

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
