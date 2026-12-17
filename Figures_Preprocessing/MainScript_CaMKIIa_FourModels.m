function MainScript_CaMKIIa_FourModels(O)
if nargin<1,O=Preprocessing_Config();end
[O,out,done]=Preprocessing_Setup(O,4);if done,return;end
% Native FiberData comparison, using the final GFP population coefficients.
% No changes to source data. Signal Processing Toolbox required.
root=O.camRoot; rebuild=strcmp(O.mode,'raw');
fc = .5; trimSec = 270; fitFs = 30;
examples = {'NEACh077','260310_12_36_44','RH','Stim',[15 25]; ...
            'NEACh077','260310_15_54_27','RH','Sleep',[27 37]};
if ~isfolder(out), mkdir(out); end
cache=fullfile(out,'Cache'); figs=fullfile(out,'Figures');
if ~isfolder(cache), mkdir(cache); end
if ~isfolder(figs), mkdir(figs); end
coefPath=fullfile(O.outputRoot,O.folders{3},'PopulationCoefficients.csv');
if ~isfile(coefPath),coefPath=fullfile(fileparts(mfilename('fullpath')),'Helpers','GFP_PopulationCoefficients.csv');end
coef=readtable(coefPath,'TextType','string');
if ~rebuild,Preprocessing_Import(fullfile(O.legacyRoot,'CaMKIIa_FourModel_Comparison','Cache'),cache,{'NEACh077_260310_12_36_44_RH.mat','NEACh077_260310_15_54_27_RH.mat'});end
audit={}; metrics={}; coefficients={};
for k=1:size(examples,1)
    mouse=examples{k,1}; stamp=examples{k,2}; hemi=examples{k,3}; role=examples{k,4}; zoom=examples{k,5};
    stem=[mouse '_' stamp]; key=[stem '_' hemi]; cacheFile=fullfile(cache,[key '.mat']);
    try
        needBuild=rebuild || (~isfile(cacheFile) && strcmp(O.mode,'auto'));
        if isfile(cacheFile) && ~needBuild
            Q=load(cacheFile,'b'); target=coef(coef.HeldOut=="ALL" & coef.Hemisphere==string(hemi),:);
            same=height(target)==1 && max(abs(Q.b{1,{'Hist100','Slow','Fast','SF405'}}-target{1,{'Hist100','Slow','Fast','SF405'}}))<1e-12;
            if ~same,assert(strcmp(O.mode,'auto'),'Cached coefficients differ; use raw or auto');needBuild=true;end
        end
        if needBuild
            f=dir(fullfile(root,mouse,'CombinedImaging','**',[stem '_FiberData.mat']));
            if isempty(f), f=dir(fullfile(root,mouse,'**',[stem '_FiberData.mat'])); end
            assert(numel(f)==1,'Expected exactly one FiberData file; found %d',numel(f));
            source=fullfile(f.folder,f.name); S=load(source,'FiberData'); F=S.FiberData; clear S
            Fs=double(F.params.DataFs); assert(isscalar(Fs)&&isfinite(Fs)&&Fs>100,'Expected native sampling rate');
            tag='ACh'; if strcmp(hemi,'RH'), tag='NE'; end
            A=F.(tag).expC_p; B=F.(tag).dFF0_p;
            Y=double([A.F465(:) A.F560(:) A.F405(:) B.F465(:)]);
            n=size(F.RawData.(['Raw_' hemi]),1);
            assert(size(Y,1)==n && numel(B.F560)==n && isequaln(A.F560(:),B.F560(:)),'Native length or CBV mismatch');
            ix=(floor(trimSec*Fs)+1):(n-floor(trimSec*Fs));
            assert(numel(ix)>60*Fs,'Insufficient trimmed data'); Y=Y(ix,:);
            assert(all(isfinite(Y(:)))&&all(std(Y(:,1:3),0,1)>0),'Nonfinite or constant optical signals');
            edge=min(size(Y,1),round(2*Fs)); assert(all(any(diff(Y(1:edge,1:3)),1))&&all(any(diff(Y(end-edge+1:end,1:3)),1)),'Unexpected endpoint padding');
            clear F A B
            b=coef(coef.HeldOut=="ALL" & coef.Hemisphere==string(hemi),:); assert(height(b)==1,'Missing GFP population coefficients');
            % Same equations and processing order as GFP four-model comparison.
            y=Y(:,1); x=Y(:,2); iso=Y(:,3);
            w=max(3,round(Fs)); w=w+mod(w+1,2); slow=movmedian(x,w); fast=x-slow;
            L=lp(Y(:,1:3),Fs,1); V=rs(L,Fs,fitFs); V=V(31:end-30,:);
            assert(rank([ones(size(V,1),1) V(:,3)])==2,'405 predictor rank deficient');
            bi=[ones(size(V,1),1) V(:,3)]\V(:,1);
            drew=range(L(:,1))*b.Hist100*rescale(L(:,2),0,1);
            joint=b.Slow*(slow-mean(slow))+b.Fast*(fast-mean(fast))+b.SF405*(iso-mean(iso));
            Z=[y Y(:,4) L(:,1)-drew y-(bi(1)+bi(2)*iso) y-joint];
            assert(all(isfinite(Z(:)))&&abs(mean(Z(:,5))-mean(y))<1e-8,'Invalid correction');
            [state,stim,annotationStatus]=annotations(f.folder,stem,hemi,Fs,size(Y,1),trimSec);
            save(cacheFile,'Y','Z','Fs','state','stim','annotationStatus','source','b','bi','-v7.3');
        else
            C=load(cacheFile); Y=C.Y; Z=C.Z; Fs=C.Fs; state=C.state; stim=C.stim; annotationStatus=C.annotationStatus; source=C.source; b=C.b; bi=C.bi; clear C
        end
        % Matched bandwidth metrics are descriptive, not validation of neural preservation.
        M=Z; M(:,[1 2 4 5])=lp(Z(:,[1 2 4 5]),Fs,1); refs=lp(Y(:,2:3),Fs,1);
        for m=1:5
            metrics(end+1,:)={mouse,stamp,hemi,role,m-1,std(Z(:,m)),std(M(:,m)),corr(M(:,m),refs(:,1)),corr(M(:,m),refs(:,2)),mean(M(:,m))}; %#ok<AGROW>
        end
        coefficients(end+1,:)={mouse,stamp,hemi,b.NTrainingMice,b.Hist100,b.Slow,b.Fast,b.SF405,bi(1),bi(2)}; %#ok<AGROW>
        % Generate full and zoom from the same filtered recording (no edge artifacts at zoom boundaries).
        [P,actual]=rs(lp([Z Y(:,2)],Fs,fc),Fs,10); t=(0:size(P,1)-1)'/actual/60;
        for view=1:2
            keep=true(size(t)); suffix='Full';
            if view==2, keep=t>=zoom(1)&t<zoom(2); suffix='Zoom'; end
            assert(nnz(keep)>1,'Empty display window');
            plotComparison(t(keep),P(keep,:),state,stim,role,fullfile(figs,[key '_' role '_' suffix]));
        end
        audit(end+1,:)={mouse,stamp,hemi,role,'PASS',source,annotationStatus}; %#ok<AGROW>
        fprintf('Completed %s | %s\n',key,annotationStatus);
        clear Y Z M refs P L V slow fast joint
    catch ME
        audit(end+1,:)={mouse,stamp,hemi,role,'FAIL','',ME.message}; %#ok<AGROW>
        fprintf(2,'Failed %s: %s\n',key,ME.message);
    end
end
writetable(cell2table(audit,'VariableNames',{'Mouse','Recording','Hemisphere','Role','Status','Source','Detail'}),fullfile(out,'SourceAudit.csv'));
if ~isempty(metrics), writetable(cell2table(metrics,'VariableNames',{'Mouse','Recording','Hemisphere','Role','Model','NativeSD','MatchedSD','R_CBV','R_405','MatchedMean'}),fullfile(out,'MethodComparison.csv')); end
if ~isempty(coefficients), writetable(cell2table(coefficients,'VariableNames',{'Mouse','Recording','Hemisphere','TrainingMice','HistogramSlope','JointSlow','JointFast','Joint405','IsoIntercept','IsoSlope'}),fullfile(out,'AppliedCoefficients.csv')); end
assert(all(strcmp(audit(:,5),'PASS')),'Some CaMKIIa recordings failed; inspect SourceAudit.csv');
fprintf('Output: %s\n',out);
end

function [state,stim,status]=annotations(folder,stem,hemi,Fs,n,trimSec)
state=zeros(0,3); stim=zeros(0,3); status='Annotations unavailable';
try
    S=load(fullfile(folder,[stem '_ProcData.mat']),'ProcData'); P=S.ProcData;
    notes=P.notes; raw=fullfile(folder,[stem '_RawData.mat']);
    if isfile(raw), Q=load(raw,'RawData'); notes=Q.RawData.notes; clear Q; end
    assert(notes.trimTime==trimSec && abs(notes.trialDuration_sec-n/Fs)<9,'Annotation trim or duration mismatch');
    % Match GFP annotation mapping. Do not silently substitute unmapped clock.
    assert(isfield(notes,'driftCorrection')&&isfield(notes.driftCorrection,'enabled'),'Missing drift metadata');
    map=@(t)t;
    if notes.driftCorrection.enabled
        d=notes.driftCorrection.dtModel; ta=double(d.tA(:)); dt=double(d.dt_full(:));
        assert(numel(ta)==numel(dt)&&all(diff(ta)>0)&&all(isfinite(dt)),'Invalid drift model');
        map=@(t)t+interp1(ta,dt,min(max(t,ta(1)),ta(end)),'linear');
    end
    if isfield(P,'sleep')&&isfield(P.sleep,'logicals')&&isfield(P.sleep.logicals,'Manual')
        M=P.sleep.logicals.Manual; A=[logical(M.awakeLogical(:)) logical(M.nremLogical(:)) logical(M.remLogical(:))];
        assert(abs(size(A,1)*5-n/Fs)<9,'Sleep epoch duration mismatch');
        [i,j]=find(A & (sum(A,2)==1)); state=[map((i-1)*5),map(i*5),j];
    end
    if isfield(P.data,'stimulations')
        st=P.data.stimulations; fields={'RPadSol','LPadSol','AudSol'};
        if strcmp(hemi,'RH'), fields={'LPadSol','RPadSol','AudSol'}; end
        for j=1:3
            if ~isfield(st,fields{j}), continue; end
            e=st.(fields{j}); assert(isnumeric(e)&&isvector(e)||isempty(e),'Unexpected stimulation format');
            e=double(e(:)); e=e(isfinite(e)&e>=0&e<=n/Fs);
            stim=[stim;map(e),map(e+1),repmat(j,numel(e),1)]; %#ok<AGROW>
        end
    end
    status=sprintf('Mapped: %d valid sleep epochs; %d stimulation markers',size(state,1),size(stim,1));
catch ME
    state=zeros(0,3); stim=zeros(0,3); status=['Annotations omitted: ' ME.message];
end
end

function plotComparison(t,P,state,stim,role,base)
% Letter portrait; retain editable visible figures; solid lines exclusively.
gcamp=[.53 .30 .62]; cbv=[.635 .078 .184]; before=[.65 .65 .65];
colors=[0 .447 .741;.85 .325 .098;.494 .184 .556;0 .545 .545];
names={'Slow-fast CBV regression','Histogram-based CBV regression','405-nm reference regression','Joint slow-fast CBV + 405'};
short={'Slow-fast CBV','Histogram CBV','405 reference','Joint slow-fast + 405'};
f=figure('Visible','on','Color','w','Renderer','painters','Units','inches','Position',[.3 .3 8.5 11], ...
    'PaperUnits','inches','PaperSize',[8.5 11],'PaperPosition',[0 0 8.5 11],'PaperPositionMode','manual','PaperOrientation','portrait','InvertHardcopy','off');
tl=tiledlayout(f,4,2,'TileSpacing','compact','Padding','compact');
lim=sym(P(:,1:5)); xl=sym(P(:,6));
a=nexttile(tl,[1 2]); yyaxis(a,'left'); h1=plot(a,t,P(:,1),'-','Color',gcamp,'LineWidth',.7); ylim(a,lim); ylabel(a,'GCaMP \DeltaF/F (%)'); a.YAxis(1).Color=gcamp;
yyaxis(a,'right'); h2=plot(a,t,P(:,6),'-','Color',cbv,'LineWidth',.7); ylim(a,xl); ylabel(a,'CBV \DeltaF/F (%)'); a.YAxis(2).Color=cbv;
formatAx(a,t); title(a,'A. GCaMP and CBV before correction'); legend(a,[h1 h2],{'GCaMP','CBV'},'Location','best','Box','off'); bars(a,state,stim);
for m=1:4
    a=nexttile(tl); hold(a,'on'); h1=plot(a,t,P(:,1),'-','Color',before,'LineWidth',.6); h2=plot(a,t,P(:,m+1),'-','Color',gcamp,'LineWidth',.7);
    ylim(a,lim); formatAx(a,t); ylabel(a,'GCaMP \DeltaF/F (%)'); title(a,[char(65+m) '. ' names{m}],'FontSize',9); legend(a,[h1 h2],{'Before','After'},'Location','best','Box','off','FontSize',7);
end
a=nexttile(tl,[1 2]); hold(a,'on'); h=gobjects(1,4);
for m=1:4, h(m)=plot(a,t,P(:,m+1),'-','Color',colors(m,:),'LineWidth',.75); end
ylim(a,lim); formatAx(a,t); ylabel(a,'GCaMP \DeltaF/F (%)'); title(a,'F. Comparison of corrected GCaMP signals'); legend(a,h,short,'Location','southoutside','NumColumns',2,'Box','off','FontSize',8);
if strcmp(role,'Sleep'), title(tl,'CaMKIIa-GCaMP7s | Sleep'); else, title(tl,'CaMKIIa-GCaMP7s | Stimulation'); end
drawnow; print(f,[base '.pdf'],'-dpdf','-painters'); savefig(f,[base '.fig']);
end
function bars(a,state,stim)
yyaxis(a,'left'); hold(a,'on'); yl=ylim(a); x=xlim(a); dy=diff(yl);
cc={[0 64 64;0 174 239;254 139 0]/255,[176 0 109;36 58 155;45 45 45]/255}; lists={state,stim};
for j=1:2
    S=lists{j}; lo=yl(2)-j*.05*dy; hi=lo+.04*dy;
    for k=1:size(S,1)
        u=max(x(1),S(k,1)/60); v=min(x(2),S(k,2)/60); if v<=u, continue; end
        if j==1, patch(a,[u v v u],[lo lo hi hi],cc{j}(S(k,3),:),'EdgeColor','none','HandleVisibility','off');
        else, plot(a,[u u],[lo hi],'-','Color',cc{j}(S(k,3),:),'LineWidth',1.2,'HandleVisibility','off'); end
    end
end
ylim(a,yl); xlim(a,x);
end
function formatAx(a,t)
set(a,'Box','off','FontName','Arial','FontSize',9,'TickDir','out'); xlabel(a,'Time (min)'); xlim(a,[t(1) t(end)]);
end
function lim=sym(X)
v=max(eps,1.05*max(abs(X(:)))); lim=[-v v];
end
function Y=lp(X,Fs,fc)
[z,p,k]=butter(3,fc/(Fs/2),'low'); [s,g]=zp2sos(z,p,k);
Y=filtfilt(s,g,double(X));
end
function [Y,actualFs]=rs(X,Fs,target)
% Bounded rational approximation avoids enormous polyphase filters.
[p,q]=rat(target/Fs,1e-7); actualFs=Fs*p/q;
% Reflection reduces endpoint transients; trim using the same sample clock.
n=size(X,1); pad=min(n-1,ceil(3*Fs));
% Align pad to denominator for an exact integer output offset if possible.
pad=floor(pad/q)*q;
if pad>0
    U=resample([X(pad+1:-1:2,:);X;X(end-1:-1:end-pad,:)],p,q);
    start=pad*p/q+1; Y=U(start:start+ceil(n*p/q)-1,:);
else
    Y=resample(X,p,q);
end
end
