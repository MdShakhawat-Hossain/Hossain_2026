function MainScript_Normalization_Comparison(O)
if nargin<1,O=Preprocessing_Config();end
[O,base,done]=Preprocessing_Setup(O,5);if done,return;end
% Sleep-only, raw F465 -> baseline subtraction -> percent -> z-score.
% Replays SP_ValidateOriginalDecay.m native processing. Source files read only.
C.out=base;
C.rebuild=strcmp(O.mode,'raw'); % reuse verified native replay cache; true only if cache missing
C.trimSec=270; C.frontSec=15; C.FsAnalysis=30; C.bandwidths=1; % retain 1 Hz as shown in the latest figures
C.tracePercentiles=[0.5 99.5]; % display limits only, rows D-I
C.tracePadding=0.10;
C.tolerance=1e-5; % native RMS percentage-point agreement with saved expC_p
C.voltageUnit='mV'; % convention of prior photobleaching figures; verify hardware scaling
C.examples={ ...
 O.autoRoot,'NEACh013','240205_12_13_18','RH','Autofluorescence',[14 24]; ...
 O.gfpRoot,'NEACh088','260720_15_00_48','LH','GFP',[25 35]; ...
 O.camRoot,'NEACh077','260310_15_54_27','RH','CaMKIIa-GCaMP7s',[27 37]};
C.colors=[.35 .35 .35;0 .447 .741;.53 .30 .62];
C.sleepColors=[0 64 64;0 174 239;254 139 0]/255;
cache=fullfile(C.out,'Cache'); out=C.out; figs=fullfile(out,'Figures');
if ~C.rebuild,Preprocessing_Import(fullfile(O.legacyRoot,'Normalization_Comparison','Cache'),cache,{'NEACh013_240205_12_13_18_RH.mat','NEACh088_260720_15_00_48_LH.mat','NEACh077_260310_15_54_27_RH.mat'});end
if ~isfolder(cache),mkdir(cache);end
if ~isfolder(out),mkdir(out);end
D=cell(3,1); audit=cell(3,8);
for k=1:3
 e=C.examples(k,:); key=strjoin(e(2:4),'_'); path=fullfile(cache,[key '.mat']);
 needBuild=C.rebuild || (~isfile(path) && strcmp(O.mode,'auto'));
 if needBuild
  source=findSource(e{1},[e{2} '_' e{3} '_FiberData.mat']);
  R=buildRecord(C,e,source);
 else
  assert(isfile(path),'Missing cache: %s. Set C.rebuild=true to reconstruct.',path);
  Q=load(path,'R'); R=Q.R;
 end
 assert(strcmp(R.key,key)&&R.Fs==C.FsAnalysis&&R.trimSec==C.trimSec&&R.frontSec==C.frontSec,'Cache configuration mismatch');
 assert(strcmp(R.verification,'VERIFIED')&&R.rms<=C.tolerance,'Native replay not verified: %s',key);
 assert(size(R.X,2)==5&&size(R.X,1)==numel(R.t)&&numel(R.state)==numel(R.t)&&all(isfinite(R.X(:))),'Invalid cache: %s',key);
 assert(all(arrayfun(@(j)any(R.state==j),1:3)),'Missing scored state: %s',key);
 R.zoom=e{6}; D{k}=R;
 if needBuild,save(path,'R','-v7.3');end
 audit(k,:)={key,R.group,R.source,R.procSource,R.rms,R.maxError,R.verification,R.annotationStatus};
end
writetable(cell2table(audit,'VariableNames',{'Recording','Group','FiberSource','ProcSource','ReplayRMS_pp','ReplayMax_pp','ReplayStatus','SleepStatus'}),fullfile(out,'SourceAudit.csv'));
metrics=cell(0,13); states=cell(0,9); limitsAudit=cell(0,9);
for hz=C.bandwidths
 S=D; tag=sprintf('%gHz',hz); tag=strrep(tag,'.','p');
 for k=1:3
  R=D{k}; X=R.X;
  % 5 Hz: retain original verified replay on common 30-Hz grid.
  % Below 5 Hz: additional low-pass of delta and percent, then recompute Z.
  % Filter percent directly, not the previously standardized trace.
  if hz<5,X(:,3:4)=lp(X(:,3:4),R.Fs,hz);end
  p=X(:,4); assert(std(p)>0,'Constant fluorescence');
  X(:,5)=(p-mean(p))/std(p); R.X=X;R.display=X;S{k}=R;
  z=X(:,5);
  metrics(end+1,:)={R.key,R.group,hz,R.Fs,numel(p),mean(X(:,1)),mean(X(:,2)),std(X(:,3)),mean(p),std(p),std(z),1/std(p),max(abs(z-(p-mean(p))/std(p)))};
  for j=1:3
   names={'Awake','NREM','REM'}; mask=R.state==j; awake=R.state==1;
   states(end+1,:)={R.key,R.group,hz,names{j},nnz(mask)/R.Fs/60,mean(p(mask)),mean(z(mask)),mean(p(mask))-mean(p(awake)),mean(z(mask))-mean(z(awake))};
  end
 end
 % Common row limits across the three groups, separately for full and zoom.
 % Only rows D-I use robust display limits; raw and Z retain original limits.
 [Lfull,Afull]=traceLimits(C,S,false,hz);
 [Lzoom,Azoom]=traceLimits(C,S,true,hz);
 limitsAudit=[limitsAudit;Afull;Azoom];
 C.label=sprintf('%g Hz analysis bandwidth',hz);
 traceFigure(C,S,Lfull,false,fullfile(figs,[tag '_Fig1_Full']));
 traceFigure(C,S,Lzoom,true,fullfile(figs,[tag '_Fig1_Zoom']));
 quantFigure(C,S,fullfile(figs,[tag '_Fig2_Normalization']));
end
writetable(cell2table(metrics,'VariableNames',{'Recording','Group','BandwidthHz','AnalysisFs','N','MeanRawSampled','MeanBaseline','SD_DeltaF','MeanPercent','SD_Percent_OneZUnit','SD_Z','ZPerPercentagePoint','MaxAffineError'}),fullfile(out,'NormalizationMetrics.csv'));
writetable(cell2table(states,'VariableNames',{'Recording','Group','BandwidthHz','State','Minutes','MeanPercent','MeanZ','PercentMinusAwake','ZMinusAwake'}),fullfile(out,'SleepStateSummary.csv'));
writetable(cell2table(limitsAudit,'VariableNames',{'BandwidthHz','View','Recording','Signal','DataLower','DataUpper','NDisplayedSamples','NOutsideDataLimits','PercentOutsideDataLimits'}),fullfile(out,'TraceAxisAudit.csv'));
fprintf('\nComplete: %s\n',out);
end

function source=findSource(root,name)
 assert(isfolder(root),'Source root not found: %s',root);
 f=dir(fullfile(root,'**',name));
 assert(numel(f)==1,'Expected exactly one %s under %s; found %d',name,root,numel(f));
 source=fullfile(f.folder,f.name);
end

function R=buildRecord(C,e,source)
 S=load(source,'FiberData'); F=S.FiberData;clear S
 Fs=double(F.params.DataFs); assert(isscalar(Fs)&&isfinite(Fs)&&Fs>60,'Invalid native sampling rate');
 tag='ACh';if strcmp(e{4},'RH'),tag='NE';end
 rawMatrix=F.RawData.(['Raw_' e{4}]);
 assert(isnumeric(rawMatrix)&&size(rawMatrix,2)>=3,'Unexpected raw matrix; expected native samples x optical channels');
 raw=double(rawMatrix(:,2));clear rawMatrix
 n=numel(raw);assert(all(isfinite(raw)),'Raw F465 contains nonfinite values');
 assert(abs(n/Fs/60-61)<.25,'Expected full 61-minute native recording, found %.3f min; inspect before changing trim',n/Fs/60);
 saved=[]; if isfield(F,tag)&&isfield(F.(tag),'expC_p')&&isfield(F.(tag).expC_p,'F465'),saved=double(F.(tag).expC_p.F465(:));end
 clear F
 q=round(C.frontSec*Fs); h=floor(C.trimSec*Fs); ix=(h+1):(n-h); assert(2*q<n&&numel(ix)>Fs*60,'Invalid trim/replacement');
 prepared=raw; if q>0,prepared(1:q)=prepared(q+1:2*q);end
 win=max(11,2*floor(.05*Fs/2)+1);
 [prepared,mask]=filloutliers(prepared,'clip','movmedian',win,'SamplePoints',(1:n)'/Fs,'ThresholdFactor',10);
 nClipped=nnz(mask);clear mask
 filtered=lp(prepared(ix),Fs,5);clear prepared
 baseline=lp(filtered,Fs,.001);
 assert(all(isfinite(baseline))&&all(baseline>0),'Invalid/nonpositive fluorescence baseline');
 delta=filtered-baseline; percent=100*delta./baseline;
 rmsErr=NaN;maxErr=NaN;verification='UNVERIFIED: saved expC_p unavailable or incompatible length';
 if numel(saved)==n, saved=saved(ix);end
 if numel(saved)==numel(ix)&&all(isfinite(saved))
  err=percent-saved;rmsErr=sqrt(mean(err.^2));maxErr=max(abs(err));clear err
  if rmsErr<=C.tolerance,verification='VERIFIED';else,verification='UNVERIFIED: replay differs from saved expC_p';end
 end
 clear saved
 % Common 30-Hz grid. The original 5-Hz low-pass precedes the slow
 % baseline subtraction and division; interpolate the already band-limited
 % delta and baseline on the common grid, preserving the exact ratio.
 t=(0:floor((numel(ix)-1)*C.FsAnalysis/Fs))'/C.FsAnalysis;
 nativeT=(0:numel(ix)-1)'/Fs;
 B=interp1(nativeT,baseline,t,'linear'); D=interp1(nativeT,delta,t,'linear');
 P=100*D./B; X=[B D P];
 raw30=raw(ix(1)+round(t*Fs)); raw30=raw30(:);
 assert(all(isfinite(P))&&std(P)>0,'Invalid percentage signal');
 Z=(P-mean(P))/std(P);
 R.X=[raw30 X Z];R.t=t;R.Fs=C.FsAnalysis;R.nativeFs=Fs;R.rawN=n;R.nativeN=numel(ix);R.nClipped=nClipped;
 R.key=strjoin(e(2:4),'_');R.group=e{5};R.zoom=e{6};R.source=source;R.rms=rmsErr;R.maxError=maxErr;R.verification=verification;R.trimSec=C.trimSec;R.frontSec=C.frontSec;
 [R.state,R.annotationStatus,R.procSource]=sleepStates(C,e,source,t,numel(ix)/Fs);
end

function [state,status,proc]=sleepStates(C,e,source,t,duration)
 state=zeros(size(t));proc='';status='UNAVAILABLE';
 try
  stem=strjoin(e(2:3),'_');proc=fullfile(fileparts(source),[stem '_ProcData.mat']);
  if ~isfile(proc),proc=findSource(e{1},[stem '_ProcData.mat']);end
  S=load(proc,'ProcData');P=S.ProcData;notes=P.notes;clear S
  raw=fullfile(fileparts(proc),[stem '_RawData.mat']);
  if isfile(raw),Q=load(raw,'RawData');notes=Q.RawData.notes;clear Q;end
  M=P.sleep.logicals.Manual;A=[logical(M.awakeLogical(:)) logical(M.nremLogical(:)) logical(M.remLogical(:))];
  assert(abs(size(A,1)*5-duration)<9,'Sleep duration differs from retained native duration');
  assert(isfield(notes,'trimTime')&&isscalar(notes.trimTime)&&notes.trimTime==C.trimSec,'Trim metadata mismatch');
  assert(isfield(notes,'driftCorrection')&&isfield(notes.driftCorrection,'enabled'),'Missing drift mapping metadata');
  edges=(0:size(A,1))'*5;
  if notes.driftCorrection.enabled
   d=notes.driftCorrection.dtModel;ta=double(d.tA(:));dt=double(d.dt_full(:));
   assert(numel(ta)==numel(dt)&&numel(ta)>1&&all(diff(ta)>0)&&all(isfinite(dt)),'Invalid drift mapping');
   edges=edges+interp1(ta,dt,min(max(edges,ta(1)),ta(end)),'linear');
  end
  assert(all(diff(edges)>0),'Nonmonotonic sleep mapping');
  for j=1:3
   ii=find(A(:,j)&sum(A,2)==1);
   for k=1:numel(ii)
    u=ii(k);state(t>=edges(u)&t<edges(u+1))=j;
   end
  end
  status=sprintf('Mapped using prior native-clock convention; %d valid epochs',nnz(sum(A,2)==1));
 catch ME
  status=['OMITTED: ' ME.message];
 end
end

function Y=lp(X,Fs,fc)
 [z,p,k]=butter(3,fc/(Fs/2),'low');[s,g]=zp2sos(z,p,k);Y=filtfilt(s,g,double(X));
end

function [L,A]=traceLimits(C,S,zoom,hz)
 L=zeros(4,2); A=cell(0,9); cols=[1 3 4 5];
 view='Full'; if zoom,view='Zoom';end
 for r=1:4
  v=[]; pieces=cell(3,1);
  for j=1:3
   R=S{j}; keep=true(size(R.t));
   % Preserve the original full-recording scale for raw and Z rows.
   if zoom && any(r==[2 3]),keep=R.t/60>=R.zoom(1)&R.t/60<R.zoom(2);end
   pieces{j}=R.X(keep,cols(r));v=[v;pieces{j}];
   if r==1,v=[v;R.X(keep,2)];end
  end
  lo=min(v);hi=max(v);
  if any(r==[2 3])
   % Pool all three traces; one identical symmetric data scale per row.
   q=prctile(v,C.tracePercentiles);
   m=max(abs(q));m=max(1,ceil(m*(1+C.tracePadding)));
   lo=-m;hi=m;
   % Extra space above the data range for the sleep-state strip.
   L(r,:)=[lo hi+.08*(hi-lo)];
   signal='DeltaF_mV';if r==3,signal='Percent';end
   for j=1:3
    x=pieces{j}; n=nnz(x<lo|x>hi);
    A(end+1,:)={hz,view,S{j}.key,signal,lo,hi,numel(x),n,100*n/numel(x)};
   end
  else
   if r==4,m=max(abs([lo hi]));lo=-m;hi=m;end
   d=max(hi-lo,eps);L(r,:)=[lo-.05*d hi+.14*d];
  end
 end
end

function traceFigure(C,S,L,zoom,base)
 f=newFig;tl=tiledlayout(f,4,3,'TileSpacing','compact','Padding','compact');cols=[1 3 4 5];
 labs={['Raw F465 (' C.voltageUnit ')'],['\DeltaF (' C.voltageUnit ')'],'\DeltaF/F_0 (%)','Z-score'};
 for r=1:4
  for j=1:3
   R=S{j};ax=nexttile(tl);hold(ax,'on');t=R.t/60;keep=true(size(t));
   if zoom,keep=t>=R.zoom(1)&t<R.zoom(2);end
   tt=t(keep);x=R.display(keep,cols(r));
   step=1; % same samples used in trace and quantitative analysis
   ii=1:step:numel(tt);plot(ax,tt(ii),x(ii),'-','Color',C.colors(j,:),'LineWidth',.65);
   if r==1,b=R.display(keep,2);plot(ax,tt(ii),b(ii),'k-','LineWidth',1);end
   xlim(ax,[tt(1) tt(end)]);ylim(ax,L(r,:));
   if r>1,title(ax,char(64+(r-1)*3+j),'FontSize',8);end
   if r==1,title(ax,{[char(64+j) '. ' R.group],R.key},'Interpreter','none','FontSize',8);end
   ylabel(ax,labs{r});if r==4,xlabel(ax,'Time (min)');end
   bars(ax,tt,R.state(keep),C.sleepColors);style(ax);
  end
 end
 note=verificationNote(S);title(tl,{['Raw fluorescence to normalization | ' C.label],note},'FontSize',10,'Interpreter','none');
 finish(f,base);
end

function quantFigure(C,S,base)
 f=newFig;tl=tiledlayout(f,4,2,'TileSpacing','compact','Padding','compact');names={'Autofluorescence','GFP','CaMKIIa'};
 a=nexttile(tl);hold(a,'on');h=gobjects(1,3);
 for j=1:3
  R=S{j};p=R.X(:,4);z=R.X(:,5);ii=unique([round(linspace(1,numel(p),min(1800,numel(p))))';find(p==min(p),1);find(p==max(p),1)]);
  % Opaque small markers preserve vector PDF; no connecting lines.
  h(j)=scatter(a,p(ii),z(ii),5,C.colors(j,:),'filled');
 end
 xlabel(a,'\DeltaF/F_0 (%)');ylabel(a,'Z-score');title(a,'A. Direct normalization relationship');lg=legend(a,h,names,'Box','off','Location','northwest','FontSize',7);if isprop(lg,'ItemTokenSize'),lg.ItemTokenSize=[10 8];end;style(a);axis(a,'square');
 a=nexttile(tl);hold(a,'on');for j=1:3,bar(a,j,1/std(S{j}.X(:,4)),.6,'FaceColor',C.colors(j,:),'EdgeColor','none');end
 xticks(a,1:3);xticklabels(a,{'Auto','GFP','CaMKIIa'});ylabel(a,'Z per percentage point');title(a,'B. Normalization scaling factor');style(a);axis(a,'square');
 for col=4:5
  a=nexttile(tl);hold(a,'on');mn=Inf;mx=-Inf;
  for j=1:3,mn=min(mn,min(S{j}.X(:,col)));mx=max(mx,max(S{j}.X(:,col)));end
  edges=linspace(mn,mx,121);centers=(edges(1:end-1)+edges(2:end))/2;
  for j=1:3,y=histcounts(S{j}.X(:,col),edges,'Normalization','pdf');plot(a,centers,y,'-','Color',C.colors(j,:),'LineWidth',1.2);end
  if col==4,xlabel(a,'\DeltaF/F_0 (%)');title(a,'C. Percentage distribution');else,xlabel(a,'Z-score');title(a,'D. Z-score distribution');end
  ylabel(a,'Probability density');style(a);axis(a,'square');
 end
 for col=4:5
  a=nexttile(tl);hold(a,'on');yline(a,0,'-','Color',[.7 .7 .7],'HandleVisibility','off');
  for j=1:3
   R=S{j};v=R.X(:,col);m=nan(1,3);if any(R.state==1),for k=1:3,m(k)=mean(v(R.state==k))-mean(v(R.state==1));end,end
   plot(a,1:3,m,'o-','Color',C.colors(j,:),'MarkerFaceColor',C.colors(j,:),'LineWidth',1.1,'MarkerSize',4);
  end
  xlim(a,[.75 3.25]);xticks(a,1:3);xticklabels(a,{'Awake','NREM','REM'});
  if col==4,ylabel(a,'Change from Awake (pp)');title(a,'E. Sleep-state change (%)');else,ylabel(a,'Change from Awake (Z)');title(a,'F. Sleep-state change (Z)');end
  style(a);axis(a,'square');
 end
 for col=3:4
  a=nexttile(tl);hold(a,'on');
  for j=1:3,bar(a,j,std(S{j}.X(:,col)),.6,'FaceColor',C.colors(j,:),'EdgeColor','none');end
  xticks(a,1:3);xticklabels(a,{'Auto','GFP','CaMKIIa'});
  if col==3,ylabel(a,['SD of \DeltaF (' C.voltageUnit ')']);title(a,'G. Voltage variability');else,ylabel(a,'SD of \DeltaF/F_0 (pp)');title(a,'H. Percentage variability');end
  style(a);axis(a,'square');
 end
 title(tl,{['Normalization consequences | ' C.label],verificationNote(S)},'FontSize',10,'Interpreter','none');finish(f,base);
end

function bars(ax,t,state,colors)
 if isempty(t)||~any(state),return;end
 yl=ylim(ax);d=diff(yl);lo=yl(2)-.05*d;hi=yl(2)-.01*d;
 edges=[1;find(diff(state(:))~=0)+1;numel(state)+1];
 for k=1:numel(edges)-1
  i=edges(k);j=edges(k+1)-1;s=state(i);if s==0,continue;end
  u=t(i);v=t(j);if j<numel(t),v=t(j+1);end
  patch(ax,[u v v u],[lo lo hi hi],colors(s,:),'EdgeColor','none','HandleVisibility','off');
 end
 ylim(ax,yl);
end
function s=verificationNote(S)
 if all(cellfun(@(r)strcmp(r.verification,'VERIFIED'),S)),s='Native replay verified against saved decay-corrected signal';else,s='Reconstructed decay correction; see SourceAudit for verification';end
 if any(cellfun(@(r)~any(r.state),S)),s=[s ' | Some sleep annotations unavailable'];end
end
function style(a),set(a,'Box','off','TickDir','out','FontName','Arial','FontSize',8);end
function f=newFig
 f=figure('Visible','on','Color','w','Renderer','painters','Units','inches','Position',[.3 .3 8.5 11],'PaperUnits','inches','PaperSize',[8.5 11],'PaperPosition',[0 0 8.5 11],'PaperPositionMode','manual','PaperOrientation','portrait','InvertHardcopy','off');
end
function finish(f,base),drawnow;print(f,[base '.pdf'],'-dpdf','-painters');savefig(f,[base '.fig']);end
