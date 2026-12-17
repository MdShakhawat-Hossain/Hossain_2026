function MainScript_ClockSynchronization(O)
if nargin<1,O=Preprocessing_Config();end
[O,out,done]=Preprocessing_Setup(O,6);if done,return;end
% Read-only audit of saved NI/TDT synchronization. No source files modified.
C.out=out; C.figDir=fullfile(out,'Figures'); C.cache=fullfile(out,'Cache'); if ~isfolder(C.cache),mkdir(C.cache);end; C.mode=O.mode;
C.candidates = {O.camRoot,'NEACh077','260310_12_36_44'};
% Keep original quantitative validation settings; expand only displayed windows.
C.evalFs=200; C.evalLP=3; C.win=30; C.maxLag=2;
C.showSec=60; C.coarseShowSec=60;
if ~exist(C.out,'dir'), mkdir(C.out); end
A=table; W=table;
for k=1:size(C.candidates,1)
 root=C.candidates{k,1}; animal=C.candidates{k,2}; rec=C.candidates{k,3}; id=[animal '_' rec];
 fprintf('\n%s\n',id);
 try
  path=fullfile(C.cache,[id '_Synchronization.mat']);
  if ~strcmp(C.mode,'raw') && isfile(path)
   Q=load(path); assert(isequal(Q.settings,[C.evalFs C.evalLP C.win C.maxLag C.showSec C.coarseShowSec]),'Clock cache settings differ'); a=Q.a;w=Q.w; plotAudit(Q,id,C);
  else
   assert(~strcmp(C.mode,'cached'),'Missing synchronization cache; run auto or raw first');
   rf=locate(root,animal,rec,'RawData'); ff=locate(root,animal,rec,'FiberData');
   [a,w]=auditOne(rf,ff,id,C);
  end
  if isempty(A), A=a; else, A=[A;a]; end; if isempty(W), W=w; else, W=[W;w]; end; %#ok<AGROW>
 catch ME
  fprintf(2,'%s: %s\n',id,ME.message);
  a=summaryRow(id,"FAILED",string(ME.message),nan(1,12)); if isempty(A), A=a; else, A=[A;a]; end; %#ok<AGROW>
 end
 writetable(A,fullfile(C.out,'SourceAudit.csv'));
 if ~isempty(W), writetable(W,fullfile(C.out,'ValidationWindows.csv')); end
end
assert(~any(string(A.Status)=="FAILED"),'Clock audit failed; inspect SourceAudit.csv');
end
function p=locate(root,animal,rec,suffix)
 name=[animal '_' rec '_' suffix '.mat'];
 preferred=fullfile(root,animal,'CombinedImaging',name);
 if exist(preferred,'file')==2, p=preferred; return; end
 d=dir(fullfile(root,animal,'**',name));
 if isempty(d), error('Missing %s for %s under %s',suffix,rec,root); end
 if numel(d)>1, error('Multiple %s files for %s; specify unique source',suffix,rec); end
 p=fullfile(d.folder,d.name);
end
function [a,w]=auditOne(rf,ff,id,C)
 R=load(rf,'RawData'); F=load(ff,'FiberData'); R=R.RawData; F=F.FiberData;
 n=R.notes; fa=double(n.analogSamplingRate); ft=double(F.params.DataFs);
 tr=double(n.trimTime); dur=double(n.trialDuration_long);
 D=n.driftCorrection; assert(D.enabled,'Saved drift correction not enabled'); M=D.dtModel; K=D.dtwInfo;
 lag=double(n.lag_xcorr_sec); win=double(n.segment_startEndT_sec);
 assert(numel(win)==2 && diff(win)>0,'Invalid saved coarse window');
 force=double(R.data.forceSensor(:)); post=double(R.data.pressureSensor(:));
 native=double(F.pressureSensor(:)); i1=round(tr*ft)+1; i2=min(numel(native),round((dur-tr)*ft));
 assert(i2>=i1,'Invalid native trim'); pre=native(i1:i2);
 assert(numel(pre)==numel(post),'Native trimmed pressure and saved pressure length differ');
 assert(abs(numel(force)/fa-numel(pre)/ft)<0.1,'Trimmed force and pressure durations differ');
 % Saved model replay on native TDT grid (same reflect padding as original).
 t=(0:numel(pre)-1)'/ft; dt=-M.strength*(M.b0_sec+M.b1_sec_per_sec*min(t,(numel(force)-1)/fa));
 pad=min(numel(pre)-1,max(1,round(5*ft))); xp=[flipud(pre(1:pad));pre;flipud(pre(end-pad+1:end))];
 tp=(-pad:numel(pre)+pad-1)'/ft; replay=interp1(tp,xp,min(max(t+dt,tp(1)),tp(end)),'linear');
 replayRMSE=sqrt(mean((replay-post).^2)); replayMax=max(abs(replay-post)); replayTol=1e-8*max(1,max(abs(post)));
 clear replay xp tp t dt
 % Coarse replay: resample only padded manual window, anchored on native grid.
 % This is a local diagnostic, not a bitwise reproduction of whole-record resampling.
 x=double(R.data.forceSensor_long(:));
 [p,q]=rat(fa/ft,1e-9); padSec=2; startNative=max(1,floor((win(1)-padSec)*ft)+1); endNative=min(numel(native),ceil((win(2)+padSec)*ft)+1);
 yy=resample(native(startNative:endNative),p,q); ty=(startNative-1)/ft+(0:numel(yy)-1)'/(ft*p/q);
 ii=max(1,round(win(1)*fa)+1):min(numel(x),round(win(2)*fa)+1); tt=(ii(:)-1)/fa;
 rawNI=x(ii); rawTD=interp1(ty,yy,tt,'linear'); assert(all(isfinite(rawTD)),'Coarse window beyond TDT support');
 prep=n.xcorr_preprocess; xx=rawNI; zz=rawTD;
 if prep.detrendConst, xx=detrend(xx,'constant'); zz=detrend(zz,'constant'); end
 xx=lp(xx,fa,prep.cutoff_Hz,prep.order); zz=lp(zz,fa,prep.cutoff_Hz,prep.order);
 maxLag=round(n.maxLag_sec_xcorr*fa);
 if prep.useCoeffNorm, [r,l]=xcorr(xx,zz,maxLag,'coeff'); else, [r,l]=xcorr(xx,zz,maxLag); end
 if prep.chooseAbsPeak, [~,j]=max(abs(r)); else, [~,j]=max(r); end
 coarseReplay=l(j)/fa; polarity=sign(r(j)); if polarity==0, polarity=1; end
 % Choose a common 60-s display window in the saved trimmed recording.
 % Prefer the overlap with the manual XCorr window. If it is too short,
 % select an active window in the first third using NI only (not improvement).
 duration=min(numel(force)/fa,numel(post)/ft);
 lo=max(0,win(1)-tr); hi=min(duration-1,win(2)-tr);
 if hi-lo>=C.coarseShowSec
  showStart=ceil(lo*C.evalFs)/C.evalFs;
 else
  starts=0:C.coarseShowSec:max(0,duration/3-C.coarseShowSec-1);
  scores=zeros(size(starts)); stride=max(1,round(fa/100));
  for m=1:numel(starts)
   iStart=round(starts(m)*fa)+1;
   iEnd=min(numel(force),iStart+round(C.coarseShowSec*fa));
   scores(m)=std(force(iStart:stride:iEnd));
  end
  [~,m]=max(scores); showStart=starts(m);
 end
 assert(showStart+C.coarseShowSec<duration,'Insufficient common display duration');
 % Unshifted NI: use the original long stream at the corresponding absolute
 % time. Resample a padded segment and evaluate on the same 200-Hz grid.
 trimStart=round(tr*fa)/fa;
 query=trimStart+showStart+(0:round(C.coarseShowSec*C.evalFs))'/C.evalFs;
 iRaw1=max(1,floor((query(1)-2)*fa)+1);
 iRaw2=min(numel(x),ceil((query(end)+2)*fa)+1);
 rawPlot=evalSignal(x(iRaw1:iRaw2),fa,C);
 rawTime=(iRaw1-1)/fa+(0:numel(rawPlot)-1)'/C.evalFs;
 rawPlot=interp1(rawTime,rawPlot,query,'linear');
 assert(all(isfinite(rawPlot)),'Raw NI display window exceeds support');
 fprintf('Fig1 common display window: %.3f to %.3f s (trimmed time)\n',showStart,showStart+C.coarseShowSec);
 clear x yy ty native F R xx zz rawNI rawTD
 % Common evaluation grid. Filter after anti-aliased resampling to avoid
 % numerical conditioning at 20 kHz; validation only, not DTW refitting.
 u=evalSignal(force,fa,C); v=evalSignal(pre,ft,C); z=evalSignal(post,ft,C); clear force pre post
 L=min([numel(u),numel(v),numel(z)]); u=u(1:L);v=v(1:L);z=z(1:L); T=(0:L-1)'/C.evalFs;
 % Fixed holdout windows at regular intervals, excluding fitted DTW windows
 % and the original coarse window. Selection does not use improvement.
 centers=(C.win/2+5:60:T(end)-C.win/2-5)'; anchors=K.t_center_sec(:);
 keep=true(size(centers)); for j=1:numel(anchors), keep=keep & abs(centers-anchors(j))>(K.winDur_sec+C.win)/2+5; end
 keep=keep & (centers+C.win/2<win(1)-tr-5 | centers-C.win/2>win(2)-tr+5); centers=centers(keep);
 B=[]; for j=1:numel(centers)
  ix=find(abs(T-centers(j))<=C.win/2); X=u(ix); Y=v(ix)*polarity; Z=z(ix)*polarity;
  if min([std(X),std(Y),std(Z)])<1e-8, continue; end
  [b,rb,eb]=localLag(X,Y,C); [c,rc,ec]=localLag(X,Z,C);
  B=[B;centers(j),b,c,rb,rc,eb,ec,std(X)]; %#ok<AGROW>
 end
 assert(~isempty(B),'No eligible validation windows');
 w=array2table(B,'VariableNames',{'Center_sec','Before_ms','After_ms','Before_r0','After_r0','Before_peakAtBoundary','After_peakAtBoundary','NI_SD'}); w=addvars(w,repmat(string(id),height(w),1),'Before',1,'NewVariableNames','Recording');
 good=~logical(B(:,6)) & ~logical(B(:,7)); assert(any(good),'All validation lags hit search boundary');
 status="OK"; if replayMax>replayTol || abs(coarseReplay-lag)>0.005, status="REVIEW"; end
 a=summaryRow(id,status,string(rf)+" | "+string(ff),[lag coarseReplay M.ppm 1000*M.b1_sec_per_sec*T(end) replayRMSE replayMax sum(good) mean(abs(B(good,2))) mean(abs(B(good,3))) sqrt(mean(B(good,2).^2)) sqrt(mean(B(good,3).^2)) mean(B(good,5)-B(good,4))]);
 % Compact cache on common evaluation grid; saved model scalars only.
 Q=struct('a',a,'w',w,'settings',[C.evalFs C.evalLP C.win C.maxLag C.showSec C.coarseShowSec], ...
 'u',u,'v',v,'z',z,'T',T,'L',L,'B',B,'good',good,'anchors',anchors,'win',win,'tr',tr,'showStart',showStart,'rawPlot',rawPlot,'polarity',polarity,'r',r,'l',l,'fa',fa,'lag',lag, ...
 'n',struct('maxLag_sec_xcorr',n.maxLag_sec_xcorr),'M',struct('b0_sec',M.b0_sec,'b1_sec_per_sec',M.b1_sec_per_sec,'ppm',M.ppm),'K',struct('dt_window_sec',K.dt_window_sec,'winDur_sec',K.winDur_sec));
 save(fullfile(C.cache,[id '_Synchronization.mat']),'-struct','Q','-v7.3');
 plotAudit(Q,id,C);
end
function plotAudit(Q,id,C)
 u=Q.u;v=Q.v;z=Q.z;T=Q.T;L=Q.L;B=Q.B;good=Q.good;anchors=Q.anchors;win=Q.win;tr=Q.tr;showStart=Q.showStart;rawPlot=Q.rawPlot;polarity=Q.polarity;r=Q.r;l=Q.l;fa=Q.fa;lag=Q.lag;n=Q.n;M=Q.M;K=Q.K;
 % Figure 1: same 60-s interval and 3-Hz display bandwidth in A, B, E.
 % C retains the original 12-Hz coarse cross-correlation replay.
 iStart=round(showStart*C.evalFs)+1;
 ix=iStart:iStart+round(C.coarseShowSec*C.evalFs);
 assert(ix(end)<=L,'Method display exceeds common evaluation grid');
 tShow=(0:numel(ix)-1)'/C.evalFs;
 f=page(); tl=tiledlayout(f,5,1,'TileSpacing','compact','Padding','compact');
 axA=nexttile(tl); h=overlay(axA,tShow,rawPlot,v(ix),polarity); title(axA,'A. Before initial shift');
 axB=nexttile(tl); overlay(axB,tShow,u(ix),v(ix),polarity); title(axB,'B. After initial NI shift');
 ax=nexttile(tl); plot(ax,l/fa,r,'k-'); hold(ax,'on'); yl=ylim(ax); plot(ax,[lag lag],yl,'-','Color',[.85 .33 .1]); xlabel(ax,'Lag (s)');ylabel(ax,'Cross-correlation'); title(ax,sprintf('C. Initial offset = %+.4f s',lag)); style(ax); xlim(ax,[-n.maxLag_sec_xcorr n.maxLag_sec_xcorr]);
 ax=nexttile(tl); plot(ax,anchors/60,1000*K.dt_window_sec(:),'ko','MarkerFaceColor','k');hold(ax,'on'); plot(ax,T([1 end])/60,1000*(M.b0_sec+M.b1_sec_per_sec*T([1 end])),'-','Color',[.85 .33 .1]); xlabel(ax,'Time (min)');ylabel(ax,'Measured lag (ms)'); title(ax,sprintf('D. Temporal drift | %.2f ppm',M.ppm));style(ax); xlim(ax,[0 T(end)/60]); legend(ax,{'DTW windows','Fitted lag'},'Box','off','Location','northoutside','Orientation','horizontal');
 axE=nexttile(tl); overlay(axE,tShow,u(ix),z(ix),polarity); title(axE,'E. After final drift correction');
 yy=[ylim(axA);ylim(axB);ylim(axE)]; commonLim=[min(yy(:,1)) max(yy(:,2))];
 for axTrace=[axA axB axE]
  ylim(axTrace,commonLim); xlim(axTrace,[0 C.coarseShowSec]); xticks(axTrace,0:10:C.coarseShowSec);
 end
 legend(axA,h,{'NI','TDT'},'Box','off','Location','northoutside','Orientation','horizontal');
 title(tl,id,'Interpreter','none'); savePage(f,C,[id '_Fig1_Method']);
 % Figure 2: use strongest NI variation in each third, as before, but
 % require the entire expanded display window to avoid the fitting windows.
 % The original 30-s residual-lag calculations and CSV remain unchanged.
 eligible=good & B(:,1)>=C.showSec/2+5 & B(:,1)<=T(end)-C.showSec/2-5;
 for j=1:numel(anchors)
  eligible=eligible & abs(B(:,1)-anchors(j))>(K.winDur_sec+C.showSec)/2+5;
 end
 eligible=eligible & (B(:,1)+C.showSec/2<win(1)-tr-5 | B(:,1)-C.showSec/2>win(2)-tr+5);
 f=page(); tl=tiledlayout(f,3,3,'TileSpacing','compact','Padding','compact');
 legendMade=false;
 for j=1:3
  ix=find(eligible & B(:,1)>=(j-1)*T(end)/3 & B(:,1)<j*T(end)/3);
  assert(~isempty(ix),'No eligible 60-second display window in third %d',j);
  [~,m]=max(B(ix,8)); q=ix(m);
  iStart=round((B(q,1)-C.showSec/2)*C.evalFs)+1;
  ix=iStart:iStart+round(C.showSec*C.evalFs); tt=(0:numel(ix)-1)'/C.evalFs;
  ax1=nexttile(tl,j); h=overlay(ax1,tt,u(ix),v(ix),polarity); title(ax1,sprintf('%.1f min | before',B(q,1)/60));
  ax2=nexttile(tl,j+3); overlay(ax2,tt,u(ix),z(ix),polarity); title(ax2,sprintf('%.1f min | after',B(q,1)/60));
  pairLimits(ax1,ax2); xlim(ax1,[0 C.showSec]); xlim(ax2,[0 C.showSec]);
  xticks(ax1,0:20:C.showSec); xticks(ax2,0:20:C.showSec);
  if ~legendMade
   lg=legend(ax1,h,{'NI','TDT'},'Box','off','Orientation','horizontal','Location','northoutside');
   try, lg.Layout.Tile='north'; catch, end
   legendMade=true;
  end
  fprintf('Display window %d: %.3f to %.3f s (center %.3f s)\n',j,T(ix(1)),T(ix(end)),B(q,1));
 end
 ax=nexttile(tl,7,[1 3]); plot(ax,B(good,1)/60,B(good,2),'o','Color',[.85 .33 .1]);hold(ax,'on');plot(ax,B(good,1)/60,B(good,3),'o','Color',[0 .447 .741]); xlabel(ax,'Time (min)');ylabel(ax,'Residual lag (ms)'); legend(ax,{'Offset only','Final correction'},'Box','off','Location','northoutside','Orientation','horizontal');style(ax); xlim(ax,[0 T(end)/60]);
 title(tl,[id ' | non-fitting validation windows'],'Interpreter','none');savePage(f,C,[id '_Fig2_Validation']);
end
function y=lp(x,fs,fc,o)
 [b,a]=butter(o,fc/(fs/2),'low');y=filtfilt(b,a,double(x(:)));
end
function y=evalSignal(x,fs,C)
 [p,q]=rat(C.evalFs/fs,1e-9);y=resample(x,p,q);y=lp(y,C.evalFs,C.evalLP,3);
end
function [lag,r0,edge]=localLag(x,y,C)
 x=x-mean(x);y=y-mean(y); r0=sum(x.*y)/sqrt(sum(x.^2)*sum(y.^2));
 [r,l]=xcorr(x,y,round(C.maxLag*C.evalFs),'coeff');[~,j]=max(r);lag=1000*l(j)/C.evalFs;edge=(j==1||j==numel(r));
end
function h=overlay(ax,t,x,y,p)
 x=x(:);y=y(:)*p; x=(x-mean(x,'omitnan'))/std(x,'omitnan');y=(y-mean(y,'omitnan'))/std(y,'omitnan');
 % Decimate plotted samples only for file size, with no effect on audit.
 ii=1:max(1,ceil(numel(t)/15000)):numel(t); if ii(end)~=numel(t), ii(end+1)=numel(t); end
 h(1)=plot(ax,t(ii),x(ii),'-','Color',[0 .447 .741]);hold(ax,'on');
 h(2)=plot(ax,t(ii),y(ii),'-','Color',[.85 .33 .1]);xlabel(ax,'Time (s)');ylabel(ax,'Standardized force');style(ax);
end
function pairLimits(a,b)
 ya=ylim(a); yb=ylim(b); lim=[min(ya(1),yb(1)) max(ya(2),yb(2))]; ylim(a,lim); ylim(b,lim);
end
function f=page()
 f=figure('Color','w','Visible','on','Units','inches','Position',[.5 .5 8.5 11],'PaperType','usletter','PaperOrientation','portrait','PaperPositionMode','auto','Renderer','painters');
end
function style(ax),set(ax,'Box','off','FontName','Arial','FontSize',8,'TickDir','out');end
function savePage(f,C,name)
 savefig(f,fullfile(C.figDir,[name '.fig']));print(f,fullfile(C.figDir,[name '.pdf']),'-dpdf','-painters');
end
function a=summaryRow(id,status,msg,v)
 a=array2table(v,'VariableNames',{'SavedLag_sec','LocalReplayLag_sec','Drift_ppm','AccumulatedMeasuredDrift_ms','WarpReplayRMSE','WarpReplayMaxError','ValidHoldoutWindows','BeforeMAE_ms','AfterMAE_ms','BeforeRMS_ms','AfterRMS_ms','MeanChange_r0'}); a=addvars(a,string(id),string(status),string(msg),'Before',1,'NewVariableNames',{'Recording','Status','SourceOrError'});
end
