function Audit=SP_SlowFastDiagnostics(cfg)
% Read cached native-rate correction arrays and the original averaged model.
% No raw recording reads, refitting, extra CBV smoothing or source writes.
% The original model's moving median is retained solely for slow/fast split.
if nargin<1 || isempty(cfg), cfg=SignalProcessing_Config(); end
assert(isfile(cfg.hemoModelFile),'Original averaged model not found: %s',cfg.hemoModelFile);
S=load(cfg.hemoModelFile,'CBVCorrection'); M=S.CBVCorrection; hp=M.HemoParams;
hd=fullfile(cfg.outputRoot,'HemodynamicCorrection','SelectedGFP');
pd=fullfile(cfg.outputRoot,'PhotobleachingCorrection','SelectedGFP');
out=fullfile(cfg.outputRoot,'HemodynamicCorrection','SlowFastDiagnostics');
if ~isfolder(out), mkdir(out); end
rows=cell(0,17);
for k=1:size(cfg.examples,1)
 role=cfg.examples{k,4}; if contains(role,'Zoom'), continue; end
 stem=strjoin(cfg.examples(k,1:3),'_'); hemi=cfg.examples{k,3}; fac=M.Percent.(hemi);
 fprintf('\nSlow-fast diagnostics: %s %s\n',stem,role);
 H=load(fullfile(hd,[stem '_' role '_HemodynamicCorrection_PlotData.mat']), ...
     'Fs','b','a','x','corrTerm','t','originalWindow');
 B=load(fullfile(pd,[stem '_' role '_Photobleaching_Data.mat']),'Fs','reconstructed');
 Fs=H.Fs; n=numel(H.x); b=H.b(:); a=H.a(:); x=H.x(:); applied=H.corrTerm(:);
 assert(Fs==B.Fs && Fs>100 && size(B.reconstructed,1)==n,'Cached native grids differ');
 assert(numel(b)==n && numel(a)==n && numel(applied)==n && numel(H.t)==n,'Cached lengths differ');
 assert(abs(H.t(1))<1e-9 && abs(H.t(end)-(n-1)/Fs/60)<1e-8,'Unexpected native time grid');
 assert(all(isfinite([b;a;x;applied])),'Nonfinite cache');
 cbvErr=max(abs(B.reconstructed(:,2)-x)); gfpErr=max(abs(B.reconstructed(:,1)-b)); clear B
 assert(max(cbvErr,gfpErr)<1e-10,'Photobleaching and hemodynamic inputs differ');
 w=max(3,round(hp.slowWinSec*Fs)); if mod(w,2)==0, w=w+1; end
 fprintf('Decomposing full retained recording once: %d samples, %.3f Hz, window %d samples\n',n,Fs,w);
 switch lower(string(hp.slowMethod))
  case "movmedian", slow=movmedian(x,w,'omitnan');
  case "movmean", slow=movmean(x,w,'omitnan');
  otherwise, error('Unsupported saved slow method: %s',string(hp.slowMethod));
 end
 fast=x-slow;
 slowHat=fac.Slow.Inter+fac.Slow.Slope.*slow;
 useFast=~isfield(hp,'useFast') || hp.useFast;
 fastSlope=0; fastInter=0;
 if useFast, fastSlope=fac.Fast.Slope; fastInter=fac.Fast.Inter; end
 fastHat=fastInter+fastSlope.*fast;
 total=slowHat+fastHat;
 e1=max(abs(total-applied)); e2=max(abs(b-total-a));
 assert(max(e1,e2)<1e-8,'Saved model and cached correction disagree: %.9g / %.9g pp. Do not interpret these as the actual applied components.',e1,e2);
 assert(size(H.originalWindow,1)==n && size(H.originalWindow,2)==3,'Original saved comparison missing');
 originalApplied=H.originalWindow(:,1)-H.originalWindow(:,2);
 % Preserve both reconstructed and originally saved results. Native quantities only.
 ModelAudit=table(string(stem),string(role),string(cfg.hemoModelFile),string(hp.slowMethod),Fs,w,hp.slowWinSec,useFast, ...
     fac.Slow.Slope,fac.Slow.Inter,fastSlope,fastInter,cbvErr,gfpErr,e1,e2, ...
     'VariableNames',{'Recording','Role','ModelSource','SlowMethod','NativeFs','SlowWindowSamples','SlowWindowSec','UseFast','SlowSlope','SlowIntercept','FastSlope','FastIntercept','CBVInputMaxError_pp','GFPInputMaxError_pp','ComponentSumMaxError_pp','RemovalIdentityMaxError_pp'});
 writetable(ModelAudit,fullfile(out,[stem '_' role '_ModelAudit.csv']));
 for m=1:size(cfg.examples,1)
  if ~isequal(cfg.examples(m,1:3),cfg.examples(k,1:3)), continue; end
  rr=cfg.examples{m,4}; lim=cfg.examples{m,5}; nm=[stem '_' rr '_SlowFast'];
  ix=(floor(lim(1)*60*Fs)+1):min(n,round(lim(2)*60*Fs)); assert(numel(ix)>2,'Invalid zoom');
  rate=cfg.displayFs; if contains(rr,'Zoom'), rate=cfg.displayFsZoom; end
  fprintf('Plotting %s at %g Hz (display only)\n',rr,rate);
  U=[x(ix) slow(ix) fast(ix) slowHat(ix) fastHat(ix) total(ix) b(ix) a(ix) originalApplied(ix)];
  [t,Y]=SP_PreparePlotTrace(U,Fs,rate,(ix(1)-1)/Fs/60);
  f=figure('Visible',cfg.visible,'Color','w','Units','inches','Position',[1 1 11 8.5]);
  cleanup=onCleanup(@()close(f)); %#ok<NASGU>
  set(f,'PaperUnits','inches','PaperSize',[11 8.5],'PaperPosition',[0 0 11 8.5]);
  tl=tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
  sc=[.36 .20 .58]; fc=[.05 .53 .53]; gray=cfg.colors.correction;
  ax=nexttile(tl,1); hold(ax,'on');
  plot(ax,t,Y(:,1),'Color',cfg.colors.cbv,'LineWidth',.55,'LineStyle','-');
  plot(ax,t,Y(:,2),'Color',sc,'LineWidth',1.05,'LineStyle','-');
  title(ax,'A. CBV and slow component'); ylabel(ax,'CBV \DeltaF/F (%)');
  legend(ax,{'CBV','Slow'},'Box','off','Location','best','FontSize',8); style(ax,t);
  ax=nexttile(tl,2); plot(ax,t,Y(:,3),'Color',fc,'LineWidth',.65,'LineStyle','-');
  title(ax,'B. Fast CBV component'); ylabel(ax,'CBV \DeltaF/F (%)'); style(ax,t);
  % Identical y limits in C and D permit comparison of component amplitudes.
  v=Y(:,4:5); lo=min(v(:)); hi=max(v(:)); pad=max(.01,.06*(hi-lo)); shared=[lo-pad hi+pad];
  ax=nexttile(tl,3); plot(ax,t,Y(:,4),'Color',sc,'LineWidth',.8,'LineStyle','-');
  title(ax,'C. Predicted slow contribution'); ylabel(ax,'GFP \DeltaF/F (pp)'); ylim(ax,shared); style(ax,t);
  ax=nexttile(tl,4); plot(ax,t,Y(:,5),'Color',fc,'LineWidth',.8,'LineStyle','-');
  title(ax,'D. Predicted fast contribution'); ylabel(ax,'GFP \DeltaF/F (pp)'); ylim(ax,shared); style(ax,t);
  ax=nexttile(tl,5); hold(ax,'on');
  plot(ax,t,Y(:,9),'Color',[.67 .67 .67],'LineWidth',.65,'LineStyle','-');
  plot(ax,t,Y(:,6),'Color',gray,'LineWidth',.85,'LineStyle','-');
  title(ax,'E. Total correction removed'); ylabel(ax,'GFP \DeltaF/F (pp)'); xlabel(ax,'Time (min)');
  legend(ax,{'Original saved removal','Reconstructed removal'},'Box','off','Location','best','FontSize',8); style(ax,t);
  ax=nexttile(tl,6); hold(ax,'on');
  plot(ax,t,Y(:,7),'Color',cfg.colors.beforeLight,'LineWidth',.7,'LineStyle','-');
  plot(ax,t,Y(:,8),'Color',cfg.colors.after,'LineWidth',.8,'LineStyle','-');
  title(ax,'F. GFP before and after correction'); ylabel(ax,'GFP \DeltaF/F (%)'); xlabel(ax,'Time (min)');
  legend(ax,{'Before','After'},'Box','off','Location','best','FontSize',8); style(ax,t);
  title(tl,['Slow-fast hemodynamic correction | ' rr],'Interpreter','none');
  print(f,fullfile(cfg.outputRoot,'HemodynamicCorrection','Figures',[nm '.pdf']),'-dpdf','-painters');
  set(f,'Visible','on'); savefig(f,fullfile(cfg.outputRoot,'HemodynamicCorrection','Figures',[nm '.fig'])); clear cleanup
  % Quantify components and residual correlation without altering any array.
  r0=correlation(b(ix),x(ix)); r1=correlation(a(ix),x(ix));
  rSlow=correlation(a(ix),slow(ix)); rFast=correlation(a(ix),fast(ix));
  ro0=correlation(H.originalWindow(ix,1),H.originalWindow(ix,3));
  ro1=correlation(H.originalWindow(ix,2),H.originalWindow(ix,3));
  d=total(ix)-originalApplied(ix);
  rows(end+1,:)={stem,rr,Fs,numel(ix),cbvErr,gfpErr,e1,e2, ...
      mean(slowHat(ix)),mean(fastHat(ix)),sqrt(mean(d.^2)),r0,r1,rSlow,rFast,ro0,ro1}; %#ok<AGROW>
  labels=["CBV";"CBV slow";"CBV fast";"Predicted slow";"Predicted fast";"Total removal";"GFP before";"GFP after";"Original saved removal"];
  T=table(labels,min(U,[],1)',max(U,[],1)',(max(U,[],1)-min(U,[],1))',mean(U,1)',std(U,0,1)', ...
      'VariableNames',{'Signal','Min','Max','PeakToPeak','Mean','SD'});
  writetable(T,fullfile(out,[nm '_RangeAudit.csv']));
  save(fullfile(out,[nm '_DisplayData.mat']),'t','Y','labels','rate','Fs','ix','-v7.3'); clear U Y
 end
 % Native full-rate components retained for subsequent analyses, not resampled.
 save(fullfile(out,[stem '_' role '_NativeComponents.mat']),'Fs','w','slow','fast','slowHat','fastHat','total','originalApplied','x','b','a','fac','hp','-v7.3');
 clear H slow fast slowHat fastHat total originalApplied x b a applied
end
Audit=cell2table(rows,'VariableNames',{'Recording','Role','NativeFs','Samples','CBVInputMaxError_pp','GFPInputMaxError_pp','ComponentSumMaxError_pp','RemovalIdentityMaxError_pp','MeanSlowRemoval_pp','MeanFastRemoval_pp','RMSDifferenceFromOriginalRemoval_pp','BeforeR0','AfterR0','AfterSlowR0','AfterFastR0','OriginalBeforeR0','OriginalAfterR0'});
writetable(Audit,fullfile(out,'SlowFastAudit.csv')); disp(Audit);
end
function r=correlation(x,y)
if std(x)==0 || std(y)==0, r=NaN; else, R=corrcoef(x,y); r=R(1,2); end
end
function style(ax,t)
set(ax,'Box','off','FontName','Arial','FontSize',9,'TickDir','out'); xlim(ax,[t(1) t(end)]);
end
