function Audit=SP_ValidateOriginalDecay(cfg,replayOriginal)
% Compare native cached reconstruction against original FiberData-derived cache.
% Optional exact original spike rule replay: reads each FiberData once, read only.
if nargin<1||isempty(cfg), cfg=SignalProcessing_Config(); end
if nargin<2, replayOriginal=false; end
pd=fullfile(cfg.outputRoot,'PhotobleachingCorrection','SelectedGFP');
hd=fullfile(cfg.outputRoot,'HemodynamicCorrection','SelectedGFP');
out=fullfile(cfg.outputRoot,'PhotobleachingCorrection','OriginalDecayAudit'); if ~isfolder(out), mkdir(out); end
rows=cell(0,12);
for k=1:size(cfg.examples,1)
 role=cfg.examples{k,4}; if contains(role,'Zoom'), continue; end
 stem=strjoin(cfg.examples(k,1:3),'_'); hemi=cfg.examples{k,3};
 fprintf('Checking %s %s\n',stem,role);
 B=load(fullfile(pd,[stem '_' role '_Photobleaching_Data.mat']),'Fs','reconstructed','retainedIdx');
 H=load(fullfile(hd,[stem '_' role '_HemodynamicCorrection_PlotData.mat']),'Fs','originalWindow','b','x');
 Fs=B.Fs; revised=B.reconstructed; saved=H.originalWindow(:,[1 3]);
 assert(Fs==H.Fs&&isequal(size(saved),size(revised)),'Cache length/rate mismatch');
 assert(isequaln(revised,[H.b(:) H.x(:)]),'Cached reconstruction inputs differ across figures');
 assert(all(isfinite([saved(:);revised(:)])),'Nonfinite values');
 replay=[];
 if replayOriginal
  filename=[stem(1:end-3) '_FiberData.mat']; f=dir(fullfile(cfg.sourceRoot,'**',filename));
  if isempty(f)&&isfolder(cfg.originalRoot), f=dir(fullfile(cfg.originalRoot,'**',filename)); end
  assert(numel(f)==1,'Expected exactly one FiberData file');
  S=load(fullfile(f.folder,f.name),'FiberData'); Fd=S.FiberData; clear S
  assert(Fd.params.DataFs==Fs,'Native rate mismatch');
  raw=double(Fd.RawData.(['Raw_' hemi])); n=size(raw,1); tag='ACh'; if strcmp(hemi,'RH'), tag='NE'; end
  A=Fd.(tag).expC_p; check=[A.F465(:) A.F560(:)];
  head=floor(270*Fs); tail=floor(270*Fs); idx=(head+1):(n-tail);
  assert(isequal(idx(:),B.retainedIdx(:)),'Retained index mismatch');
  assert(isequaln(double(check(idx,:)),saved),'Saved cache differs from source'); clear Fd A check
  q=round(15*Fs); raw(1:q,:)=raw(q+1:2*q,:);
  win=max(11,2*floor(.05*Fs/2)+1); time=(1:n)/Fs;
  fprintf('Replaying original spike rule; this step may be slow.\n');
  [raw,mask]=filloutliers(raw,'clip','movmedian',win,'SamplePoints',time,'ThresholdFactor',10);
  fprintf('Original clipping per channel: %s\n',mat2str(sum(mask,1))); clear mask time
  raw=raw(idx,2:3);
  [z,p,g]=butter(3,5/(Fs/2),'low'); [s,g]=zp2sos(z,p,g); F=filtfilt(s,g,raw); clear raw
  [z,p,g]=butter(3,.001/(Fs/2),'low'); [s,g]=zp2sos(z,p,g); F0=filtfilt(s,g,F);
  assert(all(isfinite(F0(:)))&&all(F0(:)~=0),'Invalid baseline');
  replay=100*((F-F0)./F0); clear F F0
  save(fullfile(out,[stem '_' role '_OriginalReplay.mat']),'replay','Fs','idx','-v7.3');
 end
 labels={'GFP','CBV'}; variants={revised}; names={'Revised_vs_saved'};
 if ~isempty(replay), variants=[variants {replay revised}]; names=[names {'OriginalReplay_vs_saved','Revised_vs_originalReplay'}]; end
 for v=1:numel(variants)
  ref=saved; if v==3, ref=replay; end
  for j=1:2
   x=ref(:,j); y=variants{v}(:,j); e=y-x; r=corrcoef(x,y);
   rows(end+1,:)={stem,role,labels{j},names{v},Fs,numel(x),mean(e),sqrt(mean(e.^2)),max(abs(e)),r(1,2),max(x)-min(x),max(y)-min(y)};
  end
 end
 [t,D]=SP_PreparePlotTrace([saved revised revised-saved],Fs,10,0);
 f=figure('Visible',cfg.visible,'Color','w','Position',[100 100 1200 700]); c=onCleanup(@()close(f));
 tl=tiledlayout(f,2,2,'TileSpacing','compact');
 for j=1:2
  ax=nexttile(tl,j); plot(ax,t,D(:,j),'Color',[.35 .35 .35]); hold(ax,'on'); plot(ax,t,D(:,j+2),'Color',cfg.colors.before); title(ax,[labels{j} ': saved vs revised']); ylabel(ax,'\DeltaF/F (%)'); legend(ax,{'Original saved','Revised'},'Box','off');
  ax=nexttile(tl,j+2); plot(ax,t,D(:,j+4),'Color',[.3 .3 .3]); title(ax,[labels{j} ': revised minus saved']); ylabel(ax,'Difference (pp)'); xlabel(ax,'Time (min)');
 end
 exportgraphics(f,fullfile(out,[stem '_' role '_DecayComparison.pdf'])); clear c
end
Audit=cell2table(rows,'VariableNames',{'Recording','Role','Channel','Comparison','Fs','N','MeanError_pp','RMS_pp','MaxError_pp','R','ReferencePeakToPeak_pp','TestPeakToPeak_pp'});
writetable(Audit,fullfile(out,'DecayComparison.csv')); disp(Audit);
end
