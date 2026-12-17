function Report = LCOpto_NE61_PhotobleachAudit(root)
% Read-only native-rate audit. Reconstruct photobleaching/percent normalization
% using manuscript SP_NativeCorrection (supplied with this file).
% No source MAT file is changed, and no correction is applied to saved arrays.
if nargin<1, root='D:\CaMKIIa'; end
mouse='NEACh061'; root=char(root);
folder=fullfile(root,mouse,'CombinedImaging');
assert(isfolder(folder),'CombinedImaging folder not found: %s',folder);
allProc=dir(fullfile(folder,'*_ProcData.mat'));
assert(~isempty(allProc),'No ProcData files found: %s',folder);
% Scan for a recording that actually has LC optostimulation. Avoid claiming
% a no-stim session is suitable for event inspection.
selected=''; nStim=0; stim=[];
for k=1:numel(allProc)
 try
  T=load(fullfile(folder,allProc(k).name),'ProcData');
  if isfield(T,'ProcData') && isfield(T.ProcData,'data') && ...
      isfield(T.ProcData.data,'stimulations') && ...
      isfield(T.ProcData.data.stimulations,'OptoStim')
    s=double(T.ProcData.data.stimulations.OptoStim(:));s=s(isfinite(s));
    if numel(s)>nStim && isfile(fullfile(folder,strrep(allProc(k).name,'_ProcData.mat','_FiberData.mat')))
      selected=allProc(k).name;nStim=numel(s);stim=s;
    end
  end
 catch ME
  fprintf('Skipped %s: %s\n',allProc(k).name,ME.message);
 end
end
if isempty(selected)
 error(['No ProcData with nonempty OptoStim AND matching FiberData found. ' ...
        'Please locate a NEACh061 opto session before proceeding.']);
end
pfile=fullfile(folder,selected);
ffile=fullfile(folder,strrep(selected,'_ProcData.mat','_FiberData.mat'));
S=load(ffile,'FiberData'); Fd=S.FiberData;
assert(isfield(Fd,'RawData')&&isfield(Fd.RawData,'Raw_RH'),'Missing FiberData.RawData.Raw_RH');
assert(isfield(Fd,'NE')&&isfield(Fd.NE,'expC_p')&&isfield(Fd.NE,'dFF0_p'), ...
 'Missing saved NE pre/post correction arrays');
% The newer manuscript code uses the same 5Hz and .001Hz low-pass steps,
% plus a documented front-replacement, spike clipping and 270s trim.
% Its reconstruction is a *candidate reproduction*, NOT assumed to be the
% exact old execution: old weirdTrial1QC/spike handling may differ.
cfg=struct('frontTransientSec',15,'trimStartSec',270,'trimEndSec',270);
N=SP_NativeCorrection(cfg,Fd,'RH',[]); % [] = do not apply hemodynamic correction
Fs=N.Fs; time=(0:size(N.F,1)-1)'/Fs;
preG=N.pct(:,1); preB=N.pct(:,2);
oldG=N.saved(:,1); oldB=N.saved(:,2); oldPost=N.saved(:,3);
% Error quantifies reconstruction consistency rather than assuming equality.
errG=preG-oldG;errB=preB-oldB;
rmsG=sqrt(mean(errG.^2,'omitnan'));rmsB=sqrt(mean(errB.^2,'omitnan'));
maxG=max(abs(errG));maxB=max(abs(errB));
% Use same relative sample grid: source arrays all came from FiberData, but
% not automatically synchronized to ProcData. No stimulus markers shown on
% reconstructed native plots unless that alignment has been confirmed.
out=fullfile(root,'LCOpto_Project','Outputs','ProcessingAudit_NE61','Photobleach');
if ~isfolder(out), mkdir(out); end
[~,stem]=fileparts(ffile);stem=erase(stem,'_FiberData');
stride=max(1,round(Fs/15)); ix=1:stride:numel(time); xx=time(ix)/60;
F=figure('Visible','off','Color','w','Position',[80 80 1400 1100]);
tl=tiledlayout(4,2,'TileSpacing','compact','Padding','compact');
labels={'GFP 465 nm','CBV 560 nm'};
for j=1:2
 ax=nexttile(tl,j); plot(ax,xx,N.F(ix,j),'Color',[.19 .47 .76]);hold(ax,'on');
 plot(ax,xx,N.F0(ix,j),'k','LineWidth',1.1);
 ylabel(ax,'Fluorescence');title(ax,[labels{j} ' | filtered F and F_0']);
 if j==1,legend(ax,{'F','F_0'},'Location','best');end
 ax=nexttile(tl,2+j);plot(ax,xx,N.DeltaF(ix,j),'Color',[.2 .5 .35]);
 ylabel(ax,'F-F_0');title(ax,'Before division: \DeltaF');
 ax=nexttile(tl,4+j);plot(ax,xx,N.pct(ix,j),'Color',[.15 .4 .75]);hold(ax,'on');
 plot(ax,xx,N.saved(ix,j),'Color',[.8 .29 .23]);
 ylabel(ax,'% \DeltaF/F_0');title(ax,'Reconstructed (blue) versus saved original (red)');
 if j==1,legend(ax,{'Manuscript reconstruction','Saved old result'},'Location','best');end
 ax=nexttile(tl,6+j);plot(ax,xx,N.pct(ix,j)-N.saved(ix,j),'Color',[.5 .2 .5]);
 ylabel(ax,'Difference (percentage points)');title(ax,'New reconstruction minus saved old');
 xlabel(ax,'Minutes from retained native segment start');
end
sgtitle(tl,[stem ' | native-rate photobleaching and percentage audit'],'Interpreter','none');
base=fullfile(out,[stem '_PhotobleachStages']);savefig(F,[base '.fig']);
exportgraphics(F,[base '.pdf'],'ContentType','vector');close(F);
% Explicit before/after hemodynamic step at native rate, using saved arrays
F=figure('Visible','off','Color','w','Position',[80 80 1350 800]);
tl=tiledlayout(3,1,'TileSpacing','compact','Padding','compact');
nexttile;plot(xx,oldG(ix),'Color',[.6 .6 .6]);hold on;
plot(xx,oldPost(ix),'Color',[.12 .39 .8]);
ylabel('% \DeltaF/F_0');title('Saved GFP before versus after hemodynamic correction');
legend({'Before hemo','After hemo'},'Location','best');
nexttile;plot(xx,oldG(ix)-oldPost(ix),'Color',[.7 .25 .55]);
ylabel('Pre - post');title('Component removed by original hemodynamic correction');
nexttile;plot(xx,oldB(ix),'Color',[.73 .25 .18]);
ylabel('% \DeltaF/F_0');xlabel('Minutes from retained native segment start');
title('Saved CBV 560 nm before hemodynamic model');
sgtitle(tl,[stem ' | saved original processing only'],'Interpreter','none');
base=fullfile(out,[stem '_SavedHemoComparison']);savefig(F,[base '.fig']);
exportgraphics(F,[base '.pdf'],'ContentType','vector');close(F);
T=table(string(stem),nStim,Fs, numel(time), rmsG,maxG,rmsB,maxB, ...
 'VariableNames',{'Recording','OptoOnsetsInProcData','NativeFs','RetainedSamples', ...
 'RMS_DeltaGFP_percentpoints','Max_DeltaGFP_percentpoints', ...
 'RMS_DeltaCBV_percentpoints','Max_DeltaCBV_percentpoints'});
writetable(T,fullfile(out,[stem '_ReconstructionComparison.csv']));
Report=struct('ProcDataFile',pfile,'FiberDataFile',ffile,'OptoOnsets',stim, ...
 'NumOptoOnsets',nStim,'RMSGFP',rmsG,'RMSCBV',rmsB,'OutputFolder',out);
fprintf('Selected %s (%d optostim onsets).\n',selected,nStim);
fprintf('New-vs-old RMS (percentage points): GFP %.5g; CBV %.5g\n',rmsG,rmsB);
fprintf('Saved figures and comparison CSV to %s\n',out);
end
