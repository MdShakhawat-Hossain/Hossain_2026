function status=SP_ReconstructPhotobleaching(cfg,out,name,stem,N,src)
Fs=N.Fs; F=N.F; F0=N.F0; DeltaF=N.DeltaF; reconstructed=N.pct; prepared=N.prepared;
n=N.rawN; spikeCount=N.spikeCount; winN=N.winN; retainedIdx=N.idx;
e=reconstructed-N.saved(:,1:2); retainedRMS=sqrt(mean(e.^2,1))'; maxErr=max(abs(e),[],1)';
status='Completed'; plotFs=cfg.displayFs;
[t,plotValues,actualPlotFs]=SP_PreparePlotTrace([F F0 DeltaF reconstructed],Fs,plotFs,0);
Fplot=plotValues(:,1:2); F0plot=plotValues(:,3:4); DeltaFplot=plotValues(:,5:6); pctPlot=plotValues(:,7:8);
clear plotValues
f=figure('Visible',cfg.visible,'Color','w','Units','inches','Position',[1 1 8.5 11]); cleanup=onCleanup(@()close(f)); %#ok<NASGU>
set(f,'PaperUnits','inches','PaperSize',[8.5 11],'PaperPosition',[0 0 8.5 11]);
tl=tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
labels={'GFP (465 nm)','CBV (560 nm)'};
for row=1:3
 for j=1:2
   ax=nexttile(tl,(row-1)*2+j); hold(ax,'on');
   if j==1, c=cfg.colors.before; else, c=cfg.colors.cbv; end
   switch row
     case 1
       plot(ax,t,Fplot(:,j),'Color',c,'LineStyle','-','LineWidth',.7);
       plot(ax,t,F0plot(:,j),'Color','k','LineStyle','-','LineWidth',1.3);
       ylabel(ax,'Fluorescence (mV)');
       title(ax,sprintf('%s. %s',char(64+(row-1)*2+j),labels{j}));
       legend(ax,{'Filtered fluorescence','F_0'},'Box','off','Location','best','FontSize',8);
     case 2
       plot(ax,t,DeltaFplot(:,j),'Color',c,'LineStyle','-','LineWidth',.7);
       ylabel(ax,'\DeltaF (mV)');
       title(ax,sprintf('%s. Baseline-subtracted',char(64+(row-1)*2+j)));
     case 3
       if j==1, c=cfg.colors.after; end
       plot(ax,t,pctPlot(:,j),'Color',c,'LineStyle','-','LineWidth',.7);
       ylabel(ax,'\DeltaF/F (%)'); xlabel(ax,'Time (min)');
       title(ax,sprintf('%s. Corrected fluorescence',char(64+(row-1)*2+j)));
   end
   set(ax,'Box','off','FontName','Arial','FontSize',9); xlim(ax,[0 (size(F,1)-1)/Fs/60]);
 end
end
title(tl,'Photobleaching correction');
print(f,fullfile(out,[name '.pdf']),'-dpdf','-painters');
set(f,'Visible','on'); savefig(f,fullfile(out,[name '.fig']));
T=table(repmat(string(stem),2,1),["F465";"F560"],repmat(string(src),2,1),repmat(Fs,2,1),repmat(n,2,1),repmat(size(F,1),2,1),retainedRMS,maxErr,spikeCount,N.retainedSpikeCount,repmat(winN,2,1), ...
 'VariableNames',{'Recording','Channel','Source','Fs','RawN','RetainedN','RMS_pp','MaxError_pp','ClippedFull','ClippedRetained','SpikeWindowSamples'});
writetable(T,fullfile(out,[name '_Validation.csv']));
save(fullfile(out,[name '_Data.mat']),'Fs','F','F0','DeltaF','reconstructed','retainedIdx','retainedRMS','maxErr','spikeCount','winN','t','plotFs','actualPlotFs','Fplot','F0plot','DeltaFplot','pctPlot','-v7.3');
end
