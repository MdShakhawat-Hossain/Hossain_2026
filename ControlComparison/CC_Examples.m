function CC_Examples(cfg)
% Inspect manually selected windows in stored percentage and z-score units.
if isempty(cfg.examples), fprintf('No examples selected. Edit cfg.examples using the candidate CSV.\n'); return; end
for k=1:size(cfg.examples,1)
    e=cfg.examples(k,:); g=find(strcmp({cfg.cohorts.name},e{1}),1); assert(~isempty(g),'Unknown group');
    C=cfg.cohorts(g); assert(ismember(e{2},C.ids),'Unknown animal');
    path=fullfile(C.root,e{2},'CombinedImaging',[e{2} '_' e{3} '_ProcData.mat']); R=CC_ReadRecording(path);
    assert(R.optoKnown && ~R.hasOpto && R.stimKnown,'Recording is opto-containing or stimulus metadata is incomplete');
    t0=e{4}*60; t1=t0+cfg.windowSec; assert(t0>=0&&t1<=R.duration,'Example outside recording');
    side=validatestring(e{5},{'Both','LH','RH'}); hs=1:2; if strcmp(side,'LH'), hs=1; elseif strcmp(side,'RH'), hs=2; end
    if strcmp(e{1},'GFP'), sel=cfg.GFPSelection.(e{2}); assert(strcmp(sel,'Both')||strcmp(sel,side),'Example includes excluded GFP hemisphere'); end
    ii=round(t0*R.Fs)+1:round(t1*R.Fs); t=(ii-1)/R.Fs/60-t0/60;
    f=figure('Visible','off'); tl=tiledlayout(f,2*numel(hs)+1,1,'Padding','compact','TileSpacing','compact');
    sgtitle(tl,sprintf('%s | %s | %s | %g min | %s',e{1},e{2},e{3},e{4},e{6}),'Interpreter','none');
    ax=nexttile(tl); CC_StateBars(ax,R,t0,t1,cfg);
    names={'LH','RH'};
    for h=hs
        for m=1:2
            ax=nexttile(tl); if m==1, x=R.P{h}; unit='Delta F/F (%)'; else, x=R.Z{h}; unit='Stored z-score'; end
            if numel(x)>=ii(end), plot(ax,t,x(ii),'Color',cfg.colors.(names{h}),'LineWidth',.7); else, text(ax,.5,.5,'Signal missing or short','Units','normalized','HorizontalAlignment','center'); end
            title(ax,names{h}); ylabel(ax,unit); xlim(ax,[0 cfg.windowSec/60]); xlabel(ax,'Time (min)');
        end
    end
    CC_Export(f,fullfile(cfg.outputRoot,'Examples'),sprintf('%s_%s_%s_%g_%s_%s',e{1},e{2},e{3},e{4},side,e{6}),cfg);
end
end
