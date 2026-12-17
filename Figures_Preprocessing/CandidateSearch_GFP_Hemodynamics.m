function Audit = CandidateSearch_GFP_Hemodynamics(cfg)

if nargin<1 || isempty(cfg), O=Preprocessing_Config(); cfg=SignalProcessing_Config(); cfg.outputRoot=O.outputRoot; cfg.sourceRoot=O.gfpRoot; cfg.visible='on'; end
% First/last chronological ProcData file per animal/day; no selection by outcome.
% Uses the saved expC_p and dFF0_p derivatives in ProcData, on the same clock.
assert(isfolder(cfg.sourceRoot),'Source folder not found: %s',cfg.sourceRoot);
assert(~strcmpi(cfg.sourceRoot,cfg.outputRoot),'Output must be separate from source.');
out=fullfile(cfg.outputRoot,'HemodynamicCorrection','CandidateSearch');
if ~isfolder(out), mkdir(out); end
rows=cell(0,19); issues=cell(0,4);
for a=1:numel(cfg.animals)
    animal=cfg.animals{a};
    files=dir(fullfile(cfg.sourceRoot,'**',[animal '_*_ProcData.mat']));
    ids=cell(size(files)); keep=false(size(files));
    for k=1:numel(files)
        tok=regexp(files(k).name,['^' animal '_(\d{6}_\d{2}_\d{2}_\d{2})_ProcData\.mat$'],'tokens','once');
        if ~isempty(tok), ids{k}=tok{1}; keep(k)=true; end
    end
    files=files(keep); ids=ids(keep);
    if isempty(ids), issues(end+1,:)={animal,'','','No matching ProcData files'}; continue; end
    [ids,ord]=sort(ids); files=files(ord);
    if numel(unique(ids))~=numel(ids)
        issues(end+1,:)={animal,'','','Duplicate file IDs; resolve source duplicates before screening'}; continue;
    end
    days=cellfun(@(s)s(1:6),ids,'UniformOutput',false);
    for d=unique(days(:))'
        ix=find(strcmp(days,d{1})); selected=unique(ix([1 end]),'stable');
        for k=selected(:)'
            id=ids{k}; path=fullfile(files(k).folder,files(k).name);
            role='First'; if k==ix(end), role='Last'; end
            if numel(ix)==1, role='FirstAndLast'; end
            try
                S=load(path,'ProcData'); P=S.ProcData;
                Fs=double(P.notes.dsFs); assert(isscalar(Fs)&&isfinite(Fs)&&Fs>0,'Invalid ProcData sampling rate');
                assert(isfield(P.data,'stimulations'),'Missing stimulation metadata');
                st=P.data.stimulations;
                assert(all(isfield(st,{'LPadSol','RPadSol','AudSol','OptoStim'})),'Incomplete stimulation metadata');
                assert(isempty(st.OptoStim),'Optogenetic recording excluded');
                for h=1:numel(cfg.hemispheres{a})
                    hemi=cfg.hemispheres{a}{h};
                    try
                        if strcmp(hemi,'LH'), tag='ACh'; contra=st.RPadSol; ipsi=st.LPadSol;
                        else, tag='NE'; contra=st.LPadSol; ipsi=st.RPadSol; end
                        before=double(P.data.GFP.(['P_' tag '_E'])); before=before(:);
                        after=double(P.data.GFP.(['P_' tag])); after=after(:);
                        cbv=double(P.data.CBV.(['P_' tag '_E'])); cbv=cbv(:);
                        n=numel(before);
                        assert(n>0 && numel(after)==n && numel(cbv)==n,'Signal length mismatch; no truncation applied');
                        correction=before-after; duration=n/Fs;
                        [state,known]=sleepStates(P,cfg,n,Fs);
                        events={contra(:),ipsi(:),st.AudSol(:)};
                        for e=1:3
                            v=double(events{e}); events{e}=v(isfinite(v)&v>=0&v<duration);
                        end
                        valid=isfinite(before)&isfinite(after)&isfinite(cbv);
                        rb=correlation(before(valid),cbv(valid)); ra=correlation(after(valid),cbv(valid));
                        occ=100*[mean(state==1) mean(state==2) mean(state==3)]; if ~known, occ(:)=NaN; end
                        stem=sprintf('%s_%s_%s_%s',animal,id,role,hemi);
                        plotScreen(cfg,out,stem,animal,id,role,hemi,Fs,before,cbv,correction,after,state,events);
                        rows(end+1,:)={animal,id,role,hemi,path,Fs,duration/60,nnz(valid)/n,known, ...
                            occ(1),occ(2),occ(3), ...
                            numel(events{1}),numel(events{2}),numel(events{3}),rb,ra, ...
                            std(correction(valid)),stem};
                    catch ME
                        issues(end+1,:)={animal,id,hemi,ME.message};
                    end
                end
            catch ME
                issues(end+1,:)={animal,id,'',ME.message};
            end
        end
    end
end
Audit=cell2table(rows,'VariableNames',{'Animal','FileID','SessionRole','Hemisphere','SourceFile','Fs','DurationMin','FiniteFraction','SleepMetadataAvailable','AwakePct','NREMPct','REMPct','ContraCount','IpsiCount','AuditoryCount','BeforeR','AfterR','CorrectionSD','FigureStem'});
Issues=cell2table(issues,'VariableNames',{'Animal','FileID','Hemisphere','Issue'});
writetable(Audit,fullfile(out,'ScreeningAudit.csv')); writetable(Issues,fullfile(out,'Issues.csv'));
fprintf('GFP screening: %d figures, %d issues.\n%s\n',height(Audit),height(Issues),out);
end

function [s,known]=sleepStates(P,cfg,n,Fs)
% Manual scores are five-second bins. Unknown/overlapping bins stay uncolored.
nb=ceil(n/Fs/cfg.sleepBinSec); s=zeros(nb,1); known=false;
try
    M=P.sleep.logicals.Manual;
    a=logical(M.awakeLogical(:)); b=logical(M.nremLogical(:)); c=logical(M.remLogical(:));
    if any([numel(a) numel(b) numel(c)]~=nb), return; end
    A=[a b c]; good=sum(A,2)==1; [~,ix]=max(A,[],2); s(good)=ix(good); known=true;
catch
    % Explicit unknown annotation, never assume awake.
end
end

function r=correlation(a,b)
if numel(a)<3 || std(a)==0 || std(b)==0, r=NaN; return; end
C=corrcoef(a,b); r=C(1,2);
end

function plotScreen(cfg,out,stem,animal,id,role,hemi,Fs,before,cbv,correction,after,state,events)
f=figure('Visible',cfg.visible,'Color','w','Units','inches','Position',[1 1 8.5 11]);
cleanup=onCleanup(@()close(f));
set(f,'PaperUnits','inches','PaperSize',[8.5 11],'PaperPosition',[0 0 8.5 11]);
T=numel(before)/Fs/60;
ax=axes(f,'Position',[.13 .83 .81 .09]); hold(ax,'on');
for k=1:numel(state)
    if state(k)>0
        x0=(k-1)*cfg.sleepBinSec/60; x1=min(T,k*cfg.sleepBinSec/60);
        patch(ax,[x0 x1 x1 x0],[3.3 3.3 4 4],cfg.colors.sleep(state(k),:),'EdgeColor','none');
    end
end
for e=1:3
    for v=events{e}(:)'
        x0=v/60; x1=min(T,(v+cfg.stimDurationSec)/60);
        patch(ax,[x0 x1 x1 x0],[3-e+.1 3-e+.1 3-e+.9 3-e+.9],cfg.colors.stim(e,:),'EdgeColor','none');
    end
end
set(ax,'XLim',[0 T],'YLim',[0 4.1],'XTick',[],'YTick',[.5 1.5 2.5 3.65],'YTickLabel',{'Auditory','Ipsi','Contra','Sleep'},'TickLength',[0 0],'Box','off','FontSize',8);
if ~any(state), text(ax,T/2,3.65,'Sleep scoring unavailable','HorizontalAlignment','center','FontSize',8); end
title(ax,sprintf('%s | %s | %s | %s',animal,id,role,hemi),'Interpreter','none');
D={before,cbv,correction,after}; labels={'Before hemodynamic correction','560-nm CBV proxy','Applied correction (before minus after)','After hemodynamic correction'};
colors={cfg.colors.before,cfg.colors.cbv,cfg.colors.correction,cfg.colors.after};
AA=gobjects(4,1);
for j=1:4
    AA(j)=axes(f,'Position',[.13 .65-(j-1)*.173 .81 .135]);
    x=D{j};
    if all(isfinite(x)) && cfg.displayFs<Fs
        [p,q]=rat(cfg.displayFs/Fs,1e-10); y=resample(x,p,q); t=(0:numel(y)-1)'/(Fs*p/q)/60;
    else
        y=x; t=(0:numel(y)-1)'/Fs/60;
    end
    plot(AA(j),t,y,'Color',colors{j},'LineWidth',.65); xlim(AA(j),[0 T]);
    title(AA(j),labels{j},'FontWeight','normal'); ylabel(AA(j),'\DeltaF/F_0 (%)');
    set(AA(j),'Box','off','TickDir','out','FontName','Arial','FontSize',9);
    if j<4, set(AA(j),'XTickLabel',[]); else, xlabel(AA(j),'Processed time (min)'); end
end
% Shared fluorescence scale so correction cannot be exaggerated by autoscaling.
lims=[ylim(AA(1));ylim(AA(4))]; yl=[min(lims(:,1)) max(lims(:,2))]; ylim(AA(1),yl); ylim(AA(4),yl);
linkaxes([ax;AA],'x');
annotation(f,'textbox',[.12 .025 .83 .055],'String',sprintf('Sleep: Awake / NREM / REM (teal / cyan / orange). Stimulus rows: nominal 1 s. Display: resampled to %g Hz when finite; audit: native rate.',cfg.displayFs),'EdgeColor','none','FontSize',8,'Interpreter','none');
print(f,fullfile(out,[stem '.pdf']),'-dpdf','-painters');
exportgraphics(f,fullfile(out,[stem '.png']),'Resolution',300); set(f,'Visible','on'); savefig(f,fullfile(out,[stem '.fig']));
end
