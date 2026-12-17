function Audit=CandidateSearch_GFP_Photobleaching(cfg)

if nargin<1 || isempty(cfg), O=Preprocessing_Config(); cfg=SignalProcessing_Config(); cfg.outputRoot=O.outputRoot; cfg.sourceRoot=O.gfpRoot; cfg.visible='on'; end
% Read saved raw and exponential-corrected F465 on their own native clocks.
% Never estimate an alternative F0; collect original diagnostic files instead.
assert(isfolder(cfg.sourceRoot),'Missing source root');
assert(~strcmpi(cfg.sourceRoot,cfg.outputRoot),'Output must be separate');
out=fullfile(cfg.outputRoot,'PhotobleachingCorrection','CandidateSearch');
if ~isfolder(out), mkdir(out); end
rows=cell(0,10); issues=cell(0,4); fields=cell(0,5); originals=cell(0,4);
for a=1:numel(cfg.animals)
 animal=cfg.animals{a};
 ff=dir(fullfile(cfg.sourceRoot,'**',[animal '_*_ProcData.mat']));
 ids=cell(size(ff)); good=false(size(ff));
 for k=1:numel(ff)
  tok=regexp(ff(k).name,['^' animal '_(\d{6}_\d{2}_\d{2}_\d{2})_ProcData\.mat$'],'tokens','once');
  if ~isempty(tok), ids{k}=tok{1}; good(k)=true; end
 end
 ff=ff(good); ids=ids(good);
 if isempty(ids), issues(end+1,:)={animal,'','','No ProcData files'}; continue; end
 if numel(unique(ids))~=numel(ids), issues(end+1,:)={animal,'','','Duplicate ProcData IDs'}; continue; end
 [ids,ix]=sort(ids); ff=ff(ix); days=cellfun(@(x)x(1:6),ids,'UniformOutput',false);
 for d=unique(days(:))'
  ii=find(strcmp(days,d{1}));
  for k=reshape(unique(ii([1 end]),'stable'),1,[])
   id=ids{k}; role='First'; if k==ii(end), role='Last'; end
   if numel(ii)==1, role='FirstAndLast'; end
   try
    P=load(fullfile(ff(k).folder,ff(k).name),'ProcData');
    st=P.ProcData.data.stimulations;
    assert(isfield(st,'OptoStim')&&isempty(st.OptoStim),'Optogenetic or unknown metadata'); clear P
    stem=[animal '_' id];
    fs=dir(fullfile(cfg.sourceRoot,'**',[stem '_FiberData.mat']));
    assert(numel(fs)==1,'Expected exactly one matching FiberData file; found %d',numel(fs));
    src=fullfile(fs.folder,fs.name); S=load(src,'FiberData'); F=S.FiberData; clear S
    Fs=double(F.params.DataFs); assert(isscalar(Fs)&&isfinite(Fs)&&Fs>0,'Invalid native sampling rate');
    fields=[fields; inventory(F,'FiberData',animal,id)]; %#ok<AGROW>
    % Copy original diagnostic images/figures, never overwrite source files.
    % Search animal-specific source directories by exact recording ID.
    af=dir(fullfile(cfg.sourceRoot,'**',animal)); af=af([af.isdir]);
    roots=unique([{fs.folder},arrayfun(@(q)fullfile(q.folder,q.name),af,'UniformOutput',false)]);
    paths={};
    for z=1:numel(roots)
     g=dir(fullfile(roots{z},'**',['*' id '*']));
     for v=1:numel(g)
      if g(v).isdir, continue; end
      [~,~,ext]=fileparts(g(v).name);
      if ~ismember(lower(ext),{'.png','.fig','.pdf','.tif','.tiff','.jpg'}), continue; end
      p=fullfile(g(v).folder,g(v).name);
      if ~contains(lower(p),'correction') && ~contains(lower(p),'exponential') && ~contains(lower(p),'bleach'), continue; end
      paths{end+1}=p; %#ok<AGROW>
     end
    end
    paths=unique(paths);
    dest=fullfile(out,'OriginalDiagnostics',stem);
    if ~isempty(paths) && ~isfolder(dest), mkdir(dest); end
    for z=1:numel(paths)
     [~,nm,ext]=fileparts(paths{z}); target=fullfile(dest,sprintf('Diagnostic_%03d_%s%s',z,nm,ext));
     [ok,msg]=copyfile(paths{z},target); if ~ok, issues(end+1,:)={animal,id,'',msg}; else, originals(end+1,:)={animal,id,paths{z},target}; end
    end
    for h=1:numel(cfg.hemispheres{a})
     hemi=cfg.hemispheres{a}{h}; tag='ACh'; if strcmp(hemi,'RH'), tag='NE'; end
     try
      raw=F.RawData.(['Raw_' hemi]); assert(isnumeric(raw)&&size(raw,2)>=2,'Missing raw F465 column 2'); raw=double(raw(:,2));
      pct=double(F.(tag).expC_p.F465(:));
      assert(~isempty(raw)&&~isempty(pct),'Empty signal');
      name=[stem '_' role '_' hemi '_PhotobleachScreen'];
      plotNative(cfg,out,name,raw,pct,Fs,animal,id,hemi);
      rows(end+1,:)={animal,id,role,hemi,src,Fs,numel(raw)/Fs/60,numel(pct)/Fs/60,numel(paths),name};
     catch ME, issues(end+1,:)={animal,id,hemi,ME.message}; end
    end
    clear F
   catch ME, issues(end+1,:)={animal,id,'',ME.message}; end
  end
 end
end
Audit=cell2table(rows,'VariableNames',{'Animal','FileID','Role','Hemisphere','FiberDataFile','Fs','RawDurationMin','ExpDurationMin','OriginalDiagnosticsCount','FigureStem'});
writetable(Audit,fullfile(out,'PhotobleachAudit.csv'));
writetable(cell2table(fields,'VariableNames',{'Animal','FileID','Field','Class','Size'}),fullfile(out,'FiberDataInventory.csv'));
writetable(cell2table(originals,'VariableNames',{'Animal','FileID','Source','Copy'}),fullfile(out,'OriginalDiagnostics.csv'));
writetable(cell2table(issues,'VariableNames',{'Animal','FileID','Hemisphere','Issue'}),fullfile(out,'Issues.csv'));
fprintf('Photobleach screening: %d figures, %d diagnostic files, %d issues.\n%s\n',height(Audit),size(originals,1),size(issues,1),out);
end
function rows=inventory(x,prefix,animal,id)
rows={animal,id,prefix,class(x),mat2str(size(x))};
if isstruct(x)&&isscalar(x)
 names=fieldnames(x);
 for j=1:numel(names), n=names{j}; rows=[rows;inventory(x.(n),[prefix '.' n],animal,id)]; end %#ok<AGROW>
end
end
function plotNative(cfg,out,name,raw,pct,Fs,animal,id,hemi)
f=figure('Visible',cfg.visible,'Color','w','Units','inches','Position',[1 1 8.5 11]); c=onCleanup(@()close(f));
set(f,'PaperUnits','inches','PaperSize',[8.5 11],'PaperPosition',[0 0 8.5 11]);
tl=tiledlayout(f,2,1,'TileSpacing','compact','Padding','compact');
D={raw,pct}; labs={'Raw F465 (mV)','Photobleaching-corrected F465 (%)'}; colors={cfg.colors.before,cfg.colors.after};
for j=1:2
 ax=nexttile(tl); x=D{j}; step=max(1,round(Fs/10)); skip=round(cfg.photobleachDisplaySkipSec*Fs); assert(skip<numel(x)-1,'Display skip exceeds recording'); ix=(skip+1):step:numel(x);
 plot(ax,(ix-skip-1)/Fs/60,x(ix),'Color',colors{j},'LineWidth',.7); xlabel(ax,'Time after initial exclusion (min)'); ylabel(ax,labs{j});
 if numel(x)>1, xlim(ax,[0 (numel(x)-skip-1)/Fs/60]); end
 set(ax,'Box','off','FontName','Arial','FontSize',10);
end
 title(tl,sprintf('%s | %s | %s — separate native clocks',animal,id,hemi),'Interpreter','none');
 print(f,fullfile(out,[name '.pdf']),'-dpdf','-painters'); exportgraphics(f,fullfile(out,[name '.png']),'Resolution',300); set(f,'Visible','on'); savefig(f,fullfile(out,[name '.fig']));
end
