function AChLocalQC(cfg)
% See RunAChLocalQC.m. Compatible with R2019b+ (requires writetable).
assert(isfolder(cfg.inputFolder),'Input folder missing: %s',cfg.inputFolder);
if ~isfolder(cfg.outputFolder), mkdir(cfg.outputFolder); end
if cfg.includeSubfolders
    D=dir(fullfile(cfg.inputFolder,'**',cfg.filePattern));
else
    D=dir(fullfile(cfg.inputFolder,cfg.filePattern));
end
D=D(~[D.isdir]);
if isempty(D), error('No MAT files found. Check inputFolder and filePattern.');end
fprintf('ACh QC: %d files; mode=%s\n',numel(D),cfg.mode);
R=cell(0,9); summary=cell(0,9); count=0;
for f=1:numel(D)
    file=fullfile(D(f).folder,D(f).name);
    if startsWith(file,cfg.outputFolder),continue;end
    mb=D(f).bytes/(1024*1024);
    if mb>cfg.maxFileMB
        R(end+1,:)={file,'','SKIPPED LARGE FILE',0,0,0,mb,'',''}; %#ok<AGROW>
        continue
    end
    try
        s=load(file);
        if ~isempty(cfg.fieldPath)
            [value,ok]=readPath(s,cfg.fieldPath);
            if ok, candidates={cfg.fieldPath,value};else,candidates=cell(0,2);end
        else
            candidates=findAChCandidates(s,'',0,cfg.maxDepth,cfg.minSamples);
        end
        if isempty(candidates)
            R(end+1,:)={file,'','NO ACh CANDIDATE',0,0,0,mb,'',''}; %#ok<AGROW>
            continue
        end
        [~,idx]=sort(lower(string(candidates(:,1)))); candidates=candidates(idx,:);
        for k=1:size(candidates,1)
            path=candidates{k,1}; val=candidates{k,2};
            [ntr,ns,typ]=dimensions(val);
            validFraction=mean(isfinite(double(val(:))));
            R(end+1,:)={file,path,typ,ntr,ns,validFraction,mb,D(f).folder,D(f).name}; %#ok<AGROW>
            if ~strcmpi(cfg.mode,'plots') || count>=cfg.maxPlots,continue;end
            % Don't automatically choose the wrong signal. Prefer explicit fieldPath.
            if isempty(cfg.fieldPath) && size(candidates,1)>1
                % Plot named candidates only; all paths are recorded for review.
                if count>=cfg.maxPlots,continue;end
            end
            count=count+1;
            if isempty(cfg.timeFieldPath), tv=[];
            else
                [tv,ok]=readPath(s,cfg.timeFieldPath);
                if ~ok,tv=[];end
            end
            try
                [fracBad,nFlat,nOut]=plotCandidate(val,tv,cfg,file,path,count);
                summary(end+1,:)={file,path,ntr,ns,fracBad,nFlat,nOut,mb,'REVIEW; NOT EXCLUDED'}; %#ok<AGROW>
            catch ME
                warning('Could not plot %s / %s: %s',D(f).name,path,ME.message);
                summary(end+1,:)={file,path,ntr,ns,NaN,NaN,NaN,mb,['PLOT ERROR: ' ME.message]}; %#ok<AGROW>
            end
        end
    catch ME
        R(end+1,:)={file,'',['LOAD ERROR: ' ME.message],0,0,0,mb,'',''}; %#ok<AGROW>
        warning('Skipped %s: %s',file,ME.message);
    end
    clear s
end
if isempty(R), warning('No file records produced.');return;end
I=cell2table(R,'VariableNames',{'File','FieldPath','Type','Trials','Samples','FiniteFraction','FileMB','Folder','FileName'});
writetable(I,fullfile(cfg.outputFolder,'ACh_CandidateInventory.csv'));
if ~isempty(summary)
    T=cell2table(summary,'VariableNames',{'File','FieldPath','Trials','Samples','NonfiniteFraction','FlatDifferenceCount','LargeDifferenceCount','FileMB','Decision'});
    writetable(T,fullfile(cfg.outputFolder,'ACh_ReviewSummary.csv'));
end
fprintf('Saved inventory: %s\n',fullfile(cfg.outputFolder,'ACh_CandidateInventory.csv'));
fprintf('Plotted %d ACh candidates. No exclusions were applied.\n',count);
end

function C=findAChCandidates(s,base,depth,maxDepth,minSamples)
C=cell(0,2);
if depth>maxDepth,return;end
if isnumeric(s) && ismatrix(s) && numel(s)>=minSamples && ~isscalar(s)
    if contains(lower(base),'ach') && ~contains(lower(base),'mach')
        C(end+1,:)={base,double(s)}; %#ok<AGROW>
    end
    return
end
if isstruct(s)
    if numel(s)~=1,return;end
    names=fieldnames(s);
    for i=1:numel(names)
        name=names{i};
        if isempty(base),p=name;else,p=[base '.' name];end
        if ~isempty(regexp(lower(name),'^(mean|ci|sem|std|time|timestamp|animal|metadata|label|info)$','once'))
            % Means still useful if path explicitly includes ACh.
            if ~(contains(lower(base),'ach') && strcmpi(name,'mean')),continue;end
        end
        x=s.(name);
        if isstruct(x) || isnumeric(x)
            child=findAChCandidates(x,p,depth+1,maxDepth,minSamples);
            C=[C;child]; %#ok<AGROW>
        end
    end
end
end

function [value,ok]=readPath(s,p)
parts=strsplit(p,'.'); value=s;ok=true;
for i=1:numel(parts)
    if ~isstruct(value)||numel(value)~=1||~isfield(value,parts{i})
        value=[];ok=false;return
    end
    value=value.(parts{i});
end
ok=isnumeric(value)&&ismatrix(value);
end

function [nTrials,nSamples,typ]=dimensions(a)
sz=size(a);
if isvector(a),nTrials=1;nSamples=numel(a);typ='TRACE';return;end
if sz(2)>=sz(1),nTrials=sz(1);nSamples=sz(2);else,nTrials=sz(2);nSamples=sz(1);end
typ='TRIAL MATRIX';
end

function [fracBad,flatCount,largeCount]=plotCandidate(a,tv,cfg,file,path,index)
a=double(a);
if isvector(a),a=reshape(a,1,[]);end
if size(a,1)>size(a,2),a=a';end
[n,nt]=size(a); fracBad=mean(~isfinite(a(:)));
% Diagnostic thresholds are NOT exclusion criteria. Operate on first diffs.
dx=diff(a,1,2); finiteDx=dx(isfinite(dx));
if isempty(finiteDx),step=NaN;flatCount=NaN;largeCount=NaN;
else
    step=median(abs(finiteDx-median(finiteDx)));step=max(step,eps);
    flatCount=sum(abs(finiteDx)<1e-10);
    largeCount=sum(abs(finiteDx)>25*step);
end
if isnumeric(tv)&&isvector(tv)&&numel(tv)==nt&&all(isfinite(tv))&&all(diff(tv)>0)
    time=double(tv(:)');
else
    time=(0:nt-1)/cfg.fs;
end
[~,base]=fileparts(file);
tag=regexprep(path,'[^a-zA-Z0-9_]','_');
if numel(tag)>65,tag=tag(end-64:end);end
out=fullfile(cfg.outputFolder,sprintf('%04d_%s_%s',index,base,tag));
fig=figure('Visible','off','Color','w','Position',[70 70 1500 850]);
tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
nexttile;
y=mean(a,1,'omitnan'); med=median(a,1,'omitnan');
stride=max(1,ceil(nt/cfg.decimationLimit));ix=1:stride:nt;
plot(time(ix),y(ix),'Color',[0 .4 .7],'LineWidth',1.4);hold on;
plot(time(ix),med(ix),'Color',[.8 .2 .2],'LineWidth',1);
xlabel('Time (s; relative to file start unless supplied)');ylabel('ACh signal (source units)');
title('Complete trace: mean and median');legend({'Mean','Median'},'Location','best');grid on;
nexttile;
plot(time(ix),y(ix),'Color',[0 .4 .7]);hold on;
tmin=time(1); xlim([tmin min(time(end),tmin+cfg.secondsPerZoom)]);
xlabel('Time (s)');ylabel('ACh');title('First segment: inspect steps, dropout, drift');grid on;
nexttile;
if n>1
    imagesc(time,1:n,a);axis xy; xlabel('Time (s)');ylabel('Trial index');colorbar;
    title(sprintf('All %d trials (color = signal)',n));
else
    good=isfinite(a(1,:));
    plot(time(ix),a(1,ix),'Color',[.2 .5 .2]);
    xlabel('Time (s)');ylabel('ACh');title('Single trace');
end
nexttile;
if n>1
    yy=a(:,ix); maxShown=min(size(yy,1),cfg.trialsPerFigure);
    sel=round(linspace(1,size(yy,1),maxShown));
    plot(time(ix),yy(sel,:)','Color',[.65 .65 .65]);hold on;
    plot(time(ix),y(ix),'Color',[0 .2 .8],'LineWidth',2);
    title(sprintf('Representative %d/%d trials + mean',maxShown,n));
else
    plot(time(ix(2:end)),diff(a(1,ix)),'Color',[.5 .25 .6]);
    title('Differences of decimated ACh time series');
end
xlabel('Time (s)');ylabel('ACh (source units)');grid on;
sgtitle(fig,sprintf('REVIEW ONLY | %s | %s | nonfinite %.2f%%',base,path,fracBad*100),'Interpreter','none');
if cfg.writePNG,exportgraphics(fig,[out '.png'],'Resolution',150);end
close(fig);
% Save in MATLAB format too, for local reinspection without uploading raw data.
end
