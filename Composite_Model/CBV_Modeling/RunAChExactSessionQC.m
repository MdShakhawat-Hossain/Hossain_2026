function RunAChExactSessionQC()
% ACh recording QC — exact animal cohort, no graphics/OpenGL.
% MATLAB R2023b. Reads *ProcData.mat; never writes or edits source data.
% All eligible sessions are inventoried and checked for duplicate P_ACh.
% Only cfg.maxSessionsToPlot sessions receive PNGs on a test run.

cfg.root = 'D:\NEACh';
cfg.output = 'D:\ACh_ExactCohort_QC_v4';
cfg.animals = {'NEACh009','NEACh010','NEACh011', ...
               'NEAChChR2002','NEAChGi001','NEAChGi002'};
cfg.maxSessionsToPlot = 3; % CHANGE TO inf after checking PNGs
cfg.fs = NaN;             % Not confirmed; plots display SAMPLE numbers
cfg.chunkMinutes = 5;    % Used only when cfg.fs is verified
cfg.chunksWhenFsUnknown = 10;
cfg.panelWidth = 1200;
cfg.panelHeight = 245;
cfg.pointsPerPanel = 1300;

assert(isfolder(cfg.root),'Missing folder: %s',cfg.root);
if ~isfolder(cfg.output), mkdir(cfg.output); end
smokeTest(cfg.output);

% Explicit exact animal folders: no wildcard NEACh* cohort expansion.
files=struct('name',{},'folder',{});
for ia=1:numel(cfg.animals)
    animal=cfg.animals{ia};
    folder=fullfile(cfg.root,animal,'CombinedImaging');
    if ~isfolder(folder)
        warning('Selected animal folder missing: %s',folder);
        continue;
    end
    list=dir(fullfile(folder,'*_ProcData.mat'));
    for i=1:numel(list)
        files(end+1).name=list(i).name; %#ok<AGROW>
        files(end).folder=list(i).folder;
    end
end
assert(~isempty(files),'No ProcData files found for the six specified animals.');
[~,ord]=sort(string(fullfile({files.folder},{files.name})));
files=files(ord);
N=numel(files);
fprintf('Six-animal inclusion list; %d eligible recording files.\n',N);

% Only candidate fingerprint matches trigger an exact numeric array comparison.
% This avoids loading all recording traces simultaneously.
seenFingerprints=cell(N,1);
seenPaths=cell(N,1);
seenNames=cell(N,1);
pairRows=cell(0,4);
rows=cell(0,19);

for j=1:N
    f=files(j);
    fullName=fullfile(f.folder,f.name);
    [animalDir,~,~]=fileparts(f.folder);
    [~,animal]=fileparts(animalDir);
    assert(ismember(animal,cfg.animals),'Unexpected animal: %s',animal);
    session=erase(f.name,'_ProcData.mat');
    tokens=regexp(session,'^(NEACh[^_]+)_(\d{6})_(\d\d)_(\d\d)_(\d\d)$','tokens','once');
    if isempty(tokens), dateKey='UnknownDate'; timeKey='UnknownTime';
    else, dateKey=tokens{2}; timeKey=strjoin(tokens(3:5),'_'); end
    n=0;finiteFrac=NaN;badN=NaN;flatFrac=NaN;jumpFrac=NaN;
    hasFiltered=false;hasZ=false;duplicateOf='';
    status='OK';err='';
    fprintf('[%d/%d] %s\n',j,N,session);
    try
        S=load(fullName,'ProcData');
        assert(isfield(S,'ProcData') && isfield(S.ProcData,'data') && ...
            isfield(S.ProcData.data,'GFP'),'Missing ProcData.data.GFP');
        G=S.ProcData.data.GFP;
        A=readVector(G,'P_ACh',true);
        AF=readVector(G,'P_ACh_F',false);
        Z=readVector(G,'Z_ACh',false);
        n=numel(A);
        hasFiltered=~isempty(AF);hasZ=~isempty(Z);
        if hasFiltered,assert(numel(AF)==n,'P_ACh_F length mismatch');end
        if hasZ,assert(numel(Z)==n,'Z_ACh length mismatch');end
        finiteFrac=mean(isfinite(A));badN=sum(~isfinite(A));
        d=diff(A);d=d(isfinite(d));
        if ~isempty(d)
            flatFrac=mean(abs(d)<1e-12);
            md=median(d);scale=median(abs(d-md));
            if scale<eps,jumpFrac=mean(abs(d)>1e-12);
            else,jumpFrac=mean(abs(d-md)>12*1.4826*scale);end
        end

        % Exact duplicates only. Same trace under different session names
        % is flagged for manual investigation, NOT automatically excluded.
        fp=signalFingerprint(A);
        for k=1:j-1
            if isempty(seenFingerprints{k}) || ~isequaln(fp,seenFingerprints{k})
                continue;
            end
            prev=load(seenPaths{k},'ProcData');
            old=readVector(prev.ProcData.data.GFP,'P_ACh',true);
            if isequaln(A,old)
                duplicateOf=seenNames{k};
                pairRows(end+1,:)={animal,session,seenNames{k},fullName}; %#ok<AGROW>
                warning('EXACT duplicate P_ACh: %s matches %s',session,seenNames{k});
                break;
            end
        end
        seenFingerprints{j}=fp;
        seenPaths{j}=fullName;
        seenNames{j}=session;

        if j<=cfg.maxSessionsToPlot
            dest=fullfile(cfg.output,animal,dateKey);
            if ~isfolder(dest),mkdir(dest);end
            renderSession(fullfile(dest,[session '_ACh_Overview.png']), ...
                A,AF,Z,cfg,session,1,n,'OVERVIEW');
            if isfinite(cfg.fs) && cfg.fs>0
                chunkN=max(1,round(cfg.chunkMinutes*60*cfg.fs));
            else
                chunkN=max(1,ceil(n/cfg.chunksWhenFsUnknown));
            end
            numChunks=ceil(n/chunkN);
            for kk=1:numChunks
                first=(kk-1)*chunkN+1;last=min(n,kk*chunkN);
                renderSession(fullfile(dest,sprintf('%s_ACh_Segment_%02d.png',session,kk)), ...
                    A,AF,Z,cfg,session,first,last, ...
                    sprintf('SEGMENT %02d OF %02d',kk,numChunks));
            end
        end
    catch ME
        status='ERROR';err=ME.message;
        warning('%s: %s',session,ME.message);
    end
    rows(end+1,:)={animal,dateKey,timeKey,session,fullName,n, ...
        finiteFrac,badN,flatFrac,jumpFrac,hasFiltered,hasZ,duplicateOf, ...
        'P_ACh','P_ACh_F','Z_ACh',j<=cfg.maxSessionsToPlot,status,err}; %#ok<AGROW>
end

names={'Animal','DateYYMMDD','TimeHHMMSS','Session','FullPath', ...
    'NumSamples','FiniteFraction','NonFiniteCount','FlatStepFraction', ...
    'LargeStepFraction','HasP_ACh_F','HasZ_ACh','ExactDuplicateOf', ...
    'RawField','FilteredField','ZField','PlotRequested','ReadStatus','ErrorText'};
T=cell2table(rows,'VariableNames',names);
writetable(T,fullfile(cfg.output,'ACh_SessionInventory.csv'));
Q=T(:,{'Animal','DateYYMMDD','TimeHHMMSS','Session','FullPath','ExactDuplicateOf'});
Q.Decision=repmat({'REVIEW'},height(Q),1);
Q.Reason=repmat({''},height(Q),1);
writetable(Q,fullfile(cfg.output,'ACh_ManualReviewTemplate.csv'));
D=cell2table(pairRows,'VariableNames', ...
    {'Animal','Session','ExactDuplicateOf','FullPath'});
writetable(D,fullfile(cfg.output,'ACh_ExactDuplicatePairs.csv'));
fprintf('Inventory: %d sessions; exact-duplicate pairs: %d.\n',height(T),height(D));
fprintf('Images requested for first %d eligible sessions.\n',min(N,cfg.maxSessionsToPlot));
fprintf('Output: %s\nNo data were modified or excluded.\n',cfg.output);
end

function fp=signalFingerprint(y)
% Deterministic numeric prefilter; all possible matches verified with isequaln.
% Finite mean/sum is stable for exact same array in same MATLAB session.
n=numel(y);
ix=unique(round(linspace(1,n,min(n,31))));
x=y(ix);
fin=y(isfinite(y));
if isempty(fin), stats=[NaN NaN NaN NaN];
else
    stats=[sum(fin), sum(fin.^2), min(fin), max(fin)];
end
fp=[n;numel(fin);stats(:);x(:)];
end

function v=readVector(S,name,required)
if ~isfield(S,name)
    if required,error('Missing GFP.%s',name);else,v=[];return;end
end
v=S.(name);
assert(isnumeric(v)&&isvector(v),'GFP.%s is not a numeric vector',name);
v=double(v(:));
end

function smokeTest(folder)
% A synthetic visible sine wave, saved without any graphics commands.
n=1200;t=linspace(0,10,n);y=sin(t);
cfg.panelWidth=1200;cfg.panelHeight=245;cfg.pointsPerPanel=1300;cfg.fs=NaN;
img=drawPanel(y,cfg,[10 125 55]);
p=fullfile(folder,'00_RasterSmokeTest.png');
imwrite(img,p,'png');
test=imread(p);
assert(any(test(:)~=test(1)) && mean(test(:))>100,'Raster PNG smoke test failed');
fprintf('Graphics-free smoke test saved: %s\n',p);
end

function renderSession(out,A,AF,Z,cfg,session,first,last,kind)
% 3 vertically stacked raster panels. Missing fields show a light blank panel.
p1=drawPanel(A(first:last),cfg,[20 85 200]);
p2=drawPanel(sliceOrEmpty(AF,first,last),cfg,[15 145 90]);
p3=drawPanel(sliceOrEmpty(Z,first,last),cfg,[175 45 150]);
gap=15; hdr=65; footer=25;
w=cfg.panelWidth;h=cfg.panelHeight;
img=uint8(255*ones(hdr+3*h+2*gap+footer,w,3));
img(hdr+(1:h),:,:)=p1;
img(hdr+h+gap+(1:h),:,:)=p2;
img(hdr+2*(h+gap)+(1:h),:,:)=p3;
img=writeText(img,20,12,upper(session),[20 25 35],2);
img=writeText(img,20,36,kind,[70 75 85],2);
img=writeText(img,90,hdr+10,'P_ACH', [20 85 200],2);
img=writeText(img,90,hdr+h+gap+10,'P_ACH_F',[15 145 90],2);
img=writeText(img,90,hdr+2*(h+gap)+10,'Z_ACH',[175 45 150],2);
if isfinite(cfg.fs)&&cfg.fs>0
    label=sprintf('TIME %.1f TO %.1f MIN', (first-1)/cfg.fs/60,(last-1)/cfg.fs/60);
else
    label=sprintf('SAMPLE %d TO %d | FS NOT VERIFIED',first,last);
end
img=writeText(img,20,size(img,1)-20,label,[70 75 85],2);
imwrite(img,out,'png');
end

function v=sliceOrEmpty(x,i,j)
if isempty(x),v=[];else,v=x(i:j);end
end

function img=drawPanel(y,cfg,rgb)
w=cfg.panelWidth;h=cfg.panelHeight;
img=uint8(255*ones(h,w,3));
x0=65;x1=w-25;y0=28;y1=h-35;
% axes and grid are rasterized directly to avoid MATLAB graphics.
for k=0:4
    yp=round(y0+(y1-y0)*k/4);
    img=horizontal(img,yp,x0,x1,[225 230 236]);
end
for k=0:10
    xp=round(x0+(x1-x0)*k/10);
    img=vertical(img,xp,y0,y1,[235 238 242]);
end
img=horizontal(img,y1,x0,x1,[75 80 90]);
img=vertical(img,x0,y0,y1,[75 80 90]);
if isempty(y)
    img=writeText(img,100,100,'FIELD NOT AVAILABLE',[125 130 140],2);return;
end
fin=isfinite(y);
if nnz(fin)<2
    img=writeText(img,100,100,'TOO FEW FINITE SAMPLES',[160 30 30],2);return;
end
validY=y(fin);
lim=prctile(validY,[0.5 99.5]);
if ~all(isfinite(lim))||lim(2)<=lim(1)
    lim=[min(validY) max(validY)];
end
if lim(2)<=lim(1)
    lim=lim+[-0.5 0.5];
end
pad=.08*(lim(2)-lim(1));lo=lim(1)-pad;hi=lim(2)+pad;
% Endpoint-preserving bin-median display avoids dense black plots.
n=numel(y);cnt=min(n,cfg.pointsPerPanel);
edges=round(linspace(1,n+1,cnt+1)); xx=nan(cnt,1);yy=nan(cnt,1);
for k=1:cnt
    s=edges(k);e=edges(k+1)-1;
    if e<s,continue;end
    vals=y(s:e);vals=vals(isfinite(vals));
    if isempty(vals),continue;end
    xx(k)=(s+e)/2;
    yy(k)=median(vals);
end
ok=isfinite(yy)&isfinite(xx);
px=round(x0+(xx(ok)-1)/max(n-1,1)*(x1-x0));
py=round(y1-(yy(ok)-lo)/(hi-lo)*(y1-y0));
py=max(y0,min(y1,py));
for k=1:numel(px)-1
    img=lineRaster(img,px(k),py(k),px(k+1),py(k+1),rgb);
end
% Print limits for reviewing (text bitmap stays legible without Java/GPU).
img=writeText(img,70,6,sprintf('YLIM %.3G TO %.3G',lo,hi),[90 95 105],1);
end

function img=lineRaster(img,x1,y1,x2,y2,rgb)
steps=max(abs(x2-x1),abs(y2-y1));
if steps==0
    img(y1,x1,1)=uint8(rgb(1));img(y1,x1,2)=uint8(rgb(2));img(y1,x1,3)=uint8(rgb(3));return;
end
xs=round(linspace(x1,x2,steps+1));ys=round(linspace(y1,y2,steps+1));
H=size(img,1);W=size(img,2);keep=xs>=1&xs<=W&ys>=1&ys<=H;
ind=sub2ind([H W],ys(keep),xs(keep));
for c=1:3
    plane=img(:,:,c);plane(ind)=uint8(rgb(c));img(:,:,c)=plane;
end
end

function img=horizontal(img,y,x1,x2,rgb)
for c=1:3,img(y,x1:x2,c)=rgb(c);end
end
function img=vertical(img,x,y1,y2,rgb)
for c=1:3,img(y1:y2,x,c)=rgb(c);end
end

function img=writeText(img,x,y,s,rgb,scale)
% Tiny deterministic 5x7 bitmap font; no Computer Vision/Image toolbox.
s=upper(char(s));
for a=1:numel(s)
    pat=glyph(s(a));
    for r=1:7
        for c=1:5
            if pat(r,c)
                rr=y+(r-1)*scale+(0:scale-1);
                cc=x+(c-1)*scale+(0:scale-1);
                if min(rr)>=1&&max(rr)<=size(img,1)&&min(cc)>=1&&max(cc)<=size(img,2)
                    for channel=1:3,img(rr,cc,channel)=rgb(channel);end
                end
            end
        end
    end
    x=x+6*scale;
    if x+5*scale>size(img,2),break;end
end
end

function m=glyph(ch)
% Each symbol is seven rows, five columns. Unknown characters are blank.
switch ch
case 'A', a={'01110','10001','10001','11111','10001','10001','10001'};
case 'B', a={'11110','10001','10001','11110','10001','10001','11110'};
case 'C', a={'01111','10000','10000','10000','10000','10000','01111'};
case 'D', a={'11110','10001','10001','10001','10001','10001','11110'};
case 'E', a={'11111','10000','10000','11110','10000','10000','11111'};
case 'F', a={'11111','10000','10000','11110','10000','10000','10000'};
case 'G', a={'01111','10000','10000','10111','10001','10001','01111'};
case 'H', a={'10001','10001','10001','11111','10001','10001','10001'};
case 'I', a={'11111','00100','00100','00100','00100','00100','11111'};
case 'J', a={'00111','00010','00010','00010','10010','10010','01100'};
case 'K', a={'10001','10010','10100','11000','10100','10010','10001'};
case 'L', a={'10000','10000','10000','10000','10000','10000','11111'};
case 'M', a={'10001','11011','10101','10101','10001','10001','10001'};
case 'N', a={'10001','11001','10101','10011','10001','10001','10001'};
case 'O', a={'01110','10001','10001','10001','10001','10001','01110'};
case 'P', a={'11110','10001','10001','11110','10000','10000','10000'};
case 'Q', a={'01110','10001','10001','10001','10101','10010','01101'};
case 'R', a={'11110','10001','10001','11110','10100','10010','10001'};
case 'S', a={'01111','10000','10000','01110','00001','00001','11110'};
case 'T', a={'11111','00100','00100','00100','00100','00100','00100'};
case 'U', a={'10001','10001','10001','10001','10001','10001','01110'};
case 'V', a={'10001','10001','10001','10001','10001','01010','00100'};
case 'W', a={'10001','10001','10001','10101','10101','10101','01010'};
case 'X', a={'10001','10001','01010','00100','01010','10001','10001'};
case 'Y', a={'10001','10001','01010','00100','00100','00100','00100'};
case 'Z', a={'11111','00001','00010','00100','01000','10000','11111'};
case '0', a={'01110','10001','10011','10101','11001','10001','01110'};
case '1', a={'00100','01100','00100','00100','00100','00100','01110'};
case '2', a={'01110','10001','00001','00010','00100','01000','11111'};
case '3', a={'11110','00001','00001','01110','00001','00001','11110'};
case '4', a={'00010','00110','01010','10010','11111','00010','00010'};
case '5', a={'11111','10000','10000','11110','00001','00001','11110'};
case '6', a={'01111','10000','10000','11110','10001','10001','01110'};
case '7', a={'11111','00001','00010','00100','01000','01000','01000'};
case '8', a={'01110','10001','10001','01110','10001','10001','01110'};
case '9', a={'01110','10001','10001','01111','00001','00001','11110'};
case '.', a={'00000','00000','00000','00000','00000','01100','01100'};
case '-', a={'00000','00000','00000','11111','00000','00000','00000'};
case '_', a={'00000','00000','00000','00000','00000','00000','11111'};
case '|', a={'00100','00100','00100','00100','00100','00100','00100'};
case ':', a={'00000','01100','01100','00000','01100','01100','00000'};
case '>', a={'10000','01000','00100','00010','00100','01000','10000'};
case ' ', a={'00000','00000','00000','00000','00000','00000','00000'};
otherwise,a={'00000','00000','00000','00000','00000','00000','00000'};
end
m=char(a)-'0';
end
