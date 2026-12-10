function RunAChOnePassQC()
% One-pass ACh QC for the manuscript cohort, MATLAB R2023b.
% Reads exact ProcData paths; does NOT fit, filter, modify or exclude data.
% Writes graphics-free PNGs, numeric flags, and a manual decision sheet.
% No figure/plot/exportgraphics/OpenGL dependencies.

cfg.root = 'D:\NEACh';
cfg.out  = 'D:\ACh_OnePass_QC';
cfg.animals = {'NEACh009','NEACh010','NEACh011', ...
    'NEAChChR2002','NEAChGi001','NEAChGi002'};
cfg.daysPerPage=4;
cfg.tileW=455; cfg.tileH=236; cfg.gap=14;
cfg.headerH=80; cfg.leftW=115;
% Quantitative screening flags; these do NOT imply exclusion.
cfg.flagFlat=0.02; cfg.flagJump=0.001;
cfg.flagStartShiftMAD=5; cfg.flagDisplayClip=0.005;

assert(isfolder(cfg.root),'Data folder does not exist: %s',cfg.root);
if ~isfolder(cfg.out),mkdir(cfg.out);end
smoke=uint8(255*ones(90,800,3));
smoke=writeText(smoke,20,25,'ONE PASS ACh QC 12345',[20 90 170],3);
imwrite(smoke,fullfile(cfg.out,'00_PNG_Test.png'));

allRows=cell(0,17); daysRows=cell(0,5); expected=0; processed=0;
for ia=1:numel(cfg.animals)
    animal=cfg.animals{ia};
    folder=fullfile(cfg.root,animal,'CombinedImaging');
    if ~isfolder(folder)
        warning('MISSING ANIMAL FOLDER: %s',folder);
        continue
    end
    files=dir(fullfile(folder,[animal '_*_ProcData.mat']));
    [~,ix]=sort({files.name});files=files(ix);
    expected=expected+numel(files);
    if isempty(files),warning('NO DATA: %s',animal);continue;end
    % All of an animal's sessions are loaded once for consistent per-animal axes.
    rec=struct('animal',{},'date',{},'time',{},'session',{},'path',{}, ...
        'P',{},'Z',{},'status',{},'error',{},'numSamples',{}, ...
        'nonFinite',{},'flatFrac',{},'jumpFrac',{},'startShiftMAD',{}, ...
        'clipFrac',{},'flags',{});
    for i=1:numel(files)
        f=files(i);fullpath=fullfile(f.folder,f.name);
        [dateStr,timeStr]=parseName(f.name,animal);
        v=struct('animal',animal,'date',dateStr,'time',timeStr, ...
            'session',erase(f.name,'_ProcData.mat'),'path',fullpath, ...
            'P',[],'Z',[],'status','OK','error','', ...
            'numSamples',0,'nonFinite',NaN,'flatFrac',NaN, ...
            'jumpFrac',NaN,'startShiftMAD',NaN,'clipFrac',NaN,'flags','');
        try
            S=load(fullpath,'ProcData');
            G=S.ProcData.data.GFP;
            assert(isfield(G,'P_ACh') && isfield(G,'Z_ACh'), ...
                'Required GFP.P_ACh or GFP.Z_ACh missing');
            assert(isnumeric(G.P_ACh) && isvector(G.P_ACh) && ...
                isnumeric(G.Z_ACh) && isvector(G.Z_ACh),'ACh field not numeric vector');
            v.P=double(G.P_ACh(:));v.Z=double(G.Z_ACh(:));
            assert(numel(v.P)==numel(v.Z) && numel(v.P)>1,'ACh lengths differ or empty');
            v.numSamples=numel(v.P);
            v.nonFinite=nnz(~isfinite(v.P)|~isfinite(v.Z));
            [v.flatFrac,v.jumpFrac,v.startShiftMAD]=basicQC(v.P);
            processed=processed+1;
        catch ME
            v.status='ERROR';v.error=ME.message;
            warning('%s: %s',f.name,ME.message);
        end
        rec(end+1)=v; %#ok<AGROW>
    end
    valid=strcmp({rec.status},'OK');
    if any(valid)
        Pall=vertcat(rec(valid).P);Zall=vertcat(rec(valid).Z);
        pLim=quantileLimits(Pall);zLim=quantileLimits(Zall);
    else
        pLim=[-1 1];zLim=[-1 1];
    end
    for i=1:numel(rec)
        if strcmp(rec(i).status,'ERROR')
            rec(i).flags='READ_ERROR';
            continue
        end
        p=rec(i).P;z=rec(i).Z;
        isP=isfinite(p);isZ=isfinite(z);
        rec(i).clipFrac=mean((p(isP)<pLim(1))|(p(isP)>pLim(2)));
        rec(i).clipFrac=max(rec(i).clipFrac,mean((z(isZ)<zLim(1))|(z(isZ)>zLim(2))));
        flags={};
        if rec(i).nonFinite>0,flags{end+1}='NONFINITE';end %#ok<AGROW>
        if rec(i).flatFrac>cfg.flagFlat,flags{end+1}='FLAT';end %#ok<AGROW>
        if rec(i).jumpFrac>cfg.flagJump,flags{end+1}='JUMPS';end %#ok<AGROW>
        if rec(i).startShiftMAD>cfg.flagStartShiftMAD,flags{end+1}='START_SHIFT';end %#ok<AGROW>
        if rec(i).clipFrac>cfg.flagDisplayClip,flags{end+1}='CLIPPED_ON_SHARED_SCALE';end %#ok<AGROW>
        if isempty(flags),rec(i).flags='NONE';else,rec(i).flags=strjoin(flags,';');end
    end
    dateKeys=unique({rec.date},'stable');
    pageCount=ceil(numel(dateKeys)/cfg.daysPerPage);
    for page=1:pageCount
        first=(page-1)*cfg.daysPerPage+1;
        last=min(page*cfg.daysPerPage,numel(dateKeys));
        useDates=dateKeys(first:last);
        dst=fullfile(cfg.out,sprintf('%s_ACh_MultiDay_Page%02d.png',animal,page));
        makeAnimalPage(dst,animal,page,pageCount,rec,useDates,pLim,zLim,cfg);
        fprintf('Wrote %s\n',dst);
    end
    for id=1:numel(dateKeys)
        d=dateKeys{id};rr=rec(strcmp({rec.date},d));
        flags=sum(~strcmp({rr.flags},'NONE'));
        daysRows(end+1,:)={animal,d,numel(rr),flags, ...
            sprintf('%s_ACh_MultiDay_Page%02d.png',animal,ceil(id/cfg.daysPerPage))}; %#ok<AGROW>
    end
    for i=1:numel(rec)
        v=rec(i);
        allRows(end+1,:)={v.animal,v.date,v.time,v.session,v.path, ...
            v.numSamples,v.nonFinite,v.flatFrac,v.jumpFrac, ...
            v.startShiftMAD,v.clipFrac,v.flags,v.status,v.error, ...
            'P_ACh','Z_ACh','REVIEW'}; %#ok<AGROW>
    end
end
names={'Animal','DateYYMMDD','TimeHHMMSS','Session','FullPath', ...
    'NumSamples','NonFiniteCount','FlatStepFraction','LargeStepFraction', ...
    'StartShiftInMAD','FractionOutsideAnimalDisplayLimits','QCFlags', ...
    'ReadStatus','ErrorText','PField','ZField','SuggestedDecision'};
T=cell2table(allRows,'VariableNames',names);
if ~isempty(T),T=sortrows(T,{'Animal','DateYYMMDD','TimeHHMMSS'});end
writetable(T,fullfile(cfg.out,'01_SessionQC_Flags.csv'));
D=cell2table(daysRows,'VariableNames',{'Animal','DateYYMMDD','SessionCount','FlaggedCount','PageFile'});
writetable(D,fullfile(cfg.out,'02_DailyOverview.csv'));
reviewPath=fullfile(cfg.out,'03_ManualDecisions.csv');
if ~isfile(reviewPath)
    Q=T(:,{'Animal','DateYYMMDD','TimeHHMMSS','Session','FullPath','QCFlags'});
    Q.Decision=repmat({'REVIEW'},height(Q),1);
    Q.Reason=repmat({''},height(Q),1);
    writetable(Q,reviewPath);
else
    fprintf('Existing manual decisions preserved; not overwritten: %s\n',reviewPath);
end
fprintf('\nDONE: %d files found, %d read; %d day rows; %d flagged sessions.\n', ...
    expected,processed,height(D),sum(~strcmp(T.QCFlags,'NONE')));
fprintf('Output: %s\nNo data modified or excluded. No model fitting.\n',cfg.out);
end

function [dateStr,timeStr]=parseName(name,animal)
name=erase(name,'_ProcData.mat');
pat=['^' regexptranslate('escape',animal) '_(\d{6})_(\d{2})_(\d{2})_(\d{2})$'];
tok=regexp(name,pat,'tokens','once');
if isempty(tok),dateStr='UNKNOWN';timeStr='UNKNOWN';
else,dateStr=tok{1};timeStr=[tok{2} ':' tok{3} ':' tok{4}];end
end

function [flatFrac,jumpFrac,shiftMAD]=basicQC(p)
p=p(:);p=p(isfinite(p));
if numel(p)<3,flatFrac=NaN;jumpFrac=NaN;shiftMAD=NaN;return;end
d=diff(p);
flatFrac=mean(abs(d)<1e-12);
m=median(d);madD=median(abs(d-m));
if madD==0,jumpFrac=mean(abs(d)>1e-12);
else,jumpFrac=mean(abs(d-m)>12*1.4826*madD);end
n=numel(p);k=max(1,floor(n*0.10));
base=median(p(k+1:end));sd=median(abs(p(k+1:end)-base));
shiftMAD=abs(median(p(1:k))-base)/max(1.4826*sd,1e-9);
end

function lim=quantileLimits(x)
% Robust 0.5%% and 99.5%% limits. Explicit scalar calculations avoid
% MATLAB implicit expansion from mixing row and column vectors.
x=double(x(:));
x=x(isfinite(x));
if isempty(x), lim=[-1, 1]; return; end
x=sort(x);
n=numel(x);
q=[0.005, 0.995];
lim=zeros(1,2);
for t=1:2
    pos=1+(n-1)*q(t);
    il=floor(pos);
    ih=ceil(pos);
    alpha=pos-il;
    lim(t)=(1-alpha)*x(il)+alpha*x(ih);
end
lim=reshape(lim,1,2);
if ~all(isfinite(lim))
    lim=[-1 1];
elseif lim(2)<=lim(1)
    scale=max(1,abs(lim(1)));
    lim=lim(1)+[-scale scale];
end
pad=0.05*(lim(2)-lim(1));
lim=[lim(1)-pad, lim(2)+pad];
assert(isequal(size(lim),[1 2]) && lim(2)>lim(1), ...
    'Invalid quantile display limits');
end

function makeAnimalPage(out,animal,page,total,rec,dates,pLim,zLim,cfg)
% Animal page = rows of days x 4 columns (one per recording session).
numDays=numel(dates);w=cfg.leftW+4*(cfg.tileW+cfg.gap)+cfg.gap;
h=cfg.headerH+numDays*(cfg.tileH+cfg.gap)+cfg.gap;
img=uint8(255*ones(h,w,3));
img=writeText(img,18,14,[animal ' ACh MULTIDAY QC'],[15 30 55],3);
img=writeText(img,18,51,sprintf('PAGE %d OF %d  BLUE P_ACH  MAGENTA Z_ACH  SESSION SAMPLE POSITION  (FS UNVERIFIED)',page,total),[65 70 80],1);
for d=1:numDays
    date=dates{d};dayRec=rec(strcmp({rec.date},date));
    y=cfg.headerH+(d-1)*(cfg.tileH+cfg.gap);
    img=writeText(img,14,y+8,date,[20 40 65],2);
    img=writeText(img,14,y+39,sprintf('%d SESSIONS',numel(dayRec)),[70 75 85],1);
    if numel(dayRec)>4
        warning('%s %s: >4 sessions; only first 4 shown on this page; all in CSV',animal,date);
    end
    for j=1:min(4,numel(dayRec))
        r=dayRec(j);x=cfg.leftW+(j-1)*(cfg.tileW+cfg.gap);
        tile=oneSessionTile(r,pLim,zLim,cfg);
        img(y+(1:cfg.tileH),x+(1:cfg.tileW),:)=tile;
    end
end
imwrite(img,out,'png');
end

function tile=oneSessionTile(r,pLim,zLim,cfg)
w=cfg.tileW;h=cfg.tileH;
tile=uint8(255*ones(h,w,3));
tile=writeText(tile,10,8,r.time,[25 35 55],2);
if ~strcmp(r.flags,'NONE')
    tile=writeText(tile,180,9,'FLAGGED',[160 60 40],2);
else
    tile=writeText(tile,180,9,'CHECK',[70 100 80],2);
end
if strcmp(r.status,'ERROR')
    tile=writeText(tile,10,110,'READ ERROR',[180 45 45],2);return;
end
p=strip(r.P,pLim,[25 85 200],w,90,500);
z=strip(r.Z,zLim,[175 45 150],w,90,500);
tile(30:119,:,:)=p;
tile(143:232,:,:)=z;
tile=writeText(tile,10,32,'P',[25 85 200],1);
tile=writeText(tile,10,145,'Z',[175 45 150],1);
end

function img=strip(v,lim,col,w,h,maxSamples)
img=uint8(255*ones(h,w,3));
x0=30;x1=w-9;y0=4;y1=h-12;
for k=0:4
    yy=round(y0+(y1-y0)*k/4);img=horizontal(img,yy,x0,x1,[235 239 244]);
end
for k=0:4
    xx=round(x0+(x1-x0)*k/4);img=vertical(img,xx,y0,y1,[239 242 246]);
end
img=horizontal(img,y1,x0,x1,[90 95 100]);
if isempty(v),return;end
v=v(:);n=numel(v);cnt=min(maxSamples,n);
edges=round(linspace(1,n+1,cnt+1));mid=nan(cnt,1);lo=mid;hi=mid;
for k=1:cnt
    i=edges(k);j=edges(k+1)-1;
    if j<i,continue;end
    chunk=v(i:j);chunk=chunk(isfinite(chunk));
    if isempty(chunk),continue;end
    mid(k)=median(chunk);lo(k)=min(chunk);hi(k)=max(chunk);
end
prevX=NaN;prevY=NaN;
for k=1:cnt
    if ~isfinite(mid(k)),prevX=NaN;continue;end
    x=round(x0+(k-1)/max(cnt-1,1)*(x1-x0));
    yymin=valueToPixel(lo(k),lim,y0,y1);
    yymax=valueToPixel(hi(k),lim,y0,y1);
    img=vertical(img,x,min(yymin,yymax),max(yymin,yymax),[210 214 223]);
    y=valueToPixel(mid(k),lim,y0,y1);
    if isfinite(prevX)
        img=lineRaster(img,prevX,prevY,x,y,col);
    end
    prevX=x;prevY=y;
end
end
function y=valueToPixel(x,lim,y0,y1)
y=max(y0,min(y1,round(y1-(x-lim(1))/diff(lim)*(y1-y0))));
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
