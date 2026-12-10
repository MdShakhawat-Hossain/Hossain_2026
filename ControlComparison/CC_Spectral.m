function CC_Spectral(cfg,mode)
% Multitaper spectra on matched fluorescence/CBV segments; equal animal weights.
% Chronux coherencyc returns complex cross-spectrum and autospectra.
if nargin<2,mode='all';end
out=fullfile(cfg.outputRoot,'Phase4','Spectral'); if ~isfolder(out),mkdir(out);end
cache=fullfile(out,'AnimalSpectra.mat');
names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa','GFP'};
conds={'Rest','NREM','REM','Alert','Asleep','All','Stim'};
if ~strcmp(mode,'replot')
 assert(exist('coherencyc','file')~=0&&exist('mtspectrumc','file')~=0,'Add Chronux to MATLAB path first.');
 S=struct('animal',{},'group',{},'side',{},'condition',{},'setting',{},'f',{},'P',{},'Z',{},'C',{},'n',{},'nz',{});
 segments=cell(0,6);issues=cell(0,3);
 for g=1:numel(cfg.cohorts)
  cohort=cfg.cohorts(g);
  for a=1:numel(cohort.ids)
   id=cohort.ids{a};fprintf('Spectral: %s\n',id); folder=fullfile(cohort.root,id,'CombinedImaging');
   F=dir(fullfile(folder,'*_ProcData.mat'));hs=1:2;
   if g==4, switch cfg.GFPSelection.(id),case 'LH',hs=1;case 'RH',hs=2;case 'Both',otherwise,error('Unknown GFP selection');end,end
   A=cell(2,7,2);
   if isempty(F),issues(end+1,:)={id,'','No ProcData files'};end
   for j=1:numel(F)
    try
     R=CC_ReadRecording(fullfile(folder,F(j).name));
     if ~R.optoKnown||R.hasOpto||~R.stimKnown,issues(end+1,:)={id,R.fileID,'Opto or unknown stimulation metadata'};continue;end
     assert(abs(R.Fs-30)<1e-8,'Expected 30 Hz processed samples');
     W=windows(R,cfg); st=vertcat(R.stim{:}); %#ok<NASGU>
     for k=1:7
      for r=1:size(W{k},1)
       t0=W{k}(r,1);T=W{k}(r,2);ix=round(t0*R.Fs)+(1:round(T*R.Fs));
       for h=hs
        x=R.P{h};y=R.CBV{h};z=R.Z{h};
        if isempty(ix)||ix(end)>min(numel(x),numel(y)),continue;end
        x=x(ix);y=y(ix);if any(~isfinite(x))||any(~isfinite(y))||std(x)==0||std(y)==0,continue;end
        validZ=ix(end)<=numel(z);if validZ,z=z(ix);validZ=all(isfinite(z))&&std(z)>0;end
        segments(end+1,:)={id,R.fileID,h,conds{k},t0,T};
        for v=1:2
         tap=cfg.spectral.oldTapers(k,:);if v==2,tap=cfg.spectral.newTapers(k,:);end
         p=struct('Fs',R.Fs,'tapers',tap,'pad',1,'fpass',[0 1],'trialave',1,'err',0);
         [~,~,sxy,sxx,syy,f]=coherencyc(detrend(x,0),detrend(y,0),p);
         f=f(:);sxx=sxx(:);syy=syy(:);sxy=sxy(:);
         if isempty(A{h,k,v}),A{h,k,v}=struct('f',f,'xx',zeros(size(f)),'yy',zeros(size(f)),'xy',zeros(size(f)),'zz',zeros(size(f)),'n',0,'nz',0);end
         b=A{h,k,v};assert(isequal(b.f,f),'Frequency grid mismatch');
         b.xx=b.xx+sxx;b.yy=b.yy+syy;b.xy=b.xy+sxy;b.n=b.n+1;
         if validZ,[zz,fz]=mtspectrumc(detrend(z,0),p);assert(isequal(f,fz(:)),'Z frequency grid mismatch');b.zz=b.zz+zz(:);b.nz=b.nz+1;end
         A{h,k,v}=b;
        end
       end
      end
     end
    catch ME
     issues(end+1,:)={id,F(j).name,ME.message}; warning('%s: %s',F(j).name,ME.message);
    end
   end
   for h=hs
    sg=g+2;if g==1,sg=5-2*h;elseif g==2,sg=6-2*h;end
    for k=1:7,for v=1:2
     b=A{h,k,v};if isempty(b),continue;end
     C=abs(b.xy)./sqrt(b.xx.*b.yy);C(~isfinite(C))=NaN;C=min(C,1);
     Z=nan(size(b.f));if b.nz>0,Z=b.zz/b.nz;end
     S(end+1)=struct('animal',id,'group',sg,'side',h,'condition',k,'setting',v,'f',b.f,'P',b.xx/b.n,'Z',Z,'C',C,'n',b.n,'nz',b.nz);
    end,end
   end
  end
 end
 settings=cfg.spectral;save(cache,'S','settings','names','conds','-v7.3');
 writetable(cell2table(segments,'VariableNames',{'Animal','FileID','Hemisphere','Condition','StartSec','DurationSec'}),fullfile(out,'Segments.csv'));
 writetable(cell2table(issues,'VariableNames',{'Animal','File','Issue'}),fullfile(out,'Issues.csv'));
else
 q=load(cache);S=q.S;assert(isequaln(q.settings,cfg.spectral),'Spectral settings changed; recalculate.');
end
assert(~isempty(S),'No valid spectra. See Issues.csv.');
CC_SpectralPlots(S,cfg,out,names,conds);
end
function W=windows(R,cfg)
% File-local, no concatenation. Short sleep: first fixed duration of each bout.
W=repmat({zeros(0,2)},1,7);Fs=R.Fs;st=vertcat(R.stim{:});
L=R.states(:);D=min(R.duration,max(cellfun(@numel,R.P))/Fs);bin=cfg.binSec;
for k=2:3
 d=diff([false;L==k;false]);a=find(d==1);b=find(d==-1)-1;T=cfg.spectral.duration(k);
 for i=1:numel(a)
  t=(a(i)-1)*bin;if (b(i)-a(i)+1)*bin>=T&&t+T<=D&&~any(st>=t&st<t+T),W{k}(end+1,:)=[t T];end
 end
end
% Rest proxy: awake, zero whisk/force activity, sensory onset distance >10 s.
% Explicitly not a reuse of legacy RestData episode selection.
T=10;
if cfg.spectral.includeRest&&numel(R.whisk)>=floor(D*Fs)&&numel(R.force)>=floor(D*Fs)
 for t=0:T:D-T
  ix=round(t*Fs)+(1:round(T*Fs));ib=floor(t/bin)+1:ceil((t+T)/bin);
  if isempty(ib)||ib(end)>numel(L)||~all(L(ib)==1),continue;end
  w=R.whisk(ix);m=R.force(ix);
  if all(isfinite(w))&&all(isfinite(m))&&all(w<=.5)&&all(m<=.5)&&~any(st>=t-10&st<=t+T+10),W{1}(end+1,:)=[t T];end
 end
end
T=900;
for t=0:T:D-T
 stim=any(st>=t&st<t+T);
 if stim,W{7}(end+1,:)=[t T];continue;end
 W{6}(end+1,:)=[t T];ib=floor(t/bin)+1:ceil((t+T)/bin);
 if ib(end)>numel(L)||any(L(ib)==0),continue;end
 if sum(L(ib)==1)*bin>=cfg.spectral.alertSec,W{4}(end+1,:)=[t T];end
 if sum(ismember(L(ib),[2 3]))*bin>=cfg.spectral.asleepSec,W{5}(end+1,:)=[t T];end
end
end
