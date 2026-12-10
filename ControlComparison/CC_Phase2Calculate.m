function CC_Phase2Calculate(cfg)
out=fullfile(cfg.outputRoot,'Phase2'); if ~isfolder(out), mkdir(out); end
signature=CC_Phase2Signature(cfg); issues=cell(0,3);
for g=1:numel(cfg.cohorts)
 C=cfg.cohorts(g);
 for a=1:numel(C.ids)
  id=C.ids{a}; folder=fullfile(C.root,id,'CombinedImaging'); cache=fullfile(out,[C.name '_' id '.mat']);
  if isfile(cache)&&~cfg.forcePhase2
   q=load(cache,'signatureSaved','D'); if isfield(q,'signatureSaved')&&isequaln(q.signatureSaved,signature)&&isempty(q.D.issues), fprintf('Reuse %s\n',id); continue; end
  end
  fprintf('Phase 2: %s / %s\n',C.name,id);
  try
   D=struct('group',C.name,'animal',id,'events',[],'transitions',[],'issues',{{}});
   hs=1:2; if strcmp(C.name,'GFP'), sel=cfg.GFPSelection.(id); switch sel, case 'LH', hs=1; case 'RH', hs=2; case 'Both', otherwise, error('Unresolved GFP selection: %s',sel); end, end
   D.hemispheres=hs;
   try, D.events=readEvents(folder,id,hs,cfg); catch ME, D.issues{end+1}=['Events: ' ME.message]; end
   try
    A=CC_Transitions(folder,id,'n',out,struct()); if isfield(A,id)&&isfield(A.(id),'Transitions'), D.transitions=A.(id).Transitions; else, D.issues{end+1}='No transitions'; end
   catch ME, D.issues{end+1}=['Transitions: ' ME.message]; end
   signatureSaved=signature; tmp=[tempname(out) '.mat']; save(tmp,'D','signatureSaved','-v7.3'); movefile(tmp,cache,'f');
   for i=1:numel(D.issues), issues(end+1,:)={C.name,id,D.issues{i}}; end %#ok<AGROW>
  catch ME, issues(end+1,:)={C.name,id,ME.message}; end %#ok<AGROW>
 end
end
writetable(cell2table(issues,'VariableNames',{'Group','Animal','Issue'}),fullfile(out,'CalculationIssues.csv'));
end
function O=readEvents(folder,id,hs,cfg)
q=load(fullfile(folder,[id '_EventData.mat']),'EventData'); E=q.EventData;
B=struct(); p=fullfile(folder,[id '_SingleBaseline.mat']); if isfile(p), q=load(p,'SingleBaseline'); B=q.SingleBaseline; end
O=struct(); tags={'P_ACh','P_NE'}; keys={'Contra','Ipsi','Auditory','WhiskShort','WhiskMedium','WhiskLong'};
for h=hs
 for k=1:numel(keys)
  O.(keys{k}){h}=struct('P',zeros(0,901),'Z',zeros(0,901),'fileID',{{}},'time',[],'state',[]);
 end
end
F=dir(fullfile(folder,'*_ProcData.mat')); M=containers.Map('KeyType','char','ValueType','any');
for i=1:numel(F)
 R=CC_ReadRecording(fullfile(folder,F(i).name)); m=struct('ok',R.optoKnown&&~R.hasOpto&&R.stimKnown,'stim',vertcat(R.stim{:}),'states',R.states,'date',R.date); M(R.fileID)=m;
end
for h=hs
 for et={'stim','whisk'}
  type=et{1}; if ~isfield(E.GFP,tags{h})||~isfield(E.GFP.(tags{h}),type), continue; end
  N=E.GFP.(tags{h}).(type); X=double(N.data); t=(0:size(X,1)-1)/N.samplingRate-N.epoch.offset;
  assert(N.samplingRate==30&&numel(t)==901&&abs(t(1)+15)<1e-8,'Unexpected EventData sampling/epoch');
  assert(size(X,2)==numel(N.fileIDs)&&numel(N.eventTime)==numel(N.fileIDs),'Event identity mismatch');
  for j=1:size(X,2)
   fid=char(N.fileIDs{j}); onset=N.eventTime(j); if ~isKey(M,fid)||~isfinite(onset), continue; end; m=M(fid); if ~m.ok, continue; end
   if strcmp(type,'stim')
    sol=char(N.solenoidName{j}); if strcmpi(sol,'AudSol'), k=3; elseif strcmpi(sol,'LPadSol'), k=1+(h==1); elseif strcmpi(sol,'RPadSol'), k=1+(h==2); else, continue; end
   else
    if any(abs(m.stim-onset)<=5)||~isfield(N,'duration'), continue; end
    dur=N.duration(j); bin=find(dur>=cfg.whiskBounds(1:end-1)&dur<cfg.whiskBounds(2:end),1); if isempty(bin), continue; end; k=3+bin;
   end
   x=X(:,j)'; if any(~isfinite(x)), continue; end
   x=x-mean(x(t>=cfg.eventBaseline(1)&t<cfg.eventBaseline(2))); z=nan(size(x));
   if isfield(B,'global')
    day=ConvertDate_FP(m.date); if isfield(B.global,day), st=B.global.(day).stats; if isfield(st,'GFP')&&isfield(st.GFP,tags{h}), sd=st.GFP.(tags{h}).std; if isfinite(sd)&&sd>0, z=x/sd; end, end, end
   end
   V=O.(keys{k}){h}; V.P(end+1,:)=x; V.Z(end+1,:)=z; V.fileID{end+1,1}=fid; V.time(end+1,1)=onset; b=floor(onset/cfg.binSec)+1; state=0; if b>=1&&b<=numel(m.states), state=m.states(b); end; V.state(end+1,1)=state; O.(keys{k}){h}=V;
  end
 end
end
end
