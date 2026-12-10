function R = CC_ReadRecording(path)
% Standard read-only adapter. Unknown/missing data remain unknown, not zero.
S=load(path,'ProcData'); assert(isfield(S,'ProcData'),'Missing ProcData: %s',path);
P=S.ProcData; [~,name]=fileparts(path);
tok=regexp(name,'^([^_]+)_(.+)_ProcData$','tokens','once');
assert(~isempty(tok),'Unexpected filename: %s',name);
R.animal=tok{1}; R.fileID=tok{2}; R.path=path;
R.date=regexp(R.fileID,'^[^_]+','match','once');
R.Fs=double(P.notes.dsFs); assert(isscalar(R.Fs)&&isfinite(R.Fs)&&R.Fs>0,'Invalid sampling rate');
R.duration=double(P.notes.trialDuration_sec);
assert(isscalar(R.duration)&&isfinite(R.duration)&&R.duration>0,'Invalid duration');
R.P={vec(P,{'data','GFP','P_ACh'}),vec(P,{'data','GFP','P_NE'})};
R.Z={vec(P,{'data','GFP','Z_ACh'}),vec(P,{'data','GFP','Z_NE'})};
R.CBV={vec(P,{'data','CBV','P_ACh'}),vec(P,{'data','CBV','P_NE'})};
R.whisk=vec(P,{'data','binWhiskerAngle'}); R.force=vec(P,{'data','binForceSensor'});
R.stimKnown=has(P,{'data','stimulations','LPadSol'}) && has(P,{'data','stimulations','RPadSol'}) && has(P,{'data','stimulations','AudSol'});
R.stim={vec(P,{'data','stimulations','LPadSol'}),vec(P,{'data','stimulations','RPadSol'}),vec(P,{'data','stimulations','AudSol'})};
R.optoKnown=has(P,{'data','stimulations','OptoStim'});
R.hasOpto=~isempty(vec(P,{'data','stimulations','OptoStim'}));
A=vec(P,{'sleep','logicals','Manual','awakeLogical'}); N=vec(P,{'sleep','logicals','Manual','nremLogical'}); M=vec(P,{'sleep','logicals','Manual','remLogical'});
R.states=[];
if ~isempty(A)&&numel(A)==numel(N)&&numel(A)==numel(M)
    L=[A N M]; valid=all(ismember(L,[0 1]),2)&sum(L,2)==1;
    R.states=zeros(size(A)); R.states(valid)=L(valid,:)*(1:3)';
end
R.whiskTimes=vec(P,{'flags','whisk','eventTime'}); R.whiskDur=vec(P,{'flags','whisk','duration'});
R.baselineFile=isfile(fullfile(fileparts(path),[R.animal '_SingleBaseline.mat']));
end
function tf=has(S,p)
[~,tf]=get(S,p);
end
function x=vec(S,p)
[x,ok]=get(S,p); if ~ok || ~(isnumeric(x)||islogical(x)) || (~isvector(x)&&~isempty(x)), x=[]; else, x=double(x(:)); end
end
function [x,ok]=get(S,p)
x=S; ok=true;
for k=1:numel(p)
    if ~isstruct(x)||~isfield(x,p{k}), x=[]; ok=false; return; end
    x=x.(p{k});
end
end
