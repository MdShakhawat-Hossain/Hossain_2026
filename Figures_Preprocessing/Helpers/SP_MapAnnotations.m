function P=SP_MapAnnotations(cfg,P,notes,N)
% Original synchronization shifts LabVIEW first, trims both, then warps TDT.
% Rather than interpolate native optical signals, map already synchronized
% behavioral times back to native trimmed TDT time: t_native=t+dt(t).
assert(isfield(notes,'trimTime') && notes.trimTime==cfg.trimStartSec,'Synchronization trim mismatch');
assert(cfg.trimStartSec==cfg.trimEndSec,'Expected symmetric trim');
assert(isfield(notes,'trialDuration_sec'),'Missing synchronized duration');
assert(abs(notes.trialDuration_sec-numel(N.idx)/N.Fs)<0.15*60,'Native and synchronized duration mismatch');
assert(isfield(notes,'driftCorrection') && isfield(notes.driftCorrection,'enabled'),'Missing saved drift metadata');
assert(isfield(P,'notes')&&isfield(P.notes,'dsFs'),'Missing processed rate');
assert(isfield(P.data,'stimulations'),'Missing stim annotations');
assert(isempty(P.data.stimulations.OptoStim),'Unexpected optogenetic recording');
if notes.driftCorrection.enabled
 m=notes.driftCorrection.dtModel; ta=double(m.tA(:)); dt=double(m.dt_full(:));
 assert(numel(ta)==numel(dt)&&numel(ta)>1&&all(diff(ta)>0)&&all(isfinite(dt)),'Invalid saved drift model');
 P.map=@(t) t+interp1(ta,dt,min(max(t,ta(1)),ta(end)),'linear');
else
 P.map=@(t) t;
end
end
