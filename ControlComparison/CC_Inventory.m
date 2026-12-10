function CC_Inventory(cfg)
% Inspect all source files, retaining missing/error entries in the log.
out=fullfile(cfg.outputRoot,'Inventory'); if ~isfolder(out), mkdir(out); end
rows={}; candidates={}; problems={};
for g=1:numel(cfg.cohorts)
    C=cfg.cohorts(g);
    for a=1:numel(C.ids)
        id=C.ids{a}; folder=fullfile(C.root,id,'CombinedImaging'); D=dir(fullfile(folder,'*_ProcData.mat'));
        fprintf('Inventory: %s / %s (%d files)\n',C.name,id,numel(D));
        if isempty(D), problems(end+1,:)={C.name,id,'','No ProcData files'}; end %#ok<AGROW>
        for k=1:numel(D)
            try
                R=CC_ReadRecording(fullfile(D(k).folder,D(k).name));
                assert(strcmp(R.animal,id),'Filename animal does not match folder');
                for h=1:2
                    sides={'LH','RH'}; x=R.P{h}; z=R.Z{h}; y=R.CBV{h};
                    dur=stateDur(R,0,R.duration,cfg.binSec);
                    rows(end+1,:)={C.name,id,R.date,R.fileID,sides{h},R.Fs,R.duration,numel(x),numel(z),numel(y), ...
                        nnz(~isfinite(x)),nnz(~isfinite(z)),nnz(~isfinite(y)),dur(1),dur(2),dur(3),dur(4), ...
                        countStim(R,1),countStim(R,2),countStim(R,3),R.hasOpto,R.optoKnown,numel(R.whiskTimes),R.baselineFile}; %#ok<AGROW>
                end
                if R.hasOpto || ~R.optoKnown || ~R.stimKnown, continue; end
                N=max(cellfun(@numel,R.P)); last=min(R.duration,N/R.Fs)-cfg.windowSec;
                starts=0:60:last; starts=starts(1:min(numel(starts),cfg.maxCandidateWindowsPerFile));
                for t=starts
                    d=stateDur(R,t,t+cfg.windowSec,cfg.binSec);
                    n=cellfun(@(x)nnz(isfinite(x)&x>=t&x<t+cfg.windowSec),R.stim);
                    validSides=cellfun(@(x)numel(x)>=round((t+cfg.windowSec)*R.Fs)&&all(isfinite(x(round(t*R.Fs)+1:round((t+cfg.windowSec)*R.Fs)))),R.P);
                    candidates(end+1,:)={C.name,id,R.date,R.fileID,t/60,(t+cfg.windowSec)/60,d(1),d(2),d(3),d(4),n(1),n(2),n(3),validSides(1),validSides(2)}; %#ok<AGROW>
                end
            catch ME
                problems(end+1,:)={C.name,id,D(k).name,ME.message}; %#ok<AGROW>
            end
        end
    end
end
write(rows,{'Group','Animal','Date','FileID','Hemisphere','Fs','DurationSec','PercentN','ZScoreN','CBVN','PercentNonfinite','ZScoreNonfinite','CBVNonfinite','AwakeSec','NREMSec','REMSec','UnknownSec','LeftStimN','RightStimN','AuditoryStimN','HasOpto','OptoFieldKnown','WhiskN','BaselineFileExists'},fullfile(out,'RecordingInventory.csv'));
write(candidates,{'Group','Animal','Date','FileID','StartMin','EndMin','AwakeSec','NREMSec','REMSec','UnknownSec','LeftStimN','RightStimN','AuditoryStimN','LHFinite','RHFinite'},fullfile(out,'RepresentativeCandidates.csv'));
write(problems,{'Group','Animal','File','Reason'},fullfile(out,'InventoryIssues.csv'));
end
function n=countStim(R,i)
if R.stimKnown, n=nnz(isfinite(R.stim{i})); else, n=NaN; end
end
function d=stateDur(R,t0,t1,b)
d=zeros(1,4); edges=(0:numel(R.states)-1)'*b; w=max(0,min(edges+b,t1)-max(edges,t0));
for s=1:3, d(s)=sum(w(R.states==s)); end
d(4)=max(0,t1-t0-sum(d(1:3)));
end
function write(rows,names,path)
if isempty(rows), rows=cell(0,numel(names)); end
writetable(cell2table(rows,'VariableNames',names),path);
end
