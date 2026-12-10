function CC_AvailabilitySummary(V,F,R,A,out)
names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa','GFP'};
states={'Awake','QuietAwake','NREM','REM'}; durations=A.durations(:)';
writetable(V,fullfile(out,'CandidateSegments.csv')); writetable(F,fullfile(out,'FileAudit.csv'));
% Include all animal/side/state/duration combinations, including zeros.
counts=cell(0,10); G=cell(0,11); M=cell(0,9);
for k=1:4
 for T=durations
  for s=1:6
   RR=R(strcmp(R.Sensor,names{s}),:); animals=unique(RR.Animal);
   X=V(strcmp(V.State,states{k}) & strcmp(V.Sensor,names{s}) & V.DurationSec==T,:);
   for i=1:height(RR)
    Y=X(strcmp(X.Animal,RR.Animal{i}) & X.Hemisphere==RR.Hemisphere(i),:);
    counts(end+1,:)={RR.Animal{i},names{s},RR.Hemisphere(i),states{k},T,height(Y),sum(Y.ValidP),sum(Y.ValidZ),sum(Y.ValidPairP),sum(Y.ValidPairZ)};
   end
   np=zeros(numel(animals),1);nc=np;nz=np;
   for i=1:numel(animals)
    Y=X(strcmp(X.Animal,animals{i}),:);
    % Unique file/time windows per animal, not hemisphere counts.
    np(i)=uniqueWindows(Y(Y.ValidP,:));nc(i)=uniqueWindows(Y(Y.ValidPairP,:));nz(i)=uniqueWindows(Y(Y.ValidZ,:));
   end
   G(end+1,:)={names{s},states{k},T,numel(animals),sum(np>0),sum(nz>0),sum(nc>0),sum(np),sum(nc),min([np;Inf]),median(np)};
   if k==1
    edges=A.occupancyEdges;
    for u=1:numel(edges)-1
     for v=1:numel(edges)-1
      Y=X(X.ValidP & X.WhiskFraction>=edges(u) & X.WhiskFraction<edges(u+1) & X.MovementFraction>=edges(v) & X.MovementFraction<edges(v+1),:);
      M(end+1,:)={names{s},T,edges(u),min(1,edges(u+1)),edges(v),min(1,edges(v+1)),numel(unique(Y.Animal)),height(Y),uniqueAnimalWindows(Y)};
     end
    end
   end
  end
 end
end
H=cell2table(counts,'VariableNames',{'Animal','Sensor','Hemisphere','State','DurationSec','Candidates','PSD_P','PSD_Z','Coherence_P','Coherence_Z'});
Q=cell2table(G,'VariableNames',{'Sensor','State','DurationSec','TotalAnimals','AnimalsPSD_P','AnimalsPSD_Z','AnimalsCoherence_P','UniqueAnimalWindowsPSD_P','UniqueAnimalWindowsCoherence_P','MinWindowsPSD_P_AllAnimals','MedianWindowsPSD_P_AllAnimals'});
O=cell2table(M,'VariableNames',{'Sensor','DurationSec','WhiskLower','WhiskUpper','MovementLower','MovementUpper','AnimalsPSD_P','HemisphereWindowsPSD_P','UniqueAnimalWindowsPSD_P'});
writetable(H,fullfile(out,'AnimalHemisphereCounts.csv'));writetable(Q,fullfile(out,'GroupCoverage.csv'));writetable(O,fullfile(out,'AwakeOccupancyCoverage.csv'));
% Compact state-wise matrices for choosing a duration at a glance.
for k=1:4
 X=Q(strcmp(Q.State,states{k}),:); n=zeros(6,numel(durations));c=n;
 for s=1:6,for t=1:numel(durations)
  y=X(strcmp(X.Sensor,names{s}) & X.DurationSec==durations(t),:);n(s,t)=y.AnimalsPSD_P;c(s,t)=y.AnimalsCoherence_P;
 end,end
 vn=arrayfun(@(t)sprintf('Sec%d',t),durations,'UniformOutput',false);
 writetable([table(names','VariableNames',{'Sensor'}) array2table(n,'VariableNames',vn)],fullfile(out,[states{k} '_PSD_Animals.csv']));
 writetable([table(names','VariableNames',{'Sensor'}) array2table(c,'VariableNames',vn)],fullfile(out,[states{k} '_Coherence_Animals.csv']));
end
save(fullfile(out,'Availability.mat'),'V','F','H','Q','O','A','R','-v7.3');
CC_AwakeMatchingSummary(V,R,A,out);
fprintf('Availability complete: %s\n',out);
end
function n=uniqueWindows(T)
n=height(unique(T(:,{'FileID','StartSec'}),'rows'));
end
function n=uniqueAnimalWindows(T)
n=height(unique(T(:,{'Animal','FileID','StartSec'}),'rows'));
end
