function CC_AwakeMatchingSummary(V,R,A,out)
% Availability of common joint occupancy strata; no response-based selection.
% Counts are unique within animal (bilateral recordings do not double counts).
% A cell with all animals represented is a potential matched stratum, not a
% claim that the continuous distributions inside the cell are identical.
names={'NE','NE mutant','ACh','ACh mutant','CaMKIIa','GFP'};
edges=A.occupancyEdges; rows=cell(0,11); summary=cell(0,10);
for T=intersect(A.durations(:)',[60 300],'stable')
 X=V(strcmp(V.State,'Awake')&V.DurationSec==T&isfinite(V.WhiskFraction)&isfinite(V.MovementFraction),:);
 for u=1:numel(edges)-1
  for v=1:numel(edges)-1
   Y=X(X.WhiskFraction>=edges(u)&X.WhiskFraction<edges(u+1)&X.MovementFraction>=edges(v)&X.MovementFraction<edges(v+1),:);
   nP=zeros(1,6);nC=nP;total=nP;minP=inf;minC=inf;
   for s=1:6
    ids=unique(R.Animal(strcmp(R.Sensor,names{s})));total(s)=numel(ids);
    for a=1:numel(ids)
     Z=Y(strcmp(Y.Sensor,names{s})&strcmp(Y.Animal,ids{a}),:);
     p=count(Z(Z.ValidP,:));z=count(Z(Z.ValidZ,:));c=count(Z(Z.ValidPairP,:));
     both=count(Z(Z.ValidP&Z.ValidZ&Z.ValidPairP,:));
     rows(end+1,:)={names{s},ids{a},T,edges(u),min(1,edges(u+1)),edges(v),min(1,edges(v+1)),p,z,c,both}; %#ok<AGROW>
     nP(s)=nP(s)+(p>0);nC(s)=nC(s)+(c>0);minP=min(minP,p);minC=min(minC,c);
    end
   end
   summary(end+1,:)={T,edges(u),min(1,edges(u+1)),edges(v),min(1,edges(v+1)),sum(nP>0),sum(nC>0),sum(nP==total),minP,minC}; %#ok<AGROW>
  end
 end
end
P=cell2table(rows,'VariableNames',{'Sensor','Animal','DurationSec','WhiskLower','WhiskUpper','MovementLower','MovementUpper','PSD_P_Windows','PSD_Z_Windows','Coherence_P_Windows','AllModesWindows'});
S=cell2table(summary,'VariableNames',{'DurationSec','WhiskLower','WhiskUpper','MovementLower','MovementUpper','GroupsWithPSD','GroupsWithCoherence','GroupsWithFullPSDRoster','MinPSDWindowsPerAnimal','MinCoherenceWindowsPerAnimal'});
writetable(P,fullfile(out,'AwakeMatchingByAnimal.csv'));writetable(S,fullfile(out,'CommonAwakeStrata.csv'));
end
function n=count(T)
n=height(unique(T(:,{'FileID','StartSec'}),'rows'));
end
