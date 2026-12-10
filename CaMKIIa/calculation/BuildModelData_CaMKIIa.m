function ModelData=BuildModelData_CaMKIIa(meanFile,outputFile)
% Converts saved event/transition population means to physical-hemisphere
% animal-level model inputs. Never inflates the number of independent mice.
S=load(meanFile); branch='panels';
if isfield(S,'PopEventStats'), P=S.PopEventStats;
elseif isfield(S,'PopTransitionStats'), P=S.PopTransitionStats; branch='transitions';
else, error('Expected an event or transition mean export: %s',meanFile); end
ModelData=struct('source',meanFile,'panels',struct(),'excludedPanels',{{}});
for panel=string(fieldnames(P.(branch)))'
    Q=P.(branch).(panel);
    if ~isfield(Q,'pairedEntries')||isempty(Q.pairedEntries)
        ModelData.excludedPanels{end+1}=char(panel); continue;
    end
    for side=["Left","Right"]
        E=Q.pairedEntries(string({Q.pairedEntries.Hemisphere})==side);
        if isempty(E), continue; end
        ids=unique(string({E.AnimalID}),'stable'); X=[]; Y=[]; Z=[]; entries=struct('AnimalID',{},'NTrials',{});
        for id=ids
            e=E(string({E.AnimalID})==id);
            X(end+1,:)=mean(vertcat(e.CaMKIIa),1);
            Y(end+1,:)=mean(vertcat(e.CBV),1);
            Z(end+1,:)=mean(vertcat(e.PupilZ),1);
            entries(end+1)=struct('AnimalID',char(id),'NTrials',numel(e)); %#ok<AGROW>
        end
        t=double(Q.time(:)); dt=diff(t);
        assert(all(dt>0)&&max(abs(dt-median(dt)))<1e-8,'Uniform time grid required.');
        D=struct('time',t,'CaMKIIa',mean(X,1)','CBV',mean(Y,1)', ...
            'PupilZ',mean(Z,1)','CaMKIIaAnimal',X,'CBVAnimal',Y,'PupilZAnimal',Z, ...
            'animalIDs',{cellstr(ids(:))},'Hemisphere',char(side),'entries',entries,'Fs',1/median(dt));
        ModelData.panels.(panel+"_"+side)=D;
    end
end
if nargin>1 && ~isempty(outputFile), save(outputFile,'ModelData','-v7.3'); end
end
