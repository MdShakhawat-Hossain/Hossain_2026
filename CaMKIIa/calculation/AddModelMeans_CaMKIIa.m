function P=AddModelMeans_CaMKIIa(P,R,ids,leftIDs,rightIDs,type,category,filterSignals,win)
% Add matched, animal-level CaMKIIa/pupil-zDiameter/CBV means to original exports.
% INPUT original mean structure, cached trials, physical inclusion and filtering.
% OUTPUT original fields unchanged, plus pairedEntries for the model converter.
% Same-hemisphere CBV is used here even when the original figure pools CBV.
% Transition rows share the extractor's event loop; event rows require file/onset IDs.
isTransition=strcmp(type,'transitions'); branch='panels'; warnedNoRaw=false;
if isTransition, branch='transitions'; end
for panel=string(fieldnames(P.(branch)))'
    P.(branch).(panel).pairedEntries=struct([]);
end
for aa=1:numel(ids)
    id=ids{aa}; if ~isfield(R,id), continue; end
    animal=R.(id); if isTransition, animal=animal.Transitions; end
    for hh=1:2
        side='Left'; ch='P_ACh'; prefix='ACh'; selected=leftIDs;
        if hh==2, side='Right'; ch='P_NE'; prefix='NE'; selected=rightIDs; end
        if ~ismember(id,selected), continue; end
        for setName=string(fieldnames(animal))'
            panel=char(setName); trialIDs=strings(0,1);
            if isTransition
                n=animal.(setName); gf=[prefix 'GFPRaw']; cf=[prefix 'CBVRaw'];
                if ~all(isfield(n,{gf,cf,'PupilRaw'})), continue; end
                X=n.(gf); Y=n.(cf); Z=n.PupilRaw; t=P.time;
                % Compact transition caches hold 7-row summaries (mean/SD/SEM/CI/N), not trials.
                % Averaging those rows would silently give meaningless numbers.
                if isCompactSummaryMatrix(X)||isCompactSummaryMatrix(Y)||isCompactSummaryMatrix(Z)
                    error('AddModelMeans:CompactTransitions', ...
                        ['Transition cache for %s/%s is compact (summary rows, no trials). ' ...
                         'Model means need the full transition cache: set makeFullData=true and rebuild.'],id,panel);
                end
                pairing='Shared transition rows; PupilRaw derives from baseline-corrected zDiameter';
            else
                if ~isfield(animal.(setName),category), continue; end
                n=animal.(setName).(category); gf=['GFP_' ch]; cf=['CBV_' ch];
                if ~all(isfield(n,{gf,cf,'Pupil_zDiameter','timeVector'})), continue; end
                G=n.(gf); C=n.(cf); U=n.Pupil_zDiameter;
                if ~all(isfield(G,{'Raw','fileIDs','eventTime'})) || ...
                        ~all(isfield(C,{'Raw','fileIDs','eventTime'})) || ...
                        ~all(isfield(U,{'Raw','fileIDs','eventTime'}))
                    if ~warnedNoRaw && isfield(G,'Mean') && ~isfield(G,'Raw')
                        warning('AddModelMeans:NoRawTrials', ...
                            ['Event cache has no Raw trials (compact cache); model means are skipped. ' ...
                             'Use dataVersion=''full'' (set makeFullData=true) to build model inputs.']);
                        warnedNoRaw=true;
                    end
                    continue
                end
                trialIDs=string(G.fileIDs(:))+"/"+compose('%.9f',G.eventTime(:));
                cIDs=string(C.fileIDs(:))+"/"+compose('%.9f',C.eventTime(:));
                pIDs=string(U.fileIDs(:))+"/"+compose('%.9f',U.eventTime(:));
                assert(isequal(trialIDs,cIDs)&&isequal(trialIDs,pIDs), 'Model trial identity mismatch.');
                assert(numel(unique(trialIDs))==numel(trialIDs),'Duplicate model trial identity.');
                X=G.Raw; Y=C.Raw; Z=U.Raw; t=n.timeVector;
                pairing='Matched recording and onset across all three signals';
                if strcmp(type,'stim')
                    if setName=="AudSol", panel='Auditory';
                    elseif ismember(setName,["LPadSol","RPadSol"])
                        ipsi=(hh==1&&setName=="LPadSol")||(hh==2&&setName=="RPadSol");
                        panel='Contra'; if ipsi, panel='Ipsi'; end
                    else, continue; end
                else
                    panel=strrep(panel,'Move_','Movement_');
                    panel=strrep(panel,'Whisk_5_to_Inf','Whisk_gt5');
                    panel=strrep(panel,'Movement_10_to_Inf','Movement_gt10');
                end
            end
            if isempty(X)||isempty(Y)||isempty(Z)||~isfield(P.(branch),panel), continue; end
            assert(isequal(size(X),size(Y),size(Z))&&size(X,2)==numel(t),'Model trial/time size mismatch.');
            good=all(isfinite(X),2)&all(isfinite(Y),2)&all(isfinite(Z),2);
            if ~any(good), continue; end
            X=X(good,:); Y=Y(good,:); Z=Z(good,:);
            if ~isempty(trialIDs), trialIDs=trialIDs(good); end
            % Original plotters filter each trial with medfilt1, truncated edges.
            signals={X,Y,Z};
            for ss=1:3
                if filterSignals(ss)
                    signals{ss}=medfilt1(signals{ss}',win,[],1,'omitnan','truncate')';
                end
            end
            E=struct('AnimalID',id,'Hemisphere',side,'SourceSet',char(setName), ...
                'CaMKIIa',mean(signals{1},1),'CBV',mean(signals{2},1), ...
                'PupilZ',mean(signals{3},1),'NTrials',nnz(good), ...
                'TrialIDs',trialIDs,'pairing',pairing);
            P.(branch).(panel).time=double(t(:)');
            if isempty(P.(branch).(panel).pairedEntries), P.(branch).(panel).pairedEntries=E;
            else, P.(branch).(panel).pairedEntries(end+1)=E; end
        end
    end
end
end

function tf=isCompactSummaryMatrix(X)
% Same convention as CompactTransitions_CaMKIIa: 7 rows, last row NaN sentinel.
tf=isnumeric(X)&&~isempty(X)&&size(X,1)==7&&all(isnan(X(7,:)));
end
