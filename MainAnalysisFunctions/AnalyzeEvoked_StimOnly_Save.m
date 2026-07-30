function outPath = AnalyzeEvoked_StimOnly_Save(animalID)
% AnalyzeEvoked_StimOnly_Save(animalID)
% Saves: Stim_results_<animalID>.mat (in <pwd>/<animalID>/CombinedImaging)

H = AER_shared();
rootFolder = pwd;
dataLocation = fullfile(rootFolder, animalID, 'CombinedImaging');
cd(dataLocation);

% Load
evf = dir('*_EventData.mat');           assert(~isempty(evf),'No EventData.mat found'); load(evf(1).name,'-mat');

StimTypes = {'LPadSol','RPadSol','AudSol','OptoStim'};

out = struct();
if ~isfield(EventData,'CBV') || ~isfield(EventData.CBV,'P_NE') || ~isfield(EventData.CBV.P_NE,'stim')
    warning('No CBV.P_NE.stim node.'); out.stim = struct(); saveLocal(); return
end

refNode = EventData.CBV.P_NE.stim;
Fs_ref  = H.getScalar(refNode,'samplingRate'); if isempty(Fs_ref), Fs_ref=30; end
ep_ref  = refNode.epoch;
W_ref   = max(1, round(ep_ref.duration * Fs_ref) + 1);
tvec    = (0:(W_ref-1))/Fs_ref - ep_ref.offset;

for s = 1:numel(StimTypes)
    name = StimTypes{s};
    keep = strcmpi(refNode.solenoidName, name);
    fprintf('\n=== STIM: %s  (raw events: %d) ===\n', name, sum(keep));
    if ~any(keep), continue; end

    fileIDs    = refNode.fileIDs(keep);
    eventTimes = refNode.eventTime(keep);
    masterIdx  = H.mapToMasterColumns(refNode, eventTimes);

    res = struct();
    res.Mouse      = animalID;
    res.Files      = fileIDs;
    res.EventTimes = eventTimes;
    res.timeVector = tvec;
    res.eventType  = 'stim';
    res.count      = numel(eventTimes);

    % Signals
    SIG = { ...
        'CBV','P_NE',  {'NormData','data'};
        'CBV','P_ACh', {'NormData','data'};
        'GFP','P_NE',  {'NormData','data'};
        'GFP','P_ACh', {'NormData','data'};
        'Pupil','zDiameter', {'NormData','data'};
        'binWhiskerAngle','', {'NormData','data'};
        'binForceSensor','',  {'NormData','data'};
    };

    for i = 1:size(SIG,1)
        main = SIG{i,1}; sub = SIG{i,2}; pref = SIG{i,3};
        tag  = sprintf('%s.%s.stim', main, tern(sub,'',sub));
        if isempty(sub)
            if ~isfield(EventData,main) || ~isfield(EventData.(main),'stim'), continue; end
            node = EventData.(main).stim;
        else
            if ~isfield(EventData,main) || ~isfield(EventData.(main),sub) || ~isfield(EventData.(main).(sub),'stim'), continue; end
            node = EventData.(main).(sub).stim;
        end
        fld = H.pickDataField(node, pref);
        if isempty(fld), fprintf('    [%s] no usable field\n', tag); continue; end

        epochs = H.extractSignalEpochs(node, fld, fileIDs, eventTimes, ep_ref, masterIdx, tag);
        if isempty(epochs), continue; end
        if strcmpi(fld,'NormData'), epochsZ = epochs; else, epochsZ = H.zeroToPreMean(epochs, tvec, [-7 -2]); end

        if isempty(sub)
            res.(main).Raw = epochs; res.(main).Zeroed = epochsZ;
        else
            res.(main).(sub).Raw = epochs; res.(main).(sub).Zeroed = epochsZ;
        end
    end

    out.(name) = res;
end

outPath = saveLocal();
fprintf('\nSaved STIM results: %s\n', outPath);

    function path = saveLocal()
        path = fullfile(dataLocation, sprintf('Stim_results_%s.mat', animalID));
        Stim_results = out; %#ok<NASGU>
        save(path, 'Stim_results','-v7.3');
    end
end

function y = tern(a, x, z)
if isempty(a), y = x; else, y = z; end
end
