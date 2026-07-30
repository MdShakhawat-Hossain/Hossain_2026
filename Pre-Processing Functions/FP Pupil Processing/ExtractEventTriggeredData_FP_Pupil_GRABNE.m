function [EventData] = ExtractEventTriggeredData_FP_Pupil_GRABNE(procdataFiles,dataTypes)
%________________________________________________________________________________________________________________________
%
%   Purpose:
%       Extracts event-triggered data from ProcData files based on behavioral flags.
%       Compatible with both hierarchical (e.g., CBV.P_NE) and direct (e.g., whiskerAngle) signals.

EventData = [];
epoch.duration = 30;   % seconds
epoch.offset   = 15;   % seconds

% Ensure dataTypes is a cell
if ~iscell(dataTypes)
    dataTypes = {dataTypes};
end

% ========================================================================
% MAIN LOOP OVER DATA TYPES
% ========================================================================
for a = 1:length(dataTypes)
    dataType = char(dataTypes(a));

    % ------------------------------------------------------------
    % Determine subDataTypes for hierarchical or direct signals
    % ------------------------------------------------------------
    if strcmp(dataType,'EMG')
        subDataTypes = {'emg','emgSignal'};

    elseif ismember(dataType,{'CBV','GFP','Isos'})
        subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE'};

    elseif strcmp(dataType,'Pupil')
        subDataTypes = {'Diameter','zDiameter'};

    elseif ismember(dataType,{'binWhiskerAngle','whiskerAngle','binForceSensor','forceSensor'})
        % Direct-access signals (no subfields)
        subDataTypes = {'direct'};  % internal flag only

    else
        subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower',...
                        'gammaBandPower','corticalPower','deltaBandSignal','thetaBandSignal',...
                        'alphaBandSignal','betaBandSignal','gammaBandSignal','corticalSignal'};
    end

    % Temporary structure to collect event data
    temp = struct();

    % ====================================================================
    % LOOP OVER FILES
    % ====================================================================
    for b = 1:size(procdataFiles,1)
        filename = strtrim(procdataFiles(b,:));
        if ~isfile(filename)
            warning('File not found: %s. Skipping.', filename);
            continue
        end
        load(filename, 'ProcData');

        [animal,fileDate,fileID] = GetFileInfo_FP(filename);

        % Skip files missing flags
        if ~isfield(ProcData,'flags')
            warning('%s missing ProcData.flags — skipping.', filename);
            continue
        end

        behaviorFields = fieldnames(ProcData.flags);
        if isempty(behaviorFields)
            continue
        end

        % Limit to first four behaviors if present
        behaviorFields = behaviorFields(1:min(4,numel(behaviorFields)));

        % ================================================================
        % LOOP OVER SUBDATATYPES
        % ================================================================
        for c = 1:length(subDataTypes)
            sDT = char(subDataTypes(c));
            samplingRate = ProcData.notes.dsFs;
            trialDuration_sec = ProcData.notes.trialDuration_sec;

            % ============================================================
            % LOOP OVER BEHAVIORS
            % ============================================================
            for d = 1:length(behaviorFields)
                behavior = behaviorFields{d};

                % Load the signal properly
                try
                    if strcmp(sDT,'direct')
                        signal = ProcData.data.(dataType);
                    else
                        signal = ProcData.data.(dataType).(sDT);
                    end
                catch
                    continue
                end

                if isempty(signal)
                    continue
                end

                % Prepare minimal structure for extraction
                data.Flags = ProcData.flags;
                data.notes = ProcData.notes;
                data.signal = signal;   % unified signal field

                % Extract epochs around behavioral events
                [chunkdata,evFilter] = ExtractBehavioralData(data,epoch,behavior);

                if isempty(chunkdata)
                    continue
                end

                % --------------------------------------------------------
                % SAVE TO TEMP STRUCTURE
                % --------------------------------------------------------
                if strcmp(sDT,'direct')
                    % Direct signals — store at top level
                    if ~isfield(temp,behavior)
                        subFields = fieldnames(ProcData.flags.(behavior));
                        blankCell = cell(1,size(procdataFiles,1));
                        structVals = cell(size(subFields));
                        structVals(:) = {blankCell};
                        temp.(behavior) = cell2struct(structVals,subFields,1)';
                        temp.(behavior).fileIDs = blankCell;
                        temp.(behavior).fileDates = blankCell;
                        temp.(behavior).data = blankCell;
                    end

                    temp = AddEpochInfo(data,behavior,temp,'',fileID,fileDate,evFilter,b);
                    temp.(behavior).data{b} = chunkdata;
                    temp.(behavior).samplingRate = {samplingRate};
                    temp.(behavior).trialDuration_sec = {trialDuration_sec};

                else
                    % Hierarchical subDataTypes
                    if ~isfield(temp,sDT)
                        temp.(sDT) = struct();
                    end
                    if ~isfield(temp.(sDT),behavior)
                        subFields = fieldnames(ProcData.flags.(behavior));
                        blankCell = cell(1,size(procdataFiles,1));
                        structVals = cell(size(subFields));
                        structVals(:) = {blankCell};
                        temp.(sDT).(behavior) = cell2struct(structVals,subFields,1)';
                        temp.(sDT).(behavior).fileIDs = blankCell;
                        temp.(sDT).(behavior).fileDates = blankCell;
                        temp.(sDT).(behavior).data = blankCell;
                    end

                    temp = AddEpochInfo(data,behavior,temp,sDT,fileID,fileDate,evFilter,b);
                    temp.(sDT).(behavior).data{b} = chunkdata;
                    temp.(sDT).(behavior).samplingRate = {samplingRate};
                    temp.(sDT).(behavior).trialDuration_sec = {trialDuration_sec};
                end
            end
        end
    end

    % ====================================================================
    % CONVERT TEMP TO FINAL EVENTDATA STRUCT
    % ====================================================================
    EventData = ProcessTempStruct(EventData,dataType,temp,epoch);
end

save([animal '_EventData.mat'],'EventData','-v7.3');
end

% ========================================================================
% SUBFUNCTIONS
% ========================================================================

function [chunkdata,evFilter] = ExtractBehavioralData(data,epoch,behavior)
% Extracts epochs of signal around event times for a given behavior.

eventTime = data.Flags.(behavior).eventTime;
trialDuration = data.notes.trialDuration_sec;
samplingRate = data.notes.dsFs;
signal = data.signal;

if size(signal,1) > size(signal,2)
    signal = signal';
end

% Compute event windows
allEpochStarts = eventTime - epoch.offset;
allEpochEnds   = allEpochStarts + epoch.duration;
startFilter = allEpochStarts > 0;
stopFilter  = round(allEpochEnds) < trialDuration;
evFilter    = logical(startFilter .* stopFilter);

if ~any(evFilter)
    chunkdata = [];
    return
end

epochStarts = max(ceil(allEpochStarts(evFilter)*samplingRate),1);
sampleDur = round(epoch.duration*samplingRate);
epochStops = epochStarts + sampleDur;

chunkdata = zeros(sampleDur + 1,length(epochStarts),size(signal,1));
for a = 1:length(epochStarts)
    inds = epochStarts(a):epochStops(a);
    if inds(end) > size(signal,2)
        inds = inds(inds <= size(signal,2));
    end
    chunkdata(1:length(inds),a,:) = signal(:,inds)';
end
end

% ------------------------------------------------------------------------
function [temp] = AddEpochInfo(data,behavior,temp,sDT,fileID,fileDate,evFilter,f)
% Adds behavioral event flags and metadata to temp struct.

fields = fieldnames(data.Flags.(behavior));
for a = 1:length(fields)
    field = fields{a};
    if isempty(sDT)
        temp.(behavior).(field){f} = data.Flags.(behavior).(field)(evFilter,:)';
    else
        temp.(sDT).(behavior).(field){f} = data.Flags.(behavior).(field)(evFilter,:)';
    end
end

if isempty(sDT)
    temp.(behavior).fileIDs{f}   = repmat({fileID},1,sum(evFilter));
    temp.(behavior).fileDates{f} = repmat({fileDate},1,sum(evFilter));
else
    temp.(sDT).(behavior).fileIDs{f}   = repmat({fileID},1,sum(evFilter));
    temp.(sDT).(behavior).fileDates{f} = repmat({fileDate},1,sum(evFilter));
end
end

% ------------------------------------------------------------------------
function [EventData] = ProcessTempStruct(EventData,dataType,temp,epoch)
% Consolidates the temporary cell-based data into the final EventData struct.

fields = fieldnames(temp);
for a = 1:length(fields)
    fName = fields{a};
    if ~isstruct(temp.(fName))
        continue
    end

    behaviorFields = fieldnames(temp.(fName));
    structArray2 = cell(size(behaviorFields));

    % If direct-access data (no subDataType)
    if isfield(temp.(fName), 'data') && isfield(temp.(fName), 'fileIDs')
        behaviorFields = fieldnames(temp);
        for b = 1:length(behaviorFields)
            behavior = behaviorFields{b};
            eventFields = fieldnames(temp.(behavior));
            structArray3 = cell(size(eventFields));
            EventData.(dataType).(behavior) = cell2struct(structArray3,eventFields,1);
            for c = 1:length(eventFields)
                evField = eventFields{c};
                if all(cellfun(@isempty,temp.(behavior).(evField)))
                    EventData.(dataType).(behavior).(evField) = [];
                    continue
                end
                transferArray = [temp.(behavior).(evField){:}];
                EventData.(dataType).(behavior).(evField) = ...
                    permute(transferArray,unique([2,1,ndims(transferArray)],'stable'));
            end
            EventData.(dataType).(behavior).epoch = epoch;
        end
        return
    end

    % Hierarchical dataType.subDataType
    EventData.(dataType).(fName) = cell2struct(structArray2,behaviorFields,1);
    for b = 1:length(behaviorFields)
        behavior = behaviorFields{b};
        eventFields = fieldnames(temp.(fName).(behavior));
        structArray3 = cell(size(eventFields));
        EventData.(dataType).(fName).(behavior) = cell2struct(structArray3,eventFields,1);
        for c = 1:length(eventFields)
            evField = eventFields{c};
            if all(cellfun(@isempty,temp.(fName).(behavior).(evField)))
                EventData.(dataType).(fName).(behavior).(evField) = [];
                continue
            end
            transferArray = [temp.(fName).(behavior).(evField){:}];
            EventData.(dataType).(fName).(behavior).(evField) = ...
                permute(transferArray,unique([2,1,ndims(transferArray)],'stable'));
        end
        EventData.(dataType).(fName).(behavior).epoch = epoch;
    end
end
end
