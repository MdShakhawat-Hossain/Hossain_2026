function [RestData] = ExtractRestingData_FP_GRABNE_Optimized(procdataFiles,dataTypes)
%________________________________________________________________________________________________________________________
%
% Purpose:
%   Extracts all resting data periods from the data using behavioral flags.
%   Compatible with both hierarchical (e.g., CBV.P_NE) and direct (e.g., whiskerAngle) signals.
%
% Written by Kevin L. Turner, modified by ChatGPT for direct signal compatibility
%________________________________________________________________________________________________________________________

% Ensure dataTypes is a cell
if ~iscell(dataTypes)
    dataTypes = {dataTypes};
end

% ========================================================================
% MAIN LOOP OVER DATA TYPES
% ========================================================================
for a = 1:length(dataTypes)
    dataType = dataTypes{a};

    % ------------------------------------------------------------
    % Determine subDataTypes for hierarchical or direct signals
    % ------------------------------------------------------------
    if strcmp(dataType,'EMG')
        subDataTypes = {'emg','emgSignal'};

    elseif ismember(dataType,{'CBV','GFP','Isos'})
        subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE'};

    elseif strcmp(dataType,'Pupil')
        subDataTypes = {'Diameter'};

    elseif ismember(dataType,{'binWhiskerAngle','whiskerAngle','binForceSensor','forceSensor'})
        % Direct-access signals (no subfields)
        subDataTypes = {'direct'};  % internal flag only

    else
        subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower',...
                        'corticalPower','EEGPower','deltaBandSignal','thetaBandSignal','alphaBandSignal',...
                        'betaBandSignal','gammaBandSignal','corticalSignal','EEGSignal'};
    end

    % ====================================================================
    % LOOP OVER SUBDATATYPES
    % ====================================================================
    for b = 1:length(subDataTypes)
        sDT = subDataTypes{b};

        % Initialize cell arrays for all resting data fields
        restVals      = cell(size(procdataFiles,1),1);
        eventTimes    = cell(size(procdataFiles,1),1);
        durations     = cell(size(procdataFiles,1),1);
        puffDistances = cell(size(procdataFiles,1),1);
        fileIDs       = cell(size(procdataFiles,1),1);
        fileDates     = cell(size(procdataFiles,1),1);

        % ================================================================
        % LOOP OVER FILES
        % ================================================================
        for c = 1:size(procdataFiles,1)
            procdataFile = strtrim(procdataFiles(c,:));
            if ~isfile(procdataFile)
                warning('File not found: %s. Skipping.', procdataFile);
                continue
            end

            load(procdataFile, 'ProcData');
            [animal,fileDate,fileID] = GetFileInfo_FP(procdataFile);

            Fs = ProcData.notes.dsFs;
            trialDuration_sec = ProcData.notes.trialDuration_sec;
            expectedLength = trialDuration_sec * Fs;

            % Get resting event info
            if ~isfield(ProcData.flags,'rest') || isempty(ProcData.flags.rest)
                continue
            end
            trialEventTimes   = ProcData.flags.rest.eventTime';
            trialPuffDistances = ProcData.flags.rest.puffDistance;
            trialDurations    = ProcData.flags.rest.duration';

            % Initialize per-trial cell
            trialRestVals = cell(size(trialEventTimes'));

            % ------------------------------------------------------------
            % LOOP OVER RESTING EVENTS IN THIS TRIAL
            % ------------------------------------------------------------
            for d = 1:length(trialEventTimes)
                startInd = max(floor(trialEventTimes(d)*Fs),1);
                dur = round(trialDurations(d)*Fs);
                stopInd = min(startInd + dur, expectedLength - round(0.2*Fs));

                try
                    if strcmp(sDT,'direct')
                        % Direct signals (no subfield)
                        trialRestVals{d} = ProcData.data.(dataType)(:,startInd:stopInd);
                    elseif ismember(dataType,{'CBV','GFP','Isos'})
                        trialRestVals{d} = ProcData.data.(dataType).(sDT)(startInd:stopInd,:)';
                    else
                        trialRestVals{d} = ProcData.data.(dataType).(sDT)(:,startInd:stopInd);
                    end
                catch
                    % Skip missing fields
                    trialRestVals{d} = [];
                end
            end

            % Aggregate results for this file
            restVals{c}      = trialRestVals';
            eventTimes{c}    = trialEventTimes';
            durations{c}     = trialDurations';
            puffDistances{c} = trialPuffDistances';
            fileIDs{c}       = repmat({fileID},1,length(trialEventTimes));
            fileDates{c}     = repmat({fileDate},1,length(trialEventTimes));
        end

        % ================================================================
        % COMBINE ACROSS FILES AND SAVE INTO STRUCTURE
        % ================================================================
        combinedData.data         = [restVals{:}]';
        combinedData.eventTimes   = cell2mat(eventTimes);
        combinedData.durations    = cell2mat(durations);
        combinedData.puffDistances = [puffDistances{:}]';
        combinedData.fileIDs      = [fileIDs{:}]';
        combinedData.fileDates    = [fileDates{:}]';
        combinedData.CBVCamSamplingRate = Fs;
        combinedData.trialDuration_sec   = trialDuration_sec;

        % ================================================================
        % SAVE TO RESTDATA STRUCTURE
        % ================================================================
        if strcmp(sDT,'direct')
            % Direct-access signals → store at top level
            RestData.(dataType) = combinedData;
        else
            % Hierarchical data → store under subfield
            RestData.(dataType).(sDT) = combinedData;
        end
    end
end

save([animal '_RestData.mat'],'RestData','-v7.3');
end
