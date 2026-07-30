function [RestingBaselines] = CalculateRestingBaselines_FP_Optimized(animal,targetMinutes,trialDuration_sec,RestData)
%________________________________________________________________________________________________________________________
% Purpose:
%   Find resting baselines for all fields in RestData, per unique day, using the
%   first TARGET minutes (per day) that pass rest/puff filters.
%
% Notes:
%   - Handles both hierarchical datatypes (e.g., CBV.P_NE) and direct streams
%     (whiskerAngle, binWhiskerAngle, forceSensor, binForceSensor) WITHOUT
%     introducing a ".direct" subfield in the outputs.
%________________________________________________________________________________________________________________________

% -------- Criteria (tweak as you like) ----------------------------------
RestCriteria.Fieldname   = {'durations'};
RestCriteria.Comparison  = {'gt'};
RestCriteria.Value       = {5};        % seconds

puffCriteria.Fieldname   = {'puffDistances'};
puffCriteria.Comparison  = {'gt'};
puffCriteria.Value       = {5};

% Top-level init
RestingBaselines = struct;

% ========================================================================
% MAIN LOOP: datatypes under RestData
% ========================================================================
dataTypes = fieldnames(RestData);
for a = 1:numel(dataTypes)
    dataType = dataTypes{a};
    RD_type  = RestData.(dataType);

    % Detect if this is a DIRECT stream (no subDataTypes)
    % Heuristic: direct streams have the canonical event arrays at the top level
    isDirect = all(isfield(RD_type, {'data','eventTimes','durations','puffDistances','fileIDs','fileDates'}));

    if isDirect
        % --------------------- DIRECT stream (no subfield) ----------------
        [dateList, perDateMeans, fileInfo] = compute_baseline_for_stream( ...
            RD_type, targetMinutes, trialDuration_sec, RestCriteria, puffCriteria);

        % Save results: no subDataType level here
        for ii = 1:numel(dateList)
            theDate = dateList{ii};
            RestingBaselines.setDuration.(dataType).(theDate).mean = nanmean(perDateMeans{ii});
            RestingBaselines.setDuration.(dataType).(theDate).std  = nanstd(perDateMeans{ii});
        end

        % Save file info (last-computed per function behavior)
        RestingBaselines.setDuration.baselineFileInfo.fileIDs    = fileInfo.fileIDs;
        RestingBaselines.setDuration.baselineFileInfo.eventTimes = fileInfo.eventTimes;
        RestingBaselines.setDuration.baselineFileInfo.durations  = fileInfo.durations;

    else
        % --------------- HIERARCHICAL (has subDataTypes/hemis/etc.) -------
        subDataTypes = fieldnames(RD_type);
        for b = 1:numel(subDataTypes)
            sDT = subDataTypes{b};
            RD_stream = RD_type.(sDT);

            [dateList, perDateMeans, fileInfo] = compute_baseline_for_stream( ...
                RD_stream, targetMinutes, trialDuration_sec, RestCriteria, puffCriteria);

            % Save results under (dataType).(subDataType)
            for ii = 1:numel(dateList)
                theDate = dateList{ii};
                RestingBaselines.setDuration.(dataType).(sDT).(theDate).mean = nanmean(perDateMeans{ii});
                RestingBaselines.setDuration.(dataType).(sDT).(theDate).std  = nanstd(perDateMeans{ii});
            end

            % Save file info (last-computed per function behavior)
            RestingBaselines.setDuration.baselineFileInfo.fileIDs    = fileInfo.fileIDs;
            RestingBaselines.setDuration.baselineFileInfo.eventTimes = fileInfo.eventTimes;
            RestingBaselines.setDuration.baselineFileInfo.durations  = fileInfo.durations;
        end
    end
end

RestingBaselines.setDuration.targetMinutes = targetMinutes;
save([animal '_RestingBaselines.mat'],'RestingBaselines');
end

% ========================================================================
% Helper: compute baseline for a single stream (direct OR hierarchical)
% ========================================================================
function [dateList, perDateMeans, fileInfo] = compute_baseline_for_stream(RD_stream, targetMinutes, trialDuration_sec, RestCriteria, puffCriteria)
% RD_stream is a struct that MUST have:
%   .data (cell array of 1xN or MxN chunks), .durations, .puffDistances,
%   .eventTimes, .fileIDs, .fileDates

dateList     = {};
perDateMeans = {};
fileInfo     = struct('fileIDs',[],'eventTimes',[],'durations',[]);

% Filter by rest + puff criteria
restLogical = FilterEvents_FP(RD_stream, RestCriteria);  % logical vector
puffLogical = FilterEvents_FP(RD_stream, puffCriteria);  % logical vector
combRestLogical = logical(restLogical .* puffLogical);

allRestFiles      = RD_stream.fileIDs(combRestLogical,:);
allRestDurations  = RD_stream.durations(combRestLogical,:);
allRestEventTimes = RD_stream.eventTimes(combRestLogical,:);
restingData       = RD_stream.data(combRestLogical,:);

% Unique day strings and unique files (from the FULL list, not only filtered)
uniqueDays  = GetUniqueDays_FP(RD_stream.fileIDs);
uniqueFiles = unique(RD_stream.fileIDs);
numberOfFiles = numel(uniqueFiles);

% How many files per day to reach targetMinutes
fileTarget = targetMinutes / (trialDuration_sec/60);

% Build a per-day logical over uniqueFiles to keep only the first N files for each day
filtLogical = cell(numel(uniqueDays),1);
for c = 1:numel(uniqueDays)
    day = uniqueDays(c);
    f = 1;
    dayMask = false(numberOfFiles,1);
    for nOF = 1:numberOfFiles
        file = uniqueFiles(nOF);
        fileID6 = file{1}(1:6);
        if strcmp(day, fileID6) && f <= fileTarget
            dayMask(nOF) = true;
            f = f + 1;
        end
    end
    filtLogical{c} = dayMask;
end

% Combine day masks → final selection over uniqueFiles
finalLogical = any(cell2mat(filtLogical'),1)';  % column logical
filtRestFiles = uniqueFiles(finalLogical,:);

% Now filter the ALREADY criteria-filtered events to only those from the first targetMinutes
fileFilter = false(numel(allRestFiles),1);
for d = 1:numel(allRestFiles)
    fileFilter(d) = any(strcmp(allRestFiles{d}, filtRestFiles));
end

finalFileFilter    = fileFilter;
finalFileIDs       = allRestFiles(finalFileFilter,:);
finalFileDurations = allRestDurations(finalFileFilter,:);
finalFileEventTimes= allRestEventTimes(finalFileFilter,:);
finalRestData      = restingData(finalFileFilter,:);

% Group by day and compute per-chunk means for each day
date = cell(numel(uniqueDays),1);
tempData = struct;
for e = 1:numel(uniqueDays)
    z = 1;
    date{e} = ConvertDate_FP(uniqueDays{e});  % e.g. 'MMDDYY' -> 'MM/DD/YYYY' (whatever your helper does)
    for f = 1:numel(finalFileIDs)
        fileID6 = finalFileIDs{f,1}(1:6);
        if strcmp(fileID6, uniqueDays{e})
            % accumulate chunks for this day
            if ~isfield(tempData, date{e})
                tempData.(date{e}) = {};
            end
            tempData.(date{e}){z,1} = finalRestData{f,1};
            z = z + 1;
        end
    end
end

% Per-day means (each element can be scalar or vector depending on your chunk shape)
perDateMeans = cell(numel(date),1);
for g = 1:numel(date)
    if isfield(tempData, date{g}) && ~isempty(tempData.(date{g}))
        % mean() works for row/column vectors; if matrices, returns row vector
        perDateMeans{g} = cellfun(@(x) mean(x), tempData.(date{g}), 'UniformOutput', false);
        % Flatten the cell->numeric array for downstream nanmean/nanstd
        perDateMeans{g} = cell2mat(perDateMeans{g});
    else
        perDateMeans{g} = NaN;
    end
end

dateList = date;

% Return file info used to build baselines
fileInfo.fileIDs    = finalFileIDs;
fileInfo.eventTimes = finalFileEventTimes;
fileInfo.durations  = finalFileDurations;
end
