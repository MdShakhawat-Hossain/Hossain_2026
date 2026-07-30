function [] = CategorizeData_FP(procDataFileID, stimulationType, override)

% Purpose: Categorizes data based on behavioral flags from whisking, movement, stimulation, and rest events.
%          Uses binarized whisker angle, force sensor, stimulation times, and pupil diameter to classify behaviors.
%          **FIXED**: Proper exclusion of ENTIRE puff duration + buffer from rest periods
%          Skips recomputation if flags exist unless override is true.
%          Usage:
%             CategorizeData_FP(file, stimType)                % default: no override
%             CategorizeData_FP(file, stimType, true)          % force re-categorize
%________________________________________________________________________________________________________________________

if nargin < 3 || isempty(override)
    override = false;
end

if ~isfile(procDataFileID)
    error('CategorizeData_FP:FileNotFound','File not found: %s', procDataFileID);
end

% Load and early-exit check
S = load(procDataFileID, 'ProcData');
if ~isfield(S, 'ProcData')
    error('CategorizeData_FP:NoProcData','ProcData not found in %s', procDataFileID);
end
ProcData = S.ProcData;

% Skip if flags already present (unless override)
if ~override && isfield(ProcData,'flags') && ...
        all(isfield(ProcData.flags, {'movement','whisk','stim','rest'}))
    fprintf('CategorizeData_FP: SKIP - flags already exist for %s (use override=true to recompute)\n', procDataFileID);
    return
end

disp(['Categorizing data for: ' procDataFileID]); disp(' ')

%% Condense pulsed stimulations (if requested)
if isfield(ProcData,'data') && isfield(ProcData.data,'stimulations') && ...
   strcmpi(stimulationType,'pulse')
    stimulationFields = fieldnames(ProcData.data.stimulations);
    for aa = 1:length(stimulationFields)
        stimulationTimes = ProcData.data.stimulations.(stimulationFields{aa});
        % Keep a copy of original times if not already present
        if ~isfield(ProcData.data,'stimulationsOriginal') || ...
           ~isfield(ProcData.data.stimulationsOriginal, stimulationFields{aa})
            ProcData.data.stimulationsOriginal.(stimulationFields{aa}) = stimulationTimes;
        end
        condensedStimulationTimes = [];
        cc = 1;
        if ~isempty(stimulationTimes)
            for bb = 1:length(stimulationTimes)
                if bb == 1
                    condensedStimulationTimes(1,bb) = stimulationTimes(1,bb);
                    cc = cc + 1;
                else
                    timeDifference = stimulationTimes(1,bb) - stimulationTimes(1,bb - 1);
                    if timeDifference > 1 % remove stimulations closer than 1 s to previous
                        condensedStimulationTimes(1,cc) = stimulationTimes(1,bb);
                        cc = cc + 1;
                    end
                end
            end
            ProcData.data.stimulations.(stimulationFields{aa}) = condensedStimulationTimes;
        end
    end
end

whiskerSamplingRate = ProcData.notes.dsFs;
forceSensorSamplingRate = ProcData.notes.dsFs;

%% Process binary whisking waveform to detect whisking events
linkThresh = 0.5;   % seconds, link events < 0.5 s apart
breakThresh = 0;    % seconds
modBinWhiskers = ProcData.data.binWhiskerAngle;
binWhiskers = LinkBinaryEvents_FP(gt(modBinWhiskers,0), [linkThresh breakThresh]*whiskerSamplingRate);

% Edge fixes to avoid derivative edge errors
if numel(binWhiskers) >= 2
    if binWhiskers(1) == 0 && binWhiskers(2) == 1, binWhiskers(1) = 1; end
    if binWhiskers(1) == 1 && binWhiskers(2) == 0, binWhiskers(1) = 0; end
    if binWhiskers(end) == 0 && binWhiskers(end - 1) == 1, binWhiskers(end) = 1; end
    if binWhiskers(end) == 1 && binWhiskers(end - 1) == 0, binWhiskers(end) = 0; end
end

%% Process binary force sensor waveform to detect movement events
modBinForce = ProcData.data.binForceSensor;
binForceSensor = LinkBinaryEvents_FP(gt(modBinForce,0), [linkThresh breakThresh]*forceSensorSamplingRate);

% Edge fixes for force
if numel(binForceSensor) >= 2
    if binForceSensor(1) == 0 && binForceSensor(2) == 1, binForceSensor(1) = 1; end
    if binForceSensor(1) == 1 && binForceSensor(2) == 0, binForceSensor(1) = 0; end
    if binForceSensor(end) == 0 && binForceSensor(end - 1) == 1, binForceSensor(end) = 1; end
    if binForceSensor(end) == 1 && binForceSensor(end - 1) == 0, binForceSensor(end) = 0; end
end

%% Categorize data by behavior
% Retrieve details on movement events
ProcData.flags.movement = GetMovementdata_FP(ProcData, binForceSensor);
% Retrieve details on whisking events
ProcData.flags.whisk = GetWhiskingdata_FP(ProcData, binWhiskers);
% Retrieve details on stimulation events
ProcData.flags.stim = GetStimdata_FP(ProcData);
% Identify and separate resting data
ProcData.flags.rest = GetRestdata_FP(ProcData);

% Save ProcData structure back to the same file
save(procDataFileID,'ProcData','-v7.3');

end

function binEvents = LinkBinaryEvents_FP(Bin,LinkParams)
linkThresh = LinkParams(1);
breakThresh = LinkParams(2);
binEvents = Bin;
Edge = diff([0 Bin 0]);
EdgeLoc = find(Edge);
Starts = EdgeLoc(Edge(EdgeLoc) == 1);
Stops = EdgeLoc(Edge(EdgeLoc) == -1) - 1;

if isempty(Starts) || isempty(Stops)
    return;
end

% Link events
for ss = 2:length(Starts)
    if Starts(ss) - Stops(ss - 1) <= linkThresh
        binEvents(Stops(ss - 1):Starts(ss)) = 1;
    end
end

% Break events
for ss = 1:length(Stops) - 1
    if Stops(ss) - Starts(ss) <= breakThresh
        binEvents(Starts(ss):Stops(ss)) = 0;
    end
end
end

function [Movement] = GetMovementdata_FP(ProcData, binForceSensor)
forceSensorSamplingRate = ProcData.notes.dsFs;
whiskerSamplingRate = ProcData.notes.dsFs;
puffTimes = GetPuffTimes_FP(ProcData);

% Find the starts of movement events
moveEdge = diff(binForceSensor);
moveSamples = find(moveEdge > 0);
moveStarts = moveSamples / forceSensorSamplingRate;

% Classify each movement event by duration, movement intensity, whisking intensity
sampleVec = 1:length(binForceSensor);
highSamples = unique([1, sampleVec(binForceSensor), sampleVec(end)]);
lowSamples = unique([1, sampleVec(~binForceSensor), sampleVec(end)]);
dHigh = diff(highSamples);
dLow = diff(lowSamples);
moveLength = dHigh(dHigh > 1);
restLength = dLow(dLow > 1);
moveDur = moveLength / forceSensorSamplingRate;
restDur = restLength / forceSensorSamplingRate;

% Control for beginning/end of trial
if binForceSensor(1) && ~isempty(moveDur)
    moveDur(1) = [];
    moveLength(1) = [];
end
if ~binForceSensor(end) && ~isempty(restDur)
    restDur(end) = [];
end


% Ensure moveLength matches moveSamples
if length(moveLength) > length(moveSamples)
    moveLength = moveLength(1:length(moveSamples));
    moveDur = moveDur(1:length(moveSamples));
elseif length(moveLength) < length(moveSamples)
    moveSamples = moveSamples(1:length(moveLength));
    moveStarts = moveStarts(1:length(moveLength));
end

% Calculate movement and whisking intensity
moveInt = zeros(size(moveStarts));
whiskInt = zeros(size(moveStarts));
maxIndex = length(ProcData.data.binForceSensor);
for mS = 1:length(moveSamples)
    endInd = min(moveSamples(mS) + moveLength(mS), maxIndex);
    moveInds = moveSamples(mS):endInd;
    if ~isempty(moveInds)
        moveInt(mS) = sum(ProcData.data.binForceSensor(moveInds)) / numel(moveInds);
    else
        moveInt(mS) = 0;
    end
    whiskStart = round(moveStarts(mS) * whiskerSamplingRate);
    whiskDur = round(moveDur(mS) * whiskerSamplingRate);
    whiskInds = max(whiskStart, 1):min(whiskStart + whiskDur, length(ProcData.data.binWhiskerAngle));
    if ~isempty(whiskInds)
        whiskInt(mS) = sum(ProcData.data.binWhiskerAngle(whiskInds)) / numel(whiskInds);
    else
        whiskInt(mS) = 0;
    end
end

% Calculate time to closest puff
if isempty(puffTimes)
    puffTimes = 0;
end
puffMat = ones(length(moveSamples), 1) * puffTimes;
moveMat = moveSamples' * ones(1, length(puffTimes)) / forceSensorSamplingRate;
puffTimeElapsed = abs(moveMat - puffMat);
puffTimeCell = mat2cell(puffTimeElapsed, ones(length(moveStarts), 1));

% Compile into final structure
Movement.eventTime = moveStarts';
Movement.duration = moveDur';
Movement.restTime = restDur';
Movement.movementScore = moveInt';
Movement.whiskScore = whiskInt';
Movement.puffDistance = puffTimeCell;
end

function [Whisk] = GetWhiskingdata_FP(ProcData, binWhiskerAngle)
whiskerSamplingRate = ProcData.notes.dsFs;
forceSensorSamplingRate = ProcData.notes.dsFs;
puffTimes = GetPuffTimes_FP(ProcData);

% Find the starts of whisking
whiskEdge = diff(binWhiskerAngle);
whiskSamples = find(whiskEdge > 0);
whiskStarts = whiskSamples / whiskerSamplingRate;

% Classify each whisking event by duration, whisking intensity, movement intensity
sampleVec = 1:length(binWhiskerAngle);
highSamples = unique([1, sampleVec(binWhiskerAngle), sampleVec(end)]);
lowSamples = unique([1, sampleVec(~binWhiskerAngle), sampleVec(end)]);
dHigh = diff(highSamples);
dLow = diff(lowSamples);
whiskLength = dLow(dLow > 1);
restLength = dHigh(dHigh > 1);
whiskDur = whiskLength / whiskerSamplingRate;
restDur = restLength / whiskerSamplingRate;

% Control for beginning/end of trial
if binWhiskerAngle(1)
    whiskDur(1) = [];
    whiskLength(1) = [];
end
if ~binWhiskerAngle(end)
    restDur(end) = [];
end

% Ensure whiskLength matches whiskSamples
if length(whiskLength) > length(whiskSamples)
    whiskLength = whiskLength(1:length(whiskSamples));
    whiskDur = whiskDur(1:length(whiskSamples));
elseif length(whiskLength) < length(whiskSamples)
    whiskSamples = whiskSamples(1:length(whiskLength));
    whiskStarts = whiskStarts(1:length(whiskLength));
end

% Calculate whisking and movement intensity
whiskInt = zeros(size(whiskStarts));
movementInt = zeros(size(whiskStarts));
maxIndex = length(ProcData.data.binWhiskerAngle);
for wS = 1:length(whiskSamples)
    endInd = min(whiskSamples(wS) + whiskLength(wS), maxIndex);
    whiskInds = whiskSamples(wS):endInd;
    if ~isempty(whiskInds)
        whiskInt(wS) = sum(ProcData.data.binWhiskerAngle(whiskInds)) / numel(whiskInds);
    else
        whiskInt(wS) = 0;
    end
    movementStart = round(whiskStarts(wS) * forceSensorSamplingRate);
    movementDur = round(whiskDur(wS) * forceSensorSamplingRate);
    movementInds = max(movementStart, 1):min(movementStart + movementDur, length(ProcData.data.binForceSensor));
    if ~isempty(movementInds)
        movementInt(wS) = sum(ProcData.data.binForceSensor(movementInds)) / numel(movementInds);
    else
        movementInt(wS) = 0;
    end
end

% Calculate time to closest puff
if isempty(puffTimes)
    puffTimes = 0;
end
puffMat = ones(length(whiskSamples), 1) * puffTimes;
whiskMat = whiskSamples' * ones(1, length(puffTimes)) / whiskerSamplingRate;
puffTimeElapsed = abs(whiskMat - puffMat);
puffTimeCell = mat2cell(puffTimeElapsed, ones(length(whiskStarts), 1));

% Error handle
if length(restDur) ~= length(whiskDur)
    disp('Error in GetWhiskingdata_FP! The number of whisks does not equal the number of rests...'); disp(' ')
    keyboard;
end

% Compile into final structure
Whisk.eventTime = whiskStarts';
Whisk.duration = whiskDur';
Whisk.restTime = restDur';
Whisk.whiskScore = whiskInt';
Whisk.movementScore = movementInt';
Whisk.puffDistance = puffTimeCell;
end

function [puffTimes] = GetPuffTimes_FP(ProcData)
try
    solNames = fieldnames(ProcData.data.stimulations);
catch
    solNames = fieldnames(ProcData.data.solenoids);
end
puffList = cell(1, length(solNames));
for sN = 1:length(solNames)
    try
        puffList{sN} = ProcData.data.stimulations.(solNames{sN});
    catch
        puffList{sN} = ProcData.data.solenoids.(solNames{sN});
    end
end
puffTimes = cell2mat(puffList);
end

function [Stim] = GetStimdata_FP(ProcData)
whiskerSamplingRate = ProcData.notes.dsFs;
forceSensorSamplingRate = ProcData.notes.dsFs;
puffTimes = GetPuffTimes_FP(ProcData);
trialDuration = ProcData.notes.trialDuration_sec;

% Set time intervals for pre and post periods
preTime = 1;
postTime = 1;

% Get stimulation IDs
try
    solNames = fieldnames(ProcData.data.stimulations);
catch
    solNames = fieldnames(ProcData.data.solenoids);
end

Stim.solenoidName = cell(length(puffTimes), 1);
Stim.eventTime = zeros(length(puffTimes), 1);
Stim.whiskScore_Pre = zeros(length(puffTimes), 1);
Stim.whiskScore_Post = zeros(length(puffTimes), 1);
Stim.movementScore_Pre = zeros(length(puffTimes), 1);
Stim.movementScore_Post = zeros(length(puffTimes), 1);

j = 1;
for sN = 1:length(solNames)
    try
        solPuffTimes = ProcData.data.stimulations.(solNames{sN});
    catch
        solPuffTimes = ProcData.data.solenoids.(solNames{sN});
    end
    for spT = 1:length(solPuffTimes)
        if trialDuration - solPuffTimes(spT) <= postTime
            disp(['Puff at time: ' num2str(solPuffTimes(spT)) ' is too close to trial end'])
            continue;
        end
        % Set indexes for pre and post periods
        wPuffInd = round(solPuffTimes(spT) * whiskerSamplingRate);
        mPuffInd = round(solPuffTimes(spT) * forceSensorSamplingRate);
        wPreStart = max(round((solPuffTimes(spT) - preTime) * whiskerSamplingRate), 1);
        mPreStart = max(round((solPuffTimes(spT) - preTime) * forceSensorSamplingRate), 1);
        wPostEnd = round((solPuffTimes(spT) + postTime) * whiskerSamplingRate);
        mPostEnd = round((solPuffTimes(spT) + postTime) * forceSensorSamplingRate);
        % Calculate whisking and movement scores
        whiskScorePre = sum(ProcData.data.binWhiskerAngle(wPreStart:wPuffInd)) / (preTime * whiskerSamplingRate);
        whiskScorePost = sum(ProcData.data.binWhiskerAngle(wPuffInd:wPostEnd)) / (postTime * whiskerSamplingRate);
        moveScorePre = sum(ProcData.data.binForceSensor(mPreStart:mPuffInd)) / (preTime * forceSensorSamplingRate);
        moveScorePost = sum(ProcData.data.binForceSensor(mPuffInd:mPostEnd)) / (postTime * forceSensorSamplingRate);
        % Add to Stim structure
        Stim.solenoidName{j} = solNames{sN};
        Stim.eventTime(j) = solPuffTimes(spT)';
        Stim.whiskScore_Pre(j) = whiskScorePre';
        Stim.whiskScore_Post(j) = whiskScorePost';
        Stim.movementScore_Pre(j) = moveScorePre';
        Stim.movementScore_Post(j) = moveScorePost';
        j = j + 1;
    end
end

% Calculate time to closest puff
if isempty(puffTimes)
    puffTimes = 0;
end
puffMat = ones(length(puffTimes), 1) * puffTimes;
timeElapsed = abs(nonzeros(puffMat - puffMat'));
if isempty(timeElapsed)
    puffTimeElapsed = 0;
else
    puffTimeElapsed = reshape(timeElapsed, numel(puffTimes) - 1, numel(puffTimes));
end
puffTimeCell = mat2cell(puffTimeElapsed', ones(max(length(puffTimes), 1), 1));
Stim.PuffDistance = puffTimeCell;
end

function [Rest] = GetRestdata_FP(ProcData)
% FIXED: Excludes ENTIRE puff duration + buffer from rest periods
whiskerSamplingRate = ProcData.notes.dsFs;
forceSensorSamplingRate = ProcData.notes.dsFs;
puffTimes = GetPuffTimes_FP(ProcData);
trialDuration = ProcData.notes.trialDuration_sec;
Fs = forceSensorSamplingRate;

%% Get puff duration and buffer parameters
if isfield(ProcData.notes, 'puffDuration_sec')
    puffDuration = ProcData.notes.puffDuration_sec;
elseif isfield(ProcData.data, 'puffDuration')
    puffDuration = ProcData.data.puffDuration;
else
    puffDuration = 1; % Default: 100ms puff
    warning('Puff duration not found in ProcData. Using default 1s.');
end

puffBuffer = 10; % 1s pre/post puff to exclude arousal effects
fprintf('Puff parameters: duration=%.2fs, buffer=%.2fs\n', puffDuration, puffBuffer);

% Get pupil diameter z-scores
if isfield(ProcData.data.Pupil, 'zDiameter')
    pupilZ = ProcData.data.Pupil.zDiameter;
else
    pupilDiameter = ProcData.data.Pupil.Diameter;
    validPupil = pupilDiameter(~isnan(pupilDiameter));
    if isempty(validPupil)
        warning('No valid pupil diameter data available. Skipping pupil-based sleep filtering.');
        pupilZ = nan(size(pupilDiameter));
    else
        pupilMean = mean(validPupil);
        pupilStd = std(validPupil);
        pupilZ = (pupilDiameter - pupilMean) / pupilStd;
    end
end

% Recalculate linked binarized whisker and force sensor data
modBinarizedWhiskers = ProcData.data.binWhiskerAngle;
modBinarizedWhiskers([1, end]) = 1;
modBinarizedForceSensor = ProcData.data.binForceSensor;
modBinarizedForceSensor([1, end]) = 1;
linkThresh = 0.5;
breakThresh = 0;
binWhiskerAngle = LinkBinaryEvents_FP(gt(modBinarizedWhiskers, 0), [linkThresh breakThresh] * whiskerSamplingRate);
binForceSensor = LinkBinaryEvents_FP(gt(modBinarizedForceSensor, 0), [linkThresh breakThresh] * forceSensorSamplingRate);

% Ensure consistent lengths
maxLength = min(length(binWhiskerAngle), length(binForceSensor));
binWhiskerAngle = binWhiskerAngle(1:maxLength);
binForceSensor = binForceSensor(1:maxLength);
sampleVec = 1:maxLength;

% Combine whisking, movement to find non-rest periods
whiskHigh = sampleVec(binWhiskerAngle) / whiskerSamplingRate;
dsBinarizedWhiskers = zeros(1, maxLength);
dsInds = min(max(round(whiskHigh * forceSensorSamplingRate), 1), maxLength);
dsBinarizedWhiskers(unique(dsInds)) = 1;
wfBin = logical(min(dsBinarizedWhiskers + binForceSensor, 1));

%% FIXED: Exclude ENTIRE puff duration + buffer from rest periods
fprintf('Excluding %d puffs with %.2fs duration + %.2fs buffer\n', length(puffTimes), puffDuration, puffBuffer);
for p = 1:length(puffTimes)
    puffStartTime = puffTimes(p) - puffBuffer;
    puffEndTime = puffTimes(p) + puffDuration + puffBuffer;
    puffStartIdx = max(1, round(puffStartTime * Fs));
    puffEndIdx = min(maxLength, round(puffEndTime * Fs));
    wfBin(puffStartIdx:puffEndIdx) = 1;
end

% Find rest periods (periods where wfBin == 0)
restSamples = find(~wfBin);
if isempty(restSamples)
    warning('No rest periods detected in wfBin.');
    Rest.eventTime = [];
    Rest.duration = [];
    Rest.puffDistance = {};
    Rest.whiskDuration = [];
    return;
end

% Group consecutive rest samples into periods
restStarts = restSamples([true, diff(restSamples) > 1]);
restEnds = restSamples([diff(restSamples) > 1, true]);
if length(restEnds) > length(restStarts)
    restEnds = restEnds(1:length(restStarts));
elseif length(restStarts) > length(restEnds)
    restStarts = restStarts(1:length(restEnds));
end

% Calculate stop times and durations
stops = restEnds / Fs;
restDur = (restEnds - restStarts + 1) / Fs;

fprintf('Initial rest periods: %d\n', length(stops));

% Filter out invalid rest periods
minRestDur = 1 ; % at least 1 seconds rest
validRest = restDur >= minRestDur & stops >= restDur;
stops = stops(validRest);
restDur = restDur(validRest);
fprintf('Filtered rest periods (min duration): %d\n', length(stops));

% Additional rest quality check - distance to nearest puff
puffDistValid = true(size(stops));
minPuffDistance = 10.0;
for r = 1:length(stops)
    restCenter = stops(r) - restDur(r)/2;
    distancesToPuffs = abs(puffTimes - restCenter);
    minDistance = min(distancesToPuffs);
    if minDistance < minPuffDistance
        puffDistValid(r) = false;
    end
end
stops = stops(puffDistValid);
restDur = restDur(puffDistValid);
fprintf('Final rest periods (puff distance filter): %d\n', length(stops));

% Calculate whisk durations
nonRestSamples = find(wfBin);
if ~isempty(nonRestSamples)
    whiskStarts = nonRestSamples([true, diff(nonRestSamples) > 1]);
    whiskEnds = nonRestSamples([diff(nonRestSamples) > 1, true]);
    if length(whiskEnds) > length(whiskStarts)
        whiskEnds = whiskEnds(1:length(whiskStarts));
    elseif length(whiskStarts) > length(whiskEnds)
        whiskStarts = whiskStarts(1:length(whiskEnds));
    end
    whiskDur = (whiskEnds - whiskStarts + 1) / Fs;
else
    whiskDur = [];
end

% Control for beginning/end of trial
if ~wfBin(1)
    whiskDur = [NaN, whiskDur];
end
if wfBin(end)
    whiskDur(end) = [];
end

% Pad whiskDur to match rest periods
while length(whiskDur) < length(stops)
    whiskDur(end+1) = NaN;
end
whiskDur = whiskDur(1:length(stops));

% Filter rest periods by pupil z-scores (exclude sleep)
zThreshold = -1.5;
slopeThreshold = -0.005;
restValid = true(size(stops));

for r = 1:length(stops)
    restStartTime = max(0, stops(r) - restDur(r));
    restStartInd = max(1, round(restStartTime * Fs));
    restEndInd = min(length(pupilZ), round(stops(r) * Fs));
    
    if restStartInd >= restEndInd
        restValid(r) = false;
        continue;
    end
    
    restPupilZ = pupilZ(restStartInd:restEndInd);
    validPupilZ = restPupilZ(~isnan(restPupilZ));
    
    if length(validPupilZ) < 2
        restValid(r) = false;
        continue;
    end
    
    meanZ = mean(restPupilZ, 'omitnan');
    
    timePoints = (restStartInd:restEndInd) / Fs - restStartTime;
    validIdx = ~isnan(restPupilZ);
    if sum(validIdx) >= 2
        coeffs = polyfit(timePoints(validIdx), restPupilZ(validIdx), 1);
        slope = coeffs(1);
    else
        slope = 0;
    end
    
    if meanZ <= zThreshold %|| slope <= slopeThreshold
        restValid(r) = false;
    end
end

stops = stops(restValid);
restDur = restDur(restValid);
whiskDur = whiskDur(restValid);
fprintf('Final rest periods (pupil filter): %d\n', length(stops));

% Calculate time to closest puff
if isempty(puffTimes)
    puffTimes = 0;
end
puffMat = ones(length(stops), 1) * puffTimes;
restMat = stops' * ones(1, length(puffTimes)) / Fs;
puffTimeElapsed = abs(restMat - puffMat);
puffTimeCell = mat2cell(puffTimeElapsed, ones(length(stops), 1));

% Compile Rest structure with quality metrics
Rest.eventTime = stops';
Rest.duration = restDur';
Rest.puffDistance = puffTimeCell;
Rest.whiskDuration = whiskDur';

% Quality metrics
Rest.minPuffDistance = zeros(size(stops));
Rest.meanPupilZ = nan(size(stops));
Rest.pupilSlope = nan(size(stops));
for r = 1:length(stops)
    restCenter = stops(r) - restDur(r)/2;
    Rest.minPuffDistance(r) = min(abs(puffTimes - restCenter));
    
    restStartInd = max(1, round(max(0, stops(r) - restDur(r)) * Fs));
    restEndInd = min(length(pupilZ), round(stops(r) * Fs));
    if restStartInd < restEndInd
        restPupilZ = pupilZ(restStartInd:restEndInd);
        Rest.meanPupilZ(r) = mean(restPupilZ, 'omitnan');
        
        timePoints = (restStartInd:restEndInd) / Fs - (stops(r) - restDur(r));
        validIdx = ~isnan(restPupilZ);
        if sum(validIdx) >= 2
            coeffs = polyfit(timePoints(validIdx), restPupilZ(validIdx), 1);
            Rest.pupilSlope(r) = coeffs(1);
        end
    end
end

fprintf('=== REST SUMMARY ===\n');
fprintf('Total rest periods: %d\n', length(Rest.eventTime));
fprintf('Mean duration: %.2fs\n', mean(restDur));
fprintf('Mean min puff distance: %.2fs\n', mean(Rest.minPuffDistance));
fprintf('Mean pupil Z-score: %.3f\n', mean(Rest.meanPupilZ));
fprintf('====================\n');
end