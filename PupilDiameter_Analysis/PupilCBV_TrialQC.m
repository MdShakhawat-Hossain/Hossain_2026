function Results = PupilCBV_TrialQC(settings)
% PUPILCBV_TRIALQC Screen pupil tracking, combine matched CBV hemispheres,
% and create QC reports. Existing pupil data are not rebased or z-scored.
%
% Source fields: Pupil_zDiameter.Raw, CBV_P_NE.Raw, CBV_P_ACh.Raw
% Event records must have a shared timeVector and matching trial row count.
% Negative pupil and CBV responses are never rejected on their sign alone.
%
if ~isfolder(settings.outputFolder)
    mkdir(settings.outputFolder);
end

source = loadSources(settings.rootFolder);
manualFile = fullfile(settings.outputFolder, 'PupilCBV_ManualExclusions.csv');
if ~isfile(manualFile)
    manual = table(strings(0, 1), strings(0, 1), zeros(0, 1), 'VariableNames', {'AnimalID', 'Condition', 'TrialIndex'});
    writetable(manual, manualFile);
end
manualOptions = detectImportOptions(manualFile, 'TextType', 'string');
manualOptions = setvartype(manualOptions, {'AnimalID', 'Condition'}, 'string');
manualOptions = setvartype(manualOptions, 'TrialIndex', 'double');
manual = readtable(manualFile, manualOptions);
validateManualExclusions(manual);

% Optional overrides can rescue valid trials or reject missed artifacts.
% Decision must be "accept" or "reject"; original trial numbering is used.
overrideFile = fullfile(settings.outputFolder, 'PupilCBV_ManualOverrides.csv');
if ~isfile(overrideFile)
    overridesTemplate = table(strings(0, 1), strings(0, 1), zeros(0, 1), strings(0, 1), 'VariableNames', {'AnimalID', 'Condition', 'TrialIndex', 'Decision'});
    writetable(overridesTemplate, overrideFile);
end
overrideOptions = detectImportOptions(overrideFile, 'TextType', 'string');
overrideOptions = setvartype(overrideOptions, {'AnimalID', 'Condition', 'Decision'}, 'string');
overrideOptions = setvartype(overrideOptions, 'TrialIndex', 'double');
overrides = readtable(overrideFile, overrideOptions);


Results = struct();
Results.meta = settings;
Results.meta.created = datestr(now, 30);
Results.meta.qualityControlWindow = settings.timeWindow;
Results.meta.qualityControlNote = 'Automated artifact decisions restricted to peri-event -2 to +5 s; original full-length arrays preserved';
Results.meta.pupilSourceField = 'Pupil_zDiameter.Raw';
Results.meta.cbvSourceFields = {'CBV_P_NE.Raw', 'CBV_P_ACh.Raw'};
Results.animals = struct();

qcRows = table();
summaryRows = table();

for mouseIndex = 1:numel(settings.animalIDs)
    animalID = settings.animalIDs{mouseIndex};
    mouseResults = struct();
    fprintf('\nPupil QC: %s (%d/%d)\n', animalID, mouseIndex, numel(settings.animalIDs));

    for conditionIndex = 1:size(settings.conditions, 1)
        condition = settings.conditions{conditionIndex, 1};
        sourceType = settings.conditions{conditionIndex, 2};
        eventKey = settings.conditions{conditionIndex, 3};
        event = findEvent(source, sourceType, animalID, eventKey, settings.category);
        if isempty(event)
            warning('PupilCBV:MissingEvent', '%s / %s: source %s not found.', animalID, condition, eventKey);
            continue;
        end

        [pupil, time] = readSignal(event, 'Pupil_zDiameter');
        if isempty(pupil)
            warning('PupilCBV:MissingPupil', '%s / %s: Pupil_zDiameter.Raw missing.', animalID, condition);
            continue;
        end

        [cbvRH, cbvTimeRH] = readSignal(event, 'CBV_P_NE');
        [cbvLH, cbvTimeLH] = readSignal(event, 'CBV_P_ACh');
        [combinedCBV, cbvContribution] = combineCBV(pupil, time, cbvRH, cbvTimeRH, cbvLH, cbvTimeLH);

        [metrics, pupilRejected, pupilReview, reasons] = pupilQuality(pupil, time, settings);
        cbvRejected = cbvTechnicalQuality(combinedCBV, time, settings);
        manualRejected = false(size(pupilRejected));
        if settings.excludeManualTrials
            manualRejected = manualMask(manual, animalID, condition, size(pupil, 1));
        end

        % Three pupil statuses are kept separately: accepted, review, reject.
        % A review trial is not considered an automatic tracking failure.
        [forceAccept, forceReject] = manualDecisions(overrides, animalID, condition, numel(pupilRejected));
        pupilRejected(forceAccept) = false;
        pupilReview(forceAccept) = false;
        pupilRejected(forceReject) = true;
        pupilReview(forceReject) = false;

        if strcmpi(settings.reviewPolicy, 'exclude')
            accepted = ~(pupilRejected | pupilReview | cbvRejected | manualRejected);
        else
            accepted = ~(pupilRejected | cbvRejected | manualRejected);
        end
        rejected = ~accepted;
        reviewOnly = pupilReview & ~pupilRejected & ~cbvRejected & ~manualRejected;
        reviewOnly(forceAccept | forceReject) = false;

        for trial = 1:numel(rejected)
            if cbvRejected(trial)
                reasons(trial) = appendReason(reasons(trial), 'CBV_missing_or_invalid');
            end
            if manualRejected(trial)
                reasons(trial) = appendReason(reasons(trial), 'manual_exclusion');
            end
            if forceAccept(trial)
                reasons(trial) = "manual_accept";
            end
            if forceReject(trial)
                reasons(trial) = "manual_reject";
            end
        end
        status = repmat("Accepted", numel(rejected), 1);
        status(reviewOnly) = "Review";
        status(rejected & ~reviewOnly) = "Rejected";
        status(forceAccept & ~cbvRejected & ~manualRejected) = "Accepted";

        conditionResult = struct();
        conditionResult.condition = condition;
        conditionResult.eventKey = eventKey;
        conditionResult.animalID = animalID;
        conditionResult.time = time;
        conditionResult.pupil = pupil;
        conditionResult.cbvRH = cbvRH;
        conditionResult.cbvLH = cbvLH;
        conditionResult.combinedCBV = combinedCBV;
        conditionResult.cbvContributingHemispheres = cbvContribution;
        conditionResult.pupilRejected = pupilRejected;
        conditionResult.pupilReview = pupilReview;
        conditionResult.reviewOnly = reviewOnly;
        conditionResult.status = status;
        conditionResult.manualAccepted = forceAccept;
        conditionResult.cbvRejected = cbvRejected;
        conditionResult.manualRejected = manualRejected;
        conditionResult.rejected = rejected;
        conditionResult.accepted = accepted;
        conditionResult.qcReasons = reasons;
        conditionResult.qcMetrics = metrics;
        mouseResults.(condition) = conditionResult;

        row = table(repmat(string(animalID), numel(rejected), 1), repmat(string(condition), numel(rejected), 1), (1:numel(rejected))', status, pupilRejected, pupilReview, cbvRejected, manualRejected, forceAccept, forceReject, accepted, reasons, cbvContribution, metrics.missingFraction, metrics.maxJump, metrics.jitter, metrics.flatFraction, metrics.longestPlateauSec, metrics.nearConstantWindowCount, metrics.largeJumpCount, metrics.snapbackCount, metrics.stepPlateauCount, metrics.noiseWindowMax, metrics.noisyWindowCount, metrics.residualP95, metrics.roughWindowFraction, 'VariableNames', {'AnimalID', 'Condition', 'TrialIndex', 'Status', 'PupilRejected', 'PupilReview', 'CBVRejected', 'ManualRejected', 'ManualAccepted', 'ManualOverrideRejected', 'Accepted', 'Reasons', 'CBVHemispheres', 'MissingFraction', 'MaxJump', 'Jitter', 'FlatFraction', 'LongestPlateauSec', 'NearConstantWindowCount', 'LargeJumpCount', 'SnapbackCount', 'StepPlateauCount', 'NoiseWindowMax', 'NoisyWindowCount', 'ResidualP95', 'RoughWindowFraction'});
        qcRows = [qcRows; row];

        summary = table(string(animalID), string(condition), numel(rejected), nnz(accepted), nnz(pupilReview), nnz(pupilRejected), nnz(cbvRejected), nnz(manualRejected), nnz(cbvContribution == 2), nnz(cbvContribution == 1), 'VariableNames', {'AnimalID', 'Condition', 'TotalTrials', 'AcceptedTrials', 'ReviewTrials', 'PupilRejected', 'CBVFlagged', 'ManualExcluded', 'BothCBVHemispheres', 'SingleCBVHemisphere'});
        summaryRows = [summaryRows; summary];

        if settings.writeFigures
            plotMouseQC(conditionResult, settings);
            plotReviewContactSheets(conditionResult, settings);
        end
        fprintf('  %-16s retained %d/%d, review %d, pupil rejected %d, CBV rejected %d\n', condition, nnz(accepted), numel(accepted), nnz(pupilReview), nnz(pupilRejected), nnz(cbvRejected));
    end

    if ~isempty(fieldnames(mouseResults))
        Results.animals.(animalID) = mouseResults;
    end
end

Results.trialQC = qcRows;
Results.summaryQC = summaryRows;
Results.reviewQC = qcRows(qcRows.PupilReview, :);
writetable(qcRows, fullfile(settings.outputFolder, 'PupilCBV_TrialQC.csv'));
writetable(summaryRows, fullfile(settings.outputFolder, 'PupilCBV_QCSummary.csv'));
writetable(Results.reviewQC, fullfile(settings.outputFolder, 'PupilCBV_ReviewTrials.csv'));
save(fullfile(settings.outputFolder, 'PupilCBV_QCResults.mat'), 'Results', '-v7.3');
if settings.writeFigures
    plotPopulationOverview(Results, settings);
end
fprintf('\nSaved pupil QC results to %s\n', settings.outputFolder);
end

%% Source retrieval, no alteration of original data
function source = loadSources(rootFolder)
source.stim = struct();
source.whisk = struct();
files = {'stim', 'Stim_results_sleep_SingleBaseline.mat', 'Stim_results'; 'whisk', 'Whisk_results_sleep_SingleBaseline.mat', 'Whisk_results'};
for i = 1:size(files, 1)
    path = fullfile(rootFolder, files{i, 2});
    if ~isfile(path)
        warning('PupilCBV:MissingSource', 'Missing %s', path);
        continue;
    end
    loaded = load(path, files{i, 3});
    if isfield(loaded, files{i, 3})
        source.(files{i, 1}) = loaded.(files{i, 3});
    end
end
end

function event = findEvent(source, sourceType, animalID, eventKey, category)
event = [];
parent = source.(sourceType);
if ~isfield(parent, animalID)
    return;
end
mouse = parent.(animalID);
if ~isfield(mouse, eventKey)
    return;
end
node = mouse.(eventKey);
if isfield(node, category)
    event = node.(category);
end
end

function [data, time] = readSignal(event, signal)
data = [];
time = [];
if ~isstruct(event) || ~isfield(event, 'timeVector') || ~isfield(event, signal)
    return;
end
if ~isfield(event.(signal), 'Raw')
    return;
end
data = double(event.(signal).Raw);
time = double(event.timeVector(:)');
if size(data, 2) ~= numel(time)
    if size(data, 1) == numel(time)
        data = data';
    else
        error('PupilCBV:TimeShape', 'Signal %s has incompatible trial/time dimensions.', signal);
    end
end
if any(diff(time) <= 0)
    error('PupilCBV:TimeVector', 'Time vector must be strictly increasing.');
end
end

function [combined, contributors] = combineCBV(pupil, pupilTime, rh, rhTime, lh, lhTime)
% A single trial is the statistical unit. Hemispheres are never counted as separate trials.
% One available hemisphere can contribute, but it is recorded as such.
nTrials = size(pupil, 1);
nTime = size(pupil, 2);
combined = nan(nTrials, nTime);
contributors = zeros(nTrials, 1);
validRH = isempty(rh) == false;
validLH = isempty(lh) == false;
if validRH && (~isequal(size(rh), size(pupil)) || ~isequal(rhTime, pupilTime))
    error('PupilCBV:RHAlignment', 'RH CBV does not match pupil trial rows and time vector.');
end
if validLH && (~isequal(size(lh), size(pupil)) || ~isequal(lhTime, pupilTime))
    error('PupilCBV:LHAlignment', 'LH CBV does not match pupil trial rows and time vector.');
end
if ~validRH && ~validLH
    return;
end
for i = 1:nTrials
    goodRH = validRH && nnz(isfinite(rh(i, :))) >= 0.95 * nTime;
    goodLH = validLH && nnz(isfinite(lh(i, :))) >= 0.95 * nTime;
    if goodRH && goodLH
        combined(i, :) = mean([rh(i, :); lh(i, :)], 1, 'omitnan');
        contributors(i) = 2;
    elseif goodRH
        combined(i, :) = rh(i, :);
        contributors(i) = 1;
    elseif goodLH
        combined(i, :) = lh(i, :);
        contributors(i) = 1;
    end
end
end

%% Quality metrics and exclusion decisions
function [metrics, rejected, review, reasons] = pupilQuality(X, time, settings)
% Pupil tracking QC v5 (event window only). Operates on unmodified Pupil_zDiameter.Raw.
% Reject tracking discontinuities and sustained local noise, NOT response sign.
% Never smooth/repair the actual data used in downstream analysis.
% All metrics below refer exclusively to settings.timeWindow.
selected = time >= settings.timeWindow(1) & time <= settings.timeWindow(2);
T = double(time(selected));
X = double(X(:, selected));
numTrials = size(X, 1);
dt = median(diff(T));

metrics.missingFraction = mean(~isfinite(X), 2);
metrics.maxJump = nan(numTrials, 1);
metrics.jitter = nan(numTrials, 1);
metrics.flatFraction = nan(numTrials, 1);
metrics.longestPlateauSec = nan(numTrials, 1);
metrics.nearConstantWindowCount = zeros(numTrials, 1);
metrics.maxNearConstantWindowRange = nan(numTrials, 1);
metrics.baselineRoughness = nan(numTrials, 1);
metrics.largeJumpCount = zeros(numTrials, 1);
metrics.snapbackCount = zeros(numTrials, 1);
metrics.stepPlateauCount = zeros(numTrials, 1);
metrics.noiseWindowMax = nan(numTrials, 1);
metrics.noisyWindowCount = zeros(numTrials, 1);
metrics.residualP95 = nan(numTrials, 1);
metrics.roughWindowFraction = nan(numTrials, 1);

for trial = 1:numTrials
    pupil = X(trial, :);
    valid = isfinite(pupil);
    if nnz(valid) < settings.minimumFiniteSamples
        continue;
    end

    adjacentValid = valid(1:end-1) & valid(2:end);
    difference = diff(pupil);
    difference(~adjacentValid) = NaN;
    absoluteDifference = abs(difference);
    metrics.maxJump(trial) = max(absoluteDifference, [], 'omitnan');

    flatSamples = adjacentValid & absoluteDifference <= settings.flatDifferenceTolerance;
    metrics.flatFraction(trial) = nnz(flatSamples) / max(1, nnz(adjacentValid));
    metrics.longestPlateauSec(trial) = longestTrueRun(flatSamples) * dt;

    % An almost perfectly constant pupil estimate over seconds is
    % suspicious even when no sharp transition is present. Require both
    % a near-zero range and adequate finite-sample coverage per window.
    flatWindowStarts = T(1):settings.flatlineWindowStepSec:(T(end) - settings.flatlineWindowSec);
    flatWindowRanges = nan(size(flatWindowStarts));
    for windowIndex = 1:numel(flatWindowStarts)
        startTime = flatWindowStarts(windowIndex);
        windowMask = T >= startTime & T < startTime + settings.flatlineWindowSec;
        values = pupil(windowMask & valid);
        expectedSamples = nnz(windowMask);
        if numel(values) < max(8, ceil(0.95 * expectedSamples))
            continue;
        end
        flatWindowRanges(windowIndex) = max(values) - min(values);
    end
    metrics.nearConstantWindowCount(trial) = nnz(flatWindowRanges <= settings.flatlineRangeTolerance);
    if any(isfinite(flatWindowRanges))
        metrics.maxNearConstantWindowRange(trial) = max(flatWindowRanges, [], 'omitnan');
    end

    % Median smoothing is used ONLY to measure tracking residuals.
    % It is never substituted for the pupil waveform.
    windowSamples = max(5, 2 * floor(round(settings.noiseSmoothSec / dt) / 2) + 1);
    background = movmedian(pupil, windowSamples, 'omitnan');
    residual = pupil - background;
    center = median(residual, 'omitnan');
    metrics.jitter(trial) = 1.4826 * median(abs(residual - center), 'omitnan');
    metrics.residualP95(trial) = prctile(abs(residual(isfinite(residual))), 95);

    baseline = T >= settings.baselineWindow(1) & T <= settings.baselineWindow(2);
    if nnz(baseline & valid) >= 10
        baselineResidual = residual(baseline & valid);
        baseCenter = median(baselineResidual, 'omitnan');
        metrics.baselineRoughness(trial) = 1.4826 * median(abs(baselineResidual - baseCenter), 'omitnan');
    end

    % The key v3 addition: evaluate noise in short 1-second epochs.
    % A noisy segment cannot hide within otherwise clean baseline samples.
    localScores = [];
    epochLength = settings.noiseEpochSec;
    epochStep = settings.noiseEpochStepSec;
    epochStarts = T(1):epochStep:(T(end) - epochLength);
    for epochStart = epochStarts
        epoch = T >= epochStart & T < (epochStart + epochLength);
        r = residual(epoch & valid);
        if numel(r) < max(8, round(0.7 * epochLength / dt))
            continue;
        end
        centerLocal = median(r);
        localScores(end+1) = 1.4826 * median(abs(r - centerLocal)); %#ok<AGROW>
    end
    if ~isempty(localScores)
        metrics.noiseWindowMax(trial) = max(localScores);
        metrics.noisyWindowCount(trial) = nnz(localScores >= settings.noiseWindowReviewThreshold);
        metrics.roughWindowFraction(trial) = mean(localScores >= settings.noiseWindowReviewThreshold);
    end

    largeJump = adjacentValid & absoluteDifference >= settings.jumpReviewThreshold;
    metrics.largeJumpCount(trial) = nnz(largeJump);
    jumpIndices = find(largeJump);
    for index = 1:numel(jumpIndices)
        first = jumpIndices(index);
        lookAhead = min(numel(difference), first + max(1, round(settings.snapbackWindowSec / dt)));
        if first >= lookAhead
            continue;
        end
        nearby = difference(first+1:lookAhead);
        opposite = difference(first) .* nearby < 0;
        if any(opposite & abs(nearby) >= settings.jumpReviewThreshold)
            metrics.snapbackCount(trial) = metrics.snapbackCount(trial) + 1;
        end
    end

    % Square-wave tracking is defined by flat segments adjacent to jumps.
    % Long smooth physiological plateaus alone do not trigger hard rejection.
    runEdges = find(diff([false; flatSamples(:); false]));
    for runIndex = 1:2:numel(runEdges)
        first = runEdges(runIndex);
        last = runEdges(runIndex+1) - 1;
        if (last-first+1) * dt < settings.longPlateauSec
            continue;
        end
        nearStart = max(1, first-2);
        nearEnd = min(numel(difference), last+2);
        if any(absoluteDifference(nearStart:nearEnd) >= settings.plateauBoundaryJumpThreshold)
            metrics.stepPlateauCount(trial) = metrics.stepPlateauCount(trial) + 1;
        end
    end
end

missingFlag = metrics.missingFraction > settings.maxMissingFraction;
missingFlag = missingFlag | ~isfinite(metrics.maxJump) | ~isfinite(metrics.jitter);

hardJump = metrics.maxJump >= settings.jumpRejectThreshold;
hardSteps = metrics.stepPlateauCount >= settings.maxStepPlateaus;
hardSnapback = metrics.snapbackCount >= settings.maxSnapbacks;
hardJitter = metrics.jitter >= settings.jitterRejectThreshold;
hardLocalNoise = metrics.noiseWindowMax >= settings.noiseWindowRejectThreshold;
hardLocalNoise = hardLocalNoise | metrics.noisyWindowCount >= settings.maxNoisyWindows;
hardResidualTail = metrics.residualP95 >= settings.residualP95RejectThreshold;
hardRepeatedJumps = metrics.largeJumpCount >= settings.maxLargeJumps;
% Long exact plateaus and overlapping near-constant windows both indicate
% likely tracking freeze. Neither uses pupil response direction or size.
hardFlatline = metrics.longestPlateauSec >= settings.flatlineRejectSec;
hardFlatline = hardFlatline | metrics.nearConstantWindowCount >= settings.flatlineWindowsForReject;

rejected = missingFlag | hardJump | hardSteps | hardSnapback;
rejected = rejected | hardJitter | hardLocalNoise | hardResidualTail | hardRepeatedJumps | hardFlatline;

softJump = metrics.maxJump >= settings.jumpReviewThreshold;
softJitter = metrics.jitter >= settings.jitterReviewThreshold;
softPlateau = metrics.longestPlateauSec >= settings.longPlateauSec;
softFlat = metrics.flatFraction >= settings.maxFlatFraction;
softFlatline = metrics.longestPlateauSec >= settings.flatlineReviewSec;
softFlatline = softFlatline | metrics.nearConstantWindowCount > 0;
softLocalNoise = metrics.noiseWindowMax >= settings.noiseWindowReviewThreshold;
softResidualTail = metrics.residualP95 >= settings.residualP95ReviewThreshold;
review = (softJump | softJitter | softPlateau | softFlat | softFlatline | softLocalNoise | softResidualTail) & ~rejected;

reasons = strings(numTrials, 1);
for trial = 1:numTrials
    if missingFlag(trial), reasons(trial) = appendReason(reasons(trial), 'missing_tracking'); end
    if hardJump(trial), reasons(trial) = appendReason(reasons(trial), 'extreme_jump'); end
    if hardSteps(trial), reasons(trial) = appendReason(reasons(trial), 'step_with_plateau'); end
    if hardSnapback(trial), reasons(trial) = appendReason(reasons(trial), 'snapback'); end
    if hardJitter(trial), reasons(trial) = appendReason(reasons(trial), 'global_jitter'); end
    if hardLocalNoise(trial), reasons(trial) = appendReason(reasons(trial), 'local_noise'); end
    if hardResidualTail(trial), reasons(trial) = appendReason(reasons(trial), 'residual_spikes'); end
    if hardRepeatedJumps(trial), reasons(trial) = appendReason(reasons(trial), 'repeated_jumps'); end
    if hardFlatline(trial), reasons(trial) = appendReason(reasons(trial), 'tracking_flatline'); end
    if review(trial)
        if softJump(trial), reasons(trial) = appendReason(reasons(trial), 'review_jump'); end
        if softJitter(trial), reasons(trial) = appendReason(reasons(trial), 'review_jitter'); end
        if softPlateau(trial), reasons(trial) = appendReason(reasons(trial), 'review_plateau'); end
        if softFlat(trial), reasons(trial) = appendReason(reasons(trial), 'review_flat'); end
        if softFlatline(trial), reasons(trial) = appendReason(reasons(trial), 'review_near_constant'); end
        if softLocalNoise(trial), reasons(trial) = appendReason(reasons(trial), 'review_local_noise'); end
        if softResidualTail(trial), reasons(trial) = appendReason(reasons(trial), 'review_residual_tail'); end
    end
    if reasons(trial) == "", reasons(trial) = "accepted"; end
end
metrics.thresholds = struct('jumpReview', settings.jumpReviewThreshold, 'jumpReject', settings.jumpRejectThreshold, 'noiseWindowReview', settings.noiseWindowReviewThreshold, 'noiseWindowReject', settings.noiseWindowRejectThreshold, ...
    'flatlineReviewSec', settings.flatlineReviewSec, ...
    'flatlineRejectSec', settings.flatlineRejectSec, ...
    'flatlineWindowSec', settings.flatlineWindowSec, ...
    'flatlineRangeTolerance', settings.flatlineRangeTolerance);
end

function bad = cbvTechnicalQuality(CBV, time, settings)
% Technical QC only: missing data and extreme single-sample steps.
selected = time >= settings.timeWindow(1) & time <= settings.timeWindow(2);
Y = CBV(:, selected);
bad = mean(~isfinite(Y), 2) > settings.maxMissingFraction;
steps = nan(size(Y, 1), 1);
for trial = 1:size(Y, 1)
    steps(trial) = max(abs(diff(Y(trial, :))), [], 'all', 'omitnan');
end
limit = max(0.25, robustUpper(steps, 7));
bad = bad | steps > limit | ~isfinite(steps);
end

function limit = robustUpper(values, k)
values = values(isfinite(values));
if isempty(values)
    limit = Inf;
    return;
end
center = median(values);
scale = 1.4826 * median(abs(values - center));
limit = center + k * max(scale, eps);
end

function count = longestTrueRun(flags)
flags = logical(flags(:));
indices = find(diff([false; flags; false]));
if isempty(indices)
    count = 0;
else
    count = max(indices(2:2:end) - indices(1:2:end) );
end
end

function reason = appendReason(reason, extra)
if reason == "" || reason == "accepted"
    reason = string(extra);
else
    reason = reason + ";" + string(extra);
end
end

function validateManualExclusions(manual)
expected = {'AnimalID', 'Condition', 'TrialIndex'};
if ~all(ismember(expected, manual.Properties.VariableNames))
    error('PupilCBV:ManualExclusions', 'Manual exclusions CSV needs AnimalID, Condition, TrialIndex.');
end
end

function rejected = manualMask(manual, animalID, condition, nTrials)
rejected = false(nTrials, 1);
rows = string(manual.AnimalID) == string(animalID) & string(manual.Condition) == string(condition);
indices = manual.TrialIndex(rows);
if any(~isfinite(indices) | indices ~= round(indices) | indices < 1 | indices > nTrials)
    error('PupilCBV:ManualIndex', 'Invalid manual trial index for %s / %s.', animalID, condition);
end
rejected(indices) = true;
end

function [acceptMask, rejectMask] = manualDecisions(overrides, animalID, condition, trialCount)
acceptMask = false(trialCount, 1);
rejectMask = false(trialCount, 1);
if isempty(overrides)
    return;
end
matching = string(overrides.AnimalID) == string(animalID) & string(overrides.Condition) == string(condition);
rows = overrides(matching, :);
for index = 1:height(rows)
    trialIndex = rows.TrialIndex(index);
    if ~isfinite(trialIndex) || trialIndex ~= round(trialIndex) || trialIndex < 1 || trialIndex > trialCount
        error('PupilCBV:OverrideIndex', 'Invalid trial index in pupil overrides for %s / %s.', animalID, condition);
    end
    decision = lower(strtrim(string(rows.Decision(index))));
    if decision == "accept"
        acceptMask(trialIndex) = true;
    elseif decision == "reject"
        rejectMask(trialIndex) = true;
    else
        error('PupilCBV:OverrideDecision', 'Decision must be accept or reject, not %s.', decision);
    end
end
if any(acceptMask & rejectMask)
    error('PupilCBV:OverrideConflict', 'Conflicting decisions for %s / %s.', animalID, condition);
end
end

%% QC figures: actual recordings, accepted/rejected and CBV
function plotMouseQC(D, settings)
figureHandle = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 8.5 11]);
layout = tiledlayout(figureHandle, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
window = D.time >= settings.timeWindow(1) & D.time <= settings.timeWindow(2);
time = D.time(window);

ax = nexttile(layout, 1);
plotMany(ax, time, D.pupil(:, window), true(size(D.accepted)), [0.5 0.5 0.5]);
title(ax, sprintf('All pupil trials (n=%d)', size(D.pupil, 1)));
ylabel(ax, 'Pupil z-diameter');

ax = nexttile(layout, 2);
plotMany(ax, time, D.pupil(:, window), D.accepted, [0.10 0.46 0.68]);
title(ax, sprintf('Accepted (n=%d)', nnz(D.accepted)));
ylabel(ax, 'Pupil z-diameter');

ax = nexttile(layout, 3);
if settings.showRejectedTraces
    plotMany(ax, time, D.pupil(:, window), D.rejected & ~D.reviewOnly, [0.74 0.18 0.18]);
    plotMany(ax, time, D.pupil(:, window), D.reviewOnly, [0.94 0.60 0.13]);
end
title(ax, sprintf('Review %d / rejected %d', nnz(D.reviewOnly), nnz(D.rejected & ~D.reviewOnly)));
ylabel(ax, 'Pupil z-diameter');

ax = nexttile(layout, 4);
hold(ax, 'on');
rawMean = mean(D.pupil(:, window), 1, 'omitnan');
plot(ax, time, rawMean, '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 1.5, 'DisplayName', 'All pupil trials');
if any(D.accepted)
    acceptedMean = mean(D.pupil(D.accepted, window), 1, 'omitnan');
    plot(ax, time, acceptedMean, '-', 'Color', [0.10 0.46 0.68], 'LineWidth', 2, 'DisplayName', 'QC accepted');
end
legend(ax, 'Location', 'best', 'Box', 'off');
title(ax, 'Pupil average before and after QC');
ylabel(ax, 'Pupil z-diameter');

ax = nexttile(layout, 5);
plotMany(ax, time, D.combinedCBV(:, window), D.accepted, [0.74 0.25 0.25]);
hold(ax, 'on');
if any(D.accepted)
    plot(ax, time, mean(D.combinedCBV(D.accepted, window), 1, 'omitnan'), '-', 'Color', [0.85 0.10 0.10], 'LineWidth', 2);
end
title(ax, 'Matched, combined CBV (QC accepted)');
ylabel(ax, 'CBV ΔF/F (%)');

ax = nexttile(layout, 6);
hold(ax, 'on');
scatter(ax, D.qcMetrics.maxJump(D.accepted), D.qcMetrics.jitter(D.accepted), 24, [0.15 0.47 0.65], 'filled', 'DisplayName', 'Accepted');
scatter(ax, D.qcMetrics.maxJump(D.reviewOnly), D.qcMetrics.jitter(D.reviewOnly), 24, [0.93 0.60 0.13], 'filled', 'DisplayName', 'Review');
scatter(ax, D.qcMetrics.maxJump(D.rejected & ~D.reviewOnly), D.qcMetrics.jitter(D.rejected & ~D.reviewOnly), 24, [0.75 0.25 0.25], 'filled', 'DisplayName', 'Rejected');
xlabel(ax, 'Largest sample-to-sample pupil jump (z)');
ylabel(ax, 'High-frequency residual MAD (z)');
title(ax, 'QC decision-space');
legend(ax, 'Location', 'best', 'Box', 'off');

for index = 1:5
    ax = nexttile(layout, index);
    xlim(ax, settings.timeWindow);
    xlabel(ax, 'Peri-event time (s)');
    if ~strcmp(D.condition, 'Whisking2to5')
        xline(ax, 0, '-', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
        xline(ax, 1, '-', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    end
end

title(layout, sprintf('%s | %s | pupil/CBV QC', D.animalID, D.condition), 'FontWeight', 'bold', 'FontSize', 12);
outputName = fullfile(settings.outputFolder, sprintf('PupilQC_%s_%s', D.animalID, D.condition));
saveFigure(figureHandle, outputName, settings.writePNG);
end

function plotReviewContactSheets(D, settings)
% Every flagged trial keeps its original index; a small contact sheet lets
% the user make documented keep/reject decisions without scanning overlays.
if ~settings.writeReviewContactSheets
    return;
end
% Include borderline accepted trials as well: they are the most useful
% examples for detecting false negatives from the automatic QC.
reviewIndices = find(D.pupilReview);
hardIndices = find(D.pupilRejected);
acceptedIndices = find(D.accepted & ~D.pupilReview);
if ~isempty(acceptedIndices)
    candidateScore = D.qcMetrics.jitter(acceptedIndices);
    candidateScore = D.qcMetrics.noiseWindowMax(acceptedIndices) + D.qcMetrics.residualP95(acceptedIndices) + 0.08 * D.qcMetrics.maxJump(acceptedIndices);
    candidateScore(~isfinite(candidateScore)) = -Inf;
    [~, rank] = sort(candidateScore, 'descend');
    acceptedIndices = acceptedIndices(rank(1:min(8, numel(rank))));
end
flagged = unique([reviewIndices(:); acceptedIndices(:); hardIndices(:)], 'stable');
if isempty(flagged)
    return;
end
trialsPerPage = 12;
numPages = min(ceil(numel(flagged) / trialsPerPage), settings.maxReviewPages);
window = D.time >= settings.timeWindow(1) & D.time <= settings.timeWindow(2);
time = D.time(window);
for pageIndex = 1:numPages
    startIndex = (pageIndex - 1) * trialsPerPage + 1;
    endIndex = min(pageIndex * trialsPerPage, numel(flagged));
    selectedTrials = flagged(startIndex:endIndex);
    figureHandle = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 8.5 11]);
    layout = tiledlayout(figureHandle, 4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for plotIndex = 1:numel(selectedTrials)
        trial = selectedTrials(plotIndex);
        ax = nexttile(layout, plotIndex);
        plot(ax, time, D.pupil(trial, window), 'Color', [0.15 0.4 0.65], 'LineWidth', 0.9);
        xlim(ax, settings.timeWindow);
        xlabel(ax, 'Time (s)');
        ylabel(ax, 'Pupil z');
        label = char(D.status(trial));
        title(ax, sprintf('Trial %d | %s | jump %.2f | local %.3f | p95 %.3f', trial, label, D.qcMetrics.maxJump(trial), D.qcMetrics.noiseWindowMax(trial), D.qcMetrics.residualP95(trial)), 'FontSize', 7);
        set(ax, 'Box', 'off', 'FontSize', 7);
    end
    title(layout, sprintf('%s | %s | QC audit (including borderline accepted) %d', D.animalID, D.condition, pageIndex), 'FontSize', 11);
    fileName = fullfile(settings.outputFolder, sprintf('PupilQC_Review_%s_%s_Page%d', D.animalID, D.condition, pageIndex));
    saveFigure(figureHandle, fileName, false);
end
end

function plotMany(ax, time, data, included, color)
hold(ax, 'on');
if numel(included) ~= size(data, 1)
    error('PupilCBV:PlotMask', 'Trace inclusion mask does not match trial rows.');
end
for trial = find(included(:))'
    plot(ax, time, data(trial, :), '-', 'Color', 0.55 * color + 0.45 * [1 1 1], 'LineWidth', 0.65);
end
end

function plotPopulationOverview(Results, settings)
% Three conditions: each mouse contributes one mean, not each trial.
figureHandle = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 8.5 11]);
layout = tiledlayout(figureHandle, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
commonTime = linspace(settings.timeWindow(1), settings.timeWindow(2), 601);

for column = 1:size(settings.conditions, 1)
    condition = settings.conditions{column, 1};
    pupilMice = nan(numel(settings.animalIDs), numel(commonTime));
    cbvMice = pupilMice;
    for mouse = 1:numel(settings.animalIDs)
        animalID = settings.animalIDs{mouse};
        if ~isfield(Results.animals, animalID)
            continue;
        end
        if ~isfield(Results.animals.(animalID), condition)
            continue;
        end
        D = Results.animals.(animalID).(condition);
        if nnz(D.accepted) < settings.minAcceptedTrialsForMean
            continue;
        end
        pupilMean = mean(D.pupil(D.accepted, :), 1, 'omitnan');
        cbvMean = mean(D.combinedCBV(D.accepted, :), 1, 'omitnan');
        pupilMice(mouse, :) = interp1(D.time, pupilMean, commonTime, 'linear', NaN);
        cbvMice(mouse, :) = interp1(D.time, cbvMean, commonTime, 'linear', NaN);
    end

    ax = nexttile(layout, column);
    plotAcrossMice(ax, commonTime, pupilMice, [0.12 0.45 0.7]);
    ylabel(ax, 'Pupil z-diameter');
    title(ax, condition, 'Interpreter', 'none');

    ax = nexttile(layout, column + 3);
    plotAcrossMice(ax, commonTime, cbvMice, [0.78 0.15 0.17]);
    ylabel(ax, 'Combined CBV ΔF/F (%)');

    for row = 0:1
        ax = nexttile(layout, column + row * 3);
        xlim(ax, settings.timeWindow);
        xlabel(ax, 'Peri-event time (s)');
        if ~strcmp(condition, 'Whisking2to5')
            xline(ax, 0, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
            xline(ax, 1, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
        end
    end
end

title(layout, 'Exploratory Figure 2 | Pupil and combined CBV following pupil-tracking QC', 'FontWeight', 'bold');
saveFigure(figureHandle, fullfile(settings.outputFolder, 'Figure2_Exploratory_PupilCBV'), settings.writePNG);
end

function plotAcrossMice(ax, time, matrix, color)
hold(ax, 'on');
for mouse = 1:size(matrix, 1)
    if any(isfinite(matrix(mouse, :)))
        plot(ax, time, matrix(mouse, :), '-', 'Color', [0.72 0.72 0.72], 'LineWidth', 0.8);
    end
end
validCount = sum(isfinite(matrix), 1);
if any(validCount)
    avg = mean(matrix, 1, 'omitnan');
    err = std(matrix, 0, 1, 'omitnan') ./ sqrt(max(1, validCount));
    ok = isfinite(avg) & isfinite(err);
    if nnz(ok) > 2
        fill(ax, [time(ok) fliplr(time(ok))], [avg(ok) - err(ok), fliplr(avg(ok) + err(ok))], color, 'FaceAlpha', 0.18, 'EdgeColor', 'none');
    end
    plot(ax, time, avg, '-', 'Color', color, 'LineWidth', 2);
end
end

function saveFigure(figureHandle, outputName, makePNG)
set(figureHandle, 'PaperUnits', 'inches', 'PaperSize', [8.5 11], 'PaperOrientation', 'portrait');
set(figureHandle, 'PaperPositionMode', 'manual', 'PaperPosition', [0 0 8.5 11]);
savefig(figureHandle, [outputName '.fig']);
print(figureHandle, [outputName '.pdf'], '-dpdf', '-painters');
if makePNG
    exportgraphics(figureHandle, [outputName '.png'], 'Resolution', 250);
end
close(figureHandle);
end
