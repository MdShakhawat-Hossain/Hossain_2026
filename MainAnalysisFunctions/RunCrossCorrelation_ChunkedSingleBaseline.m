function CrossCorrResults = RunCrossCorrelation_ChunkedSingleBaseline(rootFolder, FP_animalIDs, CrossCorrResults, runFromStart)
% RunCrossCorrelation_ChunkedSingleBaseline
% -------------------------------------------------------------------------
% Runs per-animal cross-correlation, then makes population figures, then
% saves the NEW CrossCorrResults struct at the very end.
% -------------------------------------------------------------------------

if nargin < 3 || isempty(CrossCorrResults)
    CrossCorrResults = struct();
end
if nargin < 4 || isempty(runFromStart)
    runFromStart = 'n';
end
forceRecalc = strcmpi(runFromStart, 'y');

for nn = 1:length(FP_animalIDs)
    animalID = FP_animalIDs{1, nn};

    if ~isfield(CrossCorrResults, animalID) || forceRecalc
        CrossCorrResults = AnalyzeCrossCorrelation_ChunkedSingleBaseline( ...
            animalID, rootFolder, CrossCorrResults, ...
            'forceRecalc', forceRecalc, ...
            'includeRest', false, ...
            'saveAnimalCache', true);
    end

    if exist('multiWaitbar', 'file') == 2
        multiWaitbar('Analyzing cross correlation', 'Value', nn/length(FP_animalIDs));
    else
        fprintf('Analyzing cross correlation: %d/%d\n', nn, length(FP_animalIDs));
    end
end

[~, ~, PopulationSummary] = PlotCrossCorrelationPopulation_ChunkedSingleBaseline( ...
    rootFolder, FP_animalIDs, CrossCorrResults, 'includeRest', false, 'saveFigs', true);

saveDir = fullfile(rootFolder, 'CrossCorrelation_ChunkedSingleBaseline');
if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end
save(fullfile(saveDir, 'CrossCorrResults_ChunkedSingleBaseline.mat'), 'CrossCorrResults', 'PopulationSummary', '-v7.3');
end
