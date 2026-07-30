function SpectralResults = RunPSDCoherence_ChunkedSingleBaseline_MultiPair(rootFolder, FP_animalIDs, SpectralResults, runFromStart, pairTypes)
% RunPSDCoherence_ChunkedSingleBaseline_MultiPair
% -------------------------------------------------------------------------
% Runs PSD + coherence for all animals using ONE pass per animal and
% MULTIPLE pairs per pass.
% -------------------------------------------------------------------------

if nargin < 3 || isempty(SpectralResults)
    SpectralResults = struct();
end
if nargin < 4 || isempty(runFromStart)
    runFromStart = 'n';
end
if nargin < 5 || isempty(pairTypes)
    pairTypes = {'NE_CBV_NE_GFP','ACh_CBV_ACh_GFP','NE_GFP_Pupil','ACh_GFP_Pupil'};
end

forceRecalc = strcmpi(runFromStart,'y');

for nn = 1:length(FP_animalIDs)
    animalID = FP_animalIDs{1,nn};

    if ~isfield(SpectralResults,animalID) || forceRecalc
        SpectralResults = AnalyzePSDCoherence_ChunkedSingleBaseline_MultiPair( ...
            animalID, rootFolder, SpectralResults, ...
            'pairTypes', pairTypes, ...
            'forceRecalc', forceRecalc, ...
            'includeRest', false, ...
            'saveAnimalCache', true, ...
            'minSleepMinForAsleep', 10);
    end

    if exist('multiWaitbar','file') == 2
        multiWaitbar('Analyzing PSD + coherence','Value',nn/length(FP_animalIDs));
    else
        fprintf('Analyzing PSD + coherence: %d/%d\n', nn, length(FP_animalIDs));
    end
end

saveDir = fullfile(rootFolder, 'PSD_Coherence_ChunkedSingleBaseline');
if ~exist(saveDir,'dir')
    mkdir(saveDir);
end
save(fullfile(saveDir, 'SpectralResults_MultiPair.mat'), 'SpectralResults', '-v7.3');

end
