function BuildFinalCBVCache(parentFolder)
% Rebuild the pooled and filtered input cache without fitting a model.
cfg = struct();
cfg.neachFolder = fullfile(parentFolder,'NEACh');
cfg.camFolder = fullfile(parentFolder,'CaMKIIa');
cfg.neachMeansDir = fullfile(cfg.neachFolder,'Summary Figures and Structures');
cfg.camMeansDir = fullfile(cfg.camFolder,'CaMKIIa_Analysis','Means');
cfg.camFullDataDir = fullfile(cfg.camFolder,'CaMKIIa_Analysis');
cfg.fs = 30;
cfg.poolTrials = true;
cfg.filterInputs = true;
cfg.lowpassHz = 1;

assert(isfolder(cfg.neachMeansDir),'NEACh exports not found.');
assert(isfolder(cfg.camMeansDir),'CaMKIIa exports not found.');
assert(isfolder(cfg.camFullDataDir),'CaMKIIa full-data folder not found.');

Data = BuildCombinedModelData(cfg);
Data.training = filterSignals(Data.training,cfg);
for k = 1:numel(Data.transfers)
    Data.transfers(k).data = filterSignals(Data.transfers(k).data,cfg);
end

cacheSettings = struct('version',4, ...
    'neachMeansDir',cfg.neachMeansDir, ...
    'camMeansDir',cfg.camMeansDir, ...
    'camFullDataDir',cfg.camFullDataDir, ...
    'fs',cfg.fs,'poolTrials',cfg.poolTrials, ...
    'filterInputs',cfg.filterInputs,'lowpassHz',cfg.lowpassHz);

cacheDir = fullfile(parentFolder,'CombinedModel','Cache');
if ~isfolder(cacheDir), mkdir(cacheDir); end
cacheFile = fullfile(cacheDir,'CombinedFilteredInputs.mat');
tempFile = [tempname(cacheDir) '.mat'];
try
    save(tempFile,'Data','cacheSettings','-v7.3');
    [ok,msg] = movefile(tempFile,cacheFile,'f');
    assert(ok,'Cannot save rebuilt input cache: %s',msg);
catch ME
    if isfile(tempFile), delete(tempFile); end
    rethrow(ME)
end
fprintf('Rebuilt inputs: %s\n',cacheFile);
end

function D = filterSignals(D,cfg)
[b,a] = butter(3,cfg.lowpassHz/(cfg.fs/2),'low');
fields = {'NE','ACh','CaMKIIa','Pupil','CBV', ...
    'Pupil_NEACh','Pupil_CaMKIIa','CBV_NEACh','CBV_CaMKIIa'};
for j = 1:numel(fields)
    nm = fields{j};
    if ~isfield(D,nm) || isempty(D.(nm)), continue; end
    v = D.(nm);
    assert(all(isfinite(v(:))), ...
        'Nonfinite input in %s; inspect original data.',nm);
    D.(nm) = filtfilt(b,a,v(:));
end
end
