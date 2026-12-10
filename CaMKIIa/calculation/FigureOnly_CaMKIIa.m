function FigureOnly_CaMKIIa(runFolder,FP_animalIDs,hemisphereSelection,combineValidHemispheres)
% Plot only from cached outputs. No analysis, optimizer, or model fitting.
if nargin<4,combineValidHemispheres=true;end
if nargin<1 || isempty(runFolder),runFolder=fullfile(pwd,'CaMKIIa_Analysis');end
assert(isfolder(runFolder),'Analysis output directory is missing.');
FP_animalIDs=cellstr(string(FP_animalIDs));
% Build AnalysisResults from saved compact caches, no raw analysis.
AnalysisResults=struct();
for k=1:numel(FP_animalIDs)
    AnalysisResults.(FP_animalIDs{k})=struct();
end
for item={'features','transitions'}
    source=fullfile(runFolder,[item{1} '_compact.mat']);
    if ~isfile(source),continue;end
    cache=load(source);
    if ~isfield(cache,'BlockResults'),continue;end
    key='EventFeatures';
    if strcmp(item{1},'transitions'),key='Transitions';end
    for k=1:numel(FP_animalIDs)
        id=FP_animalIDs{k};
        if isfield(cache.BlockResults,id)
            AnalysisResults.(id).(key)=cache.BlockResults.(id);
        end
    end
end
leftAnimals={};rightAnimals={};
for k=1:numel(FP_animalIDs)
    id=FP_animalIDs{k};
    assert(isfield(hemisphereSelection,id),'Missing hemisphere choice for %s',id);
    side=upper(string(hemisphereSelection.(id)));
    if any(side==["LH","BOTH"]),leftAnimals{end+1}=id;end %#ok<AGROW>
    if any(side==["RH","BOTH"]),rightAnimals{end+1}=id;end %#ok<AGROW>
end
if all(arrayfun(@(i)isfield(AnalysisResults.(FP_animalIDs{i}),'EventFeatures'),1:numel(FP_animalIDs)))
    groups=struct('GFP_NE',{rightAnimals},'GFP_ACh',{leftAnimals}, ...
       'CBV_NE',{rightAnimals},'CBV_ACh',{leftAnimals}, ...
       'GFP_Comb',{FP_animalIDs},'CBV_Comb',{FP_animalIDs}, ...
       'Pupil',{FP_animalIDs},'OptoStim',{FP_animalIDs});
    OriginalFeatures_CaMKIIa(runFolder,'y',filesep,AnalysisResults,FP_animalIDs,'mean',true,...
      'baselineMode','BoutBL','plotGFPMode','combined','plotCBVMode','combined', ...
      'groups',groups,'useOptoStim',false,'makeStimNormalizedCopy',false, ...
      'combineValidHemispheres',combineValidHemispheres, ...
      'hemisphereSelection',hemisphereSelection);
else
    warning('Feature cache incomplete; feature figures skipped.');
end
if all(arrayfun(@(i)isfield(AnalysisResults.(FP_animalIDs{i}),'Transitions'),1:numel(FP_animalIDs)))
    cfg=struct();cfg.makeFigures=true;cfg.savePopMeanCI=false;
    cfg.plotMain=true;cfg.plotCBVvsPupil=true;cfg.plotGFPvsPupil=true;
    cfg.cbvMode='combined';cfg.gfpMode='ne';cfg.plotACh=false;
    cfg.labels=struct('CBVRH','CBV RH','CBVLH','CBV LH', ...
        'CBVCombined','CBV','NE','CaMKIIa','ACh','CaMKIIa LH','Pupil','Pupil');
    cfg.groups=struct('NE_GFP',{rightAnimals},'ACh_GFP',{leftAnimals}, ...
        'NE_CBV',{rightAnimals},'ACh_CBV',{leftAnimals}, ...
        'CBV_Comb',{FP_animalIDs},'Pupil',{FP_animalIDs});
    cfg.combineValidHemispheres=combineValidHemispheres;
    cfg.hemisphereSelection=hemisphereSelection;
    OriginalTransitions_CaMKIIa(runFolder,'y',filesep,AnalysisResults,FP_animalIDs,'CaMKIIa','cfg',cfg);
else
    warning('Transition cache incomplete; transition figures skipped.');
end
cfg=struct();cfg.labels.data=struct('CBVLH','CBV LH','CBVRH','CBV RH', ...
    'NE','CaMKIIa','ACh','CaMKIIa LH','Pupil','Pupil (zD)');
cfg.groups=struct('GFP_NE',{rightAnimals},'GFP_ACh',{leftAnimals}, ...
    'CBV_NE',{rightAnimals},'CBV_ACh',{leftAnimals},'Pupil',{FP_animalIDs});
cfg.combineValidHemispheres=combineValidHemispheres;
cfg.hemisphereSelection=hemisphereSelection;
for ev={'stim','whisk','movement'}
    try
        OriginalEvents_CaMKIIa(runFolder,runFolder,ev{1},FP_animalIDs, ...
            'saveFigs','y','savePopMeanCI',false,'makeFigures',true, ...
            'cfg',cfg,'useSleepCats',true,'combineCBV',combineValidHemispheres, ...
            'cbvCombineMode','meanOfMeans','gfpHemi','ne', ...
            'legendMode','CAMKIIA','dataVersion','compact');
    catch ME
        warning('Event figure %s could not load cached data: %s',ev{1},ME.message);
    end
end

if isfile(fullfile(runFolder,'CrossCorrelation_CaMKIIa.mat'))
    X=load(fullfile(runFolder,'CrossCorrelation_CaMKIIa.mat'),'CrossCorrResults');
    OriginalCrossCorrelation_CaMKIIa(runFolder,FP_animalIDs,X.CrossCorrResults, ...
        'includeRest',true,'saveFigs',true,'useCaMKIIaLabels',true, ...
        'combineValidHemispheres',combineValidHemispheres, ...
        'hemisphereSelection',hemisphereSelection);
else
    warning('Cross-correlation cache missing; figures skipped.');
end
if isfile(fullfile(runFolder,'CoherencePSD_CaMKIIa.mat'))
    X=load(fullfile(runFolder,'CoherencePSD_CaMKIIa.mat'),'SpectralResults');
    OriginalSpectral_CaMKIIa(runFolder,FP_animalIDs,X.SpectralResults, ...
        'includeRest',true,'saveFigs',true,'fpass',[5e-3 1], ...
        'useCaMKIIaNames',true,'showError',true,'errorMode','sem', ...
        'combineValidHemispheres',combineValidHemispheres, ...
        'hemisphereSelection',hemisphereSelection,'showConfCLine',true);
else
    warning('Spectral cache missing; PSD/coherence figures skipped.');
end
for side={'Left','Right','Combined'}
    folder=fullfile(runFolder,'models',side{1});
    modelFile=fullfile(folder,'ModelResults.mat');
    if ~isfile(modelFile),continue;end
    X=load(modelFile,'Results'); R=X.Results;
    if ~isfield(R,'selectedAnimalIDs') || ...
            ~isequal(sort(string(R.selectedAnimalIDs(:))),sort(string(FP_animalIDs(:))))
        warning('Saved %s model was fitted to a different selection. Skipping model plots (no refit).',side{1});
        continue
    end
    if isfield(R,'training') && isfield(R,'models')
        for nm=string(fieldnames(R.models))'
            PlotCachedModel_CaMKIIa(R.training,R.models.(nm), ...
                char(nm),folder,side{1},R.tests);
        end
    end
end
end
