function Analyze_OptoStim_Save(animalID, rootFolder)
if nargin < 2
    rootFolder = pwd;
end
combinedDir = fullfile(rootFolder, animalID, 'CombinedImaging');
load(fullfile(combinedDir, 'EventData.mat'), 'EventData');

cats = {'All','PreActive','PreInactive','InactiveToActive','Inactive'};
dataFields = {'CBV','GFP'};
channels   = {'P_NE','P_ACh'};

for i = 1:length(cats)
    cat = cats{i};
    if ~isfield(EventData.CBV.P_NE, cat) && ~strcmp(cat, 'All')
        continue; % skip missing categories
    end

    for d = 1:length(dataFields)
        df = dataFields{d};
        for c = 1:length(channels)
            ch = channels{c};
            if isfield(EventData, df) && ...
               isfield(EventData.(df), ch)
                if strcmp(cat,'All')
                    fieldName = 'OptoStim';
                else
                    fieldName = cat;
                end
                if isfield(EventData.(df).(ch), fieldName)
                    X = EventData.(df).(ch).(fieldName).NormData;
                    OptoStim_results.(animalID).(cat).(df).(ch).Raw  = X;
                    OptoStim_results.(animalID).(cat).(df).(ch).Mean = mean(X,1);
                    OptoStim_results.(animalID).(cat).(df).(ch).Std  = std(X,0,1);
                end
            end
        end
    end
end

save(fullfile(rootFolder,'OptoStim_results.mat'),'OptoStim_results','-v7.3');
fprintf('Saved OptoStim_results for %s\n', animalID);
end
