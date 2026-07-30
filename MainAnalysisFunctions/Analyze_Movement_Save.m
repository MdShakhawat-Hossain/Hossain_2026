function Analyze_Movement_Save(animalID, rootFolder)
if nargin < 2
    rootFolder = pwd;
end
combinedDir = fullfile(rootFolder, animalID, 'CombinedImaging');
load(fullfile(combinedDir, 'EventData.mat'), 'EventData');

durations = EventData.CBV.P_NE.Movement.duration;
shortIdx = durations < 1;
intIdx   = durations >= 1 & durations < 3;
longIdx  = durations >= 3;

cats = {'Short','Intermediate','Long'};
catIdx = {shortIdx, intIdx, longIdx};
dataFields = {'CBV','GFP'};
channels   = {'P_NE','P_ACh'};

for i = 1:3
    cat = cats{i};
    idx = catIdx{i};
    for d = 1:length(dataFields)
        df = dataFields{d};
        for c = 1:length(channels)
            ch = channels{c};
            if isfield(EventData, df) && ...
               isfield(EventData.(df), ch) && ...
               isfield(EventData.(df).(ch), 'Movement')
                X = EventData.(df).(ch).Movement.NormData(idx,:);
                Movement_results.(animalID).(cat).(df).(ch).Raw  = X;
                Movement_results.(animalID).(cat).(df).(ch).Mean = mean(X,1);
                Movement_results.(animalID).(cat).(df).(ch).Std  = std(X,0,1);
            end
        end
    end
end

save(fullfile(rootFolder,'Movement_results.mat'),'Movement_results','-v7.3');
fprintf('Saved Movement_results for %s\n', animalID);
end
