function Analyze_Stim_Save(animalID, rootFolder)
% Analyze_Stim_Save
% Extracts and saves raw, mean, and std for each Stim subtype per data type.
%
% Output saved as: <rootFolder>/Stim_results.mat
%
% Structure:
% Stim_results.(animalID).(StimType).(DataType).(Channel).Raw
%                                             .Mean
%                                             .Std

if nargin < 2
    rootFolder = pwd;
end

combinedDir = fullfile(rootFolder, animalID, 'CombinedImaging');
load(fullfile(combinedDir, 'EventData.mat'), 'EventData');

stimTypes = {'LPadSol','RPadSol','AudSol'};
dataFields = {'CBV','GFP'};
channels   = {'P_NE','P_ACh'};

for s = 1:length(stimTypes)
    stim = stimTypes{s};
    for d = 1:length(dataFields)
        df = dataFields{d};
        for c = 1:length(channels)
            ch = channels{c};
            if isfield(EventData, df) && ...
               isfield(EventData.(df), ch) && ...
               isfield(EventData.(df).(ch), stim)
                X = EventData.(df).(ch).(stim).NormData; % events x samples
                Stim_results.(animalID).(stim).(df).(ch).Raw  = X;
                Stim_results.(animalID).(stim).(df).(ch).Mean = mean(X,1);
                Stim_results.(animalID).(stim).(df).(ch).Std  = std(X,0,1);
            end
        end
    end
end

save(fullfile(rootFolder,'Stim_results.mat'),'Stim_results','-v7.3');
fprintf('Saved Stim_results for %s\n', animalID);
end
