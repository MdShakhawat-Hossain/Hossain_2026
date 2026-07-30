function RestingBaselines = CalculateRestingBaselines_BothModes_FP_GRABNE( ...
    animalID, targetMinutes, trialDuration_sec, RestData, ManualTimes)

% First: keep your original setDuration logic
RB_set = CalculateRestingBaselines_FP_OPT(animalID, targetMinutes, trialDuration_sec, RestData);

% if isfield(RB_set,'setDuration')
%     disp('RB_set.setDuration is:'); disp(RB_set.setDuration);
% end


% Second: compute manualSelection from the stored time windows
% Use the same dataTypes your pipeline uses
dataTypes = {'CBV','GFP','Isos','cortical_LH','EMG','Pupil','binWhiskerAngle','whiskerAngle','binForceSensor','forceSensor'};
RB_man = CalculateManualRestingBaselines_FromRest_FP( ...
    RestData, ManualTimes, ...
    dataTypes);
% 
% if isfield(RB_man ,'manualSelection')
%     disp('RB_man.manualSelection is:'); disp(RB_man.manualSelection);
% end


% Merge into one struct with the two modes side-by-side
RestingBaselines = struct();

RestingBaselines.setDuration     = RB_set.setDuration; 
RestingBaselines.manualSelection = RB_man.manualSelection;
