clear all; clc; close all
AnimalID = 'NEACh049';
OriginalFolder = pwd;
% folderDay = dir(OriginalFolder );
% dirFlags = [folderDay.isdir];
% ExpDays = folderDay(dirFlags);
% ExpDayNames =  {ExpDays(3:end).name}; % find the folders.

ExpDayNames = {'ControlDay','FirstDay','SecondDay','ThirdDay','LastDay'};
%generate path
for K = 1:length(ExpDayNames)
    Filepath = [OriginalFolder '\' ExpDayNames{1,K} '\' AnimalID '\CombinedImaging' ];

    cd(Filepath)
    %list all the ProcData files
    ProcDataFileStruct = dir('*_ProcData.mat');
    ProcDataFiles = {ProcDataFileStruct.name}';
    REMDurations = [];
    for ProcFile = 1:1:length(ProcDataFiles)
        ProcDataFileID = char(ProcDataFiles{ProcFile,1});
        [REMDurations_s] = REMStatsCalculation(ProcDataFileID); % call the function
        REMDurations = [REMDurations, REMDurations_s];
        clear REMDurations_s
    end
    
%%
DurationsREM = REMDurations(REMDurations > 0);

    if ~isempty(DurationsREM)
        DurationsREM = DurationsREM.*5; 
    
        % Total time spent in REM Sleep
        REMTime(K) =  sum(DurationsREM); % excluding REMs that started before the recording started or ended after the recording ended. 
        
        % calculate number of REM 
        REMBouts(K) = length(DurationsREM);
        
        % Calculate how many REMs are shorted than 30 seconds
        shortREM(K) = length(find(DurationsREM < 30));
    
        %longest REM Duration
        MaxREM(K) = max(DurationsREM);
        % clear REMDurations REMDurations_s
    end
    clear REMDurations REMDurations_s
    cd(OriginalFolder);
end
figure;
ax1 = subplot(411);
plot(REMBouts,'*-');title('REM Bouts');ylabel('number')
xticks([1 2 3 4 5])
xticklabels({'Saline','FirstDay','SecondDay','Thirday','NoInjection'})

ax2 = subplot(412);
plot(REMTime,'*-');title('Total REM Time');ylabel('time')
xticks([1 2 3 4 5])
xticklabels({'Saline','FirstDay','SecondDay','Thirday','NoInjection'})

ax3 = subplot(413);
plot(MaxREM,'*-');title('Longest REM Bout'); ylabel('time')
xticks([1 2 3 4 5])
xticklabels({'Saline','FirstDay','SecondDay','Thirday','NoInjection'})

ax4 = subplot(414);
plot(shortREM,'*-');title('REM Shorter Than 30 seconds'); ylabel('time')
xticks([1 2 3 4 5])
xticklabels({'Saline','FirstDay','SecondDay','Thirday','NoInjection'})

linkaxes([ax1,ax2,ax3,ax4],'x')
%% find the REM locations

function [REMDurations_Func] = REMStatsCalculation(ProcDataFileID) 
        load(ProcDataFileID);
           
        REMDurations_Func = 0;

        REMLogical = double(ProcData.sleep.logicals.Manual.remLogical);
            REMEntry = diff(REMLogical);
            PosLocation = find(REMEntry == 1);
            NegLocation = find(REMEntry == -1);
            
            % calculate REM duration
            if length(PosLocation) >= length(NegLocation)
                for PN = 1:1:length(PosLocation)
                    REMDurations_Func(PN) = NegLocation(PN) - PosLocation(PN) - 1;    
                end
            
            elseif length(PosLocation) < length(NegLocation) % can happen if the session start with REM
                for PN = 2:1:length(NegLocation)
                    REMDurations_Func(PN-1) = NegLocation(PN) - PosLocation(PN-1) - 1;    
                end
            end
end
