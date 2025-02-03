function [decData,decFileIDs,decDurations,decEventTimes] = RemoveSleepData(data,fileIDs,durations,eventTimes,AnimalID)

% purpose: remove any whisker stimulus if the mouse was already whisking;

x = 1;
    for a = 1:size(data,1)
        fileID = fileIDs{a,1};
        % startTime = eventTimes(a,1) - 15;
        % endTime = eventTimes(a,1) + 15;
        ProcFileName = [AnimalID '_' fileID '_ProcData.mat']; 
        load(ProcFileName);
        binWhisker = ProcData.data.binWhiskerAngle;
        WhiskerAngle = ProcData.data.whiskerAngle;
        samplingRate = ProcData.notes.dsFs;
        % check if the whisker was moved before the stimulus onset.
        PreStimSampleNumber = (ceil(eventTimes(a,1)/5)) - 1; 
        StimSampleNumber = (ceil(eventTimes(a,1)/5)); 
        StimSleepSamples = ProcData.sleep.logicals.Manual.awakeLogical((PreStimSampleNumber) :StimSampleNumber);
        SleepNumber = sum(StimSleepSamples);

        % for LL = 1:size(data,1)
            % startTime = eventTimes(a,1) - 15;
            % endTime = eventTimes(a,1) + 15;
            % subplot(311)
            % plot(data(a,:));
            % subplot(312)
            % plot(binWhisker(round(startTime*samplingRate):round(endTime*samplingRate)));
            % subplot(313)
            % plot(WhiskerAngle(round(startTime*samplingRate):round(endTime*samplingRate)));
            % xline(450,'k');
           
        % end
        
    
        if SleepNumber == 0
                if iscell(data) == true
                    decData{x,1} = data{a,1};
                else
                    decData(x,:) = data(a,:);
                end
                decFileIDs{x,1} = fileIDs{a,1};
                decDurations(x,1) = durations(a,1);
                decEventTimes(x,1) = eventTimes(a,1);
                x = x + 1;
        end

         % close all;
    end

end

