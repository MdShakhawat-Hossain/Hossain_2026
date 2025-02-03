function [decData,decFileIDs,decDurations,decEventTimes] = RemoveWhiskData(data,fileIDs,durations,eventTimes,AnimalID)

% purpose: remove any whisker stimulus if the mouse was already whisking;

x = 1;
    for a = 1:size(data,1)
        fileID = fileIDs{a,1};
        % startTime = eventTimes(a,1) - 15;
        % endTime = eventTimes(a,1) + 15;
        ProcFileName = [AnimalID '_' fileID '_ProcData.mat']; 
        load(ProcFileName);
        % binWhisker = ProcData.data.binWhiskerAngle;
        WhiskerAngle = ProcData.data.whiskerAngle;
        samplingRate = ProcData.notes.dsFs;
        % check if the whisker was moved before the stimulus onset.
        % PreStimSampleNumber = round((eventTimes(a,1) - 5)*samplingRate); 
        % StimSampleNumber = round((eventTimes(a,1)+0.025)*samplingRate); 
        % StimWhiskSamples = binWhisker((PreStimSampleNumber + 1) :StimSampleNumber);
        % WhiskNumber = sum(StimWhiskSamples);

        startTime = eventTimes(a,1) - 15;
        endTime = eventTimes(a,1) + 15;

        resampledWhisk = WhiskerAngle(round(startTime*samplingRate):round(endTime*samplingRate));
        binWhisk = BinarizeWhiskers_FP(resampledWhisk,samplingRate,3000,3000);
        StimWhiskSamples = binWhisk(420:450);
        WhiskNumber = sum(StimWhiskSamples);
        
        
        
        % subplot(211)
        % plot(resampledWhisk); hold on
        % xlim([1 900])
        % xline(450,'k');
        % subplot(212)
        % plot(binWhisk); hold on;
        % xline(450,'k');
        % xlim([1 900])
           
        % end
        
    
        if WhiskNumber == 0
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

