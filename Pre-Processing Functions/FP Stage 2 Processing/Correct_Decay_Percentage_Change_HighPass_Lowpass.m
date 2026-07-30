function [expCorrected_percentage,expCorrected_ZScored,Params] = Correct_Decay_Percentage_Change_HighPass_Lowpass(FiberData,Forcesensor,Params, ChannelName,trimStart,trimEnd)

            RawData=filtfilt(Params.sos_Low,Params.g_Low,FiberData); %Low pass filter data below 1Hz before fitting to remove metabolic clearance/photobleaching trends
            %% remove some data to perform a better fit
            sampleStart = floor(trimStart*Params.DataFs); % samples to be removed from the start
            sampleEnd = floor(trimEnd*Params.DataFs); % samples to be removed from the end
            
            RawData = RawData(sampleStart+1:end-sampleEnd,:); % remove data from the front and end
            Forcesensor = Forcesensor(sampleStart+1:end-sampleEnd); % remove data from the front and end
            figTime=(1:length(RawData(:,1)))/(Params.DataFs*60); % figure time. usefull for ploting the data. 
            %% get the filter properties
            Params.decay_Freq = 0.001;
            Params.high_Freq=0.001;

            [z,p,k]=butter(3,Params.decay_Freq/(0.5*Params.DataFs),'low'); 
            [Params.sos_decay,Params.g_decay]=zp2sos(z,p,k);            

            [z,p,k]=butter(3,Params.high_Freq/(0.5*Params.DataFs),'high'); 
            [Params.sos_high,Params.g_high]=zp2sos(z,p,k);
            %% perform the filters to remove the decay and calculate moving average
            LowPassFitData = filtfilt(Params.sos_decay,Params.g_decay,RawData); % low pass filtered fit line. Also represent the mean. F0. 
            HighPassData = filtfilt(Params.sos_high,Params.g_high,RawData); % High pass filtered data. Also represents the absolute changes. Fluoresence - Mean. Delta F
            %% calculate percentage changes
            expCorrected_percentage.F405 = 100*(HighPassData(:,1)./LowPassFitData(:,1));
            expCorrected_percentage.F465 = 100*(HighPassData(:,2)./LowPassFitData(:,2));
            expCorrected_percentage.F560 = 100*(HighPassData(:,3)./LowPassFitData(:,3));
            %% calculate Z-Scored Changes
            % calculate the standard deviation 
            STD.F405 = sqrt(sum(HighPassData(:,1).^2)/(length(HighPassData(:,1))-1));
            STD.F465 = sqrt(sum(HighPassData(:,2).^2)/(length(HighPassData(:,2))-1));
            STD.F560 = sqrt(sum(HighPassData(:,3).^2)/(length(HighPassData(:,3))-1));

            expCorrected_ZScored.F405 = HighPassData(:,1)./STD.F405;
            expCorrected_ZScored.F465 = HighPassData(:,2)./STD.F465;
            expCorrected_ZScored.F560 = HighPassData(:,3)./STD.F560;
            %% plot the percentage changed data
            %405
            PercentImage405 = figure('Visible','off');  
            subplot(811)
            plot(figTime, Forcesensor);            
            ylabel('movement');title('force sensor movement');legend('force sensor')
            set(gca,'Xticklabel',[])

            subplot(8,1,2:3)
            plot(figTime, RawData(:,1));
            hold on
            plot(figTime, LowPassFitData(:,1));
            ylabel('fluoresence value');title('fluoresence decay correction');legend('Raw Data','Fit Line')
            set(gca,'Xticklabel',[])

            subplot(8,1,4:5)
            plot(figTime, HighPassData(:,1));
            set(gca,'Xticklabel',[])
            ylabel('fluoresence value');title('fluoresence decay correction');legend('Corrected Data')

            subplot(8,1,6:8)
            plot(figTime, expCorrected_percentage.F405);
            xlabel('time (min)'); 
            ylabel('\Delta F/F (%)');title('Percentage fluoresence change');

            PercentImage405.WindowState = 'minimized';
            drawnow;
            saveas(gcf,['../Figures/Corrections/' Params.savepath 'expcorrected_percentage' ChannelName '405' '.fig'],'fig')
            saveas(gcf,['../Figures/Corrections/' Params.savepath 'expcorrected_percentage' ChannelName '405' '.png'],'png')        
            close(PercentImage405)

            % 465
            PercentImage465 = figure('Visible','off');  

            subplot(811)
            plot(figTime, Forcesensor);            
            ylabel('movement');title('force sensor movement');legend('force sensor')
            set(gca,'Xticklabel',[])

            subplot(8,1,2:3)
            plot(figTime, RawData(:,2));
            hold on
            plot(figTime, LowPassFitData(:,2));
            ylabel('fluoresence value');title('fluoresence decay correction');legend('Raw Data','Fit Line')
            set(gca,'Xticklabel',[])

            subplot(8,1,4:5)
            plot(figTime, HighPassData(:,2));
            set(gca,'Xticklabel',[])
            ylabel('fluoresence value');title('fluoresence decay correction');legend('Corrected Data')

            subplot(8,1,6:8)
            plot(figTime, expCorrected_percentage.F465);
            xlabel('time (min)'); 
            ylabel('\Delta F/F (%)');title('Percentage fluoresence change');

            PercentImage465.WindowState = 'minimized';
            drawnow;
            saveas(gcf,['../Figures/Corrections/' Params.savepath 'expcorrected_percentage' ChannelName '465' '.fig'],'fig')
            saveas(gcf,['../Figures/Corrections/' Params.savepath 'expcorrected_percentage' ChannelName '465' '.png'],'png')        
            close(PercentImage465)

            % 560
            PercentImage560 = figure('Visible','off');  

            subplot(811)
            plot(figTime, Forcesensor);            
            ylabel('movement');title('force sensor movement');legend('force sensor')
            set(gca,'Xticklabel',[])

            subplot(8,1,2:3)
            plot(figTime, RawData(:,3));
            hold on
            plot(figTime, LowPassFitData(:,3));
            ylabel('fluoresence value');title('fluoresence decay correction');legend('Raw Data','Fit Line')
            set(gca,'Xticklabel',[])

            subplot(8,1,4:5)
            plot(figTime, HighPassData(:,3));
            set(gca,'Xticklabel',[])
            ylabel('fluoresence value');title('fluoresence decay correction');legend('Corrected Data')

            subplot(8,1,6:8)
            plot(figTime, expCorrected_percentage.F560);
            xlabel('time (min)'); 
            ylabel('\Delta F/F (%)');title('Percentage fluoresence change');

            PercentImage560.WindowState = 'minimized';
            drawnow;
            saveas(gcf,['../Figures/Corrections/' Params.savepath 'expcorrected_percentage' ChannelName '560' '.fig'],'fig')
            saveas(gcf,['../Figures/Corrections/' Params.savepath 'expcorrected_percentage' ChannelName '560' '.png'],'png')        
            close(PercentImage560)
            %% correct motion with 405 relationship
            [expCorrected_percentage] =  control405Correction_Update(expCorrected_percentage,Params,ChannelName);
            [expCorrected_ZScored] =  control405Correction_Update(expCorrected_ZScored,Params,ChannelName);
end

