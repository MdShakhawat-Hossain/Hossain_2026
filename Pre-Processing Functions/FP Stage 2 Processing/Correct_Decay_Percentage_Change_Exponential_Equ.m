function [expCorrected_percentage,expCorrected_ZScored,Params] = Correct_Decay_Percentage_Change_Exponential_Equ(FiberData,Forcesensor,Params, ChannelName,trimStart,trimEnd)

            %% Low pass filter data below 1Hz before fitting to remove metabolic clearance/photobleaching trends
            fc = 1;         % cutoff (Hz)
            N  = 3;         % 3rd order
            
            % Design (digital IIR Butterworth)
            Wn = fc/(Params.DataFs/2);                 % normalized cutoff (0..1)
            [b,a] = butter(N, Wn, 'low');    % filter coefficients
            
            RawData = filter(b, a, FiberData); 
            %% remove some data to perform a better fit
            sampleStart = floor(trimStart*Params.DataFs); % samples to be removed from the start
            sampleEnd = floor(trimEnd*Params.DataFs); % samples to be removed from the end
            
            RawData = RawData(sampleStart+1:end-sampleEnd,:); % remove data from the front and end
            Forcesensor = Forcesensor(sampleStart+1:end-sampleEnd); % remove data from the front and end
            figTime=(1:length(RawData(:,1)))/(Params.DataFs*60); % figure time. usefull for ploting the data. 
            Spacing = figTime;
            
            fields = {'F405','F465','F560'};
            
            for ch = 1:3
            
                % exp2 fit
                fitVals = fit(Spacing(:), RawData(:,ch), 'exp2');
                c = coeffvalues(fitVals);
            
                % exponential decay (FORCE COLUMN)
                predicted.(fields{ch}) = ...
                    c(1)*exp(c(2)*Spacing(:)) + ...
                    c(3)*exp(c(4)*Spacing(:));
            
                % ΔF/F (%)
                expCorrected_percentage.(fields{ch}) = ...
                    100 * ( (RawData(:,ch) - predicted.(fields{ch})) ./ predicted.(fields{ch}) );
            
                % z-score
                mu = mean(expCorrected_percentage.(fields{ch}));
                sd = std( expCorrected_percentage.(fields{ch}) );
            
                expCorrected_ZScored.(fields{ch}) = ...
                    (expCorrected_percentage.(fields{ch}) - mu) ./ sd;
            
            end

            %% plot the percentage changed data
            fields = {'F405','F465','F560'};
            labels = {'405','465','560'};
            
            for ch = 1:3
            
                fig = figure('Visible','off');
            
                % 1) Force sensor
                subplot(4,1,1)
                plot(figTime, Forcesensor)
                ylabel('movement')
                title('force sensor')
                set(gca,'XTickLabel',[])
            
                % 2) Raw fluorescence + exponential decay
                subplot(4,1,2)
                plot(figTime, RawData(:,ch)); hold on
                plot(figTime, predicted.(fields{ch}), 'k','LineWidth',1.5)
                ylabel('fluorescence')
                title(['Raw + exp decay fit (' labels{ch} ')'])
                legend('Raw','Exp fit')
                set(gca,'XTickLabel',[])
            
                % 3) ΔF/F (%)
                subplot(4,1,3)
                plot(figTime, expCorrected_percentage.(fields{ch}))
                ylabel('\DeltaF/F (%)')
                title('Exponential-corrected fluorescence')
                set(gca,'XTickLabel',[])
            
                % 4) Z-scored ΔF/F
                subplot(4,1,4)
                plot(figTime, expCorrected_ZScored.(fields{ch}))
                xlabel('time (min)')
                ylabel('z-score')
                title('Z-scored \DeltaF/F')
            
                fig.WindowState = 'minimized';
                drawnow;
            
                saveas(fig, ['../Figures/Corrections/' Params.savepath ...
                    'expcorrected_' ChannelName '_' labels{ch} '.fig'], 'fig')
                saveas(fig, ['../Figures/Corrections/' Params.savepath ...
                    'expcorrected_' ChannelName '_' labels{ch} '.png'], 'png')
            
                close(fig)
            end
            %% correct motion with 405 relationship
            % [expCorrected_percentage] =  control405Correction_Update(expCorrected_percentage,Params,ChannelName);
            % [expCorrected_ZScored] =  control405Correction_Update(expCorrected_ZScored,Params,ChannelName);
end

