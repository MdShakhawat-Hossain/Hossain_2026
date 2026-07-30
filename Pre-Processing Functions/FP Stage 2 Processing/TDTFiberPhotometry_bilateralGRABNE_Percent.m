function TDTFiberPhotometry_bilateralGRABNE_Percent(filepath,rawDataFilespath,time_Trim_Start,time_Trim_End)

    if ~isfolder('../Figures/Corrections/')
        mkdir('../Figures/Corrections/')
    end

    %% Check if the raw fiber data exist
    FiberDataFileStruct = dir('*_FiberData.mat');
    FiberDataFiles = {FiberDataFileStruct.name}';

    RAWDataFileStruct = dir('*_RawData.mat');
    RAWDataFiles = {RAWDataFileStruct.name}';

    if size(FiberDataFiles,1) ~= size(RAWDataFiles,1)
        Data = TDTbin2mat(filepath);
        % Data = TDTbin2mat(filepath,'T2',15900); %% changed for special case

        Params.DataFs    = round(Data.streams.x560B.fs);
        Params.RawFs     = Data.streams.Fitr.fs;
        Params.low_Freq  = 1;
        Params.Fit_Freq  = 0.05;
        Params.plot_Freq = 0.1;
        Params.ball_Freq = 10;

        %% Extract the onsets
        Params.DataOnset  = Data.epocs.Top_.onset;   % get the onset from the top epoc
        Params.DataOffset = Data.epocs.Bot_.offset;  % get the offset from the bot epoc

        %% Filter Parameters
        [z,p,k] = butter(3,Params.low_Freq/(0.5*Params.DataFs),'low'); %Low pass for optical data
        [Params.sos_Low,Params.g_Low] = zp2sos(z,p,k);

        [z,p,k] = butter(3,Params.ball_Freq/(0.5*Params.DataFs),'low'); %Low pass for locomotion
        [Params.sos_ball,Params.g_ball] = zp2sos(z,p,k);

        [z,p,k] = butter(3,Params.Fit_Freq/(0.5*Params.DataFs),'low'); %Low pass for hemo correction
        [Params.sos_Fit,Params.g_Fit] = zp2sos(z,p,k);

        [z,p,k] = butter(3,Params.plot_Freq/(0.5*Params.DataFs),'low'); %Low pass for plot
        [Params.sos_plot,Params.g_plot] = zp2sos(z,p,k);
    end

    %%
    for trialNum = 1:1:length(rawDataFilespath)

        %% generate file save path for eACh trials
        saveExt = [rawDataFilespath{trialNum}];
        strIdx = strfind(saveExt,'RawData');
        Params.savepath =  [saveExt(1:strIdx-1) 'FiberData'];
        fiberFile = [Params.savepath '.mat'];

        %% Fiber signals
        if exist(fiberFile,"file")
            load(fiberFile);
            Raw_LH = FiberData.RawData.Raw_LH;
            Raw_RH = FiberData.RawData.Raw_RH;
            ForceSensor_raw = FiberData.RawData.ForceSensor_raw;
            Params = FiberData.params;
        else
            Raw_LH = [double(Data.streams.x405A.data(round(Params.DataOnset(trialNum)*Params.DataFs)+1:round(Params.DataFs*Params.DataOffset(trialNum))));
                      double(Data.streams.x465A.data(round(Params.DataOnset(trialNum)*Params.DataFs)+1:round(Params.DataFs*Params.DataOffset(trialNum))));
                      double(Data.streams.x560B.data(round(Params.DataOnset(trialNum)*Params.DataFs)+1:round(Params.DataFs*Params.DataOffset(trialNum))));]';
            Raw_RH = [double(Data.streams.x405C.data(round(Params.DataOnset(trialNum)*Params.DataFs)+1:round(Params.DataFs*Params.DataOffset(trialNum))));
                      double(Data.streams.x465C.data(round(Params.DataOnset(trialNum)*Params.DataFs)+1:round(Params.DataFs*Params.DataOffset(trialNum))));
                      double(Data.streams.x560D.data(round(Params.DataOnset(trialNum)*Params.DataFs)+1:round(Params.DataFs*Params.DataOffset(trialNum))));]';
            try
                ForceSensor_raw = double(Data.streams.Forc.data(round(Params.DataOnset(trialNum)*Params.DataFs)+1:round(Params.DataFs*Params.DataOffset(trialNum))))';
            catch
                ForceSensor_raw = double(Data.streams.Forr.data(round(Params.DataOnset(trialNum)*Params.DataFs)+1:round(Params.DataFs*Params.DataOffset(trialNum))))';
            end
        end

        %% remove data from the front to fix the exponential decay
        [RawData_LH, RawData_RH, ForceSensor, ForceSensor_filt] = ...
            frontPadAndFilter(Raw_LH, Raw_RH, ForceSensor_raw, Params, 15);

        %% flag any weird data from the first hour (trial 1 only)
        % ---- USER FLAG ----
        forceRedoWeirdTrial1QC = false;   % set true to re-prompt and overwrite saved decision

        % ---- NEW (safe default; keeps old behavior unless QC trims) ----
        qcRemovedFrontSamp = 0;

        if trialNum == 1
            [RawData_LH, RawData_RH, ForceSensor_filt, qcRemovedFrontSamp] = ...
                weirdTrial1QC(RawData_LH, RawData_RH, ForceSensor_filt, Params, Params.savepath, forceRedoWeirdTrial1QC);
        end


        %% detect any sudden spikes in the data
        [OR_RawData_LH, OR_RawData_RH] = detectSpikesAndPlot(RawData_LH, RawData_RH, Params); %#ok<ASGLU>

        %% remove outliers using median filter. we check only the 405 signals for any spike there.
        DenoisedData_LH = OR_RawData_LH;
        DenoisedData_RH = OR_RawData_RH;

        % DenoisedData_LH = Correct_motionartifact(OR_RawData_LH,Params);
        % DenoisedData_RH = Correct_motionartifact(OR_RawData_RH,Params);
        %% Correct exponential decay
        [expCorrectedData.Percentage.LH,expCorrectedData.ZScored.LH,Params,ForceT] = ...
            Correct_Exponential_Decay(DenoisedData_LH,ForceSensor_filt,Params,'ACh',time_Trim_Start,time_Trim_End);

        [expCorrectedData.Percentage.RH,expCorrectedData.ZScored.RH,Params,~] = ...
            Correct_Exponential_Decay(DenoisedData_RH,ForceSensor_filt,Params,'NE',time_Trim_Start,time_Trim_End);

        %% hemodynamic Corrections
        [AnimalID,~,~] = GetFileInfo_FP(saveExt);

        CBVCorrectionSavePath = [Params.savepath 'CBVCorrectionParameters_SlowFast.mat'];

        if  AnimalID == "NEACh000" %AnimalID == "NEACh015" || AnimalID == "NEAChM002" || AnimalID == "NEAChM003" %|| AnimalID == "NEACh014" || || AnimalID == "NEACh016"
            % if ~(exist(CBVCorrectionSavePath,'file') == 2)
                % ---- TRAIN + SAVE FACTORS ----
                HemoParams = struct();
                HemoParams.slowWinSec = 1;
                HemoParams.slowMethod = 'movmedian';
                HemoParams.modelFs   = 30;
                HemoParams.dsMethod  = 'median';
                HemoParams.trimLoPct = 0.5;
                HemoParams.trimHiPct = 99.5;
                HemoParams.slowFitMode = 'penalized';
                HemoParams.asymK       = 4;
                HemoParams.penIter     = 5;
                HemoParams.slowNoIntercept = false;
                HemoParams.fastNoIntercept = false;
                HemoParams.useFast = true;
                HemoParams.midWinMin = 2;

                CBVCorrection = GetCBVCorrectionFactors_SlowFast(expCorrectedData, ForceT, Params, HemoParams, true, CBVCorrectionSavePath);
            % else
                % load(CBVCorrectionSavePath,'CBVCorrection');
            % end
        else
            % if contains(AnimalID,'NE')
            % load the CBV correction factor from GFP mouse
                load('C:\Users\mfh5734\OneDrive - The Pennsylvania State University\Science_Research\FiberPhotometry_SleepAnalysis\CBV_Correction_Data\CBVCorrection_AverageModel_SlowFast.mat','CBVCorrection');
            % end
        end

        % ---- apply the correction ----
        CBVCorrectionData = ApplyCBVCorrectionFactors_SlowFast(expCorrectedData, CBVCorrection, Params);
%%
%{
        % [AnimalID,~,~] = GetFileInfo_FP(saveExt);% Animal ID
        % CBVCorrectionSavePath = [Params.savepath 'CBVCorrectionParameters' '.mat'];

        % if AnimalID == "NEAChM002" || AnimalID ==  "NEAChM003" || AnimalID == "NEACh014" || AnimalID == "NEACh015"
            % if ~(exist(CBVCorrectionSavePath,'file') == 2)
                 % [CBVCorrection.Percent.LH.Slope,CBVCorrection.Percent.LH.Inter] = CBVHemodynamicsCorrection_v2(expCorrectedData.Percentage.LH,Params,'Percent','LH');
                % [CBVCorrection.Percent.RH.Slope,CBVCorrection.Percent.RH.Inter] = CBVHemodynamicsCorrection_v2(expCorrectedData.Percentage.RH,Params,'Percent','RH');
                % [CBVCorrection.ZScored.LH.Slope,CBVCorrection.ZScored.LH.Inter] = CBVHemodynamicsCorrection_v2(expCorrectedData.ZScored.LH,Params,'ZScored','LH');
                % [CBVCorrection.ZScored.RH.Slope,CBVCorrection.ZScored.RH.Inter] = CBVHemodynamicsCorrection_v2(expCorrectedData.ZScored.RH,Params,'ZScored','RH');
                % save(CBVCorrectionSavePath,"CBVCorrection",'-mat');
            % else
                % load(CBVCorrectionSavePath);
            % end
        % else
            % if contains(AnimalID,'NE')
            %     load('C:\Users\mfh5734\OneDrive - The Pennsylvania State University\Science_Research\SleepExperiment\CBV_Correction_Data\CBVMle_Hemodynamic_Correction_Parameters.mat')
            % end
        % end

        % perform the correction
        % CBVCorrectionData.Percentage.LH = expCorrectedData.Percentage.LH;
        % CBVCorrectionData.Percentage.RH = expCorrectedData.Percentage.RH;
        % 
        % CBVCorrectionData.Percentage.LH.F465 = CBVCorrectionData.Percentage.LH.F465 - ((CBVCorrectionData.Percentage.LH.F560.*CBVCorrection.Percent.LH.Slope) + CBVCorrection.Percent.LH.Inter);
        % CBVCorrectionData.Percentage.RH.F465 = CBVCorrectionData.Percentage.RH.F465 - ((CBVCorrectionData.Percentage.RH.F560.*CBVCorrection.Percent.RH.Slope) + CBVCorrection.Percent.RH.Inter);
        % 
        % CBVCorrectionData.ZScored.LH = expCorrectedData.ZScored.LH;
        % CBVCorrectionData.ZScored.RH = expCorrectedData.ZScored.RH;
        % 
        % CBVCorrectionData.ZScored.LH.F465 = CBVCorrectionData.ZScored.LH.F465 - ((CBVCorrectionData.ZScored.LH.F560.*CBVCorrection.Percent.LH.Slope) + CBVCorrection.Percent.LH.Inter);
        % CBVCorrectionData.ZScored.RH.F465 = CBVCorrectionData.ZScored.RH.F465 - ((CBVCorrectionData.ZScored.RH.F560.*CBVCorrection.Percent.RH.Slope) + CBVCorrection.Percent.RH.Inter);
%}
       %% ZSCORED FROM PERCENTAGE 

        % ---- LH ----
        mu = mean(CBVCorrectionData.Percentage.LH.F405,'omitnan');
        sd = std (CBVCorrectionData.Percentage.LH.F405,0,'omitnan');
        CBVCorrectionData.ZScored.LH.F405 = (CBVCorrectionData.Percentage.LH.F405 - mu) ./ sd;

        mu = mean(CBVCorrectionData.Percentage.LH.F465,'omitnan');
        sd = std (CBVCorrectionData.Percentage.LH.F465,0,'omitnan');
        CBVCorrectionData.ZScored.LH.F465 = (CBVCorrectionData.Percentage.LH.F465 - mu) ./ sd;

        mu = mean(CBVCorrectionData.Percentage.LH.F560,'omitnan');
        sd = std (CBVCorrectionData.Percentage.LH.F560,0,'omitnan');
        CBVCorrectionData.ZScored.LH.F560 = (CBVCorrectionData.Percentage.LH.F560 - mu) ./ sd;

        % ---- RH ----
        mu = mean(CBVCorrectionData.Percentage.RH.F405,'omitnan');
        sd = std (CBVCorrectionData.Percentage.RH.F405,0,'omitnan');
        CBVCorrectionData.ZScored.RH.F405 = (CBVCorrectionData.Percentage.RH.F405 - mu) ./ sd;

        mu = mean(CBVCorrectionData.Percentage.RH.F465,'omitnan');
        sd = std (CBVCorrectionData.Percentage.RH.F465,0,'omitnan');
        CBVCorrectionData.ZScored.RH.F465 = (CBVCorrectionData.Percentage.RH.F465 - mu) ./ sd;

        mu = mean(CBVCorrectionData.Percentage.RH.F560,'omitnan');
        sd = std (CBVCorrectionData.Percentage.RH.F560,0,'omitnan');
        CBVCorrectionData.ZScored.RH.F560 = (CBVCorrectionData.Percentage.RH.F560 - mu) ./ sd;

        %% plot the corrected signal
        plot_CBVCorrectedSignal(expCorrectedData.Percentage,CBVCorrectionData.Percentage,Params,'Percent')
        plot_CBVCorrectedSignal(expCorrectedData.ZScored,CBVCorrectionData.ZScored,Params,'ZScored')

        %% house keeping — restore to original length with REAL data (no NaNs)
        [expCorrectedData, CBVCorrectionData] = restoreToOriginalLength( ...
            expCorrectedData, CBVCorrectionData, Raw_LH, Params, time_Trim_Start, time_Trim_End, qcRemovedFrontSamp);

        %% save the data
        FiberData.RawData.Raw_LH = Raw_LH;
        FiberData.RawData.Raw_RH = Raw_RH;
        FiberData.RawData.ForceSensor_raw =  ForceSensor_raw;

        FiberData.pressureSensor      = ForceSensor;
        FiberData.pressureSensor_filt = ForceSensor_filt;

        % FiberData.ACh.expC_z = expCorrectedData.ZScored.LH;
        % FiberData.NE.expC_z  = expCorrectedData.ZScored.RH;

        FiberData.ACh.expC_p = expCorrectedData.Percentage.LH;
        FiberData.NE.expC_p  = expCorrectedData.Percentage.RH;

        FiberData.ACh.dFF0_p = CBVCorrectionData.Percentage.LH;
        FiberData.NE.dFF0_p  = CBVCorrectionData.Percentage.RH;

        FiberData.ACh.dFF0_z = CBVCorrectionData.ZScored.LH;
        FiberData.NE.dFF0_z  = CBVCorrectionData.ZScored.RH;

        FiberData.params = Params;

        clearvars -except -regexp Data$ path$ Params$ trialNum$ time_Trim_Start time_Trim_End rawDataFilespath filepath
        saveExt = [rawDataFilespath{trialNum}];
        strIdx = strfind(saveExt,'RawData');
        savepathmat =  [saveExt(1:strIdx-1) 'FiberData.mat'];
        save(savepathmat,"FiberData",'-v7.3')

    end

    %% helper functions

        function [RawData_LH, RawData_RH, ForceSensor, ForceSensor_filt] = frontPadAndFilter(Raw_LH, Raw_RH, ForceSensor_raw, Params, timeN)
            %FRONTPADANDFILTER
            % Replaces the first timeN seconds with samples copied from the next
            % timeN seconds. This keeps vector length unchanged while avoiding
            % early LED/photometry transient contaminating later fits.
            %
            % Inputs:
            %   Raw_LH, Raw_RH     [Nx3] raw channels (405/465/560)
            %   ForceSensor_raw   [Nx1] raw force sensor
            %   Params            must contain DataFs, sos_ball, g_ball
            %   timeN             seconds to replace at the start (e.g., 15)
            %
            % Outputs:
            %   RawData_LH, RawData_RH  padded optical arrays (same size as input)
            %   ForceSensor            padded force vector (same length)
            %   ForceSensor_filt       filtered ForceSensor (ball lowpass)

            sampleStart = round(timeN * Params.DataFs);

            RawData_LH = Raw_LH;
            RawData_RH = Raw_RH;
            ForceSensor = ForceSensor_raw;

            % Basic safety: only pad if there is enough data
            n = size(Raw_LH,1);
            if n < (2*sampleStart + 1)
                % If too short, just keep original data (no padding)
                ForceSensor_filt = filtfilt(Params.sos_ball, Params.g_ball, ForceSensor);
                return;
            end

            RawData_LH(1:sampleStart,:)   = Raw_LH(sampleStart+1:sampleStart+sampleStart,:);
            RawData_RH(1:sampleStart,:)   = Raw_RH(sampleStart+1:sampleStart+sampleStart,:);
            ForceSensor(1:sampleStart,:)  = ForceSensor_raw(sampleStart+1:sampleStart+sampleStart,:);

            RawData_LH(sampleStart+1:end,:)  = Raw_LH(sampleStart+1:end,:);
            RawData_RH(sampleStart+1:end,:)  = Raw_RH(sampleStart+1:end,:);
            ForceSensor(sampleStart+1:end,:) = ForceSensor_raw(sampleStart+1:end,:);

            ForceSensor_filt = filtfilt(Params.sos_ball, Params.g_ball, ForceSensor);
        end

      function [RawData_LH, RawData_RH, ForceSensor_filt, qcRemovedFrontSamp] = weirdTrial1QC( ...
        RawData_LH, RawData_RH, ForceSensor_filt, Params, savepathBase, forceRedo)

        %WEIRDTRIAL1QC (CACHED)
        % - Prompts user once, saves decision to disk, reuses on future runs
        % - Only re-prompts if forceRedo == true
        %
        % Saves:
        %   [savepathBase '_WeirdTrial1QCDecision.mat']
        %
        % Returns:
        %   qcRemovedFrontSamp : number of samples removed from the front (0 if none)

        if nargin < 6 || isempty(forceRedo)
            forceRedo = false;
        end

        qcRemovedFrontSamp = 0;
        decisionPath = [savepathBase '_WeirdTrial1QCDecision.mat'];

        % ----------------------------
        % Load cached decision if exists
        % ----------------------------
        useCache = (exist(decisionPath,'file') == 2) && ~forceRedo;

        if useCache
            S = load(decisionPath,'WeirdTrial1QC');
            WeirdTrial1QC = S.WeirdTrial1QC;

            Trimchoice = string(WeirdTrial1QC.Trimchoice);

            if isfield(WeirdTrial1QC,'qcRemovedFrontSamp')
                qcRemovedFrontSamp = WeirdTrial1QC.qcRemovedFrontSamp;
            else
                qcRemovedFrontSamp = 0;
            end

            % Apply trimming if previously chosen
            if Trimchoice == "y"
                StartDataRemove = WeirdTrial1QC.StartDataRemove;
                EndDataRemove   = WeirdTrial1QC.EndDataRemove;

                Fs = Params.DataFs;
                nSamp = size(RawData_LH,1);

                startSamp = max(1, floor(StartDataRemove*Fs) + 1); %#ok<NASGU>
                endSamp   = min(nSamp, floor(EndDataRemove*Fs));

                if endSamp >= 1 && endSamp < nSamp
                    keepIdx = (endSamp+1):nSamp;  % remove early segment up to endSamp
                    RawData_LH = RawData_LH(keepIdx,:);
                    RawData_RH = RawData_RH(keepIdx,:);
                    ForceSensor_filt = ForceSensor_filt(keepIdx,:);
                    qcRemovedFrontSamp = endSamp;
                else
                    qcRemovedFrontSamp = 0;
                end
            end

            % (Optional) no plot when using cache — keep fast
            return;
        end

        % ----------------------------
        % Otherwise: prompt user and save
        % ----------------------------
        RemovalCheck = figure('Color','w');

        NPlotTime = (1:length(ForceSensor_filt))./(Params.DataFs*60); % minutes
        MPlotTime = (1:length(RawData_LH(:,1)))./(Params.DataFs*60);   % minutes

        h(1)=subplot(5,1,1);
        plot(NPlotTime,ForceSensor_filt)
        xlim([0 NPlotTime(end)]);
        legend('Force Sensor')

        h(2)=subplot(5,1,2);
        plot(MPlotTime,RawData_LH(:,2))
        xlim([0 MPlotTime(end)]);
        legend('LH Raw 465')
        title('Raw signals recorded from the fibers')

        h(3)=subplot(5,1,3);
        plot(MPlotTime,RawData_LH(:,3))
        xlim([0 MPlotTime(end)]);
        legend('LH Raw 560')

        h(4)=subplot(5,1,4);
        plot(MPlotTime,RawData_RH(:,2))
        xlim([0 MPlotTime(end)]);
        legend('RH Raw 465')

        h(5)=subplot(5,1,5);
        plot(MPlotTime,RawData_RH(:,3))
        xlim([0 MPlotTime(end)]);
        legend('RH Raw 560')

        ylabel('Raw signals')
        xlabel('Time (min)')
        linkaxes(h,'x');
        drawnow;

        Trimchoice = input('Do you want to remove any part of the data (y/n):  ','s'); disp(' ');
        Trimchoice = string(lower(strtrim(Trimchoice)));

        % Default decision struct
        WeirdTrial1QC = struct();
        WeirdTrial1QC.Trimchoice = Trimchoice;
        WeirdTrial1QC.StartDataRemove = NaN;
        WeirdTrial1QC.EndDataRemove   = NaN;
        WeirdTrial1QC.DataFs = Params.DataFs;
        WeirdTrial1QC.qcRemovedFrontSamp = 0;

        if Trimchoice == "y"
            StartDataRemove = input('start time (seconds):  '); disp(' ');
            EndDataRemove   = input('end time (seconds):   '); disp(' ');

            WeirdTrial1QC.StartDataRemove = StartDataRemove;
            WeirdTrial1QC.EndDataRemove   = EndDataRemove;

            Fs = Params.DataFs;
            nSamp = size(RawData_LH,1);

            startSamp = max(1, floor(StartDataRemove*Fs) + 1); %#ok<NASGU>
            endSamp   = min(nSamp, floor(EndDataRemove*Fs));

            if endSamp < 1
                warning('WeirdTrial1QC: end time too small. No trimming applied.');
                qcRemovedFrontSamp = 0;
            elseif endSamp >= nSamp
                warning('WeirdTrial1QC: end time exceeds data length. No trimming applied.');
                qcRemovedFrontSamp = 0;
            else
                keepIdx = (endSamp+1):nSamp;  % remove early segment up to endSamp
                RawData_LH = RawData_LH(keepIdx,:);
                RawData_RH = RawData_RH(keepIdx,:);
                ForceSensor_filt = ForceSensor_filt(keepIdx,:);
                qcRemovedFrontSamp = endSamp;
            end

            WeirdTrial1QC.qcRemovedFrontSamp = qcRemovedFrontSamp;

            % Save the diagnostic figure when user trims (your original behavior)
            % saveas(gcf,['../Figures/Corrections/' savepathBase '_WeirdDynamics.fig'],'fig');
            saveas(gcf,['../Figures/Corrections/' savepathBase '_WeirdDynamics.tiff'],'tiff');
        end

        % Save decision for future runs (ALWAYS, even if "n")
        save(decisionPath,'WeirdTrial1QC','-mat');

        close(RemovalCheck)
    end


    function [OR_RawData_LH, OR_RawData_RH] = detectSpikesAndPlot(RawData_LH, RawData_RH, Params)
    % DETECTSPIKESANDPLOT
    % Hampel-style outlier detection using filloutliers with movmedian.
    % Keeps your exact method: "clip" replacement and ThresholdFactor=5.
    % Generates a 4-panel diagnostic plot, saves as PNG using the same
    % naming convention as other correction figures, and closes the figure.

        winSec = 0.05; % 50 ms
        winN = max(11, 2*floor((winSec*Params.DataFs)/2)+1); % odd window

        time_L = (1:length(RawData_LH(:,2))) / Params.DataFs;
        [OR_RawData_LH, TF_LH] = filloutliers( ...
            RawData_LH, "clip", "movmedian", winN, ...
            "SamplePoints", time_L, "ThresholdFactor", 10);

        time_R = (1:length(RawData_RH(:,2))) / Params.DataFs;
        [OR_RawData_RH, TF_RH] = filloutliers( ...
            RawData_RH, "clip", "movmedian", winN, ...
            "SamplePoints", time_R, "ThresholdFactor", 10);

        % ---- Diagnostic plot ----
        Fig = figure('Color','w');

        warnState = warning('off','MATLAB:legend:IgnoringExtraEntries');

        subplot(4,1,1)
        plot(time_L, RawData_LH(:,1)); hold on;
        plot(time_L(TF_LH(:,1)), RawData_LH(TF_LH(:,1),1), 'ro', 'MarkerSize', 4);
        legend('Original', 'Detected Outliers'); warning(warnState); legend('boxoff');
        title('LH F405 – detected outliers')
        set(gca,'XTickLabel',[])

        subplot(4,1,2)
        plot(time_L, RawData_LH(:,1)); hold on;
        plot(time_L, OR_RawData_LH(:,1));
        legend('Original', 'Clean Signal'); legend('boxoff');
        title('LH F405 – original vs cleaned')
        set(gca,'XTickLabel',[])

        subplot(4,1,3)
        warnState = warning('off','MATLAB:legend:IgnoringExtraEntries');
        plot(time_R, RawData_RH(:,1)); hold on;
        plot(time_R(TF_RH(:,1)), RawData_RH(TF_RH(:,1),1), 'ro', 'MarkerSize', 4);
        legend('Original', 'Detected Outliers'); warning(warnState); legend('boxoff');
        title('RH F405 – detected outliers')
        set(gca,'XTickLabel',[])

        subplot(4,1,4)
        plot(time_R, RawData_RH(:,1)); hold on;
        plot(time_R, OR_RawData_RH(:,1));
        legend('Original', 'Clean Signal'); legend('boxoff');
        title('RH F405 – original vs cleaned')
        xlabel('Time (s)')

        Fig.WindowState = 'minimized';
        drawnow;

        % ---- Save using SAME convention as other correction figures ----
        saveas( ...
            Fig, ...
            ['../Figures/Corrections/' Params.savepath 'spikeCorrectionDiagnostics.png'], ...
            'png');

        close(Fig);
    end


    function [expCorrectedData, CBVCorrectionData] = restoreToOriginalLength(expCorrectedData, CBVCorrectionData, Raw_LH, Params, time_Trim_Start, time_Trim_End, qcRemovedFrontSamp)
        %RESTORETOORIGINALLENGTH
        % Restores corrected vectors back to original recording length by:
        %   - placing the trimmed output into the valid middle segment
        %   - padding the head with the first valid sample
        %   - padding the tail with the last valid sample
        %
        % This guarantees:
        %   - original length is preserved
        %   - no NaNs are introduced
        %
        % NEW:
        %   If qcRemovedFrontSamp > 0 (weirdTrial1QC trimmed from the front),
        %   shift the insert window forward accordingly.

        if nargin < 7 || isempty(qcRemovedFrontSamp)
            qcRemovedFrontSamp = 0;
        end

        Fs = Params.DataFs;

        nOrig    = size(Raw_LH,1);
        headTrim = round(time_Trim_Start*Fs);
        tailTrim = round(time_Trim_End*Fs);

        % After weirdTrial1QC front chop, the vectors entering Correct_Decay_* are shorter:
        nAfterQC = nOrig - qcRemovedFrontSamp;

        % Indices in the QC-trimmed timebase
        i0_trim = headTrim + 1;
        i1_trim = nAfterQC - tailTrim;

        % Map to original indices
        i0 = qcRemovedFrontSamp + i0_trim;
        i1 = qcRemovedFrontSamp + i1_trim;

        % Clamp
        i0 = max(1, min(nOrig, i0));
        i1 = max(1, min(nOrig, i1));

        fieldNames = {'F405','F465','F560'};
        sides = {'LH','RH'};
        types = {'Percentage','ZScored'};

        for t = 1:numel(types)
            for s = 1:numel(sides)
                for f = 1:numel(fieldNames)
                    x = expCorrectedData.(types{t}).(sides{s}).(fieldNames{f});
                    x = double(x(:));
                    y = zeros(nOrig,1);

                    expectedLen = i1 - i0 + 1;

                    % Robustness to small rounding mismatches (no effect if lengths already match)
                    if numel(x) ~= expectedLen
                        if numel(x) > expectedLen
                            x = x(1:expectedLen);
                        else
                            x = [x; repmat(x(end), expectedLen - numel(x), 1)];
                        end
                    end

                    y(i0:i1) = x(:);
                    y(1:i0-1) = x(1);
                    y(i1+1:end) = x(end);

                    expCorrectedData.(types{t}).(sides{s}).(fieldNames{f}) = y;
                end
            end
        end

        for t = 1:numel(types)
            for s = 1:numel(sides)
                for f = 1:numel(fieldNames)
                    x = CBVCorrectionData.(types{t}).(sides{s}).(fieldNames{f});
                    x = double(x(:));
                    y = zeros(nOrig,1);

                    expectedLen = i1 - i0 + 1;

                    if numel(x) ~= expectedLen
                        if numel(x) > expectedLen
                            x = x(1:expectedLen);
                        else
                            x = [x; repmat(x(end), expectedLen - numel(x), 1)];
                        end
                    end

                    y(i0:i1) = x(:);
                    y(1:i0-1) = x(1);
                    y(i1+1:end) = x(end);

                    CBVCorrectionData.(types{t}).(sides{s}).(fieldNames{f}) = y;
                end
            end
        end
    end

    %% calculate hemodynamic correction parameters
    function CBVCorrection = GetCBVCorrectionFactors_SlowFast(expCorrectedData, ForceT, Params, HemoParams, doSave, savePath)
    % GetCBVCorrectionFactors_SlowFast (Percent-only)
    %
    % Returns ONLY what you need to apply correction later (Percent LH/RH only):
    %   - slow slope/intercept
    %   - fast slope/intercept
    %   - minimal HemoParams required to reproduce split (slowWinSec/slowMethod/useFast)
    %
    % Optional saving:
    %   doSave=true will save CBVCorrection to savePath

    if nargin < 4 || isempty(HemoParams)
        error('Provide HemoParams (slowWinSec/slowMethod/modelFs/dsMethod/trim... etc).');
    end
    if nargin < 5 || isempty(doSave), doSave = false; end
    if nargin < 6 || isempty(savePath), savePath = ''; end

    CBVCorrection = struct();
    CBVCorrection.HemoParams = minimalHemoParams(HemoParams);
    CBVCorrection.createdOn = datestr(now);
    CBVCorrection.saveStem = char(string(Params.savepath));

    % --- Percent LH ---
    % [M, D] = CBVHemodynamicsCorrection_SlowFast(expCorrec tedData.Percentage.LH, [], Params, 'Percent', 'LH', HemoParams);
        [M, D] = CBVHemodynamicsCorrection_SlowFast(expCorrectedData.Percentage.LH, ForceT, Params, 'Percent', 'LH', HemoParams);

    CBVCorrection.Percent.LH = packFactors(M, D);

    % --- Percent RH ---
    % [M, D] = CBVHemodynamicsCorrection_SlowFast(expCorrectedData.Percentage.RH, [], Params, 'Percent', 'RH', HemoParams);
        [M, D] = CBVHemodynamicsCorrection_SlowFast(expCorrectedData.Percentage.RH, ForceT, Params, 'Percent', 'RH', HemoParams);

    CBVCorrection.Percent.RH = packFactors(M, D);

    % Optional: save
    if doSave
        if isempty(savePath)
            savePath = [char(string(Params.savepath)) 'CBVCorrectionParameters_SlowFast.mat'];
        end
        save(savePath, 'CBVCorrection', '-mat');
    end

    end

    % -------- helpers --------
    function F = packFactors(Model, Diag)
    F = struct();

    % what you need to apply
    F.Slow.Slope = Model.slow.slope;
    F.Slow.Inter = Model.slow.intercept;
    F.Fast.Slope = Model.fast.slope;
    F.Fast.Inter = Model.fast.intercept;

    % lightweight QC (optional but helpful)
    F.QC = struct();
    F.QC.nFit_full      = getfield_safe(Diag,'nFit_full',NaN);
    F.QC.nFit_model     = getfield_safe(Diag,'nFit_model',NaN);
    F.QC.corr_xRaw_raw  = getfield_safe(Diag,'corr_xRaw_raw',NaN);
    F.QC.corr_xRaw_corr = getfield_safe(Diag,'corr_xRaw_corr',NaN);
    end

    function hpMin = minimalHemoParams(hp)
    hpMin = struct();
    hpMin.slowWinSec  = hp.slowWinSec;
    hpMin.slowMethod  = char(string(hp.slowMethod));
    if isfield(hp,'useFast')
        hpMin.useFast = logical(hp.useFast);
    else
        hpMin.useFast = true;
    end
    end

    function v = getfield_safe(S, fld, defaultVal)
    if isstruct(S) && isfield(S,fld)
        v = S.(fld);
    else
        v = defaultVal;
    end
    end

    %% Apply the correction
    function CBVCorrectionData = ApplyCBVCorrectionFactors_SlowFast(expCorrectedData, CBVCorrection, Params)
    % ApplyCBVCorrectionFactors_SlowFast
    %
    % Applies the saved factors to unseen data.
    % Returns expCorrectedData with F465 corrected for PERCENT ONLY (LH/RH).
    %
    % IMPORTANT:
    % You still must compute xSlow/xFast during application because the model
    % was trained in those spaces.

    CBVCorrectionData = expCorrectedData;

    hp = CBVCorrection.HemoParams;
    if ~isfield(hp,'useFast'); hp.useFast = true; end   % backward-compat default
    Fs = Params.DataFs;

    % slow window in samples
    slowWinN = max(3, round(hp.slowWinSec*Fs));
    if mod(slowWinN,2)==0, slowWinN = slowWinN+1; end

    % ---- Percent LH ----
    CBVCorrectionData.Percentage.LH.F465 = applyOne(expCorrectedData.Percentage.LH, CBVCorrection.Percent.LH, hp, slowWinN);

    % ---- Percent RH ----
    CBVCorrectionData.Percentage.RH.F465 = applyOne(expCorrectedData.Percentage.RH, CBVCorrection.Percent.RH, hp, slowWinN);

    % ---- Remove / do not touch ZScored ----
    % If ZScored exists in expCorrectedData, it will pass through unchanged in CBVCorrectionData.

    end

    % -------- local helper: apply to one struct with fields F560, F465 --------
    function yCorr = applyOne(D, Factors, hp, slowWinN)

    % ---- basic checks (fail early if file is inconsistent) ----
    if ~isfield(D,'F560') || ~isfield(D,'F465')
        error('Input data struct must contain fields F560 and F465.');
    end
    if ~isfield(Factors,'Slow') || ~isfield(Factors.Slow,'Slope') || ~isfield(Factors.Slow,'Inter')
        error('Factors missing Slow.Slope or Slow.Inter');
    end
    if hp.useFast
        if ~isfield(Factors,'Fast') || ~isfield(Factors.Fast,'Slope') || ~isfield(Factors.Fast,'Inter')
            error('Factors missing Fast.Slope or Fast.Inter');
        end
    end

    x = double(D.F560(:));
    y = double(D.F465(:));

    % compute xSlow using same method used in training
    switch lower(string(hp.slowMethod))
        case "movmedian"
            xSlow = movmedian(x, slowWinN, 'omitnan');
        case "movmean"
            xSlow = movmean(x, slowWinN, 'omitnan');
        otherwise
            error('Unknown slowMethod: %s', char(string(hp.slowMethod)));
    end

    xFast = x - xSlow;

    % predicted hemo component
    yHatSlow = Factors.Slow.Inter + Factors.Slow.Slope .* xSlow;

    if hp.useFast
        yHatFast = Factors.Fast.Inter + Factors.Fast.Slope .* xFast;
    else
        yHatFast = 0;
    end

    % combined correction (slow+fast)
    yCorr = y - (yHatSlow + yHatFast);

    end

end
