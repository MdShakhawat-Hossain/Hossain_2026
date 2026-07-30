% function [figHandle,ax1,ax2,ax3,ax4,ax5,ax7] = 
% function GenerateFigures_Proposal_EEG_Spec()
% _(procDataFileID,saveFigs,MALabels,EMGArousalLabels,Notes,MicroLabels)
%________________________________________________________________________________________________________________________
% Written by Md Shakhawat Hossain
% The Pennsylvania State University, Dept. of Biomedical Engineering
% Adopted from Kevin Turner
%________________________________________________________________________________________________________________________
%
% Purpose: Create a summary figure for a single n minute FP trial
%________________________________________________________________________________________________________________________

clc; close all
% load file and gather information
% load(procDataFileID)
% [animalID,fileDate,fileID] = GetFileInfo_FP(procDataFileID);
% strDay = ConvertDate_FP(fileDate);
% setup butterworth filter coefficients for a 1 Hz and 10 Hz lowpass based on the sampling rate
[z1,p1,k1] = butter(4,10/(ProcData.notes.dsFs/2),'low');
[sos1,g1] = zp2sos(z1,p1,k1);
[z2,p2,k2] = butter(4,1/(ProcData.notes.dsFs/2),'low');
[sos2,g2] = zp2sos(z2,p2,k2);
[z3,p3,k3] = butter(4,0.1/(ProcData.notes.dsFs/2),'low');
[sos3,g3] = zp2sos(z3,p3,k3);
resample_rate = 5;
% whisker angle
filteredWhiskerAngle = filtfilt(sos1,g1,resample(-ProcData.data.whiskerAngle,resample_rate,ProcData.notes.dsFs));
% binWhiskers = ProcData.data.binWhiskerAngle;
%pupil 
% filteredpupildiameter = filtfilt(sos1,g1,resample(ProcData.data.Pupil.zDiameter,resample_rate,ProcData.notes.dsFs));
% force sensor
filtForceSensor = filtfilt(sos1,g1,resample(ProcData.data.forceSensor,resample_rate,ProcData.notes.dsFs));
% binForce = ProcData.data.binForceSensor;
% emg
EMG = filtfilt(sos1,g1,resample(ProcData.data.EMG.emg,resample_rate,ProcData.notes.dsFs));% ProcData.data.EMG.emg; 
EMGSignal = ProcData.data.EMG.emgSignal;
% stimulations
% LPadSol = ProcData.data.stimulations.LPadSol;
% RPadSol = ProcData.data.stimulations.RPadSol;
% AudSol = ProcData.data.stimulations.AudSol;
% NE data

NE_GFP = resample(ProcData.data.GFP.P_NE,resample_rate,ProcData.notes.dsFs);
NE_GFP1 = medfilt1(NE_GFP,20);
filtNE_GFP = filtfilt(sos2,g2,NE_GFP1);
filtNE_GFP = sgolayfilt(filtNE_GFP,3,15);

% ACh data
ACh_GFP = resample(ProcData.data.GFP.P_ACh,resample_rate,ProcData.notes.dsFs);
ACh_GFP1 = medfilt1(ACh_GFP,20);
filtACh_GFP = filtfilt(sos2,g2,ACh_GFP1);
filtACh_GFP = sgolayfilt(filtACh_GFP,3,15);
% Rhodamine data
% NE_Rhodamine = resample(ProcData.data.Rhodamine.P_NE,resample_rate,ProcData.notes.dsFs);
% NE_Rhodamine1 = medfilt1(NE_Rhodamine,20);
% filtNE_Rhodamine = filtfilt(sos2,g2,NE_Rhodamine1); 
% filtNE_Rhodamine = sgolayfilt(filtNE_Rhodamine,3,15);
% 
% ACh_Rhodamine = resample(ProcData.data.Rhodamine.P_ACh,resample_rate,ProcData.notes.dsFs);
% ACh_Rhodamine1 = medfilt1(ACh_Rhodamine,20);
% filtACh_Rhodamine = filtfilt(sos2,g2,ACh_Rhodamine1); 
% filtACh_Rhodamine = sgolayfilt(filtACh_Rhodamine,3,15);
% cortical and hippocampal spectrograms
% specDataFile = [animalID '_' fileID '_SpecDataA.mat'];
% load(specDataFile,'-mat');
% cortical_LHnormS = SpecData.cortical_LH.normS.*100;
% T = SpecData.cortical_LH.T;
% F = SpecData.cortical_LH.F;

EEG_LH = resample(ProcData.data.cortical_LH.corticalSignal,resample_rate,ProcData.notes.dsFs);
% remove some extra data
EEG_LH(1:ProcData.notes.dsFs) = EEG_LH(ProcData.notes.dsFs+1:ProcData.notes.dsFs+ProcData.notes.dsFs);
EEG_LH = medfilt1(EEG_LH,3);
% cortical and hippocampal spectrograms
% specDataFile = [animalID '_' fileID '_SpecDataA.mat'];
% load(specDataFile,'-mat');
cortical_LHnormS = SpecData.cortical_LH.normS.*100;
T = SpecData.cortical_LH.T;
F = SpecData.cortical_LH.F;
% % remove some extra data
% EEG_LH(1:ProcData.notes.dsFs) = EEG_LH(ProcData.notes.dsFs+1:ProcData.notes.dsFs+ProcData.notes.dsFs);
% EEG_LH = medfilt1(EEG_LH,3);
%% Yvals for behavior Indices
% indecesMax = max(filteredpupildiameter);
indecesMax = max([filtACh_GFP]);
% whisking_Yvals = 1.10*max(indecesMax)*ones(size(binWhiskers));
% force_Yvals = 1.20*max(indecesMax)*ones(size(binForce));
% forceInds = binForce.*force_Yvals;
% whiskInds = binWhiskers.*whisking_Yvals;
% LPad_Yvals = 1.30*max(indecesMax)*ones(size(LPadSol));
% RPad_Yvals = 1.30*max(indecesMax)*ones(size(RPadSol));
% Aud_Yvals = 1.30*max(indecesMax)*ones(size(AudSol));

% set force indeces
% for x = 1:length(forceInds)
%     if forceInds(1,x) == 0
%         forceInds(1,x) = NaN;
%     end
% end
% % set whisk indeces
% for x = 1:length(whiskInds)
%     if whiskInds(1,x) == 0
%         whiskInds(1,x) = NaN;
%     end
% end

%% stimulations
LPadSol = ProcData.data.stimulations.LPadSol;
RPadSol = ProcData.data.stimulations.RPadSol;
AudSol = ProcData.data.stimulations.AudSol;
OptoStim = ProcData.data.stimulations.OptoStim;

LPad_Yvals = 1.30*max(indecesMax)*ones(size(LPadSol));
RPad_Yvals = 1.30*max(indecesMax)*ones(size(RPadSol));
Aud_Yvals = 1.30*max(indecesMax)*ones(size(AudSol));
OptoStim_Yvals = 1.30*max(indecesMax)*ones(size(OptoStim));
%% get the sleep score
% TableSize = length(ProcData.sleep.logicals.Manual.awakeLogical);
            
% DataSize = TableSize*5;
% AwakeStage = zeros(DataSize,1);
% NREMStage = zeros(DataSize,1);
% REMStage = zeros(DataSize,1);

% OGLabels_awake = ProcData.sleep.logicals.Manual.awakeLogical;
% OGLabels_nrem = ProcData.sleep.logicals.Manual.nremLogical;
% OGLabels_rem = ProcData.sleep.logicals.Manual.remLogical;
AwakeStage = double(ProcData.sleep.logicals.Manual.awakeLogical);
NREMStage = double(ProcData.sleep.logicals.Manual.nremLogical);
REMStage = double(ProcData.sleep.logicals.Manual.remLogical);
% for SL = 1:1:TableSize
%     if OGLabels_awake(SL) == 1
%         for ML = 1:1:5
%             AwakeStage(((SL-1)*5)+ML) = 1;
%         end
%     elseif OGLabels_nrem(SL) == 1
%         for ML = 1:1:5
%             NREMStage(((SL-1)*5)+ML) = 1;
%         end
%     elseif OGLabels_rem(SL) == 1
%         for ML = 1:1:5
%             REMStage(((SL-1)*5)+ML) = 1;
%         end
%     end
% end

AwakeStage (AwakeStage==0) = nan ;
NREMStage (NREMStage==0) = nan ;
REMStage (REMStage==0) = nan ;

% indecesMax = max(filtNE_GFP);
% AwakeYvals = 1.20 * indecesMax * AwakeStage; 
% NREMYvals = 1.20 * indecesMax * NREMStage; 
% REMYvals = 1.20 * indecesMax * REMStage; 
SleepDummy = 1:5:ProcData.notes.trialDuration_sec;
%% Detect the microarousals based on EMG activation
% EMGD = abs(ProcData.data.EMG.emgSignal);
% EMGThreshold = prctile(EMGD,Notes.EMGThresholdPerc)*ones(size(EMGD));
% emgBinarized = EMGD;
% emgBinarized(emgBinarized > EMGThreshold) = 1;
% emgBinarized(emgBinarized < EMGThreshold) = 0;
% emgBinarized(emgBinarized ==0 ) = nan;
% indecesMax = max(filteredpupildiameter);
% emg_Yvals = 1.30*max(indecesMax)*ones(size(emgBinarized));
% emg_Idx = emg_Yvals.*emgBinarized;
% 
% indecesMax = max(filtNE_Rhodamine);
% EMGArousalLabels(EMGArousalLabels==0) = nan;
% EMGArousalLabels = 1.30*max(indecesMax)*EMGArousalLabels;
%% gamma power
% gammaPower = ProcData.data.cortical_LH.gammaBandPower;
% filtgammaPower = filtfilt(sos3,g3,gammaPower);
% %derivative 
% gammaPower_Diff = diff(gammaPower);
% filtgammaPower_Diff = filtfilt(sos3,g3,gammaPower_Diff);
% filtgammaPower_Diff(1:90) = filtgammaPower_Diff(91:180);
% % Threshold
% GammaThreshold = prctile(filtgammaPower_Diff,Notes.GammaThresholdPerc)*ones(size(filtgammaPower_Diff));
% 
% indecesMax = max(filtNE_Rhodamine);
% GammaArousalLabels(GammaArousalLabels==0) = nan;
% GammaArousalLabels = 1.30*max(indecesMax)*GammaArousalLabels;
%% Figure
figHandle = figure;
%% Sleep Score data
ax1 = subplot(9,1,2:3);
s1 = scatter(SleepDummy/60',AwakeStage,'s','MarkerFaceColor','k','MarkerEdgeColor','k');
hold on
s2 = scatter(SleepDummy/60',NREMStage,'s','MarkerFaceColor',[0.3010 0.7450 0.9330],'MarkerEdgeColor',[0.3010 0.7450 0.9330]);
s3 = scatter(SleepDummy/60',REMStage,'s','MarkerFaceColor','r','MarkerEdgeColor','r');
legend([s1,s2,s3],'Awake','NREM','REM')
% set(gca,'Xticklabel',[])
set(gca,'Yticklabel',[])
xlim([0,(ProcData.notes.trialDuration_sec/60)])

%% Stimulation
% ax2 = subplot(9,1,5);
% 
% s6 = scatter(OptoStim/60,OptoStim_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','g');
% 
% set(gca,'TickLength',[0,0])
% % set(gca,'Xticklabel',[])
% % set(gca,'box','off')
% % axis tight
% xlim([0,(ProcData.notes.trialDuration_sec/60)])

% ECoG
% ax2 = subplot(9,1,2);
% plot((1:length(EEG_LH))/resample_rate,EEG_LH,'color',colors('deep carrot orange'),'LineWidth',1);
% xlim([0,ProcData.notes.trialDuration_sec])
% ylabel('ECoG (V)')
% legend('ECoG')
% xlim([0,ProcData.notes.trialDuration_sec])
% set(gca,'TickLength',[0,0])
% set(gca,'Xticklabel',[])
% set(gca,'box','off')
% axis tight

%% Left cortical electrode spectrogram
ax3 = subplot(9,1,7:9);

% --- Spectrogram ---
Semilog_ImageSC(T/60, F, cortical_LHnormS, 'y');  % your helper
axis xy
c6 = colorbar;
caxis([-100, 100])
yticks([4 8 15 30 100])
xlim([0, ProcData.notes.trialDuration_sec/60])
ylim([1.5, 59])                     % keep your current visible range
xlabel('Time (min)')
set(gca,'TickLength',[0,0])
set(gca,'box','off')
ylabel('Frequency (Hz)')

% ============ Hypnogram strip ABOVE current ylim ============
% User control: thickness of the strip as a fraction of the current y-range
STRIP_FRAC_SPECT = 0.5;            % try 0.05–0.12

% Time bins (5 s):
timeVec = SleepDummy/60;            % minutes
binDur  = 5/60;                     % minutes

% Build stage vector (1=Awake, 2=NREM, 3=REM)
stageVec = nan(size(timeVec));
stageVec(~isnan(AwakeStage)) = 1;
stageVec(~isnan(NREMStage))  = 2;
stageVec(~isnan(REMStage))   = 3;

% Compute new top limit and draw strip
yl = ylim;                           % [1.5, 59]
yr = yl(2) - yl(1);
delta = STRIP_FRAC_SPECT * yr;

b_old = yl(2);                       % current top of spectrogram view (59)
b_new = b_old + delta;               % extend axis upward for strip

ylim([yl(1), b_new]);                % extend axis to include the strip zone

yBottom = b_old;                     % strip starts at old top
yTop    = b_new;                     % and extends upward

hold on
for i = 1:length(stageVec)
    if ~isnan(stageVec(i))
        switch stageVec(i)
            case 1, c = [0 0 0];                  % Awake (black)
            case 2, c = [0.3010 0.7450 0.9330];   % NREM  (blue)
            case 3, c = [1 0 0];                  % REM   (red)
        end
        patch([timeVec(i), timeVec(i)+binDur, timeVec(i)+binDur, timeVec(i)], ...
              [yBottom,    yBottom,            yTop,              yTop], ...
              c, 'EdgeColor','none');
    end
end
hold off
% ============================================================

% Optional: keep y-tick labels on the left only
yyaxis right
set(gca,'YTickLabel',[])

%% Axes properties
linkaxes([ax1,ax3],'x')

ax1Pos = get(ax1,'position');
% ax2Pos = get(ax2,'position');
ax3Pos = get(ax3,'position');


ax3Pos(3) = ax1Pos(3);
% ax2Pos(3) = ax1Pos(3);

ax1Pos(4) = ax1Pos(4)+0.07;
% ax2Pos(4) = ax2Pos(4)+0.08;
ax3Pos(4) = ax3Pos(4)+0.07;


% ax1Pos(3) = ax1Pos(3)+0.05;
% ax2Pos(3) = ax2Pos(3)+0.05;
% ax3Pos(3) = ax3Pos(3)+0.05;
% 
% 
% ax1Pos(1) = ax1Pos(1)-0.05;
% ax2Pos(1) = ax2Pos(1)-0.05;
% ax3Pos(1) = ax3Pos(1)-0.05;
% 
% 
% ax1Pos(2) = ax1Pos(2)-0.05;
% ax2Pos(2) = ax2Pos(2)-0.05;
% ax3Pos(2) = ax3Pos(2)-0.05;


set(ax1,'position',ax1Pos);
% set(ax2,'position',ax2Pos);
set(ax3,'position',ax3Pos);

%% save the file to directory.
% if strcmp(saveFigs,'y') == true
%     [pathstr,~,~] = fileparts(cd);
%     dirpath = [pathstr '/Figures/Single Trial Figures/'];
%     if ~exist(dirpath,'dir')
%         mkdir(dirpath);
%     end
%     savefig(figHandle,[dirpath animalID '_' fileID '_MicroArousalSleep']);
% %     saveas(figHandle,[dirpath animalID '_' fileID '_MicroArousalSleep'],'tiff')
% 
% end

% end
xlim([3 18])