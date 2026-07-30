function [figHandle,ax1,ax2,ax3,ax4,ax5,ax7] = Generate_Sleep_Figures(procDataFileID,saveFigs)
%GENERATE_SLEEP_FIGURES  Build a per-trial sleep-scoring summary figure.
%
%   [figHandle,ax1,ax2,ax3,ax4,ax5,ax7] = Generate_Sleep_Figures(procDataFileID, saveFigs)
%
%   PURPOSE
%     Create a 7-panel figure that summarizes behavior, fluorescence (NE/ACh),
%     CBV, EMG, and ECoG for a single *_ProcData.mat file to visualize and
%     validate manual sleep scores.
%
%   PANELS (top → bottom)
%     (1) Force sensor (V)            + EMG power on right y-axis
%     (2) Whisker angle (deg, 10 Hz LP) + EMG (raw) on right y-axis
%     (3) Pupil diameter (z, 10 Hz LP) + movement/whisk bouts + stim markers
%     (4) NE: CBV (left axis) + GRAB NE ΔF/F (right axis) + sleep state markers
%     (5) ACh: CBV (left axis) + GRAB ACh ΔF/F (right axis)
%     (6) Left ECoG (median filtered)
%     (7) Left cortical spectrogram (ΔP/P %, semilog-f)
%
%   INPUTS
%     procDataFileID : char/string
%         Path or name of a *_ProcData.mat file containing a struct ProcData
%         with the fields listed below.
%
%     saveFigs       : char ('y' or 'n')
%         'y'  – save .fig and .tiff to ../Figures/Single Trial Figures/
%         'n'  – do not save.
%
%   OUTPUTS
%     figHandle : handle to the created figure.
%     ax1..ax5  : axes handles for panels 1–5.
%     ax7       : axes handle for the spectrogram (panel 7).
%                 (Note: panel 6’s axis is created internally as ax6 but not
%                 returned to keep the original function signature.)
%
%   REQUIRED FILES ON DISK
%     • Spectrogram file for this trial:
%         [animalID '_' fileID '_SpecDataA.mat']
%       with fields:
%         SpecData.cortical_LH.normS   % normalized power (Hz × time)
%         SpecData.cortical_LH.T       % time (s)
%         SpecData.cortical_LH.F       % frequency (Hz)
%       (animalID, fileID are derived by GetFileInfo_FP(procDataFileID))
%
%   REQUIRED ProcData FIELDS
%     ProcData.notes.dsFs                      % sampling rate (Hz, downsampled)
%     ProcData.notes.trialDuration_sec         % trial duration (s)
%
%     ProcData.data.whiskerAngle               % whisker angle (deg)
%     ProcData.data.binWhiskerAngle            % binary whisk vector
%     ProcData.data.Pupil.zDiameter            % z-scored pupil diameter
%     ProcData.data.forceSensor                % force sensor (V)
%     ProcData.data.binForceSensor             % binary movement vector
%     ProcData.data.EMG.emg                    % EMG “power/energy” series
%     ProcData.data.EMG.emgSignal              % EMG signal (for panel 2)
%
%     ProcData.data.GFP.P_NE                   % GRAB NE ΔF/F
%     ProcData.data.GFP.P_ACh                  % GRAB ACh ΔF/F
%     ProcData.data.CBV.P_NE                   % CBV aligned to NE site
%     ProcData.data.CBV.P_ACh                  % CBV aligned to ACh site
%
%     ProcData.data.stimulations.LPadSol       % L paw stim times (s)   (optional)
%     ProcData.data.stimulations.RPadSol       % R paw stim times (s)   (optional)
%     ProcData.data.stimulations.AudSol        % auditory stim (s)      (optional)
%     ProcData.data.stimulations.OptoStim      % opto stim (s)          (optional*)
%
%     ProcData.data.cortical_LH.corticalSignal % raw ECoG (LH)
%
%     ProcData.sleep.logicals.Manual.awakeLogical  % logical vector
%     ProcData.sleep.logicals.Manual.nremLogical   % logical vector
%     ProcData.sleep.logicals.Manual.remLogical    % logical vector
%
%     *Note: The current code accesses OptoStim unconditionally; provide an
%           empty vector if not used to avoid errors.
%
%   SIGNAL PROCESSING (key steps)
%     • Filters (4th-order Butterworth, filtfilt):
%         – 10 Hz low-pass: whisker angle, pupil, force
%         – 1  Hz low-pass: NE/ACh GFP, NE/ACh CBV
%     • ECoG trace: medfilt1(...,3) for light denoising
%     • Spectrogram: Semilog_ImageSC(T,F,SpecData.cortical_LH.normS*100,'y'),
%       caxis/clim fixed to [-100, +100] (ΔP/P %)
%     • Sleep state markers (Awake/NREM/REM) are scattered every 5 s at a
%       fixed amplitude relative to the NE trace.
%
%   FIGURE/AXES BEHAVIOR
%     • All x-axes are linked; x-limits set to [0, trialDuration_sec].
%     • Legends added where helpful; tick labels removed on upper panels.
%     • Manual position tweaks expand each subplot to use more screen space.
%
%   DEPENDENCIES (on path)
%     GetFileInfo_FP         % derives animalID, fileDate, fileID
%     ConvertDate_FP         % date helper (used to build strDay)
%     colors(name)           % string-to-RGB color utility
%     Semilog_ImageSC        % spectrogram plotting helper
%
%   SAVING
%     If saveFigs == 'y', creates (if needed):
%       ../Figures/Single Trial Figures/
%     and saves:
%       <animalID>_<fileID>_SleepScore.fig
%       <animalID>_<fileID>_SleepScore.tiff
%
%   EXAMPLES
%     % Quick view without saving
%     Generate_Sleep_Figures('Mouse01_2024-07-10_01_ProcData.mat','n');
%
%     % Save outputs for the trial
%     [fh,ax1,ax2,ax3,ax4,ax5,ax7] = ...
%         Generate_Sleep_Figures('Mouse01_2024-07-10_01_ProcData.mat','y');
%     xlim(ax1,[0 600]);   % zoom first 10 min (propagates to linked axes)
%
%   TROUBLESHOOTING
%     • “Undefined function or variable 'SpecData'”:
%         The spectrogram file [animalID '_' fileID '_SpecDataA.mat'] is
%         missing or lacks SpecData.cortical_LH.* fields.
%     • “Reference to non-existent field 'OptoStim'”:
%         Provide ProcData.data.stimulations.OptoStim = [] when not used, or
%         guard this field in the code.
%     • Plots look flat or clipped:
%         Confirm dsFs and trialDuration_sec are correct and that GFP/CBV
%         are properly scaled ΔF/F (fraction or % consistently).

%% load file and gather information
load(procDataFileID)
[animalID,fileDate,fileID] = GetFileInfo_FP(procDataFileID);
strDay = ConvertDate_FP(fileDate);

% setup butterworth filter coefficients for a 1 Hz and 10 Hz lowpass based on the sampling rate
[z1,p1,k1] = butter(4,10/(ProcData.notes.dsFs/2),'low');
[sos1,g1] = zp2sos(z1,p1,k1);
[z2,p2,k2] = butter(4,1/(ProcData.notes.dsFs/2),'low');
[sos2,g2] = zp2sos(z2,p2,k2);

% whisker angle
filteredWhiskerAngle = filtfilt(sos1,g1,ProcData.data.whiskerAngle);
binWhiskers = ProcData.data.binWhiskerAngle;

%pupil 
filteredpupildiameter = filtfilt(sos1,g1,ProcData.data.Pupil.zDiameter);

% force sensor
filtForceSensor = filtfilt(sos1,g1,ProcData.data.forceSensor);
binForce = ProcData.data.binForceSensor;

% emg
EMG = ProcData.data.EMG.emg;
EMGSignal = ProcData.data.EMG.emgSignal;



% NE data
NE_GFP = ProcData.data.GFP.P_NE;
filtNE_GFP = filtfilt(sos2,g2,NE_GFP);

% ACh data
ACh_GFP = ProcData.data.GFP.P_ACh;
filtACh_GFP = filtfilt(sos2,g2,ACh_GFP);

% CBV data
NE_CBV = ProcData.data.CBV.P_NE;
filtNE_CBV = filtfilt(sos2,g2,NE_CBV);
ACh_CBV = ProcData.data.CBV.P_ACh;
filtACh_CBV = filtfilt(sos2,g2,ACh_CBV);

% ECoG spectrograms
specDataFile = [animalID '_' fileID '_SpecDataA.mat'];
load(specDataFile,'-mat');
cortical_LHnormS = SpecData.cortical_LH.normS.*100;
T = SpecData.cortical_LH.T;
F = SpecData.cortical_LH.F;

% ECoG
EEG_LH = ProcData.data.cortical_LH.corticalSignal;
EEG_LH = medfilt1(EEG_LH,3);

% Yvals for behavior Indices
indecesMax = max(filteredpupildiameter);
whisking_Yvals = 1.10*max(indecesMax)*ones(size(binWhiskers));
force_Yvals = 1.20*max(indecesMax)*ones(size(binForce));
forceInds = binForce.*force_Yvals;
whiskInds = binWhiskers.*whisking_Yvals;



% set force indeces
for x = 1:length(forceInds)
    if forceInds(1,x) == 0
        forceInds(1,x) = NaN;
    end
end
% set whisk indeces
for x = 1:length(whiskInds)
    if whiskInds(1,x) == 0
        whiskInds(1,x) = NaN;
    end
end

% stimulations
LPadSol = ProcData.data.stimulations.LPadSol;
RPadSol = ProcData.data.stimulations.RPadSol;
AudSol = ProcData.data.stimulations.AudSol;
OptoStim = ProcData.data.stimulations.OptoStim;

LPad_Yvals = 1.30*max(indecesMax)*ones(size(LPadSol));
RPad_Yvals = 1.30*max(indecesMax)*ones(size(RPadSol));
Aud_Yvals = 1.30*max(indecesMax)*ones(size(AudSol));
OptoStim_Yvals = 1.30*max(indecesMax)*ones(size(OptoStim));
%% get the sleep score
AwakeStage = double(ProcData.sleep.logicals.Manual.awakeLogical);
NREMStage = double(ProcData.sleep.logicals.Manual.nremLogical);
REMStage = double(ProcData.sleep.logicals.Manual.remLogical);

AwakeStage (AwakeStage==0) = nan ;
NREMStage (NREMStage==0) = nan ;
REMStage (REMStage==0) = nan ;

% assign new values based on the NE data
indecesMax = max(filtNE_GFP);
AwakeYvals = 1.20 * indecesMax * AwakeStage; 
NREMYvals = 1.20 * indecesMax * NREMStage; 
REMYvals = 1.20 * indecesMax * REMStage; 
SleepDummy = 1:5:ProcData.notes.trialDuration_sec;
%% Figure
figHandle = figure;
fileID2 = strrep(fileID,'_',' ');
figHandle.WindowState = 'minimized';
%% force sensor and EMG
ax1 = subplot(7,1,1);

p1 = plot((1:length(filtForceSensor))/ProcData.notes.dsFs,filtForceSensor,'color',colors('north texas green'),'LineWidth',1);
title([animalID ' Manual sleep scores: ' fileID2])

ylabel('Force Sensor (V)')
xlim([0,ProcData.notes.trialDuration_sec])

yyaxis right
p2 = plot((1:length(EMG))/ProcData.notes.dsFs,EMG,'color','k','LineWidth',1);
ylabel('EMG Power (V^2)')

xlim([0,ProcData.notes.trialDuration_sec])
legend([p1,p2],'Force Sensor','EMG Power')
set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight
%% Whisker angle
ax2 = subplot(7,1,2);

p1 = plot((1:length(filteredWhiskerAngle))/ProcData.notes.dsFs,-filteredWhiskerAngle,'color',colors('dark pink'),'LineWidth',1);
hold on
ylabel('Angle (deg)')

yyaxis right
p2 = plot((1:length(EMGSignal))/ProcData.notes.dsFs,EMGSignal,'color','k','LineWidth',1);
ylabel('EMG (V)')

xlim([0,ProcData.notes.trialDuration_sec])
legend([p1,p2],'Whisker Angle','EMG')

set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight
%% pupil and behavioral indeces
ax3 = subplot(7,1,3);

s1 = scatter((1:length(binForce))/ProcData.notes.dsFs,forceInds,'.','MarkerEdgeColor',colors('north texas green'));
hold on
s2 = scatter((1:length(binWhiskers))/ProcData.notes.dsFs,whiskInds,'.','MarkerEdgeColor',colors('dark pink'));
s3 = scatter(LPadSol,LPad_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','c');
s4 = scatter(RPadSol,RPad_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','m');
s5 = scatter(AudSol,Aud_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','g');
s6 = scatter(OptoStim,OptoStim_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','g');
p5 = plot((1:length(filteredpupildiameter))/ProcData.notes.dsFs,filteredpupildiameter,'color',colors('dark candy apple red'),'LineWidth',1);

ylabel('Diameter (Z)')

if (isempty(LPad_Yvals) == 1) && (isempty(RPad_Yvals) == 1) && (isempty(Aud_Yvals) == 1)
    if isempty(OptoStim_Yvals) == 1
            legend([p5,s1,s2],'Pupil Diameter','movement','whisking')
    else
            legend([p5,s1,s2,s6],'Pupil Diameter','movement','whisking','OptoStim')
    end
else
    legend([p5,s1,s2,s3,s4,s5,s6],'Pupil Diameter','movement','whisking','LSol','RSol','AudSol','OptoStim')
end

xlim([0,ProcData.notes.trialDuration_sec])
set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight
%% GRABNE and Sleep Score data
ax4 = subplot(7,1,4);

s1 = scatter(SleepDummy',AwakeYvals,'v','MarkerFaceColor','k','MarkerEdgeColor','k');
hold on
s2 = scatter(SleepDummy',NREMYvals,'v','MarkerFaceColor','b','MarkerEdgeColor','b');
s3 = scatter(SleepDummy',REMYvals,'v','MarkerFaceColor','r','MarkerEdgeColor','r');
p9 = plot((1:length(filtNE_CBV))/ProcData.notes.dsFs,filtNE_CBV,'color','red','LineWidth',1);


yyaxis right
p8 = plot((1:length(filtNE_GFP))/ProcData.notes.dsFs,filtNE_GFP,'color',colors('vegas gold'),'LineWidth',1);


ylabel('\Delta F/F (%)')
legend([s1,s2,s3,p8,p9],'Awake','NREM','REM','GRAB NE','CBV')

xlim([0,ProcData.notes.trialDuration_sec])

set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight
%% ACh
ax5 = subplot(7,1,5);
p18 = plot((1:length(filtACh_CBV))/ProcData.notes.dsFs,filtACh_CBV,'color',colors('dark candy apple red'),'LineWidth',1);

ylabel('\Delta F/F (%) ACh')
hold on

% CBV 
yyaxis right
p17 = plot((1:length(filtACh_GFP))/ProcData.notes.dsFs,filtACh_GFP,'color',colors('vegas gold'),'LineWidth',1);

ylabel('\Delta F/F (%) CBV')

legend([p17,p18],'GRAB ACh','Blood Volume')
xlim([0,ProcData.notes.trialDuration_sec])

set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight
%% EEG
ax6 = subplot(7,1,6);

plot((1:length(EEG_LH))/ProcData.notes.dsFs,EEG_LH,'color',colors('deep carrot orange'),'LineWidth',1);
xlim([0,ProcData.notes.trialDuration_sec])
ylabel('ECoG (V)')
legend('ECoG')
xlim([0,ProcData.notes.trialDuration_sec])
set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight
%% ECoG spectrogram
ax7 = subplot(7,1,7);

Semilog_ImageSC(T,F,cortical_LHnormS,'y')
axis xy
c7 = colorbar;
ylabel(c7,'\DeltaP/P (%)')
clim([-100,100])
ylabel('Frequency (Hz)')
yticks([1 4 8 15 30 100])
xlim([0,ProcData.notes.trialDuration_sec])
xlabel('Time (sec)')
set(gca,'TickLength',[0,0])
set(gca,'box','off')
yyaxis right
ylabel('Right cortical LFP')
%% Axes properties
linkaxes([ax1,ax2,ax3,ax4,ax5,ax6,ax7],'x')

ax1Pos = get(ax1,'position');
ax2Pos = get(ax2,'position');
ax3Pos = get(ax3,'position');
ax4Pos = get(ax4,'position');
ax5Pos = get(ax5,'position');
ax6Pos = get(ax6,'position');
ax7Pos = get(ax7,'position');

ax7Pos(3:4) = ax6Pos(3:4);

ax1Pos(4) = ax1Pos(4)+0.05;
ax2Pos(4) = ax2Pos(4)+0.05;
ax3Pos(4) = ax3Pos(4)+0.05;
ax4Pos(4) = ax4Pos(4)+0.05;
ax5Pos(4) = ax5Pos(4)+0.05;
ax6Pos(4) = ax6Pos(4)+0.03;
ax7Pos(4) = ax7Pos(4)+0.05;

ax1Pos(3) = ax1Pos(3)+0.05;
ax2Pos(3) = ax2Pos(3)+0.05;
ax3Pos(3) = ax3Pos(3)+0.05;
ax4Pos(3) = ax4Pos(3)+0.05;
ax5Pos(3) = ax5Pos(3)+0.05;
ax6Pos(3) = ax6Pos(3)+0.05;
ax7Pos(3) = ax7Pos(3)+0.05;

ax1Pos(1) = ax1Pos(1)-0.05;
ax2Pos(1) = ax2Pos(1)-0.05;
ax3Pos(1) = ax3Pos(1)-0.05;
ax4Pos(1) = ax4Pos(1)-0.05;
ax5Pos(1) = ax5Pos(1)-0.05;
ax6Pos(1) = ax6Pos(1)-0.05;
ax7Pos(1) = ax7Pos(1)-0.05;

ax1Pos(2) = ax1Pos(2)-0.05;
ax2Pos(2) = ax2Pos(2)-0.05;
ax3Pos(2) = ax3Pos(2)-0.05;
ax4Pos(2) = ax4Pos(2)-0.05;
ax5Pos(2) = ax5Pos(2)-0.05;
ax6Pos(2) = ax6Pos(2)-0.05;
ax7Pos(2) = ax7Pos(2)-0.05;

set(ax1,'position',ax1Pos);
set(ax2,'position',ax2Pos);
set(ax3,'position',ax3Pos);
set(ax4,'position',ax4Pos);
set(ax5,'position',ax5Pos);
set(ax6,'position',ax6Pos);
set(ax7,'position',ax7Pos);
    %% save the file to directory.
    if strcmp(saveFigs,'y') == true
        [pathstr,~,~] = fileparts(cd);
        dirpath = [pathstr '/Figures/Single Trial Figures/'];
        if ~exist(dirpath,'dir')
            mkdir(dirpath);
        end
        % savefig(figHandle,[dirpath animalID '_' fileID '_SleepScore']);
        saveas(figHandle,[dirpath animalID '_' fileID '_SleepScore'],'tiff')
    end
    close all
end
