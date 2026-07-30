function [figHandle,ax1,ax2,ax3,ax4,ax6] = GenerateSingleFigures_for_SleepScoring(procDataFileID,saveFigs)
%GENERATESINGLEFIGURES_FOR_SLEEPSCORING  Plot per-trial summary for manual sleep scoring.
%
%   [figHandle,ax1,ax2,ax3,ax4,ax6] = GenerateSingleFigures_for_SleepScoring(procDataFileID, saveFigs)
%
%   PURPOSE
%     Builds a single multi-panel figure summarizing behavior, physiology,
%     and ECoG for a given *_ProcData.mat file to aid manual sleep scoring.
%     The figure includes:
%       (1) Force sensor (+ EMG power, right y-axis)
%       (2) Whisker angle (low-pass 10 Hz)
%       (3) Pupil diameter (z-scored, spike-cleaned, low-pass 2 Hz)
%       (4) GRABNE (P_NE GFP, low-pass 1 Hz) with whisking/force/stim markers
%       (5) Left ECoG (lightly median-filtered)
%       (6–7) Left cortical spectrogram (ΔP/P%)
%
%   INPUTS
%     procDataFileID : char/string
%         File name of a single *_ProcData.mat (in current folder or path).
%         The file must contain a struct named ProcData with fields listed
%         under “Required fields” below.
%
%     saveFigs       : char ('y' or 'n')
%         'y'  – save FIG and TIFF to ../Figures/Single Trial Figures/
%         'n'  – do not save to disk.
%
%   OUTPUTS
%     figHandle : handle to the created figure.
%     ax1..ax6  : handles to axes for subplots 1,2,3,4,(5), and (6–7 merged).
%                 ax5 is created internally (ECoG), but not returned to
%                 keep the signature backwards compatible; use findobj if needed.
%
%   REQUIRED FILES ON DISK (besides procDataFileID)
%     • Spectrogram file for this trial:
%         [animalID '_' fileID '_SpecDataA.mat']
%       containing struct SpecData with:
%         SpecData.cortical_LH.normS  (power, normalized; Hz × time)
%         SpecData.cortical_LH.T      (time vector, seconds)
%         SpecData.cortical_LH.F      (frequency vector, Hz)
%       The animalID/fileID are derived via GetFileInfo_FP(procDataFileID).
%
%   REQUIRED FIELDS (inside ProcData)
%     ProcData.notes.dsFs                    : downsampled sampling rate (Hz)
%     ProcData.notes.trialDuration_sec       : trial length (s)
%     ProcData.data.whiskerAngle             : whisker angle (deg)
%     ProcData.data.binWhiskerAngle          : logical/binary whisker bouts
%     ProcData.data.Pupil.zDiameter          : z-scored pupil diameter
%     ProcData.data.forceSensor              : force sensor (V)
%     ProcData.data.binForceSensor           : logical/binary movement bouts
%     ProcData.data.EMG.emg                  : EMG power/energy time series
%     ProcData.data.GFP.P_NE                 : GRABNE ΔF/F (P_NE channel)
%     ProcData.data.stimulations.LPadSol     : L paw stim times (s)   (optional)
%     ProcData.data.stimulations.RPadSol     : R paw stim times (s)   (optional)
%     ProcData.data.stimulations.AudSol      : auditory stim times (s) (optional)
%     ProcData.data.stimulations.OptoStim    : opto stim times (s)     (optional)
%     ProcData.data.cortical_LH.corticalSignal : raw ECoG (LH)
%
%   PROCESSING PIPELINE (key steps)
%     • Filters
%         – 10 Hz low-pass (4th-order Butterworth) for whisker angle
%         – 10 Hz low-pass for force sensor (same filter)
%         – 1 Hz  low-pass (4th-order Butterworth) for NE GFP
%         – ECoG: first second replaced (edge artifact safety) + medfilt1(3)
%
%     • Pupil cleaning & smoothing (z-scored input expected)
%         – Fill NaN gaps ≤2 s (linear), detect spikes using:
%             |z|>10  OR  |Δz|>5  OR  |z - local median(1 s)|>4
%           Replace spikes with NaN, linearly fill (≤2 s), pad edges (nearest)
%         – Median filter (~200 ms) → 2 Hz low-pass (zero-phase)
%         – Clamp to [-6, +6] z for stability
%
%     • Markers
%         – Binary whisk/force vectors are scaled to a small band above the
%           NE trace and plotted as dotted scatter points
%         – Stimulation times are plotted as colored triangles (if present)
%
%     • Spectrogram
%         – Uses Semilog_ImageSC(T,F,SpecData.cortical_LH.normS*100,'y')
%         – ΔP/P(%) colormap limits fixed to [-100, +100]
%
%     • Figure layout
%         – Seven rows with manual position tweaks and linked x-axes
%         – Figure expanded to occupy ~65% of monitor height
%
%   DEPENDENCIES (on MATLAB path)
%     GetFileInfo_FP          : returns [animalID,fileDate,fileID] for a *_ProcData.mat
%     ConvertDate_FP          : date string helper (used for side effects only)
%     colors(name)            : returns RGB triplet for a named color
%     Semilog_ImageSC(T,F,S)  : semilog spectrogram helper (y-axis in Hz)
%
%   SAVING BEHAVIOR
%     If saveFigs == 'y', the function creates (if needed) the folder:
%         ../Figures/Single Trial Figures/
%     relative to the parent of the current directory, and writes:
%         <animalID>_<fileID>_SingleTrialFigSleep.fig
%         <animalID>_<fileID>_SingleTrialFigSleep.tiff
%
%   EXAMPLES
%     % Basic call, no saving
%     GenerateSingleFigures_for_SleepScoring('Mouse01_2024-07-10_01_ProcData.mat','n');
%
%     % Save figures to disk
%     [fh,ax1,ax2,ax3,ax4,ax6] = ...
%         GenerateSingleFigures_for_SleepScoring('Mouse01_2024-07-10_01_ProcData.mat','y');
%
%     % Customize afterwards (zoom to first 600 s)
%     linkaxes([ax1,ax2,ax3,ax4,ax6],'x');
%     xlim(ax1,[0 600]);  % propagates to linked axes
%
%   TROUBLESHOOTING
%     • “Undefined function or variable 'SpecData'”:
%         The spectrogram file [animalID '_' fileID '_SpecDataA.mat'] was not
%         found or does not contain SpecData.cortical_LH. Generate or place that
%         file alongside the ProcData file.
%
%     • “Undefined function 'colors' …” or “Semilog_ImageSC not found”:
%         Ensure the color utility and spectrogram helper are on the MATLAB path.
%
%     • Pupil looks flatlined or clipped:
%         Input must be z-scored (ProcData.data.Pupil.zDiameter). The algorithm
%         clamps to ±6 z to reduce outlier influence.
%
%   SEE ALSO  Generate_Sleep_Figures, Generate_Sleep_Figures_Bilateral

%% load file and gather information
load(procDataFileID)
[animalID,fileDate,fileID] = GetFileInfo_FP(procDataFileID);
strDay = ConvertDate_FP(fileDate); %#ok<NASGU>

% setup butterworth filter coefficients for a 1 Hz and 10 Hz lowpass based on the sampling rate
[z1,p1,k1] = butter(4,10/(ProcData.notes.dsFs/2),'low');
[sos1,g1] = zp2sos(z1,p1,k1);
[z2,p2,k2] = butter(4,1/(ProcData.notes.dsFs/2),'low');
[sos2,g2] = zp2sos(z2,p2,k2);

% whisker angle
filteredWhiskerAngle = filtfilt(sos1,g1,-ProcData.data.whiskerAngle);
binWhiskers = ProcData.data.binWhiskerAngle;

% ===================== PUPIL (z-scored) — robust spike removal =====================
pd = ProcData.data.Pupil.zDiameter(:);        % ensure column vector
fs = ProcData.notes.dsFs;

% fill short NaN gaps (≤2 s) so interpolation/filters behave well
pd = fillmissing(pd,'linear','MaxGap',round(2*fs));

% spike detection tailored for z-scored data
absZ   = abs(pd);
d1     = [0; diff(pd,1,1)];                   % sample-to-sample jump
wMed   = max(5, round(1*fs));                 % 1 s window
locMed = movmedian(pd, wMed, 'omitnan');      % local baseline
locDev = abs(pd - locMed);

isGross  = absZ > 10;                         % extremely large z
isJump   = abs(d1) > 5;                       % sudden single-sample jump >5 z
isOut    = locDev > 4;                        % >4 z from local median
spikeIdx = isGross | isJump | isOut;

% replace spikes via local interpolation (preserve trend)
pd(spikeIdx) = NaN;
pd = fillmissing(pd,'linear','MaxGap',round(2*fs));
pd = fillmissing(pd,'nearest');               % pad ends if needed

% light denoise (keeps scale): ~200 ms median + 2 Hz lowpass (zero-phase)
pd = medfilt1(pd, max(3, round(0.20*fs)), 'omitnan', 'truncate');
[zp,pp,kp] = butter(4, 2/(fs/2), 'low');      % 2 Hz
[sosP,gP]  = zp2sos(zp,pp,kp);
pd = filtfilt(sosP,gP, pd);

% final clamp in z-units
pd = max(min(pd, 6), -6);

filteredpupildiameter = pd;
% ================================================================================

% force sensor
filtForceSensor = filtfilt(sos1,g1,ProcData.data.forceSensor);
binForce = ProcData.data.binForceSensor;

% emg
EMG = ProcData.data.EMG.emg;
EMGSignal = ProcData.data.EMG.emgSignal; %#ok<NASGU>

% stimulations
LPadSol = ProcData.data.stimulations.LPadSol;
RPadSol = ProcData.data.stimulations.RPadSol;
AudSol  = ProcData.data.stimulations.AudSol;

% NE data
NE_GFP = ProcData.data.GFP.P_NE;
filtNE_GFP = filtfilt(sos2,g2,NE_GFP);

% cortical spectrograms
specDataFile = [animalID '_' fileID '_SpecDataA.mat'];
load(specDataFile,'-mat');
cortical_LHnormS = SpecData.cortical_LH.normS.*100;
T = SpecData.cortical_LH.T;
F = SpecData.cortical_LH.F;

EEG_LH = ProcData.data.cortical_LH.corticalSignal;
% remove some extra data
EEG_LH(1:ProcData.notes.dsFs) = EEG_LH(ProcData.notes.dsFs+1:ProcData.notes.dsFs+ProcData.notes.dsFs);
EEG_LH = medfilt1(EEG_LH,3);

% Yvals for behavior Indices
indecesMax     = max(filtNE_GFP);
whisking_Yvals = 1.10*max(indecesMax)*ones(size(binWhiskers));
force_Yvals    = 1.20*max(indecesMax)*ones(size(binForce));
forceInds      = binForce.*force_Yvals;
whiskInds      = binWhiskers.*whisking_Yvals;
LPad_Yvals     = 1.30*max(indecesMax)*ones(size(LPadSol));
RPad_Yvals     = 1.30*max(indecesMax)*ones(size(RPadSol));
Aud_Yvals      = 1.30*max(indecesMax)*ones(size(AudSol));

if isfield(ProcData.data.stimulations,'OptoStim')
    OptoStim = ProcData.data.stimulations.OptoStim;
    OptoStim_Yvals = 1.30*max(indecesMax)*ones(size(OptoStim));
end

% set force/whisk indices
forceInds(forceInds==0) = NaN;
whiskInds(whiskInds==0) = NaN;

%% Figure
figHandle = figure;

% (optional) make the figure larger while preserving subplot geometry
try
    set(figHandle,'Units','pixels');
    mons = get(groot,'MonitorPositions');      % [x y w h]
    fp   = get(figHandle,'OuterPosition');
    ctr  = [fp(1)+fp(3)/2, fp(2)+fp(4)/2];
    mIdx = 1;
    for i = 1:size(mons,1)
        m = mons(i,:);
        if ctr(1) >= m(1) && ctr(1) <= m(1)+m(3) && ctr(2) >= m(2) && ctr(2) <= m(2)+m(4)
            mIdx = i; break
        end
    end
    m = mons(mIdx,:);
    newW = m(3);
    % leave 10% at bottom, figure height = 70% of monitor height
    newH = round(0.65 * m(4));
    newX = m(1);
    newY = m(2) + round(0.05 * m(4));                          
    set(figHandle,'OuterPosition',[newX newY newW newH]);
catch
end

% force sensor and EMG
ax1 = subplot(7,1,1);
fileID2 = strrep(fileID,'_',' ');
plot((1:length(filtForceSensor))/ProcData.notes.dsFs,filtForceSensor,'color',colors('north texas green'),'LineWidth',1);
title([animalID ' FP behavioral characterization and sleep scoring ' fileID2])
ylabel('Force Sensor (V)')
xlim([0,ProcData.notes.trialDuration_sec])
yyaxis right
plot((1:length(EMG))/ProcData.notes.dsFs,EMG,'color','k','LineWidth',1);
ylabel('EMG Power (V^2)')
xlim([0,ProcData.notes.trialDuration_sec])
set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight

% Whisker angle
ax2 = subplot(7,1,2);
plot((1:length(filteredWhiskerAngle))/ProcData.notes.dsFs,filteredWhiskerAngle,'color',colors('dark pink'),'LineWidth',1);
ylabel('Angle (deg)')
xlim([0,ProcData.notes.trialDuration_sec])
set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight

% pupil
ax3 = subplot(7,1,3);
plot((1:length(filteredpupildiameter))/ProcData.notes.dsFs,filteredpupildiameter,'color',colors('dark candy apple red'),'LineWidth',1);
ylabel('Diameter (Z)')
xlim([0,ProcData.notes.trialDuration_sec])
set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight

% GRABNE and Sleep Score data
ax4 = subplot(7,1,4);
plot((1:length(filtNE_GFP))/ProcData.notes.dsFs,filtNE_GFP,'color',colors('vegas gold'),'LineWidth',1);
hold on
scatter((1:length(binForce))/ProcData.notes.dsFs,forceInds,'.','MarkerEdgeColor',colors('north texas green'));
scatter((1:length(binWhiskers))/ProcData.notes.dsFs,whiskInds,'.','MarkerEdgeColor',colors('dark pink'));
if ~isempty(LPadSol), scatter(LPadSol,LPad_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','c'); end
if ~isempty(RPadSol), scatter(RPadSol,RPad_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','m'); end
if ~isempty(AudSol),  scatter(AudSol, Aud_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','g'); end
if exist('OptoStim','var')
    scatter(OptoStim,OptoStim_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','b');
end
ylabel('\Delta F/F')
xlim([0,ProcData.notes.trialDuration_sec])
set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight

% ECoG
ax5 = subplot(7,1,5);
plot((1:length(EEG_LH))/ProcData.notes.dsFs,EEG_LH,'color',colors('deep carrot orange'),'LineWidth',1);
xlim([0,ProcData.notes.trialDuration_sec])
ylabel('ECoG (V)')
xlim([0,ProcData.notes.trialDuration_sec])
set(gca,'TickLength',[0,0])
set(gca,'Xticklabel',[])
set(gca,'box','off')
axis tight

% Left cortical electrode spectrogram
ax6 = subplot(7,1,[6,7]);
Semilog_ImageSC(T,F,cortical_LHnormS,'y')
axis xy
c6 = colorbar; %#ok<NASGU>
ylabel(c6,'\DeltaP/P (%)')
caxis([-100,100])
ylabel('Frequency (Hz)')
yticks([1 4 8 15 30 100])
xlim([0,ProcData.notes.trialDuration_sec])
xlabel('Time (sec)')

% === NEW: X ticks every 10 s, labels every 20 s on spectrogram axis ===
dur = ProcData.notes.trialDuration_sec;
xt = 0:10:dur;
set(ax6,'XTick',xt);
xtLabels = cell(size(xt));
for i = 1:numel(xt)
    if mod(xt(i),20) == 0
        xtLabels{i} = num2str(xt(i));
    else
        xtLabels{i} = '';
    end
end
set(ax6,'XTickLabel',xtLabels);
% ======================================================================

set(gca,'TickLength',[0,0])
set(gca,'box','off')
yyaxis right
ylabel('Right cortical LFP')
set(gca,'Yticklabel',[])

% Axes properties (KEEP your manual geometry)
linkaxes([ax1,ax2,ax3,ax4,ax5,ax6],'x')

ax1Pos = get(ax1,'position');
ax2Pos = get(ax2,'position');
ax3Pos = get(ax3,'position');
ax4Pos = get(ax4,'position');
ax5Pos = get(ax5,'position');
ax6Pos = get(ax6,'position');

% match exactly your adjustments
ax6Pos(3) = ax2Pos(3);

ax1Pos(4) = ax1Pos(4)+0.03;
ax2Pos(4) = ax2Pos(4)+0.03;
ax3Pos(4) = ax3Pos(4)+0.03;
ax4Pos(4) = ax4Pos(4)+0.03;
ax5Pos(4) = ax5Pos(4)+0.03;
ax6Pos(4) = ax6Pos(4)+0.02;

ax1Pos(3) = ax1Pos(3)+0.03;
ax2Pos(3) = ax2Pos(3)+0.03;
ax3Pos(3) = ax3Pos(3)+0.03;
ax4Pos(3) = ax4Pos(3)+0.03;
ax5Pos(3) = ax5Pos(3)+0.03;
ax6Pos(3) = ax6Pos(3)+0.03;

ax1Pos(1) = ax1Pos(1)-0.03;
ax2Pos(1) = ax2Pos(1)-0.03;
ax3Pos(1) = ax3Pos(1)-0.03;
ax4Pos(1) = ax4Pos(1)-0.03;
ax5Pos(1) = ax5Pos(1)-0.03;
ax6Pos(1) = ax6Pos(1)-0.03;

ax1Pos(2) = ax1Pos(2)-0.03;
ax2Pos(2) = ax2Pos(2)-0.03;
ax3Pos(2) = ax3Pos(2)-0.03;
ax4Pos(2) = ax4Pos(2)-0.03;
ax5Pos(2) = ax5Pos(2)-0.03;
ax6Pos(2) = ax6Pos(2)-0.03;

set(ax1,'position',ax1Pos);
set(ax2,'position',ax2Pos);
set(ax3,'position',ax3Pos);
set(ax4,'position',ax4Pos);
set(ax5,'position',ax5Pos);
set(ax6,'position',ax6Pos);

%% save the file to directory (optional)
if strcmp(saveFigs,'y') == true
    [pathstr,~,~] = fileparts(cd);
    dirpath = [pathstr '/Figures/Single Trial Figures/'];
    if ~exist(dirpath,'dir')
        mkdir(dirpath);
    end
    savefig(figHandle,[dirpath animalID '_' fileID '_SingleTrialFigSleep']);
    saveas(figHandle,[dirpath animalID '_' fileID '_SingleTrialFigSleep'],'tiff')
end

end
