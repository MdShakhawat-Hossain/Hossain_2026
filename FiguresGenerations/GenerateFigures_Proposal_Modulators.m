% function [figHandle,ax1,ax2,ax3,ax4,ax5,ax7] = 
% function GenerateFigures_Proposal_Modulators()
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
resample_rate = 10;
% whisker angle
filteredWhiskerAngle = filtfilt(sos1,g1,resample(-ProcData.data.whiskerAngle,resample_rate,ProcData.notes.dsFs));
% binWhiskers = ProcData.data.binWhiskerAngle;
%pupil 
filteredpupildiameter = filtfilt(sos1,g1,resample(ProcData.data.Pupil.zDiameter,resample_rate,ProcData.notes.dsFs));
filteredpupildiameter = hampel(filteredpupildiameter,resample_rate*10);
% force sensor
filtForceSensor = filtfilt(sos1,g1,resample(ProcData.data.forceSensor,resample_rate,ProcData.notes.dsFs));
% binForce = ProcData.data.binForceSensor;
% emg
EMG = filtfilt(sos1,g1,resample(ProcData.data.EMG.emg,resample_rate,ProcData.notes.dsFs));% ProcData.data.EMG.emg; 
EMGSignal = ProcData.data.EMG.emgSignal;
% stimulations
LPadSol = ProcData.data.stimulations.LPadSol;
RPadSol = ProcData.data.stimulations.RPadSol;
AudSol = ProcData.data.stimulations.AudSol;
OptoStim = ProcData.data.stimulations.OptoStim;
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
% CBV data
NE_CBV = resample(ProcData.data.CBV.P_NE,resample_rate,ProcData.notes.dsFs);
NE_CBV1 = medfilt1(NE_CBV,20);
filtNE_CBV = filtfilt(sos2,g2,NE_CBV1); 
filtNE_CBV = sgolayfilt(filtNE_CBV,3,15);

ACh_CBV = resample(ProcData.data.CBV.P_ACh,resample_rate,ProcData.notes.dsFs);
ACh_CBV1 = medfilt1(ACh_CBV,20);
filtACh_CBV = filtfilt(sos2,g2,ACh_CBV1); 
filtACh_CBV = sgolayfilt(filtACh_CBV,3,15);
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
% cortical_LHnormS = SpecData.cortical_LH.normS.*100;
% T = SpecData.cortical_LH.T;
% F = SpecData.cortical_LH.F;
% % remove some extra data
% EEG_LH(1:ProcData.notes.dsFs) = EEG_LH(ProcData.notes.dsFs+1:ProcData.notes.dsFs+ProcData.notes.dsFs);
% EEG_LH = medfilt1(EEG_LH,3);
%% Yvals for behavior Indices
indecesMax = max(filteredpupildiameter);
indecesMax = max([filtACh_CBV;filtACh_GFP]);
% whisking_Yvals = 1.10*max(indecesMax)*ones(size(binWhiskers));
% force_Yvals = 1.20*max(indecesMax)*ones(size(binForce));
% forceInds = binForce.*force_Yvals;
% whiskInds = binWhiskers.*whisking_Yvals;
LPad_Yvals = 1.30*max(indecesMax)*ones(size(LPadSol));
RPad_Yvals = 1.30*max(indecesMax)*ones(size(RPadSol));
Aud_Yvals = 1.30*max(indecesMax)*ones(size(AudSol));
OptoStim_Yvals = ones(size(OptoStim));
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
% indecesMax = max(filtNE_CBV);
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
% indecesMax = max(filtNE_CBV);
% GammaArousalLabels(GammaArousalLabels==0) = nan;
% GammaArousalLabels = 1.30*max(indecesMax)*GammaArousalLabels;
%% Figure
figHandle = figure;
% force sensor and EMG
% ax1 = subplot(9,1,1);
% % fileID2 = strrep(fileID,'_',' ');
% p1 = plot((1:length(filtForceSensor))/ProcData.notes.dsFs,filtForceSensor,'color',colors('north texas green'),'LineWidth',1);
% % title([animalID ' FP behavioral characterization and sleep scoring ' fileID2])
% ylabel('Force Sensor (V)')
% xlim([0,ProcData.notes.trialDuration_sec])
% yyaxis right
% p2 = plot((1:length(EMG))/ProcData.notes.dsFs,EMG,'color','k','LineWidth',1);
% ylabel('EMG Power (V^2)')
% xlim([0,ProcData.notes.trialDuration_sec])
% legend([p1,p2],'Force Sensor','EMG Power')
% set(gca,'TickLength',[0,0])
% set(gca,'Xticklabel',[])
% set(gca,'box','off')
% % axis tight
%% Sleep Score data
% ax2 = subplot(9,1,1:3);
% 
% timeVec = SleepDummy/60;
% 
% stairs(timeVec, AwakeStage, 'k-', 'LineWidth', 2); hold on
% stairs(timeVec, NREMStage, 'Color', [0.3010 0.7450 0.9330], 'LineWidth', 2);
% stairs(timeVec, REMStage,  'r-', 'LineWidth', 2);
% 
% legend('Awake','NREM','REM')
% set(gca,'YTickLabel',[])
% xlim([0, (ProcData.notes.trialDuration_sec/60)])
% timeVec = SleepDummy/60;  % convert to minutes
% 
% plot(timeVec, AwakeStage, 'k-', 'LineWidth', 2); hold on
% plot(timeVec, NREMStage, 'Color', [0.3010 0.7450 0.9330], 'LineWidth', 2);
% plot(timeVec, REMStage,  'r-', 'LineWidth', 2);
% 
% legend('Awake','NREM','REM')
% set(gca,'YTickLabel',[])
% xlim([0, (ProcData.notes.trialDuration_sec/60)])
% s1 = scatter(SleepDummy/60',AwakeStage,'s','MarkerFaceColor','k','MarkerEdgeColor','k');
% hold on
% s2 = scatter(SleepDummy/60',NREMStage,'s','MarkerFaceColor',[0.3010 0.7450 0.9330],'MarkerEdgeColor',[0.3010 0.7450 0.9330]);
% s3 = scatter(SleepDummy/60',REMStage,'s','MarkerFaceColor','r','MarkerEdgeColor','r');
% legend([s1,s2,s3],'Awake','NREM','REM')
% % set(gca,'Xticklabel',[])
% set(gca,'Yticklabel',[])
% xlim([0,(ProcData.notes.trialDuration_sec/60)])
%% Whisker angle
% ax2 = subplot(9,1,2:3);
% p1 = plot((1:length(filteredWhiskerAngle))/(resample_rate*60),-filteredWhiskerAngle,'color',colors('dark pink'),'LineWidth',1);
% hold on
% ylabel('Angle (deg)')
% 
% xlim([0,(ProcData.notes.trialDuration_sec/60)]);
% legend([p1],'Whisker Angle');
% 
% set(gca,'TickLength',[0,0])
% set(gca,'Xticklabel',[])
% set(gca,'box','off')
% axis tight
%% pupil and behavioral indeces
% ax3 = subplot(9,1,4:5);
% % s3 = scatter(LPadSol,LPad_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','c'); hold on;
% % s4 = scatter(RPadSol,RPad_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','m');
% % s5 = scatter(AudSol,Aud_Yvals,'v','MarkerEdgeColor','k','MarkerFaceColor','g');
% p5 = plot((1:length(filteredpupildiameter))/(resample_rate*60),filteredpupildiameter,'color','k','LineWidth',1);
% ylabel('Diameter (Z)')
% legend([p5],'Pupil Diameter');
% xlim([0,(ProcData.notes.trialDuration_sec/60)]);
% 
% set(gca,'TickLength',[0,0]);
% set(gca,'Xticklabel',[])
% set(gca,'box','off')
% axis tight
%% Sleep Score data
% ax4 = subplot(9,1,1);
% s1 = scatter(SleepDummy/60',AwakeStage,'s','MarkerFaceColor','k','MarkerEdgeColor','k');
% hold on
% s2 = scatter(SleepDummy/60',NREMStage,'s','MarkerFaceColor',[0.3010 0.7450 0.9330],'MarkerEdgeColor',[0.3010 0.7450 0.9330]);
% s3 = scatter(SleepDummy/60',REMStage,'s','MarkerFaceColor','r','MarkerEdgeColor','r');
% legend([s1,s2,s3],'Awake','NREM','REM')
% set(gca,'Xticklabel',[])
% set(gca,'Yticklabel',[])
% xlim([0,(ProcData.notes.trialDuration_sec/60)])

% ax1 = subplot(9,1,1);
% % s1 = scatter(SleepDummy/60',AwakeStage,'s','MarkerFaceColor','k','MarkerEdgeColor','k');
% % hold on
% % s2 = scatter(SleepDummy/60',NREMStage,'s','MarkerFaceColor',[0.3010 0.7450 0.9330],'MarkerEdgeColor',[0.3010 0.7450 0.9330]);
% % s3 = scatter(SleepDummy/60',REMStage,'s','MarkerFaceColor','r','MarkerEdgeColor','r');
% s4 = scatter(OptoStim/60,OptoStim_Yvals,'|','MarkerFaceColor','b','MarkerEdgeColor','b');
% hold on
% sn = scatter((OptoStim+5)/60,OptoStim_Yvals,'|','MarkerFaceColor','k','MarkerEdgeColor','k');
% 
% legend([s4,sn],'OptoStart','OptoEnd')
% set(gca,'Xticklabel',[])
% set(gca,'Yticklabel',[])
% xlim([0,(ProcData.notes.trialDuration_sec/60)])
%% ==================== USER CONTROLS ====================
% Zoom factors (0 < ZOOM <= 1): smaller = more zoom (tighter y-limits)
ZOOM_CBV = .1;     % CBV panel zoom (try 0.6–0.9)
ZOOM_NE  = 0.85;     % NE/ACh panel zoom (try 0.7–0.95)

% Padding (as fractions of data span) BEFORE zoom is applied
CBV_PAD_BOTTOM_FRAC = 0.05;
CBV_PAD_TOP_FRAC    = 0.05;
CBV_STRIP_FRAC      = 0.05;   % thickness of CBV hypnogram strip (as fraction of y-range)

NE_PAD_BOTTOM_FRAC  = 0.05;
NE_PAD_TOP_FRAC     = 0.10;
STRIP_FRAC_NEACH    = 0.075;  % thickness of NE/ACh hypnogram strip (as fraction of y-range)

%% ==================== CBV (top panel) with ROBUST ZOOM ====================
ax7 = subplot(9,1,[1:4]);
timeVec = SleepDummy/60;          % minutes, each value = 5s bin center
binDur  = 5/60;                   % bin duration in minutes

% ---- Zoom controls ----
CBV_COVERAGE       = .985;   % keep central 70% of values (=> [15th, 85th] percentiles)
ZOOM_CBV           = 1;   % shrink padded window around the central band (0<Z<=1; smaller=tighter)
CBV_PAD_BOTTOM_FRAC= 0.04;   % bottom padding as fraction of robust span (before zoom)
CBV_PAD_TOP_FRAC   = 0.04;   % top padding as fraction of robust span (before zoom)
CBV_STRIP_FRAC     = 0.05;   % hypnogram strip thickness (fraction of final y-range)

% --- Plot CBV LH and RH ---
hCBV_L = plot((1:length(filtACh_CBV))/(resample_rate*60), filtACh_CBV, ...
     'color', [71 3 6]/255, 'LineWidth', 1); hold on
hCBV_R = plot((1:length(filtNE_CBV))/(resample_rate*60), filtNE_CBV, ...
     'color', [255 0 60]/255, 'LineWidth', 1);
ylabel('CBV \DeltaF/F (%)')
xlim([0, (ProcData.notes.trialDuration_sec/60)])

% --- Robust limits from central percentiles (ignores outliers) ---
cbvVec = [filtACh_CBV(:); filtNE_CBV(:)];
cbvVec = cbvVec(~isnan(cbvVec));

pLo = (1 - CBV_COVERAGE)/2 * 100;    % e.g., coverage=0.70 -> 15th & 85th
pHi = 100 - pLo;

% percentiles (requires Statistics Toolbox; if missing, tell me and I'll add a fallback)
robLo = prctile(cbvVec, pLo);
robHi = prctile(cbvVec, pHi);
robSpan = max(robHi - robLo, eps);

% Base padded window around the robust band (pre-zoom)
padB = CBV_PAD_BOTTOM_FRAC * robSpan;
padT = CBV_PAD_TOP_FRAC    * robSpan;
baseMin = robLo - padB;
baseMax = robHi + padT;
baseSpan = baseMax - baseMin;

% Apply ZOOM (never smaller than a tiny epsilon so it doesn't collapse)
targetSpan = max(ZOOM_CBV * baseSpan, 1e-9);

% Keep center of the robust band in place; distribute slack as in original pads
center = 0.5 * (robLo + robHi);
% How much of baseSpan sits below vs above center:
wBelow = (center - baseMin);
wAbove = (baseMax - center);
denom  = max(wBelow + wAbove, eps);
% New min/max around center with same relative proportions
ymin_CBV = center - targetSpan * (wBelow / denom);
ymax_CBV = center + targetSpan * (wAbove / denom);
ylim([ymin_CBV, ymax_CBV]);

% --- Hypnogram strip: start at current top, extend upward by CBV_STRIP_FRAC ---
yl = ylim;
yrange = yl(2) - yl(1);
delta = CBV_STRIP_FRAC * yrange;
b_old = yl(2);
b_new = b_old + delta;
ylim([yl(1), b_new]);

yBottom = b_old; 
yTop    = b_new;

% Build stage vector (1=Awake, 2=NREM, 3=REM)
stageVec = nan(size(timeVec));
stageVec(~isnan(AwakeStage)) = 1;
stageVec(~isnan(NREMStage))  = 2;
stageVec(~isnan(REMStage))   = 3;

% Draw hypnogram strip
for i = 1:length(stageVec)
    if ~isnan(stageVec(i))
        switch stageVec(i)
            case 1, c = [0 0 0];                  % Awake
            case 2, c = [0.3010 0.7450 0.9330];   % NREM
            case 3, c = [1 0 0];                  % REM
        end
        patch([timeVec(i), timeVec(i)+binDur, timeVec(i)+binDur, timeVec(i)], ...
              [yBottom, yBottom, yTop, yTop], c, 'EdgeColor','none');
    end
end

% --- Legend for CBV + sleep states (kept as before) ---
lineThickness = 8;
hAwake = plot(nan, nan, '-', 'Color',[0 0 0], 'LineWidth', lineThickness);
hNREM  = plot(nan, nan, '-', 'Color',[0.3010 0.7450 0.9330], 'LineWidth', lineThickness);
hREM   = plot(nan, nan, '-', 'Color',[1 0 0], 'LineWidth', lineThickness);
legend([hCBV_L hCBV_R hAwake hNREM hREM], ...
       {'CBV LH','CBV RH','Awake','NREM','REM'}, 'Location','best');
%% ==================== NE & ACh (bottom panel) ====================
ax5 = subplot(9,1,[6:9]);

% --- Plot ACh (right) and NE (left) ---
yyaxis right
hACh = plot((1:length(filtACh_GFP))/(resample_rate*60), filtACh_GFP, '-', ...
     'color', [0 0.4470 0.7410], 'LineWidth', 1);
ylabel('ACh \DeltaF/F (Z)')
ax = gca;  ax.YColor = [0 0.4470 0.7410];

hold on
yyaxis left
hNE = plot((1:length(filtNE_GFP))/(resample_rate*60), filtNE_GFP, '-', ...
     'color', [0.4660 0.6740 0.1880], 'LineWidth', 1);
ylabel('NE \DeltaF/F (Z)')
xlim([0, (ProcData.notes.trialDuration_sec/60)])
ax.YColor = [0.4660 0.6740 0.1880];

% --- Left axis (NE): tight limits + zoom, ensure 0 is included (for alignment) ---
yyaxis left
minNE  = min(filtNE_GFP(~isnan(filtNE_GFP)));
maxNE  = max(filtNE_GFP(~isnan(filtNE_GFP)));
spanNE = max(maxNE - minNE, eps);

padB_NE = NE_PAD_BOTTOM_FRAC * spanNE;
padT_NE = NE_PAD_TOP_FRAC    * spanNE;

baseMin_NE = min(minNE, 0) - padB_NE;   % include 0 if below data
baseMax_NE = max(maxNE, 0) + padT_NE;   % include 0 if above data
baseSpan_NE = baseMax_NE - baseMin_NE;

targetSpan_NE = max(ZOOM_NE * baseSpan_NE, maxNE - minNE);

% distribute slack proportional to pads, but ensure 0 stays inside
slack_NE = targetSpan_NE - (maxNE - minNE);
wB_NE = padB_NE; wT_NE = padT_NE; denom_NE = max(wB_NE + wT_NE, eps);
ymin_NE = minNE - slack_NE * (wB_NE / denom_NE);
ymax_NE = maxNE + slack_NE * (wT_NE / denom_NE);

% ensure 0 is inside (expand minimally if needed)
if ymin_NE > 0, ymin_NE = 0; end
if ymax_NE < 0, ymax_NE = 0; end
ylim([ymin_NE, ymax_NE]);
yl_left = ylim;

% Fraction of zero on LEFT axis (for alignment)
fLeft = (0 - yl_left(1)) / (yl_left(2) - yl_left(1));
fLeft = min(max(fLeft, 0.05), 0.95);

% --- Rescale RIGHT axis (ACh) so zero aligns with LEFT zero ---
yyaxis right
minA  = min(filtACh_GFP(~isnan(filtACh_GFP)));
maxA  = max(filtACh_GFP(~isnan(filtACh_GFP)));

Sreq = 0;
if minA < 0 && fLeft > 0,         Sreq = max(Sreq, (-minA) / fLeft);       end
if maxA > 0 && (1 - fLeft) > 0,   Sreq = max(Sreq,  maxA / (1 - fLeft));   end
S = max(Sreq, 1e-6) * 1.05;  % 5% headroom
Rmin_new = -fLeft * S;
Rmax_new = (1 - fLeft) * S;
ylim([Rmin_new, Rmax_new]);

% --- Hypnogram strip ABOVE the data on RIGHT axis ---
yl_right = ylim;
yRangeR  = yl_right(2) - yl_right(1);
delta_NE = STRIP_FRAC_NEACH * yRangeR;

b_old = yl_right(2);                  % current top before strip
b_new = b_old + delta_NE;             % new top including strip

% Keep zero alignment after extending top: adjust lower bound accordingly
a_new = -fLeft * b_new / (1 - fLeft);
ylim([a_new, b_new]);

yBottom = b_old;  yTop = b_new;

% Build stage vector & draw hypnogram
stageVec = nan(size(timeVec));        % 1=Awake, 2=NREM, 3=REM
stageVec(~isnan(AwakeStage)) = 1;
stageVec(~isnan(NREMStage))  = 2;
stageVec(~isnan(REMStage))   = 3;

ph = gobjects(0);
for i = 1:length(stageVec)
    if ~isnan(stageVec(i))
        switch stageVec(i)
            case 1, c = [0 0 0];                  % Awake
            case 2, c = [0.3010 0.7450 0.9330];   % NREM
            case 3, c = [1 0 0];                  % REM
        end
        ph(end+1) = patch([timeVec(i), timeVec(i)+binDur, timeVec(i)+binDur, timeVec(i)], ...
                          [yBottom, yBottom, yTop, yTop], c, 'EdgeColor','none');
    end
end
% If needed to ensure traces are drawn on top: uistack(ph, 'bottom');

% --- Legend ---
lineThickness = 8;
yyaxis right
hAwake = plot(nan, nan, '-', 'Color',[0 0 0], 'LineWidth', lineThickness);
hNREM  = plot(nan, nan, '-', 'Color',[0.3010 0.7450 0.9330], 'LineWidth', lineThickness);
hREM   = plot(nan, nan, '-', 'Color',[1 0 0], 'LineWidth', lineThickness);
legend([hACh hNE hAwake hNREM hREM], {'ACh','NE','Awake','NREM','REM'}, 'Location','best');

%% ECoG
% ax7 = subplot(9,1,8:9);
% plot((1:length(EEG_LH))/(resample_rate*60),EEG_LH,'color',colors('deep carrot orange'),'LineWidth',1);
% % xlim([0,ProcData.notes.trialDuration_sec/60])
% ylabel('ECoG (V)')
% legend('ECoG')
% % xlim([0,ProcData.notes.trialDuration_sec])
% set(gca,'TickLength',[0,0])
% % set(gca,'Xticklabel',[])
% set(gca,'box','off')
% axis tight

% Left cortical electrode spectrogram
% ax8 = subplot(8,1,8);
% Semilog_ImageSC(T,F,cortical_LHnormS,'y')
% axis xy
% c6 = colorbar;
% ylabel(c6,'\DeltaP/P (%)')
% caxis([-100,100])
% ylabel('Frequency (Hz)')
% % set(gca,'Yticklabel','10^1')
% yticks([1 4 8 15 30 100])
% xlim([0,ProcData.notes.trialDuration_sec])
% xlabel('Time (sec)')
% set(gca,'TickLength',[0,0])
% set(gca,'box','off')
% yyaxis right
% ylabel('Right cortical LFP')
% set(gca,'Yticklabel',[])
%% Axes properties
linkaxes([ax7,ax5],'x')  

% ax1Pos = get(ax1,'position');
% ax2Pos = get(ax2,'position');
% ax3Pos = get(ax3,'position');
% ax4Pos = get(ax4,'position');
% ax5Pos = get(ax5,'position');
% ax6Pos = get(ax6,'position');
% ax7Pos = get(ax7,'position');
% ax8Pos = get(ax8,'position');

% ax8Pos(3) = ax3Pos(3);

% ax1Pos(4) = ax1Pos(4)+0.07;
% ax2Pos(4) = ax2Pos(4)+0.08;
% ax3Pos(4) = ax3Pos(4)+0.08;
% ax4Pos(4) = ax4Pos(4)+0.07;
% ax5Pos(4) = ax5Pos(4)+0.07;
% ax6Pos(4) = ax6Pos(4)+0.07;
% ax7Pos(4) = ax7Pos(4)+0.07;
% ax8Pos(4) = ax8Pos(4)+0.05;

% ax8Pos(3) = ax3Pos(3);

% ax1Pos(3) = ax1Pos(3)+0.05;
% ax2Pos(3) = ax2Pos(3)+0.05;
% ax3Pos(3) = ax3Pos(3)+0.05;
% ax4Pos(3) = ax4Pos(3)+0.05;
% ax5Pos(3) = ax5Pos(3)+0.05;
% ax6Pos(3) = ax6Pos(3)+0.05;
% ax7Pos(3) = ax7Pos(3)+0.05;
% ax8Pos(3) = ax8Pos(3)+0.05;

% ax1Pos(1) = ax1Pos(1)-0.05;
% ax2Pos(1) = ax2Pos(1)-0.05;
% ax3Pos(1) = ax3Pos(1)-0.05;
% ax4Pos(1) = ax4Pos(1)-0.05;
% ax5Pos(1) = ax5Pos(1)-0.05;
% ax6Pos(1) = ax6Pos(1)-0.05;
% ax7Pos(1) = ax5Pos(1)-0.05;
% ax8Pos(1) = ax6Pos(1)-0.05;

% ax1Pos(2) = ax1Pos(2)-0.05;
% ax2Pos(2) = ax2Pos(2)-0.05;
% ax3Pos(2) = ax3Pos(2)-0.05;
% ax4Pos(2) = ax4Pos(2)-0.05;
% ax5Pos(2) = ax5Pos(2)-0.05;
% ax6Pos(2) = ax6Pos(2)-0.05;
% ax7Pos(2) = ax7Pos(2)-0.05;
% ax8Pos(2) = ax8Pos(2)-0.05;

% set(ax1,'position',ax1Pos);
% set(ax2,'position',ax2Pos);
% set(ax3,'position',ax3Pos);
% set(ax4,'position',ax4Pos);
% set(ax5,'position',ax5Pos);
% set(ax6,'position',ax6Pos);
% set(ax7,'position',ax7Pos);
% set(ax8,'position',ax8Pos);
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

set(findall(figHandle,'-property','FaceAlpha'),'FaceAlpha',1);
set(findall(figHandle,'-property','EdgeAlpha'),'EdgeAlpha',1);

set(figHandle,'Renderer','painters','PaperPositionMode','auto');  % force vector renderer
print(figHandle,'-dpdf','-painters','-bestfit','-r600','D:\NEACh011_240130_14_22_04.pdf');


savefig(figHandle,'D:\NEACh011_240130_14_22_04.fig');
print(figHandle,'-dpng','-r300','D:\NEACh011_240130_14_22_04.png');
close(figHandle);