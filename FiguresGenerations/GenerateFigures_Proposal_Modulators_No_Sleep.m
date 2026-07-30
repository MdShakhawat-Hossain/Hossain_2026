clc; close all

% -------------------- FILTERS & SAMPLE RATES --------------------
resample_rate = 10;  % Hz for plotting/processing

% Low-pass filters based on original dsFs
[z1,p1,k1] = butter(4,10/(ProcData.notes.dsFs/2),'low');   % 10 Hz
[sos1,g1]  = zp2sos(z1,p1,k1);

[z2,p2,k2] = butter(4,1/(ProcData.notes.dsFs/2),'low');    % 1 Hz
[sos2,g2]  = zp2sos(z2,p2,k2);

[z3,p3,k3] = butter(4,0.1/(ProcData.notes.dsFs/2),'low');  % 0.1 Hz (unused but kept if needed)
[sos3,g3]  = zp2sos(z3,p3,k3);

% -------------------- GFP SIGNALS (NE / ACh) --------------------
NE_GFP  = resample(ProcData.data.GFP.P_NE,  resample_rate, ProcData.notes.dsFs);
NE_GFP  = medfilt1(NE_GFP,20);
filtNE_GFP  = filtfilt(sos2,g2,NE_GFP);
filtNE_GFP  = sgolayfilt(filtNE_GFP,3,15);

ACh_GFP = resample(ProcData.data.GFP.P_ACh, resample_rate, ProcData.notes.dsFs);
ACh_GFP = medfilt1(ACh_GFP,20);
filtACh_GFP = filtfilt(sos2,g2, ACh_GFP);
filtACh_GFP = sgolayfilt(filtACh_GFP,3,15);

% -------------------- CBV SIGNALS (NE / ACh) --------------------
NE_CBV  = resample(ProcData.data.CBV.P_NE,  resample_rate, ProcData.notes.dsFs);
NE_CBV  = medfilt1(NE_CBV,20);
filtNE_CBV  = filtfilt(sos2,g2, NE_CBV);
filtNE_CBV  = sgolayfilt(filtNE_CBV,3,15);

ACh_CBV = resample(ProcData.data.CBV.P_ACh, resample_rate, ProcData.notes.dsFs);
ACh_CBV = medfilt1(ACh_CBV,20);
filtACh_CBV = filtfilt(sos2,g2, ACh_CBV);
filtACh_CBV = sgolayfilt(filtACh_CBV,3,15);

% -------------------- TIME (MINUTES) --------------------
t_min = (1:length(filtNE_GFP)) / resample_rate / 60;

% -------------------- COLORS --------------------
col_CBV_ACh = [71 3 6]   /255;   % dark maroon for ACh-CBV
col_CBV_NE  = [255 0 60] /255;   % pink/red for NE-CBV
col_NE_GFP  = [0.4660 0.6740 0.1880]; % green (NE)
col_ACh_GFP = [0 0.4470 0.7410];      % blue (ACh)

% -------------------- FIGURE (CBV top, GFP bottom) --------------------
figHandle = figure('Color','w');

% == Top: CBV ==
axCBV = subplot(2,1,1);
plot(t_min, filtACh_CBV, '-', 'Color', col_CBV_ACh, 'LineWidth', 1); hold on
plot(t_min, filtNE_CBV,  '-', 'Color', col_CBV_NE,  'LineWidth', 1);
ylabel('CBV \DeltaF/F (%)');
legend({'ACh','NE'}, 'Location','best'); legend boxoff
box off
xlim([0, ProcData.notes.trialDuration_sec/60]);

% == Bottom: GFP (yyaxis) ==
axGFP = subplot(2,1,2);

yyaxis left
plot(t_min, filtNE_GFP,  '-', 'Color', col_NE_GFP,  'LineWidth', 1); hold on
ylabel('NE \DeltaF/F (Z)');
ax = gca; ax.YColor = col_NE_GFP;

yyaxis right
plot(t_min, filtACh_GFP, '-', 'Color', col_ACh_GFP, 'LineWidth', 1);
ylabel('ACh \DeltaF/F (Z)');
ax = gca; ax.YColor = col_ACh_GFP;

xlabel('Time (min)');
legend({'NE','ACh'}, 'Location','best'); legend boxoff
box off
xlim([0, ProcData.notes.trialDuration_sec/60]);

% Optional manual focus window (minutes)
xlim([3 18])

% -------------------- SAVE (PDF/FIG/PNG) --------------------
set(findall(figHandle,'-property','FaceAlpha'),'FaceAlpha',1);
set(findall(figHandle,'-property','EdgeAlpha'),'EdgeAlpha',1);

set(figHandle,'Renderer','painters','PaperPositionMode','auto');  % vector renderer
% print(figHandle,'-dpdf','-painters','-bestfit','-r600','D:\NEACh011_240130_14_22_04.pdf');

% savefig(figHandle,'D:\NEACh011_240130_14_22_04.fig');
% print(figHandle,'-dpng','-r300','D:\NEACh011_240130_14_22_04.png');
% close(figHandle);
