clc;
OptoStim = 1:11;
OptoStim_end = 34:44;
optoStimData_GCaMP_1st = EventData.GFP.P_NE.stimNormData(:,OptoStim);
optoStimData_CBV_1st = EventData.CBV.P_NE.stimNormData(:,OptoStim);

optoStimData_GCaMP_end = EventData.GFP.P_NE.stimNormData(:,OptoStim_end);
optoStimData_CBV_end = EventData.CBV.P_NE.stimNormData(:,OptoStim_end);

plotTime =  ((0:length(optoStimData_GCaMP_1st)-1)/30)-15;

% figure; 

subplot(221)
plot(plotTime,mean(optoStimData_GCaMP_1st,2)); hold on
xline(0)
axis square
title('GCaMP 1st Hr')
xlim([-5 15])

subplot(223)
plot(plotTime,mean(optoStimData_CBV_1st,2)); hold on
xline(0)
axis square
title('CBV 1st Hr')
xlim([-5 15])

subplot(222)
plot(plotTime,mean(optoStimData_GCaMP_end,2)); hold on
xline(0)
axis square
title('GCaMP last Hr')
xlim([-5 15])

subplot(224)
plot(plotTime,mean(optoStimData_CBV_end,2)); hold on
xline(0)
axis square
title('CBV last Hr')
xlim([-5 15])