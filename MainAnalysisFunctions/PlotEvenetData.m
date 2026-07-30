clc; close all
fs = 30;
t = (1:length(mean(EventData.CBV.P_NE.whisk.NormData,2)))/fs;
figure;
subplot(221)
plot(t,mean(EventData.CBV.P_NE.whisk.NormData,2),'r','DisplayName','EventData.CBV.P_NE.whisk.NormData')
hold on;plot(t,mean(EventData.CBV.P_ACh.whisk.NormData,2),'m','DisplayName','EventData.CBV.P_NE.whisk.NormData');

plot(t,mean(EventData.CBV.P_NE.rest.NormData,2),'k','DisplayName','Rest')
plot(t,mean(EventData.GFP.P_NE.rest.NormData,2),'c','DisplayName','Rest')


axis square
plot(t,mean(EventData.GFP.P_NE.whisk.NormData,2),'g','DisplayName','EventData.CBV.P_NE.whisk.NormData')
hold on;plot(t,mean(EventData.GFP.P_ACh.whisk.NormData,2),'b','DisplayName','EventData.CBV.P_NE.whisk.NormData');xline(450/fs);
axis square
title('Whisk')
legend('CBV RH','CBV LH','Rest CBV','Rest CaMK','CaMK RH', 'CaMK LH')
xlim([0 30])

subplot(222)
plot(t,mean(EventData.CBV.P_NE.movement.NormData,2),'r','DisplayName','EventData.CBV.P_NE.whisk.NormData')
hold on;plot(t,mean(EventData.CBV.P_ACh.movement.NormData,2),'m','DisplayName','EventData.CBV.P_NE.whisk.NormData');
axis square
plot(t,mean(EventData.GFP.P_NE.movement.NormData,2),'g','DisplayName','EventData.CBV.P_NE.whisk.NormData')
hold on;plot(t,mean(EventData.GFP.P_ACh.movement.NormData,2),'b','DisplayName','EventData.CBV.P_NE.whisk.NormData');xline(450/fs);
axis square
title('movement')
xlim([0 30])

subplot(223)

% Find index for 'LPadSol'
LPadSolIndex = find(strcmp(EventData.CBV.P_NE.stim.solenoidName, 'LPadSol'));

% Find index for 'RPadSol'
RPadSolIndex = find(strcmp(EventData.CBV.P_NE.stim.solenoidName, 'RPadSol'));

plot(t,mean(EventData.CBV.P_NE.stim.NormData(:,LPadSolIndex),2),'r','DisplayName','EventData.CBV.P_NE.whisk.NormData')
hold on;plot(t,mean(EventData.CBV.P_ACh.stim.NormData(:,LPadSolIndex),2),'m','DisplayName','EventData.CBV.P_NE.whisk.NormData');
axis square
plot(t,mean(EventData.GFP.P_NE.stim.NormData(:,LPadSolIndex),2),'g','DisplayName','EventData.CBV.P_NE.whisk.NormData')
hold on;plot(t,mean(EventData.GFP.P_ACh.stim.NormData(:,LPadSolIndex),2),'b','DisplayName','EventData.CBV.P_NE.whisk.NormData');xline(450/fs);
axis square
title('stim')
xlim([0 30])

subplot(224)
OptoStimIndex = find(strcmp(EventData.CBV.P_NE.stim.solenoidName, 'OptoStim'));

plot(t,mean(EventData.CBV.P_NE.stim.NormData(:,OptoStimIndex),2),'r','DisplayName','EventData.CBV.P_NE.whisk.NormData')
hold on;plot(t,mean(EventData.CBV.P_ACh.stim.NormData(:,OptoStimIndex),2),'m','DisplayName','EventData.CBV.P_NE.whisk.NormData');
axis square
plot(t,mean(EventData.GFP.P_NE.stim.NormData(:,OptoStimIndex),2),'g','DisplayName','EventData.CBV.P_NE.whisk.NormData')
hold on;plot(t,mean(EventData.GFP.P_ACh.stim.NormData(:,OptoStimIndex),2),'b','DisplayName','EventData.CBV.P_NE.whisk.NormData');xline(450/fs);
axis square
title('OptoStim')
xlim([0 30])


