optoStim =65:196;

figure;
subplot(311)
plot(EventData.Pupil.zDiameter.stim.data(optoStim,:)')
hold on
xline(451)
xline(600)
plot(mean(EventData.Pupil.zDiameter.stim.data(optoStim,:)),LineWidth=3,Color='k')
axis square
title('Pupil')

subplot(312)
plot(EventData.GFP.P_NE.stim.data(optoStim,:)')
hold on
xline(451)
xline(600)
plot(mean(EventData.GFP.P_NE.stim.data(optoStim,:)),LineWidth=3,Color='b')
axis square
title('GCaMP')

subplot(313)
plot(EventData.CBV.P_NE.stim.data(optoStim,:)')
hold on
xline(451)
xline(600)
plot(mean(EventData.CBV.P_NE.stim.data(optoStim,:)),LineWidth=3,Color='r')
axis square
title('CBV')