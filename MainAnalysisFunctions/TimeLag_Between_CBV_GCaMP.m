close all; clc;
%% perform cross correlation to determine the lag between CaMKIIa and CBV signal

    CaMKIIa = AnalysisResults.NEACh066.Transitions.NREMtoAWAKE.GRAB_NE      ;
    % CBV = AnalysisResults.NEACh066.Stim.P_ACh.RPadSol.GFP.GFP  ;
    CBV = AnalysisResults.NEACh066.Transitions.NREMtoAWAKE.NE_CBV      ;

    sample_rate = 30;

    % detrend the signal
    CaMKIIa_det = detrend(CaMKIIa,'constant');
    CBV_det = detrend(CBV,'constant');
    
    
    % perform cross correlation using xcorr
    maxLag = 5*sample_rate;
    [r,lags] = xcorr(CBV_det,CaMKIIa_det,maxLag);
    % [~,index] = min(r(1:(length(r) - 1)/2) - sample_rate/10);
    [~,index] = max(r(1:(length(r) - 1)/2) - sample_rate/10);

    offset = lags(index);
    offsetTime = abs(offset/sample_rate);
    disp(['CaMKIIa trailed CBV by ' num2str(offsetTime) ' seconds.']); disp(' ')

    % determine offset
    dsOffset = round(sample_rate*(abs(offset)/sample_rate));
    sample_rate_pad = zeros(1,abs(dsOffset));
    CaMKIIa_Shift = horzcat(sample_rate_pad,CaMKIIa_det);

    corrOffset = figure;
    % set(corrOffset,'WindowStyle','docked');
    % corrOffset.WindowState = 'minimized';
    % sgtitle([rawDataFileID ' cross ' fiberDataFileID])

    ax1 = subplot(3,1,1);
    plot((1:length(CBV_det))/sample_rate,CBV_det,'b')
    hold on;
    yyaxis right
    plot((1:length(CaMKIIa_det))/sample_rate,CaMKIIa_det,'r')
    % title({[animalID ' ' fileID ' sync channel data'],'offset correction between TDT and LabVIEW DAQ'})
    legend('Original CBV','Original CaMKIIa')
    ylabel('A.U.')
    xlabel('Time (sec)')
    set(gca,'Ticklength',[0,0])
    axis tight
    ax2 = subplot(3,1,2); %#ok<NASGU>
    plot(lags/sample_rate,r,'k')
    title('Cross Correlation between the two signals')
    ylabel('Correlation (A.U.)')
    xlabel('Lag (sec)')
    set(gca,'Ticklength',[0,0])
    axis tight
    ax3 = subplot(3,1,3);
    plot((1:length(CBV_det))/sample_rate,CBV_det,'k')
    hold on;
    yyaxis right
    plot((1:length(CaMKIIa_Shift))/sample_rate,CaMKIIa_Shift,'b')
    title({'Shifted correction ',['Offset value: ' num2str(offset) ' samples or ~' num2str(offset/sample_rate) ' seconds']})
    legend('Original','Shifted')
    ylabel('A.U.')
    xlabel('Time (sec)')
    set(gca,'Ticklength',[0,0])
    axis tight
    linkaxes([ax1,ax3],'x')
