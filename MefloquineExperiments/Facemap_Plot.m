clc; clear all; close all   
[csvData,bodyparts,rawcsv] = xlsread('250128_12_50_23_WebCam_0003_KeypointData.xlsx'); 

   nosetip(1,:) = csvData(17,:);
   nosetip(2,:) = csvData(18,:);
   nosetip = nosetip';

   nosetop(1,:) = csvData(19,:);
   nosetop(2,:) = csvData(20,:);
   nosetop = nosetop';

   nosebridge(1,:) = csvData(21,:);
   nosebridge(2,:) = csvData(22,:);
   nosebridge = nosebridge';

   lowerlip(1,:) = csvData(9,:);
   lowerlip(2,:) = csvData(10,:); 
   lowerlip = lowerlip';

   mouth(1,:) = csvData(11,:);
   mouth(2,:) = csvData(12,:); 
   mouth = mouth';

   eyetop(1,:) = csvData(7,:);
   eyetop(2,:) = csvData(8,:); 
   eyetop = eyetop';

   eyebottom(1,:) = csvData(3,:);
   eyebottom(2,:) = csvData(4,:); 
   eyebottom = eyebottom';


    for mm = 2:1:size(nosetip,1)
            displacement(mm-1,1) = sqrt((nosetip(mm,1)-nosetip(mm-1,1)).^2 + (nosetip(mm,2)-nosetip(mm-1,2)).^2);
            displacement(mm-1,2) = sqrt((nosetop(mm,1)-nosetop(mm-1,1)).^2 + (nosetop(mm,2)-nosetop(mm-1,2)).^2);
            % displacement(mm-1,3) = sqrt((nosebridge(mm,1)-nosebridge(mm-1,1)).^2 + (nosebridge(mm,2)-nosebridge(mm-1,2)).^2);
            displacement(mm-1,4) = sqrt((lowerlip(mm,1)-lowerlip(mm-1,1)).^2 + (lowerlip(mm,2)-lowerlip(mm-1,2)).^2);
            displacement(mm-1,5) = sqrt((mouth(mm,1)-mouth(mm-1,1)).^2 + (mouth(mm,2)-mouth(mm-1,2)).^2);
    end

    for kk = 1:1:size(eyetop,1)
        eyeMovement(kk) = sqrt((eyetop(kk,1)-eyebottom(kk,1)).^2 + (eyetop(kk,2)-eyebottom(kk,2)).^2); % distance in pixels
    end

    % displacement = medfilt1(displacement,2);
    StimTime = [15,45,60,70,90,115,135,157,185,202,221,240,255,272,290];   

    
    figure;
    timePlot =  (1:length(displacement))./23.63;

    ax1 = subplot(311);  
    nosedisplacement = mean(displacement(:,1:2)')';
    % plot(timePlot,displacement(:,1:3),'LineWidth',0.10);  xlabel('time(s)'); ylabel('distance');
    hold on;
    plot(timePlot,nosedisplacement,'k','LineWidth',1);
    title('movement of nose')
    % 
    % hold on;
    % xline(StimTime,'r','LineWidth',3)
    % ylim([1 30]);
    % xlim([0 300]);

    ax2 = subplot(312);
    mouthdisplacement = mean(displacement(:,4:5)')';
    % plot(timePlot,displacement(:,4:5),'LineWidth',0.10);  xlabel('time(s)'); ylabel('distance');
    hold on;
    plot(timePlot,mouthdisplacement,'LineWidth',1);
    title('movement of mouth')
    % 
    % hold on;
    % xline(StimTime,'r','LineWidth',3)
    % ylim([1 30]);
    % xlim([0 300]);


    eyeMovement = medfilt1(eyeMovement,2);
    timePlot1 =  (1:length(eyeMovement))./23.63;
    ax3 = subplot(313);
    plot(timePlot1,eyeMovement,'r');xlabel('time(s)'); ylabel('distance');
    ylim([45 75]);
    title('movement of eyelids')
    % StimTime = [15,45,60,70,90,115,135,157,185,202,221,240,255,272,290];   
    % hold on;
    % xline(StimTime,'r','LineWidth',3)
    % xlim([0 300]);

    linkaxes([ax1,ax2,ax3],'x')
    xlim([1 90]);

    % xlim([50 150])
 
