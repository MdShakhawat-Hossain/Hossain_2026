function FaceMap_MovementTracking(AnimalID)    
% clear all; clc; close all;
% Auhtor: Md Shakhawat Hossain
% Updated: February 2025
% purpose: Process the tracked locations from CSV files


    if ~isfolder('../Figures/Corrections/')
        mkdir('../Figures/Corrections/')
    end
    %% list eh CSV files in the folder
    CSVList = dir('*_FacemapPose.csv');
    % FileLocation = CSVList(1).folder;
    % LocationFind = strfind(FileLocation,'\');
    % AnimalID = FileLocation(LocationFind(end-2)+1:LocationFind(end-1)-1);
    %%
    for CN =  1:1:length(CSVList)
        FaceFile = CSVList(CN).name;
        NameFind = strfind(FaceFile,'WebCam');
        RawFileName = [AnimalID '_' FaceFile(1:NameFind(1)-1) 'RawData.mat'];
        FigFileName = [FaceFile(1:NameFind(1)-1)];
        %%
       [csvData,bodyparts,rawcsv] = xlsread(FaceFile); 
    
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
    
       % eyetop(1,:) = csvData(7,:);
       % eyetop(2,:) = csvData(8,:); 
       % eyetop = eyetop';
       % 
       % eyebottom(1,:) = csvData(3,:);
       % eyebottom(2,:) = csvData(4,:); 
       % eyebottom = eyebottom';
       %%
        for mm = 2:1:size(nosetip,1)
                displacement(mm-1,1) = sqrt((nosetip(mm,1)-nosetip(mm-1,1)).^2 + (nosetip(mm,2)-nosetip(mm-1,2)).^2);
                displacement(mm-1,2) = sqrt((nosetop(mm,1)-nosetop(mm-1,1)).^2 + (nosetop(mm,2)-nosetop(mm-1,2)).^2);
                % displacement(mm-1,3) = sqrt((nosebridge(mm,1)-nosebridge(mm-1,1)).^2 + (nosebridge(mm,2)-nosebridge(mm-1,2)).^2);
                displacement(mm-1,4) = sqrt((lowerlip(mm,1)-lowerlip(mm-1,1)).^2 + (lowerlip(mm,2)-lowerlip(mm-1,2)).^2);
                displacement(mm-1,5) = sqrt((mouth(mm,1)-mouth(mm-1,1)).^2 + (mouth(mm,2)-mouth(mm-1,2)).^2);
        end
    
        nosedisplacement = mean(displacement(:,1:2)')';
        mouthdisplacement = mean(displacement(:,4:5)')';   
        %% load the rawData
        load(RawFileName); % load the rawdata to get frame rate and append the pupil tracking information
        
        Session_time = RawData.notes.trialDuration_long;
        FrameRate = length(nosedisplacement)/ (Session_time);
        %% plot the data and check
        ImageCheck = figure;
        % set(ImageCheck,'WindowStyle','docked');
        ImageCheck.WindowState = 'minimized';
        plot_time =  (1:length(nosedisplacement))./23.6; % seconds

        ax1 = subplot(411);
        plot(plot_time,nosedisplacement);
        xlim([0 Session_time]);
                
        xlabel('Time (s)');
        ylabel('Displacements (pixels)')
        title([FigFileName ' Nose Movement'])
        %% average pupil diameter
        ax2 = subplot(412);
       
        plot(plot_time,mouthdisplacement);
        xlim([0 Session_time]);

        xlabel('Time (s)');
        ylabel('Displacements (pixels)');
        title([FigFileName ' Mouth Movement'])

        linkaxes([ax1,ax2],'x');
        %% save the figure
        saveas(gcf,['../Figures/Corrections/' FigFileName  '_Facemovement.fig'],'fig')
        saveas(gcf,['../Figures/Corrections/' FigFileName  '_Facemovement.png'],'png')
        close(ImageCheck) 
        %% add the new Pupil Diameter to RawData
        RawData.data.Face.nosemovement = nosedisplacement;
        RawData.data.Face.mouthmovement = mouthdisplacement;
        
        save(RawFileName,'RawData','-v7.3')
    
        clearvars -except CSVList CN AnimalID
    end


end