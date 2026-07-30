function Pupil_Processing_DLC(AnimalID, forceReprocess)
% Pupil_Processing_DLC
% Author: Md Shakhawat Hossain
% Updated: March 2024
% Purpose: Process the tracked pupil locations from DLC CSV files, generate QC figures,
%          and append pupil diameter + movement to the corresponding RawData.mat.
%
% INPUTS:
%   AnimalID        : string/char, used to build RawData filename.
%   forceReprocess  : (optional) logical
%                    - true  : redo calculation and overwrite RawData.data.Pupil fields + figures
%                    - false : skip sessions that already contain RawData.data.Pupil.diameter/movement
%
% Example:
%   DLCPupilTrack_Processing_8point('NEACh009');        % default: skip already-processed
%   DLCPupilTrack_Processing_8point('NEACh009', true);  % force redo

    %% ======================= GLOBAL FLAG =======================
    if nargin < 2 || isempty(forceReprocess)
        forceReprocess = false;   % default behavior (skip if already processed)
    end
    %% ===========================================================

    if ~isfolder('../Figures/Corrections/')
        mkdir('../Figures/Corrections/')
    end

    %% list the CSV files in the folder
    CSVList = dir('*.csv');

    %%
    for CN = 1:1:length(CSVList)
        PupilFile = CSVList(CN).name;
        NameFind = strfind(PupilFile,'PupilCam');
        RawFileName = [AnimalID '_' PupilFile(1:NameFind(1)-1) 'RawData.mat'];
        FigFileName = [PupilFile(1:NameFind(1)-1)];

        %% load the rawData early (needed for skip decision + frame rate/session duration)
        load(RawFileName); % load the rawdata to get frame rate and append the pupil tracking information
        FrameRate = RawData.notes.pupilCamSamplingRate;
        Session_time = RawData.notes.trialDuration_long;

        %% skip if already processed unless forcing reprocess
        alreadyHasPupil = isfield(RawData,'data') && isfield(RawData.data,'Pupil') && ...
                          isfield(RawData.data.Pupil,'diameter') && isfield(RawData.data.Pupil,'movement');

        if alreadyHasPupil && ~forceReprocess
            fprintf('Skipping (already processed): %s\n', RawFileName);
            clearvars -except CSVList CN AnimalID forceReprocess
            continue
        end

        %% read the CSV
        DLCData = readtable(PupilFile);
        mid = table2array(DLCData(:,2:3));
        top = table2array(DLCData(:,5:6));
        TR = table2array(DLCData(:,8:9));
        right = table2array(DLCData(:,11:12));
        RB = table2array(DLCData(:,14:15));
        bot = table2array(DLCData(:,17:18));
        BL = table2array(DLCData(:,20:21));
        left = table2array(DLCData(:,22:23));
        LT = table2array(DLCData(:,14:15));

        for i = 1:1:length(top)
            diameter_top(i) = (norm(mid(i,:) - top(i,:)));
            diameter_TR(i) = (norm(mid(i,:) - TR(i,:)));
            diameter_right(i) = (norm(mid(i,:) - right(i,:)));
            diameter_RB(i) = (norm(mid(i,:) - RB(i,:)));
            diameter_bot(i) = (norm(mid(i,:) - bot(i,:)));
            diameter_BL(i) = (norm(mid(i,:) - BL(i,:)));
            diameter_left(i) = (norm(mid(i,:) - left(i,:)));
            diameter_LT(i) = (norm(mid(i,:) - LT(i,:)));
        end

        %% movement = change in midpoint position between subsequent frames
        Movement = [0; sqrt(sum(diff(mid,1,1).^2,2))];
        Movement = Movement(:)';
        %% plot the data and check
        ImageCheck = figure;
        ImageCheck.WindowState = 'minimized';
        
        fontName = 'Arial';
        fontSize = 16;
        lineW = 1;
        
        % time in minutes
        plot_time_min = ((1:length(diameter_top))./FrameRate)./60;
        Session_time_min = Session_time/60;
        
        % make diameter matrix (same logic, needed for avg)
        diameter = [diameter_top; diameter_TR; diameter_right; diameter_RB; ...
                    diameter_bot; diameter_BL; diameter_left; diameter_LT];
        
        clear diamterNew
        diamterNew = nan(size(diameter));
        
        for il = 1:size(diameter,1)
            diamterNew(il,:) = filloutliers(diameter(il,:),"linear","median");
        end
        
        avg_diameter = median(diamterNew,1,'omitnan');
        
        % subplot 1: filtered diameter
        ax1 = subplot(2,1,1);
        
        Diameter = medfilt1(avg_diameter,5);
        
        plot(plot_time_min,Diameter,'LineWidth',lineW);
        hold on
        
        Diameter = filloutliers(Diameter,"linear","movmean",10*FrameRate);
        plot(plot_time_min,Diameter,'LineWidth',lineW);
        
        xlim([0 Session_time_min]);
        ylim([5 30])
        
        lgd = legend('Original Diameter','After Outlier Removal',...
            'Location','best',...
            'Orientation','horizontal',...
            'NumColumns',2,...  
            'Box','off');
        lgd.ItemTokenSize = [10 6];
        
        xlabel('Time (min)');
        ylabel({'Diameter'; '(pixels)'});
        title([FigFileName ' Pupil Tracking'])

        set(gca,'FontName',fontName,'FontSize',fontSize); %,'LineWidth',1
        
        % subplot 2: z-scored diameter
        ax2 = subplot(2,1,2);
        
        zdiameter = (Diameter - mean(Diameter,'omitnan')) ./ std(Diameter,'omitnan');
        
        plot(plot_time_min,zdiameter,'LineWidth',lineW);
        
        xlim([0 Session_time_min]);
        ylim([-3 4])
        lgd = legend('Pupil Diameter',...
            'Location','best',...
            'Box','off');
        lgd.ItemTokenSize = [10 6];
        
        xlabel('Time (min)');
        ylabel({'Diameter'; '(z-score)'});
        
        set(gca,'FontName',fontName,'FontSize',fontSize); %,'LineWidth',1
        
        linkaxes([ax1,ax2],'x');

        xt = 0:10:ceil(Session_time_min);
        set([ax1,ax2],'XTick',xt);
        
        %% save
        saveDir = '../Figures/Corrections/';
        if ~exist(saveDir,'dir')
            mkdir(saveDir);
        end
        
        stub = [FigFileName '_PupilDiameter'];
        
        % saveas(ImageCheck, fullfile(saveDir,[stub '.fig']), 'fig');
        saveas(ImageCheck, fullfile(saveDir,[stub '.png']), 'png');
        print(ImageCheck, fullfile(saveDir,[stub '.pdf']), '-dpdf', '-vector', '-bestfit');
        
        close(ImageCheck);

        %% add the new Pupil Diameter to RawData
        RawData.data.Pupil.diameter = Diameter;
        RawData.data.Pupil.movement = Movement;

        save(RawFileName,'RawData','-v7.3')

        clearvars -except CSVList CN AnimalID forceReprocess
    end
end
