function CandidateSearch_CaMKIIa_Recordings(O)
if nargin<1, O=Preprocessing_Config(); end
out=fullfile(O.outputRoot,'CaMKIIa_FourModel_Comparison','CandidateSearch'); if ~isfolder(out), mkdir(out); end

%% Settings
rootDir = O.camRoot;
animalIDs = {'NEACh066','NEACh077'};

nRows = 4;
nCols = 2;
nPerFig = nRows*nCols;

displayLP = 0.5; % Hz, visualization only
sleepBinSec = 5;

branches = {'P_ACh','P_NE'};
hemispheres = {'LH','RH'};

colorGCaMP = [0.53 0.30 0.62];
colorCBV   = [0.635 0.078 0.184];

sleepColors = [0   64  64;
               0  174 239;
               254 139 0]/255;

stimColors = [176 0 109;
               36 58 155;
               45 45 45]/255;

%% Search animals
for a = 1:numel(animalIDs)

    animalID = animalIDs{a};

    files = dir(fullfile(rootDir,animalID, ...
        '**','*_ProcData.mat'));

    [~,order] = sort({files.name});
    files = files(order);

    nFiles = numel(files);
    nPages = ceil(nFiles/nPerFig);

    fprintf('\n%s: %d recordings\n',animalID,nFiles);

    %% Process each page
    for page = 1:nPages

        layouts = cell(1,2);

        %% Create LH and RH figures
        for h = 1:2

            fig = figure('Color','w', ...
                'Visible','on', ...
                'Units','inches', ...
                'Position',[0.5 0.5 11 8.5], ...
                'PaperType','usletter', ...
                'PaperOrientation','landscape', ...
                'Renderer','painters');

            layouts{h} = tiledlayout(fig,nRows,nCols, ...
                'TileSpacing','compact', ...
                'Padding','compact');

            title(layouts{h}, ...
                sprintf('%s | %s | Page %d/%d', ...
                animalID,hemispheres{h},page,nPages), ...
                'Interpreter','none');
        end

        firstFile = (page-1)*nPerFig+1;
        lastFile = min(page*nPerFig,nFiles);

        %% Load each recording only once
        for f = firstFile:lastFile

            recordingID = erase(files(f).name, ...
                '_ProcData.mat');

            recordingID = erase(recordingID, ...
                [animalID '_']);

            try

                S = load(fullfile(files(f).folder, ...
                    files(f).name),'ProcData');

                P = S.ProcData;
                Fs = double(P.notes.dsFs);

                %% Manual sleep scoring
                sleepState = [];

                if isfield(P,'sleep') && ...
                   isfield(P.sleep,'logicals') && ...
                   isfield(P.sleep.logicals,'Manual')

                    M = P.sleep.logicals.Manual;

                    A = logical(M.awakeLogical(:));
                    N = logical(M.nremLogical(:));
                    R = logical(M.remLogical(:));

                    sleepState = zeros(size(A));

                    sleepState(A) = 1;
                    sleepState(N) = 2;
                    sleepState(R) = 3;

                    sleepState(double(A)+double(N)+ ...
                        double(R)~=1) = 0;
                end

                %% Display filter
                [b,c] = butter(3,displayLP/(Fs/2),'low');

                %% Plot both hemispheres
                for h = 1:2

                    ax = nexttile(layouts{h}, ...
                        f-firstFile+1);

                    try

                        field = branches{h};

                        GCaMP = double( ...
                            P.data.GFP.(field)(:));

                        CBV = double( ...
                            P.data.CBV.(field)(:));

                        assert(numel(GCaMP)==numel(CBV), ...
                            'Signal length mismatch');

                        t = (0:numel(GCaMP)-1)'/Fs/60;

                        GCaMP = filtfilt(b,c,GCaMP);
                        CBV   = filtfilt(b,c,CBV);

                        %% GCaMP
                        yyaxis(ax,'left');

                        h1 = plot(ax,t,GCaMP,'-', ...
                            'Color',colorGCaMP, ...
                            'LineWidth',0.7);

                        ylabel(ax,'GCaMP \DeltaF/F (%)');
                        ax.YAxis(1).Color = colorGCaMP;

                        %% CBV
                        yyaxis(ax,'right');

                        h2 = plot(ax,t,CBV,'-', ...
                            'Color',colorCBV, ...
                            'LineWidth',0.7);

                        ylabel(ax,'CBV \DeltaF/F (%)');
                        ax.YAxis(2).Color = colorCBV;

                        %% Annotation region
                        yyaxis(ax,'left');
                        hold(ax,'on');

                        yl = ylim(ax);
                        dy = diff(yl);

                        barBottom = yl(2)+0.025*dy;
                        barTop = yl(2)+0.10*dy;

                        %% Sleep bar
                        for k = 1:numel(sleepState)

                            state = sleepState(k);

                            if state == 0
                                continue
                            end

                            t1 = (k-1)*sleepBinSec/60;
                            t2 = min(k*sleepBinSec/60,t(end));

                            if t2 <= t1
                                continue
                            end

                            patch(ax, ...
                                [t1 t2 t2 t1], ...
                                [barBottom barBottom ...
                                 barTop barTop], ...
                                sleepColors(state,:), ...
                                'EdgeColor','none', ...
                                'HandleVisibility','off');
                        end

                        %% Stimulation markers
                        if isfield(P.data,'stimulations')

                            stim = P.data.stimulations;

                            if h == 1
                                stimFields = ...
                                    {'RPadSol','LPadSol','AudSol'};
                            else
                                stimFields = ...
                                    {'LPadSol','RPadSol','AudSol'};
                            end

                            for s = 1:3

                                if ~isfield(stim,stimFields{s})
                                    continue
                                end

                                events = stim.(stimFields{s});

                                if ~isnumeric(events)
                                    continue
                                end

                                events = double(events(:))/60;

                                events = events(isfinite(events) & ...
                                    events>=0 & events<=t(end));

                                for e = 1:numel(events)

                                    plot(ax, ...
                                        [events(e) events(e)], ...
                                        [yl(2)+0.12*dy ...
                                         yl(2)+0.22*dy], ...
                                        '-', ...
                                        'Color',stimColors(s,:), ...
                                        'LineWidth',1.2, ...
                                        'HandleVisibility','off');
                                end
                            end
                        end

                        ylim(ax,[yl(1),yl(2)+0.25*dy]);

                        %% Formatting
                        title(ax,recordingID, ...
                            'Interpreter','none', ...
                            'FontSize',9);

                        xlabel(ax,'Time (min)');
                        xlim(ax,[0 t(end)]);

                        set(ax,'Box','off', ...
                            'FontName','Arial', ...
                            'FontSize',8, ...
                            'TickDir','out');

                        if f == firstFile

                            legend(ax,[h1 h2], ...
                                {'GCaMP','CBV'}, ...
                                'Location','best', ...
                                'Box','off', ...
                                'FontSize',7);
                        end

                    catch ME

                        title(ax,recordingID, ...
                            'Interpreter','none');

                        fprintf('%s | %s | %s\n', ...
                            recordingID, ...
                            hemispheres{h},ME.message);
                    end
                end

                fprintf('Plotted: %s\n',recordingID);

            catch ME

                fprintf('Failed: %s | %s\n', ...
                    recordingID,ME.message);
            end

            clear S P
        end

        drawnow;
        for hh=1:2
            Preprocessing_SaveFigure(ancestor(layouts{hh},'figure'),fullfile(out,sprintf('%s_%s_Page%02d',animalID,hemispheres{hh},page)));
        end
    end
end
end
