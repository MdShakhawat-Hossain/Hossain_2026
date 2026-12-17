function CandidateSearch_Autofluorescence_Sleep(O)
if nargin<1, O=Preprocessing_Config(); end
out=fullfile(O.outputRoot,'Normalization_Comparison','CandidateSearch'); if ~isfolder(out), mkdir(out); end

%% Settings
rootDir = O.autoRoot;
animalIDs = {'NEACh012','NEACh013'};

nRows = 4;
nCols = 2;
nPerFig = nRows*nCols;

sleepBinSec = 5;
displayLP = 0.5; % Visualization only

branches = {'P_ACh_E','P_NE_E'};
hemispheres = {'LH','RH'};

colorFluor = [0.35 0.35 0.35];
colorCBV = [0.635 0.078 0.184];

sleepColors = [0 64 64;
               0 174 239;
               254 139 0]/255;

%% Search recordings
for a = 1:numel(animalIDs)

    animalID = animalIDs{a};

    files = dir(fullfile(rootDir, ...
        '**',[animalID '_*_ProcData.mat']));

    [~,order] = sort({files.name});
    files = files(order);

    fprintf('\n%s: %d recordings found\n', ...
        animalID,numel(files));

    %% Identify sleep candidates
    candidates = {};

    for f = 1:numel(files)

        try
            S = load(fullfile(files(f).folder, ...
                files(f).name),'ProcData');

            P = S.ProcData;

            M = P.sleep.logicals.Manual;

            A = logical(M.awakeLogical(:));
            N = logical(M.nremLogical(:));
            R = logical(M.remLogical(:));

            % Require at least some NREM sleep
            if ~any(N)
                continue
            end

            state = zeros(size(A));
            state(A) = 1;
            state(N) = 2;
            state(R) = 3;

            state(double(A)+double(N)+double(R)~=1) = 0;

            C = struct;

            C.ID = erase(files(f).name,'_ProcData.mat');
            C.Fs = double(P.notes.dsFs);
            C.state = state;

            C.AwakeMin = sum(state==1)*sleepBinSec/60;
            C.NREMMin  = sum(state==2)*sleepBinSec/60;
            C.REMMin   = sum(state==3)*sleepBinSec/60;

            C.signal = cell(1,2);
            C.cbv = cell(1,2);

            for h = 1:2

                field = branches{h};

                % Decay-corrected percentage signals
                C.signal{h} = double( ...
                    P.data.GFP.(field)(:));

                C.cbv{h} = double( ...
                    P.data.CBV.(field)(:));

                assert(numel(C.signal{h}) == ...
                    numel(C.cbv{h}), ...
                    'Signal length mismatch');
            end

            candidates{end+1} = C;

            fprintf('%s | Awake %.1f | NREM %.1f | REM %.1f min\n', ...
                C.ID,C.AwakeMin,C.NREMMin,C.REMMin);

        catch ME

            fprintf('Skipped %s: %s\n', ...
                files(f).name,ME.message);
        end

        clear S P
    end

    %% Plot candidates
    nCandidates = numel(candidates);
    nPages = ceil(nCandidates/nPerFig);

    for h = 1:2

        for page = 1:nPages

            fig = figure('Color','w', ...
                'Visible','on', ...
                'Units','inches', ...
                'Position',[0.5 0.5 11 8.5], ...
                'PaperType','usletter', ...
                'PaperOrientation','landscape', ...
                'Renderer','painters');

            tl = tiledlayout(fig,nRows,nCols, ...
                'TileSpacing','compact', ...
                'Padding','compact');

            firstFile = (page-1)*nPerFig+1;
            lastFile = min(page*nPerFig,nCandidates);

            for f = firstFile:lastFile

                C = candidates{f};

                Fs = C.Fs;
                F = C.signal{h};
                CBV = C.cbv{h};

                t = (0:numel(F)-1)'/Fs/60;

                %% Calculate z-score before display filtering
                Z = (F-mean(F))/std(F);

                %% Display filtering
                [b,c] = butter(3,displayLP/(Fs/2),'low');

                Fplot = filtfilt(b,c,F);
                CBVplot = filtfilt(b,c,CBV);
                Zplot = filtfilt(b,c,Z);

                ax = nexttile(tl);

                %% Autofluorescence
                yyaxis(ax,'left');

                plot(ax,t,Fplot,'-', ...
                    'Color',colorFluor, ...
                    'LineWidth',0.7);

                ylabel(ax,'\DeltaF/F (%)');
                ax.YAxis(1).Color = colorFluor;

                %% CBV
                yyaxis(ax,'right');

                plot(ax,t,CBVplot,'-', ...
                    'Color',colorCBV, ...
                    'LineWidth',0.7);

                ylabel(ax,'CBV (%)');
                ax.YAxis(2).Color = colorCBV;

                %% Sleep bar
                yyaxis(ax,'left');
                hold(ax,'on');

                yl = ylim(ax);
                dy = diff(yl);

                bottom = yl(2)+0.02*dy;
                top = yl(2)+0.10*dy;

                for k = 1:numel(C.state)

                    state = C.state(k);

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
                        [bottom bottom top top], ...
                        sleepColors(state,:), ...
                        'EdgeColor','none', ...
                        'HandleVisibility','off');
                end

                ylim(ax,[yl(1) yl(2)+0.12*dy]);

                %% Formatting
                recordingID = erase(C.ID,[animalID '_']);

                title(ax,sprintf('%s | SD %.3f%%', ...
                    recordingID,std(F)), ...
                    'Interpreter','none', ...
                    'FontSize',8);

                xlabel(ax,'Time (min)');
                xlim(ax,[0 t(end)]);

                set(ax,'Box','off', ...
                    'FontName','Arial', ...
                    'FontSize',8, ...
                    'TickDir','out');
            end

            title(tl,sprintf( ...
                '%s | %s | Page %d/%d', ...
                animalID,hemispheres{h},page,nPages), ...
                'Interpreter','none');

            drawnow;
            Preprocessing_SaveFigure(fig,fullfile(out,sprintf('%s_%s_Page%02d',animalID,hemispheres{h},page)));
        end
    end
end
end
