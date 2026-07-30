function Run_StageThree_All()
% Run StageThreeProcessing_FP_GRABNE_Optimized sequentially for multiple animals.
%
% Assumptions:
% - Your StageThreeProcessing_FP_GRABNE_Optimized.m is on the MATLAB path.
% - Each subject lives under:
%     N:\ShakDrive_10A\NEACh\NoManipulation\<AnimalID>\CombinedImaging
% - You don’t want to modify the StageThree code itself.

    rootDir = 'N:\ShakDrive_10A\NEACh\NoManipulation';%'H:\CaMKIIa_Opto';
    FP_animalIDs = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'};
    % FP_animalIDs = {'NEACh056','NEACh059','NEACh065','NEACh066'};% 

    startTime = datetime('now');
    fprintf('=== Batch StageThree start: %s ===\n', datestr(startTime));

    here = pwd;                 % remember where we started
    c = onCleanup(@() cd(here));% always return here on exit/error

    for i = 1:numel(FP_animalIDs)
        animal = FP_animalIDs{i};
        workDir = fullfile(rootDir, animal, 'CombinedImaging');

        fprintf('\n[%d/%d] %s\n', i, numel(FP_animalIDs), animal);
        fprintf('  -> looking for: %s\n', workDir);

        if ~exist(workDir,'dir')
            warning('  !! Missing folder, skipping: %s', workDir);
            continue
        end

        % Go to the subject’s CombinedImaging folder
        cd(workDir);

        % Optional: capture a log per subject
        logFile = fullfile(workDir, sprintf('%s_StageThree_log.txt', animal));
        try diary('off'); catch, end %#ok<CTCH>
        diary(logFile);
        diary on;

        t0 = tic;
        try
            % ---- RUN YOUR UNCHANGED STAGE THREE ----
            StageThreeProcessing_FP_GRABNE_Optimized;

            fprintf('  ✓ %s completed in %.1f s\n', animal, toc(t0));
        catch ME
            fprintf(2, '  ** ERROR in %s: %s\n', animal, ME.message);
            for s = 1:numel(ME.stack)
                fprintf(2,'     at %s (line %d)\n', ME.stack(s).name, ME.stack(s).line);
            end
        end

        % Close log and go back to root (then loop to next subject)
        diary off;
        cd(here);
    end

    fprintf('\n=== Batch StageThree finished: %s (elapsed %s) ===\n', ...
        datestr(datetime('now')), char(datetime('now')-startTime));
end
