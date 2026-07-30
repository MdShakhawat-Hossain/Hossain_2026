function [] = CreateTrialSpectrograms_GRABNE(rawDataFiles,neuralDataTypes,varargin)
%________________________________________________________________________________________________________________________

%________________________________________________________________________________________________________________________
%
%   Purpose: Analyzes the raw neural data from each RawData.mat file and calculates two different spectrograms.
%
%   NEW (optional):
%     'whichSpec' can be:
%         'A'    -> only spectrogram A
%         'B'    -> only spectrogram B
%         'AB'   -> both (default; same behavior as before)
%         {'A','B'} also supported
%
%   Examples:
%     CreateTrialSpectrograms_GRABNE(rawDataFiles,neuralDataTypes,'whichSpec','A')   % skip B
%     CreateTrialSpectrograms_GRABNE(rawDataFiles,neuralDataTypes,'whichSpec','AB')  % both
%________________________________________________________________________________________________________________________

% ---------------- parse inputs ----------------
p = inputParser;
p.addParameter('whichSpec','AB',@(x) (ischar(x) || isstring(x) || iscellstr(x)));
p.parse(varargin{:});
whichSpec = p.Results.whichSpec;

% normalize into logical flags
doA = false; doB = false;
if iscell(whichSpec)
    whichSpec = upper(string(whichSpec));
    doA = any(whichSpec == "A");
    doB = any(whichSpec == "B");
else
    whichSpec = upper(string(whichSpec));
    doA = contains(whichSpec,"A");
    doB = contains(whichSpec,"B");
end

for aa = 1:size(rawDataFiles,1)
    rawDataFile = rawDataFiles(aa,:);
    clear RawData
    [animalID,~,fileID] = GetFileInfo_FP(rawDataFile);
    specDataFileIDA = [animalID '_' fileID '_SpecDataA.mat'];
    specDataFileIDB = [animalID '_' fileID '_SpecDataB.mat'];
    % specDataFileIDC = [animalID '_' fileID '_SpecDataC.mat'];

    % ---------------- Spectrogram A ----------------
    % 5 second spectrograms with 1/5 second step size
    if doA
        if ~exist(specDataFileIDA,'file') == true
            SpecData = [];
            if exist('RawData','file') == false
                load(rawDataFile);
                duration = RawData.notes.trialDuration_sec;
                analogFs = RawData.notes.analogSamplingRate;
                expectedLength = duration*analogFs;
            end
            disp(['Creating spectrogram (A) for file ID: (' num2str(aa) '/' num2str(size(rawDataFiles,1)) ')']); disp(' ')
            for bb = 1:length(neuralDataTypes)
                neuralDataType = neuralDataTypes{1,bb};
                try
                    rawNeuro = detrend(RawData.data.(neuralDataType)(1:expectedLength),'constant');
                catch
                    sampleDiff = expectedLength - length(RawData.data.(neuralDataType));
                    rawNeuro = detrend(horzcat(RawData.data.(neuralDataType), RawData.data.(neuralDataType)(end)*ones(1,sampleDiff)),'constant');
                end
                % 60 Hz notch filter
                %  w0 = 60/(analogFs/2);
                %  bw = w0/35;
                %  [num,den] = iirnotch(w0,bw);
                %  rawNeuro2 = filtfilt(num,den,rawNeuro);
                % Spectrogram parameters
                params.tapers = [3,5];
                params.Fs = analogFs;
                params.fpass = [1,100];
                movingwin = [5,1/5]; %[5,1/5];
                % analyze each spectrogram based on parameters
                disp(['Creating ' neuralDataType ' spectrogram for file number ' num2str(aa) ' of ' num2str(size(rawDataFiles, 1)) '...']); disp(' ')
                [S,T,F] = mtspecgramc(rawNeuro,movingwin,params);
                % save data ins tructure
                SpecData.(neuralDataType).S = S';
                SpecData.(neuralDataType).T = T;
                SpecData.(neuralDataType).F = F;
                SpecData.(neuralDataType).params = params;
                SpecData.(neuralDataType).movingwin = movingwin;
                save(specDataFileIDA,'SpecData');
            end
            save(specDataFileIDA,'SpecData');
        else
            disp(['Spectrogram (A) for file ID: (' num2str(aa) '/' num2str(size(rawDataFiles,1)) ') already exists.']); disp(' ')
        end
    end

    % ---------------- Spectrogram B ----------------
    % 1 second spectrograms with 1/10 Hz step size
    if doB
        if ~exist(specDataFileIDB,'file') == true
            SpecData = [];
            if exist('RawData','file') == false
                load(rawDataFile);
                duration = RawData.notes.trialDuration_sec;
                analogFs = RawData.notes.analogSamplingRate;
                expectedLength = duration*analogFs;
            end
            disp(['Creating spectrogram (B) for file ID: (' num2str(aa) '/' num2str(size(rawDataFiles,1)) ')']); disp(' ')
            for cc = 1:length(neuralDataTypes)
                neuralDataType = neuralDataTypes{1,cc};
                try
                    rawNeuro = detrend(RawData.data.(neuralDataType)(1:expectedLength),'constant');
                catch
                    sampleDiff = expectedLength - length(RawData.data.(neuralDataType));
                    rawNeuro = detrend(horzcat(RawData.data.(neuralDataType), RawData.data.(neuralDataType)(end)*ones(1,sampleDiff)),'constant');
                end
                % 60 Hz notch filter
                %  w0 = 60/(analogFs/2);
                %  bw = w0/35;
                %  [num,den] = iirnotch(w0,bw);
                %  rawNeuro2 = filtfilt(num,den,rawNeuro);
                % Spectrogram parameters
                params.tapers = [3,5];
                params.Fs = analogFs;
                params.fpass = [1,100];
                movingwin = [1,1/10];
                % analyze each spectrogram based on parameters
                disp(['Creating ' neuralDataType ' spectrogram for file number ' num2str(aa) ' of ' num2str(size(rawDataFiles, 1)) '...']); disp(' ')
                [S,T,F] = mtspecgramc(rawNeuro,movingwin,params);
                % save data ins tructure
                SpecData.(neuralDataType).S = S';
                SpecData.(neuralDataType).T = T;
                SpecData.(neuralDataType).F = F;
                SpecData.(neuralDataType).params = params;
                SpecData.(neuralDataType).movingwin = movingwin;
            end
            save(specDataFileIDB,'SpecData');
        else
            disp(['Spectrogram (B) for file ID: (' num2str(aa) '/' num2str(size(rawDataFiles,1)) ') already exists.']); disp(' ')
        end
    end
end

end
