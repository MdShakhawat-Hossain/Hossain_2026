function [SpecData] = NormalizeSpectrograms_FP(neuralDataTypes,RestingBaselines,varargin)
%________________________________________________________________________________________________________________________
% Purpose: Normalizes each spectrogram by the resting baseline for that day.
%
% NEW (optional):
%   'whichSpec' can be:
%       'A'    -> only normalize SpecDataA files
%       'B'    -> only normalize SpecDataB files
%       'AB'   -> both (default; same behavior as before)
%       {'A','B'} also supported
%
% Examples:
%   NormalizeSpectrograms_FP(neuralDataTypes,RestingBaselines,'whichSpec','A')
%________________________________________________________________________________________________________________________

% ---------------- NEW: whichSpec option (default = 'AB') ----------------
p = inputParser;
p.addParameter('whichSpec','AB',@(x) (ischar(x) || isstring(x) || iscellstr(x)));
p.parse(varargin{:});
whichSpec = p.Results.whichSpec;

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
% ----------------------------------------------------------------------

%% file list A
if doA
    specDirectory = dir('*_SpecDataA.mat');
    specDataFiles = {specDirectory.name}';
    specDataFileIDs = char(specDataFiles);
    for aa = 1:size(specDataFileIDs,1)
        disp(['Normalizing spectrogram file (A) ' num2str(aa) ' of ' num2str(size(specDataFileIDs,1)) '...']); disp(' ')
        load(specDataFileIDs(aa,:),'-mat');
        [~,fileDate,~] = GetFileInfo_FP(specDataFileIDs(aa,:));
        strDay = ConvertDate_FP(fileDate);
        for bb = 1:length(neuralDataTypes)
            neuralDataType = neuralDataTypes{1,bb};
            baseLine = RestingBaselines.Spectrograms.(neuralDataType).fiveSecA.(strDay);
            S = SpecData.(neuralDataType).S;
            holdMatrix = baseLine.*ones(size(S));
            SpecData.(neuralDataType).normS = (S - holdMatrix)./holdMatrix;
        end
        save(specDataFileIDs(aa,:),'SpecData')
    end
end

%% file list B
if doB
    specDirectory = dir('*_SpecDataB.mat');
    specDataFiles = {specDirectory.name}';
    specDataFileIDs = char(specDataFiles);
    for cc = 1:size(specDataFileIDs,1)
        disp(['Normalizing spectrogram file (B) ' num2str(cc) ' of ' num2str(size(specDataFileIDs,1)) '...']); disp(' ')
        load(specDataFileIDs(cc,:),'-mat');
        [~,fileDate,~] = GetFileInfo_FP(specDataFileIDs(cc,:));
        strDay = ConvertDate_FP(fileDate);
        for dd = 1:length(neuralDataTypes)
            neuralDataType = neuralDataTypes{1,dd};
            baseLine = RestingBaselines.Spectrograms.(neuralDataType).oneSecB.(strDay);
            S = SpecData.(neuralDataType).S;
            holdMatrix = baseLine.*ones(size(S));
            SpecData.(neuralDataType).normS = (S - holdMatrix)./holdMatrix;
        end
        save(specDataFileIDs(cc,:),'SpecData')
    end
end

%% file list C (unchanged)
% specDirectory = dir('*_SpecDataC.mat');
% specDataFiles = {specDirectory.name}';
% specDataFileIDs = char(specDataFiles);
% for ee = 1:size(specDataFileIDs,1)
%     disp(['Normalizing spectrogram file (C) ' num2str(ee) ' of ' num2str(size(specDataFileIDs,1)) '...']); disp(' ')
%     load(specDataFileIDs(ee,:),'-mat');
%     [~,fileDate,~] = GetFileInfo_FP(specDataFileIDs(ee,:));
%     strDay = ConvertDate_FP(fileDate);
%     for ff = 1:length(neuralDataTypes)
%         neuralDataType = neuralDataTypes{1,ff};
%         baseLine = RestingBaselines.Spectrograms.(neuralDataType).oneSecC.(strDay);
%         S = SpecData.(neuralDataType).S;
%         holdMatrix = baseLine.*ones(size(S));
%         SpecData.(neuralDataType).normS = (S - holdMatrix)./holdMatrix;
%     end
%     save(specDataFileIDs(ee,:),'SpecData')
% end

end
