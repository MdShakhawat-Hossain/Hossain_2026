function [SleepData] = CreateSleepData(startingDirectory,trainingDirectory,baselineDirectory,NREMsleepTime,REMsleepTime,modelName,SleepData)
%________________________________________________________________________________________________________________________
% Written by Kevin L. Turner
% Ph.D. Candidate, Department of Bioengineering
% The Pennsylvania State University
%________________________________________________________________________________________________________________________
%
%   Purpose: This function uses the sleep logicals in each ProcData file to find periods where there are 60 seconds of
%            consecutive ones within the sleep logical (12 or more). If a ProcData file's sleep logical contains one or
%            more of these 60 second periods, each of those bins is gathered from the data and put into the SleepEventData.mat
%            struct along with the file's name.
%________________________________________________________________________________________________________________________
%
%   Inputs: The function loops through each ProcData file within the current folder - no inputs to the function itself
%           This was done as it was easier to add to the SleepEventData struct instead of loading it and then adding to it
%           with each ProcData loop.
%
%   Outputs: SleepEventData.mat struct
%________________________________________________________________________________________________________________________
%
%   ADDITIONS (per your request; no re-organization of core logic):
%     - Also extract: whiskerAngle, binWhiskerAngle, forceSensor, binForceSensor
%       These live under ProcData.data (continuous vectors), so we slice them into 5-sec bin segments using the same
%       per-bin sample count as ProcData.sleep.parameters.whiskerAcceleration{binIdx}.
%     - binWhiskerAngle is 2 samples shorter than whiskerAngle due to preprocessing -> padded/truncated per-bin to match.
%     - binForceSensor is 1 sample shorter than forceSensor due to preprocessing -> padded/truncated per-bin to match.
%       binForceSensor is logical -> saved as double.
%     - For CBV, GFP, Isos add P_ACh_E and P_NE_E to subDataTypes list.
%________________________________________________________________________________________________________________________

if strcmp(modelName,'Manual') == false
    cd(baselineDirectory)
    procDataFileStruct = dir('*_ProcData.mat');
    procDataFiles = {procDataFileStruct.name}';
    procDataFileIDs = char(procDataFiles);
else
    cd(trainingDirectory)
    procDataFileStruct = dir('*_ProcData.mat');
    procDataFiles = {procDataFileStruct.name}';
    procDataFileIDs = char(procDataFiles);
end

dataTypes = {'cortical_LH','EMG','CBV','GFP','Pupil'}; % 'cortical_RH'

%% BLOCK PURPOSE: Create sleep scored data structure (NREM)
sleepBins = NREMsleepTime/5;
for a = 1:size(procDataFileIDs, 1)
    procDataFileID = procDataFileIDs(a, :);
    load(procDataFileID);
    [~,~,fileID] = GetFileInfo_FP(procDataFileID);

    clear -regexp ^PData ^LH_ ^RH_ ^cell ^mat2Cell ^mat;
    clear WhiskerAcceleration BinTimes WhiskerAngle BinWhiskerAngle ForceSensor BinForceSensor

    nremLogical = ProcData.sleep.logicals.(modelName).nremLogical;
    targetTime = ones(1, sleepBins);
    sleepIndex = find(conv(nremLogical, targetTime) >= sleepBins) - (sleepBins - 1);

    if isempty(sleepIndex)
        % Skip file
    else
        sleepCriteria = (0:(sleepBins - 1));
        fixedSleepIndex = unique(sleepIndex + sleepCriteria);

        for indexCount = 1:length(fixedSleepIndex)
            for dn = 1:length(dataTypes)
                dataType = char(dataTypes(dn));
                if strcmp(dataType,'EMG') == true
                    subDataTypes = {'emg','emgSignal'};
                elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                    subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                elseif strcmp(dataType,'Pupil') == true
                    subDataTypes = {'zDiameter'};
                else
                    subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                end
                for sn = 1:length(subDataTypes)
                    subType  = char(subDataTypes(sn));
                    PData.(dataType).(subType){indexCount, 1} = ProcData.sleep.parameters.(dataType).(subType){fixedSleepIndex(indexCount), 1}; %#ok<*AGROW>
                end
            end

            % existing
            WhiskerAcceleration{indexCount, 1} = ProcData.sleep.parameters.whiskerAcceleration{fixedSleepIndex(indexCount), 1};
            BinTimes{indexCount, 1} = 5*fixedSleepIndex(indexCount);

            % ========================= NEW: slice ProcData.data signals into matching 5-sec bins =========================
            binIdx = fixedSleepIndex(indexCount);

            % Determine samples per 5-sec bin using whiskerAcceleration bin vector length
            binSamp = size(WhiskerAcceleration{indexCount,1},2);
            if isempty(binSamp) || binSamp == 0
                binSamp = numel(WhiskerAcceleration{indexCount,1});
            end
            if isempty(binSamp) || binSamp == 0
                binSamp = 1;
            end

            % slice indices into continuous vectors under ProcData.data
            i1 = (binIdx - 1)*binSamp + 1;
            i2 = binIdx*binSamp;

            % whiskerAngle
            if isfield(ProcData.data,'whiskerAngle') && ~isempty(ProcData.data.whiskerAngle)
                wA = ProcData.data.whiskerAngle(:)';
                ii2 = min(i2, numel(wA));
                if i1 <= numel(wA)
                    seg = wA(i1:ii2);
                else
                    seg = [];
                end
            else
                seg = [];
            end
            if numel(seg) < binSamp
                seg(end+1:binSamp) = 0;
            elseif numel(seg) > binSamp
                seg = seg(1:binSamp);
            end
            WhiskerAngle{indexCount,1} = seg;

            % binWhiskerAngle (pad/truncate to binSamp)
            if isfield(ProcData.data,'binWhiskerAngle') && ~isempty(ProcData.data.binWhiskerAngle)
                bwA = ProcData.data.binWhiskerAngle(:)';
                ii2 = min(i2, numel(bwA));
                if i1 <= numel(bwA)
                    seg = bwA(i1:ii2);
                else
                    seg = [];
                end
            else
                seg = [];
            end
            if numel(seg) < binSamp
                seg(end+1:binSamp) = 0;
            elseif numel(seg) > binSamp
                seg = seg(1:binSamp);
            end
            BinWhiskerAngle{indexCount,1} = seg;

            % forceSensor
            if isfield(ProcData.data,'forceSensor') && ~isempty(ProcData.data.forceSensor)
                fS = ProcData.data.forceSensor(:)';
                ii2 = min(i2, numel(fS));
                if i1 <= numel(fS)
                    seg = fS(i1:ii2);
                else
                    seg = [];
                end
            else
                seg = [];
            end
            if numel(seg) < binSamp
                seg(end+1:binSamp) = 0;
            elseif numel(seg) > binSamp
                seg = seg(1:binSamp);
            end
            ForceSensor{indexCount,1} = seg;

            % binForceSensor (logical->double, pad/truncate to binSamp)
            if isfield(ProcData.data,'binForceSensor') && ~isempty(ProcData.data.binForceSensor)
                bfS = double(ProcData.data.binForceSensor(:)');
                ii2 = min(i2, numel(bfS));
                if i1 <= numel(bfS)
                    seg = bfS(i1:ii2);
                else
                    seg = [];
                end
            else
                seg = [];
            end
            if numel(seg) < binSamp
                seg(end+1:binSamp) = 0;
            elseif numel(seg) > binSamp
                seg = seg(1:binSamp);
            end
            BinForceSensor{indexCount,1} = seg;
            % ============================================================================================================
        end

        indexBreaks = find(fixedSleepIndex(2:end) - fixedSleepIndex(1:end - 1) > 1);

        if isempty(indexBreaks)
            % filtered signal bands
            for dn = 1:length(dataTypes)
                dataType = char(dataTypes(dn));
                if strcmp(dataType,'EMG') == true
                    subDataTypes = {'emg','emgSignal'};
                elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                    subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                elseif strcmp(dataType,'Pupil') == true
                    subDataTypes = {'zDiameter'};
                else
                    subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                end
                for sn = 1:length(subDataTypes)
                    subType  = char(subDataTypes(sn));
                    matData.(dataType).(subType) = cell2mat(PData.(dataType).(subType));
                    arrayData.(dataType).(subType) = reshape(matData.(dataType).(subType)', [1, size(matData.(dataType).(subType), 2)*size(matData.(dataType).(subType), 1)]);
                    cellData.(dataType).(subType) = {arrayData.(dataType).(subType)};
                end
            end

            % whisker acceleration (existing padding)
            for x = 1:length(WhiskerAcceleration)
                targetPoints = size(WhiskerAcceleration{1, 1}, 2);
                if size(WhiskerAcceleration{x, 1}, 2) ~= targetPoints
                    maxLength = size(WhiskerAcceleration{x, 1}, 2);
                    difference = targetPoints - size(WhiskerAcceleration{x, 1}, 2);
                    for y = 1:difference
                        WhiskerAcceleration{x, 1}(maxLength + y) = 0;
                    end
                end
            end

            % NEW: pad these too so cell2mat is safe
            for x = 1:length(WhiskerAngle)
                targetPoints = size(WhiskerAngle{1, 1}, 2);
                if size(WhiskerAngle{x, 1}, 2) ~= targetPoints
                    maxLength = size(WhiskerAngle{x, 1}, 2);
                    difference = targetPoints - size(WhiskerAngle{x, 1}, 2);
                    for y = 1:difference
                        WhiskerAngle{x, 1}(maxLength + y) = 0;
                    end
                end
            end
            for x = 1:length(BinWhiskerAngle)
                targetPoints = size(BinWhiskerAngle{1, 1}, 2);
                if size(BinWhiskerAngle{x, 1}, 2) ~= targetPoints
                    maxLength = size(BinWhiskerAngle{x, 1}, 2);
                    difference = targetPoints - size(BinWhiskerAngle{x, 1}, 2);
                    for y = 1:difference
                        BinWhiskerAngle{x, 1}(maxLength + y) = 0;
                    end
                end
            end
            for x = 1:length(ForceSensor)
                targetPoints = size(ForceSensor{1, 1}, 2);
                if size(ForceSensor{x, 1}, 2) ~= targetPoints
                    maxLength = size(ForceSensor{x, 1}, 2);
                    difference = targetPoints - size(ForceSensor{x, 1}, 2);
                    for y = 1:difference
                        ForceSensor{x, 1}(maxLength + y) = 0;
                    end
                end
            end
            for x = 1:length(BinForceSensor)
                targetPoints = size(BinForceSensor{1, 1}, 2);
                if size(BinForceSensor{x, 1}, 2) ~= targetPoints
                    maxLength = size(BinForceSensor{x, 1}, 2);
                    difference = targetPoints - size(BinForceSensor{x, 1}, 2);
                    for y = 1:difference
                        BinForceSensor{x, 1}(maxLength + y) = 0;
                    end
                end
            end

            matWhiskerAcceleration = cell2mat(WhiskerAcceleration);
            arrayWhiskerAcceleration = reshape(matWhiskerAcceleration', [1, size(matWhiskerAcceleration, 2)*size(matWhiskerAcceleration, 1)]);
            cellWhiskerAcceleration = {arrayWhiskerAcceleration};

            % NEW: build concatenated vectors for added streams
            matWhiskerAngle = cell2mat(WhiskerAngle);
            arrayWhiskerAngle = reshape(matWhiskerAngle', [1, size(matWhiskerAngle, 2)*size(matWhiskerAngle, 1)]);
            cellWhiskerAngle = {arrayWhiskerAngle};

            matBinWhiskerAngle = cell2mat(BinWhiskerAngle);
            arrayBinWhiskerAngle = reshape(matBinWhiskerAngle', [1, size(matBinWhiskerAngle, 2)*size(matBinWhiskerAngle, 1)]);
            cellBinWhiskerAngle = {arrayBinWhiskerAngle};

            matForceSensor = cell2mat(ForceSensor);
            arrayForceSensor = reshape(matForceSensor', [1, size(matForceSensor, 2)*size(matForceSensor, 1)]);
            cellForceSensor = {arrayForceSensor};

            matBinForceSensor = cell2mat(BinForceSensor);
            arrayBinForceSensor = reshape(matBinForceSensor', [1, size(matBinForceSensor, 2)*size(matBinForceSensor, 1)]);
            cellBinForceSensor = {double(arrayBinForceSensor)};  % enforce double

            % bin times
            matBinTimes = cell2mat(BinTimes);
            arrayBinTimes = reshape(matBinTimes', [1, size(matBinTimes, 2)*size(matBinTimes, 1)]);
            cellBinTimes = {arrayBinTimes};

        else
            count = length(fixedSleepIndex);
            holdIndex = zeros(1, (length(indexBreaks) + 1));

            for indexCounter = 1:length(indexBreaks) + 1
                if indexCounter == 1
                    holdIndex(indexCounter) = indexBreaks(indexCounter);
                elseif indexCounter == length(indexBreaks) + 1
                    holdIndex(indexCounter) = count - indexBreaks(indexCounter - 1);
                else
                    holdIndex(indexCounter)= indexBreaks(indexCounter) - indexBreaks(indexCounter - 1);
                end
            end

            splitCounter = 1:length(PData.cortical_LH.deltaBandPower);
            convertedMat2Cell = mat2cell(splitCounter', holdIndex);

            for matCounter = 1:length(convertedMat2Cell)
                for dn = 1:length(dataTypes)
                    dataType = char(dataTypes(dn));
                    if strcmp(dataType,'EMG') == true
                        subDataTypes = {'emg','emgSignal'};
                    elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                        subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                    elseif strcmp(dataType,'Pupil') == true
                        subDataTypes = {'zDiameter'};
                    else
                        subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                    end
                    for sn = 1:length(subDataTypes)
                        subType  = char(subDataTypes(sn));
                        mat2CellData.(dataType).(subType){matCounter, 1} = PData.(dataType).(subType)(convertedMat2Cell{matCounter, 1});
                    end
                end

                mat2CellWhiskerAcceleration{matCounter, 1} = WhiskerAcceleration(convertedMat2Cell{matCounter, 1});
                mat2CellBinTimes{matCounter, 1} = BinTimes(convertedMat2Cell{matCounter, 1});

                % NEW: carry over these too
                mat2CellWhiskerAngle{matCounter, 1} = WhiskerAngle(convertedMat2Cell{matCounter, 1});
                mat2CellBinWhiskerAngle{matCounter, 1} = BinWhiskerAngle(convertedMat2Cell{matCounter, 1});
                mat2CellForceSensor{matCounter, 1} = ForceSensor(convertedMat2Cell{matCounter, 1});
                mat2CellBinForceSensor{matCounter, 1} = BinForceSensor(convertedMat2Cell{matCounter, 1});
            end

            for cellCounter = 1:length(mat2CellData.cortical_LH.deltaBandPower)
                for dn = 1:length(dataTypes)
                    dataType = char(dataTypes(dn));
                    if strcmp(dataType,'EMG') == true
                        subDataTypes = {'emg','emgSignal'};
                    elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                        subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                    elseif strcmp(dataType,'Pupil') == true
                        subDataTypes = {'zDiameter'};
                    else
                        subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                    end
                    for sn = 1:length(subDataTypes)
                        subType  = char(subDataTypes(sn));
                        matData.(dataType).(subType) = cell2mat(mat2CellData.(dataType).(subType){cellCounter, 1});
                        arrayData.(dataType).(subType) = reshape(matData.(dataType).(subType)', [1, size(matData.(dataType).(subType), 2)*size(matData.(dataType).(subType), 1)]);
                        cellData.(dataType).(subType){cellCounter, 1} = arrayData.(dataType).(subType);
                    end
                end

                % existing whiskerAcceleration padding per epoch
                for x = 1:size(mat2CellWhiskerAcceleration{cellCounter, 1}, 1)
                    targetPoints = size(mat2CellWhiskerAcceleration{cellCounter, 1}{1, 1}, 2);
                    if size(mat2CellWhiskerAcceleration{cellCounter, 1}{x, 1}, 2) ~= targetPoints
                        maxLength = size(mat2CellWhiskerAcceleration{cellCounter, 1}{x, 1}, 2);
                        difference = targetPoints - size(mat2CellWhiskerAcceleration{cellCounter, 1}{x, 1}, 2);
                        for y = 1:difference
                            mat2CellWhiskerAcceleration{cellCounter, 1}{x, 1}(maxLength + y) = 0;
                        end
                    end
                end
                matWhiskerAcceleration = cell2mat(mat2CellWhiskerAcceleration{cellCounter, 1});
                arrayWhiskerAcceleration = reshape(matWhiskerAcceleration', [1, size(matWhiskerAcceleration, 2)*size(matWhiskerAcceleration, 1)]);
                cellWhiskerAcceleration{cellCounter, 1} = arrayWhiskerAcceleration;

                % NEW: pad + concat whiskerAngle etc per epoch
                for x = 1:size(mat2CellWhiskerAngle{cellCounter, 1}, 1)
                    targetPoints = size(mat2CellWhiskerAngle{cellCounter, 1}{1, 1}, 2);
                    if size(mat2CellWhiskerAngle{cellCounter, 1}{x, 1}, 2) ~= targetPoints
                        maxLength = size(mat2CellWhiskerAngle{cellCounter, 1}{x, 1}, 2);
                        difference = targetPoints - size(mat2CellWhiskerAngle{cellCounter, 1}{x, 1}, 2);
                        for y = 1:difference
                            mat2CellWhiskerAngle{cellCounter, 1}{x, 1}(maxLength + y) = 0;
                        end
                    end
                end
                matWhiskerAngle = cell2mat(mat2CellWhiskerAngle{cellCounter, 1});
                arrayWhiskerAngle = reshape(matWhiskerAngle', [1, size(matWhiskerAngle, 2)*size(matWhiskerAngle, 1)]);
                cellWhiskerAngle{cellCounter, 1} = arrayWhiskerAngle;

                for x = 1:size(mat2CellBinWhiskerAngle{cellCounter, 1}, 1)
                    targetPoints = size(mat2CellBinWhiskerAngle{cellCounter, 1}{1, 1}, 2);
                    if size(mat2CellBinWhiskerAngle{cellCounter, 1}{x, 1}, 2) ~= targetPoints
                        maxLength = size(mat2CellBinWhiskerAngle{cellCounter, 1}{x, 1}, 2);
                        difference = targetPoints - size(mat2CellBinWhiskerAngle{cellCounter, 1}{x, 1}, 2);
                        for y = 1:difference
                            mat2CellBinWhiskerAngle{cellCounter, 1}{x, 1}(maxLength + y) = 0;
                        end
                    end
                end
                matBinWhiskerAngle = cell2mat(mat2CellBinWhiskerAngle{cellCounter, 1});
                arrayBinWhiskerAngle = reshape(matBinWhiskerAngle', [1, size(matBinWhiskerAngle, 2)*size(matBinWhiskerAngle, 1)]);
                cellBinWhiskerAngle{cellCounter, 1} = arrayBinWhiskerAngle;

                for x = 1:size(mat2CellForceSensor{cellCounter, 1}, 1)
                    targetPoints = size(mat2CellForceSensor{cellCounter, 1}{1, 1}, 2);
                    if size(mat2CellForceSensor{cellCounter, 1}{x, 1}, 2) ~= targetPoints
                        maxLength = size(mat2CellForceSensor{cellCounter, 1}{x, 1}, 2);
                        difference = targetPoints - size(mat2CellForceSensor{cellCounter, 1}{x, 1}, 2);
                        for y = 1:difference
                            mat2CellForceSensor{cellCounter, 1}{x, 1}(maxLength + y) = 0;
                        end
                    end
                end
                matForceSensor = cell2mat(mat2CellForceSensor{cellCounter, 1});
                arrayForceSensor = reshape(matForceSensor', [1, size(matForceSensor, 2)*size(matForceSensor, 1)]);
                cellForceSensor{cellCounter, 1} = arrayForceSensor;

                for x = 1:size(mat2CellBinForceSensor{cellCounter, 1}, 1)
                    targetPoints = size(mat2CellBinForceSensor{cellCounter, 1}{1, 1}, 2);
                    if size(mat2CellBinForceSensor{cellCounter, 1}{x, 1}, 2) ~= targetPoints
                        maxLength = size(mat2CellBinForceSensor{cellCounter, 1}{x, 1}, 2);
                        difference = targetPoints - size(mat2CellBinForceSensor{cellCounter, 1}{x, 1}, 2);
                        for y = 1:difference
                            mat2CellBinForceSensor{cellCounter, 1}{x, 1}(maxLength + y) = 0;
                        end
                    end
                end
                matBinForceSensor = cell2mat(mat2CellBinForceSensor{cellCounter, 1});
                arrayBinForceSensor = reshape(matBinForceSensor', [1, size(matBinForceSensor, 2)*size(matBinForceSensor, 1)]);
                cellBinForceSensor{cellCounter, 1} = double(arrayBinForceSensor);  % enforce double

                % bin times per epoch
                matBinTimes = cell2mat(mat2CellBinTimes{cellCounter, 1});
                arrayBinTimes = reshape(matBinTimes', [1, size(matBinTimes, 2)*size(matBinTimes, 1)]);
                cellBinTimes{cellCounter, 1} = arrayBinTimes;
            end
        end

        %% BLOCK PURPOSE: Save the data in the SleepEventData struct (NREM)
        if isfield(SleepData,(modelName)) == false
            for cellLength = 1:size(cellData.cortical_LH.deltaBandPower, 2)
                for dn = 1:length(dataTypes)
                    dataType = char(dataTypes(dn));
                    if strcmp(dataType,'EMG') == true
                        subDataTypes = {'emg','emgSignal'};
                    elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                        subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                    elseif strcmp(dataType,'Pupil') == true
                        subDataTypes = {'zDiameter'};
                    else
                        subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                    end
                    for sn = 1:length(subDataTypes)
                        subType  = char(subDataTypes(sn));
                        SleepData.(modelName).NREM.data.(dataType).(subType){cellLength, 1} = cellData.(dataType).(subType){1, 1};
                    end
                end

                SleepData.(modelName).NREM.data.WhiskerAcceleration{cellLength, 1} = cellWhiskerAcceleration{1, 1};
                SleepData.(modelName).NREM.data.WhiskerAngle{cellLength, 1} = cellWhiskerAngle{1, 1};
                SleepData.(modelName).NREM.data.BinWhiskerAngle{cellLength, 1} = cellBinWhiskerAngle{1, 1};
                SleepData.(modelName).NREM.data.ForceSensor{cellLength, 1} = cellForceSensor{1, 1};
                SleepData.(modelName).NREM.data.BinForceSensor{cellLength, 1} = double(cellBinForceSensor{1, 1});

                SleepData.(modelName).NREM.FileIDs{cellLength, 1} = fileID;
                SleepData.(modelName).NREM.BinTimes{cellLength, 1} = cellBinTimes{1, 1};
            end
        else
            for cellLength = 1:size(cellData.cortical_LH.deltaBandPower, 1)
                for dn = 1:length(dataTypes)
                    dataType = char(dataTypes(dn));
                    if strcmp(dataType,'EMG') == true
                        subDataTypes = {'emg','emgSignal'};
                    elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                        subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                    elseif strcmp(dataType,'Pupil') == true
                        subDataTypes = {'zDiameter'};
                    else
                        subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                    end
                    for sn = 1:length(subDataTypes)
                        subType  = char(subDataTypes(sn));
                        SleepData.(modelName).NREM.data.(dataType).(subType){size(SleepData.(modelName).NREM.data.(dataType).(subType), 1) + 1, 1} = cellData.(dataType).(subType){cellLength, 1};
                    end
                end

                SleepData.(modelName).NREM.data.WhiskerAcceleration{size(SleepData.(modelName).NREM.data.WhiskerAcceleration, 1) + 1, 1} = cellWhiskerAcceleration{cellLength, 1};
                SleepData.(modelName).NREM.data.WhiskerAngle{size(SleepData.(modelName).NREM.data.WhiskerAngle, 1) + 1, 1} = cellWhiskerAngle{cellLength, 1};
                SleepData.(modelName).NREM.data.BinWhiskerAngle{size(SleepData.(modelName).NREM.data.BinWhiskerAngle, 1) + 1, 1} = cellBinWhiskerAngle{cellLength, 1};
                SleepData.(modelName).NREM.data.ForceSensor{size(SleepData.(modelName).NREM.data.ForceSensor, 1) + 1, 1} = cellForceSensor{cellLength, 1};
                SleepData.(modelName).NREM.data.BinForceSensor{size(SleepData.(modelName).NREM.data.BinForceSensor, 1) + 1, 1} = double(cellBinForceSensor{cellLength, 1});

                SleepData.(modelName).NREM.FileIDs{size(SleepData.(modelName).NREM.FileIDs, 1) + 1, 1} = fileID;
                SleepData.(modelName).NREM.BinTimes{size(SleepData.(modelName).NREM.BinTimes, 1) + 1, 1} = cellBinTimes{cellLength, 1};
            end
        end
    end

    disp(['Adding NREM sleeping epochs from ProcData file ' num2str(a) ' of ' num2str(size(procDataFileIDs, 1)) '...']); disp(' ')
end

%% clear variables
clear -regexp cell^ mat^ mat2cell^ array^

%% BLOCK PURPOSE: Create sleep scored data structure (REM)
sleepBins = REMsleepTime/5;
for a = 1:size(procDataFileIDs, 1)
    procDataFileID = procDataFileIDs(a, :);
    load(procDataFileID);
    [~,~,fileID] = GetFileInfo_FP(procDataFileID);

    clear -regexp ^PData ^LH_ ^RH_ ^cell ^mat2Cell ^mat;
    clear WhiskerAcceleration BinTimes WhiskerAngle BinWhiskerAngle ForceSensor BinForceSensor

    remLogical = ProcData.sleep.logicals.(modelName).remLogical;
    targetTime = ones(1, sleepBins);
    sleepIndex = find(conv(remLogical, targetTime) >= sleepBins) - (sleepBins - 1);

    if isempty(sleepIndex)
        % Skip file
    else
        sleepCriteria = (0:(sleepBins - 1));
        fixedSleepIndex = unique(sleepIndex + sleepCriteria);

        for indexCount = 1:length(fixedSleepIndex)
            for dn = 1:length(dataTypes)
                dataType = char(dataTypes(dn));
                if strcmp(dataType,'EMG') == true
                    subDataTypes = {'emg','emgSignal'};
                elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                    subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                elseif strcmp(dataType,'Pupil') == true
                    subDataTypes = {'zDiameter'};
                else
                    subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                end
                for sn = 1:length(subDataTypes)
                    subType  = char(subDataTypes(sn));
                    PData.(dataType).(subType){indexCount, 1} = ProcData.sleep.parameters.(dataType).(subType){fixedSleepIndex(indexCount), 1}; %#ok<*AGROW>
                end
            end

            WhiskerAcceleration{indexCount, 1} = ProcData.sleep.parameters.whiskerAcceleration{fixedSleepIndex(indexCount), 1};
            BinTimes{indexCount, 1} = 5*fixedSleepIndex(indexCount);

            % ========================= NEW: slice ProcData.data signals into matching 5-sec bins =========================
            binIdx = fixedSleepIndex(indexCount);
            binSamp = size(WhiskerAcceleration{indexCount,1},2);
            if isempty(binSamp) || binSamp == 0
                binSamp = numel(WhiskerAcceleration{indexCount,1});
            end
            if isempty(binSamp) || binSamp == 0
                binSamp = 1;
            end
            i1 = (binIdx - 1)*binSamp + 1;
            i2 = binIdx*binSamp;

            if isfield(ProcData.data,'whiskerAngle') && ~isempty(ProcData.data.whiskerAngle)
                wA = ProcData.data.whiskerAngle(:)';
                ii2 = min(i2, numel(wA));
                if i1 <= numel(wA), seg = wA(i1:ii2); else, seg = []; end
            else
                seg = [];
            end
            if numel(seg) < binSamp, seg(end+1:binSamp) = 0; elseif numel(seg) > binSamp, seg = seg(1:binSamp); end
            WhiskerAngle{indexCount,1} = seg;

            if isfield(ProcData.data,'binWhiskerAngle') && ~isempty(ProcData.data.binWhiskerAngle)
                bwA = ProcData.data.binWhiskerAngle(:)';
                ii2 = min(i2, numel(bwA));
                if i1 <= numel(bwA), seg = bwA(i1:ii2); else, seg = []; end
            else
                seg = [];
            end
            if numel(seg) < binSamp, seg(end+1:binSamp) = 0; elseif numel(seg) > binSamp, seg = seg(1:binSamp); end
            BinWhiskerAngle{indexCount,1} = seg;

            if isfield(ProcData.data,'forceSensor') && ~isempty(ProcData.data.forceSensor)
                fS = ProcData.data.forceSensor(:)';
                ii2 = min(i2, numel(fS));
                if i1 <= numel(fS), seg = fS(i1:ii2); else, seg = []; end
            else
                seg = [];
            end
            if numel(seg) < binSamp, seg(end+1:binSamp) = 0; elseif numel(seg) > binSamp, seg = seg(1:binSamp); end
            ForceSensor{indexCount,1} = seg;

            if isfield(ProcData.data,'binForceSensor') && ~isempty(ProcData.data.binForceSensor)
                bfS = double(ProcData.data.binForceSensor(:)');
                ii2 = min(i2, numel(bfS));
                if i1 <= numel(bfS), seg = bfS(i1:ii2); else, seg = []; end
            else
                seg = [];
            end
            if numel(seg) < binSamp, seg(end+1:binSamp) = 0; elseif numel(seg) > binSamp, seg = seg(1:binSamp); end
            BinForceSensor{indexCount,1} = seg;
            % ============================================================================================================
        end

        indexBreaks = find(fixedSleepIndex(2:end) - fixedSleepIndex(1:end - 1) > 1);

        if isempty(indexBreaks)
            for dn = 1:length(dataTypes)
                dataType = char(dataTypes(dn));
                if strcmp(dataType,'EMG') == true
                    subDataTypes = {'emg','emgSignal'};
                elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                    subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                elseif strcmp(dataType,'Pupil') == true
                    subDataTypes = {'zDiameter'};
                else
                    subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                end
                for sn = 1:length(subDataTypes)
                    subType  = char(subDataTypes(sn));
                    matData.(dataType).(subType) = cell2mat(PData.(dataType).(subType));
                    arrayData.(dataType).(subType) = reshape(matData.(dataType).(subType)', [1, size(matData.(dataType).(subType), 2)*size(matData.(dataType).(subType), 1)]);
                    cellData.(dataType).(subType) = {arrayData.(dataType).(subType)};
                end
            end

            for x = 1:length(WhiskerAcceleration)
                targetPoints = size(WhiskerAcceleration{1, 1}, 2);
                if size(WhiskerAcceleration{x, 1}, 2) ~= targetPoints
                    maxLength = size(WhiskerAcceleration{x, 1}, 2);
                    difference = targetPoints - size(WhiskerAcceleration{x, 1}, 2);
                    for y = 1:difference
                        WhiskerAcceleration{x, 1}(maxLength + y) = 0;
                    end
                end
            end

            for x = 1:length(WhiskerAngle)
                targetPoints = size(WhiskerAngle{1, 1}, 2);
                if size(WhiskerAngle{x, 1}, 2) ~= targetPoints
                    maxLength = size(WhiskerAngle{x, 1}, 2);
                    difference = targetPoints - size(WhiskerAngle{x, 1}, 2);
                    for y = 1:difference
                        WhiskerAngle{x, 1}(maxLength + y) = 0;
                    end
                end
            end
            for x = 1:length(BinWhiskerAngle)
                targetPoints = size(BinWhiskerAngle{1, 1}, 2);
                if size(BinWhiskerAngle{x, 1}, 2) ~= targetPoints
                    maxLength = size(BinWhiskerAngle{x, 1}, 2);
                    difference = targetPoints - size(BinWhiskerAngle{x, 1}, 2);
                    for y = 1:difference
                        BinWhiskerAngle{x, 1}(maxLength + y) = 0;
                    end
                end
            end
            for x = 1:length(ForceSensor)
                targetPoints = size(ForceSensor{1, 1}, 2);
                if size(ForceSensor{x, 1}, 2) ~= targetPoints
                    maxLength = size(ForceSensor{x, 1}, 2);
                    difference = targetPoints - size(ForceSensor{x, 1}, 2);
                    for y = 1:difference
                        ForceSensor{x, 1}(maxLength + y) = 0;
                    end
                end
            end
            for x = 1:length(BinForceSensor)
                targetPoints = size(BinForceSensor{1, 1}, 2);
                if size(BinForceSensor{x, 1}, 2) ~= targetPoints
                    maxLength = size(BinForceSensor{x, 1}, 2);
                    difference = targetPoints - size(BinForceSensor{x, 1}, 2);
                    for y = 1:difference
                        BinForceSensor{x, 1}(maxLength + y) = 0;
                    end
                end
            end

            matWhiskerAcceleration = cell2mat(WhiskerAcceleration);
            arrayWhiskerAcceleration = reshape(matWhiskerAcceleration', [1, size(matWhiskerAcceleration, 2)*size(matWhiskerAcceleration, 1)]);
            cellWhiskerAcceleration = {arrayWhiskerAcceleration};

            matWhiskerAngle = cell2mat(WhiskerAngle);
            arrayWhiskerAngle = reshape(matWhiskerAngle', [1, size(matWhiskerAngle, 2)*size(matWhiskerAngle, 1)]);
            cellWhiskerAngle = {arrayWhiskerAngle};

            matBinWhiskerAngle = cell2mat(BinWhiskerAngle);
            arrayBinWhiskerAngle = reshape(matBinWhiskerAngle', [1, size(matBinWhiskerAngle, 2)*size(matBinWhiskerAngle, 1)]);
            cellBinWhiskerAngle = {arrayBinWhiskerAngle};

            matForceSensor = cell2mat(ForceSensor);
            arrayForceSensor = reshape(matForceSensor', [1, size(matForceSensor, 2)*size(matForceSensor, 1)]);
            cellForceSensor = {arrayForceSensor};

            matBinForceSensor = cell2mat(BinForceSensor);
            arrayBinForceSensor = reshape(matBinForceSensor', [1, size(matBinForceSensor, 2)*size(matBinForceSensor, 1)]);
            cellBinForceSensor = {double(arrayBinForceSensor)};

            matBinTimes = cell2mat(BinTimes);
            arrayBinTimes = reshape(matBinTimes', [1, size(matBinTimes, 2)*size(matBinTimes, 1)]);
            cellBinTimes = {arrayBinTimes};

        else
            count = length(fixedSleepIndex);
            holdIndex = zeros(1, (length(indexBreaks) + 1));

            for indexCounter = 1:length(indexBreaks) + 1
                if indexCounter == 1
                    holdIndex(indexCounter) = indexBreaks(indexCounter);
                elseif indexCounter == length(indexBreaks) + 1
                    holdIndex(indexCounter) = count - indexBreaks(indexCounter - 1);
                else
                    holdIndex(indexCounter)= indexBreaks(indexCounter) - indexBreaks(indexCounter - 1);
                end
            end

            splitCounter = 1:length(PData.cortical_LH.deltaBandPower);
            convertedMat2Cell = mat2cell(splitCounter', holdIndex);

            for matCounter = 1:length(convertedMat2Cell)
                for dn = 1:length(dataTypes)
                    dataType = char(dataTypes(dn));
                    if strcmp(dataType,'EMG') == true
                        subDataTypes = {'emg','emgSignal'};
                    elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                        subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                    elseif strcmp(dataType,'Pupil') == true
                        subDataTypes = {'zDiameter'};
                    else
                        subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                    end
                    for sn = 1:length(subDataTypes)
                        subType  = char(subDataTypes(sn));
                        mat2CellData.(dataType).(subType){matCounter, 1} = PData.(dataType).(subType)(convertedMat2Cell{matCounter, 1});
                    end
                end
                mat2CellWhiskerAcceleration{matCounter, 1} = WhiskerAcceleration(convertedMat2Cell{matCounter, 1});
                mat2CellBinTimes{matCounter, 1} = BinTimes(convertedMat2Cell{matCounter, 1});

                mat2CellWhiskerAngle{matCounter, 1} = WhiskerAngle(convertedMat2Cell{matCounter, 1});
                mat2CellBinWhiskerAngle{matCounter, 1} = BinWhiskerAngle(convertedMat2Cell{matCounter, 1});
                mat2CellForceSensor{matCounter, 1} = ForceSensor(convertedMat2Cell{matCounter, 1});
                mat2CellBinForceSensor{matCounter, 1} = BinForceSensor(convertedMat2Cell{matCounter, 1});
            end

            for cellCounter = 1:length(mat2CellData.cortical_LH.deltaBandPower)
                for dn = 1:length(dataTypes)
                    dataType = char(dataTypes(dn));
                    if strcmp(dataType,'EMG') == true
                        subDataTypes = {'emg','emgSignal'};
                    elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                        subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                    elseif strcmp(dataType,'Pupil') == true
                        subDataTypes = {'zDiameter'};
                    else
                        subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                    end
                    for sn = 1:length(subDataTypes)
                        subType  = char(subDataTypes(sn));
                        matData.(dataType).(subType) = cell2mat(mat2CellData.(dataType).(subType){cellCounter, 1});
                        arrayData.(dataType).(subType) = reshape(matData.(dataType).(subType)', [1, size(matData.(dataType).(subType), 2)*size(matData.(dataType).(subType), 1)]);
                        cellData.(dataType).(subType){cellCounter, 1} = arrayData.(dataType).(subType);
                    end
                end

                for x = 1:size(mat2CellWhiskerAcceleration{cellCounter, 1}, 1)
                    targetPoints = size(mat2CellWhiskerAcceleration{cellCounter, 1}{1, 1}, 2);
                    if size(mat2CellWhiskerAcceleration{cellCounter, 1}{x, 1}, 2) ~= targetPoints
                        maxLength = size(mat2CellWhiskerAcceleration{cellCounter, 1}{x, 1}, 2);
                        difference = targetPoints - size(mat2CellWhiskerAcceleration{cellCounter, 1}{x, 1}, 2);
                        for y = 1:difference
                            mat2CellWhiskerAcceleration{cellCounter, 1}{x, 1}(maxLength + y) = 0;
                        end
                    end
                end
                matWhiskerAcceleration = cell2mat(mat2CellWhiskerAcceleration{cellCounter, 1});
                arrayWhiskerAcceleration = reshape(matWhiskerAcceleration', [1, size(matWhiskerAcceleration, 2)*size(matWhiskerAcceleration, 1)]);
                cellWhiskerAcceleration{cellCounter, 1} = arrayWhiskerAcceleration;

                for x = 1:size(mat2CellWhiskerAngle{cellCounter, 1}, 1)
                    targetPoints = size(mat2CellWhiskerAngle{cellCounter, 1}{1, 1}, 2);
                    if size(mat2CellWhiskerAngle{cellCounter, 1}{x, 1}, 2) ~= targetPoints
                        maxLength = size(mat2CellWhiskerAngle{cellCounter, 1}{x, 1}, 2);
                        difference = targetPoints - size(mat2CellWhiskerAngle{cellCounter, 1}{x, 1}, 2);
                        for y = 1:difference
                            mat2CellWhiskerAngle{cellCounter, 1}{x, 1}(maxLength + y) = 0;
                        end
                    end
                end
                matWhiskerAngle = cell2mat(mat2CellWhiskerAngle{cellCounter, 1});
                arrayWhiskerAngle = reshape(matWhiskerAngle', [1, size(matWhiskerAngle, 2)*size(matWhiskerAngle, 1)]);
                cellWhiskerAngle{cellCounter, 1} = arrayWhiskerAngle;

                for x = 1:size(mat2CellBinWhiskerAngle{cellCounter, 1}, 1)
                    targetPoints = size(mat2CellBinWhiskerAngle{cellCounter, 1}{1, 1}, 2);
                    if size(mat2CellBinWhiskerAngle{cellCounter, 1}{x, 1}, 2) ~= targetPoints
                        maxLength = size(mat2CellBinWhiskerAngle{cellCounter, 1}{x, 1}, 2);
                        difference = targetPoints - size(mat2CellBinWhiskerAngle{cellCounter, 1}{x, 1}, 2);
                        for y = 1:difference
                            mat2CellBinWhiskerAngle{cellCounter, 1}{x, 1}(maxLength + y) = 0;
                        end
                    end
                end
                matBinWhiskerAngle = cell2mat(mat2CellBinWhiskerAngle{cellCounter, 1});
                arrayBinWhiskerAngle = reshape(matBinWhiskerAngle', [1, size(matBinWhiskerAngle, 2)*size(matBinWhiskerAngle, 1)]);
                cellBinWhiskerAngle{cellCounter, 1} = arrayBinWhiskerAngle;

                for x = 1:size(mat2CellForceSensor{cellCounter, 1}, 1)
                    targetPoints = size(mat2CellForceSensor{cellCounter, 1}{1, 1}, 2);
                    if size(mat2CellForceSensor{cellCounter, 1}{x, 1}, 2) ~= targetPoints
                        maxLength = size(mat2CellForceSensor{cellCounter, 1}{x, 1}, 2);
                        difference = targetPoints - size(mat2CellForceSensor{cellCounter, 1}{x, 1}, 2);
                        for y = 1:difference
                            mat2CellForceSensor{cellCounter, 1}{x, 1}(maxLength + y) = 0;
                        end
                    end
                end
                matForceSensor = cell2mat(mat2CellForceSensor{cellCounter, 1});
                arrayForceSensor = reshape(matForceSensor', [1, size(matForceSensor, 2)*size(matForceSensor, 1)]);
                cellForceSensor{cellCounter, 1} = arrayForceSensor;

                for x = 1:size(mat2CellBinForceSensor{cellCounter, 1}, 1)
                    targetPoints = size(mat2CellBinForceSensor{cellCounter, 1}{1, 1}, 2);
                    if size(mat2CellBinForceSensor{cellCounter, 1}{x, 1}, 2) ~= targetPoints
                        maxLength = size(mat2CellBinForceSensor{cellCounter, 1}{x, 1}, 2);
                        difference = targetPoints - size(mat2CellBinForceSensor{cellCounter, 1}{x, 1}, 2);
                        for y = 1:difference
                            mat2CellBinForceSensor{cellCounter, 1}{x, 1}(maxLength + y) = 0;
                        end
                    end
                end
                matBinForceSensor = cell2mat(mat2CellBinForceSensor{cellCounter, 1});
                arrayBinForceSensor = reshape(matBinForceSensor', [1, size(matBinForceSensor, 2)*size(matBinForceSensor, 1)]);
                cellBinForceSensor{cellCounter, 1} = double(arrayBinForceSensor);

                matBinTimes = cell2mat(mat2CellBinTimes{cellCounter, 1});
                arrayBinTimes = reshape(matBinTimes', [1, size(matBinTimes, 2)*size(matBinTimes, 1)]);
                cellBinTimes{cellCounter, 1} = arrayBinTimes;
            end
        end

        %% BLOCK PURPOSE: Save the data in the SleepEventData struct (REM)
        if isfield(SleepData.(modelName),'REM') == false
            for cellLength = 1:size(cellData.cortical_LH.deltaBandPower, 2)
                for dn = 1:length(dataTypes)
                    dataType = char(dataTypes(dn));
                    if strcmp(dataType,'EMG') == true
                        subDataTypes = {'emg','emgSignal'};
                    elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                        subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                    elseif strcmp(dataType,'Pupil') == true
                        subDataTypes = {'zDiameter'};
                    else
                        subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                    end
                    for sn = 1:length(subDataTypes)
                        subType  = char(subDataTypes(sn));
                        SleepData.(modelName).REM.data.(dataType).(subType){cellLength, 1} = cellData.(dataType).(subType){1, 1};
                    end
                end

                SleepData.(modelName).REM.data.WhiskerAcceleration{cellLength, 1} = cellWhiskerAcceleration{1, 1};
                SleepData.(modelName).REM.data.WhiskerAngle{cellLength, 1} = cellWhiskerAngle{1, 1};
                SleepData.(modelName).REM.data.BinWhiskerAngle{cellLength, 1} = cellBinWhiskerAngle{1, 1};
                SleepData.(modelName).REM.data.ForceSensor{cellLength, 1} = cellForceSensor{1, 1};
                SleepData.(modelName).REM.data.BinForceSensor{cellLength, 1} = double(cellBinForceSensor{1, 1});

                SleepData.(modelName).REM.FileIDs{cellLength, 1} = fileID;
                SleepData.(modelName).REM.BinTimes{cellLength, 1} = cellBinTimes{1, 1};
            end
        else
            for cellLength = 1:size(cellData.cortical_LH.deltaBandPower, 1)
                for dn = 1:length(dataTypes)
                    dataType = char(dataTypes(dn));
                    if strcmp(dataType,'EMG') == true
                        subDataTypes = {'emg','emgSignal'};
                    elseif strcmp(dataType,'CBV') == true || strcmp(dataType,'GFP') == true || strcmp(dataType,'Isos') == true
                        subDataTypes = {'Z_ACh','Z_NE','P_ACh','P_NE','P_ACh_E','P_NE_E'};
                    elseif strcmp(dataType,'Pupil') == true
                        subDataTypes = {'zDiameter'};
                    else
                        subDataTypes = {'deltaBandPower','thetaBandPower','alphaBandPower','betaBandPower','gammaBandPower','corticalPower'};
                    end
                    for sn = 1:length(subDataTypes)
                        subType  = char(subDataTypes(sn));
                        SleepData.(modelName).REM.data.(dataType).(subType){size(SleepData.(modelName).REM.data.(dataType).(subType), 1) + 1, 1} = cellData.(dataType).(subType){cellLength, 1};
                    end
                end

                SleepData.(modelName).REM.data.WhiskerAcceleration{size(SleepData.(modelName).REM.data.WhiskerAcceleration, 1) + 1, 1} = cellWhiskerAcceleration{cellLength, 1};
                SleepData.(modelName).REM.data.WhiskerAngle{size(SleepData.(modelName).REM.data.WhiskerAngle, 1) + 1, 1} = cellWhiskerAngle{cellLength, 1};
                SleepData.(modelName).REM.data.BinWhiskerAngle{size(SleepData.(modelName).REM.data.BinWhiskerAngle, 1) + 1, 1} = cellBinWhiskerAngle{cellLength, 1};
                SleepData.(modelName).REM.data.ForceSensor{size(SleepData.(modelName).REM.data.ForceSensor, 1) + 1, 1} = cellForceSensor{cellLength, 1};
                SleepData.(modelName).REM.data.BinForceSensor{size(SleepData.(modelName).REM.data.BinForceSensor, 1) + 1, 1} = double(cellBinForceSensor{cellLength, 1});

                SleepData.(modelName).REM.FileIDs{size(SleepData.(modelName).REM.FileIDs, 1) + 1, 1} = fileID;
                SleepData.(modelName).REM.BinTimes{size(SleepData.(modelName).REM.BinTimes, 1) + 1, 1} = cellBinTimes{cellLength, 1};
            end
        end
    end

    disp(['Adding REM sleeping epochs from ProcData file ' num2str(a) ' of ' num2str(size(procDataFileIDs, 1)) '...']); disp(' ')
end

disp([modelName ' model data added to SleepData structure.']); disp(' ')
cd(startingDirectory)

end
