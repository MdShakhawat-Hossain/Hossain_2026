function HourlyPSD = ComputeHourlyPowerSpectra_BaselinePharm(rootFolder, animalIDs, varargin)
% ComputeHourlyPowerSpectra_BaselinePharm
% -------------------------------------------------------------------------
% Compute PSDs for 4 signals from ProcData files and save per-file and
% per-hour results.
%
% Signals:
%   - CBV_P_ACh
%   - CBV_P_NE
%   - GFP_P_ACh
%   - GFP_P_NE
%
% Folder layout:
%   rootFolder\animalID\CombinedImaging\*_ProcData.mat
%
% Example:
%   rootFolder = 'H:\CaMKIIa_Pharmacology\Prazosin';
%   animalIDs = {'NEACh066'};
%   HourlyPSD = ComputeHourlyPowerSpectra_BaselinePharm(rootFolder, animalIDs);
% -------------------------------------------------------------------------

%% -------------------- parse inputs --------------------
p = inputParser;
addParameter(p,'Fs',30,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'fpass',[0 0.5],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'tapers',[9 17],@(x)isnumeric(x)&&numel(x)==2);
addParameter(p,'pad',1,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'smoothWin',7,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'saveName','HourlyPowerSpectra.mat',@(s)ischar(s)||isstring(s));
addParameter(p,'saveFigures',true,@islogical);
addParameter(p,'figFolder','HourlyPowerSpectrumFigures',@(s)ischar(s)||isstring(s));
parse(p,varargin{:});
opt = p.Results;

if ischar(animalIDs) || isstring(animalIDs)
    animalIDs = cellstr(string(animalIDs));
end

signalNames = {'CBV_P_ACh','CBV_P_NE','GFP_P_ACh','GFP_P_NE'};

%% -------------------- initialize output --------------------
HourlyPSD = struct();
HourlyPSD.meta.rootFolder = rootFolder;
HourlyPSD.meta.animalIDs = animalIDs;
HourlyPSD.meta.Fs = opt.Fs;
HourlyPSD.meta.fpass = opt.fpass;
HourlyPSD.meta.tapers = opt.tapers;
HourlyPSD.meta.pad = opt.pad;
HourlyPSD.meta.smoothWin = opt.smoothWin;
HourlyPSD.meta.created = datestr(now);
HourlyPSD.meta.signalNames = signalNames;

HourlyPSD.files = struct( ...
    'animalID',{}, ...
    'fileName',{}, ...
    'fileID',{}, ...
    'day',{}, ...
    'hour',{}, ...
    'dateTimeStr',{}, ...
    'signalName',{}, ...
    'x_used',{}, ...
    'Fs',{}, ...
    'f',{}, ...
    'S',{}, ...
    'S_smooth',{});

HourlyPSD.hourly = struct();

params = [];
params.tapers = opt.tapers;
params.pad = opt.pad;
params.Fs = opt.Fs;
params.fpass = opt.fpass;
params.trialave = 1;

entryIdx = 1;
f_ref = [];

%% -------------------- loop animals/files --------------------
for aa = 1:numel(animalIDs)
    animalID = animalIDs{aa};
    dataFolder = fullfile(rootFolder, animalID, 'CombinedImaging');

    if ~exist(dataFolder,'dir')
        warning('Missing folder: %s', dataFolder);
        continue
    end

    fileStruct = dir(fullfile(dataFolder,'*_ProcData.mat'));
    if isempty(fileStruct)
        warning('No *_ProcData.mat files found in %s', dataFolder);
        continue
    end

    for ff = 1:numel(fileStruct)
        fileName = fileStruct(ff).name;
        filePath = fullfile(dataFolder,fileName);

        tmp = load(filePath,'ProcData');
        if ~isfield(tmp,'ProcData') || isempty(tmp.ProcData)
            warning('Skipping %s: missing ProcData', fileName);
            continue
        end
        ProcData = tmp.ProcData;

        [animalID2, dayStr, timeStr, fileID, clockHourVal, dateTimeStr, absSec] = parseProcDataFileNameLocal(fileName); %#ok<ASGLU>
        if isempty(animalID2)
            animalID2 = animalID;
        end

        try
            Fs_local = getProcFsLocal(ProcData,opt.Fs);
        catch
            Fs_local = opt.Fs;
        end

        params.Fs = Fs_local;

        for ss = 1:numel(signalNames)
            signalName = signalNames{ss};

            x = getSignalFromProcDataLocal(ProcData, signalName);
            if isempty(x)
                warning('Skipping %s (%s): signal missing', fileName, signalName);
                continue
            end

            x = x(:);
            goodIdx = isfinite(x);
            x = x(goodIdx);

            if isempty(x) || numel(x) < Fs_local*10
                warning('Skipping %s (%s): trace too short or invalid', fileName, signalName);
                continue
            end

            x_used = detrend(x,'constant');

            [S,f] = mtspectrumc(x_used,params);
            S_smooth = smoothdata(S,'movmean',opt.smoothWin);

            if isempty(f_ref)
                f_ref = f;
            else
                if numel(f) ~= numel(f_ref) || any(abs(f - f_ref) > 1e-10)
                    warning('Skipping %s (%s): frequency axis mismatch', fileName, signalName);
                    continue
                end
            end

            HourlyPSD.files(entryIdx).animalID      = animalID;
            HourlyPSD.files(entryIdx).fileName      = fileName;
            HourlyPSD.files(entryIdx).fileID        = fileID;
            HourlyPSD.files(entryIdx).day           = dayStr;
            HourlyPSD.files(entryIdx).clockHour     = clockHourVal;
            HourlyPSD.files(entryIdx).absSec        = absSec;
            HourlyPSD.files(entryIdx).relHour       = NaN;
            HourlyPSD.files(entryIdx).dateTimeStr   = dateTimeStr;
            HourlyPSD.files(entryIdx).signalName    = signalName;
            HourlyPSD.files(entryIdx).x_used        = x_used;
            HourlyPSD.files(entryIdx).Fs            = Fs_local;
            HourlyPSD.files(entryIdx).f             = f;
            HourlyPSD.files(entryIdx).S             = S;
            HourlyPSD.files(entryIdx).S_smooth      = S_smooth;
            entryIdx = entryIdx + 1;
        end
    end
end

%% -------------------- assign relative hour within each day --------------------
if ~isempty(HourlyPSD.files)
    allDays = {HourlyPSD.files.day};
    uniqueDays = unique(allDays);

    for dd = 1:numel(uniqueDays)
        thisDay = uniqueDays{dd};
        dayMask = strcmp({HourlyPSD.files.day}, thisDay);

        dayAbsSec = [HourlyPSD.files(dayMask).absSec];
        if isempty(dayAbsSec) || all(~isfinite(dayAbsSec))
            continue
        end

        startSec = min(dayAbsSec(isfinite(dayAbsSec)));

        idxDay = find(dayMask);
        for ii = 1:numel(idxDay)
            idx = idxDay(ii);
            dtSec = HourlyPSD.files(idx).absSec - startSec;
            HourlyPSD.files(idx).relHour = floor(dtSec/3600) + 1;
        end
    end
end

%% -------------------- organize by signal/day/hour --------------------
for ss = 1:numel(signalNames)
    signalName = signalNames{ss};

    sigMask = strcmp({HourlyPSD.files.signalName}, signalName);
    sigEntries = HourlyPSD.files(sigMask);
    if isempty(sigEntries)
        continue
    end

    allDays = {sigEntries.day};
    uniqueDays = unique(allDays);

    HourlyPSD.hourly.(signalName).entries = struct( ...
        'animalID',{}, ...
        'day',{}, ...
        'hour',{}, ...
        'fileNames',{}, ...
        'f',{}, ...
        'S_all',{}, ...
        'S_smooth_all',{}, ...
        'meanS',{}, ...
        'meanS_smooth',{}, ...
        'nFiles',{});

    outIdx = 1;
    for dd = 1:numel(uniqueDays)
        thisDay = uniqueDays{dd};
        dayMask = strcmp({sigEntries.day}, thisDay);
        dayEntries = sigEntries(dayMask);

        if isempty(dayEntries)
            continue
        end

        allHours = [dayEntries.relHour];
        uniqueHours = unique(allHours(~isnan(allHours)));

        for hh = 1:numel(uniqueHours)
            thisHour = uniqueHours(hh);
            hourMask = [dayEntries.relHour] == thisHour;
            hourEntries = dayEntries(hourMask);

            if isempty(hourEntries)
                continue
            end

            Smat = [];
            SmatSmooth = [];
            fileNames = cell(numel(hourEntries),1);

            for kk = 1:numel(hourEntries)
                Smat(:,kk) = hourEntries(kk).S(:); %#ok<SAGROW>
                SmatSmooth(:,kk) = hourEntries(kk).S_smooth(:); %#ok<SAGROW>
                fileNames{kk,1} = hourEntries(kk).fileName;
            end

            HourlyPSD.hourly.(signalName).entries(outIdx).animalID      = hourEntries(1).animalID;
            HourlyPSD.hourly.(signalName).entries(outIdx).day           = thisDay;
            HourlyPSD.hourly.(signalName).entries(outIdx).relHour       = thisHour;
            HourlyPSD.hourly.(signalName).entries(outIdx).fileNames     = fileNames;
            HourlyPSD.hourly.(signalName).entries(outIdx).f             = hourEntries(1).f;
            HourlyPSD.hourly.(signalName).entries(outIdx).S_all         = Smat;
            HourlyPSD.hourly.(signalName).entries(outIdx).S_smooth_all  = SmatSmooth;
            HourlyPSD.hourly.(signalName).entries(outIdx).meanS         = mean(Smat,2,'omitnan');
            HourlyPSD.hourly.(signalName).entries(outIdx).meanS_smooth  = mean(SmatSmooth,2,'omitnan');
            HourlyPSD.hourly.(signalName).entries(outIdx).nFiles        = size(Smat,2);

            outIdx = outIdx + 1;
        end
    end
end

%% -------------------- save matlab file --------------------
save(fullfile(rootFolder,opt.saveName),'HourlyPSD','-v7.3');

%% -------------------- plot and save --------------------
if opt.saveFigures
    figRoot = fullfile(rootFolder,opt.figFolder);
    if exist(figRoot,'dir') ~= 7
        mkdir(figRoot);
    end

    for aa = 1:numel(animalIDs)
        animalID = animalIDs{aa};

        fig = figure('Color','w','WindowState','maximized');
        t = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');

        allHoursAnimal = [];
        for ss = 1:numel(signalNames)
            signalName = signalNames{ss};
            if isfield(HourlyPSD.hourly,signalName) && ~isempty(HourlyPSD.hourly.(signalName).entries)
                entries = HourlyPSD.hourly.(signalName).entries;
                keep = strcmp({entries.animalID},animalID);
                if any(keep)
                    allHoursAnimal = [allHoursAnimal, [entries(keep).relHour]]; %#ok<AGROW>
                end
            end
        end
        uniqueHoursAnimal = unique(allHoursAnimal(~isnan(allHoursAnimal)));
        cmap = lines(max(numel(uniqueHoursAnimal),1));

        for ss = 1:numel(signalNames)
            signalName = signalNames{ss};
            ax = nexttile(t,ss);
            hold(ax,'on');

            if isfield(HourlyPSD.hourly,signalName) && ~isempty(HourlyPSD.hourly.(signalName).entries)
                entries = HourlyPSD.hourly.(signalName).entries;
                keep = strcmp({entries.animalID},animalID);
                entries = entries(keep);

                for ee = 1:numel(entries)
                    hIdx = find(uniqueHoursAnimal == entries(ee).relHour,1,'first');
                    if isempty(hIdx)
                        colorNow = [0 0 0];
                    else
                        colorNow = cmap(hIdx,:);
                    end

                    plot(ax, entries(ee).f, entries(ee).meanS_smooth, ...
                        'Color', colorNow, 'LineWidth', 1);
                end
            end

            xlabel(ax,'Frequency (Hz)');
            ylabel(ax,'Power');
            title(ax,strrep(signalName,'_',' '),'Interpreter','none');
            xlim(ax,opt.fpass);
            set(ax,'YScale','log');
            axis(ax,'square');
            box(ax,'off');
            grid(ax,'on');
        end

        title(t,sprintf('%s | Hourly PSD',animalID),'Interpreter','none');

        lgdStrings = cell(1,numel(uniqueHoursAnimal));
        dummyLines = gobjects(1,numel(uniqueHoursAnimal));
        for hh = 1:numel(uniqueHoursAnimal)
            dummyLines(hh) = plot(nan,nan,'Color',cmap(hh,:),'LineWidth',1);
            lgdStrings{hh} = sprintf('RelHr %02d',uniqueHoursAnimal(hh));
        end
        if ~isempty(dummyLines)
            lgd = legend(dummyLines,lgdStrings,'Location','eastoutside');
            lgd.Interpreter = 'none';
        end

        baseName = sprintf('HourlyPSD_2x2_%s',animalID);
        savefig(fig, fullfile(figRoot,[baseName '.fig']));
        exportgraphics(fig, fullfile(figRoot,[baseName '.png']), 'Resolution', 300);
        exportgraphics(fig, fullfile(figRoot,[baseName '.pdf']), 'ContentType','vector');
        close(fig);
    end
end
end

%% =========================================================================
% Helper functions
% =========================================================================
function x = getSignalFromProcDataLocal(ProcData, signalName)
x = [];
switch signalName
    case 'CBV_P_ACh'
        if isfield(ProcData,'data') && isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_ACh')
            x = ProcData.data.CBV.P_ACh;
        end
    case 'CBV_P_NE'
        if isfield(ProcData,'data') && isfield(ProcData.data,'CBV') && isfield(ProcData.data.CBV,'P_NE')
            x = ProcData.data.CBV.P_NE;
        end
    case 'GFP_P_ACh'
        if isfield(ProcData,'data') && isfield(ProcData.data,'GFP') && isfield(ProcData.data.GFP,'P_ACh')
            x = ProcData.data.GFP.P_ACh;
        end
    case 'GFP_P_NE'
        if isfield(ProcData,'data') && isfield(ProcData.data,'GFP') && isfield(ProcData.data.GFP,'P_NE')
            x = ProcData.data.GFP.P_NE;
        end
end
end

function Fs = getProcFsLocal(ProcData, FsDefault)
Fs = FsDefault;
try
    if isfield(ProcData,'notes') && isfield(ProcData.notes,'dsFs') && ~isempty(ProcData.notes.dsFs)
        Fs = ProcData.notes.dsFs;
    end
catch
end
end

function [animalID, dayStr, timeStr, fileID, clockHourVal, dateTimeStr, absSec] = parseProcDataFileNameLocal(fileName)
animalID = '';
dayStr = '';
timeStr = '';
fileID = '';
clockHourVal = NaN;
dateTimeStr = '';
absSec = NaN;

[~, baseName, ~] = fileparts(fileName);

tok = regexp(baseName, '^(.*?)_(\d{6})_(\d{2})_(\d{2})_(\d{2})_ProcData$', 'tokens', 'once');
if ~isempty(tok)
    animalID = tok{1};
    dayStr   = tok{2};
    hh       = tok{3};
    mm       = tok{4};
    ss       = tok{5};

    timeStr  = [hh '_' mm '_' ss];
    fileID   = [dayStr '_' timeStr];
    clockHourVal = str2double(hh);
    dateTimeStr = [dayStr ' ' hh ':' mm ':' ss];

    absSec = str2double(hh)*3600 + str2double(mm)*60 + str2double(ss);
else
    fileID = baseName;
    dateTimeStr = baseName;
end
end