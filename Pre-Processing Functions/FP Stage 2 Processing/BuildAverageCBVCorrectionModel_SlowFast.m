function BuildAverageCBVCorrectionModel_SlowFast()
% BuildAverageCBVCorrectionModel_SlowFast (Percent-only)

% Run this function inside the folder containing
% individual CBVCorrectionParameters_SlowFast.mat files.
%
% It will:
%   - load all individual models
%   - average slow/fast slopes + intercepts
%   - enforce identical HemoParams (slowWinSec / slowMethod / useFast)
%   - save ONE file:
%       CBVCorrection_AverageModel_SlowFast.mat
%
% This file can be used directly with ApplyCBVCorrectionFactors_SlowFast.
clc; clear; close all
%% ================= USER OPTIONS =================
pattern = '*CBVCorrectionParameters_SlowFast*.mat';

aggregateMethod = 'weighted_mean';   % 'weighted_mean' | 'mean' | 'median'
weightField     = 'nFit_model';      % fallback handled automatically
minModels       = 5;                 % soft minimum
requireSameHemoParams = true;        % recommended
verbose = true;
%% ================================================

files = dir(pattern);
if isempty(files)
    error('No model files found matching "%s" in current folder.', pattern);
end

fileList = fullfile({files.folder}, {files.name});
nFiles = numel(fileList);

% Percent-only
conds = {'Percent_LH','Percent_RH'};
C = initContainers(conds);

hpSeen = [];
hpSource = '';

for i = 1:nFiles
    S = load(fileList{i});
    if ~isfield(S,'CBVCorrection')
        continue
    end

    CC = S.CBVCorrection;

    if ~isfield(CC,'HemoParams')
        continue
    end

    hpMin = minimalHemoParams(CC.HemoParams);
    if isempty(hpSeen)
        hpSeen = hpMin;
        hpSource = fileList{i};
    elseif requireSameHemoParams && ~hemoParamsEqual(hpSeen, hpMin)
        if verbose
            fprintf('Skipping (HemoParams mismatch): %s\n', fileList{i});
            fprintf('  Reference: %s\n', hpSource);
        end
        continue
    end

    % Percent-only add
    C = addCond(C,'Percent_LH',CC,'Percent','LH',fileList{i});
    C = addCond(C,'Percent_RH',CC,'Percent','RH',fileList{i});
end

AvgCBVCorrection = struct();
AvgCBVCorrection.HemoParams = hpSeen;
AvgCBVCorrection.createdOn = datestr(now);
AvgCBVCorrection.meta.aggregateMethod = aggregateMethod;
AvgCBVCorrection.meta.nFilesFound = nFiles;

AvgCBVCorrection.Percent.LH = aggregateOne(C.Percent_LH);
AvgCBVCorrection.Percent.RH = aggregateOne(C.Percent_RH);

AvgCBVCorrection.meta.counts = struct( ...
    'Percent_LH', numel(C.Percent_LH.w), ...
    'Percent_RH', numel(C.Percent_RH.w));

% -v7 is fine here (tiny struct). Keep -v7.3 if you want consistency.
CBVCorrection = AvgCBVCorrection;
save('CBVCorrection_AverageModel_SlowFast.mat', 'CBVCorrection', '-v7');

if verbose
    fprintf('\nSaved: CBVCorrection_AverageModel_SlowFast.mat\n');
    disp(AvgCBVCorrection.meta.counts);
end

%% ==================== HELPERS ====================

    function C = initContainers(tags)
        C = struct();
        for k = 1:numel(tags)
            t = tags{k};
            C.(t).slowSlope = [];
            C.(t).slowInter = [];
            C.(t).fastSlope = [];
            C.(t).fastInter = [];
            C.(t).w = [];
        end
    end

    function C = addCond(C, tag, CC, scoring, hemi, src) %#ok<INUSD>
        % Expecting: CC.Percent.LH etc (from your packFactors output)
        if ~isfield(CC,scoring) || ~isfield(CC.(scoring),hemi)
            return
        end
        F = CC.(scoring).(hemi);

        % Support either nested (Slow/Fast) or flat (SlowSlope etc) if you ever change format
        if isfield(F,'Slow')
            ss = getfield_safe(F.Slow,'Slope',NaN);
            si = getfield_safe(F.Slow,'Inter',NaN);
        else
            ss = getfield_safe(F,'SlowSlope',NaN);
            si = getfield_safe(F,'SlowInter',NaN);
        end

        if isfield(F,'Fast')
            fs = getfield_safe(F.Fast,'Slope',NaN);
            fi = getfield_safe(F.Fast,'Inter',NaN);
        else
            fs = getfield_safe(F,'FastSlope',NaN);
            fi = getfield_safe(F,'FastInter',NaN);
        end

        % If useFast=false, Fast terms may be zeros; that's fine.
        if ~(isfinite(ss)&&isfinite(si)&&isfinite(fs)&&isfinite(fi))
            return
        end

        w = 1;
        if isfield(F,'QC') && isfield(F.QC,weightField)
            if isfinite(F.QC.(weightField))
                w = double(F.QC.(weightField));
            end
        end

        C.(tag).slowSlope(end+1,1) = ss;
        C.(tag).slowInter(end+1,1) = si;
        C.(tag).fastSlope(end+1,1) = fs;
        C.(tag).fastInter(end+1,1) = fi;
        C.(tag).w(end+1,1) = w;
    end

    function Out = aggregateOne(Cc)
        n = numel(Cc.w);
        if n < minModels && verbose
            fprintf('Warning: only %d models for condition\n', n);
        end

        Out = struct();
        Out.Slow = struct();
        Out.Fast = struct();

        switch lower(aggregateMethod)
            case 'median'
                Out.Slow.Slope = median(Cc.slowSlope,'omitnan');
                Out.Slow.Inter = median(Cc.slowInter,'omitnan');
                Out.Fast.Slope = median(Cc.fastSlope,'omitnan');
                Out.Fast.Inter = median(Cc.fastInter,'omitnan');
            case 'mean'
                Out.Slow.Slope = mean(Cc.slowSlope,'omitnan');
                Out.Slow.Inter = mean(Cc.slowInter,'omitnan');
                Out.Fast.Slope = mean(Cc.fastSlope,'omitnan');
                Out.Fast.Inter = mean(Cc.fastInter,'omitnan');
            otherwise
                w = Cc.w;
                if ~any(isfinite(w)) || sum(w) <= 0
                    w = ones(size(Cc.w));
                end
                w = w ./ sum(w);

                Out.Slow.Slope = sum(w.*Cc.slowSlope);
                Out.Slow.Inter = sum(w.*Cc.slowInter);
                Out.Fast.Slope = sum(w.*Cc.fastSlope);
                Out.Fast.Inter = sum(w.*Cc.fastInter);
        end

        Out.meta.n = n;
    end

    function hpMin = minimalHemoParams(hp)
        hpMin = struct();
        hpMin.slowWinSec = hp.slowWinSec;
        hpMin.slowMethod = char(string(hp.slowMethod));
        if isfield(hp,'useFast')
            hpMin.useFast = logical(hp.useFast);
        else
            hpMin.useFast = true;
        end
    end

    function tf = hemoParamsEqual(a,b)
        tf = abs(a.slowWinSec-b.slowWinSec) < 1e-12 && ...
             strcmpi(a.slowMethod,b.slowMethod) && ...
             a.useFast == b.useFast;
    end

    function v = getfield_safe(S,f,d)
        if isstruct(S) && isfield(S,f)
            v = S.(f);
        else
            v = d;
        end
    end

end
