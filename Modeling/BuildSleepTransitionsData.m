%% =========================================================================
% Build and save combined sleep transition data
%
% Inputs:
%   1) CaMKIIa_Opto_PopulationMeanCI_Transition.mat
%   2) NEACh_PopulationMeanCI_Transition_NEACh.mat
%
% Output:
%   SleepData_CombinedTransitionAverages.mat
%
% Saved struct:
%   SleepData.transitions.AWAKEtoNREM
%   SleepData.transitions.NREMtoAWAKE
%   SleepData.transitions.NREMtoREM
%   SleepData.transitions.REMtoAWAKE
%
% Each transition contains:
%   .time
%   .CaMK
%   .NE
%   .ACh
%   .CBV
%   .CBV_CI95
%   .CBV_CI95_full
%   .CBV_N
%   .CBV_raw_combined
%
% Optional segmented versions also saved:
%   .time_seg
%   .CaMK_seg
%   .NE_seg
%   .ACh_seg
%   .CBV_seg
%   .CBV_CI95_seg
%   .CBV_CI95_full_seg
%% =========================================================================

clear; clc;

%% ---------------- user settings ----------------
fileCaMK  = 'CaMKIIa_PopulationMeanCI_Transition.mat';
fileNEACh = 'NEACh_PopulationMeanCI_Transition_NEACh.mat';

% Which CBV traces to use for recomputing combined CBV
%   'rawUsed' = filtered traces actually used for saved mean/CI
%   'raw'     = original unfiltered traces
cbvField = 'rawUsed';
% cbvField = 'raw';

% Output file name
outFile = 'SleepData_CombinedTransitionAverages.mat';

% Optional segment to save as well
fs = 30;
time_segment = ((0*fs)+1):(13*fs);

transitionList = {'AWAKEtoNREM','NREMtoAWAKE','NREMtoREM','REMtoAWAKE'};

%% ---------------- checks ----------------
if ~isfile(fileCaMK)
    error('%s not found.', fileCaMK);
end
if ~isfile(fileNEACh)
    error('%s not found.', fileNEACh);
end

%% ---------------- load source files ----------------
S1 = load(fileCaMK,'PopTransitionStats');
S2 = load(fileNEACh,'PopTransitionStats');

if ~isfield(S1,'PopTransitionStats')
    error('PopTransitionStats not found in %s.', fileCaMK);
end
if ~isfield(S2,'PopTransitionStats')
    error('PopTransitionStats not found in %s.', fileNEACh);
end

PopTransitionStats_CaMK  = S1.PopTransitionStats;
PopTransitionStats_NEACh = S2.PopTransitionStats;

%% ---------------- initialize output ----------------
SleepData = struct();
SleepData.info = struct();
SleepData.info.sourceFile_CaMK  = fileCaMK;
SleepData.info.sourceFile_NEACh = fileNEACh;
SleepData.info.cbvFieldUsed     = cbvField;
SleepData.info.fs               = fs;
SleepData.info.time_segment     = time_segment;
SleepData.info.createdBy        = mfilename;
SleepData.transitions           = struct();

%% ---------------- build combined transition data ----------------
for ii = 1:numel(transitionList)
    tr = transitionList{ii};
    SleepData.transitions.(tr) = struct();

    %% ----- time -----
    t = [];
    if isfield(PopTransitionStats_CaMK,'time') && ~isempty(PopTransitionStats_CaMK.time)
        t = PopTransitionStats_CaMK.time(:);
    elseif isfield(PopTransitionStats_NEACh,'time') && ~isempty(PopTransitionStats_NEACh.time)
        t = PopTransitionStats_NEACh.time(:);
    end
    SleepData.transitions.(tr).time = t;

    %% ----- CaMK from CaMK file -----
    CaMK = [];
    if isfield(PopTransitionStats_CaMK,'transitions') && ...
       isfield(PopTransitionStats_CaMK.transitions,tr) && ...
       isfield(PopTransitionStats_CaMK.transitions.(tr),'GFP_NE') && ...
       isfield(PopTransitionStats_CaMK.transitions.(tr).GFP_NE,'mean')
        CaMK = PopTransitionStats_CaMK.transitions.(tr).GFP_NE.mean(:);
    end
    SleepData.transitions.(tr).CaMK = CaMK;

    %% ----- NE from NEACh file -----
    NE = [];
    if isfield(PopTransitionStats_NEACh,'transitions') && ...
       isfield(PopTransitionStats_NEACh.transitions,tr) && ...
       isfield(PopTransitionStats_NEACh.transitions.(tr),'GFP_NE') && ...
       isfield(PopTransitionStats_NEACh.transitions.(tr).GFP_NE,'mean')
        NE = PopTransitionStats_NEACh.transitions.(tr).GFP_NE.mean(:);
    end
    SleepData.transitions.(tr).NE = NE;

    %% ----- ACh from NEACh file -----
    ACh = [];
    if isfield(PopTransitionStats_NEACh,'transitions') && ...
       isfield(PopTransitionStats_NEACh.transitions,tr) && ...
       isfield(PopTransitionStats_NEACh.transitions.(tr),'GFP_ACh') && ...
       isfield(PopTransitionStats_NEACh.transitions.(tr).GFP_ACh,'mean')
        ACh = PopTransitionStats_NEACh.transitions.(tr).GFP_ACh.mean(:);
    end
    SleepData.transitions.(tr).ACh = ACh;

    %% ----- CBV raw traces from both files -----
    CBV1_raw = [];
    CBV2_raw = [];

    if isfield(PopTransitionStats_CaMK,'transitions') && ...
       isfield(PopTransitionStats_CaMK.transitions,tr) && ...
       isfield(PopTransitionStats_CaMK.transitions.(tr),'CBV') && ...
       isfield(PopTransitionStats_CaMK.transitions.(tr).CBV,cbvField)
        CBV1_raw = PopTransitionStats_CaMK.transitions.(tr).CBV.(cbvField);
    end

    if isfield(PopTransitionStats_NEACh,'transitions') && ...
       isfield(PopTransitionStats_NEACh.transitions,tr) && ...
       isfield(PopTransitionStats_NEACh.transitions.(tr),'CBV') && ...
       isfield(PopTransitionStats_NEACh.transitions.(tr).CBV,cbvField)
        CBV2_raw = PopTransitionStats_NEACh.transitions.(tr).CBV.(cbvField);
    end

    %% ----- combine CBV and recompute stats -----
    if isempty(CBV1_raw) && isempty(CBV2_raw)
        CBV_all = [];
        CBV_mean = [];
        CBV_ci95 = [];
        CBV_ci95_full = [];
        CBV_N = [];
    else
        if isempty(CBV1_raw)
            CBV_all = CBV2_raw;
        elseif isempty(CBV2_raw)
            CBV_all = CBV1_raw;
        else
            if size(CBV1_raw,2) ~= size(CBV2_raw,2)
                error('CBV trace length mismatch for %s: %d vs %d', ...
                    tr, size(CBV1_raw,2), size(CBV2_raw,2));
            end
            CBV_all = [CBV1_raw; CBV2_raw];
        end

        CBV_N    = sum(~isnan(CBV_all),1);
        CBV_mean = mean(CBV_all,1,'omitnan');
        CBV_std  = std(CBV_all,0,1,'omitnan');
        CBV_sem  = CBV_std ./ sqrt(max(CBV_N,1));

        tcrit = tinv(0.975, max(CBV_N - 1, 1));
        tcrit(CBV_N < 2) = NaN;

        CBV_ci95 = tcrit .* CBV_sem;              % positive half-width
        CBV_ci95_full = [-CBV_ci95; CBV_ci95];    % row1 neg, row2 pos
    end

    SleepData.transitions.(tr).CBV              = CBV_mean(:);
    SleepData.transitions.(tr).CBV_CI95         = CBV_ci95(:);
    SleepData.transitions.(tr).CBV_CI95_full    = CBV_ci95_full;
    SleepData.transitions.(tr).CBV_N            = CBV_N(:);
    SleepData.transitions.(tr).CBV_raw_combined = CBV_all;

    %% ----- optional segmented versions -----
    SleepData.transitions.(tr).time_seg          = safeIndexVec(t, time_segment);
    SleepData.transitions.(tr).CaMK_seg          = safeIndexVec(CaMK, time_segment);
    SleepData.transitions.(tr).NE_seg            = safeIndexVec(NE, time_segment);
    SleepData.transitions.(tr).ACh_seg           = safeIndexVec(ACh, time_segment);
    SleepData.transitions.(tr).CBV_seg           = safeIndexVec(CBV_mean(:), time_segment);
    SleepData.transitions.(tr).CBV_CI95_seg      = safeIndexVec(CBV_ci95(:), time_segment);
    SleepData.transitions.(tr).CBV_N_seg         = safeIndexVec(CBV_N(:), time_segment);

    if ~isempty(CBV_ci95_full) && size(CBV_ci95_full,2) >= max(time_segment)
        SleepData.transitions.(tr).CBV_CI95_full_seg = CBV_ci95_full(:,time_segment);
    else
        SleepData.transitions.(tr).CBV_CI95_full_seg = [];
    end
end

%% ---------------- save ----------------
save(outFile,'SleepData','-v7.3');
fprintf('Saved %s\n', outFile);

%% ---------------- example load/use ----------------
% load('SleepData_CombinedTransitionAverages.mat','SleepData')
% x = SleepData.transitions.AWAKEtoNREM.CBV;
% ci = SleepData.transitions.AWAKEtoNREM.CBV_CI95;
% ne = SleepData.transitions.AWAKEtoNREM.NE;
% ach = SleepData.transitions.AWAKEtoNREM.ACh;
% camk = SleepData.transitions.AWAKEtoNREM.CaMK;

%% ---------------- local helper ----------------
function y = safeIndexVec(x, idx)
if isempty(x)
    y = [];
    return
end
x = x(:);
if max(idx) > numel(x)
    y = [];
else
    y = x(idx);
end
end